//! Read-based detection and correction of misassemblies.
//!
//! The reads are mapped back to the contigs with minimap2, which has to be installed. Two signals show that a contig is not
//! supported by the reads it was made from:
//!
//! * **Clipping sites:** positions where (nearly) every alignment ends although its read goes on.
//!   The two sides of such a position do not belong together, so the contig is cut there.
//! * **Zero-coverage regions:** stretches that no read aligns to. They are taken out.
//!
//! The criteria are those of `anvi-script-find-misassemblies` (Trigodet et al., Nature
//! Biotechnology 2026, doi:10.1038/s41587-025-02971-8) and of its Rust port
//! <https://github.com/bluenote-1577/rust-anvio-mis>. This is an independent implementation. Every
//! alignment counts, including secondary and supplementary ones.
//!
//! With a fixed clipping ratio the results are the same as theirs. By default, three things differ:
//!
//! * A wrong join is often made by one chimeric read, which then supports it. One read across a join
//!   is therefore not enough to keep it, whatever the coverage. The same chimera is not expected
//!   twice, so this needs no tuning to the sample.
//! * An alignment of a small part from the middle of a read says nothing about a join. Such
//!   alignments pile up on short repeats, where they would outnumber the reads of a rare organism.
//! * A clipped read counts only if its aligned part closely matches the contig. In complex samples,
//!   reads of related organisms without a contig of their own are clipped where the genomes differ.

use crate::cli::Cli;
use needletail::parse_fastx_file;
use rayon::prelude::*;
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

type Error = Box<dyn std::error::Error + Send + Sync>;

/// `lr:hq` is for reads with < 1% error. Secondary alignments that score at least 80% of the primary
/// are kept, and all contigs go into one index, because minimap2 would otherwise report a read's best
/// alignment in each part of the index.
const MINIMAP2_ARGS: [&str; 7] = ["-c", "-x", "lr:hq", "-p", "0.8", "-I", "1000G"];

/// Reads across a wrong join that may be chimeras, if no clipping ratio is given.
const MAX_CHIMERIC_SUPPORT: u32 = 1;
/// Fraction of clipped alignments that is enough whatever the coverage, if no ratio is given.
const AUTO_CLIP_RATIO: f64 = 0.9;
/// Largest difference between a clipped read and the contig, if no ratio is given (gap-compressed,
/// from minimap2). It leaves room for the errors of the read and of a contig with low coverage.
const MAX_CLIPPED_DIVERGENCE: f64 = 0.02;

#[derive(Debug, Clone)]
pub struct CurationParams {
    /// Least fraction of the alignments at a position that must be clipped there. If not given, the
    /// limit follows from the coverage at each position (see `is_wrong_join`).
    pub clip_ratio: Option<f64>,
    /// Clipping within this distance of a contig end is ignored.
    pub end_dist: usize,
    /// Least coverage at a clipping site.
    pub min_cov: u32,
    /// Least number of clipped alignments at a clipping site.
    pub min_clip: u32,
    /// Zero-coverage regions longer than this are removed.
    pub zero_cov_len: usize,
    /// Pieces of a cut contig that are shorter than this are set aside.
    pub min_piece: usize,
}

impl From<&Cli> for CurationParams {
    fn from(args: &Cli) -> Self {
        CurationParams {
            clip_ratio: args.curate_clip_ratio,
            end_dist: args.curate_end_dist,
            min_cov: args.curate_min_cov,
            min_clip: args.curate_min_clip,
            zero_cov_len: args.curate_zero_cov_len,
            min_piece: args.curate_min_piece,
        }
    }
}

/// One alignment operation. Insertions need no representation because they use no contig bases.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Op {
    Aligned(u32),
    Deleted(u32),
}

/// Coverage of one contig. Aligned blocks are listed until an array over the whole contig takes less
/// memory.
#[derive(Debug, Default)]
struct Coverage {
    len: usize,
    blocks: Vec<(u32, u32)>,
    /// Changes in coverage from one position to the next, once `blocks` has grown too long.
    changes: Option<Vec<i32>>,
}

impl Coverage {
    fn add_block(&mut self, start: usize, end: usize) {
        if let Some(changes) = &mut self.changes {
            changes[start] += 1;
            changes[end] -= 1;
            return;
        }
        self.blocks.push((start as u32, end as u32));
        if self.blocks.len() * 2 > self.len {
            self.changes = Some(self.changes_from_blocks());
            self.blocks = Vec::new();
        }
    }

    fn changes_from_blocks(&self) -> Vec<i32> {
        let mut changes = vec![0; self.len + 1];
        for &(start, end) in &self.blocks {
            changes[start as usize] += 1;
            changes[end as usize] -= 1;
        }
        changes
    }

    /// Coverage at every position of the contig.
    fn depths(mut self) -> Vec<i32> {
        let mut depths = match self.changes.take() {
            Some(changes) => changes,
            None => self.changes_from_blocks(),
        };
        depths.pop();
        let mut depth = 0;
        for d in depths.iter_mut() {
            depth += *d;
            *d = depth;
        }
        depths
    }
}

/// How an alignment is used for finding wrong joins. It always counts as coverage.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Role {
    /// Supports the joins that it crosses, and speaks against the contig where it is clipped.
    Full,
    /// Supports the joins that it crosses, but where it is clipped it says nothing.
    Support,
    Ignored,
}

/// What the alignments to one contig show.
#[derive(Debug, Default)]
struct Evidence {
    len: usize,
    coverage: Coverage,
    /// Like `coverage`, for the alignments that are not ignored when looking for wrong joins, and
    /// including their deletions: a read supports a join even if it has a deletion there.
    spans: Coverage,
    /// First aligned positions of alignments whose read continues to the left.
    left_clips: Vec<u32>,
    /// Last aligned positions of alignments whose read continues to the right.
    right_clips: Vec<u32>,
    /// Like the two above, for alignments that say nothing where they are clipped.
    neutral_clips: Vec<u32>,
}

/// Whether enough of the alignments at a position end there for the contig to be cut.
fn is_wrong_join(coverage: u32, clipping: u32, params: &CurationParams) -> bool {
    let ratio = clipping as f64 / coverage as f64;
    let enough = match params.clip_ratio {
        Some(limit) => ratio >= limit,
        None => coverage - clipping <= MAX_CHIMERIC_SUPPORT || ratio >= AUTO_CLIP_RATIO,
    };
    enough && coverage >= params.min_cov && clipping >= params.min_clip
}

impl Evidence {
    fn new(len: usize) -> Self {
        let coverage = || Coverage {
            len,
            ..Default::default()
        };
        Evidence {
            len,
            coverage: coverage(),
            spans: coverage(),
            ..Default::default()
        }
    }

    /// Add an alignment that starts at `start`. `clipped_left` and `clipped_right` say whether the
    /// read goes on beyond the alignment, in the direction of the contig.
    fn add_alignment(
        &mut self,
        start: usize,
        ops: impl Iterator<Item = Op>,
        clipped_left: bool,
        clipped_right: bool,
        role: Role,
    ) {
        let mut pos = start;
        let mut block_start = start;
        for op in ops {
            match op {
                Op::Aligned(n) => pos += n as usize,
                Op::Deleted(n) => {
                    if pos > block_start {
                        self.coverage.add_block(block_start, pos);
                    }
                    pos += n as usize;
                    block_start = pos;
                }
            }
        }
        if pos > block_start {
            self.coverage.add_block(block_start, pos);
        }
        if role != Role::Ignored && pos > start {
            self.spans.add_block(start, pos);
        }
        // A read that runs past a contig end is no evidence against the contig.
        let left_clip = (clipped_left && start != 0).then_some(start as u32);
        let right_clip = (clipped_right && pos != self.len && pos > 0).then(|| pos as u32 - 1);
        match role {
            Role::Full => {
                self.left_clips.extend(left_clip);
                self.right_clips.extend(right_clip);
            }
            Role::Support => {
                self.neutral_clips.extend(left_clip);
                self.neutral_clips.extend(right_clip);
            }
            Role::Ignored => {}
        }
    }

    fn findings(mut self, params: &CurationParams) -> Findings {
        let depths = self.coverage.depths();
        let spans = match params.clip_ratio {
            Some(_) => None,
            None => Some(self.spans.depths()),
        };
        let total: u64 = depths.iter().map(|&d| d as u64).sum();

        let mut findings = Findings {
            mean_depth: total as f64 / self.len.max(1) as f64,
            ..Default::default()
        };

        let mut clips: Vec<(u32, bool)> = self.left_clips.iter().map(|&p| (p, true)).collect();
        clips.extend(self.right_clips.iter().map(|&p| (p, false)));
        clips.sort_unstable();
        self.neutral_clips.sort_unstable();
        let neutral = &self.neutral_clips;
        for site in clips.chunk_by(|a, b| a.0 == b.0) {
            let pos = site[0].0 as usize;
            let left = site.iter().filter(|c| c.1).count();
            let clipping = site.len() as u32;
            let n_neutral = neutral.partition_point(|&p| p <= site[0].0)
                - neutral.partition_point(|&p| p < site[0].0);
            let coverage = spans.as_ref().unwrap_or(&depths)[pos] as u32 - n_neutral as u32;
            if is_wrong_join(coverage, clipping, params)
                && pos > params.end_dist
                && self.len - pos > params.end_dist
            {
                findings.clip_sites.push(ClipSite {
                    pos,
                    coverage,
                    clipping,
                    // Alignments that end at `pos` include it, so the join is after it.
                    cut: if left * 2 >= site.len() { pos } else { pos + 1 },
                });
            }
        }

        let mut pos = 0;
        for run in depths.chunk_by(|a, b| (*a == 0) == (*b == 0)) {
            if run[0] == 0 && run.len() > params.zero_cov_len {
                findings.zero_cov.push((pos, pos + run.len()));
            }
            pos += run.len();
        }
        findings
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
struct ClipSite {
    pos: usize,
    coverage: u32,
    clipping: u32,
    /// The contig is cut before this position.
    cut: usize,
}

#[derive(Debug, Default)]
struct Findings {
    mean_depth: f64,
    clip_sites: Vec<ClipSite>,
    zero_cov: Vec<(usize, usize)>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum PieceKind {
    Kept,
    Short,
    ZeroCoverage,
}

/// Divide a contig at its clipping sites and around its zero-coverage regions. The pieces are in
/// order and together make up the whole contig.
fn divide(len: usize, findings: &Findings, min_piece: usize) -> Vec<(usize, usize, PieceKind)> {
    let mut pieces = Vec::new();
    let mut cuts = findings.clip_sites.iter().map(|s| s.cut).peekable();
    let mut start = 0;
    let end_of_contig = (len, len);
    for &(zero_start, zero_end) in findings.zero_cov.iter().chain([&end_of_contig]) {
        while start < zero_start {
            while cuts.next_if(|&c| c <= start).is_some() {}
            let end = cuts.peek().map_or(zero_start, |&c| c.min(zero_start));
            let kind = if end - start >= min_piece {
                PieceKind::Kept
            } else {
                PieceKind::Short
            };
            pieces.push((start, end, kind));
            start = end;
        }
        if zero_end > zero_start {
            pieces.push((zero_start, zero_end, PieceKind::ZeroCoverage));
        }
        start = zero_end;
    }
    pieces
}

/// Value of a `_key-value` field in a myloasm contig name, with its byte range.
fn name_field<'a>(name: &'a str, key: &str) -> Option<(std::ops::Range<usize>, &'a str)> {
    let start = name.find(key)? + key.len();
    let end = name[start..].find('_').map_or(name.len(), |i| start + i);
    Some((start..end, &name[start..end]))
}

/// Name for the bases `start..end` of a contig: the 1-based coordinates are added to its id, and
/// the length and circularity in myloasm's names are corrected.
fn piece_name(name: &str, start: usize, end: usize) -> String {
    let coordinates = format!("_{}-{}", start + 1, end);
    let (Some((len, _)), Some((circular, _))) =
        (name_field(name, "_len-"), name_field(name, "_circular-"))
    else {
        return format!("{name}{coordinates}");
    };
    if len.end > circular.start {
        return format!("{name}{coordinates}");
    }
    format!(
        "{}{}_len-{}{}no{}",
        &name[..len.start - "_len-".len()],
        coordinates,
        end - start,
        &name[len.end..circular.start],
        &name[circular.end..]
    )
}

fn first_word(header: &[u8]) -> &[u8] {
    header
        .split(|b| b.is_ascii_whitespace())
        .next()
        .unwrap_or_default()
}

/// Whether the `minimap2` command can be run.
pub fn minimap2_is_installed() -> bool {
    Command::new("minimap2")
        .arg("--version")
        .stdout(Stdio::null())
        .stderr(Stdio::null())
        .status()
        .is_ok_and(|status| status.success())
}

/// Parse a CIGAR string. Insertions are left out.
fn cigar_ops(cigar: &str) -> impl Iterator<Item = Op> + '_ {
    let mut n = 0;
    cigar.bytes().filter_map(move |b| {
        if b.is_ascii_digit() {
            n = n * 10 + (b - b'0') as u32;
            return None;
        }
        let len = std::mem::take(&mut n);
        match b {
            b'M' | b'=' | b'X' => Some(Op::Aligned(len)),
            b'D' | b'N' => Some(Op::Deleted(len)),
            _ => None,
        }
    })
}

/// Add one line of minimap2's PAF output to the evidence for its contig.
fn add_paf_line(
    line: &str,
    contigs: &HashMap<String, usize>,
    evidence: &mut [Evidence],
    fixed_ratio: bool,
) -> Option<()> {
    let fields: Vec<&str> = line.trim_end().split('\t').collect();
    let read_len: usize = fields.get(1)?.parse().ok()?;
    let read_start: usize = fields.get(2)?.parse().ok()?;
    let read_end: usize = fields.get(3)?.parse().ok()?;
    let start: usize = fields.get(7)?.parse().ok()?;
    let contig = *contigs.get(*fields.get(5)?)?;
    let cigar = fields.iter().find_map(|f| f.strip_prefix("cg:Z:"))?;

    let (mut left, mut right) = (read_start > 0, read_end < read_len);
    let role = if fixed_ratio {
        Role::Full
    } else if left && right && 2 * (read_end - read_start) < read_len {
        Role::Ignored
    } else {
        let divergence = fields.iter().find_map(|f| f.strip_prefix("de:f:"))?;
        if divergence.parse::<f64>().ok()? <= MAX_CLIPPED_DIVERGENCE {
            Role::Full
        } else {
            Role::Support
        }
    };
    if *fields.get(4)? == "-" {
        std::mem::swap(&mut left, &mut right);
    }
    evidence[contig].add_alignment(start, cigar_ops(cigar), left, right, role);
    Some(())
}

/// Write the reads as FASTA. Going through our own parser accepts every format that the assembly
/// does, and notices damaged files.
fn write_reads(read_files: &[PathBuf], mut out: impl Write) -> Result<u64, Error> {
    let mut n_reads = 0;
    for file in read_files {
        let error = |e| format!("could not read {}: {}", file.display(), e);
        let mut reader = parse_fastx_file(file).map_err(error)?;
        while let Some(record) = reader.next() {
            let record = record.map_err(error)?;
            out.write_all(b">")?;
            out.write_all(first_word(record.id()))?;
            out.write_all(b"\n")?;
            out.write_all(&record.seq())?;
            out.write_all(b"\n")?;
            n_reads += 1;
        }
    }
    out.flush()?;
    Ok(n_reads)
}

/// Map all reads and return what was found for each contig.
fn find_misassemblies(
    assembly: &Path,
    read_files: &[PathBuf],
    params: &CurationParams,
    threads: usize,
    minimap2_log: &Path,
) -> Result<HashMap<String, Findings>, Error> {
    let mut contigs = HashMap::new();
    let mut evidence = Vec::new();
    let mut reader = parse_fastx_file(assembly)?;
    while let Some(record) = reader.next() {
        let record = record?;
        let name = String::from_utf8_lossy(first_word(record.id())).into_owned();
        if let Some(other) = contigs.insert(name, evidence.len()) {
            let name = String::from_utf8_lossy(first_word(record.id()));
            let (first, second) = (other + 1, evidence.len() + 1);
            return Err(format!("contigs {first} and {second} are both named {name}").into());
        }
        evidence.push(Evidence::new(record.seq().len()));
    }

    log::info!(
        "Mapping reads to {} contigs with minimap2...",
        contigs.len()
    );
    let mut minimap2 = Command::new("minimap2")
        .args(MINIMAP2_ARGS)
        .arg("-t")
        .arg(threads.to_string())
        .arg(assembly)
        .arg("-")
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(File::create(minimap2_log)?)
        .spawn()
        .map_err(|e| format!("could not start minimap2, which has to be installed: {e}"))?;
    let stdin = minimap2.stdin.take().expect("stdin is piped");
    let stdout = minimap2.stdout.take().expect("stdout is piped");

    let (reads_written, alignments_read) = std::thread::scope(|scope| {
        let writer =
            scope.spawn(move || write_reads(read_files, BufWriter::with_capacity(1 << 20, stdin)));
        let add_alignments = || -> Result<(), Error> {
            let mut lines = BufReader::with_capacity(1 << 20, stdout);
            let mut line = String::new();
            while lines.read_line(&mut line)? > 0 {
                add_paf_line(&line, &contigs, &mut evidence, params.clip_ratio.is_some())
                    .ok_or_else(|| format!("unexpected output from minimap2: {}", line.trim()))?;
                line.clear();
            }
            Ok(())
        };
        // Finishes the reader before the writer is waited for, so neither can block the other.
        let alignments_read = add_alignments();
        let reads_written = writer.join().expect("writing reads panicked");
        (reads_written, alignments_read)
    });
    let status = minimap2.wait()?;
    if !status.success() {
        return Err(format!("minimap2 failed ({status}); see {}", minimap2_log.display()).into());
    }
    let n_reads = reads_written?;
    alignments_read?;
    log::info!("Mapped {} reads.", n_reads);

    let findings: Vec<_> = evidence
        .into_par_iter()
        .map(|e| e.findings(params))
        .collect();
    let mut contigs: Vec<_> = contigs.into_iter().collect();
    contigs.sort_unstable_by_key(|(_, i)| *i);
    Ok(contigs
        .into_iter()
        .map(|(name, _)| name)
        .zip(findings)
        .collect())
}

fn create(path: PathBuf) -> Result<BufWriter<File>, Error> {
    let file = File::create(&path).map_err(|e| format!("{}: {}", path.display(), e))?;
    Ok(BufWriter::new(file))
}

/// `dir/contigs.fa.gz` gives `contigs`.
fn assembly_stem(assembly: &Path) -> String {
    let name = assembly.file_name().unwrap_or_default().to_string_lossy();
    let name = name.strip_suffix(".gz").unwrap_or(&name);
    match name.rsplit_once('.') {
        Some((stem, _)) if !stem.is_empty() => stem.to_string(),
        _ => name.to_string(),
    }
}

/// Curate `assembly` with the reads it was made from. Writes `<assembly>_curated.fa` and the
/// directory `curation` to the output directory, and leaves `assembly` as it is.
pub fn curate_assembly(
    assembly: &Path,
    read_files: &[PathBuf],
    args: &Cli,
) -> Result<PathBuf, Error> {
    let params = CurationParams::from(args);
    let output_dir = Path::new(&args.output_dir);
    let table_dir = output_dir.join("curation");
    std::fs::create_dir_all(&table_dir)?;
    let curated_path = output_dir.join(format!("{}_curated.fa", assembly_stem(assembly)));

    // An assembly without contigs is an empty file, which the parser rejects.
    let is_empty = std::fs::metadata(assembly)?.len() == 0;
    let findings = if is_empty {
        log::warn!("{} is empty. Nothing to curate.", assembly.display());
        HashMap::new()
    } else {
        let minimap2_log = table_dir.join("minimap2.log");
        find_misassemblies(assembly, read_files, &params, args.threads, &minimap2_log)?
    };

    let mut curated = create(curated_path.clone())?;
    let mut removed = create(table_dir.join("removed_sequences.fa"))?;
    let mut clip_table = create(table_dir.join("clipping.tsv"))?;
    let mut zero_table = create(table_dir.join("zero_coverage.tsv"))?;
    let mut info = create(table_dir.join("contig_info.tsv"))?;
    writeln!(
        clip_table,
        "contig\tlength\tpos\trelative_pos\tcov\tclipping\tclipping_ratio"
    )?;
    writeln!(zero_table, "contig\tlength\trange\trange_size")?;
    writeln!(
        info,
        "contig\tlength\tmean_depth\tcircular\tsource_contig\tsource_start\tsource_end\tstatus"
    )?;

    let (mut n_cut, mut n_pieces, mut n_clip, mut n_zero, mut n_unmapped) = (0, 0, 0, 0, 0);
    let (mut short_bases, mut zero_bases) = (0, 0);
    let mut reader = if is_empty {
        None
    } else {
        Some(parse_fastx_file(assembly)?)
    };
    while let Some(record) = reader.as_mut().and_then(|r| r.next()) {
        let record = record?;
        let header = String::from_utf8_lossy(record.id()).into_owned();
        let name = String::from_utf8_lossy(first_word(record.id())).into_owned();
        let seq = record.seq();
        let len = seq.len();
        let found = findings
            .get(&name)
            .ok_or_else(|| format!("contig {name} was not found when the reads were mapped"))?;
        let circular = name_field(&name, "_circular-").map_or("NA", |(_, value)| value);

        // Without any alignment there is nothing to judge the contig by, so it is kept.
        let unmapped = found.mean_depth == 0.0;
        if unmapped || (found.clip_sites.is_empty() && found.zero_cov.is_empty()) {
            n_unmapped += unmapped as usize;
            let status = if unmapped {
                "no_alignments"
            } else {
                "unchanged"
            };
            writeln!(curated, ">{header}")?;
            curated.write_all(&seq)?;
            writeln!(curated)?;
            writeln!(
                info,
                "{name}\t{len}\t{:.2}\t{circular}\t{name}\t1\t{len}\t{status}",
                found.mean_depth
            )?;
            continue;
        }

        n_cut += 1;
        n_clip += found.clip_sites.len();
        n_zero += found.zero_cov.len();
        for site in &found.clip_sites {
            writeln!(
                clip_table,
                "{name}\t{len}\t{}\t{}\t{}\t{}\t{}",
                site.pos,
                site.pos as f64 / len as f64,
                site.coverage,
                site.clipping,
                site.clipping as f64 / site.coverage as f64
            )?;
        }
        for (start, end) in &found.zero_cov {
            writeln!(zero_table, "{name}\t{len}\t{start}-{end}\t{}", end - start)?;
        }
        let description = &header[name.len().min(header.len())..];
        for (start, end, kind) in divide(len, found, params.min_piece) {
            let new_name = piece_name(&name, start, end);
            let (out, status) = match kind {
                PieceKind::Kept => {
                    n_pieces += 1;
                    (&mut curated, "cut")
                }
                PieceKind::Short => {
                    short_bases += end - start;
                    (&mut removed, "removed_short")
                }
                PieceKind::ZeroCoverage => {
                    zero_bases += end - start;
                    (&mut removed, "removed_zero_coverage")
                }
            };
            writeln!(out, ">{new_name}{description}")?;
            out.write_all(&seq[start..end])?;
            writeln!(out)?;
            writeln!(
                info,
                "{new_name}\t{}\tNA\tno\t{name}\t{}\t{end}\t{status}",
                end - start,
                start + 1
            )?;
        }
    }
    for mut file in [curated, removed, clip_table, zero_table, info] {
        file.flush()?;
    }

    log::info!(
        "Curation: {} of {} contigs changed ({} clipping sites, {} zero-coverage regions). The curated assembly has {} contigs.",
        n_cut,
        findings.len(),
        n_clip,
        n_zero,
        findings.len() - n_cut + n_pieces
    );
    log::info!(
        "Curation: set aside {} bp without coverage and {} bp in pieces shorter than {} bp (curation/removed_sequences.fa).",
        zero_bases,
        short_bases,
        params.min_piece
    );
    if n_unmapped > 0 {
        log::info!("Curation: kept {n_unmapped} contigs that no read aligned to.");
    }
    log::info!("Curated assembly written to {}", curated_path.display());
    Ok(curated_path)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn params() -> CurationParams {
        CurationParams {
            clip_ratio: Some(0.9),
            end_dist: 500,
            min_cov: 3,
            min_clip: 3,
            zero_cov_len: 100,
            min_piece: 1000,
        }
    }

    fn aligned(e: &mut Evidence, start: usize, end: usize, left: bool, right: bool) {
        let ops = [Op::Aligned((end - start) as u32)];
        e.add_alignment(start, ops.into_iter(), left, right, Role::Full);
    }

    #[test]
    fn wrong_join_is_cut_once_without_losing_bases() {
        let mut e = Evidence::new(10_000);
        for _ in 0..5 {
            aligned(&mut e, 0, 4000, false, true);
            aligned(&mut e, 4000, 10_000, true, false);
        }
        let f = e.findings(&params());
        let sites: Vec<_> = f.clip_sites.iter().map(|s| (s.pos, s.cut)).collect();
        assert_eq!(sites, [(3999, 4000), (4000, 4000)]);
        assert_eq!(f.mean_depth, 5.0);
        assert_eq!(
            divide(10_000, &f, 1000),
            [(0, 4000, PieceKind::Kept), (4000, 10_000, PieceKind::Kept)]
        );
    }

    #[test]
    fn supported_join_and_contig_ends_are_not_cut() {
        let mut e = Evidence::new(10_000);
        for _ in 0..9 {
            aligned(&mut e, 0, 4000, false, true);
        }
        // One read of eight across the join leaves less than 90% clipped.
        for _ in 0..2 {
            aligned(&mut e, 0, 10_000, true, true);
        }
        for _ in 0..20 {
            aligned(&mut e, 300, 9700, true, true);
        }
        assert!(e.findings(&params()).clip_sites.is_empty());
    }

    #[test]
    fn one_read_does_not_keep_a_wrong_join() {
        let auto = CurationParams {
            clip_ratio: None,
            ..params()
        };
        let sites = |n_clipped, n_across, params: &CurationParams| {
            let mut e = Evidence::new(10_000);
            for _ in 0..n_clipped {
                aligned(&mut e, 0, 4000, false, true);
            }
            for _ in 0..n_across {
                aligned(&mut e, 0, 10_000, false, false);
            }
            e.findings(params).clip_sites.len()
        };
        assert_eq!(sites(4, 1, &params()), 0);
        assert_eq!(sites(4, 1, &auto), 1);
        assert_eq!(sites(2, 1, &auto), 0);
        assert_eq!(sites(8, 2, &auto), 0);
        assert_eq!(sites(18, 2, &auto), 1);
    }

    #[test]
    fn repeats_do_not_outnumber_rare_reads() {
        let contigs = HashMap::from([("c".to_string(), 0)]);
        // Twenty reads share 200 bp with a contig that has one read of its own.
        let repeat = "r\t8000\t4000\t4200\t+\tc\t5000\t2000\t2200\t200\t200\t0\tcg:Z:200M";
        let own = "s\t5000\t0\t5000\t+\tc\t5000\t0\t5000\t5000\t5000\t60\tde:f:0.001\tcg:Z:5000M";
        for (fixed_ratio, n_sites) in [(false, 0), (true, 2)] {
            let mut evidence = vec![Evidence::new(5000)];
            for line in [repeat; 20].iter().chain([&own]) {
                add_paf_line(line, &contigs, &mut evidence, fixed_ratio).unwrap();
            }
            let f = evidence.remove(0).findings(&params());
            assert_eq!(f.clip_sites.len(), n_sites);
            assert_eq!(f.mean_depth, 1.8);
        }
    }

    #[test]
    fn clipped_reads_of_relatives_do_not_count() {
        let auto = CurationParams {
            clip_ratio: None,
            ..params()
        };
        let contigs = HashMap::from([("c".to_string(), 0)]);
        let own = "s\t5000\t0\t5000\t+\tc\t5000\t0\t5000\t5000\t5000\t60\tde:f:0.001\tcg:Z:5000M";
        for (divergence, n_sites) in [("0.0010", 1), ("0.0500", 0)] {
            let clipped = format!(
                "r\t8000\t0\t2000\t+\tc\t5000\t0\t2000\t2000\t2000\t9\tde:f:{divergence}\tcg:Z:2000M"
            );
            let mut evidence = vec![Evidence::new(5000)];
            for line in [&clipped, &clipped, &clipped, own] {
                add_paf_line(line, &contigs, &mut evidence, false).unwrap();
            }
            let f = evidence.remove(0).findings(&auto);
            assert_eq!(f.clip_sites.len(), n_sites);
        }
    }

    #[test]
    fn read_with_a_deletion_supports_a_join() {
        let auto = CurationParams {
            clip_ratio: None,
            ..params()
        };
        let mut e = Evidence::new(10_000);
        for _ in 0..4 {
            aligned(&mut e, 0, 4000, false, true);
        }
        aligned(&mut e, 0, 10_000, false, false);
        let ops = [Op::Aligned(3990), Op::Deleted(20), Op::Aligned(5990)];
        e.add_alignment(0, ops.into_iter(), false, false, Role::Full);
        assert!(e.findings(&auto).clip_sites.is_empty());
    }

    #[test]
    fn low_coverage_is_not_evidence() {
        let mut e = Evidence::new(10_000);
        for _ in 0..2 {
            aligned(&mut e, 0, 4000, false, true);
            aligned(&mut e, 4000, 10_000, true, false);
        }
        assert!(e.findings(&params()).clip_sites.is_empty());
    }

    #[test]
    fn deletions_have_no_coverage() {
        let mut e = Evidence::new(5000);
        let ops = [Op::Aligned(2000), Op::Deleted(101), Op::Aligned(2799)];
        e.add_alignment(0, ops.into_iter(), false, false, Role::Full);
        // 101 bp deleted and 100 bp never reached: only the first is longer than 100 bp.
        assert_eq!(e.findings(&params()).zero_cov, [(2000, 2101)]);
    }

    #[test]
    fn long_block_lists_give_the_same_findings() {
        let mut dense = Evidence::new(3000);
        let mut sparse = Evidence::new(3000);
        for i in 0..1400 {
            aligned(&mut sparse, i, i + 700, true, true);
            aligned(&mut dense, i, i + 700, true, true);
        }
        dense.coverage.changes = Some(dense.coverage.changes_from_blocks());
        dense.coverage.blocks.clear();
        for i in 0..1000 {
            let start = (i * 7) % 1500;
            aligned(&mut dense, start, start + 700, true, true);
            aligned(&mut sparse, start, start + 700, true, true);
        }
        assert!(sparse.coverage.changes.is_some());
        let (dense, sparse) = (dense.findings(&params()), sparse.findings(&params()));
        assert_eq!(dense.mean_depth, sparse.mean_depth);
        assert_eq!(dense.zero_cov, sparse.zero_cov);
        assert_eq!(dense.zero_cov, [(2199, 3000)]);
    }

    #[test]
    fn pieces_cover_the_contig() {
        let site = |cut| ClipSite {
            pos: cut,
            coverage: 5,
            clipping: 5,
            cut,
        };
        let f = Findings {
            mean_depth: 5.0,
            clip_sites: vec![site(2000), site(2000), site(2500), site(5000), site(8000)],
            zero_cov: vec![(0, 200), (5000, 7000), (9500, 10_000)],
        };
        use PieceKind::*;
        assert_eq!(
            divide(10_000, &f, 1000),
            [
                (0, 200, ZeroCoverage),
                (200, 2000, Kept),
                (2000, 2500, Short),
                (2500, 5000, Kept),
                (5000, 7000, ZeroCoverage),
                (7000, 8000, Kept),
                (8000, 9500, Kept),
                (9500, 10_000, ZeroCoverage),
            ]
        );
    }

    #[test]
    fn paf_lines() {
        let contigs = HashMap::from([("c".to_string(), 0)]);
        let mut evidence = vec![Evidence::new(5000)];
        // Bases 0-10 of the read are unaligned. On the reverse strand they are on the right.
        let line = "r\t110\t10\t110\t-\tc\t5000\t600\t705\t90\t110\t60\ttp:A:P\tcg:Z:50M5I10D45M\n";
        assert!(add_paf_line(line, &contigs, &mut evidence, true).is_some());
        assert_eq!(evidence[0].coverage.blocks, [(600, 650), (660, 705)]);
        assert!(evidence[0].left_clips.is_empty());
        assert_eq!(evidence[0].right_clips, [704]);
        assert!(add_paf_line("r\t110", &contigs, &mut evidence, true).is_none());
    }

    #[test]
    fn names_of_pieces() {
        assert_eq!(
            piece_name(
                "u1ctg_len-9000_circular-yes_depth-5-5-4_duplicated-no",
                2000,
                5000
            ),
            "u1ctg_2001-5000_len-3000_circular-no_depth-5-5-4_duplicated-no"
        );
        assert_eq!(piece_name("contig_7", 0, 1500), "contig_7_1-1500");
        assert_eq!(assembly_stem(Path::new("a/b.v2.fa.gz")), "b.v2");
        assert_eq!(
            assembly_stem(Path::new("assembly_primary.fa")),
            "assembly_primary"
        );
    }
}
