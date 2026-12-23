use crate::cli::Cli;
use crate::constants::HUFFMAN_SAMPLE_MAX;
use crate::constants::MAX_KMER_COUNT_IN_READ;
use crate::constants::MIN_READ_LENGTH;
use crate::constants::USE_SOLID_KMERS;
use crate::seeding;
use crate::twin_graph;
use crate::types::*;
use crate::utils;
use fishers_exact::fishers_exact;
use fxhash::FxHashMap;
use fxhash::FxHashSet;
use rayon::prelude::*;
use smallvec::SmallVec;
use std::collections::HashSet;
use std::fs::File;
use std::io::BufWriter;
use std::io::Write;
use std::path::Path;
use std::sync::Arc;
use std::sync::Mutex;
use std::thread;

pub fn homopolymer_compression(seq: Vec<u8>) -> Vec<u8> {
    let mut compressed_seq = vec![];
    let mut last_base = seq[0];
    let mut _count = 1;
    for i in 1..seq.len() {
        if seq[i] == last_base {
            _count += 1;
        } else {
            compressed_seq.push(last_base);
            last_base = seq[i];
            _count = 1;
        }
    }
    return compressed_seq;
}

type TwinReadInput = (Vec<u8>, Option<Vec<u8>>, String);

fn spawn_twin_read_workers(
    rx: crossbeam_channel::Receiver<TwinReadInput>,
    num_threads: usize,
    k: usize,
    c: usize,
    snpmer_set: Arc<FxHashSet<Kmer64>>,
    solid_kmers: Arc<HashSet<Kmer48>>,
    high_freq_kmers: Arc<HashSet<Kmer48>>,
    twin_reads: Arc<Mutex<Vec<TwinRead>>>,
    num_reads_removed_repetitive: Arc<Mutex<usize>>,
) -> Vec<thread::JoinHandle<()>> {
    let mut handles = Vec::with_capacity(num_threads);
    for _ in 0..num_threads {
        let rx = rx.clone();
        let set = Arc::clone(&snpmer_set);
        let solid = Arc::clone(&solid_kmers);
        let highfreq = Arc::clone(&high_freq_kmers);
        let twrv = Arc::clone(&twin_reads);
        let num_repetitive = Arc::clone(&num_reads_removed_repetitive);
        handles.push(thread::spawn(move || {
            while let Ok((seq, qualities, id)) = rx.recv() {
                let seqlen = seq.len();
                let twin_read = seeding::get_twin_read_syncmer(seq, qualities, k, c, &set, id);
                if let Some(mut twin_read) = twin_read {
                    let mut kmer_counter_map = FxHashMap::default();
                    for mini in twin_read.minimizer_kmers().iter() {
                        *kmer_counter_map.entry(*mini).or_insert(0) += 1;
                    }

                    let mut solid_mini_indices = FxHashSet::default();
                    for (i, mini) in twin_read.minimizer_kmers().iter().enumerate() {
                        if kmer_counter_map[mini] > MAX_KMER_COUNT_IN_READ {
                            continue;
                        }
                        if (USE_SOLID_KMERS && solid.contains(mini))
                            || (!USE_SOLID_KMERS && !highfreq.contains(mini))
                        {
                            solid_mini_indices.insert(i);
                        }
                    }

                    // < 5% of the k-mers are solid; remove. This is usually due to
                    // highly repetitive sequence.
                    if solid_mini_indices.len() < seqlen / c / 20 {
                        *num_repetitive.lock().unwrap() += 1;
                        continue;
                    }

                    let mut solid_snpmer_indices = FxHashSet::default();
                    for (i, snpmer) in twin_read.snpmer_kmers().iter().enumerate() {
                        if (USE_SOLID_KMERS && solid.contains(snpmer))
                            || (!USE_SOLID_KMERS && !highfreq.contains(snpmer))
                        {
                            solid_snpmer_indices.insert(i);
                        }
                    }

                    twin_read.retain_mini_indices(solid_mini_indices);
                    twin_read.retain_snpmer_indices(solid_snpmer_indices);
                    twrv.lock().unwrap().push(twin_read);
                }
            }
        }));
    }
    handles
}

pub fn twin_reads_from_snpmers(kmer_info: &mut KmerGlobalInfo, args: &Cli) -> Vec<TwinRead> {
    let start = std::time::Instant::now();

    let fastq_files = &kmer_info.read_files;
    let mut snpmer_set = FxHashSet::default();
    for snpmer_i in kmer_info.snpmer_info.iter() {
        let k = args.kmer_size as usize;
        let snpmer1 = snpmer_i.split_kmer as u64 | ((snpmer_i.mid_bases[0] as u64) << (k - 1));
        let snpmer2 = snpmer_i.split_kmer as u64 | ((snpmer_i.mid_bases[1] as u64) << (k - 1));
        snpmer_set.insert(snpmer1);
        snpmer_set.insert(snpmer2);
    }

    let snpmer_set = Arc::new(snpmer_set);
    let twin_read_vec = Arc::new(Mutex::new(vec![]));

    let files_owned = fastq_files.clone();
    let solid_kmers_take = std::mem::take(&mut kmer_info.solid_kmers);
    let high_freq_kmers_take = std::mem::take(&mut kmer_info.high_freq_kmers);
    let arc_solid = Arc::new(solid_kmers_take);
    let arc_high_freq = Arc::new(high_freq_kmers_take);
    let num_reads_removed_repetitive = Arc::new(Mutex::new(0));

    // The input producer pauses after a deterministic prefix. All prefix work is
    // drained before the Huffman tables are built and atomically published; only
    // then may later reads be encoded. This is a real phase boundary rather than a
    // worker-scheduling-dependent counter.
    // Bounded: the reader is much faster than the workers, and an unbounded queue ended up
    // holding most of the input as raw sequence + quality strings (~2 bytes per base).
    let queue_len = (args.threads * 16).max(64);
    let (prefix_tx, prefix_rx) = crossbeam_channel::bounded::<TwinReadInput>(queue_len);
    let (suffix_tx, suffix_rx) = crossbeam_channel::bounded::<TwinReadInput>(queue_len);
    let (phase_tx, phase_rx) = std::sync::mpsc::channel::<bool>();
    let (resume_tx, resume_rx) = std::sync::mpsc::channel::<()>();
    let input_handle = thread::spawn(move || {
        let mut prefix_tx = Some(prefix_tx);
        let mut prefix_count = 0usize;
        let mut in_prefix = true;

        for fastq_file in files_owned {
            let mut reader = needletail::parse_fastx_file(fastq_file).expect("valid path");
            while let Some(record) = reader.next() {
                let rec = record.expect("Error reading record");
                let seq = rec.seq().to_vec();
                if seq.len() < MIN_READ_LENGTH {
                    continue;
                }
                let id = String::from_utf8_lossy(rec.id()).to_string();
                let qualities = rec.qual().map(|qualities| qualities.to_vec());
                let message = (seq, qualities, id);

                if in_prefix {
                    prefix_tx.as_mut().unwrap().send(message).unwrap();
                    prefix_count += 1;
                    if prefix_count == HUFFMAN_SAMPLE_MAX {
                        drop(prefix_tx.take());
                        phase_tx.send(true).unwrap();
                        resume_rx.recv().unwrap();
                        in_prefix = false;
                    }
                } else {
                    suffix_tx.send(message).unwrap();
                }
            }
        }

        if in_prefix {
            drop(prefix_tx.take());
            phase_tx.send(false).unwrap();
        }
    });

    let prefix_handles = spawn_twin_read_workers(
        prefix_rx,
        args.threads,
        args.kmer_size,
        args.c,
        Arc::clone(&snpmer_set),
        Arc::clone(&arc_solid),
        Arc::clone(&arc_high_freq),
        Arc::clone(&twin_read_vec),
        Arc::clone(&num_reads_removed_repetitive),
    );
    let reached_sample_limit = phase_rx.recv().unwrap();
    for handle in prefix_handles {
        handle.join().unwrap();
    }

    if !huffman_initialized() {
        let mut reads = twin_read_vec.lock().unwrap();
        if reached_sample_limit {
            log::info!(
                "Reached deterministic prefix of {} input reads.",
                HUFFMAN_SAMPLE_MAX
            );
        }
        log::info!("Building Huffman coding from {} reads...", reads.len());
        build_and_set_huffman_coding(&reads, reads.len());
        reencode_reads_huffman(&mut reads);
        log::info!("Huffman coding built and {} reads re-encoded.", reads.len());
    }

    if reached_sample_limit {
        let suffix_handles = spawn_twin_read_workers(
            suffix_rx,
            args.threads,
            args.kmer_size,
            args.c,
            Arc::clone(&snpmer_set),
            Arc::clone(&arc_solid),
            Arc::clone(&arc_high_freq),
            Arc::clone(&twin_read_vec),
            Arc::clone(&num_reads_removed_repetitive),
        );
        resume_tx.send(()).unwrap();
        for handle in suffix_handles {
            handle.join().unwrap();
        }
    }
    input_handle.join().unwrap();

    kmer_info.solid_kmers = Arc::try_unwrap(arc_solid).unwrap();
    kmer_info.high_freq_kmers = Arc::try_unwrap(arc_high_freq).unwrap();
    let mut twin_reads = Arc::try_unwrap(twin_read_vec)
        .unwrap()
        .into_inner()
        .unwrap();
    twin_reads.sort_by(|a, b| a.id.cmp(&b.id));
    twin_reads.par_iter_mut().for_each(|x| x.compact());

    //This is for hefty debugging purposes only; too verbose.
    if log::log_enabled!(log::Level::Trace) && false {
        for twin_read in twin_reads.iter() {
            let decoded_snpmers = twin_read
                .snpmers_vec()
                .into_iter()
                .map(|x| (x.0, decode_kmer48(x.1, twin_read.k)))
                .collect::<Vec<_>>();
            log::trace!("{} {:?}", twin_read.id, decoded_snpmers);
        }
    }

    log::debug!(
        "Number of reads filtered due to repetitiveness: {}",
        num_reads_removed_repetitive.lock().unwrap()
    );
    let number_reads_below_threshold = twin_reads
        .iter()
        .filter(|x| x.est_id.is_some() && x.est_id.unwrap() < args.quality_value_cutoff)
        .count();
    log::info!(
        "Number of valid reads with >= 1kb - {}. Number of reads below quality threshold - {}.",
        twin_reads.len(),
        number_reads_below_threshold
    );
    let snpmer_densities = twin_reads
        .iter()
        .map(|x| x.snpmer_count() as f64 / x.base_length as f64)
        .collect::<Vec<_>>();
    let mean_snpmer_density = snpmer_densities.iter().sum::<f64>() / snpmer_densities.len() as f64;
    log::info!("Mean SNPmer density: {:.2}%", mean_snpmer_density * 100.);
    log::info!(
        "Time elapsed for obtaining twin reads is: {:?}",
        start.elapsed()
    );

    return twin_reads;
}

#[inline]
pub fn retrieve_masked_kmer(kmer: u64, k: usize) -> u64 {
    let split_mask_extract = 3 << (k - 1);
    return kmer & !split_mask_extract;
}

#[inline]
pub fn split_kmer(kmer: u64, k: usize) -> (u64, u8) {
    let split_mask_extract = 3 << (k - 1);
    let mid_base = (kmer & split_mask_extract) >> (k - 1);
    let masked_kmer = kmer & !split_mask_extract;
    return (masked_kmer, mid_base as u8);
}

// Informational only: dump the k-mer count distribution and where the high-frequency
// cutoff landed on it, so the threshold can be sanity-checked against a dataset's actual
// depth. Never fatal -- a failure here just warns.
//
// Note the counts seen here are already post-filtering: k-mers with total count <= 2 or
// with single-strand support only were dropped during counting, so the low-count error
// tail is NOT represented. Bins start wherever the surviving data starts.
/// Distinct total counts of the k-mer table with how many k-mers have each, sorted by count.
/// Replaces a sorted list of every k-mer's count (4 bytes per k-mer) for the quantile and the
/// histogram; both come out exactly as before.
struct CountFrequencies {
    sorted: Vec<(u32, u64)>,
    n_total: usize,
}

impl CountFrequencies {
    fn new(freqs: FxHashMap<u32, u64>) -> Self {
        let n_total = freqs.values().sum::<u64>() as usize;
        let mut sorted: Vec<(u32, u64)> = freqs.into_iter().collect();
        sorted.sort_unstable();
        CountFrequencies { sorted, n_total }
    }

    /// The count at `idx` in the ascending list of all k-mers' counts.
    fn nth(&self, idx: usize) -> u32 {
        let mut seen = 0u64;
        for &(c, f) in self.sorted.iter() {
            seen += f;
            if seen > idx as u64 {
                return c;
            }
        }
        panic!("index {} out of range for {} counts", idx, self.n_total);
    }
}

fn write_kmer_count_histogram(freqs: &CountFrequencies, high_freq_thresh: u32, args: &Cli) {
    let n_total = freqs.n_total;
    if n_total == 0 {
        return;
    }

    let out_dir = Path::new(&args.output_dir).join("misc");
    if let Err(e) = std::fs::create_dir_all(&out_dir) {
        log::warn!("Could not create {:?} for k-mer histogram: {}", out_dir, e);
        return;
    }
    let path = out_dir.join("kmer_count_histogram.tsv");

    // Exact bins for small counts, doubling bins above that.
    let min_count = freqs.sorted[0].0;
    let max_count = freqs.sorted.last().unwrap().0 as u64;
    let mut edges: Vec<u64> = (1..100).collect();
    let mut edge = 100u64;
    while edge <= max_count {
        edges.push(edge);
        edge *= 2;
    }
    edges.push(max_count + 1);

    // The quantile before the .max(100) floor is applied, so it is visible whether the
    // floor or the quantile actually governed the cutoff.
    let quantile_thresh = freqs.nth(n_total - (n_total / args.high_freq_kmer_threshold) - 1);
    // Masking uses a strict >, so ties at the threshold survive.
    let n_masked: u64 = freqs
        .sorted
        .iter()
        .filter(|&&(c, _)| c > high_freq_thresh)
        .map(|&(_, f)| f)
        .sum();
    let total_occ: u64 = freqs.sorted.iter().map(|&(c, f)| c as u64 * f).sum();
    let masked_occ: u64 = freqs
        .sorted
        .iter()
        .filter(|&&(c, _)| c > high_freq_thresh)
        .map(|&(c, f)| c as u64 * f)
        .sum();

    match File::create(&path) {
        Ok(f) => {
            let mut w = BufWriter::new(f);
            let _ = writeln!(w, "# n_distinct_kmers\t{}", n_total);
            let _ = writeln!(w, "# min_count\t{}", min_count);
            let _ = writeln!(w, "# max_count\t{}", max_count);
            let _ = writeln!(
                w,
                "# high_freq_kmer_threshold_arg\t{}",
                args.high_freq_kmer_threshold
            );
            let _ = writeln!(w, "# high_freq_thresh_quantile\t{}", quantile_thresh);
            let _ = writeln!(w, "# high_freq_thresh_applied\t{}", high_freq_thresh);
            let _ = writeln!(w, "# floor_100_was_binding\t{}", quantile_thresh < 100);
            let _ = writeln!(w, "# n_kmers_masked\t{}", n_masked);
            let _ = writeln!(
                w,
                "# frac_occurrences_masked\t{:.6}",
                masked_occ as f64 / total_occ as f64
            );
            let _ = writeln!(
                w,
                "count_lo\tcount_hi\tn_kmers\tfrac_kmers\tcum_frac_kmers\toccurrences"
            );

            // Single pass over the sorted counts; empty bins are skipped.
            let mut idx = 0usize;
            let mut cumulative = 0usize;
            for bin in 0..edges.len() - 1 {
                let lo = edges[bin];
                let hi = edges[bin + 1] - 1;
                let mut n = 0usize;
                let mut occurrences = 0u64;
                while idx < freqs.sorted.len() && (freqs.sorted[idx].0 as u64) <= hi {
                    let (c, f) = freqs.sorted[idx];
                    n += f as usize;
                    occurrences += c as u64 * f;
                    idx += 1;
                }
                if n == 0 {
                    continue;
                }
                cumulative += n;
                let _ = writeln!(
                    w,
                    "{}\t{}\t{}\t{:.6}\t{:.6}\t{}",
                    lo,
                    hi,
                    n,
                    n as f64 / n_total as f64,
                    cumulative as f64 / n_total as f64,
                    occurrences
                );
            }
            log::debug!("Wrote k-mer count histogram to {:?}", path);
        }
        Err(e) => log::warn!("Could not write k-mer histogram to {:?}: {}", path, e),
    }
}

/// SNPmer detection from the k-mer count table, which may be added in several parts as long as
/// k-mers that differ only in their middle base are in the same part.
#[derive(Default)]
pub struct SnpmerFinder {
    snpmers: Vec<SnpmerInfo>,
    count_freqs: FxHashMap<u32, u64>,
    /// K-mers that are frequent enough to be above any high-frequency threshold.
    frequent_kmers: Vec<(Kmer64, u32)>,
}

/// Lower bound of the high-frequency k-mer threshold.
const MIN_HIGH_FREQ_THRESH: u32 = 100;

impl SnpmerFinder {
    /// Adds k-mers that passed the count thresholds, with their counts per strand.
    pub fn add(&mut self, mut kmers: Vec<(Kmer64, [u32; 2])>, args: &Cli) {
        assert!(!USE_SOLID_KMERS);
        let k = args.kmer_size;
        log::debug!("Number of k-mers passing thresholds: {}", kmers.len());

        const CHUNK: usize = 1 << 20;
        let parts: Vec<_> = kmers
            .par_chunks(CHUNK)
            .map(|chunk| {
                let mut freqs: FxHashMap<u32, u64> = FxHashMap::default();
                let mut frequent = vec![];
                for (kmer, counts) in chunk {
                    let count = counts[0] + counts[1];
                    *freqs.entry(count).or_insert(0) += 1;
                    if count > MIN_HIGH_FREQ_THRESH {
                        frequent.push((*kmer, count));
                    }
                }
                (freqs, frequent)
            })
            .collect();
        for (freqs, mut frequent) in parts {
            for (count, n) in freqs {
                *self.count_freqs.entry(count).or_insert(0) += n;
            }
            self.frequent_kmers.append(&mut frequent);
        }
        if args.no_snpmers {
            return;
        }

        log::info!("Finding snpmers...");
        kmers.par_sort_unstable_by_key(|x| split_kmer(x.0, k));
        utils::log_memory_usage(false, "Memory usage during snpmer detection");

        // Cut the sorted k-mers into pieces without separating the alleles of a split k-mer.
        let masked = |i: usize| retrieve_masked_kmer(kmers[i].0, k);
        let mut cuts = vec![0];
        while *cuts.last().unwrap() < kmers.len() {
            let mut end = (cuts.last().unwrap() + CHUNK).min(kmers.len());
            while end < kmers.len() && masked(end) == masked(end - 1) {
                end += 1;
            }
            cuts.push(end);
        }
        self.snpmers.par_extend(cuts.par_windows(2).flat_map_iter(|cut| {
            let mut alleles: Vec<(Kmer64, [u32; 2])> = vec![];
            kmers[cut[0]..cut[1]]
                .chunk_by(|a, b| retrieve_masked_kmer(a.0, k) == retrieve_masked_kmer(b.0, k))
                .filter_map(|group| {
                    alleles.clear();
                    alleles.extend(group.iter().filter(|x| x.1[0] > 0 && x.1[1] > 0));
                    if alleles.len() > 1 {
                        snpmer_from_alleles(&mut alleles, k)
                    } else {
                        None
                    }
                })
                .collect::<Vec<_>>()
        }));
    }

    pub fn finish(mut self, args: &Cli) -> KmerGlobalInfo {
        let count_freqs = CountFrequencies::new(self.count_freqs);
        if count_freqs.n_total == 0 {
            log::error!("No k-mers found. Exiting.");
            std::process::exit(1);
        }
        let high_freq_thresh = count_freqs
            .nth(count_freqs.n_total - (count_freqs.n_total / args.high_freq_kmer_threshold) - 1)
            .max(MIN_HIGH_FREQ_THRESH);
        log::debug!("High frequency k-mer threshold: {}", high_freq_thresh);
        write_kmer_count_histogram(&count_freqs, high_freq_thresh, args);

        if args.no_snpmers {
            log::info!("Skipping snpmer detection.");
        }
        self.snpmers.sort();
        log::debug!("Number of snpmers: {}. ", self.snpmers.len());
        KmerGlobalInfo {
            snpmer_info: self.snpmers,
            solid_kmers: HashSet::default(),
            high_freq_kmers: self
                .frequent_kmers
                .into_iter()
                .filter(|&(_, count)| count > high_freq_thresh)
                .map(|(kmer, _)| Kmer48::from_u64(kmer))
                .collect(),
            use_solid_kmers: USE_SOLID_KMERS,
            high_freq_thresh: high_freq_thresh as f64,
            read_files: args
                .input_files
                .iter()
                .map(|x| std::fs::canonicalize(Path::new(x)).unwrap())
                .collect(),
        }
    }
}

/// Decides whether the two most frequent of `alleles` (k-mers equal but for their middle base,
/// at least two, with their counts per strand) form a SNPmer.
fn snpmer_from_alleles(alleles: &mut [(Kmer64, [u32; 2])], k: usize) -> Option<SnpmerInfo> {
    alleles.sort_unstable_by(|a, b| (b.1[0] + b.1[1]).cmp(&(a.1[0] + a.1[1])));
    let trace = |verdict: &str| {
        if log::log_enabled!(log::Level::Trace) {
            log::trace!(
                "{} {} {} c:{:?} c:{:?}",
                verdict,
                decode_kmer64(alleles[0].0, k as u8),
                decode_kmer64(alleles[1].0, k as u8),
                alleles[0].1,
                alleles[1].1
            );
        }
    };
    let n = alleles[0].1[0] + alleles[0].1[1];
    let succ = alleles[1].1[0] + alleles[1].1[1];
    let cond1 = twin_graph::binomial_test(n as u64, succ as u64, 0.025) > 0.05;
    let cond2 = k < 5 && twin_graph::binomial_test(n as u64, succ as u64, 0.050) > 0.05;
    if cond1 || cond2 {
        trace("NOT SNPMER BINOMIAL");
        return None;
    }

    let [a, c] = alleles[0].1;
    let [b, d] = alleles[1].1;
    let contingency_table = [a.max(c), b.max(d), c.min(a), d.min(b)];
    if contingency_table.contains(&0) {
        return None;
    }
    let p_value = fishers_exact(&contingency_table).unwrap().two_tail_pvalue;
    let odds = (contingency_table[0] as f64 * contingency_table[3] as f64)
        / (contingency_table[1] as f64 * contingency_table[2] as f64);
    if p_value > 0.005 || (odds < 1.5 && odds > 1. / 1.5) {
        trace("SNPMER");
        let (masked, mid1) = split_kmer(alleles[0].0, k);
        let (_, mid2) = split_kmer(alleles[1].0, k);
        Some(SnpmerInfo {
            split_kmer: masked,
            mid_bases: [mid1, mid2],
            counts: [n, succ],
        })
    } else {
        trace("NOT SNPMER");
        None
    }
}

pub fn get_snpmers(big_kmer_map: Vec<(Kmer64, [u32; 2])>, k: usize, args: &Cli) -> KmerGlobalInfo {
    log::debug!(
        "Number of k-mers passing thresholds: {}",
        big_kmer_map.len()
    );
    let mut new_map_counts_bases: FxHashMap<Kmer64, CountsAndBases> = FxHashMap::default();
    let mut kmer_counts = vec![];
    let mut solid_kmers = HashSet::default();
    let mut high_freq_kmers = HashSet::default();
    let paths_to_files = args
        .input_files
        .iter()
        .map(|x| std::fs::canonicalize(Path::new(x).to_path_buf()).unwrap())
        .collect::<Vec<_>>();

    for pair in big_kmer_map.iter() {
        let counts = pair.1;
        kmer_counts.push(counts[0] + counts[1]);
    }

    kmer_counts.par_sort_unstable();
    if kmer_counts.len() == 0 {
        log::error!("No k-mers found. Exiting.");
        std::process::exit(1);
    }
    let high_freq_thresh =
        kmer_counts[kmer_counts.len() - (kmer_counts.len() / 100000) - 1].max(100);
    log::debug!("High frequency k-mer threshold: {}", high_freq_thresh);
    drop(kmer_counts);

    log::info!("Finding snpmers...");
    //Should be able to parallelize this, TODO
    for pair in big_kmer_map.into_iter() {
        let kmer = pair.0;
        let (split_kmer, mid_base) = split_kmer(kmer, k);
        let counts = pair.1;
        if counts[0] > 0 && counts[1] > 0 {
            let count = counts[0] + counts[1];
            if count < high_freq_thresh {
                solid_kmers.insert(Kmer48::from_u64(kmer));
                let v = new_map_counts_bases
                    .entry(split_kmer)
                    .or_insert(CountsAndBases {
                        counts: SmallVec::new(),
                        bases: SmallVec::new(),
                    });
                v.counts.push(counts);
                v.bases.push(mid_base);
            } else {
                high_freq_kmers.insert(Kmer48::from_u64(kmer));
            }
        }
    }

    utils::log_memory_usage(false, "Memory usage during snpmer detection");

    if args.no_snpmers {
        log::info!("Skipping snpmer detection.");
        return KmerGlobalInfo {
            snpmer_info: vec![],
            solid_kmers: solid_kmers,
            high_freq_kmers: high_freq_kmers,
            use_solid_kmers: USE_SOLID_KMERS,
            high_freq_thresh: high_freq_thresh as f64,
            read_files: paths_to_files,
        };
    }

    let potential_snps = Mutex::new(0);
    let snpmers = Mutex::new(vec![]);
    new_map_counts_bases
        .into_par_iter()
        .for_each(|(split_kmer, c_and_b)| {
            let mut counts = c_and_b.counts;
            let bases = c_and_b.bases;
            if counts.len() > 1 {
                counts.sort_unstable_by(|a, b| (b[0] + b[1]).cmp(&(a[0] + a[1])));

                //Errors are differentiated because they will have > 2 alleles
                //and the smallest alleles will have a low count.
                let n = counts[0][0] + counts[0][1];
                let succ = counts[1][0] + counts[1][1];
                let right_p_val_thresh1 = twin_graph::binomial_test(n as u64, succ as u64, 0.025);
                let right_p_val_thresh2 = twin_graph::binomial_test(n as u64, succ as u64, 0.050);
                let cond1 = right_p_val_thresh1 > 0.05;
                let cond2 = right_p_val_thresh2 > 0.05 && k < 5;
                if cond1 || cond2 {
                    if log::log_enabled!(log::Level::Trace) {
                        let mid_bases = bases;
                        let snpmer1 = split_kmer as u64 | ((mid_bases[0] as u64) << (k - 1));
                        let snpmer2 = split_kmer as u64 | ((mid_bases[1] as u64) << (k - 1));
                        log::trace!(
                            "NOT SNPMER BINOMIAL {} {} c:{:?} c:{:?}",
                            decode_kmer64(snpmer1, k as u8),
                            decode_kmer64(snpmer2, k as u8),
                            counts[0],
                            counts[1]
                        );
                    }
                    return;
                }

                //Add pseudocount... especially when all reads are
                //already in forward strand (happens when debugging or manipulation via samtools)
                let a = counts[0][0];
                let b = counts[1][0];
                let c = counts[0][1];
                let d = counts[1][1];
                let contingency_table = [a.max(c), b.max(d), c.min(a), d.min(b)];
                let p_value = fishers_exact(&contingency_table).unwrap().two_tail_pvalue;
                let odds;
                if contingency_table[0] == 0
                    || contingency_table[1] == 0
                    || contingency_table[2] == 0
                    || contingency_table[3] == 0
                {
                    odds = 0.0;
                } else {
                    odds = (contingency_table[0] as f64 * contingency_table[3] as f64)
                        / (contingency_table[1] as f64 * contingency_table[2] as f64);
                }

                if odds == 0. {
                    return;
                }

                //Is snpmer
                if p_value > 0.005 || (odds < 1.5 && odds > 1. / 1.5) {
                    let mid_bases = bases;
                    let snpmer = SnpmerInfo {
                        split_kmer: split_kmer,
                        mid_bases: [mid_bases[0], mid_bases[1]],
                        counts: [counts[0][0] + counts[0][1], counts[1][0] + counts[1][1]],
                    };
                    snpmers.lock().unwrap().push(snpmer);

                    let snpmer1 = split_kmer as u64 | ((mid_bases[0] as u64) << (k - 1));
                    let snpmer2 = split_kmer as u64 | ((mid_bases[1] as u64) << (k - 1));
                    log::trace!(
                        "{} c:{:?} {} c:{:?}, p:{}, odds:{}",
                        decode_kmer64(snpmer1, k as u8),
                        counts[0],
                        decode_kmer64(snpmer2, k as u8),
                        counts[1],
                        p_value,
                        odds
                    );
                    *potential_snps.lock().unwrap() += 1;
                } else {
                    log::trace!(
                        "NOT SNPMER c:{:?} c:{:?}, p:{}, odds:{}",
                        counts[0],
                        counts[1],
                        p_value,
                        odds
                    );
                }
            }
        });

    let mut snpmers = snpmers.into_inner().unwrap();
    snpmers.sort();
    solid_kmers.shrink_to_fit();
    log::debug!(
        "Number of snpmers: {}. ",
        potential_snps.into_inner().unwrap()
    );
    log::debug!("Number of solid k-mers: {}.", solid_kmers.len());
    return KmerGlobalInfo {
        snpmer_info: snpmers,
        solid_kmers: solid_kmers,
        high_freq_kmers: high_freq_kmers,
        use_solid_kmers: USE_SOLID_KMERS,
        high_freq_thresh: high_freq_thresh as f64,
        read_files: paths_to_files,
    };
}

pub fn parse_unitigs_into_table(cuttlefish_file: &str) -> (FxHashMap<u64, u32>, Vec<Vec<u8>>) {
    let mut kmer_to_unitig_count: FxHashMap<u64, u32> = FxHashMap::default();
    let mut reader = needletail::parse_fastx_file(cuttlefish_file).expect("valid path");
    let mut count = 0;
    let mut unitig_vec = vec![];
    while let Some(record) = reader.next() {
        let rec = record.expect("Error reading record");
        let seq = rec.seq();
        let mut kmers = vec![];
        seeding::fmh_seeds(&seq, &mut kmers, 10, 27);
        if kmers.len() > 0 {
            for kmer in kmers {
                kmer_to_unitig_count.entry(kmer).or_insert(count);
            }
            unitig_vec.push(seq.to_vec());
        }
        count += 1;
    }
    return (kmer_to_unitig_count, unitig_vec);
}
