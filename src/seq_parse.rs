//! Exact, in-memory split k-mer counting.
//!
//! K-mers seen once, or on one strand only, are most of the distinct k-mers of a dataset and
//! are useless for SNPmer detection, so the reads are read twice: the first time a
//! [`SeenFilter`] finds the k-mers that may reach the count thresholds, the second time those are
//! counted exactly. The thresholds are then applied to the exact counts, so the filter's
//! false positives (and thus its size) only affect memory, never the result.
//!
//! For large datasets the k-mers are split into groups that are counted one after another,
//! each with its own two passes over the reads. A k-mer belongs to exactly one group, chosen by
//! the k-mer without its middle base, so every count is complete and all alleles of a
//! potential SNPmer are in the same group.

use crate::cli::Cli;
use crate::constants::{MIN_SPLIT_KMER_COUNT_PER_STRAND, MIN_SPLIT_KMER_COUNT_TOTAL};
use crate::count_table::SplitKmerCountTable;
use crate::kmer_comp::retrieve_masked_kmer;
use crate::minimizer_index::prefetch;
use crate::seeding;
use crate::utils::*;
use crossbeam_channel::bounded;
use std::io::{BufReader, Read};
use std::path::Path;
use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};
use std::thread;

/// Bit 63 of a k-mer from `split_kmer_mid`: the read has the canonical strand.
const STRAND_BIT: u64 = 1 << 63;
/// The k-mers of a group are divided over this many independently locked shards.
const NUM_SHARDS: usize = 256;
/// K-mers a thread collects per shard before it takes the shard's lock.
const SHARD_BUFFER_LEN: usize = 2048;
const PREFETCH_DISTANCE: usize = 12;
/// Bases of reads handed to a worker at a time.
const READ_BATCH_BASES: usize = 1 << 20;
/// Aim for at most this many bases per k-mer group.
const BASES_PER_GROUP: f64 = 25e9;
/// Compressed bytes read to estimate how many bases the input holds.
const SAMPLE_BYTES: u64 = 16 << 20;
const BLOOM_MIN_GBYTES: f64 = 0.25;

#[inline]
pub fn quickhash(kmer: u64) -> u64 {
    return seeding::mm_hash64(kmer);
}

/// Whether a split k-mer with `[reverse count, forward count]` is kept for SNPmer detection.
#[inline]
pub fn split_kmer_passes_count_thresholds(counts: [u32; 2]) -> bool {
    counts[0] >= MIN_SPLIT_KMER_COUNT_PER_STRAND
        && counts[1] >= MIN_SPLIT_KMER_COUNT_PER_STRAND
        && counts[0].saturating_add(counts[1]) >= MIN_SPLIT_KMER_COUNT_TOTAL
}

/// Blocked bloom filter that remembers, per k-mer, on which strands it was seen and whether it
/// was seen twice. All bits of a k-mer are in one cache line.
struct SeenFilter {
    blocks: Vec<Block>,
}

#[derive(Clone, Copy)]
#[repr(align(64))]
struct Block([u64; 8]);

impl SeenFilter {
    fn new(bytes: usize) -> Self {
        SeenFilter {
            blocks: vec![Block([0; 8]); (bytes / 64).max(1)],
        }
    }

    #[inline]
    fn block_index(&self, hash: u64) -> usize {
        ((hash as u32 as u64 * self.blocks.len() as u64) >> 32) as usize
    }

    #[inline]
    fn prefetch(&self, hash: u64) {
        prefetch(&self.blocks, self.block_index(hash));
    }

    /// Records an occurrence on `strand` (0 or 1) and returns whether the k-mer may now meet
    /// the count thresholds: seen on both strands, and at least three times. With
    /// `aggressive`, it must have been seen on this strand before instead of three times.
    #[inline]
    fn insert(&mut self, hash: u64, strand: usize, aggressive: bool) -> bool {
        // Three bits for each of: seen on strand 0, seen on strand 1, seen twice.
        const PROPERTY_MASK: u64 = (1 << 27) - 1;
        let i = self.block_index(hash);
        let block = &mut self.blocks[i].0;
        let bits = hash.wrapping_mul(0x9E37_79B9_7F4A_7C15);
        let bits = [
            bits >> 37,
            bits >> 10 & PROPERTY_MASK,
            (hash ^ bits >> 7).wrapping_mul(0xD6E8_FEB8_6659_FD93) >> 37,
        ];
        let mut test_and_set = |property: usize, set: bool| {
            let mut present = true;
            for shift in [0, 9, 18] {
                let bit = (bits[property] >> shift) & 511;
                let word = &mut block[(bit >> 6) as usize];
                present &= *word >> (bit & 63) & 1 == 1;
                *word |= (set as u64) << (bit & 63);
            }
            present
        };
        let seen_other = test_and_set(1 - strand, false);
        let seen_same = test_and_set(strand, true);
        if aggressive {
            return seen_other && seen_same;
        }
        let seen_twice = test_and_set(2, seen_other || seen_same);
        seen_other && seen_twice
    }
}

/// One of `n` groups of k-mers. The middle base does not affect the group.
#[derive(Clone, Copy)]
struct KmerGroup {
    index: usize,
    n: usize,
    k: usize,
}

impl KmerGroup {
    #[inline]
    fn contains(&self, kmer: u64) -> bool {
        // The low bits of the hash; shards use the high bits of a hash of the whole k-mer.
        self.n == 1
            || (quickhash(retrieve_masked_kmer(kmer, self.k)) as u32 as u64 * self.n as u64) >> 32
                == self.index as u64
    }
}

/// Reads all input files and calls `f(shard, k-mers)` from `threads` threads with batches of
/// the split k-mers in `group`, tagged with their strand in bit 63.
fn for_each_kmer_batch(
    args: &Cli,
    threads: usize,
    group: KmerGroup,
    message: &str,
    f: impl Fn(usize, &[u64]) + Sync,
) -> Vec<usize> {
    type ReadBatch = Vec<(Vec<u8>, Option<Vec<u8>>)>;
    let (tx, rx) = bounded::<ReadBatch>(threads * 2);
    let read_lengths = Mutex::new(vec![]);
    let counter = AtomicUsize::new(0);
    thread::scope(|scope| {
        scope.spawn(move || {
            let mut batch = vec![];
            let mut batch_bases = 0;
            for fq_file in args.input_files.iter() {
                let bufreader = BufReader::new(std::fs::File::open(fq_file).expect("valid path"));
                let mut reader = needletail::parse_fastx_reader(bufreader).expect("valid path");
                while let Some(record) = reader.next() {
                    let rec = record.expect("Error reading record");
                    let seq = rec.seq().to_vec();
                    batch_bases += seq.len();
                    batch.push((seq, rec.qual().map(Vec::from)));
                    if batch_bases >= READ_BATCH_BASES {
                        tx.send(std::mem::take(&mut batch)).unwrap();
                        batch_bases = 0;
                    }
                }
            }
            tx.send(batch).unwrap();
            log::debug!("Finished reading all reads.");
        });

        for _ in 0..threads.max(1) {
            let rx = rx.clone();
            let (f, read_lengths, counter) = (&f, &read_lengths, &counter);
            scope.spawn(move || {
                let mut kmers = vec![];
                let mut buffers = vec![Vec::with_capacity(SHARD_BUFFER_LEN); NUM_SHARDS];
                let mut lengths = vec![];
                for batch in rx {
                    for (seq, qualities) in batch {
                        lengths.push(seq.len());
                        seeding::split_kmer_mid(&seq, qualities.as_deref(), group.k, &mut kmers);
                        for &tagged in kmers.iter() {
                            let kmer = tagged & !STRAND_BIT;
                            if !group.contains(kmer) {
                                continue;
                            }
                            let shard = (quickhash(kmer) >> 32) as usize % NUM_SHARDS;
                            buffers[shard].push(tagged);
                            if buffers[shard].len() == SHARD_BUFFER_LEN {
                                f(shard, &buffers[shard]);
                                buffers[shard].clear();
                            }
                        }
                        let n = counter.fetch_add(1, Ordering::Relaxed) + 1;
                        if n % 100_000 == 0 {
                            log::info!("{}: processed {} reads.", message, n);
                        }
                    }
                }
                for (shard, buffer) in buffers.iter().enumerate() {
                    if !buffer.is_empty() {
                        f(shard, buffer);
                    }
                }
                read_lengths.lock().unwrap().append(&mut lengths);
            });
        }
        drop(rx);
    });
    read_lengths.into_inner().unwrap()
}

/// How the k-mers of the input will be counted.
pub struct CountingPlan {
    /// Groups of k-mers, counted one after another.
    pub num_groups: usize,
    /// Size of the filter for one group; 0 counts every k-mer without filtering.
    filter_gbytes: f64,
}

impl CountingPlan {
    pub fn new(args: &Cli) -> Self {
        let bases = estimate_bases(args);
        let num_groups = match args.kmer_groups {
            0 => (bases / BASES_PER_GROUP).ceil().clamp(1., 64.) as usize,
            n => n,
        };
        // 4 bits per base; the filter's size never changes the result.
        let filter_gbytes = args.bloom_filter_size.unwrap_or_else(|| {
            let gbytes = (bases / 2e9 / num_groups as f64).clamp(BLOOM_MIN_GBYTES, 200.);
            log::info!("Using automatic bloom filter size: {:.2} Gbytes", gbytes);
            gbytes
        });
        if num_groups > 1 {
            log::info!(
                "Input has an estimated {:.1} Gbp; counting k-mers in {} groups to save memory.",
                bases / 1e9,
                num_groups
            );
        }
        CountingPlan {
            num_groups,
            filter_gbytes,
        }
    }
}

/// Counts the bytes read through it.
struct CountingReader<R> {
    inner: R,
    bytes: Arc<AtomicU64>,
}

impl<R: Read> Read for CountingReader<R> {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        let n = self.inner.read(buf)?;
        self.bytes.fetch_add(n as u64, Ordering::Relaxed);
        Ok(n)
    }
}

/// Estimates the number of input bases from the file sizes and the bases per (possibly
/// compressed) byte at the start of each file.
fn estimate_bases(args: &Cli) -> f64 {
    let mut total = 0.;
    for fq_file in args.input_files.iter() {
        // Fail if file can not be read
        let Ok(metadata) = Path::new(fq_file).metadata() else {
            log::error!(
                "Unable to read file: {}. Please check the file path and permissions.",
                fq_file
            );
            std::process::exit(1);
        };
        let bytes = Arc::new(AtomicU64::new(0));
        let reader = CountingReader {
            inner: std::fs::File::open(fq_file).expect("valid path"),
            bytes: Arc::clone(&bytes),
        };
        let mut bases = 0;
        // An unreadable (e.g. empty) file is reported when the reads are counted.
        if let Ok(mut records) = needletail::parse_fastx_reader(reader) {
            while bytes.load(Ordering::Relaxed) < SAMPLE_BYTES {
                match records.next() {
                    Some(Ok(record)) => bases += record.num_bases(),
                    _ => break,
                }
            }
        }
        let sampled = bytes.load(Ordering::Relaxed).max(1);
        let estimate = bases as f64 * (metadata.len() as f64 / sampled as f64).max(1.);
        log::debug!(
            "File: {}, size (Gbytes): {}, estimated Gbp: {:.3}",
            fq_file,
            metadata.len() as f64 / 1e9,
            estimate / 1e9
        );
        total += estimate;
    }
    total
}

/// Counts the split k-mers of group `group` of `plan` and returns those passing the count
/// thresholds as `(canonical k-mer, [reverse count, forward count])`, in no particular order.
/// `--kmc` does the same through `kmc::split_kmers_via_disk_count`.
pub fn count_split_kmers(
    k: usize,
    threads: usize,
    args: &Cli,
    plan: &CountingPlan,
    group: usize,
) -> Vec<(u64, [u32; 2])> {
    // The count table packs k-mers into 46 bits.
    if 2 * k as u64 > 64 - crate::count_table::MAX_KMER.leading_zeros() as u64 {
        log::error!("K-mer size {} is too large; it must be at most 23.", k);
        std::process::exit(1);
    }
    let kmer_group = KmerGroup {
        index: group,
        n: plan.num_groups,
        k,
    };
    let label = |round: usize| match plan.num_groups {
        1 => format!("Round {}", round),
        n => format!("Group {}/{}, round {}", group + 1, n, round),
    };
    let mut tables: Vec<Mutex<SplitKmerCountTable>> = (0..NUM_SHARDS)
        .map(|_| Mutex::new(SplitKmerCountTable::new()))
        .collect();

    let use_filter = plan.filter_gbytes > 0.;
    if use_filter {
        let start = std::time::Instant::now();
        let shard_bytes = (plan.filter_gbytes * 1e9) as usize / NUM_SHARDS;
        let shards: Vec<Mutex<(SeenFilter, SplitKmerCountTable)>> = tables
            .into_iter()
            .map(|t| Mutex::new((SeenFilter::new(shard_bytes), t.into_inner().unwrap())))
            .collect();
        let read_lengths =
            for_each_kmer_batch(args, threads, kmer_group, &label(1), |shard, kmers| {
                let mut shard = shards[shard].lock().unwrap();
                let (filter, table) = &mut *shard;
                for (i, &tagged) in kmers.iter().enumerate() {
                    if let Some(&next) = kmers.get(i + PREFETCH_DISTANCE) {
                        filter.prefetch(quickhash(next & !STRAND_BIT));
                    }
                    let kmer = tagged & !STRAND_BIT;
                    let strand = (tagged >> 63) as usize;
                    if filter.insert(quickhash(kmer), strand, args.aggressive_bloom) {
                        table.insert_zero(kmer);
                    }
                }
            });
        log::info!(
            "Finished with bloom filter processing in {:?}. Round 2 - Start k-mer counting...",
            start.elapsed()
        );
        log_memory_usage(true, "Memory usage after bloom filter processing");
        tables = shards
            .into_iter()
            .map(|s| Mutex::new(s.into_inner().unwrap().1))
            .collect();
        if group == 0 {
            log::info!(
                "Read lengths - {}",
                get_nx_from_vec(&read_lengths, &[10, 50, 90])
            );
            log::info!(
                "Total bases - {} million bp",
                (read_lengths.iter().sum::<usize>() as f64 / 1_000_000.).round()
            );
        }
    }

    let start = std::time::Instant::now();
    for_each_kmer_batch(args, threads, kmer_group, &label(2), |shard, kmers| {
        let mut table = tables[shard].lock().unwrap();
        for (i, &tagged) in kmers.iter().enumerate() {
            if let Some(&next) = kmers.get(i + PREFETCH_DISTANCE) {
                table.prefetch(next & !STRAND_BIT);
            }
            let kmer = tagged & !STRAND_BIT;
            let strand = (tagged >> 63) as usize;
            if use_filter {
                table.increment_if_present(kmer, strand);
            } else {
                table.increment(kmer, strand);
            }
        }
    });
    let tables: Vec<SplitKmerCountTable> =
        tables.into_iter().map(|t| t.into_inner().unwrap()).collect();
    let map_size_raw = tables.iter().map(|x| x.len()).sum::<usize>();
    log::info!(
        "Finished with k-mer counting in {:?}. Total kmers after bloom filter: {}",
        start.elapsed(),
        map_size_raw
    );
    log_memory_usage(
        true,
        "Memory usage after second round of k-mer counting processing",
    );
    log::debug!(
        "Split k-mer count tables: {:.2} GB of slots for {} k-mers",
        tables.iter().map(|m| m.slot_bytes()).sum::<usize>() as f64 / 1e9,
        map_size_raw
    );

    // Size the output exactly, then free each table's slots as they are copied out, so the
    // tables and the (16 bytes per k-mer) output are never both fully allocated.
    let mut map_size_retain = 0;
    for table in tables.iter() {
        table.for_each(|_, counts| {
            map_size_retain += split_kmer_passes_count_thresholds(counts) as usize;
        });
    }
    let mut kept = Vec::with_capacity(map_size_retain);
    for table in tables {
        table.drain(|kmer, counts| {
            if split_kmer_passes_count_thresholds(counts) {
                kept.push((kmer, counts));
            }
        });
    }
    log::info!(
        "Removed {} kmers with counts < 1 in both strands and <= 3 multiplicity.",
        map_size_raw - map_size_retain
    );
    kept
}

/// All split k-mers of the input that pass the count thresholds, from all groups together.
pub fn read_to_split_kmers(k: usize, threads: usize, args: &Cli) -> Vec<(u64, [u32; 2])> {
    let plan = CountingPlan::new(args);
    (0..plan.num_groups)
        .flat_map(|group| count_split_kmers(k, threads, args, &plan, group))
        .collect()
}

// Intuitively I think this helps, not sure if we want to use it TODO
pub fn quality_pool(qualities: Vec<u8>) -> Vec<u8> {
    let pool_width = 5;
    let mut pool = Vec::new();
    for i in 0..qualities.len() {
        if i > pool_width / 2 && i < qualities.len() - pool_width / 2 {
            let mut min = 255;
            for j in i - pool_width / 2..i + pool_width / 2 {
                if qualities[j] < min {
                    min = qualities[j];
                }
            }
            pool.push(min);
        } else {
            pool.push(qualities[i]);
        }
    }
    return pool;
}

#[cfg(test)]
mod tests {
    use super::*;
    use fxhash::FxHashMap;

    /// Whatever the order of the occurrences, every k-mer that meets the thresholds is let
    /// through by its last occurrence at the latest.
    #[test]
    fn filter_has_no_false_negatives() {
        let mut filter = SeenFilter::new(1 << 12); // small: heavily loaded
        let mut counts: FxHashMap<u64, [u32; 2]> = FxHashMap::default();
        let mut passed: FxHashMap<u64, bool> = FxHashMap::default();
        let mut s = 3u64;
        for _ in 0..50_000 {
            s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            let (kmer, strand) = ((s >> 33) % 12_000, (s >> 62) as usize & 1);
            counts.entry(kmer).or_default()[strand] += 1;
            *passed.entry(kmer).or_default() |= filter.insert(quickhash(kmer), strand, false);
            if split_kmer_passes_count_thresholds(counts[&kmer]) {
                assert!(passed[&kmer]);
            }
        }
    }

    #[test]
    fn filter_rejects_rare_kmers() {
        let mut filter = SeenFilter::new(1 << 20);
        // Seen twice on one strand and once on each strand: neither meets the thresholds.
        let mut false_positives = 0;
        for kmer in 0..10_000u64 {
            for strand in [0, (kmer % 2) as usize] {
                false_positives += filter.insert(quickhash(kmer), strand, false) as usize;
            }
        }
        assert!(false_positives < 100, "{} false positives", false_positives);
    }

    #[test]
    fn groups_partition_kmers_and_keep_alleles_together() {
        let k = 21;
        for kmer in (0..20_000u64).map(|i| quickhash(i) & ((1 << 42) - 1)) {
            let groups: Vec<_> = (0..5)
                .filter(|&index| KmerGroup { index, n: 5, k }.contains(kmer))
                .collect();
            assert_eq!(groups.len(), 1);
            for base in 0..4u64 {
                let allele = retrieve_masked_kmer(kmer, k) | base << (k - 1);
                assert!(KmerGroup { index: groups[0], n: 5, k }.contains(allele));
            }
        }
    }
}
