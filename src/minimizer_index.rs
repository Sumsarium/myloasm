//! Compact minimizer index: k-mer -> all (read or contig, position) hits.
//!
//! A `FxHashMap<Kmer48, Vec<HitInfo>>` spends most of its memory on overhead when the bulk of
//! the k-mers occur once or twice, as in diverse metagenomes: a 24-byte `Vec` header, a
//! separate heap allocation and spare hash slots per k-mer (~75 bytes per hit), and it can
//! only be filled, filtered and freed by one thread. Here the hits lie in flat arrays sorted
//! by k-mer, which takes 9-17 bytes per hit.
//!
//! K-mers are first scrambled by an invertible 48-bit mix so that they are evenly spread. The
//! top bits choose one of `NUM_PARTS` partitions, the next bits a directory bucket holding
//! ~`KEYS_PER_BUCKET` distinct k-mers, and the remaining (at most 32) bits identify the k-mer.
//!
//! The hits of a k-mer are ordered by id, then position, and very frequent k-mers are left out
//! by the same rule as before, so lookups return exactly what the hash map returned.

use crate::mapping::HitInfo;
use crate::types::{Kmer48, TwinRead};
use fxhash::FxHashMap;
use rayon::prelude::*;
use std::sync::Mutex;

const KMER_BITS: u32 = 48;
const PART_BITS: u32 = 10;
const NUM_PARTS: usize = 1 << PART_BITS;
/// Bits of a scrambled k-mer below the partition bits.
const LOW_BITS: u32 = KMER_BITS - PART_BITS;
const KEYS_PER_BUCKET: usize = 4;
/// The directory resolves at least this many bits so that the rest fits a u32.
const MIN_DIR_BITS: u32 = LOW_BITS - 32;
/// Entries a thread collects per partition before it takes the partition's lock.
const FLUSH_LEN: usize = 256;
/// Lookups whose memory accesses are overlapped by prefetching.
const LOOKUP_BATCH: usize = 32;
/// Indices with at most this many hits are built by the calling thread alone.
const MAX_HITS_SEQUENTIAL: usize = 50_000;
/// The frequency filter only applies to indices with more distinct k-mers than this.
const MIN_KMERS_FOR_FILTER: usize = 500_000;

const MASK48: u64 = (1 << KMER_BITS) - 1;
const MUL: u64 = 0x9E37_79B9_7F4A_7C15;
const MUL_INV: u64 = inverse(MUL);

/// Inverse of an odd number modulo 2^64 (Newton's iteration doubles the correct bits).
const fn inverse(a: u64) -> u64 {
    let mut x = a;
    let mut i = 0;
    while i < 6 {
        x = x.wrapping_mul(2u64.wrapping_sub(a.wrapping_mul(x)));
        i += 1;
    }
    x
}

// `x ^= x >> 24` is its own inverse on 48 bits.
#[inline]
fn mix(kmer: u64) -> u64 {
    let mut x = kmer ^ (kmer >> 24);
    x = x.wrapping_mul(MUL) & MASK48;
    x ^= x >> 24;
    x = x.wrapping_mul(MUL) & MASK48;
    x ^ (x >> 24)
}

#[inline]
fn unmix(mixed: u64) -> u64 {
    let mut x = mixed ^ (mixed >> 24);
    x = x.wrapping_mul(MUL_INV) & MASK48;
    x ^= x >> 24;
    x = x.wrapping_mul(MUL_INV) & MASK48;
    x ^ (x >> 24)
}

#[inline]
pub(crate) fn prefetch<T>(slice: &[T], i: usize) {
    #[cfg(target_arch = "x86_64")]
    if i < slice.len() {
        // SAFETY: the address is inside `slice`, and a prefetch has no architectural effect.
        unsafe {
            use std::arch::x86_64::{_mm_prefetch, _MM_HINT_T0};
            _mm_prefetch(slice.as_ptr().add(i) as *const i8, _MM_HINT_T0);
        }
    }
    #[cfg(not(target_arch = "x86_64"))]
    let _ = (slice, i);
}

/// One hit while the index is built, packed into 14 bytes. From the highest bit: scrambled
/// k-mer (48), id (31), position (32), strand (1), so numeric order is the final hit order.
#[derive(Clone, Copy)]
struct Entry([u8; 14]);

impl Entry {
    #[inline]
    fn new(mixed: u64, id: u32, pos: u32, strand: bool) -> Self {
        let v = (mixed as u128) << 64 | (id as u128) << 33 | (pos as u128) << 1 | strand as u128;
        let b = v.to_le_bytes();
        let mut packed = [0; 14];
        packed.copy_from_slice(&b[..14]);
        Entry(packed)
    }

    #[inline]
    fn value(&self) -> u128 {
        let mut b = [0u8; 16];
        b[..14].copy_from_slice(&self.0);
        u128::from_le_bytes(b)
    }

    #[inline]
    fn mixed(&self) -> u64 {
        (self.value() >> 64) as u64
    }

    #[inline]
    fn hit(&self) -> HitInfo {
        let v = self.value() as u64;
        HitInfo {
            contig_id_strand: ((v & 1) as u32) << 31 | (v >> 33) as u32,
            position: (v >> 1) as u32,
        }
    }
}

/// A distinct k-mer (its lowest bits) and where its hits start. They end where the next
/// slot's hits start; a sentinel slot closes the array.
#[derive(Clone, Copy)]
struct Slot {
    rem: u32,
    start: u32,
}

#[derive(Default)]
struct Partition {
    /// Bits of a k-mer that `Slot::rem` holds.
    rem_bits: u32,
    /// `dir[b]..dir[b + 1]` are the slots of bucket `b`. Empty if the partition is empty.
    dir: Vec<u32>,
    slots: Vec<Slot>,
    hits: Vec<HitInfo>,
}

impl Partition {
    /// `entries` must be sorted; `keep(k-mer, count)` decides which k-mers are indexed.
    fn new(entries: &[Entry], keep: impl Fn(u64, usize) -> bool) -> Self {
        let runs = || {
            entries
                .chunk_by(|a, b| a.mixed() == b.mixed())
                .filter(|run| keep(unmix(run[0].mixed()), run.len()))
        };
        let (n_kmers, n_hits) = runs().fold((0, 0), |(k, h), run| (k + 1, h + run.len()));
        if n_kmers == 0 {
            return Partition::default();
        }
        assert!(n_hits < u32::MAX as usize, "minimizer index partition too large");

        let dir_bits = (n_kmers / KEYS_PER_BUCKET)
            .max(1)
            .ilog2()
            .clamp(MIN_DIR_BITS, LOW_BITS - 1);
        let rem_bits = LOW_BITS - dir_bits;
        let mut dir = vec![0u32; (1 << dir_bits) + 1];
        let mut slots = Vec::with_capacity(n_kmers + 1);
        let mut hits = Vec::with_capacity(n_hits);
        for run in runs() {
            let low = run[0].mixed() & ((1 << LOW_BITS) - 1);
            dir[(low >> rem_bits) as usize + 1] += 1;
            slots.push(Slot {
                rem: (low & ((1 << rem_bits) - 1)) as u32,
                start: hits.len() as u32,
            });
            hits.extend(run.iter().map(Entry::hit));
        }
        slots.push(Slot {
            rem: 0,
            start: hits.len() as u32,
        });
        for b in 1..dir.len() {
            dir[b] += dir[b - 1];
        }
        Partition {
            rem_bits,
            dir,
            slots,
            hits,
        }
    }

    #[inline]
    fn bucket(&self, low: u64) -> usize {
        (low >> self.rem_bits) as usize
    }

    #[inline]
    fn hits(&self, low: u64) -> &[HitInfo] {
        if self.dir.is_empty() {
            return &[];
        }
        let b = self.bucket(low);
        let rem = (low & ((1 << self.rem_bits) - 1)) as u32;
        for i in self.dir[b] as usize..self.dir[b + 1] as usize {
            if self.slots[i].rem == rem {
                return &self.hits[self.slots[i].start as usize..self.slots[i + 1].start as usize];
            }
        }
        &[]
    }
}

pub struct MinimizerIndex {
    parts: Vec<Partition>,
}

impl MinimizerIndex {
    /// Indexes the minimizers of `reads`, given as `(id, read)` in any order.
    ///
    /// When there are more than 500,000 distinct k-mers, those at least as frequent as the
    /// (n / 100,000 + 1)-th most frequent one are left out. `filter_groups` > 1 applies this
    /// separately to the k-mers of each residue class modulo `filter_groups`.
    pub fn build(reads: &[(usize, &TwinRead)], filter_groups: usize) -> Self {
        // Ids share a u32 with the strand flag in `HitInfo`.
        assert!(
            reads.iter().all(|&(id, _)| id < 1 << 31),
            "sequence id does not fit the minimizer index"
        );

        let num_hits: usize = reads
            .par_iter()
            .with_min_len(1024)
            .map(|(_, read)| read.minimizer_positions().len())
            .sum();
        if num_hits <= MAX_HITS_SEQUENTIAL {
            return Self::build_sequential(reads, num_hits);
        }

        // Count first, so that every partition is allocated once with its exact size.
        let chunk_len = (reads.len() / (rayon::current_num_threads() * 16)).clamp(1, 4096);
        let counts = reads
            .par_chunks(chunk_len)
            .map(|chunk| {
                let mut counts = vec![0usize; NUM_PARTS];
                for (_, read) in chunk {
                    for (_, mini) in read.minimizers_vec_strand() {
                        counts[(mix(mini.kmer().to_u64()) >> LOW_BITS) as usize] += 1;
                    }
                }
                counts
            })
            .reduce(
                || vec![0usize; NUM_PARTS],
                |mut a, b| {
                    a.iter_mut().zip(b).for_each(|(x, y)| *x += y);
                    a
                },
            );

        let parts: Vec<Mutex<Vec<Entry>>> = counts
            .iter()
            .map(|&n| Mutex::new(Vec::with_capacity(n)))
            .collect();
        reads.par_chunks(chunk_len).for_each_init(
            || vec![Vec::with_capacity(FLUSH_LEN); NUM_PARTS],
            |buffers: &mut Vec<Vec<Entry>>, chunk| {
                for &(id, read) in chunk {
                    for (pos, mini) in read.minimizers_vec_strand() {
                        let mixed = mix(mini.kmer().to_u64());
                        let p = (mixed >> LOW_BITS) as usize;
                        buffers[p].push(Entry::new(mixed, id as u32, pos, mini.strand()));
                        if buffers[p].len() == FLUSH_LEN {
                            parts[p].lock().unwrap().append(&mut buffers[p]);
                        }
                    }
                }
                for (buffer, part) in buffers.iter_mut().zip(parts.iter()) {
                    if !buffer.is_empty() {
                        part.lock().unwrap().append(buffer);
                    }
                }
            },
        );
        let mut parts: Vec<Vec<Entry>> =
            parts.into_iter().map(|p| p.into_inner().unwrap()).collect();

        // Sort, and collect per filter group how many k-mers have each hit count.
        let groups = filter_groups.max(1);
        let group_of = |kmer: u64| (kmer % groups as u64) as usize;
        let count_freqs = parts
            .par_iter_mut()
            .map(|entries| {
                entries.sort_unstable_by_key(Entry::value);
                let mut freqs = vec![FxHashMap::<usize, usize>::default(); groups];
                for run in entries.chunk_by(|a, b| a.mixed() == b.mixed()) {
                    let group = group_of(unmix(run[0].mixed()));
                    *freqs[group].entry(run.len()).or_insert(0) += 1;
                }
                freqs
            })
            .reduce(
                || vec![FxHashMap::default(); groups],
                |mut a, b| {
                    for (x, y) in a.iter_mut().zip(b) {
                        for (count, n) in y {
                            *x.entry(count).or_insert(0) += n;
                        }
                    }
                    a
                },
            );
        let max_counts: Vec<usize> = count_freqs.into_iter().map(exclusive_max_count).collect();

        let parts = parts
            .par_iter_mut()
            .map(|entries| {
                let entries = std::mem::take(entries); // freed once its partition is built
                Partition::new(&entries, |kmer, count| count < max_counts[group_of(kmer)])
            })
            .collect();
        MinimizerIndex { parts }
    }

    /// For few reads, where setting up all partitions for all threads would dominate. The
    /// frequency filter never applies to so few k-mers.
    fn build_sequential(reads: &[(usize, &TwinRead)], num_hits: usize) -> Self {
        const _: () = assert!(MAX_HITS_SEQUENTIAL <= MIN_KMERS_FOR_FILTER);
        let mut entries = Vec::with_capacity(num_hits);
        for &(id, read) in reads {
            for (pos, mini) in read.minimizers_vec_strand() {
                let mixed = mix(mini.kmer().to_u64());
                entries.push(Entry::new(mixed, id as u32, pos, mini.strand()));
            }
        }
        entries.sort_unstable_by_key(Entry::value);
        let mut parts: Vec<Partition> = (0..NUM_PARTS).map(|_| Partition::default()).collect();
        let part_of = |entry: &Entry| (entry.mixed() >> LOW_BITS) as usize;
        for part_entries in entries.chunk_by(|a, b| part_of(a) == part_of(b)) {
            parts[part_of(&part_entries[0])] = Partition::new(part_entries, |_, _| true);
        }
        MinimizerIndex { parts }
    }

    /// Heap bytes of the index.
    pub fn bytes(&self) -> usize {
        self.parts
            .iter()
            .map(|p| p.dir.capacity() * 4 + (p.slots.capacity() + p.hits.capacity()) * 8)
            .sum()
    }

    /// The hits of `kmer`, ordered by id and position; empty if it is not indexed.
    #[inline]
    pub fn get(&self, kmer: Kmer48) -> &[HitInfo] {
        let mixed = mix(kmer.to_u64());
        self.parts[(mixed >> LOW_BITS) as usize].hits(mixed & ((1 << LOW_BITS) - 1))
    }

    /// Calls `f(i, hits)` for every item with hits, in order. The same as `get` one by one, but
    /// the cache misses of neighbouring lookups overlap.
    pub fn for_each_hits<'a, T>(
        &'a self,
        items: &[T],
        kmer: impl Fn(&T) -> Kmer48,
        mut f: impl FnMut(&T, &'a [HitInfo]),
    ) {
        let mut mixed = [0u64; LOOKUP_BATCH];
        let mut found: [&[HitInfo]; LOOKUP_BATCH] = [&[]; LOOKUP_BATCH];
        let locate = |m: u64| {
            let part = &self.parts[(m >> LOW_BITS) as usize];
            (part, m & ((1 << LOW_BITS) - 1))
        };
        for batch in items.chunks(LOOKUP_BATCH) {
            for (m, item) in mixed.iter_mut().zip(batch) {
                *m = mix(kmer(item).to_u64());
                let (part, low) = locate(*m);
                prefetch(&part.dir, part.bucket(low));
            }
            for &m in &mixed[..batch.len()] {
                let (part, low) = locate(m);
                if let Some(&first) = part.dir.get(part.bucket(low)) {
                    prefetch(&part.slots, first as usize);
                }
            }
            for (hits, &m) in found.iter_mut().zip(&mixed[..batch.len()]) {
                let (part, low) = locate(m);
                *hits = part.hits(low);
                prefetch(hits, 0);
            }
            for (item, hits) in batch.iter().zip(found) {
                if !hits.is_empty() {
                    f(item, hits);
                }
            }
        }
    }
}

/// K-mers with this many hits or more are left out, given how many k-mers have each count.
fn exclusive_max_count(freqs: FxHashMap<usize, usize>) -> usize {
    let n_kmers: usize = freqs.values().sum();
    if n_kmers <= MIN_KMERS_FOR_FILTER {
        return usize::MAX;
    }
    let mut freqs: Vec<(usize, usize)> = freqs.into_iter().collect();
    freqs.sort_unstable_by(|a, b| b.cmp(a));
    let rank = n_kmers / 100_000;
    let mut seen = 0;
    for (count, n) in freqs {
        seen += n;
        if seen > rank {
            return count;
        }
    }
    unreachable!()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn lcg(state: &mut u64) -> u64 {
        *state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        *state >> 16
    }

    #[test]
    fn mix_is_invertible() {
        let mut s = 1;
        for kmer in (0..100_000)
            .map(|_| lcg(&mut s) & MASK48)
            .chain([0, 1, MASK48])
        {
            assert!(mix(kmer) <= MASK48);
            assert_eq!(unmix(mix(kmer)), kmer);
        }
    }

    #[test]
    fn entry_round_trip_and_order() {
        let e = Entry::new(MASK48, (1 << 31) - 1, u32::MAX, true);
        assert_eq!(e.mixed(), MASK48);
        assert_eq!(e.hit().contig_id_strand, u32::MAX);
        assert_eq!(e.hit().position, u32::MAX);
        // id before position, position before strand
        let v = |id, pos, strand| Entry::new(5, id, pos, strand).value();
        assert!(v(1, 9, true) < v(2, 0, false));
        assert!(v(1, 3, true) < v(1, 4, false));
    }

    #[test]
    fn partition_matches_hashmap() {
        for n_kmers in [1u64, 50, 30_000] {
            let mut s = n_kmers;
            let mut reference: FxHashMap<u64, Vec<(u32, u32)>> = FxHashMap::default();
            let mut entries = vec![];
            for i in 0..n_kmers as u32 * 3 {
                let r = lcg(&mut s) % n_kmers;
                let mixed = mix(r * r * 7) & ((1 << LOW_BITS) - 1); // partition 0
                entries.push(Entry::new(mixed, i / 100, i % 100, i % 3 == 0));
                let hit = ((i % 3 == 0) as u32) << 31 | (i / 100);
                reference.entry(mixed).or_default().push((hit, i % 100));
            }
            entries.reverse();
            entries.sort_unstable_by_key(Entry::value);
            let part = Partition::new(&entries, |_, count| count < 6);
            for (mixed, expected) in reference.iter() {
                let got: Vec<_> = part
                    .hits(*mixed)
                    .iter()
                    .map(|h| (h.contig_id_strand, h.position))
                    .collect();
                if expected.len() < 6 {
                    assert_eq!(&got, expected);
                } else {
                    assert!(got.is_empty());
                }
            }
            for _ in 0..10_000 {
                let low = lcg(&mut s) & ((1 << LOW_BITS) - 1);
                assert_eq!(part.hits(low).is_empty(), !reference.get(&low).is_some_and(|v| v.len() < 6));
            }
        }
    }

    #[test]
    fn frequency_cutoff() {
        // Below the size limit nothing is filtered.
        let few: FxHashMap<usize, usize> = [(1, 499_999), (1000, 1)].into_iter().collect();
        assert_eq!(exclusive_max_count(few), usize::MAX);
        // 600,008 k-mers: rank 6 (0-based) in descending order of count.
        let many: FxHashMap<usize, usize> =
            [(1, 600_000), (50, 4), (70, 4)].into_iter().collect();
        assert_eq!(exclusive_max_count(many), 50);
    }
}
