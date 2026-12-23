//! Compact, exact per-strand counts for split k-mers (the in-memory k-mer counter's table).
//!
//! A `FxHashMap<u64, [u32; 2]>` costs 17 bytes per slot and, because its capacity is a power
//! of two, runs between 44% and 87.5% full; growing it briefly holds the old and the new
//! table. On simulated HiFi metagenomes that came to ~34 bytes per k-mer, the largest
//! structure of step 1 for diverse samples. This table stores 10-byte slots (48-bit k-mer,
//! two 16-bit counts) with linear probing in 64 sub-tables that each grow by 1.5x at 80%
//! load, so it runs 53%-80% full (12.5-19 bytes per k-mer) and a resize only ever copies
//! 1/64 of the data.
//!
//! Counts stay exact: a counter that reaches `u16::MAX` stays there and further increments
//! go to a small overflow map, which is added back when the counts are read.

use crate::minimizer_index::prefetch;
use fxhash::FxHashMap;

/// Keys are k-mers of at most 23 bases (46 bits), so this value never occurs as a key.
const EMPTY_KEY: [u8; 6] = [0xFF; 6];
const SATURATED: u16 = u16::MAX;
const NUM_SUBTABLES: usize = 64;
const MIN_SUBTABLE_SLOTS: usize = 64;
/// Grow once a sub-table would be more than LOAD_NUM / LOAD_DEN full.
const LOAD_NUM: usize = 4;
const LOAD_DEN: usize = 5;

/// Largest k-mer value the table can hold (k <= 23).
pub const MAX_KMER: u64 = (1 << 46) - 1;

#[derive(Clone, Copy)]
#[repr(C)]
struct Slot {
    key: [u8; 6],
    counts: [u16; 2],
}

const EMPTY_SLOT: Slot = Slot {
    key: EMPTY_KEY,
    counts: [0, 0],
};

/// splitmix64 finalizer. Independent of `mm_hash64`, which picks the table (thread) a k-mer
/// goes to, so k-mers within one table still spread evenly.
#[inline]
fn mix(kmer: u64) -> u64 {
    let mut x = kmer ^ 0x9E37_79B9_7F4A_7C15;
    x = (x ^ (x >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    x ^ (x >> 31)
}

#[inline]
fn encode(kmer: u64) -> [u8; 6] {
    debug_assert!(kmer <= MAX_KMER);
    let b = kmer.to_le_bytes();
    [b[0], b[1], b[2], b[3], b[4], b[5]]
}

#[inline]
fn decode(key: [u8; 6]) -> u64 {
    let mut b = [0u8; 8];
    b[..6].copy_from_slice(&key);
    u64::from_le_bytes(b)
}

#[derive(Default)]
struct SubTable {
    slots: Vec<Slot>,
    len: usize,
}

impl SubTable {
    /// Where probing for a k-mer with hash `h` starts in a table of `n` slots.
    #[inline]
    fn home(h: u64, n: usize) -> usize {
        ((h as u32 as u64 * n as u64) >> 32) as usize
    }

    /// Index of `key`'s slot (true) or of the empty slot where it would go (false).
    /// Requires a non-empty slot array with at least one empty slot.
    #[inline]
    fn probe(&self, key: [u8; 6], h: u64) -> (usize, bool) {
        let n = self.slots.len();
        let mut i = Self::home(h, n);
        loop {
            let slot_key = self.slots[i].key;
            if slot_key == key {
                return (i, true);
            }
            if slot_key == EMPTY_KEY {
                return (i, false);
            }
            i += 1;
            if i == n {
                i = 0;
            }
        }
    }

    #[inline]
    fn find(&self, key: [u8; 6], h: u64) -> Option<usize> {
        if self.slots.is_empty() {
            return None;
        }
        match self.probe(key, h) {
            (i, true) => Some(i),
            _ => None,
        }
    }

    #[inline]
    fn find_or_insert(&mut self, key: [u8; 6], h: u64) -> usize {
        if let Some(i) = self.find(key, h) {
            return i;
        }
        if (self.len + 1) * LOAD_DEN > self.slots.len() * LOAD_NUM {
            self.grow();
        }
        let (i, _) = self.probe(key, h);
        self.slots[i] = Slot {
            key,
            counts: [0, 0],
        };
        self.len += 1;
        i
    }

    fn grow(&mut self) {
        let new_len = (self.slots.len() * 3 / 2).max(MIN_SUBTABLE_SLOTS);
        let old = std::mem::replace(&mut self.slots, vec![EMPTY_SLOT; new_len]);
        for slot in old.iter() {
            if slot.key != EMPTY_KEY {
                let (i, _) = self.probe(slot.key, mix(decode(slot.key)));
                self.slots[i] = *slot;
            }
        }
    }
}

/// Exact `k-mer -> [reverse count, forward count]` table; see the module docs.
pub struct SplitKmerCountTable {
    subs: Vec<SubTable>,
    overflow: FxHashMap<u64, [u32; 2]>,
}

impl Default for SplitKmerCountTable {
    fn default() -> Self {
        Self::new()
    }
}

impl SplitKmerCountTable {
    pub fn new() -> Self {
        SplitKmerCountTable {
            subs: (0..NUM_SUBTABLES).map(|_| SubTable::default()).collect(),
            overflow: FxHashMap::default(),
        }
    }

    #[inline]
    fn locate(kmer: u64) -> ([u8; 6], u64, usize) {
        debug_assert!(kmer <= MAX_KMER, "split k-mer does not fit the count table (k > 23?)");
        let h = mix(kmer);
        (encode(kmer), h, (h >> 58) as usize % NUM_SUBTABLES)
    }

    #[inline]
    fn bump(&mut self, sub: usize, i: usize, kmer: u64, strand: usize) {
        let c = &mut self.subs[sub].slots[i].counts[strand];
        if *c < SATURATED {
            *c += 1;
        } else {
            self.overflow.entry(kmer).or_insert([0, 0])[strand] += 1;
        }
    }

    /// Fetches the memory a lookup of `kmer` will need.
    #[inline]
    pub fn prefetch(&self, kmer: u64) {
        let (_, h, sub) = Self::locate(kmer);
        let slots = &self.subs[sub].slots;
        prefetch(slots, SubTable::home(h, slots.len()));
    }

    /// Adds `kmer` with zero counts if it is not present yet.
    #[inline]
    pub fn insert_zero(&mut self, kmer: u64) {
        let (key, h, sub) = Self::locate(kmer);
        self.subs[sub].find_or_insert(key, h);
    }

    /// Increments `kmer`'s count for `strand` (0 or 1), inserting it first if needed.
    #[inline]
    pub fn increment(&mut self, kmer: u64, strand: usize) {
        let (key, h, sub) = Self::locate(kmer);
        let i = self.subs[sub].find_or_insert(key, h);
        self.bump(sub, i, kmer, strand);
    }

    /// Increments `kmer`'s count for `strand` (0 or 1) if `kmer` is present.
    #[inline]
    pub fn increment_if_present(&mut self, kmer: u64, strand: usize) {
        let (key, h, sub) = Self::locate(kmer);
        if let Some(i) = self.subs[sub].find(key, h) {
            self.bump(sub, i, kmer, strand);
        }
    }

    pub fn len(&self) -> usize {
        self.subs.iter().map(|s| s.len).sum()
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Heap bytes held by the slot arrays.
    pub fn slot_bytes(&self) -> usize {
        self.subs
            .iter()
            .map(|s| s.slots.capacity() * std::mem::size_of::<Slot>())
            .sum()
    }

    #[inline]
    fn exact_counts(overflow: &FxHashMap<u64, [u32; 2]>, kmer: u64, c: [u16; 2]) -> [u32; 2] {
        let mut counts = [c[0] as u32, c[1] as u32];
        if c[0] == SATURATED || c[1] == SATURATED {
            if let Some(extra) = overflow.get(&kmer) {
                counts[0] += extra[0];
                counts[1] += extra[1];
            }
        }
        counts
    }

    /// Calls `f(kmer, counts)` for every k-mer, in table order.
    pub fn for_each(&self, mut f: impl FnMut(u64, [u32; 2])) {
        for sub in self.subs.iter() {
            for slot in sub.slots.iter() {
                if slot.key != EMPTY_KEY {
                    let kmer = decode(slot.key);
                    f(kmer, Self::exact_counts(&self.overflow, kmer, slot.counts));
                }
            }
        }
    }

    /// Like `for_each`, but consumes the table, freeing each sub-table once it is visited.
    pub fn drain(self, mut f: impl FnMut(u64, [u32; 2])) {
        let overflow = self.overflow;
        for sub in self.subs.into_iter() {
            for slot in sub.slots.iter() {
                if slot.key != EMPTY_KEY {
                    let kmer = decode(slot.key);
                    f(kmer, Self::exact_counts(&overflow, kmer, slot.counts));
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn lcg(state: &mut u64) -> u64 {
        *state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        *state >> 18
    }

    fn collect(t: &SplitKmerCountTable) -> Vec<(u64, [u32; 2])> {
        let mut v = vec![];
        t.for_each(|k, c| v.push((k, c)));
        v.sort();
        v
    }

    #[test]
    fn matches_hashmap_through_growth() {
        let mut table = SplitKmerCountTable::new();
        let mut reference: FxHashMap<u64, [u32; 2]> = FxHashMap::default();
        let mut s = 7u64;
        for _ in 0..300_000 {
            let kmer = lcg(&mut s) % 50_000 * 977 % (MAX_KMER + 1);
            let strand = (lcg(&mut s) & 1) as usize;
            table.increment(kmer, strand);
            reference.entry(kmer).or_insert([0, 0])[strand] += 1;
        }
        // 0 and the largest key are valid k-mers too.
        for kmer in [0, MAX_KMER] {
            table.increment(kmer, 1);
            reference.entry(kmer).or_insert([0, 0])[1] += 1;
        }
        let mut expected: Vec<_> = reference.into_iter().collect();
        expected.sort();
        assert_eq!(table.len(), expected.len());
        assert_eq!(collect(&table), expected);
    }

    #[test]
    fn insert_zero_then_count_only_present() {
        let mut table = SplitKmerCountTable::new();
        for kmer in 0..10_000u64 {
            table.insert_zero(kmer * 3);
        }
        table.insert_zero(3); // already present: stays at zero, no duplicate
        for kmer in 0..30_000u64 {
            table.increment_if_present(kmer, (kmer % 2) as usize);
        }
        let got = collect(&table);
        assert_eq!(got.len(), 10_000);
        for (kmer, counts) in got {
            assert_eq!(kmer % 3, 0);
            let strand = (kmer % 2) as usize;
            assert_eq!(counts[strand], 1);
            assert_eq!(counts[1 - strand], 0);
        }
    }

    #[test]
    fn counts_past_u16_stay_exact() {
        let mut table = SplitKmerCountTable::new();
        for _ in 0..200_000 {
            table.increment(42, 0);
        }
        for _ in 0..70_000 {
            table.increment_if_present(42, 1);
        }
        for _ in 0..65_535 {
            table.increment(43, 1); // exactly at the saturation value, no overflow entry
        }
        assert_eq!(collect(&table), vec![(42, [200_000, 70_000]), (43, [0, 65_535])]);
        let mut drained = vec![];
        table.drain(|k, c| drained.push((k, c)));
        drained.sort();
        assert_eq!(drained, vec![(42, [200_000, 70_000]), (43, [0, 65_535])]);
    }
}
