//! Thread time spent in the parts of the mapping steps, summed over all threads.
//! Only measures with `--features step-timers`; otherwise every call compiles to nothing.

#[derive(Clone, Copy)]
pub enum Part {
    DecodeRead,
    Lookup,
    GroupHits,
    MatchMinimizers,
    Chain,
    DecodeTargetSnpmers,
    MatchSnpmers,
    ChainSnpmers,
    Align,
    Total,
}

#[cfg(feature = "step-timers")]
mod imp {
    use super::Part;
    use std::sync::atomic::{AtomicU64, Ordering::Relaxed};
    use std::time::Instant;

    const NAMES: [&str; 10] = [
        "decode read",
        "k-mer lookup",
        "group and sort hits",
        "match minimizers of a pair",
        "chain minimizers",
        "decode target SNPmers",
        "match SNPmers",
        "chain SNPmers",
        "base alignment",
        "whole loop body",
    ];
    static NANOS: [AtomicU64; 10] = [const { AtomicU64::new(0) }; 10];
    static CALLS: [AtomicU64; 10] = [const { AtomicU64::new(0) }; 10];

    pub struct Timer(Part, Instant);
    pub fn start(part: Part) -> Timer {
        Timer(part, Instant::now())
    }
    impl Drop for Timer {
        fn drop(&mut self) {
            NANOS[self.0 as usize].fetch_add(self.1.elapsed().as_nanos() as u64, Relaxed);
            CALLS[self.0 as usize].fetch_add(1, Relaxed);
        }
    }
    /// Log and reset the totals.
    pub fn report(step: &str) {
        for (i, name) in NAMES.iter().enumerate() {
            let (nanos, calls) = (NANOS[i].swap(0, Relaxed), CALLS[i].swap(0, Relaxed));
            if calls > 0 {
                log::info!("TIMER\t{}\t{}\t{:.1}\t{}", step, name, nanos as f64 / 1e9, calls);
            }
        }
    }
}

#[cfg(not(feature = "step-timers"))]
mod imp {
    use super::Part;
    pub struct Timer;
    #[inline(always)]
    pub fn start(_: Part) -> Timer {
        Timer
    }
    #[inline(always)]
    pub fn report(_: &str) {}
}

pub use imp::{report, start, Timer};
