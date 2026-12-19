//! Experimental GPU consensus for polishing windows (NVIDIA GenomeWorks cudapoa).
//! Built only with `--features gpu`; otherwise `GpuPoa::new` always returns `None`.

use crate::polishing::consensus2::PreparedWindow;

#[cfg(feature = "gpu")]
mod ffi {
    use std::ffi::c_void;
    pub type Callback = extern "C" fn(ctx: *mut c_void, win: usize, cons: *const u8, len: usize);
    extern "C" {
        pub fn mylo_gpupoa_create(
            n_streams: i32,
            band_mode: i32,
            band_width: i32,
            match_score: i32,
            mismatch: i32,
            gap: i32,
            mem_fraction: f64,
        ) -> *mut c_void;
        pub fn mylo_gpupoa_consensus(
            h: *mut c_void,
            n_windows: usize,
            win_seq_start: *const usize,
            seq_off: *const usize,
            seq_bytes: *const u8,
            qual_bytes: *const u8,
            cb: Callback,
            ctx: *mut c_void,
        ) -> usize;
        pub fn mylo_gpupoa_destroy(h: *mut c_void);
    }
}

pub struct GpuPoa {
    #[cfg(feature = "gpu")]
    handle: *mut std::ffi::c_void,
}

// The C++ side serialises calls with a mutex.
unsafe impl Send for GpuPoa {}
unsafe impl Sync for GpuPoa {}

/// Scoring and banding chosen on dumped myloasm windows: static band 256, match 8,
/// mismatch -6, gap -8 gave the same k-mer QV as abPOA (within 0.1) with no failures.
#[cfg(feature = "gpu")]
const STREAMS: i32 = 4;

impl GpuPoa {
    #[cfg(feature = "gpu")]
    pub fn new() -> Option<Self> {
        // Workspace: 50% of free GPU memory split over the streams. cudapoa mirrors part of it
        // in host RAM, so this sets ~1.5 GB of RSS on an 8 GB card. 0.8 cost 0.55 GB more RAM
        // for no speed gain with ~3k-window groups; 0.1 made polishing 2x slower.
        let handle = unsafe { ffi::mylo_gpupoa_create(STREAMS, 1, 256, 8, -6, -8, 0.5) };
        if handle.is_null() {
            None
        } else {
            Some(GpuPoa { handle })
        }
    }

    #[cfg(not(feature = "gpu"))]
    pub fn new() -> Option<Self> {
        None
    }

    /// Consensus for each window, `None` where the GPU could not produce one.
    #[cfg(feature = "gpu")]
    pub fn consensus(&self, windows: &[&PreparedWindow]) -> Vec<Option<Vec<u8>>> {
        use std::ffi::c_void;
        use std::sync::OnceLock;
        let strip = |v: &Vec<u8>| -> usize {
            if v.last() == Some(&0) {
                v.len() - 1
            } else {
                v.len()
            }
        };
        let mut win_seq_start = Vec::with_capacity(windows.len() + 1);
        let mut seq_off = vec![0usize];
        let total: usize = windows
            .iter()
            .flat_map(|w| w.seqs.iter().map(|s| s.len()))
            .sum();
        let mut seq_bytes = Vec::with_capacity(total);
        let mut qual_bytes = Vec::with_capacity(total);
        let mut n_reads = 0usize;
        for w in windows {
            win_seq_start.push(n_reads);
            for (s, q) in w.seqs.iter().zip(w.quals.iter()) {
                let len = strip(s);
                seq_bytes.extend_from_slice(&s[..len]);
                // Qualities line up with bases; pad defensively if shorter.
                let ql = strip(q).min(len);
                qual_bytes.extend_from_slice(&q[..ql]);
                qual_bytes.extend(std::iter::repeat(b'!' + 1).take(len - ql));
                seq_off.push(seq_bytes.len());
                n_reads += 1;
            }
        }
        win_seq_start.push(n_reads);

        let results: Vec<OnceLock<Vec<u8>>> = (0..windows.len()).map(|_| OnceLock::new()).collect();
        extern "C" fn on_result(ctx: *mut c_void, win: usize, cons: *const u8, len: usize) {
            // Called from several C++ threads, each for distinct `win`.
            let results = unsafe { &*(ctx as *const Vec<OnceLock<Vec<u8>>>) };
            let bytes = unsafe { std::slice::from_raw_parts(cons, len) }.to_vec();
            let _ = results[win].set(bytes);
        }
        unsafe {
            ffi::mylo_gpupoa_consensus(
                self.handle,
                windows.len(),
                win_seq_start.as_ptr(),
                seq_off.as_ptr(),
                seq_bytes.as_ptr(),
                qual_bytes.as_ptr(),
                on_result,
                &results as *const _ as *mut c_void,
            );
        }
        results.into_iter().map(|c| c.into_inner()).collect()
    }

    #[cfg(not(feature = "gpu"))]
    pub fn consensus(&self, windows: &[&PreparedWindow]) -> Vec<Option<Vec<u8>>> {
        vec![None; windows.len()]
    }
}

#[cfg(feature = "gpu")]
impl Drop for GpuPoa {
    fn drop(&mut self) {
        unsafe { ffi::mylo_gpupoa_destroy(self.handle) }
    }
}
