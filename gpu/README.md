# Experimental GPU polishing (`--gpu-polish`)

Polishing consensus for most windows (the ones that would otherwise go to abPOA on
non-homopolymer-compressed reads) can run on an NVIDIA GPU through
[GenomeWorks](https://github.com/NVIDIA-Genomics-Research/GenomeWorks) `cudapoa`.
Windows the GPU cannot handle, HPC windows and SPOA windows stay on the CPU, unchanged.
Without `--gpu-polish` (or without `--features gpu`) the output is byte-identical to
the CPU-only build.

## Build

The easy way is `conda/install.sh --gpu` from the repository root. It creates a conda environment
"myloasm-gpu" (CUDA 12.6, GCC 13, CMake 3.26, Rust; see `conda/myloasm-gpu.yml`), clones and
builds GenomeWorks cudapoa for the GPUs `nvidia-smi` reports (override with `--cuda-arch`),
builds the shim, and installs `myloasm` with `--features gpu` into the environment. Only the
NVIDIA driver has to come from the system. The steps below are what it does, for building by hand.

GenomeWorks has not been released since 2021, but its cudapoa module builds unchanged with
current toolchains. Tested on an RTX 3060 Ti (driver CUDA 13.2) with:

- CUDA 12.6 + GCC 13 (recommended), e.g. conda packages `cuda-toolkit=12.6`, `gcc=13`,
  `gxx=13`, `cmake<3.27`. With conda's CUDA 12 packages, put `$CUDA_HOME/nvvm/bin` on `PATH`
  (nvcc needs `cicc` from there); `gpu/build_shim.sh` already looks for headers under
  `$CUDA_HOME/targets/x86_64-linux/include`.
- CUDA 11.8 + GCC 11, cmake < 3.27.

Both gave byte-identical assemblies on the test datasets. CUDA 13 is untested.

1. Build GenomeWorks' cudapoa (only that module is needed):
   - comment out `add_subdirectory(cudamapper|cudaaligner|cudaextender)` in its `CMakeLists.txt`
   - in `cudapoa/CMakeLists.txt` replace `-arch=compute_60` with your GPU's arch,
     e.g. `-gencode arch=compute_86,code=sm_86`
   - `cmake .. -DCMAKE_BUILD_TYPE=Release -Dgw_enable_tests=OFF -Dgw_enable_benchmarks=OFF -Dgw_generate_docs=OFF -Dgw_build_htslib=OFF -Dgw_optimize_for_native_cpu=OFF && make -j`
2. Build the shim: `GENOMEWORKS_DIR=... GENOMEWORKS_BUILD=... CUDA_HOME=... gpu/build_shim.sh <libdir>`
3. Build myloasm: `MYLOASM_GPU_LIB_DIR=<libdir> CUDA_LIB_DIR=$CUDA_HOME/lib cargo build --release --features gpu`
4. Run with `--gpu-polish`. If no GPU is usable it logs a warning and polishes on the CPU.

## Design

`PoaConsensusBuilder` polishing is split into `prepare_windows` (read filtering/ranking)
and `finish_windows` (consensus, rescue, trimming). In GPU mode, contigs are grouped until
~3k windows (or 250 Mbp of aligned read bases), and groups flow through a three-stage
pipeline: prepare (CPU, calling thread) -> GPU consensus for all eligible windows of the
group in one call (own thread; 4 CUDA streams, static band 256, match 8 / mismatch -6 /
gap -8) -> finish and write (CPU, own thread). Bounded channels keep at most ~5 groups in
flight and contigs are written in their usual order. GPU host threads use blocking sync
so they don't spin on CPU cores while waiting.

## Known limitations

- Consensus differs slightly from abPOA (linear vs affine gaps): ~89% of windows identical;
  k-mer QV against the true genomes 30.46 vs 30.49 and 36.57 vs 36.68 on two simulated sets.
- Higher peak RAM than CPU polishing: cudapoa's batches mirror part of the GPU workspace
  (50% of free GPU memory) in host memory, ~1.3 GB on an 8 GB card.
- With the pipeline in place, polishing is CPU-bound on a 12-thread machine (group sizes
  from 1k to 5k windows all gave the same time); a faster GPU would not help there.

## Measured (simulated data, 12 threads, RTX 3060 Ti; median of 3 full runs)

| | CPU (with the other speed fixes) | `--gpu-polish` |
|---|---|---|
| 224 Mbp, 22 genomes: total / polishing | 47.9 s / 14.8 s | 40.0 s / 6.8 s |
| 185 Mbp, 160 replicons: total / polishing | 37.5 s / 15.2 s | 29.2 s / 6.8 s |
| peak RSS (second dataset) | 2.39 GB | 2.87 GB |

A later benchmark on 47 simulated Nanopore read sets, each from a single bacterial genome (30x to
200x coverage), showed a smaller gain: `--gpu-polish` was a median of 4% faster in total than CPU
polishing. Quality was effectively the same (453 vs 447 small errors over all 47 assemblies).

| Coverage | Mean peak RSS, CPU | Mean peak RSS, `--gpu-polish` |
|---|---|---|
| 200x | 2.57 GB | 4.02 GB |
| 50x | 0.59 GB | 1.91 GB |
| 30x | 0.46 GB | 1.58 GB |

Neither benchmark has been repeated since the latest k-mer counting, index and graph changes.
