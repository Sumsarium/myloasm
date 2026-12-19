# Experimental GPU polishing (`--gpu-polish`)

Polishing consensus for most windows (the ones that would otherwise go to abPOA on
non-homopolymer-compressed reads) can run on an NVIDIA GPU through
[GenomeWorks](https://github.com/NVIDIA-Genomics-Research/GenomeWorks) `cudapoa`.
Windows the GPU cannot handle, HPC windows and SPOA windows stay on the CPU, unchanged.
Without `--gpu-polish` (or without `--features gpu`) the output is byte-identical to
the CPU-only build.

## Build

GenomeWorks has not been released since 2021 and expects CUDA 11.x with GCC <= 11.
Tested with CUDA 11.8, GCC 11, cmake < 3.27, on an RTX 3060 Ti (driver CUDA 13.2).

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
~20k windows (or 1 Gbp of aligned read bases), all eligible windows of the group go to the
GPU in one call (4 CUDA streams, static band 256, match 8 / mismatch -6 / gap -8), and the
rest is finished on the CPU. cudapoa needs >~400 windows per batch to be efficient.

## Known limitations

- Consensus differs slightly from abPOA (linear vs affine gaps): ~89% of windows identical;
  k-mer QV against the true genomes 30.46 vs 30.49 and 36.57 vs 36.68 on two simulated sets.
- Higher peak RAM while polishing, because several contigs' reads are held at once.
- CPU work (read preparation, trimming) is not yet overlapped with the GPU calls.
