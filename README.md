# myloasm - a high-resolution metagenome assembler for modern (noisy) long reads

## About this fork

This is a fork of [bluenote-1577/myloasm](https://github.com/bluenote-1577/myloasm) focused on
speed, memory use and optional GPU support. The algorithm and defaults are unchanged: without
`--gpu-polish`, assemblies are byte-identical to upstream on our test data.

- **Less memory:** peak RAM is 3.4–5x lower, mainly from a compact k-mer count table, a compact
  containment index and bounded read queues (these grew with input size before). The bloom filter
  size estimate is also fixed for runs with many input files.
- **Faster on CPU:** about 12–15% shorter wall time (parallel containment index, faster k-mer
  matching, concurrent polishing of contigs).
- **Optional GPU polishing:** `--gpu-polish` runs most polishing on an NVIDIA GPU with GenomeWorks
  cudapoa. The consensus differs slightly from the CPU's abPOA (k-mer QV 30.46 vs 30.49 and
  36.57 vs 36.68 on two test sets). See [gpu/README.md](gpu/README.md).
- **Easy install:** `conda/install.sh` (add `--gpu` for GPU) builds everything in a conda
  environment; see [Building from source with conda](#building-from-source-with-conda).

| Simulated data, 12 threads, RTX 3060 Ti | upstream | this fork | this fork, `--gpu-polish` |
|---|---|---|---|
| 224 Mbp, 22 genomes: time / peak RAM | 54.0 s / 2.68 GB | 47.5 s / 0.65 GB | 39.6 s / 1.93 GB |
| 185 Mbp, 160 replicons: time / peak RAM | 42.7 s / 2.40 GB | 36.5 s / 0.46 GB | 29.5 s / 1.94 GB |

These changes have only been tested on simulated datasets up to 409 Mbp, not yet on large real
datasets.

>[!IMPORTANT]
> Documentation is hosted at https://myloasm-docs.github.io/.
>
>[Installation](https://myloasm-docs.github.io/install/), [usage](https://myloasm-docs.github.io/usage/), and more are in the documentation. 

<img src='https://raw.githubusercontent.com/myloasm-docs/myloasm-docs.github.io/refs/heads/main/docs/assets/logo-pink.svg' width='60%' />

Myloasm is a *de novo* metagenome assembler for long-read sequencing data. It takes sequencing reads and outputs polished contigs in a single command. Myloasm uses a novel algorithm that excels for modern long reads, assembling > 2-10 times more circular contigs than metaFlye. 
 
**Myloasm works with modern long reads such as:**

- Nanopore R10 simplex reads with > ~97% accuracy (basecalled in *sup* or *hac* mode)
- PacBio HiFi reads


See the [documentation](https://myloasm-docs.github.io/) for more information. 

### Building from source with conda

`conda/install.sh` creates a conda environment with the build tools (from conda-forge) and
installs `myloasm` into it:

```sh
git clone --recursive https://github.com/bluenote-1577/myloasm && cd myloasm
conda/install.sh            # CPU build, environment "myloasm"
conda/install.sh --gpu      # adds --gpu-polish (NVIDIA GPU), environment "myloasm-gpu"
conda activate myloasm      # or myloasm-gpu
```

The GPU build also fetches and compiles NVIDIA GenomeWorks' cudapoa inside the environment;
it needs an NVIDIA driver for CUDA 12.6 or newer. See [gpu/README.md](gpu/README.md).
The environments are described in [conda/](conda/) if you prefer to set them up by hand.

### Citation

Jim Shaw, Maximillian Marin, and Heng Li. [High-resolution metagenome assembly for modern long reads with myloasm](https://www.nature.com/articles/s41587-026-03053-z). Nature Biotechnology (2026).
