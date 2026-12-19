# myloasm - a high-resolution metagenome assembler for modern (noisy) long reads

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
