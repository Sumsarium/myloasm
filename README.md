# myloasm - a high-resolution metagenome assembler for modern (noisy) long reads

## About this fork

This is a fork of [bluenote-1577/myloasm](https://github.com/bluenote-1577/myloasm) focused on
speed and memory use. It also adds an optional step, `--curate`, that finds and cuts misassembled
contigs. The fork is called **Myloasm rwo** below, and is based on Myloasm v. 0.7.1. The assembly
algorithm and defaults are unchanged: on the CPU, the primary assemblies were byte-identical to
v. 0.7.1 on every dataset where both versions finished.

### What we changed

- **New: misassembly curation.** `--curate` maps the reads back to the finished assembly and cuts
  contigs that the reads contradict. By default it decides where to cut from the coverage at each
  position, so there is no threshold to tune; see [Curating misassemblies](#curating-misassemblies).
- **K-mer counting:** a compact count table, and a filter that skips k-mers that can't pass the
  count thresholds. Large inputs are counted in several groups, one after another, to save memory.
  The number of groups is chosen automatically (one per 25 Gbp) or set with `--kmer-groups`. The
  result is the same for any number.
- **Read mapping and overlaps:** the minimizer index is now a set of flat sorted arrays instead of
  a hash map, which takes much less memory and is built in parallel. The index for finding contained
  reads is also compact and built in parallel.
- **Mapping reads back to contigs:** the variant k-mers (SNPmers) of a contig are no longer unpacked
  again for every read that matches it. On the 71.2 Gbp soil dataset below, this step went from
  110 to 17 min.
- **Graph cleaning:** unitigs that did not change are no longer rebuilt in every cleaning round, and
  most of the remaining work runs in parallel. So does the search for small circular contigs.
- **Polishing:** contigs are polished concurrently.
- **Smaller fixes:** bounded read queues, and a corrected bloom filter size for runs with many input
  files.
- **Easy install:** `conda/install.sh` builds everything in a conda environment; see
  [Building from source with conda](#building-from-source-with-conda).

### Benchmarks

All runs used the CPU with 12 threads, one run at a time, on a computer with 130 GB RAM. Memory was
capped at 120 GB.

**PacBio HiFi soil metagenome** (`--hifi`; one run each; 71.2 Gbp is the
full dataset, and the smaller ones are random samples of it)

| Dataset | Version | Time | Peak RAM |
|---|---|---|---|
| 7.1 Gbp soil | Myloasm v. 0.7.1 | 48.9 min | 42.7 GB |
| 7.1 Gbp soil | Myloasm rwo | **14.7 min** | **12.9 GB** |
| 21.4 Gbp soil | Myloasm v. 0.7.1 | stopped after 27 min | out of memory (over 120 GB) |
| 21.4 Gbp soil | Myloasm rwo | **70.7 min** | **34.2 GB** |
| 71.2 Gbp soil | Myloasm v. 0.7.1 | not run | not run (already out of memory at 21.4 Gbp) |
| 71.2 Gbp soil | Myloasm rwo | **6 h 33 min** | **76.6 GB** |

Assemblies from Myloasm rwo (primary contigs; completeness and contamination not checked):

| Dataset | Contigs | Total length | N50 | Contigs of 1 Mbp or more | Circular contigs of 1 Mbp or more |
|---|---|---|---|---|---|
| 7.1 Gbp soil | 26,984 | 0.73 Gbp | 30.0 kb | 4 | 0 |
| 21.4 Gbp soil | 81,485 | 2.47 Gbp | 34.8 kb | 77 | 5 |
| 71.2 Gbp soil | 236,403 | 7.94 Gbp | 40.4 kb | 379 | 51 |
| 71.2 Gbp soil, curated | 238,448 | 7.94 Gbp | 40.3 kb | 370 | 50 |

The 71.2 Gbp run also used `--curate`, which took another 1 h 44 min and up to 54 GB of RAM (not
included in the time above). It changed 2,587 of the 236,403 contigs.

![Peak RAM on the soil datasets](docs/benchmarks/soil_peak_ram.png)

![Time per step on the soil datasets](docs/benchmarks/soil_time_per_step.png)

**Simulated Nanopore reads** (47 read sets from 10 bacterial genomes)

| Coverage | Read sets | Total time, v. 0.7.1 | Total time, rwo | Median peak RAM, v. 0.7.1 | Median peak RAM, rwo |
|---|---|---|---|---|---|
| 200x | 35 | 58.7 min | **30.9 min** | 2.8 GB | **2.4 GB** |
| 50x | 6 | 2.5 min | **1.6 min** | 2.3 GB | **0.6 GB** |
| 30x | 6 | 1.6 min | **1.0 min** | 2.3 GB | **0.5 GB** |

Times for v. 0.7.1 are medians of three runs, and those for rwo are single runs.

### Curating misassemblies

This needs [minimap2](https://github.com/lh3/minimap2), for example from
`conda install -c conda-forge -c bioconda minimap2`.

```sh
myloasm reads.fq.gz -o out -t 20 --curate                       # assemble, then curate
myloasm reads.fq.gz -o out -t 20 --curate-assembly contigs.fa   # curate an existing assembly
```

All reads are mapped to the contigs with `minimap2 -c -x lr:hq -p 0.8`. Secondary and supplementary
alignments count too. Regions longer than 100 bp that no read aligns to are taken out. Contigs without
any alignment are kept as they are.

**Automatic mode (default).** `--curate` chooses the cut limit from the coverage at each position, so
there is nothing to set for a sample type. A contig is cut at a position more than 500 bp from its
ends if at least three alignments are clipped there, and either:

- at most one alignment continues across it, or
- at least 90% of the alignments are clipped.

One read is not enough to keep a join, because a chimeric read supports the wrong join that it made.
Two kinds of alignment are not used as evidence for a cut:

- Alignments of a small part (less than half) from the middle of a read, because they pile up on short
  repeats.
- Clipped reads that match the contig at less than 98% identity, because reads of related organisms
  are clipped too.

**Fixed ratio.** `--curate-clip-ratio 0.9` cuts where at least 90% of the alignments are clipped and
counts every alignment, which gives the same result as `rust-anvio-mis`. The other thresholds can be
changed with the `--curate-*` options in both modes.

How the two modes compared:

| Dataset | Automatic | Fixed ratio 0.9 |
|---|---|---|
| 7 simulated assemblies with wrong joins\* | 88 correct cuts, 0 wrong | 20 correct cuts, 0 wrong |
| 71.2 Gbp soil, 236,403 contigs | 2,587 contigs changed | 4,884 contigs changed |

\* Made with myloasm's chimera filter turned off, and tested before the 98% identity limit was added.

The soil dataset has no reference genomes, so not every cut there could be checked: about 37% of the places
that the automatic mode cut could not be judged either way.

| Output | Content |
|---|---|
| `assembly_primary_curated.fa` | Curated contigs. Pieces of a cut contig have their source coordinates in the name, such as `u7ctg_1-5000_len-5000_...` |
| `curation/contig_info.tsv` | Length, depth, circularity, source and status of every contig and piece |
| `curation/clipping.tsv`, `curation/zero_coverage.tsv` | Evidence for each change, in the format of `rust-anvio-mis` |
| `curation/removed_sequences.fa` | Regions without coverage, and pieces shorter than 1000 bp |

`assembly_primary.fa` itself is not changed.

Joins inside repeats longer than the reads are not found, because reads from the other copies align
across them.

The criteria come from anvi'o's `anvi-script-find-misassemblies`
([Trigodet et al., Nature Biotechnology 2026](https://doi.org/10.1038/s41587-025-02971-8)) and its Rust
port [rust-anvio-mis](https://github.com/bluenote-1577/rust-anvio-mis). The implementation here is
independent. Please cite Trigodet et al. if you use it.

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
git clone --recursive https://github.com/Sumsarium/myloasm && cd myloasm
conda/install.sh
conda activate myloasm
```

The environment is described in [conda/](conda/) if you prefer to set it up by hand.

Polishing on an NVIDIA GPU is optional and experimental, and the expected gain is small (a median of
4% less run time on the simulated Nanopore reads, with more memory, measured before the latest
changes); see [gpu/README.md](gpu/README.md).

### Citation

Jim Shaw, Maximillian Marin, and Heng Li. [High-resolution metagenome assembly for modern long reads with myloasm](https://www.nature.com/articles/s41587-026-03053-z). Nature Biotechnology (2026).
