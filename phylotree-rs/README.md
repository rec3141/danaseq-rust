# phylotree-rs

Taxonomy & Phylogeny · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs)

## Phylogenies and tree distances

Starts from alignments, genome sketches or distance matrices and supports neighbor joining and minimum-evolution refinement. Robinson–Foulds distance tests shared splits independently of branch lengths.

## Included options

**Commands**  `from-msa`, `from-genomes`, `from-dist`, `rf-dist`

| Command | Selected options |
| --- | --- |
| `from-msa` | `--msa`, `-o`, `--out`, `--dist-out`, `--stats`, `--alphabet`, `--model`, `--max-gap`, `--method`, `--no-nni`, `--bootstrap`, `--seed` |
| `from-genomes` | `--genomes`, `--assembly`, `--bins-tsv`, `-o`, `--out`, `--dist-out`, `--stats`, `--dna-k`, `--dna-scale`, `--aa-k`, `--aa-scale`, `--min-orf-aa` |
| `from-dist` | `--dist`, `-o`, `--out`, `--dist-out`, `--stats`, `--method`, `--no-nni`, `--root`, `--ascii` |
| `rf-dist` | `--json`, `-o`, `--tree1`, `--tree2`, `--out` |

<details>
<summary>Additional command-line options</summary>

**from-msa**  `--root`, `-t`, `--threads`, `--ascii`

**from-genomes**  `--method`, `--no-nni`, `--root`, `-t`, `--threads`, `--ascii`

</details>

## Excluded options and limits

IQ-TREE’s full ModelFinder catalog, partition-language support and identical FastTree optimization trajectories.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | 200 distinct archaeal taxa x 1,000-aa conserved marker MSA (GTDB r232 ar53) |
| Size | 200 taxa x 1000 aa (200,000 alignment cells) |
| Reference | FastTreeMP (v2.2.0, -wag, OpenMP) |
| Agreement | High agreement on the reported metric |
| Shared splits pct and lnl | 86.3% splits (+53.6 lnL vs FastTree) |
| Rust wall time | 1.1360 s (median of 3 warm-cache interleaved replicates) |
| Reported threads | 4 |
| Upstream wall time | 5.4027 s (median of 3 warm-cache interleaved replicates) |
| Speedup | 4.76x |

Added pure-Rust exact WAG + empirical-Bayes CAT-20 ML NNI and branch-length refinement (src/ml.rs) with eigenspace 1D Newton optimization. Warm-cache n=3 interleaved at 4 threads on 200 archaeal taxa x 1,000 aa (GTDB r232 ar53): normalized RF vs FastTreeMP 2.2.0 -wag dropped 0.2487->0.1371 (86.3% shared splits, 170/197), weighted RF dropped 5.6x (17.51->3.13), and FastTreeMP-evaluated WAG+CAT20 log-likelihood improved by +53.60 lnL (-211,373.82 vs -211,427.42); median 1.1360s vs 5.4027s (4.76x faster).

[Benchmark record 56](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/latest/results/parity_all72_410a575.json#L1450)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for phylotree-rs](../docs/deps/phylotree-rs.svg)

| Metric | Upstream (FastTree 2.2.0) | Rust (`phylotree-rs`) |
| --- | --- | --- |
| Runtime ecosystem | C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 3 packages | 0 external crates.io dependencies |
| Transitive packages | 3 packages (max depth 1) | 0 runtime packages |
| Artifact / footprint | 6.1 MB installed closure | 0.86 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (3 packages)</summary>

`_openmp_mutex`, `libgcc`, `libgomp`

</details>

## Original software and methods

[Price et al., FastTree 2 (2010)](https://doi.org/10.1371/journal.pone.0009490) · [IQ-TREE project](https://www.iqtree.org/)
