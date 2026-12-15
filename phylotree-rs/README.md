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
| Input | 12 archaeal taxa x 400-aa conserved marker MSA from mOTUs4.0_archaea.MSA.faa.gz |
| Size | 12 taxa x 400 aa |
| Reference | FastTree 2.2.0 |
| Agreement | Exact on the reported metric |
| Robinson–Foulds distance | 0 |
| Rust wall time | 0.0037 s |
| Reported threads | 2 |
| Comparator wall time | 0.1016 s |
| Comparator time ÷ Rust time | 27.46× |

All nine splits agreed with FastTree. A distance of zero concerns topology and does not require identical branch lengths. Weighted RF was 0.9742.

[Benchmark record 56 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json#L1007)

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
