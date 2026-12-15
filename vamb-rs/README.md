# vamb-rs

Metagenomic Binning · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs)

## Variational contig binning

Learns a latent space from sequence features and abundance, then applies iterative medoid density clustering. Two partitions may contain the same number of bins but assign individual contigs differently.

## Included options

FASTA with abundance or precomputed features, optional markers, length filters, seed and output controls.

**Selected options**  `--fasta`, `--depths`, `--abundance`, `--features`, `--markers`, `--min-len`, `--minfasta`, `--min-bin-bp`, `--threads`, `--seed`, `--out`, `--bins-dir`, `--bin-prefix`, `--encoder`, `--hidden-dim`, `--hidden-layers`, `--latent-dim`, `--epochs`, `--batch-size`, `--lr`

<details>
<summary>Additional command-line options</summary>

**Options**  `-o`, `-m`, `--alpha`, `--medoid-radius`, `--max-radius`

</details>

## Excluded options and limits

PyTorch checkpoint interchange, GPU dispatch and taxonomy-guided training within this executable.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | zymo5_syn (5 Zymo bacterial chromosomes, 4 simulated samples) |
| Size | 7.50 Mb (542 contigs >= 4 kb) |
| Reference | vamb 5.0.4 (bin default) |
| Agreement | High agreement |
| Adjusted Rand index versus upstream | 0.8287 |
| Rust wall time | 0.295 s |
| Reported threads | 2 |
| Comparator wall time | 24.073 s |
| Comparator time ÷ Rust time | 81.6× |

Both runs produced five bins. The adjusted Rand index measures agreement on contig assignments.

[Benchmark record 70 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json#L1259)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for vamb-rs](../docs/deps/vamb-rs.svg)

| Metric | Upstream (VAMB 5.0.4) | Rust (`vamb-rs`) |
| --- | --- | --- |
| Runtime ecosystem | Python, PyTorch, CUDA, C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 11 packages | 0 external crates.io dependencies |
| Transitive packages | 110 packages (max depth 6) | 0 runtime packages |
| Artifact / footprint | 9.10 GB installed closure | 0.83 MB ELF binary (OS `libc`/`libm`/`libgcc_s` only) |

<details>
<summary>Upstream direct dependencies (11 packages)</summary>

`dadaptation`, `loguru`, `networkx`, `numpy`, `pycoverm`, `pyhmmer`, `pyrodigal`, `python`, `pytorch`, `scikit-learn`, `vambcore`

</details>

## Original software and methods

[Nissen et al., VAMB](https://doi.org/10.1038/s41587-020-00777-4)
