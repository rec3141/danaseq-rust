# vamb-tax-rs

Metagenomic Binning · **Optional** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs)

## Taxonomy-guided binning

Uses whitened PCA, taxonomy-weighted medoid clustering and a final split for conflicting lineages. The embedding differs from the neural approach in TaxVAMB.

## Included options

Taxonomy tables, abundance and feature inputs, missing-depth policy and per-bin outputs.

**Selected options**  `--minfasta`, `--bins-dir`, `--fasta`, `--depths`, `--taxonomy`, `--features`, `--abundance`, `--allow-missing-depths`, `--min-len`, `--min-bin-bp`, `--tax-weight`, `--threads`, `--seed`, `--out`, `--bin-prefix`, `--tnf-dim`, `--tax-dim`, `--alpha`, `--medoid-radius`, `--max-radius`

<details>
<summary>Additional command-line options</summary>

**Options**  `-o`, `-m`, `-t`

</details>

The minimum FASTA length applies to the TSV as well as the bin files.

## Excluded options and limits

Running a taxonomic classifier, upstream PyTorch checkpoints and all VAMB training modes.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | zymo5_syn (5 Zymo bacterial chromosomes, 4 simulated samples + taxonomy) |
| Size | 7.50 Mb (542 contigs >= 4 kb) |
| Reference | vamb 5.0.4 (bin taxvamb) |
| Agreement | High agreement |
| Adjusted Rand index versus upstream | 0.9057 |
| Rust wall time | 0.036 s |
| Reported threads | 2 |
| Comparator wall time | 54.9 s |
| Comparator time ÷ Rust time | 1525× |

Both programs returned five bins. The adjusted Rand index compares assignments independently of cluster numbering.

[Benchmark record 71 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json#L1277)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for vamb-tax-rs](../docs/deps/vamb-tax-rs.svg)

| Metric | Upstream (TaxVAMB (vamb) 5.0.4) | Rust (`vamb-tax-rs`) |
| --- | --- | --- |
| Runtime ecosystem | Python, PyTorch, CUDA, C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 11 packages | 0 external crates.io dependencies |
| Transitive packages | 110 packages (max depth 6) | 0 runtime packages |
| Artifact / footprint | 9.10 GB installed closure | 0.80 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (11 packages)</summary>

`dadaptation`, `loguru`, `networkx`, `numpy`, `pycoverm`, `pyhmmer`, `pyrodigal`, `python`, `pytorch`, `scikit-learn`, `vambcore`

</details>

## Original software and methods

[TaxVAMB, Nature Biotechnology (2026)](https://doi.org/10.1038/s41587-026-03098-0) · [Nissen et al., VAMB](https://doi.org/10.1038/s41587-020-00777-4)
