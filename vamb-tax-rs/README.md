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
| Input | Polar ERR10878205 metagenome assembly (16,905 contigs >= 1 kb + Kraken2 taxonomy) |
| Size | 27.21 Mb (16,905 contigs >= 1 kb; 2,849 contigs / 8.85 Mb >= 2 kb; 1,288 classified contigs) |
| Reference | vamb 5.0.4 (bin taxvamb) |
| Agreement | Different algorithm / stage scope |
| Ari vs upstream | 0.0632 |
| Rust wall time | 0.1417 s (median of 2 warm-cache interleaved replicates) |
| Reported threads | 4 |
| Upstream wall time | 197.9198 s (median of 2 warm-cache interleaved replicates) |
| Speedup | 1396.75x |

Kept as-is: upstream taxvamb produced 0 bins >= 200 kb on single-sample ERR10878205 while vamb-tax-rs recovered clean low-contamination bins (0.0%-0.8% X) and matches taxvamb at 1.0000 shared ARI on 4-sample zymo5.

[Benchmark record 71](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/latest/results/parity_all72_410a575.json#L1852)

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
