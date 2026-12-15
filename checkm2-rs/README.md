# checkm2-rs

MAG Quality Assessment · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs) · [Database setup](../README.md#runtime-database-setup)

## Machine-learning bin quality

Evaluates the CheckM2 models in Rust. Providing identical proteins and alignments isolates model agreement. Changing the gene caller or search engine changes the input features.

## Included options

**Commands**  `predict`

**Selected options**  `--input`, `--output-directory`, `--extension`, `--genes`, `--diamond-results`, `--protein-dir`, `--models-dir`, `--data-dir`, `--database_path`, `--gene-caller`, `--threads`, `--general`, `--specific`, `--allmodels`, `--ttable`, `--euk-guard`, `--lowmem`, `--force`, `--resume`, `--stdout`

<details>
<summary>Additional command-line options</summary>

**predict**  `-i`, `-o`, `-x`, `-t`, `--remove_intermediates`, `--dbg_cos`, `--quiet`, `--debug`, `--sensitive`

</details>

The downloader exports `CHECKM2DB` for the DIAMOND file. If it cannot locate the upstream package, set `CHECKM2_MODELS_DIR` and `CHECKM2_DATA_DIR` to its models and data directories.

## Excluded options and limits

Model training, the upstream database administration CLI and guaranteed DIAMOND-equivalent hits with the alternative protein index.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | 4 MAG cohorts (Polar 41, Zymo H14 6, GENICEII Binette 202, GENICEII MAGScoT 139) |
| Size | 388 MAGs (shared protein + DIAMOND inputs) |
| Reference | checkm2 (CheckM2 1.1.0) |
| Agreement | Exact on the reported metric |
| Exact scores with shared inputs | 388/388 |
| Rust wall time | Unreported |
| Reported threads | 8 |
| Upstream wall time | No paired timing |

All 388 bins matched with the same proteins and alignments. With the Rust gene caller, mean absolute errors were 0.88 percentage points for completeness and 0.17 for contamination. The report supplies no paired wall times.

[Benchmark record 19 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json#L341)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for checkm2-rs](../docs/deps/checkm2-rs.svg)

| Metric | Upstream (CheckM2 1.1.0) | Rust (`checkm2-rs`) |
| --- | --- | --- |
| Runtime ecosystem | Python, TensorFlow, LightGBM, CUDA, C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 13 packages | 0 external crates.io dependencies |
| Transitive packages | 145 packages (max depth 6) | 0 runtime packages |
| Artifact / footprint | 7.00 GB installed closure | 0.93 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (13 packages)</summary>

`diamond`, `keras`, `lightgbm`, `numpy`, `packaging`, `pandas`, `prodigal`, `python`, `requests`, `scikit-learn`, `scipy`, `tensorflow`, `tqdm`

</details>

## Original software and methods

[Chklovski et al., CheckM2 (2023)](https://doi.org/10.1038/s41592-023-01940-w)

## Overview

`checkm2-rs` executes the CheckM2 1.1.0 prediction pipeline directly in Rust:

1. **Gene calling (`--gene-caller`):** In default `auto` mode, prefers `prodigal` when present on `PATH` (for exact CheckM2 1.1.0 feature parity) and falls back to `orfcall-rs`. Use `--gene-caller orfcall-rs` to force `orfcall-rs` explicitly. The selected gene caller is logged to `stderr` unless `--quiet` is passed.
2. **KO annotation (`--database_path`):** Runs `diamond blastp` against a `.dmnd` database, or automatically dispatches to `protalign-rs` when given a `.pdbidx` index.
3. **Pure-Rust ML inference:** Evaluates the CheckM2 LightGBM General Completeness and Contamination models, MinMaxScaler, Keras 1D-CNN Specific Completeness model, and sparse cosine-similarity router, writing a CheckM2-compatible `quality_report.tsv`.

## Approximate `.pdbidx` / `protalign-rs` Mode

When `--database_path` points to a `.pdbidx` index, `checkm2-rs` runs `protalign-rs` instead of `diamond` and logs a notice to `stderr`. Because `protalign-rs` is an approximate DIAMOND alternative using fixed Murphy-11 spaced seeds, its hit set and resulting KO counts can deviate slightly from CheckM2+DIAMOND, which can in turn cause small differences in ML completeness/contamination predictions. For strict CheckM2+DIAMOND parity, pass a `.dmnd` database; when using `.pdbidx`, building the index with `protalign-rs makedb --sensitive` improves recall.

## Build & Test

```bash
cargo test --release
cargo build --release
```

## Usage

```bash
checkm2-rs predict \
  -i bins_dir/ \
  -o checkm2_out/ \
  --database_path uniref100.KO.1.dmnd \
  --models-dir /path/to/checkm2/models \
  --data-dir /path/to/checkm2/data \
  --threads 4
```
