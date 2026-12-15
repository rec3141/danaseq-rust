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
| Input | 20 real Polar MAGs (49.96 Mb) + 4-cohort 388-MAG exact validation |
| Size | 20 Polar MAGs (49.96 Mb) timed at 4 threads; 388 MAGs verified for exact ML parity |
| Reference | checkm2 (CheckM2 1.1.0) |
| Agreement | Exact on the reported metric |
| Exact score bin rate | 20/20 exact (0.00 pp shared inputs); 0.58 pp C / 0.11 pp X MAE end-to-end |
| Rust wall time | 160.5437 s (median of 2 warm-cache interleaved replicates) |
| Reported threads | 4 |
| Upstream wall time | 181.9422 s (median of 2 warm-cache interleaved replicates) |
| Speedup | 1.13x |

Timed on 20 real Polar MAGs (49.96 Mb) at 4 threads after OS page-cache warm-up (UniRef100 KO DIAMOND DB). End-to-end (checkm2-rs --gene-caller orfcall-rs vs checkm2 predict, n=2 interleaved): median 160.54s vs 181.94s (1.13x faster; both call upstream DIAMOND on .dmnd, so orfcall-rs + Rust ML eliminates Prodigal and TensorFlow/LightGBM overhead), end-to-end MAE 0.58 pp completeness (max 2.93 pp) and 0.11 pp contamination (max 0.92 pp). Shared-input ML scoring (n=3 interleaved: rust [0.5735, 0.722, 0.6895]s vs upstream [6.9147, 7.8964, 6.9424]s): median 0.6895s vs 6.9424s (10.07x faster), 20/20 exact (max diff 0.00 pp C, 0.00 pp X). Full 388-bin cohort validation at 410a575 (Polar 41, Zymo 6, GENICEII Binette 202, GENICEII MAGScoT 139): 388/388 exact 0.00 pp difference on shared proteins/alignments; 0.88 pp completeness MAE and 0.17 pp contamination MAE end-to-end with --gene-caller orfcall-rs.

[Benchmark record 19](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/latest/results/parity_all72_410a575.json#L490)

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
