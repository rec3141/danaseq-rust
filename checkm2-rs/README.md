# checkm2-rs

Zero-dependency pure-Rust drop-in replacement for CheckM2 1.1.0 MAG completeness and contamination prediction.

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
