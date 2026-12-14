# gtdb-place-rs

Zero-dependency pure-Rust GTDB-Tk-style MAG taxonomic placement engine supporting both custom `.gtdb` (v1) and full GTDB r232 `.gtdb232` (v2) binary indices.

## Two-Stage Placement Architecture

1. **Stage 1 — Fast DNA ANI Screening (`ani_screen`):**
   - Uses canonical 21-mer DNA FracMinHash sketches indexed directly from GTDB-Tk `skani/database/markers.bin` (subsampled by `--dna-sub`, default 3) with heterogeneous-fragment ZTP-MLE alignment fraction (AF) and species-radius gating.
   - **Approximation & Boundary Variance:** ANI is estimated from 21-mer survival with effective exponent `K_EFF_DNA21 = 18.2` (calibrated for prokaryotic codon-3 and rate-heterogeneous mutation clustering) rather than base-level alignment. Around the 95% species radius boundary, lineage-dependent mutation clustering causes approximately **±0.5–1% variance** compared to alignment-based `skani` ANI (and ~0.7% lower estimates under strictly uniform i.i.d. substitutions).
2. **Stage 2 — Novel-Species Marker AAI & RED Clade Placement (`marker_aai_placement`):**
   - Built-in 6-frame ORF calling evaluates both NCBI translation table 11 and table 4 (`UGA -> W`), selecting table 4 when `cd4 - cd11 > 0.05` and `cd4 > 0.7`, and emits the chosen `translation_table` (`"11"` or `"4"`).
   - Scores domain-separated `bac120` and `ar53` marker proteins (exact 7-mers + Murphy-10 9-mers), performs top-k clade LCA, and estimates RED by piecewise-linear interpolation from marker AAI.
   - **Phylogenetic Placement & RED Reporting:** Because `pplacer` is not executed, `pplacer_taxonomy` defaults to `"N/A"` (pass `--compat-pplacer-col` to mirror `classification` into `pplacer_taxonomy` for legacy downstream scripts), and `warnings` includes `RED estimated from marker AAI (not phylogenetic tree)` whenever an AAI-estimated `red_value` is reported.

## Build & Test

```bash
cargo test --release
cargo build --release
```

## Usage

```bash
# Build full GTDB r232 index
gtdb-place-rs build-gtdb-r232 --gtdbtk-db /path/to/gtdbtk_r232 --out gtdb_r232.gtdb232 --threads 4

# Classify MAGs
gtdb-place-rs classify --db gtdb_r232.gtdb232 --genome-dir bins/ --out-dir gtdb_out/ --threads 4
```
