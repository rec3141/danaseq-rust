# gtdb-place-rs

Taxonomy & Phylogeny · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs) · [Database setup](../README.md#runtime-database-setup)

## Genome taxonomy placement

Combines sketch-based nucleotide similarity with protein marker evidence. The full-release importer reads the GTDB-Tk reference directory and writes a compact Rust index. The published test includes a self-check because the complete GTDB-Tk comparison failed.

## Included options

**Commands**  `build`, `build-gtdb-r232`, `classify`, `inspect`

**Selected options**  `--db`, `--genome-dir`, `--taxonomy`, `--out`, `--proteins-dir`, `--radii`, `--kmer`, `--scale`, `--aa-scale`, `--min-orf-aa`, `--threads`, `--gtdbtk-db`, `--dna-sub`, `--aa-scale-bac`, `--aa-scale-arc`, `--out-dir`, `--extension`, `--format`, `--ani-threshold`, `--af-threshold`

<details>
<summary>Additional command-line options</summary>

**Options**  `--top-k`, `--compat-pplacer-col`, `--json`

</details>

After sourcing the downloader exports, run `gtdb-place-rs build-gtdb-r232 --gtdbtk-db "$GTDBTK_DATA_PATH" --out refs.gtdb232`. Classification takes the resulting file via `--db`.

## Excluded options and limits

The upstream pplacer workflow and direct use of the raw release directory as the binary classification index.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | 4 real polar MAGs (3 Bacteria + 1 Archaea from bins) + 5-MAG 97% ANI mutated self-test |
| Size | 4 real MAGs (10.5 MB) vs GTDB r232 (199,923 refs); 5 mutated MAGs (97% ANI) self-test |
| Reference | Control labels and real-data timing |
| Agreement | Custom task or no direct upstream run |
| Domain and species accuracy (%) | 100.00 |
| Rust wall time | 8.41 s |
| Reported threads | 2 |
| Upstream wall time | No paired timing |

The real-data timing includes 7.922 s of index loading. The accuracy figure comes from five controlled queries. A direct GTDB-Tk run did not complete.

[Benchmark record 33 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json#L593)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for gtdb-place-rs](../docs/deps/gtdb-place-rs.svg)

| Metric | Upstream (GTDB-Tk 2.8.0) | Rust (`gtdb-place-rs`) |
| --- | --- | --- |
| Runtime ecosystem | Python, C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 12 packages | 0 external crates.io dependencies |
| Transitive packages | 56 packages (max depth 4) | 0 runtime packages |
| Artifact / footprint | 414 MB installed closure | 0.95 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (12 packages)</summary>

`dendropy`, `fastani`, `fasttree`, `hmmer`, `numpy`, `pplacer`, `prodigal`, `pydantic`, `python`, `skani`, `tqdm`, `wget`

</details>

## Original software and methods

[Chaumeil et al., GTDB-Tk](https://doi.org/10.1093/bioinformatics/btz848)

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
