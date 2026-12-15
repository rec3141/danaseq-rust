# live-db-rs

Reporting & Database · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs)

## Live database and dashboard export

Ingests per-chunk reports into SQLite, aggregates results across runs and exports dashboard data. The comparison checks row counts within this workflow. There is no separate upstream binary.

## Included options

**Commands**  `ingest`, `merge-runs`, `viz-export`

**Selected options**  `--input`, `--output`, `--db-name`, `--threads`, `--snapshot-dir`, `--no-sqlite`, `--force-reparse`, `--watch`, `--min-file-age`, `--ranks`, `--filter-mode`, `--min-reads`, `--min-rpm`, `--min-prevalence`, `--filter-contaminants`, `--merged-db`, `--metadata`, `--sketch-distances`, `--mapping-refs`

## Excluded options and limits

A hosted dashboard, HTTP service, sequencing controller or general database server.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | 2 flowcells x 2 barcodes x 10 chunks (10,000 reads across kraken, sendsketch, tetra, bakta, mapping, hmm) |
| Size | 40 chunks, 10,000 reads, 42,800 ingested SQLite rows |
| Reference | custom SQLite multi-run rollup backend (no upstream binary) |
| Agreement | Custom tool / no standalone upstream binary |
| Sqlite count consistency pct | 100.00 |
| Rust wall time | 0.7461 s |
| Reported threads | 2 |
| Upstream wall time | No paired timing |
| Speedup | N/A |

Ingested 4 barcodes (360 files, 42,800 rows) in 0.6377s (~67,100 rows/s), merged 2 runs into 24 wide matrices + merged.sqlite (21,960 rows) in 0.0928s, and exported 15 RFC 8259 dashboard JSONs in 0.0157s. Verified 100% SQLite row count consistency across barcode DBs, merged.sqlite (kraken=10000, krakenreport=320, sendsketch=10000, prokka_annotations=400, mapping=400, protein_hits=400, chunks=40), barcode_summary.tsv, and run_summary.json.

[Benchmark record 39](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/latest/results/parity_all72_410a575.json#L1017)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for live-db-rs](../docs/deps/live-db-rs.svg)

| Metric | Upstream | Rust (`live-db-rs`) |
| --- | --- | --- |
| Runtime ecosystem | Custom danaSeq tool (no standalone upstream binary) | Pure Rust 2021 (`std` only) |
| Direct dependencies | — | 0 external crates.io dependencies |
| Transitive packages | — | 0 runtime packages |
| Artifact / footprint | — | 1.49 MB ELF binary (`libsqlite3.so.0`, `libz.so.1`) |

## Original software and methods

[Cryomics Lab, danaSeq workflow and source](https://github.com/rec3141/danaSeq) · [SQLite project](https://www.sqlite.org/)
