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
| Reference | SQLite, TSV and JSON reconciliation |
| Agreement | Custom task or no direct upstream run |
| SQLite count consistency (%) | 100.00 |
| Rust wall time | 0.7461 s |
| Reported threads | 2 |
| Upstream wall time | No paired timing |

Ingestion took 0.6377 s for 42,800 rows from 360 files. The table also includes aggregation and export.

[Benchmark record 39 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json#L701)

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
