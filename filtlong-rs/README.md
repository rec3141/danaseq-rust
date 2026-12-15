# filtlong-rs

Read QC & Preprocessing · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs)

## Long-read filtering and validation

Ranks reads by length and Phred quality, including windowed quality. Separate commands check file structure and summarize run quality.

## Included options

**Commands**  `filter`, `validate`, `stats`

| Command | Selected options |
| --- | --- |
| `filter` | `-l`, `--min-length`, `-L`, `--max-length`, `-q`, `--min-mean-q`, `--min-window-q`, `--min_mean_q`, `--min_window_q`, `-w`, `--window-size`, `-t` |
| `validate` | `--json`, `--salvage`, `-z`, `--gzip-level`, `-j`, `--threads` |
| `stats` | `--json`, `--json-out`, `-j`, `--threads` |

<details>
<summary>Additional command-line options</summary>

**filter**  `--target-bases`, `-p`, `--keep-percent`, `--length-weight`, `--mean-q-weight`, `--window-q-weight`, `--headcrop`, `--tailcrop`, `--to-fasta`, `--dedupe`, `-D`, `--no-dedupe`, `--exclude-ids`, `--nano-hq`, `--nano-hq-check`, `-o`, `--output`, `-z`, `--gzip-level`, `-j`, `--threads`, `--json`, `--verbose`

</details>

Use `--min-mean-q` for Phred scores and `--min_mean_q` for percentage accuracy.

## Excluded options and limits

The upstream external-reference scoring workflow and alignment-based polishing.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | Synthetic Nanopore long reads (400-25,000 bp, Q7-Q22) |
| Size | 500 reads (3,897,792 bp) |
| Reference | filtlong (Filtlong v0.3.1) |
| Agreement | Exact on the reported metric |
| Kept read id jaccard | 1.0000 |
| Rust wall time | 0.2500 s |
| Reported threads | 2 |
| Upstream wall time | 1.2000 s |
| Speedup | 4.8x |

Filtered with --min-length/--min_length 1000 --min_mean_q 85 --keep-percent/--keep_percent 80: both tools kept the exact same 293 reads and 3,119,365 bases (Jaccard=1.0000, 0 mismatches). Upstream filtlong is single-threaded; filtlong-rs ran with -j 2.

[Benchmark record 31](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/latest/results/parity_all72_410a575.json#L813)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for filtlong-rs](../docs/deps/filtlong-rs.svg)

| Metric | Upstream (Filtlong 0.3.1) | Rust (`filtlong-rs`) |
| --- | --- | --- |
| Runtime ecosystem | C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 3 packages | 0 external crates.io dependencies |
| Transitive packages | 5 packages (max depth 3) | 0 runtime packages |
| Artifact / footprint | 27 MB installed closure | 0.65 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (3 packages)</summary>

`libgcc`, `libstdcxx`, `libzlib`

</details>

## Original software and methods

[Wick, Filtlong software](https://github.com/rrwick/Filtlong)
