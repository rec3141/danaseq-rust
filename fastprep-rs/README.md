# fastprep-rs

Read QC & Preprocessing · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs)

## Paired-read preprocessing

Combines adapter, quality, duplicate and overlap processing in a single pass over paired reads. The comparison measures surviving pair IDs against a BBTools baseline.

## Included options

Paired files or interleaved input, merged or separate output, duplicate filtering and QC JSON.

**Selected options**  `--interleaved`, `--in1`, `--in2`, `--out-interleaved`, `--out1`, `--out2`, `--out-merged`, `--merge`, `--qc-json`, `--dedupe`, `--no-dedupe`, `--optical-dist`, `--optical-only`, `--adapters`, `--no-adapters`, `--adapter-k`, `--adapter-mink`, `--adapter-hdist`, `--tbo`, `--no-tbo`

<details>
<summary>Additional command-line options</summary>

**Options**  `-1`, `-2`, `--tpe`, `--no-tpe`, `--phix`, `--artifacts`, `--no-phix`, `--filter-k`, `--min-entropy`, `--no-entropy`, `--entropy-window`, `--entropy-k`, `--qtrim`, `--no-qtrim`, `--qtrim-mode`, `--minlen`, `--no-merge`, `--merge-min-overlap`, `--merge-max-mm-rate`, `--merge-strict`, `-t`, `--threads`, `--gzip-level`, `--max-pairs`, `--strict-headers`

</details>

## Excluded options and limits

A fastp-compatible HTML dashboard, JVM controls and a complete implementation of fastp’s option vocabulary.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | ERR15799235 paired-end reads |
| Size | 20,000 pairs (6.04 Mbp) |
| Reference | BBTools 39.91, bbdukOld.sh |
| Agreement | High agreement |
| Surviving pair id jaccard | 0.9844 |
| Rust wall time | 0.25 s |
| Reported threads | 2 |
| Comparator wall time | 1.31 s |
| Comparator time ÷ Rust time | 5.24× |

The reference was BBTools 39.91. The test compares membership of the surviving pair sets.

[Benchmark record 27 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json#L485)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for fastprep-rs](../docs/deps/fastprep-rs.svg)

| Metric | Upstream (fastp 1.4.0) | Rust (`fastprep-rs`) |
| --- | --- | --- |
| Runtime ecosystem | C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 5 packages | 0 external crates.io dependencies |
| Transitive packages | 7 packages (max depth 3) | 0 runtime packages |
| Artifact / footprint | 54 MB installed closure | 0.89 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (5 packages)</summary>

`isa-l`, `libdeflate`, `libgcc`, `libhwy`, `libstdcxx`

</details>

## Original software and methods

[Chen et al., fastp (2018)](https://doi.org/10.1093/bioinformatics/bty560) · [Brian Bushnell, BBMap and the BBTools suite](https://bbmap.org/)
