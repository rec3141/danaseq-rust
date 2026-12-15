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
| Input | Real polar metagenome Illumina paired-end reads (ERR10878205, 500k pairs) |
| Size | 500,000 PE pairs (1,000,000 reads, 338 MB FASTQ) |
| Reference | fastp 1.4.0 |
| Agreement | Near-exact on the reported metric |
| Surviving read id jaccard | 0.9977 |
| Rust wall time | 1.5338 s (median of 3 warm-cache interleaved replicates) |
| Reported threads | 4 |
| Upstream wall time | 3.8160 s (median of 3 warm-cache interleaved replicates) |
| Speedup | 2.49x |

Added fastp-compatible default per-read quality (-q 15 -u 40) and N-base (-n 5) filters. Warm-cache n=3 interleaved at 4 threads on 500k real Polar PE pairs (ERR10878205, 338 MB FASTQ): surviving read-ID Jaccard vs fastp 1.4.0 rose from 0.9570 to 0.9977 (476,509 shared; 477,461 vs 476,643 pairs; 141.51 Mb vs 141.55 Mb = 99.97% total bases; 99.97% R1 / 99.95% R2 substring-consistent trims); median 1.5338s vs 3.8160s (2.49x faster).

[Benchmark record 27](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/latest/results/parity_all72_410a575.json#L697)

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
