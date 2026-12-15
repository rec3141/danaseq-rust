# fastqc-rs

Read QC & Preprocessing · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs)

## Read quality reports

Accumulates quality statistics while streaming FASTQ. Interleaved input can produce separate mate reports in one pass. The benchmark compares module status calls.

## Included options

Interleaved reads, grouped bases, HTML and ZIP reports, extracted reports and a combined JSON summary.

**Selected options**  `-o`, `--outdir`, `-t`, `--threads`, `--interleaved`, `--prefix`, `--json`, `--extract`, `--noextract`, `--no-zip`, `--nogroup`, `--expgroup`, `--nano`, `--max-reads`, `-q`, `--quiet`

## Excluded options and limits

The interactive Java GUI and support for all FastQC input formats such as BAM.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | ERR15799235 R1 first 500,000 real Polar reads (gzipped FASTQ) |
| Size | 500,000 reads (85.00 Mb, 170 bp) |
| Reference | fastqc (FastQC v0.12.1) |
| Agreement | Exact on the reported metric |
| Module status agreement | 1.0000 |
| Rust wall time | 1.0220 s (median of 3 warm-cache interleaved replicates) |
| Reported threads | 4 |
| Upstream wall time | 6.1720 s (median of 3 warm-cache interleaved replicates) |
| Speedup | 6.04x |

FastQC v0.12.1 at -t 4. 10/10 module PASS/WARN/FAIL statuses matched identically; Basic Statistics exact (500,000 reads, 170 bp); per-base mean Phred Q across all 42 position bins max_abs_diff=0.000000.

[Benchmark record 28](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/latest/results/parity_all72_410a575.json#L726)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for fastqc-rs](../docs/deps/fastqc-rs.svg)

| Metric | Upstream (FastQC 0.12.1) | Rust (`fastqc-rs`) |
| --- | --- | --- |
| Runtime ecosystem | Java (JVM), Perl, C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 4 packages | 0 external crates.io dependencies |
| Transitive packages | 64 packages (max depth 5) | 0 runtime packages |
| Artifact / footprint | 658 MB installed closure | 0.77 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (4 packages)</summary>

`font-ttf-dejavu-sans-mono`, `fontconfig`, `openjdk`, `perl`

</details>

## Original software and methods

[Andrews, FastQC software](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/)
