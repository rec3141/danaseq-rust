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
| Agreement | High agreement on the reported metric |
| Surviving read id jaccard | 0.9570 |
| Rust wall time | 3.7695 s (median of 3 warm-cache interleaved replicates) |
| Reported threads | 4 |
| Upstream wall time | 7.7576 s (median of 3 warm-cache interleaved replicates) |
| Speedup | 2.06x |

Matched PE adapter trimming + 5'/3' Q15 quality trimming + minlen 50 bp at 4 threads (fastprep-rs --no-dedupe --no-phix --no-entropy --qtrim 15 --qtrim-mode rl --minlen 50; fastp --detect_adapter_for_pe --cut_front --cut_tail -W 4 -M 15 -l 50 --disable_trim_poly_g). Surviving pairs: 497,953 (147.56 Mb) vs 476,643 (141.55 Mb); 476,596 shared pairs (99.99% of fastp surviving pairs retained by fastprep-rs; Jaccard 0.95702). On shared pairs: 99.97% R1 / 99.95% R2 substring-consistent trims, 74.6% R1 / 70.2% R2 exact match, mean length diff 0.34 bp R1 / 0.41 bp R2; extra ~21.3k pairs dropped by fastp come from fastp's default -u 40 unqualified-base filter and Mott vs 4-bp sliding-window trimming. 2.06x faster.

[Benchmark record 27 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/fe1cf3a547d1bc44e6c3aa95888fe42af0cce364/results/parity_all72_410a575.json#L515)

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
