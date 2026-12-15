# bbnorm-rs

Read QC & Preprocessing · **Production** · [All tools](../../CRATES.md) · [Build instructions](../../README.md#building-from-source) · [CLI source](src/main.rs)

## Coverage normalization and correction

Estimates depth from the k-mer spectrum, then normalizes coverage, corrects reads or builds unitigs. Sampling makes the retained count more informative than file order.

## Included options

**Commands**  `norm`, `correct`, `assemble`

**Selected options**  `--in`, `--in2`, `--out`, `--out2`, `-k`, `--mem-mb`, `--threads`, `--seed`, `--interleaved`, `--min-qual`, `--target`, `--hist`, `--peaks`, `--min-solid`, `--err-ratio`, `--min-contig`

## Excluded options and limits

Full Tadpole scaffolding, the Java memory manager and guaranteed per-read agreement with BBNorm.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | Real Polar ERR10878205 SE reads (200k reads) + 100k PE pairs + 20k sim 30x reads |
| Size | 200,000 real Polar reads (30.2 Mb) |
| Reference | bbnorm.sh |
| Agreement | Near-exact on the reported metric |
| Kept read count agreement pct | 98.27 |
| Rust wall time | 1.6249 s (median of 3 warm-cache interleaved replicates) |
| Reported threads | 4 |
| Upstream wall time | 4.4478 s (median of 3 warm-cache interleaved replicates) |
| Speedup | 2.74x |

Added per-unit canonical k-mer dedup (rdk=t), BBNorm 54th-percentile depth proxy (dp=54.0), and lower-mate PE depth (uld=t). Warm-cache n=3 interleaved at 4 threads on 200k real Polar SE reads: kept-count agreement vs bbnorm.sh 98.27% (4,965 vs 4,879; 99.92% vs passes=1), median 1.6249s vs 4.4478s (2.74x faster). On 20k sim 30x: 98.94% agreement (0.2953s vs 1.6846s, 5.70x). On 100k real Polar PE pairs: fixed 6.1x overlap inflation (16.35% -> 96.86%, 2,262 vs 2,191 pairs).

[Benchmark record 8](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/latest/results/parity_all72_410a575.json#L188)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for bbnorm-rs](../../docs/deps/bbnorm-rs.svg)

| Metric | Upstream (BBTools bbnorm.sh / tadpole.sh 39.80) | Rust (`bbnorm-rs`) |
| --- | --- | --- |
| Runtime ecosystem | Java (JVM), C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 4 packages | 0 external crates.io dependencies |
| Transitive packages | 69 packages (max depth 5) | 0 runtime packages |
| Artifact / footprint | 695 MB installed closure | 0.98 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (4 packages)</summary>

`bzip2`, `libgcc`, `openjdk`, `samtools`

</details>

## Original software and methods

[Brian Bushnell, BBMap and the BBTools suite](https://bbmap.org/)
