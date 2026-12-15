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
| Input | 20,000 simulated 150bp reads (~30x) from 100 kb of binette_rs_0005 (target=10, min=2, k=31) |
| Size | 20,000 reads (3.00 Mb) from 100 kb polar MAG |
| Reference | BBTools 39.91, bbnorm.sh |
| Agreement | High agreement |
| Kept read count agreement (%) | 97.44 |
| Rust wall time | 0.51 s |
| Reported threads | 2 |
| Comparator wall time | 2.052 s |
| Comparator time ÷ Rust time | 4.02× |

Rust kept 8,347 reads and BBNorm kept 8,139. This compares counts, not membership.

[Benchmark record 8 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json#L143)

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
