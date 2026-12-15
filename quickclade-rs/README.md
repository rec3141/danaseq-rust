# quickclade-rs

Taxonomy & Sketching · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs)

## Offline clade assignment

Combines composition spectra, containment sketches and ribosomal evidence. A Rust index replaces Java spectra files. Assignment is per contig by default, which can change comparisons against whole-file labels.

## Included options

**Commands**  `build`, `classify`, `inspect`

**Selected options**  `--manifest`, `--out`, `--scale`, `--threads`, `--genomes`, `--taxonomy`, `--allow-unmatched`, `--db`, `--in`, `--mode`, `--c2b`, `--min-len`, `--shortlist`, `--min-conf`, `--no-sketch`, `--no-ssu`, `--check-bin-consistency`, `--consistency-out`, `--min-contig-len`

## Excluded options and limits

Reading upstream spectra files, remote reference service requests and guaranteed nearest-reference identity.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | 5 real polar MAGs (binette_rs_0001..0005.fa from polar41_bins) against 36-MAG custom polar clade DB (derep/bins) |
| Size | 36 reference MAGs (88.2 Mb) + 5 query MAGs (11.7 Mb) |
| Reference | quickclade.sh + cladeloader.sh |
| Agreement | Different algorithm |
| Nearest ref agreement (%) | 60.00 |
| Rust wall time | 0.07 s |
| Reported threads | 2 |
| Comparator wall time | 2.44 s |
| Comparator time ÷ Rust time | 34.86× |

The programs agreed on three of five nearest references with a shared custom collection. Reference preparation took 0.33 s and 3.62 s respectively.

[Benchmark record 60 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json#L1079)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for quickclade-rs](../docs/deps/quickclade-rs.svg)

| Metric | Upstream (BBTools quickclade.sh 39.80) | Rust (`quickclade-rs`) |
| --- | --- | --- |
| Runtime ecosystem | Java (JVM), C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 4 packages | 0 external crates.io dependencies |
| Transitive packages | 69 packages (max depth 5) | 0 runtime packages |
| Artifact / footprint | 695 MB installed closure | 0.97 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (4 packages)</summary>

`bzip2`, `libgcc`, `openjdk`, `samtools`

</details>

## Original software and methods

[Brian Bushnell, BBMap and the BBTools suite](https://bbmap.org/)
