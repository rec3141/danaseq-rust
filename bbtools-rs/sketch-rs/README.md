# sketch-rs

Taxonomy & Sketching · **Production** · [All tools](../../CRATES.md) · [Build instructions](../../README.md#building-from-source) · [CLI source](src/main.rs)

## Local sketch comparison

Builds an inverted index for MinHash or FracMinHash sketches. Queries stay local. Correlation of containment estimates measures ranking and scale rather than database interchangeability.

## Included options

**Commands**  `build`, `classify`, `dist`, `info`

| Command | Selected options |
| --- | --- |
| `build` | `--ref-dir`, `--ref`, `--out`, `--taxonomy`, `-o`, `-k`, `--kmer`, `--scaled`, `--sketch-size`, `--per-contig`, `--window`, `-t` |
| `classify` | `--db`, `--in`, `--out`, `-i`, `-o`, `--min-hits`, `--min-ani`, `--min-containment`, `--lca-margin`, `--id-col`, `--extended`, `-t` |
| `dist` | `--in-dir`, `--in`, `--db`, `--out`, `-i`, `-o`, `-k`, `--kmer`, `--scaled`, `--sketch-size`, `--min-ani`, `--include-self` |

<details>
<summary>Additional command-line options</summary>

**build**  `--threads`

**classify**  `--threads`

**dist**  `-t`, `--threads`

</details>

## Excluded options and limits

Remote SendSketch queries and direct loading of the Java sketch server’s databases.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | 50 real Polar MAGs, all-vs-all 1,225 pairs (k=31, bottom-k size=10000) |
| Size | 50 MAGs (128.92 Mb, 1,225 pairs) |
| Reference | comparesketch.sh (BBTools 40.07) |
| Agreement | Near-exact on the reported metric |
| Containment wkid pearson r | 1.0000 |
| Rust wall time | 0.2464 s (median of 3 warm-cache interleaved replicates) |
| Reported threads | 4 |
| Upstream wall time | 3.3151 s (median of 3 warm-cache interleaved replicates) |
| Speedup | 13.45x |

BBTools 40.07 bottom-k=10000 mode (sketch-rs dist --sketch-size 10000 -k 31 -t 4 vs comparesketch.sh alltoall size=10000 autosize=f k=31 threads=4). max_containment vs WKID Pearson r=0.999966 across all 1,225 pairs; ANI MAE=3.369 pp across 83 shared hits.

[Benchmark record 12](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/latest/results/parity_all72_410a575.json#L293)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for sketch-rs](../../docs/deps/sketch-rs.svg)

| Metric | Upstream (BBTools comparesketch.sh 39.80) | Rust (`sketch-rs`) |
| --- | --- | --- |
| Runtime ecosystem | Java (JVM), C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 4 packages | 0 external crates.io dependencies |
| Transitive packages | 69 packages (max depth 5) | 0 runtime packages |
| Artifact / footprint | 695 MB installed closure | 0.79 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (4 packages)</summary>

`bzip2`, `libgcc`, `openjdk`, `samtools`

</details>

## Original software and methods

[Brian Bushnell, BBMap and the BBTools suite](https://bbmap.org/)
