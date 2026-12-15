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
| Input | 10 polar MAGs (binette_rs_0001..0005 + err_binette_001..005), all-vs-all 45 pairs (k=31, size=10000) |
| Size | 10 MAGs (23.02 MB, 45 pairs) |
| Reference | BBTools 39.91, comparesketch.sh |
| Agreement | Near-exact agreement |
| Containment WKID Pearson r | 1.0000 |
| Rust wall time | 0.079 s |
| Reported threads | 2 |
| Comparator wall time | 1.885 s |
| Comparator time ÷ Rust time | 23.86× |

The unrounded correlation for containment versus weighted k-mer identity was 0.999963 across 45 pairs. Default FracMinHash took 0.061 s.

[Benchmark record 12 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json#L215)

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
