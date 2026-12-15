# hyb-asm-rs

Assembly & Polishing · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs)

## Hybrid polishing and gap closure

Uses short-read evidence for local corrections and a separate local de Bruijn graph step for gap closure. The accuracy test compares corrected bases with known truth.

## Included options

**Commands**  `polish`, `gapclose`

| Command | Selected options |
| --- | --- |
| `polish` | `--draft`, `--bam`, `--sam`, `-o`, `--output`, `--min-depth`, `--min-frac`, `--max-ref-frac`, `--max-indel`, `--min-base-qual`, `--insert-filter`, `--no-insert-filter` |
| `gapclose` | `--draft`, `--bam`, `--sam`, `-o`, `--gfa`, `--output`, `--min-gap`, `-k`, `--kmer`, `--flank`, `--max-gap-len`, `--min-kmer-depth` |

<details>
<summary>Additional command-line options</summary>

**polish**  `--low-percentile`, `--high-percentile`, `-t`, `--threads`, `--changes`, `--stats`, `-q`, `--quiet`

**gapclose**  `-t`, `--threads`, `--changes`, `--stats`, `-q`, `--quiet`

</details>

## Excluded options and limits

A full long-read assembler, read mapping and all of Pilon’s structural variant and reporting modes.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | 50 kb synthetic draft with 100 planted errors (70 SNPs, 15 1-bp dels, 15 1-bp ins) + 30x 2x150bp PE reads (5,000 pairs) mapped with minimap2 -ax sr |
| Size | 50 kb draft, 1.50 Mb reads |
| Reference | Known template |
| Agreement | Custom task or no direct upstream run |
| Error correction rate (%) | 100.00 |
| Rust wall time | 0.032 s |
| Reported threads | 2 |
| Upstream wall time | No paired timing |

All 100 planted errors were corrected against a 50 kb truth sequence. Neither upstream polisher was available.

[Benchmark record 35 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json#L629)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for hyb-asm-rs](../docs/deps/hyb-asm-rs.svg)

| Metric | Upstream (Polypolish + Pilon 0.7.1 + 1.24) | Rust (`hyb-asm-rs`) |
| --- | --- | --- |
| Runtime ecosystem | Python, Java (JVM), C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 4 packages | 0 external crates.io dependencies |
| Transitive packages | 69 packages (max depth 4) | 0 runtime packages |
| Artifact / footprint | 677 MB installed closure | 0.94 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (4 packages)</summary>

`libgcc`, `libstdcxx`, `openjdk`, `python`

</details>

## Original software and methods

[Wick and Holt, Polypolish (2022)](https://doi.org/10.1371/journal.pcbi.1009802) · [Walker et al., Pilon (2014)](https://doi.org/10.1371/journal.pone.0112963)
