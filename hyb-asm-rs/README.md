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
| Input | Real bacterial genome draft (1.50 Mb, 5 contigs, 900 planted SNP/indel errors, 36x Illumina PE) |
| Size | 1.50 Mb draft (5 contigs), 180,000 PE pairs (136 MB SAM) |
| Reference | Polypolish 0.7.1 |
| Agreement | Near-exact on the reported metric |
| Pairwise polished identity pct | 100.00 |
| Rust wall time | 1.1689 s (median of 3 warm-cache interleaved replicates) |
| Reported threads | 1 |
| Upstream wall time | 2.0514 s (median of 3 warm-cache interleaved replicates) |
| Speedup | 1.75x |

Identical bwa mem -a SAM alignment fed to both polishers at matched 1 thread (Polypolish polish is single-threaded; hyb-asm-rs at -t 4 median 1.5872s). hyb-asm-rs fixed 900/900 (100.00%) planted errors (600 SNPs + 150 1-3 bp insertions + 150 1-3 bp deletions; 0 false edits; 5/5 contigs bit-identical to truth; 100.000000% identity). Polypolish fixed 898/900 (99.78%; 2 indels / 5 bp remaining; 0 false edits; 4/5 contigs bit-identical; 99.999667% identity). Pairwise identity between hyb-asm-rs and Polypolish polished assemblies: 99.999667%. 1.75x faster.

[Benchmark record 35 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/fe1cf3a547d1bc44e6c3aa95888fe42af0cce364/results/parity_all72_410a575.json#L690)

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
