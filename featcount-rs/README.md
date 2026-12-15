# featcount-rs

Metatranscriptomics · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs)

## Feature counts and gene depth

Assigns alignments to annotated features and computes count matrices, normalized abundances or depth summaries. The fixture uses hand-calculated counts.

## Included options

**Commands**  `count`, `gene-depths`

**Selected options**  `--bams`, `--annotation`, `--output`, `--samples`, `--feature-type`, `--attr-id`, `--min-mapq`, `--threads`, `--paired`, `--count-read-pairs`, `--strand`, `--min-overlap`, `--multi-mapping`, `--multi-overlap`, `--largest-overlap`, `--fraction`, `--primary`, `--require-both-ends`, `--ignore-chimeric`, `--min-aligned-frac`

<details>
<summary>Additional command-line options</summary>

**Options**  `-a`, `-o`, `-t`, `-g`, `-Q`, `-T`, `-p`, `-s`, `-M`, `-O`, `-B`, `-C`, `--tpm-norm-type`, `--contig-counts`, `-j`, `--skip-del`, `--exclude-flags`, `--min-depth`, `--compat-danaseq`

</details>

## Excluded options and limits

The Rsubread API, transcript reconstruction, read mapping and differential testing.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | Prokaryotic metagenome RNA-seq (ERR10878205 contigs, 2,151 Prodigal CDS genes, 2M aligned reads) |
| Size | 2,151 CDS genes, 2,000,000 aligned reads (16 MB sorted BAM) |
| Reference | featureCounts v2.1.1 (Subread) |
| Agreement | Exact on the reported metric |
| Se and pe exact match pct | 100.00 (2,151/2,151 SE & PE) |
| Rust wall time | 0.1560 s (median of 3 warm-cache interleaved replicates) |
| Reported threads | 4 |
| Upstream wall time | 0.5766 s (median of 3 warm-cache interleaved replicates) |
| Speedup | 3.7x |

Added paired-end mate-level voting for multi-gene fragment overlaps. Warm-cache n=3 interleaved at 4 threads on 2,151 Prodigal CDS: bit-exact 2,151/2,151 (100.0%, r=1.0, MAE=0.0) in ALL 4 modes — SE 2M reads (-s 0: 0.1560s vs 0.5766s = 3.70x; -s 1: 0.1450s vs 0.5458s = 3.76x) and PE 250k pairs (-p --count-read-pairs -s 0: 0.0793s vs 0.2943s = 3.71x; -s 1: 0.0900s vs 0.3051s = 3.39x) vs featureCounts 2.1.1.

[Benchmark record 30](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/latest/results/parity_all72_410a575.json#L784)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for featcount-rs](../docs/deps/featcount-rs.svg)

| Metric | Upstream (Subread featureCounts 2.1.1) | Rust (`featcount-rs`) |
| --- | --- | --- |
| Runtime ecosystem | C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 2 packages | 0 external crates.io dependencies |
| Transitive packages | 4 packages (max depth 3) | 0 runtime packages |
| Artifact / footprint | 66 MB installed closure | 0.91 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (2 packages)</summary>

`libgcc`, `libzlib`

</details>

## Original software and methods

[Liao et al., featureCounts](https://doi.org/10.1093/bioinformatics/btt656)
