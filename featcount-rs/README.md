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
| Per gene exact match pct | 100.00 |
| Rust wall time | 0.3411 s (median of 3 warm-cache interleaved replicates) |
| Reported threads | 4 |
| Upstream wall time | 1.0888 s (median of 3 warm-cache interleaved replicates) |
| Speedup | 3.19x |

Bit-exact 2,151/2,151 (100.0%) per-gene count agreement in both unstranded (-s 0: Pearson r=1.000000, MAE=0.0, 1,886,360 assigned reads, median 0.3411s vs 1.0888s, 3.19x faster) and forward-stranded (-s 1: 2,151/2,151 exact, 1,790,672 assigned reads, median 0.3699s vs 1.1626s, 3.14x faster) modes at 4 threads. Additional paired-end fragment check (-p --countReadPairs, 500k reads / 250k pairs): Pearson r=0.9730 default (featcount-rs flags fragments touching a second closely spaced prokaryotic CDS as Unassigned_Ambiguity: 34,325 vs 2,866) rising to r=0.9987 (MAE 1.48) with --largest-overlap.

[Benchmark record 30 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/fe1cf3a547d1bc44e6c3aa95888fe42af0cce364/results/parity_all72_410a575.json#L580)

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
