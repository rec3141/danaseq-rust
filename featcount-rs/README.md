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
| Input | Synthetic 2-contig 20-CDS GFF3 + 2 BAMs (5,640 reads incl. sense, antisense, intergenic, MAPQ=5) |
| Size | 20 genes x 2 samples (5,640 reads) |
| Reference | Hand-calculated counts |
| Agreement | Custom task or no direct upstream run |
| Exact count match rate | 1.0000 |
| Rust wall time | 0.0019 s |
| Reported threads | 2 |
| Upstream wall time | No paired timing |

Counts agreed with all 40 hand-calculated values. No featureCounts binary was available.

[Benchmark record 30 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json#L539)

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
