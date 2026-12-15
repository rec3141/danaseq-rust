# diffexpr-rs

Metatranscriptomics · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs)

## Differential expression and enrichment

Combines size-factor normalization with negative-binomial quasi-likelihood or voom-style inference. Enrichment uses a separate exact test. The reference run used an R quasi-Poisson fit.

## Included options

**Commands**  `de`, `enrich`

| Command | Selected options |
| --- | --- |
| `de` | `--counts`, `--metadata`, `--contrast`, `-o`, `--output`, `--min-count`, `--alpha`, `--lfc-thresh`, `--method`, `--summary`, `--bins`, `--gff` |
| `enrich` | `--de`, `--terms`, `-o`, `--output`, `--term-names`, `--gene-col`, `--term-col`, `--name-col`, `--alpha`, `--lfc-thresh`, `--enrich-alpha`, `--min-term-size` |

<details>
<summary>Additional command-line options</summary>

**de**  `--mag-output`, `-t`, `--threads`

**enrich**  `--max-term-size`, `--min-overlap`, `--universe`, `--summary`, `-t`, `--threads`

</details>

## Excluded options and limits

An R formula interpreter, serialized Bioconductor objects and equivalence to the three upstream packages’ full inference pipelines.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | Simulated 500-gene x 6-sample (3 treat vs 3 ctrl) NB count matrix (50 UP, 50 DOWN log2FC=+-2.0, 400 null) |
| Size | 500 genes x 6 samples |
| Reference | R stats::glm, quasi-Poisson |
| Agreement | Custom task or no direct upstream run |
| Pearson correlation of log₂ fold changes | 0.9993 |
| Rust wall time | 0.0199 s |
| Reported threads | 2 |
| Comparator wall time | 0.853 s |
| Comparator time ÷ Rust time | 42.86× |

The time ratio compares the Rust and R fits, not runtimes for DESeq2, edgeR or limma. The correlation measures log₂ fold changes.

[Benchmark record 24 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json#L431)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for diffexpr-rs](../docs/deps/diffexpr-rs.svg)

| Metric | Upstream (DESeq2 1.50.2) | Rust (`diffexpr-rs`) |
| --- | --- | --- |
| Runtime ecosystem | R, C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 20 packages | 0 external crates.io dependencies |
| Transitive packages | 135 packages (max depth 5) | 0 runtime packages |
| Artifact / footprint | 1.64 GB installed closure | 0.93 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (20 packages)</summary>

`bioconductor-biobase`, `bioconductor-biocgenerics`, `bioconductor-biocparallel`, `bioconductor-genomicranges`, `bioconductor-iranges`, `bioconductor-matrixgenerics`, `bioconductor-s4vectors`, `bioconductor-summarizedexperiment`, `libblas`, `libgcc`, `liblapack`, `liblzma`, `libstdcxx`, `libzlib`, `r-base`, `r-ggplot2`, `r-locfit`, `r-matrixstats`, `r-rcpp`, `r-rcpparmadillo`

</details>

## Original software and methods

[Love et al., DESeq2 (2014)](https://doi.org/10.1186/s13059-014-0550-8) · [Robinson et al., edgeR (2010)](https://doi.org/10.1093/bioinformatics/btp616) · [limma software](https://doi.org/10.18129/B9.bioc.limma)
