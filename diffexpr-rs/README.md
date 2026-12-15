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
| Input | Simulated 15,000-gene x 12-sample (6 treatment vs 6 control) negative-binomial metatranscriptomic count matrix (1,500 UP, 1,500 DOWN at log2FC=+-2.0, 12,000 null; size factors 0.76-1.35; mean-dependent dispersion alpha=0.08+1.5/mu) |
| Size | 15,000 genes x 12 samples |
| Reference | DESeq2 1.50.2 + edgeR 4.10.7 (R 4.5.3) |
| Agreement | Near-exact on the reported metric |
| Log2fc pearson r vs deseq2 | 1.0000 |
| Rust wall time | 0.1331 s (median of 3 warm-cache interleaved replicates) |
| Reported threads | 2 |
| Upstream wall time | 14.5637 s (median of 3 warm-cache interleaved replicates) |
| Speedup | 109.42x |

Head-to-head benchmark on identical 15,000 x 12 count matrix (min_count=10, all 15,000 genes tested; DE threshold BH padj<0.05 & |log2FC|>=1.0). OS page cache warmed + 1 untimed warmup pass before 3 interleaved replicates (diffexpr-rs nb-ql -t 2, DESeq2 MulticoreParam(2), edgeR glmQLFTest x3): diffexpr-rs median 0.1331s (range 0.0915-0.1641s) vs DESeq2 median 14.5637s (range 12.8754-15.1498s; 109.4x speedup) and edgeR median 3.7348s (replicates [3.62, 3.7348, 4.266]; 28.1x speedup). vs DESeq2 1.50.2: log2FC Pearson r=0.999997 (MAE=0.000937), BH padj r=0.995750 (-log10 padj r=0.972280), DE-call Jaccard=0.995972 (2,967 vs 2,979, intersection=2,967; padj<0.05-only Jaccard=0.9706). vs edgeR 4.10.7 QLFTest: log2FC Pearson r=0.999900 (MAE=0.007417), BH padj r=0.997489 (-log10 padj r=0.988221), DE-call Jaccard=0.991642 (2,967 vs 2,990, intersection=2,966; padj<0.05-only Jaccard=0.9832). For reference, DESeq2 vs edgeR had log2FC r=0.999885 (MAE=0.007807) and DE-call Jaccard=0.995654. Ground-truth DE recovery (3,000 DE / 12,000 null): diffexpr-rs TP=2,948, FP=19, FN=52, TN=11,981 (sens=0.9827, spec=0.9984, F1=0.9881); DESeq2 F1=0.9891 (sens=0.9857, spec=0.9982); edgeR F1=0.9910 (sens=0.9893, spec=0.9982).

[Benchmark record 24 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/fe1cf3a547d1bc44e6c3aa95888fe42af0cce364/results/parity_all72_410a575.json#L450)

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
