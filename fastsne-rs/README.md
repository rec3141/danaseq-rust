# fastsne-rs

Visualization & Embedding · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs)

## Two-dimensional embeddings

Projects k-mer or matrix features through a configurable transformation and PCA, followed by Barnes–Hut or exact t-SNE, or UMAP. Neighborhood retention tests local structure even when two maps differ by rotation.

## Included options

FASTA or matrix input, depth weighting, windowed features, PCA dimensions and embedding method.

**Commands**  `embed`

**Selected options**  `--output`, `--fasta`, `--matrix`, `--depths`, `--depth-weight`, `--kmer`, `--min-len`, `--window`, `--step`, `--transform`, `--pca-dims`, `--method`, `--metric`, `--perplexity`, `--theta`, `--max-iter`, `--epochs`, `--early-exag`, `--early-exag-iter`, `--learning-rate`

<details>
<summary>Additional command-line options</summary>

**Options**  `--n-neighbors`, `--min-dist`, `--neg-sample-rate`, `--exact-knn`, `--knn-threshold`, `-o`, `--svg`, `--labels`, `--title`, `--threads`, `--seed`

</details>

## Excluded options and limits

The openTSNE Python object API, fitted-model serialization and a guarantee of identical coordinates to FIt-SNE.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | 300 real metagenomic contigs >=2500 bp from ERR10878205_paired (136-d canonical 4-mer CLR -> 50-d PCA) |
| Size | 300 contigs x 50 PCA dims |
| Reference | FIt-SNE 1.2.1 |
| Agreement | Near-exact agreement |
| 30-neighbor preservation (%) | 64.80 |
| Rust wall time | 0.2278 s |
| Reported threads | 2 |
| Comparator wall time | 3.1949 s |
| Comparator time ÷ Rust time | 14.03× |

FIt-SNE retained 64.81% of the original 30-neighbor sets and scikit-learn retained 64.90% in 28.0346 s. Rust and FIt-SNE shared 78.20% of their embedded neighborhoods.

[Benchmark record 29 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json#L521)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for fastsne-rs](../docs/deps/fastsne-rs.svg)

| Metric | Upstream (UMAP + scikit-learn t-SNE 0.5.11 + 1.8.0) | Rust (`fastsne-rs`) |
| --- | --- | --- |
| Runtime ecosystem | Python, scikit-learn, C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 14 packages | 0 external crates.io dependencies |
| Transitive packages | 48 packages (max depth 4) | 0 runtime packages |
| Artifact / footprint | 622 MB installed closure | 0.86 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (14 packages)</summary>

`_openmp_mutex`, `joblib`, `libgcc`, `libstdcxx`, `numba`, `numpy`, `pynndescent`, `python`, `python_abi`, `scipy`, `setuptools`, `tbb`, `threadpoolctl`, `tqdm`

</details>

## Original software and methods

[Poličar et al., openTSNE](https://doi.org/10.1101/731877) · [Linderman et al., FIt-SNE](https://doi.org/10.1038/s41592-018-0308-4) · [McInnes et al., UMAP](https://doi.org/10.21105/joss.00861)
