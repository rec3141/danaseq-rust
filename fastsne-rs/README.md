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
| Input | 10,000 real Polar metagenomic contigs >=2,500 bp (ERR15799242_paired; 136-d canonical 4-mer CLR + log-depth -> 50-d PCA) |
| Size | 10,000 contigs >=2.5 kb (52.09 Mb) x 50 PCA dims |
| Reference | FIt-SNE 1.2.1 (fast_tsne) |
| Agreement | Near-exact on the reported metric |
| Knn30 preservation pct | 24.65 |
| Rust wall time | 6.1677 s (median of 3 warm-cache interleaved replicates) |
| Reported threads | 4 |
| Upstream wall time | 13.0678 s (median of 3 warm-cache interleaved replicates) |
| Speedup | 2.12x |

Interleaved n=3 benchmark (4 threads, page-cache warmed) on shared 10,000 x 50 PCA matrix from real Polar assembly ERR15799242_paired (>=2.5 kb contigs, TNF CLR + log1p depth; perplexity=30, theta=0.5, max_iter=750, seed=42). k=30 neighborhood preservation: fastsne-rs=24.65% vs FIt-SNE 1.2.1=24.33% (delta=+0.31 pp); k=15 preservation: 24.69% vs 24.33%. Pairwise embedding overlap Rust<->FIt-SNE: 69.76% (k=30), 66.83% (k=15). Median wall time: 6.1677s vs 13.0678s (2.12x).

[Benchmark record 29](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/latest/results/parity_all72_410a575.json#L755)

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
