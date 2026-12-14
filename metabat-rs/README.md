# metabat-rs

Zero-dependency pure-Rust implementation of the core MetaBAT2 metagenomic binning algorithm (Kang et al. 2019, *PeerJ* 7:e7359).

## Algorithm

1. **Canonical 136 RC-merged Tetranucleotide Frequencies (TNF)**: Streams FASTA sequences to count canonical 4-mers, transforms Laplace-smoothed frequencies to unit-L2 Hellinger vectors (`h_k = sqrt(f_k)`), and evaluates length-adjusted TNF same-genome probabilities (`s_tnf = 1 - p_tnf`) accounting analytically for finite-length multinomial sampling variance on short contigs (`1.5–5 kb`).
2. **Multi-Sample Abundance Overlap (`s_abd = 1 - p_abd`)**: Parses JGI `depths.txt` (`mean` + `-var`) or variance-free depth tables, computes exact per-sample Normal/Poisson overlap area across active samples (with Poisson + 10% CV fallback when variance is missing or zero), and combines across active samples via geometric mean with early-exit bounds.
3. **Sparse Adaptive k-NN Graph**: Projects Hellinger TNF (exact top-24 Jacobi PCA) and scaled log-abundance into a compact joint search space, constructs a deterministic parallel forest of manifold-aligned RP-Trees, scores leaf candidates with exact MetaBAT2 edge weights `w(i, j) = s_tnf^(1 - alpha) * s_abd^alpha`, refines neighborhoods via 2-round parallel NN-Descent, and builds a symmetric CSR graph capped at `--max-edges`.
4. **Weighted Label Propagation & Iterative Recruitment**: Runs asynchronous randomized-order label propagation with length-weighted, degree-normalized votes on core contigs (`>= --core-min-len`, default `2500 bp`), enforces connected components, polishes low-affinity outliers, and performs two-pass high-precision iterative recruitment of smaller contigs (`[min_contig_len, core_min_len)`) and unbinned core fragments to core bin centroids before applying `--min-cls-size`.

## Build & Test

```bash
cargo test
cargo build --release
```

## Usage

```bash
# Standard FASTA + JGI depths.txt
metabat-rs -i assembly.fa -a jgi_depths.txt -o bins.tsv \
  --bins-dir bins_fa/ -m 1500 --min-cls-size 200000 --threads 4 --seed 42

# Precomputed TNF + depth features TSV
metabat-rs --features features.tsv -o bins.tsv \
  -m 1500 --min-cls-size 200000 --threads 4 --seed 42
```

## License

MIT
