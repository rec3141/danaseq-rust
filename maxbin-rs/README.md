# maxbin-rs

Zero-dependency pure-Rust MaxBin2-inspired metagenomic binner (inspired by Wu et al. 2016).

## Algorithm

1. **Canonical 136 RC-merged Tetranucleotide Frequencies (TNF)**: Streams plain or gzip-compressed FASTA sequences (`-min_contig_length`, default `1000 bp`) to compute canonical 4-mer frequencies in Euclidean (`--tnf-metric euclidean`, default) or CLR (`--tnf-metric clr`) space, scored via analytic length-adjusted one-sided Gaussian curves combining biological dispersion with finite-length `1/L` sampling variance.
2. **Abundance Likelihood Model**: Parses MaxBin2 two-column abundance files, `-abund_list` manifests, or MetaBAT2 JGI depth tables. Models single-sample coverage via a Negative Binomial PMF and multi-sample coverage via a diagonal `log1p(depth)` Gaussian with empirical-Bayes variance shrinkage. When abundance inputs are supplied, contigs below `--min-depth` (default `1e-6`) are excluded from binning, and missing depth rows emit warnings (0% overlap errors).
3. **Marker-Guided or Unseeded EM Clustering**:
   - With `--markers` (JSON, `contig\tmarker` TSV, or HMMER tblout) or `--hmm-bin`/`--hmm-db`, estimates `K` and selects seed contigs using either the 107-marker bacterial set or the 40 universal prokaryotic single-copy genes (`-markerset 40`, collapsing PFAM/TIGR/COG aliases to 40 canonical gene IDs).
   - Without markers, initializes centroids via an unseeded TNF + depth density-peak fallback.
   - Runs Expectation-Maximization (`-max_iteration`, default `50`) with a uniform background outlier class (`0.05 / K`), assigns contigs meeting `-prob_threshold` (default `0.9`), and applies post-EM marker-guided chimera splitting.

## Differences from Upstream MaxBin2

`maxbin-rs` is MaxBin2-inspired rather than a drop-in clone of C++/Perl MaxBin2:
- **TNF distance model:** Uses analytic `sqrt(a^2 + b/L)` one-sided intra-genome Gaussian curves (with Euclidean or CLR metrics) rather than Wu et al. 2014's exact empirical lookup tables.
- **Abundance & outlier model:** Uses Negative Binomial (1-sample) or diagonal `log1p`-Gaussian (multi-sample) likelihoods plus a `0.05 / K` background outlier class.
- **Marker-free fallback:** Supports unseeded density-peak initialization when no marker annotations or external HMM tools are provided.

## Build & Test

```bash
cargo test --release
cargo build --release
```

## Usage

```bash
maxbin-rs -contig assembly.fa -abund depths.txt -out out/bin \
  -min_contig_length 1000 -thread 4 --seed 42
```

## License

MIT
