# maxbin-rs

Metagenomic Binning · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs)

## Abundance and composition binning

Models tetranucleotide features with a length adjustment and fits abundance distributions across samples. Marker-based initialization can change the number of clusters. The partial-chromosome test produced divergent partitions.

## Included options

FASTA or feature input, abundance, optional markers and bin FASTA export.

**Selected options**  `--markers`, `--features`, `--fasta`, `--depths`, `--out`, `--write-fasta`, `--out-bins-dir`, `--bin-prefix`, `--threads`, `--hmm-bin`, `--hmm-db`, `--orf-bin`, `--min-bin-bp`, `--min-depth`, `--tnf-metric`, `--seed`

<details>
<summary>Additional command-line options</summary>

**Options**  `-i`, `-a`, `-o`, `-m`, `-t`, `-v`

</details>

## Excluded options and limits

The MaxBin Perl wrapper’s external marker search, upstream model files and guaranteed reproduction of its seed choices.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | zymo5_syn (5 Zymo bacterial chromosomes, 4 simulated samples) |
| Size | 7.50 Mb (542 contigs >= 4 kb) |
| Reference | MaxBin 2.2.7 (run_MaxBin.pl) |
| Agreement | Different algorithm |
| Adjusted Rand index versus upstream | 0.3573 |
| Rust wall time | 0.053 s |
| Reported threads | 2 |
| Comparator wall time | 4.642 s |
| Comparator time ÷ Rust time | 87.58× |

MaxBin found two marker seeds in the partial chromosome fixture and returned two bins for five genomes. The low ARI reflects a real difference in partitions.

[Benchmark record 45 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json#L809)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for maxbin-rs](../docs/deps/maxbin-rs.svg)

| Metric | Upstream (MaxBin2 2.2.7) | Rust (`maxbin-rs`) |
| --- | --- | --- |
| Runtime ecosystem | Python, R, Perl, C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 11 packages | 0 external crates.io dependencies |
| Transitive packages | 171 packages (max depth 6) | 0 runtime packages |
| Artifact / footprint | 2.50 GB installed closure | 0.94 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (11 packages)</summary>

`bowtie2`, `fraggenescan`, `hmmer`, `idba`, `libgcc`, `libstdcxx`, `perl`, `perl-libwww-perl`, `r-base`, `r-gplots`, `tar`

</details>

## Original software and methods

[Wu et al., MaxBin 2.0](https://doi.org/10.1093/bioinformatics/btv638)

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
