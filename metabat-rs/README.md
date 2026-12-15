# metabat-rs

Metagenomic Binning · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs)

## Graph-based metagenomic binning

Combines Hellinger-transformed tetranucleotide frequencies with abundance overlap on a sparse neighbor graph. A recruitment pass handles shorter contigs after core clustering.

## Included options

Depth or precomputed feature input, minimum and core lengths, graph thresholds, seeded runs and FASTA export.

**Selected options**  `--core-min-len`, `--features`, `--fasta`, `--depths`, `--out`, `--bins-dir`, `--bin-prefix`, `--min-contig-len`, `--min-cls-size`, `--min-s`, `--minCV`, `--minCVSum`, `--max-edges`, `--threads`, `--seed`, `--no-add`

<details>
<summary>Additional command-line options</summary>

**Options**  `-m`, `-i`, `-a`, `-o`, `-s`, `-x`, `-t`

</details>

## Excluded options and limits

MetaBAT2’s fitted Euclidean probability curves and exact graph construction or cluster numbering.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | ERR10878205_paired |
| Size | 27.7 Mb (16,905 contigs >= 1 kb) |
| Reference | metabat2 2.12.1 |
| Agreement | Different algorithm / stage scope |
| Ari shared contigs | 0.6745 |
| Rust wall time | 0.2970 s |
| Reported threads | 2 |
| Upstream wall time | 14.5950 s |
| Speedup | 49.14x |

Matched -m 2500 --seed 42: metabat2 produced 5 bins (1,154 contigs, 4.26 Mb) in 14.595s vs metabat-rs 7 bins (1,273 contigs, 4.61 Mb) in 0.297s (49x faster); 1,131 shared contigs (4.15 Mb, 97.4% of upstream binned bp), ARI(shared)=0.6745, ARI(>=2500bp)=0.6390. Default metabat-rs (-m 1500 --core-min-len 2500) binned 3,589 contigs (8.92 Mb, 7 bins) in 0.363s while metabat2 -m 1500 timed out (>60s). Uses Hellinger 4-mer + gated geometric-mean graph + weighted LPA.

[Benchmark record 46](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/latest/results/parity_all72_410a575.json#L1206)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for metabat-rs](../docs/deps/metabat-rs.svg)

| Metric | Upstream (MetaBAT2 2.18) | Rust (`metabat-rs`) |
| --- | --- | --- |
| Runtime ecosystem | Perl, C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 9 packages | 0 external crates.io dependencies |
| Transitive packages | 34 packages (max depth 5) | 0 runtime packages |
| Artifact / footprint | 365 MB installed closure | 0.74 MB ELF binary (OS `libc`/`libm`/`libgcc_s` only) |

<details>
<summary>Upstream direct dependencies (9 packages)</summary>

`_openmp_mutex`, `boost-cpp`, `htslib`, `libdeflate`, `libgcc`, `libgomp`, `libstdcxx`, `libzlib`, `perl`

</details>

## Original software and methods

[Kang et al., MetaBAT2 (2019)](https://doi.org/10.7717/peerj.7359)

## Algorithm

1. **Canonical 136 RC-merged Tetranucleotide Frequencies (TNF)**: Streams FASTA sequences to count canonical 4-mers, transforms Laplace-smoothed frequencies to unit-L2 Hellinger vectors (`h_k = sqrt(f_k)`), and evaluates length-adjusted TNF same-genome probabilities (`s_tnf = 1 - p_tnf`) via an analytic finite-length multinomial variance logistic (`sqrt(0.0144 + v_samp)`) on short contigs (`1.5–5 kb`).
2. **Multi-Sample Abundance Overlap (`s_abd = 1 - p_abd`)**: Parses JGI `depths.txt` (`mean` + `-var`) or variance-free depth tables, filters low-coverage contigs via `-x/--minCV` and `--minCVSum` (default `1.0`), computes per-sample Normal/Poisson overlap area across active samples (with Poisson + 10% CV fallback when variance is missing or zero), and combines across active samples via geometric mean with early-exit bounds.
3. **Sparse Adaptive k-NN Graph**: Projects Hellinger TNF (exact top-24 Jacobi PCA) and scaled log-abundance into a compact joint search space, constructs a deterministic parallel forest of manifold-aligned RP-Trees (or exact all-pairs for `<= 2000` core contigs), scores candidates with gated geometric-mean edge weights `w(i, j) = s_tnf^(1 - alpha(M)) * s_abd^alpha(M)` (`min_s_tnf`, `min_s_abd`, `--min-s`), refines neighborhoods via 2-round parallel NN-Descent, and builds a strictly symmetric CSR graph capped at `--max-edges`.
4. **Weighted Label Propagation & Iterative Recruitment**: Runs asynchronous randomized-order label propagation with length-weighted, degree-normalized votes on core contigs (`>= --core-min-len`, default `2500 bp`), enforces connected components, polishes low-affinity outliers, and performs two-pass high-precision iterative recruitment of smaller contigs (`[min_contig_len, core_min_len)`, default `[1500, 2500)`) and unbinned core fragments to core bin centroids before applying `--min-cls-size`.

## Differences from Upstream MetaBAT2

`metabat-rs` is MetaBAT2-inspired rather than a drop-in clone of C++ MetaBAT2:
- **TNF probability model:** Uses unit-L2 Hellinger TNF vectors and an analytic finite-length variance logistic (`sqrt(0.0144 + v_samp)`) instead of MetaBAT2's Euclidean TNF distance with empirical log-length polynomial logistic curves.
- **Edge scoring & gates:** Combines TNF and abundance via `w = s_tnf^(1 - alpha(M)) * s_abd^alpha(M)` with sample-count-dependent `alpha(M)` (`0.40` single-sample, `min(0.60, 0.45 + 0.05 * ln(M))` multi-sample) and per-modality specificity gates (`min_s_tnf`, `min_s_abd`).
- **Default `-m 1500`:** Loads contigs `>= 1500 bp` by default, using contigs `>= --core-min-len` (`2500 bp`, matching MetaBAT2's default `-m 2500`) for core graph clustering and recruiting `[1500, 2500)` contigs in the post-LPA recruitment pass (disabled with `--no-add`).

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
