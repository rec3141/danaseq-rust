# semibin-rs

Metagenomic Binning · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs)

## Self-supervised contig binning

Learns a contrastive representation from must-link and cannot-link evidence and clusters a neighbor graph. The comparison uses contigs shared by both assignments.

## Included options

FASTA with depth input or precomputed features, marker constraints, saved features and bin output.

**Selected options**  `--min-len`, `--features`, `--fasta`, `--depths`, `--out`, `--save-features`, `--markers`, `--out-bins-dir`, `--bin-prefix`, `--ml-min-len`, `--min-bin-bp`, `--threads`, `--seed`, `--epochs`, `--knn`, `--objective`, `--resolution`, `--restarts`

## Excluded options and limits

Pretrained SemiBin environment checkpoints, GPU execution and FASTA bin export in features-only mode.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | ERR10878205_paired |
| Size | 27.7 Mb (16,905 contigs >= 1 kb) |
| Reference | SemiBin2 2.2.0 |
| Agreement | Different algorithm / stage scope |
| Ari shared contigs | 0.7486 |
| Rust wall time | 0.5760 s |
| Reported threads | 2 |
| Upstream wall time | 12.1280 s |
| Speedup | 21.06x |

Matched min-len 2500 (SemiBin2 auto-selected min_len=2500 with --depth-metabat2 --environment global --random-seed 42, running on CUDA GPU): both produced 8 bins; SemiBin2 binned 1,398 contigs (5.10 Mb) in 12.128s vs semibin-rs (2 CPU threads) 1,467 contigs (5.52 Mb) in 0.576s (21x faster). 1,276 shared contigs (4.71 Mb, 92.5% of upstream bp), ARI(shared)=0.7486, ARI(>=2500bp)=0.6391. Default semibin-rs (--min-len 2000) binned 2,691 contigs (8.30 Mb, 10 bins) in 0.765s.

[Benchmark record 64](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/latest/results/parity_all72_410a575.json#L1671)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for semibin-rs](../docs/deps/semibin-rs.svg)

| Metric | Upstream (SemiBin2 2.2.0) | Rust (`semibin-rs`) |
| --- | --- | --- |
| Runtime ecosystem | Python, PyTorch, CUDA, C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 15 packages | 0 external crates.io dependencies |
| Transitive packages | 149 packages (max depth 6) | 0 runtime packages |
| Artifact / footprint | 9.31 GB installed closure | 0.87 MB ELF binary (OS `libc`/`libm`/`libgcc_s` only) |

<details>
<summary>Upstream direct dependencies (15 packages)</summary>

`bedtools`, `coloredlogs`, `hmmer`, `numexpr`, `numpy`, `pandas`, `prodigal`, `python`, `python-igraph`, `pytorch`, `pyyaml`, `requests`, `samtools`, `scikit-learn`, `tqdm`

</details>

## Original software and methods

[SemiBin2, Bioinformatics (2023)](https://doi.org/10.1093/bioinformatics/btad209)

## Algorithm (v0.2.0)

1. **Stage 1 — Parallel Canonical 136-dim TNF + Depth Extraction (`std::thread::scope`)**
   - Canonical 4-mer counts with Laplace `+1` smoothing, centered log-ratio (CLR) transform, dataset centering, and L2 normalization.
   - Supports MetaBAT2 JGI depth tables (`jgi_summarize_bam_contig_depths`, single- or multi-sample with variance) and plain `contig\tdepth` TSVs.
   - Single-sample depth features combine standardized `log2(depth + 0.25)` and optional log coefficient-of-variation; multi-sample features preserve both scale and profile via globally scaled standardized log-depths, L2-normalized relative abundance profiles, and standardized log total depth.
   - Splits long contigs (`>= 4000 bp`, plus extra splits for `>= 16 kb`) into non-overlapping halves sharing depth to form self-supervised must-link pairs.

2. **Stage 2 — Self-Supervised Contrastive MLP Encoder (`D_in -> 128 -> 64`)**
   - Two-layer MLP with LayerNorm, LeakyReLU, and L2-normalized 64-d unit-sphere embeddings.
   - Trained via deterministic multi-threaded mini-batch AdamW optimizing must-link cosine attraction (`1 - cos`) plus divergent (abundance-weighted multi-sample depth and TNF) and optional marker-conflict cannot-link cosine margin repulsion.

3. **Stage 3 — IVF-Accelerated kNN Affinity Graph + Multi-Level Leiden Clustering**
   - Builds a symmetric mutual-boosted kNN graph in the learned 64-d embedding space weighted by raw TNF agreement and abundance-weighted multi-sample log-depth + cosine compatibility (or symmetric Gaussian KL when variance is provided).
   - Uses exact search for assemblies up to 10,000 contigs and a deterministic spherical k-means inverted file (IVF) index for larger assemblies, with exact `O(1)` bitset marker-conflict pruning when `--markers` is supplied.
   - Clusters via parallel multi-restart multi-level Leiden (fast queue-based local moving, connected subset refinement, and coarsening) optimizing the two-level Map Equation (`--objective map`, default), Constant Potts Model (`--objective cpm`), or modularity (`--objective modularity`) with tunable `--resolution`.
   - Optional recursive SCG marker-aware reclustering (`--markers`) splits chimeric bins with duplicated single-copy markers by maximizing CheckM-style marker quality across induced-subgraph Leiden, single-contig chromosome isolation, and marker-seeded length-weighted k-means, followed by minimum bin size filtering (`--min-bin-bp`, default `200000`).

## Differences from Upstream SemiBin2

`semibin-rs` is SemiBin2-inspired rather than a bit-for-bit clone of Python SemiBin2:
- **Contrastive objective:** Uses must-link cosine attraction (`1 - cos`) plus divergent-pair and optional marker-conflict cosine margin-0 hinge repulsion over a `D_in -> 128 -> 64` LayerNorm MLP, rather than SemiBin2's Siamese cross-entropy contrastive loss.
- **Graph & clustering:** Builds a gated symmetric kNN affinity graph (exact for `<= 10,000` contigs, spherical k-means IVF above) with multi-level Leiden optimizing the two-level Map Equation (`--objective map`, default), CPM, or modularity.
- **Minimum contig length:** Uses a fixed `--min-len` default of `2000` bp rather than SemiBin2's assembly-size-adaptive length threshold.
- **Precomputed `--features` mode:** Generates self-supervised must-link pairs via `±0.04` feature jitter when `--fasta` is not supplied (instead of physical contig splitting).

## Build & Test (Completely Offline)

```bash
cargo test
cargo build --release
```

## Usage

```bash
semibin-rs \
  --fasta contigs.fasta \
  --depths depths.txt \
  --min-len 2000 \
  --threads 4 \
  --seed 42 \
  --out semibin_rs_bins.tsv \
  --out-bins-dir bins/
```

Optional flags: `--markers markers.json|tsv`, `--features features.tsv`, `--save-features features.tsv`, `--min-bin-bp 200000`, `--knn 200`, `--epochs 15`, `--objective map|cpm|modularity`, `--resolution 1.0`, `--restarts 6`.

## License

MIT — see [LICENSE](LICENSE).
