# semibin-rs

Zero-dependency pure-Rust SemiBin2-inspired implementation of self-supervised contrastive metagenomic binning with resolution-limit-free Leiden clustering (no Python, no PyTorch, no external crates).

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
