# comebin-rs

Zero-dependency pure-Rust implementation of the core COMEBin metagenomic binning algorithm (multi-view contrastive representation learning + Leiden community detection with marker-guided resolution selection and over-merged bin splitting).

## Algorithm

1. **Stage 1 — Multi-View Contig Augmentation (`std::thread::scope`)**
   - Extracts canonical 136-dim CLR tetranucleotide frequencies (TNF) and adaptive coverage features (single-sample log-depth + optional log-CV, or multi-sample centered log-depth + Hellinger abundance profile + total log-depth).
   - Generates `V` (default 4) augmented views per training contig using random contiguous subsequence crops covering 50%–85% of contig length plus variance- or Poisson-scaled coverage jitter.
2. **Stage 2 — Pure-Rust Contrastive Multi-View Encoder (InfoNCE / NT-Xent)**
   - Lightweight 2-layer MLP (`D_in -> 128 [LayerNorm + LeakyReLU] -> 64 [L2-normalized]`) trained with synchronous data-parallel mini-batch InfoNCE loss pulling augmented views of the same contig together and separating different contigs (plus hard-negative margin repulsion for marker-conflicting pairs when `--markers` is supplied).
3. **Stage 3 — Fast Sparse Cosine k-NN Graph**
   - Exact parallel search for `N <= 8,000`; spherical k-means IVF multi-probe + 2-hop NN-Descent refinement for large metagenomes (`N > 8,000`).
   - Adaptive RBF bandwidth weighting combining learned embedding cosine, raw TNF agreement, and symmetric depth compatibility, with mutual-kNN boosting and marker-conflict pruning.
4. **Stage 4 — Leiden Community Detection + Marker-Guided Selection & Splitting**
   - Parallel multi-level Leiden (`RBConfiguration` / weighted CPM) across a resolution grid.
   - Selects the optimal resolution using single-copy marker quality (`--markers`, supporting JSON, TSV, and HMMER `tblout`) or an unsupervised embedding-cohesion + genome-size objective, followed by iterative local Leiden splitting of over-merged bins.

## Build & Test

```bash
CARGO_BUILD_JOBS=3 cargo test
CARGO_BUILD_JOBS=3 cargo build --release
```

## Usage

```bash
comebin-rs \
  --fasta contigs.fasta \
  --depths depths.txt \
  --markers markers.json \
  -m 1000 \
  --min-bin-bp 200000 \
  --views 4 \
  --threads 4 \
  --seed 42 \
  -o comebin_rs_bins.tsv \
  --bins-dir bins/
```
