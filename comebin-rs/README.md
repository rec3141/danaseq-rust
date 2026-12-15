# comebin-rs

Metagenomic Binning · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs)

## Multi-view contig binning

Learns a representation from several views of each contig with a contrastive loss, then clusters the embedding. The recorded score compares assignments with known labels.

## Included options

FASTA and depth tables or precomputed features, marker constraints, view count and seeded runs.

**Selected options**  `--fasta`, `--depths`, `-o`, `--features`, `--markers`, `-m`, `--min-len`, `--min-bin-bp`, `--views`, `--threads`, `--seed`, `--out`, `--bins-dir`, `--epochs`, `--batch-size`, `--knn`, `--temperature`, `--resolutions`

## Excluded options and limits

PyTorch checkpoints, GPU training and writing bin FASTAs from a feature matrix alone.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | zymo5_syn (5 Zymo bacterial chromosomes, 4 simulated samples) |
| Size | 7.50 Mb (542 contigs >= 4 kb) |
| Reference | Known contig assignments |
| Agreement | Custom task or no direct upstream run |
| Adjusted Rand index versus ground truth | 0.9930 |
| Rust wall time | 0.61 s |
| Reported threads | 2 |
| Upstream wall time | No paired timing |

The installed COMEBin wrapper failed at import. The adjusted Rand index (ARI) uses ground-truth labels.

[Benchmark record 20 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json#L359)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for comebin-rs](../docs/deps/comebin-rs.svg)

| Metric | Upstream (COMEBin 1.1.0) | Rust (`comebin-rs`) |
| --- | --- | --- |
| Runtime ecosystem | Python, PyTorch, CUDA, Perl, C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 24 packages | 0 external crates.io dependencies |
| Transitive packages | 221 packages (max depth 8) | 0 runtime packages |
| Artifact / footprint | 5.90 GB installed closure | 0.83 MB ELF binary (OS `libc`/`libm`/`libgcc_s` only) |

<details>
<summary>Upstream direct dependencies (24 packages)</summary>

`bedtools`, `biolib`, `biopython`, `bwa`, `checkm-genome`, `click`, `fraggenescan`, `hmmer`, `hnswlib`, `leidenalg`, `numpy`, `perl`, `pplacer`, `prodigal`, `python`, `python-igraph`, `pytorch`, `pyyaml`, `samtools`, `scikit-learn`, `scipy`, `setuptools`, `tensorboard`, `tqdm`

</details>

## Original software and methods

[COMEBin, Nature Communications](https://doi.org/10.1038/s41467-023-44290-z)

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
