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
| Input | 5-genome RefSeq bacterial mock metagenome (3 samples, 2,387 contigs >= 1.5 kb) |
| Size | 21.79 Mb (2,387 contigs, 3 multi-sample BAMs + JGI depths) |
| Reference | COMEBin 1.1.0 |
| Agreement | High agreement on the reported metric |
| Ari vs upstream | 0.9815 |
| Rust wall time | 1.6261 s (median of 3 warm-cache interleaved replicates) |
| Reported threads | 4 |
| Upstream wall time | 314.3936 s (median of 3 warm-cache interleaved replicates) |
| Speedup | 193.34x |

Fixed Stage 4 Leiden grid (added r=0.5), replaced unsupervised scoring with size-penalized graph modularity Q + internal-fraction cohesion, added best-hit-per-protein + paralog-tail/outlier filtering in marker parsing, smoothed bin_quality_score with a strictly convex completeness reward plus graph modularity regularization, and gated recursive marker splitting on >=2 meaningful children (>=25% completeness), >=65% bp retention, genuine subgraph cut, and marker-conservation gain. On the 5-genome 3-sample RefSeq mock at 4 threads (warm-cache n=3, 100% deterministic): both default CLI without markers (median 1.6882s [1.7640, 1.6882, 1.6762]s) and with bacterial 40-SCG --markers (median 1.6261s [1.6029, 1.6261, 1.6267]s) recover 6 bins, 2,386/2,387 contigs (99.98% bp), 100.00% bp purity, ARI vs ground truth = 0.9682 (exceeding GPU COMEBin 1.1.0 at 0.9625 / 99.57% purity in 314.39s, 193.3x faster), and pairwise ARI vs COMEBin 1.1.0 = 0.9815 (up from 0.1015 with markers / 0.0005 without markers). On real Polar ERR10878205, selects r=1.0 cleanly (11 bins / 27.09 Mb unsupervised; 18 bins / 26.92 Mb with TIGRFAM markers). cargo test --release --offline: 10/10 passed, 0 warnings.

[Benchmark record 20](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/latest/results/parity_all72_410a575.json#L517)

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
