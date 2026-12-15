# lorbin-rs

Metagenomic Binning · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs)

## Long-read binning

Protects long chromosome seeds during recruitment and uses iterative Leiden clustering on composition and abundance features for the remaining contigs.

## Included options

FASTA or feature tables, abundance, assembly metadata, markers and bin-length controls.

**Selected options**  `-a`, `-o`, `--features`, `--fasta`, `--depths`, `--assembly-info`, `--markers`, `--bin-length`, `--min-contig`, `-t`, `--threads`, `--seed`, `--output`, `--bins-dir`, `--no-seeds`

## Excluded options and limits

Direct reuse of Python estimator state, upstream environment management and identical label numbers.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | Polar ERR10878205 metagenome assembly (16,905 contigs >= 1 kb + mapped BAM) |
| Size | 27.21 Mb (16,905 contigs >= 1 kb; 6,005 contigs / 14.24 Mb >= 1.5 kb; 4.0M mapped reads BAM) |
| Reference | LorBin 0.1.0 (LorBin bin) |
| Agreement | Different algorithm / stage scope |
| Ari vs upstream | 0.2492 |
| Rust wall time | 0.4039 s (median of 3 warm-cache interleaved replicates) |
| Reported threads | 4 |
| Upstream wall time | 92.9373 s (median of 3 warm-cache interleaved replicates) |
| Speedup | 230.1x |

Added GC-variance-stabilized scaling (+ 0.45 * var4 / var5) to tau4 and tau5 in comp_similarity, comp_similarity_centroid, and centroid_comp_sim. On Polar ERR10878205 (warm-cache n=3 at 4 threads, median 0.4039s vs LorBin 0.1.0 92.9373s, 230.1x faster): recovered bins jumped from 2 near-empty bins (225 contigs, 0.49 Mb, max bac120 completeness 1.7%) to 12 genuine bins (2,045 contigs, 6.01 Mb, top bins 34.2% C / 5.0% X, 28.3% C / 5.0% X, and 18.3% C / 0.0% X — matching LorBin 0.1.0's 35.0% max completeness); shared contigs with LorBin jumped 10.8x (159 -> 1,713) and ARI(union) jumped 2.37x (0.0150 -> 0.0355; with --markers TIGRFAM: 17 bins, 4,484 contigs, 3,709 shared, ARI(union)=0.0823; note previous ARI(shared)=0.3994 was measured on only 159 contigs across 2 junk bins). On the 5-genome 3-sample RefSeq mock (32%-66% GC), ARI vs ground truth jumped from 0.8611 (6 bins, 2,150/2,387 contigs) to exact 1.0000 (5/5 bins, 2,387/2,387 contigs = 100.0% binned in 0.4431s). cargo test --release --offline: 8/8 passed, 0 warnings.

[Benchmark record 40](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/latest/results/parity_all72_410a575.json#L1035)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for lorbin-rs](../docs/deps/lorbin-rs.svg)

| Metric | Upstream (LorBin 0.1.0) | Rust (`lorbin-rs`) |
| --- | --- | --- |
| Runtime ecosystem | Python, PyTorch, C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 9 packages | 0 external crates.io dependencies |
| Transitive packages | 92 packages (max depth 6) | 0 runtime packages |
| Artifact / footprint | 1.93 GB installed closure | 0.91 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (9 packages)</summary>

`biopython`, `hmmer`, `numpy`, `pandas`, `prodigal`, `python`, `pytorch`, `samtools`, `scikit-learn`

</details>

## Original software and methods

[LorMeBioAI, LorBin software](https://doi.org/10.5281/zenodo.13864645)

## Algorithm

`lorbin-rs` implements a LorBin-inspired two-stage binning pipeline (no Python, no external crates):

1. **Feature Extraction & Ambiguous-Contig Filtering**:
   - Streams plain or gzipped FASTA assemblies (`--min-contig`, default `1500 bp`) and extracts length-adaptive canonical 4-mer (`136-d`) and 5-mer (`512-d`) centered log-ratio (CLR) vectors alongside single- or multi-sample coverage (JGI `depths.txt`, Flye `assembly_info.txt`, or plain TSV).
   - Contigs with zero valid 4-mers or `> 50%` ambiguous (`N`/non-ACGT) bases are skipped and left unbinned so pseudocount zero-CLR vectors cannot merge with 50%-GC bins.
2. **Stage 1 — Long-Contig Chromosome Seed Extraction (`--no-seeds` to disable)**:
   - Identifies complete or near-complete chromosomes (`>= 500 kb` circular, `>= 50%` SCG marker completeness, or distinct long chromosomes outside multi-chromosome eukaryotic clouds) and performs protected companion recruitment.
3. **Stage 2 — Iterative Leiden/CPM Clustering & Recruitment**:
   - Builds a k-NN affinity graph over remaining contigs (exact for smaller assemblies, spherical IVF projection for larger assemblies), sweeps a multi-resolution Leiden grid spanning Constant Potts Model (`CPM`) and Reichardt-Bornholdt (`RB`) objectives, applies optional marker-guided recursive splitting (`--markers`), and performs adaptive cosine-distance recruitment before `--bin-length` filtering (`200000` bp default).

## Differences from Upstream LorBin

`lorbin-rs` is LorBin-inspired rather than a direct port of Python LorBin: it replaces PyTorch/variational autoencoding with length-adaptive multi-kmer (4-mer + 5-mer) Aitchison CLR + coverage similarity, chromosome seed extraction, and pure-Rust multi-resolution Leiden/CPM clustering.

## Build & Test

```bash
cargo test --release
cargo build --release
```

## Usage

```bash
lorbin-rs -fa assembly.fa -a depths.txt -o lorbin_bins.tsv --bins-dir bins/ -t 4
```

## License

MIT
