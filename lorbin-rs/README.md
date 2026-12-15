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
| Input | zymo5_syn (5 Zymo bacterial chromosomes, 4 simulated BAMs) |
| Size | 7.50 Mb (542 contigs >= 4 kb) |
| Reference | LorBin 0.1.0 (LorBin bin) |
| Agreement | High agreement |
| Adjusted Rand index versus upstream | 0.9075 |
| Rust wall time | 0.068 s |
| Reported threads | 2 |
| Comparator wall time | 22.79 s |
| Comparator time ÷ Rust time | 335.15× |

Both programs produced five bins. ARI measures agreement of assignments independently of the bin names.

[Benchmark record 40 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json#L719)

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
