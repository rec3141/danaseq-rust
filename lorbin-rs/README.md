# lorbin-rs

Zero-dependency pure-Rust LorBin-inspired long-read and metagenomic binner.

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
