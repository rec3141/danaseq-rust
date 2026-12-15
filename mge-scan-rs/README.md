# mge-scan-rs

Mobile Genetic Elements · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs) · [Database setup](../README.md#runtime-database-setup)

## Mobile-element annotation reports

Combines local marker evidence and sequence features into reports for several annotation tasks. The recorded fixture measures recall of labeled elements, with no paired end-to-end timing.

## Included options

Classification and quality summaries, island and integron reports, optional reference indexes.

**Selected options**  `--help` for each command

## Excluded options and limits

A full implementation of each upstream classifier, their entire model collections and experimental confirmation of mobility.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | 95 polar41_bins contigs + 3 viral + 2 plasmid contigs (geniceii) |
| Size | 100 contigs, 3,379,678 bp |
| Reference | Labeled fixture |
| Agreement | Different algorithm |
| Mge spikein recall | 1.0000 |
| Rust wall time | 2.62 s |
| Reported threads | 2 |
| Upstream wall time | No paired timing |

Recall measures recovery of the labeled additions. It does not measure precision across the full sample.

[Benchmark record 48 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json#L863)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for mge-scan-rs](../docs/deps/mge-scan-rs.svg)

| Metric | Upstream (geNomad + CheckV 1.12.0 + 1.0.1) | Rust (`mge-scan-rs`) |
| --- | --- | --- |
| Runtime ecosystem | Python, TensorFlow, CUDA, C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 19 packages | 0 external crates.io dependencies |
| Transitive packages | 168 packages (max depth 6) | 0 runtime packages |
| Artifact / footprint | 7.73 GB installed closure | 1.08 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (19 packages)</summary>

`aragorn`, `biopython`, `diamond`, `hmmer`, `importlib-metadata`, `kcounter`, `keras`, `mmseqs2`, `numba`, `numpy`, `prodigal-gv`, `psutil`, `pyrodigal-gv`, `python`, `python-crfsuite`, `rich-click`, `taxopy`, `tensorflow`, `xgboost`

</details>

## Original software and methods

[Camargo et al., geNomad](https://doi.org/10.1038/s41587-023-01953-y) · [Nayfach et al., CheckV](https://doi.org/10.1038/s41587-020-00774-7)

## Build & Test

```bash
CARGO_BUILD_JOBS=2 cargo test
CARGO_BUILD_JOBS=2 cargo build --release
```

## Usage

```bash
# 1. Plasmid / virus / chromosome classification + provirus host-flank trimming
mge-scan-rs classify \
  -i assembly.fasta.gz \
  -o genomad_summary.tsv \
  --gff annotation.gff3 \
  --tsv annotation.tsv \
  --depths depths.txt \
  --out-dir genomad_out \
  --threads 2

# 2. Genomic island detection (TSV, BED, or GFF3)
mge-scan-rs islands \
  -i assembly.fasta \
  -o genomic_islands.tsv \
  --gff annotation.gff3 \
  --format tsv \
  --threads 2

# 3. Integron attC palindrome & cassette array detection
mge-scan-rs integrons \
  -i assembly.fasta \
  -o integrons.tsv \
  --summary integrons_summary.tsv \
  --attc-out attc_sites.tsv \
  --gff annotation.gff3 \
  --threads 2
```

## Additional measurements (`--threads 2`)

- **CAMI III Human Gut Toy (`anonymous_gsa_pooled.fasta.gz`, 6.14M contigs / 3.92 Gbp, 240,001 contigs `>= 1 kb`, sequence-only zero-training):**
  - Runtime: **2m 14.2s** wall (`196.3s` user), peak RSS **31.5 MB**.
  - `vASV` vs `ASV_prok` AUROC: **0.8839** (`>= 1 kb`), **0.8750** (`>= 3 kb`), **0.8709** (`>= 5 kb`), **0.9143** (`>= 10 kb`); DTR circularity enriched `>100x` in `vASV` (`14/142`) vs `ASV` (`123/130,642`).
  - `pASV` vs `ASV_prok` AUROC: **0.5775** (`>= 1 kb`), **0.7255** (`>= 3 kb`), **0.8240** (`>= 5 kb`), **0.8769** (`>= 10 kb`).
- **Polar sea-ice metagenome `ERR15799235_paired` (144,705 contigs, 33,064 `>= 1 kb`, with Bakta GFF3/TSV + MetaBAT2 depths):**
  - `classify`: **2.35s**, **144.9 MB** peak RSS (`31,314` chrom, `1,345` plasmid, `405` virus, `97` DTR circular, `3` host-trimmed proviruses; sequence-only mode: **3.58s**, **10.0 MB** peak RSS).
  - `islands`: **1.28s**, **134.4 MB** peak RSS (`7` genomic islands across `206` contigs `>= 16 kb`).
  - `integrons`: **2.81s**, **135.7 MB** peak RSS (`678` `attC` sites, `16` `CALIN` arrays).
