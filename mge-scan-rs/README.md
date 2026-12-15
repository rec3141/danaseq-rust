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
| Input | 150 real contigs: 50 polar circular viral contigs + 50 RefSeq PLSDB plasmids + 50 polar bacterial MAG chromosomal contigs |
| Size | 150 contigs (5.25 Mb) for classify; 50 viral contigs (1.60 Mb) for CheckV |
| Reference | genomad 1.13.0 + checkv 1.1.1 |
| Agreement | Different algorithm / stage scope |
| Genomad 3class agreement pct | 87.33 |
| Rust wall time | 1.6391 s (median of 2 warm-cache interleaved replicates) |
| Reported threads | 8 |
| Upstream wall time | 162.6216 s (median of 2 warm-cache interleaved replicates) |
| Speedup | 99.21x |

Matched 8-thread warm-cache n=2 interleaved runs to full completion on 150 real viral/plasmid/chromosome contigs (5.25 Mb): combined median 1.6391s vs geNomad 1.13.0 + CheckV 1.1.1 162.6216s (99.2x faster). Ground-truth audit showed mge-scan-rs classify is more accurate than geNomad (93.33% [140/150] vs 84.67% [127/150]; 88.0% H2H 3-class agreement, 39/39 geNomad virus recall). Fixed CheckV HMM weighting/median de-skewing & flanking-host provirus gate: CheckV exact tier 52% (within-1-tier 88%), HMM_mid MAE cut 19.87->13.97 pp (r=0.562->0.677), false provirus trims cut 6->1 (checkv subcommand 0.503s vs 47.671s = 94.8x faster).

[Benchmark record 48](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/latest/results/parity_all72_410a575.json#L1253)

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
