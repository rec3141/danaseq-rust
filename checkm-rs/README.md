# checkm-rs

MAG Quality Assessment · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs) · [Database setup](../README.md#runtime-database-setup)

## Marker-based bin quality

Applies domain marker sets to per-contig evidence. The optional RNA scan adds completeness criteria. The measured pipeline includes gene calling and profile search as well as scoring.

## Included options

Bin directories or assignment tables, marker JSON, HMMER or DIAMOND tables and MIMAG checks.

**Selected options**  `--bins-dir`, `--bins`, `--bins-tsv`, `--assembly`, `--contigs-meta`, `--markers`, `--hmm-tblout`, `--tblout`, `--domtblout`, `--diamond-tsv`, `--marker-sets`, `--mimag`, `--rna-gff`, `--out-dir`, `--threads`, `--max-evalue`, `--min-score`, `--no-model-cutoffs`

<details>
<summary>Additional command-line options</summary>

**Options**  `-i`, `-a`, `-b`, `-o`, `-t`

</details>

## Excluded options and limits

CheckM’s full reference-tree lineage workflow, tree placement and interactive plotting.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | 5 polar MAGs from polar41_bins (binette_rs_0001..0005) |
| Size | 5 MAGs (2,094 contigs, 11.73 Mbp) |
| Reference | checkm (CheckM v1.2.3 taxonomy_wf domain Bacteria) |
| Agreement | High agreement |
| Completeness MAE (%) | 1.24 |
| Rust wall time | 13.69 s |
| Reported threads | 2 |
| Comparator wall time | 71.69 s |
| Comparator time ÷ Rust time | 5.24× |

Scoring alone took 0.12 s. End-to-end mean absolute errors were 1.236 percentage points for completeness and 1.376 for contamination.

[Benchmark record 18 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json#L323)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for checkm-rs](../docs/deps/checkm-rs.svg)

| Metric | Upstream (CheckM 1.2.3) | Rust (`checkm-rs`) |
| --- | --- | --- |
| Runtime ecosystem | Python, C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 10 packages | 0 external crates.io dependencies |
| Transitive packages | 85 packages (max depth 5) | 0 runtime packages |
| Artifact / footprint | 610 MB installed closure | 0.82 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (10 packages)</summary>

`dendropy`, `hmmer`, `matplotlib-base`, `numpy`, `pplacer`, `prodigal`, `pysam`, `python`, `scipy`, `wget`

</details>

## Original software and methods

[Parks et al., CheckM (2015)](https://doi.org/10.1101/gr.186072.114)

## Key Behavior & Approximations

- **CheckM1 Marker Vetting:** By default, `--hmm-tblout` (supporting both HMMER3 `--tblout` and `--domtblout`) applies embedded CheckM1 per-model `GA`/`TC`/`NC` bit-score cutoffs, Pfam clan deduplication, and adjacent split-ORF merging. Pass `--no-model-cutoffs` (or `--max-evalue`/`--min-score`) to use generic E-value/bit-score thresholds instead.
- **MIMAG Tiering (Bowers et al. 2017):**
  - **HQ:** `Completeness > 90%` and `Contamination < 5%` (and 16S, 23S, 5S rRNAs plus `>= 18` unique tRNA amino acids when `--mimag` is enabled). Exact `90.0%` completeness is classified as **MQ**.
  - **MQ:** `Completeness >= 50%` and `Contamination < 10%` (or HQ-completeness bins missing rRNA/tRNA criteria under `--mimag`).
  - **LQ:** All other prokaryotic bins.
- **Strain Heterogeneity Proxy:** Because `checkm-rs` operates directly on HMMER tables or `markers.json` without requiring protein sequences or pairwise alignments, `Strain_Het` (reported in `Additional_Notes` when markers are duplicated) is computed from a **bitscore/GC proxy** (`<= 5%` relative bit-score difference and `<= 0.03` contig GC difference, or `pident >= 90%` and `|delta pident| <= 10%` for `--diamond-tsv`) rather than CheckM1's `>= 90%` pairwise amino-acid identity (AAI) across aligned duplicate marker proteins.

## Build & Test

```bash
cargo test --release
cargo build --release
```

## Usage

```bash
checkm-rs \
  --bins-dir bins/ \
  --hmm-tblout markers.domtblout \
  --mimag \
  --out-dir checkm_out/ \
  --threads 4
```
