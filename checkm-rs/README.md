# checkm-rs

Zero-dependency pure-Rust MAG quality, contamination, strain heterogeneity, domain (`Bacteria`/`Archaea`/`Likely_Eukarya`), and MIMAG rRNA/tRNA completeness scorer using the embedded CheckM1 207-marker collocated model.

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
