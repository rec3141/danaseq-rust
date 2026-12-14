# `mge-scan-rs`

Zero-dependency pure-Rust (`std` + system `#[link(name = "z")]`) mobile genetic element (MGE) triage and detector covering the core capabilities of `danaSeq/mag_analysis/modules/mge.nf`:

- **`classify`** (`geNomad` + `CheckV` essence): per-contig (`>= 1 kb`) plasmid / virus / chromosome triage combining exact terminal direct/inverted repeat (`DTR`/`ITR`, `20–500 bp`) circularity detection, gene-architecture statistics (supplied GFF3/Bakta TSV or fast built-in table-11 6-frame ORF caller), palindromic 4-mer restriction-site avoidance, Karlin dinucleotide `δ*` & local GC mosaicism, short-range iteron repeats, optional depth-ratio anomaly (`--depths`), and word-boundary-safe hallmark matching, plus 2-state Viterbi provirus host-flank trimming (`provirus.tsv` / `provirus.fna`).
- **`islands`** (`ISLANDPATH_DIMOB` essence): sliding-window (`8 kb`, step `1 kb`) Karlin dinucleotide relative-abundance bias `δ*(w, contig)` with per-contig `z`-score and mobility-gene / `16 bp` IS-TIR density, merging contiguous/overlapping windows `>= 8 kb` into non-overlapping `TSV`, `BED`, or `GFF3` genomic islands.
- **`integrons`** (`INTEGRONFINDER` essence): dual-strand canonical `attC` recombination site palindrome scanner (`55–140 bp` `R''`/`L''`/`L'`/`R'` stems with `AAC`/`GTT` core box and inner VTS hairpin folding), linking nearby `intI` integrases and clustering adjacent `attC` loci (`<= 4 kb`) into `complete`, `CALIN`, and `In0` arrays in IntegronFinder-compatible `integrons.tsv` and `summary.tsv`.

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

## Benchmarks (`--threads 2`)

- **CAMI III Human Gut Toy (`anonymous_gsa_pooled.fasta.gz`, 6.14M contigs / 3.92 Gbp, 240,001 contigs `>= 1 kb`, sequence-only zero-training):**
  - Runtime: **2m 14.2s** wall (`196.3s` user), peak RSS **31.5 MB**.
  - `vASV` vs `ASV_prok` AUROC: **0.8839** (`>= 1 kb`), **0.8750** (`>= 3 kb`), **0.8709** (`>= 5 kb`), **0.9143** (`>= 10 kb`); DTR circularity enriched `>100x` in `vASV` (`14/142`) vs `ASV` (`123/130,642`).
  - `pASV` vs `ASV_prok` AUROC: **0.5775** (`>= 1 kb`), **0.7255** (`>= 3 kb`), **0.8240** (`>= 5 kb`), **0.8769** (`>= 10 kb`).
- **Polar sea-ice metagenome `ERR15799235_paired` (144,705 contigs, 33,064 `>= 1 kb`, with Bakta GFF3/TSV + MetaBAT2 depths):**
  - `classify`: **2.35s**, **144.9 MB** peak RSS (`31,314` chrom, `1,345` plasmid, `405` virus, `97` DTR circular, `3` host-trimmed proviruses; sequence-only mode: **3.58s**, **10.0 MB** peak RSS).
  - `islands`: **1.28s**, **134.4 MB** peak RSS (`7` genomic islands across `206` contigs `>= 16 kb`).
  - `integrons`: **2.81s**, **135.7 MB** peak RSS (`678` `attC` sites, `16` `CALIN` arrays).
