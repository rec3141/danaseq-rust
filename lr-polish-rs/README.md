# lr-polish-rs

Zero-dependency pure-Rust long-read consensus polisher using quality-weighted CIGAR pileup and banded SPOA (Partial Order Alignment) window consensus.

> **Algorithm note:** `lr-polish-rs` is a pileup + POA consensus polisher (Racon-style window consensus with homopolymer-aware pileup). It does not run a neural network or Medaka-style basecalling model.

## Usage

```bash
lr-polish-rs \
  --draft assembly.fa[.gz] \
  --bam mapped.sorted.bam \
  -o polished.fa \
  --mode auto \
  --threads 4 \
  --stats polish_stats.json
```

Plain-text SAM alignments are accepted via `--sam mapped.sam`. Both coordinate-sorted (with optional `.bai` index seeking) and unsorted alignments are supported; if a header declares `SO:coordinate` but records arrive out of coordinate order, `lr-polish-rs` warns and falls back to unsorted streaming.

## Options

| Option | Default | Description |
|---|---|---|
| `--draft <FILE>` | required | Draft assembly FASTA (plain or `.gz`) |
| `--bam <FILE>` | one of `--bam`/`--sam` | Mapped alignments in BGZF BAM format |
| `--sam <FILE>` | one of `--bam`/`--sam` | Mapped alignments in plain-text SAM format |
| `-o, --output <FILE>` | required | Output polished FASTA |
| `--mode <MODE>` | `auto` | `pileup` (CIGAR pileup), `poa` (SPOA on every covered window), or `auto` (pileup with SPOA fallback on windows exceeding `--poa-threshold`) |
| `--min-cov <INT>` | `3` | Minimum coverage depth required to edit a position |
| `--min-mapq <INT>` | `10` | Minimum alignment MAPQ |
| `--window <INT>` | `500` | Polishing window size in bp (`1..=4294967295`) |
| `--overlap <INT>` | `50` | Flank overlap in bp for POA windows |
| `--max-depth <INT>` | `40` | Maximum read slices retained per POA window |
| `--poa-threshold <FLOAT>` | `0.05` | Window indel discordance threshold triggering POA in `auto` mode |
| `-t, --threads <INT>` | `2` | Worker threads |
| `--stats <FILE>` | none | Write per-contig and summary JSON metrics |

## Build & Test

```bash
cargo test --release --offline -j 2
```
