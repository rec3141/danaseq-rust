# lr-polish-rs

Assembly & Polishing · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs)

## Long-read consensus polishing

Uses a quality-weighted, homopolymer-aware CIGAR pileup and banded partial-order alignment for window consensus. The benchmark compares error correction against Racon.

## Included options

BAM or SAM alignments, coverage and quality cutoffs, window size, overlap and consensus mode.

**Selected options**  `--draft`, `--bam`, `--sam`, `-o`, `--output`, `--min-cov`, `--min-mapq`, `--window`, `--overlap`, `--max-depth`, `--poa-threshold`, `--mode`, `--threads`, `--stats`

## Excluded options and limits

Medaka’s neural network weights, raw-signal inference and a built-in read mapper.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | 50 kb synthetic draft with 100 planted errors (70 SNPs, 15 1-bp dels, 15 1-bp ins) + 25x simulated long reads (212 reads, 1,252,600 bp, 4-8 kb, 0.3% SNP + 0.1% indel error) mapped with minimap2 -ax map-ont |
| Size | 50 kb draft, 1.25 Mb reads |
| Reference | racon v1.5.0 (racon) |
| Agreement | High agreement |
| Error correction rate (%) | 100.00 |
| Rust wall time | 0.08 s |
| Reported threads | 2 |
| Comparator wall time | 0.418 s |
| Comparator time ÷ Rust time | 5.22× |

The comparison includes 100 planted errors and a 50 kb reference. Racon supplied the timed baseline.

[Benchmark record 43 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json#L773)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for lr-polish-rs](../docs/deps/lr-polish-rs.svg)

| Metric | Upstream (Racon 1.5.0) | Rust (`lr-polish-rs`) |
| --- | --- | --- |
| Runtime ecosystem | Python, C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 4 packages | 0 external crates.io dependencies |
| Transitive packages | 27 packages (max depth 4) | 0 runtime packages |
| Artifact / footprint | 193 MB installed closure | 0.87 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (4 packages)</summary>

`libgcc`, `libstdcxx`, `libzlib`, `python`

</details>

## Original software and methods

[Vaser et al., Racon (2017)](https://doi.org/10.1101/gr.214270.116) · [Oxford Nanopore, Medaka software](https://github.com/nanoporetech/medaka)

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
