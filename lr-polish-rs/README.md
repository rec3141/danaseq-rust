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
| Input | 1.5 Mb bacterial draft (Polar MAG sequence with 15,000 planted errors: 10k SNPs, 2.5k 1-bp dels, 2.5k 1-bp ins) + 35x long reads (5-10 kb) + shared minimap2 -ax map-ont SAM |
| Size | 1.50 Mb draft (1% error); 7,011 reads (52.51 Mb); 103 MB shared SAM |
| Reference | racon v1.5.0 (racon) |
| Agreement | Near-exact on the reported metric |
| Error correction rate pct | 100.00 |
| Rust wall time | 0.5371 s (median of 3 warm-cache interleaved replicates) |
| Reported threads | 4 |
| Upstream wall time | 7.0879 s (median of 3 warm-cache interleaved replicates) |
| Speedup | 13.2x |

Interleaved n=3 replicates at 4 threads after OS page-cache warming and 1 warm-up pass (both read the identical shared minimap2 -ax map-ont SAM, as lr-polish-rs accepts --sam/--bam and racon natively reads SAM): median 0.5371s vs 7.0879s (13.20x). lr-polish-rs output 1,500,000 bp (aligned span 1,500,000 bp, NM=0 vs truth, 100.00000% truth identity, 100.00% error correction); racon v1.5.0 output 1,499,951 bp (aligned span 1,499,958 bp, NM=12 vs truth, 99.99920% truth identity, 99.92% error correction); head-to-head identity 99.99920% (NM=12).

[Benchmark record 43](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/latest/results/parity_all72_410a575.json#L1119)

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
