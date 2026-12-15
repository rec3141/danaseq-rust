# lr-map-rs

Alignment & Mapping · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs)

## Long-read and contig mapping

Seeds with minimizers, chains anchors and optionally computes base-level alignments. Agreement on the primary reference and strand leaves room for different coordinates and CIGAR strings.

## Included options

Reference indexing, ONT, HiFi and assembly presets, PAF or SAM output and secondary hits.

**Commands**  `index`

**Selected options**  `-d`, `-x`, `-a`, `-c`, `--cigar`, `-t`, `--threads`, `-o`, `-k`, `-w`, `-f`, `-n`, `-m`, `-N`, `-p`, `--secondary`, `--split-prefix`

## Excluded options and limits

Minimap2 MMI index compatibility and splice-aware presets. The split-prefix flag is accepted for CLI compatibility.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | polar41_bins/binette_rs_0003.fa + 300 simulated ONT-like long reads (3-8 kb, 4% error) |
| Size | 506 contigs (2,859,874 bp); 300 long reads |
| Reference | minimap2 |
| Agreement | Near-exact agreement |
| Primary contig and strand agreement (%) | 100.00 |
| Rust wall time | 0.2321 s |
| Reported threads | 2 |
| Comparator wall time | 0.1965 s |
| Comparator time ÷ Rust time | 0.85× |

All 300 primary placements agreed on target and strand. The Rust run took longer in this test.

[Benchmark record 42 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json#L755)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for lr-map-rs](../docs/deps/lr-map-rs.svg)

| Metric | Upstream (minimap2 2.28) | Rust (`lr-map-rs`) |
| --- | --- | --- |
| Runtime ecosystem | k8/V8 JS, C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 3 packages | 0 external crates.io dependencies |
| Transitive packages | 9 packages (max depth 3) | 0 runtime packages |
| Artifact / footprint | 554 MB installed closure | 0.72 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (3 packages)</summary>

`k8`, `libgcc`, `libzlib`

</details>

## Original software and methods

[Li, minimap2 (2018)](https://doi.org/10.1093/bioinformatics/bty191)

## Presets (`-x`)

| Preset | `k` | `w` | Match (`A`) | Mismatch (`B`) | Gap Open (`O`) | Gap Ext (`E`) | Z-drop (`z`) | Band (`bw`) | Target Use |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `map-ont` (default) | 15 | 10 | 2 | 4 | 4 | 2 | 400 | 500 | Oxford Nanopore genomic reads |
| `map-hifi` / `map-pb` | 19 | 19 | 1 | 4 | 6 | 2 | 400 | 500 | PacBio HiFi / CCS reads |
| `asm5` | 19 | 19 | 1 | 19 | 39 | 3 | 200 | 10000 | Assembly-to-reference (<5% divergence) |
| `asm10` | 19 | 19 | 1 | 9 | 16 | 2 | 200 | 10000 | Assembly-to-reference (~5–10% divergence) |
| `asm20` | 19 | 19 | 1 | 4 | 6 | 2 | 200 | 10000 | Assembly-to-reference (~10–20% divergence) |

## Alignment & Output Details

- **MAPQ scaling:** Primary alignments are scored on `0..=60` (unique primary alignments achieve MAPQ 60; secondary alignments receive MAPQ 0).
- **Large inter-anchor gaps:** Inter-anchor gaps exceeding `1500 bp` or `|gap_r - gap_q| > max_band` split the chain into primary and supplementary alignments (`0x800`) rather than fabricating an unaligned bridge CIGAR, with Z-drop terminal extension on each segment.
- **SAM tags (`-a`):** Emits `NM:i`, `ms:i` (max DP scoring segment score), `AS:i` (alignment DP score), `nn:i`, `tp:A`, `cm:i`, `s1:i`, `s2:i`, `de:f`, `rl:i`, and mutual `SA:Z` tags across primary and supplementary alignments of split/chimeric reads.
- **PAF tags:** Emits `tp:A`, `cm:i`, `s1:i`, `s2:i`, `dv:f`, `rl:i` by default, and adds `NM:i`, `ms:i`, `AS:i`, `nn:i`, `de:f`, `cg:Z` when `-c` / `--cigar` is enabled.
- **Contig length limit:** Contigs longer than `u32::MAX` bases return an `InvalidData` error during index construction.
