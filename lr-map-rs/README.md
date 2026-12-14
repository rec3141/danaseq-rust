# lr-map-rs

Pure-Rust minimizer seed-and-chain long-read and contig mapper with minimap2-compatible CLI, PAF, and SAM output.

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
