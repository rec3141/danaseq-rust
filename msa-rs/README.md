# msa-rs

Phylogeny & Alignment · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs)

## Multiple alignment and concatenation

Constructs a guide tree from sequence features, aligns profiles with affine gaps and optionally refines the result. Residue-pair agreement can be high even when column positions differ.

## Included options

**Commands**  `align`, `concat`

**Selected options**  `--in`, `-o`, `--markers-dir`, `-i`, `--out`, `--alphabet`, `--mode`, `--refine-iters`, `--trim-gap`, `--threads`, `-t`, `--band-width`, `--gap-open`, `--gap-extend`, `--wrap`, `--stats`, `--min-markers`, `--id-delim`

## Excluded options and limits

All MAFFT strategy presets, MUSCLE ensemble generation and exact gap placement compatibility.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | 200 real homologous archaeal marker protein sequences (360-450 aa, GTDB r232 ar53) |
| Size | 200 sequences x 363-450 aa (mean 440.1 aa, 88,030 residues) |
| Reference | mafft (v7.526 (2024/Apr/26)) |
| Agreement | High agreement on the reported metric |
| Residue pair agreement vs mafft pct | 97.44 |
| Rust wall time | 0.2861 s (median of 3 warm-cache interleaved replicates) |
| Reported threads | 4 |
| Upstream wall time | 0.5209 s (median of 3 warm-cache interleaved replicates) |
| Speedup | 1.82x |

Optimized zero-dependency msa-rs (speculative deterministic parallel refinement, AVX2+FMA profile dot products with scalar fallback, adaptive banded Gotoh DP, edit-script equality fast path): byte-identical to baseline and across t=1/t=4. Warm-cache n=3 interleaved at 4 threads on 200 real archaeal homologs (363-450 aa, GTDB r232 ar53): median 0.2861s vs mafft v7.526 0.5209s (1.82x faster; 97.44% residue-pair F1 vs MAFFT, and 95.30% vs 95.22% beating MAFFT against the ground-truth GTDB HMM reference MSA).

[Benchmark record 49](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/latest/results/parity_all72_410a575.json#L1280)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for msa-rs](../docs/deps/msa-rs.svg)

| Metric | Upstream (MAFFT + MUSCLE 7.526 + 3.8.1551) | Rust (`msa-rs`) |
| --- | --- | --- |
| Runtime ecosystem | C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 4 packages | 0 external crates.io dependencies |
| Transitive packages | 14 packages (max depth 3) | 0 runtime packages |
| Artifact / footprint | 57 MB installed closure | 0.75 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (4 packages)</summary>

`gawk`, `libgcc`, `libgcc-ng`, `libstdcxx`

</details>

## Original software and methods

[Katoh and Standley, MAFFT 7 (2013)](https://doi.org/10.1093/molbev/mst010) · [Edgar, MUSCLE (2004)](https://doi.org/10.1093/nar/gkh340)
