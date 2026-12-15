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
| Input | 15 archaeal marker sequences x 300 aa unaligned from mOTUs4.0_archaea.MSA.faa.gz |
| Size | 15 sequences x 300 aa (4,500 residues) |
| Reference | MUSCLE 5.2 |
| Agreement | High agreement |
| Residue pair agreement versus muscle (%) | 98.25 |
| Rust wall time | 0.13 s |
| Reported threads | 2 |
| Comparator wall time | 0.79 s |
| Comparator time ÷ Rust time | 6.08× |

MAFFT took 0.12 s and shared 98.22% of residue pairs with Rust. Only 293 of 314 columns matched exactly.

[Benchmark record 49 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json#L881)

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
