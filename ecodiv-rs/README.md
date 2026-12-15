# ecodiv-rs

Ecology & Statistics · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs)

## Community diversity and ordination

Operates directly on taxon-by-sample tables. Implements analytical rarefaction, distance matrices, eigenvalue corrections and permutation tests in Rust.

## Included options

**Commands**  `alpha`, `rarefy`, `beta`, `pcoa`, `permanova`, `indicator`

| Command | Selected options |
| --- | --- |
| `alpha` | `-i`, `--kraken-dir`, `--rank`, `-o`, `--json`, `-t` |
| `rarefy` | `-i`, `--kraken-dir`, `-o`, `--out`, `--rarefied-out`, `--depth`, `--steps`, `--method`, `--seed`, `--count-scale`, `--keep-below-depth`, `--svg` |
| `beta` | `-i`, `--kraken-dir`, `-m`, `-o`, `--metric`, `--pseudocount`, `--zero-method`, `--out`, `--long`, `--json` |
| `pcoa` | `--dist`, `-i`, `--kraken-dir`, `-m`, `--metric`, `--pseudocount`, `--zero-method`, `--axes`, `--correction`, `--metadata`, `--sample-col`, `--group-col` |
| `permanova` | `--dist`, `-i`, `--kraken-dir`, `--metadata`, `--group-col`, `-m`, `--metric`, `--sample-col`, `--strata`, `--perms`, `--seed`, `--betadisper-center` |
| `indicator` | `-i`, `--kraken-dir`, `--rank`, `--metadata`, `--group-col`, `--sample-col`, `--perms`, `--seed`, `--pseudocount`, `--zero-method`, `-o`, `--out` |

<details>
<summary>Additional command-line options</summary>

**rarefy**  `--title`, `--json`

**pcoa**  `--abund`, `--biplot-top`, `--biplot-out`, `-o`, `--out`, `--svg`, `--title`, `--json`

**permanova**  `-o`, `--out`, `--json`

**indicator**  `--json`

</details>

## Excluded options and limits

The full vegan formula language, constrained ordination via cca or rda and the scikit-bio Python API.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | Simulated 100-taxon x 20-sample (10 GroupA vs 10 GroupB) NB community matrix |
| Size | 20 samples x 100 taxa |
| Reference | Rscript (vegan 2.7.8 + stats::wilcox.test) |
| Agreement | Exact on the reported metric |
| Bray–Curtis max abs diff | 0.0000 |
| Rust wall time | 0.015 s |
| Reported threads | 2 |
| Comparator wall time | 0.125 s |
| Comparator time ÷ Rust time | 8.33× |

The headline value is an absolute difference, so zero means agreement. Other tests include a maximum Shannon difference of 4.71 × 10⁻⁷.

[Benchmark record 25 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json#L449)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for ecodiv-rs](../docs/deps/ecodiv-rs.svg)

| Metric | Upstream (R vegan 2.7) | Rust (`ecodiv-rs`) |
| --- | --- | --- |
| Runtime ecosystem | R, C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 9 packages | 0 external crates.io dependencies |
| Transitive packages | 120 packages (max depth 6) | 0 runtime packages |
| Artifact / footprint | 208 MB installed closure | 1.21 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (9 packages)</summary>

`libc6`, `libgfortran5`, `liblapack3`, `r-base-core`, `r-cran-cluster`, `r-cran-lattice`, `r-cran-mass`, `r-cran-mgcv`, `r-cran-permute`

</details>

## Original software and methods

[Oksanen et al., vegan software](https://doi.org/10.32614/CRAN.package.vegan) · [scikit-bio software](https://scikit.bio/)
