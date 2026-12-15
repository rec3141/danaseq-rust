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
| Input | Simulated 200-sample (100 GroupA vs 100 GroupB) x 2,000-taxon sparse NB community matrix |
| Size | 200 samples x 2,000 taxa (19,900 sample pairs, 61.8% zeros) |
| Reference | Rscript (R 4.6.2, vegan 2.7.8) |
| Agreement | Exact on the reported metric |
| Bray curtis max abs diff | 5.00e-09 |
| Rust wall time | 0.1761 s (median of 3 warm-cache interleaved replicates) |
| Reported threads | 1 |
| Upstream wall time | 2.6065 s (median of 3 warm-cache interleaved replicates) |
| Speedup | 14.8x |

Interleaved n=3 benchmark (1 thread matched, page-cache warmed) of full ecology suite (alpha diversity + Bray-Curtis beta matrix + 2D PCoA + PERMANOVA 9999 permutations) on 200 samples x 2,000 taxa: ecodiv-rs (4 sequential CLI invocations, -t 1) vs single R vegan 2.7.8 script. Exact numerical agreement: richness max_diff=0, Shannon max_diff=4.99e-07, Simpson max_diff=4.99e-07, Bray-Curtis (19,900 pairs) max_abs_diff=5.00e-09, PERMANOVA (9999 perms) R2=0.011590 vs 0.011590 and F=2.321805 vs 2.321805 (p=0.0001 vs 0.0001). Median wall time: 0.1761s vs 2.6065s (14.80x faster).

[Benchmark record 25](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/latest/results/parity_all72_410a575.json#L639)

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
