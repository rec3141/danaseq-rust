# amr-scan-rs

Annotation & Function · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs)

## Catalog screening and carbohydrate annotation

The Rust implementation compares sequence records with a compact local catalog and reports rule-based annotations. The catalog covers a subset of the records in the upstream services.

## Included options

AMR and carbohydrate-enzyme report families, catalog-based matches and version reporting.

**Selected options**  `--version`

## Excluded options and limits

Full AMRFinderPlus, ResFinder, VFDB and dbCAN database distributions, clinical susceptibility interpretation and a complete upstream evidence hierarchy.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | 200 polar proteins + 7 AMRProt + 1 A. baumannii GyrA S81L |
| Size | 208 proteins |
| Reference | amrfinder 4.2.7 (AMRFinderPlus DB 2026-01-21.1) |
| Agreement | Exact on the reported metric |
| Amr call f1 | 1.0000 |
| Rust wall time | 0.5700 s |
| Reported threads | 2 |
| Upstream wall time | 1.6500 s |
| Speedup | 2.89x |

With shared AMRProt.fa + AMRProt-mutation.tsv (-O Acinetobacter_baumannii), matched amrfinder 4.2.7 on 8/8 positives (7 EXACTP + 1 POINTP gyrA_S81L) with 0/200 false positives on polar proteins. Built-in 22-ref DB recovered 5/5 covered genes with 0 FP in 0.02s.

[Benchmark record 1](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/latest/results/parity_all72_410a575.json#L18)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for amr-scan-rs](../docs/deps/amr-scan-rs.svg)

| Metric | Upstream (AMRFinderPlus 4.2.7) | Rust (`amr-scan-rs`) |
| --- | --- | --- |
| Runtime ecosystem | Perl, C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 6 packages | 0 external crates.io dependencies |
| Transitive packages | 62 packages (max depth 5) | 0 runtime packages |
| Artifact / footprint | 812 MB installed closure | 1.02 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (6 packages)</summary>

`blast`, `curl`, `hmmer`, `libcurl`, `libgcc`, `libstdcxx`

</details>

## Original software and methods

[Feldgarden et al., AMRFinderPlus (2021)](https://doi.org/10.1038/s41598-021-91456-0)
