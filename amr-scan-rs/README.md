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
| Input | Labeled screening panel |
| Size | 208 proteins |
| Reference | AMRFinderPlus 4.2.7 |
| Agreement | Exact on the reported metric |
| AMR call F1 | 1.0000 |
| Rust wall time | 0.57 s |
| Reported threads | 2 |
| Comparator wall time | 1.65 s |
| Comparator time ÷ Rust time | 2.89× |

The exact score covers eight positives and 200 background records with the shared reference. The embedded catalog has narrower coverage.

[Benchmark record 1 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json#L17)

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
