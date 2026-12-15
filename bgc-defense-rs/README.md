# bgc-defense-rs

Annotation & Function · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs)

## Gene-cluster reports

Groups existing feature annotations by genomic neighborhood and evaluates local rules. A detected group describes a computational match. It does not establish biological activity.

## Included options

Rule-based cluster summaries, annotation-table import and per-bin reporting.

**Selected options**  `--threads`, `--version`, `--help`

## Excluded options and limits

Complete upstream model collections, antiSMASH’s full prediction suite and chemical structure analysis.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | 10 real Polar MAGs (28,044 real proteins) + synthetic 12-cassette/decoy panel |
| Size | 10 Polar MAGs (26.35 Mb, 28,044 real proteins, 1,713 DefenseFinder+CasFinder HMMs) |
| Reference | defense-finder 2.0.1 (antismash 8.0.4 installed) |
| Agreement | Near-exact on the reported metric |
| Locus f1 vs defensefinder | 1.0000 (domtblout); 0.8593 (tblout) |
| Rust wall time | 33.0200 s (median of 2 warm-cache interleaved replicates) |
| Reported threads | 4 |
| Upstream wall time | 61.2800 s (median of 2 warm-cache interleaved replicates) |
| Speedup | 1.86x |

Added zero-dependency MacSyFinder v2 XML loader (--models, --antidefense), HMM file_stem->internal NAME mapping, and per-group MWIS arbitration; combined with Perf 7 optimized hmmscan-rs. On 10 real Polar MAGs (26.35 Mb, 28,044 proteins x 1,713 DefenseFinder+CasFinder HMMs, 4 threads, warm-cache n=2 interleaved): exact 57/57 loci (F1=1.0000, 0 FP, 0 FN, 56/57 exact subtype) on shared domtblout (crate-only 0.066s), and 57/57 recall / 0.8593 F1 on hmmscan-rs tblout (crate-only 0.070s). End-to-end hmmscan-rs + bgc-defense-rs median 33.02s vs defense-finder 2.0.1 61.28s (1.86x faster; plus 1.0000 on synthetic 12-cassette panel).

[Benchmark record 15](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/latest/results/parity_all72_410a575.json#L380)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for bgc-defense-rs](../docs/deps/bgc-defense-rs.svg)

| Metric | Upstream (DefenseFinder 2.0.1) | Rust (`bgc-defense-rs`) |
| --- | --- | --- |
| Runtime ecosystem | Python, Perl, C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 6 packages | 0 external crates.io dependencies |
| Transitive packages | 76 packages (max depth 5) | 0 runtime packages |
| Artifact / footprint | 688 MB installed closure | 0.97 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (6 packages)</summary>

`click`, `colorlog`, `macsyfinder`, `pyhmmer`, `pyrodigal`, `python`

</details>

## Original software and methods

[Tesson et al., DefenseFinder (2022)](https://doi.org/10.1038/s41467-022-30269-9) · [Blin et al., antiSMASH 7 (2023)](https://doi.org/10.1093/nar/gkad344)
