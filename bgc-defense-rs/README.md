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
| Input | Synthetic cassette panel and a real annotation set |
| Size | 37 CDS, 14 HMM tblout hits (12 cassettes/decoys); 1,328 MAG CDS |
| Reference | DefenseFinder 2.0.1 on the real sample |
| Agreement | High agreement |
| Cassette detection F1 | 1.0000 |
| Rust wall time | 0.004 s (real sample) |
| Reported threads | 2 |
| Comparator wall time | 19.89 s |

The recorded Rust time of 0.0023 s is for a synthetic fixture. On the same real sample the two runs took 0.004 s and 19.89 s and both returned zero systems. The two workloads cannot support the headline speed ratio.

[Benchmark record 15 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json#L269)

## Original software and methods

[Tesson et al., DefenseFinder (2022)](https://doi.org/10.1038/s41467-022-30269-9) · [Blin et al., antiSMASH 7 (2023)](https://doi.org/10.1093/nar/gkad344)
