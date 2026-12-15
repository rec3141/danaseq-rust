# plasmid-link-rs

Mobile Genetic Elements · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs)

## Host association summaries

Combines existing evidence about contigs and bins into ranked associations. The fixture tests assigned labels. An inferred association alone does not establish host range or transfer.

## Included options

Association reporting, evidence summaries and evaluation of labeled examples.

**Selected options**  `--threads`, `--out`

## Excluded options and limits

Experimental validation of host range, transfer prediction and an independent upstream command with equivalent scores.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | synthetic 4-MAG + 6-MGE multi-channel fixture |
| Size | 4 host MAGs (160 kb), 6 MGEs (47,240 bp), 3 samples |
| Reference | Known associations |
| Agreement | Custom task or no direct upstream run |
| Host link F1 | 1.0000 |
| Rust wall time | 0.01 s |
| Reported threads | 2 |
| Upstream wall time | No paired timing |

All five labeled associations were recovered. The benchmark contains no separate upstream runtime.

[Benchmark record 57 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json#L1025)

## Original software and methods

[Cryomics Lab, danaSeq workflow and source](https://github.com/rec3141/danaSeq)
