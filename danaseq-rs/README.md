# danaseq-rs

Orchestration & CLI · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs) · [Database setup](../README.md#runtime-database-setup)

## Tool registry and MAG workflow

Uses a compiled registry to locate binaries, check installations and dispatch file-based stages. The timing below measures executable discovery. It excludes the analysis stages.

## Included options

**Commands**  `doctor`, `install-shims`, `mag-run`

**Selected options**  `--root`, `--json`, `--bin-dir`, `--outdir`, `--fasta`, `--depths`, `--bams`, `-o`, `--threads`, `-t`, `--hmm-db`, `--markers`, `--min-len`, `--auto-code`, `--fast4`, `--filter-euk`, `--euk-threshold`, `--seed`

The installer extracts all 207 accessions in [the marker sets](data/marker_sets.json). Its `--env` output sets `DANASEQ_HMM_DB` for `mag-run`. A path supplied with `--hmm-db` overrides it.

## Excluded options and limits

Nextflow’s scheduler, executor profiles, caching semantics and the complete set of danaSeq pipelines.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | 72-crate danaseq-rust staging workspace at commit 410a575 |
| Size | 72 crates (72,841,904 bytes release binaries) |
| Reference | Expected registry entries |
| Agreement | Custom task or no direct upstream run |
| Crates passing the installation check | 72 |
| Rust wall time | 0.5076 s |
| Reported threads | 2 |
| Upstream wall time | No paired timing |

The shim installation took an additional 0.0102 s for 146 entries. In a separate 16-sample workflow run, median runtime was 112.8 s per sample on four cores, with a peak of 968 MB.

[Benchmark record 22 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json#L395) · [16-sample workflow](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/polar16_410a575_summary.json)

## Original software and methods

[Cryomics Lab, danaSeq workflow and source](https://github.com/rec3141/danaSeq)
