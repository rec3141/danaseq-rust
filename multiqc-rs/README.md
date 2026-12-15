# multiqc-rs

Reporting & QC · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs)

## Multi-sample QC reports

Scans directories for supported reports and aggregates sample metrics into HTML, SVG and JSON. The test checks how many expected samples appear.

## Included options

Directory scanning, search depth, report title, worker count and HTML or JSON output.

**Commands**  `scan`

**Selected options**  `--out-html`, `-o`, `--out-json`, `-j`, `--title`, `--threads`, `-t`, `--max-depth`

## Excluded options and limits

Python plugins, arbitrary MultiQC templates and universal support for third-party report formats.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | 3 fastqc-rs outputs (err25k_R1, err20k_R1, err20k_R2) |
| Size | 3 reports (65,000 total reads, 10.29 Mbp) |
| Reference | Expected sample list |
| Agreement | Custom task or no direct upstream run |
| Samples aggregated fraction | 1.0000 |
| Rust wall time | 0.001 s |
| Reported threads | 2 |
| Upstream wall time | No paired timing |

Three FastQC directories supplied the expected sample list. No live MultiQC comparison was available.

[Benchmark record 50 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json#L899)

## Original software and methods

[Ewels et al., MultiQC (2016)](https://doi.org/10.1093/bioinformatics/btw354)
