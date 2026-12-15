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
| Input | 32 paired-end samples across 3 standard QC modules: 64 FastQC reports (fastqc_data.txt), 32 samtools flagstat reports, and 32 featureCounts summary reports (192 total files scanned, 1.23 MB) |
| Size | 32 samples (128 QC reports across 3 modules) |
| Reference | MultiQC 1.35 |
| Agreement | Exact on the reported metric |
| Exact metric agreement fraction | 1.0000 |
| Rust wall time | 0.0201 s (median of 3 warm-cache interleaved replicates) |
| Reported threads | 2 |
| Upstream wall time | 4.6233 s (median of 3 warm-cache interleaved replicates) |
| Speedup | 230.01x |

Head-to-head scan and HTML/JSON report generation on identical 32-sample input directory (multiqc-rs scan -t 2 vs single-threaded Python MultiQC 1.35). OS page cache warmed + 1 untimed warmup pass before 3 interleaved replicates (multiqc-rs, MultiQC x3): multiqc-rs median 0.0201s (range 0.0174-0.0210s) vs MultiQC median 4.6233s (range 4.3197-5.5382s; 230.0x speedup). Parsed 128/128 reports (100% sample discovery match across all 3 modules: 64/64 FastQC, 32/32 samtools flagstat, 32/32 featureCounts; 0 warnings). Exact metric parity vs MultiQC data tables: FastQC 64/64 exact Total Sequences (max diff=0), 64/64 exact %GC (max diff=0.0), 64/64 exact sequence length and poor-quality count; samtools flagstat 32/32 exact total reads, mapped reads, properly paired reads, duplicates, and mapped % (max diff=0.0000%); featureCounts 32/32 exact Assigned and Total fragment counts and assigned % within 2-decimal rounding (max diff=0.0049%).

[Benchmark record 50 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/fe1cf3a547d1bc44e6c3aa95888fe42af0cce364/results/parity_all72_410a575.json#L980)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for multiqc-rs](../docs/deps/multiqc-rs.svg)

| Metric | Upstream (MultiQC 1.35) | Rust (`multiqc-rs`) |
| --- | --- | --- |
| Runtime ecosystem | Python, C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 27 packages | 0 external crates.io dependencies |
| Transitive packages | 112 packages (max depth 4) | 0 runtime packages |
| Artifact / footprint | 958 MB installed closure | 1.34 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (27 packages)</summary>

`click`, `coloredlogs`, `humanize`, `importlib-metadata`, `jinja2`, `jsonschema`, `markdown`, `natsort`, `numpy`, `packaging`, `pillow`, `plotly`, `polars`, `polars-runtime-compat`, `pyaml-env`, `pydantic`, `python`, `python-dotenv`, `python-kaleido`, `pyyaml`, `requests`, `rich`, `rich-click`, `spectra`, `tiktoken`, `tqdm`, `typeguard`

</details>

## Original software and methods

[Ewels et al., MultiQC (2016)](https://doi.org/10.1093/bioinformatics/btw354)
