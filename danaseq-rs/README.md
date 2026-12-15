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
| Reference | Nextflow danaSeq pipeline driver |
| Agreement | Custom tool / no standalone upstream binary |
| Crates verified ok | 72 |
| Rust wall time | 0.5076 s |
| Reported threads | 2 |
| Upstream wall time | No paired timing |
| Speedup | N/A |

doctor (0.5076 s): 72/72 registered crates found and verified OK across all 7 stages (total 72,841,904 bytes). install-shims (0.0102 s): created 146 symlinks/POSIX shims cleanly. mag-run preflight collision safety at commit 410a575: rejected hardlink (08_downstream/viz/summary.json) and symlink (08_downstream/viz/bins.json) input collisions (rc=1) with declared input preserved intact.

[Benchmark record 22](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/latest/results/parity_all72_410a575.json#L574)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for danaseq-rs](../docs/deps/danaseq-rs.svg)

| Metric | Upstream (Nextflow + danaSeq conda stack) | Rust (`danaseq-rs`) |
| --- | --- | --- |
| Runtime ecosystem | Nextflow (JVM), Python / ML, R, Perl, C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 22 conda environments (Nextflow `25.10.4`) | 0 external crates.io dependencies |
| Transitive packages | 758 unique packages (3133 instances across envs) | 0 runtime packages |
| Artifact / footprint | 19.6 GB unique (54.2 GB across envs) | 0.82 MB ELF binary (OS `libc`/`libm`/`libgcc_s` only) (72-crate suite: 71.8 MB) |

<details>
<summary>Upstream conda environments (22 environments)</summary>

`illumina_assembly/dana-illumina-mag-bbmap`, `illumina_assembly/dana-illumina-mag-binning`, `illumina_assembly/dana-illumina-mag-megahit`, `illumina_assembly/dana-illumina-mag-spades`, `mag_analysis/dana-mag-annotate`, `mag_analysis/dana-mag-antismash`, `mag_analysis/dana-mag-assembly`, `mag_analysis/dana-mag-binette`, `mag_analysis/dana-mag-binning`, `mag_analysis/dana-mag-classify`, `mag_analysis/dana-mag-derep`, `mag_analysis/dana-mag-genomic`, `mag_analysis/dana-mag-gtdbtk`, `mag_analysis/dana-mag-pathviz`, `mag_analysis/dana-mag-prokka`, `mag_analysis/dana-mag-quality`, `mag_analysis/dana-mag-strain`, `mag_analysis/dana-mag-vamb`, `nanopore_live/dana-bakta`, `nanopore_live/dana-bbmap`, `nanopore_live/dana-prokka`, `nanopore_live/dana-tools`

</details>

## Original software and methods

[Cryomics Lab, danaSeq workflow and source](https://github.com/rec3141/danaSeq)
