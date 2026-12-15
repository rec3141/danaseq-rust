# busco-euk-rs

Eukaryotic QC · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs) · [Database setup](../README.md#runtime-database-setup)

## Eukaryotic marker completeness

Scores marker copies from a compact local archive, profiles or hit tables. Native search and imported HMMER results need separate comparisons. The benchmark uses HMMER as the reference.

## Included options

**Commands**  `assess`, `build-odb`, `info`

**Selected options**  `--hmms`, `--proteomes`, `--odb`, `--input`, `--mode`, `--outdir`, `--scores-cutoff`, `--lengths-cutoff`, `--ko-list`, `--tblout`, `--domtblout`, `--metaeuk-bin`, `--ploidy-check`, `--no-ploidy-check`, `--svg`, `--threads`, `--quiet`, `--neg-proteomes`, `--name`, `--min-presence`

<details>
<summary>Additional command-line options</summary>

**Options**  `-i`, `-o`, `-m`, `-t`, `-q`, `--max-markers`, `--out`

</details>

The downloader builds `busco_db/euk.eukodb` from `--busco-hmms PATH`. Use `--odb` or `BUSCO_EUK_ODB` to select the archive.

## Excluded options and limits

BUSCO auto-lineage orchestration, its full gene predictor toolchain and automatic EukCC database provisioning.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | 2 public eukaryotic reference genomes: Saccharomyces cerevisiae R64 (GCF_000146045.2, 12.16 Mb) and Ostreococcus tauri (GCF_000214015.3, 13.03 Mb) |
| Size | 2 eukaryotic genomes, 25.19 Mb total |
| Reference | BUSCO 6.1.0 (--mode genome --metaeuk --offline -l eukaryota_odb10) |
| Agreement | High agreement on the reported metric |
| Completeness mae pp | 2.03 |
| Rust wall time | 18.1310 s (median of 2 warm-cache interleaved replicates) |
| Reported threads | 8 |
| Upstream wall time | 276.8750 s (median of 2 warm-cache interleaved replicates) |
| Speedup | 15.27x |

Head-to-head interleaved n=2 benchmark (8 threads, page-cache warmed, lineage pre-downloaded and timed strictly offline) comparing busco-euk-rs assess -m genome (built-in 72-marker eukaryota_core72 ODB) vs upstream BUSCO 6.1.0 -m genome --metaeuk --offline -l eukaryota_odb10 (255 markers, MetaEuk 7.bba0d80 + HMMER 3.4). Completeness agreed within 2.03 percentage points MAE despite the 72 vs 255 marker-set difference: Saccharomyces cerevisiae C:95.8% [S:95.8%, D:0.0%], F:4.2%, M:0.0% (n=72) vs BUSCO C:93.7% [S:92.9%, D:0.8%], F:0.8%, M:5.5% (n=255), deltaC=+2.13 pp; Ostreococcus tauri C:81.9% [S:80.6%, D:1.4%], F:5.6%, M:12.5% (n=72) vs BUSCO C:80.0% [S:79.2%, D:0.8%], F:5.9%, M:14.1% (n=255), deltaC=+1.94 pp. Median offline wall time: 18.131s vs 276.875s (15.27x speedup).

[Benchmark record 17 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/fe1cf3a547d1bc44e6c3aa95888fe42af0cce364/results/parity_all72_410a575.json#L306)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for busco-euk-rs](../docs/deps/busco-euk-rs.svg)

| Metric | Upstream (BUSCO 6.1.0) | Rust (`busco-euk-rs`) |
| --- | --- | --- |
| Runtime ecosystem | Python, Java (JVM), Perl, C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 16 packages | 0 external crates.io dependencies |
| Transitive packages | 222 packages (max depth 6) | 0 runtime packages |
| Artifact / footprint | 2.40 GB installed closure | 1.89 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (16 packages)</summary>

`augustus`, `bbmap`, `biopython`, `blast`, `fonts-conda-ecosystem`, `hmmer`, `matplotlib-base`, `metaeuk`, `miniprot`, `numpy`, `pandas`, `prodigal`, `python`, `requests`, `sepp`, `wget`

</details>

## Original software and methods

[Manni et al., BUSCO (2021)](https://doi.org/10.1093/molbev/msab199) · [Saary et al., EukCC (2020)](https://doi.org/10.1186/s13059-020-02155-4)
