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
| Input | ERR15799235 proteins vs domain_207.hmm |
| Size | 2,000 proteins x 207 HMMs |
| Reference | HMMER 3.4 hmmsearch |
| Agreement | Near-exact agreement |
| Marker status exact match rate | 0.9952 |
| Rust wall time | 4.44 s |
| Reported threads | 2 |
| Comparator wall time | 1.97 s |
| Comparator time ÷ Rust time | 0.44× |

206 of 207 marker statuses matched. The comparator is HMMER search alone. Reading the HMMER table took another 0.16 s.

[Benchmark record 17 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json#L305)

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
