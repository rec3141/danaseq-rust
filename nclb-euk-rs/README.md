# nclb-euk-rs

Eukaryotic Binning · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs)

## Eukaryotic binning and quality reports

Combines binning, removal of discordant contigs and marker-based quality estimates. The benchmark checks the purity of a particular refinement result. This is a custom danaSeq component.

## Included options

**Commands**  `bin`, `peel`, `qc`

**Selected options**  `--fasta`, `--bins`, `--bins-dir`, `--depths`, `--euk-ids`, `--out`, `--report`, `--min-contig-len`, `--min-bin-bp`, `--max-bin-bp`, `--keep-small`, `--prefix`, `--threads`, `--seed`, `--mega-bp`, `--inspect-min-bp`, `--min-daughter-bp`, `--drop-unassigned`, `--hits`, `--max-evalue`

<details>
<summary>Additional command-line options</summary>

**Options**  `-o`, `-f`, `-d`, `-t`, `-b`, `--min-bitscore`, `--euk-markers`

</details>

## Excluded options and limits

An end-to-end BUSCO gene prediction run, automatic lineage download or a standalone upstream CLI with identical behavior.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | Synthetic 26.0 Mbp multi-sample eukaryotic assembly (20.0 Mbp chimera_euk + 6.0 Mbp clean_euk) |
| Size | 104 contigs (26.0 Mbp, 2 depth samples) |
| Reference | None |
| Agreement | Custom tool / no standalone upstream binary |
| Peeled contig purity | 1.0000 |
| Rust wall time | 0.1100 s |
| Reported threads | 2 |
| Upstream wall time | No paired timing |
| Speedup | N/A |

Custom eukaryotic binning/peeling tool (no upstream). nclb-euk-rs peel (2 threads, 0.114 s, 28.9 MB peak RSS) inspected chimera_euk (10 Mbp eukA GC=0.36 + 10 Mbp eukB GC=0.62) and peeled it cleanly via multimodal_scan into chimera_euk.euk1 (40 eukB contigs, 10.0 Mbp, 100.0% purity) and chimera_euk.euk2 (40 eukA contigs, 10.0 Mbp, 100.0% purity) with 0 bp remainder, while leaving clean_euk (24 eukC contigs, 6.0 Mbp) untouched (100.0% purity; overall 104/104 contigs pure).

[Benchmark record 52](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/latest/results/parity_all72_410a575.json#L1367)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for nclb-euk-rs](../docs/deps/nclb-euk-rs.svg)

| Metric | Upstream | Rust (`nclb-euk-rs`) |
| --- | --- | --- |
| Runtime ecosystem | Custom danaSeq tool (no standalone upstream binary) | Pure Rust 2021 (`std` only) |
| Direct dependencies | — | 0 external crates.io dependencies |
| Transitive packages | — | 0 runtime packages |
| Artifact / footprint | — | 1.05 MB ELF binary (`libz.so.1`) |

## Original software and methods

[NCLB project, original implementation](https://github.com/rec3141/nclb) · [Cryomics Lab, danaSeq workflow and source](https://github.com/rec3141/danaSeq)
