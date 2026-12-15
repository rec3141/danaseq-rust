# quast-rs

Assembly & Graphs · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs)

## Assembly quality summaries

Computes sequence statistics directly and adds reference-based measures when a reference is available. The benchmark checks independently calculated metrics because QUAST was unavailable.

## Included options

Multiple assemblies, reference genome or directory, labels, minimum lengths and alignment thresholds.

**Selected options**  `--reference`, `--refs-dir`, `--output-dir`, `--min-contig`, `--labels`, `--threads`, `--min-alignment`, `--min-identity`, `--eukaryote`, `--linear`, `--circular`, `--extensive-mis-size`, `--local-mis-size`, `--svg`

<details>
<summary>Additional command-line options</summary>

**Options**  `-r`, `-R`, `-o`, `-m`, `-l`, `-t`, `-k`, `-w`, `-v`

</details>

## Excluded options and limits

The entire QUAST external aligner pipeline, Icarus browser and all metaQUAST report modules.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | 200 real contigs (>=500 bp) from ERR15799235.metaspades.fasta (2,705,352 bp) + 100 kb synthetic 5-contig assembly vs 100 kb reference |
| Size | 2.71 Mb (200 real contigs) + 100 kb synth |
| Reference | Independent Python calculations |
| Agreement | Custom task or no direct upstream run |
| Exact metric agreement (%) | 100.00 |
| Rust wall time | 0.0192 s |
| Reported threads | 2 |
| Upstream wall time | No paired timing |

The metric compares results with independent Python calculations on 200 contigs. QUAST was unavailable.

[Benchmark record 59 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json#L1061)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for quast-rs](../docs/deps/quast-rs.svg)

| Metric | Upstream (QUAST 5.3.0) | Rust (`quast-rs`) |
| --- | --- | --- |
| Runtime ecosystem | Python, Java (JVM), Perl, C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 16 packages | 0 external crates.io dependencies |
| Transitive packages | 181 packages (max depth 5) | 0 runtime packages |
| Artifact / footprint | 2.28 GB installed closure | 0.86 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (16 packages)</summary>

`bedtools`, `blast`, `bwa`, `circos`, `glimmerhmm`, `joblib`, `libgcc`, `libstdcxx`, `libzlib`, `matplotlib-base`, `minimap2`, `openjdk`, `perl`, `python`, `python_abi`, `simplejson`

</details>

## Original software and methods

[Gurevich et al., QUAST (2013)](https://doi.org/10.1093/bioinformatics/btt086)
