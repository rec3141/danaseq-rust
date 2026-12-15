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
| Input | Real polar metagenome assembly (ERR10878205 paired) |
| Size | 27.21 Mb (16,905 contigs >= 500 bp) |
| Reference | QUAST 5.3.0 |
| Agreement | Exact on the reported metric |
| Shared metrics exact match pct | 100.00 |
| Rust wall time | 0.1405 s (median of 3 warm-cache interleaved replicates) |
| Reported threads | 4 |
| Upstream wall time | 1.8171 s (median of 3 warm-cache interleaved replicates) |
| Speedup | 12.93x |

Bit-exact 22/22 (100.0%) agreement across all shared QUAST metrics at -m 500 -t 4: # contigs=16,905, Total length=27,209,580 bp, Largest contig=25,950 bp, N50=1,537, N90=1,067, auN=2,147.8, L50=5,589, L90=14,269, GC=62.90%, # N's per 100 kbp=0.00, and all length-threshold counts/totals (>=0 to >=50,000 bp). Upstream QUAST invoked with --no-plots --no-html --no-icarus (plus a distutils.version.LooseVersion shim for Python 3.13). 12.93x faster.

[Benchmark record 59 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/fe1cf3a547d1bc44e6c3aa95888fe42af0cce364/results/parity_all72_410a575.json#L1175)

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
