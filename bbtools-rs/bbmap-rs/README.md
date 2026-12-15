# bbmap-rs

Alignment & Mapping · **Production** · [All tools](../../CRATES.md) · [Build instructions](../../README.md#building-from-source) · [CLI source](src/main.rs)

## Short-read mapping and host filtering

Indexes references locally and scores short-read alignments in Rust. The benchmark asks whether each read was mapped, irrespective of where it landed.

## Included options

**Commands**  `map`, `dehost`, `index`

**Selected options**  `--ref`, `--in`, `--in2`, `--out`, `--covstats`, `--covhist`, `--minid`, `--maxindel`, `--qtrim`, `--trimq`, `--untrim`, `--ambig`, `--k`, `--w`, `--maxinsert`, `--sort`, `--interleaved`, `--single`, `--threads`, `--outu`

<details>
<summary>Additional command-line options</summary>

**Options**  `-t`, `--outu2`, `--outm`, `--outm2`, `--min-hits`, `--min-id`, `--max-ram`, `--save-index`, `--bits`

</details>

## Excluded options and limits

Reading Java BBMap indexes, complete scoring compatibility and JVM memory flags.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | ERR15799235 interleaved 10,000 read pairs mapped to 200 polar contigs |
| Size | 20,000 reads (3.02 Mb) vs 200 contigs (5.65 Mb) |
| Reference | BBTools 39.91, bbmap.sh |
| Agreement | Near-exact agreement |
| Mapping status agreement (%) | 99.70 |
| Rust wall time | 0.408 s |
| Reported threads | 2 |
| Comparator wall time | 6.584 s |
| Comparator time ÷ Rust time | 16.14× |

19,940 of 20,000 status calls agreed. Rust mapped 785 reads and BBMap mapped 797.

[Benchmark record 6 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json#L107)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for bbmap-rs](../../docs/deps/bbmap-rs.svg)

| Metric | Upstream (BBTools bbmap.sh 39.80) | Rust (`bbmap-rs`) |
| --- | --- | --- |
| Runtime ecosystem | Java (JVM), C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 4 packages | 0 external crates.io dependencies |
| Transitive packages | 69 packages (max depth 5) | 0 runtime packages |
| Artifact / footprint | 695 MB installed closure | 0.88 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (4 packages)</summary>

`bzip2`, `libgcc`, `openjdk`, `samtools`

</details>

## Original software and methods

[Brian Bushnell, BBMap and the BBTools suite](https://bbmap.org/)
