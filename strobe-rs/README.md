# strobe-rs

Alignment & Mapping · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs)

## Short-read alignment with randstrobes

Pairs syncmer seeds into randstrobes for mapping and abundance estimation. The headline agreement is conditional on both programs mapping a read.

## Included options

Paired or interleaved reads, syncmer and window parameters, indexing, output selection and abundance estimation.

**Selected options**  `--output`, `--read-len`, `--syncmer-t`, `--w-min`, `--w-max`, `--threads`, `--aemb`, `--interleaved`, `--index`, `--use-index`, `--rg-id`, `--rg`, `--max-seed-occ`, `--min-score`

<details>
<summary>Additional command-line options</summary>

**Options**  `-o`, `-r`, `-k`, `-s`, `-t`, `-1`, `-2`, `-U`, `-A`, `-B`, `-O`, `-E`, `-L`, `-M`

</details>

## Excluded options and limits

Long-read splice alignment, a full SAM postprocessing suite and guaranteed compatibility with upstream persistent indexes.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | ERR15799235 10,000 real paired reads mapped to 200 megahit contigs (ERR15799235.megahit.fasta) |
| Size | 200 contigs (1,069,372 bp); 10,000 paired reads (20,000 mates) |
| Reference | strobealign |
| Agreement | High agreement |
| Contig agreement among jointly mapped mates (%) | 97.77 |
| Rust wall time | 0.2171 s |
| Reported threads | 2 |
| Comparator wall time | 0.6703 s |
| Comparator time ÷ Rust time | 3.09× |

483 of 494 jointly mapped mates agreed on contig. Rust mapped 494 mates and strobealign mapped 1,565. Among upstream alignments with at least 50 matched bases, Rust recovered 490 of 654.

[Benchmark record 68 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json#L1223)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for strobe-rs](../docs/deps/strobe-rs.svg)

| Metric | Upstream (strobealign 0.17.0) | Rust (`strobe-rs`) |
| --- | --- | --- |
| Runtime ecosystem | C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 5 packages | 0 external crates.io dependencies |
| Transitive packages | 7 packages (max depth 3) | 0 runtime packages |
| Artifact / footprint | 28 MB installed closure | 1.02 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (5 packages)</summary>

`isa-l`, `libgcc`, `libstdcxx`, `libzlib`, `zlib`

</details>

## Original software and methods

[Sahlin, Strobealign (2022)](https://doi.org/10.1186/s13059-022-02831-7)
