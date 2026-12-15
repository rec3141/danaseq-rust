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
| Input | Real Polar ERR10878205 250,000 paired-end reads mapped to ERR10878205 >=1 kb assembly |
| Size | 16,905 contigs (27.21 Mb); 250,000 paired reads (500,000 mates, 173 MB FASTQ) |
| Reference | strobealign (0.16.1) |
| Agreement | High agreement on the reported metric |
| M50 recall pct | 94.81 |
| Rust wall time | 2.4631 s (median of 3 warm-cache interleaved replicates) |
| Reported threads | 4 |
| Upstream wall time | 3.3754 s (median of 3 warm-cache interleaved replicates) |
| Speedup | 1.37x |

Fixed randstrobe 48+16 bit partial strobe-1 fallback + upgraded 24-seed 9-mer Bloom mate rescue. Warm-cache n=3 interleaved at 4 threads on 250k real Polar PE pairs vs ERR10878205 (27.21 Mb): M>=50 recall vs strobealign 0.16.1 rose from 61.40% to 94.81% (34,473 vs 34,718 = 99.29% count), both-MAPQ>=20 contig agreement 97.06%, same-contig-or-equal/higher-AS 97.13%, shared contig 86.06% (71.1% of diffs are MAPQ==0 duplicate-contig ties); median 2.4631s vs 3.3754s (1.37x faster).

[Benchmark record 68](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/latest/results/parity_all72_410a575.json#L1776)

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
