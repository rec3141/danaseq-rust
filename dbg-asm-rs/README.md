# dbg-asm-rs

Assembly & Graphs · **Experimental** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs)

**Experimental prototype.** Use an established upstream assembler for production work.

## Short-read assembly prototype

Builds de Bruijn graphs over a series of k values and emits sequence and graph files. The small reference test uses SPAdes as its comparator. MEGAHIT is the design reference.

## Included options

Paired or interleaved reads, a k-mer list, abundance cutoffs, FASTA and GFA output.

**Selected options**  `-1`, `-2`, `--interleaved`, `--k-list`, `--min-count`, `--min-contig`, `--out-fasta`, `--out-gfa`, `--keep-all-k-gfa`, `--threads`, `--stats`, `--min-pe-links`, `--max-pairs`, `--no-scaffold`, `--junctions`, `--weak-link-ratio`, `--bubble-ratio`, `--low-local-ratio`

## Excluded options and limits

MEGAHIT’s succinct graph engine and production-scale metagenome assembly guarantees.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | 50 kb synthetic bacterial chromosome + 20x 2x150bp PE reads (3,334 pairs, 1,000,200 bp, 0.1% SNP error) |
| Size | 50 kb ref, 1.00 Mb reads |
| Reference | SPAdes v4.0.0 (spades.py --isolate) |
| Agreement | High agreement on the reported metric |
| Ref recovery and identity pct | 100.00 |
| Rust wall time | 0.3120 s |
| Reported threads | 2 |
| Upstream wall time | 3.7510 s |
| Speedup | 12.02x |

dbg-asm-rs assembled 1 contig of 50,000 bp (N50=50,000 bp, 100.000% ref recovery, 100.0000% identity via minimap2 -x asm5). SPAdes v4.0.0 (--isolate) assembled 1 contig of 50,077 bp (N50=50,077 bp, includes 77 bp terminal k-mer overlap, 100.000% ref recovery, 100.0000% identity).

[Benchmark record 23](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/latest/results/parity_all72_410a575.json#L592)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for dbg-asm-rs](../docs/deps/dbg-asm-rs.svg)

| Metric | Upstream (MEGAHIT 1.2.9) | Rust (`dbg-asm-rs`) |
| --- | --- | --- |
| Runtime ecosystem | Python, C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 7 packages | 0 external crates.io dependencies |
| Transitive packages | 24 packages (max depth 3) | 0 runtime packages |
| Artifact / footprint | 257 MB installed closure | 0.99 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (7 packages)</summary>

`_openmp_mutex`, `bzip2`, `libgcc`, `libgomp`, `libstdcxx`, `libzlib`, `python`

</details>

## Original software and methods

[Li et al., MEGAHIT (2015)](https://doi.org/10.1093/bioinformatics/btv033)
