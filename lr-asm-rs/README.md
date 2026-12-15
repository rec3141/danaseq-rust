# lr-asm-rs

Assembly & Graphs · **Experimental** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs)

**Experimental prototype.** Use an established upstream assembler for production work.

## Minimizer-space assembly prototype

Constructs successive graphs in minimizer space and reconstructs sequences from long reads. The benchmark measures recovery of a known template.

## Included options

Minimizer density, graph orders, abundance filters, graph cleanup and FASTA or GFA output.

**Selected options**  `--in`, `-o`, `--out-dir`, `--min-l`, `--density`, `--k-list`, `--min-abund`, `--min-contig`, `--threads`, `--stats`, `--no-heal`

## Excluded options and limits

The full metaMDBG production pipeline, polishing stack and validation on complex communities.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | Synthetic 2-replicon circular bacterial metagenome (1.0 Mb + 0.5 Mb; 35x simulated HiFi reads, 9-12 kb, 0.3% error) |
| Size | 1.50 Mb genome (2 circular replicons); 5,006 reads (52.52 Mb, 17 MB FASTQ.gz) |
| Reference | metaMDBG 1.3.1 |
| Agreement | High agreement on the reported metric |
| Head to head aligned identity pct | 100.00 |
| Rust wall time | 2.5300 s (median of 2 warm-cache interleaved replicates) |
| Reported threads | 4 |
| Upstream wall time | 106.4190 s (median of 2 warm-cache interleaved replicates) |
| Speedup | 42.06x |

Interleaved n=2 replicates (n=2 used because single upstream run exceeds 60s) after warm-up pass and OS page-cache warming at 4 threads; lr-asm-rs 2.47-2.59s (median 2.53s, 42.1x faster) vs metaMDBG 1.3.1 104.94-107.90s (median 106.42s). Both emitted 2 circular-tagged contigs matching both replicons: lr-asm-rs 1,499,828 bp (N50 999,827 bp, 99.87% truth coverage, 99.9991% identity vs truth, byte-identical across replicates) vs metaMDBG 1,493,271 bp (N50 997,808 bp, 99.55% truth coverage, 100.000% identity vs truth; ~6.7 kb trimmed at circular seams). Head-to-head alignment covered 99.87% of metaMDBG (1,491,316/1,493,271 bp) at 99.9991% base identity (99.43% of lr-asm-rs). lr-asm-rs uses a 3-step k' schedule (8,15,25) vs metaMDBG's 105 iterative multi-k passes.

[Benchmark record 41 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/fe1cf3a547d1bc44e6c3aa95888fe42af0cce364/results/parity_all72_410a575.json#L809)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for lr-asm-rs](../docs/deps/lr-asm-rs.svg)

| Metric | Upstream (metaMDBG 1.3.1) | Rust (`lr-asm-rs`) |
| --- | --- | --- |
| Runtime ecosystem | k8/V8 JS, C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 7 packages | 0 external crates.io dependencies |
| Transitive packages | 12 packages (max depth 4) | 0 runtime packages |
| Artifact / footprint | 588 MB installed closure | 0.87 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (7 packages)</summary>

`_openmp_mutex`, `libgcc`, `libgomp`, `libstdcxx`, `libzlib`, `minimap2`, `time`

</details>

## Original software and methods

[Benoit et al., metaMDBG](https://doi.org/10.1038/s41587-023-01983-6)
