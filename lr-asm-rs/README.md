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
| Input | 50 kb circular synthetic chromosome + 20x simulated HiFi reads (83 reads, 1,008,552 bp, 10-15 kb, 0.1% SNP error) |
| Size | 50 kb ref, 1.01 Mb reads |
| Reference | Known template |
| Agreement | Custom task or no direct upstream run |
| Ref recovery and identity (%) | 100.00 |
| Rust wall time | 0.126 s |
| Reported threads | 2 |
| Upstream wall time | No paired timing |

A 50 kb circular template supplied the truth. No metaMDBG time was recorded.

[Benchmark record 41 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json#L737)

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
