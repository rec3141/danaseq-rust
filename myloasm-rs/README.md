# myloasm-rs

Assembly & Graphs · **Experimental** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs)

**Experimental prototype.** Use an established upstream assembler for production work.

## Long-read overlap assembly prototype

Builds an overlap and string graph from long reads and uses sequence differences when filtering overlaps. The reported recovery test uses a small known template.

## Included options

Overlap length and identity controls, containment and SNP filters, threading and contig thresholds.

**Selected options**  `--in`, `-o`, `-i`, `--out`, `--min-overlap`, `--min-id`, `--contain-id`, `--snp-filter`, `--no-snp-filter`, `--min-contig`, `-t`, `--threads`, `-k`, `-w`, `--stats`

## Excluded options and limits

The complete upstream polishing workflow and production-scale strain resolution guarantees.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | 50 kb circular synthetic chromosome + 20x simulated HiFi reads (83 reads, 1,008,552 bp, 10-15 kb, 0.1% SNP error) |
| Size | 50 kb ref, 1.01 Mb reads |
| Reference | Known template |
| Agreement | Custom task or no direct upstream run |
| Ref recovery and identity (%) | 100.00 |
| Rust wall time | 0.217 s |
| Reported threads | 2 |
| Upstream wall time | No paired timing |

The test used a known 50 kb template. The original assembler was unavailable.

[Benchmark record 51 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json#L917)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for myloasm-rs](../docs/deps/myloasm-rs.svg)

| Metric | Upstream (myloasm 0.5.0) | Rust (`myloasm-rs`) |
| --- | --- | --- |
| Runtime ecosystem | C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 2 packages | 0 external crates.io dependencies |
| Transitive packages | 4 packages (max depth 3) | 0 runtime packages |
| Artifact / footprint | 36 MB installed closure | 0.80 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (2 packages)</summary>

`libgcc`, `libstdcxx`

</details>

## Original software and methods

[myloasm authors, original software](https://github.com/bluenote-1577/myloasm)
