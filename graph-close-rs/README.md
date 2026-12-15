# graph-close-rs

Assembly & Graphs · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs)

## Assembly graph closure and detangling

Evaluates graph paths with available coverage and spanning-read evidence. Tests check known graph outcomes. This is a danaSeq graph utility with two related design references.

## Included options

**Commands**  `close`, `detangle`, `stats`

**Selected options**  `--gfa`, `--out-dir`, `--bins`, `--bam`, `--sam`, `--paf`, `--depths`, `--min-flank`, `--min-spanning`, `--max-depth-ratio`, `--min-length`, `--verified-only`, `--threads`, `--json`, `--hops`, `--min-link-rc`, `--depth-split-ratio`, `--min-component-bp`, `--write-subgraphs`

## Excluded options and limits

Unicycler’s full hybrid assembly pipeline and a complete reproduction of GraphBin’s label propagation.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | Synthetic 20 kb 2-segment circular GFA (55M overlaps) + 24 spanning PAF alignments (close), and 5-segment repeat-bridged mixed-bin GFA + JGI depths (detangle) |
| Size | 20 kb cycle (2 segs) + 21.8 kb repeat-bridge GFA (5 segs) |
| Reference | Known graph paths |
| Agreement | Custom task or no direct upstream run |
| Closure and detangle accuracy (%) | 100.00 |
| Rust wall time | 0.0027 s |
| Reported threads | 2 |
| Upstream wall time | No paired timing |

The close stage took 0.0014 s. Its output matched a known 20 kb cycle. The table includes detangling.

[Benchmark record 32 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json#L575)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for graph-close-rs](../docs/deps/graph-close-rs.svg)

| Metric | Upstream (Unicycler 0.5.1) | Rust (`graph-close-rs`) |
| --- | --- | --- |
| Runtime ecosystem | Python, Perl, C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 9 packages | 0 external crates.io dependencies |
| Transitive packages | 78 packages (max depth 5) | 0 runtime packages |
| Artifact / footprint | 1.13 GB installed closure | 1.08 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (9 packages)</summary>

`blast`, `libgcc`, `libstdcxx`, `libzlib`, `miniasm`, `python`, `python_abi`, `racon`, `spades`

</details>

## Original software and methods

[Cryomics Lab, danaSeq workflow and source](https://github.com/rec3141/danaSeq) · [Wick et al., Unicycler (2017)](https://doi.org/10.1371/journal.pcbi.1005595) · [GraphBin software](https://github.com/metagentools/GraphBin)
