# bandage-rs

Assembly & Graphs · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs)

## Assembly graph inspection

Reads oriented GFA segments and links directly. Subgraph reduction preserves the selected graph, while the SVG renderer computes its own layout without a Qt session.

## Included options

**Commands**  `info`, `reduce`, `querypaths`, `image`

| Command | Selected options |
| --- | --- |
| `info` | `--json`, `--components-tsv`, `--threads` |
| `reduce` | `-o`, `--out`, `--scope`, `--nodes`, `--bins`, `--bin-id`, `--distance`, `--min-component-bp`, `--fasta` |
| `querypaths` | `-q`, `--query`, `-o`, `--out`, `--json`, `-k`, `--kmer`, `-w`, `--window`, `--min-identity`, `--min-coverage`, `--max-nodes` |
| `image` | `--out`, `-o`, `--width`, `--height`, `--color`, `--bins`, `--labels`, `--max-nodes`, `--min-component-bp`, `--title`, `-t`, `--threads` |

<details>
<summary>Additional command-line options</summary>

**querypaths**  `--max-paths`, `-t`, `--threads`

</details>

## Excluded options and limits

Interactive Qt editing, GUI selections and pixel-identical Bandage layouts.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | Realistic multi-component bacterial metagenome GFA v1.0 assembly graph (real Polar DNA sequences, 55M overlaps, bubbles, branches, dead ends, DP:f:/KC:i: tags) |
| Size | 5,000 nodes, 7,500 edges, 25,003,126 bp (25.32 MB GFA) |
| Reference | Bandage v0.8.1 (Bandage) |
| Agreement | Exact on the reported metric |
| Topology core exact match pct | 100.00 |
| Rust wall time | 0.1097 s (median of 3 warm-cache interleaved replicates) |
| Reported threads | 1 |
| Upstream wall time | 0.4442 s (median of 3 warm-cache interleaved replicates) |
| Speedup | 4.05x |

Interleaved n=3 replicates at 1 thread (bandage-rs info --threads 1 vs QT_QPA_PLATFORM=offscreen Bandage info) after OS page-cache warming and 1 warm-up pass: median 0.1097s vs 0.4442s (4.05x). Exact 11/11 match on core Bandage info statistics: node_count=5000, edge_count=7500, overlap=55..55 bp, total_length=25003126 bp, dead_ends=618 (6.18%), connected_components=117, largest_component=855987 bp, N50=6406 bp, median_depth=41.40x. Total length no overlaps differed slightly by overlap-deduplication convention on branching hubs (24590626 vs 24728126 bp).

[Benchmark record 3](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/latest/results/parity_all72_410a575.json#L65)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for bandage-rs](../docs/deps/bandage-rs.svg)

| Metric | Upstream (Bandage 0.9.0) | Rust (`bandage-rs`) |
| --- | --- | --- |
| Runtime ecosystem | Qt5 / X11, C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 7 packages | 0 external crates.io dependencies |
| Transitive packages | 120 packages (max depth 6) | 0 runtime packages |
| Artifact / footprint | 326 MB installed closure | 1.02 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (7 packages)</summary>

`libc6`, `libgcc-s1`, `libqt5core5t64`, `libqt5gui5t64`, `libqt5svg5`, `libqt5widgets5t64`, `libstdc++6`

</details>

## Original software and methods

[Wick et al., Bandage (2015)](https://doi.org/10.1093/bioinformatics/btv383)
