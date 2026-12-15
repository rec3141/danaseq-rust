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
| Input | Synthetic 20-node, 20-edge GFA v1.0 (103,307 bp, 55M overlaps, 2 connected components, 1 simple bubble, 3 dead ends) |
| Size | 20 nodes, 20 edges, 103,307 bp |
| Reference | Bandage v0.8.1 (Bandage) |
| Agreement | Exact on the reported metric |
| Topology and reduction match (%) | 100.00 |
| Rust wall time | 0.0017 s |
| Reported threads | 2 |
| Comparator wall time | 0.0087 s |
| Comparator time ÷ Rust time | 5.12× |

The match covers topology counts and subgraph reduction. It says nothing about SVG layout.

[Benchmark record 3 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json#L53)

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
