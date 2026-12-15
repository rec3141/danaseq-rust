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
| Input | Synthetic 2-replicon circular bacterial genome (500 kb chromosome with 1.5 kb exact direct repeat + 100 kb circular plasmid; 40x 2x150 bp PE + 20x 5-8 kb long reads) |
| Size | 600 kb genome (2 circular replicons); 79,999 PE pairs (24 Mb) + 1,849 long reads (12.01 Mb); SPAdes k127 GFA (4 segments, 586 KB) + PAF (235 KB) |
| Reference | Unicycler 0.5.1 |
| Agreement | Different algorithm / stage scope |
| Head to head base identity pct | 100.00 |
| Rust wall time | 0.0079 s (median of 2 warm-cache interleaved replicates) |
| Reported threads | 4 |
| Upstream wall time | 153.0400 s (median of 2 warm-cache interleaved replicates) |
| Speedup | Not directly ratioed (stage vs end-to-end) |

Interleaved n=2 replicates (n=2 used because single upstream run exceeds 60s) after warm-up pass and OS page-cache warming at 4 threads. Both closed 2/2 replicons to exact ground-truth circular rotations (500,000 bp repeat-bridged chromosome + 100,000 bp self-loop plasmid = 600,000 bp, N50 500,000 bp, 100.000% base identity vs truth and 100.000% head-to-head identity, 0 mismatches/indels, byte-identical across replicates). Algorithmic scope differs: graph-close-rs is a standalone GFA circular closer operating on the pre-built SPAdes k127 graph plus minimap2 long-read PAF (graph-close-rs close: 0.0078-0.0081s, median 0.0079s; paired minimap2 PAF alignment: 0.253-0.398s, median 0.326s), whereas Unicycler 0.5.1 is a full end-to-end hybrid assembler (129.31-176.77s total, median 153.04s; stage breakdown: multi-k SPAdes 70-110s, post-SPAdes graph bridging/closing 31-39s, BLAST replicon rotation 26-27s).

[Benchmark record 32 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/fe1cf3a547d1bc44e6c3aa95888fe42af0cce364/results/parity_all72_410a575.json#L627)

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
