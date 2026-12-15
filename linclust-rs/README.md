# linclust-rs

Clustering · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs)

## Sequence clustering

Samples sequence k-mers to propose comparisons and applies identity and coverage rules to form clusters. The benchmark compares cluster membership regardless of representative ordering.

## Included options

Protein and nucleotide input, identity and coverage thresholds, k-mer sampling and clustering mode.

**Commands**  `cluster`, `derep-genes`

**Selected options**  `-i`, `-o`, `--input`, `--output`, `--seq-type`, `--min-seq-id`, `-c`, `--cov`, `--cov-mode`, `--kmer-per-seq`, `--kmer-per-seq-scale`, `--cluster-mode`, `--cascaded`, `--no-cascaded`, `--sample-names`, `-t`, `--threads`

## Excluded options and limits

The MMseqs2 database format and its complete iterative search and alignment command suite.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | Real Polar MAG proteins (first 50,000 proteins from 70-MAG Polar atlas) |
| Size | 50,000 proteins (16.06M aa, 19.6 MB FASTA) |
| Reference | mmseqs easy-linclust (MMseqs2 18.8cc5c) |
| Agreement | Near-exact on the reported metric |
| Exact cluster partition fraction | 0.9983 |
| Rust wall time | 0.3312 s (median of 3 warm-cache interleaved replicates) |
| Reported threads | 4 |
| Upstream wall time | 1.3571 s (median of 3 warm-cache interleaved replicates) |
| Speedup | 4.1x |

Optimized zero-dependency linclust-rs (X-drop Kadane ungapped filter cutting Gotoh calls 59,977->5,993 and DP cells 1.64B->144M, adaptive Murphy-13 k-mers, fused parallel 256-way radix k-mer bucketing): 100% bit-identical clusters to baseline and across t=1/t=4. Warm-cache n=3 interleaved at 4 threads on 50,000 real Polar proteins (--min-seq-id 0.9 -c 0.8): median 0.3312s vs mmseqs easy-linclust 1.3571s (4.10x faster); 49,384/49,470 (99.83%) exact cluster partition match, ARI=0.9480.

[Benchmark record 38](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/latest/results/parity_all72_410a575.json#L988)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for linclust-rs](../docs/deps/linclust-rs.svg)

| Metric | Upstream (MMseqs2 18.8cc5c) | Rust (`linclust-rs`) |
| --- | --- | --- |
| Runtime ecosystem | C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 8 packages | 0 external crates.io dependencies |
| Transitive packages | 26 packages (max depth 3) | 0 runtime packages |
| Artifact / footprint | 325 MB installed closure | 0.84 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (8 packages)</summary>

`_openmp_mutex`, `aria2`, `bzip2`, `gawk`, `libgcc`, `libstdcxx`, `libzlib`, `zlib`

</details>

## Original software and methods

[Steinegger and Söding, Linclust (2018)](https://doi.org/10.1038/s41467-018-04964-5) · [Li and Godzik, CD-HIT (2006)](https://doi.org/10.1093/bioinformatics/btl158)
