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
| Input | err15799235_orfcall_v02.faa (first 1,000 proteins) |
| Size | 1,000 proteins (465,865 bytes) |
| Reference | mmseqs easy-linclust |
| Agreement | Exact on the reported metric |
| Exact cluster partition fraction | 1.0000 |
| Rust wall time | 0.01 s |
| Reported threads | 2 |
| Comparator wall time | 0.15 s |
| Comparator time ÷ Rust time | 15× |

All 999 clusters matched for the tested 90% identity and 80% coverage settings.

[Benchmark record 38 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json#L683)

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
