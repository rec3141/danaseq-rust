# vamb-rs

Metagenomic Binning · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs)

## Variational contig binning

Learns a latent space from sequence features and abundance, then applies iterative medoid density clustering. Two partitions may contain the same number of bins but assign individual contigs differently.

## Included options

FASTA with abundance or precomputed features, optional markers, length filters, seed and output controls.

**Selected options**  `--fasta`, `--depths`, `--abundance`, `--features`, `--markers`, `--min-len`, `--minfasta`, `--min-bin-bp`, `--threads`, `--seed`, `--out`, `--bins-dir`, `--bin-prefix`, `--encoder`, `--hidden-dim`, `--hidden-layers`, `--latent-dim`, `--epochs`, `--batch-size`, `--lr`

<details>
<summary>Additional command-line options</summary>

**Options**  `-o`, `-m`, `--alpha`, `--medoid-radius`, `--max-radius`

</details>

## Excluded options and limits

PyTorch checkpoint interchange, GPU dispatch and taxonomy-guided training within this executable.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | zymo5_syn (5 Zymo bacterial chromosomes, 4 simulated samples) |
| Size | 7.50 Mb (542 contigs >= 4 kb) |
| Reference | vamb 5.0.4 (bin default) |
| Agreement | High agreement on the reported metric |
| Ari vs upstream | 0.8287 |
| Rust wall time | 0.2950 s |
| Reported threads | 2 |
| Upstream wall time | 24.0730 s |
| Speedup | 81.6x |

Both run with -m 2000 --minfasta 200000 and 2 threads; both produced 5 bins. vamb binned 485/542 contigs (6.77 Mb, purity=0.9876, ARI_vs_truth=0.8330) in 24.073s vs vamb-rs 507/542 contigs (7.07 Mb, purity=0.9980, ARI_vs_truth=0.9074) in 0.295s (81.6x faster). 469 shared contigs (6.56 Mb, 96.8% of upstream bp), ARI(shared)=0.9738, ARI(all)=0.8287.

[Benchmark record 70](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/latest/results/parity_all72_410a575.json#L1834)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for vamb-rs](../docs/deps/vamb-rs.svg)

| Metric | Upstream (VAMB 5.0.4) | Rust (`vamb-rs`) |
| --- | --- | --- |
| Runtime ecosystem | Python, PyTorch, CUDA, C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 11 packages | 0 external crates.io dependencies |
| Transitive packages | 110 packages (max depth 6) | 0 runtime packages |
| Artifact / footprint | 9.10 GB installed closure | 0.83 MB ELF binary (OS `libc`/`libm`/`libgcc_s` only) |

<details>
<summary>Upstream direct dependencies (11 packages)</summary>

`dadaptation`, `loguru`, `networkx`, `numpy`, `pycoverm`, `pyhmmer`, `pyrodigal`, `python`, `pytorch`, `scikit-learn`, `vambcore`

</details>

## Original software and methods

[Nissen et al., VAMB](https://doi.org/10.1038/s41587-020-00777-4)
