# pangenome-rs

Comparative Genomics · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs)

## Gene family presence and absence

Clusters proteins across samples, separates candidate paralogs and summarizes core and accessory families. Known synthetic families supply the ground truth.

## Included options

Gene family construction, identity and coverage cutoffs, core threshold, paralog handling and permutations.

**Commands**  `build`

**Selected options**  `--input`, `--out`, `--ident`, `--cov`, `--core-thresh`, `--split-paralogs`, `--no-split-paralogs`, `--orfcaller`, `--perms`, `--seed`, `--max-core-genes`, `--min-aa`, `--svg`, `--title`, `--threads`, `--quiet`

<details>
<summary>Additional command-line options</summary>

**Options**  `-i`, `-o`, `-t`, `-q`

</details>

## Excluded options and limits

Panaroo’s full graph-cleaning pipeline, all Roary external alignment backends and byte-identical upstream family labels.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | 20 E. coli K-12 MG1655 (GCF_000005845.2)-derived bacterial strains (GFF3+FASTA, 0.4-0.9% nt divergence, 2,200 non-redundant real CDS families: 1,200 core, 120 soft-core, 580 shell, 300 cloud) |
| Size | 20 genomes, 36.11 Mb total (~1.81 Mb/genome), 32,856 CDS |
| Reference | Panaroo 1.8.1 (--clean-mode strict) |
| Agreement | Exact on the reported metric |
| Cluster exact match rate | 1.0000 |
| Rust wall time | 4.6440 s (median of 3 warm-cache interleaved replicates) |
| Reported threads | 4 |
| Upstream wall time | 45.5300 s (median of 3 warm-cache interleaved replicates) |
| Speedup | 9.8x |

Head-to-head interleaved n=3 benchmark (4 threads, page-cache warmed) comparing pangenome-rs build --split-paralogs vs Panaroo 1.8.1 --clean-mode strict on the exact same 20 GFF3+FASTA genomes (32,856 CDS across 2,200 ground-truth families). Exact gene-level partition agreement across all 32,856 CDS: 2,200/2,200 exact clusters matched (100.00%, Adjusted Rand Index = 1.0000) between pangenome-rs and Panaroo, and 2,200/2,200 (100.00%, ARI = 1.0000) against ground truth for both tools. Tier counts matched identically: Core=1,200 (99-100%), Soft-core=120 (95-99%), Shell=580 (15-95%), Cloud=300 (<15%), Total=2,200. Median wall time: 4.644s (including 1,320-gene 425,472-aa core MSA, Heaps' law openness, and SVG report) vs 45.530s for Panaroo without core MSA (9.80x speedup).

[Benchmark record 55 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/fe1cf3a547d1bc44e6c3aa95888fe42af0cce364/results/parity_all72_410a575.json#L1092)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for pangenome-rs](../docs/deps/pangenome-rs.svg)

| Metric | Upstream (Panaroo 1.8.1) | Rust (`pangenome-rs`) |
| --- | --- | --- |
| Runtime ecosystem | Python, scikit-learn, C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 20 packages | 0 external crates.io dependencies |
| Transitive packages | 124 packages (max depth 6) | 0 runtime packages |
| Artifact / footprint | 883 MB installed closure | 1.11 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (20 packages)</summary>

`biocode`, `biopython`, `cd-hit`, `dendropy`, `gffutils`, `intbitset`, `joblib`, `mafft`, `mash`, `matplotlib-base`, `networkx`, `numba`, `numpy`, `plotly`, `prank`, `python`, `python-edlib`, `scikit-learn`, `scipy`, `tqdm`

</details>

## Original software and methods

[Page et al., Roary (2015)](https://doi.org/10.1093/bioinformatics/btv421) · [Tonkin-Hill et al., Panaroo (2020)](https://doi.org/10.1186/s13059-020-02090-4)
