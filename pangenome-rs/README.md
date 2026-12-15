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
| Input | 6 synthetic mutated bacterial genomes (GFF3+FASTA, 0.8% AA divergence) with 50 core + 20 shell + 15 cloud gene families |
| Size | 6 genomes, 375 genes (85 ground-truth families) |
| Reference | Synthetic family membership |
| Agreement | Custom task or no direct upstream run |
| Family recovery accuracy (%) | 100.00 |
| Rust wall time | 0.016 s |
| Reported threads | 2 |
| Upstream wall time | No paired timing |

The test used known family assignments in six simulated genomes. Neither upstream program was installed.

[Benchmark record 55 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json#L989)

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
