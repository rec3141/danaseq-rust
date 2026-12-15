# vizprep-rs

Visualization & Embedding · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs)

## Visualization data preparation

Prepares MAG and RNA viewer data and projects canonical k-mer features via centered log ratios, PCA and t-SNE. The test checks derived metrics and repeatability against a separate calculation.

## Included options

**Commands**  `mag-viz`, `tetramer`, `rna-viz`

| Command | Selected options |
| --- | --- |
| `mag-viz` | `--results`, `--output`, `-r`, `-o`, `-s`, `--store-dir`, `--fasta`, `--depths`, `--checkm2`, `--bins`, `--primary-binner`, `--min-star-len` |
| `tetramer` | `-f`, `--fasta`, `-k`, `--kmer`, `--min-len`, `--max-len`, `--mask-ambig`, `-o`, `--output`, `--header`, `--lengths`, `--project` |
| `rna-viz` | `--counts`, `--output`, `-c`, `--tpm`, `-o`, `--ref`, `--title`, `--mag-url`, `--metadata`, `--annotation`, `--kegg`, `--ko-names` |

<details>
<summary>Additional command-line options</summary>

**mag-viz**  `--min-contig-len`, `--gzip`, `-t`, `--threads`

**tetramer**  `--coords-`, `--coords-tsv`, `--coords-json`, `--gzip`, `--seed`, `--perplexity`, `--tsne-iters`, `--theta`, `-t`, `--threads`

**rna-viz**  `--bins`, `--checkm2`, `--gtdbtk`, `--rrna-tax-dir`, `--top-genes`, `--top-functions`, `--top-taxa`, `--gzip`, `-t`, `--threads`

</details>

## Excluded options and limits

Serving the dashboard, browser-side rendering, raw read quantification and an independent upstream executable.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | ERR10878205_paired/mag (97,689 contigs, 80.71 Mb, 14 bins across 4 binners, 82,591 Bakta CDS) |
| Size | 97,689 contigs (80.71 Mb), 16,905 contigs >= 1 kb |
| Reference | custom danaSeq viz preprocessor (no upstream binary) |
| Agreement | Custom tool / no standalone upstream binary |
| Star metric and determinism match pct | 100.00 |
| Rust wall time | 0.2400 s |
| Reported threads | 2 |
| Upstream wall time | No paired timing |
| Speedup | N/A |

Verified exact star-metric calculation on ERR10878205_paired/mag against independent Python recomputation: eligible >=1 kb totals match exactly (16,905 contigs, 27,209,580 bp, 106,514,035.93 depth_proxy), binette binned_any matches exactly (828 contigs, 3,243,421 bp, 11.9201%). Output JSONs (star_metrics.json, bins.json, contigs.json) are byte-identical between --threads 1 (0.17s) and --threads 2 (0.24s).

[Benchmark record 72](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/latest/results/parity_all72_410a575.json#L1879)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for vizprep-rs](../docs/deps/vizprep-rs.svg)

| Metric | Upstream | Rust (`vizprep-rs`) |
| --- | --- | --- |
| Runtime ecosystem | Custom danaSeq tool (no standalone upstream binary) | Pure Rust 2021 (`std` only) |
| Direct dependencies | — | 0 external crates.io dependencies |
| Transitive packages | — | 0 runtime packages |
| Artifact / footprint | — | 1.32 MB ELF binary (`libz.so.1`) |

## Original software and methods

[Cryomics Lab, danaSeq workflow and source](https://github.com/rec3141/danaSeq)
