# skani-coverm-rs

Comparative Genomics · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs)

## Genome similarity and coverage

Combines sketch-based nucleotide similarity and aligned-fraction estimation with separate alignment-based abundance summaries. The recorded headline metric measures coverage correlation.

## Included options

**Commands**  `ani-sketch`, `ani-dist`, `ani-triangle`, `ani-search`, `ani-cluster`, `coverm-genome`, `coverm-contig`

| Command | Selected options |
| --- | --- |
| `ani-sketch` | `-o` |
| `ani-dist` | `-r`, `-q` |
| `ani-triangle` | `-d`, `-l` |
| `ani-search` | `-d`, `-q` |
| `ani-cluster` | `-d`, `-l` |
| `coverm-genome` | `-b`, `-d`, `-f`, `--bins` |
| `coverm-contig` | `-b` |

## Excluded options and limits

Native skani sketch interchange, automatic mapping of raw reads and the complete set of CoverM aligner wrappers.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | 10 polar MAGs (polar41_bins/ binette_rs_0001..0005, err_binette_001..005) for skani; 10,000-read sorted BAM on 200 contigs for coverm |
| Size | 10 polar MAGs (7 aligned pairs); 200 contigs / 10,000 mapped reads |
| Reference | skani; coverm |
| Agreement | Near-exact agreement |
| Pearson correlation of mean coverage | 1.0000 |
| Rust wall time | 0.1313 s |
| Reported threads | 2 |
| Comparator wall time | 0.1074 s |
| Comparator time ÷ Rust time | 0.82× |

The two times combine ANI and coverage tests. The ANI step took 0.1099 s versus 0.0859 s and had an ANI correlation of 0.997193. Coverage took 0.0214 s versus 0.0215 s.

[Benchmark record 66 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json#L1187)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for skani-coverm-rs](../docs/deps/skani-coverm-rs.svg)

| Metric | Upstream (skani + CoverM 0.3.0 + 0.7.0) | Rust (`skani-coverm-rs`) |
| --- | --- | --- |
| Runtime ecosystem | Python, Perl, C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 12 packages | 0 external crates.io dependencies |
| Transitive packages | 60 packages (max depth 5) | 0 runtime packages |
| Artifact / footprint | 941 MB installed closure | 1.17 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (12 packages)</summary>

`bwa`, `fastani`, `gsl`, `libgcc`, `libstdcxx`, `libzlib`, `minimap2`, `openblas`, `python-dashing`, `samtools`, `starcode`, `strobealign`

</details>

## Original software and methods

[Shaw and Yu, skani (2023)](https://doi.org/10.1038/s41592-023-02018-3) · [CoverM, Bioinformatics (2025)](https://doi.org/10.1093/bioinformatics/btaf147)
