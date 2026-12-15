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
| Input | 50 real Polar MAGs (125.6 MB) for skani triangle -E; ERR10878205 >=1 kb assembly (16,905 contigs) + 500,000 mapped reads sorted BAM for coverm contig |
| Size | 50 Polar MAGs (125.6 MB); 16,905 contigs (27.21 Mb) / 500,000 mapped reads (50 MB BAM) |
| Reference | skani 0.3.0; coverm 0.7.0 |
| Agreement | Near-exact on the reported metric |
| Coverm mean pearson r | 0.9981 |
| Rust wall time | 0.2851 s (median of 3 warm-cache interleaved replicates) |
| Reported threads | 4 |
| Upstream wall time | 0.4589 s (median of 3 warm-cache interleaved replicates) |
| Speedup | 1.61x |

Optimized zero-dependency skani-coverm-rs (single-open zero-copy FASTA scanning, LPT parallel scheduling, AVX2+BMI2 2-bit DNA decoder + 8-wide fmix32 hashing with bit-identical scalar fallback, 256-bucket marker pre-screen). Warm-cache n=3 interleaved at 4 threads: skani triangle -E on 50 Polar MAGs (125.6 MB) median 0.0899s vs skani 0.3.0 0.1574s (1.75x faster; ANI Pearson r=0.999977); coverm contig on 16,905 contigs / 500k BAM median 0.1952s vs coverm 0.7.0 0.2739s (1.40x faster; mean depth r=1.000000, MAE=0.000000). Combined median 0.2851s vs 0.4589s (1.61x faster).

[Benchmark record 66](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/latest/results/parity_all72_410a575.json#L1718)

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
