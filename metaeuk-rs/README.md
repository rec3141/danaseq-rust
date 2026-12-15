# metaeuk-rs

Eukaryotic Annotation · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs) · [Database setup](../README.md#runtime-database-setup)

## Eukaryotic gene annotation

Combines evidence across candidate exons and introns to write coding sequences and protein predictions. Reference-guided and ab initio results have different evidence requirements.

## Included options

Prediction from assemblies, reference protein input, contig selection, length limits and GFF output.

**Commands**  `predict`

**Selected options**  `--input`, `--out`, `--outdir`, `--db`, `--mode`, `--eukscreen`, `--tiara`, `--whokaryote`, `--min-contig-len`, `--min-length`, `--min-intron`, `--max-intron`, `--metaeuk-tcov`, `--metaeuk-eval`, `--no-gc-ag`, `--threads`

<details>
<summary>Additional command-line options</summary>

**Options**  `-o`, `-i`, `-t`

</details>

Use `--db "$METAEUK_DB_DIR/Eukaryota.fa"` with the downloader exports. The input is a protein FASTA.

## Excluded options and limits

The MMseqs2 database and command suite and identical MetaEuk exon boundary selection.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | 500 real eukaryotic contigs (tessera-synth euk1) vs 5,000 eukaryotic reference proteins |
| Size | 500 eukaryotic contigs (4.90 Mb) vs 5,000 reference proteins (2.42M aa) |
| Reference | metaeuk 7.bba0d80 |
| Agreement | High agreement on the reported metric |
| Mean protein sim case insensitive | 0.9509 |
| Rust wall time | 0.5793 s (median of 3 warm-cache interleaved replicates) |
| Reported threads | 4 |
| Upstream wall time | 5.0030 s (median of 3 warm-cache interleaved replicates) |
| Speedup | 8.64x |

Fixed fake phase-0 intron splitting in unbroken same-frame exons, tightened terminal overshoot to +6 codons, and aligned default --metaeuk-tcov to 0.5. Warm-cache n=3 interleaved at 4 threads on 500 real eukaryotic contigs (4.90 Mb) vs 5,000 eukaryotic ref proteins: locus F1 rose 0.7069->0.7833 (423/585 matched, +83 real genes), exact exon count match 85.6%->91.3% (386/423), case-insensitive protein similarity 0.9683 on original 340 loci (0.9509 across all 423, median 1.0000); median 0.579s vs metaeuk 5.003s (8.64x faster).

[Benchmark record 47](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/latest/results/parity_all72_410a575.json#L1224)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for metaeuk-rs](../docs/deps/metaeuk-rs.svg)

| Metric | Upstream (MetaEuk 7.bba0d80) | Rust (`metaeuk-rs`) |
| --- | --- | --- |
| Runtime ecosystem | Perl, C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 9 packages | 0 external crates.io dependencies |
| Transitive packages | 25 packages (max depth 3) | 0 runtime packages |
| Artifact / footprint | 164 MB installed closure | 0.75 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (9 packages)</summary>

`_openmp_mutex`, `bzip2`, `gawk`, `libgcc`, `libstdcxx`, `libzlib`, `perl`, `wget`, `zlib`

</details>

## Original software and methods

[Levy Karin et al., MetaEuk (2020)](https://doi.org/10.1186/s40168-020-00808-x)
