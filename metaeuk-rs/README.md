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
| Input | synthetic 5-gene 3-exon/2-intron eukaryotic contigs + ref5.faa |
| Size | 5 contigs (5,925 bp), 5 reference proteins (1,000 aa) |
| Reference | metaeuk 1f7d702 |
| Agreement | High agreement |
| Mean protein similarity versus upstream | 0.9572 |
| Rust wall time | 0.02 s |
| Reported threads | 2 |
| Comparator wall time | 1.67 s |
| Comparator time ÷ Rust time | 83.5× |

The test recovered five genes and 15 exons. Twelve exon boundaries agreed with the reference implementation.

[Benchmark record 47 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json#L845)

## Original software and methods

[Levy Karin et al., MetaEuk (2020)](https://doi.org/10.1186/s40168-020-00808-x)
