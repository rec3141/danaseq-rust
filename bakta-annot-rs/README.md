# bakta-annot-rs

Annotation & Function · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs)

## Prokaryotic genome annotation

Combines coding-sequence calls, motif-based RNA detection and repeat annotation into one feature set. The comparison tests individual feature callers, so a matching stop coordinate says little about the start or assigned function.

## Included options

FASTA input, locus tags, existing proteins or HMM results, GFF3 and protein outputs.

**Selected options**  `--outdir`, `--input`, `--prefix`, `--locus-tag`, `--proteins`, `--hmm-tblout`, `--tblout`, `--code`, `--auto-code`, `--threads`, `--min-gene-bp`, `--min-ident`, `--min-cov`, `--evalue`, `--closed-ends`, `--no-em`, `--include-fasta`, `--skip-rrna`, `--skip-trna`, `--skip-tmrna`

<details>
<summary>Additional command-line options</summary>

**Options**  `-i`, `-o`, `-g`, `-t`, `-c`, `--skip-crispr`, `--skip-gbff`, `--skip-fna`, `--meta`, `--force`, `-q`, `--quiet`

</details>

## Excluded options and limits

Bakta’s complete curated database and web service, identical feature identifiers and all upstream product descriptions.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | polar41_bins/binette_rs_0001.fa |
| Size | 36 contigs, 1,303,308 bp |
| Reference | Prodigal, ARAGORN, Barrnap and MinCED combined |
| Agreement | High agreement |
| Feature F1 | 0.9909 |
| Rust wall time | 0.16 s |
| Reported threads | 2 |
| Comparator wall time | 4.11 s |
| Comparator time ÷ Rust time | 25.69× |

The comparator time adds four separate callers. Of 1,337 reference coding sequences, 1,320 shared a stop and 1,224 shared both ends. This was a component comparison.

[Benchmark record 2 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json#L35)

## Original software and methods

[Schwengers et al., Bakta (2021)](https://doi.org/10.1099/mgen.0.000685)
