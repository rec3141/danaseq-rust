# kofam-emapper-rs

Annotation & Function · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs) · [Database setup](../README.md#runtime-database-setup)

## Orthology and metabolic profiles

Applies adaptive KO thresholds to imported or native scores and transfers annotations from reference hits. The bundled decoder panel has different coverage from the upstream panel.

## Included options

**Commands**  `kofam`, `emapper`, `kegg-decoder`

| Command | Selected options |
| --- | --- |
| `kofam` | `--ko-list`, `--tblout`, `--domtblout`, `--faa`, `--profiles`, `--hmmscan-bin`, `-o`, `--output`, `-f`, `--format`, `--threshold-scale`, `-E` |
| `emapper` | `--hits`, `--faa`, `--db`, `--annot-tsv`, `-o`, `--output`, `--seed-orthologs`, `-E`, `--evalue`, `--min-pident`, `--min-qcov`, `--min-score` |
| `kegg-decoder` | `-i`, `--input`, `--kofam`, `--emapper`, `--community-annotations`, `--per-mag-dir`, `--bins`, `--gff`, `--bakta-tsv`, `-o`, `--output`, `--svg` |

<details>
<summary>Additional command-line options</summary>

**kofam**  `--evalue`, `--significant-only`, `--report-unannotated`, `--no-report-unannotated`, `--ko-filter`, `--max-profiles`, `--threads`, `--cpu`, `--max`, `--nobias`, `--json`

**emapper**  `--threads`, `--cpu`, `--json`

**kegg-decoder**  `--svg-only-active`, `--json`, `--write-decoder-input`, `--transpose`, `--include-community`, `--threads`, `--cpu`

</details>

For downloaded profiles, use `--profiles "$KOFAM_DB_DIR/profiles" --ko-list "$KOFAM_DB_DIR/ko_list"`. Only integration tests read the directory variable automatically. The emapper database input is a protein FASTA, with optional TSV annotations.

## Excluded options and limits

Opening eggNOG’s SQLite or DIAMOND databases directly as protein FASTA, the full upstream decoder panel and bundled KEGG module definitions.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | binette_001_005.faa (500 proteins) x 10 KOfam HMMs + 5-MAG KO table |
| Size | 500 proteins, 10 HMMs; 5 MAGs (770 KO calls) |
| Reference | KofamScan exec_annotation 1.3.0 |
| Agreement | Near-exact agreement |
| Significant KO F1 | 1.0000 |
| Rust wall time | 0.22 s |
| Reported threads | 2 |
| Comparator wall time | 0.65 s |
| Comparator time ÷ Rust time | 2.95× |

Seven significant KO assignments agreed. HMMER search alone took 0.21 s. The separate decoder comparison covered 101 Rust pathways and 178 upstream pathways.

[Benchmark record 37 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json#L665)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for kofam-emapper-rs](../docs/deps/kofam-emapper-rs.svg)

| Metric | Upstream (KofamScan 1.3.0) | Rust (`kofam-emapper-rs`) |
| --- | --- | --- |
| Runtime ecosystem | Ruby, Perl, C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 3 packages | 0 external crates.io dependencies |
| Transitive packages | 29 packages (max depth 4) | 0 runtime packages |
| Artifact / footprint | 292 MB installed closure | 1.31 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (3 packages)</summary>

`hmmer`, `parallel`, `ruby`

</details>

## Original software and methods

[Aramaki et al., KofamKOALA](https://doi.org/10.1093/bioinformatics/btz859) · [Cantalapiedra et al., eggNOG-mapper v2](https://doi.org/10.1093/molbev/msab293) · [KEGG-Decoder software](https://github.com/bjtully/BioData/tree/master/KEGGDecoder)
