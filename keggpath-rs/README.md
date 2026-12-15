# keggpath-rs

Annotation & Function · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs) · [Database setup](../README.md#runtime-database-setup)

## Pathway reconstruction

Combines annotation tables, evaluates Boolean module definitions and solves a minimum set-cover problem. Multiple equally small pathway sets can satisfy the same evidence.

## Included options

**Commands**  `merge`, `map-bins`, `modules`, `minpath`, `ecossdb`

| Command | Selected options |
| --- | --- |
| `merge` | `--kofamscan`, `--emapper`, `--dbcan`, `--bakta`, `--gff`, `-o`, `--output`, `--schema`, `--dbcan-min-tools`, `--kofam-all` |
| `map-bins` | `--annotations`, `--contig2bin`, `--gff`, `--depths`, `--outdir`, `--community`, `--summary`, `--cazy-matrix`, `--ko-table`, `--threads` |
| `modules` | `--input`, `--input-format`, `--decoder-input`, `--output`, `--long-out`, `--decoder-out`, `--modules`, `--definitions`, `--complex-mode`, `--compat-danaseq`, `--threads` |
| `minpath` | `--input`, `--input-format`, `--decoder-input`, `--output`, `--details`, `--pathway-map`, `--threads`, `--max-nodes` |
| `ecossdb` | `--annotations`, `--traits`, `--contig2bin`, `--ontology`, `--role-weights`, `--level`, `--outdir`, `--scores-out`, `--community-out` |

Use `--modules` or `KEGG_MODULES_PATH` for module definitions and `--pathway-map` or `KEGG_PATHWAYS_PATH` for the pathway-to-KO table. The downloader excludes these files. See [KEGG terms](https://www.kegg.jp/kegg/legal.html).

## Excluded options and limits

Redistribution of KEGG module definitions or pathway maps and the complete DRAM and METABOLIC annotation workflows.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | polar_9mags_keggdecoder_input.tsv (5-MAG subset) |
| Size | 5 MAGs, 770 KO calls, 452 KEGG pathways |
| Reference | MinPath.py with GLPK |
| Agreement | Exact on the reported metric |
| Set cover cardinality match | 1.0000 |
| Rust wall time | 0.02 s |
| Reported threads | 2 |
| Comparator wall time | 24.71 s |
| Comparator time ÷ Rust time | 1235.5× |

The minimum set sizes matched across all five bins. Tied optima shared 112 of 127 selected pathway IDs.

[Benchmark record 36 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json#L647)

## Original software and methods

[Ye and Doak, MinPath (2009)](https://doi.org/10.1371/journal.pcbi.1000465) · [Graham et al., KEGG-Decoder software](https://github.com/bjtully/BioData/tree/master/KEGGDecoder)
