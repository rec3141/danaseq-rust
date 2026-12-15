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
| Input | 5,000 real Polar MAG proteins (9-MAG set) x 50 KOfam profile HMMs |
| Size | 5,000 proteins (1,562,907 aa) x 50 KOfam HMMs |
| Reference | exec_annotation 1.3.0 / hmmsearch 3.4 |
| Agreement | Exact on the reported metric |
| Significant ko f1 | 1.0000 |
| Rust wall time | 0.4714 s (median of 3 warm-cache interleaved replicates) |
| Reported threads | 4 |
| Upstream wall time | 1.2371 s (median of 3 warm-cache interleaved replicates) |
| Speedup | 2.62x |

Optimized zero-dependency kofam-emapper-rs (HMMER3 background insert emissions, 2-state bias filter, Stage 3a f3, AVX2+FMA probability-space Forward + fused Backward/Posterior with FtzDazGuard, O(L*q8+20*M) Null2): byte-identical across t=1/t=4. Warm-cache n=3 interleaved at 4 threads on 5,000 real Polar proteins x 50 KOfam HMMs: exact 38/38 significant KO calls (F1=1.0000, 0 FP, 0 FN, median bitscore |diff|=0.10 bits); median 0.4714s vs exec_annotation 1.3.0 1.2371s (2.62x faster) and standalone hmmsearch 3.4 1.5301s (3.25x faster).

[Benchmark record 37](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/latest/results/parity_all72_410a575.json#L959)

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
