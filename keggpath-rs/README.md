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
| Input | 50 real/derived Polar bacterial MAGs with KO calls across 452 KEGG pathways |
| Size | 50 MAGs, 14,841 KO calls (3,596 unique KOs), 452 KEGG pathways |
| Reference | MinPath.py (KEGG-mapping.txt + GLPK) |
| Agreement | Near-exact on the reported metric |
| Set cover cardinality match | 0.9600 |
| Rust wall time | 0.0466 s (median of 2 warm-cache interleaved replicates) |
| Reported threads | 1 |
| Upstream wall time | 186.5532 s (median of 2 warm-cache interleaved replicates) |
| Speedup | 4003.29x |

Interleaved n=2 benchmark (1 thread matched, page-cache warmed; n=2 because upstream >60s/run) of keggpath-rs minpath vs MinPath.py + GLPK across 50 real/derived Polar bacterial MAGs (14,841 KO calls, 3,596 unique KOs, 452 KEGG pathways). Exact naive pathway counts matched 50/50 (14,353/14,353); exact minimum set-cover cardinality matched 48/50 MAGs (96.0%; total 1,958 vs 1,960 parsimonious pathways, 1,766/1,960 shared tied-optimum IDs). On the 2 remaining MAGs (POLAR_09, POLAR_61), keggpath-rs branch-and-bound found a strictly smaller valid full cover (41 vs 42 pathways, covering 250/250 and 277/277 mapped KOs with 0 uncovered). Median wall time: 0.0466s vs 186.5532s (4003.29x faster).

[Benchmark record 36](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/latest/results/parity_all72_410a575.json#L932)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for keggpath-rs](../docs/deps/keggpath-rs.svg)

| Metric | Upstream (KEGG-Decoder + MinPath (GLPK) 1.3 + 5.0) | Rust (`keggpath-rs`) |
| --- | --- | --- |
| Runtime ecosystem | Python, Qt5 / X11, C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 9 packages | 0 external crates.io dependencies |
| Transitive packages | 146 packages (max depth 7) | 0 runtime packages |
| Artifact / footprint | 1.70 GB installed closure | 1.23 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (9 packages)</summary>

`biopython`, `gmp`, `libgcc-ng`, `matplotlib`, `numpy`, `pandas`, `plotly`, `scipy`, `seaborn`

</details>

## Original software and methods

[Ye and Doak, MinPath (2009)](https://doi.org/10.1371/journal.pcbi.1000465) · [Graham et al., KEGG-Decoder software](https://github.com/bjtully/BioData/tree/master/KEGGDecoder)
