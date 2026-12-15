# taxkmer-rs

Taxonomy & Sketching · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs)

## Minimizer-based taxonomy

Builds an exact local minimizer index and resolves taxonomic assignments. Protein mode uses translated minimizers. The per-read comparison concerns the particular reference and reads tested.

## Included options

**Commands**  `build`, `classify`, `report-diff`, `inspect`

**Selected options**  `--db`, `--top`, `--out`, `--lineage-tsv`, `--nodes`, `--names`, `--ktaxonomy`, `--seqid2taxid`, `--genomes`, `--allow-unmatched`, `--protein`, `--translate-refs`, `--kmer`, `--minimizer`, `--spaces`, `--gcode`, `--max-load`, `--capacity`, `--threads`, `--output`

<details>
<summary>Additional command-line options</summary>

**Options**  `-o`, `-k`, `-l`, `-s`, `-t`, `-d`, `--report`, `-r`, `--contig-tsv`, `--confidence`, `--minimum-hit-groups`, `--paired`, `-1`, `-2`, `--use-names`, `--report-zero-counts`, `--query-protein`, `--max-reads`

</details>

## Excluded options and limits

Kraken 2 hash.k2d indexes, Bracken abundance re-estimation and Kaiju maximum exact match search.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | 5-genome custom DB (100 kb each from real Bacteria+Archaea polar MAGs) + 500 simulated 150-bp reads (1% error) |
| Size | 5 genomes (500 kb) + 500 reads (75 kb) |
| Reference | kraken2 (v2.1.3) |
| Agreement | Exact on the reported metric |
| Exact taxon ID agreement (%) | 100.00 |
| Rust wall time | 0.0274 s |
| Reported threads | 2 |
| Comparator wall time | 0.6976 s |
| Comparator time ÷ Rust time | 25.46× |

All 500 taxonomic IDs matched both the reference output and known labels in the test.

[Benchmark record 69 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json#L1241)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for taxkmer-rs](../docs/deps/taxkmer-rs.svg)

| Metric | Upstream (Kraken2 2.1.3) | Rust (`taxkmer-rs`) |
| --- | --- | --- |
| Runtime ecosystem | Python, Perl, C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 11 packages | 0 external crates.io dependencies |
| Transitive packages | 70 packages (max depth 5) | 0 runtime packages |
| Artifact / footprint | 895 MB installed closure | 0.98 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (11 packages)</summary>

`_openmp_mutex`, `blast`, `libgcc`, `libstdcxx`, `libzlib`, `perl`, `python`, `rsync`, `tar`, `wget`, `zlib`

</details>

## Original software and methods

[Wood et al., Kraken 2 (2019)](https://doi.org/10.1186/s13059-019-1891-0) · [Lu et al., Bracken (2017)](https://doi.org/10.7717/peerj-cs.104) · [Menzel et al., Kaiju (2016)](https://doi.org/10.1038/ncomms11257)
