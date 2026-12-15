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
| Input | 10-MAG custom Polar DB (25 Mb real Polar MAGs) + 100,000 real Polar Illumina reads (ERR15799235) |
| Size | 10 Polar MAGs (24.45 Mb, 1896 contigs) + 100,000 reads (17.00 Mb) |
| Reference | kraken2 (v2.1.3) |
| Agreement | Near-exact on the reported metric |
| Exact taxid agreement pct | 99.79 |
| Rust wall time | 0.5694 s (median of 3 warm-cache interleaved replicates) |
| Reported threads | 4 |
| Upstream wall time | 3.8883 s (median of 3 warm-cache interleaved replicates) |
| Speedup | 6.83x |

Interleaved n=3 benchmark (4 threads, page-cache warmed) on a 10-MAG real Polar DB (24.45 Mb) and 100,000 real Polar reads (ERR15799235). Exact per-read taxid agreement: 99,786/100,000 (99.79%); classified reads Rust=4,406 vs kraken2=4,380, with 4,274/4,298 (99.44%) exact taxid agreement on jointly classified reads. Build median: taxkmer-rs 0.3622s vs kraken2-build (--no-masking) 3.6444s (10.06x); Classify median: taxkmer-rs 0.2072s vs kraken2 0.2453s (1.18x); Combined build+classify median: 0.5694s vs 3.8883s (6.83x).

[Benchmark record 69](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/latest/results/parity_all72_410a575.json#L1805)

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
