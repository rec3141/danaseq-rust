# rrna-sort-rs

Read QC & Annotation · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs) · [Database setup](../README.md#runtime-database-setup)

## Ribosomal read filtering and quality checks

Indexes reference sequences locally for filtering and taxonomic summaries. A separate motif scan checks ribosomal genes. The benchmark evaluates the scan against Barrnap.

## Included options

**Commands**  `index`, `filter`, `scan`, `info`

**Selected options**  `--ref`, `--out`, `--index`, `--interleaved`, `--kmer`, `--window`, `--spaced`, `--no-spaced`, `--max-occ`, `--store-seqs`, `--max-seqs`, `--in`, `--out-rrna`, `--out-rrna-1`, `--out-rrna-2`, `--out-other`, `--out-other-1`, `--out-other-2`, `--paired-in`, `--paired-out`

<details>
<summary>Additional command-line options</summary>

**Options**  `-1`, `-2`, `-i`, `-o`, `-k`, `-w`, `--min-hits`, `--min-id`, `--stats`, `--counts-tsv`, `--tax-out`, `--hits-out`, `--sample`, `--max-reads`, `--gzip-level`, `-t`, `--threads`, `--kingdom`, `--no-builtin-5s`, `--min-completeness`, `--evalue`, `--gff`, `--summary`, `--summary-json`, `--outseq`, `--genes-tsv`, `--contigs-tsv`

</details>

To index the downloaded SILVA FASTAs, use `rrna-sort-rs index --ref "$SILVA_DB_DIR" --out silva.rrnaidx`.

## Excluded options and limits

Interchangeable SortMeRNA indexes and the entire Barrnap HMM pipeline. Agreement on completeness does not imply identical feature boundaries.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | 20 real Polar MAGs (48.8 Mbp; also 10-MAG subset) |
| Size | 20 Polar MAGs (48.8 Mbp) |
| Reference | barrnap (barrnap 0.9) |
| Agreement | Exact on the reported metric |
| Call level f1 vs barrnap | 1.0000 |
| Rust wall time | 0.5391 s (median of 3 warm-cache interleaved replicates) |
| Reported threads | 4 |
| Upstream wall time | 7.6137 s (median of 3 warm-cache interleaved replicates) |
| Speedup | 14.12x |

Added bacterial 119-col BAC_5S_PWM + local affine-gap SW DP + barrnap Viterbi E-value calibration. Warm-cache n=3 interleaved at 4 threads on 20 real Polar MAGs (48.8 Mbp): exact 25/25 call-level F1=1.0000 (0 FP, 0 FN; also 10/10 on 10-MAG subset) vs barrnap 0.9; median 0.5391s vs 7.6137s (14.12x faster; 12.37x on 10 MAGs).

[Benchmark record 61](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/latest/results/parity_all72_410a575.json#L1584)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for rrna-sort-rs](../docs/deps/rrna-sort-rs.svg)

| Metric | Upstream (Barrnap 0.9) | Rust (`rrna-sort-rs`) |
| --- | --- | --- |
| Runtime ecosystem | Perl, C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 3 packages | 0 external crates.io dependencies |
| Transitive packages | 23 packages (max depth 4) | 0 runtime packages |
| Artifact / footprint | 228 MB installed closure | 2.94 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (3 packages)</summary>

`bedtools`, `hmmer`, `perl`

</details>

## Original software and methods

[Kopylova et al., SortMeRNA (2012)](https://doi.org/10.1093/bioinformatics/bts611) · [Seemann, Barrnap software](https://github.com/tseemann/barrnap)
