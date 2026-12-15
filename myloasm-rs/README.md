# myloasm-rs

Assembly & Graphs · **Experimental** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs)

**Experimental prototype.** Use an established upstream assembler for production work.

## Long-read overlap assembly prototype

Builds an overlap and string graph from long reads and uses sequence differences when filtering overlaps. The reported recovery test uses a small known template.

## Included options

Overlap length and identity controls, containment and SNP filters, threading and contig thresholds.

**Selected options**  `--in`, `-o`, `-i`, `--out`, `--min-overlap`, `--min-id`, `--contain-id`, `--snp-filter`, `--no-snp-filter`, `--min-contig`, `-t`, `--threads`, `-k`, `-w`, `--stats`

## Excluded options and limits

The complete upstream polishing workflow and production-scale strain resolution guarantees.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | Synthetic 2-replicon circular bacterial metagenome (1.0 Mb + 0.5 Mb; 35x simulated HiFi reads, 9-12 kb, 0.3% error) |
| Size | 1.50 Mb genome (2 circular replicons); 5,006 reads (52.52 Mb, 17 MB FASTQ.gz) |
| Reference | myloasm 0.5.0 |
| Agreement | Near-exact on the reported metric |
| H2h weighted identity pct | 99.99987 |
| Rust wall time | 7.0508 s (median of 3 warm-cache interleaved replicates) |
| Reported threads | 4 |
| Upstream wall time | 23.3638 s (median of 3 warm-cache interleaved replicates) |
| Speedup | 3.31x |

Added strain-aware post-assembly FracMinHash canonical 21-mer containment filter for unlinked low-depth linear fragments. Warm-cache n=3 interleaved at 4 threads on 1.50 Mb 2-replicon circular metagenome (35x HiFi): exact 2/2 circular replicons (1,500,000 bp, N50=1,000,000, 100.0% ref cov, 99.99987% H2H identity vs myloasm 0.5.0; down from 59 contigs); median 7.0508s vs 23.3638s (3.31x faster).

[Benchmark record 51](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/latest/results/parity_all72_410a575.json#L1338)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for myloasm-rs](../docs/deps/myloasm-rs.svg)

| Metric | Upstream (myloasm 0.5.0) | Rust (`myloasm-rs`) |
| --- | --- | --- |
| Runtime ecosystem | C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 2 packages | 0 external crates.io dependencies |
| Transitive packages | 4 packages (max depth 3) | 0 runtime packages |
| Artifact / footprint | 36 MB installed closure | 0.80 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (2 packages)</summary>

`libgcc`, `libstdcxx`

</details>

## Original software and methods

[myloasm authors, original software](https://github.com/bluenote-1577/myloasm)
