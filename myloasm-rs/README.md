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
| Agreement | High agreement on the reported metric |
| Head to head weighted identity pct | 99.92 |
| Rust wall time | 13.0980 s (median of 3 warm-cache interleaved replicates) |
| Reported threads | 4 |
| Upstream wall time | 51.0450 s (median of 3 warm-cache interleaved replicates) |
| Speedup | 3.9x |

Interleaved n=3 replicates after warm-up pass and OS page-cache warming at 4 threads; myloasm-rs 12.89-14.32s (median 13.10s, 3.9x faster) vs myloasm 0.5.0 (--hifi --clean-dir) 47.77-54.56s (median 51.05s). Both circularized both replicons to exact ground-truth lengths (1,000,000 bp and 500,000 bp) with 100.00% truth coverage: myloasm-rs achieved 1/2 exact circular rotation (100.000% on 1 Mb, 99.9984% on 500 kb; 99.9995% H2H identity across the 2 circular replicons) vs myloasm 0.5.0 2/2 exact circular rotations (100.000% identity, 2 contigs, 1,500,000 bp, N50 1,000,000 bp). Because myloasm-rs omits upstream's post-assembly skani dereplication and coverage filtering, it also emitted 57 small low-depth linear fragments (6-14 kb, +659 kb), giving 59 total contigs (2,159,434 bp, N50 500,000 bp, 99.920% weighted H2H identity across all contigs; byte-identical across replicates).

[Benchmark record 51 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/fe1cf3a547d1bc44e6c3aa95888fe42af0cce364/results/parity_all72_410a575.json#L1009)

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
