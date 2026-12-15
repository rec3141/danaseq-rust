# bbkmer-rs

K-mer & Simulation · **Production** · [All tools](../../CRATES.md) · [Build instructions](../../README.md#building-from-source) · [CLI source](src/main.rs)

## K-mer counts and library summaries

Separates an exact canonical counter from a streaming cardinality estimator. A matching exact histogram does not establish the error of the approximate estimator.

## Included options

**Commands**  `kmercountexact`, `bbcountunique`, `loglog`, `randomreads`, `mutate`, `shred`

| Command | Selected options |
| --- | --- |
| `kmercountexact` | `in=`, `in2=`, `k=`, `khist=`, `peaks=`, `out=`, `mincount=`, `maxcount=`, `threads=` |
| `bbcountunique` | `in=`, `in2=`, `out=`, `k=`, `interval=`, `percent=`, `maxreads=` |
| `loglog` | `in=`, `in2=`, `k=`, `buckets=`, `seed=`, `minprob=`, `out=`, `threads=` |
| `randomreads` | `ref=`, `out=`, `out2=`, `reads=`, `coverage=`, `paired=`, `length=`, `mininsert=`, `maxinsert=`, `snprate=`, `insrate=`, `delrate=` |
| `mutate` | `in=`, `out=`, `vcf=`, `id=`, `subrate=`, `indelrate=`, `maxindel=`, `seed=` |
| `shred` | `in=`, `out=`, `length=`, `minlength=`, `overlap=`, `variance=`, `median=` |

<details>
<summary>Additional command-line options</summary>

**randomreads**  `adderrors=`, `pacbio=`, `ont=`, `metagenome=`, `seed=`

</details>

## Excluded options and limits

The Java object formats, JVM tuning and the remaining BBTools programs outside these six commands.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | polar_ERR15799235 contigs_1kb.fasta (first 200 contigs, k=31) |
| Size | 200 contigs (5.65 Mb) |
| Reference | kmercountexact.sh |
| Agreement | Exact on the reported metric |
| Exact kmer count match pct | 100.00 |
| Rust wall time | 0.6720 s |
| Reported threads | 2 |
| Upstream wall time | 2.9630 s |
| Speedup | 4.41x |

BBTools 39.91. Exact dictionary equality across all 5,093,302 canonical 31-mers and their counts, plus 18/18 khist bins exact. Also tested loglog (4,910,422 vs 4,793,685 cardinality, +2.44%, 0.023s vs 0.455s) and bbcountunique on 10k R1 reads (exact match on all 5 'first' curve points: 98.700..97.300%, 0.007s vs 0.372s).

[Benchmark record 5](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/latest/results/parity_all72_410a575.json#L123)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for bbkmer-rs](../../docs/deps/bbkmer-rs.svg)

| Metric | Upstream (BBTools kmercountexact.sh 39.80) | Rust (`bbkmer-rs`) |
| --- | --- | --- |
| Runtime ecosystem | Java (JVM), C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 4 packages | 0 external crates.io dependencies |
| Transitive packages | 69 packages (max depth 5) | 0 runtime packages |
| Artifact / footprint | 695 MB installed closure | 0.86 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (4 packages)</summary>

`bzip2`, `libgcc`, `openjdk`, `samtools`

</details>

## Original software and methods

[Brian Bushnell, BBMap and the BBTools suite](https://bbmap.org/)
