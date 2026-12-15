# bbduk-rs

Read QC & Preprocessing · **Production** · [All tools](../../CRATES.md) · [Build instructions](../../README.md#building-from-source) · [CLI source](src/main.rs)

## Read filtering and overlap merging

Runs k-mer matching, end trimming and quality filters in a native read stream. The merger uses read overlap. Agreement on retained IDs can coexist with differences at trimmed ends.

## Included options

**Commands**  `bbduk`, `clumpify`, `filterbytile`, `bbmerge`

| Command | Selected options |
| --- | --- |
| `bbduk` | `in=`, `in2=`, `out=`, `out2=`, `outm=`, `outu=`, `ref=`, `literal=`, `k=`, `mink=`, `hdist=`, `ktrim=` |
| `clumpify` | `in=`, `in2=`, `out=`, `out2=`, `dupedist=`, `dupesubs=`, `passes=`, `qin=`, `interleaved=`, `t=` |
| `filterbytile` | `in=`, `in2=`, `out=`, `out2=`, `xsize=`, `ysize=`, `qd=`, `minreads=`, `interleaved=`, `t=` |
| `bbmerge` | `in=`, `in2=`, `out=`, `outu=`, `ecco=`, `mix=`, `minoverlap=`, `mininsert=`, `maxratio=`, `mismatches=`, `minentropy=`, `qin=` |

<details>
<summary>Additional command-line options</summary>

**bbduk**  `kmask=`, `rcomp=`, `ftm=`, `qtrim=`, `trimq=`, `maq=`, `minlen=`, `maxlen=`, `maxns=`, `entropy=`, `entropywindow=`, `entropyk=`, `qin=`, `stats=`, `interleaved=`, `t=`

**bbmerge**  `ihist=`, `t=`

</details>

The filter also accepts the overlap flags `tbo` and `tpe`.

## Excluded options and limits

The overlap merger warns on BBMerge graph extension options (`extend2=`, `rem`, `k=`, `prefilter=`). It does not extend reads through a graph. JVM tuning options do not apply.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | ERR10878205 paired-end 250,000 read pairs (adapters ktrim=r k=23 mink=11 hdist=1 qtrim=r trimq=10 minlen=50) |
| Size | 500,000 reads (250,000 uniform 151 bp pairs, 75.50 Mb) |
| Reference | bbduk.sh (BBTools 40.07) |
| Agreement | Near-exact on the reported metric |
| Exact sequence match pct | 99.89 |
| Rust wall time | 0.6237 s (median of 3 warm-cache interleaved replicates) |
| Reported threads | 4 |
| Upstream wall time | 1.0956 s (median of 3 warm-cache interleaved replicates) |
| Speedup | 1.76x |

BBTools 40.07 on uniform 151 bp PE uncompressed FASTQs at t=4 (avoiding unthrottled external pigz). Kept 498,436 vs 498,420 reads (74,195,707 vs 74,199,904 bp); 497,911/498,436 (99.89%) trimmed sequences identical.

[Benchmark record 4](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/latest/results/parity_all72_410a575.json#L94)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for bbduk-rs](../../docs/deps/bbduk-rs.svg)

| Metric | Upstream (BBTools bbduk.sh 39.80) | Rust (`bbduk-rs`) |
| --- | --- | --- |
| Runtime ecosystem | Java (JVM), C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 4 packages | 0 external crates.io dependencies |
| Transitive packages | 69 packages (max depth 5) | 0 runtime packages |
| Artifact / footprint | 695 MB installed closure | 1.07 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (4 packages)</summary>

`bzip2`, `libgcc`, `openjdk`, `samtools`

</details>

## Original software and methods

[Brian Bushnell, BBMap and the BBTools suite](https://bbmap.org/)
