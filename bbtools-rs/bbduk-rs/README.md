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
| Input | ERR15799235 interleaved 10,000 read pairs (adapters ktrim=r k=23 mink=11 hdist=1 qtrim=r trimq=10 minlen=50) |
| Size | 20,000 reads (3.02 Mb) |
| Reference | BBTools 39.91, bbduk.sh |
| Agreement | Near-exact agreement |
| Exact sequence match (%) | 99.97 |
| Rust wall time | 0.106 s |
| Reported threads | 2 |
| Comparator wall time | 0.702 s |
| Comparator time ÷ Rust time | 6.62× |

Both kept 19,414 reads. Of these, 19,409 had identical sequences.

[Benchmark record 4 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json#L71)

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
