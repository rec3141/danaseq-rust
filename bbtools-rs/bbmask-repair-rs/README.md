# bbmask-repair-rs

Read QC & Preprocessing · **Production** · [All tools](../../CRATES.md) · [Build instructions](../../README.md#building-from-source) · [CLI source](src/main.rs)

## Masking and read repair

Combines entropy, repeat and alignment masks with name-based pairing, demultiplexing and adapter detection. The parity figure measures the bases affected by the mask.

## Included options

**Commands**  `bbmask`, `repair`, `filterbyname`, `demuxbyname`, `poretrim`

| Command | Selected options |
| --- | --- |
| `bbmask` | `in=`, `out=`, `entropy=`, `window=`, `k=`, `ke=`, `masklowentropy=`, `maskrepeats=`, `kr=`, `maxk=`, `minlen=`, `mincount=` |
| `repair` | `in1=`, `in2=`, `out1=`, `out2=`, `outs=`, `repair=`, `fint=`, `tossbrokenreads=`, `ain=`, `qout=`, `ow=`, `zl=` |
| `filterbyname` | `in=`, `in2=`, `out=`, `out2=`, `names=`, `include=`, `substring=`, `prefix=`, `ignorejunk=`, `case=`, `ow=`, `zl=` |
| `demuxbyname` | `in=`, `in2=`, `out=`, `outu=`, `names=`, `prefixmode=`, `barcode=`, `delimiter=`, `column=`, `length=`, `hdist=`, `stats=` |
| `poretrim` | `in=`, `out=`, `ow=`, `zl=`, `--adapters`, `--end-threshold`, `--middle-threshold`, `--end-size`, `--discard-middle`, `--min-len`, `--threads`, `--stats` |

<details>
<summary>Additional command-line options</summary>

**bbmask**  `lowercase=`, `sam=`, `mincov=`, `maxcov=`, `threads=`, `ow=`, `zl=`

**demuxbyname**  `ow=`, `zl=`

</details>

## Excluded options and limits

Porechop’s full adapter catalog, arbitrary barcode edit distances and the Java runtime options.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | ERR10878205 Polar metagenome assembly >=1 kb contigs (entropy=0.80, window=80, ke=5) |
| Size | 16,905 contigs (27.21 Mb) |
| Reference | bbmask.sh (BBTools 40.07) |
| Agreement | Exact on the reported metric |
| Base mask exact match pct | 100.00 |
| Rust wall time | 0.1088 s (median of 3 warm-cache interleaved replicates) |
| Reported threads | 4 |
| Upstream wall time | 0.8288 s (median of 3 warm-cache interleaved replicates) |
| Speedup | 7.62x |

BBTools 40.07 at threads=4. Masked N bases: 557 vs 557 (mask Jaccard=1.0000, 27,209,580/27,209,580 bp exact = 100.0000%).

[Benchmark record 7](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/latest/results/parity_all72_410a575.json#L159)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for bbmask-repair-rs](../../docs/deps/bbmask-repair-rs.svg)

| Metric | Upstream (BBTools bbmask.sh / repair.sh 39.80) | Rust (`bbmask-repair-rs`) |
| --- | --- | --- |
| Runtime ecosystem | Java (JVM), C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 4 packages | 0 external crates.io dependencies |
| Transitive packages | 69 packages (max depth 5) | 0 runtime packages |
| Artifact / footprint | 695 MB installed closure | 0.95 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (4 packages)</summary>

`bzip2`, `libgcc`, `openjdk`, `samtools`

</details>

## Original software and methods

[Brian Bushnell, BBMap and the BBTools suite](https://bbmap.org/) · [Wick, Porechop software](https://github.com/rrwick/Porechop)
