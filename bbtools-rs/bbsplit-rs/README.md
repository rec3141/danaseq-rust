# bbsplit-rs

Alignment & Mapping · **Production** · [All tools](../../CRATES.md) · [Build instructions](../../README.md#building-from-source) · [CLI source](src/main.rs)

## Competitive read assignment

Scores reads against named reference collections. Ambiguous reads have their own routing policies, so similar totals can conceal different assignments.

## Included options

Competitive splitting, seal and bloomfilter modes, ambiguous-read routing and reference statistics.

**Commands**  `bbsplit`, `seal`, `bloomfilter`

| Command | Selected options |
| --- | --- |
| `bbsplit` | `ref=`, `in=`, `in2=`, `basename=`, `outu=`, `ref_a=`, `ref_b=`, `out_a=`, `out_b=`, `refstats=`, `interleaved=`, `outu2=` |
| `seal` | `ref=`, `in=`, `in2=`, `stats=`, `rpkm=`, `pattern=`, `outu=`, `interleaved=`, `out=`, `out2=`, `outu2=`, `refstats=` |
| `bloomfilter` | `ref=`, `in=`, `in2=`, `outm=`, `outu=`, `outm2=`, `out=`, `out2=`, `outu2=`, `k=`, `hashes=`, `minhits=` |

<details>
<summary>Additional command-line options</summary>

**bbsplit**  `scafstats=`, `ambiguous=`, `ambiguous2=`, `minid=`, `minratio=`, `maxindel=`, `k=`, `t=`

**seal**  `k=`, `hdist=`, `minkmerhits=`, `minkmerfraction=`, `ambig=`, `refnames=`, `t=`

**bloomfilter**  `mincount=`, `mem=`, `bits=`, `cells=`, `requireboth=`, `t=`, `--save-filter`, `--load-filter`

</details>

## Excluded options and limits

The Java BBMap disk index and the complete JVM-based mapping and memory controls.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | ERR15799235 interleaved 10,000 read pairs binned against 5 polar MAGs (binette_rs_0001,0005,0006,0008,0009) |
| Size | 20,000 reads (3.02 Mb) vs 5 MAGs (4.54 Mb) |
| Reference | BBTools 39.91, bbsplit.sh |
| Agreement | Near-exact agreement |
| Read assignment exact match (%) | 99.88 |
| Rust wall time | 0.576 s |
| Reported threads | 2 |
| Comparator wall time | 5.846 s |
| Comparator time ÷ Rust time | 10.15× |

19,976 of 20,000 assignments agreed. Among 436 reads assigned by both tools, 428 went to the same bin.

[Benchmark record 9 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json#L161)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for bbsplit-rs](../../docs/deps/bbsplit-rs.svg)

| Metric | Upstream (BBTools bbsplit.sh / seal.sh 39.80) | Rust (`bbsplit-rs`) |
| --- | --- | --- |
| Runtime ecosystem | Java (JVM), C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 4 packages | 0 external crates.io dependencies |
| Transitive packages | 69 packages (max depth 5) | 0 runtime packages |
| Artifact / footprint | 695 MB installed closure | 0.91 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (4 packages)</summary>

`bzip2`, `libgcc`, `openjdk`, `samtools`

</details>

## Original software and methods

[Brian Bushnell, BBMap and the BBTools suite](https://bbmap.org/)
