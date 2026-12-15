# dedupe-rs

Sequence Utilities · **Production** · [All tools](../../CRATES.md) · [Build instructions](../../README.md#building-from-source) · [CLI source](src/main.rs)

## Duplicate removal and reformatting

Canonicalizes reverse complements for exact deduplication and uses overlap criteria for approximate matches. The benchmark compares the retained sequence set without depending on record order.

## Included options

**Commands**  `dedupe`, `reformat`, `stats`

| Command | Selected options |
| --- | --- |
| `dedupe` | `in=`, `out=`, `outd=`, `clusters=`, `csf=`, `minidentity=`, `minoverlap=`, `minscaf=`, `absorbexact=`, `absorbcontainment=`, `absorbrc=`, `uniquenames=` |
| `reformat` | `in=`, `in1=`, `in2=`, `out=`, `out1=`, `out2=`, `interleaved=`, `verifypairing=`, `verifyinterleaved=`, `minlength=`, `maxlength=`, `reads=` |
| `stats` | `in=`, `out=`, `format=`, `minscaf=`, `t=`, `ow=`, `--threads` |

<details>
<summary>Additional command-line options</summary>

**dedupe**  `sort=`, `t=`, `ow=`, `ziplevel=`, `--threads`

**reformat**  `samplerate=`, `sampleseed=`, `qin=`, `qfake=`, `ow=`

</details>

## Excluded options and limits

The full BBTools overlap-graph toolchain and a guarantee of identical representative names for duplicate sequences.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | polar_ERR15799235 200 contigs + 30 injected duplicates (10 exact, 10 revcomp, 10 contained) |
| Size | 230 contigs (7.50 MB) |
| Reference | BBTools 39.91, dedupe.sh |
| Agreement | Exact on the reported metric |
| Canonical contig set match (%) | 100.00 |
| Rust wall time | 0.222 s |
| Reported threads | 2 |
| Comparator wall time | 0.642 s |
| Comparator time ÷ Rust time | 2.89× |

The exact result covers the 200 canonical sequences at 100% identity.

[Benchmark record 11 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json#L197)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for dedupe-rs](../../docs/deps/dedupe-rs.svg)

| Metric | Upstream (BBTools dedupe.sh / reformat.sh 39.80) | Rust (`dedupe-rs`) |
| --- | --- | --- |
| Runtime ecosystem | Java (JVM), C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 4 packages | 0 external crates.io dependencies |
| Transitive packages | 69 packages (max depth 5) | 0 runtime packages |
| Artifact / footprint | 695 MB installed closure | 0.82 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (4 packages)</summary>

`bzip2`, `libgcc`, `openjdk`, `samtools`

</details>

## Original software and methods

[Brian Bushnell, BBMap and the BBTools suite](https://bbmap.org/)
