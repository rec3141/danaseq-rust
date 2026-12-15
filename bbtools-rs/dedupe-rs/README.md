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
| Input | ERR10878205 >=1 kb assembly (16,905 contigs) + 500 injected duplicates (200 exact, 150 revcomp, 150 substrings) |
| Size | 17,405 contigs (28.03 Mb) |
| Reference | dedupe.sh (BBTools 40.07) |
| Agreement | Exact on the reported metric |
| Canonical contig set match pct | 100.00 |
| Rust wall time | 0.8445 s (median of 3 warm-cache interleaved replicates) |
| Reported threads | 4 |
| Upstream wall time | 1.2488 s (median of 3 warm-cache interleaved replicates) |
| Speedup | 1.48x |

BBTools 40.07 (minidentity=100, t=4). Both absorbed all 500 duplicates (350 exact/revcomp + 150 contained substrings) and retained the exact same 16,905/16,905 canonical contigs (27,209,580 bp).

[Benchmark record 11](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/latest/results/parity_all72_410a575.json#L264)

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
