# quickclade-rs

Taxonomy & Sketching · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs)

## Offline clade assignment

Combines composition spectra, containment sketches and ribosomal evidence. A Rust index replaces Java spectra files. Assignment is per contig by default, which can change comparisons against whole-file labels.

## Included options

**Commands**  `build`, `classify`, `inspect`

**Selected options**  `--manifest`, `--out`, `--scale`, `--threads`, `--genomes`, `--taxonomy`, `--allow-unmatched`, `--db`, `--in`, `--mode`, `--c2b`, `--min-len`, `--shortlist`, `--min-conf`, `--no-sketch`, `--no-ssu`, `--check-bin-consistency`, `--consistency-out`, `--min-contig-len`

## Excluded options and limits

Reading upstream spectra files, remote reference service requests and guaranteed nearest-reference identity.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | 50 query Polar MAGs (25 in-DB + 25 held-out) against 100-MAG custom Polar clade DB |
| Size | 100 reference Polar MAGs (260.98 Mb) + 50 query Polar MAGs (130.33 Mb) |
| Reference | quickclade.sh + cladeloader.sh (BBTools 40.07) |
| Agreement | High agreement on the reported metric |
| Agreement vs exact bbtools pct | 96.00 |
| Rust wall time | 0.2899 s (median of 3 warm-cache interleaved replicates) |
| Reported threads | 4 |
| Upstream wall time | 4.2263 s (median of 3 warm-cache interleaved replicates) |
| Speedup | 14.58x |

Fixed sketch-hit tie-breaking by lowest comp_distance and sketch length diff. Warm-cache n=3 interleaved at 4 threads on 50 query Polar MAGs vs 100-MAG clade DB: 25/25 (100.0%) exact in-DB recovery (vs default quickclade.sh 18/25 = 72.0%), 96.0% (48/50; 49/50 modulo byte-identical duplicate) agreement vs exact BBTools (linear=t useranking=f), 78.0% (39/50) vs default approximate/neural quickclade.sh, max |GC diff|=0.0000; median 0.2899s vs 4.2263s (14.58x faster).

[Benchmark record 60](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/latest/results/parity_all72_410a575.json#L1555)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for quickclade-rs](../docs/deps/quickclade-rs.svg)

| Metric | Upstream (BBTools quickclade.sh 39.80) | Rust (`quickclade-rs`) |
| --- | --- | --- |
| Runtime ecosystem | Java (JVM), C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 4 packages | 0 external crates.io dependencies |
| Transitive packages | 69 packages (max depth 5) | 0 runtime packages |
| Artifact / footprint | 695 MB installed closure | 0.97 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (4 packages)</summary>

`bzip2`, `libgcc`, `openjdk`, `samtools`

</details>

## Original software and methods

[Brian Bushnell, BBMap and the BBTools suite](https://bbmap.org/)
