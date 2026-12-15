# bbvar-rs

Variants & Coverage · **Production** · [All tools](../../CRATES.md) · [Build instructions](../../README.md#building-from-source) · [CLI source](src/main.rs)

## Coverage and variant tables

Uses alignments to accumulate depth and allele evidence. The separate read-correction mode uses k-mer counts. The variant comparison measures shared calls, independent of VCF formatting.

## Included options

**Commands**  `pileup`, `callvariants`, `bbcms`

| Command | Selected options |
| --- | --- |
| `pileup` | `in=`, `ref=`, `out=`, `hist=`, `rpkm=`, `bincov=`, `binsize=`, `minmapq=`, `mincov=`, `secondary=`, `delcoverage=`, `nzo=` |
| `callvariants` | `in=`, `ref=`, `out=`, `vcf=`, `border=`, `minreads=`, `minquality=`, `minqualitymax=`, `minscore=`, `minedist=`, `minedistmax=`, `minmapq=` |
| `bbcms` | `in=`, `in2=`, `out=`, `out2=`, `outm=`, `outm2=`, `khist=`, `k=`, `mincount=`, `hcf=`, `ecc=`, `bits=` |

<details>
<summary>Additional command-line options</summary>

**pileup**  `twocolumn=`, `threads=`

**callvariants**  `minallelefraction=`, `minstrandratio=`, `rarity=`, `ploidy=`, `callsnps=`, `calldel=`, `callins=`, `threads=`

**bbcms**  `hashes=`, `mem=`, `requireboth=`, `threads=`

</details>

## Excluded options and limits

Cohort joint genotyping, haplotype assembly and the full Java variant scoring model.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | 300,000 150 bp reads (~30x) on 1.50 Mb Polar MAG genome with 1,000 planted variants, shared sorted BAM |
| Size | 300,000 aligned reads (45.00 Mb on 1.50 Mb ref, 1,000 truth variants) |
| Reference | callvariants.sh (BBTools 40.07) |
| Agreement | Near-exact on the reported metric |
| Variant call jaccard | 0.9909 |
| Rust wall time | 0.2003 s (median of 3 warm-cache interleaved replicates) |
| Reported threads | 4 |
| Upstream wall time | 1.5320 s (median of 3 warm-cache interleaved replicates) |
| Speedup | 7.65x |

BBTools 40.07 at threads=4 on shared bbmap-aligned sorted BAM. Truth=1000 variants (SNPs + 1 bp indels); bbvar-rs called 984 PASS (978 TP) vs callvariants.sh 975 PASS (975 TP); 975 shared (Jaccard=0.9909).

[Benchmark record 10](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/latest/results/parity_all72_410a575.json#L235)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for bbvar-rs](../../docs/deps/bbvar-rs.svg)

| Metric | Upstream (BBTools callvariants.sh / pileup.sh 39.80) | Rust (`bbvar-rs`) |
| --- | --- | --- |
| Runtime ecosystem | Java (JVM), C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 4 packages | 0 external crates.io dependencies |
| Transitive packages | 69 packages (max depth 5) | 0 runtime packages |
| Artifact / footprint | 695 MB installed closure | 1.04 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (4 packages)</summary>

`bzip2`, `libgcc`, `openjdk`, `samtools`

</details>

## Original software and methods

[Brian Bushnell, BBMap and the BBTools suite](https://bbmap.org/)
