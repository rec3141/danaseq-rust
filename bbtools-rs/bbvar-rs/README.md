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
| Input | 20,000 150bp reads from 1% mutated binette_rs_0005 100kb ref aligned with bbmap.sh |
| Size | 20,000 aligned reads (~30x on 100 kb, 976 truth variants) |
| Reference | BBTools 39.91, callvariants.sh |
| Agreement | Near-exact agreement |
| Variant call jaccard | 0.9980 |
| Rust wall time | 0.046 s |
| Reported threads | 2 |
| Comparator wall time | 0.87 s |
| Comparator time ÷ Rust time | 18.91× |

The call sets shared 976 variants. Both recovered 975 of 976 truth variants.

[Benchmark record 10 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json#L179)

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
