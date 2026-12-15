# bakta-annot-rs

Annotation & Function · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs)

## Prokaryotic genome annotation

Combines coding-sequence calls, motif-based RNA detection and repeat annotation into one feature set. The comparison tests individual feature callers, so a matching stop coordinate says little about the start or assigned function.

## Included options

FASTA input, locus tags, existing proteins or HMM results, GFF3 and protein outputs.

**Selected options**  `--outdir`, `--input`, `--prefix`, `--locus-tag`, `--proteins`, `--hmm-tblout`, `--tblout`, `--code`, `--auto-code`, `--threads`, `--min-gene-bp`, `--min-ident`, `--min-cov`, `--evalue`, `--closed-ends`, `--no-em`, `--include-fasta`, `--skip-rrna`, `--skip-trna`, `--skip-tmrna`

<details>
<summary>Additional command-line options</summary>

**Options**  `-i`, `-o`, `-g`, `-t`, `-c`, `--skip-crispr`, `--skip-gbff`, `--skip-fna`, `--meta`, `--force`, `-q`, `--quiet`

</details>

## Excluded options and limits

Bakta’s complete curated database and web service, identical feature identifiers and all upstream product descriptions.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | 10 real Polar MAGs (structural annotation: CDS, tRNA, tmRNA, rRNA, CRISPR) |
| Size | 10 MAGs (4,035 contigs, 26.35 Mb) |
| Reference | prodigal 2.6.3 + aragorn 1.2.41 + barrnap 0.9 + minced 0.4.2 (bakta 1.8.1 installed) |
| Agreement | High agreement on the reported metric |
| Feature f1 | 0.9715 |
| Rust wall time | 1.0664 s (median of 3 warm-cache interleaved replicates) |
| Reported threads | 4 |
| Upstream wall time | 14.5106 s (median of 3 warm-cache interleaved replicates) |
| Speedup | 13.61x |

Tuned CDS initiation/partial-edge thresholds and added edge-truncated/wider-shift 5S rRNA scanning. Warm-cache n=3 interleaved at 4 threads on 10 real Polar MAGs (4,035 contigs, 26.35 Mb): feature F1 rose from 0.9681 to 0.9715 (27,727/28,458 CDS 3'-stop, 25,351 exact [+977], 10/10 = 100% rRNA, 7/7 tmRNA, 3/3 CRISPR, 302/315 linear Aragorn tRNA); median 1.066s vs 14.511s upstream (13.61x faster).

[Benchmark record 2](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/latest/results/parity_all72_410a575.json#L36)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for bakta-annot-rs](../docs/deps/bakta-annot-rs.svg)

| Metric | Upstream (Bakta 1.12.0) | Rust (`bakta-annot-rs`) |
| --- | --- | --- |
| Runtime ecosystem | Python, Perl, C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 16 packages | 0 external crates.io dependencies |
| Transitive packages | 150 packages (max depth 6) | 0 runtime packages |
| Artifact / footprint | 1.22 GB installed closure | 1.04 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (16 packages)</summary>

`alive-progress`, `aragorn`, `biopython`, `blast`, `diamond`, `infernal`, `ncbi-amrfinderplus`, `piler-cr`, `pycirclize`, `pyhmmer`, `pyrodigal`, `python`, `pyyaml`, `requests`, `trnascan-se`, `xopen`

</details>

## Original software and methods

[Schwengers et al., Bakta (2021)](https://doi.org/10.1099/mgen.0.000685)
