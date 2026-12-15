# snv-phase-rs

Strain & Variant Analysis · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs)

## Within-sample variation reports

Summarizes allele frequencies, read-supported phase and pairwise population or consensus similarity. The evaluation uses synthetic truth for variant and phase calls.

## Included options

**Commands**  `profile`, `phase`, `compare`

**Selected options**  `--bam`, `--fasta`, `--outdir`, `--bam1`, `--bam2`, `--bins`, `--only-binned`, `--min-depth`, `--min-minor-count`, `--min-vaf`, `--min-baseq`, `--min-mapq`, `--min-poly-snv-kb`, `--threads`, `-t`, `--snvs`, `--min-snvs`, `--min-edge-reads`

## Excluded options and limits

The full inStrain object format and plotting suite, StrainPhlAn marker extraction and whole-strain phylogeny reconstruction.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | Simulated 15 kb contig, two strains (60 SNVs at 200 bp spacing): Sample 1 (70:30) and Sample 2 (25:75) at 60x PE |
| Size | 15,000 bp contig; 60 planted SNVs; 3,000 PE reads/sample |
| Reference | Known variants and phase |
| Agreement | Custom task or no direct upstream run |
| SNV recall and phase accuracy | 1.0000 |
| Rust wall time | 0.016 s |
| Reported threads | 2 |
| Upstream wall time | No paired timing |

The test recovered all 60 known sites with no extra calls. The comparison is against synthetic truth.

[Benchmark record 67 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json#L1205)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for snv-phase-rs](../docs/deps/snv-phase-rs.svg)

| Metric | Upstream (inStrain 1.10.0) | Rust (`snv-phase-rs`) |
| --- | --- | --- |
| Runtime ecosystem | Python, C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 11 packages | 0 external crates.io dependencies |
| Transitive packages | 113 packages (max depth 5) | 0 runtime packages |
| Artifact / footprint | 598 MB installed closure | 1.13 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (11 packages)</summary>

`biopython`, `h5py`, `lmfit`, `networkx`, `numpy`, `pandas`, `matplotlib`, `seaborn`, `psutil`, `pysam`, `tqdm`

</details>

## Original software and methods

[Olm et al., inStrain (2021)](https://doi.org/10.1038/s41587-020-00797-0)
