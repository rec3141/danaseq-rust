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
| Input | Simulated 1.0 Mb 2-strain bacterial genome (10 x 100 kb contigs; 500 planted polymorphic SNVs at 250 bp spacing + 50 fixed Sample 2 differences) with 100,000 paired-end 2x150 bp reads/sample (30x depth, BWA-MEM sorted BAM; Sample 1 67:33, Sample 2 25:75) |
| Size | 1.0 Mb genome (10 contigs); 200,000 reads/sample (30x); 500 poly + 50 fixed SNVs |
| Reference | inStrain 1.10.0 |
| Agreement | Near-exact on the reported metric |
| Snv f1 vs instrain | 0.9784 |
| Rust wall time | 0.1132 s (median of 3 warm-cache interleaved replicates) |
| Reported threads | 4 |
| Upstream wall time | 63.9274 s (median of 3 warm-cache interleaved replicates) |
| Speedup | 564.73x |

Head-to-head profile benchmark at 4 threads with matched filters (min_cov=10, min_freq=0.05, min_mapq=10; inStrain run with --skip_plot_generation). OS page cache warmed and 1 untimed Sample 2 warmup pass run prior to 3 interleaved replicates (Rust, inStrain x3): snv-phase-rs median 0.1132s (range 0.1124-0.1157s) vs inStrain median 63.9274s (range 62.1811-67.3594s; 564.7x speedup). Polymorphic SNV parity (inStrain SNV + con_SNV classes, allele_count>=2): 498/520 shared (Jaccard=0.9577, precision=1.0000, recall=0.9577, F1=0.9784); all 22 inStrain-only calls have minor_count=2 (20 sequencing-error FPs + 2 low-count true sites) filtered by snv-phase-rs default --min-minor-count 3. At matched minor_count>=3, SNV calling is 498/498 exact (Jaccard=1.0000). vs 500 planted SNVs: snv-phase-rs TP=498/500, FP=0 (F1=0.9980); inStrain TP=500/500, FP=20 (F1=0.9804). Across 498 shared SNVs: 498/498 exact depth and minor-allele counts, VAF Pearson r=1.000000 (MAE=0.000024, 4-decimal rounding). Across 10 contigs: mean coverage MAE=0.000006, breadth_minCov MAE=0.000000 (10/10 exact), nucleotide diversity pi r=0.999904 (MAE=3.4e-7, mean 0.001170 vs 0.001170). Two-sample compare (Sample 1 vs Sample 2, single pass): snv-phase-rs 0.1956s vs inStrain 6.3889s (32.7x); 10/10 exact compared_bases (996,126 bp), 10/10 exact pop_diffs (50 vs 50), popANI MAE=1.9e-7, con_diffs total 536 vs 536 (conANI MAE=2.15e-6).

[Benchmark record 67 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/fe1cf3a547d1bc44e6c3aa95888fe42af0cce364/results/parity_all72_410a575.json#L1341)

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
