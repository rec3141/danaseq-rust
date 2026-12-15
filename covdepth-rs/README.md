# covdepth-rs

Variants & Coverage · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs)

## Contig depth and composition

Computes depth, variance and breadth directly from alignments. Edge trimming and read filters affect the denominator, so compare depth values with those settings matched.

## Included options

BAM, SAM and PAF depth summaries, identity and mapping-quality filters, edge handling and FASTA composition.

**Selected options**  `--bam`, `--output`, `--outputDepth`, `--min-id`, `--end-trim`, `--maxEdgeBases`, `--includeEdgeBases`, `--min-mapq`, `--minMapQual`, `--min-contig-len`, `--exclude-supplementary`, `--breadth-out`, `--fasta`, `--tnf-out`, `--k5-out`, `--threads`

<details>
<summary>Additional command-line options</summary>

**Options**  `-b`, `-o`, `-t`

</details>

## Excluded options and limits

The MetaBAT clustering stage, CRAM decoding and generating alignments from raw reads.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | Real Polar ERR10878205 >=1 kb assembly + 500,000 real mapped reads sorted BAM |
| Size | 16,905 contigs (27.21 Mb); 500,000 primary mapped reads (50 MB sorted BAM) |
| Reference | jgi_summarize_bam_contig_depths (MetaBAT2 2.12.1) |
| Agreement | Near-exact on the reported metric |
| Depth pearson r | 1.0000 |
| Rust wall time | 0.1690 s (median of 3 warm-cache interleaved replicates) |
| Reported threads | 4 |
| Upstream wall time | 4.8937 s (median of 3 warm-cache interleaved replicates) |
| Speedup | 28.96x |

Interleaved n=3 replicates at 4 threads (covdepth-rs -t 4 vs jgi_summarize_bam_contig_depths with OMP_NUM_THREADS=4; upstream uses OpenMP across BAMs and runs ~1.15 CPUs on a single BAM) after OS page-cache warming and 1 warm-up pass: median 0.1690s vs 4.8937s (28.96x; covdepth-rs -t 1 median 0.5063s, 9.67x). Across all 16,905 contigs: totalAvgDepth Pearson r=0.99999325 (MAE=0.000289, max_diff=0.205971); intra-contig depth variance Pearson r=0.99999697 (MAE=0.001392).

[Benchmark record 21](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/latest/results/parity_all72_410a575.json#L545)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for covdepth-rs](../docs/deps/covdepth-rs.svg)

| Metric | Upstream (MetaBAT2 jgi_summarize_bam_contig_depths 2.18) | Rust (`covdepth-rs`) |
| --- | --- | --- |
| Runtime ecosystem | Perl, C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 9 packages | 0 external crates.io dependencies |
| Transitive packages | 34 packages (max depth 5) | 0 runtime packages |
| Artifact / footprint | 365 MB installed closure | 0.84 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (9 packages)</summary>

`_openmp_mutex`, `boost-cpp`, `htslib`, `libdeflate`, `libgcc`, `libgomp`, `libstdcxx`, `libzlib`, `perl`

</details>

## Original software and methods

[Kang et al., MetaBAT2 and its depth utility (2019)](https://doi.org/10.7717/peerj.7359)

## MetaBAT2 / `jgi_summarize_bam_contig_depths` Compatibility

`covdepth-rs` targets **classic MetaBAT2 (`jgi_summarize_bam_contig_depths` 2.12–2.15)** conventions:

- **Fixed edge trim (`--end-trim 75`, alias `--maxEdgeBases`):** Excludes a fixed 75 bp from each end of every contig when computing mean depth and sample variance (unlike MetaBAT2 2.18's dynamic read-length-dependent edge window). Contigs with `contig_len <= 2 * end_trim + 1` fall back to the full contig length so the interior window always has at least 2 bases for variance estimation. Use `--includeEdgeBases` or `--end-trim 0` to disable trimming.
- **Column headers:** Sample columns retain the input filename basename (`<sample>.bam`, `<sample>.bam-var`), matching classic MetaBAT2 2.12–2.15 (whereas MetaBAT2 2.18 strips `.bam`).
- **Numeric formatting:** Depth and variance values are formatted to up to 6 decimal places with trailing fractional zeros stripped (compact decimal format accepted by MetaBAT2).
- **Minimum alignment identity (`--min-id`, alias `--percentIdentity`):** Defaults to `97` (`0.97`) matching `jgi_summarize_bam_contig_depths`. Pass `--min-id auto` to probe the first 2,000 aligned reads and automatically select `0.80` for long/noisy reads (`median_len >= 1000` or `median_id < 0.95`) or `0.97` for high-identity short reads.
- **Multi-sample contig alignment:** BAM/SAM inputs with permuted `@SQ` header orders and headerless multi-PAF inputs are aligned by contig name rather than positional index, with length consistency validated across samples.

## Usage

```bash
covdepth-rs --outputDepth depths.txt -t 4 sample1.bam sample2.bam
covdepth-rs --fasta assembly.fa --tnf-out tnf.tsv --breadth-out breadth.tsv -o depths.txt sample1.paf
```
