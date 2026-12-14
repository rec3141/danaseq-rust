# covdepth-rs

Zero-dependency multi-threaded BAM/SAM/PAF contig depth and FASTA TNF/k-mer extractor.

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
