# salmon-rs

Metatranscriptomics · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs)

## Transcript quantification

Builds a compact k-mer index, groups compatible transcripts into equivalence classes and allocates reads with EM or variational Bayesian EM. The evaluation uses known transcript abundances.

## Included options

**Commands**  `index`, `quant`, `quant-matrix`

| Command | Selected options |
| --- | --- |
| `index` | `-t`, `-i`, `--transcripts`, `--gff`, `--index`, `-k`, `--kmer`, `-w`, `--window`, `--max-occ`, `--feature-type`, `-p` |
| `quant` | `-i`, `-1`, `-2`, `-r`, `-o`, `--index`, `--mates1`, `--mates2`, `--unmated`, `--output`, `-l`, `--libtype` |
| `quant-matrix` | `-i`, `-o`, `--inputs`, `--samples`, `--out-dir`, `--counts`, `--tpm`, `--round` |

<details>
<summary>Additional command-line options</summary>

**index**  `--threads`

**quant**  `-p`, `--threads`, `--em-iters`, `--em-tol`, `--vbem`, `--vb-prior`, `--perTranscriptPrior`, `--fldMean`, `--fldSD`, `--gc-bias`, `--max-frag-len`, `--strict-concordant`, `--bins`, `--gff`

</details>

## Excluded options and limits

Reading Salmon’s native indexes and the complete upstream selective-alignment and bias-correction pipeline.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | Bacterial CDS transcriptome (1,618 unique transcripts incl. 50 96%-id paralogs and 274 zero-expression, 300k PE pairs) |
| Size | 1,618 transcripts, 300,000 PE pairs (600,000 reads) |
| Reference | salmon 2.13.0 |
| Agreement | Near-exact on the reported metric |
| Tpm pearson r | 1.0000 |
| Rust wall time | 1.4235 s (median of 3 warm-cache interleaved replicates) |
| Reported threads | 4 |
| Upstream wall time | 1.1529 s (median of 3 warm-cache interleaved replicates) |
| Speedup | 0.81x |

Full index + quant (-l A, 4 threads) on deduplicated real bacterial CDS plus 50 96%-identity paralogs. salmon-rs vs salmon: TPM Pearson r=0.999968, TPM Spearman rho=0.995638, estimated read-count Pearson r=0.999727, paralog-subset count r=0.999987; both mapped 300,000/300,000 read pairs. vs ground truth: TPM Pearson r=0.999733 (salmon-rs) vs 0.999749 (salmon); zero-expression false positives (>1 estimated read): 6 vs 3 of 274. Median stage split: salmon-rs index 0.0955s + quant 1.3210s = 1.4235s vs salmon index 0.5994s + quant 0.5277s = 1.1529s (salmon-rs indexes 6.3x faster; salmon quantifies 2.5x faster; combined 0.81x).

[Benchmark record 62 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/fe1cf3a547d1bc44e6c3aa95888fe42af0cce364/results/parity_all72_410a575.json#L1240)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for salmon-rs](../docs/deps/salmon-rs.svg)

| Metric | Upstream (Salmon 2.13.0) | Rust (`salmon-rs`) |
| --- | --- | --- |
| Runtime ecosystem | C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 1 packages | 0 external crates.io dependencies |
| Transitive packages | 3 packages (max depth 3) | 0 runtime packages |
| Artifact / footprint | 31 MB installed closure | 0.96 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (1 packages)</summary>

`libgcc`

</details>

## Original software and methods

[Patro et al., Salmon (2017)](https://doi.org/10.1038/nmeth.4197)
