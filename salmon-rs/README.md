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
| Rust wall time | 0.3512 s (median of 3 warm-cache interleaved replicates) |
| Reported threads | 4 |
| Upstream wall time | 0.6594 s (median of 3 warm-cache interleaved replicates) |
| Speedup | 1.88x |

Optimized zero-dependency salmon-rs (runtime-dispatched popcnt, stack ring minimizer buffer, conservative 2-anchor unique-posting fast path, parallel libtype autodetect, zero-copy SWAR FASTQ): byte-for-byte identical quant.sf vs baseline. Full index+quant (-l A, 4 threads, warm-cache n=3 interleaved) on 1,618 bacterial CDS (incl. 50 96%-id paralogs) + 300k PE pairs: TPM Pearson r=0.999968, count r=0.999727, paralog count r=0.999987; median 0.3512s (0.0484s idx + 0.3046s quant) vs salmon 2.13.0 0.6594s (0.3094s idx + 0.3424s quant) = 1.88x faster total (1.12x faster quant).

[Benchmark record 62](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/latest/results/parity_all72_410a575.json#L1613)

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
