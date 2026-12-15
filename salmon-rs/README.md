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
| Input | 200 synthetic transcripts (600-2,500 bp, 10 paralogous sharing 300 bp domains) + 30,000 simulated 2x150 bp IU pairs |
| Size | 200 transcripts; 30,000 paired-end reads |
| Reference | Known abundance values |
| Agreement | Custom task or no direct upstream run |
| TPM Pearson r | 0.9968 |
| Rust wall time | 0.1981 s |
| Reported threads | 2 |
| Upstream wall time | No paired timing |

The TPM correlation uses known abundances. Salmon was unavailable for a direct runtime comparison.

[Benchmark record 62 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json#L1115)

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
