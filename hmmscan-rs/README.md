# hmmscan-rs

Sequence Search · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs) · [Database setup](../README.md#runtime-database-setup)

## Profile HMM search

Scores proteins against Plan 7 profiles with a native filter cascade. The test measures shared hit pairs and bit-score differences. Small score changes can move hits across a cutoff.

## Included options

HMMER-style score and E-value cutoffs, model-specific thresholds, tabular output and worker controls.

**Commands**  `search`

**Selected options**  `--tblout`, `--cut_ga`, `--cut_nc`, `--cut_tc`, `--evalue`, `--score`, `--domT`, `--F1`, `--F2`, `--F3`, `--max`, `--nobias`, `--threads`, `--cpu`, `--json`, `--noali`, `--notextw`

<details>
<summary>Additional command-line options</summary>

**Options**  `-E`, `-T`

</details>

## Excluded options and limits

The complete HMMER suite, profile construction with hmmbuild and interactive alignment reports. The noali and notextw switches are compatibility syntax.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | 10 real Polar MAGs (28,044 proteins) x 207 CheckM1 domain HMMs (--cut_tc) |
| Size | 28,044 proteins x 207 HMMs (also 5k x 1,691 DefenseFinder GA HMMs) |
| Reference | hmmsearch --cut_tc (HMMER 3.4) |
| Agreement | Near-exact on the reported metric |
| Hit f1 vs hmmsearch | 0.9996 |
| Rust wall time | 1.7800 s |
| Reported threads | 4 |
| Upstream wall time | 5.6300 s |
| Speedup | 3.16x |

Optimized zero-dependency hmmscan-rs (AVX2+FMA Stage 3b Forward + fused Backward/Posterior with FtzDazGuard, 4-row wavefront register-tiled AVX2 MSV for large models q32>=9, cached MSV null-offset LUT, f64 2-state bias filter, parallel //-split HMM loading): byte-identical across t=1/t=4. On 28,044 real Polar proteins x domain_207.hmm --cut_tc (4 threads): 1.78s vs hmmsearch 3.4 5.63s (3.16x faster), F1=0.9996 (1,156/1,157 TP, 0 FP, med bitscore diff 0.00 bits). On 5,000 proteins x 1,691 DefenseFinder GA HMMs: 5.48s vs 17.82s (3.25x faster, F1=0.9912).

[Benchmark record 34](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/latest/results/parity_all72_410a575.json#L885)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for hmmscan-rs](../docs/deps/hmmscan-rs.svg)

| Metric | Upstream (HMMER3 3.4) | Rust (`hmmscan-rs`) |
| --- | --- | --- |
| Runtime ecosystem | C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 3 packages | 0 external crates.io dependencies |
| Transitive packages | 17 packages (max depth 3) | 0 runtime packages |
| Artifact / footprint | 145 MB installed closure | 0.73 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (3 packages)</summary>

`gsl`, `libgcc`, `openmpi`

</details>

## Original software and methods

[Eddy, Accelerated Profile HMM Searches (2011)](https://doi.org/10.1371/journal.pcbi.1002195)
