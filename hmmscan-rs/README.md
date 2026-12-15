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
| Input | ERR15799235 full protein set (77,105 proteins) vs CheckM1 domain_207.hmm |
| Size | 77,105 proteins x 207 HMMs |
| Reference | hmmsearch --cut_tc (HMMER 3.4) |
| Agreement | Near-exact agreement |
| Hit-pair Jaccard index | 0.99946 |
| Rust wall time | 13.32 s |
| Reported threads | 4 |
| Comparator wall time | 22.33 s |
| Comparator time ÷ Rust time | 1.68× |

The two programs shared 1,839 of 1,840 hit pairs. The mean absolute bit-score difference was 0.116 bits.

[Benchmark record 34 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json#L611)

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
