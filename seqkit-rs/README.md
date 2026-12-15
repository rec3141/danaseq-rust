# seqkit-rs

Sequence Utilities · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs)

## Sequence file utilities

Streams sequence transformations, uses hashes for duplicate detection and supports seeded sampling. Assembly normalization adds danaSeq-specific header handling.

## Included options

**Commands**  `stats`, `seq`, `grep`, `rmdup`, `split2`, `sample`, `fx2tab`, `sliding`, `normalize-asm`, `concat`

Global options include `-j` / `--threads`, `-o` / `--out-file`, `-w` / `--line-width` and `--quiet`.

| Command | Selected options |
| --- | --- |
| `stats` | `-a`, `-T`, `-b`, `-j`, `-o` |
| `seq` | `-m`, `-M`, `-r`, `-p`, `-u`, `-l`, `--rna2dna`, `--dna2rna`, `-g`, `-n`, `-i`, `-s` |
| `grep` | `-f`, `-p`, `-v`, `-s`, `-P`, `-n`, `-i`, `-r`, `--exact`, `-w`, `-o` |
| `rmdup` | `-s`, `-n`, `-P`, `-i`, `-D`, `-d`, `-w`, `-o` |
| `split2` | `-p`, `-s`, `-l`, `-O`, `-e`, `-f`, `-1`, `-2` |
| `sample` | `-p`, `-n`, `-s`, `-o`, `-1`, `-2`, `--out1`, `--out2` |
| `fx2tab` | `-H`, `--no-header`, `--seq`, `--no-hash`, `-I`, `-j`, `-o` |
| `sliding` | `-W`, `-s`, `-g`, `-c`, `-w`, `-o` |
| `normalize-asm` | `--input`, `--output`, `--output-info`, `--output-map`, `--header-format`, `--source-info`, `--gfa-in`, `--gfa-out`, `--min-len`, `--wrap` |
| `concat` | `-f`, `--full`, `-s`, `-w`, `-o` |

<details>
<summary>Additional command-line options</summary>

**seq**  `-q`, `-w`, `-o`

</details>

For `grep`, `-r` / `--use-regexp` selects literal substring matching. It does not evaluate regular expressions.

## Excluded options and limits

The complete SeqKit suite, including locate, replace and bam, and an embedded regular-expression engine.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | Polar ERR15799235 contigs_1kb.fasta (first 500 contigs; +10 dup contigs for rmdup) |
| Size | 500 contigs (9,433,402 bp) |
| Reference | seqkit (seqkit v2.3.0) |
| Agreement | Exact on the reported metric |
| Subcommand exact pass rate | 1.0000 |
| Rust wall time | 0.05 s |
| Reported threads | 2 |
| Comparator wall time | 0.25 s |
| Comparator time ÷ Rust time | 5× |

Five commands were compared. An exact test result for those invocations does not extend to the other subcommands.

[Benchmark record 65 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json#L1169)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for seqkit-rs](../docs/deps/seqkit-rs.svg)

| Metric | Upstream (SeqKit 2.14.0) | Rust (`seqkit-rs`) |
| --- | --- | --- |
| Runtime ecosystem | Go (static binary) | Pure Rust 2021 (`std` only) |
| Direct dependencies | 0 packages | 0 external crates.io dependencies |
| Transitive packages | 0 packages (max depth 0) | 0 runtime packages |
| Artifact / footprint | 22 MB installed closure | 0.75 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (0 packages)</summary>

None — distributed as a standalone static binary.

</details>

## Original software and methods

[Shen et al., SeqKit (2016)](https://doi.org/10.1371/journal.pone.0163962)
