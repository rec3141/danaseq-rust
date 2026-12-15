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
| Input | ERR15799235 Polar metagenome assembly >=1 kb (stats -a -T + seq -m 2000 + rmdup -s) |
| Size | 33,064 contigs (69.00 Mb) |
| Reference | seqkit (seqkit v2.3.0) |
| Agreement | Exact on the reported metric |
| Subcommand exact pass rate | 1.0000 |
| Rust wall time | 0.1599 s (median of 3 warm-cache interleaved replicates) |
| Reported threads | 4 |
| Upstream wall time | 1.0897 s (median of 3 warm-cache interleaved replicates) |
| Speedup | 6.81x |

seqkit v2.3.0 at -j 4. All 3/3 subcommands matched identically: stats -a -T (15/15 shared fields exact: 33,064 seqs, 69,004,272 bp, N50=2,124, GC=50.99%; 0.0188s vs 0.1287s), seq -m 2000 (byte-identical; 0.0411s vs 0.0563s), rmdup -s (byte-identical; 0.1036s vs 0.9121s).

[Benchmark record 65](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/latest/results/parity_all72_410a575.json#L1689)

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
