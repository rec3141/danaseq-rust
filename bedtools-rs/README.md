# bedtools-rs

Variants & Intervals · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs)

## Interval arithmetic

Uses sorted interval sweeps for intersection and indexed queries for nearest features. Coverage and sequence extraction have separate readers for alignments and FASTA.

## Included options

**Commands**  `sort`, `merge`, `intersect`, `subtract`, `closest`, `complement`, `slop`, `flank`, `getfasta`, `maskfasta`, `genomecov`, `coverage`

Use `--threads` before the command to set the worker count.

| Command | Selected options |
| --- | --- |
| `sort` | `-i`, `-g`, `-faidx`, `-sizeA`, `-sizeD`, `-chrThenSizeA`, `-chrThenSizeD`, `-reverse`, `-header` |
| `merge` | `-i`, `-d`, `-s`, `-S`, `-c`, `-o`, `-delim`, `-header` |
| `intersect` | `-a`, `-b`, `-wa`, `-wb`, `-wo`, `-wao`, `-loj`, `-v`, `-u`, `-c`, `-f`, `-F` |
| `subtract` | `-a`, `-b`, `-A`, `-N`, `-f`, `-F`, `-r`, `-s`, `-S`, `-header` |
| `closest` | `-a`, `-b`, `-d`, `-D`, `-io`, `-iu`, `-id`, `-s`, `-S`, `-t`, `-header` |
| `complement` | `-i`, `-g`, `-L` |
| `slop` | `-i`, `-g`, `-b`, `-pct`, `-l`, `-s`, `-r`, `-header` |
| `flank` | `-i`, `-g`, `-b`, `-pct`, `-l`, `-s`, `-r`, `-header` |
| `getfasta` | `-fi`, `-bed`, `-fo`, `-s`, `-name`, `-nameOnly`, `-tab` |
| `maskfasta` | `-fi`, `-bed`, `-fo`, `-soft`, `-mc` |
| `genomecov` | `-ibam`, `-i`, `-g`, `-bg`, `-bga`, `-d`, `-dz`, `-split`, `-ignoreD`, `-strand`, `-scale`, `-max` |
| `coverage` | `-a`, `-b`, `-counts`, `-mean`, `-hist`, `-d`, `-s`, `-S`, `-f`, `-F`, `-r`, `-split` |

<details>
<summary>Additional command-line options</summary>

**intersect**  `-r`, `-e`, `-s`, `-S`, `-header`

**genomecov**  `--threads`

**coverage**  `-header`, `--threads`

</details>

## Excluded options and limits

The shuffle, random, fisher and multicov commands and the full BEDTools file-conversion suite.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | Synthetic BED6 intervals on first 50 contigs of contigs500.fasta |
| Size | 1,020 intervals in A & B (incl. 20 book-ended) |
| Reference | bedtools (bedtools v2.31.1) |
| Agreement | Exact on the reported metric |
| Subcommand exact pass rate | 1.0000 |
| Rust wall time | 0.03 s |
| Reported threads | 2 |
| Comparator wall time | 0.06 s |
| Comparator time ÷ Rust time | 2× |

Five commands were checked byte for byte. The result does not cover all twelve commands. Rust used two threads and BEDTools used one.

[Benchmark record 14 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json#L251)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for bedtools-rs](../docs/deps/bedtools-rs.svg)

| Metric | Upstream (BEDTools 2.31.1) | Rust (`bedtools-rs`) |
| --- | --- | --- |
| Runtime ecosystem | C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 5 packages | 0 external crates.io dependencies |
| Transitive packages | 7 packages (max depth 3) | 0 runtime packages |
| Artifact / footprint | 32 MB installed closure | 1.02 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (5 packages)</summary>

`bzip2`, `libgcc`, `liblzma`, `libstdcxx`, `libzlib`

</details>

## Original software and methods

[Quinlan and Hall, BEDTools (2010)](https://doi.org/10.1093/bioinformatics/btq033)
