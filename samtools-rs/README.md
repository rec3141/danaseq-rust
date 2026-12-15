# samtools-rs

Alignment & BAM I/O · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs)

## SAM and BAM operations

Implements alignment and index I/O in Rust with system libdeflate for BGZF. Sorting uses an external merge. The benchmark covers six command paths.

## Included options

**Commands**  `view`, `sort`, `index`, `idxstats`, `flagstat`, `coverage`, `quickcheck`, `faidx`, `fastq`

| Command | Selected options |
| --- | --- |
| `view` | `-b`, `--bam`, `-u`, `--uncompressed`, `-1`, `--fast`, `-h`, `--with-header`, `-H`, `--header-only`, `--no-header`, `--no-PG` |
| `sort` | `-n`, `-N`, `-u`, `--write-index`, `--no-PG`, `-l`, `-m`, `-o`, `-T`, `-O`, `--output-fmt`, `-@` |
| `index` | `-b`, `-o`, `-@`, `--threads` |
| `flagstat` | `-@`, `--threads`, `-O` |
| `coverage` | `-H`, `--no-header`, `-o`, `--output`, `-r`, `--region`, `-l`, `--min-read-len`, `-q`, `--min-MQ`, `-Q`, `--min-BQ` |
| `quickcheck` | `-v`, `-q`, `-u` |
| `faidx` | `-o`, `--output`, `-n`, `--length`, `-i`, `--reverse-complement`, `--fai-idx` |
| `fastq` | `-1`, `-2`, `-0`, `-s`, `-o`, `-f`, `--require-flags`, `-F`, `--exclude-flags`, `--excl-flags`, `-G`, `-n` |

<details>
<summary>Additional command-line options</summary>

**view**  `-c`, `--count`, `-l`, `-f`, `--require-flags`, `-F`, `--exclude-flags`, `--excl-flags`, `-G`, `--rf`, `--incl-flags`, `--include-flags`, `-q`, `--min-MQ`, `-m`, `--min-qlen`, `-o`, `--output`, `-U`, `--unoutput`, `--output-unselected`, `-t`, `--fai-reference`, `-@`, `--threads`, `-S`

**sort**  `--threads`

**coverage**  `--rf`, `--ff`, `-d`, `--depth`, `-b`, `--bam-list`, `-@`, `--threads`

**fastq**  `-N`, `-v`, `-c`, `-@`, `--threads`

</details>

## Excluded options and limits

CRAM, CSI index creation, mpileup, markdup and a separate depth subcommand.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | Synthetic paired BAM on 10 real polar contigs (contigs10.fasta) |
| Size | 2,000 alignments (1,000 pairs) |
| Reference | samtools (samtools 1.19.2) |
| Agreement | Exact on the reported metric |
| Tested subcommand exact rate | 1.0000 |
| Rust wall time | 0.02 s |
| Reported threads | 2 |
| Comparator wall time | 0.09 s |
| Comparator time ÷ Rust time | 4.5× |

The comparison covered view, sort, index, flagstat, coverage and faidx.

[Benchmark record 63 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json#L1133)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for samtools-rs](../docs/deps/samtools-rs.svg)

| Metric | Upstream (samtools 1.23.1) | Rust (`samtools-rs`) |
| --- | --- | --- |
| Runtime ecosystem | C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 4 packages | 0 external crates.io dependencies |
| Transitive packages | 22 packages (max depth 5) | 0 runtime packages |
| Artifact / footprint | 69 MB installed closure | 0.94 MB ELF binary (`libdeflate.so.0`) |

<details>
<summary>Upstream direct dependencies (4 packages)</summary>

`htslib`, `libgcc`, `libzlib`, `ncurses`

</details>

## Original software and methods

[Danecek et al., SAMtools and BCFtools (2021)](https://doi.org/10.1093/gigascience/giab008)
