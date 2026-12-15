# bcftools-rs

Variants & Intervals · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs)

## VCF manipulation

Parses text VCF and BGZF streams in Rust. Normalization and merging operate on alleles and remap genotypes when the alternate allele set changes.

## Included options

**Commands**  `view`, `filter`, `norm`, `stats`, `isec`, `merge`, `consensus`, `query`

| Command | Selected options |
| --- | --- |
| `view` | `-o`, `--output`, `--output-file`, `-O`, `--output-type`, `--threads`, `-@`, `-H`, `--no-header`, `-h`, `--header-only`, `-I` |
| `filter` | `-o`, `--output`, `--output-file`, `-O`, `--output-type`, `--threads`, `-@`, `-H`, `--no-header`, `-h`, `--header-only`, `-I` |
| `norm` | `-f`, `--fasta-ref`, `-o`, `--output`, `-O`, `--output-type`, `-c`, `--check-ref`, `-m`, `--multiallelics`, `-d`, `--rm-dup` |
| `stats` | `-o`, `--output`, `--json`, `--json-out`, `-s`, `--samples`, `-f`, `--apply-filters`, `-r`, `--regions`, `-i`, `--include` |
| `isec` | `-p`, `--prefix`, `-o`, `--output`, `-O`, `--output-type`, `-c`, `--collapse`, `-n`, `--nfiles`, `--eval-summary`, `--threads` |
| `merge` | `-o`, `--output`, `-O`, `--output-type`, `-0`, `--missing-to-ref`, `--force-samples`, `-m`, `--merge`, `-l`, `--file-list`, `--threads` |
| `consensus` | `-f`, `--fasta-ref`, `-o`, `--output`, `-H`, `--haplotype`, `-I`, `--iupac-codes`, `-s`, `--sample`, `--samples`, `-m` |
| `query` | `-f`, `--format`, `-o`, `--output`, `-s`, `--samples`, `-r`, `--regions`, `-i`, `--include`, `-e`, `--exclude` |

<details>
<summary>Additional command-line options</summary>

**view**  `--no-update`, `--no-version`, `-f`, `--apply-filters`, `-v`, `--types`, `-V`, `--exclude-types`, `-m`, `--min-alleles`, `-M`, `--max-alleles`, `--mode`, `-s`, `--samples`, `--soft-filter`, `-r`, `--regions`, `-i`, `--include`, `-e`, `--exclude`

**filter**  `--no-update`, `--no-version`, `-f`, `--apply-filters`, `-v`, `--types`, `-V`, `--exclude-types`, `-m`, `--min-alleles`, `-M`, `--max-alleles`, `--mode`, `-s`, `--samples`, `--soft-filter`, `-r`, `--regions`, `-i`, `--include`, `-e`, `--exclude`

**norm**  `-N`, `--do-not-normalize`, `--threads`, `-@`, `--no-version`

**stats**  `-e`, `--exclude`, `--threads`, `-@`, `-F`, `--fasta-ref`, `-d`, `--depth`, `-c`, `--collapse`, `-v`, `--verbose`

**isec**  `-@`, `--no-version`

**merge**  `-@`, `--no-version`

**consensus**  `--mask`, `--mask-with`, `-c`, `--chain`, `-i`, `--include`, `-e`, `--exclude`, `--threads`, `-@`

**query**  `-H`, `--print-header`, `-l`, `--list-samples`, `--threads`, `-@`

</details>

## Excluded options and limits

Binary BCF input or output, the plugin ABI, mpileup and the upstream variant caller.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | Synthetic multi-sample VCFs on contigs10.fasta (vcf_a: 3 samples, vcf_b: 2 samples) |
| Size | 200 variants x 2 VCFs (SNPs, indels, multiallelics) |
| Reference | bcftools (bcftools 1.22) |
| Agreement | Near-exact agreement |
| Subcommand exact or genotype match rate | 1.0000 |
| Rust wall time | 0.01 s |
| Reported threads | 1 |
| Comparator wall time | 0.22 s |
| Comparator time ÷ Rust time | 22× |

Five of six command comparisons were byte-identical. The merge test agreed at all 280 genotypes but retained extra indel context before normalization.

[Benchmark record 13 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json#L233)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for bcftools-rs](../docs/deps/bcftools-rs.svg)

| Metric | Upstream (bcftools 1.23.1) | Rust (`bcftools-rs`) |
| --- | --- | --- |
| Runtime ecosystem | Perl, C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 5 packages | 0 external crates.io dependencies |
| Transitive packages | 30 packages (max depth 5) | 0 runtime packages |
| Artifact / footprint | 214 MB installed closure | 1.32 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (5 packages)</summary>

`gsl`, `htslib`, `libgcc`, `libzlib`, `perl`

</details>

## Original software and methods

[Danecek et al., SAMtools and BCFtools (2021)](https://doi.org/10.1093/gigascience/giab008)
