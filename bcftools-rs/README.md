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
| Input | 50,000 realistic SNPs/indels/multiallelics across 2 multi-sample BGZF VCFs (view -v snps + filter + stats) |
| Size | 50,000 variants (2 x 25,000 variants x 10 samples, BGZF .vcf.gz) |
| Reference | bcftools (bcftools 1.22) |
| Agreement | Exact on the reported metric |
| Subcommand exact or gt match rate | 1.0000 |
| Rust wall time | 0.1547 s (median of 3 warm-cache interleaved replicates) |
| Reported threads | 4 |
| Upstream wall time | 0.8696 s (median of 3 warm-cache interleaved replicates) |
| Speedup | 5.62x |

bcftools 1.22 at --threads 4 across both BGZF VCFs. All 3/3 subcommands exact: view -v snps (41,089 SNP records identical; 0.0469s vs 0.3455s), filter QUAL>=30 && INFO/DP>=20 (41,925 records identical; 0.0478s vs 0.3661s), stats (SN + TSTV exact on both VCFs; 0.0655s vs 0.1553s).

[Benchmark record 13](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/latest/results/parity_all72_410a575.json#L322)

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
