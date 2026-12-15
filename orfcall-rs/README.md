# orfcall-rs

Gene Calling · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs)

## Metagenomic gene calling

Uses the Prodigal 2.6.3 metagenomic models for the supported standard paths. Automatic code selection and the experimental caller have separate behavior. The benchmark counts exact coordinates.

## Included options

Metagenomic mode, protein and nucleotide FASTA, GFF output, code selection, masking and parallel processing.

**Selected options**  `--input`, `--proteins`, `--nucleotides`, `--gff`, `--code`, `--auto-code`, `--fast`, `--min-gene-bp`, `--min-edge-bp`, `--threads`, `--closed-ends`, `--mask-n`, `--no-em`, `--quiet`

<details>
<summary>Additional command-line options</summary>

**Options**  `-i`, `-a`, `-d`, `-o`, `-g`, `-t`, `-c`, `-m`, `-p`, `-f`, `-q`

</details>

Procedure `-p` accepts `meta` and `anon`. Format `-f` accepts `gff` and `gff3`.

## Excluded options and limits

Prodigal single-genome training (`-p single`), training-file exchange and GenBank (`-f gbk`) or SCO output.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | ERR15799235 (69.00 Mbp, 33,064 contigs) + GENICEII circular ONT (27.10 Mbp, 2,387 contigs) |
| Size | 113,313 genes (96.11 Mbp total) |
| Reference | prodigal (Prodigal 2.6.3) |
| Agreement | Near-exact on the reported metric |
| Exact gene coordinate match rate | 0.9999 |
| Rust wall time | 9.1800 s |
| Reported threads | 4 |
| Upstream wall time | 245.1300 s |
| Speedup | 26.7x |

113,305 of 113,313 genes match Prodigal 2.6.3 exactly (byte-identical to commit 511c416; remaining 8 share exact stop codon). On ERR15799235 (69 Mb): 9.18 s on 4 threads and 33.04 s on 1 thread vs 245.13 s for Prodigal 2.6.3 on 1 thread.

[Benchmark record 54](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/latest/results/parity_all72_410a575.json#L1403)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for orfcall-rs](../docs/deps/orfcall-rs.svg)

| Metric | Upstream (Prodigal 2.6.3) | Rust (`orfcall-rs`) |
| --- | --- | --- |
| Runtime ecosystem | C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 2 packages | 0 external crates.io dependencies |
| Transitive packages | 4 packages (max depth 3) | 0 runtime packages |
| Artifact / footprint | 18 MB installed closure | 1.30 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (2 packages)</summary>

`libgcc`, `libzlib`

</details>

## Original software and methods

[Hyatt et al., Prodigal (2010)](https://doi.org/10.1186/1471-2105-11-119)

## Caller Backends

`orfcall-rs` includes two calling engines:

- **Prodigal-meta-exact 50-model caller** (default):
  - Used for default `-g 11`, `-g 4`, and `--auto-code` on contigs assigned genetic code `11` or `4`.
  - Runs the 50 precomputed Prodigal 2.6.3 metagenomic models (`data/prodigal_meta50.bin.gz`) for exact coordinate and protein parity with `prodigal -p meta`.
- **Custom DP/EM caller** (experimental/beta):
  - Used for non-Prodigal genetic codes (`-g 15`, `-g 25`, `-g 111`), for contigs assigned recoded tables (`15`/`111`) under `--auto-code`, and for all codes when `--fast` is passed.
  - Uses a 6-frame Viterbi DP with optional unsupervised assembly EM dicodon refinement (`--no-em` disables EM). Note that this engine is experimental/beta on very low-GC genomes compared to the Prodigal-meta-exact caller.

## Usage

```bash
# Default metagenomic gene calling (Prodigal-meta-exact, code 11)
orfcall-rs -i contigs.fa.gz -a proteins.faa -d genes.fna -o genes.gff3 -t 4

# Genetic code 4 (Prodigal-meta-exact table-4 models)
orfcall-rs -i contigs.fa -g 4 -a proteins.faa -o genes.gff3

# Automatic per-contig genetic code detection (11/4/15/111)
# Code 11/4 contigs use Prodigal-meta-exact; code 15/111 contigs use custom DP/EM
orfcall-rs -i contigs.fa --auto-code -a proteins.faa -o genes.gff3

# Experimental custom DP/EM caller (e.g. recoded tables or --fast)
orfcall-rs -i contigs.fa -g 15 -a proteins.faa -o genes.gff3
orfcall-rs -i contigs.fa --fast -a proteins.faa -o genes.gff3
```

## Outputs

- `-a, --proteins <FILE>`: Prodigal-compatible protein FASTA (`.faa`).
- `-d, --nucleotides <FILE>`: Gene nucleotide FASTA (`.fna`).
- `-o, --gff <FILE>`: Prodigal-compatible GFF3 (`.gff3`), including `# Sequence Data` and `# Model Data` headers (`gc_cont`, `transl_table`, `uses_sd`).
