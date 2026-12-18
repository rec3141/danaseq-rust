# protalign-rs

Sequence Search · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs)

## Protein database search

Uses Murphy-11 spaced seeds and affine-gap alignment against a local index. The reported comparison focuses on the best hit. Lower-ranked matches and significance estimates may differ.

## Included options

**Commands**  `makedb`, `blastp`

**Selected options**  `--in`, `--db`, `--sensitive`, `--max-seed-freq`, `--max-candidate-gb`, `--query`, `--out`, `--outfmt`, `--max-target-seqs`, `--evalue`, `--min-pident`, `--id`, `--query-cover`, `--subject-cover`, `--min-length`, `--masking`, `--comp-based-stats`, `--threads`, `--marferret-rollup`, `--marferret-proteins`, `--taxonomy`

<details>
<summary>Additional command-line options</summary>

**Options**  `-o`, `-d`, `-q`, `-f`, `-k`, `-e`, `-t`, `--pfam`

</details>

## Excluded options and limits

Translated blastx searches, direct use of DIAMOND dmnd indexes, DAA archives and complete support for every DIAMOND output field.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | Real Polar MAG proteins (first 10,000 queries vs first 50,000 targets from 70-MAG Polar atlas) |
| Size | 10,000 queries (3.25M aa) x 50,000 targets (16.06M aa) |
| Reference | diamond blastp (DIAMOND 2.1.11) |
| Agreement | High agreement on the reported metric |
| Top hit agreement | 0.9999 |
| Rust wall time | 1.6242 s (median of 3 warm-cache interleaved replicates) |
| Reported threads | 4 |
| Upstream wall time | 2.9359 s (median of 3 warm-cache interleaved replicates) |
| Speedup | 1.81x |

Combined Perf 1 AVX2 16-wide i16 banded Gotoh + PSHUFB BLOSUM62 + parallel radix CSR makedb (3.21x faster) with Parity-Fix 5 seed-only soft-masking, calibrated SEG (1.9% rate), and aligned-span CBS. Warm-cache n=3 interleaved at 4 threads on 10,000 x 50,000 real Polar proteins (-e 1e-5 -k 25): top-hit agreement 0.9999 (9,991/9,992), pident MAE 0.51%, bitscore MAE 16.2, non-self recall 0.8421 (all-pair 0.8623; --sensitive w9 reaches 0.8844 / 0.8992); median 1.6242s vs diamond blastp 2.1.11 2.9359s (1.81x faster).

[Benchmark record 58](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/latest/results/parity_all72_410a575.json#L1497)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for protalign-rs](../docs/deps/protalign-rs.svg)

| Metric | Upstream (DIAMOND 2.1.24) | Rust (`protalign-rs`) |
| --- | --- | --- |
| Runtime ecosystem | C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 4 packages | 0 external crates.io dependencies |
| Transitive packages | 6 packages (max depth 3) | 0 runtime packages |
| Artifact / footprint | 41 MB installed closure | 0.81 MB ELF binary (`libz.so.1`) |

<details>
<summary>Upstream direct dependencies (4 packages)</summary>

`libgcc`, `libsqlite`, `libstdcxx`, `libzlib`

</details>

## Original software and methods

[Buchfink et al., DIAMOND (2021)](https://doi.org/10.1038/s41592-021-01101-x)

## Approximate DIAMOND Alternative Notice

`.pdbidx` / `protalign-rs` is an **approximate DIAMOND alternative**. Because candidate discovery relies on fixed Murphy-11 spaced seed shapes chosen at `makedb` time and heuristic ungapped pre-filtering, individual hits and per-genome KO counts can deviate slightly from DIAMOND (for example when used as the backend for `checkm2-rs` via a `.pdbidx` database). When higher recall is desired for CheckM2 KO annotation, build the index with `protalign-rs makedb --sensitive` (weight-9 seed shapes) or use `diamond` with a `.dmnd` database for strict CheckM2+DIAMOND parity.

## Output Format

`blastp -f 6` defaults to the standard 12 BLAST/DIAMOND tabular columns:
`qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore`.

## Build & Test

```bash
cargo test --release
cargo build --release
```

## Usage

```bash
protalign-rs makedb --in ref.faa.gz --db ref.pdbidx --sensitive -t 4
protalign-rs blastp --db ref.pdbidx --query query.faa -o hits.tsv -k 1 -e 1e-5 -t 4
```
