# protalign-rs

Zero-dependency pure-Rust DIAMOND-style protein aligner (`makedb` and `blastp`) using spaced seeds over a Murphy-11 reduced amino-acid alphabet, banded BLOSUM62 gapped alignment, Finite-Size-Corrected E-values, low-complexity masking, and composition-based score adjustment.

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
