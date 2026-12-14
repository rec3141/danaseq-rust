# magscot-rs

Zero-dependency pure-Rust MAGScoT-inspired consensus bin refinement (`consensus`) and windowed FracMinHash containment-ANI bin dereplication (`derep`).

## Subcommands

### `consensus` — Marker-Scored Consensus Bin Refinement
- Loads multi-binner `contig\tbin` assignments (`--bins`), per-contig single-copy markers (`--markers`: JSON, TSV, or HMMER `--tblout` filtered by `--max-evalue`, default `1e-5`), and CheckM1 collocated marker sets (`--marker-sets`; defaults to auto-discovered sibling `marker_sets.json` or embedded CheckM1 Bacteria + Archaea sets).
- Evaluates each bin with the **linear scoring formula**:
  $$\text{score} = w_c \cdot C - w_x \cdot X$$
  where $C, X \in [0, 1]$ are CheckM1 collocated-marker completeness and contamination (defaults: `--score-weight-c 1.0`, `--score-weight-x 0.5`; pass `--q5` for `C - 5*X`).
- Filters bins by `score >= --min-score` (default `0.5` on `[0, 1]`, or values `> 1` interpreted as percentages, with `1e-9` floating-point boundary tolerance so exact `50.0%` bins are retained) and `X <= --max-contamination` (default `1.0`).
- Runs iterative cross-binner bin merging (`--min-markers`, `--min-sharing`, `--max-iterations`), greedy non-overlapping selection, and optional single-contig refinement (`--refine`).

#### CLI & Scoring Differences from Upstream `MAGScoT.R`
- **Linear scoring:** Uses `w_c * C - w_x * X` without upstream `MAGScoT.R`'s additional `-c` / `--score_c` penalty term.
- **`-t` flag semantics:** In `magscot-rs`, `-t` is an alias for `--threads` (worker threads, default `4`), **not** the score threshold. Use `--min-score` to set the minimum score threshold (equivalent to `MAGScoT.R -t`).

### `derep` — Windowed FracMinHash Containment-ANI Dereplication
- Sketches genomes with canonical k-mers (`--kmer 31`, `--scale 1000`) in non-overlapping 20 kb chunks to separate local containment ANI (`--ani 95.0`) from aligned fraction (`--min-af 15.0`), and clusters via `greedy` (default, galah-style) or `single-linkage`.

## Build & Test

```bash
cargo test --release
cargo build --release
```

## Usage

```bash
magscot-rs consensus --bins b1=binner1.tsv,b2=binner2.tsv --markers markers.json \
  --fasta contigs.fa -o consensus.tsv --min-score 0.5 -t 4

magscot-rs derep --bins-dir bins_dir/ --quality quality.tsv -o derep_clusters.tsv \
  --ani 95.0 --min-af 15.0 -t 4
```

## License

MIT
