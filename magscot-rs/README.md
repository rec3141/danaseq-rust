# magscot-rs

Binning & Refinement · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs)

## Consensus bins and dereplication

Scores candidate merges with marker evidence. A separate dereplication command estimates nucleotide similarity from containment sketches. The consensus benchmark does not validate the dereplication stage.

## Included options

**Commands**  `consensus`, `derep`

| Command | Selected options |
| --- | --- |
| `consensus` | `--bins`, `--markers`, `--fasta`, `-o`, `--contigs-meta`, `--output`, `--marker-sets`, `--max-evalue`, `--bins-dir`, `--summary`, `--score-weight-c`, `--score-weight-x` |
| `derep` | `--bins-dir`, `--quality`, `-o`, `--output`, `--reps-dir`, `--ani`, `--min-af`, `--min-completeness`, `--max-contamination`, `--min-size-bp`, `--kmer`, `--scale` |

<details>
<summary>Additional command-line options</summary>

**consensus**  `--q5`, `--min-score`, `-t`, `--threads`, `--max-contamination`, `--min-size-bp`, `--min-input-bp`, `--min-markers`, `--min-sharing`, `--max-iterations`, `--refine`, `--prefix`, `-c`

**derep**  `--cluster-mode`, `-t`, `--threads`

</details>

## Excluded options and limits

The full dRep comparison pipeline, all-vs-all alignment of every genome pair and automatic marker discovery.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | Polar ERR10878205 4-binner consensus (metabat, semibin, vamb-rs, maxbin-rs) |
| Size | 27.21 Mb (16,905 contigs >= 1 kb; 36 input bins, 6,688 contig-to-bin assignments, 1,059 GTDBtk rel207 HMM hits) |
| Reference | MAGScoT (danaSeq magscot.py) |
| Agreement | High agreement on the reported metric |
| Ari vs upstream | 0.9754 |
| Rust wall time | 0.0210 s (median of 3 warm-cache interleaved replicates) |
| Reported threads | 4 |
| Upstream wall time | 0.4264 s (median of 3 warm-cache interleaved replicates) |
| Speedup | 20.3x |

Kept as-is: shared-contig ARI is 1.0000 (3,073/3,073 exact) and the 79-contig iteration-2 merge difference improves bin 1 biological quality (+3 unique SCGs, 0 duplicate SCGs).

[Benchmark record 44](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/latest/results/parity_all72_410a575.json#L1148)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for magscot-rs](../docs/deps/magscot-rs.svg)

| Metric | Upstream (MAGScoT 1.0) | Rust (`magscot-rs`) |
| --- | --- | --- |
| Runtime ecosystem | Python, C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 4 packages | 0 external crates.io dependencies |
| Transitive packages | 56 packages (max depth 8) | 0 runtime packages |
| Artifact / footprint | 1.26 GB installed closure | 0.83 MB ELF binary (OS `libc`/`libm`/`libgcc_s` only) |

<details>
<summary>Upstream direct dependencies (4 packages)</summary>

`hmmer`, `pandas`, `prodigal`, `python`

</details>

## Original software and methods

[MAGScoT (2022)](https://doi.org/10.1093/bioinformatics/btac694) · [Olm et al., dRep (2017)](https://doi.org/10.1038/ismej.2017.126)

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
