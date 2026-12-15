# binette-rs

Binning & Refinement · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs)

## Cross-binner refinement

Builds candidate bins from set operations and ranks them with an observable marker-based quality score. The reported gain compares the result with the best input binner.

## Included options

Contig metadata, marker sets, multiple input assignments and quality thresholds.

**Selected options**  `--contigs-meta`, `--markers`, `--marker-sets`, `--binners`, `--out`, `--min-bp`, `--min-input-bp`, `--min-q5`, `--synth-min-q5`, `--synth-max-contam`, `--min-overlap-bp`, `--min-overlap-jaccard`, `--min-consensus-frac`, `--prefer-smaller-on-tie`, `-t`, `--threads`, `--summary-tsv`

## Excluded options and limits

An internal CheckM2 prediction run or an end-to-end reproduction of Binette’s ranking.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | Real Polar marine metagenome (ERR15799235) 4-binner consensus (comebin-rs, metabat-rs, semibin-rs, vamb-rs) with pre-called proteins |
| Size | 67.0 Mb assembly (152 input bins, 41,886 contig assignments, 27,908 unique binned contigs) |
| Reference | binette 1.2.1 |
| Agreement | Different algorithm / stage scope |
| Shared contig ari | 0.9882 |
| Rust wall time | 0.0814 s (median of 2 warm-cache interleaved replicates) |
| Reported threads | 8 |
| Upstream wall time | 173.3076 s (median of 2 warm-cache interleaved replicates) |
| Speedup | 2129.09x |

Matched 8-thread runs to full completion (binette 1.2.1 with pre-called proteins, CheckM2 DIAMOND DB, and --no-write-fasta-bins) with 1 warm-up pass (binette 167.13 s) followed by 2 interleaved replicates (Rust, Binette, Rust, Binette). Median wall time: binette-rs 0.0814 s (range 0.0777-0.0851 s, 100% deterministic) vs binette 1.2.1 173.3076 s (range 165.9133-180.7020 s; 2,129x speedup on refinement; note binette-rs consumes pre-scanned CheckM1 markers whose hmmscan-rs pass takes ~9.5 s at 4 threads, whereas binette 1.2.1 runs DIAMOND blastp against CheckM2 internally). Output bins: binette-rs 9 bins (4,110 contigs, 16.78 Mb; 2 HQ and 4 MQ+HQ under CheckM2) vs binette 1.2.1 11 bins (8,301 contigs, 24.44 Mb; 2 HQ and 9 MQ+HQ). Shared contigs: 2,060 (12.28 Mb = 73.2% of binette-rs bp), shared-contig ARI=0.9882 (union binned ARI=0.2463). All 4 MQ/HQ binette-rs bins matched 1-to-1 with binette 1.2.1 top bins with bp-Jaccard 0.9406, 0.9439, 0.8889, and 0.8142 (mean 0.8969).

[Benchmark record 16](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/latest/results/parity_all72_410a575.json#L407)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for binette-rs](../docs/deps/binette-rs.svg)

| Metric | Upstream (Binette 1.2.1) | Rust (`binette-rs`) |
| --- | --- | --- |
| Runtime ecosystem | Python, TensorFlow, LightGBM, CUDA, C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 11 packages | 0 external crates.io dependencies |
| Transitive packages | 157 packages (max depth 7) | 0 runtime packages |
| Artifact / footprint | 7.00 GB installed closure | 0.69 MB ELF binary (OS `libc`/`libm`/`libgcc_s` only) |

<details>
<summary>Upstream direct dependencies (11 packages)</summary>

`checkm2`, `diamond`, `networkx`, `numpy`, `pandas`, `pyfastx`, `pyroaring`, `pyrodigal`, `python`, `rich`, `typer`

</details>

## Original software and methods

[Binette, Journal of Open Source Software](https://doi.org/10.21105/joss.06782)

## Algorithm

1. **CheckM1 Marker Scoring (`Q5 = C - 5*X`)**: Evaluates candidate bins using CheckM1 collocated single-copy marker sets (`--marker-sets` JSON and `--markers` JSON/TSV), choosing the best domain (Bacteria/Archaea) and computing completeness `C`, contamination `X`, and `Q5 = C - 5*X`.
2. **Cross-Binner Set-Operation Synthesis**: Builds a cross-binner overlap graph (`--min-overlap-bp`, `--min-overlap-jaccard`) over input bins `>= --min-input-bp` (`50 kb` default) and generates pairwise/group set operations (intersections, clean unions, contamination-reducing differences, multi-binner consensus sets, and bridge sets).
3. **MQ Precision Guard for Synthesized Bins**: Unmodified input bins remain eligible down to `--min-q5` (`20.0` default). Synthesized candidates are gated by `--synth-min-q5` (`50.0` default, or `min_q5` if `--min-q5` is passed without `--synth-min-q5`) and `--synth-max-contam` (`15.0%` default).
4. **Greedy Incremental-Subtraction Dereplication**: Ranks candidates by CheckM1 `Q5` (breaking ties by lower contamination, cross-binner agreement support, and N50). When a bin is selected, its contigs are subtracted from all remaining overlapping candidates, which are incrementally rescored in place before the next selection step.

## Differences from Upstream Binette

`binette-rs` is Binette-inspired rather than a drop-in CheckM2 clone of Python Binette:
- **Scoring model:** Uses observable CheckM1 collocated-marker `Q5 = C - 5*X` scoring (does **not** run CheckM2 or `C - 2*X`).
- **Incremental subtraction:** Subtracts claimed contigs from overlapping candidates and rescores them incrementally (discarding synthetic remnants depleted below 50% of their original bp or `< --min-bp`).
- **Parallelism:** Multi-threaded (`-t/--threads`) deterministic scoring of input bins and candidate cross-binner agreement support.

## Build & Test

```bash
cargo test --release
cargo build --release
```

## Usage

```bash
binette-rs --contigs-meta contigs.fa --markers markers.json --marker-sets marker_sets.json \
  --binners binner1.tsv binner2.tsv binner3.tsv --out refined.tsv -t 4
```

## License

MIT
