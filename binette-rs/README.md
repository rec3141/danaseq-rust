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
| Input | zymo5_syn 4-binner consensus (comebin-rs, maxbin-rs, vamb-rs, lorbin-rs) |
| Size | 7.50 Mb (542 contigs, 36 input bins) |
| Reference | Best input binner by Q5 sum |
| Agreement | Different algorithm |
| Gain in total Q5 | 12.50 |
| Rust wall time | 0.007 s |
| Reported threads | 2 |
| Upstream wall time | No paired timing |

The Binette run timed out after 60.07 s. The +12.50 figure is an increase in the sum of Q5 scores. A separate DAS Tool run took 7.785 s.

[Benchmark record 16 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json#L287)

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
