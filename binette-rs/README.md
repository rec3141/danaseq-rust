# binette-rs

Fast, zero-dependency pure-Rust Binette-inspired cross-binner set-operation bin synthesizer and CheckM1 `Q5 = C - 5*X` incremental-subtraction refiner.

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
