# nclb-peel-rs

Binning & Refinement · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs)

## Contig refinement and rescue

Applies deterministic marker, composition and coverage checks to existing assignments. The measured change is contamination reduction within a fixture. It is not an upstream agreement score.

## Included options

Initial bins, depth or feature tables, optional marker sets and taxonomy, refined assignments and FASTA export.

**Selected options**  `--fasta`, `--depths`, `--features`, `--markers`, `--bins`, `--tblout`, `--marker-sets`, `--taxonomy`, `--output`, `--bins-dir`, `--min-bin-bp`, `--report`, `--mode`, `--threads`, `--seed`, `--min-len`, `--min-contam`, `--max-rounds`, `--tblout-evalue`, `--no-unseeded`

<details>
<summary>Additional command-line options</summary>

**Options**  `-o`, `--no-stealth`

</details>

## Excluded options and limits

De novo assembly, a general-purpose initial binner and automatic generation of every external evidence table.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | Synthetic chimera (binette_rs_0001 + binette_rs_0002) + clean control (binette_rs_0003) |
| Size | 839 contigs (8.31 Mbp, 2 input bins) |
| Reference | Contamination before refinement |
| Agreement | Custom task or no direct upstream run |
| Fraction of contamination removed | 0.9425 |
| Rust wall time | 0.03 s |
| Reported threads | 2 |
| Upstream wall time | No paired timing |

This is the fraction of contamination removed in a controlled test. It is not the fraction of assignments matching another binner.

[Benchmark record 53 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json#L953)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for nclb-peel-rs](../docs/deps/nclb-peel-rs.svg)

| Metric | Upstream | Rust (`nclb-peel-rs`) |
| --- | --- | --- |
| Runtime ecosystem | Custom danaSeq tool (no standalone upstream binary) | Pure Rust 2021 (`std` only) |
| Direct dependencies | — | 0 external crates.io dependencies |
| Transitive packages | — | 0 runtime packages |
| Artifact / footprint | — | 1.16 MB ELF binary (OS `libc`/`libm`/`libgcc_s` only) |

## Original software and methods

[NCLB project, original implementation](https://github.com/rec3141/nclb) · [Cryomics Lab, danaSeq workflow and source](https://github.com/rec3141/danaSeq)

## Algorithm & Thresholds

1. **Chimera Peeling (`--mode peel` or `full`)**:
   - Targets parent bins with `total_bp >= max(--min-bin-bp, 400000)` and CheckM1 contamination `>= --min-contam` (`15.0%` default) for up to `--max-rounds` (`6` default) recursive rounds.
   - Evaluates candidate splits via single-mega-contig isolation, anchor Voronoi EM, and optional KMeans++ fallback (`--no-unseeded` disables KMeans++).
   - Accepted peeled daughter bins must satisfy:
     - `total_bp >= --min-bin-bp` (`200000` bp default)
     - CheckM1 `completeness >= 50.0%` and `contamination <= 5.0%`
     - Mean pairwise TNF cosine coherence `>= 0.93`
     - Mean coverage correlation `>= 0.80` (when multiple depth samples are supplied)
     - Physical separation in TNF/depth space from the remainder
2. **Stealth-Tail Purification (`--no-stealth` to disable)**: Removes extreme TNF/coverage outlier tails from bins without breaking clean fragmented genomes.
3. **Full-Mode Rescue (`--mode full`, default)**: Adds host/eukaryotic cleaning (when `--taxonomy` is provided), mega-contig rescue, and high-depth MQ orphan rescue.

## Output Semantics (`-o` vs `--bins-dir`)

- **`-o, --output <FILE>`** writes the complete refined `contig\tbin` TSV for **all** remaining active bins in the workspace (including bins smaller than `--min-bin-bp`).
- **`--bins-dir <DIR>`** (requires `--fasta`) writes per-bin FASTA files **only** for bins with `total_bp >= --min-bin-bp`.
- **Pass-through contigs** (contigs shorter than `--min-len` or absent from the indexed feature table) follow merged bins to their target bin ID, remain attached to unmodified bins, and are dropped if their parent bin is split or removed (never emitted under stale/deleted bin IDs).

## Build & Test

```bash
cargo test --release
cargo build --release
```

## Usage

```bash
nclb-peel-rs --fasta assembly.fa --depths depths.txt --markers markers.json \
  --bins input_bins.tsv -o refined_bins.tsv --bins-dir refined_bins_fa/ --threads 4
```

## License

MIT
