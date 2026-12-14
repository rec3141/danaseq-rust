# nclb-peel-rs

Zero-dependency pure-Rust deterministic chimera peeling, stealth-tail purification, and orphan contig rescue engine (NCLB v4.6 algorithm).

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
