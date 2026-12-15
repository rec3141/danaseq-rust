# plasmid-link-rs

Mobile Genetic Elements · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs)

## Host association summaries

Combines existing evidence about contigs and bins into ranked associations. The fixture tests assigned labels. An inferred association alone does not establish host range or transfer.

## Included options

Association reporting, evidence summaries and evaluation of labeled examples.

**Selected options**  `--threads`, `--out`

## Excluded options and limits

Experimental validation of host range, transfer prediction and an independent upstream command with equivalent scores.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | synthetic 4-MAG + 6-MGE multi-channel fixture |
| Size | 4 host MAGs (160 kb), 6 MGEs (47,240 bp), 3 samples |
| Reference | none (custom multi-evidence plasmid/phage host-MAG linker) |
| Agreement | Custom tool / no standalone upstream binary |
| Host link f1 | 1.0000 |
| Rust wall time | 0.0100 s |
| Reported threads | 2 |
| Upstream wall time | No paired timing |
| Speedup | N/A |

Recovered 5/5 true phage/plasmid->MAG links at high confidence (scores 0.9807-0.9981 across CRISPR, k-mer, GFA, co-abundance, TNF channels); negative control unlinked_X emitted only low-confidence TNF fallback (0.3900), yielding 100% precision and recall at high/medium confidence.

[Benchmark record 57](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/latest/results/parity_all72_410a575.json#L1479)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for plasmid-link-rs](../docs/deps/plasmid-link-rs.svg)

| Metric | Upstream | Rust (`plasmid-link-rs`) |
| --- | --- | --- |
| Runtime ecosystem | Custom danaSeq tool (no standalone upstream binary) | Pure Rust 2021 (`std` only) |
| Direct dependencies | — | 0 external crates.io dependencies |
| Transitive packages | — | 0 runtime packages |
| Artifact / footprint | — | 0.98 MB ELF binary (`libz.so.1`) |

## Original software and methods

[Cryomics Lab, danaSeq workflow and source](https://github.com/rec3141/danaSeq)
