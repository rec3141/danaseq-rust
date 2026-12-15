# eukscreen-rs

Eukaryotic Screening · **Production** · [All tools](../CRATES.md) · [Build instructions](../README.md#building-from-source) · [CLI source](src/main.rs)

## Eukaryotic and organelle screening

Combines locally trained tree and neural models to label contigs. The evaluation uses externally assigned labels because neither original classifier ran successfully in the test environment.

## Included options

Built-in and custom models, training labels, depth input and split FASTA output.

**Selected options**  `--train`, `--labels`, `--model-out`, `--input`, `--output`, `--min-len`, `--threads`, `--model`, `--depths`, `--split-fasta`, `--euk-threshold`, `--no-structure-gate`, `--emit-rust`, `--cv-folds`, `--seed`

<details>
<summary>Additional command-line options</summary>

**Options**  `-i`, `-o`, `-m`, `-t`

</details>

## Excluded options and limits

Loading Tiara weights or Whokaryote’s serialized scikit-learn model and exact reproduction of their class probabilities.

## Timing and parity

| Measurement | Result |
| --- | --- |
| Input | CAMI III gut Kraken2-labeled contigs >= 3 kb (500 Eukaryota + 500 Bacteria/Archaea) |
| Size | 1,000 contigs >= 3 kb |
| Reference | Kraken2 labels |
| Agreement | Different algorithm |
| F1 score | 0.9860 |
| Rust wall time | 0.47 s |
| Reported threads | 2 |
| Upstream wall time | No paired timing |

The test used 1,000 Kraken2-labeled contigs. Whokaryote could not load its model, and Tiara was unavailable.

[Benchmark record 26 at `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json#L467)

## Dependencies: upstream vs Rust

![Upstream vs Rust dependency graph for eukscreen-rs](../docs/deps/eukscreen-rs.svg)

| Metric | Upstream (Tiara + Whokaryote 1.0.2 + 1.1.2) | Rust (`eukscreen-rs`) |
| --- | --- | --- |
| Runtime ecosystem | Python, PyTorch, C/C++ | Pure Rust 2021 (`std` only) |
| Direct dependencies | 9 packages | 0 external crates.io dependencies |
| Transitive packages | 74 packages (max depth 6) | 0 runtime packages |
| Artifact / footprint | 2.05 GB installed closure | 1.05 MB ELF binary (OS `libc`/`libm`/`libgcc_s` only) |

<details>
<summary>Upstream direct dependencies (9 packages)</summary>

`biopython`, `joblib`, `numba`, `numpy`, `pandas`, `pytorch`, `scikit-learn`, `skorch`, `tqdm`

</details>

## Original software and methods

[Karlicki et al., Tiara](https://doi.org/10.1093/bioinformatics/btab672) · [Pronk and Medema, Whokaryote](https://doi.org/10.1099/mgen.0.000823)

## Algorithm

For each contig (`>= --min-len`, default `3000` bp), `eukscreen-rs` extracts 218 strand-invariant, length-invariant features in parallel:

- **Prokaryotic 6-frame gene structure (31 features, Whokaryote signals):** weighted interval scheduling of non-overlapping ORFs (`>= 300 bp`, `<= 60 bp` operon overlap) with bacterial Shine-Dalgarno RBS scoring (`-18..-4 bp`), Kozak ATG context, alternate starts (`GTG`/`TTG`), multi-threshold coding density (`300/450/600/900 bp`), ORF length statistics, intergenic distance distribution (`mean`, `std`, `Q1`, `median`, `Q3`), same-strand ratio, operon gap fraction, stop-codon density and 3-frame asymmetry, codon-position GC skew (`GC1/GC2/GC3`), lag-3 autocorrelation, and 1/3-frequency DFT periodicity power.
- **Sequence composition & complexity (187 features, Tiara signals):** GC content, strand-invariant GC/AT skew, 3-mer & 4-mer Shannon entropy, homopolymer (`>= 5` and `>= 7 bp`) and dinucleotide tandem-repeat density, local 1 kb GC heterogeneity, 10 canonical dinucleotide O/E ratios (including CpG O/E), 32 canonical 3-mer frequencies, and 136 canonical 4-mer frequencies.
- **Hybrid Ensemble Classifier:** combines a biome-invariant histogram GBDT trained on the 50 universal structure/complexity/dinucleotide features with an L2-regularized 2-layer SiLU MLP (`218 -> 48 -> 24 -> 1`) trained with AdamW and k-mer feature dropout, plus a biophysical organelle detector (AT-richness, 4-mer entropy, code-11 coding disruption, and optional `--depths` copy-number boost).

Default baked-in weights are trained on CAMI III (`fASV` fungi vs `ASV` prokaryotes) using taxon-balanced weighting and validated with 5-fold taxon-disjoint GroupKFold CV.

## Usage

```bash
# Screen assembly with built-in CAMI III weights (Tiara-compatible TSV)
eukscreen-rs -i assembly.fasta -o eukscreen.tsv --threads 4 --min-len 3000

# Screen with MetaBAT2 depth table and split into prok.fa + euk_org.fa
eukscreen-rs -i assembly.fasta -o eukscreen.tsv \
  --depths depths.txt --split-fasta split_out/ --threads 4

# Train a custom model with GroupKFold CV
eukscreen-rs --train -i train.fa.gz --labels labels.tsv \
  --model-out model.json --cv-folds 5 --threads 4
```

## Output TSV

`sequence_id	class_fst_stage	prob_prok	prob_euk	prob_org	coding_density	mean_orf_bp	gc	rbs_frac	operon_frac	prok_structure_score`

`class_fst_stage` emits `prokarya`, `eukarya`, `organelle`, or `unknown` (for N-dominated/uninformative contigs) for direct compatibility with `danaSeq/mag_analysis/modules/eukaryotic.nf`.
