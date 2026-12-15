# eukscreen-rs

Zero-dependency pure-Rust eukaryotic and organelle contig screener designed as a drop-in replacement for `danaSeq`'s Tiara + Whokaryote pipeline.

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
