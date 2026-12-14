# orfcall-rs

Zero-dependency pure-Rust metagenomic prokaryotic gene caller with Prodigal 2.6.3 metagenomic parity and native multi-genetic-code (`11`, `4`, `15`, `25`, `111`, `--auto-code`) support.

## Caller Backends

`orfcall-rs` includes two calling engines:

- **Prodigal-meta-exact 50-model caller** (default):
  - Used for default `-g 11`, `-g 4`, and `--auto-code` on contigs assigned genetic code `11` or `4`.
  - Runs the 50 precomputed Prodigal 2.6.3 metagenomic models (`data/prodigal_meta50.bin.gz`) for exact coordinate and protein parity with `prodigal -p meta`.
- **Custom DP/EM caller** (experimental/beta):
  - Used for non-Prodigal genetic codes (`-g 15`, `-g 25`, `-g 111`), for contigs assigned recoded tables (`15`/`111`) under `--auto-code`, and for all codes when `--fast` is passed.
  - Uses a 6-frame Viterbi DP with optional unsupervised assembly EM dicodon refinement (`--no-em` disables EM). Note that this engine is experimental/beta on very low-GC genomes compared to the Prodigal-meta-exact caller.

## Usage

```bash
# Default metagenomic gene calling (Prodigal-meta-exact, code 11)
orfcall-rs -i contigs.fa.gz -a proteins.faa -d genes.fna -o genes.gff3 -t 4

# Genetic code 4 (Prodigal-meta-exact table-4 models)
orfcall-rs -i contigs.fa -g 4 -a proteins.faa -o genes.gff3

# Automatic per-contig genetic code detection (11/4/15/111)
# Code 11/4 contigs use Prodigal-meta-exact; code 15/111 contigs use custom DP/EM
orfcall-rs -i contigs.fa --auto-code -a proteins.faa -o genes.gff3

# Experimental custom DP/EM caller (e.g. recoded tables or --fast)
orfcall-rs -i contigs.fa -g 15 -a proteins.faa -o genes.gff3
orfcall-rs -i contigs.fa --fast -a proteins.faa -o genes.gff3
```

## Outputs

- `-a, --proteins <FILE>`: Prodigal-compatible protein FASTA (`.faa`).
- `-d, --nucleotides <FILE>`: Gene nucleotide FASTA (`.fna`).
- `-o, --gff <FILE>`: Prodigal-compatible GFF3 (`.gff3`), including `# Sequence Data` and `# Model Data` headers (`gc_cont`, `transl_table`, `uses_sd`).
