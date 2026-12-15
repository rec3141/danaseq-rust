# danaseq-rust

A suite of **72 zero-dependency pure-Rust bioinformatics crates** powering metagenomic read QC, mapping, binning, refinement, quality assessment, taxonomic placement, functional annotation, mobile genetic element analysis, metatranscriptomics, and visualization for the `danaSeq` ecosystem.

## Design Principles

- **Zero external Rust dependencies**: Every crate uses Rust `std` only (`edition = "2021"`), with empty `[dependencies]` in all 72 `Cargo.toml` manifests. Native C FFI is limited to three standard system libraries: `libz` (streaming gzip across I/O crates), `libdeflate` (`samtools-rs`), and `libsqlite3` (`live-db-rs`).
- **Single-binary modularity**: Each tool compiles to an independent release binary and communicates with companion tools via standard files and subprocess invocation—no monolithic linking or runtime interpreter overhead.
- **Runtime databases vs. compact built-in catalogs**: Large full-scale third-party HMM, protein, taxonomy, and marker databases (CheckM1 HMMs, CheckM2 models/DIAMOND DB, full GTDB releases, KOfam HMMs, KEGG module definitions & pathway->KO maps, BUSCO/EukODB HMMs, CheckV/geNomad HMMs, full AMRFinderPlus/CARD/VFDB/dbCAN catalogs) are supplied separately at runtime (see [Runtime Database Setup](#runtime-database-setup)). Compact built-in screening catalogs, motifs, and locally trained model weights embedded in specific crates are itemized with exact provenance and redistribution notices in [Embedded Assets, Provenance & Redistribution Notices](#embedded-assets-provenance--redistribution-notices).
- **Honest maturity boundaries**: 68 crates are **Production**, 1 (`vamb-tax-rs`) is **Optional**, and 3 de novo assembler prototypes (`dbg-asm-rs`, `lr-asm-rs`, `myloasm-rs`) are explicitly marked **Experimental**—upstream **MEGAHIT**, **metaFlye**, and **metaMDBG** remain recommended for production metagenomic assembly. See [CRATES.md](CRATES.md) for all 72 manifests.

## Architecture Overview

Choose a tool for its algorithm, supported commands, exclusions, original software citation and benchmark results. The [crate inventory](CRATES.md) also lists licenses and runtime data.

| Workflow Stage | Key Crates |
|---|---|
| Read QC & Preprocessing | [`fastprep-rs`](fastprep-rs/README.md), [`fastqc-rs`](fastqc-rs/README.md), [`filtlong-rs`](filtlong-rs/README.md), [`rrna-sort-rs`](rrna-sort-rs/README.md), [`bbduk-rs`](bbtools-rs/bbduk-rs/README.md), [`bbnorm-rs`](bbtools-rs/bbnorm-rs/README.md), [`bbmask-repair-rs`](bbtools-rs/bbmask-repair-rs/README.md), [`dedupe-rs`](bbtools-rs/dedupe-rs/README.md), [`bbkmer-rs`](bbtools-rs/bbkmer-rs/README.md), [`seqkit-rs`](seqkit-rs/README.md) |
| Mapping, BAM I/O & Coverage | [`strobe-rs`](strobe-rs/README.md), [`lr-map-rs`](lr-map-rs/README.md), [`bbmap-rs`](bbtools-rs/bbmap-rs/README.md), [`bbsplit-rs`](bbtools-rs/bbsplit-rs/README.md), [`bbvar-rs`](bbtools-rs/bbvar-rs/README.md), [`samtools-rs`](samtools-rs/README.md), [`covdepth-rs`](covdepth-rs/README.md), [`skani-coverm-rs`](skani-coverm-rs/README.md) |
| Assembly Inspection & Polishing | [`quast-rs`](quast-rs/README.md), [`bandage-rs`](bandage-rs/README.md), [`graph-close-rs`](graph-close-rs/README.md), [`lr-polish-rs`](lr-polish-rs/README.md), [`hyb-asm-rs`](hyb-asm-rs/README.md) *(Experimental prototypes: [`dbg-asm-rs`](dbg-asm-rs/README.md), [`lr-asm-rs`](lr-asm-rs/README.md), [`myloasm-rs`](myloasm-rs/README.md))* |
| Prokaryotic & Eukaryotic Binning | [`metabat-rs`](metabat-rs/README.md), [`maxbin-rs`](maxbin-rs/README.md), [`semibin-rs`](semibin-rs/README.md), [`comebin-rs`](comebin-rs/README.md), [`vamb-rs`](vamb-rs/README.md), [`vamb-tax-rs`](vamb-tax-rs/README.md) *(Optional)*, [`lorbin-rs`](lorbin-rs/README.md), [`eukscreen-rs`](eukscreen-rs/README.md), [`nclb-euk-rs`](nclb-euk-rs/README.md), [`nclb-peel-rs`](nclb-peel-rs/README.md), [`magscot-rs`](magscot-rs/README.md), [`binette-rs`](binette-rs/README.md) |
| Gene Calling & Quality Assessment | [`orfcall-rs`](orfcall-rs/README.md) *(GPL-3.0-only)*, [`hmmscan-rs`](hmmscan-rs/README.md), [`protalign-rs`](protalign-rs/README.md), [`checkm-rs`](checkm-rs/README.md), [`checkm2-rs`](checkm2-rs/README.md), [`busco-euk-rs`](busco-euk-rs/README.md), [`metaeuk-rs`](metaeuk-rs/README.md) |
| Taxonomy, Phylogeny & Pangenomics | [`gtdb-place-rs`](gtdb-place-rs/README.md), [`taxkmer-rs`](taxkmer-rs/README.md), [`quickclade-rs`](quickclade-rs/README.md), [`sketch-rs`](bbtools-rs/sketch-rs/README.md), [`msa-rs`](msa-rs/README.md), [`phylotree-rs`](phylotree-rs/README.md), [`linclust-rs`](linclust-rs/README.md), [`pangenome-rs`](pangenome-rs/README.md), [`snv-phase-rs`](snv-phase-rs/README.md) |
| Function, MGEs & Metatranscriptomics | [`bakta-annot-rs`](bakta-annot-rs/README.md), [`kofam-emapper-rs`](kofam-emapper-rs/README.md), [`keggpath-rs`](keggpath-rs/README.md), [`amr-scan-rs`](amr-scan-rs/README.md), [`bgc-defense-rs`](bgc-defense-rs/README.md), [`mge-scan-rs`](mge-scan-rs/README.md), [`plasmid-link-rs`](plasmid-link-rs/README.md), [`salmon-rs`](salmon-rs/README.md), [`featcount-rs`](featcount-rs/README.md), [`diffexpr-rs`](diffexpr-rs/README.md) |
| Ecology, Reporting & Orchestration | [`ecodiv-rs`](ecodiv-rs/README.md), [`bcftools-rs`](bcftools-rs/README.md), [`bedtools-rs`](bedtools-rs/README.md), [`fastsne-rs`](fastsne-rs/README.md), [`vizprep-rs`](vizprep-rs/README.md), [`multiqc-rs`](multiqc-rs/README.md), [`live-db-rs`](live-db-rs/README.md), [`danaseq-rs`](danaseq-rs/README.md) |

### Reading the benchmarks

The [72-tool report for `410a575`](https://github.com/Cryomics-Lab/reports-danaseq-rust/blob/aa4f295f7362dad4756bae00bca4ff5b4129883e/results/parity_all72_410a575.json) records 50 paired timings. Each page identifies the input, thread count, comparator and metric. A ratio above 1 means Rust took less wall time on that workload. Where an upstream run was unavailable, the page identifies the available evidence, such as known labels or an independent calculation.

“Exact” applies only to the measured result. For example, [Bandage](bandage-rs/README.md) matched graph counts, while its drawing layout was outside the comparison. The [short-read assembler](dbg-asm-rs/README.md) cites MEGAHIT as a design reference and reports a separate comparison against SPAdes. Option lists highlight supported switches and important omissions. Run the binary with `--help` for syntax and defaults.

## Dependency comparison

![Upstream vs Rust dependency overview](docs/deps/overview.svg)

Across the **66 crates** with standalone upstream counterparts, installed upstream closures carry a median of **69 transitive packages** (range **0–222**, heaviest: `BUSCO 6.1.0`), and the full **22-environment Nextflow + conda danaSeq stack** spans **758 unique packages** (19.6 GB unique footprint). Every crate in `danaseq-rust` compiles with **0 external crates.io dependencies** and **0 runtime interpreters** (71.8 MB combined across all 72 release binaries; per-crate graphs are embedded in each crate's `README.md` and summarized in [deps_summary.json](docs/deps/deps_summary.json)).

## Building from Source

### Prerequisites

- Rust toolchain (`rustc` / `cargo`, 1.83+ recommended)
- System libraries: `zlib` (`zlib1g-dev`), `libdeflate` (`libdeflate-dev`, for `samtools-rs`), and `libsqlite3` (`libsqlite3-dev`, for `live-db-rs`)

### Build a Single Crate

```bash
cd metabat-rs
cargo build --release
cargo test --release
```

### Build All Production Crates & Install Drop-In Shims

```bash
# Build every production & optional crate (69 crates; excludes the 3 experimental prototypes)
for manifest in $(find . -maxdepth 3 -name Cargo.toml \
    ! -path './dbg-asm-rs/*' ! -path './lr-asm-rs/*' ! -path './myloasm-rs/*' | sort); do
  cargo build --release --manifest-path "$manifest"
done

# Verify installed binaries and create drop-in compatibility shims in ./bin
./danaseq-rs/target/release/danaseq-rs doctor --root .
./danaseq-rs/target/release/danaseq-rs install-shims --root . --bin-dir ./bin
export PATH="$(pwd)/bin:$PATH"
```

`danaseq-rs doctor` supports both the source workspace layout (`<root>/<crate>/target/release/<crate>`) and flat binary directories (`DANASEQ_BIN_DIR`, `--root /opt/danaseq-rust/bin`, sibling binaries, or `PATH`).

## Runtime Database Setup

Use [download-databases.sh](download-databases.sh) on the host. This [danaSeq port](https://github.com/rec3141/danaSeq/blob/27aecf047377de14ad186b2f99eb93413fc0ad7f/download-databases.sh) prepares the reference files used by the Rust tools. Run it without arguments to choose databases interactively, or combine flags for a repeatable setup.

```bash
./download-databases.sh --list
db="$PWD/databases"
./download-databases.sh --db_dir "$db" --checkm --kofam --dry-run
./download-databases.sh --db_dir "$db" --checkm --kofam
./download-databases.sh --db_dir "$db" --checkm --kofam --check
source <(./download-databases.sh --db_dir "$db" --env)
```

- **Storage.** The default is `databases/` beside the script. Use `--db_dir` to reuse a danaSeq store. The installer skips ready layouts and refuses to overwrite incomplete ones. It can add the 207-marker file to an existing CheckM collection. `--check` checks required files offline. Only the CheckM download has a pinned SHA-256. Set `CHECKM_ARCHIVE` to reuse a local copy of `checkm_data_2015_01_16.tar.gz` with the same verification.
- **Requirements.** Use Bash, curl, tar, gzip, standard Unix utilities and `sha256sum` or `shasum`. The CheckM2, CheckV and geNomad options call their upstream downloaders. Put those commands ahead of the Rust shims on `PATH` or set `DANASEQ_ENV_DIR` to the parent of `dana-mag-quality/`. **`--all` includes GTDB r232**, which alone needs about 61 GB for the archive plus 98 GB for extraction.
- **Using the results.** `--env` prints Bash exports for available data. [danaSeq](danaseq-rs/README.md), [CheckM2](checkm2-rs/README.md) and [BUSCO](busco-euk-rs/README.md) read their respective settings directly. The other paths are shell conveniences for explicit CLI arguments. See [GTDB indexing](gtdb-place-rs/README.md), [KOfam](kofam-emapper-rs/README.md), [rRNA indexing](rrna-sort-rs/README.md) and [MetaEuk](metaeuk-rs/README.md).
- **Separate inputs.** `--busco-hmms PATH` builds an EukODB from local profiles. CheckM2 models come from its software package. Supply licensed [KEGG files](keggpath-rs/README.md), eggNOG FASTA and annotations, and custom catalogs separately. The script covers eight downloads for this suite and omits pipeline-only installers.

## Container Usage

A multi-stage [Dockerfile](Dockerfile) builds all 69 production and optional binaries into `/opt/danaseq-rust/bin` on `debian:bookworm-slim` (with strict fail-fast completeness verification), sets `DANASEQ_BIN_DIR=/opt/danaseq-rust/bin`, and installs all license and notice documents in `/usr/share/doc/danaseq-rust/`, with zero bundled third-party databases or credentials.

```bash
# Build locally
docker build -t danaseq-rust:local .

# Verify all 69 packaged executables via danaseq-rs doctor
docker run --rm danaseq-rust:local danaseq-rs doctor

# Run a tool with host data and reference DBs mounted read-only
docker run --rm \
  -v /path/to/work:/work \
  -v "$db:/refdbs:ro" \
  -e DANASEQ_HMM_DB=/refdbs/checkm_data/domain_207.hmm \
  -w /work \
  danaseq-rust:local danaseq-rs --help
```

Prebuilt images target `ghcr.io/rec3141/danaseq-rust`; publishing to `ghcr.io/rec3141/danaseq-rust` occurs after image content review.

## Licensing

- **Repository root & 71 crates**: Licensed under the **MIT License** ([LICENSE](LICENSE), `Copyright (c) 2026 Cryomics Lab`). Three crates retain their original per-crate MIT `LICENSE` files crediting `danaSeq contributors`: [comebin-rs/LICENSE](comebin-rs/LICENSE), [metabat-rs/LICENSE](metabat-rs/LICENSE), and [semibin-rs/LICENSE](semibin-rs/LICENSE).
- **`orfcall-rs`**: Licensed under **GPL-3.0-only** ([orfcall-rs/LICENSE](orfcall-rs/LICENSE)). It is a standalone pure-Rust port of Prodigal 2.6.3 (Copyright (C) 2007-2016 University of Tennessee / UT-Battelle) and embeds Prodigal 2.6.3 metagenomic training models (`orfcall-rs/data/prodigal_meta50.bin.gz`). MIT crates never statically link `orfcall-rs`; they invoke it only as a separate external executable.

## Embedded Assets, Provenance & Redistribution Notices

Several crates embed compact reference motifs, catalogs, or locally trained weights directly in source or crate resources. Their provenance, scope, and redistribution terms are listed below:

1. **GTDB r232 Domain Signature Data (`gtdb-place-rs/src/domain.rs`) — Separate CC BY-SA 4.0 Redistribution Notice**:
   - Embeds 280 domain-discriminating 6-mer amino-acid motif signatures (`160` `BAC120_MOTIFS` for Bacteria and `120` `AR53_MOTIFS` for Archaea) derived from **GTDB r232** reference alignments (Genome Taxonomy Database, Parks et al., https://gtdb.ecogenomic.org/).
   - **Redistribution terms**: GTDB r232 is licensed under **CC BY-SA 4.0** (https://creativecommons.org/licenses/by-sa/4.0/). These derived signature tables are redistributed separately from MIT source code under **CC BY-SA 4.0** attribution and share-alike terms. Full GTDB reference genomes and taxonomy packages are not bundled and must be supplied at runtime.
2. **Built-in AMR Reference Catalog (`amr-scan-rs/src/builtin_amr.rs`)**:
   - Embeds a compact screening catalog of 22 curated AMR homolog proteins (NCBI RefSeq `WP_*` / GenBank `CAC41008.1`, e.g., `blaTEM-1`, `blaCTX-M-15`, `blaNDM-1`, `blaOXA-48`, `blaKPC-2`, `mexB`, `acrA`, `acrB`), 4 wild-type point-mutation reference proteins (`gyrA`, `parC`, `rpoB`, `rpsL`) with canonical resistance mutation rules, and a 61-nt *E. coli* 23S rRNA domain V anchor (`NC_004431.1@23S`).
   - **Scope & redistribution**: Derived from public NCBI RefSeq / AMRFinderPlus reference records (U.S. Government Public Domain / public INSDC sequence records). Intended for lightweight out-of-the-box triage; full AMRFinderPlus, CARD, VFDB, and dbCAN databases are user-supplied at runtime.
3. **BBMap Adapter, Artifact & Spike-In Resources (`bbtools-rs/bbduk-rs/resources/*`)**:
   - Includes `adapters.fa`, `sequencing_artifacts.fa.gz`, `lambda.fa.gz`, `phix174_ill.ref.fa.gz`, `truseq.fa.gz`, `truseq_rna.fa.gz`, `nextera.fa.gz`, and `polyA.fa.gz` distributed under **LBNL BSD-3-Clause-LBNL** ([bbtools-rs/bbduk-rs/resources/LICENSE.bbmap](bbtools-rs/bbduk-rs/resources/LICENSE.bbmap) retained).
4. **Built-in PhiX174 & Adapter Sequences (`fastprep-rs/src/builtins.rs`)**:
   - Embeds the Coliphage phiX174 genome (`NC_001422.1`, 5,386 bp, public INSDC/RefSeq record) and standard Illumina adapter oligos for built-in trimming/filtering.
5. **Eukaryotic Screener Weights (`eukscreen-rs/src/default_model.rs`)**:
   - Locally trained GBDT + MLP classifier weights **trained on CAMI III toy/short** (fASV fungi: 8,158 contigs across 20 taxa vs. ASV prokaryotes: 10,890 contigs across 214 taxa, >= 3 kb, taxon-balanced; zero third-party model weights).
6. **Prodigal Metagenomic Models (`orfcall-rs/data/prodigal_meta50.bin.gz`)**:
   - Prodigal 2.6.3 metagenomic training models distributed under **GPL-3.0-only** ([orfcall-rs/LICENSE](orfcall-rs/LICENSE)).
7. **CheckM1 Marker Accession Lists (`danaseq-rs/data/marker_sets.json`, `nclb-peel-rs/src/default_marker_sets.json`)**:
   - 6.4 KB Pfam/TIGRFAM single-copy marker accession-ID lists from CheckM1 (Parks et al. 2015, GPL-3.0); contain accession IDs only and zero HMM profile weights.
8. **Rfam Conserved rRNA Motifs (`bakta-annot-rs/src/rrna_motifs.rs`, `rrna-sort-rs/src/motifs.rs`)**:
   - Quantized conserved rRNA motif PWMs derived from Rfam (**CC0 1.0 Public Domain**).
9. **KEGG-Decoder Function & Pathway Panels (`keggpath-rs/src/kegg_db.rs`, `kofam-emapper-rs/src/kegg_decoder_db.rs`)**:
   - Built-in biogeochemical function/pathway rule panels derived from MIT-licensed **KEGG-Decoder** (Graham et al. 2018, https://github.com/bjtully/BioData/tree/master/KEGGDecoder, MIT License).
   - KEGG database module definitions and KEGG pathway->KO mappings are **not** bundled; supply user-downloaded KEGG files at runtime via `--modules` / `KEGG_MODULES_PATH` and `--pathway-map` / `KEGG_PATHWAYS_PATH`.

See [CRATES.md](CRATES.md) for per-crate upstream attribution, licenses, embedded data, and runtime database details across all 72 manifests.
