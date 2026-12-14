# danaseq-rust

A suite of **72 zero-dependency pure-Rust bioinformatics crates** powering metagenomic read QC, mapping, binning, refinement, quality assessment, taxonomic placement, functional annotation, mobile genetic element analysis, metatranscriptomics, and visualization for the `danaSeq` ecosystem.

## Design Principles

- **Zero external Rust dependencies**: Every crate uses Rust `std` only (`edition = "2021"`), with empty `[dependencies]` in all 72 `Cargo.toml` manifests. Native C FFI is limited to three standard system libraries: `libz` (streaming gzip across I/O crates), `libdeflate` (`samtools-rs`), and `libsqlite3` (`live-db-rs`).
- **Single-binary modularity**: Each tool compiles to an independent release binary and communicates with companion tools via standard files and subprocess invocation—no monolithic linking or runtime interpreter overhead.
- **Runtime databases vs. compact built-in catalogs**: Large full-scale third-party HMM, protein, taxonomy, and marker databases (CheckM1 HMMs, CheckM2 models/DIAMOND DB, full GTDB releases, KOfam HMMs, KEGG module definitions & pathway->KO maps, BUSCO/EukODB HMMs, CheckV/geNomad HMMs, full AMRFinderPlus/CARD/VFDB/dbCAN catalogs) are supplied separately at runtime (see [Runtime Database Setup](#runtime-database-setup)). Compact built-in screening catalogs, motifs, and locally trained model weights embedded in specific crates are itemized with exact provenance and redistribution notices in [Embedded Assets, Provenance & Redistribution Notices](#embedded-assets-provenance--redistribution-notices).
- **Honest maturity boundaries**: 68 crates are **Production**, 1 (`vamb-tax-rs`) is **Optional**, and 3 de novo assembler prototypes (`dbg-asm-rs`, `lr-asm-rs`, `myloasm-rs`) are explicitly marked **Experimental**—upstream **MEGAHIT**, **metaFlye**, and **metaMDBG** remain recommended for production metagenomic assembly. See [CRATES.md](CRATES.md) for all 72 manifests.

## Architecture Overview

| Workflow Stage | Key Crates |
|---|---|
| Read QC & Preprocessing | `fastprep-rs`, `fastqc-rs`, `filtlong-rs`, `rrna-sort-rs`, `bbtools-rs/{bbduk-rs,bbnorm-rs,bbmask-repair-rs,dedupe-rs,bbkmer-rs}`, `seqkit-rs` |
| Mapping, BAM I/O & Coverage | `strobe-rs`, `lr-map-rs`, `bbtools-rs/{bbmap-rs,bbsplit-rs,bbvar-rs}`, `samtools-rs`, `covdepth-rs`, `skani-coverm-rs` |
| Assembly Inspection & Polishing | `quast-rs`, `bandage-rs`, `graph-close-rs`, `lr-polish-rs`, `hyb-asm-rs` *(Experimental prototypes: `dbg-asm-rs`, `lr-asm-rs`, `myloasm-rs`)* |
| Prokaryotic & Eukaryotic Binning | `metabat-rs`, `maxbin-rs`, `semibin-rs`, `comebin-rs`, `vamb-rs`, `vamb-tax-rs` *(Optional)*, `lorbin-rs`, `eukscreen-rs`, `nclb-euk-rs`, `nclb-peel-rs`, `magscot-rs`, `binette-rs` |
| Gene Calling & Quality Assessment | `orfcall-rs` *(GPL-3.0-only)*, `hmmscan-rs`, `protalign-rs`, `checkm-rs`, `checkm2-rs`, `busco-euk-rs`, `metaeuk-rs` |
| Taxonomy, Phylogeny & Pangenomics | `gtdb-place-rs`, `taxkmer-rs`, `quickclade-rs`, `bbtools-rs/sketch-rs`, `msa-rs`, `phylotree-rs`, `linclust-rs`, `pangenome-rs`, `snv-phase-rs` |
| Function, MGEs & Metatranscriptomics | `bakta-annot-rs`, `kofam-emapper-rs`, `keggpath-rs`, `amr-scan-rs`, `bgc-defense-rs`, `mge-scan-rs`, `plasmid-link-rs`, `salmon-rs`, `featcount-rs`, `diffexpr-rs` |
| Ecology, Reporting & Orchestration | `ecodiv-rs`, `bcftools-rs`, `bedtools-rs`, `fastsne-rs`, `vizprep-rs`, `multiqc-rs`, `live-db-rs`, `danaseq-rs` |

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

Large external reference databases are not distributed in this repository or in container images. Supply them via CLI flags or environment variables:

- **CheckM1 207-marker HMMs (`danaseq-rs mag-run`, `hmmscan-rs`)**:
  Pass `--hmm-db /path/to/domain_207.hmm` or set `DANASEQ_HMM_DB=/path/to/domain_207.hmm`.
- **CheckM2 (`checkm2-rs`)**:
  Download CheckM2 models/data and the UniRef100 DIAMOND database (`uniref100.KO.1.dmnd`), then set:
  ```bash
  export CHECKM2_MODELS_DIR=/path/to/checkm2/models
  export CHECKM2_DATA_DIR=/path/to/checkm2/data
  export CHECKM2DB=/path/to/CheckM2_database/uniref100.KO.1.dmnd
  ```
  (or pass `--models-dir`, `--data-dir`, and `--database_path`, or build a `.pdbidx` with `protalign-rs`).
- **GTDB (`gtdb-place-rs`)**:
  Download a GTDB release package (e.g. r232) and point `--gtdb-dir` or `GTDBTK_DATA_PATH` to the extracted directory.
- **KOfam / eggNOG (`kofam-emapper-rs`)**:
  Download KOfam `profiles/` and `ko_list` from GenomeNet and pass `--profiles` and `--ko-list` (or set `KOFAM_DB_DIR` for integration tests).
- **KEGG Modules & Pathway Maps (`keggpath-rs`)**:
  KEGG module definitions and pathway->KO maps are not bundled (see https://www.kegg.jp/kegg/legal.html). Supply user-downloaded files at runtime:
  ```bash
  export KEGG_MODULES_PATH=/path/to/kegg_modules.tsv   # TSV, JSON, or KEGG flat file (or --modules <file>)
  export KEGG_PATHWAYS_PATH=/path/to/pathway_ko.tsv    # TSV pathway_id\tko_id (or --pathway-map <file>)
  ```
- **BUSCO / EukODB (`busco-euk-rs`)**:
  Build a compact `.eukodb` archive locally from downloaded BUSCO/Pfam/KOfam HMMs or eukaryotic reference proteomes:
  ```bash
  busco-euk-rs build-odb --hmms /path/to/hmms --ko-list /path/to/ko_list -o /path/to/euk.eukodb
  export BUSCO_EUK_ODB=/path/to/euk.eukodb
  busco-euk-rs assess -i mag.fa --odb "$BUSCO_EUK_ODB" -o busco_out
  ```
- **CheckV / geNomad (`mge-scan-rs`)**:
  Download the upstream CheckV or geNomad database directory and compile a binary marker index (`.cvdb`) via `mge-scan-rs` or pass the database directory at runtime.
- **AMR / Virulence / CAZyme (`amr-scan-rs`)**:
  For comprehensive screening beyond the compact built-in catalog in `amr-scan-rs/src/builtin_amr.rs`, pass user-supplied AMRFinderPlus, CARD, VFDB, or dbCAN FASTA/HMM databases.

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
  -v /path/to/refdbs:/refdbs:ro \
  -e CHECKM2DB=/refdbs/checkm2/uniref100.KO.1.dmnd \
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
