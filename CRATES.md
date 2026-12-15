# Crate Inventory (`danaseq-rust`)

This repository contains **72 standalone Rust crates** (72 `Cargo.toml` manifests), all built on `edition = "2021"` with **zero external crates.io dependencies** (`std` plus standard system C libraries where needed: `libz`, `libdeflate` in `samtools-rs`, and `libsqlite3` in `live-db-rs`).

## Licensing & Process Isolation

- **Repository root and 71 crates**: `MIT` (see [LICENSE](LICENSE), `Copyright (c) 2026 Cryomics Lab`). Three crates retain their original per-crate MIT `LICENSE` files crediting `danaSeq contributors`: [comebin-rs/LICENSE](comebin-rs/LICENSE), [metabat-rs/LICENSE](metabat-rs/LICENSE), and [semibin-rs/LICENSE](semibin-rs/LICENSE).
- **`orfcall-rs`**: `GPL-3.0-only` (see [orfcall-rs/LICENSE](orfcall-rs/LICENSE)). Faithful pure-Rust implementation of Prodigal 2.6.3 metagenomic gene calling, including `orfcall-rs/data/prodigal_meta50.bin.gz` (Prodigal 2.6.3 training models). No other crate statically links `orfcall-rs` (all 72 manifests have empty `[dependencies]`); crates that call `orfcall-rs` invoke it as a separate external executable.
- **Embedded data & separate redistribution notices**:
  - **GTDB r232 domain signature data (`gtdb-place-rs/src/domain.rs`) — CC BY-SA 4.0**: 280 domain-discriminating 6-mer amino-acid motif signatures (`160` `BAC120_MOTIFS` + `120` `AR53_MOTIFS`) derived from GTDB r232 reference alignments (Genome Taxonomy Database, Parks et al., https://gtdb.ecogenomic.org/). Redistributed under **CC BY-SA 4.0** (https://creativecommons.org/licenses/by-sa/4.0/) separately from MIT source code; full GTDB reference databases remain user-supplied at runtime.
  - **Built-in AMR screening catalog (`amr-scan-rs/src/builtin_amr.rs`)**: 22 curated AMR homolog reference proteins (NCBI RefSeq `WP_*` / GenBank `CAC41008.1`), 4 wild-type point-mutation reference proteins (`gyrA`, `parC`, `rpoB`, `rpsL`) + mutation rules, and a 61-nt *E. coli* 23S rRNA anchor (`NC_004431.1@23S`) sourced from public NCBI RefSeq / AMRFinderPlus records (U.S. Government Public Domain / INSDC public sequence records). Full AMRFinderPlus/CARD/VFDB/dbCAN catalogs remain user-supplied at runtime.
  - **BBMap resources (`bbtools-rs/bbduk-rs/resources/*`) — BSD-3-Clause-LBNL**: Embedded BBMap adapter, artifact, and spike-in FASTA files (`adapters.fa`, `sequencing_artifacts.fa.gz`, `lambda.fa.gz`, `phix174_ill.ref.fa.gz`, `truseq.fa.gz`, `truseq_rna.fa.gz`, `nextera.fa.gz`, `polyA.fa.gz`) distributed under **LBNL BSD-3-Clause-LBNL** ([bbtools-rs/bbduk-rs/resources/LICENSE.bbmap](bbtools-rs/bbduk-rs/resources/LICENSE.bbmap)).
  - **Built-in PhiX174 & adapters (`fastprep-rs/src/builtins.rs`)**: Coliphage phiX174 genome (`NC_001422.1`, 5,386 bp, public INSDC/RefSeq record) and standard Illumina adapter oligos.
  - **Eukaryotic screener model (`eukscreen-rs/src/default_model.rs`)**: Locally trained GBDT + MLP weights **trained on CAMI III toy/short** (fASV fungi: 8,158 contigs, 20 taxa vs. ASV prokaryotes: 10,890 contigs, 214 taxa, >= 3 kb, taxon-balanced; zero third-party model weights).
  - **CheckM1 marker accession lists (`danaseq-rs/data/marker_sets.json`, `nclb-peel-rs/src/default_marker_sets.json`)**: 6.4 KB Pfam/TIGRFAM accession-ID lists from CheckM1 (Parks et al. 2015, GPL-3.0); accession identifiers only, zero HMM profile weights.
  - **Rfam rRNA PWMs (`bakta-annot-rs/src/rrna_motifs.rs`, `rrna-sort-rs/src/motifs.rs`)**: Quantized rRNA conserved motif PWMs derived from Rfam (**CC0 1.0**).
  - **KEGG-Decoder function & pathway panels (`keggpath-rs/src/kegg_db.rs`, `kofam-emapper-rs/src/kegg_decoder_db.rs`) — MIT**: Biogeochemical function/pathway rule panels derived from MIT-licensed KEGG-Decoder (Graham et al. 2018, https://github.com/bjtully/BioData/tree/master/KEGGDecoder). KEGG database module definitions and pathway->KO maps are **not** bundled and must be supplied at runtime (`--modules` / `KEGG_MODULES_PATH` and `--pathway-map` / `KEGG_PATHWAYS_PATH`; see https://www.kegg.jp/kegg/legal.html).

## Maturity Tiers

- **Production (68 crates)**: Actively used in metagenomic QC, mapping, binning, refinement, quality assessment, annotation, ecology, and visualization workflows.
- **Optional (1 crate)**: `vamb-tax-rs` (optional taxonomy-guided VAMB workflow).
- **Experimental (3 crates)**: `dbg-asm-rs`, `lr-asm-rs`, and `myloasm-rs` are **early-stage de novo assembler prototypes**. Upstream **MEGAHIT**, **metaFlye**, and **metaMDBG** remain recommended for production metagenomic assembly.

## Complete 72-Manifest Table

| # | Crate Path | Category | Status | Upstream Tool(s) Reimplemented | Upstream License | Crate License | Embedded Data / Runtime-Downloaded Databases |
|---|---|---|---|---|---|---|---|
| 1 | [`amr-scan-rs`](amr-scan-rs/README.md) | Annotation & Function | Production | AMRFinderPlus, ResFinder, VFDB, dbCAN | Public Domain / Apache-2.0 / GPL-3.0 | MIT | Embeds `builtin_amr.rs` (22 RefSeq AMR + 4 point-mutation refs + 23S anchor, NCBI Public Domain/INSDC); full AMRFinder/CARD/VFDB/dbCAN DBs user-supplied |
| 2 | [`bakta-annot-rs`](bakta-annot-rs/README.md) | Annotation & Function | Production | Bakta, Barrnap, Aragorn, tRNAscan-SE | GPL-3.0 | MIT | Embeds Rfam (CC0 1.0) rRNA PWMs; optional Bakta/UniRef protein DB user-supplied |
| 3 | [`bandage-rs`](bandage-rs/README.md) | Assembly & Graphs | Production | Bandage | GPL-3.0 | MIT | None |
| 4 | [`bbtools-rs/bbduk-rs`](bbtools-rs/bbduk-rs/README.md) | Read QC & Preprocessing | Production | BBTools (`bbduk`, `clumpify`, `filterbytile`, `bbmerge`) | BSD-3-Clause-LBNL | MIT (resources: BSD-3-Clause-LBNL) | Embeds BBMap `resources/*` + `LICENSE.bbmap` |
| 5 | [`bbtools-rs/bbkmer-rs`](bbtools-rs/bbkmer-rs/README.md) | K-mer & Simulation | Production | BBTools (`kmercountexact`, `bbcountunique`, `loglog`, `randomreads`) | BSD-3-Clause-LBNL | MIT | None |
| 6 | [`bbtools-rs/bbmap-rs`](bbtools-rs/bbmap-rs/README.md) | Alignment & Mapping | Production | BBTools (`bbmap`, `removehuman`) | BSD-3-Clause-LBNL | MIT | Optional host reference genome FASTA |
| 7 | [`bbtools-rs/bbmask-repair-rs`](bbtools-rs/bbmask-repair-rs/README.md) | Read QC & Preprocessing | Production | BBTools (`bbmask`, `repair`, `filterbyname`, `demuxbyname`), Porechop | BSD-3-Clause-LBNL / GPL-3.0 | MIT | None |
| 8 | [`bbtools-rs/bbnorm-rs`](bbtools-rs/bbnorm-rs/README.md) | Read QC & Preprocessing | Production | BBTools (`bbnorm`, `tadpole`) | BSD-3-Clause-LBNL | MIT | None |
| 9 | [`bbtools-rs/bbsplit-rs`](bbtools-rs/bbsplit-rs/README.md) | Alignment & Mapping | Production | BBTools (`bbsplit`, `seal`, `bloomfilter`) | BSD-3-Clause-LBNL | MIT | User-supplied reference FASTAs |
| 10 | [`bbtools-rs/bbvar-rs`](bbtools-rs/bbvar-rs/README.md) | Variants & Coverage | Production | BBTools (`pileup`, `callvariants`, `bbcms`) | BSD-3-Clause-LBNL | MIT | None |
| 11 | [`bbtools-rs/dedupe-rs`](bbtools-rs/dedupe-rs/README.md) | Sequence Utilities | Production | BBTools (`dedupe`, `reformat`, `stats`) | BSD-3-Clause-LBNL | MIT | None |
| 12 | [`bbtools-rs/sketch-rs`](bbtools-rs/sketch-rs/README.md) | Taxonomy & Sketching | Production | BBTools (`sketch`, `comparesketch`, `sendsketch`) | BSD-3-Clause-LBNL | MIT | User-built `.sketch` reference DB |
| 13 | [`bcftools-rs`](bcftools-rs/README.md) | Variants & Intervals | Production | bcftools (`view`, `filter`, `norm`, `merge`, `isec`, `stats`) | MIT / Expat | MIT | None |
| 14 | [`bedtools-rs`](bedtools-rs/README.md) | Variants & Intervals | Production | bedtools (`intersect`, `merge`, `subtract`, `coverage`, `getfasta`, etc.) | MIT | MIT | None |
| 15 | [`bgc-defense-rs`](bgc-defense-rs/README.md) | Annotation & Function | Production | DefenseFinder, antiSMASH (core rule engine), MacSyFinder | GPL-3.0 / AGPL-3.0 | MIT | User-supplied DefenseFinder / antiSMASH / Pfam HMMs |
| 16 | [`binette-rs`](binette-rs/README.md) | Binning & Refinement | Production | Binette | GPL-3.0 | MIT | CheckM1/CheckM2 marker/quality inputs |
| 17 | [`busco-euk-rs`](busco-euk-rs/README.md) | Eukaryotic QC | Production | BUSCO, EukCC | MIT / GPL-3.0 | MIT | External `.eukodb` (`--odb` / `BUSCO_EUK_ODB`) or `--hmms`, built via `build-odb` |
| 18 | [`checkm-rs`](checkm-rs/README.md) | MAG Quality Assessment | Production | CheckM1 | GPL-3.0 | MIT | CheckM1 marker HMMs / tblout inputs |
| 19 | [`checkm2-rs`](checkm2-rs/README.md) | MAG Quality Assessment | Production | CheckM2 1.1.0 | GPL-3.0 | MIT | CheckM2 models (`CHECKM2_MODELS_DIR`), data JSONs (`CHECKM2_DATA_DIR`), `uniref100.KO.1.dmnd` (`CHECKM2DB`) |
| 20 | [`comebin-rs`](comebin-rs/README.md) | Metagenomic Binning | Production | COMEBin | GPL-3.0 | MIT (`comebin-rs/LICENSE`) | None |
| 21 | [`covdepth-rs`](covdepth-rs/README.md) | Variants & Coverage | Production | MetaBAT2 `jgi_summarize_bam_contig_depths` | BSD-3-Clause-LBNL | MIT | None |
| 22 | [`danaseq-rs`](danaseq-rs/README.md) | Orchestration & CLI | Production | danaSeq MAG workflow driver & shim installer | MIT | MIT | CheckM1 `domain_207.hmm` (`--hmm-db` / `DANASEQ_HMM_DB`); embeds CheckM1 accession lists (`marker_sets.json`) |
| 23 | [`dbg-asm-rs`](dbg-asm-rs/README.md) | Assembly & Graphs | **Experimental** | MEGAHIT (prototype multi-k DBG assembler) | GPL-3.0 | MIT | None (prototype; use upstream MEGAHIT for production) |
| 24 | [`diffexpr-rs`](diffexpr-rs/README.md) | Metatranscriptomics | Production | DESeq2, edgeR, limma-voom | LGPL-3.0 / GPL-2.0+ | MIT | None |
| 25 | [`ecodiv-rs`](ecodiv-rs/README.md) | Ecology & Statistics | Production | vegan, scikit-bio (alpha/beta diversity, PERMANOVA, ordination) | GPL-2.0 / BSD-3-Clause | MIT | None |
| 26 | [`eukscreen-rs`](eukscreen-rs/README.md) | Eukaryotic Screening | Production | Tiara, Whokaryote | MIT | MIT | Embeds locally trained weights (`default_model.rs`, trained on CAMI III toy/short) |
| 27 | [`fastprep-rs`](fastprep-rs/README.md) | Read QC & Preprocessing | Production | fastp | MIT | MIT | Embeds `builtins.rs` (phiX174 `NC_001422.1` + Illumina adapters) |
| 28 | [`fastqc-rs`](fastqc-rs/README.md) | Read QC & Preprocessing | Production | FastQC | GPL-3.0 | MIT | None |
| 29 | [`fastsne-rs`](fastsne-rs/README.md) | Visualization & Embedding | Production | openTSNE, UMAP | BSD-3-Clause | MIT | None |
| 30 | [`featcount-rs`](featcount-rs/README.md) | Metatranscriptomics | Production | Subread `featureCounts` | GPL-3.0 | MIT | None |
| 31 | [`filtlong-rs`](filtlong-rs/README.md) | Read QC & Preprocessing | Production | Filtlong | GPL-3.0 | MIT | None |
| 32 | [`graph-close-rs`](graph-close-rs/README.md) | Assembly & Graphs | Production | Assembly-graph circularization & detangling (Unicycler/GraphBin essence) | GPL-3.0 | MIT | None |
| 33 | [`gtdb-place-rs`](gtdb-place-rs/README.md) | Taxonomy & Phylogeny | Production | GTDB-Tk | GPL-3.0 | MIT (domain signatures: CC BY-SA 4.0) | Embeds `domain.rs` (280 GTDB r232 6-mer motifs, https://gtdb.ecogenomic.org/, CC BY-SA 4.0 https://creativecommons.org/licenses/by-sa/4.0/); full GTDB DB user-supplied (`GTDBTK_DATA_PATH`) |
| 34 | [`hmmscan-rs`](hmmscan-rs/README.md) | Sequence Search | Production | HMMER3 (`hmmsearch`-style protein search) | BSD-3-Clause | MIT | User-supplied Plan-7 `.hmm` databases (Pfam, TIGRFAM, KOfam, CheckM) |
| 35 | [`hyb-asm-rs`](hyb-asm-rs/README.md) | Assembly & Polishing | Production | Polypolish, Pilon (hybrid short-read polishing) | GPL-3.0 | MIT | None |
| 36 | [`keggpath-rs`](keggpath-rs/README.md) | Annotation & Function | Production | KEGG-Decoder, MinPath, DRAM/METABOLIC pathway rollup | MIT / GPL-3.0 | MIT | Embeds `kegg_db.rs` KEGG-Decoder panel (Graham et al. 2018, MIT); KEGG module defs (`--modules`/`KEGG_MODULES_PATH`) & pathway->KO maps (`--pathway-map`/`KEGG_PATHWAYS_PATH`) user-supplied |
| 37 | [`kofam-emapper-rs`](kofam-emapper-rs/README.md) | Annotation & Function | Production | KofamScan, eggNOG-mapper, KEGG-Decoder | MIT / GPL-2.0 | MIT | Embeds `kegg_decoder_db.rs` KEGG-Decoder panel (Graham et al. 2018, MIT, https://github.com/bjtully/BioData/tree/master/KEGGDecoder); KOfam `profiles/` + `ko_list` & eggNOG DB user-supplied |
| 38 | [`linclust-rs`](linclust-rs/README.md) | Clustering | Production | MMseqs2 Linclust, CD-HIT | GPL-3.0 | MIT | None |
| 39 | [`live-db-rs`](live-db-rs/README.md) | Reporting & Database | Production | SQLite multi-run rollup & live dashboard backend | MIT | MIT | Links system `libsqlite3` |
| 40 | [`lorbin-rs`](lorbin-rs/README.md) | Metagenomic Binning | Production | LorBin | MIT | MIT | None |
| 41 | [`lr-asm-rs`](lr-asm-rs/README.md) | Assembly & Graphs | **Experimental** | metaMDBG (prototype minimizer-space DBG assembler) | MIT | MIT | None (prototype; use upstream metaMDBG / metaFlye for production) |
| 42 | [`lr-map-rs`](lr-map-rs/README.md) | Alignment & Mapping | Production | minimap2 (minimizer seed-and-chain mapper) | MIT | MIT | None |
| 43 | [`lr-polish-rs`](lr-polish-rs/README.md) | Assembly & Polishing | Production | Racon, Medaka (CIGAR pileup + windowed SPOA polisher) | MIT / MPL-2.0 | MIT | None |
| 44 | [`magscot-rs`](magscot-rs/README.md) | Binning & Refinement | Production | MAGScoT, dRep / Galah (FracMinHash ANI dereplication) | GPL-3.0 / MIT | MIT | Marker gene hits (from `hmmscan-rs`) |
| 45 | [`maxbin-rs`](maxbin-rs/README.md) | Metagenomic Binning | Production | MaxBin2 | BSD-3-Clause | MIT | Optional single-copy marker hits (`--markers`) |
| 46 | [`metabat-rs`](metabat-rs/README.md) | Metagenomic Binning | Production | MetaBAT2 | BSD-3-Clause-LBNL | MIT (`metabat-rs/LICENSE`) | None |
| 47 | [`metaeuk-rs`](metaeuk-rs/README.md) | Eukaryotic Annotation | Production | MetaEuk | GPL-3.0 | MIT | User-supplied eukaryotic protein reference DB |
| 48 | [`mge-scan-rs`](mge-scan-rs/README.md) | Mobile Genetic Elements | Production | geNomad, CheckV, IslandPath-DIMOB, IntegronFinder | BSD-3-Clause-LBNL / GPL-3.0 | MIT | Optional compiled CheckV (`.cvdb`) / geNomad marker DBs |
| 49 | [`msa-rs`](msa-rs/README.md) | Phylogeny & Alignment | Production | MAFFT, MUSCLE (progressive/iterative MSA) | BSD / Public Domain | MIT | None |
| 50 | [`multiqc-rs`](multiqc-rs/README.md) | Reporting & QC | Production | MultiQC | GPL-3.0 | MIT | None |
| 51 | [`myloasm-rs`](myloasm-rs/README.md) | Assembly & Graphs | **Experimental** | myloasm (prototype strain-aware long-read OLC assembler) | MIT | MIT | None (prototype; use upstream metaFlye / metaMDBG for production) |
| 52 | [`nclb-euk-rs`](nclb-euk-rs/README.md) | Eukaryotic Binning | Production | Eukaryotic/fungal MAG binning & megachimera peeling | MIT | MIT | Optional eukaryotic marker DB |
| 53 | [`nclb-peel-rs`](nclb-peel-rs/README.md) | Binning & Refinement | Production | Deterministic chimera peeling & orphan contig rescue | MIT | MIT | Embeds CheckM1 accession lists (`default_marker_sets.json`) |
| 54 | [`orfcall-rs`](orfcall-rs/README.md) | Gene Calling | Production | Prodigal 2.6.3 (with experimental per-contig `--auto-code`) | GPL-3.0 | **GPL-3.0-only** | Embeds `prodigal_meta50.bin.gz` + `orfcall-rs/LICENSE`; external subprocess only |
| 55 | [`pangenome-rs`](pangenome-rs/README.md) | Comparative Genomics | Production | Roary, Panaroo | GPL-3.0 / MIT | MIT | None (optionally calls `orfcall-rs` / `phylotree-rs` as separate processes) |
| 56 | [`phylotree-rs`](phylotree-rs/README.md) | Taxonomy & Phylogeny | Production | FastTree, IQ-TREE (BioNJ / NJ / ML tree building) | GPL-2.0+ | MIT | None |
| 57 | [`plasmid-link-rs`](plasmid-link-rs/README.md) | Mobile Genetic Elements | Production | Plasmid/phage host-MAG linker & MGE extractor | MIT | MIT | None |
| 58 | [`protalign-rs`](protalign-rs/README.md) | Sequence Search | Production | DIAMOND (`makedb` and `blastp` spaced-seed protein aligner) | GPL-3.0 | MIT | User-built `.pdbidx` index from UniRef / NR / CheckM2 FASTA |
| 59 | [`quast-rs`](quast-rs/README.md) | Assembly & Graphs | Production | QUAST, metaQUAST | GPL-2.0 | MIT | Optional reference genomes |
| 60 | [`quickclade-rs`](quickclade-rs/README.md) | Taxonomy & Sketching | Production | BBTools `quickclade` | BSD-3-Clause-LBNL | MIT | User-built clade signature DB |
| 61 | [`rrna-sort-rs`](rrna-sort-rs/README.md) | Read QC & Annotation | Production | SortMeRNA, Barrnap | LGPL-3.0 / GPL-3.0 | MIT | Embeds Rfam (CC0 1.0) rRNA PWMs; optional SILVA rRNA DB user-supplied |
| 62 | [`salmon-rs`](salmon-rs/README.md) | Metatranscriptomics | Production | Salmon (alignment-free quasi-mapping & EM/VBEM) | GPL-3.0 | MIT | None |
| 63 | [`samtools-rs`](samtools-rs/README.md) | Alignment & BAM I/O | Production | samtools (`view`, `sort`, `index`, `flagstat`, `coverage`, `faidx`, `fastq`, `idxstats`, `quickcheck`) | MIT / Expat | MIT | Links system `libdeflate` |
| 64 | [`semibin-rs`](semibin-rs/README.md) | Metagenomic Binning | Production | SemiBin2 | MIT | MIT (`semibin-rs/LICENSE`) | None |
| 65 | [`seqkit-rs`](seqkit-rs/README.md) | Sequence Utilities | Production | SeqKit, assembly normalizer | MIT | MIT | None |
| 66 | [`skani-coverm-rs`](skani-coverm-rs/README.md) | Comparative Genomics | Production | skani, CoverM | MIT / GPL-3.0 | MIT | None |
| 67 | [`snv-phase-rs`](snv-phase-rs/README.md) | Strain & Variant Analysis | Production | inStrain, StrainPhlAn (SNV VAF, popANI/conANI, phasing) | MIT | MIT | None |
| 68 | [`strobe-rs`](strobe-rs/README.md) | Alignment & Mapping | Production | strobealign | MIT | MIT | None |
| 69 | [`taxkmer-rs`](taxkmer-rs/README.md) | Taxonomy & Sketching | Production | Kraken2, Bracken, Kaiju | MIT / GPL-3.0 | MIT | User-built Kraken2 / taxonomy DB |
| 70 | [`vamb-rs`](vamb-rs/README.md) | Metagenomic Binning | Production | VAMB | MIT | MIT | None |
| 71 | [`vamb-tax-rs`](vamb-tax-rs/README.md) | Metagenomic Binning | **Optional** | TaxVAMB | MIT | MIT | Optional contig taxonomy assignments |
| 72 | [`vizprep-rs`](vizprep-rs/README.md) | Visualization & Embedding | Production | danaSeq visualization preprocessing & unbinned star-metrics | MIT | MIT | None |


### Upstream MIT Notice — KEGG-Decoder (`kofam-emapper-rs/src/kegg_decoder_db.rs`, `keggpath-rs/src/kegg_db.rs`)

```text
The MIT License (MIT)

Copyright (c) 2019 Benjamin Tully

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in
all copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
THE SOFTWARE.
```
