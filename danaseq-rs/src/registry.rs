//! Canonical registry of all 72 zero-dependency pure-Rust danaSeq crates,
//! grouped by metagenomic pipeline stage.

/// Ordered pipeline stage identifiers covering the complete danaSeq Rust suite.
pub const STAGES: &[&str] = &[
    "illumina_qc_bbtools",
    "mapping_sam_bed_vcf",
    "assembly_polish_graph",
    "binning_consensus_peel",
    "qc_triage_genes",
    "annotation_tax_metabolism",
    "mge_ecology_viz_live",
];

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CrateSpec {
    pub name: &'static str,
    pub rel_dir: &'static str,
    pub stage: &'static str,
    pub role: &'static str,
}

/// Complete 72-crate pure-Rust registry grouped by pipeline stage.
pub const TOOL_REGISTRY: &[CrateSpec] = &[
    // 1. illumina_qc_bbtools (15 crates)
    CrateSpec {
        name: "bbduk-rs",
        rel_dir: "bbtools-rs/bbduk-rs",
        stage: "illumina_qc_bbtools",
        role: "BBTools bbduk, clumpify, filterbytile, and bbmerge drop-in CLI",
    },
    CrateSpec {
        name: "bbkmer-rs",
        rel_dir: "bbtools-rs/bbkmer-rs",
        stage: "illumina_qc_bbtools",
        role: "BBTools kmercountexact, khist, bbcountunique, loglog, randomreads, mutate, and shred",
    },
    CrateSpec {
        name: "bbmap-rs",
        rel_dir: "bbtools-rs/bbmap-rs",
        stage: "illumina_qc_bbtools",
        role: "BBMap short-read mapper and removehuman host decontamination",
    },
    CrateSpec {
        name: "bbmask-repair-rs",
        rel_dir: "bbtools-rs/bbmask-repair-rs",
        stage: "illumina_qc_bbtools",
        role: "BBTools bbmask, repair, filterbyname, demuxbyname, and ONT poretrim",
    },
    CrateSpec {
        name: "bbnorm-rs",
        rel_dir: "bbtools-rs/bbnorm-rs",
        stage: "illumina_qc_bbtools",
        role: "K-mer coverage normalization, spectrum error correction, and tadpole unitigs",
    },
    CrateSpec {
        name: "bbsplit-rs",
        rel_dir: "bbtools-rs/bbsplit-rs",
        stage: "illumina_qc_bbtools",
        role: "BBTools bbsplit, seal, and bloomfilter multi-reference read binning",
    },
    CrateSpec {
        name: "bbvar-rs",
        rel_dir: "bbtools-rs/bbvar-rs",
        stage: "illumina_qc_bbtools",
        role: "BBTools pileup, callvariants, and bbcms suite",
    },
    CrateSpec {
        name: "dedupe-rs",
        rel_dir: "bbtools-rs/dedupe-rs",
        stage: "illumina_qc_bbtools",
        role: "BBTools dedupe, reformat, and statswrapper replacement",
    },
    CrateSpec {
        name: "sketch-rs",
        rel_dir: "bbtools-rs/sketch-rs",
        stage: "illumina_qc_bbtools",
        role: "Offline MinHash/FracMinHash 31-mer sketcher and classifier (sendsketch/comparesketch)",
    },
    CrateSpec {
        name: "fastprep-rs",
        rel_dir: "fastprep-rs",
        stage: "illumina_qc_bbtools",
        role: "Single-pass streaming Illumina paired-end read preprocessor",
    },
    CrateSpec {
        name: "fastqc-rs",
        rel_dir: "fastqc-rs",
        stage: "illumina_qc_bbtools",
        role: "Streaming FastQC replacement with native interleaved paired-end support",
    },
    CrateSpec {
        name: "filtlong-rs",
        rel_dir: "filtlong-rs",
        stage: "illumina_qc_bbtools",
        role: "Nanopore read QC, quality filtering, validation, and run statistics",
    },
    CrateSpec {
        name: "multiqc-rs",
        rel_dir: "multiqc-rs",
        stage: "illumina_qc_bbtools",
        role: "Unified metagenomic QC and interactive HTML/SVG report generator",
    },
    CrateSpec {
        name: "rrna-sort-rs",
        rel_dir: "rrna-sort-rs",
        stage: "illumina_qc_bbtools",
        role: "rRNA read subtraction (SortMeRNA) and MIMAG rRNA gene scanner (barrnap)",
    },
    CrateSpec {
        name: "seqkit-rs",
        rel_dir: "seqkit-rs",
        stage: "illumina_qc_bbtools",
        role: "FASTA/FASTQ toolkit and assembly normalizer",
    },
    // 2. mapping_sam_bed_vcf (11 crates)
    CrateSpec {
        name: "bcftools-rs",
        rel_dir: "bcftools-rs",
        stage: "mapping_sam_bed_vcf",
        role: "VCF/BGZF variant manipulation (view, filter, norm, merge, isec, stats)",
    },
    CrateSpec {
        name: "bedtools-rs",
        rel_dir: "bedtools-rs",
        stage: "mapping_sam_bed_vcf",
        role: "Genomic interval algebra and sequence-extraction engine",
    },
    CrateSpec {
        name: "covdepth-rs",
        rel_dir: "covdepth-rs",
        stage: "mapping_sam_bed_vcf",
        role: "Multi-threaded BAM/SAM/PAF contig depth, variance, breadth, and TNF extractor",
    },
    CrateSpec {
        name: "diffexpr-rs",
        rel_dir: "diffexpr-rs",
        stage: "mapping_sam_bed_vcf",
        role: "Differential gene expression (DESeq2/limma-voom) and pathway enrichment",
    },
    CrateSpec {
        name: "featcount-rs",
        rel_dir: "featcount-rs",
        stage: "mapping_sam_bed_vcf",
        role: "BAM/SAM feature quantification (featureCounts) and per-gene depth calculator",
    },
    CrateSpec {
        name: "lr-map-rs",
        rel_dir: "lr-map-rs",
        stage: "mapping_sam_bed_vcf",
        role: "Minimizer seed-and-chain long-read and contig mapper (minimap2)",
    },
    CrateSpec {
        name: "salmon-rs",
        rel_dir: "salmon-rs",
        stage: "mapping_sam_bed_vcf",
        role: "Alignment-free quasi-mapping and EM/VBEM transcript quantifier",
    },
    CrateSpec {
        name: "samtools-rs",
        rel_dir: "samtools-rs",
        stage: "mapping_sam_bed_vcf",
        role: "Multi-threaded samtools core replacement (view, sort, index, flagstat, coverage, faidx)",
    },
    CrateSpec {
        name: "skani-coverm-rs",
        rel_dir: "skani-coverm-rs",
        stage: "mapping_sam_bed_vcf",
        role: "Genome ANI/AF comparison (skani) and multi-BAM abundance profiler (CoverM)",
    },
    CrateSpec {
        name: "snv-phase-rs",
        rel_dir: "snv-phase-rs",
        stage: "mapping_sam_bed_vcf",
        role: "Intra-bin SNV VAF strain heterogeneity profiler, popANI/conANI, and read-backed phasing",
    },
    CrateSpec {
        name: "strobe-rs",
        rel_dir: "strobe-rs",
        stage: "mapping_sam_bed_vcf",
        role: "Syncmer-randstrobe short-read aligner and abundance estimator (strobealign)",
    },
    // 3. assembly_polish_graph (8 crates)
    CrateSpec {
        name: "bandage-rs",
        rel_dir: "bandage-rs",
        stage: "assembly_polish_graph",
        role: "Headless Bandage assembly-graph inspector, subgraph reducer, and SVG renderer",
    },
    CrateSpec {
        name: "dbg-asm-rs",
        rel_dir: "dbg-asm-rs",
        stage: "assembly_polish_graph",
        role: "Multi-k iterative metagenomic de Bruijn graph assembler with GFA v1.0 output",
    },
    CrateSpec {
        name: "graph-close-rs",
        rel_dir: "graph-close-rs",
        stage: "assembly_polish_graph",
        role: "Assembly-graph circular genome closer and mixed-bin graph detangler",
    },
    CrateSpec {
        name: "hyb-asm-rs",
        rel_dir: "hyb-asm-rs",
        stage: "assembly_polish_graph",
        role: "Hybrid long-read + Illumina short-read polisher and local paired-end gap closer",
    },
    CrateSpec {
        name: "lr-asm-rs",
        rel_dir: "lr-asm-rs",
        stage: "assembly_polish_graph",
        role: "Minimizer-space multi-k de Bruijn graph long-read assembler (metaMDBG)",
    },
    CrateSpec {
        name: "lr-polish-rs",
        rel_dir: "lr-polish-rs",
        stage: "assembly_polish_graph",
        role: "Long-read consensus polisher using CIGAR pileup and windowed SPOA",
    },
    CrateSpec {
        name: "myloasm-rs",
        rel_dir: "myloasm-rs",
        stage: "assembly_polish_graph",
        role: "Strain-aware long-read OLC string-graph assembler",
    },
    CrateSpec {
        name: "quast-rs",
        rel_dir: "quast-rs",
        stage: "assembly_polish_graph",
        role: "QUAST and metaQUAST genome and metagenome assembly evaluator",
    },
    // 4. binning_consensus_peel (11 crates)
    CrateSpec {
        name: "binette-rs",
        rel_dir: "binette-rs",
        stage: "binning_consensus_peel",
        role: "Cross-binner set-operation bin synthesizer with CheckM1 Q5 dereplication",
    },
    CrateSpec {
        name: "comebin-rs",
        rel_dir: "comebin-rs",
        stage: "binning_consensus_peel",
        role: "Multi-view contrastive representation learning and Leiden metagenomic binner",
    },
    CrateSpec {
        name: "lorbin-rs",
        rel_dir: "lorbin-rs",
        stage: "binning_consensus_peel",
        role: "Long-read and metagenomic binner implementing LorBin",
    },
    CrateSpec {
        name: "magscot-rs",
        rel_dir: "magscot-rs",
        stage: "binning_consensus_peel",
        role: "MAGScoT consensus bin refinement and FracMinHash ANI bin dereplication (galah)",
    },
    CrateSpec {
        name: "maxbin-rs",
        rel_dir: "maxbin-rs",
        stage: "binning_consensus_peel",
        role: "MaxBin2 TNF Gaussian and multi-sample abundance EM binner with marker seeding",
    },
    CrateSpec {
        name: "metabat-rs",
        rel_dir: "metabat-rs",
        stage: "binning_consensus_peel",
        role: "MetaBAT2 TNF/abundance probability graph and weighted label propagation binner",
    },
    CrateSpec {
        name: "nclb-euk-rs",
        rel_dir: "nclb-euk-rs",
        stage: "binning_consensus_peel",
        role: "Eukaryotic/fungal MAG binner, megachimera peeler, and universal marker QC",
    },
    CrateSpec {
        name: "nclb-peel-rs",
        rel_dir: "nclb-peel-rs",
        stage: "binning_consensus_peel",
        role: "Deterministic chimera peeling, stealth-tail purification, and orphan contig rescue",
    },
    CrateSpec {
        name: "semibin-rs",
        rel_dir: "semibin-rs",
        stage: "binning_consensus_peel",
        role: "Self-supervised contrastive metagenomic binner (SemiBin2)",
    },
    CrateSpec {
        name: "vamb-rs",
        rel_dir: "vamb-rs",
        stage: "binning_consensus_peel",
        role: "Variational Autoencoder and iterative medoid density metagenomic binner (VAMB)",
    },
    CrateSpec {
        name: "vamb-tax-rs",
        rel_dir: "vamb-tax-rs",
        stage: "binning_consensus_peel",
        role: "Taxonomy-guided metagenomic binner (TaxVAMB)",
    },
    // 5. qc_triage_genes (9 crates)
    CrateSpec {
        name: "busco-euk-rs",
        rel_dir: "busco-euk-rs",
        stage: "qc_triage_genes",
        role: "Eukaryotic MAG completeness, contamination, and ploidy-vs-chimera assessment (BUSCO)",
    },
    CrateSpec {
        name: "checkm-rs",
        rel_dir: "checkm-rs",
        stage: "qc_triage_genes",
        role: "CheckM1 MAG quality, contamination, domain, and MIMAG rRNA/tRNA scorer",
    },
    CrateSpec {
        name: "checkm2-rs",
        rel_dir: "checkm2-rs",
        stage: "qc_triage_genes",
        role: "CheckM2 1.1.0 drop-in MAG completeness and contamination predictor",
    },
    CrateSpec {
        name: "eukscreen-rs",
        rel_dir: "eukscreen-rs",
        stage: "qc_triage_genes",
        role: "Eukaryotic and organelle contig screener (Tiara / Whokaryote)",
    },
    CrateSpec {
        name: "hmmscan-rs",
        rel_dir: "hmmscan-rs",
        stage: "qc_triage_genes",
        role: "HMMER3 Plan-7 Profile HMM protein search engine (hmmsearch)",
    },
    CrateSpec {
        name: "linclust-rs",
        rel_dir: "linclust-rs",
        stage: "qc_triage_genes",
        role: "Linear-time protein and nucleotide sequence clustering engine (MMseqs2 Linclust)",
    },
    CrateSpec {
        name: "metaeuk-rs",
        rel_dir: "metaeuk-rs",
        stage: "qc_triage_genes",
        role: "Eukaryotic intron-aware gene predictor implementing MetaEuk semantics",
    },
    CrateSpec {
        name: "orfcall-rs",
        rel_dir: "orfcall-rs",
        stage: "qc_triage_genes",
        role: "Metagenomic prokaryotic gene caller with multi-genetic-code support (Prodigal)",
    },
    CrateSpec {
        name: "protalign-rs",
        rel_dir: "protalign-rs",
        stage: "qc_triage_genes",
        role: "DIAMOND-style protein aligner with spaced seeds and BLOSUM62 Gotoh alignment",
    },
    // 6. annotation_tax_metabolism (11 crates)
    CrateSpec {
        name: "amr-scan-rs",
        rel_dir: "amr-scan-rs",
        stage: "annotation_tax_metabolism",
        role: "AMR, point-mutation, virulence, and CAZyme scanner (AMRFinderPlus / dbCAN)",
    },
    CrateSpec {
        name: "bakta-annot-rs",
        rel_dir: "bakta-annot-rs",
        stage: "annotation_tax_metabolism",
        role: "Prokaryotic genome and metagenome annotator (Bakta)",
    },
    CrateSpec {
        name: "bgc-defense-rs",
        rel_dir: "bgc-defense-rs",
        stage: "annotation_tax_metabolism",
        role: "Syntenic gene-cluster and prokaryotic system finder (DefenseFinder / antiSMASH)",
    },
    CrateSpec {
        name: "gtdb-place-rs",
        rel_dir: "gtdb-place-rs",
        stage: "annotation_tax_metabolism",
        role: "GTDB-Tk-style MAG taxonomic placement via ANI, AAI, and RED-calibrated LCA",
    },
    CrateSpec {
        name: "keggpath-rs",
        rel_dir: "keggpath-rs",
        stage: "annotation_tax_metabolism",
        role: "Metabolic annotation merger, KEGG module evaluator, MinPath, and EcoSSDB scorer",
    },
    CrateSpec {
        name: "kofam-emapper-rs",
        rel_dir: "kofam-emapper-rs",
        stage: "annotation_tax_metabolism",
        role: "KofamScan, eggNOG-mapper orthology transfer, and KEGG-Decoder profiling",
    },
    CrateSpec {
        name: "msa-rs",
        rel_dir: "msa-rs",
        stage: "annotation_tax_metabolism",
        role: "Progressive and iterative multiple sequence aligner (MAFFT) and supermatrix builder",
    },
    CrateSpec {
        name: "pangenome-rs",
        rel_dir: "pangenome-rs",
        stage: "annotation_tax_metabolism",
        role: "Microbial pangenome analysis engine (Roary / Panaroo)",
    },
    CrateSpec {
        name: "phylotree-rs",
        rel_dir: "phylotree-rs",
        stage: "annotation_tax_metabolism",
        role: "Phylogenomic and marker-gene tree builder (BioNJ, NJ, BME-NNI, bootstrap)",
    },
    CrateSpec {
        name: "quickclade-rs",
        rel_dir: "quickclade-rs",
        stage: "annotation_tax_metabolism",
        role: "Offline multi-signal taxonomic classifier (1-5-mer spectra + FracMinHash + SSU)",
    },
    CrateSpec {
        name: "taxkmer-rs",
        rel_dir: "taxkmer-rs",
        stage: "annotation_tax_metabolism",
        role: "Minimizer + spaced-seed DNA and 6-frame protein taxonomic classifier (Kraken2/Kaiju)",
    },
    // 7. mge_ecology_viz_live (7 crates)
    CrateSpec {
        name: "danaseq-rs",
        rel_dir: "danaseq-rs",
        stage: "mge_ecology_viz_live",
        role: "Unified CLI driver, drop-in shim installer, doctor, and end-to-end MAG pipeline",
    },
    CrateSpec {
        name: "ecodiv-rs",
        rel_dir: "ecodiv-rs",
        stage: "mge_ecology_viz_live",
        role: "Metagenomic community ecology and diversity engine (alpha, beta, PCoA, PERMANOVA)",
    },
    CrateSpec {
        name: "fastsne-rs",
        rel_dir: "fastsne-rs",
        stage: "mge_ecology_viz_live",
        role: "Multi-threaded 2D t-SNE, UMAP, and windowed k-mer embedding engine",
    },
    CrateSpec {
        name: "live-db-rs",
        rel_dir: "live-db-rs",
        stage: "mge_ecology_viz_live",
        role: "Database ingestion, multi-run taxonomic rollup, and nanopore_live dashboard backend",
    },
    CrateSpec {
        name: "mge-scan-rs",
        rel_dir: "mge-scan-rs",
        stage: "mge_ecology_viz_live",
        role: "Mobile genetic element triage and detector (geNomad: plasmids, phages, islands, integrons)",
    },
    CrateSpec {
        name: "plasmid-link-rs",
        rel_dir: "plasmid-link-rs",
        stage: "mge_ecology_viz_live",
        role: "Plasmid and phage host-MAG linker and pre-binning MGE extraction evaluator",
    },
    CrateSpec {
        name: "vizprep-rs",
        rel_dir: "vizprep-rs",
        stage: "mge_ecology_viz_live",
        role: "Visualization preprocessing, tetramer/pentamer CLR + PCA/t-SNE, and RNA summary",
    },
];

/// Returns the registry metadata for a crate name, if registered.
pub fn lookup_crate(name: &str) -> Option<&'static CrateSpec> {
    TOOL_REGISTRY.iter().find(|spec| spec.name == name)
}

/// Returns all registered crates belonging to `stage`.
pub fn stage_crates(stage: &str) -> Vec<&'static CrateSpec> {
    TOOL_REGISTRY
        .iter()
        .filter(|spec| spec.stage == stage)
        .collect()
}
