#!/usr/bin/env python3
"""Extract exact upstream dependency graphs and render upstream-vs-Rust comparison SVGs.

Reads live conda-meta/*.json, pip dist-info METADATA, and Debian/Ubuntu apt metadata
to compute exact transitive dependency DAGs for upstream bioinformatics tools,
compares each against the corresponding zero-dependency Rust crate in danaseq-rust,
and generates:
  - docs/deps/deps_summary.json
  - docs/deps/<crate>.svg  (all 72 crates)
  - docs/deps/overview.svg (aggregate comparison across all 66 upstream-backed crates)
  - Optional idempotent README.md updates (--update-readmes)
"""

from __future__ import annotations

import argparse
import glob
import html
import json
import math
import os
import re
import statistics
import subprocess
import sys
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict, deque
from pathlib import Path
from typing import Any


# ---------------------------------------------------------------------------
# Crate -> Upstream mapping specification (all 72 crates)
# ---------------------------------------------------------------------------
# Each entry:
#   crate_rel: relative path from repo root
#   kind: "conda" | "apt" | "danaseq_stack" | "custom"
#   upstream_label: clean display name for SVG & README
#   env_name: conda environment folder name (for kind="conda")
#   roots: list of root package names (conda, pip, or apt)
#   virtual_roots: optional dict of package specs when tool is a script / pip pkg without Requires-Dist
#   custom_note: short role description for kind="custom"
#   source_label: clean source descriptor (no filesystem paths)
CRATE_SPECS: list[dict[str, Any]] = [
    {
        "crate_rel": "amr-scan-rs",
        "kind": "conda",
        "upstream_label": "AMRFinderPlus",
        "env_name": "dana-mag-annotate",
        "roots": ["ncbi-amrfinderplus"],
        "source_label": "conda-meta (ncbi-amrfinderplus)",
    },
    {
        "crate_rel": "bakta-annot-rs",
        "kind": "conda",
        "upstream_label": "Bakta",
        "env_name": "dana-mag-annotate",
        "roots": ["bakta"],
        "source_label": "conda-meta (bakta)",
    },
    {
        "crate_rel": "bandage-rs",
        "kind": "apt",
        "upstream_label": "Bandage",
        "roots": ["bandage"],
        "source_label": "apt package metadata (bandage)",
    },
    {
        "crate_rel": "bbtools-rs/bbduk-rs",
        "kind": "conda",
        "upstream_label": "BBTools bbduk.sh",
        "env_name": "dana-illumina-mag-bbmap",
        "roots": ["bbmap"],
        "source_label": "conda-meta (bbmap)",
    },
    {
        "crate_rel": "bbtools-rs/bbkmer-rs",
        "kind": "conda",
        "upstream_label": "BBTools kmercountexact.sh",
        "env_name": "dana-illumina-mag-bbmap",
        "roots": ["bbmap"],
        "source_label": "conda-meta (bbmap)",
    },
    {
        "crate_rel": "bbtools-rs/bbmap-rs",
        "kind": "conda",
        "upstream_label": "BBTools bbmap.sh",
        "env_name": "dana-illumina-mag-bbmap",
        "roots": ["bbmap"],
        "source_label": "conda-meta (bbmap)",
    },
    {
        "crate_rel": "bbtools-rs/bbmask-repair-rs",
        "kind": "conda",
        "upstream_label": "BBTools bbmask.sh / repair.sh",
        "env_name": "dana-illumina-mag-bbmap",
        "roots": ["bbmap"],
        "source_label": "conda-meta (bbmap)",
    },
    {
        "crate_rel": "bbtools-rs/bbnorm-rs",
        "kind": "conda",
        "upstream_label": "BBTools bbnorm.sh / tadpole.sh",
        "env_name": "dana-illumina-mag-bbmap",
        "roots": ["bbmap"],
        "source_label": "conda-meta (bbmap)",
    },
    {
        "crate_rel": "bbtools-rs/bbsplit-rs",
        "kind": "conda",
        "upstream_label": "BBTools bbsplit.sh / seal.sh",
        "env_name": "dana-illumina-mag-bbmap",
        "roots": ["bbmap"],
        "source_label": "conda-meta (bbmap)",
    },
    {
        "crate_rel": "bbtools-rs/bbvar-rs",
        "kind": "conda",
        "upstream_label": "BBTools callvariants.sh / pileup.sh",
        "env_name": "dana-illumina-mag-bbmap",
        "roots": ["bbmap"],
        "source_label": "conda-meta (bbmap)",
    },
    {
        "crate_rel": "bbtools-rs/dedupe-rs",
        "kind": "conda",
        "upstream_label": "BBTools dedupe.sh / reformat.sh",
        "env_name": "dana-illumina-mag-bbmap",
        "roots": ["bbmap"],
        "source_label": "conda-meta (bbmap)",
    },
    {
        "crate_rel": "bbtools-rs/sketch-rs",
        "kind": "conda",
        "upstream_label": "BBTools comparesketch.sh",
        "env_name": "dana-illumina-mag-bbmap",
        "roots": ["bbmap"],
        "source_label": "conda-meta (bbmap)",
    },
    {
        "crate_rel": "bcftools-rs",
        "kind": "conda",
        "upstream_label": "bcftools",
        "env_name": "dana-mag-strain",
        "roots": ["bcftools"],
        "source_label": "conda-meta (bcftools)",
    },
    {
        "crate_rel": "bedtools-rs",
        "kind": "conda",
        "upstream_label": "BEDTools",
        "env_name": "dana-mag-classify",
        "roots": ["bedtools"],
        "source_label": "conda-meta (bedtools)",
    },
    {
        "crate_rel": "bgc-defense-rs",
        "kind": "conda",
        "upstream_label": "DefenseFinder",
        "env_name": "dana-mag-genomic",
        "roots": ["defense-finder"],
        "source_label": "conda-meta (defense-finder)",
    },
    {
        "crate_rel": "binette-rs",
        "kind": "conda",
        "upstream_label": "Binette",
        "env_name": "dana-mag-binette",
        "roots": ["binette"],
        "source_label": "conda-meta (binette)",
    },
    {
        "crate_rel": "busco-euk-rs",
        "kind": "conda",
        "upstream_label": "BUSCO",
        "env_name": "parity-busco",
        "roots": ["busco"],
        "source_label": "conda-meta (busco)",
    },
    {
        "crate_rel": "checkm-rs",
        "kind": "conda",
        "upstream_label": "CheckM",
        "env_name": "dana-mag-derep",
        "roots": ["checkm-genome"],
        "source_label": "conda-meta (checkm-genome)",
    },
    {
        "crate_rel": "checkm2-rs",
        "kind": "conda",
        "upstream_label": "CheckM2",
        "env_name": "dana-mag-quality",
        "roots": ["checkm2"],
        "source_label": "conda-meta (checkm2)",
    },
    {
        "crate_rel": "comebin-rs",
        "kind": "conda",
        "upstream_label": "COMEBin",
        "env_name": "parity-comebin",
        "roots": ["comebin"],
        "source_label": "conda-meta (comebin)",
    },
    {
        "crate_rel": "covdepth-rs",
        "kind": "conda",
        "upstream_label": "MetaBAT2 jgi_summarize_bam_contig_depths",
        "env_name": "dana-illumina-mag-binning",
        "roots": ["metabat2"],
        "source_label": "conda-meta (metabat2)",
    },
    {
        "crate_rel": "danaseq-rs",
        "kind": "danaseq_stack",
        "upstream_label": "Nextflow + danaSeq conda stack",
        "env_name": "dana-mag-assembly",
        "roots": ["nextflow"],
        "source_label": "Nextflow + 22 danaSeq conda environments",
    },
    {
        "crate_rel": "dbg-asm-rs",
        "kind": "conda",
        "upstream_label": "MEGAHIT",
        "env_name": "dana-illumina-mag-megahit",
        "roots": ["megahit"],
        "source_label": "conda-meta (megahit)",
    },
    {
        "crate_rel": "diffexpr-rs",
        "kind": "conda",
        "upstream_label": "DESeq2",
        "env_name": "parity-diffexpr",
        "roots": ["bioconductor-deseq2"],
        "source_label": "conda-meta (bioconductor-deseq2)",
    },
    {
        "crate_rel": "ecodiv-rs",
        "kind": "apt",
        "upstream_label": "R vegan",
        "roots": ["r-cran-vegan"],
        "source_label": "dpkg / apt package metadata (r-cran-vegan)",
    },
    {
        "crate_rel": "eukscreen-rs",
        "kind": "conda",
        "upstream_label": "Tiara + Whokaryote",
        "env_name": "dana-mag-quality",
        "roots": ["tiara", "whokaryote"],
        "source_label": "pip METADATA + conda-meta (tiara, whokaryote)",
    },
    {
        "crate_rel": "fastprep-rs",
        "kind": "conda",
        "upstream_label": "fastp",
        "env_name": "parity-tools",
        "roots": ["fastp"],
        "source_label": "conda-meta (fastp)",
    },
    {
        "crate_rel": "fastqc-rs",
        "kind": "conda",
        "upstream_label": "FastQC",
        "env_name": "dana-illumina-mag-bbmap",
        "roots": ["fastqc"],
        "source_label": "conda-meta (fastqc)",
    },
    {
        "crate_rel": "fastsne-rs",
        "kind": "conda",
        "upstream_label": "UMAP + scikit-learn t-SNE",
        "env_name": "dana-mag-pathviz",
        "roots": ["umap-learn", "scikit-learn"],
        "source_label": "conda-meta (umap-learn, scikit-learn)",
    },
    {
        "crate_rel": "featcount-rs",
        "kind": "conda",
        "upstream_label": "Subread featureCounts",
        "env_name": "parity-tools",
        "roots": ["subread"],
        "source_label": "conda-meta (subread)",
    },
    {
        "crate_rel": "filtlong-rs",
        "kind": "conda",
        "upstream_label": "Filtlong",
        "env_name": "dana-mag-assembly",
        "roots": ["filtlong"],
        "source_label": "conda-meta (filtlong)",
    },
    {
        "crate_rel": "graph-close-rs",
        "kind": "conda",
        "upstream_label": "Unicycler",
        "env_name": "parity-unicycler",
        "roots": ["unicycler"],
        "source_label": "conda-meta (unicycler)",
    },
    {
        "crate_rel": "gtdb-place-rs",
        "kind": "conda",
        "upstream_label": "GTDB-Tk",
        "env_name": "gtdbtk",
        "roots": ["gtdbtk"],
        "source_label": "conda-meta (gtdbtk)",
    },
    {
        "crate_rel": "hmmscan-rs",
        "kind": "conda",
        "upstream_label": "HMMER3",
        "env_name": "dana-mag-classify",
        "roots": ["hmmer"],
        "source_label": "conda-meta (hmmer)",
    },
    {
        "crate_rel": "hyb-asm-rs",
        "kind": "conda",
        "upstream_label": "Polypolish + Pilon",
        "env_name": "parity-tools",
        "roots": ["polypolish", "pilon"],
        "source_label": "conda-meta (polypolish, pilon)",
    },
    {
        "crate_rel": "keggpath-rs",
        "kind": "conda",
        "upstream_label": "KEGG-Decoder + MinPath (GLPK)",
        "env_name": "dana-mag-pathviz",
        "roots": ["keggdecoder", "glpk"],
        "source_label": "pip METADATA + conda-meta (KEGGDecoder, glpk)",
    },
    {
        "crate_rel": "kofam-emapper-rs",
        "kind": "conda",
        "upstream_label": "KofamScan",
        "env_name": "dana-mag-classify",
        "roots": ["kofamscan"],
        "source_label": "conda-meta (kofamscan)",
    },
    {
        "crate_rel": "linclust-rs",
        "kind": "conda",
        "upstream_label": "MMseqs2",
        "env_name": "dana-mag-annotate",
        "roots": ["mmseqs2"],
        "source_label": "conda-meta (mmseqs2)",
    },
    {
        "crate_rel": "live-db-rs",
        "kind": "custom",
        "upstream_label": "Custom danaSeq tool",
        "custom_note": "SQLite multi-run rollup & live dashboard backend",
        "source_label": "Custom danaSeq crate (no standalone upstream binary)",
    },
    {
        "crate_rel": "lorbin-rs",
        "kind": "conda",
        "upstream_label": "LorBin",
        "env_name": "dana-mag-binning",
        "roots": ["lorbin"],
        "virtual_roots": {
            "lorbin": {
                "name": "LorBin",
                "version": "0.1.0",
                "depends": [
                    "python",
                    "pytorch",
                    "scikit-learn",
                    "numpy",
                    "pandas",
                    "biopython",
                    "samtools",
                    "hmmer",
                    "prodigal",
                ],
                "size_bytes": 0,
            }
        },
        "source_label": "installed package imports + conda-meta (LorBin)",
    },
    {
        "crate_rel": "lr-asm-rs",
        "kind": "conda",
        "upstream_label": "metaMDBG",
        "env_name": "dana-mag-assembly",
        "roots": ["metamdbg"],
        "source_label": "conda-meta (metamdbg)",
    },
    {
        "crate_rel": "lr-map-rs",
        "kind": "conda",
        "upstream_label": "minimap2",
        "env_name": "dana-mag-assembly",
        "roots": ["minimap2"],
        "source_label": "conda-meta (minimap2)",
    },
    {
        "crate_rel": "lr-polish-rs",
        "kind": "conda",
        "upstream_label": "Racon",
        "env_name": "parity-unicycler",
        "roots": ["racon"],
        "source_label": "conda-meta (racon)",
    },
    {
        "crate_rel": "magscot-rs",
        "kind": "conda",
        "upstream_label": "MAGScoT",
        "env_name": "dana-mag-binning",
        "roots": ["magscot"],
        "virtual_roots": {
            "magscot": {
                "name": "MAGScoT",
                "version": "1.0",
                "depends": ["python", "pandas", "hmmer", "prodigal"],
                "size_bytes": 0,
            }
        },
        "source_label": "danaSeq magscot.py runtime + conda-meta",
    },
    {
        "crate_rel": "maxbin-rs",
        "kind": "conda",
        "upstream_label": "MaxBin2",
        "env_name": "dana-mag-binning",
        "roots": ["maxbin2"],
        "source_label": "conda-meta (maxbin2)",
    },
    {
        "crate_rel": "metabat-rs",
        "kind": "conda",
        "upstream_label": "MetaBAT2",
        "env_name": "dana-illumina-mag-binning",
        "roots": ["metabat2"],
        "source_label": "conda-meta (metabat2)",
    },
    {
        "crate_rel": "metaeuk-rs",
        "kind": "conda",
        "upstream_label": "MetaEuk",
        "env_name": "dana-mag-classify",
        "roots": ["metaeuk"],
        "source_label": "conda-meta (metaeuk)",
    },
    {
        "crate_rel": "mge-scan-rs",
        "kind": "conda",
        "upstream_label": "geNomad + CheckV",
        "env_name": "dana-mag-quality",
        "roots": ["genomad", "checkv"],
        "source_label": "conda-meta (genomad, checkv)",
    },
    {
        "crate_rel": "msa-rs",
        "kind": "conda",
        "upstream_label": "MAFFT + MUSCLE",
        "env_name": "dana-mag-prokka",
        "roots": ["mafft", "muscle"],
        "source_label": "conda-meta (mafft, muscle)",
    },
    {
        "crate_rel": "multiqc-rs",
        "kind": "conda",
        "upstream_label": "MultiQC",
        "env_name": "parity-multiqc",
        "roots": ["multiqc"],
        "source_label": "conda-meta (multiqc)",
    },
    {
        "crate_rel": "myloasm-rs",
        "kind": "conda",
        "upstream_label": "myloasm",
        "env_name": "dana-mag-assembly",
        "roots": ["myloasm"],
        "source_label": "conda-meta (myloasm)",
    },
    {
        "crate_rel": "nclb-euk-rs",
        "kind": "custom",
        "upstream_label": "Custom danaSeq tool",
        "custom_note": "Eukaryotic / fungal MAG binning & megachimera peeling",
        "source_label": "Custom danaSeq crate (no standalone upstream binary)",
    },
    {
        "crate_rel": "nclb-peel-rs",
        "kind": "custom",
        "upstream_label": "Custom danaSeq tool",
        "custom_note": "Deterministic chimera peeling & orphan contig rescue",
        "source_label": "Custom danaSeq crate (no standalone upstream binary)",
    },
    {
        "crate_rel": "orfcall-rs",
        "kind": "conda",
        "upstream_label": "Prodigal",
        "env_name": "dana-mag-annotate",
        "roots": ["prodigal"],
        "source_label": "conda-meta (prodigal)",
    },
    {
        "crate_rel": "pangenome-rs",
        "kind": "conda",
        "upstream_label": "Panaroo",
        "env_name": "parity-panaroo",
        "roots": ["panaroo"],
        "source_label": "conda-meta (panaroo)",
    },
    {
        "crate_rel": "phylotree-rs",
        "kind": "conda",
        "upstream_label": "FastTree",
        "env_name": "dana-mag-gtdbtk",
        "roots": ["fasttree"],
        "source_label": "conda-meta (fasttree)",
    },
    {
        "crate_rel": "plasmid-link-rs",
        "kind": "custom",
        "upstream_label": "Custom danaSeq tool",
        "custom_note": "Multi-evidence plasmid & phage host-MAG linker",
        "source_label": "Custom danaSeq crate (no standalone upstream binary)",
    },
    {
        "crate_rel": "protalign-rs",
        "kind": "conda",
        "upstream_label": "DIAMOND",
        "env_name": "dana-mag-annotate",
        "roots": ["diamond"],
        "source_label": "conda-meta (diamond)",
    },
    {
        "crate_rel": "quast-rs",
        "kind": "conda",
        "upstream_label": "QUAST",
        "env_name": "parity-tools",
        "roots": ["quast"],
        "source_label": "conda-meta (quast)",
    },
    {
        "crate_rel": "quickclade-rs",
        "kind": "conda",
        "upstream_label": "BBTools quickclade.sh",
        "env_name": "dana-illumina-mag-bbmap",
        "roots": ["bbmap"],
        "source_label": "conda-meta (bbmap)",
    },
    {
        "crate_rel": "rrna-sort-rs",
        "kind": "conda",
        "upstream_label": "Barrnap",
        "env_name": "dana-mag-classify",
        "roots": ["barrnap"],
        "source_label": "conda-meta (barrnap)",
    },
    {
        "crate_rel": "salmon-rs",
        "kind": "conda",
        "upstream_label": "Salmon",
        "env_name": "parity-tools",
        "roots": ["salmon"],
        "source_label": "conda-meta (salmon)",
    },
    {
        "crate_rel": "samtools-rs",
        "kind": "conda",
        "upstream_label": "samtools",
        "env_name": "dana-illumina-mag-bbmap",
        "roots": ["samtools"],
        "source_label": "conda-meta (samtools)",
    },
    {
        "crate_rel": "semibin-rs",
        "kind": "conda",
        "upstream_label": "SemiBin2",
        "env_name": "SemiBin",
        "roots": ["semibin"],
        "source_label": "conda-meta (semibin)",
    },
    {
        "crate_rel": "seqkit-rs",
        "kind": "conda",
        "upstream_label": "SeqKit",
        "env_name": "rnafind",
        "roots": ["seqkit"],
        "source_label": "conda-meta (seqkit)",
    },
    {
        "crate_rel": "skani-coverm-rs",
        "kind": "conda",
        "upstream_label": "skani + CoverM",
        "env_name": "flye",
        "roots": ["skani", "coverm"],
        "source_label": "conda-meta (skani, coverm)",
    },
    {
        "crate_rel": "snv-phase-rs",
        "kind": "conda",
        "upstream_label": "inStrain",
        "env_name": "dana-mag-strain",
        "roots": ["instrain"],
        "source_label": "pip METADATA + conda-meta (inStrain)",
    },
    {
        "crate_rel": "strobe-rs",
        "kind": "conda",
        "upstream_label": "strobealign",
        "env_name": "dana-mag-assembly",
        "roots": ["strobealign"],
        "source_label": "conda-meta (strobealign)",
    },
    {
        "crate_rel": "taxkmer-rs",
        "kind": "conda",
        "upstream_label": "Kraken2",
        "env_name": "dana-mag-classify",
        "roots": ["kraken2"],
        "source_label": "conda-meta (kraken2)",
    },
    {
        "crate_rel": "vamb-rs",
        "kind": "conda",
        "upstream_label": "VAMB",
        "env_name": "vamb",
        "roots": ["vamb"],
        "source_label": "conda-meta (vamb)",
    },
    {
        "crate_rel": "vamb-tax-rs",
        "kind": "conda",
        "upstream_label": "TaxVAMB (vamb)",
        "env_name": "vamb",
        "roots": ["vamb"],
        "source_label": "conda-meta (vamb)",
    },
    {
        "crate_rel": "vizprep-rs",
        "kind": "custom",
        "upstream_label": "Custom danaSeq tool",
        "custom_note": "danaSeq visualization preprocessing & unbinned star-metrics",
        "source_label": "Custom danaSeq crate (no standalone upstream binary)",
    },
]


# High-signal packages prioritized when choosing clean node labels on the DAG
PRIORITY_LABEL_PKGS = {
    "python", "pytorch", "libtorch", "tensorflow", "keras", "lightgbm", "scikit-learn",
    "xgboost", "numba", "llvmlite", "numpy", "scipy", "pandas", "matplotlib", "matplotlib-base",
    "seaborn", "plotly", "biopython", "pysam", "networkx", "h5py", "igraph", "scikit-bio",
    "openjdk", "perl", "ruby", "r-base", "r-base-core", "nodejs", "k8", "glpk",
    "prodigal", "pyrodigal", "hmmer", "pyhmmer", "diamond", "blast", "mmseqs2", "minimap2",
    "samtools", "bcftools", "bedtools", "bowtie2", "bwa", "spades", "racon", "pilon",
    "strobealign", "fasttree", "mafft", "muscle", "aragorn", "barrnap", "trnascan-se",
    "infernal", "minced", "metaeuk", "augustus", "sepp", "pplacer", "fastani", "mash",
    "skani", "coverm", "checkm-genome", "checkm2", "genomad", "checkv", "fraggenescan",
    "idba", "parallel", "circos", "pigz", "pbzip2", "libqt5core5t64", "libqt5gui5t64",
    "libqt5widgets5t64", "libqt5svg5", "cuda-cudart", "libcublas", "libcudnn", "mkl",
    "libopenblas", "openblas", "htslib", "libstdcxx", "libgcc", "libgfortran5",
    "bioconductor-summarizedexperiment", "bioconductor-genomicranges",
    "bioconductor-biocparallel", "bioconductor-s4vectors", "r-ggplot2", "r-rcpp",
    "r-cran-mgcv", "r-cran-mass", "r-cran-permute", "r-cran-cluster", "r-cran-lattice",
    "nextflow", "curl", "bash", "coreutils", "triton", "nccl", "rich", "jinja2",
    "pydantic", "click", "tqdm", "joblib", "requests", "skorch", "umap-learn",
    "macsyfinder", "pyrodigal-gv", "taxopy", "pyfastx", "polypolish", "dashing",
}

HEAVY_RUNTIME_PKGS = {
    "python", "pytorch", "libtorch", "tensorflow", "keras", "lightgbm", "scikit-learn",
    "openjdk", "perl", "ruby", "r-base", "r-base-core", "nodejs", "k8",
    "libqt5core5t64", "libqt5gui5t64", "libqt5widgets5t64", "cuda-cudart", "libcublas",
    "libcudnn", "triton", "nccl", "numba", "llvmlite", "mkl", "libopenblas",
}

ECOSYSTEM_COLORS = {
    "Python / ML": "#eb6834",
    "R / Bioconductor": "#7c5cbf",
    "Java / JVM": "#d97706",
    "C / C++ / Perl / Go": "#2a78d6",
}


# ---------------------------------------------------------------------------
# Environment & metadata loaders
# ---------------------------------------------------------------------------
def discover_conda_envs(env_roots: list[str]) -> dict[str, list[Path]]:
    """Map env basename -> list of matching env paths."""
    found: dict[str, list[Path]] = defaultdict(list)
    for root in env_roots:
        rp = Path(root)
        if not rp.is_dir():
            continue
        for child in sorted(rp.iterdir()):
            if child.is_dir() and (child / "conda-meta").is_dir():
                found[child.name].append(child)
    return found


def load_conda_env(env_dir: Path) -> tuple[dict[str, dict[str, Any]], dict[str, dict[str, Any]]]:
    """Load conda-meta/*.json and site-packages/*.dist-info/METADATA for one conda env."""
    pkgs: dict[str, dict[str, Any]] = {}
    for jf in (env_dir / "conda-meta").glob("*.json"):
        try:
            d = json.loads(jf.read_text(encoding="utf-8"))
        except Exception:
            continue
        name = d["name"].lower()
        paths = d.get("paths_data", {}).get("paths", [])
        uncomp = sum(
            (p.get("size_in_bytes", 0) or 0)
            for p in paths
            if p.get("path_type") != "softlink"
        )
        if uncomp == 0:
            uncomp = d.get("size", 0) or 0
        pkgs[name] = {
            "name": d["name"],
            "version": str(d.get("version", "")),
            "depends": list(d.get("depends", [])),
            "size_bytes": int(uncomp),
            "channel": str(d.get("channel", "")),
        }

    pip_meta: dict[str, dict[str, Any]] = {}
    for md in glob.glob(str(env_dir / "lib" / "python*" / "site-packages" / "*.dist-info" / "METADATA")):
        pname, pver = "", ""
        pdeps: list[str] = []
        try:
            text = Path(md).read_text(encoding="utf-8", errors="ignore")
        except Exception:
            continue
        for line in text.splitlines():
            if line.startswith("Name:") and not pname:
                pname = line.split(":", 1)[1].strip()
            elif line.startswith("Version:") and not pver:
                pver = line.split(":", 1)[1].strip()
            elif line.startswith("Requires-Dist:"):
                val = line.split(":", 1)[1].strip()
                if "extra ==" in val or "extra==" in val:
                    continue
                val = val.split(";")[0].strip()
                m = re.match(r"([A-Za-z0-9_.-]+)", val)
                if m:
                    pdeps.append(m.group(1).lower().replace("_", "-"))
        if pname:
            norm = pname.lower().replace("_", "-")
            pip_meta[norm] = {
                "name": pname,
                "version": pver,
                "depends": pdeps,
                "size_bytes": 0,
                "channel": "pip",
            }
    return pkgs, pip_meta


def trace_conda_graph(
    env_dir: Path,
    roots: list[str],
    virtual_roots: dict[str, dict[str, Any]] | None,
    env_cache: dict[Path, tuple[dict[str, dict[str, Any]], dict[str, dict[str, Any]]]],
) -> dict[str, Any]:
    """Trace exact transitive DAG from roots inside env_dir."""
    if env_dir not in env_cache:
        env_cache[env_dir] = load_conda_env(env_dir)
    pkgs, pip_meta = env_cache[env_dir]
    norm_map = {k.replace("_", "-"): k for k in pkgs}
    aliases = {
        "torch": "pytorch",
        "sklearn": "scikit-learn",
        "scikit-learn": "scikit-learn",
        "pillow": "pillow",
        "pyyaml": "pyyaml",
        "biopython": "biopython",
        "beautifulsoup4": "beautifulsoup4",
        "plotly": "plotly",
    }

    def resolve(name: str) -> tuple[str | None, dict[str, Any] | None]:
        nl = name.lower().strip()
        if virtual_roots and nl in virtual_roots:
            return nl, virtual_roots[nl]
        if nl in pkgs:
            return nl, pkgs[nl]
        nd = nl.replace("_", "-")
        if nd in aliases and aliases[nd] in pkgs:
            k = aliases[nd]
            return k, pkgs[k]
        if nd in norm_map:
            k = norm_map[nd]
            return k, pkgs[k]
        if nd in pip_meta:
            return f"pip:{nd}", pip_meta[nd]
        return None, None

    visited: dict[str, dict[str, Any]] = {}
    depths: dict[str, int] = {}
    edges: set[tuple[str, str]] = set()
    q: deque[str] = deque()
    root_keys: list[str] = []

    for r in roots:
        rk, rinfo = resolve(r)
        if rk is None or rinfo is None:
            raise ValueError(f"Root package '{r}' not found in conda env '{env_dir.name}'")
        root_keys.append(rk)
        if rk not in visited:
            visited[rk] = rinfo
            depths[rk] = 0
            q.append(rk)

    while q:
        u = q.popleft()
        for spec in visited[u].get("depends", []):
            dn = spec.strip().split()[0].lower()
            if not dn or dn.startswith("__"):
                continue
            vk, vinfo = resolve(dn)
            if vk is None or vinfo is None or vk == u:
                continue
            edges.add((u, vk))
            if vk not in visited:
                visited[vk] = vinfo
                depths[vk] = depths[u] + 1
                q.append(vk)

    return finalize_graph(visited, depths, edges, root_keys)


def trace_apt_graph(roots: list[str]) -> dict[str, Any]:
    """Trace exact transitive DAG from Debian/Ubuntu apt-cache package metadata."""
    info_cache: dict[str, dict[str, Any] | None] = {}

    def fetch_batch(pkg_names: list[str]) -> None:
        missing = [p for p in pkg_names if p not in info_cache]
        if not missing:
            return
        res = subprocess.run(
            ["apt-cache", "show"] + missing,
            capture_output=True,
            text=True,
            check=False,
        )
        parsed: dict[str, dict[str, Any]] = {}
        for stanza in res.stdout.split("\n\n"):
            if not stanza.strip():
                continue
            pname, pver, psz = "", "", 0
            deps_raw: list[str] = []
            for line in stanza.splitlines():
                if line.startswith("Package:"):
                    pname = line.split(":", 1)[1].strip()
                elif line.startswith("Version:"):
                    pver = line.split(":", 1)[1].strip()
                elif line.startswith("Installed-Size:"):
                    try:
                        psz = int(line.split(":", 1)[1].strip()) * 1024
                    except ValueError:
                        pass
                elif line.startswith("Depends:") or line.startswith("Pre-Depends:"):
                    deps_raw.append(line.split(":", 1)[1].strip())
            if pname and pname not in parsed:
                deps: list[str] = []
                for raw in deps_raw:
                    for item in raw.split(","):
                        # Choose first concrete alternative in "a | b"
                        alt = item.split("|")[0].strip()
                        m = re.match(r"([a-z0-9.+_-]+)", alt)
                        if m:
                            deps.append(m.group(1))
                parsed[pname] = {
                    "name": pname,
                    "version": pver.split("-")[0],
                    "depends": deps,
                    "size_bytes": psz,
                    "channel": "apt",
                }
        for p in missing:
            info_cache[p] = parsed.get(p)

    visited: dict[str, dict[str, Any]] = {}
    depths: dict[str, int] = {}
    edges: set[tuple[str, str]] = set()
    root_keys: list[str] = []

    fetch_batch(roots)
    frontier: list[str] = []
    for r in roots:
        rinfo = info_cache.get(r)
        if not rinfo:
            raise ValueError(f"apt package '{r}' not found via apt-cache show")
        root_keys.append(r)
        visited[r] = rinfo
        depths[r] = 0
        frontier.append(r)

    while frontier:
        next_names: list[str] = []
        for u in frontier:
            for dep in visited[u].get("depends", []):
                if dep not in info_cache:
                    next_names.append(dep)
        if next_names:
            fetch_batch(sorted(set(next_names)))
        next_frontier: list[str] = []
        for u in frontier:
            for dep in visited[u].get("depends", []):
                dinfo = info_cache.get(dep)
                if not dinfo or dep == u:
                    continue
                edges.add((u, dep))
                if dep not in visited:
                    visited[dep] = dinfo
                    depths[dep] = depths[u] + 1
                    next_frontier.append(dep)
        frontier = next_frontier

    return finalize_graph(visited, depths, edges, root_keys)


def trace_danaseq_stack(
    danaseq_env_roots: list[str],
    env_cache: dict[Path, tuple[dict[str, dict[str, Any]], dict[str, dict[str, Any]]]],
) -> dict[str, Any]:
    """Build exact multi-environment Nextflow + conda danaSeq stack DAG."""
    env_dirs: list[tuple[str, Path]] = []
    seen_env_labels: set[str] = set()
    for root in danaseq_env_roots:
        rp = Path(root)
        if not rp.is_dir():
            continue
        suite = rp.parent.name
        for child in sorted(rp.iterdir()):
            if child.is_dir() and (child / "conda-meta").is_dir():
                label = f"{suite}/{child.name}"
                if label not in seen_env_labels:
                    seen_env_labels.add(label)
                    env_dirs.append((label, child))

    if not env_dirs:
        raise ValueError("No danaSeq conda environments found for danaseq-rs stack")

    visited: dict[str, dict[str, Any]] = {}
    depths: dict[str, int] = {}
    edges: set[tuple[str, str]] = set()

    # Find Nextflow version from any env containing it
    nf_version = "25.10.4"
    for _, ed in env_dirs:
        if ed not in env_cache:
            env_cache[ed] = load_conda_env(ed)
        pkgs, _ = env_cache[ed]
        if "nextflow" in pkgs:
            nf_version = pkgs["nextflow"]["version"]
            break

    root_key = "nextflow"
    visited[root_key] = {
        "name": "nextflow",
        "version": nf_version,
        "depends": [],
        "size_bytes": 0,
        "channel": "bioconda",
    }
    depths[root_key] = 0

    unique_pkgs: dict[str, dict[str, Any]] = {}
    total_instances = 0
    total_env_bytes = 0
    env_names_clean: list[str] = []

    for label, ed in env_dirs:
        if ed not in env_cache:
            env_cache[ed] = load_conda_env(ed)
        pkgs, _ = env_cache[ed]
        env_short = ed.name
        env_key = f"env:{label}"
        env_names_clean.append(label)
        visited[env_key] = {
            "name": env_short,
            "version": f"{len(pkgs)} pkgs",
            "depends": [],
            "size_bytes": 0,
            "channel": "conda-env",
        }
        depths[env_key] = 1
        edges.add((root_key, env_key))

        for pname, pinfo in pkgs.items():
            total_instances += 1
            total_env_bytes += pinfo["size_bytes"]
            if pname not in unique_pkgs or pinfo["size_bytes"] > unique_pkgs[pname]["size_bytes"]:
                unique_pkgs[pname] = pinfo

    # Attach unique packages to their depth inside the multi-env stack
    # Priority/high-level packages at depth 2, underlying transitive libs at depth 3
    for label, ed in env_dirs:
        pkgs, _ = env_cache[ed]
        env_key = f"env:{label}"
        # Determine which packages in this env are "top-level" (zero in-degree inside env)
        indeg: Counter[str] = Counter()
        for pname, pinfo in pkgs.items():
            for sp in pinfo["depends"]:
                dn = sp.strip().split()[0].lower()
                if dn in pkgs and dn != pname:
                    indeg[dn] += 1
        for pname, pinfo in pkgs.items():
            if pname == root_key:
                continue
            if pname not in visited:
                visited[pname] = unique_pkgs[pname]
                depths[pname] = 2 if indeg[pname] == 0 else 3
            else:
                if indeg[pname] == 0 and depths[pname] > 2:
                    depths[pname] = 2
            if indeg[pname] == 0:
                edges.add((env_key, pname))
            for sp in pinfo["depends"]:
                dn = sp.strip().split()[0].lower()
                if dn in unique_pkgs and dn != pname and dn != root_key:
                    edges.add((pname, dn))

    # Count only real packages (excluding synthetic env:* nodes) for transitive package stats
    real_pkg_nodes = {k: v for k, v in visited.items() if not k.startswith("env:") and k != root_key}
    unique_bytes = sum(v["size_bytes"] for v in unique_pkgs.values())

    res = finalize_graph(visited, depths, edges, [root_key])
    # Override package counts so env:* grouping nodes aren't counted as packages
    res["n_direct"] = len(env_dirs)
    res["direct_deps"] = sorted(env_names_clean)
    res["n_transitive"] = len(unique_pkgs)
    res["n_envs"] = len(env_dirs)
    res["total_pkg_instances"] = total_instances
    res["installed_mb"] = round(unique_bytes / 1e6, 1)
    res["total_env_installed_mb"] = round(total_env_bytes / 1e6, 1)
    res["root_version"] = nf_version
    return res


def detect_runtimes(pkg_names: set[str], primary_kind: str, root_names: list[str]) -> tuple[list[str], str]:
    """Infer exact human-readable runtimes and primary overview ecosystem bucket."""
    names = {p.lower().replace("pip:", "") for p in pkg_names}
    roots = {r.lower() for r in root_names}
    runtimes: list[str] = []

    has_py = any(p == "python" or p.startswith("python-") for p in names)
    has_torch = any(p in names for p in ("pytorch", "libtorch"))
    has_tf = any(p in names for p in ("tensorflow", "keras"))
    has_lgbm = "lightgbm" in names
    has_sklearn = "scikit-learn" in names
    has_cuda = any(p.startswith(("cuda-", "libcublas", "libcudnn")) for p in names)
    has_r = any(p in names for p in ("r-base", "r-base-core"))
    has_java = any("openjdk" in p or p == "java-jdk" for p in names)
    has_perl = "perl" in names
    has_ruby = "ruby" in names
    has_qt = any(p.startswith(("libqt5", "qt-", "qt6")) for p in names)
    has_js = any(p in names for p in ("nodejs", "k8"))
    has_cpp = any(
        p in names or p.startswith(("libstdcxx", "libstdc++", "libgcc", "gcc"))
        for p in ("libstdcxx", "libstdc++6", "libgcc", "libc6", "libgfortran5")
    )

    if primary_kind == "danaseq_stack":
        return ["Nextflow (JVM)", "Python / ML", "R", "Perl", "C/C++"], "Python / ML"

    if has_py:
        runtimes.append("Python")
    if has_torch:
        runtimes.append("PyTorch")
    if has_tf:
        runtimes.append("TensorFlow")
    if has_lgbm:
        runtimes.append("LightGBM")
    if has_sklearn and not (has_torch or has_tf):
        runtimes.append("scikit-learn")
    if has_cuda:
        runtimes.append("CUDA")
    if has_r:
        runtimes.append("R")
    if has_java:
        runtimes.append("Java (JVM)")
    if has_ruby:
        runtimes.append("Ruby")
    if has_perl:
        runtimes.append("Perl")
    if has_qt:
        runtimes.append("Qt5 / X11")
    if has_js and not has_py:
        runtimes.append("k8/V8 JS")
    if "seqkit" in roots and len(names) <= 1:
        runtimes = ["Go (static binary)"]
    elif has_cpp or not runtimes:
        runtimes.append("C/C++")

    # Determine primary ecosystem bucket for overview.svg
    if has_r and any(r.startswith(("bioconductor-", "r-")) for r in roots):
        bucket = "R / Bioconductor"
    elif has_java and (any(r in ("bbmap", "fastqc", "pilon", "nextflow") for r in roots) or not has_py):
        bucket = "Java / JVM"
    elif has_py or has_torch or has_tf:
        bucket = "Python / ML"
    else:
        bucket = "C / C++ / Perl / Go"

    return runtimes, bucket


def finalize_graph(
    visited: dict[str, dict[str, Any]],
    depths: dict[str, int],
    edges: set[tuple[str, str]],
    root_keys: list[str],
) -> dict[str, Any]:
    """Compute summary metrics and serialize nodes/edges cleanly."""
    direct_keys = sorted({v for u, v in edges if depths.get(u, 99) == 0 and depths.get(v, 0) > 0})
    trans_keys = [k for k, dp in depths.items() if dp > 0]
    total_bytes = sum(v.get("size_bytes", 0) for v in visited.values())
    root_versions = [visited[r]["version"] for r in root_keys if r in visited and visited[r].get("version")]
    version_str = " + ".join(root_versions) if len(root_versions) > 1 else (root_versions[0] if root_versions else "")

    indeg: Counter[str] = Counter()
    outdeg: Counter[str] = Counter()
    for u, v in edges:
        outdeg[u] += 1
        indeg[v] += 1

    nodes_out = []
    for k, info in sorted(visited.items(), key=lambda kv: (depths[kv[0]], kv[0])):
        nodes_out.append(
            {
                "id": k,
                "name": info["name"],
                "version": info.get("version", ""),
                "depth": depths[k],
                "size_bytes": info.get("size_bytes", 0),
                "in_degree": indeg[k],
                "out_degree": outdeg[k],
            }
        )

    return {
        "roots": root_keys,
        "root_version": version_str,
        "n_nodes": len(visited),
        "n_direct": len(direct_keys),
        "n_transitive": len(trans_keys),
        "n_edges": len(edges),
        "max_depth": max(depths.values()) if depths else 0,
        "installed_mb": round(total_bytes / 1e6, 1),
        "direct_deps": [visited[k]["name"] for k in direct_keys],
        "nodes": nodes_out,
        "edges": sorted(edges),
    }


# ---------------------------------------------------------------------------
# Rust crate metadata inspector
# ---------------------------------------------------------------------------
def inspect_rust_crate(repo_root: Path, crate_rel: str, bin_root: Path | None) -> dict[str, Any]:
    """Inspect Cargo.toml external dependencies and optional compiled binary size / ldd libs."""
    crate_dir = repo_root / crate_rel
    crate_name = crate_dir.name
    cargo_path = crate_dir / "Cargo.toml"
    cargo_txt = cargo_path.read_text(encoding="utf-8")

    # Count external crates.io dependencies in [dependencies]
    in_deps = False
    ext_deps: list[str] = []
    edition = "2021"
    crate_version = "0.1.0"
    for line in cargo_txt.splitlines():
        s = line.strip()
        if s.startswith("edition"):
            m = re.search(r'"([^"]+)"', s)
            if m:
                edition = m.group(1)
        elif s.startswith("version") and not in_deps:
            m = re.search(r'"([^"]+)"', s)
            if m:
                crate_version = m.group(1)
        if s.startswith("["):
            in_deps = s == "[dependencies]" or s.startswith("[dependencies.")
            continue
        if in_deps and s and not s.startswith("#"):
            ext_deps.append(s.split("=")[0].strip())

    # Inspect binary size and ldd shared libraries if available
    bin_bytes = 0
    shared_libs: list[str] = []
    if bin_root is not None:
        candidates = [
            bin_root / crate_rel / "target" / "release" / crate_name,
            bin_root / "bin" / crate_name,
            bin_root / crate_name,
        ]
        bin_path = next((p for p in candidates if p.exists()), None)
        if bin_path is not None:
            real_bin = bin_path.resolve()
            bin_bytes = real_bin.stat().st_size
            try:
                out = subprocess.check_output(["ldd", str(real_bin)], text=True, stderr=subprocess.STDOUT)
                for line in out.splitlines():
                    tok = line.strip().split()[0] if line.strip() else ""
                    if not tok or tok.startswith("linux-vdso") or "ld-linux" in tok:
                        continue
                    if "=>" in line:
                        shared_libs.append(tok)
            except Exception:
                pass

    shared_libs = sorted(set(shared_libs))
    sys_c_libs = [l for l in shared_libs if l.startswith(("libz.", "libdeflate.", "libsqlite3."))]
    os_base_libs = [l for l in shared_libs if l not in sys_c_libs]

    return {
        "crate_name": crate_name,
        "crate_rel": crate_rel,
        "version": crate_version,
        "edition": edition,
        "external_crates": len(ext_deps),
        "external_crate_list": ext_deps,
        "binary_bytes": bin_bytes,
        "binary_mb": round(bin_bytes / 1e6, 2) if bin_bytes else 0.0,
        "shared_libs": shared_libs,
        "os_base_libs": os_base_libs,
        "sys_c_libs": sys_c_libs,
    }


# ---------------------------------------------------------------------------
# Formatting helpers
# ---------------------------------------------------------------------------
def fmt_size_mb(mb: float) -> str:
    if mb >= 1000.0:
        return f"{mb / 1000.0:.2f} GB" if mb < 10000.0 else f"{mb / 1000.0:.1f} GB"
    if mb >= 10.0:
        return f"{mb:.0f} MB"
    if mb >= 1.0:
        return f"{mb:.1f} MB"
    if mb > 0:
        return f"{mb:.2f} MB"
    return "—"


def esc(s: str) -> str:
    return html.escape(s, quote=True)


def short_label(name: str, maxlen: int = 16) -> str:
    if name.startswith("bioconductor-") and len(name) > maxlen:
        name = "bioc:" + name[len("bioconductor-"):]
    if len(name) <= maxlen:
        return name
    return name[: maxlen - 1] + "…"


# ---------------------------------------------------------------------------
# Per-Crate SVG Renderer
# ---------------------------------------------------------------------------
def render_crate_svg(record: dict[str, Any]) -> str:
    W, H = 920, 434
    rust = record["rust"]
    up = record["upstream"]
    kind = record["kind"]
    crate_name = rust["crate_name"]
    eco_color = ECOSYSTEM_COLORS.get(up.get("ecosystem", "C / C++ / Perl / Go"), "#eb6834")

    parts: list[str] = []
    parts.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" '
        f'width="{W}" height="{H}" role="img" '
        f'aria-label="{esc(crate_name)} upstream vs Rust dependency comparison">'
    )
    parts.append(
        """<defs>
  <style>
    text { font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Helvetica, Arial, sans-serif; }
    .mono { font-family: ui-monospace, SFMono-Regular, Menlo, Monaco, Consolas, monospace; }
  </style>
  <filter id="shadow" x="-20%" y="-20%" width="140%" height="140%">
    <feDropShadow dx="0" dy="1.5" stdDeviation="2.5" flood-color="#14232c" flood-opacity="0.12"/>
  </filter>
  <filter id="glow-green" x="-30%" y="-30%" width="160%" height="160%">
    <feDropShadow dx="0" dy="2" stdDeviation="4" flood-color="#1baf7a" flood-opacity="0.28"/>
  </filter>
</defs>"""
    )

    # Outer light card (legible on both light and dark GitHub themes)
    parts.append(
        f'<rect x="1" y="1" width="{W - 2}" height="{H - 2}" rx="12" fill="#ffffff" stroke="#d8e2e8" stroke-width="1.5"/>'
    )

    # Top header bar (single text element avoids tspan x-reset issues in some SVG renderers)
    parts.append(
        f'<text x="22" y="34" font-size="15.5" font-weight="700" fill="#14232c">'
        f'{esc(crate_name)} — Dependency Graph Comparison</text>'
    )

    # Top-right summary pill
    if kind == "custom":
        pill_txt = "Custom danaSeq tool · 0 crates.io deps"
        pill_bg, pill_stroke, pill_fg = "#eef6ff", "#bfdbfe", "#1d4ed8"
    elif kind == "danaseq_stack":
        pill_txt = f"{up['n_transitive']} unique pkgs ({up['n_envs']} envs) vs. 0 crates.io deps"
        pill_bg, pill_stroke, pill_fg = "#ecfdf5", "#a7f3d0", "#047857"
    elif up["n_transitive"] == 0:
        pill_txt = f"Static Go ({fmt_size_mb(up['installed_mb'])}) vs. {rust['binary_mb']:.2f} MB Rust"
        pill_bg, pill_stroke, pill_fg = "#ecfdf5", "#a7f3d0", "#047857"
    else:
        pill_txt = f"{up['n_transitive']} transitive pkgs vs. 0 crates.io deps"
        pill_bg, pill_stroke, pill_fg = "#ecfdf5", "#a7f3d0", "#047857"

    pw = max(196, len(pill_txt) * 6.5 + 26)
    px = W - 20 - pw
    parts.append(
        f'<rect x="{px:.1f}" y="14" width="{pw:.1f}" height="28" rx="14" fill="{pill_bg}" stroke="{pill_stroke}" stroke-width="1"/>'
    )
    parts.append(
        f'<text x="{px + pw / 2:.1f}" y="32" text-anchor="middle" font-size="11.2" font-weight="600" fill="{pill_fg}">{esc(pill_txt)}</text>'
    )

    # Subtle separator line
    parts.append(f'<line x1="20" y1="54" x2="{W - 20}" y2="54" stroke="#e8eef2" stroke-width="1"/>')

    # ---------------- LEFT PANEL (Upstream) ----------------
    lx, ly, lw, lh = 20, 66, 540, 306
    parts.append(
        f'<rect x="{lx}" y="{ly}" width="{lw}" height="{lh}" rx="10" fill="#fafbfc" stroke="#dde5eb" stroke-width="1"/>'
    )

    if kind == "custom":
        up_title = "Upstream: No standalone upstream binary"
        badge_txt = "Custom danaSeq crate"
        badge_bg, badge_fg = "#f1f5f9", "#475569"
    else:
        ver_disp = f" {up['root_version']}" if up.get("root_version") else ""
        up_title = f"Upstream: {up['label']}{ver_disp}"
        if len(up_title) > 54:
            up_title = up_title[:53] + "…"
        if kind == "danaseq_stack":
            badge_txt = f"{up['n_envs']} conda envs · {up['n_transitive']} pkgs"
        else:
            badge_txt = f"{up['n_transitive']} transitive pkg" + ("s" if up["n_transitive"] != 1 else "")
        badge_bg, badge_fg = "#fff3ed", "#c2410c"

    parts.append(
        f'<text x="{lx + 14}" y="{ly + 24}" font-size="12.5" font-weight="700" fill="#14232c">{esc(up_title)}</text>'
    )
    bw = max(92, len(badge_txt) * 6.3 + 18)
    parts.append(
        f'<rect x="{lx + lw - 12 - bw:.1f}" y="{ly + 9}" width="{bw:.1f}" height="21" rx="10.5" fill="{badge_bg}"/>'
    )
    parts.append(
        f'<text x="{lx + lw - 12 - bw / 2:.1f}" y="{ly + 23.5}" text-anchor="middle" font-size="10.5" font-weight="600" fill="{badge_fg}">{esc(badge_txt)}</text>'
    )

    # Render graph content inside left panel: area (lx+10 .. lx+lw-10, ly+38 .. ly+lh-10)
    if kind == "custom":
        cx, cy = lx + lw / 2, ly + lh / 2 + 12
        parts.append(
            f'<rect x="{cx - 190:.0f}" y="{cy - 54:.0f}" width="380" height="108" rx="10" '
            f'fill="#ffffff" stroke="#cbd5e1" stroke-width="1.5" stroke-dasharray="6 4"/>'
        )
        parts.append(
            f'<text x="{cx:.0f}" y="{cy - 14:.0f}" text-anchor="middle" font-size="13.5" font-weight="700" fill="#334155">'
            f'Custom danaSeq tool</text>'
        )
        parts.append(
            f'<text x="{cx:.0f}" y="{cy + 8:.0f}" text-anchor="middle" font-size="11.5" fill="#64748b">'
            f'No standalone upstream binary or conda package</text>'
        )
        parts.append(
            f'<text x="{cx:.0f}" y="{cy + 30:.0f}" text-anchor="middle" font-size="10.5" fill="#475569">'
            f'{esc(record.get("custom_note", ""))}</text>'
        )
    else:
        parts.extend(_render_upstream_dag(up, lx + 10, ly + 38, lw - 20, lh - 46, eco_color, kind))

    # ---------------- CENTER ARROW ----------------
    ax, ay = 579, ly + lh / 2
    parts.append(
        f'<circle cx="{ax}" cy="{ay:.1f}" r="13" fill="#ffffff" stroke="#d8e2e8" stroke-width="1.2"/>'
    )
    parts.append(
        f'<path d="M {ax - 5} {ay:.1f} L {ax + 4} {ay:.1f} M {ax + 1} {ay - 3.5:.1f} L {ax + 5} {ay:.1f} L {ax + 1} {ay + 3.5:.1f}" '
        f'fill="none" stroke="#1baf7a" stroke-width="2" stroke-linecap="round" stroke-linejoin="round"/>'
    )

    # ---------------- RIGHT PANEL (Rust) ----------------
    rx, ry, rw, rh = 598, 66, 302, 306
    parts.append(
        f'<rect x="{rx}" y="{ry}" width="{rw}" height="{rh}" rx="10" fill="#f4fbf8" stroke="#a7e3cb" stroke-width="1.2"/>'
    )
    parts.append(
        f'<text x="{rx + 14}" y="{ry + 24}" font-size="12.5" font-weight="700" fill="#14232c">Rust: {esc(crate_name)}</text>'
    )
    parts.append(
        f'<rect x="{rx + rw - 92}" y="{ry + 9}" width="80" height="21" rx="10.5" fill="#dcfce7"/>'
    )
    parts.append(
        f'<text x="{rx + rw - 52}" y="{ry + 23.5}" text-anchor="middle" font-size="10.5" font-weight="700" fill="#047857">0 crates.io</text>'
    )

    rcx, rcy = rx + rw / 2, ry + 108
    # Soft concentric mint halo around single Rust node (solid pastel fill renders consistently everywhere)
    parts.append(
        f'<circle cx="{rcx:.1f}" cy="{rcy:.1f}" r="40" fill="#d1fae5"/>'
    )
    parts.append(
        f'<circle cx="{rcx:.1f}" cy="{rcy:.1f}" r="27" fill="#1baf7a" stroke="#ffffff" stroke-width="3" filter="url(#glow-green)"/>'
    )
    parts.append(
        f'<text x="{rcx:.1f}" y="{rcy + 4:.1f}" text-anchor="middle" font-size="11" font-weight="700" fill="#ffffff">std</text>'
    )

    # Crate name + binary badge
    parts.append(
        f'<text x="{rcx:.1f}" y="{rcy + 56:.1f}" text-anchor="middle" font-size="13" font-weight="700" fill="#14232c" class="mono">{esc(crate_name)}</text>'
    )
    bin_sub = f"Rust {rust['edition']} · std only · {rust['binary_mb']:.2f} MB ELF"
    parts.append(
        f'<text x="{rcx:.1f}" y="{rcy + 73:.1f}" text-anchor="middle" font-size="10.5" fill="#475569">{esc(bin_sub)}</text>'
    )

    # OS libc / system baseline pills (accurate from ldd)
    libs_to_show = []
    for lib in rust["os_base_libs"]:
        libs_to_show.append((lib.split(".so")[0], False))
    for lib in rust["sys_c_libs"]:
        libs_to_show.append((lib.split(".so")[0], True))
    if not libs_to_show:
        libs_to_show = [("libc", False), ("libm", False), ("libgcc_s", False)]

    parts.append(
        f'<line x1="{rx + 26}" y1="{ry + 196}" x2="{rx + rw - 26}" y2="{ry + 196}" stroke="#c8e9da" stroke-width="1" stroke-dasharray="3 3"/>'
    )
    parts.append(
        f'<text x="{rcx:.1f}" y="{ry + 213}" text-anchor="middle" font-size="9.5" font-weight="600" fill="#64748b">OS dynamic baseline (ldd)</text>'
    )

    # Layout system lib chips horizontally centered (cleanly below divider, never crossing text)
    chip_widths = [max(44, len(lbl) * 6.4 + 14) for lbl, _ in libs_to_show]
    gap = 6
    total_cw = sum(chip_widths) + gap * (len(chip_widths) - 1)
    if total_cw <= rw - 24:
        cur_x = rcx - total_cw / 2
        cy_chip = ry + 226
        for (lbl, is_opt), cw in zip(libs_to_show, chip_widths):
            cfill = "#e0f2fe" if is_opt else "#ffffff"
            cstroke = "#7dd3fc" if is_opt else "#cbd5e1"
            cfg = "#0369a1" if is_opt else "#475569"
            parts.append(
                f'<rect x="{cur_x:.1f}" y="{cy_chip}" width="{cw:.1f}" height="21" rx="5" fill="{cfill}" stroke="{cstroke}" stroke-width="1"/>'
            )
            parts.append(
                f'<text x="{cur_x + cw / 2:.1f}" y="{cy_chip + 14}" text-anchor="middle" font-size="9.5" class="mono" fill="{cfg}">{esc(lbl)}</text>'
            )
            cur_x += cw + gap
    else:
        mid = (len(libs_to_show) + 1) // 2
        for row_idx, row in enumerate((libs_to_show[:mid], libs_to_show[mid:])):
            rws = [max(44, len(lbl) * 6.2 + 12) for lbl, _ in row]
            rtot = sum(rws) + gap * (len(rws) - 1)
            cur_x = rcx - rtot / 2
            cy_chip = ry + 223 + row_idx * 24
            for (lbl, is_opt), cw in zip(row, rws):
                cfill = "#e0f2fe" if is_opt else "#ffffff"
                cstroke = "#7dd3fc" if is_opt else "#cbd5e1"
                cfg = "#0369a1" if is_opt else "#475569"
                parts.append(
                    f'<rect x="{cur_x:.1f}" y="{cy_chip}" width="{cw:.1f}" height="20" rx="5" fill="{cfill}" stroke="{cstroke}" stroke-width="1"/>'
                )
                parts.append(
                    f'<text x="{cur_x + cw / 2:.1f}" y="{cy_chip + 13.5}" text-anchor="middle" font-size="9" class="mono" fill="{cfg}">{esc(lbl)}</text>'
                )
                cur_x += cw + gap

    # Zero-runtime summary caption inside right panel
    parts.append(
        f'<text x="{rcx:.1f}" y="{ry + rh - 14}" text-anchor="middle" font-size="10" font-weight="600" fill="#047857">'
        f'0 runtime interpreters · 0 conda packages</text>'
    )

    # ---------------- BOTTOM KPI STRIPS ----------------
    ky = 384
    if kind == "custom":
        left_kpis = [
            ("Upstream: None (standalone)", "#f1f5f9", "#475569"),
            ("Scope: danaSeq-native", "#f1f5f9", "#475569"),
        ]
    elif kind == "danaseq_stack":
        left_kpis = [
            (f"Envs: {up['n_envs']} conda", "#fff3ed", "#c2410c"),
            (f"Unique pkgs: {up['n_transitive']}", "#fff3ed", "#c2410c"),
            (f"Disk: {fmt_size_mb(up['installed_mb'])}", "#f1f5f9", "#334155"),
            ("JVM · Python · R · Perl", "#f1f5f9", "#334155"),
        ]
    else:
        rt_short = " · ".join(up["runtimes"][:2])
        if len(rt_short) > 20:
            rt_short = up["runtimes"][0]
        left_kpis = [
            (f"Direct: {up['n_direct']}", "#fff3ed", "#c2410c"),
            (f"Transitive: {up['n_transitive']}", "#fff3ed", "#c2410c"),
            (f"Depth: {up['max_depth']}", "#f1f5f9", "#334155"),
            (f"Disk: {fmt_size_mb(up['installed_mb'])}", "#f1f5f9", "#334155"),
            (rt_short, "#f1f5f9", "#334155"),
        ]

    parts.extend(_render_kpi_row(left_kpis, lx, ky, lw))

    right_kpis = [
        ("Crates.io: 0", "#dcfce7", "#047857"),
        ("Runtimes: 0", "#dcfce7", "#047857"),
        (f"ELF: {rust['binary_mb']:.2f} MB", "#e0f2fe", "#0369a1"),
    ]
    parts.extend(_render_kpi_row(right_kpis, rx, ky, rw))

    parts.append("</svg>")
    return "\n".join(parts) + "\n"


def _render_kpi_row(items: list[tuple[str, str, str]], x0: float, y0: float, max_w: float) -> list[str]:
    out: list[str] = []
    cx = x0
    gap = 6
    for txt, bg, fg in items:
        w = max(56.0, len(txt) * 6.2 + 16)
        if cx + w > x0 + max_w + 2:
            break
        out.append(f'<rect x="{cx:.1f}" y="{y0}" width="{w:.1f}" height="26" rx="6" fill="{bg}"/>')
        out.append(
            f'<text x="{cx + w / 2:.1f}" y="{y0 + 16.8}" text-anchor="middle" font-size="10.4" font-weight="600" fill="{fg}">{esc(txt)}</text>'
        )
        cx += w + gap
    return out


def _render_upstream_dag(
    up: dict[str, Any],
    gx: float,
    gy: float,
    gw: float,
    gh: float,
    eco_color: str,
    kind: str,
) -> list[str]:
    """Deterministic layered elliptical radial DAG layout with collision-free hub labels."""
    nodes = up["nodes"]
    edges = up["edges"]
    cx = gx + gw / 2
    cy = gy + gh / 2 + 2

    # Special case: 0 transitive dependencies (e.g., static Go binary seqkit)
    if len(nodes) <= 1:
        root_name = nodes[0]["name"] if nodes else up["label"]
        root_ver = nodes[0]["version"] if nodes else ""
        sz_str = fmt_size_mb(up["installed_mb"])
        out = [
            f'<circle cx="{cx:.1f}" cy="{cy - 8:.1f}" r="24" fill="{eco_color}" stroke="#ffffff" stroke-width="2.5" filter="url(#shadow)"/>',
            f'<text x="{cx:.1f}" y="{cy - 4:.1f}" text-anchor="middle" font-size="10.5" font-weight="700" fill="#ffffff">{esc(short_label(root_name, 10))}</text>',
            f'<text x="{cx:.1f}" y="{cy + 34:.1f}" text-anchor="middle" font-size="12" font-weight="700" fill="#14232c" class="mono">{esc(root_name)} {esc(root_ver)}</text>',
            f'<text x="{cx:.1f}" y="{cy + 52:.1f}" text-anchor="middle" font-size="10.5" fill="#64748b">Single static binary ({esc(sz_str)}) · 0 conda runtime deps</text>',
        ]
        return out

    # Group nodes by depth
    by_depth: dict[int, list[dict[str, Any]]] = defaultdict(list)
    node_map: dict[str, dict[str, Any]] = {}
    for n in nodes:
        by_depth[n["depth"]].append(n)
        node_map[n["id"]] = n

    # Build parent lookup so outer nodes cluster cleanly near their parents
    parents: dict[str, list[str]] = defaultdict(list)
    for u, v in edges:
        if u in node_map and v in node_map and node_map[u]["depth"] < node_map[v]["depth"]:
            parents[v].append(u)

    # Cap visual rings at 4 outer layers (depth 0, 1, 2, 3, 4+)
    max_ring = min(4, max(by_depth.keys()))
    ring_nodes: dict[int, list[dict[str, Any]]] = defaultdict(list)
    for d, nlist in by_depth.items():
        r_idx = min(d, max_ring)
        ring_nodes[r_idx].extend(nlist)

    # Assign (x, y) and angle for every node
    pos: dict[str, tuple[float, float]] = {}
    ang: dict[str, float] = {}

    # Depth 0 (roots)
    r0 = ring_nodes[0]
    if len(r0) == 1:
        pos[r0[0]["id"]] = (cx, cy)
        ang[r0[0]["id"]] = 0.0
    else:
        spread = min(48.0, gw * 0.12)
        for i, n in enumerate(r0):
            dx = -spread + (2 * spread * i / max(1, len(r0) - 1))
            pos[n["id"]] = (cx + dx, cy)
            ang[n["id"]] = math.pi if dx < 0 else 0.0

    # Radii for outer rings scaled cleanly to panel
    max_rx = gw * 0.455
    max_ry = gh * 0.445
    if max_ring == 1:
        ring_fracs = {1: 0.62}
    elif max_ring == 2:
        ring_fracs = {1: 0.48, 2: 0.90}
    elif max_ring == 3:
        ring_fracs = {1: 0.42, 2: 0.72, 3: 0.98}
    else:
        ring_fracs = {1: 0.38, 2: 0.64, 3: 0.84, 4: 1.00}

    for r_idx in range(1, max_ring + 1):
        nlist = ring_nodes[r_idx]
        if not nlist:
            continue
        # Order nodes by circular mean of parent angles (with deterministic tie-break)
        def parent_angle(node: dict[str, Any]) -> tuple[float, str]:
            ps = [p for p in parents.get(node["id"], []) if p in ang]
            if not ps:
                # hash-like deterministic angle
                h = sum(ord(c) * (idx + 1) for idx, c in enumerate(node["id"]))
                return ((h % 360) * math.pi / 180.0, node["id"])
            sx = sum(math.cos(ang[p]) for p in ps)
            sy = sum(math.sin(ang[p]) for p in ps)
            if abs(sx) < 1e-6 and abs(sy) < 1e-6:
                return (ang[ps[0]], node["id"])
            a = math.atan2(sy, sx)
            return (a if a >= 0 else a + 2 * math.pi, node["id"])

        if r_idx == 1:
            # Spread high-degree/priority hubs evenly around ring 1
            nlist_sorted = sorted(
                nlist,
                key=lambda x: (-(x["in_degree"] + x["out_degree"]), x["name"].lower()),
            )
            # Interleave heavy hubs so they don't clump
            interleaved = [None] * len(nlist_sorted)
            step = max(1, len(nlist_sorted) // 3)
            used = [False] * len(nlist_sorted)
            idx_pos = 0
            for item in nlist_sorted:
                while used[idx_pos]:
                    idx_pos = (idx_pos + 1) % len(nlist_sorted)
                interleaved[idx_pos] = item
                used[idx_pos] = True
                idx_pos = (idx_pos + step) % len(nlist_sorted)
            nlist = [x for x in interleaved if x is not None]
        else:
            nlist = sorted(nlist, key=parent_angle)

        frac = ring_fracs[r_idx]
        rx_r = max_rx * frac
        ry_r = max_ry * frac
        m = len(nlist)
        # Subtle phase shift per ring so radial spokes don't align rigidly
        phase = (r_idx - 1) * 0.27 - math.pi / 2
        for i, n in enumerate(nlist):
            theta = phase + (2 * math.pi * i / m)
            # Small deterministic radial jitter for very dense outer rings (>45 nodes)
            jitter = 1.0
            if m > 45:
                jitter = 0.93 + 0.11 * ((i % 3) / 2.0)
            x = cx + rx_r * jitter * math.cos(theta)
            y = cy + ry_r * jitter * math.sin(theta)
            # Clamp strictly inside panel bounds with margin
            x = max(gx + 10, min(gx + gw - 10, x))
            y = max(gy + 10, min(gy + gh - 10, y))
            pos[n["id"]] = (x, y)
            ang[n["id"]] = theta

    out: list[str] = []

    # Subtle concentric guide ellipses
    for r_idx in range(1, max_ring + 1):
        frac = ring_fracs[r_idx]
        out.append(
            f'<ellipse cx="{cx:.1f}" cy="{cy:.1f}" rx="{max_rx * frac:.1f}" ry="{max_ry * frac:.1f}" '
            f'fill="none" stroke="#e2e8f0" stroke-width="0.7" stroke-dasharray="2 3"/>'
        )

    # Render edges (curved slightly toward center; opacity scaled to density)
    n_edges = len(edges)
    if n_edges <= 30:
        trans_op, trans_w = 0.45, 1.1
        direct_op, direct_w = 0.65, 1.5
    elif n_edges <= 150:
        trans_op, trans_w = 0.24, 0.9
        direct_op, direct_w = 0.48, 1.3
    elif n_edges <= 450:
        trans_op, trans_w = 0.13, 0.75
        direct_op, direct_w = 0.36, 1.15
    else:
        trans_op, trans_w = 0.075, 0.6
        direct_op, direct_w = 0.28, 1.0

    # Cap rendered edges on massive multi-env danaseq stack so SVG stays crisp and fast (<250 KB)
    render_edges = edges
    if n_edges > 900:
        # Keep all direct (depth 0->1 and 1->2) edges + deterministic stride over deep edges
        direct_e = [e for e in edges if node_map[e[0]]["depth"] <= 1]
        deep_e = [e for e in edges if node_map[e[0]]["depth"] > 1]
        stride = max(1, len(deep_e) // 650)
        render_edges = direct_e + deep_e[::stride]

    # Draw transitive edges first, then direct edges on top
    for u, v in render_edges:
        if u not in pos or v not in pos:
            continue
        x1, y1 = pos[u]
        x2, y2 = pos[v]
        mx = (x1 + x2) / 2
        my = (y1 + y2) / 2
        # Pull control point 14% toward center for clean organic curves
        ctrl_x = mx * 0.86 + cx * 0.14
        ctrl_y = my * 0.86 + cy * 0.14
        if node_map[u]["depth"] == 0:
            out.append(
                f'<path d="M{x1:.1f},{y1:.1f} Q{ctrl_x:.1f},{ctrl_y:.1f} {x2:.1f},{y2:.1f}" '
                f'fill="none" stroke="{eco_color}" stroke-opacity="{direct_op}" stroke-width="{direct_w}"/>'
            )
        else:
            out.append(
                f'<path d="M{x1:.1f},{y1:.1f} Q{ctrl_x:.1f},{ctrl_y:.1f} {x2:.1f},{y2:.1f}" '
                f'fill="none" stroke="#94a3b8" stroke-opacity="{trans_op}" stroke-width="{trans_w}"/>'
            )

    # Render nodes (outer rings first, root last)
    n_total = len(nodes)
    for n in sorted(nodes, key=lambda item: -item["depth"]):
        nid = n["id"]
        if nid not in pos:
            continue
        x, y = pos[nid]
        d = n["depth"]
        lname = n["name"].lower()
        deg = n["in_degree"] + n["out_degree"]
        if d == 0:
            r = 14.0 if len(ring_nodes[0]) == 1 else 11.5
            out.append(
                f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r:.1f}" fill="{eco_color}" '
                f'stroke="#ffffff" stroke-width="2.2" filter="url(#shadow)"/>'
            )
        elif d == 1:
            is_heavy = lname in HEAVY_RUNTIME_PKGS or nid.startswith("env:")
            r = 6.2 if n_total < 40 else (5.0 if is_heavy else 4.2)
            fill = "#f59e0b" if is_heavy else "#f08c5b"
            out.append(
                f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r:.1f}" fill="{fill}" stroke="#ffffff" stroke-width="1.1"/>'
            )
        else:
            is_heavy = lname in HEAVY_RUNTIME_PKGS
            if is_heavy:
                r = 4.6 if n_total < 120 else 3.8
                fill = "#f59e0b"
                stroke = "#ffffff"
                sw = 0.9
            else:
                r = 3.8 if n_total < 30 else (3.0 if n_total < 100 else (2.4 if n_total < 250 else 1.8))
                if deg >= 10:
                    r += 0.9
                fill = "#94a3b8" if d == 2 else "#cbd5e1"
                stroke = "#64748b"
                sw = 0.5
            out.append(
                f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r:.1f}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"/>'
            )

    # Collision-free selective labeling
    placed_boxes: list[tuple[float, float, float, float]] = []

    def overlaps(box: tuple[float, float, float, float]) -> bool:
        x0, y0, x1, y1 = box
        if x0 < gx + 2 or x1 > gx + gw - 2 or y0 < gy + 2 or y1 > gy + gh - 2:
            return True
        for bx0, by0, bx1, by1 in placed_boxes:
            if not (x1 + 3 < bx0 or x0 - 3 > bx1 or y1 + 2 < by0 or y0 - 2 > by1):
                return True
        return False

    def place_pill(x: float, y: float, text: str, is_root: bool = False, is_heavy: bool = False) -> bool:
        font_sz = 10.5 if is_root else 8.8
        char_w = 6.2 if is_root else 5.2
        pw = len(text) * char_w + (14 if is_root else 10)
        ph = 18 if is_root else 14.5
        if is_root:
            candidates = [(x - pw / 2, y - 18 - ph), (x - pw / 2, y + 17)]
        else:
            # Prefer radial outward direction from center
            dx, dy = x - cx, y - cy
            candidates = []
            if dy <= 0:
                candidates.append((x - pw / 2, y - ph - 6))
                candidates.append((x - pw / 2, y + 7))
            else:
                candidates.append((x - pw / 2, y + 7))
                candidates.append((x - pw / 2, y - ph - 6))
            if dx >= 0:
                candidates.append((x + 7, y - ph / 2))
                candidates.append((x - pw - 7, y - ph / 2))
            else:
                candidates.append((x - pw - 7, y - ph / 2))
                candidates.append((x + 7, y - ph / 2))

        for bx0, by0 in candidates:
            box = (bx0, by0, bx0 + pw, by0 + ph)
            if not overlaps(box):
                placed_boxes.append(box)
                if is_root:
                    bg, st, fg, fw = "#ffffff", eco_color, "#14232c", "700"
                elif is_heavy:
                    bg, st, fg, fw = "#fffbeb", "#f59e0b", "#92400e", "600"
                else:
                    bg, st, fg, fw = "#ffffff", "#cbd5e1", "#334155", "500"
                out.append(
                    f'<rect x="{bx0:.1f}" y="{by0:.1f}" width="{pw:.1f}" height="{ph:.1f}" rx="4" '
                    f'fill="{bg}" fill-opacity="0.93" stroke="{st}" stroke-width="{"1.4" if is_root else "0.8"}"/>'
                )
                out.append(
                    f'<text x="{bx0 + pw / 2:.1f}" y="{by0 + ph - (5 if is_root else 3.8):.1f}" '
                    f'text-anchor="middle" font-size="{font_sz}" font-weight="{fw}" fill="{fg}">{esc(text)}</text>'
                )
                return True
        return False

    # 1. Always label root node(s)
    for n in ring_nodes[0]:
        rx0, ry0 = pos[n["id"]]
        place_pill(rx0, ry0, short_label(n["name"], 20), is_root=True)

    # 2. Score and label top hubs & direct deps (max 15 labels so visual stays crisp)
    candidates = [n for n in nodes if n["depth"] > 0]
    def label_score(n: dict[str, Any]) -> tuple[int, int, int]:
        lname = n["name"].lower()
        is_env = 1 if n["id"].startswith("env:") else 0
        is_heavy = 1 if lname in HEAVY_RUNTIME_PKGS else 0
        is_prio = 1 if lname in PRIORITY_LABEL_PKGS else 0
        is_dir = 1 if n["depth"] == 1 else 0
        deg = n["in_degree"] + n["out_degree"]
        if kind == "danaseq_stack":
            is_key_env = 1 if n["name"] in ("dana-mag-quality", "dana-mag-binning", "dana-mag-vamb", "dana-mag-annotate") else 0
            return (is_key_env * 4 + is_heavy * 3 + is_env, is_prio, deg)
        return (is_heavy * 3 + is_prio * 2 + is_dir, deg, -n["depth"])

    candidates.sort(key=label_score, reverse=True)
    max_labels = 15 if n_total >= 12 else n_total
    placed = 0
    for n in candidates:
        if placed >= max_labels:
            break
        nid = n["id"]
        if nid not in pos:
            continue
        lname = n["name"].lower()
        lbl = short_label(n["name"], 15)
        if place_pill(pos[nid][0], pos[nid][1], lbl, is_root=False, is_heavy=(lname in HEAVY_RUNTIME_PKGS)):
            placed += 1

    return out


# ---------------------------------------------------------------------------
# Aggregate Overview SVG Renderer
# ---------------------------------------------------------------------------
def render_overview_svg(records: list[dict[str, Any]], summary_stats: dict[str, Any]) -> str:
    # Filter to the 66 individual upstream-backed crates (excluding danaseq-rs multi-env stack & 5 custom crates)
    up_records = [r for r in records if r["kind"] in ("conda", "apt")]
    up_records.sort(key=lambda r: (-r["upstream"]["n_transitive"], -r["upstream"]["installed_mb"], r["rust"]["crate_name"]))

    W = 960
    row_h = 17.5
    header_h = 186
    footer_h = 54
    H = int(header_h + len(up_records) * row_h + footer_h)

    max_pkgs = max((r["upstream"]["n_transitive"] for r in up_records), default=225)
    axis_max = int(math.ceil(max_pkgs / 25.0) * 25)

    bar_x0 = 330
    bar_x1 = 815
    bar_span = bar_x1 - bar_x0

    parts: list[str] = []
    parts.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" '
        f'width="{W}" height="{H}" role="img" '
        f'aria-label="Aggregate upstream vs Rust dependency comparison across danaseq-rust">'
    )
    parts.append(
        """<defs>
  <style>
    text { font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Helvetica, Arial, sans-serif; }
    .mono { font-family: ui-monospace, SFMono-Regular, Menlo, Monaco, Consolas, monospace; }
  </style>
</defs>"""
    )

    parts.append(
        f'<rect x="1" y="1" width="{W - 2}" height="{H - 2}" rx="12" fill="#ffffff" stroke="#d8e2e8" stroke-width="1.5"/>'
    )

    # Title & subtitle
    parts.append(
        '<text x="24" y="34" font-size="18" font-weight="700" fill="#14232c">'
        'danaseq-rust — Upstream Transitive Dependencies vs. Zero-Dependency Rust</text>'
    )
    parts.append(
        '<text x="24" y="54" font-size="12" fill="#526571">'
        'Exact transitive dependency closures from installed conda-meta / pip / dpkg metadata across 66 upstream counterparts vs. 0 crates.io deps in all 72 Rust crates</text>'
    )

    # 4 Headline KPI cards
    kpis = [
        ("Median upstream", f"{summary_stats['median_upstream_transitive']:.0f} pkgs", f"range 0 – {summary_stats['max_upstream_transitive']} transitive pkgs", "#fff3ed", "#fed7aa", "#c2410c"),
        ("Heaviest upstream", f"{summary_stats['max_upstream_transitive']} pkgs", f"{summary_stats['max_upstream_tool']}", "#fff3ed", "#fed7aa", "#c2410c"),
        ("Full danaSeq stack", f"{summary_stats['danaseq_stack_unique_pkgs']} pkgs", f"{summary_stats['danaseq_stack_envs']} conda envs · {fmt_size_mb(summary_stats['danaseq_stack_installed_mb'])}", "#eef2ff", "#c7d2fe", "#3730a3"),
        ("All 72 Rust crates", "0 external", f"{summary_stats['total_rust_binary_mb']:.1f} MB total ELF binaries", "#ecfdf5", "#a7f3d0", "#047857"),
    ]
    card_w = 218
    card_gap = 13
    for i, (lbl, big, sub, bg, st, fg) in enumerate(kpis):
        cx0 = 24 + i * (card_w + card_gap)
        parts.append(f'<rect x="{cx0}" y="68" width="{card_w}" height="64" rx="8" fill="{bg}" stroke="{st}" stroke-width="1"/>')
        parts.append(f'<text x="{cx0 + 12}" y="86" font-size="10.5" font-weight="600" fill="#526571">{esc(lbl)}</text>')
        parts.append(f'<text x="{cx0 + 12}" y="109" font-size="19" font-weight="800" fill="{fg}">{esc(big)}</text>')
        parts.append(f'<text x="{cx0 + 12}" y="124" font-size="10" fill="#526571">{esc(sub)}</text>')

    # Legend bar
    ly = 152
    legend_items = [
        ("Python / ML", ECOSYSTEM_COLORS["Python / ML"]),
        ("R / Bioconductor", ECOSYSTEM_COLORS["R / Bioconductor"]),
        ("Java / JVM", ECOSYSTEM_COLORS["Java / JVM"]),
        ("C / C++ / Perl / Go", ECOSYSTEM_COLORS["C / C++ / Perl / Go"]),
    ]
    lx = 24
    for lbl, col in legend_items:
        parts.append(f'<rect x="{lx}" y="{ly - 9}" width="11" height="11" rx="2.5" fill="{col}"/>')
        parts.append(f'<text x="{lx + 16}" y="{ly}" font-size="11" font-weight="600" fill="#334155">{esc(lbl)}</text>')
        lx += len(lbl) * 6.5 + 34

    # Rust 0-dep legend dot
    parts.append(f'<circle cx="{lx + 6}" cy="{ly - 4}" r="4.5" fill="#1baf7a" stroke="#ffffff" stroke-width="1"/>')
    parts.append(f'<text x="{lx + 16}" y="{ly}" font-size="11" font-weight="700" fill="#047857">Rust crate (0 crates.io deps)</text>')

    # Column header + axis gridlines
    chart_top = header_h - 10
    chart_bot = header_h + len(up_records) * row_h + 4
    parts.append(f'<text x="24" y="{chart_top - 4}" font-size="10.5" font-weight="700" fill="#475569">Rust crate</text>')
    parts.append(f'<text x="152" y="{chart_top - 4}" font-size="10.5" font-weight="700" fill="#475569">Upstream counterpart</text>')
    parts.append(f'<text x="{bar_x0}" y="{chart_top - 4}" font-size="10.5" font-weight="700" fill="#475569">Transitive packages (installed closure)</text>')

    for tick in range(0, axis_max + 1, 50):
        tx = bar_x0 + (tick / axis_max) * bar_span
        parts.append(
            f'<line x1="{tx:.1f}" y1="{chart_top}" x2="{tx:.1f}" y2="{chart_bot}" '
            f'stroke="{"#94a3b8" if tick == 0 else "#e2e8f0"}" stroke-width="{"1.2" if tick == 0 else "0.8"}" '
            f'{"stroke-dasharray=\"3 3\"" if tick > 0 else ""}/>'
        )
        parts.append(
            f'<text x="{tx:.1f}" y="{chart_bot + 14}" text-anchor="middle" font-size="10" fill="#64748b">{tick}</text>'
        )

    # Rows
    for idx, rec in enumerate(up_records):
        ry = header_h + idx * row_h
        if idx % 2 == 1:
            parts.append(f'<rect x="20" y="{ry - 1.5:.1f}" width="{W - 40}" height="{row_h:.1f}" fill="#f8fafc"/>')

        cname = rec["rust"]["crate_name"]
        ulbl = rec["upstream"]["label"]
        if len(ulbl) > 25:
            ulbl = ulbl[:24] + "…"
        ntrans = rec["upstream"]["n_transitive"]
        mb = rec["upstream"]["installed_mb"]
        eco = rec["upstream"]["ecosystem"]
        col = ECOSYSTEM_COLORS.get(eco, "#2a78d6")

        mid_y = ry + row_h * 0.54
        parts.append(f'<text x="24" y="{mid_y + 3:.1f}" font-size="10.2" font-weight="600" fill="#14232c" class="mono">{esc(cname)}</text>')
        parts.append(f'<text x="152" y="{mid_y + 3:.1f}" font-size="10" fill="#64748b">{esc(ulbl)}</text>')

        bw = (ntrans / axis_max) * bar_span
        if bw > 0:
            parts.append(
                f'<rect x="{bar_x0}" y="{ry + 3.2:.1f}" width="{max(2.5, bw):.1f}" height="{row_h - 6.8:.1f}" rx="3" fill="{col}" fill-opacity="0.88"/>'
            )
        # Emerald 0-dep marker on x=0 axis for Rust crate
        parts.append(
            f'<circle cx="{bar_x0}" cy="{mid_y:.1f}" r="3.2" fill="#1baf7a" stroke="#ffffff" stroke-width="0.9"/>'
        )
        # Value label at bar tip (single text element avoids tspan overlap in some renderers)
        tip_x = bar_x0 + max(7.0, bw + 7.0)
        parts.append(
            f'<text x="{tip_x:.1f}" y="{mid_y + 3:.1f}" font-size="9.8" font-weight="600" fill="#334155">'
            f'{ntrans} pkgs · {esc(fmt_size_mb(mb))}</text>'
        )

    # Footer note
    fy = H - 16
    parts.append(
        f'<text x="24" y="{fy}" font-size="10" fill="#64748b">'
        f'Not plotted above: danaseq-rs replaces the {summary_stats["danaseq_stack_envs"]}-env Nextflow + conda stack '
        f'({summary_stats["danaseq_stack_unique_pkgs"]} unique pkgs, {fmt_size_mb(summary_stats["danaseq_stack_installed_mb"])}); '
        f'5 custom danaSeq crates have no standalone upstream binary (all 0 crates.io deps).</text>'
    )

    parts.append("</svg>")
    return "\n".join(parts) + "\n"


# ---------------------------------------------------------------------------
# README.md Updater
# ---------------------------------------------------------------------------
def build_crate_readme_section(record: dict[str, Any]) -> str:
    rust = record["rust"]
    up = record["upstream"]
    kind = record["kind"]
    crate_rel = rust["crate_rel"]
    slug = rust["crate_name"]
    depth_up = len(Path(crate_rel).parts)
    rel_prefix = "../" * depth_up
    svg_rel = f"{rel_prefix}docs/deps/{slug}.svg"

    sys_libs_str = ", ".join(f"`{l}`" for l in rust["sys_c_libs"]) if rust["sys_c_libs"] else "OS `libc`/`libm`/`libgcc_s` only"
    rust_footprint = f"{rust['binary_mb']:.2f} MB ELF binary ({sys_libs_str})"

    lines: list[str] = []
    lines.append("## Dependencies: upstream vs Rust")
    lines.append("")
    lines.append(f"![Upstream vs Rust dependency graph for {slug}]({svg_rel})")
    lines.append("")

    if kind == "custom":
        lines.append("| Metric | Upstream | Rust (`" + slug + "`) |")
        lines.append("| --- | --- | --- |")
        lines.append(f"| Runtime ecosystem | Custom danaSeq tool (no standalone upstream binary) | Pure Rust {rust['edition']} (`std` only) |")
        lines.append("| Direct dependencies | — | 0 external crates.io dependencies |")
        lines.append("| Transitive packages | — | 0 runtime packages |")
        lines.append(f"| Artifact / footprint | — | {rust_footprint} |")
    elif kind == "danaseq_stack":
        rt_str = ", ".join(up["runtimes"])
        lines.append(f"| Metric | Upstream ({up['label']}) | Rust (`{slug}`) |")
        lines.append("| --- | --- | --- |")
        lines.append(f"| Runtime ecosystem | {rt_str} | Pure Rust {rust['edition']} (`std` only) |")
        lines.append(f"| Direct dependencies | {up['n_envs']} conda environments (Nextflow `{up['root_version']}`) | 0 external crates.io dependencies |")
        lines.append(f"| Transitive packages | {up['n_transitive']} unique packages ({up['total_pkg_instances']} instances across envs) | 0 runtime packages |")
        lines.append(f"| Artifact / footprint | {fmt_size_mb(up['installed_mb'])} unique ({fmt_size_mb(up['total_env_installed_mb'])} across envs) | {rust_footprint} (72-crate suite: {record['suite_total_mb']:.1f} MB) |")
        lines.append("")
        lines.append(f"<details>")
        lines.append(f"<summary>Upstream conda environments ({up['n_envs']} environments)</summary>")
        lines.append("")
        lines.append(", ".join(f"`{e}`" for e in up["direct_deps"]))
        lines.append("")
        lines.append("</details>")
    else:
        rt_str = ", ".join(up["runtimes"])
        ver_part = f" {up['root_version']}" if up.get("root_version") else ""
        lines.append(f"| Metric | Upstream ({up['label']}{ver_part}) | Rust (`{slug}`) |")
        lines.append("| --- | --- | --- |")
        lines.append(f"| Runtime ecosystem | {rt_str} | Pure Rust {rust['edition']} (`std` only) |")
        lines.append(f"| Direct dependencies | {up['n_direct']} packages | 0 external crates.io dependencies |")
        lines.append(f"| Transitive packages | {up['n_transitive']} packages (max depth {up['max_depth']}) | 0 runtime packages |")
        lines.append(f"| Artifact / footprint | {fmt_size_mb(up['installed_mb'])} installed closure | {rust_footprint} |")
        if up["direct_deps"]:
            lines.append("")
            lines.append("<details>")
            lines.append(f"<summary>Upstream direct dependencies ({len(up['direct_deps'])} packages)</summary>")
            lines.append("")
            lines.append(", ".join(f"`{d}`" for d in up["direct_deps"]))
            lines.append("")
            lines.append("</details>")
        else:
            lines.append("")
            lines.append("<details>")
            lines.append("<summary>Upstream direct dependencies (0 packages)</summary>")
            lines.append("")
            lines.append("None — distributed as a standalone static binary.")
            lines.append("")
            lines.append("</details>")

    return "\n".join(lines) + "\n"


def update_crate_readme(readme_path: Path, section_md: str) -> None:
    text = readme_path.read_text(encoding="utf-8")
    # Remove any previous Dependencies section idempotently
    text = re.sub(
        r"\n## Dependencies: upstream vs Rust\n.*?(?=\n## |\Z)",
        "",
        text,
        flags=re.DOTALL,
    )
    anchor = "\n## Original software and methods"
    if anchor in text:
        new_text = text.replace(anchor, "\n\n" + section_md.rstrip() + "\n" + anchor, 1)
    else:
        new_text = text.rstrip() + "\n\n" + section_md.rstrip() + "\n"
    # Normalize any triple blank lines introduced
    new_text = re.sub(r"\n{3,}", "\n\n", new_text)
    readme_path.write_text(new_text, encoding="utf-8")


def update_root_readme(repo_root: Path, summary_stats: dict[str, Any]) -> None:
    readme_path = repo_root / "README.md"
    text = readme_path.read_text(encoding="utf-8")
    text = re.sub(
        r"\n## Dependency comparison\n.*?(?=\n## |\Z)",
        "",
        text,
        flags=re.DOTALL,
    )

    section = "\n".join(
        [
            "## Dependency comparison",
            "",
            "![Upstream vs Rust dependency overview](docs/deps/overview.svg)",
            "",
            f"Across the **66 crates** with standalone upstream counterparts, installed upstream closures carry a median of **{summary_stats['median_upstream_transitive']:.0f} transitive packages** (range **0–{summary_stats['max_upstream_transitive']}**, heaviest: `{summary_stats['max_upstream_tool']}`), and the full **{summary_stats['danaseq_stack_envs']}-environment Nextflow + conda danaSeq stack** spans **{summary_stats['danaseq_stack_unique_pkgs']} unique packages** ({fmt_size_mb(summary_stats['danaseq_stack_installed_mb'])} unique footprint). Every crate in `danaseq-rust` compiles with **0 external crates.io dependencies** and **0 runtime interpreters** ({summary_stats['total_rust_binary_mb']:.1f} MB combined across all 72 release binaries; per-crate graphs are embedded in each crate's `README.md` and summarized in [deps_summary.json](docs/deps/deps_summary.json)).",
        ]
    )

    anchor = "\n## Building from Source"
    if anchor in text:
        new_text = text.replace(anchor, "\n\n" + section + "\n" + anchor, 1)
    else:
        new_text = text.rstrip() + "\n\n" + section + "\n"
    new_text = re.sub(r"\n{3,}", "\n\n", new_text)
    readme_path.write_text(new_text, encoding="utf-8")


# ---------------------------------------------------------------------------
# Verification
# ---------------------------------------------------------------------------
FORBIDDEN_PATTERNS = [
    r"(?<![A-Za-z0-9_.-])/data/",
    r"(?<![A-Za-z0-9_.-])/opt/miniforge",
    r"(?<![A-Za-z0-9_.-])/home/",
    r"(?<![A-Za-z0-9_.-])/var/",
    r"cryomics@",
]


def verify_outputs(repo_root: Path, records: list[dict[str, Any]], check_readmes: bool) -> list[str]:
    errors: list[str] = []
    deps_dir = repo_root / "docs" / "deps"

    # 1. Check all 73 SVGs exist and are valid XML
    expected_svgs = [deps_dir / f"{r['rust']['crate_name']}.svg" for r in records] + [deps_dir / "overview.svg"]
    for sp in expected_svgs:
        if not sp.exists():
            errors.append(f"Missing SVG: {sp.name}")
            continue
        txt = sp.read_text(encoding="utf-8")
        try:
            ET.fromstring(txt)
        except ET.ParseError as e:
            errors.append(f"Invalid SVG XML in {sp.name}: {e}")
        for pat in FORBIDDEN_PATTERNS:
            if re.search(pat, txt):
                errors.append(f"Forbidden path pattern '{pat}' found in {sp.name}")

    # 2. Check deps_summary.json
    summary_p = deps_dir / "deps_summary.json"
    if not summary_p.exists():
        errors.append("Missing deps_summary.json")
    else:
        jtxt = summary_p.read_text(encoding="utf-8")
        for pat in FORBIDDEN_PATTERNS:
            if re.search(pat, jtxt):
                errors.append(f"Forbidden path pattern '{pat}' found in deps_summary.json")

    # 3. Check READMEs if updated
    if check_readmes:
        for r in records:
            rm = repo_root / r["rust"]["crate_rel"] / "README.md"
            txt = rm.read_text(encoding="utf-8")
            m = re.search(r"!\[Upstream vs Rust dependency graph[^\]]*\]\(([^)]+)\)", txt)
            if not m:
                errors.append(f"Missing SVG embed in {r['rust']['crate_rel']}/README.md")
            else:
                target = (rm.parent / m.group(1)).resolve()
                if not target.exists():
                    errors.append(f"Broken SVG link in {r['rust']['crate_rel']}/README.md -> {m.group(1)}")
            for pat in FORBIDDEN_PATTERNS:
                if re.search(pat, txt):
                    errors.append(f"Forbidden path pattern '{pat}' found in {r['rust']['crate_rel']}/README.md")

        root_rm = repo_root / "README.md"
        rtxt = root_rm.read_text(encoding="utf-8")
        if "(docs/deps/overview.svg)" not in rtxt:
            errors.append("Missing overview.svg embed in root README.md")
        for pat in FORBIDDEN_PATTERNS:
            if re.search(pat, rtxt):
                errors.append(f"Forbidden path pattern '{pat}' found in root README.md")

    return errors


# ---------------------------------------------------------------------------
# Main CLI
# ---------------------------------------------------------------------------
def main() -> int:
    ap = argparse.ArgumentParser(description="Extract upstream dependency graphs and build visual comparison SVGs.")
    ap.add_argument(
        "--repo-root",
        type=Path,
        default=Path(__file__).resolve().parents[2],
        help="Path to danaseq-rust repository root",
    )
    ap.add_argument(
        "--env-root",
        action="append",
        default=[],
        help="Directory containing conda environments (repeatable)",
    )
    ap.add_argument(
        "--danaseq-env-root",
        action="append",
        default=[],
        help="Directory containing danaSeq pipeline conda environments for danaseq-rs rollup (repeatable)",
    )
    ap.add_argument(
        "--bin-dir",
        type=Path,
        default=None,
        help="Optional directory or workspace containing compiled Rust release binaries for size/ldd inspection",
    )
    ap.add_argument(
        "--update-readmes",
        action="store_true",
        help="Insert/update dependency comparison sections in all 72 crate READMEs and root README.md",
    )
    args = ap.parse_args()

    repo_root = args.repo_root.resolve()
    deps_dir = repo_root / "docs" / "deps"
    deps_dir.mkdir(parents=True, exist_ok=True)

    discovered = discover_conda_envs(args.env_root)
    env_cache: dict[Path, tuple[dict[str, dict[str, Any]], dict[str, dict[str, Any]]]] = {}

    records: list[dict[str, Any]] = []
    for spec in CRATE_SPECS:
        crate_rel = spec["crate_rel"]
        kind = spec["kind"]
        rust_info = inspect_rust_crate(repo_root, crate_rel, args.bin_dir)

        if kind == "conda":
            env_name = spec["env_name"]
            candidates = discovered.get(env_name, [])
            if not candidates:
                raise SystemExit(f"ERROR: conda environment '{env_name}' not found for {crate_rel}")
            env_dir = candidates[0]
            g = trace_conda_graph(env_dir, spec["roots"], spec.get("virtual_roots"), env_cache)
            runtimes, eco = detect_runtimes({n["name"] for n in g["nodes"]}, kind, spec["roots"])
            g["label"] = spec["upstream_label"]
            g["env_name"] = env_name
            g["source"] = spec["source_label"]
            g["runtimes"] = runtimes
            g["ecosystem"] = eco
        elif kind == "apt":
            g = trace_apt_graph(spec["roots"])
            runtimes, eco = detect_runtimes({n["name"] for n in g["nodes"]}, kind, spec["roots"])
            g["label"] = spec["upstream_label"]
            g["env_name"] = "system-apt"
            g["source"] = spec["source_label"]
            g["runtimes"] = runtimes
            g["ecosystem"] = eco
        elif kind == "danaseq_stack":
            g = trace_danaseq_stack(args.danaseq_env_root, env_cache)
            runtimes, eco = detect_runtimes({n["name"] for n in g["nodes"]}, kind, spec["roots"])
            g["label"] = spec["upstream_label"]
            g["env_name"] = "danaSeq-multi-env"
            g["source"] = spec["source_label"]
            g["runtimes"] = runtimes
            g["ecosystem"] = eco
        elif kind == "custom":
            g = {
                "label": spec["upstream_label"],
                "env_name": None,
                "source": spec["source_label"],
                "roots": [],
                "root_version": "",
                "n_nodes": 0,
                "n_direct": 0,
                "n_transitive": 0,
                "n_edges": 0,
                "max_depth": 0,
                "installed_mb": 0.0,
                "direct_deps": [],
                "runtimes": [],
                "ecosystem": "Custom",
                "nodes": [],
                "edges": [],
            }
        else:
            raise SystemExit(f"Unknown spec kind: {kind}")

        rec: dict[str, Any] = {
            "crate": crate_rel,
            "slug": rust_info["crate_name"],
            "kind": kind,
            "rust": rust_info,
            "upstream": g,
        }
        if "custom_note" in spec:
            rec["custom_note"] = spec["custom_note"]
        records.append(rec)

    # Aggregate statistics
    total_rust_mb = round(sum(r["rust"]["binary_mb"] for r in records), 2)
    for r in records:
        r["suite_total_mb"] = total_rust_mb

    up66 = [r for r in records if r["kind"] in ("conda", "apt")]
    trans_counts = sorted(r["upstream"]["n_transitive"] for r in up66)
    heaviest = max(up66, key=lambda r: r["upstream"]["n_transitive"])
    ds_rec = next(r for r in records if r["kind"] == "danaseq_stack")
    all_unique_up_pkgs = set()
    for r in up66:
        for n in r["upstream"]["nodes"]:
            all_unique_up_pkgs.add(n["name"].lower())
    for n in ds_rec["upstream"]["nodes"]:
        if not n["id"].startswith("env:"):
            all_unique_up_pkgs.add(n["name"].lower())

    summary_stats = {
        "n_crates": len(records),
        "n_upstream_backed": len(up66),
        "n_custom_no_upstream": sum(1 for r in records if r["kind"] == "custom"),
        "n_orchestrator_stack": 1,
        "min_upstream_transitive": trans_counts[0],
        "median_upstream_transitive": statistics.median(trans_counts),
        "mean_upstream_transitive": round(statistics.mean(trans_counts), 1),
        "max_upstream_transitive": heaviest["upstream"]["n_transitive"],
        "max_upstream_tool": f"{heaviest['upstream']['label']} {heaviest['upstream']['root_version']}".strip(),
        "danaseq_stack_envs": ds_rec["upstream"]["n_envs"],
        "danaseq_stack_unique_pkgs": ds_rec["upstream"]["n_transitive"],
        "danaseq_stack_installed_mb": ds_rec["upstream"]["installed_mb"],
        "union_unique_upstream_pkgs": len(all_unique_up_pkgs),
        "total_rust_external_crates": sum(r["rust"]["external_crates"] for r in records),
        "total_rust_binary_mb": total_rust_mb,
    }

    # Write clean machine-readable JSON (omit bulky full edge lists? Keep compact node/edge counts + direct deps + top hubs!)
    json_records = []
    for r in records:
        u = r["upstream"]
        json_records.append(
            {
                "crate": r["crate"],
                "slug": r["slug"],
                "kind": r["kind"],
                "rust": {
                    "crate_name": r["rust"]["crate_name"],
                    "version": r["rust"]["version"],
                    "edition": r["rust"]["edition"],
                    "external_crates": r["rust"]["external_crates"],
                    "binary_mb": r["rust"]["binary_mb"],
                    "shared_libs": r["rust"]["shared_libs"],
                },
                "upstream": {
                    "label": u["label"],
                    "version": u.get("root_version", ""),
                    "source": u["source"],
                    "environment": u.get("env_name"),
                    "ecosystem": u["ecosystem"],
                    "runtimes": u["runtimes"],
                    "direct_deps_count": u["n_direct"],
                    "transitive_packages_count": u["n_transitive"],
                    "edges_count": u["n_edges"],
                    "max_depth": u["max_depth"],
                    "installed_mb": u["installed_mb"],
                    "direct_deps": u["direct_deps"],
                    "transitive_packages": sorted(
                        {n["name"] for n in u["nodes"] if n["depth"] > 0 and not n["id"].startswith("env:")}
                    ),
                },
            }
        )

    summary_payload = {
        "summary": summary_stats,
        "crates": json_records,
    }
    (deps_dir / "deps_summary.json").write_text(
        json.dumps(summary_payload, indent=2) + "\n",
        encoding="utf-8",
    )

    # Render all 72 per-crate SVGs
    for r in records:
        svg_str = render_crate_svg(r)
        (deps_dir / f"{r['slug']}.svg").write_text(svg_str, encoding="utf-8")

    # Render overview SVG
    overview_svg = render_overview_svg(records, summary_stats)
    (deps_dir / "overview.svg").write_text(overview_svg, encoding="utf-8")

    # Optionally update READMEs
    if args.update_readmes:
        for r in records:
            sec = build_crate_readme_section(r)
            update_crate_readme(repo_root / r["crate"] / "README.md", sec)
        update_root_readme(repo_root, summary_stats)

    # Self-verify
    errors = verify_outputs(repo_root, records, check_readmes=args.update_readmes)
    if errors:
        print("VERIFICATION ERRORS:", file=sys.stderr)
        for e in errors:
            print("  -", e, file=sys.stderr)
        return 1

    print("SUCCESS: Generated 72 crate SVGs + overview.svg + deps_summary.json" + (" + updated 73 READMEs" if args.update_readmes else ""))
    print(json.dumps(summary_stats, indent=2))
    print("\nTop 10 heaviest upstream tools (by transitive packages):")
    for i, r in enumerate(sorted(up66, key=lambda x: (-x["upstream"]["n_transitive"], -x["upstream"]["installed_mb"]))[:10], 1):
        u = r["upstream"]
        print(f"  {i:2d}. {r['slug']:18s} <- {u['label']} {u['root_version']}: {u['n_direct']} direct, {u['n_transitive']} transitive, depth {u['max_depth']}, {fmt_size_mb(u['installed_mb'])}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
