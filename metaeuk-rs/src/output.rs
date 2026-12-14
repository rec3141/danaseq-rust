//! Exact MetaEuk-compatible output writers:
//! - `metaeuk_proteins.fas`: `>target|contig|strand|bitscore|evalue|n_exons|start|end|exon_coords`
//! - `metaeuk_codon.fas`: spliced nucleotide CDS in 5' -> 3' orientation
//! - `metaeuk.gff`: GFF3 `gene` -> `mRNA` -> `exon` -> `CDS` hierarchy
//! - `metaeuk_headers.tsv`: 6-column MetaEuk headersMap TSV

use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::{Path, PathBuf};

use crate::splice::PredictedGene;

/// Formats a floating-point E-value in compact MetaEuk scientific notation.
pub fn format_evalue(ev: f64) -> String {
    if ev <= 0.0 || ev < 1e-300 {
        "0".to_string()
    } else if ev >= 0.01 {
        format!("{:.4}", ev)
    } else {
        format!("{:.3e}", ev)
    }
}

/// Formats the exact MetaEuk FASTA header (without leading `>`):
/// `target|contig|strand|bitscore|evalue|n_exons|gene_start|gene_end|exon_coords`
///
/// Coordinates are 0-based inclusive. Exons are ordered 5' -> 3' (`start:end:len` on `+`,
/// `end:start:len` on `-`) with matching `[cds_start]:[cds_end]:[cds_len]` brackets.
pub fn format_metaeuk_header(gene: &PredictedGene) -> String {
    let gs = gene.gene_start();
    let ge = gene.gene_end();
    let mut out = format!(
        "{}|{}|{}|{}|{}|{}|{}|{}",
        gene.target_id,
        gene.contig_id,
        gene.strand,
        gene.bitscore,
        format_evalue(gene.evalue),
        gene.exons.len(),
        gs,
        ge
    );

    for ex in &gene.exons {
        let len = ex.end - ex.start + 1;
        if gene.strand == '+' {
            out.push_str(&format!(
                "|{}[{}]:{}[{}]:{}[{}]",
                ex.start, ex.start, ex.end, ex.end, len, len
            ));
        } else {
            out.push_str(&format!(
                "|{}[{}]:{}[{}]:{}[{}]",
                ex.end, ex.end, ex.start, ex.start, len, len
            ));
        }
    }
    out
}

/// Resolves the four MetaEuk output file paths from an output prefix or directory.
pub struct OutputPaths {
    pub proteins: PathBuf,
    pub codons: PathBuf,
    pub gff: PathBuf,
    pub headers: PathBuf,
}

impl OutputPaths {
    pub fn from_prefix_or_dir(out: &Path, is_dir: bool) -> io::Result<Self> {
        if is_dir || out.is_dir() || out.to_string_lossy().ends_with('/') {
            std::fs::create_dir_all(out)?;
            Ok(Self {
                proteins: out.join("metaeuk_proteins.fas"),
                codons: out.join("metaeuk_codon.fas"),
                gff: out.join("metaeuk.gff"),
                headers: out.join("metaeuk_headers.tsv"),
            })
        } else {
            if let Some(parent) = out.parent() {
                if !parent.as_os_str().is_empty() {
                    std::fs::create_dir_all(parent)?;
                }
            }
            let base = out.to_string_lossy();
            Ok(Self {
                proteins: PathBuf::from(format!("{}_proteins.fas", base)),
                codons: PathBuf::from(format!("{}_codon.fas", base)),
                gff: PathBuf::from(format!("{}.gff", base)),
                headers: PathBuf::from(format!("{}_headers.tsv", base)),
            })
        }
    }
}

/// Writes all four MetaEuk-compatible output files (`proteins.fas`, `codon.fas`, `.gff`, `headers.tsv`).
pub fn write_metaeuk_outputs(genes: &[PredictedGene], paths: &OutputPaths) -> io::Result<()> {
    let mut f_prot = BufWriter::with_capacity(256 * 1024, File::create(&paths.proteins)?);
    let mut f_cod = BufWriter::with_capacity(256 * 1024, File::create(&paths.codons)?);
    let mut f_gff = BufWriter::with_capacity(256 * 1024, File::create(&paths.gff)?);
    let mut f_hdr = BufWriter::with_capacity(256 * 1024, File::create(&paths.headers)?);

    writeln!(f_gff, "##gff-version 3")?;

    for gene in genes {
        let header = format_metaeuk_header(gene);
        let gs0 = gene.gene_start();
        let ge0 = gene.gene_end();
        let gs1 = gs0 + 1;
        let ge1 = ge0 + 1;
        let span = ge0 - gs0 + 1;
        let anchor0 = if gene.strand == '+' { gs0 } else { ge0 };
        let tcs_id = format!(
            "{}|{}|{}|{}",
            gene.target_id, gene.contig_id, gene.strand, anchor0
        );

        // 1. metaeuk_proteins.fas
        writeln!(f_prot, ">{}", header)?;
        f_prot.write_all(&gene.protein_seq)?;
        f_prot.write_all(b"\n")?;

        // 2. metaeuk_codon.fas
        writeln!(f_cod, ">{}", header)?;
        f_cod.write_all(&gene.cds_seq)?;
        f_cod.write_all(b"\n")?;

        // 3. metaeuk.gff (gene -> mRNA -> exon -> CDS hierarchy)
        writeln!(
            f_gff,
            "{}\tMetaEuk\tgene\t{}\t{}\t{}\t{}\t.\tTarget_ID={};TCS_ID={}",
            gene.contig_id, gs1, ge1, gene.bitscore, gene.strand, gene.target_id, tcs_id
        )?;
        writeln!(
            f_gff,
            "{}\tMetaEuk\tmRNA\t{}\t{}\t{}\t{}\t.\tTarget_ID={};TCS_ID={}_mRNA;Parent={}",
            gene.contig_id, gs1, ge1, gene.bitscore, gene.strand, gene.target_id, tcs_id, tcs_id
        )?;
        for (i, ex) in gene.exons.iter().enumerate() {
            let ex_s1 = ex.start + 1;
            let ex_e1 = ex.end + 1;
            let ex_sc = ex.score.round() as i32;
            writeln!(
                f_gff,
                "{}\tMetaEuk\texon\t{}\t{}\t{}\t{}\t.\tTarget_ID={};TCS_ID={}_exon_{};Parent={}_mRNA",
                gene.contig_id,
                ex_s1,
                ex_e1,
                ex_sc,
                gene.strand,
                gene.target_id,
                tcs_id,
                i,
                tcs_id
            )?;
            writeln!(
                f_gff,
                "{}\tMetaEuk\tCDS\t{}\t{}\t{}\t{}\t{}\tTarget_ID={};TCS_ID={}_CDS_{};Parent={}_exon_{}",
                gene.contig_id,
                ex_s1,
                ex_e1,
                ex_sc,
                gene.strand,
                ex.phase,
                gene.target_id,
                tcs_id,
                i,
                tcs_id,
                i
            )?;
        }

        // 4. metaeuk_headers.tsv (6-column MetaEuk headersMap format)
        let strand_sign = if gene.strand == '+' { 1 } else { -1 };
        let coord_span = format!("{}{}{}", anchor0, gene.strand, span);
        writeln!(
            f_hdr,
            "{}\t{}\t0\t{}\t{}\t{}",
            gene.contig_idx, coord_span, gene.target_idx, strand_sign, header
        )?;
    }

    f_prot.flush()?;
    f_cod.flush()?;
    f_gff.flush()?;
    f_hdr.flush()?;
    Ok(())
}
