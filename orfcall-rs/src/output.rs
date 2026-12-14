//! Prodigal-compatible protein FASTA (`.faa`), nucleotide FASTA (`.fna`),
//! and GFF3 (`.gff3`) output writers.

use std::io::{self, Write};

use crate::dp::{ContigResult, PredictedGene};
use crate::fasta::{complement_base, decode_base, Contig};

pub const VERSION: &str = env!("CARGO_PKG_VERSION");

/// Format Prodigal-style FASTA header line (without leading `>` or trailing newline).
pub fn format_prodigal_header(contig: &Contig, gene: &PredictedGene) -> String {
    format!(
        "{}_{} # {} # {} # {} # ID={}_{};partial={};start_type={};rbs_motif={};rbs_spacer={};gc_cont={:.3}",
        contig.id,
        gene.gene_index,
        gene.start_1based(),
        gene.end_1based(),
        gene.strand,
        contig.index,
        gene.gene_index,
        gene.partial_str(),
        gene.start_type.as_str(),
        gene.rbs_motif,
        gene.rbs_spacer,
        gene.gc_content,
    )
}

/// Extract oriented nucleotide sequence (`0..=4` encoded) for a predicted gene.
pub fn extract_gene_nt(contig: &Contig, gene: &PredictedGene) -> Vec<u8> {
    let slice = &contig.seq[gene.start..gene.end];
    if gene.strand > 0 {
        slice.to_vec()
    } else {
        slice.iter().rev().map(|&b| complement_base(b)).collect()
    }
}

/// Write translated protein FASTA (`.faa`, 60 aa/line, trailing `*` on complete 3' ends).
pub fn write_faa<W: Write>(
    writer: &mut W,
    contigs: &[Contig],
    results: &[ContigResult],
) -> io::Result<()> {
    for (contig, res) in contigs.iter().zip(results.iter()) {
        for gene in &res.genes {
            let hdr = format_prodigal_header(contig, gene);
            writeln!(writer, ">{}", hdr)?;
            let nt = extract_gene_nt(contig, gene);
            let aa = gene.code.translate_slice(&nt, gene.is_5p_partial());
            for chunk in aa.chunks(60) {
                writer.write_all(chunk)?;
                writer.write_all(b"\n")?;
            }
        }
    }
    Ok(())
}

/// Write nucleotide gene FASTA (`.fna`, 70 nt/line, gene strand orientation).
pub fn write_fna<W: Write>(
    writer: &mut W,
    contigs: &[Contig],
    results: &[ContigResult],
) -> io::Result<()> {
    let mut ascii = Vec::new();
    for (contig, res) in contigs.iter().zip(results.iter()) {
        for gene in &res.genes {
            let hdr = format_prodigal_header(contig, gene);
            writeln!(writer, ">{}", hdr)?;
            let nt = extract_gene_nt(contig, gene);
            ascii.clear();
            ascii.reserve(nt.len());
            for &b in &nt {
                ascii.push(decode_base(b));
            }
            for chunk in ascii.chunks(70) {
                writer.write_all(chunk)?;
                writer.write_all(b"\n")?;
            }
        }
    }
    Ok(())
}

/// Write Prodigal-compatible GFF3 gene predictions.
pub fn write_gff3<W: Write>(
    writer: &mut W,
    contigs: &[Contig],
    results: &[ContigResult],
) -> io::Result<()> {
    writeln!(writer, "##gff-version  3")?;
    for (contig, res) in contigs.iter().zip(results.iter()) {
        let seqhdr = if contig.desc.is_empty() {
            contig.id.clone()
        } else {
            format!("{} {}", contig.id, contig.desc)
        };
        writeln!(
            writer,
            "# Sequence Data: seqnum={};seqlen={};seqhdr=\"{}\"",
            contig.index,
            contig.len(),
            seqhdr
        )?;
        let model_gc_pct = res.model_gc.unwrap_or_else(|| contig.gc_fraction()) * 100.0;
        writeln!(
            writer,
            "# Model Data: version=orfcall-rs.v{};run_type=Metagenomic;gc_cont={:.2};transl_table={};uses_sd={}",
            VERSION,
            model_gc_pct,
            res.code.id(),
            if res.uses_sd { 1 } else { 0 }
        )?;

        for gene in &res.genes {
            let strand_ch = if gene.strand > 0 { '+' } else { '-' };
            writeln!(
                writer,
                "{}\torfcall-rs_v{}\tCDS\t{}\t{}\t{:.1}\t{}\t0\tID={}_{};partial={};start_type={};rbs_motif={};rbs_spacer={};gc_cont={:.3};transl_table={};conf={:.2};score={:.2};cscore={:.2};sscore={:.2};rscore={:.2};uscore={:.2};tscore={:.2};",
                contig.id,
                VERSION,
                gene.start_1based(),
                gene.end_1based(),
                gene.total_score,
                strand_ch,
                contig.index,
                gene.gene_index,
                gene.partial_str(),
                gene.start_type.as_str(),
                gene.rbs_motif,
                gene.rbs_spacer,
                gene.gc_content,
                gene.code.id(),
                gene.confidence,
                gene.total_score,
                gene.coding_score,
                gene.start_score,
                gene.rbs_score,
                gene.uscore,
                gene.type_score,
            )?;
        }
    }
    Ok(())
}
