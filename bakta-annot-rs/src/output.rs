//! Stage 4: Standardized Bakta/Prokka output writers:
//! - `<prefix>.gff3` (GFF3 v3 with `##sequence-region` + optional `##FASTA`)
//! - `<prefix>.gbff` (80-column GenBank flat file with LOCUS, FEATURES, ORIGIN)
//! - `<prefix>.tsv`  (Bakta 9-column feature table)
//! - `<prefix>.faa` / `<prefix>.hypotheticals.faa` (CDS proteins)
//! - `<prefix>.ffn`  (CDS nucleotide sequences)
//! - `<prefix>.fna`  (Contig nucleotide sequences)
//! - `<prefix>.txt`  (Bakta-style run summary)

use std::collections::{HashMap, HashSet};
use std::io::{self, Write};

use crate::annotate::{AnnotatedFeature, FeatureKind};
use crate::fasta::{decode_base, AssemblyStats, Contig};

pub const VERSION: &str = env!("CARGO_PKG_VERSION");

/// Aggregated annotation counts reported in `<prefix>.txt` and CLI summary.
#[derive(Clone, Debug, Default)]
pub struct AnnotationSummary {
    pub stats: Option<AssemblyStats>,
    pub coding_bp: usize,
    pub coding_density_pct: f64,
    pub n_rrna: usize,
    pub n_16s: usize,
    pub n_23s: usize,
    pub n_5s: usize,
    pub n_trna: usize,
    pub n_tmrna: usize,
    pub n_crispr: usize,
    pub n_cds: usize,
    pub n_hypothetical: usize,
    pub n_annotated: usize,
}

impl AnnotationSummary {
    pub fn compute(contigs: &[Contig], features: &[AnnotatedFeature]) -> Self {
        let stats = AssemblyStats::compute(contigs);
        let mut s = Self {
            stats: Some(stats.clone()),
            ..Default::default()
        };

        // Compute non-overlapping coding bp per contig for accurate coding density.
        let mut intervals_by_contig: Vec<Vec<(usize, usize)>> = vec![Vec::new(); contigs.len()];
        for f in features {
            match f.kind {
                FeatureKind::Rrna => {
                    s.n_rrna += 1;
                    if f.product.starts_with("16S") {
                        s.n_16s += 1;
                    } else if f.product.starts_with("23S") {
                        s.n_23s += 1;
                    } else if f.product.starts_with("5S") {
                        s.n_5s += 1;
                    }
                }
                FeatureKind::Trna => s.n_trna += 1,
                FeatureKind::Tmrna => s.n_tmrna += 1,
                FeatureKind::Crispr => s.n_crispr += 1,
                FeatureKind::Cds => {
                    s.n_cds += 1;
                    if f.is_hypothetical {
                        s.n_hypothetical += 1;
                    } else {
                        s.n_annotated += 1;
                    }
                    if f.contig_index >= 1 && f.contig_index <= contigs.len() {
                        intervals_by_contig[f.contig_index - 1].push((f.start, f.end));
                    }
                }
            }
        }

        let mut coding_bp = 0usize;
        for ivs in &mut intervals_by_contig {
            if ivs.is_empty() {
                continue;
            }
            ivs.sort_unstable();
            let mut cur_s = ivs[0].0;
            let mut cur_e = ivs[0].1;
            for &(st, en) in &ivs[1..] {
                if st <= cur_e {
                    if en > cur_e {
                        cur_e = en;
                    }
                } else {
                    coding_bp += cur_e - cur_s;
                    cur_s = st;
                    cur_e = en;
                }
            }
            coding_bp += cur_e - cur_s;
        }
        s.coding_bp = coding_bp;
        s.coding_density_pct = if stats.total_bp > 0 {
            100.0 * coding_bp as f64 / stats.total_bp as f64
        } else {
            0.0
        };
        s
    }
}

/// Escape special GFF3 attribute characters (`%`, `;`, `=`, `&`, `,`).
fn gff3_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for ch in s.chars() {
        match ch {
            '%' => out.push_str("%25"),
            ';' => out.push_str("%3B"),
            '=' => out.push_str("%3D"),
            '&' => out.push_str("%26"),
            ',' => out.push_str("%2C"),
            '\t' => out.push_str("%09"),
            '\n' | '\r' => out.push(' '),
            _ => out.push(ch),
        }
    }
    out
}

/// Write valid GFF3 (`<prefix>.gff3`) with optional trailing `##FASTA` sequences.
pub fn write_gff3<W: Write>(
    w: &mut W,
    contigs: &[Contig],
    features: &[AnnotatedFeature],
    include_fasta: bool,
) -> io::Result<()> {
    let mut seen_ids: HashSet<&str> = HashSet::with_capacity(contigs.len());
    for c in contigs {
        if c.id.is_empty() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "cannot write GFF3 for contig with empty identifier",
            ));
        }
        if !seen_ids.insert(c.id.as_str()) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("cannot write GFF3 with duplicate contig identifier '{}'", c.id),
            ));
        }
    }
    writeln!(w, "##gff-version 3")?;
    writeln!(
        w,
        "##feature-ontology https://github.com/The-Sequence-Ontology/SO-Ontologies/blob/v3.1/so.obo"
    )?;
    writeln!(w, "# Annotated with bakta-annot-rs")?;
    writeln!(w, "# Software: v{}", VERSION)?;
    for c in contigs {
        writeln!(w, "##sequence-region {} 1 {}", c.id, c.len())?;
    }

    let mut feat_by_contig: Vec<Vec<&AnnotatedFeature>> = vec![Vec::new(); contigs.len()];
    for f in features {
        if f.contig_index >= 1 && f.contig_index <= contigs.len() {
            feat_by_contig[f.contig_index - 1].push(f);
        }
    }

    for (ci, c) in contigs.iter().enumerate() {
        writeln!(
            w,
            "{}\tbakta-annot-rs\tregion\t1\t{}\t.\t+\t.\tID={};Name={}",
            c.id,
            c.len(),
            gff3_escape(&c.id),
            gff3_escape(&c.id)
        )?;
        for f in &feat_by_contig[ci] {
            let score_s = match f.score {
                Some(sc) => format!("{:.1}", sc),
                None => ".".to_string(),
            };
            let phase = if f.kind == FeatureKind::Cds { "0" } else { "." };
            let mut attrs = String::with_capacity(192);
            attrs.push_str("ID=");
            attrs.push_str(&gff3_escape(&f.locus_tag));
            attrs.push_str(";Name=");
            attrs.push_str(&gff3_escape(f.gene.as_deref().unwrap_or(&f.product)));
            if f.kind != FeatureKind::Crispr {
                attrs.push_str(";locus_tag=");
                attrs.push_str(&gff3_escape(&f.locus_tag));
            }
            attrs.push_str(";product=");
            attrs.push_str(&gff3_escape(&f.product));
            if let Some(ref g) = f.gene {
                attrs.push_str(";gene=");
                attrs.push_str(&gff3_escape(g));
            }
            if !f.ec_numbers.is_empty() {
                attrs.push_str(";eC_number=");
                attrs.push_str(&f.ec_numbers.join(","));
            }
            if !f.dbxrefs.is_empty() {
                attrs.push_str(";Dbxref=");
                let escaped: Vec<String> = f.dbxrefs.iter().map(|x| gff3_escape(x)).collect();
                attrs.push_str(&escaped.join(","));
            }
            if let Some(ref inf) = f.inference {
                attrs.push_str(";inference=");
                attrs.push_str(&gff3_escape(inf));
            }
            if f.kind == FeatureKind::Crispr {
                attrs.push_str(";rpt_family=CRISPR;rpt_type=direct");
                if let Some(ref rseq) = f.crispr_repeat_seq {
                    attrs.push_str(";rpt_unit_seq=");
                    attrs.push_str(rseq);
                }
            }
            if let Some(ref note) = f.note {
                attrs.push_str(";Note=");
                attrs.push_str(&gff3_escape(note));
            }

            writeln!(
                w,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                f.contig_id,
                f.kind.gff_source(),
                f.kind.gff_type(),
                f.start_1based(),
                f.end_1based(),
                score_s,
                f.gff_strand(),
                phase,
                attrs
            )?;
        }
    }

    if include_fasta {
        writeln!(w, "##FASTA")?;
        write_fna(w, contigs)?;
    }

    Ok(())
}

/// Write Bakta-compatible 9-column feature table (`<prefix>.tsv`).
pub fn write_tsv<W: Write>(w: &mut W, features: &[AnnotatedFeature]) -> io::Result<()> {
    writeln!(w, "# Annotated with bakta-annot-rs")?;
    writeln!(w, "# Software: v{}", VERSION)?;
    writeln!(
        w,
        "#Sequence Id\tType\tStart\tStop\tStrand\tLocus Tag\tGene\tProduct\tDbXrefs"
    )?;
    for f in features {
        let gene = f.gene.as_deref().unwrap_or("");
        let xrefs = f.dbxrefs.join(", ");
        let ltag = if f.kind == FeatureKind::Crispr {
            ""
        } else {
            f.locus_tag.as_str()
        };
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            f.contig_id,
            f.kind.tsv_type(),
            f.start_1based(),
            f.end_1based(),
            f.strand_char(),
            ltag,
            gene,
            f.product,
            xrefs
        )?;
    }
    Ok(())
}

/// Write CDS translated proteins FASTA (`<prefix>.faa` or `<prefix>.hypotheticals.faa`).
pub fn write_faa<W: Write>(
    w: &mut W,
    features: &[AnnotatedFeature],
    only_hypothetical: bool,
) -> io::Result<()> {
    for f in features {
        if f.kind != FeatureKind::Cds {
            continue;
        }
        if only_hypothetical && !f.is_hypothetical {
            continue;
        }
        if let Some(ref prot) = f.protein_seq {
            writeln!(w, ">{} {}", f.locus_tag, f.product)?;
            writeln!(w, "{}", prot)?;
        }
    }
    Ok(())
}

/// Write CDS nucleotide sequences FASTA (`<prefix>.ffn`).
pub fn write_ffn<W: Write>(w: &mut W, features: &[AnnotatedFeature]) -> io::Result<()> {
    for f in features {
        if f.kind != FeatureKind::Cds {
            continue;
        }
        if let Some(ref dna) = f.dna_seq {
            writeln!(w, ">{} {}", f.locus_tag, f.product)?;
            for chunk in dna.as_bytes().chunks(60) {
                w.write_all(chunk)?;
                w.write_all(b"\n")?;
            }
        }
    }
    Ok(())
}

/// Write contig nucleotide sequences FASTA (`<prefix>.fna`).
pub fn write_fna<W: Write>(w: &mut W, contigs: &[Contig]) -> io::Result<()> {
    let mut line_buf = [0u8; 61];
    line_buf[60] = b'\n';
    for c in contigs {
        if c.desc.is_empty() {
            writeln!(w, ">{}", c.id)?;
        } else {
            writeln!(w, ">{} {}", c.id, c.desc)?;
        }
        for chunk in c.seq.chunks(60) {
            for (i, &b) in chunk.iter().enumerate() {
                line_buf[i] = decode_base(b);
            }
            if chunk.len() == 60 {
                w.write_all(&line_buf)?;
            } else {
                w.write_all(&line_buf[..chunk.len()])?;
                w.write_all(b"\n")?;
            }
        }
    }
    Ok(())
}

/// Truncates `s` to at most `max_bytes` bytes without splitting a UTF-8 code point.
fn truncate_utf8_prefix(s: &str, max_bytes: usize) -> &str {
    if s.len() <= max_bytes {
        return s;
    }
    let mut end = max_bytes;
    while end > 0 && !s.is_char_boundary(end) {
        end -= 1;
    }
    &s[..end]
}

/// Write a valid GenBank flat file (`<prefix>.gbff`) with 80-column wrapped
/// `LOCUS`, `FEATURES`, qualifiers, and 60-bp `ORIGIN` sequence blocks.
pub fn write_gbff<W: Write>(
    w: &mut W,
    contigs: &[Contig],
    features: &[AnnotatedFeature],
) -> io::Result<()> {
    let mut feat_by_contig: HashMap<usize, Vec<&AnnotatedFeature>> = HashMap::new();
    for f in features {
        feat_by_contig.entry(f.contig_index).or_default().push(f);
    }

    for c in contigs {
        // GenBank LOCUS name field fits cleanly within columns 13..28 (truncate at UTF-8 boundary).
        let locus_name = truncate_utf8_prefix(&c.id, 16);
        let acc_name = truncate_utf8_prefix(&c.id, 64);
        writeln!(
            w,
            "LOCUS       {:<16} {:>11} bp    DNA     linear   BCT 01-JAN-2026",
            locus_name,
            c.len()
        )?;
        write_gb_header_field(
            w,
            "DEFINITION",
            &format!("{} annotated with bakta-annot-rs.", c.id),
        )?;
        writeln!(w, "ACCESSION   {}", acc_name)?;
        writeln!(w, "VERSION     {}", acc_name)?;
        writeln!(w, "KEYWORDS    .")?;
        writeln!(w, "SOURCE      Unknown.")?;
        writeln!(w, "  ORGANISM  Unknown.")?;
        writeln!(w, "            Unclassified.")?;
        writeln!(w, "COMMENT     Annotated with bakta-annot-rs v{}.", VERSION)?;
        writeln!(w, "FEATURES             Location/Qualifiers")?;
        writeln!(w, "     source          1..{}", c.len())?;
        writeln!(w, "                     /mol_type=\"genomic DNA\"")?;

        if let Some(c_feats) = feat_by_contig.get(&c.index) {
            for f in c_feats {
                let loc = format_gb_location(f);
                let gb_key = match f.kind {
                    FeatureKind::Cds => "CDS",
                    FeatureKind::Rrna => "rRNA",
                    FeatureKind::Trna => "tRNA",
                    FeatureKind::Tmrna => "tmRNA",
                    FeatureKind::Crispr => "repeat_region",
                };

                // Emit paired `gene` feature for gene-bearing features (standard GenBank convention).
                if f.kind != FeatureKind::Crispr {
                    writeln!(w, "     {:<15} {}", "gene", loc)?;
                    write_gb_qualifier(w, "locus_tag", &f.locus_tag, true)?;
                    if let Some(ref g) = f.gene {
                        write_gb_qualifier(w, "gene", g, true)?;
                    }
                }

                writeln!(w, "     {:<15} {}", gb_key, loc)?;
                if f.kind != FeatureKind::Crispr {
                    write_gb_qualifier(w, "locus_tag", &f.locus_tag, true)?;
                }
                if let Some(ref g) = f.gene {
                    write_gb_qualifier(w, "gene", g, true)?;
                }
                for ec in &f.ec_numbers {
                    write_gb_qualifier(w, "EC_number", ec, true)?;
                }
                if let Some(ref inf) = f.inference {
                    write_gb_qualifier(w, "inference", inf, true)?;
                }
                if f.kind == FeatureKind::Crispr {
                    write_gb_qualifier(w, "rpt_family", "CRISPR", true)?;
                    write_gb_qualifier(w, "rpt_type", "direct", false)?;
                    if let Some(ref rseq) = f.crispr_repeat_seq {
                        write_gb_qualifier(w, "rpt_unit_seq", rseq, true)?;
                    }
                }
                if let Some(ref note) = f.note {
                    write_gb_qualifier(w, "note", note, true)?;
                }
                if f.kind == FeatureKind::Cds {
                    write_gb_qualifier(w, "codon_start", "1", false)?;
                    write_gb_qualifier(
                        w,
                        "transl_table",
                        &f.transl_table.unwrap_or(11).to_string(),
                        false,
                    )?;
                }
                write_gb_qualifier(w, "product", &f.product, true)?;
                for xr in &f.dbxrefs {
                    write_gb_qualifier(w, "db_xref", xr, true)?;
                }
                if let Some(ref prot) = f.protein_seq {
                    write_gb_qualifier(w, "translation", prot, true)?;
                }
            }
        }

        // Write GenBank ORIGIN section: 60 lowercase bases per line in six 10-bp blocks.
        writeln!(w, "ORIGIN")?;
        let seq = &c.seq;
        let mut pos = 0usize;
        let mut row = String::with_capacity(80);
        while pos < seq.len() {
            row.clear();
            let line_end = (pos + 60).min(seq.len());
            use std::fmt::Write as FmtWrite;
            let _ = write!(&mut row, "{:>9}", pos + 1);
            let mut j = pos;
            while j < line_end {
                row.push(' ');
                let blk_end = (j + 10).min(line_end);
                for &b in &seq[j..blk_end] {
                    row.push(decode_base(b).to_ascii_lowercase() as char);
                }
                j = blk_end;
            }
            row.push('\n');
            w.write_all(row.as_bytes())?;
            pos = line_end;
        }
        writeln!(w, "//")?;
    }

    Ok(())
}

fn format_gb_location(f: &AnnotatedFeature) -> String {
    let left = if f.partial_left {
        format!("<{}", f.start_1based())
    } else {
        f.start_1based().to_string()
    };
    let right = if f.partial_right {
        format!(">{}", f.end_1based())
    } else {
        f.end_1based().to_string()
    };
    if f.strand < 0 {
        format!("complement({}..{})", left, right)
    } else {
        format!("{}..{}", left, right)
    }
}

/// Write a GenBank top-level header field (12-char label column) wrapped to <= 79 columns.
fn write_gb_header_field<W: Write>(w: &mut W, label: &str, text: &str) -> io::Result<()> {
    const MAX_VAL: usize = 67; // 12 + 67 = 79 <= 80 columns
    let bytes = text.as_bytes();
    let mut off = 0usize;
    let mut first = true;
    while off < bytes.len() {
        let mut end = (off + MAX_VAL).min(bytes.len());
        while end > off && !text.is_char_boundary(end) {
            end -= 1;
        }
        if end < bytes.len() {
            if let Some(sp) = text[off..end].rfind(' ') {
                if sp > 12 {
                    end = off + sp;
                }
            }
        }
        if first {
            writeln!(w, "{:<12}{}", label, &text[off..end])?;
            first = false;
        } else {
            writeln!(w, "            {}", &text[off..end])?;
        }
        off = end;
        if off < bytes.len() && text.as_bytes()[off] == b' ' {
            off += 1;
        }
    }
    Ok(())
}

/// Write a GenBank feature qualifier wrapped strictly to <= 80 columns with 21-space indent.
fn write_gb_qualifier<W: Write>(
    w: &mut W,
    key: &str,
    val: &str,
    quoted: bool,
) -> io::Result<()> {
    let indent = "                     "; // 21 spaces
    let clean_val = val.replace('"', "'");
    let full = if quoted {
        format!("/{}=\"{}\"", key, clean_val)
    } else {
        format!("/{}={}", key, clean_val)
    };
    const MAX_WIDTH: usize = 58; // 21 + 58 = 79 <= 80 columns
    let bytes = full.as_bytes();
    if bytes.len() <= MAX_WIDTH {
        writeln!(w, "{}{}", indent, full)?;
        return Ok(());
    }
    let mut off = 0usize;
    while off < bytes.len() {
        let mut end = (off + MAX_WIDTH).min(bytes.len());
        // Keep UTF-8 character boundaries intact.
        while end > off && !full.is_char_boundary(end) {
            end -= 1;
        }
        // Prefer breaking at a space for readable prose (not for translation strings).
        if end < bytes.len() && key != "translation" {
            if let Some(sp) = full[off..end].rfind(' ') {
                if sp > 12 {
                    end = off + sp;
                }
            }
        }
        writeln!(w, "{}{}", indent, &full[off..end])?;
        off = end;
        if off < bytes.len() && full.as_bytes()[off] == b' ' && key != "translation" {
            off += 1;
        }
    }
    Ok(())
}

/// Write Bakta-style human-readable run summary (`<prefix>.txt`).
pub fn write_summary_txt<W: Write>(w: &mut W, summary: &AnnotationSummary) -> io::Result<()> {
    let st = summary.stats.as_ref().expect("AssemblyStats populated");
    writeln!(w, "Sequence(s):")?;
    writeln!(w, "Length: {}", st.total_bp)?;
    writeln!(w, "Count: {}", st.contig_count)?;
    writeln!(w, "GC: {:.1}", st.gc_pct)?;
    writeln!(w, "N50: {}", st.n50)?;
    writeln!(w, "N90: {}", st.n90)?;
    writeln!(w, "N ratio: {:.1}", st.n_ratio_pct)?;
    writeln!(w, "coding density: {:.1}", summary.coding_density_pct)?;
    writeln!(w)?;
    writeln!(w, "Annotation:")?;
    writeln!(w, "tRNAs: {}", summary.n_trna)?;
    writeln!(w, "tmRNAs: {}", summary.n_tmrna)?;
    writeln!(
        w,
        "rRNAs: {} (16S: {}, 23S: {}, 5S: {})",
        summary.n_rrna, summary.n_16s, summary.n_23s, summary.n_5s
    )?;
    writeln!(w, "CRISPR arrays: {}", summary.n_crispr)?;
    writeln!(w, "CDSs: {}", summary.n_cds)?;
    writeln!(w, "hypotheticals: {}", summary.n_hypothetical)?;
    writeln!(w, "annotated: {}", summary.n_annotated)?;
    writeln!(w)?;
    writeln!(w, "bakta-annot-rs:")?;
    writeln!(w, "Software: v{}", VERSION)?;
    Ok(())
}
