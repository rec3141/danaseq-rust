//! Drop-in PAF (12-column + minimap2 tags) and SAM (`-a`) formatting.

use std::fmt::Write as FmtWrite;
use std::io::{self, Write};

use crate::align::{format_cigar, push_cigar, Alignment, CIGAR_H, CIGAR_S};
use crate::index::MinimizerIndex;
use crate::seq::{revcomp, to_upper_dna, SeqRecord};

/// Writes SAM `@HD`, `@SQ`, and `@PG` header lines.
pub fn write_sam_header<W: Write>(
    w: &mut W,
    index: &MinimizerIndex,
    cmdline: &str,
) -> io::Result<()> {
    writeln!(w, "@HD\tVN:1.6\tSO:unsorted")?;
    for r in &index.refs {
        writeln!(w, "@SQ\tSN:{}\tLN:{}", r.name, r.len)?;
    }
    writeln!(
        w,
        "@PG\tID:lr-map-rs\tPN:lr-map-rs\tVN:{}\tCL:{}",
        env!("CARGO_PKG_VERSION"),
        cmdline
    )?;
    Ok(())
}

/// Formats a single alignment into exact 12-column minimap2 PAF with tags.
pub fn format_paf_record(
    rec: &SeqRecord,
    aln: &Alignment,
    index: &MinimizerIndex,
    with_cigar: bool,
    out: &mut String,
) {
    let rinfo = &index.refs[aln.ref_id as usize];
    let strand_ch = if aln.strand == 0 { '+' } else { '-' };
    let tp = if aln.is_primary { 'P' } else { 'S' };

    let _ = write!(
        out,
        "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\ttp:A:{}\tcm:i:{}\ts1:i:{}\ts2:i:{}\tdv:f:{:.4}",
        rec.name,
        rec.seq.len(),
        aln.qs,
        aln.qe,
        strand_ch,
        rinfo.name,
        rinfo.len,
        aln.rs,
        aln.re,
        aln.mlen,
        aln.blen,
        aln.mapq,
        tp,
        aln.n_anchors,
        aln.chain_score,
        aln.sub_score,
        aln.dv
    );

    if with_cigar && !aln.cigar.is_empty() {
        let _ = write!(
            out,
            "\tNM:i:{}\tms:i:{}\tAS:i:{}\tnn:i:{}\tde:f:{:.4}\trl:i:{}\tcg:Z:",
            aln.nm, aln.max_dp_score, aln.aln_score, aln.nn, aln.de, aln.rl
        );
        format_cigar(&aln.cigar, out);
    } else {
        let _ = write!(out, "\trl:i:{}", aln.rl);
    }
    out.push('\n');
}

/// Formats an unmapped SAM alignment record (`FLAG = 4`).
pub fn format_sam_unmapped(rec: &SeqRecord, out: &mut String) {
    let seq_upper = to_upper_dna(&rec.seq);
    let seq_str = if seq_upper.is_empty() {
        "*"
    } else {
        std::str::from_utf8(&seq_upper).unwrap_or("*")
    };
    let qual_str = if rec.qual.len() == rec.seq.len() && !rec.qual.is_empty() {
        std::str::from_utf8(&rec.qual).unwrap_or("*")
    } else {
        "*"
    };
    let _ = writeln!(
        out,
        "{}\t4\t*\t0\t0\t*\t*\t0\t0\t{}\t{}",
        rec.name, seq_str, qual_str
    );
}

/// Builds the clipped CIGAR string for a SAM alignment (`H` for supplementary, `S` otherwise).
fn build_sam_cigar_string(qlen: u32, aln: &Alignment) -> String {
    let left_clip = aln.qs_oriented;
    let right_clip = qlen.saturating_sub(aln.qe_oriented);
    let use_hard_clip = aln.is_primary && aln.is_supplementary;
    let clip_op = if use_hard_clip { CIGAR_H } else { CIGAR_S };

    let mut full_cigar: Vec<u32> = Vec::with_capacity(aln.cigar.len() + 2);
    if left_clip > 0 {
        push_cigar(&mut full_cigar, clip_op, left_clip);
    }
    for &w in &aln.cigar {
        push_cigar(&mut full_cigar, (w & 0xf) as u8, w >> 4);
    }
    if right_clip > 0 {
        push_cigar(&mut full_cigar, clip_op, right_clip);
    }
    let mut cigar_str = String::with_capacity(full_cigar.len() * 4);
    format_cigar(&full_cigar, &mut cigar_str);
    cigar_str
}

/// Formats all SAM alignments for a single query, computing and emitting `SA:Z` across
/// primary and supplementary alignments when a read has chimeric/split segments.
pub fn format_sam_alignments(
    rec: &SeqRecord,
    alns: &[Alignment],
    index: &MinimizerIndex,
    out: &mut String,
) {
    let qlen = rec.seq.len() as u32;
    let pri_indices: Vec<usize> = alns
        .iter()
        .enumerate()
        .filter_map(|(i, a)| a.is_primary.then_some(i))
        .collect();

    let sa_entries: Vec<(usize, String)> = if pri_indices.len() >= 2 {
        pri_indices
            .iter()
            .map(|&i| {
                let a = &alns[i];
                let rname = &index.refs[a.ref_id as usize].name;
                let strand_ch = if a.strand == 0 { '+' } else { '-' };
                let cigar = build_sam_cigar_string(qlen, a);
                (
                    i,
                    format!(
                        "{},{},{},{},{},{};",
                        rname,
                        a.rs + 1,
                        strand_ch,
                        cigar,
                        a.mapq,
                        a.nm
                    ),
                )
            })
            .collect()
    } else {
        Vec::new()
    };

    let mut sa_buf = String::new();
    for (idx, aln) in alns.iter().enumerate() {
        let sa_opt = if aln.is_primary && sa_entries.len() >= 2 {
            sa_buf.clear();
            for (other_idx, entry) in &sa_entries {
                if *other_idx != idx {
                    sa_buf.push_str(entry);
                }
            }
            if sa_buf.is_empty() {
                None
            } else {
                Some(sa_buf.as_str())
            }
        } else {
            None
        };
        format_sam_record_with_sa(rec, aln, index, sa_opt, out);
    }
}

/// Formats a mapped SAM alignment record with primary/secondary/supplementary flags,
/// properly clipped CIGAR, oriented SEQ/QUAL, and standard tags (`NM:i:`, `ms:i:`, `tp:A:`, etc.).
pub fn format_sam_record(
    rec: &SeqRecord,
    aln: &Alignment,
    index: &MinimizerIndex,
    out: &mut String,
) {
    format_sam_record_with_sa(rec, aln, index, None, out);
}

/// Formats a mapped SAM alignment record with an optional `SA:Z` supplementary tag.
pub fn format_sam_record_with_sa(
    rec: &SeqRecord,
    aln: &Alignment,
    index: &MinimizerIndex,
    sa_tag: Option<&str>,
    out: &mut String,
) {
    let qlen = rec.seq.len() as u32;
    let rinfo = &index.refs[aln.ref_id as usize];

    let mut flag: u16 = 0;
    if aln.strand == 1 {
        flag |= 0x10;
    }
    if !aln.is_primary {
        flag |= 0x100;
    } else if aln.is_supplementary {
        flag |= 0x800;
    }

    // Supplementary alignments use hard clipping (`H`) with sliced SEQ/QUAL;
    // primary alignments use soft clipping (`S`) with full SEQ/QUAL;
    // secondary alignments emit `*` for SEQ/QUAL with soft clipping (`S`).
    let use_hard_clip = aln.is_primary && aln.is_supplementary;
    let cigar_str = build_sam_cigar_string(qlen, aln);

    let (seq_field, qual_field) = if !aln.is_primary {
        ("*".to_string(), "*".to_string())
    } else {
        let oriented_seq = if aln.strand == 0 {
            to_upper_dna(&rec.seq)
        } else {
            revcomp(&rec.seq)
        };
        let has_qual = rec.qual.len() == rec.seq.len() && !rec.qual.is_empty();
        let oriented_qual: Vec<u8> = if has_qual {
            if aln.strand == 0 {
                rec.qual.clone()
            } else {
                rec.qual.iter().rev().copied().collect()
            }
        } else {
            Vec::new()
        };

        if use_hard_clip {
            let s = aln.qs_oriented as usize;
            let e = aln.qe_oriented as usize;
            let slice = &oriented_seq[s..e];
            let s_str = if slice.is_empty() {
                "*".to_string()
            } else {
                String::from_utf8_lossy(slice).into_owned()
            };
            let q_str = if has_qual && !slice.is_empty() {
                String::from_utf8_lossy(&oriented_qual[s..e]).into_owned()
            } else {
                "*".to_string()
            };
            (s_str, q_str)
        } else {
            let s_str = if oriented_seq.is_empty() {
                "*".to_string()
            } else {
                String::from_utf8_lossy(&oriented_seq).into_owned()
            };
            let q_str = if has_qual && !oriented_seq.is_empty() {
                String::from_utf8_lossy(&oriented_qual).into_owned()
            } else {
                "*".to_string()
            };
            (s_str, q_str)
        }
    };

    let tp = if aln.is_primary { 'P' } else { 'S' };
    let pos_1based = aln.rs + 1;

    let _ = write!(
        out,
        "{}\t{}\t{}\t{}\t{}\t{}\t*\t0\t0\t{}\t{}\tNM:i:{}\tms:i:{}\tAS:i:{}\tnn:i:{}\ttp:A:{}\tcm:i:{}\ts1:i:{}\ts2:i:{}\tde:f:{:.4}\trl:i:{}",
        rec.name,
        flag,
        rinfo.name,
        pos_1based,
        aln.mapq,
        cigar_str,
        seq_field,
        qual_field,
        aln.nm,
        aln.max_dp_score,
        aln.aln_score,
        aln.nn,
        tp,
        aln.n_anchors,
        aln.chain_score,
        aln.sub_score,
        aln.de,
        aln.rl
    );
    if let Some(sa) = sa_tag {
        let _ = write!(out, "\tSA:Z:{}", sa);
    }
    out.push('\n');
}
