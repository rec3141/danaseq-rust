//! Valid SAM header and alignment formatting with query-order streaming or coordinate sorting.

use crate::align::{format_cigar, Alignment};
use crate::seq::{revcomp_into, Contig, FastqRecord};
use std::io::{self, Write};

/// SAM output ordering mode.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SortOrder {
    Query,
    Coordinate,
}

/// Writes a valid SAM v1.6 header (`@HD`, `@SQ`, `@PG`).
pub fn write_sam_header<W: Write>(
    w: &mut W,
    contigs: &[Contig],
    sort_order: SortOrder,
    cmdline: &str,
) -> io::Result<()> {
    let so = match sort_order {
        SortOrder::Query => "unsorted",
        SortOrder::Coordinate => "coordinate",
    };
    writeln!(w, "@HD\tVN:1.6\tSO:{}", so)?;
    for c in contigs {
        writeln!(w, "@SQ\tSN:{}\tLN:{}", c.name, c.seq.len)?;
    }
    writeln!(w, "@PG\tID:bbmap-rs\tPN:bbmap-rs\tVN:0.1.0\tCL:{}", cmdline)?;
    Ok(())
}

/// A serialized SAM line paired with its coordinate sort key.
#[derive(Clone, Debug)]
pub struct SamLine {
    pub tid: u32,
    pub pos: u32,
    pub order: u64,
    pub line: String,
}

/// Formats one SAM record for a single-end read (mapped or unmapped).
pub fn format_single_sam(
    rec: &FastqRecord,
    aln: Option<&Alignment>,
    contigs: &[Contig],
    order: u64,
    rc_buf: &mut Vec<u8>,
) -> SamLine {
    let qname = String::from_utf8_lossy(rec.qname());
    match aln {
        None => {
            let line = format!(
                "{}\t4\t*\t0\t0\t*\t*\t0\t0\t{}\t{}\n",
                qname,
                String::from_utf8_lossy(&rec.seq),
                String::from_utf8_lossy(&rec.qual),
            );
            SamLine {
                tid: u32::MAX,
                pos: u32::MAX,
                order,
                line,
            }
        }
        Some(a) => {
            let mut flag: u16 = 0;
            if a.is_rev {
                flag |= 0x10;
            }
            if a.is_secondary {
                flag |= 0x100;
            }
            let rname = &contigs[a.contig_id as usize].name;
            let pos1 = a.pos + 1;
            let cigar = format_cigar(&a.cigar);

            let s_lo = a.emit_trim_left;
            let s_hi = rec.seq.len().saturating_sub(a.emit_trim_right);
            let seq_slice = &rec.seq[s_lo..s_hi];
            let qual_slice = &rec.qual[s_lo..s_hi];

            let (seq_str, qual_str) = if a.is_rev {
                revcomp_into(seq_slice, rc_buf);
                let rev_q: Vec<u8> = qual_slice.iter().rev().copied().collect();
                (
                    String::from_utf8_lossy(rc_buf).into_owned(),
                    String::from_utf8_lossy(&rev_q).into_owned(),
                )
            } else {
                (
                    String::from_utf8_lossy(seq_slice).into_owned(),
                    String::from_utf8_lossy(qual_slice).into_owned(),
                )
            };

            let line = format!(
                "{}\t{}\t{}\t{}\t{}\t{}\t*\t0\t0\t{}\t{}\tNM:i:{}\tAS:i:{}\n",
                qname, flag, rname, pos1, a.mapq, cigar, seq_str, qual_str, a.nm, a.score
            );
            SamLine {
                tid: a.contig_id,
                pos: a.pos,
                order,
                line,
            }
        }
    }
}

/// Formats SAM records for a paired-end read pair (`r1`, `r2`), emitting primary and any secondary alignments.
#[allow(clippy::too_many_arguments)]
pub fn format_pair_sam(
    r1: &FastqRecord,
    r2: &FastqRecord,
    r1_alns: &[Alignment],
    r2_alns: &[Alignment],
    proper_pair: bool,
    contigs: &[Contig],
    base_order: u64,
    rc_buf: &mut Vec<u8>,
    out: &mut Vec<SamLine>,
) {
    let p1 = r1_alns.first();
    let p2 = r2_alns.first();

    // Emit primary R1 record.
    out.push(format_mate_sam(
        r1,
        p1,
        p2,
        true,
        proper_pair,
        contigs,
        base_order,
        rc_buf,
    ));

    // Emit primary R2 record.
    out.push(format_mate_sam(
        r2,
        p2,
        p1,
        false,
        proper_pair,
        contigs,
        base_order + 1,
        rc_buf,
    ));

    // Emit any secondary R1 alignments (ambig=all).
    let mut seq_ord = base_order + 2;
    for s1 in r1_alns.iter().skip(1) {
        out.push(format_mate_sam(
            r1,
            Some(s1),
            p2,
            true,
            false,
            contigs,
            seq_ord,
            rc_buf,
        ));
        seq_ord += 1;
    }

    // Emit any secondary R2 alignments (ambig=all).
    for s2 in r2_alns.iter().skip(1) {
        out.push(format_mate_sam(
            r2,
            Some(s2),
            p1,
            false,
            false,
            contigs,
            seq_ord,
            rc_buf,
        ));
        seq_ord += 1;
    }
}

#[allow(clippy::too_many_arguments)]
fn format_mate_sam(
    rec: &FastqRecord,
    aln: Option<&Alignment>,
    mate_primary: Option<&Alignment>,
    is_first: bool,
    proper_pair: bool,
    contigs: &[Contig],
    order: u64,
    rc_buf: &mut Vec<u8>,
) -> SamLine {
    let qname = String::from_utf8_lossy(rec.qname());
    let mut flag: u16 = 0x1 | if is_first { 0x40 } else { 0x80 };

    if let Some(mp) = mate_primary {
        if mp.is_rev {
            flag |= 0x20;
        }
    } else {
        flag |= 0x8;
    }

    match aln {
        None => {
            flag |= 0x4;
            let (rnext, pnext) = match mate_primary {
                Some(mp) => (contigs[mp.contig_id as usize].name.as_str(), mp.pos + 1),
                None => ("*", 0),
            };
            let line = format!(
                "{}\t{}\t*\t0\t0\t*\t{}\t{}\t0\t{}\t{}\n",
                qname,
                flag,
                rnext,
                pnext,
                String::from_utf8_lossy(&rec.seq),
                String::from_utf8_lossy(&rec.qual),
            );
            SamLine {
                tid: u32::MAX,
                pos: u32::MAX,
                order,
                line,
            }
        }
        Some(a) => {
            if a.is_rev {
                flag |= 0x10;
            }
            if a.is_secondary {
                flag |= 0x100;
            } else if proper_pair && mate_primary.is_some() {
                flag |= 0x2;
            }

            let rname = &contigs[a.contig_id as usize].name;
            let pos1 = a.pos + 1;
            let cigar = format_cigar(&a.cigar);

            let (rnext, pnext, tlen): (&str, u32, i64) = match mate_primary {
                None => ("*", 0, 0),
                Some(mp) => {
                    if mp.contig_id == a.contig_id {
                        let tlen_val = if !a.is_secondary {
                            let left = a.pos.min(mp.pos) as i64;
                            let right = a.ref_end.max(mp.ref_end) as i64;
                            let span = right - left;
                            if a.pos < mp.pos || (a.pos == mp.pos && is_first) {
                                span
                            } else {
                                -span
                            }
                        } else {
                            0
                        };
                        ("=", mp.pos + 1, tlen_val)
                    } else {
                        (contigs[mp.contig_id as usize].name.as_str(), mp.pos + 1, 0)
                    }
                }
            };

            let s_lo = a.emit_trim_left;
            let s_hi = rec.seq.len().saturating_sub(a.emit_trim_right);
            let seq_slice = &rec.seq[s_lo..s_hi];
            let qual_slice = &rec.qual[s_lo..s_hi];

            let (seq_str, qual_str) = if a.is_rev {
                revcomp_into(seq_slice, rc_buf);
                let rev_q: Vec<u8> = qual_slice.iter().rev().copied().collect();
                (
                    String::from_utf8_lossy(rc_buf).into_owned(),
                    String::from_utf8_lossy(&rev_q).into_owned(),
                )
            } else {
                (
                    String::from_utf8_lossy(seq_slice).into_owned(),
                    String::from_utf8_lossy(qual_slice).into_owned(),
                )
            };

            let line = format!(
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\tNM:i:{}\tAS:i:{}\n",
                qname, flag, rname, pos1, a.mapq, cigar, rnext, pnext, tlen, seq_str, qual_str,
                a.nm, a.score
            );
            SamLine {
                tid: a.contig_id,
                pos: a.pos,
                order,
                line,
            }
        }
    }
}
