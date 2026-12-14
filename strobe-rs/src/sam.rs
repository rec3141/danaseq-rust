//! SAM header and alignment record formatting (SAM v1.6 compliant).

use std::fmt::Write as FmtWrite;
use std::io::{self, Write};

use crate::align::{Alignment, CigarOp};
use crate::index::StrobeIndex;
use crate::seq::{FastqRecord, COMP_BASE};

/// Optional `@RG` read-group metadata for SAM headers and records.
#[derive(Clone, Debug, Default)]
pub struct ReadGroup {
    pub id: Option<String>,
    pub tags: Vec<String>,
}

/// Writes the SAM header (`@HD`, `@SQ`, optional `@RG`, and `@PG`) to `out`.
pub fn write_sam_header<W: Write>(
    out: &mut W,
    index: &StrobeIndex,
    rg: &ReadGroup,
    cmdline: &str,
) -> io::Result<()> {
    writeln!(out, "@HD\tVN:1.6\tSO:unsorted")?;
    for r in &index.refs {
        writeln!(out, "@SQ\tSN:{}\tLN:{}", r.name, r.len)?;
    }
    if let Some(id) = &rg.id {
        write!(out, "@RG\tID:{}", id)?;
        for tag in &rg.tags {
            write!(out, "\t{}", tag)?;
        }
        writeln!(out)?;
    }
    writeln!(
        out,
        "@PG\tID:strobe-rs\tPN:strobe-rs\tVN:{}\tCL:{}",
        env!("CARGO_PKG_VERSION"),
        cmdline
    )?;
    Ok(())
}

/// Computes MAPQ (0..=60) from best score `s1`, runner-up score `s2`, and number of tied/near-best hits.
/// Unique alignments (`s2 == 0`) are scored from their own alignment score margin rather than
/// penalizing soft-clipped ends against the full-read `max_possible` score.
pub fn compute_mapq(s1: i32, s2: i32, n_sub: usize, _max_possible: i32) -> u8 {
    if s1 <= 0 {
        return 0;
    }
    if s2 >= s1 {
        return 0;
    }
    let diff = (s1 - s2) as f64;
    let raw = if s2 == 0 {
        (diff * 2.0).round()
    } else {
        let sub_pen = 4.343 * (n_sub.max(1) as f64).ln();
        (diff * 2.8 - sub_pen).round()
    };
    raw.clamp(0.0, 60.0) as u8
}

/// Appends a single-end SAM record to `buf`.
pub fn format_se_sam(
    buf: &mut Vec<u8>,
    rec: &FastqRecord,
    aln: Option<&Alignment>,
    mapq: u8,
    index: &StrobeIndex,
    rg_id: Option<&str>,
    omit_unmapped: bool,
) {
    if aln.is_none() && omit_unmapped {
        return;
    }
    let (flag, rname, pos, mq, cigar_opt, nm_as) = match aln {
        Some(a) => {
            let fl = if a.is_rev { 0x10u16 } else { 0u16 };
            (
                fl,
                index.refs[a.ref_id as usize].name.as_str(),
                a.pos + 1,
                mapq,
                Some(a.cigar.as_slice()),
                Some((a.nm, a.score)),
            )
        }
        None => (0x4u16, "*", 0u32, 0u8, None, None),
    };

    append_sam_record(
        buf,
        &rec.name,
        flag,
        rname,
        pos,
        mq,
        cigar_opt,
        "*",
        0,
        0,
        &rec.seq,
        &rec.qual,
        (flag & 0x10) != 0,
        nm_as,
        rg_id,
    );
}

/// Appends paired-end SAM records for `(r1, r2)` to `buf`.
#[allow(clippy::too_many_arguments)]
pub fn format_pe_sam(
    buf: &mut Vec<u8>,
    r1: &FastqRecord,
    r2: &FastqRecord,
    aln1: Option<&Alignment>,
    aln2: Option<&Alignment>,
    mapq1: u8,
    mapq2: u8,
    proper_pair: bool,
    index: &StrobeIndex,
    rg_id: Option<&str>,
    omit_unmapped: bool,
) {
    let m1 = aln1.is_some();
    let m2 = aln2.is_some();
    if omit_unmapped && !m1 && !m2 {
        return;
    }

    let (tlen1, tlen2) = match (aln1, aln2) {
        (Some(a1), Some(a2)) if a1.ref_id == a2.ref_id => {
            let left = a1.pos.min(a2.pos) as i64;
            let right = a1.ref_end.max(a2.ref_end) as i64;
            let span = (right - left) as i32;
            if a1.pos <= a2.pos {
                (span, -span)
            } else {
                (-span, span)
            }
        }
        _ => (0, 0),
    };

    // Mate 1
    {
        let mut flag1: u16 = 0x1 | 0x40;
        if proper_pair && m1 && m2 {
            flag1 |= 0x2;
        }
        if !m1 {
            flag1 |= 0x4;
        }
        if !m2 {
            flag1 |= 0x8;
        }
        if let Some(a1) = aln1 {
            if a1.is_rev {
                flag1 |= 0x10;
            }
        }
        if let Some(a2) = aln2 {
            if a2.is_rev {
                flag1 |= 0x20;
            }
        }

        let (rname1, pos1, mq1, cig1, tags1) = match aln1 {
            Some(a1) => (
                index.refs[a1.ref_id as usize].name.as_str(),
                a1.pos + 1,
                mapq1,
                Some(a1.cigar.as_slice()),
                Some((a1.nm, a1.score)),
            ),
            None => match aln2 {
                Some(a2) => (index.refs[a2.ref_id as usize].name.as_str(), a2.pos + 1, 0, None, None),
                None => ("*", 0, 0, None, None),
            },
        };

        let (rnext1, pnext1) = match (aln1, aln2) {
            (Some(a1), Some(a2)) => {
                if a1.ref_id == a2.ref_id {
                    ("=", a2.pos + 1)
                } else {
                    (index.refs[a2.ref_id as usize].name.as_str(), a2.pos + 1)
                }
            }
            (Some(_), None) => ("=", pos1),
            (None, Some(a2)) => ("=", a2.pos + 1),
            (None, None) => ("*", 0),
        };

        append_sam_record(
            buf,
            &r1.name,
            flag1,
            rname1,
            pos1,
            mq1,
            cig1,
            rnext1,
            pnext1,
            tlen1,
            &r1.seq,
            &r1.qual,
            (flag1 & 0x10) != 0,
            tags1,
            rg_id,
        );
    }

    // Mate 2
    {
        let mut flag2: u16 = 0x1 | 0x80;
        if proper_pair && m1 && m2 {
            flag2 |= 0x2;
        }
        if !m2 {
            flag2 |= 0x4;
        }
        if !m1 {
            flag2 |= 0x8;
        }
        if let Some(a2) = aln2 {
            if a2.is_rev {
                flag2 |= 0x10;
            }
        }
        if let Some(a1) = aln1 {
            if a1.is_rev {
                flag2 |= 0x20;
            }
        }

        let (rname2, pos2, mq2, cig2, tags2) = match aln2 {
            Some(a2) => (
                index.refs[a2.ref_id as usize].name.as_str(),
                a2.pos + 1,
                mapq2,
                Some(a2.cigar.as_slice()),
                Some((a2.nm, a2.score)),
            ),
            None => match aln1 {
                Some(a1) => (index.refs[a1.ref_id as usize].name.as_str(), a1.pos + 1, 0, None, None),
                None => ("*", 0, 0, None, None),
            },
        };

        let (rnext2, pnext2) = match (aln2, aln1) {
            (Some(a2), Some(a1)) => {
                if a2.ref_id == a1.ref_id {
                    ("=", a1.pos + 1)
                } else {
                    (index.refs[a1.ref_id as usize].name.as_str(), a1.pos + 1)
                }
            }
            (Some(_), None) => ("=", pos2),
            (None, Some(a1)) => ("=", a1.pos + 1),
            (None, None) => ("*", 0),
        };

        append_sam_record(
            buf,
            &r2.name,
            flag2,
            rname2,
            pos2,
            mq2,
            cig2,
            rnext2,
            pnext2,
            tlen2,
            &r2.seq,
            &r2.qual,
            (flag2 & 0x10) != 0,
            tags2,
            rg_id,
        );
    }
}

#[allow(clippy::too_many_arguments)]
fn append_sam_record(
    buf: &mut Vec<u8>,
    qname: &[u8],
    flag: u16,
    rname: &str,
    pos: u32,
    mapq: u8,
    cigar: Option<&[CigarOp]>,
    rnext: &str,
    pnext: u32,
    tlen: i32,
    seq: &[u8],
    qual: &[u8],
    is_rev: bool,
    nm_as: Option<(u32, i32)>,
    rg_id: Option<&str>,
) {
    buf.extend_from_slice(qname);
    buf.push(b'\t');
    push_u32(buf, flag as u32);
    buf.push(b'\t');
    buf.extend_from_slice(rname.as_bytes());
    buf.push(b'\t');
    push_u32(buf, pos);
    buf.push(b'\t');
    push_u32(buf, mapq as u32);
    buf.push(b'\t');
    match cigar {
        Some(ops) if !ops.is_empty() => {
            for &op in ops {
                push_u32(buf, op.len());
                buf.push(op.code());
            }
        }
        _ => buf.push(b'*'),
    }
    buf.push(b'\t');
    buf.extend_from_slice(rnext.as_bytes());
    buf.push(b'\t');
    push_u32(buf, pnext);
    buf.push(b'\t');
    push_i32(buf, tlen);
    buf.push(b'\t');

    if seq.is_empty() {
        buf.push(b'*');
    } else if is_rev {
        for &b in seq.iter().rev() {
            buf.push(COMP_BASE[b as usize]);
        }
    } else {
        buf.extend_from_slice(seq);
    }
    buf.push(b'\t');
    if qual.is_empty() || qual.len() != seq.len() {
        buf.push(b'*');
    } else if is_rev {
        for &q in qual.iter().rev() {
            buf.push(q);
        }
    } else {
        buf.extend_from_slice(qual);
    }

    if let Some((nm, as_score)) = nm_as {
        buf.extend_from_slice(b"\tNM:i:");
        push_u32(buf, nm);
        buf.extend_from_slice(b"\tAS:i:");
        push_i32(buf, as_score);
    }
    if let Some(rg) = rg_id {
        buf.extend_from_slice(b"\tRG:Z:");
        buf.extend_from_slice(rg.as_bytes());
    }
    buf.push(b'\n');
}

/// Formats a CIGAR slice to a `String` (useful for tests and diagnostics).
pub fn cigar_to_string(ops: &[CigarOp]) -> String {
    let mut s = String::new();
    for &op in ops {
        let _ = write!(s, "{}{}", op.len(), op.code() as char);
    }
    s
}

#[inline]
fn push_u32(buf: &mut Vec<u8>, mut v: u32) {
    if v == 0 {
        buf.push(b'0');
        return;
    }
    let mut tmp = [0u8; 10];
    let mut idx = 0;
    while v > 0 {
        tmp[idx] = b'0' + (v % 10) as u8;
        v /= 10;
        idx += 1;
    }
    while idx > 0 {
        idx -= 1;
        buf.push(tmp[idx]);
    }
}

#[inline]
fn push_i32(buf: &mut Vec<u8>, v: i32) {
    if v < 0 {
        buf.push(b'-');
        push_u32(buf, v.unsigned_abs());
    } else {
        push_u32(buf, v as u32);
    }
}
