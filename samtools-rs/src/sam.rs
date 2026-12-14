use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufRead, BufReader, Cursor, Read, Write};
use std::path::Path;

use crate::bam::{
    aux_value_len, reg2bin, BamHeader, BamRecordRef, BAM_FUNMAP, BAM_MAGIC, CIGAR_OPS, NT16_TABLE,
    SEQ_NT16_STR,
};
use crate::bgzf::BgzfReader;

/// Appends a base-10 unsigned 32-bit integer directly to `out` without formatting overhead.
#[inline]
fn push_u32(out: &mut Vec<u8>, mut v: u32) {
    if v < 10 {
        out.push(b'0' + v as u8);
        return;
    }
    let mut tmp = [0u8; 10];
    let mut idx = 10;
    while v > 0 {
        idx -= 1;
        tmp[idx] = b'0' + (v % 10) as u8;
        v /= 10;
    }
    out.extend_from_slice(&tmp[idx..]);
}

/// Appends a base-10 signed 32-bit integer directly to `out` without formatting overhead.
#[inline]
fn push_i32(out: &mut Vec<u8>, v: i32) {
    if v < 0 {
        out.push(b'-');
        push_u32(out, v.wrapping_neg() as u32);
    } else {
        push_u32(out, v as u32);
    }
}

/// Formats a `BamRecordRef` as a single SAM line (including trailing `\n`) into `out`.
pub fn format_sam_record(rec: BamRecordRef<'_>, header: &BamHeader, out: &mut Vec<u8>) {
    out.clear();
    // 1. QNAME
    out.extend_from_slice(rec.qname_bytes());
    out.push(b'\t');

    // 2. FLAG
    push_u32(out, rec.flag() as u32);
    out.push(b'\t');

    // 3. RNAME
    let tid = rec.ref_id();
    if tid >= 0 && (tid as usize) < header.targets.len() {
        out.extend_from_slice(header.targets[tid as usize].0.as_bytes());
    } else {
        out.push(b'*');
    }
    out.push(b'\t');

    // 4. POS (1-based)
    let pos = rec.pos();
    push_i32(out, if pos >= 0 { pos + 1 } else { 0 });
    out.push(b'\t');

    // 5. MAPQ
    push_u32(out, rec.mapq() as u32);
    out.push(b'\t');

    // 6. CIGAR (transparently resolves CG:B:I)
    let long_cg = if rec.n_cigar_op() == 2 {
        rec.find_long_cigar()
    } else {
        None
    };
    let cigar_bytes = match long_cg {
        Some((cg, _)) => cg,
        None => rec.cigar_bytes(),
    };
    if cigar_bytes.is_empty() {
        out.push(b'*');
    } else {
        for chunk in cigar_bytes.chunks_exact(4) {
            let v = u32::from_le_bytes([chunk[0], chunk[1], chunk[2], chunk[3]]);
            let op_len = v >> 4;
            let op = (v & 0xf) as usize;
            push_u32(out, op_len);
            out.push(if op < CIGAR_OPS.len() {
                CIGAR_OPS[op]
            } else {
                b'?'
            });
        }
    }
    out.push(b'\t');

    // 7. RNEXT
    let ntid = rec.next_ref_id();
    if ntid < 0 || (ntid as usize) >= header.targets.len() {
        out.push(b'*');
    } else if ntid == tid {
        out.push(b'=');
    } else {
        out.extend_from_slice(header.targets[ntid as usize].0.as_bytes());
    }
    out.push(b'\t');

    // 8. PNEXT (1-based)
    let npos = rec.next_pos();
    push_i32(out, if npos >= 0 { npos + 1 } else { 0 });
    out.push(b'\t');

    // 9. TLEN
    push_i32(out, rec.tlen());
    out.push(b'\t');

    // 10. SEQ
    let l_seq = rec.l_seq();
    if l_seq == 0 {
        out.push(b'*');
    } else {
        let seq = rec.seq_bytes();
        let full_pairs = l_seq / 2;
        out.reserve(l_seq);
        for &b in &seq[..full_pairs] {
            out.push(SEQ_NT16_STR[(b >> 4) as usize]);
            out.push(SEQ_NT16_STR[(b & 0xf) as usize]);
        }
        if l_seq & 1 == 1 {
            out.push(SEQ_NT16_STR[(seq[full_pairs] >> 4) as usize]);
        }
    }
    out.push(b'\t');

    // 11. QUAL
    let qual = rec.qual_bytes();
    if l_seq == 0 || qual.is_empty() || qual[0] == 0xff {
        out.push(b'*');
    } else {
        out.reserve(l_seq);
        for &q in qual {
            out.push(q.saturating_add(33));
        }
    }

    // 12+. Auxiliary tags
    let aux = rec.aux_bytes();
    let skip_range = long_cg.map(|(_, r)| r);
    let mut i = 0;
    while i + 3 <= aux.len() {
        let tag_start = i;
        let k0 = aux[i];
        let k1 = aux[i + 1];
        let vtype = aux[i + 2];
        i += 3;
        let Some(vlen) = aux_value_len(vtype, &aux[i..]) else {
            break;
        };
        let val = &aux[i..i + vlen];
        i += vlen;

        if let Some((s, e)) = skip_range {
            if tag_start == s && i == e {
                continue;
            }
        }

        out.push(b'\t');
        out.push(k0);
        out.push(k1);
        out.push(b':');
        match vtype {
            b'A' => {
                out.extend_from_slice(b"A:");
                out.push(val[0]);
            }
            b'c' => {
                out.extend_from_slice(b"i:");
                push_i32(out, val[0] as i8 as i32);
            }
            b'C' => {
                out.extend_from_slice(b"i:");
                push_u32(out, val[0] as u32);
            }
            b's' => {
                out.extend_from_slice(b"i:");
                push_i32(out, i16::from_le_bytes([val[0], val[1]]) as i32);
            }
            b'S' => {
                out.extend_from_slice(b"i:");
                push_u32(out, u16::from_le_bytes([val[0], val[1]]) as u32);
            }
            b'i' => {
                out.extend_from_slice(b"i:");
                push_i32(out, i32::from_le_bytes([val[0], val[1], val[2], val[3]]));
            }
            b'I' => {
                out.extend_from_slice(b"i:");
                push_u32(out, u32::from_le_bytes([val[0], val[1], val[2], val[3]]));
            }
            b'f' => {
                let v = f32::from_le_bytes([val[0], val[1], val[2], val[3]]);
                out.extend_from_slice(b"f:");
                push_f32_g(out, v);
            }
            b'Z' => {
                out.extend_from_slice(b"Z:");
                let end = if val.last() == Some(&0) {
                    val.len() - 1
                } else {
                    val.len()
                };
                out.extend_from_slice(&val[..end]);
            }
            b'H' => {
                out.extend_from_slice(b"H:");
                let end = if val.last() == Some(&0) {
                    val.len() - 1
                } else {
                    val.len()
                };
                out.extend_from_slice(&val[..end]);
            }
            b'B' => {
                let sub = val[0];
                let count = u32::from_le_bytes([val[1], val[2], val[3], val[4]]) as usize;
                out.extend_from_slice(b"B:");
                out.push(sub);
                let data = &val[5..];
                match sub {
                    b'c' => {
                        for &b in &data[..count] {
                            out.push(b',');
                            push_i32(out, b as i8 as i32);
                        }
                    }
                    b'C' => {
                        for &b in &data[..count] {
                            out.push(b',');
                            push_u32(out, b as u32);
                        }
                    }
                    b's' => {
                        for ch in data[..count * 2].chunks_exact(2) {
                            out.push(b',');
                            push_i32(out, i16::from_le_bytes([ch[0], ch[1]]) as i32);
                        }
                    }
                    b'S' => {
                        for ch in data[..count * 2].chunks_exact(2) {
                            out.push(b',');
                            push_u32(out, u16::from_le_bytes([ch[0], ch[1]]) as u32);
                        }
                    }
                    b'i' => {
                        for ch in data[..count * 4].chunks_exact(4) {
                            out.push(b',');
                            push_i32(out, i32::from_le_bytes([ch[0], ch[1], ch[2], ch[3]]));
                        }
                    }
                    b'I' => {
                        for ch in data[..count * 4].chunks_exact(4) {
                            out.push(b',');
                            push_u32(out, u32::from_le_bytes([ch[0], ch[1], ch[2], ch[3]]));
                        }
                    }
                    b'f' => {
                        for ch in data[..count * 4].chunks_exact(4) {
                            out.push(b',');
                            let v = f32::from_le_bytes([ch[0], ch[1], ch[2], ch[3]]);
                            push_f32_g(out, v);
                        }
                    }
                    _ => {}
                }
            }
            _ => {}
        }
    }

    out.push(b'\n');
}

fn push_f32_g(out: &mut Vec<u8>, v: f32) {
    if v == 0.0 {
        out.push(b'0');
    } else if v.is_nan() {
        out.extend_from_slice(b"nan");
    } else if v.is_infinite() {
        if v.is_sign_negative() {
            out.extend_from_slice(b"-inf");
        } else {
            out.extend_from_slice(b"inf");
        }
    } else {
        let abs = v.abs();
        if abs >= 1e-4 && abs < 1e6 {
            let _ = write!(out, "{}", v);
        } else {
            let _ = write!(out, "{:e}", v);
        }
    }
}

/// Parses a single SAM alignment line (without trailing newline) into raw BAM record bytes in `out`.
pub fn parse_sam_line_to_bam(
    line: &[u8],
    target_map: &HashMap<String, i32>,
    out: &mut Vec<u8>,
) -> io::Result<()> {
    out.clear();
    let line = if line.ends_with(b"\r") {
        &line[..line.len() - 1]
    } else {
        line
    };

    let mut fields = line.split(|&b| b == b'\t');
    let qname = fields
        .next()
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "SAM line missing QNAME"))?;
    let flag_b = fields
        .next()
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "SAM line missing FLAG"))?;
    let rname_b = fields
        .next()
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "SAM line missing RNAME"))?;
    let pos_b = fields
        .next()
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "SAM line missing POS"))?;
    let mapq_b = fields
        .next()
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "SAM line missing MAPQ"))?;
    let cigar_b = fields
        .next()
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "SAM line missing CIGAR"))?;
    let rnext_b = fields
        .next()
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "SAM line missing RNEXT"))?;
    let pnext_b = fields
        .next()
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "SAM line missing PNEXT"))?;
    let tlen_b = fields
        .next()
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "SAM line missing TLEN"))?;
    let seq_b = fields
        .next()
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "SAM line missing SEQ"))?;
    let qual_b = fields
        .next()
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "SAM line missing QUAL"))?;

    let flag = parse_u16_ascii(flag_b)?;
    let ref_id = if rname_b == b"*" {
        -1
    } else {
        let name = std::str::from_utf8(rname_b)
            .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "non-UTF8 RNAME"))?;
        *target_map.get(name).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("SAM RNAME '{}' not found in header @SQ", name),
            )
        })?
    };

    let pos_1based = parse_i32_ascii(pos_b)?;
    let pos = pos_1based - 1;
    let mapq = parse_u8_ascii(mapq_b)?;

    // Parse CIGAR ops.
    let mut cigar_ops: Vec<u32> = Vec::new();
    let mut rlen = 0i32;
    if cigar_b != b"*" {
        let mut num = 0u32;
        for &c in cigar_b {
            if c.is_ascii_digit() {
                num = num
                    .checked_mul(10)
                    .and_then(|v| v.checked_add((c - b'0') as u32))
                    .ok_or_else(|| {
                        io::Error::new(io::ErrorKind::InvalidData, "CIGAR op length overflow")
                    })?;
            } else {
                let op = match c {
                    b'M' => 0u32,
                    b'I' => 1,
                    b'D' => 2,
                    b'N' => 3,
                    b'S' => 4,
                    b'H' => 5,
                    b'P' => 6,
                    b'=' => 7,
                    b'X' => 8,
                    _ => {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            format!("invalid CIGAR op '{}'", c as char),
                        ))
                    }
                };
                if op == 0 || op == 2 || op == 3 || op == 7 || op == 8 {
                    rlen += num as i32;
                }
                cigar_ops.push((num << 4) | op);
                num = 0;
            }
        }
    }

    let next_ref_id = if rnext_b == b"*" {
        -1
    } else if rnext_b == b"=" {
        ref_id
    } else {
        let name = std::str::from_utf8(rnext_b)
            .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "non-UTF8 RNEXT"))?;
        *target_map.get(name).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("SAM RNEXT '{}' not found in header @SQ", name),
            )
        })?
    };

    let pnext_1based = parse_i32_ascii(pnext_b)?;
    let next_pos = pnext_1based - 1;
    let tlen = parse_i32_ascii(tlen_b)?;

    let l_seq = if seq_b == b"*" { 0 } else { seq_b.len() };
    if qual_b != b"*" && qual_b.len() != l_seq {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "SAM SEQ and QUAL length mismatch",
        ));
    }

    // Compute BAI bin.
    let bin = if (flag & BAM_FUNMAP) != 0 || ref_id < 0 || pos < 0 {
        reg2bin(pos, pos + 1)
    } else if rlen > 0 {
        reg2bin(pos, pos + rlen)
    } else {
        reg2bin(pos, pos + 1)
    };

    let l_read_name = qname.len() + 1;
    if l_read_name > 255 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "QNAME exceeds 254 bytes",
        ));
    }

    // Handle SAMv1 long CIGAR (> 65535 ops) via CG:B:I tag.
    let use_long_cigar = cigar_ops.len() > 65535;
    let n_cigar_op: u16 = if use_long_cigar {
        2
    } else {
        cigar_ops.len() as u16
    };

    // 32-byte fixed core header.
    out.extend_from_slice(&ref_id.to_le_bytes());
    out.extend_from_slice(&pos.to_le_bytes());
    out.push(l_read_name as u8);
    out.push(mapq);
    out.extend_from_slice(&bin.to_le_bytes());
    out.extend_from_slice(&n_cigar_op.to_le_bytes());
    out.extend_from_slice(&flag.to_le_bytes());
    out.extend_from_slice(&(l_seq as u32).to_le_bytes());
    out.extend_from_slice(&next_ref_id.to_le_bytes());
    out.extend_from_slice(&next_pos.to_le_bytes());
    out.extend_from_slice(&tlen.to_le_bytes());

    // QNAME + NUL.
    out.extend_from_slice(qname);
    out.push(0);

    // CIGAR.
    if use_long_cigar {
        let dummy0 = ((l_seq as u32) << 4) | 4; // kS
        let dummy1 = ((rlen.max(0) as u32) << 4) | 3; // mN
        out.extend_from_slice(&dummy0.to_le_bytes());
        out.extend_from_slice(&dummy1.to_le_bytes());
    } else {
        for &op in &cigar_ops {
            out.extend_from_slice(&op.to_le_bytes());
        }
    }

    // 4-bit packed SEQ.
    if l_seq > 0 {
        let mut idx = 0;
        while idx + 1 < l_seq {
            let hi = NT16_TABLE[seq_b[idx] as usize];
            let lo = NT16_TABLE[seq_b[idx + 1] as usize];
            out.push((hi << 4) | lo);
            idx += 2;
        }
        if idx < l_seq {
            let hi = NT16_TABLE[seq_b[idx] as usize];
            out.push(hi << 4);
        }
    }

    // QUAL.
    if l_seq > 0 {
        if qual_b == b"*" {
            out.resize(out.len() + l_seq, 0xff);
        } else {
            out.reserve(l_seq);
            for &q in qual_b {
                out.push(q.saturating_sub(33));
            }
        }
    }

    // Emit CG:B:I first if long CIGAR.
    if use_long_cigar {
        out.extend_from_slice(b"CGBI");
        out.extend_from_slice(&(cigar_ops.len() as u32).to_le_bytes());
        for &op in &cigar_ops {
            out.extend_from_slice(&op.to_le_bytes());
        }
    }

    // Auxiliary tags.
    for field in fields {
        if field.is_empty() {
            continue;
        }
        if field.len() < 5 || field[2] != b':' || field[4] != b':' {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("malformed SAM aux tag '{}'", String::from_utf8_lossy(field)),
            ));
        }
        let k0 = field[0];
        let k1 = field[1];
        let ty = field[3];
        let val = &field[5..];
        out.push(k0);
        out.push(k1);
        match ty {
            b'A' => {
                if val.len() != 1 {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "SAM A tag must be 1 byte",
                    ));
                }
                out.push(b'A');
                out.push(val[0]);
            }
            b'i' => {
                let s = std::str::from_utf8(val)
                    .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "invalid i tag"))?;
                let v: i64 = s.parse().map_err(|_| {
                    io::Error::new(io::ErrorKind::InvalidData, format!("invalid int '{}'", s))
                })?;
                if v < 0 {
                    if v >= i8::MIN as i64 {
                        out.push(b'c');
                        out.push(v as i8 as u8);
                    } else if v >= i16::MIN as i64 {
                        out.push(b's');
                        out.extend_from_slice(&(v as i16).to_le_bytes());
                    } else if v >= i32::MIN as i64 {
                        out.push(b'i');
                        out.extend_from_slice(&(v as i32).to_le_bytes());
                    } else {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            "SAM integer tag below i32::MIN",
                        ));
                    }
                } else if v <= u8::MAX as i64 {
                    out.push(b'C');
                    out.push(v as u8);
                } else if v <= u16::MAX as i64 {
                    out.push(b'S');
                    out.extend_from_slice(&(v as u16).to_le_bytes());
                } else if v <= i32::MAX as i64 {
                    out.push(b'i');
                    out.extend_from_slice(&(v as i32).to_le_bytes());
                } else if v <= u32::MAX as i64 {
                    out.push(b'I');
                    out.extend_from_slice(&(v as u32).to_le_bytes());
                } else {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "SAM integer tag exceeds u32::MAX",
                    ));
                }
            }
            b'f' => {
                let s = std::str::from_utf8(val)
                    .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "invalid f tag"))?;
                let v: f32 = s.parse().map_err(|_| {
                    io::Error::new(io::ErrorKind::InvalidData, format!("invalid float '{}'", s))
                })?;
                out.push(b'f');
                out.extend_from_slice(&v.to_le_bytes());
            }
            b'Z' => {
                out.push(b'Z');
                out.extend_from_slice(val);
                out.push(0);
            }
            b'H' => {
                out.push(b'H');
                out.extend_from_slice(val);
                out.push(0);
            }
            b'B' => {
                if val.is_empty() {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "empty SAM B array tag",
                    ));
                }
                let sub = val[0];
                let items_str = if val.len() > 1 && val[1] == b',' {
                    std::str::from_utf8(&val[2..]).map_err(|_| {
                        io::Error::new(io::ErrorKind::InvalidData, "non-UTF8 B tag")
                    })?
                } else {
                    ""
                };
                let elems: Vec<&str> = if items_str.is_empty() {
                    Vec::new()
                } else {
                    items_str.split(',').collect()
                };
                out.push(b'B');
                out.push(sub);
                out.extend_from_slice(&(elems.len() as u32).to_le_bytes());
                match sub {
                    b'c' => {
                        for e in elems {
                            let v: i8 = e.parse().map_err(|_| {
                                io::Error::new(io::ErrorKind::InvalidData, "invalid B:c elem")
                            })?;
                            out.push(v as u8);
                        }
                    }
                    b'C' => {
                        for e in elems {
                            let v: u8 = e.parse().map_err(|_| {
                                io::Error::new(io::ErrorKind::InvalidData, "invalid B:C elem")
                            })?;
                            out.push(v);
                        }
                    }
                    b's' => {
                        for e in elems {
                            let v: i16 = e.parse().map_err(|_| {
                                io::Error::new(io::ErrorKind::InvalidData, "invalid B:s elem")
                            })?;
                            out.extend_from_slice(&v.to_le_bytes());
                        }
                    }
                    b'S' => {
                        for e in elems {
                            let v: u16 = e.parse().map_err(|_| {
                                io::Error::new(io::ErrorKind::InvalidData, "invalid B:S elem")
                            })?;
                            out.extend_from_slice(&v.to_le_bytes());
                        }
                    }
                    b'i' => {
                        for e in elems {
                            let v: i32 = e.parse().map_err(|_| {
                                io::Error::new(io::ErrorKind::InvalidData, "invalid B:i elem")
                            })?;
                            out.extend_from_slice(&v.to_le_bytes());
                        }
                    }
                    b'I' => {
                        for e in elems {
                            let v: u32 = e.parse().map_err(|_| {
                                io::Error::new(io::ErrorKind::InvalidData, "invalid B:I elem")
                            })?;
                            out.extend_from_slice(&v.to_le_bytes());
                        }
                    }
                    b'f' => {
                        for e in elems {
                            let v: f32 = e.parse().map_err(|_| {
                                io::Error::new(io::ErrorKind::InvalidData, "invalid B:f elem")
                            })?;
                            out.extend_from_slice(&v.to_le_bytes());
                        }
                    }
                    _ => {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            format!("unsupported SAM B subtype '{}'", sub as char),
                        ))
                    }
                }
            }
            _ => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("unsupported SAM aux tag type '{}'", ty as char),
                ))
            }
        }
    }

    Ok(())
}

#[inline]
fn parse_u16_ascii(b: &[u8]) -> io::Result<u16> {
    std::str::from_utf8(b)
        .ok()
        .and_then(|s| s.parse().ok())
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "invalid u16 in SAM"))
}

#[inline]
fn parse_u8_ascii(b: &[u8]) -> io::Result<u8> {
    std::str::from_utf8(b)
        .ok()
        .and_then(|s| s.parse().ok())
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "invalid u8 in SAM"))
}

#[inline]
fn parse_i32_ascii(b: &[u8]) -> io::Result<i32> {
    std::str::from_utf8(b)
        .ok()
        .and_then(|s| s.parse().ok())
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "invalid i32 in SAM"))
}

/// Parses `@SQ` entries from a FASTA `.fai` index file.
pub fn load_fai_targets(path: &Path) -> io::Result<Vec<(String, u32)>> {
    let f = File::open(path)?;
    let br = BufReader::new(f);
    let mut targets = Vec::new();
    for line in br.lines() {
        let l = line?;
        if l.trim().is_empty() {
            continue;
        }
        let mut parts = l.split('\t');
        let name = parts
            .next()
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "malformed .fai"))?;
        let len_s = parts
            .next()
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "malformed .fai"))?;
        let len: u32 = len_s
            .parse()
            .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "invalid length in .fai"))?;
        targets.push((name.to_string(), len));
    }
    Ok(targets)
}

/// A `Read` wrapper that replays a peeked prefix before delegating to the inner reader.
struct ChainedReader {
    prefix: Cursor<Vec<u8>>,
    inner: Box<dyn Read + Send>,
}

impl Read for ChainedReader {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let n = self.prefix.read(buf)?;
        if n > 0 {
            return Ok(n);
        }
        self.inner.read(buf)
    }
}

enum AlignmentSource {
    BgzfBam(BgzfReader),
    PlainBam(BufReader<Box<dyn Read + Send>>),
    Sam {
        reader: BufReader<Box<dyn Read + Send>>,
        target_map: HashMap<String, i32>,
        first_line: Option<Vec<u8>>,
        line_buf: Vec<u8>,
    },
}

/// Unified streaming reader for BGZF BAM, uncompressed BAM, and SAM inputs.
pub struct AlignmentReader {
    pub header: BamHeader,
    source: AlignmentSource,
    scratch: Vec<u8>,
}

impl AlignmentReader {
    /// Opens a BAM or SAM input from a path (or `"-"` for stdin).
    pub fn open(
        path: Option<&str>,
        threads: usize,
        fai_path: Option<&str>,
    ) -> io::Result<Self> {
        let mut raw_reader: Box<dyn Read + Send> = match path {
            None | Some("-") => Box::new(io::stdin()),
            Some(p) => Box::new(File::open(p)?),
        };

        let mut magic = [0u8; 4];
        let mut n_magic = 0;
        while n_magic < 4 {
            let k = raw_reader.read(&mut magic[n_magic..])?;
            if k == 0 {
                break;
            }
            n_magic += k;
        }
        let chained: Box<dyn Read + Send> = Box::new(ChainedReader {
            prefix: Cursor::new(magic[..n_magic].to_vec()),
            inner: raw_reader,
        });

        if n_magic >= 2 && magic[0] == 0x1f && magic[1] == 0x8b {
            let mut bgzf = BgzfReader::new(chained, threads)?;
            let header = BamHeader::read_from(&mut bgzf)?;
            Ok(Self {
                header,
                source: AlignmentSource::BgzfBam(bgzf),
                scratch: Vec::with_capacity(4096),
            })
        } else if n_magic == 4 && &magic == BAM_MAGIC {
            let mut br = BufReader::with_capacity(256 * 1024, chained);
            let header = BamHeader::read_from(&mut br)?;
            Ok(Self {
                header,
                source: AlignmentSource::PlainBam(br),
                scratch: Vec::with_capacity(4096),
            })
        } else {
            // SAM text input.
            let mut br = BufReader::with_capacity(256 * 1024, chained);
            let mut text = Vec::new();
            let mut targets: Vec<(String, u32)> = Vec::new();
            let mut first_line: Option<Vec<u8>> = None;
            let mut line = Vec::new();

            loop {
                line.clear();
                let n = br.read_until(b'\n', &mut line)?;
                if n == 0 {
                    break;
                }
                if line.starts_with(b"@") {
                    text.extend_from_slice(&line);
                    if line.starts_with(b"@SQ\t") {
                        let s = String::from_utf8_lossy(&line);
                        let mut sn = None;
                        let mut ln = None;
                        for tok in s.trim_end_matches(&['\r', '\n'][..]).split('\t').skip(1) {
                            if let Some(v) = tok.strip_prefix("SN:") {
                                sn = Some(v.to_string());
                            } else if let Some(v) = tok.strip_prefix("LN:") {
                                ln = v.parse::<u32>().ok();
                            }
                        }
                        if let (Some(name), Some(len)) = (sn, ln) {
                            targets.push((name, len));
                        }
                    }
                } else {
                    while line.ends_with(b"\n") || line.ends_with(b"\r") {
                        line.pop();
                    }
                    if !line.is_empty() {
                        first_line = Some(line.clone());
                        break;
                    }
                }
            }

            if targets.is_empty() {
                if let Some(fp) = fai_path {
                    targets = load_fai_targets(Path::new(fp))?;
                    for (name, len) in &targets {
                        let _ = writeln!(text, "@SQ\tSN:{}\tLN:{}", name, len);
                    }
                }
            }

            let header = BamHeader::new(text, targets);
            let target_map = header.target_map();
            Ok(Self {
                header,
                source: AlignmentSource::Sam {
                    reader: br,
                    target_map,
                    first_line,
                    line_buf: Vec::with_capacity(4096),
                },
                scratch: Vec::with_capacity(4096),
            })
        }
    }

    /// Opens a BAM or SAM input without allocating target strings when reading BGZF/plain BAM.
    /// Useful for commands (`flagstat`, `fastq`) that do not inspect reference names.
    pub fn open_skip_bam_header(
        path: Option<&str>,
        threads: usize,
        fai_path: Option<&str>,
    ) -> io::Result<Self> {
        let mut raw_reader: Box<dyn Read + Send> = match path {
            None | Some("-") => Box::new(io::stdin()),
            Some(p) => Box::new(File::open(p)?),
        };

        let mut magic = [0u8; 4];
        let mut n_magic = 0;
        while n_magic < 4 {
            let k = raw_reader.read(&mut magic[n_magic..])?;
            if k == 0 {
                break;
            }
            n_magic += k;
        }
        let chained: Box<dyn Read + Send> = Box::new(ChainedReader {
            prefix: Cursor::new(magic[..n_magic].to_vec()),
            inner: raw_reader,
        });

        if n_magic >= 2 && magic[0] == 0x1f && magic[1] == 0x8b {
            let mut bgzf = BgzfReader::new(chained, threads)?;
            let _ = BamHeader::skip_bgzf_header_and_count_targets(&mut bgzf)?;
            Ok(Self {
                header: BamHeader::new(Vec::new(), Vec::new()),
                source: AlignmentSource::BgzfBam(bgzf),
                scratch: Vec::with_capacity(4096),
            })
        } else if n_magic == 4 && &magic == BAM_MAGIC {
            let mut br = BufReader::with_capacity(256 * 1024, chained);
            let _ = BamHeader::skip_header_and_count_targets(&mut br)?;
            Ok(Self {
                header: BamHeader::new(Vec::new(), Vec::new()),
                source: AlignmentSource::PlainBam(br),
                scratch: Vec::with_capacity(4096),
            })
        } else {
            Self::open_sam_stream(chained, fai_path)
        }
    }

    fn open_sam_stream(
        chained: Box<dyn Read + Send>,
        fai_path: Option<&str>,
    ) -> io::Result<Self> {
        let mut br = BufReader::with_capacity(256 * 1024, chained);
        let mut text = Vec::new();
        let mut targets: Vec<(String, u32)> = Vec::new();
        let mut first_line: Option<Vec<u8>> = None;
        let mut line = Vec::new();

        loop {
            line.clear();
            let n = br.read_until(b'\n', &mut line)?;
            if n == 0 {
                break;
            }
            if line.starts_with(b"@") {
                text.extend_from_slice(&line);
                if line.starts_with(b"@SQ\t") {
                    let s = String::from_utf8_lossy(&line);
                    let mut sn = None;
                    let mut ln = None;
                    for tok in s.trim_end_matches(&['\r', '\n'][..]).split('\t').skip(1) {
                        if let Some(v) = tok.strip_prefix("SN:") {
                            sn = Some(v.to_string());
                        } else if let Some(v) = tok.strip_prefix("LN:") {
                            ln = v.parse::<u32>().ok();
                        }
                    }
                    if let (Some(name), Some(len)) = (sn, ln) {
                        targets.push((name, len));
                    }
                }
            } else {
                while line.ends_with(b"\n") || line.ends_with(b"\r") {
                    line.pop();
                }
                if !line.is_empty() {
                    first_line = Some(line.clone());
                    break;
                }
            }
        }

        if targets.is_empty() {
            if let Some(fp) = fai_path {
                targets = load_fai_targets(Path::new(fp))?;
                for (name, len) in &targets {
                    let _ = writeln!(text, "@SQ\tSN:{}\tLN:{}", name, len);
                }
            }
        }

        let header = BamHeader::new(text, targets);
        let target_map = header.target_map();
        Ok(Self {
            header,
            source: AlignmentSource::Sam {
                reader: br,
                target_map,
                first_line,
                line_buf: Vec::with_capacity(4096),
            },
            scratch: Vec::with_capacity(4096),
        })
    }

    /// Reads the next alignment record as a zero-copy `BamRecordRef`.
    #[inline]
    pub fn next_record<'a>(&'a mut self) -> io::Result<Option<BamRecordRef<'a>>> {
        match &mut self.source {
            AlignmentSource::BgzfBam(bgzf) => {
                match bgzf.next_bam_record_raw(&mut self.scratch)? {
                    Some(raw) => Ok(Some(BamRecordRef::new(raw)?)),
                    None => Ok(None),
                }
            }
            AlignmentSource::PlainBam(br) => {
                let mut sz = [0u8; 4];
                let mut n = 0;
                while n < 4 {
                    let k = br.read(&mut sz[n..])?;
                    if k == 0 {
                        if n == 0 {
                            return Ok(None);
                        }
                        return Err(io::Error::new(
                            io::ErrorKind::UnexpectedEof,
                            "truncated uncompressed BAM record size",
                        ));
                    }
                    n += k;
                }
                let bsize = u32::from_le_bytes(sz) as usize;
                self.scratch.resize(bsize, 0);
                br.read_exact(&mut self.scratch)?;
                Ok(Some(BamRecordRef::new(&self.scratch)?))
            }
            AlignmentSource::Sam {
                reader,
                target_map,
                first_line,
                line_buf,
            } => {
                if let Some(fl) = first_line.take() {
                    parse_sam_line_to_bam(&fl, target_map, &mut self.scratch)?;
                    return Ok(Some(BamRecordRef::new(&self.scratch)?));
                }
                loop {
                    line_buf.clear();
                    let n = reader.read_until(b'\n', line_buf)?;
                    if n == 0 {
                        return Ok(None);
                    }
                    while line_buf.ends_with(b"\n") || line_buf.ends_with(b"\r") {
                        line_buf.pop();
                    }
                    if line_buf.is_empty() {
                        continue;
                    }
                    parse_sam_line_to_bam(line_buf, target_map, &mut self.scratch)?;
                    return Ok(Some(BamRecordRef::new(&self.scratch)?));
                }
            }
        }
    }
}
