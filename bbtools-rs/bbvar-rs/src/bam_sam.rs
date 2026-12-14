//! Pure-Rust BAM, SAM, SAM.GZ, and FASTA reference readers without external subprocesses.

use std::collections::HashMap;
use std::io::{self, BufRead, BufReader, Read};
use std::path::Path;

use crate::zlib::{open_bam_stream, open_maybe_gz};

/// Standard SAM/BAM flag bits.
pub const FLAG_PAIRED: u16 = 0x1;
pub const FLAG_PROPER_PAIR: u16 = 0x2;
pub const FLAG_UNMAP: u16 = 0x4;
pub const FLAG_REVERSE: u16 = 0x10;
pub const FLAG_READ1: u16 = 0x40;
pub const FLAG_READ2: u16 = 0x80;
pub const FLAG_SECONDARY: u16 = 0x100;
pub const FLAG_QCFAIL: u16 = 0x200;
pub const FLAG_DUP: u16 = 0x400;
pub const FLAG_SUPPLEMENTARY: u16 = 0x800;

/// BAM 4-bit nucleotide code lookup (`=ACMGRSVTWYHKDBN`).
pub const NT16_TO_ASCII: [u8; 16] = *b"=ACMGRSVTWYHKDBN";

/// CIGAR operation codes matching BAM spec indices 0..=8.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(u8)]
pub enum CigarOp {
    Match = 0,     // M
    Ins = 1,       // I
    Del = 2,       // D
    RefSkip = 3,   // N
    SoftClip = 4,  // S
    HardClip = 5,  // H
    Pad = 6,       // P
    Equal = 7,     // =
    Diff = 8,      // X
}

impl CigarOp {
    #[inline]
    pub fn from_bam(code: u32) -> Option<Self> {
        match code {
            0 => Some(Self::Match),
            1 => Some(Self::Ins),
            2 => Some(Self::Del),
            3 => Some(Self::RefSkip),
            4 => Some(Self::SoftClip),
            5 => Some(Self::HardClip),
            6 => Some(Self::Pad),
            7 => Some(Self::Equal),
            8 => Some(Self::Diff),
            _ => None,
        }
    }

    #[inline]
    pub fn from_char(ch: u8) -> Option<Self> {
        match ch {
            b'M' => Some(Self::Match),
            b'I' => Some(Self::Ins),
            b'D' => Some(Self::Del),
            b'N' => Some(Self::RefSkip),
            b'S' => Some(Self::SoftClip),
            b'H' => Some(Self::HardClip),
            b'P' => Some(Self::Pad),
            b'=' => Some(Self::Equal),
            b'X' => Some(Self::Diff),
            _ => None,
        }
    }
}

/// Reference contig header metadata.
#[derive(Debug, Clone)]
pub struct ContigInfo {
    pub name: String,
    pub len: usize,
}

/// Parsed BAM or SAM header.
#[derive(Debug, Clone)]
pub struct AlignmentHeader {
    pub contigs: Vec<ContigInfo>,
    pub name_to_tid: HashMap<String, usize>,
    pub coordinate_sorted: bool,
}

impl AlignmentHeader {
    pub fn from_contigs(contigs: Vec<ContigInfo>, coordinate_sorted: bool) -> Self {
        let mut name_to_tid = HashMap::with_capacity(contigs.len());
        for (i, c) in contigs.iter().enumerate() {
            name_to_tid.insert(c.name.clone(), i);
        }
        Self {
            contigs,
            name_to_tid,
            coordinate_sorted,
        }
    }
}

/// Reusable decoded alignment record for pileup and variant calling.
#[derive(Debug, Default, Clone)]
pub struct AlignmentRecord {
    pub tid: i32,
    pub pos: i32,
    pub mapq: u8,
    pub flag: u16,
    pub cigar: Vec<(CigarOp, u32)>,
    pub seq: Vec<u8>,
    pub qual: Vec<u8>,
    pub gc_bases: u32,
    pub acgt_bases: u32,
    pub seq_len: u32,
    pub nm: Option<u32>,
}

impl AlignmentRecord {
    pub fn clear(&mut self) {
        self.tid = -1;
        self.pos = -1;
        self.mapq = 0;
        self.flag = 0;
        self.cigar.clear();
        self.seq.clear();
        self.qual.clear();
        self.gc_bases = 0;
        self.acgt_bases = 0;
        self.seq_len = 0;
        self.nm = None;
    }
}

/// Unified streaming reader for `.bam`, `.sam`, and `.sam.gz` inputs.
pub enum AlignmentReader {
    Bam {
        stream: Box<dyn Read>,
        header: AlignmentHeader,
        raw_buf: Vec<u8>,
    },
    Sam {
        reader: BufReader<Box<dyn Read>>,
        header: AlignmentHeader,
        first_line: Option<String>,
        line_buf: String,
    },
}

struct PrefixedRead {
    prefix: [u8; 4],
    pos: usize,
    len: usize,
    inner: Box<dyn Read>,
}

impl Read for PrefixedRead {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if self.pos < self.len {
            let take = (self.len - self.pos).min(buf.len());
            buf[..take].copy_from_slice(&self.prefix[self.pos..self.pos + take]);
            self.pos += take;
            return Ok(take);
        }
        self.inner.read(buf)
    }
}

fn read_u32_le<R: Read>(r: &mut R) -> io::Result<u32> {
    let mut b = [0u8; 4];
    r.read_exact(&mut b)?;
    Ok(u32::from_le_bytes(b))
}

fn read_u32_le_or_eof<R: Read>(r: &mut R) -> io::Result<Option<u32>> {
    let mut b = [0u8; 4];
    let mut filled = 0usize;
    while filled < 4 {
        let n = r.read(&mut b[filled..])?;
        if n == 0 {
            if filled == 0 {
                return Ok(None);
            }
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "truncated BAM record size",
            ));
        }
        filled += n;
    }
    Ok(Some(u32::from_le_bytes(b)))
}

fn parse_bam_header<R: Read>(r: &mut R) -> io::Result<AlignmentHeader> {
    let l_text = read_u32_le(r)? as usize;
    let mut text = vec![0u8; l_text];
    if l_text > 0 {
        r.read_exact(&mut text)?;
    }

    let header_str = String::from_utf8_lossy(&text);
    let mut coordinate_sorted = false;
    for line in header_str.lines() {
        if line.starts_with("@HD\t") {
            if line.split('\t').any(|tok| tok == "SO:coordinate") {
                coordinate_sorted = true;
            }
            break;
        }
    }

    let n_ref = read_u32_le(r)? as usize;
    let mut contigs = Vec::with_capacity(n_ref);
    let mut name_buf = Vec::with_capacity(128);

    for _ in 0..n_ref {
        let l_name = read_u32_le(r)? as usize;
        name_buf.resize(l_name, 0);
        r.read_exact(&mut name_buf)?;
        let clean_len = name_buf
            .iter()
            .position(|&b| b == 0)
            .unwrap_or(name_buf.len());
        let name = String::from_utf8_lossy(&name_buf[..clean_len]).into_owned();
        let l_ref = read_u32_le(r)? as usize;
        contigs.push(ContigInfo { name, len: l_ref });
    }

    Ok(AlignmentHeader::from_contigs(contigs, coordinate_sorted))
}

impl AlignmentReader {
    /// Opens a BAM, SAM, or SAM.GZ file automatically by inspecting decompressed magic bytes.
    pub fn open(path: &Path, threads: usize) -> io::Result<Self> {
        let mut stream = open_bam_stream(path, threads)?;
        let mut magic = [0u8; 4];
        let mut filled = 0usize;
        while filled < 4 {
            let n = stream.read(&mut magic[filled..])?;
            if n == 0 {
                break;
            }
            filled += n;
        }

        if filled == 4 && &magic == b"BAM\x01" {
            let header = parse_bam_header(&mut stream)?;
            return Ok(Self::Bam {
                stream,
                header,
                raw_buf: Vec::with_capacity(4096),
            });
        }

        let prefixed: Box<dyn Read> = Box::new(PrefixedRead {
            prefix: magic,
            pos: 0,
            len: filled,
            inner: stream,
        });
        let mut reader = BufReader::with_capacity(256 * 1024, prefixed);
        let mut contigs = Vec::new();
        let mut coordinate_sorted = false;
        let mut line = String::new();
        let mut first_line = None;

        loop {
            line.clear();
            let n = reader.read_line(&mut line)?;
            if n == 0 {
                break;
            }
            if !line.starts_with('@') {
                first_line = Some(line.clone());
                break;
            }
            let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
            if trimmed.starts_with("@HD\t") {
                if trimmed.split('\t').any(|tok| tok == "SO:coordinate") {
                    coordinate_sorted = true;
                }
            } else if trimmed.starts_with("@SQ\t") {
                let mut sn: Option<String> = None;
                let mut ln: Option<usize> = None;
                for tok in trimmed.split('\t').skip(1) {
                    if let Some(v) = tok.strip_prefix("SN:") {
                        sn = Some(v.to_string());
                    } else if let Some(v) = tok.strip_prefix("LN:") {
                        ln = v.parse::<usize>().ok();
                    }
                }
                if let (Some(name), Some(len)) = (sn, ln) {
                    contigs.push(ContigInfo { name, len });
                }
            }
        }

        let header = AlignmentHeader::from_contigs(contigs, coordinate_sorted);
        Ok(Self::Sam {
            reader,
            header,
            first_line,
            line_buf: String::with_capacity(1024),
        })
    }

    pub fn header(&self) -> &AlignmentHeader {
        match self {
            Self::Bam { header, .. } | Self::Sam { header, .. } => header,
        }
    }

    /// Reads the next alignment record into `out`.
    /// When `decode_seq_qual` is false, populates `gc_bases`/`acgt_bases`/`seq_len`
    /// directly without expanding `seq`/`qual` vectors.
    pub fn next_record(
        &mut self,
        out: &mut AlignmentRecord,
        decode_seq_qual: bool,
    ) -> io::Result<bool> {
        match self {
            Self::Bam {
                stream, raw_buf, ..
            } => {
                let Some(block_size) = read_u32_le_or_eof(stream)? else {
                    return Ok(false);
                };
                let bsize = block_size as usize;
                if bsize < 32 {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "BAM record shorter than 32-byte fixed header",
                    ));
                }
                raw_buf.resize(bsize, 0);
                stream.read_exact(raw_buf)?;
                decode_bam_record(raw_buf, out, decode_seq_qual)?;
                Ok(true)
            }
            Self::Sam {
                reader,
                header,
                first_line,
                line_buf,
            } => loop {
                if let Some(fl) = first_line.take() {
                    *line_buf = fl;
                } else {
                    line_buf.clear();
                    let n = reader.read_line(line_buf)?;
                    if n == 0 {
                        return Ok(false);
                    }
                }
                let trimmed = line_buf.trim_end_matches(&['\r', '\n'][..]);
                if trimmed.is_empty() || trimmed.starts_with('@') {
                    continue;
                }
                decode_sam_record(trimmed, header, out, decode_seq_qual)?;
                return Ok(true);
            },
        }
    }
}

/// Decodes a raw BAM record payload (excluding the 4-byte `block_size` prefix) into `out`.
pub fn decode_bam_record(
    raw: &[u8],
    out: &mut AlignmentRecord,
    decode_seq_qual: bool,
) -> io::Result<()> {
    out.clear();
    if raw.len() < 32 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "BAM record shorter than 32 bytes",
        ));
    }

    let tid = i32::from_le_bytes([raw[0], raw[1], raw[2], raw[3]]);
    let pos = i32::from_le_bytes([raw[4], raw[5], raw[6], raw[7]]);
    let l_read_name = raw[8] as usize;
    let mapq = raw[9];
    let n_cigar_op = u16::from_le_bytes([raw[12], raw[13]]) as usize;
    let flag = u16::from_le_bytes([raw[14], raw[15]]);
    let l_seq = u32::from_le_bytes([raw[16], raw[17], raw[18], raw[19]]) as usize;

    out.tid = tid;
    out.pos = pos;
    out.mapq = mapq;
    out.flag = flag;
    out.seq_len = l_seq as u32;

    let cigar_off = 32 + l_read_name;
    let cigar_bytes_len = n_cigar_op * 4;
    let seq_off = cigar_off + cigar_bytes_len;
    let seq_bytes_len = (l_seq + 1) / 2;
    let qual_off = seq_off + seq_bytes_len;
    let aux_off = qual_off + l_seq;

    if aux_off > raw.len() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "truncated BAM record body",
        ));
    }

    let mut cigar_slice = &raw[cigar_off..seq_off];
    let need_cg = n_cigar_op == 2 && l_seq > 0 && {
        let op0 = u32::from_le_bytes([cigar_slice[0], cigar_slice[1], cigar_slice[2], cigar_slice[3]]);
        (op0 & 0xf) == 4 && (op0 >> 4) as usize == l_seq
    };

    if need_cg || decode_seq_qual {
        let aux = &raw[aux_off..];
        let (nm, cg) = scan_bam_aux(aux, need_cg);
        out.nm = nm;
        if let Some(cg_bytes) = cg {
            cigar_slice = cg_bytes;
        }
    }

    let num_ops = cigar_slice.len() / 4;
    out.cigar.reserve(num_ops);
    for ch in cigar_slice.chunks_exact(4) {
        let v = u32::from_le_bytes([ch[0], ch[1], ch[2], ch[3]]);
        let op_len = v >> 4;
        if let Some(op) = CigarOp::from_bam(v & 0xf) {
            out.cigar.push((op, op_len));
        }
    }

    let seq_bytes = &raw[seq_off..qual_off];
    if decode_seq_qual {
        out.seq.reserve(l_seq);
        let full_pairs = l_seq / 2;
        let mut gc = 0u32;
        let mut acgt = 0u32;
        for &b in &seq_bytes[..full_pairs] {
            let hi = (b >> 4) as usize;
            let lo = (b & 0xf) as usize;
            out.seq.push(NT16_TO_ASCII[hi]);
            out.seq.push(NT16_TO_ASCII[lo]);
            count_nt16(hi, &mut gc, &mut acgt);
            count_nt16(lo, &mut gc, &mut acgt);
        }
        if (l_seq & 1) == 1 {
            let hi = (seq_bytes[full_pairs] >> 4) as usize;
            out.seq.push(NT16_TO_ASCII[hi]);
            count_nt16(hi, &mut gc, &mut acgt);
        }
        out.gc_bases = gc;
        out.acgt_bases = acgt;

        let qual_bytes = &raw[qual_off..aux_off];
        out.qual.reserve(l_seq);
        if l_seq > 0 && qual_bytes[0] == 0xff {
            out.qual.resize(l_seq, 30);
        } else {
            out.qual.extend_from_slice(qual_bytes);
        }
    } else {
        let full_pairs = l_seq / 2;
        let mut gc = 0u32;
        let mut acgt = 0u32;
        for &b in &seq_bytes[..full_pairs] {
            count_nt16((b >> 4) as usize, &mut gc, &mut acgt);
            count_nt16((b & 0xf) as usize, &mut gc, &mut acgt);
        }
        if (l_seq & 1) == 1 {
            count_nt16((seq_bytes[full_pairs] >> 4) as usize, &mut gc, &mut acgt);
        }
        out.gc_bases = gc;
        out.acgt_bases = acgt;
    }

    Ok(())
}

#[inline(always)]
fn count_nt16(code: usize, gc: &mut u32, acgt: &mut u32) {
    // BAM 4-bit encoding: A=1, C=2, G=4, T=8.
    match code {
        2 | 4 => {
            *gc += 1;
            *acgt += 1;
        }
        1 | 8 => {
            *acgt += 1;
        }
        _ => {}
    }
}

fn scan_bam_aux<'a>(aux: &'a [u8], need_cg: bool) -> (Option<u32>, Option<&'a [u8]>) {
    let mut nm: Option<u32> = None;
    let mut cg: Option<&'a [u8]> = None;
    let mut p = 0usize;
    let len = aux.len();
    while p + 3 <= len {
        let t0 = aux[p];
        let t1 = aux[p + 1];
        let vtype = aux[p + 2];
        p += 3;
        let is_nm = t0 == b'N' && t1 == b'M';
        let is_cg = need_cg && t0 == b'C' && t1 == b'G';
        match vtype {
            b'A' => p += 1,
            b'c' => {
                if p + 1 > len {
                    break;
                }
                if is_nm {
                    nm = Some((aux[p] as i8).max(0) as u32);
                }
                p += 1;
            }
            b'C' => {
                if p + 1 > len {
                    break;
                }
                if is_nm {
                    nm = Some(aux[p] as u32);
                }
                p += 1;
            }
            b's' => {
                if p + 2 > len {
                    break;
                }
                if is_nm {
                    nm = Some(i16::from_le_bytes([aux[p], aux[p + 1]]).max(0) as u32);
                }
                p += 2;
            }
            b'S' => {
                if p + 2 > len {
                    break;
                }
                if is_nm {
                    nm = Some(u16::from_le_bytes([aux[p], aux[p + 1]]) as u32);
                }
                p += 2;
            }
            b'i' => {
                if p + 4 > len {
                    break;
                }
                if is_nm {
                    nm = Some(
                        i32::from_le_bytes([aux[p], aux[p + 1], aux[p + 2], aux[p + 3]]).max(0)
                            as u32,
                    );
                }
                p += 4;
            }
            b'I' => {
                if p + 4 > len {
                    break;
                }
                if is_nm {
                    nm = Some(u32::from_le_bytes([
                        aux[p],
                        aux[p + 1],
                        aux[p + 2],
                        aux[p + 3],
                    ]));
                }
                p += 4;
            }
            b'f' => {
                if p + 4 > len {
                    break;
                }
                p += 4;
            }
            b'Z' | b'H' => {
                while p < len && aux[p] != 0 {
                    p += 1;
                }
                if p < len {
                    p += 1;
                }
            }
            b'B' => {
                if p + 5 > len {
                    break;
                }
                let sub = aux[p];
                let count =
                    u32::from_le_bytes([aux[p + 1], aux[p + 2], aux[p + 3], aux[p + 4]]) as usize;
                p += 5;
                let elem_size = match sub {
                    b'c' | b'C' => 1usize,
                    b's' | b'S' => 2usize,
                    b'i' | b'I' | b'f' => 4usize,
                    _ => break,
                };
                let byte_len = count.saturating_mul(elem_size);
                if p + byte_len > len {
                    break;
                }
                if is_cg && sub == b'I' {
                    cg = Some(&aux[p..p + byte_len]);
                }
                p += byte_len;
            }
            _ => break,
        }
        if nm.is_some() && (!need_cg || cg.is_some()) {
            break;
        }
    }
    (nm, cg)
}

fn decode_sam_record(
    line: &str,
    header: &AlignmentHeader,
    out: &mut AlignmentRecord,
    decode_seq_qual: bool,
) -> io::Result<()> {
    out.clear();
    let mut fields = line.split('\t');
    let _qname = fields.next().unwrap_or("");
    let flag_s = fields.next().ok_or_else(|| {
        io::Error::new(io::ErrorKind::InvalidData, "SAM line missing FLAG column")
    })?;
    let rname = fields.next().ok_or_else(|| {
        io::Error::new(io::ErrorKind::InvalidData, "SAM line missing RNAME column")
    })?;
    let pos_s = fields.next().ok_or_else(|| {
        io::Error::new(io::ErrorKind::InvalidData, "SAM line missing POS column")
    })?;
    let mapq_s = fields.next().ok_or_else(|| {
        io::Error::new(io::ErrorKind::InvalidData, "SAM line missing MAPQ column")
    })?;
    let cigar_s = fields.next().ok_or_else(|| {
        io::Error::new(io::ErrorKind::InvalidData, "SAM line missing CIGAR column")
    })?;
    let _rnext = fields.next();
    let _pnext = fields.next();
    let _tlen = fields.next();
    let seq_s = fields.next().unwrap_or("*");
    let qual_s = fields.next().unwrap_or("*");

    out.flag = flag_s.parse::<u16>().unwrap_or(0);
    out.tid = if rname == "*" {
        -1
    } else {
        header
            .name_to_tid
            .get(rname)
            .map(|&id| id as i32)
            .unwrap_or(-1)
    };
    let pos1 = pos_s.parse::<i32>().unwrap_or(0);
    out.pos = if pos1 > 0 { pos1 - 1 } else { -1 };
    out.mapq = mapq_s.parse::<u8>().unwrap_or(0);

    if cigar_s != "*" {
        let mut num = 0u32;
        for &b in cigar_s.as_bytes() {
            if b.is_ascii_digit() {
                num = num.saturating_mul(10).saturating_add((b - b'0') as u32);
            } else if let Some(op) = CigarOp::from_char(b) {
                if num > 0 {
                    out.cigar.push((op, num));
                }
                num = 0;
            }
        }
    }

    if seq_s != "*" {
        let sb = seq_s.as_bytes();
        out.seq_len = sb.len() as u32;
        let mut gc = 0u32;
        let mut acgt = 0u32;
        if decode_seq_qual {
            out.seq.reserve(sb.len());
        }
        for &b in sb {
            let up = b.to_ascii_uppercase();
            match up {
                b'G' | b'C' => {
                    gc += 1;
                    acgt += 1;
                }
                b'A' | b'T' => {
                    acgt += 1;
                }
                _ => {}
            }
            if decode_seq_qual {
                out.seq.push(up);
            }
        }
        out.gc_bases = gc;
        out.acgt_bases = acgt;

        if decode_seq_qual {
            out.qual.reserve(sb.len());
            if qual_s == "*" || qual_s.len() != sb.len() {
                out.qual.resize(sb.len(), 30);
            } else {
                for &q in qual_s.as_bytes() {
                    out.qual.push(q.saturating_sub(33));
                }
            }
            for tag in fields {
                if let Some(v) = tag.strip_prefix("NM:i:") {
                    if let Ok(n) = v.parse::<u32>() {
                        out.nm = Some(n);
                        break;
                    }
                }
            }
        }
    }

    Ok(())
}

/// Reference FASTA contig with uppercase sequence.
#[derive(Debug, Clone)]
pub struct RefContig {
    pub name: String,
    pub seq: Vec<u8>,
}

/// Reference genome loaded from a plain or gzipped FASTA file.
#[derive(Debug, Default, Clone)]
pub struct FastaRef {
    pub contigs: Vec<RefContig>,
    pub name_to_idx: HashMap<String, usize>,
}

impl FastaRef {
    /// Loads full sequences from a plain or `.gz` FASTA file.
    pub fn load(path: &Path) -> io::Result<Self> {
        let stream = open_maybe_gz(path)?;
        let mut reader = BufReader::with_capacity(256 * 1024, stream);
        let mut contigs: Vec<RefContig> = Vec::new();
        let mut name_to_idx: HashMap<String, usize> = HashMap::new();
        let mut line = String::new();
        let mut cur_name: Option<String> = None;
        let mut cur_seq: Vec<u8> = Vec::new();

        let flush = |name_opt: &mut Option<String>,
                     seq: &mut Vec<u8>,
                     contigs: &mut Vec<RefContig>,
                     map: &mut HashMap<String, usize>| {
            if let Some(name) = name_opt.take() {
                let idx = contigs.len();
                map.insert(name.clone(), idx);
                contigs.push(RefContig {
                    name,
                    seq: std::mem::take(seq),
                });
            }
        };

        loop {
            line.clear();
            let n = reader.read_line(&mut line)?;
            if n == 0 {
                break;
            }
            let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
            if trimmed.is_empty() {
                continue;
            }
            if let Some(hdr) = trimmed.strip_prefix('>') {
                flush(&mut cur_name, &mut cur_seq, &mut contigs, &mut name_to_idx);
                let id = hdr.split_whitespace().next().unwrap_or("").to_string();
                cur_name = Some(id);
            } else if cur_name.is_some() {
                for &b in trimmed.as_bytes() {
                    if !b.is_ascii_whitespace() {
                        cur_seq.push(b.to_ascii_uppercase());
                    }
                }
            }
        }
        flush(&mut cur_name, &mut cur_seq, &mut contigs, &mut name_to_idx);

        Ok(Self {
            contigs,
            name_to_idx,
        })
    }

    /// Loads only contig names, lengths, and GC fractions without retaining full sequence bases.
    pub fn load_metadata(path: &Path) -> io::Result<Vec<(String, usize, f64)>> {
        let stream = open_maybe_gz(path)?;
        let mut reader = BufReader::with_capacity(256 * 1024, stream);
        let mut out = Vec::new();
        let mut line = String::new();
        let mut cur_name: Option<String> = None;
        let mut cur_len = 0usize;
        let mut cur_gc = 0u64;
        let mut cur_acgt = 0u64;

        loop {
            line.clear();
            let n = reader.read_line(&mut line)?;
            if n == 0 {
                break;
            }
            let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
            if trimmed.is_empty() {
                continue;
            }
            if let Some(hdr) = trimmed.strip_prefix('>') {
                if let Some(name) = cur_name.take() {
                    let gc = if cur_acgt > 0 {
                        cur_gc as f64 / cur_acgt as f64
                    } else {
                        0.0
                    };
                    out.push((name, cur_len, gc));
                }
                cur_name = Some(hdr.split_whitespace().next().unwrap_or("").to_string());
                cur_len = 0;
                cur_gc = 0;
                cur_acgt = 0;
            } else if cur_name.is_some() {
                for &b in trimmed.as_bytes() {
                    if b.is_ascii_whitespace() {
                        continue;
                    }
                    cur_len += 1;
                    match b.to_ascii_uppercase() {
                        b'G' | b'C' => {
                            cur_gc += 1;
                            cur_acgt += 1;
                        }
                        b'A' | b'T' => {
                            cur_acgt += 1;
                        }
                        _ => {}
                    }
                }
            }
        }
        if let Some(name) = cur_name.take() {
            let gc = if cur_acgt > 0 {
                cur_gc as f64 / cur_acgt as f64
            } else {
                0.0
            };
            out.push((name, cur_len, gc));
        }
        Ok(out)
    }
}

/// Encodes a BGZF-compressed BAM file from contig metadata and synthetic alignments for testing.
#[cfg(test)]
pub fn write_synthetic_bam(
    path: &Path,
    contigs: &[(&str, usize)],
    coordinate_sorted: bool,
    records: &[SyntheticBamRec<'_>],
) -> io::Result<()> {
    use crate::zlib::compress_bgzf;

    let mut bam = Vec::new();
    bam.extend_from_slice(b"BAM\x01");

    let mut sam_hdr = String::new();
    if coordinate_sorted {
        sam_hdr.push_str("@HD\tVN:1.6\tSO:coordinate\n");
    } else {
        sam_hdr.push_str("@HD\tVN:1.6\tSO:unsorted\n");
    }
    for (name, len) in contigs {
        sam_hdr.push_str(&format!("@SQ\tSN:{name}\tLN:{len}\n"));
    }
    bam.extend_from_slice(&(sam_hdr.len() as u32).to_le_bytes());
    bam.extend_from_slice(sam_hdr.as_bytes());

    bam.extend_from_slice(&(contigs.len() as u32).to_le_bytes());
    for (name, len) in contigs {
        let mut nb = name.as_bytes().to_vec();
        nb.push(0);
        bam.extend_from_slice(&(nb.len() as u32).to_le_bytes());
        bam.extend_from_slice(&nb);
        bam.extend_from_slice(&(*len as u32).to_le_bytes());
    }

    for rec in records {
        let mut body = Vec::new();
        body.extend_from_slice(&rec.tid.to_le_bytes());
        body.extend_from_slice(&rec.pos.to_le_bytes());
        let mut qname = rec.qname.as_bytes().to_vec();
        qname.push(0);
        body.push(qname.len() as u8);
        body.push(rec.mapq);
        body.extend_from_slice(&0u16.to_le_bytes()); // bin
        body.extend_from_slice(&(rec.cigar.len() as u16).to_le_bytes());
        body.extend_from_slice(&rec.flag.to_le_bytes());
        body.extend_from_slice(&(rec.seq.len() as u32).to_le_bytes());
        body.extend_from_slice(&(-1i32).to_le_bytes()); // next_refID
        body.extend_from_slice(&(-1i32).to_le_bytes()); // next_pos
        body.extend_from_slice(&0i32.to_le_bytes()); // tlen
        body.extend_from_slice(&qname);
        for &(op, len) in rec.cigar {
            let word = (len << 4) | (op as u32);
            body.extend_from_slice(&word.to_le_bytes());
        }
        let sb = rec.seq.as_bytes();
        let mut i = 0;
        while i < sb.len() {
            let hi = ascii_to_nt16(sb[i]);
            let lo = if i + 1 < sb.len() {
                ascii_to_nt16(sb[i + 1])
            } else {
                0
            };
            body.push((hi << 4) | lo);
            i += 2;
        }
        body.extend_from_slice(rec.qual);

        bam.extend_from_slice(&(body.len() as u32).to_le_bytes());
        bam.extend_from_slice(&body);
    }

    let bgzf = compress_bgzf(&bam)?;
    std::fs::write(path, bgzf)
}

#[cfg(test)]
pub struct SyntheticBamRec<'a> {
    pub qname: &'a str,
    pub tid: i32,
    pub pos: i32,
    pub mapq: u8,
    pub flag: u16,
    pub cigar: &'a [(CigarOp, u32)],
    pub seq: &'a str,
    pub qual: &'a [u8],
}

#[cfg(test)]
fn ascii_to_nt16(b: u8) -> u8 {
    match b.to_ascii_uppercase() {
        b'=' => 0,
        b'A' => 1,
        b'C' => 2,
        b'M' => 3,
        b'G' => 4,
        b'R' => 5,
        b'S' => 6,
        b'V' => 7,
        b'T' => 8,
        b'W' => 9,
        b'Y' => 10,
        b'H' => 11,
        b'K' => 12,
        b'D' => 13,
        b'B' => 14,
        _ => 15,
    }
}
