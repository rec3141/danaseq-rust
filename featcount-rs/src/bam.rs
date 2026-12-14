use std::collections::HashMap;
use std::io::{self, BufRead, BufReader, Read};
use std::path::Path;

use crate::zlib::{is_bgzf_file, is_gzip_file, is_raw_bam_file, open_bam_stream, open_maybe_gz};

/// Reference sequence metadata from a BAM or SAM header.
#[derive(Debug, Clone)]
pub struct BamContig {
    pub name: String,
    pub len: u32,
}

/// Parsed BAM or SAM header.
#[derive(Debug, Clone)]
pub struct AlignHeader {
    pub contigs: Vec<BamContig>,
    pub coordinate_sorted: bool,
}

/// How CIGAR operations are converted into reference alignment blocks.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CigarMode {
    /// Emits coalesced `M/=/X/D` blocks split only by `N` (RNA-seq intron skips).
    SplitOnSkip,
    /// Emits coalesced `M/=/X` blocks split by both `D` and `N` (`samtools bedcov -j`).
    MatchOnly,
    /// Emits a single `[pos, ref_end)` span across `M/=/X/D/N` (default `samtools bedcov`).
    FullRefSpan,
}

/// Options selecting which optional record fields are decoded per alignment.
#[derive(Debug, Clone, Copy)]
pub struct DecodeOptions {
    pub need_qname: bool,
    pub need_nh: bool,
    pub cigar_mode: CigarMode,
}

/// Reusable alignment record populated by streaming BAM/SAM readers.
#[derive(Debug, Default, Clone)]
pub struct AlignRecord {
    pub ref_id: i32,
    pub pos: i32,
    pub mapq: u8,
    pub flag: u16,
    pub next_ref_id: i32,
    pub next_pos: i32,
    pub tlen: i32,
    pub qname: Vec<u8>,
    /// Coalesced 0-based half-open reference intervals for this alignment.
    pub blocks: Vec<(u32, u32)>,
    /// 0-based exclusive reference end position.
    pub ref_end: u32,
    /// Optional `NH` tag value (number of reported alignments for this read).
    pub nh: Option<u32>,
    /// Number of soft-clipped bases in CIGAR (`S`).
    pub soft_clipped: u32,
    /// Query length derived from CIGAR (`M/=/X/I/S/H`) or `l_seq`.
    pub query_len: u32,
}

impl AlignRecord {
    #[inline]
    pub fn clear_for_next(&mut self) {
        self.blocks.clear();
        self.qname.clear();
        self.nh = None;
        self.soft_clipped = 0;
        self.query_len = 0;
        self.ref_end = 0;
    }

    #[inline]
    pub fn is_unmapped(&self) -> bool {
        (self.flag & 0x4) != 0 || self.ref_id < 0 || self.pos < 0
    }

    #[inline]
    pub fn is_paired(&self) -> bool {
        (self.flag & 0x1) != 0
    }

    #[inline]
    pub fn is_mate_unmapped(&self) -> bool {
        (self.flag & 0x8) != 0
    }

    #[inline]
    pub fn is_reverse(&self) -> bool {
        (self.flag & 0x10) != 0
    }

    #[inline]
    pub fn is_read1(&self) -> bool {
        (self.flag & 0x40) != 0
    }

    #[inline]
    pub fn is_read2(&self) -> bool {
        (self.flag & 0x80) != 0
    }

    #[inline]
    pub fn is_secondary(&self) -> bool {
        (self.flag & 0x100) != 0
    }

    #[inline]
    pub fn is_supplementary(&self) -> bool {
        (self.flag & 0x800) != 0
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

/// Parses a BAM binary header (`BAM\x01`, SAM header text, and reference dictionary).
pub fn read_bam_header<R: Read>(r: &mut R) -> io::Result<AlignHeader> {
    let mut magic = [0u8; 4];
    r.read_exact(&mut magic)?;
    if &magic != b"BAM\x01" {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid BAM magic header",
        ));
    }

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
        let l_ref = read_u32_le(r)?;
        contigs.push(BamContig { name, len: l_ref });
    }

    Ok(AlignHeader {
        contigs,
        coordinate_sorted,
    })
}

/// Scans BAM auxiliary tags for `NH` and optional `CG:B:I` long CIGAR array.
#[inline]
fn scan_bam_aux<'a>(aux: &'a [u8], need_nh: bool, need_cg: bool) -> (Option<u32>, Option<&'a [u8]>) {
    let mut nh: Option<u32> = None;
    let mut cg: Option<&'a [u8]> = None;

    let mut p = 0usize;
    let len = aux.len();
    while p + 3 <= len {
        let t0 = aux[p];
        let t1 = aux[p + 1];
        let val_type = aux[p + 2];
        p += 3;

        let is_nh = need_nh && t0 == b'N' && t1 == b'H';
        let is_cg = need_cg && t0 == b'C' && t1 == b'G';

        match val_type {
            b'A' => p += 1,
            b'c' => {
                if p + 1 > len {
                    break;
                }
                if is_nh {
                    nh = Some((aux[p] as i8).max(0) as u32);
                }
                p += 1;
            }
            b'C' => {
                if p + 1 > len {
                    break;
                }
                if is_nh {
                    nh = Some(aux[p] as u32);
                }
                p += 1;
            }
            b's' => {
                if p + 2 > len {
                    break;
                }
                if is_nh {
                    nh = Some(i16::from_le_bytes([aux[p], aux[p + 1]]).max(0) as u32);
                }
                p += 2;
            }
            b'S' => {
                if p + 2 > len {
                    break;
                }
                if is_nh {
                    nh = Some(u16::from_le_bytes([aux[p], aux[p + 1]]) as u32);
                }
                p += 2;
            }
            b'i' => {
                if p + 4 > len {
                    break;
                }
                if is_nh {
                    nh = Some(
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
                if is_nh {
                    nh = Some(u32::from_le_bytes([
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

        if (!need_nh || nh.is_some()) && (!need_cg || cg.is_some()) {
            break;
        }
    }

    (nh, cg)
}

#[inline]
fn decode_bam_cigar(
    cigar_bytes: &[u8],
    start_pos: u32,
    mode: CigarMode,
    rec: &mut AlignRecord,
) {
    let mut ref_pos = start_pos;
    let mut seg_start = start_pos;
    let mut in_seg = false;
    let mut soft_clipped = 0u32;
    let mut query_len = 0u32;

    let mut i = 0usize;
    while i + 4 <= cigar_bytes.len() {
        let word = u32::from_le_bytes([
            cigar_bytes[i],
            cigar_bytes[i + 1],
            cigar_bytes[i + 2],
            cigar_bytes[i + 3],
        ]);
        i += 4;
        let op = word & 0xF;
        let len = word >> 4;
        match op {
            // M, =, X
            0 | 7 | 8 => {
                if !in_seg {
                    seg_start = ref_pos;
                    in_seg = true;
                }
                ref_pos = ref_pos.saturating_add(len);
                query_len = query_len.saturating_add(len);
            }
            // I
            1 => {
                query_len = query_len.saturating_add(len);
            }
            // D
            2 => {
                match mode {
                    CigarMode::MatchOnly => {
                        if in_seg {
                            if ref_pos > seg_start {
                                rec.blocks.push((seg_start, ref_pos));
                            }
                            in_seg = false;
                        }
                    }
                    CigarMode::SplitOnSkip | CigarMode::FullRefSpan => {
                        if !in_seg {
                            seg_start = ref_pos;
                            in_seg = true;
                        }
                    }
                }
                ref_pos = ref_pos.saturating_add(len);
            }
            // N
            3 => {
                match mode {
                    CigarMode::FullRefSpan => {
                        if !in_seg {
                            seg_start = ref_pos;
                            in_seg = true;
                        }
                    }
                    CigarMode::SplitOnSkip | CigarMode::MatchOnly => {
                        if in_seg {
                            if ref_pos > seg_start {
                                rec.blocks.push((seg_start, ref_pos));
                            }
                            in_seg = false;
                        }
                    }
                }
                ref_pos = ref_pos.saturating_add(len);
            }
            // S
            4 => {
                soft_clipped = soft_clipped.saturating_add(len);
                query_len = query_len.saturating_add(len);
            }
            // H
            5 => {
                query_len = query_len.saturating_add(len);
            }
            _ => {}
        }
    }

    if in_seg && ref_pos > seg_start {
        rec.blocks.push((seg_start, ref_pos));
    }
    rec.ref_end = ref_pos;
    rec.soft_clipped = soft_clipped;
    rec.query_len = query_len;
}

/// Parses a SAM text CIGAR string into reference blocks and clipping metrics.
#[inline]
fn decode_sam_cigar(cigar: &str, start_pos: u32, mode: CigarMode, rec: &mut AlignRecord) {
    if cigar == "*" || cigar.is_empty() {
        rec.ref_end = start_pos;
        return;
    }
    let mut ref_pos = start_pos;
    let mut seg_start = start_pos;
    let mut in_seg = false;
    let mut soft_clipped = 0u32;
    let mut query_len = 0u32;
    let mut num = 0u32;

    for &b in cigar.as_bytes() {
        if b.is_ascii_digit() {
            num = num.saturating_mul(10).saturating_add((b - b'0') as u32);
            continue;
        }
        let len = num;
        num = 0;
        match b {
            b'M' | b'=' | b'X' => {
                if !in_seg {
                    seg_start = ref_pos;
                    in_seg = true;
                }
                ref_pos = ref_pos.saturating_add(len);
                query_len = query_len.saturating_add(len);
            }
            b'I' => {
                query_len = query_len.saturating_add(len);
            }
            b'D' => {
                match mode {
                    CigarMode::MatchOnly => {
                        if in_seg {
                            if ref_pos > seg_start {
                                rec.blocks.push((seg_start, ref_pos));
                            }
                            in_seg = false;
                        }
                    }
                    CigarMode::SplitOnSkip | CigarMode::FullRefSpan => {
                        if !in_seg {
                            seg_start = ref_pos;
                            in_seg = true;
                        }
                    }
                }
                ref_pos = ref_pos.saturating_add(len);
            }
            b'N' => {
                match mode {
                    CigarMode::FullRefSpan => {
                        if !in_seg {
                            seg_start = ref_pos;
                            in_seg = true;
                        }
                    }
                    CigarMode::SplitOnSkip | CigarMode::MatchOnly => {
                        if in_seg {
                            if ref_pos > seg_start {
                                rec.blocks.push((seg_start, ref_pos));
                            }
                            in_seg = false;
                        }
                    }
                }
                ref_pos = ref_pos.saturating_add(len);
            }
            b'S' => {
                soft_clipped = soft_clipped.saturating_add(len);
                query_len = query_len.saturating_add(len);
            }
            b'H' => {
                query_len = query_len.saturating_add(len);
            }
            _ => {}
        }
    }

    if in_seg && ref_pos > seg_start {
        rec.blocks.push((seg_start, ref_pos));
    }
    rec.ref_end = ref_pos;
    rec.soft_clipped = soft_clipped;
    rec.query_len = query_len;
}

/// Streaming binary BAM reader.
pub struct BamStream<R: Read> {
    reader: R,
    pub header: AlignHeader,
    raw_buf: Vec<u8>,
}

impl<R: Read> BamStream<R> {
    pub fn new(mut reader: R) -> io::Result<Self> {
        let header = read_bam_header(&mut reader)?;
        Ok(Self {
            reader,
            header,
            raw_buf: Vec::with_capacity(4096),
        })
    }

    pub fn next_record(&mut self, opts: DecodeOptions, rec: &mut AlignRecord) -> io::Result<bool> {
        let block_size = match read_u32_le_or_eof(&mut self.reader)? {
            Some(sz) => sz as usize,
            None => return Ok(false),
        };
        if block_size < 32 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("BAM record block_size too small: {}", block_size),
            ));
        }
        if self.raw_buf.len() < block_size {
            self.raw_buf.resize(block_size, 0);
        }
        let buf = &mut self.raw_buf[..block_size];
        self.reader.read_exact(buf)?;

        rec.clear_for_next();
        rec.ref_id = i32::from_le_bytes([buf[0], buf[1], buf[2], buf[3]]);
        rec.pos = i32::from_le_bytes([buf[4], buf[5], buf[6], buf[7]]);
        let l_read_name = buf[8] as usize;
        rec.mapq = buf[9];
        let n_cigar_op = u16::from_le_bytes([buf[12], buf[13]]) as usize;
        rec.flag = u16::from_le_bytes([buf[14], buf[15]]);
        let l_seq = u32::from_le_bytes([buf[16], buf[17], buf[18], buf[19]]) as usize;
        rec.next_ref_id = i32::from_le_bytes([buf[20], buf[21], buf[22], buf[23]]);
        rec.next_pos = i32::from_le_bytes([buf[24], buf[25], buf[26], buf[27]]);
        rec.tlen = i32::from_le_bytes([buf[28], buf[29], buf[30], buf[31]]);

        let qname_start = 32usize;
        let cigar_start = qname_start + l_read_name;
        let seq_start = cigar_start + n_cigar_op * 4;
        let qual_start = seq_start + ((l_seq + 1) >> 1);
        let aux_start = qual_start + l_seq;
        if aux_start > block_size {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "BAM record layout exceeds block_size",
            ));
        }

        if opts.need_qname && l_read_name > 0 {
            let qslice = &buf[qname_start..cigar_start];
            let qlen = qslice
                .iter()
                .position(|&b| b == 0)
                .unwrap_or(qslice.len());
            rec.qname.extend_from_slice(&qslice[..qlen]);
        }

        if rec.is_unmapped() {
            rec.query_len = l_seq as u32;
            return Ok(true);
        }

        let cigar_bytes = &buf[cigar_start..seq_start];
        // Long CIGAR (>65535 ops) sentinel: 2 ops where op0 = (l_seq << 4) | 4 (S) and op1 = (ref_len << 4) | 3 (N).
        let need_cg = n_cigar_op == 2 && l_seq > 0 && {
            let w0 = u32::from_le_bytes([
                cigar_bytes[0],
                cigar_bytes[1],
                cigar_bytes[2],
                cigar_bytes[3],
            ]);
            let w1 = u32::from_le_bytes([
                cigar_bytes[4],
                cigar_bytes[5],
                cigar_bytes[6],
                cigar_bytes[7],
            ]);
            (w0 & 0xF) == 4 && ((w0 >> 4) as usize) == l_seq && (w1 & 0xF) == 3
        };

        let effective_cigar = if opts.need_nh || need_cg {
            let (nh, cg) = scan_bam_aux(&buf[aux_start..], opts.need_nh, need_cg);
            rec.nh = nh;
            cg.unwrap_or(cigar_bytes)
        } else {
            cigar_bytes
        };

        decode_bam_cigar(effective_cigar, rec.pos as u32, opts.cigar_mode, rec);
        if rec.query_len == 0 && l_seq > 0 {
            rec.query_len = l_seq as u32;
        }
        Ok(true)
    }
}

/// Streaming plain or gzipped SAM text reader.
pub struct SamStream<R: BufRead> {
    reader: R,
    pub header: AlignHeader,
    contig_to_id: HashMap<String, i32>,
    pending_line: Option<String>,
    line_buf: String,
}

impl<R: BufRead> SamStream<R> {
    pub fn new(mut reader: R) -> io::Result<Self> {
        let mut contigs = Vec::new();
        let mut contig_to_id = HashMap::new();
        let mut coordinate_sorted = false;
        let mut pending_line = None;
        let mut line = String::new();

        loop {
            line.clear();
            let n = reader.read_line(&mut line)?;
            if n == 0 {
                break;
            }
            if !line.starts_with('@') {
                pending_line = Some(std::mem::take(&mut line));
                break;
            }
            let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
            if trimmed.starts_with("@HD\t") {
                if trimmed.split('\t').any(|tok| tok == "SO:coordinate") {
                    coordinate_sorted = true;
                }
            } else if trimmed.starts_with("@SQ\t") {
                let mut sn: Option<String> = None;
                let mut ln: u32 = 0;
                for tok in trimmed.split('\t').skip(1) {
                    if let Some(v) = tok.strip_prefix("SN:") {
                        sn = Some(v.to_string());
                    } else if let Some(v) = tok.strip_prefix("LN:") {
                        ln = v.parse().unwrap_or(0);
                    }
                }
                if let Some(name) = sn {
                    let id = contigs.len() as i32;
                    contig_to_id.insert(name.clone(), id);
                    contigs.push(BamContig { name, len: ln });
                }
            }
        }

        Ok(Self {
            reader,
            header: AlignHeader {
                contigs,
                coordinate_sorted,
            },
            contig_to_id,
            pending_line,
            line_buf: String::with_capacity(512),
        })
    }

    pub fn next_record(&mut self, opts: DecodeOptions, rec: &mut AlignRecord) -> io::Result<bool> {
        loop {
            let line_str = if let Some(first) = self.pending_line.take() {
                self.line_buf = first;
                &self.line_buf
            } else {
                self.line_buf.clear();
                let n = self.reader.read_line(&mut self.line_buf)?;
                if n == 0 {
                    return Ok(false);
                }
                &self.line_buf
            };

            let trimmed = line_str.trim_end_matches(&['\r', '\n'][..]);
            if trimmed.is_empty() || trimmed.starts_with('@') {
                continue;
            }

            let mut fields = trimmed.split('\t');
            let qname = match fields.next() {
                Some(v) => v,
                None => continue,
            };
            let flag: u16 = fields.next().and_then(|s| s.parse().ok()).unwrap_or(4);
            let rname = fields.next().unwrap_or("*");
            let pos_1: i32 = fields.next().and_then(|s| s.parse().ok()).unwrap_or(0);
            let mapq: u8 = fields.next().and_then(|s| s.parse().ok()).unwrap_or(0);
            let cigar = fields.next().unwrap_or("*");
            let rnext = fields.next().unwrap_or("*");
            let pnext_1: i32 = fields.next().and_then(|s| s.parse().ok()).unwrap_or(0);
            let tlen: i32 = fields.next().and_then(|s| s.parse().ok()).unwrap_or(0);
            let seq = fields.next().unwrap_or("*");
            let _qual = fields.next();

            rec.clear_for_next();
            rec.flag = flag;
            rec.mapq = mapq;
            rec.pos = pos_1 - 1;
            rec.ref_id = if rname == "*" {
                -1
            } else {
                *self.contig_to_id.get(rname).unwrap_or(&-1)
            };
            rec.next_ref_id = if rnext == "=" {
                rec.ref_id
            } else if rnext == "*" {
                -1
            } else {
                *self.contig_to_id.get(rnext).unwrap_or(&-1)
            };
            rec.next_pos = pnext_1 - 1;
            rec.tlen = tlen;

            if opts.need_qname {
                rec.qname.extend_from_slice(qname.as_bytes());
            }

            if opts.need_nh {
                for tag in fields {
                    if let Some(val) = tag.strip_prefix("NH:i:") {
                        if let Ok(v) = val.parse::<i32>() {
                            rec.nh = Some(v.max(0) as u32);
                            break;
                        }
                    }
                }
            }

            if !rec.is_unmapped() {
                decode_sam_cigar(cigar, rec.pos as u32, opts.cigar_mode, rec);
            }
            if rec.query_len == 0 && seq != "*" {
                rec.query_len = seq.len() as u32;
            }
            return Ok(true);
        }
    }
}

/// Unified streaming alignment reader supporting BGZF BAM, uncompressed BAM, plain SAM, and `.sam.gz`.
pub enum AlignReader {
    Bam(BamStream<Box<dyn Read>>),
    Sam(SamStream<BufReader<Box<dyn Read>>>),
}

impl AlignReader {
    /// Opens a BAM or SAM file with automatic format detection.
    pub fn open(path: &Path, threads: usize) -> io::Result<Self> {
        let is_bam = if is_bgzf_file(path)? || is_raw_bam_file(path)? {
            true
        } else if is_gzip_file(path)? {
            let mut probe = open_maybe_gz(path)?;
            let mut magic = [0u8; 4];
            let n = probe.read(&mut magic)?;
            n == 4 && &magic == b"BAM\x01"
        } else {
            false
        };

        if is_bam {
            let stream = open_bam_stream(path, threads)?;
            Ok(AlignReader::Bam(BamStream::new(stream)?))
        } else {
            let stream = open_maybe_gz(path)?;
            Ok(AlignReader::Sam(SamStream::new(BufReader::with_capacity(
                262144, stream,
            ))?))
        }
    }

    pub fn header(&self) -> &AlignHeader {
        match self {
            AlignReader::Bam(b) => &b.header,
            AlignReader::Sam(s) => &s.header,
        }
    }

    #[inline]
    pub fn next_record(&mut self, opts: DecodeOptions, rec: &mut AlignRecord) -> io::Result<bool> {
        match self {
            AlignReader::Bam(b) => b.next_record(opts, rec),
            AlignReader::Sam(s) => s.next_record(opts, rec),
        }
    }
}
