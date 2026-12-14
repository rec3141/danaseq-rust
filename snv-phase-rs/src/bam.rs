use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufRead, BufReader, Read};
use std::path::Path;

use crate::zlib::{is_gzip_file, open_bam_stream, SingleBgzfReader};

/// SAM/BAM flag bits for filtering alignments and identifying paired reads.
pub const FLAG_PAIRED: u16 = 0x0001;
pub const FLAG_UNMAPPED: u16 = 0x0004;
pub const FLAG_SECONDARY: u16 = 0x0100;
pub const FLAG_QCFAIL: u16 = 0x0200;
pub const FLAG_DUP: u16 = 0x0400;
pub const FLAG_SUPPLEMENTARY: u16 = 0x0800;

pub const EXCLUDE_FLAGS: u16 =
    FLAG_UNMAPPED | FLAG_SECONDARY | FLAG_QCFAIL | FLAG_DUP | FLAG_SUPPLEMENTARY;

/// BAM CIGAR operation codes (`op = raw & 0xF`, `len = raw >> 4`).
pub const CIGAR_M: u8 = 0;
pub const CIGAR_I: u8 = 1;
pub const CIGAR_D: u8 = 2;
pub const CIGAR_N: u8 = 3;
pub const CIGAR_S: u8 = 4;
pub const CIGAR_H: u8 = 5;
pub const CIGAR_P: u8 = 6;
pub const CIGAR_EQ: u8 = 7;
pub const CIGAR_X: u8 = 8;

/// BAM 4-bit nibble lookup table (`=ACMGRSVTWYHKDBN`).
const BAM_BASE_LUT: [u8; 16] = *b"=ACMGRSVTWYHKDBN";

/// Reference contig metadata parsed from the BAM or SAM header.
#[derive(Clone, Debug)]
pub struct RefContig {
    pub name: String,
    pub len: usize,
}

/// Parsed BAM/SAM header dictionary and sort order.
#[derive(Clone, Debug)]
pub struct AlignHeader {
    pub refs: Vec<RefContig>,
    pub name_to_id: HashMap<String, usize>,
    pub coordinate_sorted: bool,
}

/// Decoded primary alignment record reused across reads to avoid per-record allocations.
#[derive(Default, Debug)]
pub struct AlignRecord {
    pub ref_id: usize,
    pub pos: usize,
    pub mapq: u8,
    pub flag: u16,
    /// FNV-1a 64-bit hash of QNAME used to link paired-end mates.
    pub qname_hash: u64,
    /// Packed BAM CIGAR ops: `(len << 4) | op_code`.
    pub cigar: Vec<u32>,
    /// Uppercase ASCII bases (`A/C/G/T/=/N/...`).
    pub seq: Vec<u8>,
    /// Raw Phred base qualities (empty when unavailable).
    pub qual: Vec<u8>,
    pub has_qual: bool,
}

impl AlignRecord {
    pub fn clear(&mut self) {
        self.cigar.clear();
        self.seq.clear();
        self.qual.clear();
        self.has_qual = false;
        self.qname_hash = 0;
    }

    #[inline]
    pub fn is_paired(&self) -> bool {
        (self.flag & FLAG_PAIRED) != 0
    }

    /// Returns the number of reference bases consumed by the CIGAR string.
    #[inline]
    pub fn ref_span(&self) -> usize {
        let mut span = 0usize;
        for &raw in &self.cigar {
            let op = (raw & 0xF) as u8;
            let len = (raw >> 4) as usize;
            if matches!(op, CIGAR_M | CIGAR_D | CIGAR_N | CIGAR_EQ | CIGAR_X) {
                span += len;
            }
        }
        span
    }
}

/// Computes an FNV-1a 64-bit hash over a read QNAME byte slice.
#[inline]
pub fn hash_qname(bytes: &[u8]) -> u64 {
    let mut h: u64 = 0xcbf29ce484222325;
    for &b in bytes {
        h ^= b as u64;
        h = h.wrapping_mul(0x100000001b3);
    }
    h
}

/// Minimal BAI index storing the earliest BGZF virtual offset per reference sequence.
#[derive(Clone, Debug)]
pub struct BaiIndex {
    pub ref_min_voffset: Vec<Option<u64>>,
}

impl BaiIndex {
    /// Loads `<bam>.bai` (or `<stem>.bai`) if present and valid.
    pub fn load_for_bam(bam_path: &Path) -> Option<Self> {
        let mut bai_os = bam_path.as_os_str().to_os_string();
        bai_os.push(".bai");
        let bai_path = Path::new(&bai_os);
        if bai_path.exists() {
            return Self::parse(bai_path).ok();
        }
        let alt = bam_path.with_extension("bai");
        if alt.exists() {
            return Self::parse(&alt).ok();
        }
        None
    }

    fn parse(path: &Path) -> io::Result<Self> {
        let mut r = BufReader::with_capacity(256 * 1024, File::open(path)?);
        let mut magic = [0u8; 4];
        r.read_exact(&mut magic)?;
        if &magic != b"BAI\x01" {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid BAI magic",
            ));
        }
        let n_ref = read_u32_le(&mut r)? as usize;
        let mut ref_min_voffset = vec![None; n_ref];

        for slot in &mut ref_min_voffset {
            let n_bin = read_u32_le(&mut r)? as usize;
            let mut min_voff: Option<u64> = None;
            for _ in 0..n_bin {
                let bin_id = read_u32_le(&mut r)?;
                let n_chunk = read_u32_le(&mut r)? as usize;
                for _ in 0..n_chunk {
                    let beg = read_u64_le(&mut r)?;
                    let _end = read_u64_le(&mut r)?;
                    // Pseudo-bin 37450 stores mapped/unmapped counts rather than BGZF offsets.
                    if bin_id != 37450 {
                        min_voff = Some(match min_voff {
                            Some(cur) => cur.min(beg),
                            None => beg,
                        });
                    }
                }
            }
            let n_intv = read_u32_le(&mut r)? as usize;
            for _ in 0..n_intv {
                let ioff = read_u64_le(&mut r)?;
                if ioff != 0 {
                    min_voff = Some(match min_voff {
                        Some(cur) => cur.min(ioff),
                        None => ioff,
                    });
                }
            }
            *slot = min_voff;
        }

        Ok(Self { ref_min_voffset })
    }
}

fn read_u32_le<R: Read>(r: &mut R) -> io::Result<u32> {
    let mut b = [0u8; 4];
    r.read_exact(&mut b)?;
    Ok(u32::from_le_bytes(b))
}

fn read_u64_le<R: Read>(r: &mut R) -> io::Result<u64> {
    let mut b = [0u8; 8];
    r.read_exact(&mut b)?;
    Ok(u64::from_le_bytes(b))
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
                "truncated BAM record length",
            ));
        }
        filled += n;
    }
    Ok(Some(u32::from_le_bytes(b)))
}

/// Scans BAM auxiliary fields for the `CG` long-CIGAR array (`B,I,...`).
fn find_cg_tag(aux: &[u8]) -> Option<&[u8]> {
    let mut p = 0usize;
    let len = aux.len();
    while p + 3 <= len {
        let t0 = aux[p];
        let t1 = aux[p + 1];
        let val_type = aux[p + 2];
        p += 3;

        let is_cg = t0 == b'C' && t1 == b'G';
        match val_type {
            b'A' | b'c' | b'C' => p += 1,
            b's' | b'S' => p += 2,
            b'i' | b'I' | b'f' => p += 4,
            b'Z' | b'H' => {
                while p < len && aux[p] != 0 {
                    p += 1;
                }
                p += 1;
            }
            b'B' => {
                if p + 5 > len {
                    break;
                }
                let sub_type = aux[p];
                let count =
                    u32::from_le_bytes([aux[p + 1], aux[p + 2], aux[p + 3], aux[p + 4]]) as usize;
                p += 5;
                let elem_size = match sub_type {
                    b'c' | b'C' => 1,
                    b's' | b'S' => 2,
                    b'i' | b'I' | b'f' => 4,
                    _ => break,
                };
                let byte_len = count.saturating_mul(elem_size);
                if p + byte_len > len {
                    break;
                }
                if is_cg && sub_type == b'I' {
                    return Some(&aux[p..p + byte_len]);
                }
                p += byte_len;
            }
            _ => break,
        }
    }
    None
}

/// Parses the binary BAM header (`BAM\x01`, SAM header text, and reference dictionary).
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
    let mut refs = Vec::with_capacity(n_ref);
    let mut name_to_id = HashMap::with_capacity(n_ref);
    let mut name_buf = Vec::with_capacity(128);

    for idx in 0..n_ref {
        let l_name = read_u32_le(r)? as usize;
        name_buf.resize(l_name, 0);
        r.read_exact(&mut name_buf)?;
        let clean_len = name_buf
            .iter()
            .position(|&b| b == 0)
            .unwrap_or(name_buf.len());
        let name = String::from_utf8_lossy(&name_buf[..clean_len]).into_owned();
        let l_ref = read_u32_le(r)? as usize;
        name_to_id.insert(name.clone(), idx);
        refs.push(RefContig { name, len: l_ref });
    }

    Ok(AlignHeader {
        refs,
        name_to_id,
        coordinate_sorted,
    })
}

/// Outcome of reading one BAM or SAM alignment record.
pub enum ReadRecordStatus {
    Record,
    Filtered { ref_id: i32 },
    Eof,
}

/// Streaming binary BAM record reader.
pub struct BamReader {
    stream: Box<dyn Read>,
    pub header: AlignHeader,
    raw_buf: Vec<u8>,
}

impl BamReader {
    pub fn open(path: &Path, threads: usize) -> io::Result<Self> {
        let mut stream = open_bam_stream(path, threads)?;
        let header = read_bam_header(&mut stream)?;
        Ok(Self {
            stream,
            header,
            raw_buf: Vec::with_capacity(65536),
        })
    }

    /// Opens a BAM reader positioned at a specific BGZF virtual offset for BAI-indexed access.
    pub fn open_at_voffset(
        path: &Path,
        header: AlignHeader,
        voffset: u64,
    ) -> io::Result<Self> {
        let mut bgzf = SingleBgzfReader::open(path)?;
        bgzf.seek_virtual(voffset)?;
        Ok(Self {
            stream: Box::new(bgzf),
            header,
            raw_buf: Vec::with_capacity(65536),
        })
    }

    /// Decodes the next passing record; skips CIGAR/SEQ/QUAL decoding for filtered records.
    pub fn read_next(
        &mut self,
        min_mapq: u8,
        target_mask: &[bool],
        rec: &mut AlignRecord,
    ) -> io::Result<ReadRecordStatus> {
        let block_size = match read_u32_le_or_eof(&mut self.stream)? {
            Some(sz) => sz as usize,
            None => return Ok(ReadRecordStatus::Eof),
        };
        if block_size < 32 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "BAM record shorter than 32-byte fixed header",
            ));
        }
        if self.raw_buf.len() < block_size {
            self.raw_buf.resize(block_size, 0);
        }
        let buf = &mut self.raw_buf[..block_size];
        self.stream.read_exact(buf)?;

        let ref_id = i32::from_le_bytes([buf[0], buf[1], buf[2], buf[3]]);
        let pos = i32::from_le_bytes([buf[4], buf[5], buf[6], buf[7]]);
        let l_read_name = buf[8] as usize;
        let mapq = buf[9];
        let n_cigar_op = u16::from_le_bytes([buf[12], buf[13]]) as usize;
        let flag = u16::from_le_bytes([buf[14], buf[15]]);
        let l_seq = u32::from_le_bytes([buf[16], buf[17], buf[18], buf[19]]) as usize;

        if ref_id < 0
            || pos < 0
            || (flag & EXCLUDE_FLAGS) != 0
            || mapq < min_mapq
            || l_seq == 0
            || (ref_id as usize) >= target_mask.len()
            || !target_mask[ref_id as usize]
        {
            return Ok(ReadRecordStatus::Filtered { ref_id });
        }

        let cigar_start = 32 + l_read_name;
        let seq_start = cigar_start + n_cigar_op * 4;
        let seq_bytes = (l_seq + 1) / 2;
        let qual_start = seq_start + seq_bytes;
        let aux_start = qual_start + l_seq;
        if aux_start > block_size {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "truncated BAM record payload",
            ));
        }

        rec.clear();
        rec.ref_id = ref_id as usize;
        rec.pos = pos as usize;
        rec.mapq = mapq;
        rec.flag = flag;

        // Hash QNAME excluding the trailing NUL terminator.
        let qname_end = if l_read_name > 0 && buf[32 + l_read_name - 1] == 0 {
            32 + l_read_name - 1
        } else {
            32 + l_read_name
        };
        rec.qname_hash = hash_qname(&buf[32..qname_end]);

        // Decode CIGAR, handling the BAM CG long-CIGAR convention (`kS mN`).
        let mut used_cg = false;
        if n_cigar_op == 2 {
            let op0 = u32::from_le_bytes([
                buf[cigar_start],
                buf[cigar_start + 1],
                buf[cigar_start + 2],
                buf[cigar_start + 3],
            ]);
            let op1 = u32::from_le_bytes([
                buf[cigar_start + 4],
                buf[cigar_start + 5],
                buf[cigar_start + 6],
                buf[cigar_start + 7],
            ]);
            if (op0 & 0xF) as u8 == CIGAR_S
                && (op0 >> 4) as usize == l_seq
                && (op1 & 0xF) as u8 == CIGAR_N
            {
                if let Some(cg_bytes) = find_cg_tag(&buf[aux_start..block_size]) {
                    let n_cg = cg_bytes.len() / 4;
                    rec.cigar.reserve(n_cg);
                    for chunk in cg_bytes.chunks_exact(4) {
                        rec.cigar.push(u32::from_le_bytes([
                            chunk[0], chunk[1], chunk[2], chunk[3],
                        ]));
                    }
                    used_cg = true;
                }
            }
        }
        if !used_cg {
            rec.cigar.reserve(n_cigar_op);
            for chunk in buf[cigar_start..seq_start].chunks_exact(4) {
                rec.cigar.push(u32::from_le_bytes([
                    chunk[0], chunk[1], chunk[2], chunk[3],
                ]));
            }
        }

        // Decode 4-bit packed sequence.
        rec.seq.reserve(l_seq);
        let packed = &buf[seq_start..qual_start];
        let full_pairs = l_seq / 2;
        for &byte in &packed[..full_pairs] {
            rec.seq.push(BAM_BASE_LUT[(byte >> 4) as usize]);
            rec.seq.push(BAM_BASE_LUT[(byte & 0xF) as usize]);
        }
        if l_seq % 2 == 1 {
            let byte = packed[full_pairs];
            rec.seq.push(BAM_BASE_LUT[(byte >> 4) as usize]);
        }

        // Decode Phred qualities (`0xFF` in first byte indicates absent qualities).
        let qslice = &buf[qual_start..aux_start];
        if !qslice.is_empty() && qslice[0] != 0xFF {
            rec.has_qual = true;
            rec.qual.extend_from_slice(qslice);
        } else {
            rec.has_qual = false;
        }

        Ok(ReadRecordStatus::Record)
    }
}

/// Streaming plain-text SAM reader producing records identical to `BamReader`.
pub struct SamReader {
    reader: BufReader<File>,
    pub header: AlignHeader,
    pending_line: Option<String>,
    line_buf: String,
}

impl SamReader {
    pub fn open(path: &Path) -> io::Result<Self> {
        let mut reader = BufReader::with_capacity(256 * 1024, File::open(path)?);
        let mut refs = Vec::new();
        let mut name_to_id = HashMap::new();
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
                let mut ln: Option<usize> = None;
                for tok in trimmed.split('\t').skip(1) {
                    if let Some(v) = tok.strip_prefix("SN:") {
                        sn = Some(v.to_string());
                    } else if let Some(v) = tok.strip_prefix("LN:") {
                        ln = v.parse::<usize>().ok();
                    }
                }
                if let (Some(name), Some(len)) = (sn, ln) {
                    let id = refs.len();
                    name_to_id.insert(name.clone(), id);
                    refs.push(RefContig { name, len });
                }
            }
        }

        Ok(Self {
            reader,
            header: AlignHeader {
                refs,
                name_to_id,
                coordinate_sorted,
            },
            pending_line,
            line_buf: String::with_capacity(4096),
        })
    }

    pub fn read_next(
        &mut self,
        min_mapq: u8,
        target_mask: &[bool],
        rec: &mut AlignRecord,
    ) -> io::Result<ReadRecordStatus> {
        let line_owned;
        let line_str: &str = if let Some(pending) = self.pending_line.take() {
            line_owned = pending;
            &line_owned
        } else {
            self.line_buf.clear();
            let n = self.reader.read_line(&mut self.line_buf)?;
            if n == 0 {
                return Ok(ReadRecordStatus::Eof);
            }
            &self.line_buf
        };

        let trimmed = line_str.trim_end_matches(&['\r', '\n'][..]);
        if trimmed.is_empty() || trimmed.starts_with('@') {
            return Ok(ReadRecordStatus::Filtered { ref_id: -1 });
        }

        let mut fields = trimmed.split('\t');
        let qname = match fields.next() {
            Some(s) => s,
            None => return Ok(ReadRecordStatus::Filtered { ref_id: -1 }),
        };
        let flag_s = match fields.next() {
            Some(s) => s,
            None => return Ok(ReadRecordStatus::Filtered { ref_id: -1 }),
        };
        let rname = match fields.next() {
            Some(s) => s,
            None => return Ok(ReadRecordStatus::Filtered { ref_id: -1 }),
        };
        let pos_s = match fields.next() {
            Some(s) => s,
            None => return Ok(ReadRecordStatus::Filtered { ref_id: -1 }),
        };
        let mapq_s = match fields.next() {
            Some(s) => s,
            None => return Ok(ReadRecordStatus::Filtered { ref_id: -1 }),
        };
        let cigar_s = match fields.next() {
            Some(s) => s,
            None => return Ok(ReadRecordStatus::Filtered { ref_id: -1 }),
        };
        let _rnext = fields.next();
        let _pnext = fields.next();
        let _tlen = fields.next();
        let seq_s = match fields.next() {
            Some(s) => s,
            None => return Ok(ReadRecordStatus::Filtered { ref_id: -1 }),
        };
        let qual_s = fields.next().unwrap_or("*");

        let flag: u16 = flag_s.parse().unwrap_or(FLAG_UNMAPPED);
        let ref_id_i32 = if rname == "*" {
            -1
        } else {
            self.header
                .name_to_id
                .get(rname)
                .map(|&id| id as i32)
                .unwrap_or(-1)
        };
        let mapq: u8 = mapq_s.parse().unwrap_or(0);
        let pos_1based: usize = pos_s.parse().unwrap_or(0);

        if ref_id_i32 < 0
            || pos_1based == 0
            || (flag & EXCLUDE_FLAGS) != 0
            || mapq < min_mapq
            || seq_s == "*"
            || seq_s.is_empty()
            || cigar_s == "*"
            || (ref_id_i32 as usize) >= target_mask.len()
            || !target_mask[ref_id_i32 as usize]
        {
            return Ok(ReadRecordStatus::Filtered { ref_id: ref_id_i32 });
        }

        rec.clear();
        rec.ref_id = ref_id_i32 as usize;
        rec.pos = pos_1based - 1;
        rec.mapq = mapq;
        rec.flag = flag;
        rec.qname_hash = hash_qname(qname.as_bytes());

        parse_cigar_str(cigar_s, &mut rec.cigar)?;

        rec.seq.reserve(seq_s.len());
        for &b in seq_s.as_bytes() {
            rec.seq.push(b.to_ascii_uppercase());
        }

        if qual_s != "*" && qual_s.len() == rec.seq.len() {
            rec.has_qual = true;
            rec.qual.reserve(qual_s.len());
            for &b in qual_s.as_bytes() {
                rec.qual.push(b.saturating_sub(33));
            }
        } else {
            rec.has_qual = false;
        }

        Ok(ReadRecordStatus::Record)
    }
}

/// Parses an ASCII SAM CIGAR string into packed BAM CIGAR u32 operations.
pub fn parse_cigar_str(cigar: &str, out: &mut Vec<u32>) -> io::Result<()> {
    let mut num: u32 = 0;
    for &b in cigar.as_bytes() {
        if b.is_ascii_digit() {
            num = num
                .checked_mul(10)
                .and_then(|v| v.checked_add((b - b'0') as u32))
                .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "CIGAR length overflow"))?;
        } else {
            let op = match b {
                b'M' => CIGAR_M,
                b'I' => CIGAR_I,
                b'D' => CIGAR_D,
                b'N' => CIGAR_N,
                b'S' => CIGAR_S,
                b'H' => CIGAR_H,
                b'P' => CIGAR_P,
                b'=' => CIGAR_EQ,
                b'X' => CIGAR_X,
                _ => {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!("unknown CIGAR op '{}'", b as char),
                    ))
                }
            };
            if num == 0 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "zero-length CIGAR op",
                ));
            }
            out.push((num << 4) | (op as u32));
            num = 0;
        }
    }
    Ok(())
}

/// Unified BAM or SAM alignment stream reader.
pub enum AlignSource {
    Bam(BamReader),
    Sam(SamReader),
}

impl AlignSource {
    /// Detects BAM (BGZF/gzip or raw `BAM\x01`) vs plain-text SAM and opens the appropriate reader.
    pub fn open(path: &Path, threads: usize) -> io::Result<Self> {
        let is_gz = is_gzip_file(path)?;
        if is_gz {
            return Ok(AlignSource::Bam(BamReader::open(path, threads)?));
        }
        let mut f = File::open(path)?;
        let mut magic = [0u8; 4];
        let n = f.read(&mut magic)?;
        if n == 4 && &magic == b"BAM\x01" {
            return Ok(AlignSource::Bam(BamReader::open(path, threads)?));
        }
        Ok(AlignSource::Sam(SamReader::open(path)?))
    }

    pub fn is_bam(&self) -> bool {
        matches!(self, AlignSource::Bam(_))
    }

    pub fn header(&self) -> &AlignHeader {
        match self {
            AlignSource::Bam(b) => &b.header,
            AlignSource::Sam(s) => &s.header,
        }
    }

    pub fn read_next(
        &mut self,
        min_mapq: u8,
        target_mask: &[bool],
        rec: &mut AlignRecord,
    ) -> io::Result<ReadRecordStatus> {
        match self {
            AlignSource::Bam(b) => b.read_next(min_mapq, target_mask, rec),
            AlignSource::Sam(s) => s.read_next(min_mapq, target_mask, rec),
        }
    }
}

/// Encodes an ASCII DNA base into its 4-bit BAM nibble value.
pub fn encode_bam_base(b: u8) -> u8 {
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

/// Writes an in-memory BGZF-compressed BAM byte stream from header metadata and records.
pub fn build_bgzf_bam(
    refs: &[(&str, usize)],
    coordinate_sorted: bool,
    records: &[(usize, usize, u16, u8, &str, &[u32], &[u8], Option<&[u8]>)],
) -> io::Result<Vec<u8>> {
    let mut raw = Vec::new();
    raw.extend_from_slice(b"BAM\x01");
    let mut hdr_txt = String::new();
    if coordinate_sorted {
        hdr_txt.push_str("@HD\tVN:1.6\tSO:coordinate\n");
    } else {
        hdr_txt.push_str("@HD\tVN:1.6\tSO:unsorted\n");
    }
    for (name, len) in refs {
        hdr_txt.push_str(&format!("@SQ\tSN:{}\tLN:{}\n", name, len));
    }
    raw.extend_from_slice(&(hdr_txt.len() as u32).to_le_bytes());
    raw.extend_from_slice(hdr_txt.as_bytes());
    raw.extend_from_slice(&(refs.len() as u32).to_le_bytes());
    for (name, len) in refs {
        let lname = (name.len() + 1) as u32;
        raw.extend_from_slice(&lname.to_le_bytes());
        raw.extend_from_slice(name.as_bytes());
        raw.push(0);
        raw.extend_from_slice(&(*len as u32).to_le_bytes());
    }

    for &(ref_id, pos, flag, mapq, qname, cigar, seq, qual_opt) in records {
        let mut rec_buf = Vec::new();
        let l_read_name = (qname.len() + 1) as u8;
        let l_seq = seq.len() as u32;
        let n_cigar = cigar.len() as u16;
        rec_buf.extend_from_slice(&(ref_id as i32).to_le_bytes());
        rec_buf.extend_from_slice(&(pos as i32).to_le_bytes());
        rec_buf.push(l_read_name);
        rec_buf.push(mapq);
        rec_buf.extend_from_slice(&0u16.to_le_bytes()); // bin
        rec_buf.extend_from_slice(&n_cigar.to_le_bytes());
        rec_buf.extend_from_slice(&flag.to_le_bytes());
        rec_buf.extend_from_slice(&l_seq.to_le_bytes());
        rec_buf.extend_from_slice(&(-1i32).to_le_bytes()); // next_refID
        rec_buf.extend_from_slice(&(-1i32).to_le_bytes()); // next_pos
        rec_buf.extend_from_slice(&0i32.to_le_bytes()); // tlen
        rec_buf.extend_from_slice(qname.as_bytes());
        rec_buf.push(0);
        for &c in cigar {
            rec_buf.extend_from_slice(&c.to_le_bytes());
        }
        let mut i = 0usize;
        while i < seq.len() {
            let hi = encode_bam_base(seq[i]);
            let lo = if i + 1 < seq.len() {
                encode_bam_base(seq[i + 1])
            } else {
                0
            };
            rec_buf.push((hi << 4) | lo);
            i += 2;
        }
        if let Some(q) = qual_opt {
            rec_buf.extend_from_slice(q);
        } else {
            rec_buf.resize(rec_buf.len() + seq.len(), 0xFF);
        }
        raw.extend_from_slice(&(rec_buf.len() as u32).to_le_bytes());
        raw.extend_from_slice(&rec_buf);
    }

    crate::zlib::compress_bgzf(&raw)
}
