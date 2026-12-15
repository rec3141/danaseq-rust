//! Unified SAM (plain/gzip) and BGZF BAM alignment reader and BAM test writer.

use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{self, BufRead, BufReader, Read, Write};
use std::path::Path;

use crate::fasta::{normalize_base, reverse_complement, Contig};
use crate::zlib::{BgzfReader, BgzfWriter, GzReader};

pub const FLAG_PAIRED: u16 = 0x1;
pub const FLAG_PROPER_PAIR: u16 = 0x2;
pub const FLAG_UNMAPPED: u16 = 0x4;
pub const FLAG_MATE_UNMAPPED: u16 = 0x8;
pub const FLAG_REVERSE: u16 = 0x10;
pub const FLAG_MATE_REVERSE: u16 = 0x20;
pub const FLAG_READ1: u16 = 0x40;
pub const FLAG_READ2: u16 = 0x80;
pub const FLAG_SECONDARY: u16 = 0x100;
pub const FLAG_QC_FAIL: u16 = 0x200;
pub const FLAG_DUPLICATE: u16 = 0x400;
pub const FLAG_SUPPLEMENTARY: u16 = 0x800;

/// BAM CIGAR operation codes.
pub const CIGAR_M: u8 = 0;
pub const CIGAR_I: u8 = 1;
pub const CIGAR_D: u8 = 2;
pub const CIGAR_N: u8 = 3;
pub const CIGAR_S: u8 = 4;
pub const CIGAR_H: u8 = 5;
pub const CIGAR_P: u8 = 6;
pub const CIGAR_EQ: u8 = 7;
pub const CIGAR_X: u8 = 8;

const BAM_BASE_DECODE: [u8; 16] = [
    b'N', b'A', b'C', b'N', b'G', b'N', b'N', b'N',
    b'T', b'N', b'N', b'N', b'N', b'N', b'N', b'N',
];

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AlignFormat {
    Bam,
    Sam,
}

/// Decoded alignment record shared between BAM and SAM streams.
#[derive(Clone, Debug)]
pub struct Alignment {
    pub qname: String,
    pub qname_hash: u64,
    pub flag: u16,
    pub contig_idx: Option<usize>,
    pub pos: u32,
    pub ref_end: u32,
    pub mapq: u8,
    pub cigar: Vec<u32>,
    pub mate_contig_idx: Option<usize>,
    pub mate_pos: u32,
    pub tlen: i32,
    pub seq: Vec<u8>,
    pub qual: Vec<u8>,
}

impl Alignment {
    #[inline]
    pub fn is_paired(&self) -> bool {
        (self.flag & FLAG_PAIRED) != 0
    }
    #[inline]
    pub fn is_unmapped(&self) -> bool {
        (self.flag & FLAG_UNMAPPED) != 0
    }
    #[inline]
    pub fn is_mate_unmapped(&self) -> bool {
        (self.flag & FLAG_MATE_UNMAPPED) != 0
    }
    #[inline]
    pub fn is_reverse(&self) -> bool {
        (self.flag & FLAG_REVERSE) != 0
    }
    #[inline]
    pub fn is_mate_reverse(&self) -> bool {
        (self.flag & FLAG_MATE_REVERSE) != 0
    }
    #[inline]
    pub fn is_read2(&self) -> bool {
        (self.flag & FLAG_READ2) != 0
    }
    #[inline]
    pub fn is_secondary(&self) -> bool {
        (self.flag & FLAG_SECONDARY) != 0
    }
    #[inline]
    pub fn is_supplementary(&self) -> bool {
        (self.flag & FLAG_SUPPLEMENTARY) != 0
    }
    #[inline]
    pub fn is_qc_or_dup(&self) -> bool {
        (self.flag & (FLAG_QC_FAIL | FLAG_DUPLICATE)) != 0
    }
}

/// Computes a fast 64-bit mixed hash of a read name.
#[inline]
pub fn hash_qname(bytes: &[u8]) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325 ^ (bytes.len() as u64);
    for &b in bytes {
        h ^= b as u64;
        h = h.wrapping_mul(0x0000_0100_0000_01b3);
    }
    // SplitMix64 finalizer for avalanche across high and low bits.
    h ^= h >> 30;
    h = h.wrapping_mul(0xbf58_476d_1ce4_e5b9);
    h ^= h >> 27;
    h = h.wrapping_mul(0x94d0_49bb_1331_11eb);
    h ^= h >> 31;
    h
}

/// Computes reference span consumed by a packed BAM CIGAR slice.
#[inline]
pub fn cigar_ref_len(cigar: &[u32]) -> u32 {
    let mut len = 0u32;
    for &op_val in cigar {
        let op = (op_val & 0xF) as u8;
        let n = op_val >> 4;
        match op {
            CIGAR_M | CIGAR_D | CIGAR_N | CIGAR_EQ | CIGAR_X => len = len.saturating_add(n),
            _ => {}
        }
    }
    len
}

/// Parses an ASCII SAM CIGAR string into packed BAM CIGAR `u32` values.
pub fn parse_cigar_str(s: &str, out: &mut Vec<u32>) {
    out.clear();
    if s == "*" || s.is_empty() {
        return;
    }
    let mut num: u32 = 0;
    for b in s.bytes() {
        if b.is_ascii_digit() {
            num = num.saturating_mul(10).saturating_add((b - b'0') as u32);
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
                _ => CIGAR_M,
            };
            if num > 0 {
                out.push((num << 4) | (op as u32));
            }
            num = 0;
        }
    }
}

/// Detects BAM vs SAM format by inspecting magic bytes and verifying the file is readable.
pub fn detect_format<P: AsRef<Path>>(path: P, explicit: Option<AlignFormat>) -> io::Result<AlignFormat> {
    let mut f = File::open(&path)?;
    if f.metadata()?.is_dir() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("alignment path '{}' is a directory", path.as_ref().display()),
        ));
    }
    if let Some(fmt) = explicit {
        return Ok(fmt);
    }
    let mut magic = [0u8; 4];
    let n = f.read(&mut magic)?;
    if n >= 2 && magic[0] == 31 && magic[1] == 139 {
        // Check if decompressed header starts with "BAM\x01".
        if let Ok(mut bgzf) = BgzfReader::open(&path, 1) {
            let mut bam_magic = [0u8; 4];
            if bgzf.read_exact(&mut bam_magic).is_ok() && &bam_magic == b"BAM\x01" {
                return Ok(AlignFormat::Bam);
            }
        }
        return Ok(AlignFormat::Sam);
    }
    Ok(AlignFormat::Sam)
}

#[inline]
fn read_u32_le<R: Read>(r: &mut R) -> io::Result<u32> {
    let mut b = [0u8; 4];
    r.read_exact(&mut b)?;
    Ok(u32::from_le_bytes(b))
}

/// Compact metadata record extracted during Pass 1 for insert-size filtering.
#[derive(Clone, Copy, Debug)]
pub struct CompactAlnMeta {
    pub aln_idx: u32,
    pub qname_hash: u64,
    pub contig_idx: u32,
    pub pos: u32,
    pub ref_end: u32,
    pub flag: u16,
    pub empty_seq: bool,
    /// Optional alignment score (`AS:i:` tag), or `i32::MIN` when absent.
    pub as_score: i32,
}

/// Reads compact metadata for all mapped non-QC-fail non-dup non-supplementary alignments.
/// Returns `(records, total_mapped_seen, secondary_seen, qnames_needing_seq_cache)`.
pub fn scan_alignment_metadata<P: AsRef<Path>>(
    path: P,
    format: AlignFormat,
    contig_map: &HashMap<String, usize>,
    threads: usize,
) -> io::Result<(Vec<CompactAlnMeta>, u64, u64, HashSet<(u64, bool)>)> {
    match format {
        AlignFormat::Bam => scan_bam_metadata_fast(path, contig_map, threads),
        AlignFormat::Sam => scan_sam_metadata_fast(path, contig_map),
    }
}

/// Scans BAM binary auxiliary data for the `AS` alignment score tag.
#[inline]
fn parse_bam_as_tag(aux: &[u8]) -> i32 {
    let mut p = 0usize;
    while p + 3 <= aux.len() {
        let t0 = aux[p];
        let t1 = aux[p + 1];
        let vtype = aux[p + 2];
        p += 3;
        let is_as = t0 == b'A' && t1 == b'S';
        match vtype {
            b'A' => {
                p += 1;
            }
            b'c' => {
                if p + 1 > aux.len() {
                    break;
                }
                if is_as {
                    return (aux[p] as i8) as i32;
                }
                p += 1;
            }
            b'C' => {
                if p + 1 > aux.len() {
                    break;
                }
                if is_as {
                    return aux[p] as i32;
                }
                p += 1;
            }
            b's' => {
                if p + 2 > aux.len() {
                    break;
                }
                if is_as {
                    return i16::from_le_bytes([aux[p], aux[p + 1]]) as i32;
                }
                p += 2;
            }
            b'S' => {
                if p + 2 > aux.len() {
                    break;
                }
                if is_as {
                    return u16::from_le_bytes([aux[p], aux[p + 1]]) as i32;
                }
                p += 2;
            }
            b'i' => {
                if p + 4 > aux.len() {
                    break;
                }
                if is_as {
                    return i32::from_le_bytes([aux[p], aux[p + 1], aux[p + 2], aux[p + 3]]);
                }
                p += 4;
            }
            b'I' => {
                if p + 4 > aux.len() {
                    break;
                }
                if is_as {
                    return u32::from_le_bytes([aux[p], aux[p + 1], aux[p + 2], aux[p + 3]]) as i32;
                }
                p += 4;
            }
            b'f' => {
                p += 4;
            }
            b'Z' | b'H' => {
                while p < aux.len() && aux[p] != 0 {
                    p += 1;
                }
                p += 1;
            }
            b'B' => {
                if p + 5 > aux.len() {
                    break;
                }
                let sub = aux[p];
                let count =
                    u32::from_le_bytes([aux[p + 1], aux[p + 2], aux[p + 3], aux[p + 4]]) as usize;
                let elem = match sub {
                    b'c' | b'C' => 1,
                    b's' | b'S' => 2,
                    b'i' | b'I' | b'f' => 4,
                    _ => break,
                };
                p += 5 + count.saturating_mul(elem);
            }
            _ => break,
        }
    }
    i32::MIN
}

/// Fast Pass-1 SAM metadata scanner that extracts `AS:i:` without decoding SEQ/QUAL.
fn scan_sam_metadata_fast<P: AsRef<Path>>(
    path: P,
    contig_map: &HashMap<String, usize>,
) -> io::Result<(Vec<CompactAlnMeta>, u64, u64, HashSet<(u64, bool)>)> {
    let gz = GzReader::open(path)?;
    let mut reader = BufReader::with_capacity(262_144, gz);
    let mut line = String::with_capacity(1024);
    let mut cigar_buf: Vec<u32> = Vec::with_capacity(16);
    let mut metas: Vec<CompactAlnMeta> = Vec::new();
    let mut total_mapped = 0u64;
    let mut secondary_seen = 0u64;
    let mut need_seq_cache: HashSet<(u64, bool)> = HashSet::new();
    let mut idx = 0u32;

    loop {
        line.clear();
        let n = reader.read_line(&mut line)?;
        if n == 0 {
            break;
        }
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        if trimmed.is_empty() || trimmed.starts_with('@') {
            continue;
        }
        let mut fields = trimmed.split('\t');
        let Some(qname) = fields.next() else { continue };
        let Some(flag_s) = fields.next() else { continue };
        let Some(rname) = fields.next() else { continue };
        let Some(pos_s) = fields.next() else { continue };
        let Some(_mapq_s) = fields.next() else { continue };
        let Some(cigar_s) = fields.next() else { continue };
        let Some(_rnext) = fields.next() else { continue };
        let Some(_pnext_s) = fields.next() else { continue };
        let Some(_tlen_s) = fields.next() else { continue };
        let Some(seq_s) = fields.next() else { continue };
        let Some(_qual_s) = fields.next() else { continue };

        let flag: u16 = flag_s.parse().unwrap_or(FLAG_UNMAPPED);
        if (flag & (FLAG_UNMAPPED | FLAG_QC_FAIL | FLAG_DUPLICATE | FLAG_SUPPLEMENTARY)) != 0
            || rname == "*"
        {
            continue;
        }
        let Some(&cid) = contig_map.get(rname) else {
            continue;
        };
        let pos = pos_s.parse::<u32>().unwrap_or(0).saturating_sub(1);
        parse_cigar_str(cigar_s, &mut cigar_buf);
        let ref_len = cigar_ref_len(&cigar_buf);
        let qh = hash_qname(qname.as_bytes());
        let mut as_score = i32::MIN;
        for tag in fields {
            if let Some(val) = tag.strip_prefix("AS:i:") {
                if let Ok(v) = val.parse::<i32>() {
                    as_score = v;
                }
                break;
            }
        }

        total_mapped += 1;
        let is_sec = (flag & FLAG_SECONDARY) != 0;
        if is_sec {
            secondary_seen += 1;
        }
        let empty_seq = seq_s == "*" || seq_s.is_empty();
        if empty_seq && is_sec {
            need_seq_cache.insert((qh, (flag & FLAG_READ2) != 0));
        }
        metas.push(CompactAlnMeta {
            aln_idx: idx,
            qname_hash: qh,
            contig_idx: cid as u32,
            pos,
            ref_end: pos.saturating_add(ref_len),
            flag,
            empty_seq,
            as_score,
        });
        idx = idx.wrapping_add(1);
    }

    Ok((metas, total_mapped, secondary_seen, need_seq_cache))
}

/// Fast Pass-1 BAM metadata scanner that skips decoding SEQ and QUAL bytes.
fn scan_bam_metadata_fast<P: AsRef<Path>>(
    path: P,
    contig_map: &HashMap<String, usize>,
    threads: usize,
) -> io::Result<(Vec<CompactAlnMeta>, u64, u64, HashSet<(u64, bool)>)> {
    let mut reader = BgzfReader::open(path, threads)?;
    let mut magic = [0u8; 4];
    reader.read_exact(&mut magic)?;
    if &magic != b"BAM\x01" {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "not a valid BAM file (bad magic)",
        ));
    }
    let l_text = read_u32_le(&mut reader)? as usize;
    if l_text > 0 {
        let mut skip = vec![0u8; l_text];
        reader.read_exact(&mut skip)?;
    }
    let n_ref = read_u32_le(&mut reader)? as usize;
    let mut tid_to_contig: Vec<Option<usize>> = Vec::with_capacity(n_ref);
    for _ in 0..n_ref {
        let l_name = read_u32_le(&mut reader)? as usize;
        let mut name_buf = vec![0u8; l_name];
        reader.read_exact(&mut name_buf)?;
        let _l_ref = read_u32_le(&mut reader)?;
        while name_buf.last() == Some(&0) {
            name_buf.pop();
        }
        let name = String::from_utf8_lossy(&name_buf);
        tid_to_contig.push(contig_map.get(name.as_ref()).copied());
    }

    let mut metas: Vec<CompactAlnMeta> = Vec::new();
    let mut total_mapped = 0u64;
    let mut secondary_seen = 0u64;
    let mut need_seq_cache: HashSet<(u64, bool)> = HashSet::new();
    let mut idx = 0u32;
    let mut rec_buf: Vec<u8> = Vec::with_capacity(4096);

    loop {
        let mut sz_buf = [0u8; 4];
        let mut got = 0usize;
        while got < 4 {
            let n = reader.read(&mut sz_buf[got..])?;
            if n == 0 {
                if got == 0 {
                    return Ok((metas, total_mapped, secondary_seen, need_seq_cache));
                }
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "truncated BAM record length",
                ));
            }
            got += n;
        }
        let block_size = u32::from_le_bytes(sz_buf) as usize;
        if block_size < 32 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "BAM record shorter than 32 bytes",
            ));
        }
        rec_buf.resize(block_size, 0);
        reader.read_exact(&mut rec_buf)?;

        let ref_id = i32::from_le_bytes([rec_buf[0], rec_buf[1], rec_buf[2], rec_buf[3]]);
        let pos = i32::from_le_bytes([rec_buf[4], rec_buf[5], rec_buf[6], rec_buf[7]]);
        let l_read_name = rec_buf[8] as usize;
        let n_cigar_op = u16::from_le_bytes([rec_buf[12], rec_buf[13]]) as usize;
        let flag = u16::from_le_bytes([rec_buf[14], rec_buf[15]]);
        let l_seq = i32::from_le_bytes([rec_buf[16], rec_buf[17], rec_buf[18], rec_buf[19]]);

        if (flag & (FLAG_UNMAPPED | FLAG_QC_FAIL | FLAG_DUPLICATE | FLAG_SUPPLEMENTARY)) != 0
            || ref_id < 0
            || pos < 0
        {
            continue;
        }
        let Some(cid) = tid_to_contig.get(ref_id as usize).copied().flatten() else {
            continue;
        };

        let off = 32usize;
        let cigar_off = off + l_read_name;
        let cigar_end = cigar_off + n_cigar_op * 4;
        if cigar_end > block_size {
            continue;
        }
        let qname_end = if l_read_name > 0 && rec_buf[off + l_read_name - 1] == 0 {
            off + l_read_name - 1
        } else {
            off + l_read_name
        };
        let qh = hash_qname(&rec_buf[off..qname_end]);

        let mut ref_len = 0u32;
        for i in 0..n_cigar_op {
            let p = cigar_off + i * 4;
            let op_val =
                u32::from_le_bytes([rec_buf[p], rec_buf[p + 1], rec_buf[p + 2], rec_buf[p + 3]]);
            let op = (op_val & 0xF) as u8;
            if matches!(op, CIGAR_M | CIGAR_D | CIGAR_N | CIGAR_EQ | CIGAR_X) {
                ref_len = ref_len.saturating_add(op_val >> 4);
            }
        }

        total_mapped += 1;
        let is_sec = (flag & FLAG_SECONDARY) != 0;
        if is_sec {
            secondary_seen += 1;
        }
        let empty_seq = l_seq <= 0;
        if empty_seq && is_sec {
            need_seq_cache.insert((qh, (flag & FLAG_READ2) != 0));
        }
        let seq_len_u = l_seq.max(0) as usize;
        let aux_off = cigar_end + (seq_len_u + 1) / 2 + seq_len_u;
        let as_score = if aux_off < block_size {
            parse_bam_as_tag(&rec_buf[aux_off..block_size])
        } else {
            i32::MIN
        };
        let pos_u = pos as u32;
        metas.push(CompactAlnMeta {
            aln_idx: idx,
            qname_hash: qh,
            contig_idx: cid as u32,
            pos: pos_u,
            ref_end: pos_u.saturating_add(ref_len),
            flag,
            empty_seq,
            as_score,
        });
        idx = idx.wrapping_add(1);
    }
}

#[inline]
fn same_oriented_seq_and_qual(
    prev_rev: bool,
    prev_seq: &[u8],
    prev_qual: &[u8],
    is_rev: bool,
    seq: &[u8],
    qual: &[u8],
) -> bool {
    if prev_rev == is_rev {
        prev_seq == seq && prev_qual == qual
    } else {
        reverse_complement(prev_seq).as_slice() == seq
            && prev_qual.len() == qual.len()
            && prev_qual.iter().rev().eq(qual.iter())
    }
}

/// Collects primary read sequences and qualities for all `(qname_hash, is_read2)` keys in `needed`.
///
/// Keys with multiple distinct forward-oriented primary SEQ or QUAL values (e.g., concatenated
/// single-end R1 and R2 streams lacking 0x40/0x80 mate flags, or duplicate primaries with
/// conflicting base qualities) are excluded so secondary alignments resolve order-independently.
pub fn collect_primary_seq_cache<P: AsRef<Path>>(
    path: P,
    format: AlignFormat,
    contig_map: &HashMap<String, usize>,
    threads: usize,
    needed: &HashSet<(u64, bool)>,
) -> io::Result<HashMap<(u64, bool), (bool, Vec<u8>, Vec<u8>)>> {
    let mut cache: HashMap<(u64, bool), (bool, Vec<u8>, Vec<u8>)> =
        HashMap::with_capacity(needed.len());
    let mut ambiguous: HashSet<(u64, bool)> = HashSet::new();
    if needed.is_empty() {
        return Ok(cache);
    }
    if format == AlignFormat::Bam {
        return collect_primary_seq_cache_bam(path, threads, needed);
    }
    for_each_alignment_raw(path, format, contig_map, threads, true, false, |aln| {
        if aln.is_secondary() || aln.is_supplementary() || aln.seq.is_empty() {
            return;
        }
        let key = (aln.qname_hash, aln.is_read2());
        if !needed.contains(&key) || ambiguous.contains(&key) {
            return;
        }
        if let Some((prev_rev, prev_seq, prev_qual)) = cache.get(&key) {
            if !same_oriented_seq_and_qual(
                *prev_rev,
                prev_seq,
                prev_qual,
                aln.is_reverse(),
                &aln.seq,
                &aln.qual,
            ) {
                cache.remove(&key);
                ambiguous.insert(key);
            }
        } else {
            cache.insert(key, (aln.is_reverse(), aln.seq.clone(), aln.qual.clone()));
        }
    })?;
    if !ambiguous.is_empty() {
        eprintln!(
            "[hyb-asm-rs] warning: skipped secondary SEQ resolution for {} ambiguous read key(s) with multiple distinct primary SEQ/QUAL values (set 0x40/0x80 mate flags when merging R1/R2)",
            ambiguous.len()
        );
    }
    Ok(cache)
}

/// Fast BAM primary-sequence collector that only decodes SEQ/QUAL for reads in `needed`.
fn collect_primary_seq_cache_bam<P: AsRef<Path>>(
    path: P,
    threads: usize,
    needed: &HashSet<(u64, bool)>,
) -> io::Result<HashMap<(u64, bool), (bool, Vec<u8>, Vec<u8>)>> {
    let mut cache: HashMap<(u64, bool), (bool, Vec<u8>, Vec<u8>)> =
        HashMap::with_capacity(needed.len());
    let mut ambiguous: HashSet<(u64, bool)> = HashSet::new();
    let mut reader = BgzfReader::open(path, threads)?;
    let mut magic = [0u8; 4];
    reader.read_exact(&mut magic)?;
    let l_text = read_u32_le(&mut reader)? as usize;
    if l_text > 0 {
        let mut skip = vec![0u8; l_text];
        reader.read_exact(&mut skip)?;
    }
    let n_ref = read_u32_le(&mut reader)? as usize;
    for _ in 0..n_ref {
        let l_name = read_u32_le(&mut reader)? as usize;
        let mut skip = vec![0u8; l_name + 4];
        reader.read_exact(&mut skip)?;
    }

    let mut rec_buf: Vec<u8> = Vec::with_capacity(4096);
    loop {
        let mut sz_buf = [0u8; 4];
        let mut got = 0usize;
        while got < 4 {
            let n = reader.read(&mut sz_buf[got..])?;
            if n == 0 {
                if got != 0 {
                    return Err(io::Error::new(
                        io::ErrorKind::UnexpectedEof,
                        "truncated BAM record length",
                    ));
                }
                if !ambiguous.is_empty() {
                    eprintln!(
                        "[hyb-asm-rs] warning: skipped secondary SEQ resolution for {} ambiguous read key(s) with multiple distinct primary SEQ/QUAL values (set 0x40/0x80 mate flags when merging R1/R2)",
                        ambiguous.len()
                    );
                }
                return Ok(cache);
            }
            got += n;
        }
        let block_size = u32::from_le_bytes(sz_buf) as usize;
        if block_size < 32 {
            continue;
        }
        rec_buf.resize(block_size, 0);
        reader.read_exact(&mut rec_buf)?;

        let flag = u16::from_le_bytes([rec_buf[14], rec_buf[15]]);
        if (flag & (FLAG_SECONDARY | FLAG_SUPPLEMENTARY)) != 0 {
            continue;
        }
        let l_seq = i32::from_le_bytes([rec_buf[16], rec_buf[17], rec_buf[18], rec_buf[19]]) as usize;
        if l_seq == 0 {
            continue;
        }
        let l_read_name = rec_buf[8] as usize;
        let off = 32usize;
        if off + l_read_name > block_size {
            continue;
        }
        let qname_end = if l_read_name > 0 && rec_buf[off + l_read_name - 1] == 0 {
            off + l_read_name - 1
        } else {
            off + l_read_name
        };
        let key = (hash_qname(&rec_buf[off..qname_end]), (flag & FLAG_READ2) != 0);
        if !needed.contains(&key) || ambiguous.contains(&key) {
            continue;
        }

        let n_cigar_op = u16::from_le_bytes([rec_buf[12], rec_buf[13]]) as usize;
        let seq_off = off + l_read_name + n_cigar_op * 4;
        let seq_bytes = (l_seq + 1) / 2;
        if seq_off + seq_bytes + l_seq > block_size {
            continue;
        }
        let mut seq = Vec::with_capacity(l_seq);
        for i in 0..l_seq {
            let byte = rec_buf[seq_off + (i >> 1)];
            let nibble = if (i & 1) == 0 { byte >> 4 } else { byte & 0x0F };
            seq.push(BAM_BASE_DECODE[nibble as usize]);
        }
        let is_rev = (flag & FLAG_REVERSE) != 0;
        let qual_raw = &rec_buf[seq_off + seq_bytes..seq_off + seq_bytes + l_seq];
        let qual_slice: &[u8] = if qual_raw.first().copied() != Some(255) {
            qual_raw
        } else {
            &[]
        };
        if let Some((prev_rev, prev_seq, prev_qual)) = cache.get(&key) {
            if !same_oriented_seq_and_qual(*prev_rev, prev_seq, prev_qual, is_rev, &seq, qual_slice)
            {
                cache.remove(&key);
                ambiguous.insert(key);
            }
            continue;
        }
        cache.insert(key, (is_rev, seq, qual_slice.to_vec()));
    }
}

/// Fills missing SEQ/QUAL on a secondary alignment from the primary read cache.
pub fn resolve_secondary_seq(
    aln: &mut Alignment,
    cache: &HashMap<(u64, bool), (bool, Vec<u8>, Vec<u8>)>,
) -> bool {
    if !aln.seq.is_empty() {
        return true;
    }
    let key = (aln.qname_hash, aln.is_read2());
    let Some((prim_rev, prim_seq, prim_qual)) = cache.get(&key) else {
        return false;
    };
    if *prim_rev == aln.is_reverse() {
        aln.seq.extend_from_slice(prim_seq);
        aln.qual.extend_from_slice(prim_qual);
    } else {
        aln.seq = reverse_complement(prim_seq);
        aln.qual = prim_qual.iter().rev().copied().collect();
    }
    !aln.seq.is_empty()
}

/// Streams alignments from BAM or SAM, invoking `cb` with a reused `Alignment` struct.
pub fn for_each_alignment_raw<P, F>(
    path: P,
    format: AlignFormat,
    contig_map: &HashMap<String, usize>,
    threads: usize,
    include_unmapped: bool,
    keep_qname: bool,
    cb: F,
) -> io::Result<()>
where
    P: AsRef<Path>,
    F: FnMut(&mut Alignment),
{
    match format {
        AlignFormat::Bam => {
            stream_bam(path, contig_map, threads, include_unmapped, keep_qname, cb)
        }
        AlignFormat::Sam => {
            stream_sam(path, contig_map, include_unmapped, keep_qname, cb)
        }
    }
}

fn stream_bam<P, F>(
    path: P,
    contig_map: &HashMap<String, usize>,
    threads: usize,
    include_unmapped: bool,
    keep_qname: bool,
    mut cb: F,
) -> io::Result<()>
where
    P: AsRef<Path>,
    F: FnMut(&mut Alignment),
{
    let mut reader = BgzfReader::open(path, threads)?;
    let mut magic = [0u8; 4];
    reader.read_exact(&mut magic)?;
    if &magic != b"BAM\x01" {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "not a valid BAM file (bad magic)",
        ));
    }
    let l_text = read_u32_le(&mut reader)? as usize;
    if l_text > 0 {
        let mut skip = vec![0u8; l_text];
        reader.read_exact(&mut skip)?;
    }
    let n_ref = read_u32_le(&mut reader)? as usize;
    let mut tid_to_contig: Vec<Option<usize>> = Vec::with_capacity(n_ref);
    for _ in 0..n_ref {
        let l_name = read_u32_le(&mut reader)? as usize;
        let mut name_buf = vec![0u8; l_name];
        reader.read_exact(&mut name_buf)?;
        let _l_ref = read_u32_le(&mut reader)?;
        while name_buf.last() == Some(&0) {
            name_buf.pop();
        }
        let name = String::from_utf8_lossy(&name_buf);
        tid_to_contig.push(contig_map.get(name.as_ref()).copied());
    }

    let mut rec_buf: Vec<u8> = Vec::with_capacity(4096);
    let mut aln = Alignment {
        qname: String::new(),
        qname_hash: 0,
        flag: 0,
        contig_idx: None,
        pos: 0,
        ref_end: 0,
        mapq: 0,
        cigar: Vec::with_capacity(32),
        mate_contig_idx: None,
        mate_pos: 0,
        tlen: 0,
        seq: Vec::with_capacity(256),
        qual: Vec::with_capacity(256),
    };

    loop {
        let mut sz_buf = [0u8; 4];
        let mut got = 0usize;
        while got < 4 {
            let n = reader.read(&mut sz_buf[got..])?;
            if n == 0 {
                if got == 0 {
                    return Ok(());
                }
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "truncated BAM record length",
                ));
            }
            got += n;
        }
        let block_size = u32::from_le_bytes(sz_buf) as usize;
        if block_size < 32 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "BAM record shorter than 32 bytes",
            ));
        }
        rec_buf.resize(block_size, 0);
        reader.read_exact(&mut rec_buf)?;

        let ref_id = i32::from_le_bytes([rec_buf[0], rec_buf[1], rec_buf[2], rec_buf[3]]);
        let pos = i32::from_le_bytes([rec_buf[4], rec_buf[5], rec_buf[6], rec_buf[7]]);
        let l_read_name = rec_buf[8] as usize;
        let mapq = rec_buf[9];
        let n_cigar_op = u16::from_le_bytes([rec_buf[12], rec_buf[13]]) as usize;
        let flag = u16::from_le_bytes([rec_buf[14], rec_buf[15]]);
        let l_seq = i32::from_le_bytes([rec_buf[16], rec_buf[17], rec_buf[18], rec_buf[19]]) as usize;
        let next_ref_id = i32::from_le_bytes([rec_buf[20], rec_buf[21], rec_buf[22], rec_buf[23]]);
        let next_pos = i32::from_le_bytes([rec_buf[24], rec_buf[25], rec_buf[26], rec_buf[27]]);
        let tlen = i32::from_le_bytes([rec_buf[28], rec_buf[29], rec_buf[30], rec_buf[31]]);

        if !include_unmapped && ((flag & FLAG_UNMAPPED) != 0 || ref_id < 0 || pos < 0) {
            continue;
        }

        let contig_idx = if ref_id >= 0 && (ref_id as usize) < tid_to_contig.len() {
            tid_to_contig[ref_id as usize]
        } else {
            None
        };
        let mate_contig_idx = if next_ref_id >= 0 && (next_ref_id as usize) < tid_to_contig.len() {
            tid_to_contig[next_ref_id as usize]
        } else {
            None
        };

        let mut off = 32usize;
        if off + l_read_name > block_size {
            continue;
        }
        let qname_end = if l_read_name > 0 && rec_buf[off + l_read_name - 1] == 0 {
            off + l_read_name - 1
        } else {
            off + l_read_name
        };
        let qname_bytes = &rec_buf[off..qname_end];
        aln.qname_hash = hash_qname(qname_bytes);
        aln.qname.clear();
        if keep_qname {
            aln.qname.push_str(&String::from_utf8_lossy(qname_bytes));
        }
        off += l_read_name;

        let cigar_bytes = n_cigar_op * 4;
        if off + cigar_bytes > block_size {
            continue;
        }
        aln.cigar.clear();
        aln.cigar.reserve(n_cigar_op);
        for i in 0..n_cigar_op {
            let p = off + i * 4;
            let op = u32::from_le_bytes([rec_buf[p], rec_buf[p + 1], rec_buf[p + 2], rec_buf[p + 3]]);
            aln.cigar.push(op);
        }
        off += cigar_bytes;

        let seq_bytes = (l_seq + 1) / 2;
        if off + seq_bytes + l_seq > block_size {
            continue;
        }
        aln.seq.clear();
        aln.seq.reserve(l_seq);
        for i in 0..l_seq {
            let byte = rec_buf[off + (i >> 1)];
            let nibble = if (i & 1) == 0 { byte >> 4 } else { byte & 0x0F };
            aln.seq.push(BAM_BASE_DECODE[nibble as usize]);
        }
        off += seq_bytes;

        aln.qual.clear();
        if l_seq > 0 {
            let qslice = &rec_buf[off..off + l_seq];
            if qslice.first().copied() != Some(255) {
                aln.qual.extend_from_slice(qslice);
            }
        }

        aln.flag = flag;
        aln.contig_idx = contig_idx;
        aln.pos = pos.max(0) as u32;
        aln.ref_end = aln.pos.saturating_add(cigar_ref_len(&aln.cigar));
        aln.mapq = mapq;
        aln.mate_contig_idx = mate_contig_idx;
        aln.mate_pos = next_pos.max(0) as u32;
        aln.tlen = tlen;

        cb(&mut aln);
    }
}

fn stream_sam<P, F>(
    path: P,
    contig_map: &HashMap<String, usize>,
    include_unmapped: bool,
    keep_qname: bool,
    mut cb: F,
) -> io::Result<()>
where
    P: AsRef<Path>,
    F: FnMut(&mut Alignment),
{
    let gz = GzReader::open(path)?;
    let mut reader = BufReader::with_capacity(262_144, gz);
    let mut line = String::with_capacity(1024);
    let mut aln = Alignment {
        qname: String::new(),
        qname_hash: 0,
        flag: 0,
        contig_idx: None,
        pos: 0,
        ref_end: 0,
        mapq: 0,
        cigar: Vec::with_capacity(32),
        mate_contig_idx: None,
        mate_pos: 0,
        tlen: 0,
        seq: Vec::with_capacity(256),
        qual: Vec::with_capacity(256),
    };

    loop {
        line.clear();
        let n = reader.read_line(&mut line)?;
        if n == 0 {
            break;
        }
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        if trimmed.is_empty() || trimmed.starts_with('@') {
            continue;
        }
        let mut fields = trimmed.split('\t');
        let Some(qname) = fields.next() else { continue };
        let Some(flag_s) = fields.next() else { continue };
        let Some(rname) = fields.next() else { continue };
        let Some(pos_s) = fields.next() else { continue };
        let Some(mapq_s) = fields.next() else { continue };
        let Some(cigar_s) = fields.next() else { continue };
        let Some(rnext) = fields.next() else { continue };
        let Some(pnext_s) = fields.next() else { continue };
        let Some(tlen_s) = fields.next() else { continue };
        let Some(seq_s) = fields.next() else { continue };
        let Some(qual_s) = fields.next() else { continue };

        let flag: u16 = flag_s.parse().unwrap_or(FLAG_UNMAPPED);
        if !include_unmapped && ((flag & FLAG_UNMAPPED) != 0 || rname == "*") {
            continue;
        }

        let pos_1based: u32 = pos_s.parse().unwrap_or(0);
        let pos = pos_1based.saturating_sub(1);
        let contig_idx = if rname == "*" {
            None
        } else {
            contig_map.get(rname).copied()
        };
        let mate_contig_idx = if rnext == "*" {
            None
        } else if rnext == "=" {
            contig_idx
        } else {
            contig_map.get(rnext).copied()
        };
        let pnext_1based: u32 = pnext_s.parse().unwrap_or(0);

        aln.qname_hash = hash_qname(qname.as_bytes());
        aln.qname.clear();
        if keep_qname {
            aln.qname.push_str(qname);
        }
        aln.flag = flag;
        aln.contig_idx = contig_idx;
        aln.pos = pos;
        aln.mapq = mapq_s.parse().unwrap_or(0);
        parse_cigar_str(cigar_s, &mut aln.cigar);
        aln.ref_end = pos.saturating_add(cigar_ref_len(&aln.cigar));
        aln.mate_contig_idx = mate_contig_idx;
        aln.mate_pos = pnext_1based.saturating_sub(1);
        aln.tlen = tlen_s.parse().unwrap_or(0);

        aln.seq.clear();
        if seq_s != "*" {
            aln.seq.reserve(seq_s.len());
            for b in seq_s.bytes() {
                aln.seq.push(normalize_base(b));
            }
        }
        aln.qual.clear();
        if qual_s != "*" && qual_s.len() == aln.seq.len() {
            aln.qual.reserve(qual_s.len());
            for b in qual_s.bytes() {
                aln.qual.push(b.saturating_sub(33));
            }
        }

        cb(&mut aln);
    }
    Ok(())
}

/// Encodes an ASCII base to 4-bit BAM seq nibble.
#[inline]
fn base_to_bam_nibble(b: u8) -> u8 {
    match b {
        b'A' | b'a' => 1,
        b'C' | b'c' => 2,
        b'G' | b'g' => 4,
        b'T' | b't' => 8,
        _ => 15,
    }
}

/// Writes a valid BGZF-compressed BAM file from contigs and SAM-equivalent `Alignment` records.
pub fn write_bam<P: AsRef<Path>>(
    path: P,
    contigs: &[Contig],
    records: &[Alignment],
) -> io::Result<()> {
    let file = File::create(path)?;
    let mut w = BgzfWriter::new(file);

    // Header magic and SAM header text.
    w.write_all(b"BAM\x01")?;
    let mut sam_hdr = String::from("@HD\tVN:1.6\tSO:coordinate\n");
    for c in contigs {
        sam_hdr.push_str(&format!("@SQ\tSN:{}\tLN:{}\n", c.name, c.seq.len()));
    }
    w.write_all(&(sam_hdr.len() as u32).to_le_bytes())?;
    w.write_all(sam_hdr.as_bytes())?;

    // Reference dictionary.
    w.write_all(&(contigs.len() as u32).to_le_bytes())?;
    for c in contigs {
        let name_bytes = c.name.as_bytes();
        let l_name = (name_bytes.len() + 1) as u32;
        w.write_all(&l_name.to_le_bytes())?;
        w.write_all(name_bytes)?;
        w.write_all(&[0u8])?;
        w.write_all(&(c.seq.len() as u32).to_le_bytes())?;
    }

    let mut rec = Vec::with_capacity(512);
    for a in records {
        rec.clear();
        let ref_id: i32 = a.contig_idx.map(|i| i as i32).unwrap_or(-1);
        let pos: i32 = if a.is_unmapped() && a.contig_idx.is_none() {
            -1
        } else {
            a.pos as i32
        };
        let next_ref_id: i32 = a.mate_contig_idx.map(|i| i as i32).unwrap_or(-1);
        let next_pos: i32 = if a.mate_contig_idx.is_none() {
            -1
        } else {
            a.mate_pos as i32
        };
        let qbytes = a.qname.as_bytes();
        let l_read_name = (qbytes.len() + 1) as u8;
        let n_cigar_op = a.cigar.len() as u16;
        let l_seq = a.seq.len() as i32;

        rec.extend_from_slice(&ref_id.to_le_bytes());
        rec.extend_from_slice(&pos.to_le_bytes());
        rec.push(l_read_name);
        rec.push(a.mapq);
        rec.extend_from_slice(&0u16.to_le_bytes()); // bin
        rec.extend_from_slice(&n_cigar_op.to_le_bytes());
        rec.extend_from_slice(&a.flag.to_le_bytes());
        rec.extend_from_slice(&l_seq.to_le_bytes());
        rec.extend_from_slice(&next_ref_id.to_le_bytes());
        rec.extend_from_slice(&next_pos.to_le_bytes());
        rec.extend_from_slice(&a.tlen.to_le_bytes());
        rec.extend_from_slice(qbytes);
        rec.push(0);
        for &c in &a.cigar {
            rec.extend_from_slice(&c.to_le_bytes());
        }
        let seq_bytes = (a.seq.len() + 1) / 2;
        for i in 0..seq_bytes {
            let hi = base_to_bam_nibble(a.seq[i * 2]);
            let lo = if i * 2 + 1 < a.seq.len() {
                base_to_bam_nibble(a.seq[i * 2 + 1])
            } else {
                0
            };
            rec.push((hi << 4) | lo);
        }
        if a.qual.len() == a.seq.len() {
            rec.extend_from_slice(&a.qual);
        } else {
            for _ in 0..a.seq.len() {
                rec.push(255);
            }
        }
        w.write_all(&(rec.len() as u32).to_le_bytes())?;
        w.write_all(&rec)?;
    }

    w.finish()
}
