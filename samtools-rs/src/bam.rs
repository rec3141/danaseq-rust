use std::collections::HashMap;
use std::io::{self, Read, Write};

use crate::bgzf::BgzfReader;

pub const BAM_MAGIC: &[u8; 4] = b"BAM\x01";

pub const BAM_FPAIRED: u16 = 0x1;
pub const BAM_FPROPER_PAIR: u16 = 0x2;
pub const BAM_FUNMAP: u16 = 0x4;
pub const BAM_FMUNMAP: u16 = 0x8;
pub const BAM_FREVERSE: u16 = 0x10;
pub const BAM_FMREVERSE: u16 = 0x20;
pub const BAM_FREAD1: u16 = 0x40;
pub const BAM_FREAD2: u16 = 0x80;
pub const BAM_FSECONDARY: u16 = 0x100;
pub const BAM_FQCFAIL: u16 = 0x200;
pub const BAM_FDUP: u16 = 0x400;
pub const BAM_FSUPPLEMENTARY: u16 = 0x800;

pub const CIGAR_OPS: [u8; 9] = *b"MIDNSHP=X";
pub const SEQ_NT16_STR: [u8; 16] = *b"=ACMGRSVTWYHKDBN";

/// Maps ASCII base characters to 4-bit BAM sequence codes (`=ACMGRSVTWYHKDBN`).
pub const fn make_nt16_table() -> [u8; 256] {
    let mut t = [15u8; 256];
    t[b'=' as usize] = 0;
    t[b'A' as usize] = 1;
    t[b'a' as usize] = 1;
    t[b'C' as usize] = 2;
    t[b'c' as usize] = 2;
    t[b'M' as usize] = 3;
    t[b'm' as usize] = 3;
    t[b'G' as usize] = 4;
    t[b'g' as usize] = 4;
    t[b'R' as usize] = 5;
    t[b'r' as usize] = 5;
    t[b'S' as usize] = 6;
    t[b's' as usize] = 6;
    t[b'V' as usize] = 7;
    t[b'v' as usize] = 7;
    t[b'T' as usize] = 8;
    t[b't' as usize] = 8;
    t[b'W' as usize] = 9;
    t[b'w' as usize] = 9;
    t[b'Y' as usize] = 10;
    t[b'y' as usize] = 10;
    t[b'H' as usize] = 11;
    t[b'h' as usize] = 11;
    t[b'K' as usize] = 12;
    t[b'k' as usize] = 12;
    t[b'D' as usize] = 13;
    t[b'd' as usize] = 13;
    t[b'B' as usize] = 14;
    t[b'b' as usize] = 14;
    t[b'N' as usize] = 15;
    t[b'n' as usize] = 15;
    t
}

pub static NT16_TABLE: [u8; 256] = make_nt16_table();

/// Computes the BAI bin number for a 0-based half-open interval `[beg, end)`.
/// Matches `bam_reg2bin` from SAMv1 Section 5.3.
#[inline]
pub fn reg2bin(beg: i32, end: i32) -> u16 {
    let end = end - 1;
    if (beg >> 14) == (end >> 14) {
        return (((1 << 15) - 1) / 7 + (beg >> 14)) as u16;
    }
    if (beg >> 17) == (end >> 17) {
        return (((1 << 12) - 1) / 7 + (beg >> 17)) as u16;
    }
    if (beg >> 20) == (end >> 20) {
        return (((1 << 9) - 1) / 7 + (beg >> 20)) as u16;
    }
    if (beg >> 23) == (end >> 23) {
        return (((1 << 6) - 1) / 7 + (beg >> 23)) as u16;
    }
    if (beg >> 26) == (end >> 26) {
        return (((1 << 3) - 1) / 7 + (beg >> 26)) as u16;
    }
    0
}

#[derive(Clone, Debug)]
pub struct BamHeader {
    pub text: Vec<u8>,
    pub targets: Vec<(String, u32)>,
}

impl BamHeader {
    pub fn new(text: Vec<u8>, targets: Vec<(String, u32)>) -> Self {
        Self { text, targets }
    }

    /// Appends a SAM `@PG` line to `text`, choosing a unique `ID:` and linking `PP:` to the
    /// previous `@PG` entry when present.
    pub fn append_pg_to_text(text: &mut Vec<u8>, base_id: &str, pn: &str, vn: &str, cl: &str) {
        let mut existing_ids: Vec<String> = Vec::new();
        let mut last_id: Option<String> = None;
        for line in text.split(|&b| b == b'\n') {
            let line = line.strip_suffix(b"\r").unwrap_or(line);
            if let Some(rest) = line.strip_prefix(b"@PG\t") {
                for field in rest.split(|&b| b == b'\t') {
                    if let Some(id_bytes) = field.strip_prefix(b"ID:") {
                        let id = String::from_utf8_lossy(id_bytes).into_owned();
                        last_id = Some(id.clone());
                        existing_ids.push(id);
                        break;
                    }
                }
            }
        }
        let mut pg_id = base_id.to_string();
        let mut suffix = 1usize;
        while existing_ids.iter().any(|id| id == &pg_id) {
            pg_id = format!("{}.{}", base_id, suffix);
            suffix += 1;
        }
        if !text.is_empty() && !text.ends_with(b"\n") {
            text.push(b'\n');
        }
        let mut pg_line = format!("@PG\tID:{}\tPN:{}\tVN:{}", pg_id, pn, vn);
        if let Some(pp) = last_id {
            pg_line.push_str(&format!("\tPP:{}", pp));
        }
        if !cl.is_empty() {
            let safe_cl = cl.replace(['\t', '\r', '\n'], " ");
            pg_line.push_str(&format!("\tCL:{}", safe_cl));
        }
        pg_line.push('\n');
        text.extend_from_slice(pg_line.as_bytes());
    }

    /// Appends a `@PG` record to this header's text section.
    pub fn append_pg(&mut self, base_id: &str, pn: &str, vn: &str, cl: &str) {
        Self::append_pg_to_text(&mut self.text, base_id, pn, vn, cl);
    }

    /// Appends a `@PG` record to a raw binary BAM header without decoding reference entries.
    pub fn append_pg_to_raw_bam_header(
        raw_hdr: &[u8],
        base_id: &str,
        pn: &str,
        vn: &str,
        cl: &str,
    ) -> io::Result<Vec<u8>> {
        if raw_hdr.len() < 8 || &raw_hdr[0..4] != BAM_MAGIC {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid raw BAM header",
            ));
        }
        let l_text = u32::from_le_bytes(raw_hdr[4..8].try_into().unwrap()) as usize;
        if raw_hdr.len() < 8 + l_text {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "truncated raw BAM header text",
            ));
        }
        let mut text = raw_hdr[8..8 + l_text].to_vec();
        while text.last() == Some(&0) {
            text.pop();
        }
        Self::append_pg_to_text(&mut text, base_id, pn, vn, cl);
        let tail = &raw_hdr[8 + l_text..];
        let mut out = Vec::with_capacity(8 + text.len() + tail.len());
        out.extend_from_slice(BAM_MAGIC);
        out.extend_from_slice(&(text.len() as u32).to_le_bytes());
        out.extend_from_slice(&text);
        out.extend_from_slice(tail);
        Ok(out)
    }

    pub fn target_map(&self) -> HashMap<String, i32> {
        let mut m = HashMap::with_capacity(self.targets.len());
        for (i, (name, _)) in self.targets.iter().enumerate() {
            m.insert(name.clone(), i as i32);
        }
        m
    }

    pub fn read_from<R: Read>(r: &mut R) -> io::Result<Self> {
        let mut magic = [0u8; 4];
        r.read_exact(&mut magic)?;
        if &magic != BAM_MAGIC {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid BAM magic (expected BAM\\x01)",
            ));
        }
        let mut buf4 = [0u8; 4];
        r.read_exact(&mut buf4)?;
        let l_text = u32::from_le_bytes(buf4) as usize;
        let mut text = vec![0u8; l_text];
        r.read_exact(&mut text)?;
        // Trim trailing NUL padding if present.
        while text.last() == Some(&0) {
            text.pop();
        }

        r.read_exact(&mut buf4)?;
        let n_ref = u32::from_le_bytes(buf4) as usize;
        let mut targets = Vec::with_capacity(n_ref);
        let mut name_buf = Vec::new();
        for _ in 0..n_ref {
            r.read_exact(&mut buf4)?;
            let l_name = u32::from_le_bytes(buf4) as usize;
            if l_name == 0 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "BAM target with zero l_name",
                ));
            }
            name_buf.resize(l_name, 0);
            r.read_exact(&mut name_buf)?;
            let name_slice = if name_buf.last() == Some(&0) {
                &name_buf[..l_name - 1]
            } else {
                &name_buf[..]
            };
            let name = String::from_utf8_lossy(name_slice).into_owned();
            r.read_exact(&mut buf4)?;
            let l_ref = u32::from_le_bytes(buf4);
            targets.push((name, l_ref));
        }

        Ok(Self { text, targets })
    }

    /// Validates a BAM header on a `BgzfReader` and returns `n_ref` without allocating target strings.
    pub fn skip_bgzf_header_and_count_targets(r: &mut BgzfReader) -> io::Result<usize> {
        let mut magic = [0u8; 4];
        if !r.read_exact_or_eof(&mut magic)? || &magic != BAM_MAGIC {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid BAM magic (expected BAM\\x01)",
            ));
        }
        let l_text = r.read_u32_le()? as usize;
        r.skip_exact(l_text)?;
        let n_ref = r.read_u32_le()? as usize;
        for _ in 0..n_ref {
            let l_name = r.read_u32_le()? as usize;
            if l_name == 0 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "BAM target with zero l_name",
                ));
            }
            r.skip_exact(l_name + 4)?;
        }
        Ok(n_ref)
    }

    /// Validates an uncompressed BAM header on any `Read` and returns `n_ref` without allocating target strings.
    pub fn skip_header_and_count_targets<R: Read>(r: &mut R) -> io::Result<usize> {
        let mut magic = [0u8; 4];
        r.read_exact(&mut magic)?;
        if &magic != BAM_MAGIC {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid BAM magic (expected BAM\\x01)",
            ));
        }
        let mut buf4 = [0u8; 4];
        r.read_exact(&mut buf4)?;
        let l_text = u32::from_le_bytes(buf4) as usize;
        let mut discard = [0u8; 8192];
        let mut rem = l_text;
        while rem > 0 {
            let take = rem.min(discard.len());
            r.read_exact(&mut discard[..take])?;
            rem -= take;
        }
        r.read_exact(&mut buf4)?;
        let n_ref = u32::from_le_bytes(buf4) as usize;
        for _ in 0..n_ref {
            r.read_exact(&mut buf4)?;
            let l_name = u32::from_le_bytes(buf4) as usize;
            if l_name == 0 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "BAM target with zero l_name",
                ));
            }
            let mut left = l_name + 4;
            while left > 0 {
                let take = left.min(discard.len());
                r.read_exact(&mut discard[..take])?;
                left -= take;
            }
        }
        Ok(n_ref)
    }

    /// Reads the raw binary BAM header verbatim from a `BgzfReader` without allocating target strings.
    pub fn read_raw_bgzf_header(r: &mut BgzfReader) -> io::Result<Vec<u8>> {
        let mut magic = [0u8; 4];
        if !r.read_exact_or_eof(&mut magic)? || &magic != BAM_MAGIC {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid BAM magic (expected BAM\\x01)",
            ));
        }
        let l_text = r.read_u32_le()? as usize;
        let mut out = Vec::with_capacity(12 + l_text + 4096);
        out.extend_from_slice(BAM_MAGIC);
        out.extend_from_slice(&(l_text as u32).to_le_bytes());
        let text_start = out.len();
        out.resize(text_start + l_text, 0);
        if l_text > 0 && !r.read_exact_or_eof(&mut out[text_start..])? {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "truncated BAM header text",
            ));
        }
        let n_ref = r.read_u32_le()? as usize;
        out.extend_from_slice(&(n_ref as u32).to_le_bytes());
        // Reserve ~36 bytes per reference to minimize reallocations on large assemblies.
        out.reserve(n_ref.saturating_mul(36));
        for _ in 0..n_ref {
            let l_name = r.read_u32_le()? as usize;
            if l_name == 0 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "BAM target with zero l_name",
                ));
            }
            out.extend_from_slice(&(l_name as u32).to_le_bytes());
            let pos = out.len();
            let entry_tail = l_name + 4;
            out.resize(pos + entry_tail, 0);
            if !r.read_exact_or_eof(&mut out[pos..pos + entry_tail])? {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "truncated BAM target entry",
                ));
            }
        }
        Ok(out)
    }

    pub fn write_bam<W: Write>(&self, w: &mut W) -> io::Result<()> {
        let est_targets: usize = self.targets.iter().map(|(n, _)| n.len() + 9).sum();
        let mut buf = Vec::with_capacity(12 + self.text.len() + est_targets);
        buf.extend_from_slice(BAM_MAGIC);
        buf.extend_from_slice(&(self.text.len() as u32).to_le_bytes());
        buf.extend_from_slice(&self.text);
        buf.extend_from_slice(&(self.targets.len() as u32).to_le_bytes());
        for (name, l_ref) in &self.targets {
            let nb = name.as_bytes();
            let l_name = (nb.len() + 1) as u32;
            buf.extend_from_slice(&l_name.to_le_bytes());
            buf.extend_from_slice(nb);
            buf.push(0u8);
            buf.extend_from_slice(&l_ref.to_le_bytes());
        }
        w.write_all(&buf)
    }

    pub fn write_sam<W: Write>(&self, w: &mut W) -> io::Result<()> {
        if !self.text.is_empty() {
            w.write_all(&self.text)?;
            if *self.text.last().unwrap() != b'\n' {
                w.write_all(b"\n")?;
            }
        } else {
            for (name, l_ref) in &self.targets {
                writeln!(w, "@SQ\tSN:{}\tLN:{}", name, l_ref)?;
            }
        }
        Ok(())
    }

    /// Updates or inserts the `@HD` line's `SO:` tag (e.g. `"coordinate"` or `"queryname"`)
    /// without splitting the entire header text into per-line allocations.
    pub fn set_sort_order(&mut self, so: &str) {
        let bytes = &self.text;
        let mut hd_range: Option<(usize, usize)> = None;
        let mut line_start = 0usize;
        while line_start < bytes.len() {
            let rel_nl = bytes[line_start..].iter().position(|&b| b == b'\n');
            let line_end = match rel_nl {
                Some(off) => line_start + off,
                None => bytes.len(),
            };
            let line = &bytes[line_start..line_end];
            let trimmed = if line.ends_with(b"\r") {
                &line[..line.len() - 1]
            } else {
                line
            };
            if trimmed.starts_with(b"@HD\t") || trimmed == b"@HD" {
                hd_range = Some((line_start, line_end));
                break;
            }
            line_start = if line_end < bytes.len() {
                line_end + 1
            } else {
                bytes.len()
            };
        }

        let mut new_text = Vec::with_capacity(bytes.len() + 32);
        if let Some((hs, he)) = hd_range {
            new_text.extend_from_slice(&bytes[..hs]);
            let line = &bytes[hs..he];
            let trimmed = if line.ends_with(b"\r") {
                &line[..line.len() - 1]
            } else {
                line
            };
            let mut n_fields = 0usize;
            for tok in trimmed.split(|&b| b == b'\t') {
                if tok.starts_with(b"SO:") || tok.starts_with(b"GO:") {
                    continue;
                }
                if n_fields > 0 {
                    new_text.push(b'\t');
                }
                new_text.extend_from_slice(tok);
                n_fields += 1;
            }
            if n_fields <= 1 {
                new_text.extend_from_slice(b"\tVN:1.6");
            }
            new_text.extend_from_slice(b"\tSO:");
            new_text.extend_from_slice(so.as_bytes());
            if he < bytes.len() {
                new_text.extend_from_slice(&bytes[he..]);
            } else {
                new_text.push(b'\n');
            }
        } else {
            new_text.extend_from_slice(b"@HD\tVN:1.6\tSO:");
            new_text.extend_from_slice(so.as_bytes());
            new_text.push(b'\n');
            new_text.extend_from_slice(bytes);
            if !new_text.ends_with(b"\n") {
                new_text.push(b'\n');
            }
        }
        self.text = new_text;
    }

    /// Rewrites only the `@HD` `SO:` field inside a raw binary BAM header without decoding target names.
    pub fn rewrite_raw_sort_order(raw: &[u8], so: &str) -> io::Result<Vec<u8>> {
        if raw.len() < 8 || &raw[..4] != BAM_MAGIC {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid raw BAM header",
            ));
        }
        let l_text = u32::from_le_bytes([raw[4], raw[5], raw[6], raw[7]]) as usize;
        if 8 + l_text > raw.len() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "truncated raw BAM header text",
            ));
        }
        let mut text = raw[8..8 + l_text].to_vec();
        while text.last() == Some(&0) {
            text.pop();
        }
        let mut hdr = BamHeader {
            text,
            targets: Vec::new(),
        };
        hdr.set_sort_order(so);
        let tail = &raw[8 + l_text..];
        let mut out = Vec::with_capacity(8 + hdr.text.len() + tail.len());
        out.extend_from_slice(BAM_MAGIC);
        out.extend_from_slice(&(hdr.text.len() as u32).to_le_bytes());
        out.extend_from_slice(&hdr.text);
        out.extend_from_slice(tail);
        Ok(out)
    }
}

/// Zero-copy view of a single raw BAM alignment record (excluding the leading 4-byte `block_size`).
#[derive(Copy, Clone)]
pub struct BamRecordRef<'a>(pub &'a [u8]);

impl<'a> BamRecordRef<'a> {
    #[inline]
    pub fn new(raw: &'a [u8]) -> io::Result<Self> {
        if raw.len() < 32 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "BAM record shorter than 32-byte core header",
            ));
        }
        Ok(Self(raw))
    }

    #[inline]
    pub fn as_bytes(&self) -> &'a [u8] {
        self.0
    }

    #[inline]
    pub fn ref_id(&self) -> i32 {
        i32::from_le_bytes([self.0[0], self.0[1], self.0[2], self.0[3]])
    }

    #[inline]
    pub fn pos(&self) -> i32 {
        i32::from_le_bytes([self.0[4], self.0[5], self.0[6], self.0[7]])
    }

    #[inline]
    pub fn l_read_name(&self) -> usize {
        self.0[8] as usize
    }

    #[inline]
    pub fn mapq(&self) -> u8 {
        self.0[9]
    }

    #[inline]
    pub fn bin(&self) -> u16 {
        u16::from_le_bytes([self.0[10], self.0[11]])
    }

    #[inline]
    pub fn n_cigar_op(&self) -> usize {
        u16::from_le_bytes([self.0[12], self.0[13]]) as usize
    }

    #[inline]
    pub fn flag(&self) -> u16 {
        u16::from_le_bytes([self.0[14], self.0[15]])
    }

    #[inline]
    pub fn l_seq(&self) -> usize {
        u32::from_le_bytes([self.0[16], self.0[17], self.0[18], self.0[19]]) as usize
    }

    #[inline]
    pub fn next_ref_id(&self) -> i32 {
        i32::from_le_bytes([self.0[20], self.0[21], self.0[22], self.0[23]])
    }

    #[inline]
    pub fn next_pos(&self) -> i32 {
        i32::from_le_bytes([self.0[24], self.0[25], self.0[26], self.0[27]])
    }

    #[inline]
    pub fn tlen(&self) -> i32 {
        i32::from_le_bytes([self.0[28], self.0[29], self.0[30], self.0[31]])
    }

    #[inline]
    pub fn qname_bytes(&self) -> &'a [u8] {
        let l = self.l_read_name();
        let end = (32 + l).min(self.0.len());
        let s = &self.0[32..end];
        if s.last() == Some(&0) {
            &s[..s.len() - 1]
        } else {
            s
        }
    }

    #[inline]
    fn cigar_offset(&self) -> usize {
        32 + self.l_read_name()
    }

    #[inline]
    pub fn cigar_bytes(&self) -> &'a [u8] {
        let start = self.cigar_offset();
        let end = start + self.n_cigar_op() * 4;
        &self.0[start..end.min(self.0.len())]
    }

    #[inline]
    pub fn seq_bytes(&self) -> &'a [u8] {
        let start = self.cigar_offset() + self.n_cigar_op() * 4;
        let len = (self.l_seq() + 1) / 2;
        &self.0[start..(start + len).min(self.0.len())]
    }

    #[inline]
    pub fn qual_bytes(&self) -> &'a [u8] {
        let start = self.cigar_offset() + self.n_cigar_op() * 4 + (self.l_seq() + 1) / 2;
        let len = self.l_seq();
        &self.0[start..(start + len).min(self.0.len())]
    }

    #[inline]
    pub fn aux_bytes(&self) -> &'a [u8] {
        let start =
            self.cigar_offset() + self.n_cigar_op() * 4 + (self.l_seq() + 1) / 2 + self.l_seq();
        if start <= self.0.len() {
            &self.0[start..]
        } else {
            &[]
        }
    }

    /// Checks whether this record uses the SAMv1 long-CIGAR encoding (`CG:B:I`).
    /// Returns `(cg_data_bytes, (tag_start_in_aux, tag_end_in_aux))` if present.
    pub fn find_long_cigar(&self) -> Option<(&'a [u8], (usize, usize))> {
        if self.n_cigar_op() != 2 {
            return None;
        }
        let cb = self.cigar_bytes();
        if cb.len() < 8 {
            return None;
        }
        let op0 = u32::from_le_bytes([cb[0], cb[1], cb[2], cb[3]]);
        let op1 = u32::from_le_bytes([cb[4], cb[5], cb[6], cb[7]]);
        if (op0 & 0xf) != 4 || ((op0 >> 4) as usize) != self.l_seq() || (op1 & 0xf) != 3 {
            return None;
        }
        let aux = self.aux_bytes();
        let mut i = 0;
        while i + 3 <= aux.len() {
            let tag_start = i;
            let k0 = aux[i];
            let k1 = aux[i + 1];
            let vtype = aux[i + 2];
            i += 3;
            let val_len = aux_value_len(vtype, &aux[i..])?;
            let tag_end = i + val_len;
            if k0 == b'C' && k1 == b'G' && vtype == b'B' && val_len >= 5 && aux[i] == b'I' {
                let count = u32::from_le_bytes([aux[i + 1], aux[i + 2], aux[i + 3], aux[i + 4]])
                    as usize;
                let data_start = i + 5;
                let data_end = data_start + count * 4;
                if data_end <= tag_end {
                    return Some((&aux[data_start..data_end], (tag_start, tag_end)));
                }
            }
            i = tag_end;
        }
        None
    }

    /// Returns the raw little-endian `u32` CIGAR bytes, transparently resolving `CG:B:I` if present.
    #[inline]
    pub fn effective_cigar_bytes(&self) -> &'a [u8] {
        if self.n_cigar_op() == 2 {
            if let Some((cg, _)) = self.find_long_cigar() {
                return cg;
            }
        }
        self.cigar_bytes()
    }

    /// Reference length consumed by CIGAR (`M`, `D`, `N`, `=`, `X`).
    #[inline]
    pub fn ref_len(&self) -> i32 {
        let cb = self.effective_cigar_bytes();
        let mut rlen = 0i32;
        for chunk in cb.chunks_exact(4) {
            let v = u32::from_le_bytes([chunk[0], chunk[1], chunk[2], chunk[3]]);
            let op = v & 0xf;
            if op == 0 || op == 2 || op == 3 || op == 7 || op == 8 {
                rlen = rlen.saturating_add((v >> 4) as i32);
            }
        }
        rlen
    }

    /// Query length consumed by CIGAR (`M`, `I`, `S`, `=`, `X`), matching `bam_cigar2qlen`.
    #[inline]
    pub fn query_len_cigar(&self) -> usize {
        let cb = self.effective_cigar_bytes();
        let mut qlen = 0usize;
        for chunk in cb.chunks_exact(4) {
            let v = u32::from_le_bytes([chunk[0], chunk[1], chunk[2], chunk[3]]);
            let op = v & 0xf;
            if op == 0 || op == 1 || op == 4 || op == 7 || op == 8 {
                qlen += (v >> 4) as usize;
            }
        }
        qlen
    }

    /// 0-based exclusive end coordinate on the reference (`pos + max(1, ref_len)`).
    #[inline]
    pub fn end_pos(&self) -> i32 {
        let pos = self.pos();
        if (self.flag() & BAM_FUNMAP) != 0 {
            return pos.saturating_add(1);
        }
        let rlen = self.ref_len();
        if rlen > 0 {
            pos.saturating_add(rlen)
        } else {
            pos.saturating_add(1)
        }
    }

    /// Decodes the 4-bit BAM sequence into ASCII bases in `dst`.
    #[inline]
    pub fn decode_seq_into(&self, dst: &mut Vec<u8>) {
        dst.clear();
        let l_seq = self.l_seq();
        if l_seq == 0 {
            return;
        }
        dst.reserve(l_seq);
        let seq = self.seq_bytes();
        let full_pairs = l_seq / 2;
        for &b in &seq[..full_pairs] {
            dst.push(SEQ_NT16_STR[(b >> 4) as usize]);
            dst.push(SEQ_NT16_STR[(b & 0xf) as usize]);
        }
        if l_seq & 1 == 1 {
            let b = seq[full_pairs];
            dst.push(SEQ_NT16_STR[(b >> 4) as usize]);
        }
    }

    /// Coordinate sort key packed into a single `u64`: `(tid_key << 32) | pos_key`.
    /// Unmapped records (`ref_id < 0`) sort after all mapped contigs.
    #[inline]
    pub fn coord_sort_key(&self) -> u64 {
        let tid = self.ref_id();
        let tid_u = if tid < 0 { u32::MAX } else { tid as u32 };
        let pos_u = (self.pos() as i64 + 1) as u32;
        ((tid_u as u64) << 32) | (pos_u as u64)
    }
}

/// Computes the byte length of a BAM auxiliary field value starting right after the 1-byte `vtype`.
#[inline]
pub fn aux_value_len(vtype: u8, rest: &[u8]) -> Option<usize> {
    match vtype {
        b'A' | b'c' | b'C' => {
            if rest.len() >= 1 {
                Some(1)
            } else {
                None
            }
        }
        b's' | b'S' => {
            if rest.len() >= 2 {
                Some(2)
            } else {
                None
            }
        }
        b'i' | b'I' | b'f' => {
            if rest.len() >= 4 {
                Some(4)
            } else {
                None
            }
        }
        b'Z' | b'H' => rest.iter().position(|&b| b == 0).map(|p| p + 1),
        b'B' => {
            if rest.len() < 5 {
                return None;
            }
            let sub = rest[0];
            let elem_sz = match sub {
                b'c' | b'C' => 1usize,
                b's' | b'S' => 2usize,
                b'i' | b'I' | b'f' => 4usize,
                _ => return None,
            };
            let count = u32::from_le_bytes([rest[1], rest[2], rest[3], rest[4]]) as usize;
            let total = 5 + count.checked_mul(elem_sz)?;
            if rest.len() >= total {
                Some(total)
            } else {
                None
            }
        }
        _ => None,
    }
}

/// Writes a raw BAM alignment record (prefixing with its 4-byte little-endian `block_size`).
#[inline]
pub fn write_raw_bam_record<W: Write>(w: &mut W, raw_rec: &[u8]) -> io::Result<()> {
    w.write_all(&(raw_rec.len() as u32).to_le_bytes())?;
    w.write_all(raw_rec)
}

/// Natural numeric-aware string comparison matching samtools `strnum_cmp` (`sort -n`).
pub fn strnum_cmp(a: &[u8], b: &[u8]) -> std::cmp::Ordering {
    let mut i = 0;
    let mut j = 0;
    while i < a.len() && j < b.len() {
        if a[i].is_ascii_digit() && b[j].is_ascii_digit() {
            // Skip leading zeros while tracking start of digits.
            let mut ai = i;
            let mut bj = j;
            while ai < a.len() && a[ai] == b'0' {
                ai += 1;
            }
            while bj < b.len() && b[bj] == b'0' {
                bj += 1;
            }
            let mut a_end = ai;
            while a_end < a.len() && a[a_end].is_ascii_digit() {
                a_end += 1;
            }
            let mut b_end = bj;
            while b_end < b.len() && b[b_end].is_ascii_digit() {
                b_end += 1;
            }
            let a_sig = a_end - ai;
            let b_sig = b_end - bj;
            if a_sig != b_sig {
                return a_sig.cmp(&b_sig);
            }
            let ord = a[ai..a_end].cmp(&b[bj..b_end]);
            if ord != std::cmp::Ordering::Equal {
                return ord;
            }
            // Equal numeric values: samtools breaks ties by comparing full digit run length or advancing.
            i = a_end;
            j = b_end;
        } else {
            if a[i] != b[j] {
                return a[i].cmp(&b[j]);
            }
            i += 1;
            j += 1;
        }
    }
    a.len().cmp(&b.len())
}
