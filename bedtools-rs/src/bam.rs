//! Pure-Rust BGZF and BAM reader using system `libz` raw DEFLATE.

use std::fs::File;
use std::io::{self, BufReader, Read};
use std::thread;

use crate::io_util::{deflate_raw, zlib_crc32, RawInflater};

/// Reference sequence entry from a BAM header.
#[derive(Debug, Clone)]
pub struct BamRef {
    pub name: String,
    pub len: u64,
}

/// Raw BGZF block prior to inflation.
struct RawBgzfBlock {
    cdata: Vec<u8>,
    crc32_val: u32,
    isize_val: usize,
}

/// Sequential reader over BGZF blocks with optional parallel batch inflation.
pub struct BgzfStream {
    reader: BufReader<File>,
    threads: usize,
    inflated: Vec<Vec<u8>>,
    block_idx: usize,
    byte_idx: usize,
    eof: bool,
}

impl BgzfStream {
    pub fn open(path: &str, threads: usize) -> io::Result<Self> {
        let f = File::open(path)?;
        Ok(Self {
            reader: BufReader::with_capacity(512 * 1024, f),
            threads: threads.max(1),
            inflated: Vec::new(),
            block_idx: 0,
            byte_idx: 0,
            eof: false,
        })
    }

    fn read_one_raw_block(&mut self) -> io::Result<Option<RawBgzfBlock>> {
        let mut hdr = [0u8; 12];
        let mut filled = 0usize;
        while filled < hdr.len() {
            let n = self.reader.read(&mut hdr[filled..])?;
            if n == 0 {
                if filled == 0 {
                    return Ok(None);
                }
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    format!("truncated BGZF header ({filled} of 12 bytes)"),
                ));
            }
            filled += n;
        }
        if hdr[0] != 31 || hdr[1] != 139 || hdr[2] != 8 || (hdr[3] & 4) == 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid BGZF header",
            ));
        }
        let xlen = u16::from_le_bytes([hdr[10], hdr[11]]) as usize;
        let mut extra = vec![0u8; xlen];
        self.reader.read_exact(&mut extra)?;

        // Locate BC subfield inside gzip extra fields.
        let mut bsize_opt = None;
        let mut pos = 0usize;
        while pos + 4 <= xlen {
            let si1 = extra[pos];
            let si2 = extra[pos + 1];
            let slen = u16::from_le_bytes([extra[pos + 2], extra[pos + 3]]) as usize;
            if pos + 4 + slen > xlen {
                break;
            }
            if si1 == b'B' && si2 == b'C' && slen == 2 {
                let bsize = u16::from_le_bytes([extra[pos + 4], extra[pos + 5]]) as usize + 1;
                bsize_opt = Some(bsize);
                break;
            }
            pos += 4 + slen;
        }
        let bsize = bsize_opt.ok_or_else(|| {
            io::Error::new(io::ErrorKind::InvalidData, "missing BGZF BC subfield")
        })?;
        let header_len = 12 + xlen;
        if bsize < header_len + 8 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "corrupt BGZF BSIZE",
            ));
        }
        let cdata_len = bsize - header_len - 8;
        let mut cdata = vec![0u8; cdata_len];
        self.reader.read_exact(&mut cdata)?;
        let mut trailer = [0u8; 8];
        self.reader.read_exact(&mut trailer)?;
        let crc32_val = u32::from_le_bytes([trailer[0], trailer[1], trailer[2], trailer[3]]);
        let isize_val =
            u32::from_le_bytes([trailer[4], trailer[5], trailer[6], trailer[7]]) as usize;
        Ok(Some(RawBgzfBlock {
            cdata,
            crc32_val,
            isize_val,
        }))
    }

    fn refill(&mut self) -> io::Result<bool> {
        if self.eof {
            return Ok(false);
        }
        self.inflated.clear();
        self.block_idx = 0;
        self.byte_idx = 0;

        let batch_target = if self.threads > 1 {
            (self.threads * 64).min(256)
        } else {
            16
        };
        let mut raw_blocks = Vec::with_capacity(batch_target);
        for _ in 0..batch_target {
            match self.read_one_raw_block()? {
                Some(b) => {
                    if b.isize_val > 0 {
                        raw_blocks.push(b);
                    } else {
                        let mut inf = RawInflater::new()?;
                        let mut tmp = Vec::new();
                        inf.inflate_block(&b.cdata, &mut tmp, 0, b.crc32_val)?;
                    }
                }
                None => {
                    self.eof = true;
                    break;
                }
            }
        }
        if raw_blocks.is_empty() {
            return Ok(false);
        }

        let n = raw_blocks.len();
        if self.threads <= 1 || n < 4 {
            let mut inf = RawInflater::new()?;
            self.inflated.reserve(n);
            for b in &raw_blocks {
                let mut out = Vec::new();
                inf.inflate_block(&b.cdata, &mut out, b.isize_val, b.crc32_val)?;
                self.inflated.push(out);
            }
        } else {
            let n_workers = self.threads.min(n);
            let chunk_size = (n + n_workers - 1) / n_workers;
            let mut results: Vec<io::Result<Vec<Vec<u8>>>> = Vec::with_capacity(n_workers);
            thread::scope(|s| {
                let mut handles = Vec::with_capacity(n_workers);
                for chunk in raw_blocks.chunks(chunk_size) {
                    handles.push(s.spawn(move || -> io::Result<Vec<Vec<u8>>> {
                        let mut inf = RawInflater::new()?;
                        let mut out_chunk = Vec::with_capacity(chunk.len());
                        for b in chunk {
                            let mut out = Vec::new();
                            inf.inflate_block(&b.cdata, &mut out, b.isize_val, b.crc32_val)?;
                            out_chunk.push(out);
                        }
                        Ok(out_chunk)
                    }));
                }
                for h in handles {
                    results.push(h.join().unwrap_or_else(|_| {
                        Err(io::Error::new(io::ErrorKind::Other, "BGZF worker panicked"))
                    }));
                }
            });
            self.inflated.reserve(n);
            for r in results {
                self.inflated.extend(r?);
            }
        }
        Ok(!self.inflated.is_empty())
    }

    /// Reads exactly `buf.len()` bytes, returning `Ok(false)` only on clean EOF at byte 0.
    fn read_exact_or_eof(&mut self, buf: &mut [u8]) -> io::Result<bool> {
        let mut filled = 0usize;
        while filled < buf.len() {
            while self.block_idx < self.inflated.len()
                && self.byte_idx >= self.inflated[self.block_idx].len()
            {
                self.block_idx += 1;
                self.byte_idx = 0;
            }
            if self.block_idx >= self.inflated.len() {
                if !self.refill()? {
                    if filled == 0 {
                        return Ok(false);
                    }
                    return Err(io::Error::new(
                        io::ErrorKind::UnexpectedEof,
                        "truncated BAM stream",
                    ));
                }
            }
            let cur = &self.inflated[self.block_idx];
            let avail = cur.len() - self.byte_idx;
            let take = avail.min(buf.len() - filled);
            buf[filled..filled + take].copy_from_slice(&cur[self.byte_idx..self.byte_idx + take]);
            self.byte_idx += take;
            filled += take;
        }
        Ok(true)
    }

    fn read_exact_bytes(&mut self, buf: &mut [u8]) -> io::Result<()> {
        if !self.read_exact_or_eof(buf)? {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "unexpected EOF in BAM stream",
            ));
        }
        Ok(())
    }

    fn read_u32_le(&mut self) -> io::Result<u32> {
        let mut b = [0u8; 4];
        self.read_exact_bytes(&mut b)?;
        Ok(u32::from_le_bytes(b))
    }

    fn skip_bytes(&mut self, mut n: usize) -> io::Result<()> {
        while n > 0 {
            while self.block_idx < self.inflated.len()
                && self.byte_idx >= self.inflated[self.block_idx].len()
            {
                self.block_idx += 1;
                self.byte_idx = 0;
            }
            if self.block_idx >= self.inflated.len() {
                if !self.refill()? {
                    return Err(io::Error::new(
                        io::ErrorKind::UnexpectedEof,
                        "unexpected EOF skipping BAM bytes",
                    ));
                }
            }
            let cur = &self.inflated[self.block_idx];
            let avail = cur.len() - self.byte_idx;
            let take = avail.min(n);
            self.byte_idx += take;
            n -= take;
        }
        Ok(())
    }
}

/// Decoded minimal BAM alignment for interval coverage operations.
#[derive(Debug, Clone)]
pub struct BamAlignment {
    pub ref_id: usize,
    pub start: u64,
    pub end: u64,
    pub flag: u16,
    pub strand: u8,
}

/// Streaming BAM reader exposing header references and aligned coordinate blocks.
pub struct BamReader {
    stream: BgzfStream,
    pub refs: Vec<BamRef>,
    rec_buf: Vec<u8>,
}

impl BamReader {
    pub fn open(path: &str, threads: usize) -> io::Result<Self> {
        let mut stream = BgzfStream::open(path, threads)?;
        let mut magic = [0u8; 4];
        stream.read_exact_bytes(&mut magic)?;
        if &magic != b"BAM\x01" {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "file is not a valid BAM (bad magic)",
            ));
        }
        let l_text = stream.read_u32_le()? as usize;
        stream.skip_bytes(l_text)?;
        let n_ref = stream.read_u32_le()? as usize;
        let mut refs = Vec::with_capacity(n_ref);
        for _ in 0..n_ref {
            let l_name = stream.read_u32_le()? as usize;
            let mut name_buf = vec![0u8; l_name];
            stream.read_exact_bytes(&mut name_buf)?;
            while name_buf.last() == Some(&0) {
                name_buf.pop();
            }
            let name = String::from_utf8_lossy(&name_buf).into_owned();
            let l_ref = stream.read_u32_le()? as u64;
            refs.push(BamRef { name, len: l_ref });
        }
        Ok(Self {
            stream,
            refs,
            rec_buf: Vec::with_capacity(4096),
        })
    }

    /// Reads the next mapped BAM alignment, writing aligned coordinate blocks into `blocks_out`.
    /// `split_on_n` breaks blocks at CIGAR `N`; `split_on_d` breaks blocks at CIGAR `D`.
    /// Returns `Ok(None)` at EOF.
    pub fn next_alignment(
        &mut self,
        split_on_n: bool,
        split_on_d: bool,
        blocks_out: &mut Vec<(u64, u64)>,
    ) -> io::Result<Option<BamAlignment>> {
        let mut len_buf = [0u8; 4];
        loop {
            if !self.stream.read_exact_or_eof(&mut len_buf)? {
                return Ok(None);
            }
            let block_size = u32::from_le_bytes(len_buf) as usize;
            if block_size < 32 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "BAM record smaller than 32 bytes",
                ));
            }
            self.rec_buf.resize(block_size, 0);
            self.stream.read_exact_bytes(&mut self.rec_buf)?;

            let ref_id = i32::from_le_bytes([
                self.rec_buf[0],
                self.rec_buf[1],
                self.rec_buf[2],
                self.rec_buf[3],
            ]);
            let pos = i32::from_le_bytes([
                self.rec_buf[4],
                self.rec_buf[5],
                self.rec_buf[6],
                self.rec_buf[7],
            ]);
            let flag = u16::from_le_bytes([self.rec_buf[14], self.rec_buf[15]]);
            if (flag & 0x4) != 0 || ref_id < 0 || pos < 0 {
                continue;
            }
            let ref_idx = ref_id as usize;
            if ref_idx >= self.refs.len() {
                continue;
            }
            let l_read_name = self.rec_buf[8] as usize;
            let n_cigar_op = u16::from_le_bytes([self.rec_buf[12], self.rec_buf[13]]) as usize;
            let cigar_off = 32 + l_read_name;
            let cigar_end = cigar_off + n_cigar_op * 4;
            if cigar_end > block_size {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "BAM CIGAR extends past record boundary",
                ));
            }

            let start = pos as u64;
            let strand = if (flag & 0x10) != 0 { b'-' } else { b'+' };
            blocks_out.clear();

            // Fast path for single-operation CIGAR (most short-read alignments).
            if n_cigar_op == 1 {
                let w = u32::from_le_bytes([
                    self.rec_buf[cigar_off],
                    self.rec_buf[cigar_off + 1],
                    self.rec_buf[cigar_off + 2],
                    self.rec_buf[cigar_off + 3],
                ]);
                let op = w & 0xf;
                let len = (w >> 4) as u64;
                if matches!(op, 0 | 7 | 8) && len > 0 {
                    let end = start + len;
                    blocks_out.push((start, end));
                    return Ok(Some(BamAlignment {
                        ref_id: ref_idx,
                        start,
                        end,
                        flag,
                        strand,
                    }));
                }
            }

            let cigar_bytes =
                resolve_effective_cigar(&self.rec_buf[..block_size], cigar_off, n_cigar_op);

            if !split_on_n && !split_on_d {
                let mut ref_len = 0u64;
                for chunk in cigar_bytes.chunks_exact(4) {
                    let w = u32::from_le_bytes([chunk[0], chunk[1], chunk[2], chunk[3]]);
                    let op = w & 0xf;
                    if matches!(op, 0 | 2 | 3 | 7 | 8) {
                        ref_len += (w >> 4) as u64;
                    }
                }
                if ref_len == 0 {
                    continue;
                }
                let end = start + ref_len;
                blocks_out.push((start, end));
                return Ok(Some(BamAlignment {
                    ref_id: ref_idx,
                    start,
                    end,
                    flag,
                    strand,
                }));
            } else {
                let mut cur = start;
                let mut blk_start: Option<u64> = None;
                let mut blk_end = start;
                for chunk in cigar_bytes.chunks_exact(4) {
                    let w = u32::from_le_bytes([chunk[0], chunk[1], chunk[2], chunk[3]]);
                    let op = w & 0xf;
                    let len = (w >> 4) as u64;
                    match op {
                        0 | 7 | 8 => {
                            if len > 0 {
                                if blk_start.is_none() {
                                    blk_start = Some(cur);
                                }
                                cur += len;
                                blk_end = cur;
                            }
                        }
                        2 => {
                            if split_on_d {
                                if let Some(bs) = blk_start.take() {
                                    if blk_end > bs {
                                        blocks_out.push((bs, blk_end));
                                    }
                                }
                                cur += len;
                            } else if len > 0 {
                                if blk_start.is_none() {
                                    blk_start = Some(cur);
                                }
                                cur += len;
                                blk_end = cur;
                            }
                        }
                        3 => {
                            if split_on_n {
                                if let Some(bs) = blk_start.take() {
                                    if blk_end > bs {
                                        blocks_out.push((bs, blk_end));
                                    }
                                }
                                cur += len;
                            } else if len > 0 {
                                if blk_start.is_none() {
                                    blk_start = Some(cur);
                                }
                                cur += len;
                                blk_end = cur;
                            }
                        }
                        _ => {}
                    }
                }
                if let Some(bs) = blk_start {
                    if blk_end > bs {
                        blocks_out.push((bs, blk_end));
                    }
                }
                if blocks_out.is_empty() {
                    continue;
                }
                let end = blocks_out.last().unwrap().1;
                return Ok(Some(BamAlignment {
                    ref_id: ref_idx,
                    start: blocks_out[0].0,
                    end,
                    flag,
                    strand,
                }));
            }
        }
    }
}

/// Returns the byte length of a BAM auxiliary field payload starting after `(tag, val_type)`.
fn aux_value_len(vtype: u8, data: &[u8]) -> Option<usize> {
    match vtype {
        b'A' | b'c' | b'C' => (data.len() >= 1).then_some(1),
        b's' | b'S' => (data.len() >= 2).then_some(2),
        b'i' | b'I' | b'f' => (data.len() >= 4).then_some(4),
        b'Z' | b'H' => data.iter().position(|&b| b == 0).map(|p| p + 1),
        b'B' => {
            if data.len() < 5 {
                return None;
            }
            let elem_size = match data[0] {
                b'c' | b'C' => 1usize,
                b's' | b'S' => 2,
                b'i' | b'I' | b'f' => 4,
                _ => return None,
            };
            let count = u32::from_le_bytes([data[1], data[2], data[3], data[4]]) as usize;
            let total = 5usize.checked_add(count.checked_mul(elem_size)?)?;
            (data.len() >= total).then_some(total)
        }
        _ => None,
    }
}

/// Resolves the SAMv1 `CG:B:I` long-CIGAR auxiliary array when the core CIGAR holds
/// the 2-operation `(l_seq)S(ref_len)N` placeholder; otherwise returns the core CIGAR bytes.
fn resolve_effective_cigar<'a>(rec: &'a [u8], cigar_off: usize, n_cigar_op: usize) -> &'a [u8] {
    let cigar_end = cigar_off + n_cigar_op * 4;
    let core = &rec[cigar_off..cigar_end];
    if n_cigar_op != 2 || core.len() < 8 {
        return core;
    }
    let l_seq = u32::from_le_bytes([rec[16], rec[17], rec[18], rec[19]]) as usize;
    let op0 = u32::from_le_bytes([core[0], core[1], core[2], core[3]]);
    let op1 = u32::from_le_bytes([core[4], core[5], core[6], core[7]]);
    if (op0 & 0xf) != 4 || ((op0 >> 4) as usize) != l_seq || (op1 & 0xf) != 3 {
        return core;
    }
    let aux_start = cigar_end + (l_seq + 1) / 2 + l_seq;
    if aux_start >= rec.len() {
        return core;
    }
    let aux = &rec[aux_start..];
    let mut i = 0usize;
    while i + 3 <= aux.len() {
        let k0 = aux[i];
        let k1 = aux[i + 1];
        let vtype = aux[i + 2];
        i += 3;
        let Some(val_len) = aux_value_len(vtype, &aux[i..]) else {
            break;
        };
        if k0 == b'C' && k1 == b'G' && vtype == b'B' && val_len >= 5 && aux[i] == b'I' {
            let count =
                u32::from_le_bytes([aux[i + 1], aux[i + 2], aux[i + 3], aux[i + 4]]) as usize;
            let data_start = i + 5;
            let data_end = data_start + count * 4;
            if data_end <= i + val_len {
                return &aux[data_start..data_end];
            }
        }
        i += val_len;
    }
    core
}

/// Encodes raw bytes into one or more BGZF blocks plus EOF marker (used for unit tests).
pub fn encode_bgzf(raw: &[u8]) -> io::Result<Vec<u8>> {
    let mut out = Vec::new();
    for chunk in raw.chunks(65280) {
        let cdata = deflate_raw(chunk, 1)?;
        let crc = zlib_crc32(chunk);
        let bsize = (18 + cdata.len() + 8 - 1) as u16;
        // Standard 18-byte BGZF header
        out.extend_from_slice(&[
            31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, b'B', b'C', 2, 0,
        ]);
        out.extend_from_slice(&bsize.to_le_bytes());
        out.extend_from_slice(&cdata);
        out.extend_from_slice(&crc.to_le_bytes());
        out.extend_from_slice(&(chunk.len() as u32).to_le_bytes());
    }
    // 28-byte BGZF EOF block
    out.extend_from_slice(&[
        0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43,
        0x02, 0x00, 0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    ]);
    Ok(out)
}

/// Builds a synthetic BGZF-compressed BAM file in memory for unit/integration testing.
/// Each alignment tuple is `(ref_id, pos_0based, flag, cigar_ops_as_len_op_pairs)`.
pub fn build_synthetic_bam(
    refs: &[(&str, u32)],
    aligns: &[(i32, i32, u16, &[(u32, u32)])],
) -> io::Result<Vec<u8>> {
    let mut raw = Vec::new();
    raw.extend_from_slice(b"BAM\x01");
    let hdr_text = b"@HD\tVN:1.6\tSO:coordinate\n";
    raw.extend_from_slice(&(hdr_text.len() as u32).to_le_bytes());
    raw.extend_from_slice(hdr_text);
    raw.extend_from_slice(&(refs.len() as u32).to_le_bytes());
    for (name, len) in refs {
        let l_name = (name.len() + 1) as u32;
        raw.extend_from_slice(&l_name.to_le_bytes());
        raw.extend_from_slice(name.as_bytes());
        raw.push(0);
        raw.extend_from_slice(&len.to_le_bytes());
    }
    for (idx, &(ref_id, pos, flag, cigar)) in aligns.iter().enumerate() {
        let qname = format!("r{idx}\0");
        let n_cigar = cigar.len() as u16;
        let block_size = (32 + qname.len() + cigar.len() * 4) as u32;
        raw.extend_from_slice(&block_size.to_le_bytes());
        raw.extend_from_slice(&ref_id.to_le_bytes());
        raw.extend_from_slice(&pos.to_le_bytes());
        raw.push(qname.len() as u8); // l_read_name
        raw.push(60); // mapq
        raw.extend_from_slice(&4680u16.to_le_bytes()); // bin
        raw.extend_from_slice(&n_cigar.to_le_bytes());
        raw.extend_from_slice(&flag.to_le_bytes());
        raw.extend_from_slice(&0i32.to_le_bytes()); // l_seq
        raw.extend_from_slice(&(-1i32).to_le_bytes()); // next_refID
        raw.extend_from_slice(&(-1i32).to_le_bytes()); // next_pos
        raw.extend_from_slice(&0i32.to_le_bytes()); // tlen
        raw.extend_from_slice(qname.as_bytes());
        for &(len, op) in cigar {
            let w = (len << 4) | (op & 0xf);
            raw.extend_from_slice(&w.to_le_bytes());
        }
    }
    encode_bgzf(&raw)
}
