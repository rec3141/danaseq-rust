//! Streaming FASTA/FASTQ parser, 4-bit reference packing, and DNA utilities.

use std::io::{self, BufRead};

/// Lookup table mapping ASCII byte to 2-bit DNA code (0=A, 1=C, 2=G, 3=T, 4=other/N).
pub const NT4_TABLE: [u8; 256] = {
    let mut t = [4u8; 256];
    t[b'A' as usize] = 0;
    t[b'a' as usize] = 0;
    t[b'C' as usize] = 1;
    t[b'c' as usize] = 1;
    t[b'G' as usize] = 2;
    t[b'g' as usize] = 2;
    t[b'T' as usize] = 3;
    t[b't' as usize] = 3;
    t[b'U' as usize] = 3;
    t[b'u' as usize] = 3;
    t
};

/// Lookup table mapping ASCII nucleotide to its uppercase complement.
pub const COMP_TABLE: [u8; 256] = {
    let mut t = [b'N'; 256];
    t[b'A' as usize] = b'T';
    t[b'a' as usize] = b'T';
    t[b'C' as usize] = b'G';
    t[b'c' as usize] = b'G';
    t[b'G' as usize] = b'C';
    t[b'g' as usize] = b'C';
    t[b'T' as usize] = b'A';
    t[b't' as usize] = b'A';
    t[b'U' as usize] = b'A';
    t[b'u' as usize] = b'A';
    t
};

/// Uppercase ASCII byte for 4-bit base code (0=A, 1=C, 2=G, 3=T, 4=N).
pub const CODE_TO_ASCII: [u8; 8] = [b'A', b'C', b'G', b'T', b'N', b'N', b'N', b'N'];

/// A single FASTA or FASTQ sequence record.
#[derive(Clone, Debug)]
pub struct SeqRecord {
    pub name: String,
    pub seq: Vec<u8>,
    pub qual: Vec<u8>,
}

/// Computes the reverse complement of a DNA sequence as uppercase ASCII.
pub fn revcomp(seq: &[u8]) -> Vec<u8> {
    let mut rc = Vec::with_capacity(seq.len());
    for &b in seq.iter().rev() {
        rc.push(COMP_TABLE[b as usize]);
    }
    rc
}

/// Normalizes a DNA sequence slice to uppercase ASCII (`A/C/G/T/N`).
pub fn to_upper_dna(seq: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(seq.len());
    for &b in seq {
        out.push(CODE_TO_ASCII[NT4_TABLE[b as usize] as usize]);
    }
    out
}

/// Packs DNA sequence into 4-bit nibbles (2 bases per byte) and appends to `dst`.
/// Returns the base-space starting offset inside the packed stream.
pub fn pack_4bit(seq: &[u8], dst: &mut Vec<u8>, total_bases: &mut u64) -> u64 {
    let start_base = *total_bases;
    let mut base_pos = start_base;
    for &b in seq {
        let code = NT4_TABLE[b as usize];
        if (base_pos & 1) == 0 {
            dst.push(code);
        } else {
            let last = dst.last_mut().unwrap();
            *last |= code << 4;
        }
        base_pos += 1;
    }
    *total_bases = base_pos;
    start_base
}

/// Unpacks a `[start .. start + len)` slice from the 4-bit packed reference buffer
/// into 0..=4 codes (`0=A, 1=C, 2=G, 3=T, 4=N`).
#[inline]
pub fn unpack_4bit_codes(packed: &[u8], base_offset: u64, len: usize, out: &mut Vec<u8>) {
    out.clear();
    out.reserve(len);
    let mut pos = base_offset;
    let end = base_offset + len as u64;
    while pos < end {
        let byte = packed[(pos >> 1) as usize];
        let code = if (pos & 1) == 0 { byte & 0x0f } else { byte >> 4 };
        out.push(code);
        pos += 1;
    }
}

/// Reads a single 4-bit base code at `base_offset`.
#[inline(always)]
pub fn get_4bit_code(packed: &[u8], base_offset: u64) -> u8 {
    let byte = packed[(base_offset >> 1) as usize];
    if (base_offset & 1) == 0 {
        byte & 0x0f
    } else {
        byte >> 4
    }
}

/// Streaming FASTA / FASTQ reader supporting multi-line FASTA and standard 4-line FASTQ.
pub struct SeqReader<R: BufRead> {
    reader: R,
    line_buf: Vec<u8>,
    pending_header: Option<Vec<u8>>,
    eof: bool,
}

impl<R: BufRead> SeqReader<R> {
    pub fn new(reader: R) -> Self {
        Self {
            reader,
            line_buf: Vec::with_capacity(4096),
            pending_header: None,
            eof: false,
        }
    }

    fn read_trimmed_line(&mut self) -> io::Result<Option<usize>> {
        self.line_buf.clear();
        let n = self.reader.read_until(b'\n', &mut self.line_buf)?;
        if n == 0 {
            self.eof = true;
            return Ok(None);
        }
        while self.line_buf.last().copied() == Some(b'\n')
            || self.line_buf.last().copied() == Some(b'\r')
        {
            self.line_buf.pop();
        }
        Ok(Some(self.line_buf.len()))
    }

    /// Reads the next sequence record, returning `Ok(None)` at EOF.
    pub fn next_record(&mut self) -> io::Result<Option<SeqRecord>> {
        let header = if let Some(h) = self.pending_header.take() {
            h
        } else {
            loop {
                if self.eof {
                    return Ok(None);
                }
                match self.read_trimmed_line()? {
                    None => return Ok(None),
                    Some(0) => continue,
                    Some(_) => {
                        let first = self.line_buf[0];
                        if first == b'>' || first == b'@' {
                            break self.line_buf.clone();
                        }
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            format!(
                                "malformed FASTA/FASTQ header: expected '@' or '>', got '{}'",
                                first as char
                            ),
                        ));
                    }
                }
            }
        };

        let is_fastq = header[0] == b'@';
        let name = extract_id(&header[1..]);

        if is_fastq {
            let mut seq = Vec::new();
            let mut seq_lines = 0usize;
            // Read sequence line(s) until '+'
            loop {
                match self.read_trimmed_line()? {
                    None => {
                        return Err(io::Error::new(
                            io::ErrorKind::UnexpectedEof,
                            format!("truncated FASTQ record for {}", name),
                        ));
                    }
                    Some(_) => {
                        if !self.line_buf.is_empty() && self.line_buf[0] == b'+' {
                            break;
                        }
                        seq.extend_from_slice(&self.line_buf);
                        seq_lines += 1;
                    }
                }
            }
            // Read first quality line (a valid quality line may begin with '@').
            let mut qual = Vec::with_capacity(seq.len());
            match self.read_trimmed_line()? {
                None => {
                    return Err(io::Error::new(
                        io::ErrorKind::UnexpectedEof,
                        format!("truncated FASTQ record for {} (missing quality)", name),
                    ));
                }
                Some(_) => qual.extend_from_slice(&self.line_buf),
            }
            // Allow wrapped multi-line quality only when sequence was also multi-line wrapped.
            if seq_lines > 1 {
                while qual.len() < seq.len() {
                    match self.read_trimmed_line()? {
                        None => {
                            return Err(io::Error::new(
                                io::ErrorKind::UnexpectedEof,
                                format!(
                                    "truncated FASTQ quality shorter than sequence for {} (seq={}, qual={})",
                                    name,
                                    seq.len(),
                                    qual.len()
                                ),
                            ));
                        }
                        Some(_) => qual.extend_from_slice(&self.line_buf),
                    }
                }
            }
            if qual.len() != seq.len() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "FASTQ quality length ({}) does not match sequence length ({}) for {}",
                        qual.len(),
                        seq.len(),
                        name
                    ),
                ));
            }
            Ok(Some(SeqRecord { name, seq, qual }))
        } else {
            let mut seq = Vec::new();
            loop {
                match self.read_trimmed_line()? {
                    None => break,
                    Some(0) => continue,
                    Some(_) => {
                        if self.line_buf[0] == b'>' || self.line_buf[0] == b'@' {
                            self.pending_header = Some(self.line_buf.clone());
                            break;
                        }
                        seq.extend_from_slice(&self.line_buf);
                    }
                }
            }
            Ok(Some(SeqRecord {
                name,
                seq,
                qual: Vec::new(),
            }))
        }
    }

    /// Reads a batch of sequence records bounded by `max_records` and `max_bases`.
    pub fn read_batch(
        &mut self,
        max_records: usize,
        max_bases: usize,
    ) -> io::Result<Vec<SeqRecord>> {
        let mut batch = Vec::new();
        let mut total_bp = 0usize;
        while batch.len() < max_records && (batch.is_empty() || total_bp < max_bases) {
            match self.next_record()? {
                Some(rec) => {
                    total_bp += rec.seq.len();
                    batch.push(rec);
                }
                None => break,
            }
        }
        Ok(batch)
    }
}

fn extract_id(header_rest: &[u8]) -> String {
    let end = header_rest
        .iter()
        .position(|&b| b == b' ' || b == b'\t')
        .unwrap_or(header_rest.len());
    String::from_utf8_lossy(&header_rest[..end]).into_owned()
}
