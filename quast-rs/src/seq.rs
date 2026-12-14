//! Fast FASTA reader and compact 2-bit / 4-bit DNA encoding utilities.

use std::io::{self, BufRead};
use std::path::Path;

use crate::gz::open_buf_read;

/// Maps ASCII bytes to 2-bit nucleotides (`A=0, C=1, G=2, T/U=3`, anything else = `4`).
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

/// Complement of a 4-bit nucleotide (`A=0, C=1, G=2, T=3, N=4`).
#[inline(always)]
pub fn comp_nt4(c: u8) -> u8 {
    if c < 4 {
        3 ^ c
    } else {
        4
    }
}

/// A parsed FASTA record.
#[derive(Clone, Debug)]
pub struct FastaRecord {
    pub name: String,
    pub desc: String,
    pub seq: Vec<u8>,
}

/// Streaming FASTA parser supporting multi-line sequences and CRLF endings.
pub struct FastaReader<R: BufRead> {
    reader: R,
    line_buf: Vec<u8>,
    pending_header: Option<(String, String)>,
    eof: bool,
}

impl<R: BufRead> FastaReader<R> {
    pub fn new(reader: R) -> Self {
        Self {
            reader,
            line_buf: Vec::with_capacity(16 * 1024),
            pending_header: None,
            eof: false,
        }
    }

    pub fn next_record(&mut self) -> io::Result<Option<FastaRecord>> {
        let mut rec = FastaRecord {
            name: String::new(),
            desc: String::new(),
            seq: Vec::new(),
        };
        if self.next_record_into(&mut rec)? {
            Ok(Some(rec))
        } else {
            Ok(None)
        }
    }

    /// Reads the next FASTA record reusing `out`'s allocations for zero-churn streaming.
    pub fn next_record_into(&mut self, out: &mut FastaRecord) -> io::Result<bool> {
        if self.eof && self.pending_header.is_none() {
            return Ok(false);
        }

        let (name, desc) = match self.pending_header.take() {
            Some(h) => h,
            None => loop {
                self.line_buf.clear();
                let n = self.reader.read_until(b'\n', &mut self.line_buf)?;
                if n == 0 {
                    self.eof = true;
                    return Ok(false);
                }
                let trimmed = trim_line(&self.line_buf);
                if trimmed.is_empty() {
                    continue;
                }
                if trimmed[0] == b'>' {
                    break parse_header(&trimmed[1..]);
                }
            },
        };

        out.name = name;
        out.desc = desc;
        out.seq.clear();
        loop {
            self.line_buf.clear();
            let n = self.reader.read_until(b'\n', &mut self.line_buf)?;
            if n == 0 {
                self.eof = true;
                break;
            }
            let trimmed = trim_line(&self.line_buf);
            if trimmed.is_empty() {
                continue;
            }
            if trimmed[0] == b'>' {
                self.pending_header = Some(parse_header(&trimmed[1..]));
                break;
            }
            out.seq.extend_from_slice(trimmed);
        }

        Ok(true)
    }
}

#[inline]
fn trim_line(mut s: &[u8]) -> &[u8] {
    while let Some(&b) = s.last() {
        if b == b'\n' || b == b'\r' || b == b' ' || b == b'\t' {
            s = &s[..s.len() - 1];
        } else {
            break;
        }
    }
    while let Some(&b) = s.first() {
        if b == b' ' || b == b'\t' {
            s = &s[1..];
        } else {
            break;
        }
    }
    s
}

fn parse_header(raw: &[u8]) -> (String, String) {
    let raw = trim_line(raw);
    let mut split_idx = raw.len();
    for (i, &b) in raw.iter().enumerate() {
        if b == b' ' || b == b'\t' {
            split_idx = i;
            break;
        }
    }
    let name = String::from_utf8_lossy(&raw[..split_idx]).into_owned();
    let desc = if split_idx < raw.len() {
        String::from_utf8_lossy(trim_line(&raw[split_idx..])).into_owned()
    } else {
        String::new()
    };
    (name, desc)
}

/// Reads all FASTA records from a plain or gzipped file.
pub fn read_fasta_file<P: AsRef<Path>>(path: P) -> io::Result<Vec<FastaRecord>> {
    let reader = open_buf_read(path)?;
    let mut fr = FastaReader::new(reader);
    let mut recs = Vec::new();
    while let Some(rec) = fr.next_record()? {
        recs.push(rec);
    }
    Ok(recs)
}

/// Packs ASCII DNA bases as 4-bit nibbles (`A=0, C=1, G=2, T=3, N=4`), returning the base offset.
pub fn pack_4bit(seq: &[u8], storage: &mut Vec<u8>, total_bp: &mut u64) -> u64 {
    let start_offset = *total_bp;
    for &b in seq {
        let code = NT4_TABLE[b as usize];
        let idx = *total_bp as usize;
        if idx & 1 == 0 {
            storage.push(code);
        } else {
            let last = storage.len() - 1;
            storage[last] |= code << 4;
        }
        *total_bp += 1;
    }
    start_offset
}

/// Reads a single 4-bit packed base at absolute `offset + pos`.
#[inline(always)]
pub fn get_4bit(storage: &[u8], offset: u64, pos: usize) -> u8 {
    let idx = (offset as usize) + pos;
    let byte = storage[idx >> 1];
    if (idx & 1) == 0 {
        byte & 0x0f
    } else {
        (byte >> 4) & 0x0f
    }
}

/// Extracts a slice of 4-bit bases `[start..end)` from packed reference storage.
pub fn extract_4bit_slice(storage: &[u8], offset: u64, start: usize, end: usize, out: &mut Vec<u8>) {
    out.clear();
    out.reserve(end.saturating_sub(start));
    for p in start..end {
        out.push(get_4bit(storage, offset, p));
    }
}

/// Extracts query slice `[start..end)` as 4-bit bases, reverse-complementing when `strand == 1`.
pub fn extract_query_nt4(seq: &[u8], start: usize, end: usize, strand: u8, out: &mut Vec<u8>) {
    out.clear();
    out.reserve(end.saturating_sub(start));
    if strand == 0 {
        for &b in &seq[start..end] {
            out.push(NT4_TABLE[b as usize]);
        }
    } else {
        for &b in seq[start..end].iter().rev() {
            out.push(comp_nt4(NT4_TABLE[b as usize]));
        }
    }
}

/// Derives a clean genome/assembly label from a file path by stripping `.gz` and FASTA extensions.
pub fn stem_label(path: &Path) -> String {
    let fname = path
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("assembly");
    let stripped = fname
        .strip_suffix(".gz")
        .or_else(|| fname.strip_suffix(".GZ"))
        .unwrap_or(fname);
    for ext in &[".fasta", ".fna", ".fa", ".fas", ".FASTA", ".FNA", ".FA"] {
        if let Some(base) = stripped.strip_suffix(ext) {
            if !base.is_empty() {
                return base.to_string();
            }
        }
    }
    stripped.to_string()
}
