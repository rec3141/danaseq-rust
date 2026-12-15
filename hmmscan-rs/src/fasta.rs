//! Compact FASTA protein sequence reader supporting plain and gzip-compressed `.faa` files.
//! Stores encoded sequences and metadata strings in flat contiguous arenas to minimize RSS.

use std::io::{self, BufRead, BufReader, Read};
use std::path::Path;

use crate::zlib::open_maybe_gzip;

/// Canonical HMMER3 amino acid alphabet: `A C D E F G H I K L M N P Q R S T V W Y`.
/// Index 20 represents unknown / degenerate amino acids (`X`, `B`, `Z`, `J`, `U`, `O`).
pub const ALPH_SIZE: usize = 20;
pub const DEGEN_IDX: u8 = 20;

/// Maps an ASCII byte to `0..20` for canonical amino acids, `20` for degenerate letters,
/// or `255` for ignored characters (whitespace, `*`, `-`, `.`).
#[inline(always)]
pub fn encode_aa(b: u8) -> u8 {
    match b.to_ascii_uppercase() {
        b'A' => 0,
        b'C' => 1,
        b'D' => 2,
        b'E' => 3,
        b'F' => 4,
        b'G' => 5,
        b'H' => 6,
        b'I' => 7,
        b'K' => 8,
        b'L' => 9,
        b'M' => 10,
        b'N' => 11,
        b'P' => 12,
        b'Q' => 13,
        b'R' => 14,
        b'S' => 15,
        b'T' => 16,
        b'V' => 17,
        b'W' => 18,
        b'Y' => 19,
        b'B' | b'Z' | b'J' | b'U' | b'O' | b'X' => DEGEN_IDX,
        _ => 255,
    }
}

/// Compact fixed-size metadata entry indexing into `ProteinDb`'s contiguous string and sequence arenas.
#[derive(Debug, Clone, Copy)]
pub struct ProteinMeta {
    pub id_off: u32,
    pub id_len: u32,
    pub desc_off: u32,
    pub desc_len: u32,
    pub seq_off: usize,
    pub seq_len: usize,
}

/// Memory-compact collection of target protein sequences.
#[derive(Debug, Clone)]
pub struct ProteinDb {
    pub records: Vec<ProteinMeta>,
    pub text_arena: String,
    pub seq_data: Vec<u8>,
}

impl ProteinDb {
    #[inline]
    pub fn len(&self) -> usize {
        self.records.len()
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.records.is_empty()
    }

    #[inline]
    pub fn total_residues(&self) -> usize {
        self.seq_data.len()
    }

    #[inline]
    pub fn seq(&self, idx: usize) -> &[u8] {
        let m = &self.records[idx];
        &self.seq_data[m.seq_off..m.seq_off + m.seq_len]
    }

    #[inline]
    pub fn id(&self, idx: usize) -> &str {
        let m = &self.records[idx];
        let s = m.id_off as usize;
        &self.text_arena[s..s + m.id_len as usize]
    }

    #[inline]
    pub fn desc(&self, idx: usize) -> &str {
        let m = &self.records[idx];
        let s = m.desc_off as usize;
        &self.text_arena[s..s + m.desc_len as usize]
    }

    /// Reads proteins from a `.faa` or `.faa.gz` file on disk.
    pub fn from_path(path: &Path) -> io::Result<Self> {
        let reader = open_maybe_gzip(path)?;
        Self::from_reader(reader)
    }

    /// Reads proteins from any `Read` stream.
    pub fn from_reader<R: Read>(reader: R) -> io::Result<Self> {
        let mut br = BufReader::with_capacity(256 * 1024, reader);
        let mut records = Vec::new();
        let mut text_arena = String::new();
        let mut seq_data = Vec::new();
        let mut line = Vec::with_capacity(256);

        let mut cur_id_off: u32 = 0;
        let mut cur_id_len: u32 = 0;
        let mut cur_desc_off: u32 = 0;
        let mut cur_desc_len: u32 = 0;
        let mut cur_seq_off: usize = 0;
        let mut has_rec = false;

        loop {
            line.clear();
            let n = br.read_until(b'\n', &mut line)?;
            if n == 0 {
                break;
            }
            let trimmed = trim_ascii_end(&line);
            if trimmed.is_empty() {
                continue;
            }
            if trimmed[0] == b'>' {
                if has_rec {
                    let seq_len = seq_data.len() - cur_seq_off;
                    if seq_len > 0 {
                        records.push(ProteinMeta {
                            id_off: cur_id_off,
                            id_len: cur_id_len,
                            desc_off: cur_desc_off,
                            desc_len: cur_desc_len,
                            seq_off: cur_seq_off,
                            seq_len,
                        });
                    }
                }
                let raw_hdr = trim_ascii_start(&trimmed[1..]);
                let (raw_id, raw_desc) = split_header_bytes(raw_hdr);
                if raw_id.is_empty() {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "FASTA record has empty sequence identifier",
                    ));
                }
                let id = String::from_utf8_lossy(raw_id);
                let desc = String::from_utf8_lossy(raw_desc);
                cur_id_off = text_arena.len() as u32;
                cur_id_len = id.len() as u32;
                text_arena.push_str(&id);
                cur_desc_off = text_arena.len() as u32;
                cur_desc_len = desc.len() as u32;
                text_arena.push_str(&desc);
                cur_seq_off = seq_data.len();
                has_rec = true;
            } else if has_rec {
                for &b in trimmed {
                    let c = encode_aa(b);
                    if c != 255 {
                        seq_data.push(c);
                    }
                }
            }
        }

        if has_rec {
            let seq_len = seq_data.len() - cur_seq_off;
            if seq_len > 0 {
                records.push(ProteinMeta {
                    id_off: cur_id_off,
                    id_len: cur_id_len,
                    desc_off: cur_desc_off,
                    desc_len: cur_desc_len,
                    seq_off: cur_seq_off,
                    seq_len,
                });
            }
        }

        records.shrink_to_fit();
        text_arena.shrink_to_fit();
        seq_data.shrink_to_fit();

        Ok(Self {
            records,
            text_arena,
            seq_data,
        })
    }
}

#[inline]
fn trim_ascii_end(mut s: &[u8]) -> &[u8] {
    while let Some(&last) = s.last() {
        if last == b'\n' || last == b'\r' || last == b' ' || last == b'\t' {
            s = &s[..s.len() - 1];
        } else {
            break;
        }
    }
    s
}

#[inline]
fn trim_ascii_start(mut s: &[u8]) -> &[u8] {
    while let Some(&first) = s.first() {
        if first.is_ascii_whitespace() {
            s = &s[1..];
        } else {
            break;
        }
    }
    s
}

#[inline]
fn split_header_bytes(hdr: &[u8]) -> (&[u8], &[u8]) {
    match hdr.iter().position(|b| b.is_ascii_whitespace()) {
        Some(pos) => (&hdr[..pos], trim_ascii_start(&hdr[pos..])),
        None => (hdr, b""),
    }
}
