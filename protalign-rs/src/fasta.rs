//! Protein FASTA reader supporting plain and `.gz` files.

use std::io::{self, BufRead, BufReader};
use std::path::Path;

use crate::blosum::encode_aa;
use crate::zlib::open_maybe_gzip;

/// A single parsed protein record.
#[derive(Debug, Clone)]
pub struct ProteinRecord {
    /// First whitespace-delimited token after `>`.
    pub id: String,
    /// Full header text after `>` (matching DIAMOND/BLAST `stitle`).
    pub title: String,
    /// Encoded BLOSUM62 amino-acid indices (`0..24`), trailing `*` removed.
    pub seq: Vec<u8>,
}

/// Reads all protein records from a FASTA or gzipped FASTA file.
pub fn read_fasta_file(path: &Path) -> io::Result<Vec<ProteinRecord>> {
    let reader = open_maybe_gzip(path)?;
    read_fasta_reader(BufReader::with_capacity(256 * 1024, reader))
}

/// Reads all protein records from any `BufRead` stream.
pub fn read_fasta_reader<R: BufRead>(mut reader: R) -> io::Result<Vec<ProteinRecord>> {
    let mut records = Vec::new();
    let mut line = Vec::with_capacity(256);
    let mut cur_id = String::new();
    let mut cur_title = String::new();
    let mut cur_seq: Vec<u8> = Vec::new();
    let mut in_record = false;

    loop {
        line.clear();
        let n = reader.read_until(b'\n', &mut line)?;
        if n == 0 {
            break;
        }
        // Trim trailing CR/LF
        while matches!(line.last(), Some(b'\n' | b'\r')) {
            line.pop();
        }
        if line.is_empty() {
            continue;
        }
        if line[0] == b'>' {
            if in_record {
                trim_trailing_stop(&mut cur_seq);
                if !cur_seq.is_empty() {
                    records.push(ProteinRecord {
                        id: std::mem::take(&mut cur_id),
                        title: std::mem::take(&mut cur_title),
                        seq: std::mem::take(&mut cur_seq),
                    });
                } else {
                    cur_id.clear();
                    cur_title.clear();
                }
            }
            let raw_hdr = trim_ascii_whitespace(&line[1..]);
            let (raw_id, _) = split_header_bytes(raw_hdr);
            if raw_id.is_empty() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "FASTA record has empty sequence identifier",
                ));
            }
            cur_id = String::from_utf8_lossy(raw_id).into_owned();
            cur_title = sanitize_tabular_field(&String::from_utf8_lossy(raw_hdr));
            cur_seq.clear();
            in_record = true;
        } else if in_record {
            for &b in &line {
                if !b.is_ascii_whitespace() {
                    cur_seq.push(encode_aa(b));
                }
            }
        }
    }

    if in_record {
        trim_trailing_stop(&mut cur_seq);
        if !cur_seq.is_empty() {
            records.push(ProteinRecord {
                id: cur_id,
                title: cur_title,
                seq: cur_seq,
            });
        }
    }

    Ok(records)
}

#[inline]
fn trim_trailing_stop(seq: &mut Vec<u8>) {
    while seq.last() == Some(&23) {
        seq.pop();
    }
}

#[inline]
fn trim_ascii_whitespace(mut s: &[u8]) -> &[u8] {
    while let Some(&first) = s.first() {
        if first.is_ascii_whitespace() {
            s = &s[1..];
        } else {
            break;
        }
    }
    while let Some(&last) = s.last() {
        if last.is_ascii_whitespace() {
            s = &s[..s.len() - 1];
        } else {
            break;
        }
    }
    s
}

#[inline]
fn split_header_bytes(hdr: &[u8]) -> (&[u8], &[u8]) {
    match hdr.iter().position(|b| b.is_ascii_whitespace()) {
        Some(pos) => (&hdr[..pos], &hdr[pos..]),
        None => (hdr, b""),
    }
}

/// Replaces tabular field/record delimiters (`\t`, `\r`, `\n`) with single spaces.
pub fn sanitize_tabular_field(s: &str) -> String {
    if !s.bytes().any(|b| matches!(b, b'\t' | b'\r' | b'\n')) {
        return s.to_string();
    }
    s.chars()
        .map(|c| match c {
            '\t' | '\r' | '\n' => ' ',
            other => other,
        })
        .collect()
}
