//! Fast streaming FASTA reader supporting plain and `.gz` nucleotide and protein files.

use std::collections::HashSet;
use std::io::{self, BufRead, BufReader};
use std::path::Path;

use crate::zlib::open_maybe_gz;

/// A single FASTA record (uppercase ASCII sequence bytes).
#[derive(Debug, Clone)]
pub struct FastaRecord {
    pub id: String,
    pub seq: Vec<u8>,
}

/// Reads all FASTA records from a plain or gzipped path, optionally filtering by ID set and min length.
pub fn read_fasta(
    path: &Path,
    keep_ids: Option<&HashSet<String>>,
    min_len: usize,
) -> io::Result<Vec<FastaRecord>> {
    let reader = open_maybe_gz(path)?;
    let mut buf = BufReader::with_capacity(256 * 1024, reader);
    let mut records = Vec::new();
    let mut cur_id: Option<String> = None;
    let mut cur_keep = false;
    let mut cur_seq: Vec<u8> = Vec::new();
    let mut line = Vec::with_capacity(1024);

    loop {
        line.clear();
        let n = buf.read_until(b'\n', &mut line)?;
        if n == 0 {
            break;
        }
        // Strip trailing CR/LF
        while matches!(line.last(), Some(b'\n' | b'\r')) {
            line.pop();
        }
        if line.is_empty() {
            continue;
        }
        if line[0] == b'>' {
            if let Some(id) = cur_id.take() {
                if cur_keep && cur_seq.len() >= min_len {
                    records.push(FastaRecord {
                        id,
                        seq: std::mem::take(&mut cur_seq),
                    });
                } else {
                    cur_seq.clear();
                }
            }
            let header = &line[1..];
            let end = header
                .iter()
                .position(|&b| b == b' ' || b == b'\t')
                .unwrap_or(header.len());
            let id = String::from_utf8_lossy(&header[..end]).into_owned();
            cur_keep = match keep_ids {
                Some(set) => set.contains(&id),
                None => true,
            };
            cur_id = Some(id);
            cur_seq.clear();
        } else if cur_keep {
            cur_seq.reserve(line.len());
            for &b in &line {
                if !b.is_ascii_whitespace() {
                    cur_seq.push(b.to_ascii_uppercase());
                }
            }
        }
    }

    if let Some(id) = cur_id.take() {
        if cur_keep && cur_seq.len() >= min_len {
            records.push(FastaRecord { id, seq: cur_seq });
        }
    }

    Ok(records)
}
