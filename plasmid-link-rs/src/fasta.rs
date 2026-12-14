//! Fast streaming FASTA/FASTA.gz reader, 2-bit DNA encoding, and DTR circularity detection.

use std::collections::HashSet;
use std::io;
use std::path::Path;

use crate::gzip::open_maybe_gz;

/// Encodes an ASCII DNA base into 2-bit representation (`A=0, C=1, G=2, T=3, other=4`).
#[inline(always)]
pub fn encode_base(b: u8) -> u8 {
    match b {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' | b'U' | b'u' => 3,
        _ => 4,
    }
}

/// Decodes a 2-bit base into uppercase ASCII.
#[inline(always)]
pub fn decode_base(b: u8) -> u8 {
    match b {
        0 => b'A',
        1 => b'C',
        2 => b'G',
        3 => b'T',
        _ => b'N',
    }
}

/// Reverse-complements a 2-bit encoded sequence (`0..3`, preserving `4` as `4`).
pub fn revcomp_2bit(seq: &[u8]) -> Vec<u8> {
    let mut rc = Vec::with_capacity(seq.len());
    for &b in seq.iter().rev() {
        rc.push(if b < 4 { 3 - b } else { 4 });
    }
    rc
}

/// Decodes a 2-bit encoded slice to an ASCII `String`.
pub fn decode_seq(seq: &[u8]) -> String {
    let mut s = String::with_capacity(seq.len());
    for &b in seq {
        s.push(decode_base(b) as char);
    }
    s
}

/// Encodes an ASCII string into 2-bit bytes (`A=0, C=1, G=2, T=3, other=4`).
pub fn encode_seq(s: &[u8]) -> Vec<u8> {
    s.iter().map(|&b| encode_base(b)).collect()
}

/// A loaded contig with 2-bit encoded sequence (`0..=4`).
#[derive(Clone, Debug)]
pub struct Contig {
    pub id: String,
    pub seq: Vec<u8>,
}

impl Contig {
    #[inline]
    pub fn len(&self) -> usize {
        self.seq.len()
    }
}

/// Streams a FASTA or FASTA.gz file and retains contigs matching an optional ID filter
/// and minimum length threshold.
pub fn load_fasta_filtered(
    path: &Path,
    keep_ids: Option<&HashSet<String>>,
    min_len: usize,
) -> io::Result<(Vec<Contig>, usize)> {
    let mut reader = open_maybe_gz(path)?;
    let mut line = Vec::with_capacity(1024);
    let mut contigs = Vec::new();
    let mut total_seen = 0usize;

    let mut cur_id: Option<String> = None;
    let mut cur_keep = false;
    let mut cur_seq: Vec<u8> = Vec::new();

    loop {
        line.clear();
        let n = reader.read_until(b'\n', &mut line)?;
        if n == 0 {
            break;
        }
        while matches!(line.last(), Some(b'\n' | b'\r')) {
            line.pop();
        }
        if line.is_empty() {
            continue;
        }
        if line[0] == b'>' {
            if let Some(id) = cur_id.take() {
                if cur_keep && cur_seq.len() >= min_len {
                    contigs.push(Contig {
                        id,
                        seq: std::mem::take(&mut cur_seq),
                    });
                } else {
                    cur_seq.clear();
                }
            }
            total_seen += 1;
            let header = &line[1..];
            let end = header
                .iter()
                .position(|&c| c == b' ' || c == b'\t')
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
                    cur_seq.push(encode_base(b));
                }
            }
        }
    }

    if let Some(id) = cur_id.take() {
        if cur_keep && cur_seq.len() >= min_len {
            contigs.push(Contig { id, seq: cur_seq });
        }
    }

    Ok((contigs, total_seen))
}

/// Checks whether a 2-bit contig has an exact direct terminal repeat (`20..=500 bp`) indicating circularity.
pub fn detect_dtr_len(seq: &[u8], min_dtr: usize, max_dtr: usize) -> Option<usize> {
    let n = seq.len();
    if n < 2 * min_dtr + 100 {
        return None;
    }
    let max_k = max_dtr.min(n / 4);
    if max_k < min_dtr {
        return None;
    }
    // Verify the terminal prefix contains no ambiguous bases.
    if seq[..min_dtr].iter().any(|&b| b >= 4) {
        return None;
    }
    let anchor = &seq[..min_dtr];
    let start_search = n.saturating_sub(max_k);
    for pos in start_search..=(n - min_dtr) {
        let rep_len = n - pos;
        if seq[pos..pos + min_dtr] == *anchor && seq[..rep_len] == seq[pos..] {
            if !seq[..rep_len].iter().any(|&b| b >= 4) {
                return Some(rep_len);
            }
        }
    }
    None
}
