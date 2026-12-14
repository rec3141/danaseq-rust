use std::io::{self, BufRead, BufReader};
use std::path::Path;

use crate::zlib::open_maybe_gz;

/// A single parsed FASTA record (name without leading `>`, full header description, uppercase sequence bytes).
pub struct FastaRecord {
    pub name: String,
    pub full_header: String,
    pub seq: Vec<u8>,
}

/// Streams FASTA records from a plain or `.gz` file, invoking `cb` for each record.
pub fn for_each_fasta_record<F>(path: &Path, mut cb: F) -> io::Result<()>
where
    F: FnMut(&str, &str, &[u8]),
{
    let stream = open_maybe_gz(path)?;
    let mut reader = BufReader::with_capacity(262144, stream);
    let mut line = Vec::with_capacity(256);

    let mut cur_name = String::new();
    let mut cur_full = String::new();
    let mut cur_seq: Vec<u8> = Vec::with_capacity(65536);
    let mut has_rec = false;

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
            if has_rec {
                cb(&cur_name, &cur_full, &cur_seq);
            }
            let hdr = String::from_utf8_lossy(&line[1..]);
            let trimmed = hdr.trim();
            cur_full.clear();
            cur_full.push_str(trimmed);
            cur_name.clear();
            let short = trimmed.split_whitespace().next().unwrap_or("");
            cur_name.push_str(short);
            cur_seq.clear();
            has_rec = true;
        } else if has_rec {
            for &b in &line {
                if !b.is_ascii_whitespace() {
                    cur_seq.push(b);
                }
            }
        }
    }

    if has_rec {
        cb(&cur_name, &cur_full, &cur_seq);
    }
    Ok(())
}

/// Reads only contig names (first whitespace-delimited token) and lengths from a FASTA file.
pub fn read_fasta_contig_headers(path: &Path) -> io::Result<Vec<(String, usize)>> {
    let mut out = Vec::new();
    for_each_fasta_record(path, |name, _full, seq| {
        if !name.is_empty() {
            out.push((name.to_string(), seq.len()));
        }
    })?;
    Ok(out)
}

/// Reads all FASTA records from a plain or `.gz` file into memory.
pub fn read_fasta_records(path: &Path) -> io::Result<Vec<FastaRecord>> {
    let mut out = Vec::new();
    for_each_fasta_record(path, |name, full, seq| {
        out.push(FastaRecord {
            name: name.to_string(),
            full_header: full.to_string(),
            seq: seq.to_vec(),
        });
    })?;
    Ok(out)
}
