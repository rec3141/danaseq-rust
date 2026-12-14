use std::collections::HashMap;
use std::fs::{self, File};
use std::io::{self, BufRead, BufReader};
use std::path::Path;

use crate::zlib::open_maybe_gz;

/// Reference contig sequence loaded from FASTA.
#[derive(Clone, Debug)]
pub struct FastaContig {
    pub name: String,
    pub seq: Vec<u8>,
}

/// Loads all contigs from a plain or gzip-compressed FASTA file.
pub fn load_fasta(path: &Path) -> io::Result<Vec<FastaContig>> {
    let stream = open_maybe_gz(path)?;
    let mut reader = BufReader::with_capacity(256 * 1024, stream);
    let mut contigs = Vec::new();
    let mut cur_name: Option<String> = None;
    let mut cur_seq: Vec<u8> = Vec::new();
    let mut line = String::new();

    loop {
        line.clear();
        let n = reader.read_line(&mut line)?;
        if n == 0 {
            break;
        }
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        if trimmed.is_empty() {
            continue;
        }
        if let Some(rest) = trimmed.strip_prefix('>') {
            if let Some(name) = cur_name.take() {
                contigs.push(FastaContig {
                    name,
                    seq: std::mem::take(&mut cur_seq),
                });
            }
            let id = rest.split_whitespace().next().unwrap_or("").to_string();
            cur_name = Some(id);
            cur_seq.clear();
        } else if cur_name.is_some() {
            cur_seq.reserve(trimmed.len());
            for &b in trimmed.as_bytes() {
                if !b.is_ascii_whitespace() {
                    cur_seq.push(b.to_ascii_uppercase());
                }
            }
        }
    }

    if let Some(name) = cur_name {
        contigs.push(FastaContig { name, seq: cur_seq });
    }

    Ok(contigs)
}

/// Loads contig-to-bin assignments from either a 2-column TSV (`contig\tbin`) or a directory of bin FASTAs.
pub fn load_bins(path: &Path) -> io::Result<HashMap<String, String>> {
    let meta = fs::metadata(path)?;
    if meta.is_dir() {
        return load_bins_from_dir(path);
    }

    let file = File::open(path)?;
    let mut reader = BufReader::with_capacity(128 * 1024, file);
    let mut map = HashMap::new();
    let mut line = String::new();
    let mut first = true;

    loop {
        line.clear();
        let n = reader.read_line(&mut line)?;
        if n == 0 {
            break;
        }
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let mut parts = trimmed.split('\t');
        let c0 = match parts.next() {
            Some(v) => v.trim(),
            None => continue,
        };
        let c1 = match parts.next() {
            Some(v) => v.trim(),
            None => continue,
        };
        if first {
            first = false;
            let l0 = c0.to_ascii_lowercase();
            let l1 = c1.to_ascii_lowercase();
            if matches!(l0.as_str(), "contig" | "contig_id" | "scaffold" | "sequence")
                && matches!(l1.as_str(), "bin" | "bin_id" | "mag" | "cluster" | "genome")
            {
                continue;
            }
        }
        if !c0.is_empty() && !c1.is_empty() {
            map.insert(c0.to_string(), c1.to_string());
        }
    }

    Ok(map)
}

fn load_bins_from_dir(dir: &Path) -> io::Result<HashMap<String, String>> {
    let mut map = HashMap::new();
    let mut entries: Vec<_> = fs::read_dir(dir)?.collect::<io::Result<Vec<_>>>()?;
    entries.sort_by_key(|e| e.file_name());
    for entry in entries {
        let p = entry.path();
        if !p.is_file() {
            continue;
        }
        let fname = match p.file_name().and_then(|s| s.to_str()) {
            Some(s) => s,
            None => continue,
        };
        let bin_name = if let Some(s) = fname.strip_suffix(".fasta.gz") {
            s
        } else if let Some(s) = fname.strip_suffix(".fna.gz") {
            s
        } else if let Some(s) = fname.strip_suffix(".fa.gz") {
            s
        } else if let Some(s) = fname.strip_suffix(".fasta") {
            s
        } else if let Some(s) = fname.strip_suffix(".fna") {
            s
        } else if let Some(s) = fname.strip_suffix(".fa") {
            s
        } else {
            continue;
        };
        let stream = open_maybe_gz(&p)?;
        let mut reader = BufReader::with_capacity(64 * 1024, stream);
        let mut line = String::new();
        while reader.read_line(&mut line)? > 0 {
            if let Some(rest) = line.strip_prefix('>') {
                if let Some(id) = rest.split_whitespace().next() {
                    map.insert(id.to_string(), bin_name.to_string());
                }
            }
            line.clear();
        }
    }
    Ok(map)
}
