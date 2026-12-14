//! FASTA / FASTA.gz I/O, DNA sequence utilities, and GFA v1.0 graph reader.

use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::path::Path;

use crate::zlib::GzReader;

#[derive(Clone, Debug)]
pub struct Contig {
    pub name: String,
    pub desc: String,
    pub seq: Vec<u8>,
}

/// Returns the ASCII complement of a DNA base.
#[inline]
pub fn complement_base(b: u8) -> u8 {
    match b {
        b'A' | b'a' => b'T',
        b'C' | b'c' => b'G',
        b'G' | b'g' => b'C',
        b'T' | b't' => b'A',
        _ => b'N',
    }
}

/// Returns the uppercase reverse complement of `seq`.
pub fn reverse_complement(seq: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(seq.len());
    for &b in seq.iter().rev() {
        out.push(complement_base(b));
    }
    out
}

/// Encodes an ASCII base (`A/C/G/T`) to `0..4`, or `None` for ambiguous bases.
#[inline]
pub fn base_to_2bit(b: u8) -> Option<u8> {
    match b {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' => Some(3),
        _ => None,
    }
}

/// Converts a 2-bit base (`0..4`) back to uppercase ASCII.
#[inline]
pub fn bit2_to_base(v: u8) -> u8 {
    match v & 3 {
        0 => b'A',
        1 => b'C',
        2 => b'G',
        _ => b'T',
    }
}

/// Normalizes a DNA byte to uppercase `A/C/G/T/N`.
#[inline]
pub fn normalize_base(b: u8) -> u8 {
    match b {
        b'A' | b'a' => b'A',
        b'C' | b'c' => b'C',
        b'G' | b'g' => b'G',
        b'T' | b't' => b'T',
        _ => b'N',
    }
}

/// Reads plain or gzip-compressed FASTA contigs into memory.
pub fn read_fasta<P: AsRef<Path>>(path: P) -> io::Result<Vec<Contig>> {
    let gz = GzReader::open(path)?;
    let mut reader = BufReader::with_capacity(262_144, gz);
    let mut contigs: Vec<Contig> = Vec::new();
    let mut line = String::new();
    let mut cur_name: Option<String> = None;
    let mut cur_desc = String::new();
    let mut cur_seq: Vec<u8> = Vec::new();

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
        if let Some(header) = trimmed.strip_prefix('>') {
            if let Some(name) = cur_name.take() {
                contigs.push(Contig {
                    name,
                    desc: std::mem::take(&mut cur_desc),
                    seq: std::mem::take(&mut cur_seq),
                });
            }
            let mut parts = header.splitn(2, |c: char| c.is_ascii_whitespace());
            let name = parts.next().unwrap_or("").to_string();
            let desc = parts.next().unwrap_or("").trim().to_string();
            cur_name = Some(name);
            cur_desc = desc;
        } else if cur_name.is_some() {
            cur_seq.reserve(trimmed.len());
            for &b in trimmed.as_bytes() {
                if !b.is_ascii_whitespace() {
                    cur_seq.push(normalize_base(b));
                }
            }
        }
    }
    if let Some(name) = cur_name.take() {
        contigs.push(Contig {
            name,
            desc: cur_desc,
            seq: cur_seq,
        });
    }
    Ok(contigs)
}

/// Writes contigs to FASTA with 80-column line wrapping.
pub fn write_fasta<P: AsRef<Path>>(path: P, contigs: &[Contig]) -> io::Result<()> {
    let file = File::create(path)?;
    let mut writer = BufWriter::with_capacity(262_144, file);
    for c in contigs {
        if c.desc.is_empty() {
            writeln!(writer, ">{}", c.name)?;
        } else {
            writeln!(writer, ">{} {}", c.name, c.desc)?;
        }
        for chunk in c.seq.chunks(80) {
            writer.write_all(chunk)?;
            writer.write_all(b"\n")?;
        }
    }
    writer.flush()
}

/// Builds a map from contig name to 0-based index.
pub fn contig_index_map(contigs: &[Contig]) -> HashMap<String, usize> {
    let mut map = HashMap::with_capacity(contigs.len());
    for (i, c) in contigs.iter().enumerate() {
        map.insert(c.name.clone(), i);
    }
    map
}

#[derive(Clone, Debug)]
pub struct GfaLink {
    pub from_seg: String,
    pub from_orient: u8, // b'+' or b'-'
    pub to_seg: String,
    pub to_orient: u8,
    pub overlap: String,
}

#[derive(Clone, Debug, Default)]
pub struct GfaGraph {
    pub segments: HashMap<String, usize>,
    pub links: Vec<GfaLink>,
}

impl GfaGraph {
    /// Parses segment names and link edges from a GFA v1.0 file.
    pub fn read<P: AsRef<Path>>(path: P) -> io::Result<Self> {
        let gz = GzReader::open(path)?;
        let mut reader = BufReader::with_capacity(131_072, gz);
        let mut graph = GfaGraph::default();
        let mut line = String::new();
        loop {
            line.clear();
            let n = reader.read_line(&mut line)?;
            if n == 0 {
                break;
            }
            let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
            if trimmed.starts_with("S\t") {
                let mut cols = trimmed.split('\t');
                let _tag = cols.next();
                if let (Some(name), Some(seq)) = (cols.next(), cols.next()) {
                    graph.segments.insert(name.to_string(), seq.len());
                }
            } else if trimmed.starts_with("L\t") {
                let cols: Vec<&str> = trimmed.split('\t').collect();
                if cols.len() >= 6 {
                    let from_orient = cols[2].as_bytes().first().copied().unwrap_or(b'+');
                    let to_orient = cols[4].as_bytes().first().copied().unwrap_or(b'+');
                    graph.links.push(GfaLink {
                        from_seg: cols[1].to_string(),
                        from_orient,
                        to_seg: cols[3].to_string(),
                        to_orient,
                        overlap: cols[5].to_string(),
                    });
                }
            }
        }
        Ok(graph)
    }

    /// Returns true if the 3' (`+`) end of `seg` has no outgoing link.
    pub fn is_right_dead_end(&self, seg: &str) -> bool {
        !self.links.iter().any(|l| {
            (l.from_seg == seg && l.from_orient == b'+')
                || (l.to_seg == seg && l.to_orient == b'-')
        })
    }

    /// Returns true if the 5' (`-`) end of `seg` has no incoming link.
    pub fn is_left_dead_end(&self, seg: &str) -> bool {
        !self.links.iter().any(|l| {
            (l.to_seg == seg && l.to_orient == b'+')
                || (l.from_seg == seg && l.from_orient == b'-')
        })
    }
}
