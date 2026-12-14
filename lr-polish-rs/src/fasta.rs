use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::path::Path;

use crate::zlib::{is_gzip_file, GzFileReader};

/// A draft or polished contig sequence.
#[derive(Clone, Debug)]
pub struct Contig {
    pub name: String,
    pub desc: Option<String>,
    pub seq: Vec<u8>,
}

/// Reads plain or gzipped FASTA contigs, normalizing bases to uppercase ASCII.
pub fn read_fasta(path: &Path) -> io::Result<Vec<Contig>> {
    let reader: Box<dyn io::Read> = if is_gzip_file(path)? {
        Box::new(GzFileReader::open(path)?)
    } else {
        Box::new(File::open(path)?)
    };
    read_fasta_from_reader(BufReader::with_capacity(256 * 1024, reader))
}

pub fn read_fasta_from_reader<R: BufRead>(mut reader: R) -> io::Result<Vec<Contig>> {
    let mut contigs = Vec::new();
    let mut line = String::new();
    let mut cur_name: Option<String> = None;
    let mut cur_desc: Option<String> = None;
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
        if let Some(hdr) = trimmed.strip_prefix('>') {
            if let Some(name) = cur_name.take() {
                contigs.push(Contig {
                    name,
                    desc: cur_desc.take(),
                    seq: std::mem::take(&mut cur_seq),
                });
            }
            let hdr = hdr.trim();
            let mut parts = hdr.splitn(2, char::is_whitespace);
            let name = parts.next().unwrap_or("").to_string();
            let desc = parts.next().map(|s| s.trim().to_string()).filter(|s| !s.is_empty());
            cur_name = Some(name);
            cur_desc = desc;
            cur_seq = Vec::with_capacity(65536);
        } else {
            for &b in trimmed.as_bytes() {
                if !b.is_ascii_whitespace() {
                    cur_seq.push(b.to_ascii_uppercase());
                }
            }
        }
    }

    if let Some(name) = cur_name {
        contigs.push(Contig {
            name,
            desc: cur_desc,
            seq: cur_seq,
        });
    }

    Ok(contigs)
}

/// Writes contigs to FASTA wrapped at `line_width` columns (typically 80).
pub fn write_fasta(path: &Path, contigs: &[Contig], line_width: usize) -> io::Result<()> {
    let file = File::create(path)?;
    let mut w = BufWriter::with_capacity(256 * 1024, file);
    let width = line_width.max(1);
    for c in contigs {
        if let Some(ref desc) = c.desc {
            writeln!(w, ">{} {}", c.name, desc)?;
        } else {
            writeln!(w, ">{}", c.name)?;
        }
        for chunk in c.seq.chunks(width) {
            w.write_all(chunk)?;
            w.write_all(b"\n")?;
        }
    }
    w.flush()
}
