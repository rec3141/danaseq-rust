//! FASTA/FASTQ reading, DNA sequence utilities, and FASTA / GFA v1.0 output writers.

use std::fs::File;
use std::io::{self, BufRead, BufWriter, Write};
use std::path::Path;

use crate::gz::open_buf_read;

/// A single sequencing read normalized to uppercase `A/C/G/T/N`.
#[derive(Clone, Debug)]
pub struct ReadRecord {
    pub name: String,
    pub seq: Vec<u8>,
}

/// Maps an ASCII DNA base to 2-bit encoding (`A=0, C=1, G=2, T=3`, other=`4`).
#[inline(always)]
pub fn base_to_2bit(b: u8) -> u8 {
    match b {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' => 3,
        _ => 4,
    }
}

/// Maps a 2-bit base (`0..4`) to uppercase ASCII (`A/C/G/T/N`).
#[inline(always)]
pub fn twobit_to_base(code: u8) -> u8 {
    match code {
        0 => b'A',
        1 => b'C',
        2 => b'G',
        3 => b'T',
        _ => b'N',
    }
}

/// Returns the complement of a single ASCII base.
#[inline(always)]
pub fn comp_base(b: u8) -> u8 {
    match b {
        b'A' | b'a' => b'T',
        b'C' | b'c' => b'G',
        b'G' | b'g' => b'C',
        b'T' | b't' => b'A',
        _ => b'N',
    }
}

/// Returns the reverse-complement of a DNA sequence.
pub fn revcomp(seq: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(seq.len());
    for &b in seq.iter().rev() {
        out.push(comp_base(b));
    }
    out
}

/// Returns a read sequence oriented forward (`rev == false`) or reverse-complemented (`rev == true`).
pub fn oriented_seq(seq: &[u8], rev: bool) -> Vec<u8> {
    if rev {
        revcomp(seq)
    } else {
        seq.to_vec()
    }
}

#[inline(always)]
fn normalize_base(b: u8) -> u8 {
    match b {
        b'A' | b'a' => b'A',
        b'C' | b'c' => b'C',
        b'G' | b'g' => b'G',
        b'T' | b't' => b'T',
        _ => b'N',
    }
}

/// Reads FASTA or FASTQ records (plain or gzipped), keeping reads with length `>= min_len`.
///
/// Returned reads are sorted by descending length (tie-broken by original order) so lower read
/// IDs are always at least as long as higher read IDs.
pub fn load_reads<P: AsRef<Path>>(path: P, min_len: usize) -> io::Result<(Vec<ReadRecord>, usize)> {
    let mut reader = open_buf_read(path)?;
    let mut buf = Vec::with_capacity(65536);

    // Peek first non-empty line to detect FASTA ('>') vs FASTQ ('@').
    let first_byte = loop {
        buf.clear();
        let n = reader.read_until(b'\n', &mut buf)?;
        if n == 0 {
            return Ok((Vec::new(), 0));
        }
        let trimmed = trim_line(&buf);
        if !trimmed.is_empty() {
            break trimmed[0];
        }
    };

    let mut reads = Vec::new();
    let mut total_input_reads = 0usize;

    if first_byte == b'>' {
        let mut cur_name = extract_name(trim_line(&buf), b'>');
        let mut cur_seq = Vec::new();
        loop {
            buf.clear();
            let n = reader.read_until(b'\n', &mut buf)?;
            if n == 0 {
                break;
            }
            let line = trim_line(&buf);
            if line.is_empty() {
                continue;
            }
            if line[0] == b'>' {
                total_input_reads += 1;
                if cur_seq.len() >= min_len {
                    reads.push(ReadRecord {
                        name: std::mem::take(&mut cur_name),
                        seq: std::mem::take(&mut cur_seq),
                    });
                } else {
                    cur_seq.clear();
                }
                cur_name = extract_name(line, b'>');
            } else {
                cur_seq.extend(line.iter().map(|&b| normalize_base(b)));
            }
        }
        if !cur_name.is_empty() || !cur_seq.is_empty() {
            total_input_reads += 1;
            if cur_seq.len() >= min_len {
                reads.push(ReadRecord {
                    name: cur_name,
                    seq: cur_seq,
                });
            }
        }
    } else if first_byte == b'@' {
        // First header is already in `buf`.
        let mut seq_buf = Vec::new();
        let mut plus_buf = Vec::new();
        let mut qual_buf = Vec::new();
        loop {
            let header = trim_line(&buf);
            if header.is_empty() {
                buf.clear();
                if reader.read_until(b'\n', &mut buf)? == 0 {
                    break;
                }
                continue;
            }
            if header[0] != b'@' {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "unexpected FASTQ header byte: 0x{:02x} (expected '@')",
                        header[0]
                    ),
                ));
            }
            let name = extract_name(header, b'@');

            seq_buf.clear();
            if reader.read_until(b'\n', &mut seq_buf)? == 0 {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    format!("truncated FASTQ record '{}' at sequence line", name),
                ));
            }
            let seq_line = trim_line(&seq_buf);

            plus_buf.clear();
            if reader.read_until(b'\n', &mut plus_buf)? == 0 {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    format!("truncated FASTQ record '{}' at '+' line", name),
                ));
            }
            let plus_line = trim_line(&plus_buf);
            if !plus_line.starts_with(b"+") {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "malformed FASTQ record '{}': separator line must start with '+'",
                        name
                    ),
                ));
            }

            qual_buf.clear();
            if reader.read_until(b'\n', &mut qual_buf)? == 0 {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    format!("truncated FASTQ record '{}' at quality line", name),
                ));
            }
            let qual_line = trim_line(&qual_buf);
            if qual_line.len() != seq_line.len() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "malformed FASTQ record '{}': sequence length ({}) != quality length ({})",
                        name,
                        seq_line.len(),
                        qual_line.len()
                    ),
                ));
            }

            total_input_reads += 1;
            if seq_line.len() >= min_len {
                let seq: Vec<u8> = seq_line.iter().map(|&b| normalize_base(b)).collect();
                reads.push(ReadRecord { name, seq });
            }

            buf.clear();
            if reader.read_until(b'\n', &mut buf)? == 0 {
                break;
            }
        }
    } else {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("unrecognized FASTA/FASTQ leading byte: {}", first_byte),
        ));
    }

    // Sort descending by length (stable sort preserves input order on ties).
    reads.sort_by(|a, b| b.seq.len().cmp(&a.seq.len()));
    Ok((reads, total_input_reads))
}

#[inline]
fn trim_line(buf: &[u8]) -> &[u8] {
    let mut end = buf.len();
    while end > 0 && (buf[end - 1] == b'\n' || buf[end - 1] == b'\r') {
        end -= 1;
    }
    &buf[..end]
}

fn extract_name(line: &[u8], prefix: u8) -> String {
    let s = if !line.is_empty() && line[0] == prefix {
        &line[1..]
    } else {
        line
    };
    let end = s
        .iter()
        .position(|&b| b == b' ' || b == b'\t')
        .unwrap_or(s.len());
    String::from_utf8_lossy(&s[..end]).into_owned()
}

/// An assembled contig ready for FASTA and GFA output.
#[derive(Clone, Debug)]
pub struct AssembledContig {
    pub id: String,
    pub seq: Vec<u8>,
    pub circular: bool,
    pub depth: f64,
    pub n_reads: usize,
    pub backbone_reads: usize,
}

/// A directed GFA v1.0 link between two assembled unitig segments.
#[derive(Clone, Debug)]
pub struct GfaLink {
    pub from_id: String,
    pub from_orient: char,
    pub to_id: String,
    pub to_orient: char,
    pub overlap_bp: u32,
}

/// Formats a canonical myloasm-compatible contig name.
pub fn format_contig_id(index_1based: usize, len: usize, circular: bool, depth: f64) -> String {
    let circ_str = if circular { "yes" } else { "no" };
    format!(
        "u{:06}_len-{}_circular-{}_depth-{:.1}-{:.1}-{:.1}_duplicated-no",
        index_1based, len, circ_str, depth, depth, depth
    )
}

/// Writes `assembly_primary.fa` with 80-column wrapped sequences and myloasm-compatible headers.
pub fn write_fasta<P: AsRef<Path>>(path: P, contigs: &[AssembledContig]) -> io::Result<()> {
    let f = File::create(path)?;
    let mut w = BufWriter::with_capacity(256 * 1024, f);
    for ctg in contigs {
        let circ_str = if ctg.circular { "yes" } else { "no" };
        writeln!(
            w,
            ">{} length={} circular={} depth={:.2} reads={}",
            ctg.id,
            ctg.seq.len(),
            circ_str,
            ctg.depth,
            ctg.n_reads
        )?;
        for chunk in ctg.seq.chunks(80) {
            w.write_all(chunk)?;
            w.write_all(b"\n")?;
        }
    }
    w.flush()
}

/// Writes a valid GFA v1.0 graph (`H`, `S`, and `L` records).
pub fn write_gfa<P: AsRef<Path>>(
    path: P,
    contigs: &[AssembledContig],
    links: &[GfaLink],
) -> io::Result<()> {
    let f = File::create(path)?;
    let mut w = BufWriter::with_capacity(256 * 1024, f);
    writeln!(w, "H\tVN:Z:1.0")?;
    for ctg in contigs {
        let kc = (ctg.seq.len() as f64 * ctg.depth).round() as u64;
        write!(w, "S\t{}\t", ctg.id)?;
        w.write_all(&ctg.seq)?;
        writeln!(
            w,
            "\tLN:i:{}\tKC:i:{}\tdp:f:{:.2}\tRC:i:{}",
            ctg.seq.len(),
            kc,
            ctg.depth,
            ctg.n_reads
        )?;
    }
    for link in links {
        writeln!(
            w,
            "L\t{}\t{}\t{}\t{}\t{}M",
            link.from_id, link.from_orient, link.to_id, link.to_orient, link.overlap_bp
        )?;
    }
    w.flush()
}

/// Computes N50, total bp, and max length from contig lengths.
pub fn assembly_metrics(contigs: &[AssembledContig]) -> (usize, usize, usize) {
    if contigs.is_empty() {
        return (0, 0, 0);
    }
    let mut lens: Vec<usize> = contigs.iter().map(|c| c.seq.len()).collect();
    lens.sort_unstable_by(|a, b| b.cmp(a));
    let total_bp: usize = lens.iter().sum();
    let max_len = lens[0];
    let half = (total_bp + 1) / 2;
    let mut acc = 0usize;
    let mut n50 = 0usize;
    for l in lens {
        acc += l;
        if acc >= half {
            n50 = l;
            break;
        }
    }
    (total_bp, n50, max_len)
}

/// Escapes a string for JSON output.
pub fn json_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len() + 2);
    out.push('"');
    for ch in s.chars() {
        match ch {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if (c as u32) < 0x20 => out.push_str(&format!("\\u{:04x}", c as u32)),
            c => out.push(c),
        }
    }
    out.push('"');
    out
}
