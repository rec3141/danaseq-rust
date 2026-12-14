//! Fast FASTA reader and compact 2-bit / byte nucleotide encoding.

use std::io::{self, BufRead, BufReader, Read};

/// Encoded nucleotide values: A=0, C=1, G=2, T=3, N/ambiguous=4.
pub const BASE_A: u8 = 0;
pub const BASE_C: u8 = 1;
pub const BASE_G: u8 = 2;
pub const BASE_T: u8 = 3;
pub const BASE_N: u8 = 4;

/// A single contig loaded from FASTA with encoded sequence bytes (`0..=4`).
#[derive(Debug, Clone)]
pub struct Contig {
    pub index: usize,
    pub id: String,
    pub desc: String,
    /// Sequence encoded as `0=A, 1=C, 2=G, 3=T, 4=N/other`.
    pub seq: Vec<u8>,
    pub gc_count: usize,
    pub acgt_count: usize,
}

impl Contig {
    #[inline]
    pub fn len(&self) -> usize {
        self.seq.len()
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.seq.is_empty()
    }

    #[inline]
    pub fn gc_fraction(&self) -> f64 {
        if self.acgt_count == 0 {
            0.5
        } else {
            self.gc_count as f64 / self.acgt_count as f64
        }
    }

    /// Build the reverse-complement encoded sequence (`0..=4`).
    pub fn revcomp(&self) -> Vec<u8> {
        let mut rc = Vec::with_capacity(self.seq.len());
        for &b in self.seq.iter().rev() {
            rc.push(complement_base(b));
        }
        rc
    }
}

#[inline(always)]
pub fn encode_base(b: u8) -> u8 {
    match b {
        b'A' | b'a' => BASE_A,
        b'C' | b'c' => BASE_C,
        b'G' | b'g' => BASE_G,
        b'T' | b't' | b'U' | b'u' => BASE_T,
        _ => BASE_N,
    }
}

#[inline(always)]
pub fn complement_base(b: u8) -> u8 {
    if b < 4 {
        3 - b
    } else {
        BASE_N
    }
}

#[inline(always)]
pub fn decode_base(b: u8) -> u8 {
    match b {
        BASE_A => b'A',
        BASE_C => b'C',
        BASE_G => b'G',
        BASE_T => b'T',
        _ => b'N',
    }
}

/// Parse all contigs from a FASTA stream.
pub fn read_fasta<R: Read>(reader: R) -> io::Result<Vec<Contig>> {
    let mut br = BufReader::with_capacity(256 * 1024, reader);
    let mut line = Vec::with_capacity(4096);
    let mut contigs = Vec::new();

    let mut cur_id: Option<String> = None;
    let mut cur_desc = String::new();
    let mut cur_seq: Vec<u8> = Vec::new();
    let mut cur_gc: usize = 0;
    let mut cur_acgt: usize = 0;

    loop {
        line.clear();
        let n = br.read_until(b'\n', &mut line)?;
        if n == 0 {
            break;
        }
        // Trim trailing CR/LF.
        while matches!(line.last(), Some(b'\n' | b'\r')) {
            line.pop();
        }
        if line.is_empty() {
            continue;
        }
        if line[0] == b'>' {
            if let Some(id) = cur_id.take() {
                contigs.push(Contig {
                    index: contigs.len() + 1,
                    id,
                    desc: std::mem::take(&mut cur_desc),
                    seq: std::mem::take(&mut cur_seq),
                    gc_count: cur_gc,
                    acgt_count: cur_acgt,
                });
                cur_gc = 0;
                cur_acgt = 0;
            }
            let header = String::from_utf8_lossy(&line[1..]);
            let trimmed = header.trim();
            let mut parts = trimmed.splitn(2, |c: char| c.is_ascii_whitespace());
            let id = parts.next().unwrap_or("").to_string();
            let desc = parts.next().unwrap_or("").trim().to_string();
            cur_id = Some(id);
            cur_desc = desc;
        } else if cur_id.is_some() {
            cur_seq.reserve(line.len());
            for &ch in &line {
                // Skip non-alphabetic characters (whitespace, gaps '-', '*', '.', digits)
                // to match Prodigal's isalpha sequence filtering.
                if !ch.is_ascii_alphabetic() {
                    continue;
                }
                let enc = encode_base(ch);
                if enc < 4 {
                    cur_acgt += 1;
                    if enc == BASE_C || enc == BASE_G {
                        cur_gc += 1;
                    }
                }
                cur_seq.push(enc);
            }
        }
    }

    if let Some(id) = cur_id {
        contigs.push(Contig {
            index: contigs.len() + 1,
            id,
            desc: cur_desc,
            seq: cur_seq,
            gc_count: cur_gc,
            acgt_count: cur_acgt,
        });
    }

    Ok(contigs)
}
