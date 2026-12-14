//! FASTA/FASTA.gz reference genome loader for `norm` and `consensus`.

use std::collections::HashMap;
use std::io::{self, BufRead};

use crate::zlib::open_input;

/// Indexed in-memory reference genome storing uppercase ASCII bases per contig.
#[derive(Debug, Clone)]
pub struct FastaRef {
    pub order: Vec<String>,
    pub seqs: HashMap<String, Vec<u8>>,
}

impl FastaRef {
    /// Loads a plain or gzip/BGZF FASTA file into memory, preserving contig order.
    pub fn load(path: &str, threads: usize) -> io::Result<Self> {
        let mut reader = open_input(path, threads)?;
        let mut order: Vec<String> = Vec::new();
        let mut seqs: HashMap<String, Vec<u8>> = HashMap::new();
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
                    seqs.insert(name, std::mem::take(&mut cur_seq));
                }
                let contig = rest
                    .split_whitespace()
                    .next()
                    .unwrap_or("")
                    .to_string();
                order.push(contig.clone());
                cur_name = Some(contig);
            } else {
                cur_seq.reserve(trimmed.len());
                for &b in trimmed.as_bytes() {
                    if !b.is_ascii_whitespace() {
                        cur_seq.push(b.to_ascii_uppercase());
                    }
                }
            }
        }
        if let Some(name) = cur_name {
            seqs.insert(name, cur_seq);
        }

        Ok(Self { order, seqs })
    }

    /// Returns the sequence bytes for `contig`, if present.
    #[inline]
    pub fn get(&self, contig: &str) -> Option<&[u8]> {
        self.seqs.get(contig).map(|v| v.as_slice())
    }

    /// Returns a 1-based slice `[pos..pos+len)` from `contig`, if within bounds.
    #[inline]
    pub fn slice_1based(&self, contig: &str, pos1: u64, len: usize) -> Option<&[u8]> {
        let seq = self.seqs.get(contig)?;
        if pos1 == 0 {
            return None;
        }
        let start = (pos1 - 1) as usize;
        let end = start.checked_add(len)?;
        if end <= seq.len() {
            Some(&seq[start..end])
        } else {
            None
        }
    }
}
