//! Fast streaming FASTA/gzip parser, sequence alphabet auto-detection, and compact
//! descending-length-ordered sequence database (`SeqDb`).

use crate::blosum::{encode_aa, encode_nt};
use crate::zlib::open_maybe_gzip;
use std::io::{self, BufRead, BufReader};
use std::path::Path;

/// Sequence alphabet type.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SeqType {
    Protein,
    Nucleotide,
}

impl SeqType {
    pub fn as_str(self) -> &'static str {
        match self {
            SeqType::Protein => "protein",
            SeqType::Nucleotide => "nucleotide",
        }
    }
}

/// Requested sequence type mode from CLI.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SeqTypeMode {
    Auto,
    Protein,
    Nucleotide,
}

/// Compact arena-backed sequence database sorted by descending sequence length
/// with deterministic tie-breaking by sequence ID, then sample index, then input order.
pub struct SeqDb {
    pub seq_type: SeqType,
    /// Short sequence ID (first whitespace-delimited token of FASTA header).
    pub ids: Vec<String>,
    /// Full FASTA header line (without leading `>`).
    pub headers: Vec<String>,
    /// Sample index for each sequence (0 for single-file `cluster`).
    pub sample_ids: Vec<u32>,
    /// Flat uppercase raw ASCII sequences for FASTA output.
    pub raw_data: Vec<u8>,
    /// Flat encoded residues (`0..24` BLOSUM62 for protein; `0..5` for nucleotide).
    pub enc_data: Vec<u8>,
    /// Byte offsets into `raw_data` and `enc_data` (length `n_seqs + 1`).
    pub offsets: Vec<usize>,
    /// Number of empty or stop-only FASTA records skipped while loading.
    pub dropped_empty: usize,
}

struct RawRecord {
    id: String,
    header: String,
    sample_id: u32,
    input_idx: usize,
    raw_start: usize,
    raw_len: usize,
}

impl SeqDb {
    #[inline]
    pub fn len(&self) -> usize {
        self.ids.len()
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.ids.is_empty()
    }

    #[inline]
    pub fn seq_len(&self, idx: usize) -> usize {
        self.offsets[idx + 1] - self.offsets[idx]
    }

    #[inline]
    pub fn enc_seq(&self, idx: usize) -> &[u8] {
        &self.enc_data[self.offsets[idx]..self.offsets[idx + 1]]
    }

    #[inline]
    pub fn raw_seq(&self, idx: usize) -> &[u8] {
        &self.raw_data[self.offsets[idx]..self.offsets[idx + 1]]
    }

    pub fn total_residues(&self) -> usize {
        self.enc_data.len()
    }

    /// Loads one or more FASTA (or `.gz`) files into a descending-length-ordered `SeqDb`.
    pub fn from_fasta_files(paths: &[&Path], mode: SeqTypeMode) -> io::Result<Self> {
        let mut records: Vec<RawRecord> = Vec::new();
        let mut staging_raw: Vec<u8> = Vec::new();
        let mut dropped_empty: usize = 0;

        for (sample_idx, path) in paths.iter().enumerate() {
            let reader = open_maybe_gzip(path)?;
            let mut buf_reader = BufReader::with_capacity(256 * 1024, reader);
            let mut line = Vec::with_capacity(1024);

            let mut cur_id: Option<String> = None;
            let mut cur_header = String::new();
            let mut cur_start: usize = 0;

            loop {
                line.clear();
                let n = buf_reader.read_until(b'\n', &mut line)?;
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
                        let raw_len = staging_raw.len() - cur_start;
                        if raw_len > 0 {
                            let input_idx = records.len();
                            records.push(RawRecord {
                                id,
                                header: std::mem::take(&mut cur_header),
                                sample_id: sample_idx as u32,
                                input_idx,
                                raw_start: cur_start,
                                raw_len,
                            });
                        } else {
                            dropped_empty += 1;
                        }
                    }
                    let hdr = String::from_utf8_lossy(&line[1..]).trim().to_string();
                    let short_id = hdr
                        .split_whitespace()
                        .next()
                        .unwrap_or("")
                        .to_string();
                    cur_id = Some(short_id);
                    cur_header = hdr;
                    cur_start = staging_raw.len();
                } else if cur_id.is_some() {
                    for &b in &line {
                        if !b.is_ascii_whitespace() {
                            staging_raw.push(b.to_ascii_uppercase());
                        }
                    }
                }
            }

            if let Some(id) = cur_id.take() {
                let raw_len = staging_raw.len() - cur_start;
                if raw_len > 0 {
                    let input_idx = records.len();
                    records.push(RawRecord {
                        id,
                        header: cur_header,
                        sample_id: sample_idx as u32,
                        input_idx,
                        raw_start: cur_start,
                        raw_len,
                    });
                } else {
                    dropped_empty += 1;
                }
            }
        }

        let seq_type = match mode {
            SeqTypeMode::Protein => SeqType::Protein,
            SeqTypeMode::Nucleotide => SeqType::Nucleotide,
            SeqTypeMode::Auto => detect_seq_type(&staging_raw),
        };

        // Strip trailing stop codon '*' on protein sequences so lengths match standard tools.
        if seq_type == SeqType::Protein {
            for rec in &mut records {
                while rec.raw_len > 0 && staging_raw[rec.raw_start + rec.raw_len - 1] == b'*' {
                    rec.raw_len -= 1;
                }
            }
            let before = records.len();
            records.retain(|r| r.raw_len > 0);
            dropped_empty += before - records.len();
        }
        if dropped_empty > 0 {
            eprintln!(
                "[linclust-rs] warning: skipped {} empty or stop-only sequence record(s)",
                dropped_empty
            );
        }

        // Sort deterministically: descending length, then ascending ID, sample, and input order.
        records.sort_unstable_by(|a, b| {
            b.raw_len
                .cmp(&a.raw_len)
                .then_with(|| a.id.cmp(&b.id))
                .then_with(|| a.sample_id.cmp(&b.sample_id))
                .then_with(|| a.input_idx.cmp(&b.input_idx))
        });

        let n_seqs = records.len();
        let total_len: usize = records.iter().map(|r| r.raw_len).sum();
        let mut ids = Vec::with_capacity(n_seqs);
        let mut headers = Vec::with_capacity(n_seqs);
        let mut sample_ids = Vec::with_capacity(n_seqs);
        let mut raw_data = Vec::with_capacity(total_len);
        let mut enc_data = Vec::with_capacity(total_len);
        let mut offsets = Vec::with_capacity(n_seqs + 1);
        offsets.push(0);

        for rec in records {
            let slice = &staging_raw[rec.raw_start..rec.raw_start + rec.raw_len];
            raw_data.extend_from_slice(slice);
            match seq_type {
                SeqType::Protein => {
                    for &b in slice {
                        enc_data.push(encode_aa(b));
                    }
                }
                SeqType::Nucleotide => {
                    for &b in slice {
                        enc_data.push(encode_nt(b));
                    }
                }
            }
            ids.push(rec.id);
            headers.push(rec.header);
            sample_ids.push(rec.sample_id);
            offsets.push(raw_data.len());
        }

        Ok(SeqDb {
            seq_type,
            ids,
            headers,
            sample_ids,
            raw_data,
            enc_data,
            offsets,
            dropped_empty,
        })
    }
}

/// Auto-detects whether sequence bytes are nucleotide or protein by sampling up to
/// 20,000 informative alphabetic characters.
pub fn detect_seq_type(raw: &[u8]) -> SeqType {
    let mut total = 0usize;
    let mut nucl = 0usize;
    for &b in raw {
        if !b.is_ascii_alphabetic() {
            continue;
        }
        let u = b.to_ascii_uppercase();
        if u == b'N' || u == b'X' {
            continue;
        }
        total += 1;
        if matches!(u, b'A' | b'C' | b'G' | b'T' | b'U') {
            nucl += 1;
        }
        if total >= 20_000 {
            break;
        }
    }
    if total == 0 {
        return SeqType::Protein;
    }
    if (nucl as f64 / total as f64) >= 0.90 {
        SeqType::Nucleotide
    } else {
        SeqType::Protein
    }
}
