//! Streaming paired-end FASTQ parser, lockstep pair validator, and formatter.

use std::io;
use std::path::Path;

use crate::gzip::AutoReader;

/// A single FASTQ record stored as raw ASCII byte vectors.
#[derive(Clone, Debug)]
pub struct FastqRecord {
    /// Header line without leading `@`.
    pub header: Vec<u8>,
    /// Uppercase nucleotide sequence (`A`, `C`, `G`, `T`, `N`).
    pub seq: Vec<u8>,
    /// Phred+33 quality string matching `seq.len()`.
    pub qual: Vec<u8>,
}

impl FastqRecord {
    #[inline]
    pub fn len(&self) -> usize {
        self.seq.len()
    }

    /// Format this record into an output byte buffer in standard 4-line FASTQ format.
    #[inline]
    pub fn write_to_buf(&self, out: &mut Vec<u8>) {
        out.push(b'@');
        out.extend_from_slice(&self.header);
        out.push(b'\n');
        out.extend_from_slice(&self.seq);
        out.extend_from_slice(b"\n+\n");
        out.extend_from_slice(&self.qual);
        out.push(b'\n');
    }
}

/// Strictly paired R1/R2 read pair moving in lockstep through every pipeline stage.
#[derive(Clone, Debug)]
pub struct ReadPair {
    pub r1: FastqRecord,
    pub r2: FastqRecord,
}

/// Parsed Illumina flowcell coordinates for optical duplicate detection.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct OpticalCoord {
    pub lane_tile: u64,
    pub x: i32,
    pub y: i32,
}

/// Extract canonical pair identifier from a FASTQ header (without leading `@`).
///
/// Handles:
/// - Illumina Casava 1.8: `INSTR:RUN:FC:LANE:TILE:X:Y 1:N:0:INDEX` -> `INSTR:RUN:FC:LANE:TILE:X:Y`
/// - Legacy Illumina / SRA slash suffix: `ERR15799235.1/1` -> `ERR15799235.1`
/// - SRA space-separated: `ERR15799235.1 NS500198:... length=132` -> `ERR15799235.1`
/// - SRA identical headers: `SRR19116071.1 1 length=151` -> `SRR19116071.1`
#[inline]
pub fn normalize_pair_id(header: &[u8]) -> &[u8] {
    let first_tok_end = header
        .iter()
        .position(|&b| b == b' ' || b == b'\t')
        .unwrap_or(header.len());
    let tok = &header[..first_tok_end];
    if tok.len() >= 2 && tok[tok.len() - 2] == b'/' && (tok[tok.len() - 1] == b'1' || tok[tok.len() - 1] == b'2') {
        &tok[..tok.len() - 2]
    } else {
        tok
    }
}

/// Check whether two headers represent mates of the same read pair.
#[inline]
pub fn pairs_match(h1: &[u8], h2: &[u8]) -> bool {
    normalize_pair_id(h1) == normalize_pair_id(h2)
}

/// Parse native Illumina flowcell tile and (x, y) coordinates from the first whitespace token.
///
/// Native Illumina headers contain at least 6 colons in the first token:
/// `instrument:run:flowcell:lane:tile:x:y` (possibly with `/1` or `/2` suffix).
/// Returns `None` for SRA-reformatted headers (0 colons in first token), avoiding
/// optical-parser crashes or misreads.
pub fn parse_illumina_coord(header: &[u8]) -> Option<OpticalCoord> {
    let tok = normalize_pair_id(header);
    // Split by ':' into at least 7 fields: [0..=6] = instr:run:fc:lane:tile:x:y
    let mut parts = tok.split(|&b| b == b':');
    let _instr = parts.next()?;
    let _run = parts.next()?;
    let fc = parts.next()?;
    let lane = parse_u32_ascii(parts.next()?)?;
    let tile = parse_u32_ascii(parts.next()?)?;
    let x = parse_i32_ascii(parts.next()?)?;
    let y = parse_i32_ascii(parts.next()?)?;
    // Mix flowcell hash + lane + tile into a 64-bit tile key
    let mut fc_hash: u64 = 0xcbf29ce484222325;
    for &b in fc {
        fc_hash ^= b as u64;
        fc_hash = fc_hash.wrapping_mul(0x100000001b3);
    }
    let lane_tile = (fc_hash << 32) ^ ((lane as u64) << 20) ^ (tile as u64);
    Some(OpticalCoord { lane_tile, x, y })
}

#[inline]
fn parse_u32_ascii(bytes: &[u8]) -> Option<u32> {
    if bytes.is_empty() {
        return None;
    }
    let mut val: u32 = 0;
    for &b in bytes {
        if !b.is_ascii_digit() {
            return None;
        }
        val = val.checked_mul(10)?.checked_add((b - b'0') as u32)?;
    }
    Some(val)
}

#[inline]
fn parse_i32_ascii(bytes: &[u8]) -> Option<i32> {
    parse_u32_ascii(bytes).and_then(|v| i32::try_from(v).ok())
}

/// Streaming single-stream FASTQ reader.
pub struct FastqReader {
    inner: AutoReader,
    line_buf: Vec<u8>,
    record_idx: u64,
}

impl FastqReader {
    pub fn open<P: AsRef<Path>>(path: P) -> io::Result<Self> {
        Ok(Self {
            inner: AutoReader::open(path)?,
            line_buf: Vec::with_capacity(512),
            record_idx: 0,
        })
    }

    /// Read the next FASTQ record, returning `Ok(None)` cleanly on EOF.
    pub fn next_record(&mut self) -> io::Result<Option<FastqRecord>> {
        // Line 1: @header (skip blank trailing lines at EOF)
        loop {
            let n = self.inner.read_line_bytes(&mut self.line_buf)?;
            if n == 0 {
                return Ok(None);
            }
            if !self.line_buf.is_empty() {
                break;
            }
        }
        if self.line_buf[0] != b'@' {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "expected '@' at start of FASTQ record {} (got byte {})",
                    self.record_idx + 1,
                    self.line_buf[0]
                ),
            ));
        }
        let header = self.line_buf[1..].to_vec();

        // Line 2: sequence
        let n2 = self.inner.read_line_bytes(&mut self.line_buf)?;
        if n2 == 0 {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                format!("truncated FASTQ sequence at record {}", self.record_idx + 1),
            ));
        }
        let mut seq = self.line_buf.clone();
        for b in &mut seq {
            *b = b.to_ascii_uppercase();
        }

        // Line 3: '+' separator
        let n3 = self.inner.read_line_bytes(&mut self.line_buf)?;
        if n3 == 0 || self.line_buf.first() != Some(&b'+') {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("expected '+' line at FASTQ record {}", self.record_idx + 1),
            ));
        }

        // Line 4: quality
        let n4 = self.inner.read_line_bytes(&mut self.line_buf)?;
        if n4 == 0 {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                format!("truncated FASTQ quality at record {}", self.record_idx + 1),
            ));
        }
        let qual = self.line_buf.clone();
        if seq.len() != qual.len() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "sequence/quality length mismatch at record {} ({} vs {})",
                    self.record_idx + 1,
                    seq.len(),
                    qual.len()
                ),
            ));
        }

        self.record_idx += 1;
        Ok(Some(FastqRecord { header, seq, qual }))
    }

    /// Read up to `limit` records into a Vec.
    pub fn read_batch(&mut self, limit: usize) -> io::Result<Vec<FastqRecord>> {
        let mut out = Vec::with_capacity(limit);
        for _ in 0..limit {
            match self.next_record()? {
                Some(rec) => out.push(rec),
                None => break,
            }
        }
        Ok(out)
    }
}

/// Reverse complement a DNA sequence into a new Vec.
#[cfg(test)]
#[inline]
pub fn revcomp(seq: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(seq.len());
    for &b in seq.iter().rev() {
        out.push(comp_base(b));
    }
    out
}

#[inline]
pub fn comp_base(b: u8) -> u8 {
    match b {
        b'A' | b'a' => b'T',
        b'C' | b'c' => b'G',
        b'G' | b'g' => b'C',
        b'T' | b't' => b'A',
        _ => b'N',
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_sra_and_illumina_pair_matching() {
        // Mixed SRA /1 vs space-comment header (ERR15799235 style)
        assert!(pairs_match(
            b"ERR15799235.1/1",
            b"ERR15799235.1 NS500198:285:H25TLBGX5:1:11101:21857:1050 length=132"
        ));
        // Identical SRA headers (SRR19116071 style)
        assert!(pairs_match(
            b"SRR19116071.42 42 length=151",
            b"SRR19116071.42 42 length=151"
        ));
        // Native Illumina Casava 1.8
        assert!(pairs_match(
            b"A00123:45:HXYZDSXX:1:1101:1234:5678 1:N:0:ATCACG",
            b"A00123:45:HXYZDSXX:1:1101:1234:5678 2:N:0:ATCACG"
        ));
        // Genuine mismatch
        assert!(!pairs_match(b"SRR19116071.1/1", b"SRR19116071.2/2"));
    }

    #[test]
    fn test_optical_coord_parsing() {
        let native = parse_illumina_coord(b"A00123:45:HXYZDSXX:1:1101:1234:5678 1:N:0:ATCACG");
        assert!(native.is_some());
        let c = native.unwrap();
        assert_eq!(c.x, 1234);
        assert_eq!(c.y, 5678);

        // SRA headers safely return None
        assert!(parse_illumina_coord(b"ERR15799235.1/1").is_none());
        assert!(parse_illumina_coord(b"SRR19116071.1 1 length=151").is_none());
    }
}
