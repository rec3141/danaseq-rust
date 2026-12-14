//! Indexed FASTA reader (`.fai` auto-reuse/build) and IUPAC reverse-complement utilities.

use std::collections::HashMap;
use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::os::unix::fs::FileExt;
use std::path::Path;

/// Single FASTA index (`.fai`) record.
#[derive(Debug, Clone)]
pub struct FaiEntry {
    pub name: String,
    pub length: u64,
    pub offset: u64,
    pub line_bases: u64,
    pub line_width: u64,
}

/// 256-byte DNA/IUPAC complement lookup table preserving case.
const COMP_LUT: [u8; 256] = {
    let mut t = [0u8; 256];
    let mut i = 0usize;
    while i < 256 {
        t[i] = i as u8;
        i += 1;
    }
    t[b'A' as usize] = b'T';
    t[b'T' as usize] = b'A';
    t[b'U' as usize] = b'A';
    t[b'C' as usize] = b'G';
    t[b'G' as usize] = b'C';
    t[b'R' as usize] = b'Y';
    t[b'Y' as usize] = b'R';
    t[b'S' as usize] = b'S';
    t[b'W' as usize] = b'W';
    t[b'K' as usize] = b'M';
    t[b'M' as usize] = b'K';
    t[b'B' as usize] = b'V';
    t[b'V' as usize] = b'B';
    t[b'D' as usize] = b'H';
    t[b'H' as usize] = b'D';
    t[b'N' as usize] = b'N';

    t[b'a' as usize] = b't';
    t[b't' as usize] = b'a';
    t[b'u' as usize] = b'a';
    t[b'c' as usize] = b'g';
    t[b'g' as usize] = b'c';
    t[b'r' as usize] = b'y';
    t[b'y' as usize] = b'r';
    t[b's' as usize] = b's';
    t[b'w' as usize] = b'w';
    t[b'k' as usize] = b'm';
    t[b'm' as usize] = b'k';
    t[b'b' as usize] = b'v';
    t[b'v' as usize] = b'b';
    t[b'd' as usize] = b'h';
    t[b'h' as usize] = b'd';
    t[b'n' as usize] = b'n';
    t
};

/// Writes the reverse complement of `src` into `dst`.
#[inline]
pub fn revcomp_into(src: &[u8], dst: &mut Vec<u8>) {
    dst.clear();
    dst.reserve(src.len());
    for &b in src.iter().rev() {
        dst.push(COMP_LUT[b as usize]);
    }
}

/// Reverse-complements `buf` in place; when `rna` is true, complements `A`/`a` to `U`/`u`.
#[inline]
pub fn revcomp_in_place(buf: &mut [u8], rna: bool) {
    buf.reverse();
    for b in buf.iter_mut() {
        let mut c = COMP_LUT[*b as usize];
        if rna {
            if c == b'T' {
                c = b'U';
            } else if c == b't' {
                c = b'u';
            }
        }
        *b = c;
    }
}

/// Builds a `.fai` index by scanning a FASTA file once.
pub fn build_fai(fasta_path: &str) -> io::Result<Vec<FaiEntry>> {
    let f = File::open(fasta_path)?;
    let mut reader = BufReader::with_capacity(512 * 1024, f);
    let mut entries = Vec::new();
    let mut buf = Vec::with_capacity(1024);
    let mut file_pos = 0u64;

    let mut cur_name: Option<String> = None;
    let mut cur_len = 0u64;
    let mut cur_off = 0u64;
    let mut cur_lb = 0u64;
    let mut cur_lw = 0u64;

    loop {
        buf.clear();
        let n = reader.read_until(b'\n', &mut buf)?;
        if n == 0 {
            break;
        }
        let line_start = file_pos;
        file_pos += n as u64;

        if buf[0] == b'>' {
            if let Some(name) = cur_name.take() {
                entries.push(FaiEntry {
                    name,
                    length: cur_len,
                    offset: cur_off,
                    line_bases: cur_lb,
                    line_width: cur_lw,
                });
            }
            let header = &buf[1..];
            let end_idx = header
                .iter()
                .position(|&b| b == b' ' || b == b'\t' || b == b'\r' || b == b'\n')
                .unwrap_or(header.len());
            cur_name = Some(String::from_utf8_lossy(&header[..end_idx]).into_owned());
            cur_len = 0;
            cur_off = file_pos;
            cur_lb = 0;
            cur_lw = 0;
        } else if cur_name.is_some() {
            let mut bases = n;
            while bases > 0 && (buf[bases - 1] == b'\n' || buf[bases - 1] == b'\r') {
                bases -= 1;
            }
            if bases == 0 {
                continue;
            }
            if cur_lb == 0 {
                cur_off = line_start;
                cur_lb = bases as u64;
                cur_lw = n as u64;
            }
            cur_len += bases as u64;
        }
    }

    if let Some(name) = cur_name {
        entries.push(FaiEntry {
            name,
            length: cur_len,
            offset: cur_off,
            line_bases: cur_lb,
            line_width: cur_lw,
        });
    }

    Ok(entries)
}

/// Loads an existing `.fai` file from disk.
pub fn load_fai(fai_path: &str) -> io::Result<Vec<FaiEntry>> {
    let f = File::open(fai_path)?;
    let mut reader = BufReader::with_capacity(256 * 1024, f);
    let mut entries = Vec::new();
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
        let mut it = trimmed.split('\t');
        let Some(name) = it.next() else { continue };
        let Some(len_s) = it.next() else { continue };
        let Some(off_s) = it.next() else { continue };
        let Some(lb_s) = it.next() else { continue };
        let Some(lw_s) = it.next() else { continue };
        let parse_err = |_| io::Error::new(io::ErrorKind::InvalidData, "invalid .fai entry");
        entries.push(FaiEntry {
            name: name.to_owned(),
            length: len_s.parse().map_err(parse_err)?,
            offset: off_s.parse().map_err(parse_err)?,
            line_bases: lb_s.parse().map_err(parse_err)?,
            line_width: lw_s.parse().map_err(parse_err)?,
        });
    }
    Ok(entries)
}

/// Writes `.fai` entries to `fai_path`.
pub fn write_fai(fai_path: &str, entries: &[FaiEntry]) -> io::Result<()> {
    let f = File::create(fai_path)?;
    let mut w = BufWriter::with_capacity(256 * 1024, f);
    for e in entries {
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}",
            e.name, e.length, e.offset, e.line_bases, e.line_width
        )?;
    }
    w.flush()
}

/// Indexed FASTA sequence reader with single-contig memory caching.
pub struct IndexedFasta {
    file: File,
    pub entries: Vec<FaiEntry>,
    index: HashMap<String, usize>,
    cached_idx: Option<usize>,
    cached_seq: Vec<u8>,
    raw_scratch: Vec<u8>,
}

impl IndexedFasta {
    /// Opens a FASTA file, reusing `<fasta>.fai` when present or building it automatically.
    pub fn open(fasta_path: &str) -> io::Result<Self> {
        Self::open_with_options(fasta_path, false)
    }

    /// Opens a FASTA file; when `full_header` is true, full header lines (without trailing newline)
    /// are also indexed in addition to the short whitespace-delimited contig name.
    pub fn open_with_options(fasta_path: &str, full_header: bool) -> io::Result<Self> {
        let fai_path = format!("{fasta_path}.fai");
        let entries = if Path::new(&fai_path).exists() {
            match load_fai(&fai_path) {
                Ok(e) if !e.is_empty() => e,
                _ => {
                    let e = build_fai(fasta_path)?;
                    let _ = write_fai(&fai_path, &e);
                    e
                }
            }
        } else {
            let e = build_fai(fasta_path)?;
            // Persist index alongside FASTA when the directory is writable.
            let _ = write_fai(&fai_path, &e);
            e
        };
        let mut index = HashMap::with_capacity(entries.len());
        for (i, e) in entries.iter().enumerate() {
            index.insert(e.name.clone(), i);
        }
        if full_header {
            let f = File::open(fasta_path)?;
            let mut reader = BufReader::with_capacity(256 * 1024, f);
            let mut buf = Vec::with_capacity(512);
            let mut entry_idx = 0usize;
            loop {
                buf.clear();
                let n = reader.read_until(b'\n', &mut buf)?;
                if n == 0 {
                    break;
                }
                if buf[0] == b'>' {
                    let mut end = buf.len();
                    while end > 1 && (buf[end - 1] == b'\n' || buf[end - 1] == b'\r') {
                        end -= 1;
                    }
                    let full = String::from_utf8_lossy(&buf[1..end]).into_owned();
                    if entry_idx < entries.len() {
                        index.entry(full).or_insert(entry_idx);
                    }
                    entry_idx += 1;
                }
            }
        }
        let file = File::open(fasta_path)?;
        Ok(Self {
            file,
            entries,
            index,
            cached_idx: None,
            cached_seq: Vec::new(),
            raw_scratch: Vec::new(),
        })
    }

    pub fn get_entry(&self, chrom: &str) -> Option<(usize, &FaiEntry)> {
        let &idx = self.index.get(chrom)?;
        Some((idx, &self.entries[idx]))
    }

    /// Reads exact byte range from `file` at `offset` into `buf`.
    fn read_exact_at(file: &File, offset: u64, buf: &mut [u8]) -> io::Result<usize> {
        let mut total = 0usize;
        while total < buf.len() {
            let n = file.read_at(&mut buf[total..], offset + total as u64)?;
            if n == 0 {
                break;
            }
            total += n;
        }
        Ok(total)
    }

    /// Extracts `[start, end)` from `chrom` into `out`, applying reverse complement if `revcomp`.
    /// Returns `Ok(true)` if the sequence was extracted, or `Ok(false)` if chrom/coords are invalid.
    pub fn fetch(
        &mut self,
        chrom: &str,
        start: u64,
        end: u64,
        revcomp: bool,
        out: &mut Vec<u8>,
    ) -> io::Result<bool> {
        let Some(&idx) = self.index.get(chrom) else {
            return Ok(false);
        };
        let entry = &self.entries[idx];
        if start >= end || start >= entry.length {
            return Ok(false);
        }
        let clamped_end = end.min(entry.length);
        let req_len = (clamped_end - start) as usize;

        // Cache contigs up to 2 MB on first access to eliminate repeated syscalls per gene.
        const CACHE_LIMIT: u64 = 2_000_000;
        if entry.length <= CACHE_LIMIT {
            if self.cached_idx != Some(idx) {
                let len = entry.length;
                let lb = entry.line_bases.max(1);
                let lw = entry.line_width.max(lb);
                let full_lines = len / lb;
                let rem = len % lb;
                let byte_span = (full_lines * lw + rem) as usize;
                self.raw_scratch.resize(byte_span, 0);
                let n_read = Self::read_exact_at(&self.file, entry.offset, &mut self.raw_scratch)?;
                self.cached_seq.clear();
                self.cached_seq.reserve(len as usize);
                if lb == lw {
                    self.cached_seq.extend_from_slice(&self.raw_scratch[..n_read]);
                } else {
                    for &b in &self.raw_scratch[..n_read] {
                        if b != b'\n' && b != b'\r' {
                            self.cached_seq.push(b);
                        }
                    }
                }
                self.cached_idx = Some(idx);
            }
            let s = start as usize;
            let e = (clamped_end as usize).min(self.cached_seq.len());
            let slice = &self.cached_seq[s..e];
            if revcomp {
                revcomp_into(slice, out);
            } else {
                out.clear();
                out.extend_from_slice(slice);
            }
            return Ok(true);
        }

        // Targeted direct `.fai` slice for large contigs/chromosomes.
        let lb = entry.line_bases.max(1);
        let lw = entry.line_width.max(lb);
        let start_byte = entry.offset + (start / lb) * lw + (start % lb);
        let end_pos = clamped_end - 1;
        let end_byte = entry.offset + (end_pos / lb) * lw + (end_pos % lb) + 1;
        let byte_span = (end_byte - start_byte) as usize;
        self.raw_scratch.resize(byte_span, 0);
        let n_read = Self::read_exact_at(&self.file, start_byte, &mut self.raw_scratch)?;

        if !revcomp {
            out.clear();
            out.reserve(req_len);
            for &b in &self.raw_scratch[..n_read] {
                if b != b'\n' && b != b'\r' {
                    out.push(b);
                }
            }
        } else {
            let mut tmp = Vec::with_capacity(req_len);
            for &b in &self.raw_scratch[..n_read] {
                if b != b'\n' && b != b'\r' {
                    tmp.push(b);
                }
            }
            revcomp_into(&tmp, out);
        }
        Ok(true)
    }

    /// Removes the `.fai` file if needed (helper for tests).
    #[allow(dead_code)]
    pub fn remove_fai(fasta_path: &str) {
        let _ = fs::remove_file(format!("{fasta_path}.fai"));
    }
}
