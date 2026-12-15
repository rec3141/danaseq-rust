//! FASTA I/O with native `libz` gzip streaming and alphabet auto-detection.

use std::ffi::{c_char, c_int, c_uint, c_void, CStr, CString};
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::path::Path;

use crate::scoring::Alphabet;

#[link(name = "z")]
extern "C" {
    fn gzopen(path: *const c_char, mode: *const c_char) -> *mut c_void;
    fn gzbuffer(file: *mut c_void, size: c_uint) -> c_int;
    fn gzread(file: *mut c_void, buf: *mut c_void, len: c_uint) -> c_int;
    fn gzwrite(file: *mut c_void, buf: *const c_void, len: c_uint) -> c_int;
    fn gzflush(file: *mut c_void, flush: c_int) -> c_int;
    fn gzclose(file: *mut c_void) -> c_int;
    fn gzerror(file: *mut c_void, errnum: *mut c_int) -> *const c_char;
}

/// Streaming gzip reader backed by system `libz`.
pub struct GzReader {
    handle: *mut c_void,
}

impl GzReader {
    pub fn open(path: &Path) -> io::Result<Self> {
        let c_path = CString::new(path.to_string_lossy().as_bytes())
            .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "path contains NUL byte"))?;
        let c_mode = CString::new("rb").unwrap();
        let handle = unsafe { gzopen(c_path.as_ptr(), c_mode.as_ptr()) };
        if handle.is_null() {
            return Err(io::Error::new(
                io::ErrorKind::NotFound,
                format!("gzopen failed for {}", path.display()),
            ));
        }
        unsafe {
            gzbuffer(handle, 256 * 1024);
        }
        Ok(Self { handle })
    }
}

impl Read for GzReader {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }
        let len = buf.len().min(i32::MAX as usize) as c_uint;
        let n = unsafe { gzread(self.handle, buf.as_mut_ptr() as *mut c_void, len) };
        if n < 0 {
            let mut errnum: c_int = 0;
            let ptr = unsafe { gzerror(self.handle, &mut errnum) };
            let msg = if ptr.is_null() {
                "gzread error".to_string()
            } else {
                unsafe { std::ffi::CStr::from_ptr(ptr) }
                    .to_string_lossy()
                    .into_owned()
            };
            Err(io::Error::new(io::ErrorKind::Other, msg))
        } else if n == 0 {
            let mut errnum: c_int = 0;
            let ptr = unsafe { gzerror(self.handle, &mut errnum) };
            if errnum != 0 {
                let msg = if ptr.is_null() {
                    format!("truncated or corrupt gzip stream (zlib err {errnum})")
                } else {
                    unsafe { std::ffi::CStr::from_ptr(ptr) }
                        .to_string_lossy()
                        .into_owned()
                };
                return Err(io::Error::new(io::ErrorKind::UnexpectedEof, msg));
            }
            Ok(0)
        } else {
            Ok(n as usize)
        }
    }
}

impl Drop for GzReader {
    fn drop(&mut self) {
        if !self.handle.is_null() {
            unsafe {
                gzclose(self.handle);
            }
            self.handle = std::ptr::null_mut();
        }
    }
}

/// Streaming gzip writer backed by system `libz`.
pub struct GzWriter {
    handle: *mut c_void,
}

impl GzWriter {
    pub fn create(path: &Path) -> io::Result<Self> {
        let c_path = CString::new(path.to_string_lossy().as_bytes())
            .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "path contains NUL byte"))?;
        let c_mode = CString::new("wb6").unwrap();
        let handle = unsafe { gzopen(c_path.as_ptr(), c_mode.as_ptr()) };
        if handle.is_null() {
            return Err(io::Error::new(
                io::ErrorKind::Other,
                format!("gzopen write failed for {}", path.display()),
            ));
        }
        unsafe {
            gzbuffer(handle, 256 * 1024);
        }
        Ok(Self { handle })
    }

    fn last_gz_error(&self) -> io::Error {
        let mut errnum: c_int = 0;
        let msg = unsafe {
            let ptr = gzerror(self.handle, &mut errnum);
            if ptr.is_null() {
                "unknown zlib error".to_string()
            } else {
                CStr::from_ptr(ptr).to_string_lossy().into_owned()
            }
        };
        io::Error::new(io::ErrorKind::Other, format!("zlib error ({errnum}): {msg}"))
    }

    /// Explicitly close the gzip stream and propagate any flush or close error.
    pub fn finish(mut self) -> io::Result<()> {
        if !self.handle.is_null() {
            let h = self.handle;
            self.handle = std::ptr::null_mut();
            let rc = unsafe { gzclose(h) };
            if rc != 0 {
                return Err(io::Error::new(
                    io::ErrorKind::Other,
                    format!("gzclose failed with status {rc}"),
                ));
            }
        }
        Ok(())
    }
}

impl Write for GzWriter {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }
        if self.handle.is_null() {
            return Err(io::Error::new(
                io::ErrorKind::BrokenPipe,
                "gzip writer is already closed",
            ));
        }
        let len = buf.len().min(i32::MAX as usize) as c_uint;
        let n = unsafe { gzwrite(self.handle, buf.as_ptr() as *const c_void, len) };
        if n <= 0 {
            Err(self.last_gz_error())
        } else {
            Ok(n as usize)
        }
    }

    fn flush(&mut self) -> io::Result<()> {
        if self.handle.is_null() {
            return Ok(());
        }
        // Z_SYNC_FLUSH (2) pushes pending compressed output to the OS descriptor so errors surface on flush.
        let rc = unsafe { gzflush(self.handle, 2) };
        if rc != 0 {
            Err(self.last_gz_error())
        } else {
            Ok(())
        }
    }
}

impl Drop for GzWriter {
    fn drop(&mut self) {
        if !self.handle.is_null() {
            unsafe {
                gzclose(self.handle);
            }
            self.handle = std::ptr::null_mut();
        }
    }
}

/// Single FASTA record preserving header and exact ungapped residue bytes.
#[derive(Clone, Debug)]
pub struct FastaRecord {
    /// Sequence identifier (first whitespace-delimited token after `>`).
    pub id: String,
    /// Full header line after `>` (excluding leading `>` and trailing newline).
    pub header: String,
    /// Raw ungapped sequence bytes in original case.
    pub seq: Vec<u8>,
}

/// Detects whether a file begins with the gzip magic header (`1f 8b`).
fn is_gzip_file(path: &Path) -> io::Result<bool> {
    let mut f = File::open(path)?;
    let mut magic = [0u8; 2];
    let n = f.read(&mut magic)?;
    Ok(n == 2 && magic == [0x1f, 0x8b])
}

/// Reads FASTA records from a plain or gzipped file, or stdin when `path` is `"-"`.
/// Strips whitespace and any pre-existing gap characters (`'-'`, `'.'`) from sequences.
pub fn read_fasta(path: &Path) -> io::Result<Vec<FastaRecord>> {
    if path.as_os_str() == "-" {
        let stdin = io::stdin();
        let reader = BufReader::new(stdin.lock());
        return parse_fasta(reader);
    }
    if is_gzip_file(path)? {
        let reader = BufReader::with_capacity(256 * 1024, GzReader::open(path)?);
        parse_fasta(reader)
    } else {
        let reader = BufReader::with_capacity(256 * 1024, File::open(path)?);
        parse_fasta(reader)
    }
}

/// Parses FASTA records from any buffered reader.
pub fn parse_fasta<R: BufRead>(mut reader: R) -> io::Result<Vec<FastaRecord>> {
    let mut records = Vec::new();
    let mut cur_header: Option<String> = None;
    let mut cur_seq: Vec<u8> = Vec::new();
    let mut line = String::new();

    loop {
        line.clear();
        let n = reader.read_line(&mut line)?;
        if n == 0 {
            break;
        }
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        if let Some(rest) = trimmed.strip_prefix('>') {
            if let Some(hdr) = cur_header.take() {
                let id = hdr.split_whitespace().next().unwrap_or("").to_string();
                records.push(FastaRecord {
                    id,
                    header: hdr,
                    seq: std::mem::take(&mut cur_seq),
                });
            }
            cur_header = Some(rest.trim().to_string());
        } else {
            for &b in trimmed.as_bytes() {
                if !b.is_ascii_whitespace() && b != b'-' && b != b'.' {
                    cur_seq.push(b);
                }
            }
        }
    }

    if let Some(hdr) = cur_header {
        let id = hdr.split_whitespace().next().unwrap_or("").to_string();
        records.push(FastaRecord {
            id,
            header: hdr,
            seq: cur_seq,
        });
    }

    Ok(records)
}

/// Writes aligned FASTA records to a plain file, `.gz` file, or stdout (`"-"`).
/// Wraps sequence lines to `wrap` columns when `wrap > 0`.
pub fn write_aligned_fasta(
    path: &Path,
    headers: &[String],
    aligned_seqs: &[Vec<u8>],
    wrap: usize,
) -> io::Result<()> {
    assert_eq!(headers.len(), aligned_seqs.len());
    if path.as_os_str() == "-" {
        let stdout = io::stdout();
        let mut w = BufWriter::with_capacity(256 * 1024, stdout.lock());
        return write_aligned_to_writer(&mut w, headers, aligned_seqs, wrap);
    }
    let is_gz = path
        .to_str()
        .map(|s| s.ends_with(".gz"))
        .unwrap_or(false);
    if is_gz {
        let mut w = BufWriter::with_capacity(256 * 1024, GzWriter::create(path)?);
        write_aligned_to_writer(&mut w, headers, aligned_seqs, wrap)?;
        w.flush()?;
        let gz = w.into_inner().map_err(|e| e.into_error())?;
        gz.finish()
    } else {
        if let Some(parent) = path.parent() {
            if !parent.as_os_str().is_empty() {
                std::fs::create_dir_all(parent)?;
            }
        }
        let mut w = BufWriter::with_capacity(256 * 1024, File::create(path)?);
        write_aligned_to_writer(&mut w, headers, aligned_seqs, wrap)?;
        w.flush()
    }
}

fn write_aligned_to_writer<W: Write>(
    w: &mut W,
    headers: &[String],
    aligned_seqs: &[Vec<u8>],
    wrap: usize,
) -> io::Result<()> {
    for (hdr, seq) in headers.iter().zip(aligned_seqs.iter()) {
        w.write_all(b">")?;
        w.write_all(hdr.as_bytes())?;
        w.write_all(b"\n")?;
        if wrap == 0 {
            w.write_all(seq)?;
            w.write_all(b"\n")?;
        } else {
            for chunk in seq.chunks(wrap) {
                w.write_all(chunk)?;
                w.write_all(b"\n")?;
            }
        }
    }
    Ok(())
}

/// Automatically infers `Alphabet::Dna` vs `Alphabet::Protein` from residue composition.
/// Classifies as DNA when at least 85% of sampled residues belong to `{A, C, G, T, U, N}`.
pub fn detect_alphabet(records: &[FastaRecord]) -> Alphabet {
    let mut total: u64 = 0;
    let mut dna_like: u64 = 0;
    let mut prot_only: u64 = 0;
    let sample_cap: u64 = 100_000;

    'outer: for rec in records {
        for &b in &rec.seq {
            let u = b.to_ascii_uppercase();
            if !u.is_ascii_alphabetic() {
                continue;
            }
            total += 1;
            match u {
                b'A' | b'C' | b'G' | b'T' | b'U' | b'N' => dna_like += 1,
                b'E' | b'F' | b'I' | b'L' | b'P' | b'Q' | b'Z' | b'X' => prot_only += 1,
                _ => {}
            }
            if total >= sample_cap {
                break 'outer;
            }
        }
    }

    if total == 0 {
        return Alphabet::Dna;
    }
    let dna_frac = dna_like as f64 / total as f64;
    let prot_frac = prot_only as f64 / total as f64;
    if dna_frac >= 0.85 && prot_frac < 0.05 {
        Alphabet::Dna
    } else {
        Alphabet::Protein
    }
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
