use std::ffi::{c_char, c_int, c_uint, c_void, CString};
use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, Read};
use std::os::unix::ffi::OsStrExt;
use std::path::{Path, PathBuf};

#[link(name = "z")]
extern "C" {
    fn gzopen(path: *const c_char, mode: *const c_char) -> *mut c_void;
    fn gzread(file: *mut c_void, buf: *mut c_void, len: c_uint) -> c_int;
    fn gzclose(file: *mut c_void) -> c_int;
    fn gzerror(file: *mut c_void, errnum: *mut c_int) -> *const c_char;
    fn gzbuffer(file: *mut c_void, size: c_uint) -> c_int;
}

/// Streaming gzip reader backed by system libz.
pub struct GzReader {
    handle: *mut c_void,
}

impl GzReader {
    pub fn open(path: &Path) -> io::Result<Self> {
        let c_path = CString::new(path.as_os_str().as_bytes())
            .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "path contains interior NUL"))?;
        let mode = b"rb\0";
        let handle = unsafe { gzopen(c_path.as_ptr(), mode.as_ptr() as *const c_char) };
        if handle.is_null() {
            return Err(io::Error::last_os_error());
        }
        unsafe {
            gzbuffer(handle, 1 << 18);
        }
        Ok(Self { handle })
    }
}

impl Read for GzReader {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }
        let max_len = buf.len().min(c_int::MAX as usize) as c_uint;
        let n = unsafe { gzread(self.handle, buf.as_mut_ptr() as *mut c_void, max_len) };
        if n < 0 {
            let mut errnum: c_int = 0;
            let ptr = unsafe { gzerror(self.handle, &mut errnum) };
            let msg = if ptr.is_null() {
                "zlib gzread failed".to_string()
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

/// Transparent reader for plain and gzip-compressed files.
pub enum AnyReader {
    Plain(File),
    Gzip(GzReader),
}

impl AnyReader {
    /// Opens a file, detecting gzip compression from its magic bytes.
    pub fn open(path: &Path) -> io::Result<Self> {
        let mut f = File::open(path)?;
        let mut magic = [0u8; 2];
        let n = f.read(&mut magic)?;
        drop(f);
        if n == 2 && magic == [0x1f, 0x8b] {
            Ok(AnyReader::Gzip(GzReader::open(path)?))
        } else {
            Ok(AnyReader::Plain(File::open(path)?))
        }
    }
}

impl Read for AnyReader {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        match self {
            AnyReader::Plain(f) => f.read(buf),
            AnyReader::Gzip(g) => g.read(buf),
        }
    }
}

/// Sequence record returned by streaming FASTA/FASTQ readers.
pub struct SeqRecord {
    pub id: String,
    pub seq: Vec<u8>,
}

/// Streaming FASTA and FASTQ reader supporting plain and gzipped files.
pub struct SeqReader {
    reader: BufReader<AnyReader>,
    line_buf: Vec<u8>,
    pending_header: Option<String>,
    is_fastq: Option<bool>,
}

impl SeqReader {
    pub fn open(path: &Path) -> Result<Self, String> {
        let raw = AnyReader::open(path)
            .map_err(|e| format!("Failed to open sequence file {}: {}", path.display(), e))?;
        Ok(Self {
            reader: BufReader::with_capacity(1 << 19, raw),
            line_buf: Vec::with_capacity(8192),
            pending_header: None,
            is_fastq: None,
        })
    }

    /// Reads the next sequence record into `out_id` and `out_seq`, returning `Ok(false)` at EOF.
    pub fn next_record(&mut self, out_id: &mut String, out_seq: &mut Vec<u8>) -> Result<bool, String> {
        out_id.clear();
        out_seq.clear();

        if self.is_fastq.is_none() {
            loop {
                self.line_buf.clear();
                let n = self
                    .reader
                    .read_until(b'\n', &mut self.line_buf)
                    .map_err(|e| format!("Read error: {}", e))?;
                if n == 0 {
                    return Ok(false);
                }
                let trimmed = trim_ascii(&self.line_buf);
                if trimmed.is_empty() {
                    continue;
                }
                if trimmed[0] == b'>' {
                    self.is_fastq = Some(false);
                    self.pending_header = Some(first_token(&trimmed[1..]));
                    break;
                } else if trimmed[0] == b'@' {
                    self.is_fastq = Some(true);
                    self.pending_header = Some(first_token(&trimmed[1..]));
                    break;
                } else {
                    return Err("Unrecognized sequence format (expected '>' FASTA or '@' FASTQ)".to_string());
                }
            }
        }

        if self.is_fastq == Some(true) {
            return self.next_fastq(out_id, out_seq);
        }
        self.next_fasta(out_id, out_seq)
    }

    fn next_fasta(&mut self, out_id: &mut String, out_seq: &mut Vec<u8>) -> Result<bool, String> {
        let Some(header) = self.pending_header.take() else {
            return Ok(false);
        };
        out_id.push_str(&header);

        loop {
            self.line_buf.clear();
            let n = self
                .reader
                .read_until(b'\n', &mut self.line_buf)
                .map_err(|e| format!("FASTA read error: {}", e))?;
            if n == 0 {
                break;
            }
            let trimmed = trim_ascii(&self.line_buf);
            if trimmed.is_empty() {
                continue;
            }
            if trimmed[0] == b'>' {
                self.pending_header = Some(first_token(trim_ascii(&trimmed[1..])));
                break;
            }
            if trimmed[0] == b'@' || trimmed[0] == b'+' {
                return Err(format!(
                    "Malformed FASTA: unexpected '{}' line inside sequence",
                    trimmed[0] as char
                ));
            }
            for &b in &self.line_buf {
                if b > b' ' {
                    if !(b.is_ascii_alphabetic() || matches!(b, b'-' | b'*')) {
                        return Err(format!(
                            "Malformed FASTA: unexpected sequence byte '{}' (0x{:02x})",
                            b as char, b
                        ));
                    }
                    out_seq.push(b);
                }
            }
        }
        Ok(true)
    }

    fn next_fastq(&mut self, out_id: &mut String, out_seq: &mut Vec<u8>) -> Result<bool, String> {
        if let Some(header) = self.pending_header.take() {
            out_id.push_str(&header);
        } else {
            loop {
                self.line_buf.clear();
                let n = self
                    .reader
                    .read_until(b'\n', &mut self.line_buf)
                    .map_err(|e| format!("FASTQ header read error: {}", e))?;
                if n == 0 {
                    return Ok(false);
                }
                let trimmed = trim_ascii(&self.line_buf);
                if trimmed.is_empty() {
                    continue;
                }
                if trimmed[0] != b'@' {
                    return Err("Malformed FASTQ: expected '@' header line".to_string());
                }
                out_id.push_str(&first_token(&trimmed[1..]));
                break;
            }
        }

        // Sequence line
        self.line_buf.clear();
        let n = self
            .reader
            .read_until(b'\n', &mut self.line_buf)
            .map_err(|e| format!("FASTQ sequence read error: {}", e))?;
        if n == 0 {
            return Err("Truncated FASTQ record before sequence".to_string());
        }
        let seq_line = strip_eol_slice(&self.line_buf);
        out_seq.extend_from_slice(seq_line);

        // '+' separator line
        self.line_buf.clear();
        let n = self
            .reader
            .read_until(b'\n', &mut self.line_buf)
            .map_err(|e| format!("FASTQ separator read error: {}", e))?;
        if n == 0 {
            return Err("Truncated FASTQ record before '+' line".to_string());
        }
        let sep_line = strip_eol_slice(&self.line_buf);
        if sep_line.first() != Some(&b'+') {
            return Err("Malformed FASTQ: expected '+' separator line".to_string());
        }

        // Quality line
        self.line_buf.clear();
        let n = self
            .reader
            .read_until(b'\n', &mut self.line_buf)
            .map_err(|e| format!("FASTQ quality read error: {}", e))?;
        if n == 0 {
            return Err("Truncated FASTQ record before quality line".to_string());
        }
        let qual_line = strip_eol_slice(&self.line_buf);
        if qual_line.len() != out_seq.len() {
            return Err(format!(
                "Malformed FASTQ: sequence length ({}) != quality length ({})",
                out_seq.len(),
                qual_line.len()
            ));
        }

        Ok(true)
    }

    /// Reads up to `max_records` or `max_bytes` into a batch, returning empty Vec at EOF.
    pub fn read_batch(
        &mut self,
        max_records: usize,
        max_bytes: usize,
    ) -> Result<Vec<SeqRecord>, String> {
        let mut batch = Vec::with_capacity(max_records.min(256));
        let mut total_bytes = 0usize;
        let mut id = String::new();
        let mut seq = Vec::new();
        while batch.len() < max_records && (batch.is_empty() || total_bytes < max_bytes) {
            if !self.next_record(&mut id, &mut seq)? {
                break;
            }
            total_bytes += seq.len();
            batch.push(SeqRecord {
                id: std::mem::take(&mut id),
                seq: std::mem::take(&mut seq),
            });
        }
        Ok(batch)
    }
}

fn strip_eol_slice(mut s: &[u8]) -> &[u8] {
    while let Some(&last) = s.last() {
        if last == b'\n' || last == b'\r' {
            s = &s[..s.len() - 1];
        } else {
            break;
        }
    }
    s
}

fn trim_ascii(mut s: &[u8]) -> &[u8] {
    while let Some(&first) = s.first() {
        if first <= b' ' {
            s = &s[1..];
        } else {
            break;
        }
    }
    while let Some(&last) = s.last() {
        if last <= b' ' {
            s = &s[..s.len() - 1];
        } else {
            break;
        }
    }
    s
}

fn first_token(s: &[u8]) -> String {
    let tok = s
        .split(|&b| b == b' ' || b == b'\t')
        .next()
        .unwrap_or(b"");
    String::from_utf8_lossy(tok).into_owned()
}

/// Returns true if the filename has a recognized FASTA/FASTQ extension (plain or `.gz`).
pub fn is_seq_file(path: &Path) -> bool {
    let Some(name) = path.file_name().and_then(|s| s.to_str()) else {
        return false;
    };
    let lower = name.to_ascii_lowercase();
    let stem = lower.strip_suffix(".gz").unwrap_or(&lower);
    matches!(
        Path::new(stem).extension().and_then(|e| e.to_str()),
        Some("fa" | "fna" | "fasta" | "ffn" | "fas" | "fq" | "fastq")
    )
}

/// Extracts a clean genome identifier by stripping `.gz` and sequence extensions.
pub fn genome_id_from_path(path: &Path) -> String {
    let name = path
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("unknown");
    let without_gz = if name.to_ascii_lowercase().ends_with(".gz") {
        &name[..name.len() - 3]
    } else {
        name
    };
    let lower = without_gz.to_ascii_lowercase();
    for ext in [".fasta", ".fastq", ".fna", ".ffn", ".fas", ".fa", ".fq"] {
        if lower.ends_with(ext) && without_gz.len() > ext.len() {
            return without_gz[..without_gz.len() - ext.len()].to_string();
        }
    }
    without_gz.to_string()
}

/// Collects sequence files from directories and explicit paths in deterministic sorted order.
pub fn collect_seq_files(dirs: &[PathBuf], files: &[PathBuf]) -> Result<Vec<PathBuf>, String> {
    let mut out = Vec::new();
    for dir in dirs {
        let entries = fs::read_dir(dir)
            .map_err(|e| format!("Failed to read directory {}: {}", dir.display(), e))?;
        let mut dir_files = Vec::new();
        for entry in entries {
            let entry = entry.map_err(|e| format!("Directory entry error: {}", e))?;
            let path = entry.path();
            if path.is_file() && is_seq_file(&path) {
                dir_files.push(path);
            }
        }
        dir_files.sort();
        out.extend(dir_files);
    }
    for f in files {
        if !f.is_file() {
            return Err(format!("Sequence file not found: {}", f.display()));
        }
        out.push(f.clone());
    }
    Ok(out)
}
