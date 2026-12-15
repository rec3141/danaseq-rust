//! Streaming gzip (`libz`) and plain-text FASTA/FASTQ readers and writers.

use std::ffi::{CStr, CString};
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::os::raw::{c_char, c_int, c_uint, c_void};
use std::path::{Component, Path, PathBuf};

#[link(name = "z")]
extern "C" {
    fn gzopen(path: *const c_char, mode: *const c_char) -> *mut c_void;
    fn gzbuffer(file: *mut c_void, size: c_uint) -> c_int;
    fn gzread(file: *mut c_void, buf: *mut c_void, len: c_uint) -> c_int;
    fn gzwrite(file: *mut c_void, buf: *const c_void, len: c_uint) -> c_int;
    fn gzclose(file: *mut c_void) -> c_int;
    fn gzerror(file: *mut c_void, errnum: *mut c_int) -> *const c_char;
}

const IO_BUF_SIZE: usize = 256 * 1024;

/// Streaming gzip reader backed by system `libz`.
pub struct GzReader {
    handle: *mut c_void,
}

unsafe impl Send for GzReader {}

impl GzReader {
    pub fn open<P: AsRef<Path>>(path: P) -> io::Result<Self> {
        let p_str = path
            .as_ref()
            .to_str()
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "non-UTF-8 path"))?;
        let c_path = CString::new(p_str)
            .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "path contains NUL byte"))?;
        let c_mode = CString::new("rb").unwrap();
        let handle = unsafe { gzopen(c_path.as_ptr(), c_mode.as_ptr()) };
        if handle.is_null() {
            return Err(io::Error::last_os_error());
        }
        unsafe {
            gzbuffer(handle, IO_BUF_SIZE as c_uint);
        }
        Ok(Self { handle })
    }
}

impl Read for GzReader {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }
        let max_len = buf.len().min(i32::MAX as usize) as c_uint;
        let n = unsafe { gzread(self.handle, buf.as_mut_ptr() as *mut c_void, max_len) };
        if n < 0 {
            let mut errnum: c_int = 0;
            let msg = unsafe {
                let ptr = gzerror(self.handle, &mut errnum);
                if ptr.is_null() {
                    "zlib read error".to_string()
                } else {
                    CStr::from_ptr(ptr).to_string_lossy().into_owned()
                }
            };
            return Err(io::Error::new(io::ErrorKind::Other, msg));
        }
        if n == 0 {
            let mut errnum: c_int = 0;
            let ptr = unsafe { gzerror(self.handle, &mut errnum) };
            if errnum != 0 {
                let msg = if ptr.is_null() {
                    format!("truncated or corrupt gzip stream (zlib err {errnum})")
                } else {
                    unsafe { CStr::from_ptr(ptr) }.to_string_lossy().into_owned()
                };
                return Err(io::Error::new(io::ErrorKind::UnexpectedEof, msg));
            }
        }
        Ok(n as usize)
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
    closed: bool,
}

unsafe impl Send for GzWriter {}

impl GzWriter {
    pub fn create<P: AsRef<Path>>(path: P, level: u8) -> io::Result<Self> {
        let p_str = path
            .as_ref()
            .to_str()
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "non-UTF-8 path"))?;
        let c_path = CString::new(p_str)
            .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "path contains NUL byte"))?;
        let mode_str = format!("wb{}", level.clamp(1, 9));
        let c_mode = CString::new(mode_str).unwrap();
        let handle = unsafe { gzopen(c_path.as_ptr(), c_mode.as_ptr()) };
        if handle.is_null() {
            return Err(io::Error::last_os_error());
        }
        unsafe {
            gzbuffer(handle, IO_BUF_SIZE as c_uint);
        }
        Ok(Self {
            handle,
            closed: false,
        })
    }

    pub fn finish(&mut self) -> io::Result<()> {
        if !self.closed && !self.handle.is_null() {
            let rc = unsafe { gzclose(self.handle) };
            self.handle = std::ptr::null_mut();
            self.closed = true;
            if rc != 0 {
                return Err(io::Error::new(
                    io::ErrorKind::Other,
                    format!("gzclose failed with code {rc}"),
                ));
            }
        }
        Ok(())
    }
}

impl Write for GzWriter {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        if self.closed || self.handle.is_null() {
            return Err(io::Error::new(
                io::ErrorKind::BrokenPipe,
                "gzip writer already closed",
            ));
        }
        if buf.is_empty() {
            return Ok(0);
        }
        let max_len = buf.len().min(i32::MAX as usize) as c_uint;
        let n = unsafe { gzwrite(self.handle, buf.as_ptr() as *const c_void, max_len) };
        if n <= 0 {
            let mut errnum: c_int = 0;
            let msg = unsafe {
                let ptr = gzerror(self.handle, &mut errnum);
                if ptr.is_null() {
                    "zlib write error".to_string()
                } else {
                    CStr::from_ptr(ptr).to_string_lossy().into_owned()
                }
            };
            return Err(io::Error::new(io::ErrorKind::Other, msg));
        }
        Ok(n as usize)
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

impl Drop for GzWriter {
    fn drop(&mut self) {
        let _ = self.finish();
    }
}

/// Return true if `path` starts with the two-byte gzip magic header (`0x1f 0x8b`).
pub fn is_gzip_file<P: AsRef<Path>>(path: P) -> io::Result<bool> {
    let mut f = File::open(path)?;
    let mut magic = [0u8; 2];
    let n = f.read(&mut magic)?;
    Ok(n == 2 && magic == [0x1f, 0x8b])
}

pub fn is_stdin_spec(path: &str) -> bool {
    let lower = path.to_ascii_lowercase();
    lower == "-"
        || lower == "stdin"
        || lower.starts_with("stdin.")
}

pub fn is_stdout_spec(path: &str) -> bool {
    let lower = path.to_ascii_lowercase();
    lower == "-"
        || lower == "stdout"
        || lower.starts_with("stdout.")
}

/// Open a buffered reader, auto-detecting gzip compression by magic bytes.
pub fn open_reader(path: &str) -> io::Result<Box<dyn BufRead + Send>> {
    if is_stdin_spec(path) {
        return Ok(Box::new(BufReader::with_capacity(IO_BUF_SIZE, io::stdin())));
    }
    if is_gzip_file(path)? {
        let gz = GzReader::open(path)?;
        Ok(Box::new(BufReader::with_capacity(IO_BUF_SIZE, gz)))
    } else {
        let f = File::open(path)?;
        Ok(Box::new(BufReader::with_capacity(IO_BUF_SIZE, f)))
    }
}

/// Output writer supporting stdout, plain files, and gzip files with explicit finalization.
pub enum OutputWriter {
    Plain(BufWriter<File>),
    Stdout(BufWriter<io::Stdout>),
    Gzip(BufWriter<GzWriter>),
}

impl OutputWriter {
    /// Flushes buffered bytes and closes gzip streams, propagating any I/O or `gzclose` error.
    pub fn finish(&mut self) -> io::Result<()> {
        match self {
            Self::Plain(w) => w.flush(),
            Self::Stdout(w) => w.flush(),
            Self::Gzip(w) => {
                w.flush()?;
                w.get_mut().finish()
            }
        }
    }
}

impl Write for OutputWriter {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        match self {
            Self::Plain(w) => w.write(buf),
            Self::Stdout(w) => w.write(buf),
            Self::Gzip(w) => w.write(buf),
        }
    }

    fn flush(&mut self) -> io::Result<()> {
        match self {
            Self::Plain(w) => w.flush(),
            Self::Stdout(w) => w.flush(),
            Self::Gzip(w) => w.flush(),
        }
    }
}

/// Canonicalizes an output path (or its nearest existing ancestor) for collision checks.
pub fn normalize_output_key(path: &str) -> String {
    if is_stdout_spec(path) {
        return "<stdout>".to_string();
    }
    let p = Path::new(path);
    if let Ok(canon) = std::fs::canonicalize(p) {
        return canon.to_string_lossy().into_owned();
    }
    let mut abs = if p.is_absolute() {
        p.to_path_buf()
    } else {
        std::env::current_dir()
            .unwrap_or_else(|_| PathBuf::from("."))
            .join(p)
    };
    let mut clean = PathBuf::new();
    for comp in abs.components() {
        match comp {
            Component::CurDir => {}
            Component::ParentDir => {
                clean.pop();
            }
            other => clean.push(other.as_os_str()),
        }
    }
    abs = clean;
    let mut tail = Vec::new();
    let mut cur = abs.as_path();
    while let Some(parent) = cur.parent() {
        if let Some(name) = cur.file_name() {
            tail.push(name.to_os_string());
        }
        if let Ok(canon_parent) = std::fs::canonicalize(parent) {
            let mut out = canon_parent;
            for part in tail.into_iter().rev() {
                out.push(part);
            }
            return out.to_string_lossy().into_owned();
        }
        cur = parent;
    }
    abs.to_string_lossy().into_owned()
}

/// Open a buffered writer, using gzip compression when `path` ends with `.gz`.
pub fn open_writer(path: &str, zip_level: u8) -> io::Result<OutputWriter> {
    if is_stdout_spec(path) {
        return Ok(OutputWriter::Stdout(BufWriter::with_capacity(
            IO_BUF_SIZE,
            io::stdout(),
        )));
    }
    if let Some(parent) = Path::new(path).parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent)?;
        }
    }
    if path.to_ascii_lowercase().ends_with(".gz") {
        let gz = GzWriter::create(path, zip_level)?;
        Ok(OutputWriter::Gzip(BufWriter::with_capacity(
            IO_BUF_SIZE,
            gz,
        )))
    } else {
        let f = File::create(path)?;
        Ok(OutputWriter::Plain(BufWriter::with_capacity(
            IO_BUF_SIZE,
            f,
        )))
    }
}

/// A single FASTQ or FASTA sequence record.
#[derive(Debug, Clone)]
pub struct SeqRecord {
    pub header: Vec<u8>,
    pub seq: Vec<u8>,
    pub qual: Vec<u8>,
}

impl SeqRecord {
    #[inline]
    pub fn is_fastq(&self) -> bool {
        !self.qual.is_empty()
    }

    /// Write record in FASTQ (if qualities present) or FASTA format.
    #[inline]
    pub fn write_to<W: Write + ?Sized>(&self, w: &mut W) -> io::Result<()> {
        if self.is_fastq() {
            w.write_all(b"@")?;
            w.write_all(&self.header)?;
            w.write_all(b"\n")?;
            w.write_all(&self.seq)?;
            w.write_all(b"\n+\n")?;
            w.write_all(&self.qual)?;
            w.write_all(b"\n")
        } else {
            w.write_all(b">")?;
            w.write_all(&self.header)?;
            w.write_all(b"\n")?;
            w.write_all(&self.seq)?;
            w.write_all(b"\n")
        }
    }

    /// Return the read/sequence identifier before the first whitespace.
    #[cfg(test)]
    pub fn short_name(&self) -> String {
        let end = self
            .header
            .iter()
            .position(|&b| b == b' ' || b == b'\t')
            .unwrap_or(self.header.len());
        String::from_utf8_lossy(&self.header[..end]).into_owned()
    }
}

/// A single-end read or synchronized read pair.
#[derive(Debug, Clone)]
pub struct ReadUnit {
    pub idx: u64,
    pub r1: SeqRecord,
    pub r2: Option<SeqRecord>,
}

/// Streaming FASTQ/FASTA reader supporting multi-line FASTA and standard 4-line FASTQ.
pub struct SeqReader {
    reader: Box<dyn BufRead + Send>,
    line_buf: Vec<u8>,
    peek_line: Option<Vec<u8>>,
}

impl SeqReader {
    pub fn open(path: &str) -> io::Result<Self> {
        Ok(Self {
            reader: open_reader(path)?,
            line_buf: Vec::with_capacity(512),
            peek_line: None,
        })
    }

    fn read_trimmed_line(&mut self) -> io::Result<Option<Vec<u8>>> {
        if let Some(p) = self.peek_line.take() {
            return Ok(Some(p));
        }
        loop {
            self.line_buf.clear();
            let n = self.reader.read_until(b'\n', &mut self.line_buf)?;
            if n == 0 {
                return Ok(None);
            }
            trim_crlf(&mut self.line_buf);
            if !self.line_buf.is_empty() {
                return Ok(Some(std::mem::take(&mut self.line_buf)));
            }
        }
    }

    /// Read the next FASTQ or FASTA record, returning `Ok(None)` at EOF.
    pub fn next_record(&mut self) -> io::Result<Option<SeqRecord>> {
        let header_line = match self.read_trimmed_line()? {
            Some(l) => l,
            None => return Ok(None),
        };
        match header_line[0] {
            b'@' => {
                let header = header_line[1..].to_vec();
                let mut seq = Vec::new();
                self.reader.read_until(b'\n', &mut seq)?;
                trim_crlf(&mut seq);

                let mut plus = Vec::new();
                self.reader.read_until(b'\n', &mut plus)?;

                let mut qual = Vec::new();
                self.reader.read_until(b'\n', &mut qual)?;
                trim_crlf(&mut qual);

                Ok(Some(SeqRecord { header, seq, qual }))
            }
            b'>' => {
                let header = header_line[1..].to_vec();
                let mut seq = Vec::new();
                loop {
                    self.line_buf.clear();
                    let n = self.reader.read_until(b'\n', &mut self.line_buf)?;
                    if n == 0 {
                        break;
                    }
                    trim_crlf(&mut self.line_buf);
                    if self.line_buf.is_empty() {
                        continue;
                    }
                    if self.line_buf[0] == b'>' || self.line_buf[0] == b'@' {
                        self.peek_line = Some(std::mem::take(&mut self.line_buf));
                        break;
                    }
                    seq.extend_from_slice(&self.line_buf);
                }
                Ok(Some(SeqRecord {
                    header,
                    seq,
                    qual: Vec::new(),
                }))
            }
            other => Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("unexpected sequence header byte '{}' (0x{:02x})", other as char, other),
            )),
        }
    }
}

#[inline]
fn trim_crlf(buf: &mut Vec<u8>) {
    while matches!(buf.last(), Some(b'\n' | b'\r')) {
        buf.pop();
    }
}

/// Synchronized input stream yielding single-end or paired-end `ReadUnit` batches.
pub struct PairInput {
    r1: SeqReader,
    r2: Option<SeqReader>,
    interleaved: bool,
    next_idx: u64,
    max_units: Option<usize>,
    emitted: usize,
}

impl PairInput {
    pub fn open(
        in1: &str,
        in2: Option<&str>,
        interleaved: Option<bool>,
        max_reads: Option<usize>,
    ) -> io::Result<Self> {
        let r1 = SeqReader::open(in1)?;
        let r2 = match in2 {
            Some(p) => Some(SeqReader::open(p)?),
            None => None,
        };
        let is_interleaved = if r2.is_some() {
            false
        } else {
            interleaved.unwrap_or(false)
        };
        Ok(Self {
            r1,
            r2,
            interleaved: is_interleaved,
            next_idx: 0,
            max_units: max_reads,
            emitted: 0,
        })
    }

    /// Read up to `batch_size` units (reads for SE, read pairs for PE).
    pub fn next_batch(&mut self, batch_size: usize) -> io::Result<Vec<ReadUnit>> {
        let mut batch = Vec::with_capacity(batch_size);
        while batch.len() < batch_size {
            if let Some(limit) = self.max_units {
                if self.emitted >= limit {
                    break;
                }
            }
            let rec1 = match self.r1.next_record()? {
                Some(r) => r,
                None => break,
            };
            let rec2 = if let Some(ref mut r2_reader) = self.r2 {
                match r2_reader.next_record()? {
                    Some(r) => Some(r),
                    None => {
                        return Err(io::Error::new(
                            io::ErrorKind::UnexpectedEof,
                            "in2 ended before in1 (out-of-sync paired input)",
                        ));
                    }
                }
            } else if self.interleaved {
                match self.r1.next_record()? {
                    Some(r) => Some(r),
                    None => {
                        return Err(io::Error::new(
                            io::ErrorKind::UnexpectedEof,
                            "interleaved input ended with an unpaired read",
                        ));
                    }
                }
            } else {
                None
            };
            let idx = self.next_idx;
            self.next_idx += 1;
            self.emitted += 1;
            batch.push(ReadUnit {
                idx,
                r1: rec1,
                r2: rec2,
            });
        }
        Ok(batch)
    }
}

/// Synchronized output stream for either single-file (SE or interleaved PE) or twin R1/R2 files.
pub struct PairWriter {
    w1: OutputWriter,
    w2: Option<OutputWriter>,
}

impl PairWriter {
    pub fn open(out1: &str, out2: Option<&str>, zip_level: u8) -> io::Result<Self> {
        let w1 = open_writer(out1, zip_level)?;
        let w2 = match out2 {
            Some(p) => Some(open_writer(p, zip_level)?),
            None => None,
        };
        Ok(Self { w1, w2 })
    }

    /// Resolve a BBTools pattern path into its concrete output path(s).
    pub fn resolve_pattern_paths(pattern: &str, name: &str) -> (String, Option<String>) {
        let expanded = pattern.replace('%', name);
        if expanded.contains('#') {
            (expanded.replace('#', "1"), Some(expanded.replace('#', "2")))
        } else {
            (expanded, None)
        }
    }

    /// Open a BBTools pattern path such as `out_%.fq.gz` (interleaved) or `out_%_#.fq.gz` (twin files).
    pub fn open_from_pattern(pattern: &str, name: &str, zip_level: u8) -> io::Result<Self> {
        let (p1, p2) = Self::resolve_pattern_paths(pattern, name);
        Self::open(&p1, p2.as_deref(), zip_level)
    }

    /// Write a single-end read or paired-end pair while maintaining exact mate synchronization.
    #[inline]
    pub fn write_unit(&mut self, unit: &ReadUnit) -> io::Result<()> {
        unit.r1.write_to(&mut self.w1)?;
        if let Some(ref r2) = unit.r2 {
            if let Some(ref mut w2) = self.w2 {
                r2.write_to(w2)?;
            } else {
                r2.write_to(&mut self.w1)?;
            }
        }
        Ok(())
    }

    pub fn finish(&mut self) -> io::Result<()> {
        self.w1.finish()?;
        if let Some(ref mut w2) = self.w2 {
            w2.finish()?;
        }
        Ok(())
    }
}

/// Load all FASTA/FASTQ records from a reference file.
pub fn load_fasta_records(path: &str) -> io::Result<Vec<(String, Vec<u8>)>> {
    let mut reader = SeqReader::open(path)?;
    let mut recs = Vec::new();
    while let Some(rec) = reader.next_record()? {
        let name = String::from_utf8_lossy(&rec.header).into_owned();
        recs.push((name, rec.seq));
    }
    Ok(recs)
}
