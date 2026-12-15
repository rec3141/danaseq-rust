//! Transparent plain-text and gzip I/O via system `libz`, FxHash collections,
//! FASTA/FASTQ streaming parsers, and GFF3/bin table loaders.

use std::collections::{HashMap, HashSet};
use std::ffi::{CStr, CString};
use std::fs::File;
use std::hash::{BuildHasherDefault, Hasher};
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::os::raw::{c_char, c_int, c_uint, c_void};
use std::path::Path;

/// Fast non-cryptographic hasher for integer and short-string maps.
#[derive(Default)]
pub struct FxHasher {
    hash: u64,
}

const FX_SEED: u64 = 0x517cc1b727220a95;

impl FxHasher {
    #[inline]
    fn add_to_hash(&mut self, i: u64) {
        self.hash = (self.hash.rotate_left(5) ^ i).wrapping_mul(FX_SEED);
    }
}

impl Hasher for FxHasher {
    #[inline]
    fn finish(&self) -> u64 {
        self.hash
    }

    #[inline]
    fn write(&mut self, mut bytes: &[u8]) {
        while bytes.len() >= 8 {
            let chunk = u64::from_ne_bytes(bytes[..8].try_into().unwrap());
            self.add_to_hash(chunk);
            bytes = &bytes[8..];
        }
        if bytes.len() >= 4 {
            let chunk = u32::from_ne_bytes(bytes[..4].try_into().unwrap()) as u64;
            self.add_to_hash(chunk);
            bytes = &bytes[4..];
        }
        if bytes.len() >= 2 {
            let chunk = u16::from_ne_bytes(bytes[..2].try_into().unwrap()) as u64;
            self.add_to_hash(chunk);
            bytes = &bytes[2..];
        }
        if let Some(&b) = bytes.first() {
            self.add_to_hash(b as u64);
        }
    }

    #[inline]
    fn write_usize(&mut self, i: usize) {
        self.add_to_hash(i as u64);
    }

    #[inline]
    fn write_u32(&mut self, i: u32) {
        self.add_to_hash(i as u64);
    }

    #[inline]
    fn write_u64(&mut self, i: u64) {
        self.add_to_hash(i);
    }
}

pub type FxBuildHasher = BuildHasherDefault<FxHasher>;
pub type FxHashMap<K, V> = HashMap<K, V, FxBuildHasher>;
pub type FxHashSet<K> = HashSet<K, FxBuildHasher>;

#[inline]
pub fn fx_hashmap_with_capacity<K, V>(cap: usize) -> FxHashMap<K, V> {
    HashMap::with_capacity_and_hasher(cap, FxBuildHasher::default())
}

#[inline]
pub fn fx_hashset_with_capacity<K>(cap: usize) -> FxHashSet<K> {
    HashSet::with_capacity_and_hasher(cap, FxBuildHasher::default())
}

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
const GZ_BUF_SIZE: u32 = 256 * 1024;

/// Streaming gzip reader backed by system `libz`.
pub struct GzReader {
    handle: *mut c_void,
}

unsafe impl Send for GzReader {}

impl GzReader {
    pub fn open<P: AsRef<Path>>(path: P) -> io::Result<Self> {
        let c_path = path_to_cstring(path.as_ref())?;
        let mode = CString::new("rb").unwrap();
        let handle = unsafe { gzopen(c_path.as_ptr(), mode.as_ptr()) };
        if handle.is_null() {
            return Err(io::Error::last_os_error());
        }
        unsafe {
            gzbuffer(handle, GZ_BUF_SIZE);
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
        io::Error::other(format!("zlib error ({errnum}): {msg}"))
    }

    /// Finalizes the gzip stream and surfaces any `gzclose` write or flush failure.
    pub fn finish(mut self) -> io::Result<()> {
        if !self.handle.is_null() {
            let h = self.handle;
            self.handle = std::ptr::null_mut();
            let rc = unsafe { gzclose(h) };
            if rc != 0 {
                return Err(io::Error::other(format!("gzclose failed with status {rc}")));
            }
        }
        Ok(())
    }
}

impl Read for GzReader {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }
        let chunk_len = buf.len().min(i32::MAX as usize) as c_uint;
        let ret = unsafe { gzread(self.handle, buf.as_mut_ptr() as *mut c_void, chunk_len) };
        if ret < 0 {
            Err(self.last_gz_error())
        } else if ret == 0 {
            let mut errnum: c_int = 0;
            let ptr = unsafe { gzerror(self.handle, &mut errnum) };
            if errnum != 0 {
                let msg = if ptr.is_null() {
                    "truncated gzip stream".to_string()
                } else {
                    unsafe { CStr::from_ptr(ptr) }.to_string_lossy().into_owned()
                };
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    format!("zlib EOF error ({errnum}): {msg}"),
                ));
            }
            Ok(0)
        } else {
            Ok(ret as usize)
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

unsafe impl Send for GzWriter {}

impl GzWriter {
    pub fn create<P: AsRef<Path>>(path: P) -> io::Result<Self> {
        let c_path = path_to_cstring(path.as_ref())?;
        let mode = CString::new("wb6").unwrap();
        let handle = unsafe { gzopen(c_path.as_ptr(), mode.as_ptr()) };
        if handle.is_null() {
            return Err(io::Error::last_os_error());
        }
        unsafe {
            gzbuffer(handle, GZ_BUF_SIZE);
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
        io::Error::other(format!("zlib error ({errnum}): {msg}"))
    }

    /// Finalizes the gzip stream and surfaces any `gzclose` write or flush failure.
    pub fn finish(mut self) -> io::Result<()> {
        if !self.handle.is_null() {
            let h = self.handle;
            self.handle = std::ptr::null_mut();
            let rc = unsafe { gzclose(h) };
            if rc != 0 {
                return Err(io::Error::other(format!("gzclose failed with status {rc}")));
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
        let chunk_len = buf.len().min(c_uint::MAX as usize) as c_uint;
        let ret = unsafe { gzwrite(self.handle, buf.as_ptr() as *const c_void, chunk_len) };
        if ret <= 0 {
            Err(self.last_gz_error())
        } else {
            Ok(ret as usize)
        }
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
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

fn path_to_cstring(path: &Path) -> io::Result<CString> {
    use std::os::unix::ffi::OsStrExt;
    CString::new(path.as_os_str().as_bytes())
        .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "path contains interior NUL byte"))
}

/// Returns true when the file begins with the 2-byte gzip magic header `0x1f 0x8b`.
pub fn is_gzip_file(path: &Path) -> io::Result<bool> {
    let mut f = File::open(path)?;
    let mut magic = [0u8; 2];
    let n = f.read(&mut magic)?;
    Ok(n == 2 && magic[0] == 0x1f && magic[1] == 0x8b)
}

/// Opens a buffered reader that transparently handles plain-text and gzipped files.
pub fn open_reader<P: AsRef<Path>>(path: P) -> Result<Box<dyn BufRead + Send>, String> {
    let p = path.as_ref();
    let gz = is_gzip_file(p).map_err(|e| format!("Cannot open {}: {e}", p.display()))?;
    if gz {
        let r = GzReader::open(p).map_err(|e| format!("Cannot open gzip {}: {e}", p.display()))?;
        Ok(Box::new(BufReader::with_capacity(IO_BUF_SIZE, r)))
    } else {
        let f = File::open(p).map_err(|e| format!("Cannot open {}: {e}", p.display()))?;
        Ok(Box::new(BufReader::with_capacity(IO_BUF_SIZE, f)))
    }
}

/// Buffered output writer supporting explicit gzip finalization.
pub enum OutputWriter {
    Plain(BufWriter<File>),
    Gzip(BufWriter<GzWriter>),
}

impl Write for OutputWriter {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        match self {
            Self::Plain(w) => w.write(buf),
            Self::Gzip(w) => w.write(buf),
        }
    }

    fn flush(&mut self) -> io::Result<()> {
        match self {
            Self::Plain(w) => w.flush(),
            Self::Gzip(w) => w.flush(),
        }
    }
}

impl OutputWriter {
    /// Flushes buffered data and finalizes the underlying stream (checking `gzclose` for gzip).
    pub fn finish(self) -> io::Result<()> {
        match self {
            Self::Plain(mut w) => w.flush(),
            Self::Gzip(w) => {
                let gz = w.into_inner().map_err(|e| e.into_error())?;
                gz.finish()
            }
        }
    }
}

/// Opens a buffered writer, using gzip compression automatically when the path ends with `.gz`.
pub fn open_writer<P: AsRef<Path>>(path: P) -> Result<OutputWriter, String> {
    let p = path.as_ref();
    if let Some(parent) = p.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent)
                .map_err(|e| format!("Cannot create directory {}: {e}", parent.display()))?;
        }
    }
    let is_gz = p
        .extension()
        .and_then(|s| s.to_str())
        .map(|s| s.eq_ignore_ascii_case("gz"))
        .unwrap_or(false);
    if is_gz {
        let w =
            GzWriter::create(p).map_err(|e| format!("Cannot create gzip {}: {e}", p.display()))?;
        Ok(OutputWriter::Gzip(BufWriter::with_capacity(IO_BUF_SIZE, w)))
    } else {
        let f = File::create(p).map_err(|e| format!("Cannot create {}: {e}", p.display()))?;
        Ok(OutputWriter::Plain(BufWriter::with_capacity(IO_BUF_SIZE, f)))
    }
}

/// Strips trailing `\r` and `\n` bytes from a buffer in place.
#[inline]
pub fn trim_bytes_end(buf: &mut Vec<u8>) {
    while matches!(buf.last(), Some(b'\n' | b'\r')) {
        buf.pop();
    }
}

/// Strips trailing `\r` and `\n` characters from a string in place.
#[inline]
pub fn trim_line_end(s: &mut String) {
    while s.ends_with('\n') || s.ends_with('\r') {
        s.pop();
    }
}

/// Escapes a string for JSON emission.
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
            c if (c as u32) < 0x20 => {
                use std::fmt::Write as _;
                let _ = write!(out, "\\u{:04x}", c as u32);
            }
            c => out.push(c),
        }
    }
    out.push('"');
    out
}

/// Single FASTA record (name and uppercase DNA sequence).
pub struct FastaRecord {
    pub name: String,
    pub seq: Vec<u8>,
}

/// Streaming FASTA reader supporting plain and gzipped inputs.
pub struct FastaReader {
    reader: Box<dyn BufRead + Send>,
    pending_header: Option<Vec<u8>>,
    line_buf: Vec<u8>,
}

impl FastaReader {
    pub fn open<P: AsRef<Path>>(path: P) -> Result<Self, String> {
        let reader = open_reader(path)?;
        Ok(Self {
            reader,
            pending_header: None,
            line_buf: Vec::with_capacity(4096),
        })
    }

    pub fn next_record(&mut self) -> Result<Option<FastaRecord>, String> {
        let header_bytes = match self.pending_header.take() {
            Some(h) => h,
            None => loop {
                self.line_buf.clear();
                let n = self
                    .reader
                    .read_until(b'\n', &mut self.line_buf)
                    .map_err(|e| format!("FASTA read error: {e}"))?;
                if n == 0 {
                    return Ok(None);
                }
                trim_bytes_end(&mut self.line_buf);
                if self.line_buf.is_empty() {
                    continue;
                }
                if self.line_buf[0] == b'>' {
                    break self.line_buf[1..].to_vec();
                }
            },
        };

        // Extract first whitespace-delimited token as transcript ID.
        let name_end = header_bytes
            .iter()
            .position(|&b| b == b' ' || b == b'\t')
            .unwrap_or(header_bytes.len());
        let name = String::from_utf8_lossy(&header_bytes[..name_end]).into_owned();

        let mut seq = Vec::with_capacity(1024);
        loop {
            self.line_buf.clear();
            let n = self
                .reader
                .read_until(b'\n', &mut self.line_buf)
                .map_err(|e| format!("FASTA read error: {e}"))?;
            if n == 0 {
                break;
            }
            trim_bytes_end(&mut self.line_buf);
            if self.line_buf.is_empty() {
                continue;
            }
            if self.line_buf[0] == b'>' {
                self.pending_header = Some(self.line_buf[1..].to_vec());
                break;
            }
            seq.extend_from_slice(&self.line_buf);
        }

        Ok(Some(FastaRecord { name, seq }))
    }
}

#[inline]
fn find_newline(buf: &[u8]) -> Option<usize> {
    #[cfg(target_endian = "little")]
    {
        const LO: u64 = 0x0101_0101_0101_0101;
        const HI: u64 = 0x8080_8080_8080_8080;
        const NL: u64 = 0x0a0a_0a0a_0a0a_0a0a;
        let mut i = 0;
        let len = buf.len();
        while i + 8 <= len {
            let word = u64::from_ne_bytes(buf[i..i + 8].try_into().unwrap());
            let x = word ^ NL;
            let has = x.wrapping_sub(LO) & !x & HI;
            if has != 0 {
                return Some(i + ((has.trailing_zeros() >> 3) as usize));
            }
            i += 8;
        }
        while i < len {
            if buf[i] == b'\n' {
                return Some(i);
            }
            i += 1;
        }
        None
    }
    #[cfg(not(target_endian = "little"))]
    {
        buf.iter().position(|&b| b == b'\n')
    }
}

enum FastqSource {
    Plain(BufReader<File>),
    Gzip(BufReader<GzReader>),
}

impl FastqSource {
    #[inline(always)]
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        match self {
            Self::Plain(r) => r.fill_buf(),
            Self::Gzip(r) => r.fill_buf(),
        }
    }

    #[inline(always)]
    fn consume(&mut self, amt: usize) {
        match self {
            Self::Plain(r) => r.consume(amt),
            Self::Gzip(r) => r.consume(amt),
        }
    }
}

/// Flat contiguous buffer of single-end read sequences for zero-allocation batch reuse.
pub struct SingleBatch {
    pub data: Vec<u8>,
    pub offsets: Vec<usize>,
}

impl SingleBatch {
    pub fn with_capacity(batch_size: usize) -> Self {
        let mut offsets = Vec::with_capacity(batch_size + 1);
        offsets.push(0);
        Self {
            data: Vec::with_capacity(batch_size * 160),
            offsets,
        }
    }

    #[inline]
    pub fn clear(&mut self) {
        self.data.clear();
        self.offsets.clear();
        self.offsets.push(0);
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.offsets.len().saturating_sub(1)
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    #[inline]
    pub fn seq(&self, i: usize) -> &[u8] {
        &self.data[self.offsets[i]..self.offsets[i + 1]]
    }
}

/// Flat contiguous buffer of paired-end read sequences for zero-allocation batch reuse.
pub struct PairedBatch {
    pub data1: Vec<u8>,
    pub offsets1: Vec<usize>,
    pub data2: Vec<u8>,
    pub offsets2: Vec<usize>,
}

impl PairedBatch {
    pub fn with_capacity(batch_size: usize) -> Self {
        let mut offsets1 = Vec::with_capacity(batch_size + 1);
        let mut offsets2 = Vec::with_capacity(batch_size + 1);
        offsets1.push(0);
        offsets2.push(0);
        Self {
            data1: Vec::with_capacity(batch_size * 160),
            offsets1,
            data2: Vec::with_capacity(batch_size * 160),
            offsets2,
        }
    }

    #[inline]
    pub fn clear(&mut self) {
        self.data1.clear();
        self.offsets1.clear();
        self.offsets1.push(0);
        self.data2.clear();
        self.offsets2.clear();
        self.offsets2.push(0);
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.offsets1.len().saturating_sub(1)
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    #[inline]
    pub fn pair(&self, i: usize) -> (&[u8], &[u8]) {
        (
            &self.data1[self.offsets1[i]..self.offsets1[i + 1]],
            &self.data2[self.offsets2[i]..self.offsets2[i + 1]],
        )
    }
}

/// Streaming FASTQ/FASTA sequence reader returning read nucleotide sequences.
pub struct FastqReader {
    source: FastqSource,
}

impl FastqReader {
    pub fn open<P: AsRef<Path>>(path: P) -> Result<Self, String> {
        let p = path.as_ref();
        let gz = is_gzip_file(p).map_err(|e| format!("Cannot open {}: {e}", p.display()))?;
        let source = if gz {
            let r =
                GzReader::open(p).map_err(|e| format!("Cannot open gzip {}: {e}", p.display()))?;
            FastqSource::Gzip(BufReader::with_capacity(IO_BUF_SIZE, r))
        } else {
            let f = File::open(p).map_err(|e| format!("Cannot open {}: {e}", p.display()))?;
            FastqSource::Plain(BufReader::with_capacity(IO_BUF_SIZE, f))
        };
        Ok(Self { source })
    }

    #[inline(always)]
    fn skip_line(&mut self, io_ctx: &str, eof_msg: &str) -> Result<(), String> {
        let mut saw_any = false;
        loop {
            let buf = self
                .source
                .fill_buf()
                .map_err(|e| format!("{io_ctx}: {e}"))?;
            if buf.is_empty() {
                if !saw_any {
                    return Err(eof_msg.to_string());
                }
                return Ok(());
            }
            saw_any = true;
            if let Some(nl) = find_newline(buf) {
                self.source.consume(nl + 1);
                return Ok(());
            }
            let n = buf.len();
            self.source.consume(n);
        }
    }

    /// Appends the next FASTQ record sequence onto `out_seq`, returning `false` at EOF.
    #[inline]
    pub fn next_seq_append(&mut self, out_seq: &mut Vec<u8>) -> Result<bool, String> {
        // Line 1: header (`@...`), skipping blank lines without copying.
        loop {
            let buf = self
                .source
                .fill_buf()
                .map_err(|e| format!("FASTQ header read error: {e}"))?;
            if buf.is_empty() {
                return Ok(false);
            }
            if let Some(nl) = find_newline(buf) {
                let mut end = nl;
                while end > 0 && buf[end - 1] == b'\r' {
                    end -= 1;
                }
                if end == 0 {
                    self.source.consume(nl + 1);
                    continue;
                }
                let first = buf[0];
                self.source.consume(nl + 1);
                if first != b'@' {
                    return Err(format!(
                        "Expected FASTQ '@' header, found byte 0x{first:02x}"
                    ));
                }
                break;
            }
            // Header spans a buffer boundary: scan chunks until newline/EOF.
            let mut first_byte: Option<u8> = None;
            let mut has_non_cr = false;
            loop {
                let chunk = self
                    .source
                    .fill_buf()
                    .map_err(|e| format!("FASTQ header read error: {e}"))?;
                if chunk.is_empty() {
                    break;
                }
                if first_byte.is_none() {
                    first_byte = Some(chunk[0]);
                }
                if let Some(nl) = find_newline(chunk) {
                    if !has_non_cr && chunk[..nl].iter().any(|&b| b != b'\r') {
                        has_non_cr = true;
                    }
                    self.source.consume(nl + 1);
                    break;
                }
                if !has_non_cr && chunk.iter().any(|&b| b != b'\r') {
                    has_non_cr = true;
                }
                let n = chunk.len();
                self.source.consume(n);
            }
            if has_non_cr {
                let first = first_byte.unwrap_or(0);
                if first != b'@' {
                    return Err(format!(
                        "Expected FASTQ '@' header, found byte 0x{first:02x}"
                    ));
                }
                break;
            }
            continue;
        }

        // Line 2: sequence
        let start_len = out_seq.len();
        {
            let buf = self
                .source
                .fill_buf()
                .map_err(|e| format!("FASTQ sequence read error: {e}"))?;
            if buf.is_empty() {
                return Err("Truncated FASTQ record at sequence line".to_string());
            }
            if let Some(nl) = find_newline(buf) {
                let mut end = nl;
                while end > 0 && buf[end - 1] == b'\r' {
                    end -= 1;
                }
                out_seq.extend_from_slice(&buf[..end]);
                self.source.consume(nl + 1);
            } else {
                loop {
                    let chunk = self
                        .source
                        .fill_buf()
                        .map_err(|e| format!("FASTQ sequence read error: {e}"))?;
                    if chunk.is_empty() {
                        break;
                    }
                    if let Some(nl) = find_newline(chunk) {
                        out_seq.extend_from_slice(&chunk[..nl]);
                        self.source.consume(nl + 1);
                        break;
                    }
                    out_seq.extend_from_slice(chunk);
                    let n = chunk.len();
                    self.source.consume(n);
                }
                while out_seq.len() > start_len
                    && matches!(out_seq.last(), Some(b'\n' | b'\r'))
                {
                    out_seq.pop();
                }
            }
        }

        // Line 3: `+` separator
        self.skip_line("FASTQ '+' read error", "Truncated FASTQ record at '+' line")?;

        // Line 4: quality scores
        self.skip_line(
            "FASTQ quality read error",
            "Truncated FASTQ record at quality line",
        )?;

        Ok(true)
    }

    /// Reads the next FASTQ record sequence into `out_seq`, returning `false` at EOF.
    #[inline]
    pub fn next_seq(&mut self, out_seq: &mut Vec<u8>) -> Result<bool, String> {
        out_seq.clear();
        self.next_seq_append(out_seq)
    }

    /// Reads up to `batch_size` sequences into a flat `SingleBatch`.
    pub fn read_single_batch_flat(
        &mut self,
        batch: &mut SingleBatch,
        batch_size: usize,
    ) -> Result<usize, String> {
        batch.clear();
        while batch.len() < batch_size {
            if !self.next_seq_append(&mut batch.data)? {
                break;
            }
            batch.offsets.push(batch.data.len());
        }
        Ok(batch.len())
    }

    /// Reads up to `batch_size` sequences into `batch`.
    pub fn read_batch(&mut self, batch: &mut Vec<Vec<u8>>, batch_size: usize) -> Result<usize, String> {
        batch.clear();
        while batch.len() < batch_size {
            let mut seq = Vec::with_capacity(200);
            if !self.next_seq_append(&mut seq)? {
                break;
            }
            batch.push(seq);
        }
        Ok(batch.len())
    }
}

/// Reads paired batches of up to `batch_size` read pairs into a flat `PairedBatch`.
pub fn read_paired_batch_flat(
    r1: &mut FastqReader,
    r2: &mut FastqReader,
    batch: &mut PairedBatch,
    batch_size: usize,
) -> Result<usize, String> {
    batch.clear();
    while batch.len() < batch_size {
        let ok1 = r1.next_seq_append(&mut batch.data1)?;
        let ok2 = r2.next_seq_append(&mut batch.data2)?;
        match (ok1, ok2) {
            (true, true) => {
                batch.offsets1.push(batch.data1.len());
                batch.offsets2.push(batch.data2.len());
            }
            (false, false) => break,
            _ => {
                return Err(
                    "Paired FASTQ files have different numbers of records".to_string()
                );
            }
        }
    }
    Ok(batch.len())
}

/// Reads paired batches of up to `batch_size` read pairs from R1 and R2 readers.
pub fn read_paired_batch(
    r1: &mut FastqReader,
    r2: &mut FastqReader,
    batch: &mut Vec<(Vec<u8>, Vec<u8>)>,
    batch_size: usize,
) -> Result<usize, String> {
    batch.clear();
    while batch.len() < batch_size {
        let mut s1 = Vec::with_capacity(200);
        let mut s2 = Vec::with_capacity(200);
        let ok1 = r1.next_seq_append(&mut s1)?;
        let ok2 = r2.next_seq_append(&mut s2)?;
        match (ok1, ok2) {
            (true, true) => {
                batch.push((s1, s2));
            }
            (false, false) => break,
            _ => {
                return Err(
                    "Paired FASTQ files have different numbers of records".to_string()
                );
            }
        }
    }
    Ok(batch.len())
}

/// Extracts a GFF3 attribute value by key (e.g., `locus_tag` or `ID`).
pub fn extract_gff_attr<'a>(attrs: &'a str, key: &str) -> Option<&'a str> {
    for part in attrs.split(';') {
        if let Some((k, v)) = part.split_once('=') {
            if k.trim() == key {
                let val = v.trim();
                if !val.is_empty() {
                    return Some(val);
                }
            }
        }
    }
    None
}

/// Loads a `contig -> bin` mapping from a 2-column TSV (plain or `.gz`), skipping headers.
pub fn load_contig_to_bin<P: AsRef<Path>>(path: P) -> Result<FxHashMap<String, String>, String> {
    let mut reader = open_reader(path.as_ref())?;
    let mut map = fx_hashmap_with_capacity(4096);
    let mut line = String::with_capacity(256);
    let mut first = true;
    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| format!("Error reading bins file: {e}"))?;
        if n == 0 {
            break;
        }
        trim_line_end(&mut line);
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let mut cols = line.split('\t');
        let c1 = match cols.next() {
            Some(v) => v.trim(),
            None => continue,
        };
        let c2 = match cols.next() {
            Some(v) => v.trim(),
            None => continue,
        };
        if first {
            first = false;
            let l1 = c1.to_ascii_lowercase();
            let l2 = c2.to_ascii_lowercase();
            if (l1 == "contig" || l1 == "contig_id" || l1 == "seqid" || l1 == "node")
                && (l2 == "bin" || l2 == "bin_id" || l2 == "mag" || l2 == "cluster")
            {
                continue;
            }
        }
        if !c1.is_empty() && !c2.is_empty() {
            map.insert(c1.to_string(), c2.to_string());
        }
    }
    Ok(map)
}

/// Result of mapping a GFF3 attribute identifier to its contig.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum GffContigLookup {
    Unique(String),
    Ambiguous,
}

/// Loads a checked `gene_id -> contig` mapping from a GFF3 file, marking identifiers
/// that appear on multiple distinct contigs as [`GffContigLookup::Ambiguous`].
pub fn load_gff_gene_to_contig_checked<P: AsRef<Path>>(
    path: P,
) -> Result<FxHashMap<String, GffContigLookup>, String> {
    let mut reader = open_reader(path.as_ref())?;
    let mut map: FxHashMap<String, GffContigLookup> = fx_hashmap_with_capacity(16384);
    let mut line = String::with_capacity(512);
    let record_key = |map: &mut FxHashMap<String, GffContigLookup>, key: &str, seqid: &str| {
        match map.get_mut(key) {
            None => {
                map.insert(key.to_string(), GffContigLookup::Unique(seqid.to_string()));
            }
            Some(GffContigLookup::Unique(existing)) if existing != seqid => {
                *map.get_mut(key).unwrap() = GffContigLookup::Ambiguous;
            }
            Some(_) => {}
        }
    };
    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| format!("Error reading GFF3 file: {e}"))?;
        if n == 0 {
            break;
        }
        if line.starts_with("##FASTA") {
            break;
        }
        if line.starts_with('#') {
            continue;
        }
        trim_line_end(&mut line);
        if line.is_empty() {
            continue;
        }
        let mut cols = line.split('\t');
        let seqid = match cols.next() {
            Some(v) => v,
            None => continue,
        };
        let _source = cols.next();
        let ftype = match cols.next() {
            Some(v) => v,
            None => continue,
        };
        if ftype == "region" {
            continue;
        }
        let attrs = match cols.nth(5) {
            Some(v) => v,
            None => continue,
        };
        if let Some(lt) = extract_gff_attr(attrs, "locus_tag") {
            record_key(&mut map, lt, seqid);
        }
        if let Some(id) = extract_gff_attr(attrs, "ID") {
            record_key(&mut map, id, seqid);
        }
        if let Some(gid) = extract_gff_attr(attrs, "gene_id") {
            record_key(&mut map, gid, seqid);
        }
    }
    Ok(map)
}

/// Loads a `gene_id -> contig` mapping from a GFF3 file (matching `locus_tag`, `ID`, or `gene_id`).
pub fn load_gff_gene_to_contig<P: AsRef<Path>>(
    path: P,
) -> Result<FxHashMap<String, String>, String> {
    let checked = load_gff_gene_to_contig_checked(path)?;
    let mut map = fx_hashmap_with_capacity(checked.len());
    for (k, v) in checked {
        if let GffContigLookup::Unique(seqid) = v {
            map.insert(k, seqid);
        }
    }
    Ok(map)
}

/// Reverse-complements a DNA sequence slice into a new `Vec<u8>`.
pub fn reverse_complement(seq: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(seq.len());
    for &b in seq.iter().rev() {
        out.push(match b {
            b'A' | b'a' => b'T',
            b'C' | b'c' => b'G',
            b'G' | b'g' => b'C',
            b'T' | b't' | b'U' | b'u' => b'A',
            _ => b'N',
        });
    }
    out
}

/// Extracts CDS (or specified feature-type) nucleotide sequences from an assembly FASTA + GFF3,
/// returning each emitted record paired with its source contig name.
///
/// Multi-segment features sharing `(contig, name, feature_type, strand)` are spliced in transcript
/// order; any remaining name collisions (e.g. under `--feature-type '*'`) are disambiguated with a
/// `#<feature_type>#<N>` suffix so every emitted target has a unique name while retaining its source contig.
pub fn extract_cds_with_contigs_from_assembly_gff<P: AsRef<Path>, Q: AsRef<Path>>(
    assembly_path: P,
    gff_path: Q,
    feature_type: &str,
) -> Result<Vec<(FastaRecord, String)>, String> {
    struct FeatureSegment {
        start: usize, // 0-based inclusive
        end: usize,   // 0-based exclusive
    }
    struct FeatureGroup {
        name: String,
        ftype: String,
        is_minus: bool,
        first_order: usize,
        segments: Vec<FeatureSegment>,
    }

    let mut per_contig: FxHashMap<String, Vec<FeatureGroup>> = fx_hashmap_with_capacity(16384);
    let mut group_idx_map: FxHashMap<(String, String, String, bool), usize> =
        fx_hashmap_with_capacity(16384);
    let mut reader = open_reader(gff_path.as_ref())?;
    let mut line = String::with_capacity(512);
    let mut order = 0usize;
    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| format!("Error reading GFF3: {e}"))?;
        if n == 0 {
            break;
        }
        if line.starts_with("##FASTA") {
            break;
        }
        if line.starts_with('#') {
            continue;
        }
        trim_line_end(&mut line);
        if line.is_empty() {
            continue;
        }
        let mut cols = line.split('\t');
        let seqid = match cols.next() {
            Some(v) => v,
            None => continue,
        };
        let _source = cols.next();
        let ftype = match cols.next() {
            Some(v) => v,
            None => continue,
        };
        if feature_type != "*" && ftype != feature_type {
            continue;
        }
        let start_1: usize = match cols.next().and_then(|v| v.parse().ok()) {
            Some(v) if v >= 1 => v,
            _ => continue,
        };
        let end_1: usize = match cols.next().and_then(|v| v.parse().ok()) {
            Some(v) if v >= start_1 => v,
            _ => continue,
        };
        let _score = cols.next();
        let strand = cols.next().unwrap_or("+");
        let _phase = cols.next();
        let attrs = cols.next().unwrap_or("");
        let name = extract_gff_attr(attrs, "locus_tag")
            .or_else(|| extract_gff_attr(attrs, "ID"))
            .or_else(|| extract_gff_attr(attrs, "gene_id"))
            .map(|s| s.to_string())
            .unwrap_or_else(|| format!("{seqid}_{start_1}_{end_1}"));
        let is_minus = strand == "-";
        let key = (seqid.to_string(), name.clone(), ftype.to_string(), is_minus);
        let groups = per_contig.entry(seqid.to_string()).or_default();
        if let Some(&gidx) = group_idx_map.get(&key) {
            groups[gidx].segments.push(FeatureSegment {
                start: start_1 - 1,
                end: end_1,
            });
        } else {
            let gidx = groups.len();
            group_idx_map.insert(key, gidx);
            groups.push(FeatureGroup {
                name,
                ftype: ftype.to_string(),
                is_minus,
                first_order: order,
                segments: vec![FeatureSegment {
                    start: start_1 - 1,
                    end: end_1,
                }],
            });
        }
        order += 1;
    }

    let mut extracted: Vec<(usize, String, String, FastaRecord)> =
        Vec::with_capacity(group_idx_map.len());
    let mut fa = FastaReader::open(assembly_path)?;
    while let Some(rec) = fa.next_record()? {
        if let Some(groups) = per_contig.remove(&rec.name) {
            let clen = rec.seq.len();
            for mut grp in groups {
                grp.segments.retain(|s| s.end <= clen && s.start < s.end);
                if grp.segments.is_empty() {
                    continue;
                }
                if grp.is_minus {
                    grp.segments.sort_unstable_by(|a, b| b.start.cmp(&a.start));
                } else {
                    grp.segments.sort_unstable_by_key(|s| s.start);
                }
                let mut seq = Vec::new();
                for seg in &grp.segments {
                    let sub = &rec.seq[seg.start..seg.end];
                    if grp.is_minus {
                        seq.extend_from_slice(&reverse_complement(sub));
                    } else {
                        seq.extend_from_slice(sub);
                    }
                }
                if !seq.is_empty() {
                    extracted.push((
                        grp.first_order,
                        grp.ftype,
                        rec.name.clone(),
                        FastaRecord {
                            name: grp.name,
                            seq,
                        },
                    ));
                }
            }
        }
    }
    extracted.sort_unstable_by_key(|(ord, _, _, _)| *ord);

    // Ensure globally unique names across contigs / feature types while keeping source contigs.
    let mut name_counts: FxHashMap<String, usize> = fx_hashmap_with_capacity(extracted.len());
    let mut out = Vec::with_capacity(extracted.len());
    for (_, ftype, contig, mut rec) in extracted {
        let base = rec.name.clone();
        let mut n = {
            let cnt = name_counts.entry(base.clone()).or_insert(0);
            *cnt += 1;
            *cnt
        };
        if n > 1 {
            let mut candidate = format!("{base}#{ftype}#{n}");
            while name_counts.contains_key(&candidate) {
                n += 1;
                candidate = format!("{base}#{ftype}#{n}");
            }
            name_counts.insert(base, n);
            name_counts.insert(candidate.clone(), 1);
            rec.name = candidate;
        }
        out.push((rec, contig));
    }
    Ok(out)
}

/// Extracts CDS (or specified feature-type) nucleotide sequences from an assembly FASTA + GFF3.
pub fn extract_cds_from_assembly_gff<P: AsRef<Path>, Q: AsRef<Path>>(
    assembly_path: P,
    gff_path: Q,
    feature_type: &str,
) -> Result<Vec<FastaRecord>, String> {
    extract_cds_with_contigs_from_assembly_gff(assembly_path, gff_path, feature_type)
        .map(|pairs| pairs.into_iter().map(|(rec, _)| rec).collect())
}
