//! Zero-dependency streaming gzip (`libz`) and FASTQ/FASTA paired/interleaved I/O.

use std::collections::HashMap;
use std::env;
use std::ffi::{c_char, c_int, c_void};
use std::fs::{self, File, OpenOptions};
use std::io::{self, BufReader, BufWriter, Read, Write};
use std::mem::size_of;
#[cfg(unix)]
use std::os::unix::fs::MetadataExt;
use std::path::{Component, Path, PathBuf};
use std::ptr;

use crate::cli::{is_stdin_spec, is_stdout_spec, wants_fasta_output, wants_gzip_output, IoConfig};

const IO_BUF_SIZE: usize = 256 * 1024;
const Z_OK: c_int = 0;
const Z_STREAM_END: c_int = 1;
const Z_BUF_ERROR: c_int = -5;
const Z_NO_FLUSH: c_int = 0;
const Z_FINISH: c_int = 4;
const Z_DEFLATED: c_int = 8;
const Z_DEFAULT_STRATEGY: c_int = 0;
const GZIP_WINDOW_BITS: c_int = 16 + 15;
const AUTO_WINDOW_BITS: c_int = 32 + 15;

#[repr(C)]
struct ZStream {
    next_in: *const u8,
    avail_in: u32,
    total_in: usize,
    next_out: *mut u8,
    avail_out: u32,
    total_out: usize,
    msg: *const c_char,
    state: *mut c_void,
    zalloc: *mut c_void,
    zfree: *mut c_void,
    opaque: *mut c_void,
    data_type: c_int,
    adler: usize,
    reserved: usize,
}

impl ZStream {
    fn zeroed() -> Self {
        Self {
            next_in: ptr::null(),
            avail_in: 0,
            total_in: 0,
            next_out: ptr::null_mut(),
            avail_out: 0,
            total_out: 0,
            msg: ptr::null(),
            state: ptr::null_mut(),
            zalloc: ptr::null_mut(),
            zfree: ptr::null_mut(),
            opaque: ptr::null_mut(),
            data_type: 0,
            adler: 0,
            reserved: 0,
        }
    }
}

#[link(name = "z")]
extern "C" {
    fn zlibVersion() -> *const c_char;
    fn inflateInit2_(
        strm: *mut ZStream,
        window_bits: c_int,
        version: *const c_char,
        stream_size: c_int,
    ) -> c_int;
    fn inflate(strm: *mut ZStream, flush: c_int) -> c_int;
    fn inflateReset(strm: *mut ZStream) -> c_int;
    fn inflateEnd(strm: *mut ZStream) -> c_int;
    fn deflateInit2_(
        strm: *mut ZStream,
        level: c_int,
        method: c_int,
        window_bits: c_int,
        mem_level: c_int,
        strategy: c_int,
        version: *const c_char,
        stream_size: c_int,
    ) -> c_int;
    fn deflate(strm: *mut ZStream, flush: c_int) -> c_int;
    fn deflateEnd(strm: *mut ZStream) -> c_int;
}

/// Streaming gzip decompressor supporting concatenated multi-member gzip files.
pub struct GzipReader<R: Read> {
    inner: R,
    strm: Box<ZStream>,
    in_buf: Vec<u8>,
    in_pos: usize,
    in_len: usize,
    inner_eof: bool,
    member_active: bool,
    seen_member: bool,
    eof: bool,
}

unsafe impl<R: Read + Send> Send for GzipReader<R> {}

impl<R: Read> GzipReader<R> {
    pub fn new(inner: R) -> io::Result<Self> {
        let mut strm = Box::new(ZStream::zeroed());
        let rc = unsafe {
            inflateInit2_(
                strm.as_mut(),
                AUTO_WINDOW_BITS,
                zlibVersion(),
                size_of::<ZStream>() as c_int,
            )
        };
        if rc != Z_OK {
            return Err(io::Error::new(
                io::ErrorKind::Other,
                format!("zlib inflateInit2 failed with code {rc}"),
            ));
        }
        Ok(Self {
            inner,
            strm,
            in_buf: vec![0u8; IO_BUF_SIZE],
            in_pos: 0,
            in_len: 0,
            inner_eof: false,
            member_active: false,
            seen_member: false,
            eof: false,
        })
    }

    pub fn with_prefix(inner: R, prefix: &[u8]) -> io::Result<Self> {
        let mut reader = Self::new(inner)?;
        reader.in_buf[..prefix.len()].copy_from_slice(prefix);
        reader.in_len = prefix.len();
        Ok(reader)
    }
}

impl<R: Read> Drop for GzipReader<R> {
    fn drop(&mut self) {
        unsafe {
            inflateEnd(self.strm.as_mut());
        }
    }
}

impl<R: Read> Read for GzipReader<R> {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        if out.is_empty() || self.eof {
            return Ok(0);
        }
        loop {
            if self.in_pos == self.in_len && !self.inner_eof {
                let n = loop {
                    match self.inner.read(&mut self.in_buf) {
                        Ok(n) => break n,
                        Err(ref e) if e.kind() == io::ErrorKind::Interrupted => continue,
                        Err(e) => return Err(e),
                    }
                };
                self.in_pos = 0;
                self.in_len = n;
                if n == 0 {
                    self.inner_eof = true;
                }
            }

            let avail_in = (self.in_len - self.in_pos).min(u32::MAX as usize) as u32;
            if avail_in == 0 && self.inner_eof && !self.member_active {
                if !self.seen_member {
                    return Err(io::Error::new(
                        io::ErrorKind::UnexpectedEof,
                        "truncated gzip stream",
                    ));
                }
                self.eof = true;
                return Ok(0);
            }

            if avail_in > 0 {
                self.member_active = true;
            }

            let avail_out = out.len().min(u32::MAX as usize) as u32;
            self.strm.next_in = if avail_in == 0 {
                ptr::null()
            } else {
                unsafe { self.in_buf.as_ptr().add(self.in_pos) }
            };
            self.strm.avail_in = avail_in;
            self.strm.next_out = out.as_mut_ptr();
            self.strm.avail_out = avail_out;

            let rc = unsafe { inflate(self.strm.as_mut(), Z_NO_FLUSH) };
            let consumed = (avail_in - self.strm.avail_in) as usize;
            let produced = (avail_out - self.strm.avail_out) as usize;
            self.in_pos += consumed;

            if rc == Z_STREAM_END {
                self.member_active = false;
                self.seen_member = true;
                // Reset decoder to handle concatenated multi-member gzip streams (including BGZF).
                let reset_rc = unsafe { inflateReset(self.strm.as_mut()) };
                if reset_rc != Z_OK {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!("zlib inflateReset failed with code {reset_rc}"),
                    ));
                }
                if produced > 0 {
                    return Ok(produced);
                }
                continue;
            }
            if rc == Z_BUF_ERROR {
                if produced > 0 {
                    return Ok(produced);
                }
                if self.in_pos == self.in_len && !self.inner_eof {
                    continue;
                }
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "truncated gzip stream",
                ));
            }
            if rc != Z_OK {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("zlib inflate failed with code {rc}"),
                ));
            }
            if produced > 0 {
                return Ok(produced);
            }
            if consumed == 0 && self.inner_eof && self.in_pos == self.in_len {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "truncated gzip stream",
                ));
            }
        }
    }
}

/// Streaming gzip compressor backed by system `libz`.
pub struct GzipWriter<W: Write> {
    inner: W,
    strm: Box<ZStream>,
    out_buf: Vec<u8>,
    finished: bool,
}

unsafe impl<W: Write + Send> Send for GzipWriter<W> {}

impl<W: Write> GzipWriter<W> {
    pub fn new(inner: W, level: i32) -> io::Result<Self> {
        let mut strm = Box::new(ZStream::zeroed());
        let rc = unsafe {
            deflateInit2_(
                strm.as_mut(),
                level.clamp(1, 9) as c_int,
                Z_DEFLATED,
                GZIP_WINDOW_BITS,
                8,
                Z_DEFAULT_STRATEGY,
                zlibVersion(),
                size_of::<ZStream>() as c_int,
            )
        };
        if rc != Z_OK {
            return Err(io::Error::new(
                io::ErrorKind::Other,
                format!("zlib deflateInit2 failed with code {rc}"),
            ));
        }
        Ok(Self {
            inner,
            strm,
            out_buf: vec![0u8; IO_BUF_SIZE],
            finished: false,
        })
    }

    pub fn finish(&mut self) -> io::Result<()> {
        if self.finished {
            return Ok(());
        }
        self.finished = true;
        self.strm.next_in = ptr::null();
        self.strm.avail_in = 0;
        loop {
            self.strm.next_out = self.out_buf.as_mut_ptr();
            self.strm.avail_out = self.out_buf.len() as u32;
            let rc = unsafe { deflate(self.strm.as_mut(), Z_FINISH) };
            let produced = self.out_buf.len() - self.strm.avail_out as usize;
            if produced > 0 {
                self.inner.write_all(&self.out_buf[..produced])?;
            }
            if rc == Z_STREAM_END {
                break;
            }
            if rc != Z_OK {
                return Err(io::Error::new(
                    io::ErrorKind::Other,
                    format!("zlib deflate finish failed with code {rc}"),
                ));
            }
        }
        self.inner.flush()
    }
}

impl<W: Write> Drop for GzipWriter<W> {
    fn drop(&mut self) {
        let _ = self.finish();
        unsafe {
            deflateEnd(self.strm.as_mut());
        }
    }
}

impl<W: Write> Write for GzipWriter<W> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }
        let mut offset = 0;
        while offset < buf.len() {
            let chunk = (buf.len() - offset).min(u32::MAX as usize) as u32;
            self.strm.next_in = unsafe { buf.as_ptr().add(offset) };
            self.strm.avail_in = chunk;
            loop {
                self.strm.next_out = self.out_buf.as_mut_ptr();
                self.strm.avail_out = self.out_buf.len() as u32;
                let rc = unsafe { deflate(self.strm.as_mut(), Z_NO_FLUSH) };
                if rc != Z_OK {
                    return Err(io::Error::new(
                        io::ErrorKind::Other,
                        format!("zlib deflate failed with code {rc}"),
                    ));
                }
                let produced = self.out_buf.len() - self.strm.avail_out as usize;
                if produced > 0 {
                    self.inner.write_all(&self.out_buf[..produced])?;
                }
                if self.strm.avail_out != 0 {
                    break;
                }
            }
            offset += (chunk - self.strm.avail_in) as usize;
        }
        Ok(buf.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        self.inner.flush()
    }
}

/// Decompress gzipped bytes in memory (pass through if not gzip-prefixed).
pub fn gunzip_bytes(data: &[u8]) -> io::Result<Vec<u8>> {
    if data.len() >= 2 && data[0] == 0x1f && data[1] == 0x8b {
        let mut reader = GzipReader::new(data)?;
        let mut out = Vec::with_capacity(data.len() * 3);
        reader.read_to_end(&mut out)?;
        Ok(out)
    } else {
        Ok(data.to_vec())
    }
}

/// Reader that replays a small peeked prefix before delegating to the inner stream.
struct PrefixedReader<R: Read> {
    prefix: Vec<u8>,
    pos: usize,
    inner: R,
}

impl<R: Read> Read for PrefixedReader<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if self.pos < self.prefix.len() {
            let n = (self.prefix.len() - self.pos).min(buf.len());
            buf[..n].copy_from_slice(&self.prefix[self.pos..self.pos + n]);
            self.pos += n;
            return Ok(n);
        }
        self.inner.read(buf)
    }
}

/// Open a file or stdin with automatic gzip magic detection.
pub fn open_input_stream(path: &str) -> io::Result<Box<dyn Read + Send>> {
    let mut raw: Box<dyn Read + Send> = if is_stdin_spec(path) {
        Box::new(BufReader::with_capacity(IO_BUF_SIZE, io::stdin()))
    } else {
        let f = File::open(path)?;
        Box::new(BufReader::with_capacity(IO_BUF_SIZE, f))
    };

    let mut magic = [0u8; 2];
    let mut got = 0;
    while got < 2 {
        let n = raw.read(&mut magic[got..])?;
        if n == 0 {
            break;
        }
        got += n;
    }
    if got == 2 && magic[0] == 0x1f && magic[1] == 0x8b {
        Ok(Box::new(GzipReader::with_prefix(raw, &magic)?))
    } else {
        Ok(Box::new(PrefixedReader {
            prefix: magic[..got].to_vec(),
            pos: 0,
            inner: raw,
        }))
    }
}

/// Output stream that supports explicit checked finalization (such as gzip trailer emission).
pub trait FinishWrite: Write + Send {
    fn finish(&mut self) -> io::Result<()>;
}

impl<W: Write + Send> FinishWrite for BufWriter<W> {
    fn finish(&mut self) -> io::Result<()> {
        self.flush()
    }
}

impl<W: Write + Send> FinishWrite for GzipWriter<W> {
    fn finish(&mut self) -> io::Result<()> {
        GzipWriter::finish(self)
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Hash)]
enum PathIdentity {
    #[cfg(unix)]
    Inode(u64, u64),
    Canonical(PathBuf),
}

fn is_non_file_spec(spec: &str) -> bool {
    is_stdin_spec(spec)
        || is_stdout_spec(spec)
        || spec.eq_ignore_ascii_case("null")
        || spec.eq_ignore_ascii_case("none")
        || spec == "/dev/null"
}

fn normalize_lexical(path: &Path) -> PathBuf {
    let mut out = PathBuf::new();
    for comp in path.components() {
        match comp {
            Component::CurDir => {}
            Component::ParentDir => {
                if !out.pop() {
                    out.push(comp);
                }
            }
            other => out.push(other),
        }
    }
    out
}

fn canonicalize_path_allowing_missing(path: &Path) -> io::Result<PathBuf> {
    let mut current = if path.is_absolute() {
        path.to_path_buf()
    } else {
        env::current_dir()?.join(path)
    };
    for _ in 0..32 {
        match fs::symlink_metadata(&current) {
            Ok(meta) if meta.file_type().is_symlink() => {
                let target = fs::read_link(&current)?;
                current = if target.is_absolute() {
                    target
                } else {
                    current
                        .parent()
                        .unwrap_or_else(|| Path::new("/"))
                        .join(target)
                };
            }
            _ => break,
        }
    }
    let normalized = normalize_lexical(&current);
    let mut tail: Vec<std::ffi::OsString> = Vec::new();
    let mut ancestor = normalized.as_path();
    loop {
        if let Ok(canon) = fs::canonicalize(ancestor) {
            let mut full = canon;
            for part in tail.into_iter().rev() {
                full.push(part);
            }
            return Ok(full);
        }
        match ancestor.file_name() {
            Some(name) => {
                tail.push(name.to_os_string());
                match ancestor.parent() {
                    Some(parent) => ancestor = parent,
                    None => return Ok(normalized),
                }
            }
            None => return Ok(normalized),
        }
    }
}

fn path_identity(path: &Path) -> io::Result<PathIdentity> {
    #[cfg(unix)]
    if let Ok(meta) = fs::metadata(path) {
        return Ok(PathIdentity::Inode(meta.dev(), meta.ino()));
    }
    Ok(PathIdentity::Canonical(canonicalize_path_allowing_missing(
        path,
    )?))
}

/// Preflights all output paths against inputs, one another, and `overwrite=false`
/// before opening or truncating any destination file.
pub fn validate_output_paths(
    inputs: &[&str],
    outputs: &[&str],
    overwrite: bool,
) -> io::Result<()> {
    let mut input_ids: HashMap<PathIdentity, &str> = HashMap::new();
    for &inp in inputs {
        if is_non_file_spec(inp) {
            continue;
        }
        let id = path_identity(Path::new(inp))?;
        input_ids.entry(id).or_insert(inp);
    }

    let mut seen_outputs: HashMap<PathIdentity, &str> = HashMap::new();
    for &out in outputs {
        if is_non_file_spec(out) {
            continue;
        }
        let p = Path::new(out);
        let id = path_identity(p)?;
        if let Some(&inp) = input_ids.get(&id) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("output path '{out}' collides with input path '{inp}'"),
            ));
        }
        if let Some(prev) = seen_outputs.insert(id, out) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("duplicate output destination '{out}' collides with '{prev}'"),
            ));
        }
        if !overwrite && (p.exists() || fs::symlink_metadata(p).is_ok()) {
            return Err(io::Error::new(
                io::ErrorKind::AlreadyExists,
                format!("output file '{out}' already exists (pass ow=t to overwrite)"),
            ));
        }
    }
    Ok(())
}

/// Create an output file, using exclusive creation (`O_CREAT | O_EXCL`) when `overwrite` is false.
pub fn create_output_file(path: &str, overwrite: bool) -> io::Result<File> {
    let mut opts = OpenOptions::new();
    opts.write(true);
    if overwrite {
        opts.create(true).truncate(true);
    } else {
        opts.create_new(true);
    }
    opts.open(path)
}

/// Open a file or stdout with automatic `.gz` compression detection and checked finalization.
pub fn open_output_stream(
    path: &str,
    zip_level: i32,
    overwrite: bool,
) -> io::Result<Box<dyn FinishWrite>> {
    if is_stdout_spec(path) {
        let raw = BufWriter::with_capacity(IO_BUF_SIZE, io::stdout());
        if wants_gzip_output(path) {
            Ok(Box::new(GzipWriter::new(raw, zip_level)?))
        } else {
            Ok(Box::new(raw))
        }
    } else {
        let f = create_output_file(path, overwrite)?;
        let raw = BufWriter::with_capacity(IO_BUF_SIZE, f);
        if wants_gzip_output(path) {
            Ok(Box::new(GzipWriter::new(raw, zip_level)?))
        } else {
            Ok(Box::new(raw))
        }
    }
}

/// Single FASTQ read record (header without leading `@`, sequence, quality).
#[derive(Debug, Clone)]
pub struct FastqRecord {
    pub header: Vec<u8>,
    pub seq: Vec<u8>,
    pub qual: Vec<u8>,
}

impl FastqRecord {
    pub fn write_to<W: Write>(&self, w: &mut W) -> io::Result<()> {
        w.write_all(b"@")?;
        w.write_all(&self.header)?;
        w.write_all(b"\n")?;
        w.write_all(&self.seq)?;
        w.write_all(b"\n+\n")?;
        w.write_all(&self.qual)?;
        w.write_all(b"\n")
    }

    pub fn append_to_buf(&self, buf: &mut Vec<u8>) {
        buf.push(b'@');
        buf.extend_from_slice(&self.header);
        buf.push(b'\n');
        buf.extend_from_slice(&self.seq);
        buf.extend_from_slice(b"\n+\n");
        buf.extend_from_slice(&self.qual);
        buf.push(b'\n');
    }

    pub fn write_fasta_to<W: Write>(&self, w: &mut W) -> io::Result<()> {
        w.write_all(b">")?;
        w.write_all(&self.header)?;
        w.write_all(b"\n")?;
        w.write_all(&self.seq)?;
        w.write_all(b"\n")
    }

    pub fn append_fasta_to_buf(&self, buf: &mut Vec<u8>) {
        buf.push(b'>');
        buf.extend_from_slice(&self.header);
        buf.push(b'\n');
        buf.extend_from_slice(&self.seq);
        buf.push(b'\n');
    }

    pub fn write_formatted<W: Write>(&self, w: &mut W, fasta: bool) -> io::Result<()> {
        if fasta {
            self.write_fasta_to(w)
        } else {
            self.write_to(w)
        }
    }

    pub fn append_formatted(&self, buf: &mut Vec<u8>, fasta: bool) {
        if fasta {
            self.append_fasta_to_buf(buf);
        } else {
            self.append_to_buf(buf);
        }
    }

    pub fn truncate_right(&mut self, new_len: usize) {
        if new_len < self.seq.len() {
            self.seq.truncate(new_len);
            self.qual.truncate(new_len);
        }
    }

    pub fn trim_slice(&mut self, start: usize, end: usize) {
        let end = end.min(self.seq.len());
        let start = start.min(end);
        if start == 0 && end == self.seq.len() {
            return;
        }
        if start == 0 {
            self.seq.truncate(end);
            self.qual.truncate(end);
            return;
        }
        let len = end - start;
        self.seq.copy_within(start..end, 0);
        self.seq.truncate(len);
        self.qual.copy_within(start..end, 0);
        self.qual.truncate(len);
    }
}

/// Number of initial reads scanned when `qin=auto` is active.
const AUTO_QIN_PEEK: usize = 100;

/// Normalize a record's quality string to internal Phred+33 and set quality of `N`/`n` bases to Q0 (`'!'`).
pub fn normalize_record_qualities(rec: &mut FastqRecord, is_fastq: bool, qin: u8) {
    if is_fastq && qin != 33 {
        for q in &mut rec.qual {
            let phred = q.saturating_sub(qin).min(93);
            *q = 33 + phred;
        }
    }
    for (&base, q) in rec.seq.iter().zip(rec.qual.iter_mut()) {
        if base == b'N' || base == b'n' {
            *q = b'!';
        }
    }
}

/// Fast raw-byte line reader avoiding per-line UTF-8 validation.
/// Supports FASTQ and single- or multi-line FASTA records.
pub struct FastqReader {
    inner: Box<dyn Read + Send>,
    buf: Vec<u8>,
    pos: usize,
    len: usize,
    eof: bool,
    peeked: Option<FastqRecord>,
    pending_line: Option<Vec<u8>>,
    qin: u8,
    normalize_qual: bool,
}

impl FastqReader {
    pub fn new(inner: Box<dyn Read + Send>) -> Self {
        Self {
            inner,
            buf: vec![0u8; IO_BUF_SIZE],
            pos: 0,
            len: 0,
            eof: false,
            peeked: None,
            pending_line: None,
            qin: 33,
            normalize_qual: true,
        }
    }

    pub fn from_path(path: &str) -> io::Result<Self> {
        Ok(Self::new(open_input_stream(path)?))
    }

    fn from_path_raw(path: &str) -> io::Result<Self> {
        let mut r = Self::from_path(path)?;
        r.normalize_qual = false;
        Ok(r)
    }

    pub fn set_qin(&mut self, qin: u8) {
        self.qin = qin;
        self.normalize_qual = true;
    }

    fn read_line_bytes(&mut self, dst: &mut Vec<u8>) -> io::Result<bool> {
        dst.clear();
        loop {
            if self.pos < self.len {
                let slice = &self.buf[self.pos..self.len];
                if let Some(nl) = slice.iter().position(|&b| b == b'\n') {
                    dst.extend_from_slice(&slice[..nl]);
                    self.pos += nl + 1;
                    if dst.last() == Some(&b'\r') {
                        dst.pop();
                    }
                    return Ok(true);
                }
                dst.extend_from_slice(slice);
                self.pos = self.len;
            }
            if self.eof {
                if dst.last() == Some(&b'\r') {
                    dst.pop();
                }
                return Ok(!dst.is_empty());
            }
            let n = self.inner.read(&mut self.buf)?;
            self.pos = 0;
            self.len = n;
            if n == 0 {
                self.eof = true;
                if dst.last() == Some(&b'\r') {
                    dst.pop();
                }
                return Ok(!dst.is_empty());
            }
        }
    }

    fn next_record_with_kind(&mut self) -> io::Result<Option<(FastqRecord, bool)>> {
        let header_line = if let Some(line) = self.pending_line.take() {
            line
        } else {
            let mut line = Vec::with_capacity(96);
            loop {
                if !self.read_line_bytes(&mut line)? {
                    return Ok(None);
                }
                if !line.is_empty() {
                    break;
                }
            }
            line
        };

        if header_line[0] == b'@' {
            let header = header_line[1..].to_vec();
            let mut seq = Vec::with_capacity(160);
            if !self.read_line_bytes(&mut seq)? {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "truncated FASTQ record (missing sequence)",
                ));
            }
            let mut plus = Vec::with_capacity(16);
            if !self.read_line_bytes(&mut plus)? {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "truncated FASTQ record (missing '+' line)",
                ));
            }
            let mut qual = Vec::with_capacity(seq.len());
            if !self.read_line_bytes(&mut qual)? {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "truncated FASTQ record (missing quality)",
                ));
            }
            if qual.len() != seq.len() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "FASTQ sequence/quality length mismatch (seq={}, qual={})",
                        seq.len(),
                        qual.len()
                    ),
                ));
            }
            let mut rec = FastqRecord { header, seq, qual };
            if self.normalize_qual {
                normalize_record_qualities(&mut rec, true, self.qin);
            }
            Ok(Some((rec, true)))
        } else if header_line[0] == b'>' {
            // FASTA input (single-line or wrapped multi-line): synthesize Q30 qualities internally.
            let header = header_line[1..].to_vec();
            let mut seq = Vec::with_capacity(160);
            let mut line = Vec::with_capacity(160);
            loop {
                if !self.read_line_bytes(&mut line)? {
                    break;
                }
                if line.is_empty() {
                    continue;
                }
                if line[0] == b'>' {
                    self.pending_line = Some(line);
                    break;
                }
                seq.extend_from_slice(&line);
            }
            let qual = vec![b'?'; seq.len()];
            let mut rec = FastqRecord { header, seq, qual };
            if self.normalize_qual {
                normalize_record_qualities(&mut rec, false, 33);
            }
            Ok(Some((rec, false)))
        } else {
            Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "expected '@' or '>' at start of record, found '{}'",
                    header_line[0] as char
                ),
            ))
        }
    }

    pub fn next_record(&mut self) -> io::Result<Option<FastqRecord>> {
        if let Some(rec) = self.peeked.take() {
            return Ok(Some(rec));
        }
        Ok(self.next_record_with_kind()?.map(|(rec, _)| rec))
    }

    pub fn peek_record(&mut self) -> io::Result<Option<&FastqRecord>> {
        if self.peeked.is_none() {
            self.peeked = self.next_record()?;
        }
        Ok(self.peeked.as_ref())
    }
}

/// Pair or single read batch item.
#[derive(Debug, Clone)]
pub struct ReadUnit {
    pub r1: FastqRecord,
    pub r2: Option<FastqRecord>,
}

/// Unified reader supporting single-end, paired two-file, and interleaved FASTQ/FASTA inputs.
/// Normalizes Phred+64 inputs to Phred+33 internally and sets `N`/`n` qualities to Q0 (`'!'`).
pub struct PairReader {
    r1: FastqReader,
    r2: Option<FastqReader>,
    pub paired: bool,
    buffered: Vec<FastqRecord>,
    buf_idx: usize,
    buffered2: Vec<FastqRecord>,
    buf2_idx: usize,
    max_units: Option<usize>,
    read_units: usize,
    detected_qin: u8,
}

fn scan_qual_bytes(qual: &[u8], saw_lt_59: &mut bool, saw_gt_74: &mut bool) {
    for &b in qual {
        if b < 59 {
            *saw_lt_59 = true;
            break;
        }
        if b > 74 {
            *saw_gt_74 = true;
        }
    }
}

impl PairReader {
    pub fn open(io_cfg: &IoConfig, force_paired: bool) -> io::Result<Self> {
        let in1 = io_cfg
            .in1
            .as_deref()
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "missing in= or in1="))?;

        let has_in2 = io_cfg.in2.is_some();

        let (mut r1, r2, buffered, buffered2, detected_qin) = if let Some(explicit_qin) = io_cfg.qin {
            let mut reader = FastqReader::from_path(in1)?;
            reader.set_qin(explicit_qin);
            let r2 = match io_cfg.in2.as_deref() {
                Some(in2) => {
                    let mut r = FastqReader::from_path(in2)?;
                    r.set_qin(explicit_qin);
                    Some(r)
                }
                None => None,
            };
            let mut buf = Vec::new();
            let need_interleaved_probe = !has_in2
                && !force_paired
                && io_cfg.out2.is_none()
                && io_cfg.outm2.is_none()
                && io_cfg.interleaved.is_none();
            if need_interleaved_probe {
                if let Some(rec1) = reader.next_record()? {
                    buf.push(rec1);
                    if let Some(rec2) = reader.next_record()? {
                        buf.push(rec2);
                    }
                }
            }
            (reader, r2, buf, Vec::new(), explicit_qin)
        } else {
            // Auto-detect Phred+33 vs Phred+64 by scanning raw quality bytes across initial records
            // from both mates when split paired inputs are supplied.
            let mut reader = FastqReader::from_path_raw(in1)?;
            let mut r2 = match io_cfg.in2.as_deref() {
                Some(in2) => Some(FastqReader::from_path_raw(in2)?),
                None => None,
            };
            let mut raw_buf1: Vec<(FastqRecord, bool)> = Vec::new();
            let mut raw_buf2: Vec<(FastqRecord, bool)> = Vec::new();
            let mut saw_lt_59 = false;
            let mut saw_gt_74 = false;

            if let Some(ref mut r2_reader) = r2 {
                let pair_limit = match io_cfg.max_reads {
                    Some(limit) => limit.min(AUTO_QIN_PEEK / 2),
                    None => AUTO_QIN_PEEK / 2,
                };
                for _ in 0..pair_limit {
                    let rec1_opt = reader.next_record_with_kind()?;
                    let rec2_opt = r2_reader.next_record_with_kind()?;
                    match (rec1_opt, rec2_opt) {
                        (Some((rec1, is_fq1)), Some((rec2, is_fq2))) => {
                            if is_fq1 {
                                scan_qual_bytes(&rec1.qual, &mut saw_lt_59, &mut saw_gt_74);
                            }
                            if is_fq2 {
                                scan_qual_bytes(&rec2.qual, &mut saw_lt_59, &mut saw_gt_74);
                            }
                            raw_buf1.push((rec1, is_fq1));
                            raw_buf2.push((rec2, is_fq2));
                            if saw_lt_59 {
                                break;
                            }
                        }
                        (Some((rec1, is_fq1)), None) => {
                            if is_fq1 {
                                scan_qual_bytes(&rec1.qual, &mut saw_lt_59, &mut saw_gt_74);
                            }
                            raw_buf1.push((rec1, is_fq1));
                            break;
                        }
                        (None, Some((rec2, is_fq2))) => {
                            if is_fq2 {
                                scan_qual_bytes(&rec2.qual, &mut saw_lt_59, &mut saw_gt_74);
                            }
                            raw_buf2.push((rec2, is_fq2));
                            break;
                        }
                        (None, None) => break,
                    }
                }
            } else {
                let peek_limit = match io_cfg.max_reads {
                    Some(limit) => {
                        let mult = if force_paired || io_cfg.interleaved != Some(false) {
                            2
                        } else {
                            1
                        };
                        limit.saturating_mul(mult).min(AUTO_QIN_PEEK)
                    }
                    None => AUTO_QIN_PEEK,
                };
                while raw_buf1.len() < peek_limit {
                    let Some((rec, is_fastq)) = reader.next_record_with_kind()? else {
                        break;
                    };
                    if is_fastq {
                        scan_qual_bytes(&rec.qual, &mut saw_lt_59, &mut saw_gt_74);
                    }
                    raw_buf1.push((rec, is_fastq));
                    if saw_lt_59 && raw_buf1.len() >= 2 {
                        break;
                    }
                }
            }

            let detected = if !saw_lt_59 && saw_gt_74 { 64 } else { 33 };
            if detected != 33 {
                eprintln!(
                    "[INFO] Auto-detected Phred+{detected} quality encoding (qin={detected}); converting to Phred+33 internally"
                );
            }
            reader.set_qin(detected);
            if let Some(ref mut r2_reader) = r2 {
                r2_reader.set_qin(detected);
            }
            let mut buf1 = Vec::with_capacity(raw_buf1.len());
            for (mut rec, is_fastq) in raw_buf1 {
                normalize_record_qualities(&mut rec, is_fastq, detected);
                buf1.push(rec);
            }
            let mut buf2 = Vec::with_capacity(raw_buf2.len());
            for (mut rec, is_fastq) in raw_buf2 {
                normalize_record_qualities(&mut rec, is_fastq, detected);
                buf2.push(rec);
            }
            (reader, r2, buf1, buf2, detected)
        };

        let paired = if has_in2 {
            true
        } else if force_paired || io_cfg.out2.is_some() || io_cfg.outm2.is_some() {
            true
        } else if let Some(explicit) = io_cfg.interleaved {
            explicit
        } else if buffered.len() >= 2 {
            headers_look_paired(&buffered[0].header, &buffered[1].header)
        } else {
            // Fall back to peeking if explicit_qin didn't pre-fill two records.
            if buffered.is_empty() {
                false
            } else {
                let mut is_pair = false;
                if let Some(rec2) = r1.peek_record()? {
                    is_pair = headers_look_paired(&buffered[0].header, &rec2.header);
                }
                is_pair
            }
        };

        Ok(Self {
            r1,
            r2,
            paired,
            buffered,
            buf_idx: 0,
            buffered2,
            buf2_idx: 0,
            max_units: io_cfg.max_reads,
            read_units: 0,
            detected_qin,
        })
    }

    pub fn detected_qin(&self) -> u8 {
        self.detected_qin
    }

    fn next_r1(&mut self) -> io::Result<Option<FastqRecord>> {
        if self.buf_idx < self.buffered.len() {
            let rec = self.buffered[self.buf_idx].clone();
            self.buf_idx += 1;
            if self.buf_idx == self.buffered.len() {
                self.buffered.clear();
                self.buf_idx = 0;
            }
            return Ok(Some(rec));
        }
        self.r1.next_record()
    }

    fn next_r2(&mut self) -> io::Result<Option<FastqRecord>> {
        if self.buf2_idx < self.buffered2.len() {
            let rec = self.buffered2[self.buf2_idx].clone();
            self.buf2_idx += 1;
            if self.buf2_idx == self.buffered2.len() {
                self.buffered2.clear();
                self.buf2_idx = 0;
            }
            return Ok(Some(rec));
        }
        match self.r2 {
            Some(ref mut r2_reader) => r2_reader.next_record(),
            None => Ok(None),
        }
    }

    pub fn peek_first_header(&mut self) -> io::Result<Option<Vec<u8>>> {
        if self.buf_idx < self.buffered.len() {
            return Ok(Some(self.buffered[self.buf_idx].header.clone()));
        }
        Ok(self.r1.peek_record()?.map(|r| r.header.clone()))
    }

    pub fn next_unit(&mut self) -> io::Result<Option<ReadUnit>> {
        if let Some(limit) = self.max_units {
            if self.read_units >= limit {
                return Ok(None);
            }
        }
        let rec1 = match self.next_r1()? {
            Some(r) => r,
            None => {
                if self.r2.is_some() && self.next_r2()?.is_some() {
                    return Err(io::Error::new(
                        io::ErrorKind::UnexpectedEof,
                        "in1 ended before in2",
                    ));
                }
                return Ok(None);
            }
        };
        let rec2 = if self.r2.is_some() {
            match self.next_r2()? {
                Some(r) => Some(r),
                None => {
                    return Err(io::Error::new(
                        io::ErrorKind::UnexpectedEof,
                        "in2 ended before in1",
                    ))
                }
            }
        } else if self.paired {
            match self.next_r1()? {
                Some(r) => Some(r),
                None => {
                    return Err(io::Error::new(
                        io::ErrorKind::UnexpectedEof,
                        "interleaved input has an odd number of reads",
                    ))
                }
            }
        } else {
            None
        };
        self.read_units += 1;
        Ok(Some(ReadUnit { r1: rec1, r2: rec2 }))
    }

    pub fn next_chunk(&mut self, max_units: usize) -> io::Result<Vec<ReadUnit>> {
        let mut chunk = Vec::with_capacity(max_units);
        while chunk.len() < max_units {
            match self.next_unit()? {
                Some(u) => chunk.push(u),
                None => break,
            }
        }
        Ok(chunk)
    }
}

/// Detect whether two consecutive FASTQ headers represent R1 and R2 of a pair.
/// Handles native Illumina (`@inst:...:x:y 1:...` / `2:...`), legacy `/1` & `/2`,
/// and SRA paired headers (`@SRR123.1 ...` / `@SRR123.1 ...`).
pub fn headers_look_paired(h1: &[u8], h2: &[u8]) -> bool {
    let tok1 = first_token(h1);
    let tok2 = first_token(h2);
    if tok1.is_empty() || tok2.is_empty() {
        return false;
    }
    let base1 = strip_pair_suffix(tok1);
    let base2 = strip_pair_suffix(tok2);
    base1 == base2
}

fn first_token(h: &[u8]) -> &[u8] {
    match h.iter().position(|&b| b == b' ' || b == b'\t') {
        Some(pos) => &h[..pos],
        None => h,
    }
}

fn strip_pair_suffix(tok: &[u8]) -> &[u8] {
    if tok.len() >= 2 && tok[tok.len() - 2] == b'/' && (tok[tok.len() - 1] == b'1' || tok[tok.len() - 1] == b'2') {
        &tok[..tok.len() - 2]
    } else {
        tok
    }
}

/// Count colons in the first whitespace token of a header (excluding leading `@`).
pub fn header_first_token_colons(header: &[u8]) -> usize {
    let trimmed = header.strip_prefix(b"@").unwrap_or(header);
    first_token(trimmed).iter().filter(|&&b| b == b':').count()
}

/// Native Illumina coordinate parsed from `instr:run:fc:lane:tile:x:y`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct IlluminaCoord {
    pub lane: u32,
    pub tile: u32,
    pub x: i32,
    pub y: i32,
}

/// Parse native Illumina tile coordinates from the first whitespace token when it has >= 6 colons.
pub fn parse_illumina_coord(header: &[u8]) -> Option<IlluminaCoord> {
    let trimmed = header.strip_prefix(b"@").unwrap_or(header);
    let tok = strip_pair_suffix(first_token(trimmed));
    let mut parts = tok.split(|&b| b == b':');
    // Skip instrument, run, flowcell
    let _instr = parts.next()?;
    let _run = parts.next()?;
    let _fc = parts.next()?;
    let lane = parse_ascii_u32(parts.next()?)?;
    let tile = parse_ascii_u32(parts.next()?)?;
    let x = parse_ascii_i32(parts.next()?)?;
    let y = parse_ascii_i32(parts.next()?)?;
    Some(IlluminaCoord { lane, tile, x, y })
}

fn parse_ascii_u32(b: &[u8]) -> Option<u32> {
    if b.is_empty() {
        return None;
    }
    let mut val: u32 = 0;
    for &c in b {
        if !c.is_ascii_digit() {
            return None;
        }
        val = val.checked_mul(10)?.checked_add((c - b'0') as u32)?;
    }
    Some(val)
}

fn parse_ascii_i32(b: &[u8]) -> Option<i32> {
    if b.is_empty() {
        return None;
    }
    let (neg, digits) = if b[0] == b'-' {
        (true, &b[1..])
    } else {
        (false, b)
    };
    let u = parse_ascii_u32(digits)? as i32;
    Some(if neg { -u } else { u })
}

/// Paired or single-file output sink (supports interleaved single file or split R1/R2 files,
/// writing FASTA when the output path has a FASTA extension and FASTQ otherwise).
pub struct PairWriter {
    w1: Option<Box<dyn FinishWrite>>,
    w2: Option<Box<dyn FinishWrite>>,
    fasta1: bool,
    fasta2: bool,
}

impl PairWriter {
    pub fn open(
        out1: Option<&str>,
        out2: Option<&str>,
        zip_level: i32,
        overwrite: bool,
    ) -> io::Result<Self> {
        let fasta1 = out1.map_or(false, wants_fasta_output);
        let fasta2 = out2.map_or(false, wants_fasta_output);
        let w1 = match out1 {
            Some(p) => Some(open_output_stream(p, zip_level, overwrite)?),
            None => None,
        };
        let w2 = match out2 {
            Some(p) => Some(open_output_stream(p, zip_level, overwrite)?),
            None => None,
        };
        Ok(Self {
            w1,
            w2,
            fasta1,
            fasta2,
        })
    }

    #[cfg(test)]
    pub fn from_sinks(
        w1: Option<Box<dyn FinishWrite>>,
        w2: Option<Box<dyn FinishWrite>>,
        fasta1: bool,
        fasta2: bool,
    ) -> Self {
        Self {
            w1,
            w2,
            fasta1,
            fasta2,
        }
    }

    pub fn is_active(&self) -> bool {
        self.w1.is_some() || self.w2.is_some()
    }

    pub fn write_unit(&mut self, r1: &FastqRecord, r2: Option<&FastqRecord>) -> io::Result<()> {
        if let Some(ref mut w1) = self.w1 {
            r1.write_formatted(w1, self.fasta1)?;
            if let Some(rec2) = r2 {
                if let Some(ref mut w2) = self.w2 {
                    rec2.write_formatted(w2, self.fasta2)?;
                } else {
                    rec2.write_formatted(w1, self.fasta1)?;
                }
            }
        } else if let (Some(ref mut w2), Some(rec2)) = (&mut self.w2, r2) {
            rec2.write_formatted(w2, self.fasta2)?;
        }
        Ok(())
    }

    pub fn write_raw_buffers(&mut self, buf1: &[u8], buf2: &[u8]) -> io::Result<()> {
        if let Some(ref mut w1) = self.w1 {
            if !buf1.is_empty() {
                w1.write_all(buf1)?;
            }
            if let Some(ref mut w2) = self.w2 {
                if !buf2.is_empty() {
                    w2.write_all(buf2)?;
                }
            } else if !buf2.is_empty() {
                w1.write_all(buf2)?;
            }
        } else if let Some(ref mut w2) = self.w2 {
            if !buf2.is_empty() {
                w2.write_all(buf2)?;
            }
        }
        Ok(())
    }

    #[cfg(test)]
    pub fn flush(&mut self) -> io::Result<()> {
        if let Some(ref mut w1) = self.w1 {
            w1.flush()?;
        }
        if let Some(ref mut w2) = self.w2 {
            w2.flush()?;
        }
        Ok(())
    }

    /// Explicitly finalizes compressors and flushes both output streams, returning any I/O error.
    pub fn finish(&mut self) -> io::Result<()> {
        let mut first_err: Option<io::Error> = None;
        if let Some(ref mut w1) = self.w1 {
            if let Err(e) = w1.finish() {
                first_err = Some(e);
            }
        }
        if let Some(ref mut w2) = self.w2 {
            if let Err(e) = w2.finish() {
                if first_err.is_none() {
                    first_err = Some(e);
                }
            }
        }
        match first_err {
            Some(e) => Err(e),
            None => Ok(()),
        }
    }
}

/// Multi-line FASTA or FASTQ reference sequence record.
#[derive(Debug, Clone)]
pub struct RefSequence {
    pub name: String,
    pub seq: Vec<u8>,
}

/// Parse FASTA or FASTQ reference sequences from raw bytes (handles multi-line FASTA and `.gz`).
pub fn parse_reference_bytes(raw: &[u8]) -> io::Result<Vec<RefSequence>> {
    let data = gunzip_bytes(raw)?;
    let mut seqs = Vec::new();
    let mut lines = data.split(|&b| b == b'\n').peekable();

    // Skip leading empty lines
    while let Some(&line) = lines.peek() {
        let t = trim_cr(line);
        if !t.is_empty() {
            break;
        }
        lines.next();
    }

    let first_byte = match lines.peek() {
        Some(&line) => trim_cr(line).first().copied().unwrap_or(0),
        None => return Ok(seqs),
    };

    if first_byte == b'>' {
        let mut cur_name: Option<String> = None;
        let mut cur_seq: Vec<u8> = Vec::new();
        for line in lines {
            let line = trim_cr(line);
            if line.is_empty() {
                continue;
            }
            if line[0] == b'>' {
                if let Some(name) = cur_name.take() {
                    if !cur_seq.is_empty() {
                        seqs.push(RefSequence {
                            name,
                            seq: std::mem::take(&mut cur_seq),
                        });
                    }
                }
                let header = &line[1..];
                let name = String::from_utf8_lossy(first_token(header)).into_owned();
                cur_name = Some(name);
            } else {
                cur_seq.extend_from_slice(line);
            }
        }
        if let Some(name) = cur_name {
            if !cur_seq.is_empty() {
                seqs.push(RefSequence { name, seq: cur_seq });
            }
        }
    } else if first_byte == b'@' {
        while let Some(h) = lines.next() {
            let h = trim_cr(h);
            if h.is_empty() {
                continue;
            }
            let seq = match lines.next() {
                Some(s) => trim_cr(s).to_vec(),
                None => break,
            };
            let _plus = lines.next();
            let _qual = lines.next();
            let header = h.strip_prefix(b"@").unwrap_or(h);
            let name = String::from_utf8_lossy(first_token(header)).into_owned();
            if !seq.is_empty() {
                seqs.push(RefSequence { name, seq });
            }
        }
    }
    Ok(seqs)
}

fn trim_cr(line: &[u8]) -> &[u8] {
    line.strip_suffix(b"\r").unwrap_or(line)
}

/// Read an entire file (plain or gzip) and parse all reference sequences.
pub fn load_reference_file(path: &str) -> io::Result<Vec<RefSequence>> {
    let mut f = File::open(path)?;
    let mut raw = Vec::new();
    f.read_to_end(&mut raw)?;
    parse_reference_bytes(&raw)
}
