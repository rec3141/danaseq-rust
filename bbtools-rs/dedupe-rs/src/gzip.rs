//! Streaming gzip reader and writer backed by system libz (`#[link(name = "z")]`).
//! Supports multi-member gzip streams and detects truncated streams, CRC errors,
//! and trailing non-gzip garbage without background threads.

use std::collections::HashMap;
use std::env;
use std::ffi::{c_char, c_int, c_uint, c_ulong, c_void, CStr};
use std::fs::{self, File, OpenOptions};
use std::io::{self, BufReader, BufWriter, Read, Write};
#[cfg(unix)]
use std::os::unix::fs::MetadataExt;
use std::path::{Component, Path, PathBuf};

const Z_NO_FLUSH: c_int = 0;
const Z_FINISH: c_int = 4;

const Z_OK: c_int = 0;
const Z_STREAM_END: c_int = 1;
const Z_BUF_ERROR: c_int = -5;

const Z_DEFLATED: c_int = 8;
const Z_DEFAULT_STRATEGY: c_int = 0;

const GZIP_WINDOW_BITS: c_int = 15 + 16;
const BUF_SIZE: usize = 128 * 1024;

#[repr(C)]
struct ZStream {
    next_in: *const u8,
    avail_in: c_uint,
    total_in: c_ulong,
    next_out: *mut u8,
    avail_out: c_uint,
    total_out: c_ulong,
    msg: *const c_char,
    state: *mut c_void,
    zalloc: *mut c_void,
    zfree: *mut c_void,
    opaque: *mut c_void,
    data_type: c_int,
    adler: c_ulong,
    reserved: c_ulong,
}

impl ZStream {
    fn zeroed() -> Self {
        Self {
            next_in: std::ptr::null(),
            avail_in: 0,
            total_in: 0,
            next_out: std::ptr::null_mut(),
            avail_out: 0,
            total_out: 0,
            msg: std::ptr::null(),
            state: std::ptr::null_mut(),
            zalloc: std::ptr::null_mut(),
            zfree: std::ptr::null_mut(),
            opaque: std::ptr::null_mut(),
            data_type: 0,
            adler: 0,
            reserved: 0,
        }
    }

    fn err_msg(&self) -> String {
        if self.msg.is_null() {
            String::new()
        } else {
            // SAFETY: zlib guarantees `msg` is a NUL-terminated static C string when non-null.
            unsafe { CStr::from_ptr(self.msg) }
                .to_string_lossy()
                .into_owned()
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

/// Streaming gzip decompressor over any `Read` source with strict truncation and CRC checks.
pub struct GzipReader<R: Read> {
    inner: R,
    // Heap-allocated so zlib's internal back-pointer to `z_stream` stays valid across moves.
    strm: Box<ZStream>,
    in_buf: Vec<u8>,
    in_pos: usize,
    in_len: usize,
    eof_reached: bool,
    stream_done: bool,
    initialized: bool,
}

impl<R: Read> GzipReader<R> {
    pub fn new(inner: R, initial_bytes: &[u8]) -> io::Result<Self> {
        let mut strm = Box::new(ZStream::zeroed());
        let ret = unsafe {
            inflateInit2_(
                &mut *strm,
                GZIP_WINDOW_BITS,
                zlibVersion(),
                std::mem::size_of::<ZStream>() as c_int,
            )
        };
        if ret != Z_OK {
            return Err(io::Error::new(
                io::ErrorKind::Other,
                format!("zlib inflateInit2 failed (code {})", ret),
            ));
        }

        let mut in_buf = vec![0u8; BUF_SIZE.max(initial_bytes.len())];
        in_buf[..initial_bytes.len()].copy_from_slice(initial_bytes);

        Ok(Self {
            inner,
            strm,
            in_buf,
            in_pos: 0,
            in_len: initial_bytes.len(),
            eof_reached: false,
            stream_done: false,
            initialized: true,
        })
    }

    fn fill_input(&mut self) -> io::Result<usize> {
        if self.in_pos > 0 {
            let rem = self.in_len - self.in_pos;
            if rem > 0 {
                self.in_buf.copy_within(self.in_pos..self.in_len, 0);
            }
            self.in_pos = 0;
            self.in_len = rem;
        }
        if self.in_len == self.in_buf.len() {
            return Ok(self.in_len);
        }
        loop {
            match self.inner.read(&mut self.in_buf[self.in_len..]) {
                Ok(0) => {
                    self.eof_reached = true;
                    return Ok(self.in_len);
                }
                Ok(n) => {
                    self.in_len += n;
                    return Ok(self.in_len);
                }
                Err(ref e) if e.kind() == io::ErrorKind::Interrupted => continue,
                Err(e) => return Err(e),
            }
        }
    }
}

impl<R: Read> Read for GzipReader<R> {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        if out.is_empty() || self.stream_done {
            return Ok(0);
        }

        loop {
            if self.in_pos >= self.in_len && !self.eof_reached {
                self.fill_input()?;
            }

            let avail = self.in_len - self.in_pos;
            if avail == 0 && self.eof_reached {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "truncated gzip stream (unexpected EOF before member trailer)",
                ));
            }

            self.strm.next_in = self.in_buf[self.in_pos..self.in_len].as_ptr();
            self.strm.avail_in = avail.min(c_uint::MAX as usize) as c_uint;
            self.strm.next_out = out.as_mut_ptr();
            self.strm.avail_out = out.len().min(c_uint::MAX as usize) as c_uint;

            let in_before = self.strm.avail_in as usize;
            let out_before = self.strm.avail_out as usize;

            let ret = unsafe { inflate(&mut *self.strm, Z_NO_FLUSH) };

            let consumed = in_before - self.strm.avail_in as usize;
            let produced = out_before - self.strm.avail_out as usize;
            self.in_pos += consumed;

            match ret {
                Z_OK => {
                    if produced > 0 {
                        return Ok(produced);
                    }
                    if consumed == 0 && self.in_pos >= self.in_len && self.eof_reached {
                        return Err(io::Error::new(
                            io::ErrorKind::UnexpectedEof,
                            "truncated gzip stream",
                        ));
                    }
                }
                Z_BUF_ERROR => {
                    if produced > 0 {
                        return Ok(produced);
                    }
                    if self.eof_reached && self.in_pos >= self.in_len {
                        return Err(io::Error::new(
                            io::ErrorKind::UnexpectedEof,
                            "truncated gzip stream",
                        ));
                    }
                }
                Z_STREAM_END => {
                    // Check whether another concatenated gzip member follows.
                    while (self.in_len - self.in_pos) < 2 && !self.eof_reached {
                        let before = self.in_len - self.in_pos;
                        self.fill_input()?;
                        if self.in_len - self.in_pos == before {
                            break;
                        }
                    }
                    let rem = self.in_len - self.in_pos;
                    if rem == 0 {
                        self.stream_done = true;
                        return Ok(produced);
                    }
                    if rem >= 2
                        && self.in_buf[self.in_pos] == 0x1f
                        && self.in_buf[self.in_pos + 1] == 0x8b
                    {
                        let rret = unsafe { inflateReset(&mut *self.strm) };
                        if rret != Z_OK {
                            return Err(io::Error::new(
                                io::ErrorKind::Other,
                                format!("zlib inflateReset failed (code {})", rret),
                            ));
                        }
                        if produced > 0 {
                            return Ok(produced);
                        }
                    } else {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            format!(
                                "trailing non-gzip data after gzip member ({} trailing byte(s))",
                                rem
                            ),
                        ));
                    }
                }
                code => {
                    let msg = self.strm.err_msg();
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        if msg.is_empty() {
                            format!("corrupt gzip stream (zlib code {})", code)
                        } else {
                            format!("corrupt gzip stream (zlib code {}): {}", code, msg)
                        },
                    ));
                }
            }
        }
    }
}

impl<R: Read> Drop for GzipReader<R> {
    fn drop(&mut self) {
        if self.initialized {
            unsafe {
                inflateEnd(&mut *self.strm);
            }
            self.initialized = false;
        }
    }
}

/// Streaming gzip compressor over any `Write` sink.
pub struct GzipWriter<W: Write> {
    inner: Option<W>,
    // Heap-allocated so zlib's internal back-pointer to `z_stream` stays valid across moves.
    strm: Box<ZStream>,
    out_buf: Vec<u8>,
    initialized: bool,
    finished: bool,
}

impl<W: Write> GzipWriter<W> {
    pub fn new(inner: W, level: i32) -> io::Result<Self> {
        let mut strm = Box::new(ZStream::zeroed());
        let clamped = level.clamp(1, 9);
        let ret = unsafe {
            deflateInit2_(
                &mut *strm,
                clamped as c_int,
                Z_DEFLATED,
                GZIP_WINDOW_BITS,
                8,
                Z_DEFAULT_STRATEGY,
                zlibVersion(),
                std::mem::size_of::<ZStream>() as c_int,
            )
        };
        if ret != Z_OK {
            return Err(io::Error::new(
                io::ErrorKind::Other,
                format!("zlib deflateInit2 failed (code {})", ret),
            ));
        }

        Ok(Self {
            inner: Some(inner),
            strm,
            out_buf: vec![0u8; BUF_SIZE],
            initialized: true,
            finished: false,
        })
    }

    fn deflate_chunk(&mut self, data: &[u8], flush: c_int) -> io::Result<()> {
        let inner = self
            .inner
            .as_mut()
            .ok_or_else(|| io::Error::new(io::ErrorKind::BrokenPipe, "gzip writer already closed"))?;

        let mut offset = 0usize;
        loop {
            let chunk = &data[offset..];
            self.strm.next_in = if chunk.is_empty() {
                std::ptr::null()
            } else {
                chunk.as_ptr()
            };
            self.strm.avail_in = chunk.len().min(c_uint::MAX as usize) as c_uint;
            let in_before = self.strm.avail_in as usize;

            self.strm.next_out = self.out_buf.as_mut_ptr();
            self.strm.avail_out = self.out_buf.len() as c_uint;

            let ret = unsafe { deflate(&mut *self.strm, flush) };
            let consumed = in_before - self.strm.avail_in as usize;
            let produced = self.out_buf.len() - self.strm.avail_out as usize;
            offset += consumed;

            if produced > 0 {
                inner.write_all(&self.out_buf[..produced])?;
            }

            if flush == Z_FINISH {
                if ret == Z_STREAM_END {
                    return Ok(());
                }
                if ret != Z_OK && ret != Z_BUF_ERROR {
                    return Err(io::Error::new(
                        io::ErrorKind::Other,
                        format!("zlib deflate finish failed (code {})", ret),
                    ));
                }
            } else {
                if ret != Z_OK && ret != Z_BUF_ERROR {
                    return Err(io::Error::new(
                        io::ErrorKind::Other,
                        format!("zlib deflate failed (code {})", ret),
                    ));
                }
                if offset >= data.len() && self.strm.avail_out > 0 {
                    return Ok(());
                }
            }
        }
    }

    pub fn finish(&mut self) -> io::Result<()> {
        if self.finished {
            return Ok(());
        }
        self.deflate_chunk(&[], Z_FINISH)?;
        if let Some(ref mut inner) = self.inner {
            inner.flush()?;
        }
        self.finished = true;
        Ok(())
    }
}

impl<W: Write> Write for GzipWriter<W> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }
        self.deflate_chunk(buf, Z_NO_FLUSH)?;
        Ok(buf.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        if let Some(ref mut inner) = self.inner {
            inner.flush()?;
        }
        Ok(())
    }
}

impl<W: Write> Drop for GzipWriter<W> {
    fn drop(&mut self) {
        if self.initialized {
            if !self.finished {
                let _ = self.finish();
            }
            unsafe {
                deflateEnd(&mut *self.strm);
            }
            self.initialized = false;
        }
    }
}

/// Prefixed reader for plain (non-gzip) streams after magic-byte peeking.
struct PrefixedReader<R: Read> {
    prefix: [u8; 2],
    prefix_pos: usize,
    prefix_len: usize,
    inner: R,
}

impl<R: Read> Read for PrefixedReader<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if self.prefix_pos < self.prefix_len {
            let rem = self.prefix_len - self.prefix_pos;
            let n = rem.min(buf.len());
            buf[..n].copy_from_slice(&self.prefix[self.prefix_pos..self.prefix_pos + n]);
            self.prefix_pos += n;
            return Ok(n);
        }
        self.inner.read(buf)
    }
}

/// Opens a file or stdin, automatically decompressing gzip streams detected by magic bytes.
pub fn open_auto_reader(spec: &str) -> io::Result<BufReader<Box<dyn Read>>> {
    let is_stdin = spec == "-" || spec == "stdin" || spec.starts_with("stdin.");
    let raw: Box<dyn Read> = if is_stdin {
        Box::new(io::stdin())
    } else {
        Box::new(File::open(spec).map_err(|e| {
            io::Error::new(e.kind(), format!("failed to open '{}': {}", spec, e))
        })?)
    };
    wrap_auto_reader(raw, is_gzip_extension(spec))
}

/// Wraps any `Read` with automatic gzip detection from its leading magic bytes.
/// If `expect_gzip` is true and the stream is non-empty without gzip magic, returns an error.
pub fn wrap_auto_reader(mut raw: Box<dyn Read>, expect_gzip: bool) -> io::Result<BufReader<Box<dyn Read>>> {
    let mut magic = [0u8; 2];
    let mut got = 0usize;
    while got < 2 {
        match raw.read(&mut magic[got..]) {
            Ok(0) => break,
            Ok(n) => got += n,
            Err(ref e) if e.kind() == io::ErrorKind::Interrupted => continue,
            Err(e) => return Err(e),
        }
    }

    if got == 2 && magic[0] == 0x1f && magic[1] == 0x8b {
        let gz = GzipReader::new(raw, &magic)?;
        return Ok(BufReader::with_capacity(256 * 1024, Box::new(gz)));
    }

    if expect_gzip && got > 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "file has .gz extension but does not start with gzip magic bytes (0x1f 0x8b)",
        ));
    }

    let plain = PrefixedReader {
        prefix: magic,
        prefix_pos: 0,
        prefix_len: got,
        inner: raw,
    };
    Ok(BufReader::with_capacity(256 * 1024, Box::new(plain)))
}

/// Checks whether a filename requests gzip compression.
pub fn is_gzip_extension(path: &str) -> bool {
    let lower = path.to_ascii_lowercase();
    lower.ends_with(".gz") || lower.ends_with(".bgz") || lower.ends_with(".gzip")
}

/// Checks whether an output spec discards output (`null` or `/dev/null`).
pub fn is_null_output(spec: &str) -> bool {
    spec.eq_ignore_ascii_case("null") || spec == "/dev/null"
}

/// Output writer wrapper that finalizes gzip cleanly on explicit finish or drop.
pub enum AutoWriter {
    Null,
    Plain(BufWriter<Box<dyn Write>>),
    Gzip(GzipWriter<BufWriter<Box<dyn Write>>>),
}

impl AutoWriter {
    pub fn create(spec: &str, overwrite: bool, ziplevel: i32) -> io::Result<Self> {
        if is_null_output(spec) {
            return Ok(Self::Null);
        }
        let is_stdout = spec == "-" || spec == "stdout" || spec.starts_with("stdout.");
        let sink: Box<dyn Write> = if is_stdout {
            Box::new(io::stdout())
        } else {
            let p = Path::new(spec);
            let mut opts = OpenOptions::new();
            opts.write(true);
            if overwrite {
                opts.create(true).truncate(true);
            } else {
                opts.create_new(true);
            }
            Box::new(opts.open(p).map_err(|e| {
                if e.kind() == io::ErrorKind::AlreadyExists {
                    io::Error::new(
                        io::ErrorKind::AlreadyExists,
                        format!("output file '{}' already exists (use ow=t to overwrite)", spec),
                    )
                } else {
                    io::Error::new(e.kind(), format!("failed to create '{}': {}", spec, e))
                }
            })?)
        };
        let buffered = BufWriter::with_capacity(256 * 1024, sink);
        if is_gzip_extension(spec) {
            Ok(Self::Gzip(GzipWriter::new(buffered, ziplevel)?))
        } else {
            Ok(Self::Plain(buffered))
        }
    }

    pub fn finish(mut self) -> io::Result<()> {
        match &mut self {
            Self::Null => Ok(()),
            Self::Plain(w) => w.flush(),
            Self::Gzip(gz) => gz.finish(),
        }
    }
}

impl Write for AutoWriter {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        match self {
            Self::Null => Ok(buf.len()),
            Self::Plain(w) => w.write(buf),
            Self::Gzip(gz) => gz.write(buf),
        }
    }

    fn flush(&mut self) -> io::Result<()> {
        match self {
            Self::Null => Ok(()),
            Self::Plain(w) => w.flush(),
            Self::Gzip(gz) => gz.flush(),
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Hash)]
enum PathIdentity {
    #[cfg(unix)]
    Inode(u64, u64),
    Canonical(PathBuf),
}

fn is_non_file_spec(spec: &str) -> bool {
    is_null_output(spec)
        || spec == "-"
        || spec.eq_ignore_ascii_case("stdin")
        || spec.to_ascii_lowercase().starts_with("stdin.")
        || spec.eq_ignore_ascii_case("stdout")
        || spec.to_ascii_lowercase().starts_with("stdout.")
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
                format!("output path '{}' collides with input path '{}'", out, inp),
            ));
        }
        if let Some(prev) = seen_outputs.insert(id, out) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "duplicate output destination '{}' collides with '{}'",
                    out, prev
                ),
            ));
        }
        if !overwrite && (p.exists() || fs::symlink_metadata(p).is_ok()) {
            return Err(io::Error::new(
                io::ErrorKind::AlreadyExists,
                format!("output file '{}' already exists (use ow=t to overwrite)", out),
            ));
        }
    }
    Ok(())
}
