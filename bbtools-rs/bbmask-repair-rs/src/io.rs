//! Zero-dependency streaming gzip (`libz`) and FASTA/FASTQ I/O.

use std::ffi::{c_char, c_int, c_void};
use std::fs::{File, OpenOptions};
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::mem::size_of;
use std::path::Path;
use std::ptr;

use crate::cli::{is_stdin_spec, is_stdout_spec, wants_gzip};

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

/// Streaming gzip decompressor supporting multi-member concatenated gzip streams.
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
    pub fn with_prefix(inner: R, prefix: &[u8]) -> io::Result<Self> {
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
                format!("zlib inflateInit2 failed: {rc}"),
            ));
        }
        let mut in_buf = vec![0u8; IO_BUF_SIZE];
        in_buf[..prefix.len()].copy_from_slice(prefix);
        Ok(Self {
            inner,
            strm,
            in_buf,
            in_pos: 0,
            in_len: prefix.len(),
            inner_eof: false,
            member_active: false,
            seen_member: false,
            eof: false,
        })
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
                std::ptr::null()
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
                let rrc = unsafe { inflateReset(self.strm.as_mut()) };
                if rrc != Z_OK {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!("zlib inflateReset failed: {rrc}"),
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

/// Streaming gzip compressor writing standard RFC 1952 gzip members.
pub struct GzipWriter<W: Write> {
    inner: W,
    strm: Box<ZStream>,
    out_buf: Vec<u8>,
    finished: bool,
}

unsafe impl<W: Write + Send> Send for GzipWriter<W> {}

impl<W: Write> GzipWriter<W> {
    pub fn new(inner: W, level: c_int) -> io::Result<Self> {
        let mut strm = Box::new(ZStream::zeroed());
        let rc = unsafe {
            deflateInit2_(
                strm.as_mut(),
                level.clamp(1, 9),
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
                format!("zlib deflateInit2 failed: {rc}"),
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
                    format!("zlib deflate finish failed: {rc}"),
                ));
            }
        }
        self.inner.flush()
    }
}

impl<W: Write> Write for GzipWriter<W> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }
        let chunk_len = buf.len().min(u32::MAX as usize);
        self.strm.next_in = buf.as_ptr();
        self.strm.avail_in = chunk_len as u32;
        while self.strm.avail_in > 0 {
            self.strm.next_out = self.out_buf.as_mut_ptr();
            self.strm.avail_out = self.out_buf.len() as u32;
            let rc = unsafe { deflate(self.strm.as_mut(), Z_NO_FLUSH) };
            if rc != Z_OK {
                return Err(io::Error::new(
                    io::ErrorKind::Other,
                    format!("zlib deflate failed: {rc}"),
                ));
            }
            let produced = self.out_buf.len() - self.strm.avail_out as usize;
            if produced > 0 {
                self.inner.write_all(&self.out_buf[..produced])?;
            }
        }
        Ok(chunk_len)
    }

    fn flush(&mut self) -> io::Result<()> {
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

/// Reader that replays a small peeked prefix before delegating to the underlying reader.
struct PrefixedReader<R: Read> {
    prefix: [u8; 2],
    pos: usize,
    len: usize,
    inner: R,
}

impl<R: Read> Read for PrefixedReader<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if self.pos < self.len {
            let n = (self.len - self.pos).min(buf.len());
            buf[..n].copy_from_slice(&self.prefix[self.pos..self.pos + n]);
            self.pos += n;
            return Ok(n);
        }
        self.inner.read(buf)
    }
}

/// Open a plain or gzipped input stream with magic-byte auto-detection.
pub fn open_input(path: &str) -> io::Result<BufReader<Box<dyn Read + Send>>> {
    let mut raw: Box<dyn Read + Send> = if is_stdin_spec(path) {
        Box::new(io::stdin())
    } else {
        Box::new(File::open(path)?)
    };
    let mut magic = [0u8; 2];
    let mut n = 0usize;
    while n < 2 {
        let r = raw.read(&mut magic[n..])?;
        if r == 0 {
            break;
        }
        n += r;
    }
    let reader: Box<dyn Read + Send> = if n == 2 && magic[0] == 0x1f && magic[1] == 0x8b {
        Box::new(GzipReader::with_prefix(raw, &magic)?)
    } else {
        Box::new(PrefixedReader {
            prefix: magic,
            pos: 0,
            len: n,
            inner: raw,
        })
    };
    Ok(BufReader::with_capacity(IO_BUF_SIZE, reader))
}

/// Output stream supporting plain, gzip-compressed, and background-threaded gzip writes
/// with explicit finalization error propagation.
pub enum OutputWriter {
    Plain(BufWriter<Box<dyn Write + Send>>),
    Gzip(GzipWriter<BufWriter<Box<dyn Write + Send>>>),
    Threaded(ThreadedWriter),
}

impl OutputWriter {
    /// Finalizes compression (if gzipped), joins any background writer thread, and flushes all bytes.
    pub fn finish(&mut self) -> io::Result<()> {
        match self {
            Self::Plain(w) => w.flush(),
            Self::Gzip(g) => g.finish(),
            Self::Threaded(t) => t.finish_thread(),
        }
    }
}

impl Write for OutputWriter {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        match self {
            Self::Plain(w) => w.write(buf),
            Self::Gzip(g) => g.write(buf),
            Self::Threaded(t) => t.write(buf),
        }
    }

    fn flush(&mut self) -> io::Result<()> {
        match self {
            Self::Plain(w) => w.flush(),
            Self::Gzip(g) => g.flush(),
            Self::Threaded(t) => t.flush(),
        }
    }
}

/// Background-thread buffered writer overlapping gzip compression with producer work.
pub struct ThreadedWriter {
    tx: Option<std::sync::mpsc::SyncSender<Vec<u8>>>,
    handle: Option<std::thread::JoinHandle<io::Result<()>>>,
    buf: Vec<u8>,
}

impl ThreadedWriter {
    pub fn new(mut inner: OutputWriter) -> Self {
        let (tx, rx) = std::sync::mpsc::sync_channel::<Vec<u8>>(6);
        let handle = std::thread::spawn(move || -> io::Result<()> {
            while let Ok(chunk) = rx.recv() {
                inner.write_all(&chunk)?;
            }
            inner.finish()
        });
        Self {
            tx: Some(tx),
            handle: Some(handle),
            buf: Vec::with_capacity(IO_BUF_SIZE),
        }
    }

    fn flush_chunk(&mut self) -> io::Result<()> {
        if self.buf.is_empty() {
            return Ok(());
        }
        let chunk = std::mem::replace(&mut self.buf, Vec::with_capacity(IO_BUF_SIZE));
        if let Some(ref tx) = self.tx {
            tx.send(chunk).map_err(|_| {
                io::Error::new(io::ErrorKind::BrokenPipe, "background writer thread exited")
            })?;
        }
        Ok(())
    }

    fn finish_thread(&mut self) -> io::Result<()> {
        self.flush_chunk()?;
        self.tx.take();
        if let Some(h) = self.handle.take() {
            match h.join() {
                Ok(res) => res?,
                Err(_) => {
                    return Err(io::Error::new(
                        io::ErrorKind::Other,
                        "background writer thread panicked",
                    ))
                }
            }
        }
        Ok(())
    }
}

impl Write for ThreadedWriter {
    fn write(&mut self, data: &[u8]) -> io::Result<usize> {
        self.buf.extend_from_slice(data);
        if self.buf.len() >= IO_BUF_SIZE {
            self.flush_chunk()?;
        }
        Ok(data.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        self.finish_thread()
    }
}

impl Drop for ThreadedWriter {
    fn drop(&mut self) {
        let _ = self.finish_thread();
    }
}

/// Open a plain or gzipped output stream, optionally overlapping gzip compression on a worker thread.
pub fn open_output_async(
    path: &str,
    ziplevel: c_int,
    append: bool,
    threaded: bool,
) -> io::Result<OutputWriter> {
    let w = open_output(path, ziplevel, append)?;
    if threaded && wants_gzip(path) {
        Ok(OutputWriter::Threaded(ThreadedWriter::new(w)))
    } else {
        Ok(w)
    }
}

/// Open a plain or gzipped output stream. When `append` is true, appends new bytes
/// (including valid concatenated gzip members when writing `.gz`).
pub fn open_output(path: &str, ziplevel: c_int, append: bool) -> io::Result<OutputWriter> {
    let raw: Box<dyn Write + Send> = if is_stdout_spec(path) {
        Box::new(io::stdout())
    } else {
        if let Some(parent) = Path::new(path).parent() {
            if !parent.as_os_str().is_empty() {
                std::fs::create_dir_all(parent)?;
            }
        }
        let file = if append {
            OpenOptions::new().create(true).append(true).open(path)?
        } else {
            File::create(path)?
        };
        Box::new(file)
    };
    let buffered = BufWriter::with_capacity(IO_BUF_SIZE, raw);
    if wants_gzip(path) {
        Ok(OutputWriter::Gzip(GzipWriter::new(buffered, ziplevel)?))
    } else {
        Ok(OutputWriter::Plain(buffered))
    }
}

/// Sequence record for FASTA or FASTQ streams.
#[derive(Debug, Clone)]
pub struct SeqRecord {
    pub header: Vec<u8>,
    pub seq: Vec<u8>,
    pub qual: Option<Vec<u8>>,
}

impl SeqRecord {
    /// Returns true only when FASTQ sequence and quality lengths disagree.
    /// Zero-length sequences (common after quality/adapter trimming) are valid reads.
    pub fn is_broken(&self) -> bool {
        if let Some(ref q) = self.qual {
            if q.len() != self.seq.len() {
                return true;
            }
        }
        false
    }
}

#[inline]
fn trim_line_end(buf: &mut Vec<u8>) {
    while matches!(buf.last(), Some(b'\n' | b'\r')) {
        buf.pop();
    }
}

/// Streaming FASTA/FASTQ reader supporting multi-line FASTA and standard 4-line FASTQ.
pub struct SeqReader {
    reader: BufReader<Box<dyn Read + Send>>,
    pending_header: Option<Vec<u8>>,
    line_buf: Vec<u8>,
    eof: bool,
    q_shift: i8,
}

impl SeqReader {
    pub fn open(path: &str) -> io::Result<Self> {
        Self::open_with_qshift(path, 0)
    }

    pub fn open_with_qshift(path: &str, q_shift: i8) -> io::Result<Self> {
        let reader = open_input(path)?;
        Ok(Self {
            reader,
            pending_header: None,
            line_buf: Vec::with_capacity(512),
            eof: false,
            q_shift,
        })
    }

    /// Read the next FASTA or FASTQ record into `rec`, reusing allocations.
    /// Returns `Ok(false)` at EOF.
    pub fn next_record(&mut self, rec: &mut SeqRecord) -> io::Result<bool> {
        rec.header.clear();
        rec.seq.clear();
        rec.qual = None;

        // Locate header line starting with '>' or '@'.
        let first_byte = if let Some(h) = self.pending_header.take() {
            let fb = h[0];
            rec.header.extend_from_slice(&h[1..]);
            fb
        } else {
            loop {
                self.line_buf.clear();
                let n = self.reader.read_until(b'\n', &mut self.line_buf)?;
                if n == 0 {
                    self.eof = true;
                    return Ok(false);
                }
                trim_line_end(&mut self.line_buf);
                if self.line_buf.is_empty() {
                    continue;
                }
                let fb = self.line_buf[0];
                if fb == b'>' || fb == b'@' {
                    rec.header.extend_from_slice(&self.line_buf[1..]);
                    break fb;
                } else {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "unexpected FASTA/FASTQ record header starting with '{}'",
                            fb as char
                        ),
                    ));
                }
            }
        };

        if first_byte == b'>' {
            // FASTA: read sequence lines until next '>' or EOF.
            loop {
                self.line_buf.clear();
                let n = self.reader.read_until(b'\n', &mut self.line_buf)?;
                if n == 0 {
                    self.eof = true;
                    break;
                }
                trim_line_end(&mut self.line_buf);
                if self.line_buf.is_empty() {
                    continue;
                }
                if self.line_buf[0] == b'>' {
                    self.pending_header = Some(self.line_buf.clone());
                    break;
                }
                rec.seq.extend_from_slice(&self.line_buf);
            }
            Ok(true)
        } else {
            // FASTQ: require sequence line(s), '+' separator line, and quality line(s).
            self.line_buf.clear();
            let n = self.reader.read_until(b'\n', &mut self.line_buf)?;
            if n == 0 {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "truncated FASTQ record: missing sequence line",
                ));
            }
            trim_line_end(&mut self.line_buf);
            rec.seq.extend_from_slice(&self.line_buf);

            // Read '+' separator line (or handle multi-line FASTQ if present).
            loop {
                self.line_buf.clear();
                let n = self.reader.read_until(b'\n', &mut self.line_buf)?;
                if n == 0 {
                    return Err(io::Error::new(
                        io::ErrorKind::UnexpectedEof,
                        "truncated FASTQ record: missing '+' separator line",
                    ));
                }
                trim_line_end(&mut self.line_buf);
                if self.line_buf.first() == Some(&b'+') {
                    break;
                }
                rec.seq.extend_from_slice(&self.line_buf);
            }

            let mut qual = Vec::with_capacity(rec.seq.len());
            self.line_buf.clear();
            let n = self.reader.read_until(b'\n', &mut self.line_buf)?;
            if n == 0 {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "truncated FASTQ record: missing quality line",
                ));
            }
            trim_line_end(&mut self.line_buf);
            qual.extend_from_slice(&self.line_buf);
            while qual.len() < rec.seq.len() {
                self.line_buf.clear();
                let m = self.reader.read_until(b'\n', &mut self.line_buf)?;
                if m == 0 {
                    break;
                }
                trim_line_end(&mut self.line_buf);
                qual.extend_from_slice(&self.line_buf);
            }
            if self.q_shift != 0 {
                let shift = self.q_shift as i16;
                for q in &mut qual {
                    let v = (*q as i16 + shift).clamp(33, 126) as u8;
                    *q = v;
                }
            }
            rec.qual = Some(qual);
            Ok(true)
        }
    }
}

/// Write a single `SeqRecord` as FASTQ (if `qual` is present) or FASTA (wrapped at `fasta_wrap`).
pub fn write_record<W: Write + ?Sized>(
    w: &mut W,
    rec: &SeqRecord,
    fasta_wrap: usize,
) -> io::Result<()> {
    write_record_parts(
        w,
        &rec.header,
        &rec.seq,
        rec.qual.as_deref(),
        fasta_wrap,
    )
}

/// Write record components directly without constructing a `SeqRecord`.
pub fn write_record_parts<W: Write + ?Sized>(
    w: &mut W,
    header: &[u8],
    seq: &[u8],
    qual: Option<&[u8]>,
    fasta_wrap: usize,
) -> io::Result<()> {
    if let Some(q) = qual {
        w.write_all(b"@")?;
        w.write_all(header)?;
        w.write_all(b"\n")?;
        w.write_all(seq)?;
        w.write_all(b"\n+\n")?;
        w.write_all(q)?;
        w.write_all(b"\n")?;
    } else {
        w.write_all(b">")?;
        w.write_all(header)?;
        w.write_all(b"\n")?;
        if fasta_wrap == 0 || seq.len() <= fasta_wrap {
            w.write_all(seq)?;
            w.write_all(b"\n")?;
        } else {
            let mut pos = 0usize;
            while pos < seq.len() {
                let end = (pos + fasta_wrap).min(seq.len());
                w.write_all(&seq[pos..end])?;
                w.write_all(b"\n")?;
                pos = end;
            }
        }
    }
    Ok(())
}

/// Return the first whitespace-delimited token of a header.
#[inline]
pub fn first_token(header: &[u8]) -> &[u8] {
    for (i, &b) in header.iter().enumerate() {
        if b == b' ' || b == b'\t' {
            return &header[..i];
        }
    }
    header
}

/// Normalize a read header into `(base_name, mate_hint)` for paired-end matching.
/// Handles `/1` and `/2` suffixes, Illumina Casava ` 1:` / ` 2:` comments,
/// and mixed SRA headers (`@ERR.1/1` vs `@ERR.1 NS500...`).
#[inline]
pub fn normalize_pair_key(header: &[u8]) -> (&[u8], Option<u8>) {
    let mut split_idx = header.len();
    for (i, &b) in header.iter().enumerate() {
        if b == b' ' || b == b'\t' {
            split_idx = i;
            break;
        }
    }
    let tok = &header[..split_idx];
    if tok.len() >= 2 && tok[tok.len() - 2] == b'/' {
        let last = tok[tok.len() - 1];
        if last == b'1' {
            return (&tok[..tok.len() - 2], Some(1));
        } else if last == b'2' {
            return (&tok[..tok.len() - 2], Some(2));
        }
    }
    if split_idx + 2 < header.len() {
        let mut c = split_idx + 1;
        while c < header.len() && (header[c] == b' ' || header[c] == b'\t') {
            c += 1;
        }
        if c + 1 < header.len() && header[c + 1] == b':' {
            if header[c] == b'1' {
                return (tok, Some(1));
            } else if header[c] == b'2' {
                return (tok, Some(2));
            }
        }
    }
    (tok, None)
}

/// Fast 64-bit FNV-1a hash for byte slices.
#[inline]
pub fn hash_bytes(bytes: &[u8]) -> u64 {
    let mut h: u64 = 0xcbf29ce484222325;
    for &b in bytes {
        h ^= b as u64;
        h = h.wrapping_mul(0x100000001b3);
    }
    h
}

/// Reverse-complement DNA sequence bytes (preserving uppercase ACGT, mapping others to N).
pub fn revcomp(seq: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(seq.len());
    for &b in seq.iter().rev() {
        let rc = match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' | b'U' => b'A',
            b'a' => b't',
            b'c' => b'g',
            b'g' => b'c',
            b't' | b'u' => b'a',
            _ => b'N',
        };
        out.push(rc);
    }
    out
}
