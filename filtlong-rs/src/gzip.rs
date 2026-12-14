//! Native system `libz` FFI bindings for strict streaming gzip inflation,
//! gzip compression, and multi-member corrupt-archive salvage.

use std::ffi::{CStr, CString};
use std::fs::File;
use std::io::{self, BufReader, BufWriter, Read, Write};
use std::mem::MaybeUninit;
use std::os::raw::{c_char, c_int, c_uint, c_ulong, c_void};
use std::path::Path;

const Z_NO_FLUSH: c_int = 0;
const Z_OK: c_int = 0;
const Z_STREAM_END: c_int = 1;
const Z_BUF_ERROR: c_int = -5;

/// Window bits = 15 (max LZ77 window) + 16 (gzip header/trailer only).
const GZIP_WINDOW_BITS: c_int = 31;

const IO_BUF_SIZE: usize = 256 * 1024;
const GZ_BUF_SIZE: u32 = 256 * 1024;

#[repr(C)]
pub(crate) struct ZStream {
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

    fn gzopen(path: *const c_char, mode: *const c_char) -> *mut c_void;
    fn gzbuffer(file: *mut c_void, size: c_uint) -> c_int;
    fn gzwrite(file: *mut c_void, buf: *const c_void, len: c_uint) -> c_int;
    fn gzclose(file: *mut c_void) -> c_int;
    fn gzerror(file: *mut c_void, errnum: *mut c_int) -> *const c_char;
}

/// Strict streaming gzip decompressor backed by `libz` `inflateInit2_(windowBits=31)`.
///
/// Verifies gzip headers, CRC32 checksums, and ISIZE trailers for every member in
/// single-member or concatenated multi-member `.gz` files. Returns an error on
/// truncated streams, premature EOF, CRC mismatch, or trailing non-gzip garbage.
pub struct StrictGzReader<R: Read> {
    inner: R,
    /// Heap-pinned `z_stream` because zlib's `inflateStateCheck` requires `state->strm == strm`.
    strm: Box<ZStream>,
    in_buf: Vec<u8>,
    in_member: bool,
    members: u64,
    finished: bool,
}

unsafe impl<R: Read + Send> Send for StrictGzReader<R> {}

impl<R: Read> StrictGzReader<R> {
    pub fn new(inner: R) -> io::Result<Self> {
        let mut strm: Box<ZStream> = Box::new(unsafe { MaybeUninit::zeroed().assume_init() });
        let rc = unsafe {
            inflateInit2_(
                &mut *strm,
                GZIP_WINDOW_BITS,
                zlibVersion(),
                std::mem::size_of::<ZStream>() as c_int,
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
            in_member: false,
            members: 0,
            finished: false,
        })
    }

    pub fn members_completed(&self) -> u64 {
        self.members
    }

    fn z_error_msg(&self, rc: c_int) -> io::Error {
        let msg = if self.strm.msg.is_null() {
            "gzip stream error".to_string()
        } else {
            unsafe { CStr::from_ptr(self.strm.msg) }
                .to_string_lossy()
                .into_owned()
        };
        io::Error::new(
            io::ErrorKind::InvalidData,
            format!("gzip inflate error ({rc}): {msg} (after {} complete members)", self.members),
        )
    }
}

impl<R: Read> Read for StrictGzReader<R> {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        if out.is_empty() || self.finished {
            return Ok(0);
        }

        loop {
            if self.strm.avail_in == 0 {
                let n = self.inner.read(&mut self.in_buf)?;
                if n == 0 {
                    if self.in_member || self.members == 0 {
                        self.finished = true;
                        return Err(io::Error::new(
                            io::ErrorKind::UnexpectedEof,
                            format!(
                                "truncated gzip stream: premature EOF (completed {} member(s))",
                                self.members
                            ),
                        ));
                    }
                    self.finished = true;
                    return Ok(0);
                }
                self.strm.next_in = self.in_buf.as_ptr();
                self.strm.avail_in = n as c_uint;
            }

            if !self.in_member {
                if self.members > 0 {
                    let rc = unsafe { inflateReset(&mut *self.strm) };
                    if rc != Z_OK {
                        self.finished = true;
                        return Err(self.z_error_msg(rc));
                    }
                }
                self.in_member = true;
            }

            let max_out = out.len().min(c_uint::MAX as usize) as c_uint;
            self.strm.next_out = out.as_mut_ptr();
            self.strm.avail_out = max_out;

            let rc = unsafe { inflate(&mut *self.strm, Z_NO_FLUSH) };
            let produced = (max_out - self.strm.avail_out) as usize;

            match rc {
                Z_OK => {
                    if produced > 0 {
                        return Ok(produced);
                    }
                }
                Z_STREAM_END => {
                    self.members += 1;
                    self.in_member = false;
                    if produced > 0 {
                        return Ok(produced);
                    }
                }
                Z_BUF_ERROR => {
                    if produced > 0 {
                        return Ok(produced);
                    }
                    if self.strm.avail_in != 0 {
                        self.finished = true;
                        return Err(self.z_error_msg(rc));
                    }
                }
                _ => {
                    self.finished = true;
                    return Err(self.z_error_msg(rc));
                }
            }
        }
    }
}

impl<R: Read> Drop for StrictGzReader<R> {
    fn drop(&mut self) {
        unsafe {
            inflateEnd(&mut *self.strm);
        }
    }
}

/// Streaming gzip writer backed by system `libz` (`gzopen`/`gzwrite`).
pub struct GzWriter {
    handle: *mut c_void,
}

unsafe impl Send for GzWriter {}

impl GzWriter {
    pub fn create<P: AsRef<Path>>(path: P, level: u8) -> io::Result<Self> {
        let c_path = path_to_cstring(path.as_ref())?;
        let lvl = level.clamp(1, 9);
        let mode = CString::new(format!("wb{lvl}")).unwrap();
        let handle = unsafe { gzopen(c_path.as_ptr(), mode.as_ptr()) };
        if handle.is_null() {
            return Err(io::Error::last_os_error());
        }
        unsafe {
            gzbuffer(handle, GZ_BUF_SIZE);
        }
        Ok(Self { handle })
    }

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
        let max_len = buf.len().min(i32::MAX as usize) as c_uint;
        let n = unsafe { gzwrite(self.handle, buf.as_ptr() as *const c_void, max_len) };
        if n <= 0 {
            let mut errnum: c_int = 0;
            let msg = unsafe {
                let ptr = gzerror(self.handle, &mut errnum);
                if ptr.is_null() {
                    "gzwrite failed".to_string()
                } else {
                    CStr::from_ptr(ptr).to_string_lossy().into_owned()
                }
            };
            Err(io::Error::new(
                io::ErrorKind::Other,
                format!("zlib write error ({errnum}): {msg}"),
            ))
        } else {
            Ok(n as usize)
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

fn path_to_cstring(p: &Path) -> io::Result<CString> {
    let s = p
        .to_str()
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "non-UTF-8 path"))?;
    CString::new(s).map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "interior NUL in path"))
}

/// Detect whether a file starts with the 2-byte gzip magic header (`0x1f 0x8b`).
pub fn is_gzip_magic(bytes: &[u8]) -> bool {
    bytes.len() >= 2 && bytes[0] == 0x1f && bytes[1] == 0x8b
}

pub fn has_gz_extension<P: AsRef<Path>>(path: P) -> bool {
    path.as_ref()
        .extension()
        .and_then(|e| e.to_str())
        .map(|e| e.eq_ignore_ascii_case("gz"))
        .unwrap_or(false)
}

/// Reader that prepends a small already-peeked prefix before delegating to `R`.
pub struct PrefixReader<R: Read> {
    prefix: [u8; 2],
    prefix_pos: usize,
    prefix_len: usize,
    inner: R,
}

impl<R: Read> PrefixReader<R> {
    pub fn new(prefix: [u8; 2], prefix_len: usize, inner: R) -> Self {
        Self {
            prefix,
            prefix_pos: 0,
            prefix_len,
            inner,
        }
    }
}

impl<R: Read> Read for PrefixReader<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if self.prefix_pos < self.prefix_len {
            let avail = self.prefix_len - self.prefix_pos;
            let n = avail.min(buf.len());
            buf[..n].copy_from_slice(&self.prefix[self.prefix_pos..self.prefix_pos + n]);
            self.prefix_pos += n;
            return Ok(n);
        }
        self.inner.read(buf)
    }
}

/// Transparent plain or strict-gzip reader supporting files and stdin (`"-"`).
pub enum AutoReader {
    PlainFile(BufReader<File>),
    GzipFile(StrictGzReader<File>),
    PlainStdin(BufReader<PrefixReader<io::Stdin>>),
    GzipStdin(StrictGzReader<PrefixReader<io::Stdin>>),
}

impl AutoReader {
    /// Open a path (or `"-"` for stdin), detecting gzip from magic bytes.
    ///
    /// When `strict_gz_ext` is true, a file ending in `.gz` that does not begin
    /// with the gzip magic header (`0x1f 0x8b`) fails immediately instead of
    /// falling back to plain text.
    pub fn open<P: AsRef<Path>>(path: P, strict_gz_ext: bool) -> io::Result<Self> {
        let p = path.as_ref();
        if p == Path::new("-") {
            let mut stdin = io::stdin();
            let mut magic = [0u8; 2];
            let mut filled = 0usize;
            while filled < 2 {
                let n = stdin.read(&mut magic[filled..])?;
                if n == 0 {
                    break;
                }
                filled += n;
            }
            let pref = PrefixReader::new(magic, filled, stdin);
            if is_gzip_magic(&magic[..filled]) {
                return Ok(AutoReader::GzipStdin(StrictGzReader::new(pref)?));
            }
            return Ok(AutoReader::PlainStdin(BufReader::with_capacity(
                IO_BUF_SIZE,
                pref,
            )));
        }

        let mut file = File::open(p)?;
        let mut magic = [0u8; 2];
        let n = file.read(&mut magic)?;
        let gz_magic = is_gzip_magic(&magic[..n]);
        if strict_gz_ext && has_gz_extension(p) && !gz_magic {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "file '{}' has .gz extension but lacks gzip magic header (read {} bytes)",
                    p.display(),
                    n
                ),
            ));
        }

        // Reopen from byte 0 (File::open avoids extra Seek trait bounds).
        drop(file);
        let file = File::open(p)?;
        if gz_magic {
            Ok(AutoReader::GzipFile(StrictGzReader::new(file)?))
        } else {
            Ok(AutoReader::PlainFile(BufReader::with_capacity(
                IO_BUF_SIZE,
                file,
            )))
        }
    }

    pub fn gzip_members(&self) -> u64 {
        match self {
            AutoReader::GzipFile(r) => r.members_completed(),
            AutoReader::GzipStdin(r) => r.members_completed(),
            _ => 0,
        }
    }
}

impl Read for AutoReader {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        match self {
            AutoReader::PlainFile(r) => r.read(buf),
            AutoReader::GzipFile(r) => r.read(buf),
            AutoReader::PlainStdin(r) => r.read(buf),
            AutoReader::GzipStdin(r) => r.read(buf),
        }
    }
}

/// Output writer supporting stdout, plain file, or gzip file (selected by `.gz` suffix).
pub enum AutoWriter {
    Stdout(BufWriter<io::Stdout>),
    Plain(BufWriter<File>),
    Gzip(GzWriter),
}

impl AutoWriter {
    pub fn create(path: Option<&Path>, gzip_level: u8) -> io::Result<Self> {
        match path {
            None => Ok(AutoWriter::Stdout(BufWriter::with_capacity(
                IO_BUF_SIZE,
                io::stdout(),
            ))),
            Some(p) if p == Path::new("-") => Ok(AutoWriter::Stdout(BufWriter::with_capacity(
                IO_BUF_SIZE,
                io::stdout(),
            ))),
            Some(p) => {
                if has_gz_extension(p) {
                    Ok(AutoWriter::Gzip(GzWriter::create(p, gzip_level)?))
                } else {
                    Ok(AutoWriter::Plain(BufWriter::with_capacity(
                        IO_BUF_SIZE,
                        File::create(p)?,
                    )))
                }
            }
        }
    }

    pub fn finish(self) -> io::Result<()> {
        match self {
            AutoWriter::Stdout(mut w) => w.flush(),
            AutoWriter::Plain(mut w) => w.flush(),
            AutoWriter::Gzip(w) => w.finish(),
        }
    }
}

impl Write for AutoWriter {
    #[inline]
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        match self {
            AutoWriter::Stdout(w) => w.write(buf),
            AutoWriter::Plain(w) => w.write(buf),
            AutoWriter::Gzip(w) => w.write(buf),
        }
    }

    #[inline]
    fn write_all(&mut self, buf: &[u8]) -> io::Result<()> {
        match self {
            AutoWriter::Stdout(w) => w.write_all(buf),
            AutoWriter::Plain(w) => w.write_all(buf),
            AutoWriter::Gzip(w) => w.write_all(buf),
        }
    }

    fn flush(&mut self) -> io::Result<()> {
        match self {
            AutoWriter::Stdout(w) => w.flush(),
            AutoWriter::Plain(w) => w.flush(),
            AutoWriter::Gzip(w) => w.flush(),
        }
    }
}

/// Statistics produced by member-by-member gzip salvage.
#[derive(Debug, Default, Clone)]
pub struct SalvageStats {
    pub members_ok: u64,
    pub members_bad: u64,
    pub bytes_skipped: u64,
}

/// Inflate a potentially damaged multi-member `.gz` buffer member by member.
///
/// Calls `on_event(Some(chunk))` with decompressed bytes and `on_event(None)`
/// whenever a member fails inflation and the scanner resynchronizes on the next
/// `1f 8b 08` header.
pub fn salvage_gzip_bytes<F>(data: &[u8], mut on_event: F) -> io::Result<SalvageStats>
where
    F: FnMut(Option<&[u8]>) -> io::Result<()>,
{
    let mut stats = SalvageStats::default();
    let mut out_buf = vec![0u8; IO_BUF_SIZE];
    let size = data.len();
    let mut pos = 0usize;

    while pos < size {
        let mut strm: ZStream = unsafe { MaybeUninit::zeroed().assume_init() };
        let rc = unsafe {
            inflateInit2_(
                &mut strm,
                GZIP_WINDOW_BITS,
                zlibVersion(),
                std::mem::size_of::<ZStream>() as c_int,
            )
        };
        if rc != Z_OK {
            return Err(io::Error::new(
                io::ErrorKind::Other,
                format!("zlib inflateInit2 failed with code {rc}"),
            ));
        }

        let mut cur = pos;
        let mut member_ok = false;

        loop {
            let chunk_end = (cur + IO_BUF_SIZE).min(size);
            let slice = &data[cur..chunk_end];
            if slice.is_empty() {
                break;
            }
            strm.next_in = slice.as_ptr();
            strm.avail_in = slice.len() as c_uint;

            let mut failed = false;
            loop {
                strm.next_out = out_buf.as_mut_ptr();
                strm.avail_out = out_buf.len() as c_uint;
                let zrc = unsafe { inflate(&mut strm, Z_NO_FLUSH) };
                let produced = out_buf.len() - strm.avail_out as usize;
                if produced > 0 {
                    on_event(Some(&out_buf[..produced]))?;
                }
                match zrc {
                    Z_STREAM_END => {
                        let consumed = slice.len() - strm.avail_in as usize;
                        cur += consumed;
                        member_ok = true;
                        break;
                    }
                    Z_OK => {
                        if strm.avail_in == 0 && strm.avail_out > 0 {
                            cur = chunk_end;
                            break;
                        }
                    }
                    Z_BUF_ERROR => {
                        if strm.avail_in == 0 {
                            cur = chunk_end;
                            break;
                        }
                        failed = true;
                        break;
                    }
                    _ => {
                        failed = true;
                        break;
                    }
                }
            }

            if member_ok || failed {
                break;
            }
        }

        unsafe {
            inflateEnd(&mut strm);
        }

        if member_ok {
            stats.members_ok += 1;
            pos = cur;
        } else {
            stats.members_bad += 1;
            on_event(None)?;
            let next_magic = find_gzip_deflate_magic(&data[pos + 1..]).map(|o| pos + 1 + o);
            let nxt = next_magic.unwrap_or(size);
            stats.bytes_skipped += (nxt - pos) as u64;
            pos = nxt;
        }
    }

    Ok(stats)
}

fn find_gzip_deflate_magic(haystack: &[u8]) -> Option<usize> {
    if haystack.len() < 3 {
        return None;
    }
    haystack
        .windows(3)
        .position(|w| w[0] == 0x1f && w[1] == 0x8b && w[2] == 0x08)
}
