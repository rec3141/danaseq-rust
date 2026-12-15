//! Streaming gzip compression and decompression backed by system `libz`.
//! Supports plain files, multi-member `.gz` files, and in-memory gzip payloads.

use std::fs::File;
use std::io::{self, BufReader, Cursor, Read};
use std::mem::MaybeUninit;
use std::os::raw::{c_char, c_int, c_uint, c_ulong, c_void};
use std::path::Path;

const Z_NO_FLUSH: c_int = 0;
const Z_FINISH: c_int = 4;
const Z_OK: c_int = 0;
const Z_STREAM_END: c_int = 1;
const Z_BUF_ERROR: c_int = -5;
const Z_DEFLATED: c_int = 8;
const Z_DEFAULT_STRATEGY: c_int = 0;

/// Window bits = 15 (max LZ77 window) + 16 (gzip framing).
const GZIP_WINDOW_BITS: c_int = 31;
const IO_BUF_SIZE: usize = 256 * 1024;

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

/// Streaming gzip reader supporting concatenated multi-member gzip streams.
pub struct GzReader<R: Read> {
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

impl<R: Read> GzReader<R> {
    pub fn new(inner: R) -> io::Result<Self> {
        let mut strm: Box<ZStream> =
            Box::new(unsafe { MaybeUninit::<ZStream>::zeroed().assume_init() });
        let ret = unsafe {
            inflateInit2_(
                &mut *strm as *mut ZStream,
                GZIP_WINDOW_BITS,
                zlibVersion(),
                std::mem::size_of::<ZStream>() as c_int,
            )
        };
        if ret != Z_OK {
            return Err(io::Error::new(
                io::ErrorKind::Other,
                format!("zlib inflateInit2_ failed with code {}", ret),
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
}

impl<R: Read> Drop for GzReader<R> {
    fn drop(&mut self) {
        unsafe {
            inflateEnd(&mut *self.strm);
        }
    }
}

impl<R: Read> Read for GzReader<R> {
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

            let avail_in = (self.in_len - self.in_pos).min(c_uint::MAX as usize) as c_uint;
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

            let avail_out = out.len().min(c_uint::MAX as usize) as c_uint;
            self.strm.next_in = if avail_in == 0 {
                std::ptr::null()
            } else {
                unsafe { self.in_buf.as_ptr().add(self.in_pos) }
            };
            self.strm.avail_in = avail_in;
            self.strm.next_out = out.as_mut_ptr();
            self.strm.avail_out = avail_out;

            let ret = unsafe { inflate(&mut *self.strm, Z_NO_FLUSH) };
            let consumed = (avail_in - self.strm.avail_in) as usize;
            let produced = (avail_out - self.strm.avail_out) as usize;
            self.in_pos += consumed;

            if ret == Z_STREAM_END {
                self.member_active = false;
                self.seen_member = true;
                let reset_ret = unsafe { inflateReset(&mut *self.strm) };
                if reset_ret != Z_OK {
                    return Err(io::Error::new(
                        io::ErrorKind::Other,
                        format!("zlib inflateReset failed with code {}", reset_ret),
                    ));
                }
                if produced > 0 {
                    return Ok(produced);
                }
                continue;
            }
            if ret == Z_BUF_ERROR {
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
            if ret != Z_OK {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("zlib inflate failed with code {}", ret),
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

/// Opens a plain or `.gz`-compressed file (detected by magic bytes `0x1f 0x8b`).
pub fn open_maybe_gzip(path: &Path) -> io::Result<Box<dyn Read>> {
    let mut f = File::open(path)?;
    let mut magic = [0u8; 2];
    let n = f.read(&mut magic)?;
    let f2 = File::open(path)?;
    if n == 2 && magic == [0x1f, 0x8b] {
        Ok(Box::new(BufReader::with_capacity(
            IO_BUF_SIZE,
            GzReader::new(f2)?,
        )))
    } else {
        Ok(Box::new(BufReader::with_capacity(IO_BUF_SIZE, f2)))
    }
}

/// Compresses an in-memory byte slice into a gzip payload at compression level `level` (1..=9).
pub fn compress_gzip_bytes(data: &[u8], level: c_int) -> io::Result<Vec<u8>> {
    let mut strm: Box<ZStream> =
        Box::new(unsafe { MaybeUninit::<ZStream>::zeroed().assume_init() });
    let ret = unsafe {
        deflateInit2_(
            &mut *strm as *mut ZStream,
            level,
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
            format!("zlib deflateInit2_ failed with code {}", ret),
        ));
    }

    let mut out = Vec::with_capacity((data.len() / 2).max(256));
    let mut chunk = vec![0u8; 64 * 1024];
    let mut offset = 0usize;

    let res = loop {
        let remaining = data.len() - offset;
        let in_len = remaining.min(c_uint::MAX as usize) as c_uint;
        let flush = if remaining == in_len as usize {
            Z_FINISH
        } else {
            Z_NO_FLUSH
        };
        strm.next_in = if in_len > 0 {
            unsafe { data.as_ptr().add(offset) }
        } else {
            std::ptr::null()
        };
        strm.avail_in = in_len;
        strm.next_out = chunk.as_mut_ptr();
        strm.avail_out = chunk.len() as c_uint;

        let dret = unsafe { deflate(&mut *strm, flush) };
        let consumed = (in_len - strm.avail_in) as usize;
        let produced = chunk.len() - strm.avail_out as usize;
        offset += consumed;
        if produced > 0 {
            out.extend_from_slice(&chunk[..produced]);
        }
        if dret == Z_STREAM_END {
            break Ok(());
        }
        if dret != Z_OK && dret != Z_BUF_ERROR {
            break Err(io::Error::new(
                io::ErrorKind::Other,
                format!("zlib deflate failed with code {}", dret),
            ));
        }
    };

    unsafe {
        deflateEnd(&mut *strm);
    }
    res?;
    Ok(out)
}

/// Decompresses an in-memory gzip payload (returns the input unchanged if not gzip-framed).
pub fn decompress_gzip_bytes(data: &[u8]) -> io::Result<Vec<u8>> {
    if data.len() >= 2 && data[0] == 0x1f && data[1] == 0x8b {
        let mut reader = GzReader::new(Cursor::new(data))?;
        let mut out = Vec::new();
        reader.read_to_end(&mut out)?;
        Ok(out)
    } else {
        Ok(data.to_vec())
    }
}
