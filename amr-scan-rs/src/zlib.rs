//! Streaming gzip decompression and compression backed by system `libz` (`#[link(name = "z")]`).
//! Supports transparent reading of plain text and multi-member `.gz` files.

use std::fs::File;
use std::io::{self, BufReader, Read};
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
/// `ZStream` is heap-boxed so its memory address remains fixed after `inflateInit2_`.
pub struct GzReader<R: Read> {
    inner: R,
    strm: Box<ZStream>,
    in_buf: Vec<u8>,
    in_pos: usize,
    in_len: usize,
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
            eof: false,
        })
    }

    fn refill(&mut self) -> io::Result<bool> {
        if self.in_pos < self.in_len {
            return Ok(true);
        }
        self.in_pos = 0;
        self.in_len = self.inner.read(&mut self.in_buf)?;
        Ok(self.in_len > 0)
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
            if !self.refill()? {
                self.eof = true;
                return Ok(0);
            }
            let avail_in = (self.in_len - self.in_pos) as c_uint;
            let avail_out = out.len().min(c_uint::MAX as usize) as c_uint;
            self.strm.next_in = unsafe { self.in_buf.as_ptr().add(self.in_pos) };
            self.strm.avail_in = avail_in;
            self.strm.next_out = out.as_mut_ptr();
            self.strm.avail_out = avail_out;

            let ret = unsafe { inflate(&mut *self.strm, Z_NO_FLUSH) };
            let consumed = (avail_in - self.strm.avail_in) as usize;
            let produced = (avail_out - self.strm.avail_out) as usize;
            self.in_pos += consumed;

            match ret {
                Z_OK => {
                    if produced > 0 {
                        return Ok(produced);
                    }
                }
                Z_STREAM_END => {
                    if self.refill()? && self.in_buf[self.in_pos] == 0x1f {
                        let r = unsafe { inflateReset(&mut *self.strm) };
                        if r != Z_OK {
                            return Err(io::Error::new(
                                io::ErrorKind::InvalidData,
                                format!("zlib inflateReset failed with code {}", r),
                            ));
                        }
                        if produced > 0 {
                            return Ok(produced);
                        }
                    } else {
                        self.eof = true;
                        return Ok(produced);
                    }
                }
                Z_BUF_ERROR => {
                    if produced > 0 {
                        return Ok(produced);
                    }
                }
                code => {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!("zlib inflate error code {}", code),
                    ));
                }
            }
        }
    }
}

/// Opens a file and transparently detects gzip framing via the `0x1f 0x8b` magic bytes.
pub fn open_maybe_gz(path: &Path) -> io::Result<BufReader<Box<dyn Read>>> {
    let mut file = File::open(path)?;
    let mut magic = [0u8; 2];
    let n = file.read(&mut magic)?;
    // Re-open or rewind to byte 0 via Seek.
    drop(file);
    let file = File::open(path)?;
    if n == 2 && magic == [0x1f, 0x8b] {
        let gz = GzReader::new(file)?;
        Ok(BufReader::with_capacity(IO_BUF_SIZE, Box::new(gz)))
    } else {
        Ok(BufReader::with_capacity(IO_BUF_SIZE, Box::new(file)))
    }
}

/// Compresses `data` into a single gzip member using system `libz`.
pub fn gzip_compress(data: &[u8]) -> io::Result<Vec<u8>> {
    let mut strm: Box<ZStream> =
        Box::new(unsafe { MaybeUninit::<ZStream>::zeroed().assume_init() });
    let ret = unsafe {
        deflateInit2_(
            &mut *strm as *mut ZStream,
            6,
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

    let mut out = Vec::with_capacity(data.len() / 2 + 64);
    let mut chunk = vec![0u8; 64 * 1024];
    strm.next_in = data.as_ptr();
    strm.avail_in = data.len() as c_uint;

    let res = loop {
        strm.next_out = chunk.as_mut_ptr();
        strm.avail_out = chunk.len() as c_uint;
        let code = unsafe { deflate(&mut *strm, Z_FINISH) };
        let produced = chunk.len() - strm.avail_out as usize;
        out.extend_from_slice(&chunk[..produced]);
        match code {
            Z_STREAM_END => break Ok(out),
            Z_OK | Z_BUF_ERROR => continue,
            err => {
                break Err(io::Error::new(
                    io::ErrorKind::Other,
                    format!("zlib deflate failed with code {}", err),
                ));
            }
        }
    };
    unsafe {
        deflateEnd(&mut *strm);
    }
    res
}
