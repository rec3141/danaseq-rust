//! Streaming gzip decompression backed by system `libz` (`#[link(name = "z")]`).
//! Supports transparent reading of both plain text and multi-member `.gz` files.

use std::fs::File;
use std::io::{self, BufReader, Read};
use std::mem::MaybeUninit;
use std::os::raw::{c_char, c_int, c_uint, c_ulong, c_void};
use std::path::Path;

const Z_NO_FLUSH: c_int = 0;
const Z_OK: c_int = 0;
const Z_STREAM_END: c_int = 1;
const Z_BUF_ERROR: c_int = -5;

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
}

/// Streaming gzip reader supporting concatenated multi-member gzip streams.
pub struct GzReader<R: Read> {
    inner: R,
    /// Heap-pinned zlib stream state (zlib stores an internal self-pointer to `ZStream`).
    strm: Box<ZStream>,
    in_buf: Vec<u8>,
    in_pos: usize,
    in_len: usize,
    in_member: bool,
    eof: bool,
}

impl<R: Read> GzReader<R> {
    pub fn new(inner: R) -> io::Result<Self> {
        let mut strm: Box<ZStream> = Box::new(unsafe { MaybeUninit::zeroed().assume_init() });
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
                format!("zlib inflateInit2_ failed with code {}", ret),
            ));
        }
        Ok(Self {
            inner,
            strm,
            in_buf: vec![0u8; IO_BUF_SIZE],
            in_pos: 0,
            in_len: 0,
            in_member: true,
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
                if self.in_member {
                    return Err(io::Error::new(
                        io::ErrorKind::UnexpectedEof,
                        "truncated gzip stream (EOF before end of gzip member)",
                    ));
                }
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
                    // Check for concatenated gzip member.
                    if self.refill()? {
                        let r = unsafe { inflateReset(&mut *self.strm) };
                        if r != Z_OK {
                            return Err(io::Error::new(
                                io::ErrorKind::InvalidData,
                                format!("zlib inflateReset failed with code {}", r),
                            ));
                        }
                        self.in_member = true;
                    } else {
                        self.in_member = false;
                        self.eof = true;
                    }
                    if produced > 0 {
                        return Ok(produced);
                    }
                    if self.eof {
                        return Ok(0);
                    }
                }
                Z_BUF_ERROR => {
                    if produced > 0 {
                        return Ok(produced);
                    }
                    if self.in_pos == self.in_len {
                        continue;
                    }
                    return Err(io::Error::new(
                        io::ErrorKind::UnexpectedEof,
                        "truncated gzip stream",
                    ));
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

/// Reader that prepends already-peeked header bytes before an inner stream.
struct ChainPrefix<R: Read> {
    prefix: [u8; 2],
    prefix_len: usize,
    prefix_pos: usize,
    inner: R,
}

impl<R: Read> Read for ChainPrefix<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if self.prefix_pos < self.prefix_len {
            let n = (self.prefix_len - self.prefix_pos).min(buf.len());
            buf[..n].copy_from_slice(&self.prefix[self.prefix_pos..self.prefix_pos + n]);
            self.prefix_pos += n;
            return Ok(n);
        }
        self.inner.read(buf)
    }
}

/// Open a file path (or `"-"` for stdin), auto-detecting gzip compression via magic bytes.
pub fn open_maybe_gz(path: &str) -> io::Result<Box<dyn Read>> {
    let mut reader: Box<dyn Read> = if path == "-" {
        Box::new(BufReader::with_capacity(IO_BUF_SIZE, io::stdin()))
    } else {
        let f = File::open(Path::new(path))?;
        Box::new(BufReader::with_capacity(IO_BUF_SIZE, f))
    };

    let mut magic = [0u8; 2];
    let mut read_n = 0;
    while read_n < 2 {
        let n = reader.read(&mut magic[read_n..])?;
        if n == 0 {
            break;
        }
        read_n += n;
    }

    let chained = ChainPrefix {
        prefix: magic,
        prefix_len: read_n,
        prefix_pos: 0,
        inner: reader,
    };

    if read_n == 2 && magic[0] == 0x1f && magic[1] == 0x8b {
        Ok(Box::new(BufReader::with_capacity(
            IO_BUF_SIZE,
            GzReader::new(chained)?,
        )))
    } else {
        Ok(Box::new(BufReader::with_capacity(IO_BUF_SIZE, chained)))
    }
}
