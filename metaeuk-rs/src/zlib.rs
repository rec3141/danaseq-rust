//! Streaming gzip decompression backed by system `libz` (`#[link(name = "z")]`).
//! Supports transparent reading of plain text and multi-member `.gz` files.

use std::fs::File;
use std::io::{self, BufReader, Read};
use std::mem::MaybeUninit;
use std::os::raw::{c_char, c_int, c_uint, c_ulong, c_void};
use std::path::Path;

const Z_NO_FLUSH: c_int = 0;
const Z_OK: c_int = 0;
const Z_STREAM_END: c_int = 1;
const Z_BUF_ERROR: c_int = -5;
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
    /// Heap-pinned zlib state (zlib retains an internal self-pointer to `ZStream`).
    strm: Box<ZStream>,
    in_buf: Vec<u8>,
    in_pos: usize,
    in_len: usize,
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
                }
                Z_BUF_ERROR => {
                    if produced > 0 {
                        return Ok(produced);
                    }
                    if consumed == 0 && self.in_pos < self.in_len {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            "zlib inflate stalled with Z_BUF_ERROR",
                        ));
                    }
                }
                code => {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!("zlib inflate failed with code {}", code),
                    ));
                }
            }
        }
    }
}

/// Opens a plain or gzip-compressed file (detected by magic bytes `0x1f 0x8b`).
pub fn open_maybe_gz(path: &Path) -> io::Result<Box<dyn Read>> {
    let mut file = File::open(path)?;
    let mut magic = [0u8; 2];
    let n = file.read(&mut magic)?;
    let mut file = File::open(path)?;
    let _ = &mut file;
    if n == 2 && magic == [0x1f, 0x8b] {
        let gz = GzReader::new(file)?;
        Ok(Box::new(BufReader::with_capacity(IO_BUF_SIZE, gz)))
    } else {
        Ok(Box::new(BufReader::with_capacity(IO_BUF_SIZE, file)))
    }
}
