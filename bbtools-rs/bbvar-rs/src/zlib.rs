//! Native `libz` FFI providing streaming gzip, BGZF compression, and parallel BGZF inflation.

use std::collections::BTreeMap;
use std::ffi::{c_char, c_int, c_uint, c_ulong, c_void};
use std::fs::File;
use std::io::{self, BufReader, Read, Write};
use std::mem::size_of;
use std::path::Path;
use std::ptr;
use std::sync::mpsc::{self, Receiver, SyncSender};
use std::thread::{self, JoinHandle};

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

impl Default for ZStream {
    fn default() -> Self {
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
    fn crc32(crc: c_ulong, buf: *const u8, len: c_uint) -> c_ulong;
}

/// Reusable raw-DEFLATE inflater (`windowBits = -15`) for BGZF blocks.
pub struct RawInflater {
    strm: Box<ZStream>,
}

impl RawInflater {
    pub fn new() -> io::Result<Self> {
        let mut strm = Box::new(ZStream::default());
        let rc = unsafe {
            inflateInit2_(
                &mut *strm,
                -15,
                zlibVersion(),
                size_of::<ZStream>() as c_int,
            )
        };
        if rc != Z_OK {
            return Err(io::Error::other(format!(
                "zlib inflateInit2_ failed with code {rc}"
            )));
        }
        Ok(Self { strm })
    }

    pub fn inflate_raw(
        &mut self,
        src: &[u8],
        expected_len: usize,
        expected_crc: u32,
        dst: &mut Vec<u8>,
    ) -> io::Result<()> {
        let rc = unsafe { inflateReset(&mut *self.strm) };
        if rc != Z_OK {
            return Err(io::Error::other(format!(
                "zlib inflateReset failed with code {rc}"
            )));
        }

        let start_len = dst.len();
        let alloc_len = expected_len.max(64);
        dst.resize(start_len + alloc_len, 0);

        self.strm.next_in = src.as_ptr();
        self.strm.avail_in = src.len() as c_uint;
        let mut written = 0usize;

        loop {
            if written == dst.len() - start_len {
                dst.resize(dst.len() + 65536, 0);
            }
            self.strm.next_out = unsafe { dst.as_mut_ptr().add(start_len + written) };
            let space = dst.len() - start_len - written;
            self.strm.avail_out = space as c_uint;

            let rc = unsafe { inflate(&mut *self.strm, Z_FINISH) };
            written = self.strm.total_out as usize;
            if rc == Z_STREAM_END {
                break;
            }
            if (rc == Z_OK || rc == -5) && self.strm.avail_out == 0 {
                continue;
            }
            dst.truncate(start_len);
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("zlib raw inflate failed with code {rc}"),
            ));
        }

        dst.truncate(start_len + written);
        if written != expected_len {
            dst.truncate(start_len);
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("BGZF inflated size mismatch: expected {expected_len}, got {written}"),
            ));
        }
        let actual_crc = if written == 0 {
            0u32
        } else {
            unsafe {
                crc32(
                    0,
                    dst[start_len..start_len + written].as_ptr(),
                    written as c_uint,
                ) as u32
            }
        };
        if actual_crc != expected_crc {
            dst.truncate(start_len);
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "BGZF CRC32 mismatch: expected 0x{expected_crc:08x}, got 0x{actual_crc:08x}"
                ),
            ));
        }
        Ok(())
    }
}

impl Drop for RawInflater {
    fn drop(&mut self) {
        unsafe {
            inflateEnd(&mut *self.strm);
        }
    }
}

/// Streaming gzip decompressor handling concatenated multi-member gzip streams.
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
        let mut strm = Box::new(ZStream::default());
        let rc = unsafe {
            inflateInit2_(
                strm.as_mut(),
                AUTO_WINDOW_BITS,
                zlibVersion(),
                size_of::<ZStream>() as c_int,
            )
        };
        if rc != Z_OK {
            return Err(io::Error::other(format!(
                "zlib inflateInit2 failed with code {rc}"
            )));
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

            let avail_in = (self.in_len - self.in_pos).min(u32::MAX as usize) as c_uint;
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

            let avail_out = out.len().min(u32::MAX as usize) as c_uint;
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
        let mut strm = Box::new(ZStream::default());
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
            return Err(io::Error::other(format!(
                "zlib deflateInit2 failed with code {rc}"
            )));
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
            self.strm.avail_out = self.out_buf.len() as c_uint;
            let rc = unsafe { deflate(self.strm.as_mut(), Z_FINISH) };
            let produced = self.out_buf.len() - self.strm.avail_out as usize;
            if produced > 0 {
                self.inner.write_all(&self.out_buf[..produced])?;
            }
            if rc == Z_STREAM_END {
                break;
            }
            if rc != Z_OK {
                return Err(io::Error::other(format!(
                    "zlib deflate finish failed with code {rc}"
                )));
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
        self.strm.avail_in = chunk_len as c_uint;
        while self.strm.avail_in > 0 {
            self.strm.next_out = self.out_buf.as_mut_ptr();
            self.strm.avail_out = self.out_buf.len() as c_uint;
            let rc = unsafe { deflate(self.strm.as_mut(), Z_NO_FLUSH) };
            if rc != Z_OK {
                return Err(io::Error::other(format!(
                    "zlib deflate failed with code {rc}"
                )));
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

/// Compresses bytes into a valid BGZF stream with standard 28-byte EOF marker.
#[cfg(test)]
pub fn compress_bgzf(data: &[u8]) -> io::Result<Vec<u8>> {
    const MAX_BLOCK: usize = 65280;
    let mut out = Vec::new();
    let mut offset = 0usize;
    while offset < data.len() {
        let end = (offset + MAX_BLOCK).min(data.len());
        write_bgzf_block(&data[offset..end], &mut out)?;
        offset = end;
    }
    write_bgzf_block(&[], &mut out)?;
    Ok(out)
}

#[cfg(test)]
pub fn write_bgzf_block(chunk: &[u8], out: &mut Vec<u8>) -> io::Result<()> {
    let mut strm = ZStream::default();
    let rc = unsafe {
        deflateInit2_(
            &mut strm,
            6,
            Z_DEFLATED,
            -15,
            8,
            Z_DEFAULT_STRATEGY,
            zlibVersion(),
            size_of::<ZStream>() as c_int,
        )
    };
    if rc != Z_OK {
        return Err(io::Error::other(format!(
            "zlib deflateInit2_ failed with code {rc}"
        )));
    }

    let mut cdata = vec![0u8; chunk.len() + 128];
    strm.next_in = chunk.as_ptr();
    strm.avail_in = chunk.len() as c_uint;
    strm.next_out = cdata.as_mut_ptr();
    strm.avail_out = cdata.len() as c_uint;

    let rc = unsafe { deflate(&mut strm, Z_FINISH) };
    let clen = strm.total_out as usize;
    unsafe { deflateEnd(&mut strm) };
    if rc != Z_STREAM_END {
        return Err(io::Error::other(format!(
            "zlib deflate failed with code {rc}"
        )));
    }

    let total_size = 18 + clen + 8;
    let bsize = (total_size - 1) as u16;
    let crc = unsafe { crc32(0, chunk.as_ptr(), chunk.len() as c_uint) } as u32;
    let isize_val = chunk.len() as u32;

    out.extend_from_slice(&[
        0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 255, 6, 0, b'B', b'C', 2, 0,
    ]);
    out.extend_from_slice(&bsize.to_le_bytes());
    out.extend_from_slice(&cdata[..clen]);
    out.extend_from_slice(&crc.to_le_bytes());
    out.extend_from_slice(&isize_val.to_le_bytes());
    Ok(())
}

struct RawBgzfBlock {
    cdata: Vec<u8>,
    isize_val: usize,
    crc32: u32,
}

fn read_exact_or_eof<R: Read>(reader: &mut R, buf: &mut [u8]) -> io::Result<bool> {
    let mut filled = 0usize;
    while filled < buf.len() {
        let n = reader.read(&mut buf[filled..])?;
        if n == 0 {
            if filled == 0 {
                return Ok(false);
            }
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "truncated BGZF header",
            ));
        }
        filled += n;
    }
    Ok(true)
}

fn read_next_bgzf_block<R: Read>(reader: &mut R) -> io::Result<Option<RawBgzfBlock>> {
    let mut hdr = [0u8; 12];
    if !read_exact_or_eof(reader, &mut hdr)? {
        return Ok(None);
    }
    if hdr[0] != 0x1f || hdr[1] != 0x8b || hdr[2] != 8 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "not a valid BGZF/gzip block header",
        ));
    }
    let flg = hdr[3];
    if (flg & 0x04) == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "gzip stream lacks BGZF FEXTRA flag",
        ));
    }
    let xlen = u16::from_le_bytes([hdr[10], hdr[11]]) as usize;
    let mut extra = vec![0u8; xlen];
    reader.read_exact(&mut extra)?;

    let mut bsize_opt: Option<usize> = None;
    let mut pos = 0usize;
    while pos + 4 <= xlen {
        let si1 = extra[pos];
        let si2 = extra[pos + 1];
        let slen = u16::from_le_bytes([extra[pos + 2], extra[pos + 3]]) as usize;
        pos += 4;
        if pos + slen > xlen {
            break;
        }
        if si1 == b'B' && si2 == b'C' && slen == 2 {
            bsize_opt = Some(u16::from_le_bytes([extra[pos], extra[pos + 1]]) as usize);
        }
        pos += slen;
    }

    let bsize = bsize_opt.ok_or_else(|| {
        io::Error::new(io::ErrorKind::InvalidData, "BGZF BC subfield missing")
    })?;
    let total_block_len = bsize + 1;
    let already_read = 12 + xlen;
    if total_block_len < already_read + 8 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "BGZF block shorter than header + trailer",
        ));
    }
    let remaining = total_block_len - already_read;
    let mut body = vec![0u8; remaining];
    reader.read_exact(&mut body)?;

    let mut payload_start = 0usize;
    if (flg & 0x08) != 0 {
        while payload_start < body.len().saturating_sub(8) && body[payload_start] != 0 {
            payload_start += 1;
        }
        payload_start += 1;
    }
    if (flg & 0x10) != 0 {
        while payload_start < body.len().saturating_sub(8) && body[payload_start] != 0 {
            payload_start += 1;
        }
        payload_start += 1;
    }
    if (flg & 0x02) != 0 {
        payload_start += 2;
    }

    let payload_end = body.len() - 8;
    if payload_start > payload_end {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "corrupt BGZF optional headers",
        ));
    }
    let crc32_val = u32::from_le_bytes([
        body[payload_end],
        body[payload_end + 1],
        body[payload_end + 2],
        body[payload_end + 3],
    ]);
    let isize_val = u32::from_le_bytes([
        body[payload_end + 4],
        body[payload_end + 5],
        body[payload_end + 6],
        body[payload_end + 7],
    ]) as usize;

    let cdata = if payload_start == 0 {
        body.truncate(payload_end);
        body
    } else {
        body[payload_start..payload_end].to_vec()
    };

    Ok(Some(RawBgzfBlock {
        cdata,
        isize_val,
        crc32: crc32_val,
    }))
}

/// Checks whether a file starts with a BGZF header (`\x1f\x8b\x08`, `FEXTRA`, `BC` subfield).
pub fn is_bgzf_file(path: &Path) -> io::Result<bool> {
    let mut f = File::open(path)?;
    let mut hdr = [0u8; 18];
    let n = f.read(&mut hdr)?;
    if n < 18 {
        return Ok(false);
    }
    if hdr[0] != 0x1f || hdr[1] != 0x8b || hdr[2] != 8 || (hdr[3] & 0x04) == 0 {
        return Ok(false);
    }
    let xlen = u16::from_le_bytes([hdr[10], hdr[11]]) as usize;
    if xlen < 6 {
        return Ok(false);
    }
    if hdr[12] == b'B' && hdr[13] == b'C' && hdr[14] == 2 && hdr[15] == 0 {
        return Ok(true);
    }
    let mut extra = vec![0u8; xlen];
    let mut f2 = File::open(path)?;
    let mut skip = [0u8; 12];
    f2.read_exact(&mut skip)?;
    f2.read_exact(&mut extra)?;
    let mut pos = 0usize;
    while pos + 4 <= xlen {
        let si1 = extra[pos];
        let si2 = extra[pos + 1];
        let slen = u16::from_le_bytes([extra[pos + 2], extra[pos + 3]]) as usize;
        pos += 4;
        if pos + slen > xlen {
            break;
        }
        if si1 == b'B' && si2 == b'C' && slen == 2 {
            return Ok(true);
        }
        pos += slen;
    }
    Ok(false)
}

/// Checks whether a file starts with gzip magic bytes (`\x1f\x8b`).
pub fn is_gzip_file(path: &Path) -> io::Result<bool> {
    let mut f = File::open(path)?;
    let mut magic = [0u8; 2];
    let n = f.read(&mut magic)?;
    Ok(n == 2 && magic == [0x1f, 0x8b])
}

/// Opens a plain or gzipped file as a buffered `Read` stream.
pub fn open_maybe_gz(path: &Path) -> io::Result<Box<dyn Read + Send>> {
    if is_gzip_file(path)? {
        let f = BufReader::with_capacity(IO_BUF_SIZE, File::open(path)?);
        Ok(Box::new(BufReader::with_capacity(
            IO_BUF_SIZE,
            GzipReader::new(f)?,
        )))
    } else {
        Ok(Box::new(BufReader::with_capacity(
            IO_BUF_SIZE,
            File::open(path)?,
        )))
    }
}

/// Single-threaded streaming BGZF reader.
pub struct BgzfSeqReader<R: Read> {
    inner: R,
    inflater: RawInflater,
    buf: Vec<u8>,
    pos: usize,
    eof: bool,
}

impl<R: Read> BgzfSeqReader<R> {
    pub fn new(inner: R) -> io::Result<Self> {
        Ok(Self {
            inner,
            inflater: RawInflater::new()?,
            buf: Vec::with_capacity(65536),
            pos: 0,
            eof: false,
        })
    }

    fn refill(&mut self) -> io::Result<bool> {
        self.buf.clear();
        self.pos = 0;
        loop {
            match read_next_bgzf_block(&mut self.inner)? {
                None => {
                    self.eof = true;
                    return Ok(false);
                }
                Some(block) => {
                    self.inflater.inflate_raw(
                        &block.cdata,
                        block.isize_val,
                        block.crc32,
                        &mut self.buf,
                    )?;
                    if !self.buf.is_empty() {
                        return Ok(true);
                    }
                }
            }
        }
    }
}

impl<R: Read> Read for BgzfSeqReader<R> {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        if out.is_empty() {
            return Ok(0);
        }
        if self.pos >= self.buf.len() && (self.eof || !self.refill()?) {
            return Ok(0);
        }
        let avail = self.buf.len() - self.pos;
        let take = avail.min(out.len());
        out[..take].copy_from_slice(&self.buf[self.pos..self.pos + take]);
        self.pos += take;
        Ok(take)
    }
}

/// Multi-threaded pipelined BGZF reader inflating block batches across workers.
pub struct BgzfParallelReader {
    out_rx: Option<Receiver<(usize, io::Result<Vec<u8>>)>>,
    pending: BTreeMap<usize, io::Result<Vec<u8>>>,
    next_batch_id: usize,
    cur_buf: Vec<u8>,
    cur_pos: usize,
    eof: bool,
    handles: Vec<JoinHandle<()>>,
}

impl BgzfParallelReader {
    pub fn open(path: &Path, workers: usize) -> io::Result<Self> {
        const BLOCKS_PER_BATCH: usize = 64;
        let num_workers = workers.max(1);
        let file = File::open(path)?;
        let mut reader = BufReader::with_capacity(1 << 20, file);

        let (out_tx, out_rx) = mpsc::sync_channel::<(usize, io::Result<Vec<u8>>)>(num_workers * 2);
        let mut worker_txs: Vec<SyncSender<(usize, Vec<RawBgzfBlock>)>> =
            Vec::with_capacity(num_workers);
        let mut handles = Vec::with_capacity(num_workers + 1);

        for _ in 0..num_workers {
            let (in_tx, in_rx) = mpsc::sync_channel::<(usize, Vec<RawBgzfBlock>)>(2);
            worker_txs.push(in_tx);
            let tx = out_tx.clone();
            handles.push(thread::spawn(move || {
                let mut inflater = match RawInflater::new() {
                    Ok(i) => i,
                    Err(e) => {
                        let _ = tx.send((0, Err(e)));
                        return;
                    }
                };
                while let Ok((batch_id, blocks)) = in_rx.recv() {
                    let total_out: usize = blocks.iter().map(|b| b.isize_val).sum();
                    let mut out = Vec::with_capacity(total_out);
                    let mut err = None;
                    for b in &blocks {
                        if let Err(e) =
                            inflater.inflate_raw(&b.cdata, b.isize_val, b.crc32, &mut out)
                        {
                            err = Some(e);
                            break;
                        }
                    }
                    let res = match err {
                        Some(e) => Err(e),
                        None => Ok(out),
                    };
                    if tx.send((batch_id, res)).is_err() {
                        break;
                    }
                }
            }));
        }
        let producer_err_tx = out_tx;

        handles.push(thread::spawn(move || {
            let mut batch_id = 0usize;
            loop {
                let mut blocks = Vec::with_capacity(BLOCKS_PER_BATCH);
                let mut read_err: Option<io::Error> = None;
                let mut reached_eof = false;
                for _ in 0..BLOCKS_PER_BATCH {
                    match read_next_bgzf_block(&mut reader) {
                        Ok(Some(b)) => blocks.push(b),
                        Ok(None) => {
                            reached_eof = true;
                            break;
                        }
                        Err(e) => {
                            read_err = Some(e);
                            break;
                        }
                    }
                }
                if !blocks.is_empty() {
                    let target = batch_id % num_workers;
                    if worker_txs[target].send((batch_id, blocks)).is_err() {
                        break;
                    }
                    batch_id += 1;
                }
                if let Some(e) = read_err {
                    let _ = producer_err_tx.send((batch_id, Err(e)));
                    break;
                }
                if reached_eof {
                    break;
                }
            }
            drop(worker_txs);
            drop(producer_err_tx);
        }));

        Ok(Self {
            out_rx: Some(out_rx),
            pending: BTreeMap::new(),
            next_batch_id: 0,
            cur_buf: Vec::new(),
            cur_pos: 0,
            eof: false,
            handles,
        })
    }

    fn refill(&mut self) -> io::Result<bool> {
        self.cur_buf.clear();
        self.cur_pos = 0;
        loop {
            if let Some(res) = self.pending.remove(&self.next_batch_id) {
                self.next_batch_id += 1;
                let buf = res?;
                if !buf.is_empty() {
                    self.cur_buf = buf;
                    return Ok(true);
                }
                continue;
            }
            let rx = match self.out_rx.as_ref() {
                Some(r) => r,
                None => {
                    self.eof = true;
                    return Ok(false);
                }
            };
            match rx.recv() {
                Ok((id, res)) => {
                    if id == self.next_batch_id {
                        self.next_batch_id += 1;
                        let buf = res?;
                        if !buf.is_empty() {
                            self.cur_buf = buf;
                            return Ok(true);
                        }
                    } else {
                        self.pending.insert(id, res);
                    }
                }
                Err(_) => {
                    while let Some((_, res)) = self.pending.pop_first() {
                        let buf = res?;
                        if !buf.is_empty() {
                            self.cur_buf = buf;
                            return Ok(true);
                        }
                    }
                    self.eof = true;
                    return Ok(false);
                }
            }
        }
    }
}

impl Read for BgzfParallelReader {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        if out.is_empty() {
            return Ok(0);
        }
        if self.cur_pos >= self.cur_buf.len() && (self.eof || !self.refill()?) {
            return Ok(0);
        }
        let avail = self.cur_buf.len() - self.cur_pos;
        let take = avail.min(out.len());
        out[..take].copy_from_slice(&self.cur_buf[self.cur_pos..self.cur_pos + take]);
        self.cur_pos += take;
        Ok(take)
    }
}

impl Drop for BgzfParallelReader {
    fn drop(&mut self) {
        self.out_rx.take();
        for h in self.handles.drain(..) {
            let _ = h.join();
        }
    }
}

/// Opens a BAM or BGZF stream using parallel inflation when `threads > 1`.
pub fn open_bam_stream(path: &Path, threads: usize) -> io::Result<Box<dyn Read>> {
    if is_bgzf_file(path)? {
        if threads > 1 {
            Ok(Box::new(BgzfParallelReader::open(path, threads)?))
        } else {
            let f = BufReader::with_capacity(IO_BUF_SIZE, File::open(path)?);
            Ok(Box::new(BgzfSeqReader::new(f)?))
        }
    } else if is_gzip_file(path)? {
        let f = BufReader::with_capacity(IO_BUF_SIZE, File::open(path)?);
        Ok(Box::new(BufReader::with_capacity(
            IO_BUF_SIZE,
            GzipReader::new(f)?,
        )))
    } else {
        Ok(Box::new(BufReader::with_capacity(
            IO_BUF_SIZE,
            File::open(path)?,
        )))
    }
}
