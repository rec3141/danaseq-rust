//! Zero-dependency zlib FFI bindings for transparent gzip/plain streaming and BGZF BAM I/O.

use std::collections::BTreeMap;
use std::ffi::{c_char, c_int, c_uint, c_ulong, c_void, CString};
use std::fs::File;
use std::io::{self, BufReader, Read};
use std::path::Path;
use std::ptr;
use std::sync::mpsc::{self, Receiver, SyncSender};
use std::thread::{self, JoinHandle};

const Z_OK: c_int = 0;
const Z_STREAM_END: c_int = 1;
const Z_FINISH: c_int = 4;
const Z_DEFLATED: c_int = 8;
const Z_DEFAULT_STRATEGY: c_int = 0;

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

    fn gzopen(path: *const c_char, mode: *const c_char) -> *mut c_void;
    fn gzbuffer(file: *mut c_void, size: c_uint) -> c_int;
    fn gzread(file: *mut c_void, buf: *mut c_void, len: c_uint) -> c_int;
    fn gzclose(file: *mut c_void) -> c_int;
    fn gzerror(file: *mut c_void, errnum: *mut c_int) -> *const c_char;
}

/// Reusable raw-DEFLATE inflater backed by system libz (`windowBits = -15`).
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
                std::mem::size_of::<ZStream>() as c_int,
            )
        };
        if rc != Z_OK {
            return Err(io::Error::new(
                io::ErrorKind::Other,
                format!("zlib inflateInit2_ failed: {rc}"),
            ));
        }
        Ok(Self { strm })
    }

    /// Inflates a raw DEFLATE slice into `dst`, validating that the output matches `expected_len`.
    pub fn inflate_raw(
        &mut self,
        src: &[u8],
        expected_len: usize,
        dst: &mut Vec<u8>,
    ) -> io::Result<()> {
        let rc = unsafe { inflateReset(&mut *self.strm) };
        if rc != Z_OK {
            return Err(io::Error::new(
                io::ErrorKind::Other,
                format!("zlib inflateReset failed: {rc}"),
            ));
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
                format!("zlib raw inflate failed: {rc}"),
            ));
        }

        dst.truncate(start_len + written);
        if written != expected_len {
            dst.truncate(start_len);
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("BGZF size mismatch: expected {expected_len}, got {written}"),
            ));
        }
        Ok(())
    }

    /// Inflates a BGZF block into `dst` and verifies its uncompressed length and CRC32 checksum.
    fn inflate_bgzf_block(&mut self, blk: &RawBgzfBlock, dst: &mut Vec<u8>) -> io::Result<()> {
        let start_len = dst.len();
        self.inflate_raw(&blk.cdata, blk.isize_val, dst)?;
        let inflated = &dst[start_len..];
        let actual_crc = if inflated.is_empty() {
            0u32
        } else {
            unsafe { crc32(0, inflated.as_ptr(), inflated.len() as c_uint) as u32 }
        };
        if actual_crc != blk.expected_crc32 {
            dst.truncate(start_len);
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "BGZF CRC32 mismatch: expected 0x{:08x}, got 0x{:08x}",
                    blk.expected_crc32, actual_crc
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

/// Compresses `data` into a standard BGZF stream with trailing 28-byte EOF block.
pub fn compress_bgzf(data: &[u8]) -> io::Result<Vec<u8>> {
    const MAX_BLOCK: usize = 65280;
    let mut out = Vec::new();
    let mut off = 0usize;
    while off < data.len() {
        let end = (off + MAX_BLOCK).min(data.len());
        write_bgzf_block(&data[off..end], &mut out)?;
        off = end;
    }
    write_bgzf_block(&[], &mut out)?;
    Ok(out)
}

fn write_bgzf_block(chunk: &[u8], out: &mut Vec<u8>) -> io::Result<()> {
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
            std::mem::size_of::<ZStream>() as c_int,
        )
    };
    if rc != Z_OK {
        return Err(io::Error::new(
            io::ErrorKind::Other,
            format!("zlib deflateInit2_ failed: {rc}"),
        ));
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
        return Err(io::Error::new(
            io::ErrorKind::Other,
            format!("zlib deflate failed: {rc}"),
        ));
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

/// Transparent gzip file reader backed by `gzopen`/`gzread`.
pub struct GzFileReader {
    handle: *mut c_void,
}

impl GzFileReader {
    pub fn open<P: AsRef<Path>>(path: P) -> io::Result<Self> {
        let p_str = path.as_ref().to_str().ok_or_else(|| {
            io::Error::new(io::ErrorKind::InvalidInput, "non-UTF-8 path for gzopen")
        })?;
        let c_path = CString::new(p_str)
            .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "interior NUL in path"))?;
        let c_mode = CString::new("rb").unwrap();
        let handle = unsafe { gzopen(c_path.as_ptr(), c_mode.as_ptr()) };
        if handle.is_null() {
            return Err(io::Error::last_os_error());
        }
        unsafe {
            gzbuffer(handle, 262_144);
        }
        Ok(Self { handle })
    }
}

impl Read for GzFileReader {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }
        let n = unsafe {
            gzread(
                self.handle,
                buf.as_mut_ptr() as *mut c_void,
                buf.len().min(i32::MAX as usize) as c_uint,
            )
        };
        if n < 0 {
            let mut errnum: c_int = 0;
            let ptr = unsafe { gzerror(self.handle, &mut errnum) };
            let msg = if ptr.is_null() {
                "gzread error".to_string()
            } else {
                unsafe { std::ffi::CStr::from_ptr(ptr) }
                    .to_string_lossy()
                    .into_owned()
            };
            return Err(io::Error::new(io::ErrorKind::Other, msg));
        }
        if n == 0 {
            let mut errnum: c_int = 0;
            let ptr = unsafe { gzerror(self.handle, &mut errnum) };
            if errnum != 0 {
                let msg = if ptr.is_null() {
                    format!("truncated or corrupt gzip stream (zlib err {errnum})")
                } else {
                    unsafe { std::ffi::CStr::from_ptr(ptr) }
                        .to_string_lossy()
                        .into_owned()
                };
                return Err(io::Error::new(io::ErrorKind::UnexpectedEof, msg));
            }
        }
        Ok(n as usize)
    }
}

impl Drop for GzFileReader {
    fn drop(&mut self) {
        if !self.handle.is_null() {
            unsafe {
                gzclose(self.handle);
            }
            self.handle = ptr::null_mut();
        }
    }
}

/// Opens a plain or gzip-compressed file by checking the 2-byte gzip magic header.
pub fn open_maybe_gz<P: AsRef<Path>>(path: P) -> io::Result<Box<dyn Read>> {
    let mut f = File::open(&path)?;
    let mut magic = [0u8; 2];
    let n = f.read(&mut magic)?;
    if n == 2 && magic == [0x1f, 0x8b] {
        drop(f);
        Ok(Box::new(GzFileReader::open(path)?))
    } else {
        drop(f);
        Ok(Box::new(File::open(path)?))
    }
}

fn read_exact_or_eof<R: Read>(r: &mut R, buf: &mut [u8]) -> io::Result<bool> {
    let mut filled = 0usize;
    while filled < buf.len() {
        let n = r.read(&mut buf[filled..])?;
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

struct RawBgzfBlock {
    cdata: Vec<u8>,
    expected_crc32: u32,
    isize_val: usize,
}

fn read_next_bgzf_block<R: Read>(reader: &mut R) -> io::Result<Option<RawBgzfBlock>> {
    let mut hdr = [0u8; 12];
    if !read_exact_or_eof(reader, &mut hdr)? {
        return Ok(None);
    }
    if hdr[0] != 0x1f || hdr[1] != 0x8b || hdr[2] != 8 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid BGZF header magic",
        ));
    }
    let flg = hdr[3];
    if (flg & 0x04) == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "gzip stream missing BGZF FEXTRA flag",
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
    let bsize = bsize_opt
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "missing BGZF BC subfield"))?;
    let total_block_len = bsize + 1;
    let already = 12 + xlen;
    if total_block_len < already + 8 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid BGZF BSIZE",
        ));
    }
    let remaining = total_block_len - already;
    let mut body = vec![0u8; remaining];
    reader.read_exact(&mut body)?;

    let trailer_start = body.len() - 8;
    let mut payload_start = 0usize;
    if (flg & 0x08) != 0 {
        while payload_start < trailer_start && body[payload_start] != 0 {
            payload_start += 1;
        }
        payload_start += 1;
    }
    if (flg & 0x10) != 0 {
        while payload_start < trailer_start && body[payload_start] != 0 {
            payload_start += 1;
        }
        payload_start += 1;
    }
    if (flg & 0x02) != 0 {
        payload_start += 2;
    }
    if payload_start > trailer_start {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "malformed BGZF optional headers",
        ));
    }

    let expected_crc32 = u32::from_le_bytes([
        body[trailer_start],
        body[trailer_start + 1],
        body[trailer_start + 2],
        body[trailer_start + 3],
    ]);
    let isize_val = u32::from_le_bytes([
        body[trailer_start + 4],
        body[trailer_start + 5],
        body[trailer_start + 6],
        body[trailer_start + 7],
    ]) as usize;

    let cdata = body[payload_start..trailer_start].to_vec();
    Ok(Some(RawBgzfBlock {
        cdata,
        expected_crc32,
        isize_val,
    }))
}

/// Sequential or parallel BGZF stream reader used for BAM parsing.
pub struct BgzipReader {
    inner: BgzipInner,
    buf: Vec<u8>,
    pos: usize,
    eof: bool,
}

enum BgzipInner {
    Single {
        reader: BufReader<File>,
        inflater: RawInflater,
    },
    Parallel {
        rx: Receiver<(u64, io::Result<Vec<u8>>)>,
        pending: BTreeMap<u64, io::Result<Vec<u8>>>,
        next_seq: u64,
        _handles: Vec<JoinHandle<()>>,
    },
}

impl BgzipReader {
    /// Opens a BGZF-compressed file, using `threads` worker threads when `threads > 1`.
    pub fn open<P: AsRef<Path>>(path: P, threads: usize) -> io::Result<Self> {
        let file = File::open(path)?;
        if threads <= 1 {
            return Ok(Self {
                inner: BgzipInner::Single {
                    reader: BufReader::with_capacity(262_144, file),
                    inflater: RawInflater::new()?,
                },
                buf: Vec::with_capacity(65536),
                pos: 0,
                eof: false,
            });
        }

        let n_workers = threads.min(8);
        let (out_tx, out_rx) = mpsc::sync_channel::<(u64, io::Result<Vec<u8>>)>(n_workers * 8);
        let mut worker_txs: Vec<SyncSender<(u64, RawBgzfBlock)>> = Vec::with_capacity(n_workers);
        let mut handles: Vec<JoinHandle<()>> = Vec::with_capacity(n_workers + 1);

        for _ in 0..n_workers {
            let (w_tx, w_rx) = mpsc::sync_channel::<(u64, RawBgzfBlock)>(8);
            let out_clone = out_tx.clone();
            worker_txs.push(w_tx);
            handles.push(thread::spawn(move || {
                let mut inflater = match RawInflater::new() {
                    Ok(i) => i,
                    Err(e) => {
                        let _ = out_clone.send((u64::MAX, Err(e)));
                        return;
                    }
                };
                while let Ok((seq, blk)) = w_rx.recv() {
                    let mut out = Vec::with_capacity(blk.isize_val.max(64));
                    let res = inflater.inflate_bgzf_block(&blk, &mut out).map(|()| out);
                    if out_clone.send((seq, res)).is_err() {
                        break;
                    }
                }
            }));
        }
        let reader_err_tx = out_tx;

        handles.push(thread::spawn(move || {
            let mut reader = BufReader::with_capacity(262_144, file);
            let mut seq = 0u64;
            loop {
                match read_next_bgzf_block(&mut reader) {
                    Ok(Some(blk)) => {
                        let target = (seq as usize) % worker_txs.len();
                        if worker_txs[target].send((seq, blk)).is_err() {
                            break;
                        }
                        seq += 1;
                    }
                    Ok(None) => break,
                    Err(e) => {
                        let _ = reader_err_tx.send((seq, Err(e)));
                        break;
                    }
                }
            }
        }));

        Ok(Self {
            inner: BgzipInner::Parallel {
                rx: out_rx,
                pending: BTreeMap::new(),
                next_seq: 0,
                _handles: handles,
            },
            buf: Vec::new(),
            pos: 0,
            eof: false,
        })
    }

    fn fill_next_block(&mut self) -> io::Result<bool> {
        self.buf.clear();
        self.pos = 0;
        loop {
            match &mut self.inner {
                BgzipInner::Single { reader, inflater } => {
                    match read_next_bgzf_block(reader)? {
                        None => {
                            self.eof = true;
                            return Ok(false);
                        }
                        Some(blk) => {
                            inflater.inflate_bgzf_block(&blk, &mut self.buf)?;
                            if !self.buf.is_empty() {
                                return Ok(true);
                            }
                        }
                    }
                }
                BgzipInner::Parallel {
                    rx,
                    pending,
                    next_seq,
                    ..
                } => loop {
                    if let Some(res) = pending.remove(next_seq) {
                        *next_seq += 1;
                        let data = res?;
                        if data.is_empty() {
                            continue;
                        }
                        self.buf = data;
                        return Ok(true);
                    }
                    match rx.recv() {
                        Ok((seq, res)) => {
                            if seq == u64::MAX {
                                res?;
                                continue;
                            }
                            pending.insert(seq, res);
                        }
                        Err(_) => {
                            self.eof = true;
                            return Ok(false);
                        }
                    }
                },
            }
        }
    }
}

impl Read for BgzipReader {
    fn read(&mut self, dst: &mut [u8]) -> io::Result<usize> {
        if dst.is_empty() || self.eof {
            return Ok(0);
        }
        if self.pos >= self.buf.len() && !self.fill_next_block()? {
            return Ok(0);
        }
        let avail = self.buf.len() - self.pos;
        let n = avail.min(dst.len());
        dst[..n].copy_from_slice(&self.buf[self.pos..self.pos + n]);
        self.pos += n;
        Ok(n)
    }
}

/// Opens a BAM file, transparently handling BGZF-compressed or uncompressed BAM streams.
pub fn open_bam_stream<P: AsRef<Path>>(path: P, threads: usize) -> io::Result<Box<dyn Read>> {
    let mut f = File::open(&path)?;
    let mut magic = [0u8; 4];
    let n = f.read(&mut magic)?;
    drop(f);
    if n >= 2 && magic[0] == 0x1f && magic[1] == 0x8b {
        Ok(Box::new(BgzipReader::open(path, threads)?))
    } else if n == 4 && &magic == b"BAM\x01" {
        Ok(Box::new(BufReader::with_capacity(262_144, File::open(path)?)))
    } else {
        Ok(Box::new(GzFileReader::open(path)?))
    }
}
