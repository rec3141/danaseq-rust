//! System `libz` FFI bindings for transparent gzip reading and BGZF BAM I/O.

use std::collections::BTreeMap;
use std::ffi::{c_char, c_int, c_uint, c_ulong, c_void, CString};
use std::fs::File;
use std::io::{self, BufReader, Read, Write};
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

/// Computes IEEE CRC32 via system libz.
pub fn zlib_crc32(data: &[u8]) -> u32 {
    if data.is_empty() {
        return 0;
    }
    unsafe { crc32(0, data.as_ptr(), data.len() as c_uint) as u32 }
}

/// Transparent plain or gzip file reader backed by `gzopen`.
pub struct GzReader {
    handle: *mut c_void,
}

impl GzReader {
    pub fn open<P: AsRef<Path>>(path: P) -> io::Result<Self> {
        let s = path.as_ref().to_str().ok_or_else(|| {
            io::Error::new(io::ErrorKind::InvalidInput, "non-UTF-8 path")
        })?;
        let c_path = CString::new(s)
            .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "interior NUL in path"))?;
        let c_mode = CString::new("rb").unwrap();
        let handle = unsafe { gzopen(c_path.as_ptr(), c_mode.as_ptr()) };
        if handle.is_null() {
            return Err(io::Error::new(
                io::ErrorKind::NotFound,
                format!("failed to open file '{}'", s),
            ));
        }
        unsafe {
            gzbuffer(handle, 262_144);
        }
        Ok(Self { handle })
    }
}

impl Read for GzReader {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }
        let max_len = buf.len().min(c_int::MAX as usize) as c_uint;
        let n = unsafe { gzread(self.handle, buf.as_mut_ptr() as *mut c_void, max_len) };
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
            Err(io::Error::new(io::ErrorKind::Other, msg))
        } else if n == 0 {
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
            Ok(0)
        } else {
            Ok(n as usize)
        }
    }
}

impl Drop for GzReader {
    fn drop(&mut self) {
        if !self.handle.is_null() {
            unsafe {
                gzclose(self.handle);
            }
            self.handle = ptr::null_mut();
        }
    }
}

/// Reusable raw-DEFLATE inflater (`windowBits = -15`).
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
                format!("zlib inflateInit2_ failed with code {}", rc),
            ));
        }
        Ok(Self { strm })
    }

    pub fn inflate_raw(
        &mut self,
        src: &[u8],
        expected_len: usize,
        dst: &mut Vec<u8>,
    ) -> io::Result<()> {
        dst.clear();
        let rc = unsafe { inflateReset(&mut *self.strm) };
        if rc != Z_OK {
            return Err(io::Error::new(
                io::ErrorKind::Other,
                format!("zlib inflateReset failed: {}", rc),
            ));
        }
        // Allocate at least 1 byte so `next_out` is non-null and unexpected output is detected.
        dst.resize(expected_len.max(1), 0);
        self.strm.next_in = src.as_ptr();
        self.strm.avail_in = src.len() as c_uint;
        self.strm.next_out = dst.as_mut_ptr();
        self.strm.avail_out = dst.len() as c_uint;
        let rc = unsafe { inflate(&mut *self.strm, Z_FINISH) };
        if rc != Z_STREAM_END {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("zlib inflate failed with code {}", rc),
            ));
        }
        let written = dst.len() - self.strm.avail_out as usize;
        dst.truncate(written);
        if written != expected_len {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "BGZF ISIZE mismatch (expected {}, inflated {})",
                    expected_len, written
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

/// Compresses a single raw DEFLATE buffer (`windowBits = -15`).
pub fn deflate_raw(src: &[u8], level: c_int) -> io::Result<Vec<u8>> {
    let mut strm = Box::new(ZStream::default());
    let rc = unsafe {
        deflateInit2_(
            &mut *strm,
            level,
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
            format!("zlib deflateInit2_ failed: {}", rc),
        ));
    }
    let mut out = vec![0u8; src.len() + (src.len() >> 3) + 64];
    strm.next_in = src.as_ptr();
    strm.avail_in = src.len() as c_uint;
    strm.next_out = out.as_mut_ptr();
    strm.avail_out = out.len() as c_uint;
    let rc = unsafe { deflate(&mut *strm, Z_FINISH) };
    let written = out.len() - strm.avail_out as usize;
    unsafe {
        deflateEnd(&mut *strm);
    }
    if rc != Z_STREAM_END {
        return Err(io::Error::new(
            io::ErrorKind::Other,
            format!("zlib deflate failed: {}", rc),
        ));
    }
    out.truncate(written);
    Ok(out)
}

const BGZF_MAX_ISIZE: usize = 65_536;

struct RawBgzfBlock {
    cdata: Vec<u8>,
    crc32: u32,
    isize: usize,
}

struct CompressedBlock {
    seq: u64,
    cdata: Vec<u8>,
    crc32: u32,
    isize: usize,
}

enum ParallelMsg {
    Block(u64, io::Result<Vec<u8>>),
    Fatal(io::Error),
}

fn inflate_and_verify_bgzf(
    inflater: &mut RawInflater,
    cdata: &[u8],
    expected_crc: u32,
    expected_len: usize,
    dst: &mut Vec<u8>,
) -> io::Result<()> {
    inflater.inflate_raw(cdata, expected_len, dst)?;
    let actual_crc = zlib_crc32(dst);
    if actual_crc != expected_crc {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "BGZF CRC32 mismatch (expected 0x{:08x}, got 0x{:08x})",
                expected_crc, actual_crc
            ),
        ));
    }
    Ok(())
}

/// Reads a single raw BGZF block from `reader`. Returns `Ok(None)` at EOF.
fn read_bgzf_block<R: Read>(reader: &mut R) -> io::Result<Option<RawBgzfBlock>> {
    let mut hdr = [0u8; 18];
    let mut filled = 0usize;
    while filled < 18 {
        let n = reader.read(&mut hdr[filled..])?;
        if n == 0 {
            if filled == 0 {
                return Ok(None);
            }
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "truncated BGZF header",
            ));
        }
        filled += n;
    }
    if hdr[0] != 31 || hdr[1] != 139 || hdr[2] != 8 || (hdr[3] & 4) == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid BGZF magic/flags",
        ));
    }
    let xlen = u16::from_le_bytes([hdr[10], hdr[11]]) as usize;
    if xlen < 6 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "BGZF XLEN too small",
        ));
    }
    let mut extra = vec![0u8; xlen];
    extra[..6].copy_from_slice(&hdr[12..18]);
    if xlen > 6 {
        reader.read_exact(&mut extra[6..])?;
    }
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
        io::Error::new(io::ErrorKind::InvalidData, "missing BGZF BC subfield")
    })?;
    let total_block_size = bsize + 1;
    let header_len = 12 + xlen;
    if total_block_size < header_len + 8 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid BGZF BSIZE",
        ));
    }
    let cdata_len = total_block_size - header_len - 8;
    let mut cdata = vec![0u8; cdata_len];
    reader.read_exact(&mut cdata)?;
    let mut trailer = [0u8; 8];
    reader.read_exact(&mut trailer)?;
    let crc32 = u32::from_le_bytes([trailer[0], trailer[1], trailer[2], trailer[3]]);
    let isize = u32::from_le_bytes([trailer[4], trailer[5], trailer[6], trailer[7]]) as usize;
    if isize > BGZF_MAX_ISIZE {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("invalid BGZF ISIZE {} (> {})", isize, BGZF_MAX_ISIZE),
        ));
    }
    Ok(Some(RawBgzfBlock {
        cdata,
        crc32,
        isize,
    }))
}

enum BgzfSource {
    Single {
        reader: BufReader<File>,
        inflater: RawInflater,
    },
    Parallel {
        rx: Receiver<ParallelMsg>,
        next_seq: u64,
        pending: BTreeMap<u64, io::Result<Vec<u8>>>,
        done: bool,
        failed: bool,
        _handles: Vec<JoinHandle<()>>,
    },
}

/// Streaming BGZF reader supporting single-threaded and multi-threaded block inflation.
pub struct BgzfReader {
    source: BgzfSource,
    buf: Vec<u8>,
    pos: usize,
}

impl BgzfReader {
    pub fn open<P: AsRef<Path>>(path: P, threads: usize) -> io::Result<Self> {
        let file = File::open(path)?;
        if threads <= 1 {
            return Ok(Self {
                source: BgzfSource::Single {
                    reader: BufReader::with_capacity(262_144, file),
                    inflater: RawInflater::new()?,
                },
                buf: Vec::with_capacity(65_536),
                pos: 0,
            });
        }
        let workers = threads.clamp(2, 8);
        let (out_tx, out_rx) = mpsc::sync_channel::<ParallelMsg>(workers * 10 + 2);
        let mut worker_txs: Vec<SyncSender<CompressedBlock>> = Vec::with_capacity(workers);
        let mut handles: Vec<JoinHandle<()>> = Vec::with_capacity(workers + 1);

        for _ in 0..workers {
            let (in_tx, in_rx) = mpsc::sync_channel::<CompressedBlock>(8);
            let out_tx_clone = out_tx.clone();
            worker_txs.push(in_tx);
            handles.push(thread::spawn(move || {
                let mut inflater = match RawInflater::new() {
                    Ok(i) => i,
                    Err(e) => {
                        let _ = out_tx_clone.send(ParallelMsg::Fatal(e));
                        return;
                    }
                };
                while let Ok(blk) = in_rx.recv() {
                    let mut out = Vec::with_capacity(blk.isize);
                    match inflate_and_verify_bgzf(
                        &mut inflater,
                        &blk.cdata,
                        blk.crc32,
                        blk.isize,
                        &mut out,
                    ) {
                        Ok(()) => {
                            if out_tx_clone
                                .send(ParallelMsg::Block(blk.seq, Ok(out)))
                                .is_err()
                            {
                                break;
                            }
                        }
                        Err(e) => {
                            let _ = out_tx_clone.send(ParallelMsg::Block(blk.seq, Err(e)));
                            break;
                        }
                    }
                }
            }));
        }
        let producer_out_tx = out_tx.clone();
        drop(out_tx);

        handles.push(thread::spawn(move || {
            let mut reader = BufReader::with_capacity(262_144, file);
            let mut seq = 0u64;
            loop {
                match read_bgzf_block(&mut reader) {
                    Ok(Some(raw)) => {
                        let target = (seq as usize) % worker_txs.len();
                        let blk = CompressedBlock {
                            seq,
                            cdata: raw.cdata,
                            crc32: raw.crc32,
                            isize: raw.isize,
                        };
                        if worker_txs[target].send(blk).is_err() {
                            break;
                        }
                        seq += 1;
                    }
                    Ok(None) => break,
                    Err(e) => {
                        drop(worker_txs);
                        let _ = producer_out_tx.send(ParallelMsg::Block(seq, Err(e)));
                        break;
                    }
                }
            }
        }));

        Ok(Self {
            source: BgzfSource::Parallel {
                rx: out_rx,
                next_seq: 0,
                pending: BTreeMap::new(),
                done: false,
                failed: false,
                _handles: handles,
            },
            buf: Vec::new(),
            pos: 0,
        })
    }

    fn refill(&mut self) -> io::Result<bool> {
        self.buf.clear();
        self.pos = 0;
        loop {
            match &mut self.source {
                BgzfSource::Single { reader, inflater } => match read_bgzf_block(reader)? {
                    Some(blk) => {
                        inflate_and_verify_bgzf(
                            inflater,
                            &blk.cdata,
                            blk.crc32,
                            blk.isize,
                            &mut self.buf,
                        )?;
                        if !self.buf.is_empty() {
                            return Ok(true);
                        }
                    }
                    None => return Ok(false),
                },
                BgzfSource::Parallel {
                    rx,
                    next_seq,
                    pending,
                    done,
                    failed,
                    ..
                } => {
                    if *failed {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            "BGZF stream already failed",
                        ));
                    }
                    if let Some(res) = pending.remove(next_seq) {
                        *next_seq += 1;
                        match res {
                            Ok(chunk) => {
                                if chunk.is_empty() {
                                    continue;
                                }
                                self.buf = chunk;
                                return Ok(true);
                            }
                            Err(e) => {
                                *failed = true;
                                return Err(e);
                            }
                        }
                    }
                    if *done {
                        return Ok(false);
                    }
                    match rx.recv() {
                        Ok(ParallelMsg::Block(seq, res)) => {
                            if seq == *next_seq {
                                *next_seq += 1;
                                match res {
                                    Ok(chunk) => {
                                        if chunk.is_empty() {
                                            continue;
                                        }
                                        self.buf = chunk;
                                        return Ok(true);
                                    }
                                    Err(e) => {
                                        *failed = true;
                                        return Err(e);
                                    }
                                }
                            } else {
                                pending.insert(seq, res);
                            }
                        }
                        Ok(ParallelMsg::Fatal(e)) => {
                            *failed = true;
                            return Err(e);
                        }
                        Err(_) => {
                            *done = true;
                            if !pending.is_empty() {
                                *failed = true;
                                while let Some((_, res)) = pending.pop_first() {
                                    if let Err(e) = res {
                                        return Err(e);
                                    }
                                }
                                return Err(io::Error::new(
                                    io::ErrorKind::Other,
                                    "parallel BGZF worker terminated prematurely",
                                ));
                            }
                            return Ok(false);
                        }
                    }
                }
            }
        }
    }
}

impl Read for BgzfReader {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        if out.is_empty() {
            return Ok(0);
        }
        if self.pos >= self.buf.len() && !self.refill()? {
            return Ok(0);
        }
        let avail = self.buf.len() - self.pos;
        let n = avail.min(out.len());
        out[..n].copy_from_slice(&self.buf[self.pos..self.pos + n]);
        self.pos += n;
        Ok(n)
    }
}

/// Minimal BGZF writer for emitting standards-compliant BAM files.
pub struct BgzfWriter<W: Write> {
    inner: W,
    buf: Vec<u8>,
    finished: bool,
}

impl<W: Write> BgzfWriter<W> {
    pub fn new(inner: W) -> Self {
        Self {
            inner,
            buf: Vec::with_capacity(65_280),
            finished: false,
        }
    }

    fn flush_block(&mut self) -> io::Result<()> {
        if self.buf.is_empty() {
            return Ok(());
        }
        Self::write_block(&mut self.inner, &self.buf)?;
        self.buf.clear();
        Ok(())
    }

    fn write_block(w: &mut W, raw: &[u8]) -> io::Result<()> {
        let cdata = deflate_raw(raw, 4)?;
        let total_size = 18 + cdata.len() + 8;
        let bsize = (total_size - 1) as u16;
        let mut hdr = [0u8; 18];
        hdr[0] = 31;
        hdr[1] = 139;
        hdr[2] = 8;
        hdr[3] = 4; // FEXTRA
        hdr[9] = 255;
        hdr[10..12].copy_from_slice(&6u16.to_le_bytes()); // XLEN
        hdr[12] = b'B';
        hdr[13] = b'C';
        hdr[14..16].copy_from_slice(&2u16.to_le_bytes());
        hdr[16..18].copy_from_slice(&bsize.to_le_bytes());
        w.write_all(&hdr)?;
        w.write_all(&cdata)?;
        let crc = zlib_crc32(raw);
        let isize = raw.len() as u32;
        w.write_all(&crc.to_le_bytes())?;
        w.write_all(&isize.to_le_bytes())?;
        Ok(())
    }

    pub fn finish(&mut self) -> io::Result<()> {
        if self.finished {
            return Ok(());
        }
        self.flush_block()?;
        // Standard BGZF EOF marker (empty block).
        Self::write_block(&mut self.inner, &[])?;
        self.inner.flush()?;
        self.finished = true;
        Ok(())
    }
}

impl<W: Write> Write for BgzfWriter<W> {
    fn write(&mut self, data: &[u8]) -> io::Result<usize> {
        const MAX_BLOCK: usize = 65_280;
        let mut offset = 0usize;
        while offset < data.len() {
            let space = MAX_BLOCK - self.buf.len();
            let take = space.min(data.len() - offset);
            self.buf.extend_from_slice(&data[offset..offset + take]);
            offset += take;
            if self.buf.len() >= MAX_BLOCK {
                self.flush_block()?;
            }
        }
        Ok(data.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        self.flush_block()?;
        self.inner.flush()
    }
}

impl<W: Write> Drop for BgzfWriter<W> {
    fn drop(&mut self) {
        let _ = self.finish();
    }
}
