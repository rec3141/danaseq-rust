//! Native `libz` FFI for streaming plain/gzip/BGZF reading and parallel BGZF writing.

use std::collections::BTreeMap;
use std::ffi::{c_char, c_int, c_uint, c_ulong, c_void};
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::mem::size_of;
use std::ptr;
use std::sync::mpsc::{self, Receiver, SyncSender};
use std::thread::{self, JoinHandle};

const IO_BUF_SIZE: usize = 256 * 1024;
const MAX_BGZF_BLOCK: usize = 65280;
const Z_OK: c_int = 0;
const Z_STREAM_END: c_int = 1;
const Z_BUF_ERROR: c_int = -5;
const Z_NO_FLUSH: c_int = 0;
const Z_FINISH: c_int = 4;
const Z_DEFLATED: c_int = 8;
const Z_DEFAULT_STRATEGY: c_int = 0;
const GZIP_WINDOW_BITS: c_int = 16 + 15;
const RAW_WINDOW_BITS: c_int = -15;

/// Standard 28-byte empty BGZF EOF block required by htslib/tabix/bcftools.
const BGZF_EOF_BLOCK: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, b'B', b'C', 0x02,
    0x00, 0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
];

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
    fn deflateReset(strm: *mut ZStream) -> c_int;
    fn deflateEnd(strm: *mut ZStream) -> c_int;

    fn crc32(crc: c_ulong, buf: *const u8, len: c_uint) -> c_ulong;
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OutputMode {
    Vcf,
    VcfGz,
}

impl OutputMode {
    /// Parse bcftools `-O` mode (`v`, `z`, `u`, `b`) or infer from output path extension.
    pub fn from_flag_and_path(flag: Option<&str>, path: Option<&str>) -> io::Result<Self> {
        if let Some(f) = flag {
            match f {
                "v" => Ok(OutputMode::Vcf),
                "z" => Ok(OutputMode::VcfGz),
                "u" | "b" => Err(io::Error::new(
                    io::ErrorKind::Unsupported,
                    format!("BCF output format '-O {f}' is not supported; use '-O v' or '-O z'"),
                )),
                other => Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("unknown output type '-O {other}' (expected v or z)"),
                )),
            }
        } else if let Some(p) = path {
            if p.ends_with(".gz") || p.ends_with(".bgz") {
                Ok(OutputMode::VcfGz)
            } else {
                Ok(OutputMode::Vcf)
            }
        } else {
            Ok(OutputMode::Vcf)
        }
    }
}

/// Reusable raw-DEFLATE inflater (`windowBits = -15`) for BGZF blocks.
struct RawInflater {
    strm: Box<ZStream>,
}

impl RawInflater {
    fn new() -> io::Result<Self> {
        let mut strm = Box::new(ZStream::default());
        let rc = unsafe {
            inflateInit2_(
                &mut *strm,
                RAW_WINDOW_BITS,
                zlibVersion(),
                size_of::<ZStream>() as c_int,
            )
        };
        if rc != Z_OK {
            return Err(io::Error::other(format!("zlib inflateInit2_ failed: {rc}")));
        }
        Ok(Self { strm })
    }

    fn inflate_raw(&mut self, src: &[u8], expected_len: usize) -> io::Result<Vec<u8>> {
        if expected_len == 0 && src.len() <= 2 {
            return Ok(Vec::new());
        }
        let rc = unsafe { inflateReset(&mut *self.strm) };
        if rc != Z_OK {
            return Err(io::Error::other(format!("zlib inflateReset failed: {rc}")));
        }
        let mut dst = vec![0u8; expected_len.max(64)];
        self.strm.next_in = src.as_ptr();
        self.strm.avail_in = src.len() as c_uint;
        let mut written = 0usize;
        loop {
            if written == dst.len() {
                dst.resize(dst.len() + 65536, 0);
            }
            self.strm.next_out = unsafe { dst.as_mut_ptr().add(written) };
            self.strm.avail_out = (dst.len() - written) as c_uint;
            let rc = unsafe { inflate(&mut *self.strm, Z_FINISH) };
            written = self.strm.total_out as usize;
            if rc == Z_STREAM_END {
                dst.truncate(written);
                return Ok(dst);
            }
            if (rc == Z_OK || rc == Z_BUF_ERROR) && self.strm.avail_out == 0 {
                continue;
            }
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("BGZF raw inflate failed with code {rc}"),
            ));
        }
    }
}

impl Drop for RawInflater {
    fn drop(&mut self) {
        unsafe {
            inflateEnd(&mut *self.strm);
        }
    }
}

/// Reusable raw-DEFLATE deflater (`windowBits = -15`) for BGZF block compression.
struct RawDeflater {
    strm: Box<ZStream>,
}

impl RawDeflater {
    fn new(level: c_int) -> io::Result<Self> {
        let mut strm = Box::new(ZStream::default());
        let rc = unsafe {
            deflateInit2_(
                &mut *strm,
                level,
                Z_DEFLATED,
                RAW_WINDOW_BITS,
                8,
                Z_DEFAULT_STRATEGY,
                zlibVersion(),
                size_of::<ZStream>() as c_int,
            )
        };
        if rc != Z_OK {
            return Err(io::Error::other(format!("zlib deflateInit2_ failed: {rc}")));
        }
        Ok(Self { strm })
    }

    fn compress_bgzf_block(&mut self, raw: &[u8]) -> io::Result<Vec<u8>> {
        let rc = unsafe { deflateReset(&mut *self.strm) };
        if rc != Z_OK {
            return Err(io::Error::other(format!("zlib deflateReset failed: {rc}")));
        }
        // 18-byte BGZF header + compressed payload + 8-byte trailer
        let mut out = vec![0u8; 18 + raw.len() + 128];
        self.strm.next_in = raw.as_ptr();
        self.strm.avail_in = raw.len() as c_uint;
        let mut comp_len = 0usize;
        loop {
            if 18 + comp_len + 16 >= out.len() {
                out.resize(out.len() + 65536, 0);
            }
            self.strm.next_out = unsafe { out.as_mut_ptr().add(18 + comp_len) };
            self.strm.avail_out = (out.len() - 18 - comp_len - 8) as c_uint;
            let rc = unsafe { deflate(&mut *self.strm, Z_FINISH) };
            comp_len = self.strm.total_out as usize;
            if rc == Z_STREAM_END {
                break;
            }
            if rc == Z_OK || rc == Z_BUF_ERROR {
                continue;
            }
            return Err(io::Error::other(format!("BGZF deflate failed: {rc}")));
        }

        let block_size = 18 + comp_len + 8;
        if block_size > 65536 {
            return Err(io::Error::other("compressed BGZF block exceeded 65536 bytes"));
        }
        let bsize = (block_size - 1) as u16;
        out[0] = 0x1f;
        out[1] = 0x8b;
        out[2] = 0x08;
        out[3] = 0x04;
        out[4..8].copy_from_slice(&[0, 0, 0, 0]);
        out[8] = 0;
        out[9] = 0xff;
        out[10..12].copy_from_slice(&6u16.to_le_bytes());
        out[12] = b'B';
        out[13] = b'C';
        out[14..16].copy_from_slice(&2u16.to_le_bytes());
        out[16..18].copy_from_slice(&bsize.to_le_bytes());

        let crc = unsafe { crc32(0, raw.as_ptr(), raw.len() as c_uint) } as u32;
        let isize_val = raw.len() as u32;
        let trailer_start = 18 + comp_len;
        out[trailer_start..trailer_start + 4].copy_from_slice(&crc.to_le_bytes());
        out[trailer_start + 4..trailer_start + 8].copy_from_slice(&isize_val.to_le_bytes());
        out.truncate(block_size);
        Ok(out)
    }
}

impl Drop for RawDeflater {
    fn drop(&mut self) {
        unsafe {
            deflateEnd(&mut *self.strm);
        }
    }
}

/// Inspects an initial prefix buffer to check whether the stream starts with a BGZF block.
fn is_bgzf_header(buf: &[u8]) -> bool {
    if buf.len() < 18 || buf[0] != 0x1f || buf[1] != 0x8b || buf[2] != 8 || (buf[3] & 0x04) == 0 {
        return false;
    }
    let xlen = u16::from_le_bytes([buf[10], buf[11]]) as usize;
    if 12 + xlen > buf.len() {
        return false;
    }
    let mut off = 12usize;
    while off + 4 <= 12 + xlen {
        let si1 = buf[off];
        let si2 = buf[off + 1];
        let slen = u16::from_le_bytes([buf[off + 2], buf[off + 3]]) as usize;
        if si1 == b'B' && si2 == b'C' && slen == 2 && off + 6 <= 12 + xlen {
            return true;
        }
        off += 4 + slen;
    }
    false
}

/// Parses one BGZF block from `reader`, returning `(compressed_payload, expected_isize)`.
fn read_next_bgzf_block<R: Read>(reader: &mut R) -> io::Result<Option<(Vec<u8>, usize)>> {
    let mut hdr = [0u8; 12];
    let mut got = 0usize;
    while got < 12 {
        let n = reader.read(&mut hdr[got..])?;
        if n == 0 {
            if got == 0 {
                return Ok(None);
            }
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "truncated BGZF header",
            ));
        }
        got += n;
    }
    if hdr[0] != 0x1f || hdr[1] != 0x8b || hdr[2] != 8 || (hdr[3] & 0x04) == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid BGZF magic/flags",
        ));
    }
    let xlen = u16::from_le_bytes([hdr[10], hdr[11]]) as usize;
    let mut extra = vec![0u8; xlen];
    reader.read_exact(&mut extra)?;
    let mut bsize_opt = None;
    let mut off = 0usize;
    while off + 4 <= xlen {
        let slen = u16::from_le_bytes([extra[off + 2], extra[off + 3]]) as usize;
        if extra[off] == b'B' && extra[off + 1] == b'C' && slen == 2 && off + 6 <= xlen {
            bsize_opt = Some(u16::from_le_bytes([extra[off + 4], extra[off + 5]]) as usize);
            break;
        }
        off += 4 + slen;
    }
    let bsize = bsize_opt.ok_or_else(|| {
        io::Error::new(io::ErrorKind::InvalidData, "missing BGZF BC subfield")
    })?;
    let total_block = bsize + 1;
    let header_len = 12 + xlen;
    if total_block < header_len + 8 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid BGZF BSIZE",
        ));
    }
    let cdata_len = total_block - header_len - 8;
    let mut body = vec![0u8; cdata_len + 8];
    reader.read_exact(&mut body)?;
    let isize_val = u32::from_le_bytes([
        body[cdata_len + 4],
        body[cdata_len + 5],
        body[cdata_len + 6],
        body[cdata_len + 7],
    ]) as usize;
    body.truncate(cdata_len);
    Ok(Some((body, isize_val)))
}

/// Reader that prepends a small already-peeked prefix before delegating to the inner reader.
struct PrefixedReader<R: Read> {
    prefix: Vec<u8>,
    pos: usize,
    inner: R,
}

impl<R: Read> Read for PrefixedReader<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if self.pos < self.prefix.len() {
            let n = (self.prefix.len() - self.pos).min(buf.len());
            buf[..n].copy_from_slice(&self.prefix[self.pos..self.pos + n]);
            self.pos += n;
            return Ok(n);
        }
        self.inner.read(buf)
    }
}

/// Single-threaded BGZF reader using reusable raw-DEFLATE inflater.
struct BgzfSingleReader<R: Read> {
    inner: R,
    inflater: RawInflater,
    buf: Vec<u8>,
    pos: usize,
    eof: bool,
}

impl<R: Read> BgzfSingleReader<R> {
    fn new(inner: R) -> io::Result<Self> {
        Ok(Self {
            inner,
            inflater: RawInflater::new()?,
            buf: Vec::new(),
            pos: 0,
            eof: false,
        })
    }
}

impl<R: Read> Read for BgzfSingleReader<R> {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        while self.pos >= self.buf.len() {
            if self.eof {
                return Ok(0);
            }
            match read_next_bgzf_block(&mut self.inner)? {
                None => {
                    self.eof = true;
                    return Ok(0);
                }
                Some((cdata, isize_val)) => {
                    if isize_val == 0 && cdata.len() <= 2 {
                        continue;
                    }
                    self.buf = self.inflater.inflate_raw(&cdata, isize_val)?;
                    self.pos = 0;
                }
            }
        }
        let n = (self.buf.len() - self.pos).min(out.len());
        out[..n].copy_from_slice(&self.buf[self.pos..self.pos + n]);
        self.pos += n;
        Ok(n)
    }
}

/// Multi-threaded ordered BGZF decompressor.
struct BgzfParallelReader {
    rx: Receiver<(usize, io::Result<Vec<u8>>)>,
    pending: BTreeMap<usize, Vec<u8>>,
    next_seq: usize,
    cur: Vec<u8>,
    pos: usize,
    done: bool,
    _handles: Vec<JoinHandle<()>>,
}

impl BgzfParallelReader {
    fn new<R: Read + Send + 'static>(mut inner: R, threads: usize) -> io::Result<Self> {
        let n_workers = threads.max(1);
        let (res_tx, res_rx) = mpsc::sync_channel::<(usize, io::Result<Vec<u8>>)>(n_workers * 8);
        let mut worker_txs: Vec<SyncSender<(usize, Vec<u8>, usize)>> = Vec::with_capacity(n_workers);
        let mut handles = Vec::with_capacity(n_workers + 1);

        for _ in 0..n_workers {
            let (tx, rx) = mpsc::sync_channel::<(usize, Vec<u8>, usize)>(8);
            worker_txs.push(tx);
            let rtx = res_tx.clone();
            handles.push(thread::spawn(move || {
                let mut inflater = match RawInflater::new() {
                    Ok(i) => i,
                    Err(e) => {
                        let _ = rtx.send((usize::MAX, Err(e)));
                        return;
                    }
                };
                while let Ok((seq, cdata, isize_val)) = rx.recv() {
                    let res = inflater.inflate_raw(&cdata, isize_val);
                    if rtx.send((seq, res)).is_err() {
                        break;
                    }
                }
            }));
        }
        drop(res_tx);

        handles.push(thread::spawn(move || {
            let mut seq = 0usize;
            loop {
                match read_next_bgzf_block(&mut inner) {
                    Ok(None) => break,
                    Ok(Some((cdata, isize_val))) => {
                        if isize_val == 0 && cdata.len() <= 2 {
                            continue;
                        }
                        let w = seq % n_workers;
                        if worker_txs[w].send((seq, cdata, isize_val)).is_err() {
                            break;
                        }
                        seq += 1;
                    }
                    Err(_) => break,
                }
            }
            drop(worker_txs);
        }));

        Ok(Self {
            rx: res_rx,
            pending: BTreeMap::new(),
            next_seq: 0,
            cur: Vec::new(),
            pos: 0,
            done: false,
            _handles: handles,
        })
    }
}

impl Read for BgzfParallelReader {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        while self.pos >= self.cur.len() {
            if self.done {
                return Ok(0);
            }
            if let Some(buf) = self.pending.remove(&self.next_seq) {
                self.next_seq += 1;
                self.cur = buf;
                self.pos = 0;
                continue;
            }
            match self.rx.recv() {
                Ok((seq, Ok(buf))) => {
                    if seq == self.next_seq {
                        self.next_seq += 1;
                        self.cur = buf;
                        self.pos = 0;
                    } else {
                        self.pending.insert(seq, buf);
                    }
                }
                Ok((_, Err(e))) => {
                    self.done = true;
                    return Err(e);
                }
                Err(_) => {
                    self.done = true;
                    return Ok(0);
                }
            }
        }
        let n = (self.cur.len() - self.pos).min(out.len());
        out[..n].copy_from_slice(&self.cur[self.pos..self.pos + n]);
        self.pos += n;
        Ok(n)
    }
}

/// Streaming gzip reader supporting standard and concatenated gzip members.
struct GzipReader<R: Read> {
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

impl<R: Read> GzipReader<R> {
    fn new(inner: R) -> io::Result<Self> {
        let mut strm = Box::new(ZStream::default());
        let rc = unsafe {
            inflateInit2_(
                &mut *strm,
                GZIP_WINDOW_BITS,
                zlibVersion(),
                size_of::<ZStream>() as c_int,
            )
        };
        if rc != Z_OK {
            return Err(io::Error::other(format!("zlib gzip inflateInit2_ failed: {rc}")));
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

impl<R: Read> Read for GzipReader<R> {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        if self.eof || out.is_empty() {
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
            let rc = unsafe { inflate(&mut *self.strm, Z_NO_FLUSH) };
            let consumed = (avail_in - self.strm.avail_in) as usize;
            self.in_pos += consumed;
            let produced = (avail_out - self.strm.avail_out) as usize;

            if rc == Z_STREAM_END {
                self.member_active = false;
                self.seen_member = true;
                let rrc = unsafe { inflateReset(&mut *self.strm) };
                if rrc != Z_OK {
                    return Err(io::Error::other(format!("zlib inflateReset failed: {rrc}")));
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
                    format!("gzip inflate failed with code {rc}"),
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

impl<R: Read> Drop for GzipReader<R> {
    fn drop(&mut self) {
        unsafe {
            inflateEnd(&mut *self.strm);
        }
    }
}

/// Opens a plain text, gzip, or BGZF input (or `"-"` for stdin) as a buffered reader.
pub fn open_input(path: &str, threads: usize) -> io::Result<Box<dyn BufRead>> {
    if path == "-" {
        let mut stdin = io::stdin();
        let mut prefix = vec![0u8; 32];
        let mut n = 0usize;
        while n < 18 {
            let k = stdin.read(&mut prefix[n..])?;
            if k == 0 {
                break;
            }
            n += k;
        }
        prefix.truncate(n);
        let prefixed = PrefixedReader {
            prefix: prefix.clone(),
            pos: 0,
            inner: stdin,
        };
        if prefix.len() >= 2 && prefix[0] == 0x1f && prefix[1] == 0x8b {
            if is_bgzf_header(&prefix) {
                return Ok(Box::new(BufReader::with_capacity(
                    IO_BUF_SIZE,
                    BgzfSingleReader::new(prefixed)?,
                )));
            }
            return Ok(Box::new(BufReader::with_capacity(
                IO_BUF_SIZE,
                GzipReader::new(prefixed)?,
            )));
        }
        return Ok(Box::new(BufReader::with_capacity(IO_BUF_SIZE, prefixed)));
    }

    let mut file = File::open(path)?;
    let mut prefix = vec![0u8; 32];
    let n = file.read(&mut prefix)?;
    prefix.truncate(n);
    let prefixed = PrefixedReader {
        prefix: prefix.clone(),
        pos: 0,
        inner: BufReader::with_capacity(IO_BUF_SIZE, file),
    };

    if prefix.len() >= 2 && prefix[0] == 0x1f && prefix[1] == 0x8b {
        if is_bgzf_header(&prefix) {
            if threads > 1 {
                return Ok(Box::new(BufReader::with_capacity(
                    IO_BUF_SIZE,
                    BgzfParallelReader::new(prefixed, threads)?,
                )));
            }
            return Ok(Box::new(BufReader::with_capacity(
                IO_BUF_SIZE,
                BgzfSingleReader::new(prefixed)?,
            )));
        }
        return Ok(Box::new(BufReader::with_capacity(
            IO_BUF_SIZE,
            GzipReader::new(prefixed)?,
        )));
    }

    Ok(Box::new(BufReader::with_capacity(IO_BUF_SIZE, prefixed)))
}

/// BGZF writer supporting single-threaded or parallel block compression.
pub struct BgzfWriter<W: Write + Send + 'static> {
    buf: Vec<u8>,
    mode: BgzfWriteMode<W>,
    finished: bool,
}

enum BgzfWriteMode<W: Write + Send + 'static> {
    Single {
        inner: W,
        deflater: RawDeflater,
    },
    Parallel {
        worker_txs: Vec<SyncSender<(usize, Vec<u8>)>>,
        seq: usize,
        writer_handle: Option<JoinHandle<io::Result<W>>>,
        worker_handles: Vec<JoinHandle<()>>,
    },
}

impl<W: Write + Send + 'static> BgzfWriter<W> {
    pub fn new(inner: W, threads: usize) -> io::Result<Self> {
        let level: c_int = 4;
        if threads <= 1 {
            Ok(Self {
                buf: Vec::with_capacity(MAX_BGZF_BLOCK),
                mode: BgzfWriteMode::Single {
                    inner,
                    deflater: RawDeflater::new(level)?,
                },
                finished: false,
            })
        } else {
            let n_workers = threads;
            let (out_tx, out_rx) = mpsc::sync_channel::<(usize, io::Result<Vec<u8>>)>(n_workers * 8);
            let mut worker_txs = Vec::with_capacity(n_workers);
            let mut worker_handles = Vec::with_capacity(n_workers);
            for _ in 0..n_workers {
                let (tx, rx) = mpsc::sync_channel::<(usize, Vec<u8>)>(8);
                worker_txs.push(tx);
                let otx = out_tx.clone();
                worker_handles.push(thread::spawn(move || {
                    let mut deflater = match RawDeflater::new(level) {
                        Ok(d) => d,
                        Err(e) => {
                            let _ = otx.send((usize::MAX, Err(e)));
                            return;
                        }
                    };
                    while let Ok((seq, block)) = rx.recv() {
                        let res = deflater.compress_bgzf_block(&block);
                        if otx.send((seq, res)).is_err() {
                            break;
                        }
                    }
                }));
            }
            drop(out_tx);

            let writer_handle = thread::spawn(move || -> io::Result<W> {
                let mut inner = inner;
                let mut pending: BTreeMap<usize, Vec<u8>> = BTreeMap::new();
                let mut next_seq = 0usize;
                while let Ok((seq, res)) = out_rx.recv() {
                    let comp = res?;
                    if seq == next_seq {
                        inner.write_all(&comp)?;
                        next_seq += 1;
                        while let Some(b) = pending.remove(&next_seq) {
                            inner.write_all(&b)?;
                            next_seq += 1;
                        }
                    } else {
                        pending.insert(seq, comp);
                    }
                }
                while let Some(b) = pending.remove(&next_seq) {
                    inner.write_all(&b)?;
                    next_seq += 1;
                }
                inner.write_all(&BGZF_EOF_BLOCK)?;
                inner.flush()?;
                Ok(inner)
            });

            Ok(Self {
                buf: Vec::with_capacity(MAX_BGZF_BLOCK),
                mode: BgzfWriteMode::Parallel {
                    worker_txs,
                    seq: 0,
                    writer_handle: Some(writer_handle),
                    worker_handles,
                },
                finished: false,
            })
        }
    }

    fn flush_block(&mut self) -> io::Result<()> {
        if self.buf.is_empty() {
            return Ok(());
        }
        match &mut self.mode {
            BgzfWriteMode::Single { inner, deflater } => {
                let comp = deflater.compress_bgzf_block(&self.buf)?;
                inner.write_all(&comp)?;
                self.buf.clear();
            }
            BgzfWriteMode::Parallel {
                worker_txs, seq, ..
            } => {
                let block = std::mem::replace(&mut self.buf, Vec::with_capacity(MAX_BGZF_BLOCK));
                let idx = *seq % worker_txs.len();
                worker_txs[idx]
                    .send((*seq, block))
                    .map_err(|_| io::Error::new(io::ErrorKind::BrokenPipe, "BGZF worker stopped"))?;
                *seq += 1;
            }
        }
        Ok(())
    }

    fn finish_internal(&mut self) -> io::Result<()> {
        if self.finished {
            return Ok(());
        }
        self.finished = true;
        self.flush_block()?;
        match &mut self.mode {
            BgzfWriteMode::Single { inner, .. } => {
                inner.write_all(&BGZF_EOF_BLOCK)?;
                inner.flush()?;
            }
            BgzfWriteMode::Parallel {
                worker_txs,
                writer_handle,
                worker_handles,
                ..
            } => {
                worker_txs.clear();
                for h in worker_handles.drain(..) {
                    let _ = h.join();
                }
                if let Some(wh) = writer_handle.take() {
                    let _ = wh
                        .join()
                        .map_err(|_| io::Error::other("BGZF writer thread panicked"))??;
                }
            }
        }
        Ok(())
    }
}

impl<W: Write + Send + 'static> Write for BgzfWriter<W> {
    fn write(&mut self, mut src: &[u8]) -> io::Result<usize> {
        let total = src.len();
        while !src.is_empty() {
            let space = MAX_BGZF_BLOCK - self.buf.len();
            let take = space.min(src.len());
            self.buf.extend_from_slice(&src[..take]);
            src = &src[take..];
            if self.buf.len() == MAX_BGZF_BLOCK {
                self.flush_block()?;
            }
        }
        Ok(total)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.flush_block()?;
        if let BgzfWriteMode::Single { inner, .. } = &mut self.mode {
            inner.flush()?;
        }
        Ok(())
    }
}

impl<W: Write + Send + 'static> Drop for BgzfWriter<W> {
    fn drop(&mut self) {
        let _ = self.finish_internal();
    }
}

/// Opens a plain VCF or BGZF `.vcf.gz` output writer (stdout when `path` is `None` or `"-"`).
pub fn open_output(
    path: Option<&str>,
    mode: OutputMode,
    threads: usize,
) -> io::Result<Box<dyn Write>> {
    match path {
        None | Some("-") => {
            let stdout = io::stdout();
            match mode {
                OutputMode::Vcf => Ok(Box::new(BufWriter::with_capacity(IO_BUF_SIZE, stdout))),
                OutputMode::VcfGz => Ok(Box::new(BgzfWriter::new(
                    BufWriter::with_capacity(IO_BUF_SIZE, stdout),
                    threads,
                )?)),
            }
        }
        Some(p) => {
            let file = File::create(p)?;
            let bw = BufWriter::with_capacity(IO_BUF_SIZE, file);
            match mode {
                OutputMode::Vcf => Ok(Box::new(bw)),
                OutputMode::VcfGz => Ok(Box::new(BgzfWriter::new(bw, threads)?)),
            }
        }
    }
}

/// Reads an entire plain or gzip/BGZF file into a single byte vector (for fast parallel chunking).
pub fn read_all_bytes(path: &str, threads: usize) -> io::Result<Vec<u8>> {
    let mut reader = open_input(path, threads)?;
    let mut out = Vec::new();
    reader.read_to_end(&mut out)?;
    Ok(out)
}
