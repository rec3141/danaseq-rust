//! Transparent plain-text and gzip streaming I/O backed by system `libz`, plus FxHash tables.

use std::collections::{HashMap, HashSet};
use std::fs::{self, File};
use std::hash::{BuildHasherDefault, Hasher};
use std::io::{self, BufRead, BufReader, BufWriter, Read};
use std::mem::MaybeUninit;
use std::os::raw::{c_char, c_int, c_uint, c_ulong, c_void};
use std::path::{Component, Path, PathBuf};

/// Fast non-cryptographic FxHasher for internal gene, contig, and accession hash tables.
#[derive(Default)]
pub struct FxHasher {
    hash: u64,
}

const FX_SEED: u64 = 0x517cc1b727220a95;

impl FxHasher {
    #[inline]
    fn add_to_hash(&mut self, i: u64) {
        self.hash = (self.hash.rotate_left(5) ^ i).wrapping_mul(FX_SEED);
    }
}

impl Hasher for FxHasher {
    #[inline]
    fn finish(&self) -> u64 {
        self.hash
    }

    #[inline]
    fn write(&mut self, mut bytes: &[u8]) {
        while bytes.len() >= 8 {
            let chunk = u64::from_ne_bytes(bytes[..8].try_into().unwrap());
            self.add_to_hash(chunk);
            bytes = &bytes[8..];
        }
        if bytes.len() >= 4 {
            let chunk = u32::from_ne_bytes(bytes[..4].try_into().unwrap()) as u64;
            self.add_to_hash(chunk);
            bytes = &bytes[4..];
        }
        if bytes.len() >= 2 {
            let chunk = u16::from_ne_bytes(bytes[..2].try_into().unwrap()) as u64;
            self.add_to_hash(chunk);
            bytes = &bytes[2..];
        }
        if let Some(&b) = bytes.first() {
            self.add_to_hash(b as u64);
        }
    }

    #[inline]
    fn write_usize(&mut self, i: usize) {
        self.add_to_hash(i as u64);
    }

    #[inline]
    fn write_u32(&mut self, i: u32) {
        self.add_to_hash(i as u64);
    }

    #[inline]
    fn write_u64(&mut self, i: u64) {
        self.add_to_hash(i);
    }
}

pub type FxHashMap<K, V> = HashMap<K, V, BuildHasherDefault<FxHasher>>;
pub type FxHashSet<K> = HashSet<K, BuildHasherDefault<FxHasher>>;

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
/// `ZStream` is heap-boxed so its memory address remains fixed after `inflateInit2_`.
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

            match ret {
                Z_STREAM_END => {
                    self.member_active = false;
                    self.seen_member = true;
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
                }
                Z_BUF_ERROR => {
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
                Z_OK => {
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

struct PrefixReader<R> {
    prefix: [u8; 2],
    pos: usize,
    len: usize,
    inner: R,
}

impl<R: Read> Read for PrefixReader<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if self.pos < self.len {
            let avail = self.len - self.pos;
            let n = avail.min(buf.len());
            buf[..n].copy_from_slice(&self.prefix[self.pos..self.pos + n]);
            self.pos += n;
            return Ok(n);
        }
        self.inner.read(buf)
    }
}

fn read_magic(reader: &mut impl Read) -> io::Result<([u8; 2], usize)> {
    let mut magic = [0u8; 2];
    let mut n = 0usize;
    while n < 2 {
        match reader.read(&mut magic[n..]) {
            Ok(0) => break,
            Ok(k) => n += k,
            Err(ref e) if e.kind() == io::ErrorKind::Interrupted => continue,
            Err(e) => return Err(e),
        }
    }
    Ok((magic, n))
}

/// Opens a plain-text or gzip-compressed file or pipe once without losing magic probe bytes.
pub fn open_reader<P: AsRef<Path>>(path: P) -> io::Result<Box<dyn BufRead>> {
    let mut file = File::open(path.as_ref())?;
    let (magic, n) = read_magic(&mut file)?;
    let prefixed = PrefixReader {
        prefix: magic,
        pos: 0,
        len: n,
        inner: file,
    };
    if n == 2 && magic == [0x1f, 0x8b] {
        let gz = GzReader::new(prefixed)?;
        Ok(Box::new(BufReader::with_capacity(IO_BUF_SIZE, gz)))
    } else {
        Ok(Box::new(BufReader::with_capacity(IO_BUF_SIZE, prefixed)))
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
enum PathId {
    #[cfg(unix)]
    Inode(u64, u64),
    Normalized(PathBuf),
}

fn is_dev_null(path: &Path) -> bool {
    if path == Path::new("/dev/null") {
        return true;
    }
    fs::canonicalize(path)
        .map(|p| p == Path::new("/dev/null"))
        .unwrap_or(false)
}

fn normalize_lexical(path: &Path) -> PathBuf {
    let mut out = PathBuf::new();
    for comp in path.components() {
        match comp {
            Component::CurDir => {}
            Component::ParentDir => {
                out.pop();
            }
            other => out.push(other.as_os_str()),
        }
    }
    out
}

fn canonicalize_with_suffix(start: &Path) -> Option<PathBuf> {
    let mut suffix: Vec<std::ffi::OsString> = Vec::new();
    let mut probe = start;
    loop {
        if let Ok(canon) = fs::canonicalize(probe) {
            let mut resolved = canon;
            for part in suffix.into_iter().rev() {
                resolved.push(part);
            }
            return Some(resolved);
        }
        match (probe.parent(), probe.file_name()) {
            (Some(parent), Some(name)) if parent != probe => {
                suffix.push(name.to_os_string());
                probe = parent;
            }
            _ => return None,
        }
    }
}

fn resolve_path_id(path: &Path) -> io::Result<PathId> {
    if let Ok(meta) = fs::metadata(path) {
        #[cfg(unix)]
        {
            use std::os::unix::fs::MetadataExt;
            return Ok(PathId::Inode(meta.dev(), meta.ino()));
        }
        #[cfg(not(unix))]
        {
            let _ = meta;
            if let Ok(canon) = fs::canonicalize(path) {
                return Ok(PathId::Normalized(canon));
            }
        }
    }

    let mut cur = if path.is_absolute() {
        path.to_path_buf()
    } else {
        std::env::current_dir()?.join(path)
    };

    for _ in 0..16 {
        match fs::symlink_metadata(&cur) {
            Ok(meta) if meta.file_type().is_symlink() => {
                if let Ok(target) = fs::read_link(&cur) {
                    cur = if target.is_absolute() {
                        target
                    } else {
                        cur.parent().unwrap_or_else(|| Path::new("/")).join(target)
                    };
                    if let Ok(m) = fs::metadata(&cur) {
                        #[cfg(unix)]
                        {
                            use std::os::unix::fs::MetadataExt;
                            return Ok(PathId::Inode(m.dev(), m.ino()));
                        }
                        #[cfg(not(unix))]
                        {
                            let _ = m;
                            if let Ok(canon) = fs::canonicalize(&cur) {
                                return Ok(PathId::Normalized(canon));
                            }
                        }
                    }
                    continue;
                }
                break;
            }
            _ => break,
        }
    }

    if let Some(resolved) = canonicalize_with_suffix(&cur) {
        return Ok(PathId::Normalized(resolved));
    }
    let cleaned = normalize_lexical(&cur);
    if let Some(resolved) = canonicalize_with_suffix(&cleaned) {
        return Ok(PathId::Normalized(resolved));
    }
    Ok(PathId::Normalized(cleaned))
}

/// Rejects overlapping output paths and output paths that alias any input path.
pub fn validate_io_paths(inputs: &[&Path], outputs: &[&Path]) -> io::Result<()> {
    let mut out_ids: Vec<(&Path, PathId)> = Vec::with_capacity(outputs.len());
    for &out in outputs {
        if is_dev_null(out) {
            continue;
        }
        let id = resolve_path_id(out)?;
        for &(prev_path, ref prev_id) in &out_ids {
            if *prev_id == id {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!(
                        "overlapping output paths: '{}' and '{}' resolve to the same file",
                        prev_path.display(),
                        out.display()
                    ),
                ));
            }
        }
        out_ids.push((out, id));
    }

    for &inp in inputs {
        if is_dev_null(inp) {
            continue;
        }
        let in_id = resolve_path_id(inp)?;
        for &(out_path, ref out_id) in &out_ids {
            if *out_id == in_id {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!(
                        "output path '{}' aliases input path '{}'",
                        out_path.display(),
                        inp.display()
                    ),
                ));
            }
        }
    }
    Ok(())
}

/// Creates a buffered writer for a plain-text output file.
pub fn open_writer<P: AsRef<Path>>(path: P) -> io::Result<BufWriter<File>> {
    let f = File::create(path)?;
    Ok(BufWriter::with_capacity(128 * 1024, f))
}
