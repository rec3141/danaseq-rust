use std::cmp::{Ordering, Reverse};
use std::collections::BinaryHeap;
use std::fs::{self, File};
use std::io::{self, BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};
use std::thread;

use crate::bai::build_bai;
use crate::bam::{strnum_cmp, BamHeader, BamRecordRef};
use crate::bgzf::{BgzfReader, BgzfWriter};
use crate::parse_mem_bytes;
use crate::sam::{format_sam_record, AlignmentReader};

#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub enum SortMode {
    Coordinate,
    QueryNameNatural,
    QueryNameAscii,
}

#[derive(Clone, Debug)]
pub struct SortConfig {
    pub input: Option<String>,
    pub output: Option<String>,
    pub temp_prefix: Option<String>,
    pub mode: SortMode,
    pub mem_bytes: usize,
    pub threads: usize,
    pub compress_level: i32,
    pub sam_out: bool,
    pub write_index: bool,
}

impl Default for SortConfig {
    fn default() -> Self {
        Self {
            input: None,
            output: None,
            temp_prefix: None,
            mode: SortMode::Coordinate,
            mem_bytes: 768 * 1024 * 1024,
            threads: 1,
            compress_level: 6,
            sam_out: false,
            write_index: false,
        }
    }
}

pub fn parse_sort_args(args: &[String]) -> io::Result<SortConfig> {
    let mut cfg = SortConfig::default();
    let mut i = 0;
    while i < args.len() {
        let arg = args[i].as_str();
        match arg {
            "-n" => cfg.mode = SortMode::QueryNameNatural,
            "-N" => cfg.mode = SortMode::QueryNameAscii,
            "-u" => cfg.compress_level = 0,
            "--write-index" => cfg.write_index = true,
            "--no-PG" => {}
            "-l" => {
                i += 1;
                cfg.compress_level = args
                    .get(i)
                    .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-l requires arg"))?
                    .parse()
                    .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "invalid -l"))?;
            }
            "-m" => {
                i += 1;
                let s = args
                    .get(i)
                    .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-m requires arg"))?;
                cfg.mem_bytes = parse_mem_bytes(s)?.max(1024 * 1024);
            }
            "-o" => {
                i += 1;
                cfg.output = Some(
                    args.get(i)
                        .ok_or_else(|| {
                            io::Error::new(io::ErrorKind::InvalidInput, "-o requires arg")
                        })?
                        .clone(),
                );
            }
            "-T" => {
                i += 1;
                cfg.temp_prefix = Some(
                    args.get(i)
                        .ok_or_else(|| {
                            io::Error::new(io::ErrorKind::InvalidInput, "-T requires arg")
                        })?
                        .clone(),
                );
            }
            "-O" | "--output-fmt" => {
                i += 1;
                let fmt = args
                    .get(i)
                    .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-O requires arg"))?
                    .to_ascii_uppercase();
                if fmt.starts_with("SAM") {
                    cfg.sam_out = true;
                } else if fmt.starts_with("BAM") {
                    cfg.sam_out = false;
                } else {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!("unsupported sort output format '{}'", fmt),
                    ));
                }
            }
            "-@" | "--threads" => {
                i += 1;
                let t: usize = args
                    .get(i)
                    .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-@ requires arg"))?
                    .parse()
                    .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "invalid -@"))?;
                cfg.threads = t.saturating_add(1);
            }
            s if s.starts_with("-@") => {
                cfg.threads = s[2..]
                    .parse::<usize>()
                    .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "invalid -@"))?
                    .saturating_add(1);
            }
            s if s.starts_with("-m") => {
                cfg.mem_bytes = parse_mem_bytes(&s[2..])?.max(1024 * 1024);
            }
            s if s.starts_with("-l") => {
                cfg.compress_level = s[2..]
                    .parse()
                    .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "invalid -l"))?;
            }
            s if s.starts_with("-o") => {
                cfg.output = Some(s[2..].to_string());
            }
            s if s.starts_with("-T") => {
                cfg.temp_prefix = Some(s[2..].to_string());
            }
            s if s.starts_with('-') && s.len() > 1 => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("unrecognized sort option '{}'", s),
                ));
            }
            _ => {
                cfg.input = Some(arg.to_string());
            }
        }
        i += 1;
    }
    Ok(cfg)
}

/// Compact 16-byte sort key entry. Because records are appended monotonically to `arena`,
/// `off` strictly preserves original input order within each chunk for stable tie-breaking.
#[derive(Copy, Clone)]
struct SortEntry {
    coord_key: u64,
    off: u32,
    len: u32,
}

#[inline]
fn compare_entries(mode: SortMode, arena: &[u8], a: &SortEntry, b: &SortEntry) -> Ordering {
    let ord = match mode {
        SortMode::Coordinate => a.coord_key.cmp(&b.coord_key),
        SortMode::QueryNameNatural => {
            let ra = BamRecordRef(&arena[a.off as usize..(a.off + a.len) as usize]);
            let rb = BamRecordRef(&arena[b.off as usize..(b.off + b.len) as usize]);
            strnum_cmp(ra.qname_bytes(), rb.qname_bytes())
                .then_with(|| (ra.flag() & 0xc0).cmp(&(rb.flag() & 0xc0)))
        }
        SortMode::QueryNameAscii => {
            let ra = BamRecordRef(&arena[a.off as usize..(a.off + a.len) as usize]);
            let rb = BamRecordRef(&arena[b.off as usize..(b.off + b.len) as usize]);
            ra.qname_bytes()
                .cmp(rb.qname_bytes())
                .then_with(|| (ra.flag() & 0xc0).cmp(&(rb.flag() & 0xc0)))
        }
    };
    ord.then_with(|| a.off.cmp(&b.off))
}

#[inline]
fn compare_raw_records(
    mode: SortMode,
    a: &[u8],
    a_run: usize,
    b: &[u8],
    b_run: usize,
) -> Ordering {
    let ra = BamRecordRef(a);
    let rb = BamRecordRef(b);
    let ord = match mode {
        SortMode::Coordinate => ra.coord_sort_key().cmp(&rb.coord_sort_key()),
        SortMode::QueryNameNatural => strnum_cmp(ra.qname_bytes(), rb.qname_bytes())
            .then_with(|| (ra.flag() & 0xc0).cmp(&(rb.flag() & 0xc0))),
        SortMode::QueryNameAscii => ra
            .qname_bytes()
            .cmp(rb.qname_bytes())
            .then_with(|| (ra.flag() & 0xc0).cmp(&(rb.flag() & 0xc0))),
    };
    ord.then_with(|| a_run.cmp(&b_run))
}

#[inline]
fn sort_slice(part: &mut [SortEntry], arena: &[u8], mode: SortMode) {
    match mode {
        SortMode::Coordinate => part.sort_unstable_by_key(|e| (e.coord_key, e.off)),
        SortMode::QueryNameNatural | SortMode::QueryNameAscii => {
            part.sort_unstable_by(|a, b| compare_entries(mode, arena, a, b));
        }
    }
}

/// Sorts `entries` in parallel across `threads` slices and returns the sorted slice boundaries.
fn parallel_sort_slices(
    entries: &mut [SortEntry],
    arena: &[u8],
    mode: SortMode,
    threads: usize,
) -> Vec<(usize, usize)> {
    let n = entries.len();
    if n == 0 {
        return Vec::new();
    }
    let n_parts = if threads <= 1 || n < 4096 {
        1
    } else {
        threads.min(n / 2048).max(1)
    };
    if n_parts == 1 {
        sort_slice(entries, arena, mode);
        return vec![(0, n)];
    }

    let chunk_size = (n + n_parts - 1) / n_parts;
    let mut bounds = Vec::with_capacity(n_parts);
    thread::scope(|s| {
        let mut rest = entries;
        let mut start = 0;
        let mut first_part: Option<&mut [SortEntry]> = None;
        while !rest.is_empty() {
            let take = chunk_size.min(rest.len());
            let (part, tail) = rest.split_at_mut(take);
            bounds.push((start, start + take));
            start += take;
            rest = tail;
            if first_part.is_none() {
                first_part = Some(part);
            } else {
                s.spawn(move || {
                    sort_slice(part, arena, mode);
                });
            }
        }
        if let Some(part0) = first_part {
            sort_slice(part0, arena, mode);
        }
    });
    bounds
}

/// Streams the k-way merge of already-sorted `entries` sub-slices into `emit`.
fn merge_sorted_slices<F>(
    entries: &[SortEntry],
    bounds: &[(usize, usize)],
    arena: &[u8],
    mode: SortMode,
    mut emit: F,
) -> io::Result<()>
where
    F: FnMut(&[u8]) -> io::Result<()>,
{
    if bounds.len() == 1 {
        let (s, e) = bounds[0];
        for ent in &entries[s..e] {
            let slice = &arena[ent.off as usize..(ent.off + ent.len) as usize];
            emit(slice)?;
        }
        return Ok(());
    }

    if bounds.len() == 2 {
        let (mut i, i_end) = bounds[0];
        let (mut j, j_end) = bounds[1];
        if mode == SortMode::Coordinate {
            while i < i_end && j < j_end {
                let ei = &entries[i];
                let ej = &entries[j];
                if (ei.coord_key, ei.off) <= (ej.coord_key, ej.off) {
                    emit(&arena[ei.off as usize..(ei.off + ei.len) as usize])?;
                    i += 1;
                } else {
                    emit(&arena[ej.off as usize..(ej.off + ej.len) as usize])?;
                    j += 1;
                }
            }
        } else {
            while i < i_end && j < j_end {
                if compare_entries(mode, arena, &entries[i], &entries[j]) != Ordering::Greater {
                    let ent = &entries[i];
                    emit(&arena[ent.off as usize..(ent.off + ent.len) as usize])?;
                    i += 1;
                } else {
                    let ent = &entries[j];
                    emit(&arena[ent.off as usize..(ent.off + ent.len) as usize])?;
                    j += 1;
                }
            }
        }
        while i < i_end {
            let ent = &entries[i];
            emit(&arena[ent.off as usize..(ent.off + ent.len) as usize])?;
            i += 1;
        }
        while j < j_end {
            let ent = &entries[j];
            emit(&arena[ent.off as usize..(ent.off + ent.len) as usize])?;
            j += 1;
        }
        return Ok(());
    }

    // General k-way merge over sorted slices.
    let mut cursors: Vec<(usize, usize)> = bounds.to_vec();
    loop {
        let mut best_k: Option<usize> = None;
        for (k, &(cur, end)) in cursors.iter().enumerate() {
            if cur >= end {
                continue;
            }
            match best_k {
                None => best_k = Some(k),
                Some(bk) => {
                    let is_less = if mode == SortMode::Coordinate {
                        let ea = &entries[cur];
                        let eb = &entries[cursors[bk].0];
                        (ea.coord_key, ea.off) < (eb.coord_key, eb.off)
                    } else {
                        compare_entries(mode, arena, &entries[cur], &entries[cursors[bk].0])
                            == Ordering::Less
                    };
                    if is_less {
                        best_k = Some(k);
                    }
                }
            }
        }
        let Some(k) = best_k else {
            break;
        };
        let ent = &entries[cursors[k].0];
        cursors[k].0 += 1;
        emit(&arena[ent.off as usize..(ent.off + ent.len) as usize])?;
    }
    Ok(())
}

struct TempRunGuard {
    paths: Vec<PathBuf>,
}

impl Drop for TempRunGuard {
    fn drop(&mut self) {
        for p in &self.paths {
            let _ = fs::remove_file(p);
        }
    }
}

fn spill_chunk_to_temp(
    entries: &mut [SortEntry],
    arena: &[u8],
    mode: SortMode,
    threads: usize,
    temp_path: &Path,
) -> io::Result<()> {
    let bounds = parallel_sort_slices(entries, arena, mode, threads);
    let f = File::create(temp_path)?;
    let mut w = BufWriter::with_capacity(512 * 1024, f);
    merge_sorted_slices(entries, &bounds, arena, mode, |raw| {
        w.write_all(&(raw.len() as u32).to_le_bytes())?;
        w.write_all(raw)?;
        Ok(())
    })?;
    w.flush()
}

struct RunReader {
    reader: BufReader<File>,
}

impl RunReader {
    fn open(path: &Path) -> io::Result<Self> {
        let f = File::open(path)?;
        Ok(Self {
            reader: BufReader::with_capacity(256 * 1024, f),
        })
    }

    fn next_record(&mut self, buf: &mut Vec<u8>) -> io::Result<bool> {
        let mut hdr = [0u8; 4];
        let mut n = 0;
        while n < 4 {
            let k = self.reader.read(&mut hdr[n..])?;
            if k == 0 {
                if n == 0 {
                    return Ok(false);
                }
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "truncated sort temp run",
                ));
            }
            n += k;
        }
        let len = u32::from_le_bytes(hdr) as usize;
        buf.resize(len, 0);
        self.reader.read_exact(buf)?;
        Ok(true)
    }
}

struct HeapItem {
    mode: SortMode,
    run_idx: usize,
    raw: Vec<u8>,
}

impl PartialEq for HeapItem {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}
impl Eq for HeapItem {}
impl PartialOrd for HeapItem {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for HeapItem {
    fn cmp(&self, other: &Self) -> Ordering {
        compare_raw_records(self.mode, &self.raw, self.run_idx, &other.raw, other.run_idx)
    }
}

enum SortHeader {
    Parsed(BamHeader),
    RawBam(Vec<u8>),
}

enum SortOutput {
    Bam(BgzfWriter),
    Sam {
        writer: BufWriter<Box<dyn Write>>,
        header: BamHeader,
        line_buf: Vec<u8>,
    },
}

impl SortOutput {
    fn open(cfg: &SortConfig, header: SortHeader) -> io::Result<Self> {
        let raw_w: Box<dyn Write + Send> = match cfg.output.as_deref() {
            None | Some("-") => Box::new(io::stdout()),
            Some(p) => Box::new(File::create(p)?),
        };
        if cfg.sam_out {
            let hdr = match header {
                SortHeader::Parsed(h) => h,
                SortHeader::RawBam(_) => unreachable!("SAM output always parses BamHeader"),
            };
            let mut bw = BufWriter::with_capacity(256 * 1024, raw_w as Box<dyn Write>);
            hdr.write_sam(&mut bw)?;
            Ok(Self::Sam {
                writer: bw,
                header: hdr,
                line_buf: Vec::with_capacity(4096),
            })
        } else {
            let mut bw = BgzfWriter::new(raw_w, cfg.compress_level, cfg.threads)?;
            match header {
                SortHeader::Parsed(h) => h.write_bam(&mut bw)?,
                SortHeader::RawBam(bytes) => bw.write_all(&bytes)?,
            }
            Ok(Self::Bam(bw))
        }
    }

    #[inline]
    fn write_raw(&mut self, raw: &[u8]) -> io::Result<()> {
        match self {
            SortOutput::Bam(bw) => bw.write_bam_record(raw),
            SortOutput::Sam {
                writer,
                header,
                line_buf,
            } => {
                format_sam_record(BamRecordRef(raw), header, line_buf);
                writer.write_all(line_buf)
            }
        }
    }

    fn finish(self) -> io::Result<()> {
        match self {
            SortOutput::Bam(bw) => bw.finish(),
            SortOutput::Sam { mut writer, .. } => writer.flush(),
        }
    }
}

pub fn run_sort(cfg: &SortConfig) -> io::Result<()> {
    let so_str = match cfg.mode {
        SortMode::Coordinate => "coordinate",
        SortMode::QueryNameNatural | SortMode::QueryNameAscii => "queryname",
    };

    // Cap single chunk arena at 1.5 GiB so u32 arena offsets never overflow.
    let chunk_budget = cfg.mem_bytes.min(1536 * 1024 * 1024);
    let temp_base = match &cfg.temp_prefix {
        Some(p) => p.clone(),
        None => {
            let pid = std::process::id();
            match &cfg.output {
                Some(out_p) if out_p != "-" => format!("{}.tmp.{}", out_p, pid),
                _ => format!("/tmp/samtools_rs_sort_{}", pid),
            }
        }
    };

    let mut arena: Vec<u8> = Vec::with_capacity(chunk_budget.min(64 * 1024 * 1024));
    let mut entries: Vec<SortEntry> = Vec::with_capacity(131_072);
    let mut temp_guard = TempRunGuard { paths: Vec::new() };

    let mut push_record = |raw: &[u8]| -> io::Result<()> {
        let projected =
            arena.len() + raw.len() + (entries.len() + 1) * std::mem::size_of::<SortEntry>();
        if !entries.is_empty() && projected > chunk_budget {
            let run_path =
                PathBuf::from(format!("{}.{:04}.run", temp_base, temp_guard.paths.len()));
            spill_chunk_to_temp(&mut entries, &arena, cfg.mode, cfg.threads, &run_path)?;
            temp_guard.paths.push(run_path);
            arena.clear();
            entries.clear();
        }
        let off = arena.len() as u32;
        let len = raw.len() as u32;
        arena.extend_from_slice(raw);
        let coord_key = if cfg.mode == SortMode::Coordinate {
            BamRecordRef(raw).coord_sort_key()
        } else {
            0
        };
        entries.push(SortEntry {
            coord_key,
            off,
            len,
        });
        Ok(())
    };

    // Fast path for BGZF BAM -> BAM sort: preserve binary target dictionary verbatim without
    // allocating per-contig String tables.
    let mut raw_fast_header: Option<Vec<u8>> = None;
    if !cfg.sam_out {
        if let Some(in_path) = cfg.input.as_deref() {
            if in_path != "-" {
                let mut f = File::open(in_path)?;
                let mut magic = [0u8; 2];
                if f.read(&mut magic)? == 2 && magic == [0x1f, 0x8b] {
                    f.seek(SeekFrom::Start(0))?;
                    let mut bgzf = BgzfReader::new(f, cfg.threads)?;
                    let raw_hdr = BamHeader::read_raw_bgzf_header(&mut bgzf)?;
                    raw_fast_header = Some(BamHeader::rewrite_raw_sort_order(&raw_hdr, so_str)?);
                    let mut scratch = Vec::with_capacity(4096);
                    while let Some(raw) = bgzf.next_bam_record_raw(&mut scratch)? {
                        if raw.len() < 32 {
                            return Err(io::Error::new(
                                io::ErrorKind::InvalidData,
                                "BAM record shorter than 32-byte core header",
                            ));
                        }
                        push_record(raw)?;
                    }
                }
            }
        }
    }

    let sort_header = if let Some(rh) = raw_fast_header {
        SortHeader::RawBam(rh)
    } else {
        let mut reader = AlignmentReader::open(cfg.input.as_deref(), cfg.threads, None)?;
        let mut header =
            std::mem::replace(&mut reader.header, BamHeader::new(Vec::new(), Vec::new()));
        header.set_sort_order(so_str);
        while let Some(rec) = reader.next_record()? {
            push_record(rec.as_bytes())?;
        }
        SortHeader::Parsed(header)
    };

    let mut out = SortOutput::open(cfg, sort_header)?;

    if temp_guard.paths.is_empty() {
        // Fast in-memory path: parallel slice sort + streaming merge directly into parallel BGZF writer.
        let bounds = parallel_sort_slices(&mut entries, &arena, cfg.mode, cfg.threads);
        merge_sorted_slices(&entries, &bounds, &arena, cfg.mode, |raw| out.write_raw(raw))?;
    } else {
        if !entries.is_empty() {
            let run_path =
                PathBuf::from(format!("{}.{:04}.run", temp_base, temp_guard.paths.len()));
            spill_chunk_to_temp(&mut entries, &arena, cfg.mode, cfg.threads, &run_path)?;
            temp_guard.paths.push(run_path);
        }
        arena.clear();
        arena.shrink_to_fit();
        entries.clear();
        entries.shrink_to_fit();

        let mut runs: Vec<RunReader> = Vec::with_capacity(temp_guard.paths.len());
        let mut heap: BinaryHeap<Reverse<HeapItem>> =
            BinaryHeap::with_capacity(temp_guard.paths.len());
        for (idx, p) in temp_guard.paths.iter().enumerate() {
            let mut rr = RunReader::open(p)?;
            let mut buf = Vec::with_capacity(512);
            if rr.next_record(&mut buf)? {
                heap.push(Reverse(HeapItem {
                    mode: cfg.mode,
                    run_idx: idx,
                    raw: buf,
                }));
            }
            runs.push(rr);
        }

        while let Some(Reverse(mut item)) = heap.pop() {
            out.write_raw(&item.raw)?;
            if runs[item.run_idx].next_record(&mut item.raw)? {
                heap.push(Reverse(item));
            }
        }
    }

    out.finish()?;
    drop(temp_guard);

    if cfg.write_index && cfg.mode == SortMode::Coordinate && !cfg.sam_out {
        if let Some(out_p) = cfg.output.as_deref() {
            if out_p != "-" {
                let bai_p = PathBuf::from(format!("{}.bai", out_p));
                build_bai(Path::new(out_p), &bai_p, cfg.threads)?;
            }
        }
    }

    Ok(())
}
