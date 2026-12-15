use std::collections::BTreeMap;
use std::fs::File;
use std::io::{self, BufReader, BufWriter, Read, Write};
use std::path::Path;

use crate::bam::{reg2bin, BamHeader, BamRecordRef, BAM_FUNMAP};
use crate::bgzf::BgzfReader;

pub const BAI_MAGIC: &[u8; 4] = b"BAI\x01";
pub const BAI_PSEUDO_BIN: u32 = 37450;
/// Maximum 0-based exclusive reference coordinate representable in BAI v1 (`2^29`).
pub const BAI_MAX_COORD: i32 = 1 << 29;

/// Returns all BAI bins overlapping the 0-based half-open interval `[beg, end)`.
/// Matches `reg2bins` from SAMv1 Section 5.3, clamped to the BAI v1 coordinate limit.
pub fn reg2bins(beg: i32, end: i32) -> Vec<u32> {
    if beg >= BAI_MAX_COORD || end <= 0 || end <= beg {
        return Vec::new();
    }
    let beg = beg.max(0);
    let end = (end.min(BAI_MAX_COORD) - 1).max(beg);
    let mut list = Vec::with_capacity(64);
    list.push(0);
    for k in (1 + (beg >> 26))..=(1 + (end >> 26)) {
        list.push(k as u32);
    }
    for k in (9 + (beg >> 23))..=(9 + (end >> 23)) {
        list.push(k as u32);
    }
    for k in (73 + (beg >> 20))..=(73 + (end >> 20)) {
        list.push(k as u32);
    }
    for k in (585 + (beg >> 17))..=(585 + (end >> 17)) {
        list.push(k as u32);
    }
    for k in (4681 + (beg >> 14))..=(4681 + (end >> 14)) {
        list.push(k as u32);
    }
    list
}

/// Per-reference state accumulated while streaming a coordinate-sorted BAM to build a BAI file.
struct ActiveRefState {
    bins: BTreeMap<u32, Vec<(u64, u64)>>,
    linear: Vec<u64>,
    ref_beg: u64,
    ref_end: u64,
    n_mapped: u64,
    n_unmapped: u64,
    last_bin: u32,
    active_chunk: Option<(u64, u64)>,
}

impl ActiveRefState {
    fn new() -> Self {
        Self {
            bins: BTreeMap::new(),
            linear: Vec::new(),
            ref_beg: 0,
            ref_end: 0,
            n_mapped: 0,
            n_unmapped: 0,
            last_bin: u32::MAX,
            active_chunk: None,
        }
    }

    fn reset(&mut self) {
        self.bins.clear();
        self.linear.clear();
        self.ref_beg = 0;
        self.ref_end = 0;
        self.n_mapped = 0;
        self.n_unmapped = 0;
        self.last_bin = u32::MAX;
        self.active_chunk = None;
    }

    #[inline]
    fn has_reads(&self) -> bool {
        self.n_mapped > 0 || self.n_unmapped > 0
    }

    #[inline]
    fn commit_active_chunk(&mut self) {
        if let Some((cbeg, cend)) = self.active_chunk.take() {
            let chunks = self.bins.entry(self.last_bin).or_default();
            if let Some(last) = chunks.last_mut() {
                if last.1 == cbeg || (last.1 >> 16) == (cbeg >> 16) {
                    last.1 = cend;
                    return;
                }
            }
            chunks.push((cbeg, cend));
        }
    }

    #[inline]
    fn push_record(
        &mut self,
        start_voff: u64,
        end_voff: u64,
        pos: i32,
        end: i32,
        is_unmapped: bool,
    ) {
        if !self.has_reads() {
            self.ref_beg = start_voff;
        }
        self.ref_end = end_voff;
        if is_unmapped {
            self.n_unmapped += 1;
        } else {
            self.n_mapped += 1;
        }

        let bin = reg2bin(pos, end) as u32;
        if bin == self.last_bin {
            if let Some(ref mut ch) = self.active_chunk {
                ch.1 = end_voff;
            } else {
                self.active_chunk = Some((start_voff, end_voff));
            }
        } else {
            self.commit_active_chunk();
            self.last_bin = bin;
            self.active_chunk = Some((start_voff, end_voff));
        }

        if pos >= 0 {
            let beg_i = (pos >> 14) as usize;
            let end_i = ((end - 1).max(pos) >> 14) as usize;
            if beg_i == end_i {
                if beg_i < self.linear.len() {
                    if self.linear[beg_i] == 0 {
                        self.linear[beg_i] = start_voff;
                    }
                } else {
                    self.linear.resize(beg_i + 1, 0);
                    self.linear[beg_i] = start_voff;
                }
            } else {
                if self.linear.len() <= end_i {
                    self.linear.resize(end_i + 1, 0);
                }
                for slot in &mut self.linear[beg_i..=end_i] {
                    if *slot == 0 {
                        *slot = start_voff;
                    }
                }
            }
        }
    }

    fn write_to<W: Write>(&mut self, w: &mut W) -> io::Result<()> {
        if !self.has_reads() {
            w.write_all(&[0u8; 8])?;
            return Ok(());
        }
        self.commit_active_chunk();

        // Fill empty linear index gaps from previous non-zero interval (matching htslib fill_missing).
        let mut last_off = 0u64;
        for slot in &mut self.linear {
            if *slot == 0 {
                *slot = last_off;
            } else {
                last_off = *slot;
            }
        }

        let n_bin = (self.bins.len() + 1) as i32; // normal bins + pseudo-bin 37450
        w.write_all(&n_bin.to_le_bytes())?;
        for (&bin, chunks) in &self.bins {
            w.write_all(&bin.to_le_bytes())?;
            w.write_all(&(chunks.len() as i32).to_le_bytes())?;
            for &(cbeg, cend) in chunks {
                w.write_all(&cbeg.to_le_bytes())?;
                w.write_all(&cend.to_le_bytes())?;
            }
        }

        // Pseudo-bin 37450 metadata: chunk 0 = (ref_beg, ref_end), chunk 1 = (n_mapped, n_unmapped).
        w.write_all(&BAI_PSEUDO_BIN.to_le_bytes())?;
        w.write_all(&2i32.to_le_bytes())?;
        w.write_all(&self.ref_beg.to_le_bytes())?;
        w.write_all(&self.ref_end.to_le_bytes())?;
        w.write_all(&self.n_mapped.to_le_bytes())?;
        w.write_all(&self.n_unmapped.to_le_bytes())?;

        w.write_all(&(self.linear.len() as i32).to_le_bytes())?;
        for &ioff in &self.linear {
            w.write_all(&ioff.to_le_bytes())?;
        }
        Ok(())
    }
}

#[inline]
fn write_empty_refs<W: Write>(w: &mut W, count: usize) -> io::Result<()> {
    static ZEROS: [u8; 4096] = [0u8; 4096];
    let mut rem_bytes = count * 8;
    while rem_bytes > 0 {
        let take = rem_bytes.min(ZEROS.len());
        w.write_all(&ZEROS[..take])?;
        rem_bytes -= take;
    }
    Ok(())
}

fn temp_bai_path(bai_path: &Path) -> std::path::PathBuf {
    use std::sync::atomic::{AtomicU64, Ordering};
    static COUNTER: AtomicU64 = AtomicU64::new(0);
    let seq = COUNTER.fetch_add(1, Ordering::Relaxed);
    let mut os = bai_path.as_os_str().to_os_string();
    os.push(format!(".tmp.{}.{}", std::process::id(), seq));
    std::path::PathBuf::from(os)
}

/// Builds a BAI v1 index from a coordinate-sorted BGZF BAM file, publishing atomically to `bai_path`.
pub fn build_bai(bam_path: &Path, bai_path: &Path, threads: usize) -> io::Result<()> {
    let tmp_path = temp_bai_path(bai_path);
    match build_bai_to_file(bam_path, &tmp_path, threads) {
        Ok(()) => {
            if let Err(e) = std::fs::rename(&tmp_path, bai_path) {
                let _ = std::fs::remove_file(&tmp_path);
                return Err(e);
            }
            Ok(())
        }
        Err(e) => {
            let _ = std::fs::remove_file(&tmp_path);
            Err(e)
        }
    }
}

fn build_bai_to_file(bam_path: &Path, bai_path: &Path, threads: usize) -> io::Result<()> {
    let bam_file = File::open(bam_path)?;
    let mut bgzf = BgzfReader::new(bam_file, threads)?;
    let n_ref = BamHeader::skip_bgzf_header_and_count_targets(&mut bgzf)?;

    let out_file = File::create(bai_path)?;
    let mut w = BufWriter::with_capacity(256 * 1024, out_file);
    w.write_all(BAI_MAGIC)?;
    w.write_all(&(n_ref as i32).to_le_bytes())?;

    let mut cur_state = ActiveRefState::new();
    let mut cur_tid: Option<usize> = None;
    let mut flushed_up_to: usize = 0; // next ref index to write
    let mut last_pos: i32 = -1;
    let mut seen_unplaced = false;
    let mut n_no_coor: u64 = 0;
    let mut scratch = Vec::with_capacity(4096);

    while let Some((start_voff, end_voff, raw)) = bgzf.next_bam_record(&mut scratch)? {
        let rec = BamRecordRef::new(raw)?;
        let tid = rec.ref_id();
        if tid < 0 {
            seen_unplaced = true;
            n_no_coor += 1;
            continue;
        }
        if seen_unplaced {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "BAM is not coordinate-sorted: placed alignment appears after unplaced reads",
            ));
        }
        let tid_u = tid as usize;
        if tid_u >= n_ref {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("BAM record refID {} exceeds header target count {}", tid, n_ref),
            ));
        }

        let pos = rec.pos();
        match cur_tid {
            None => {
                if flushed_up_to < tid_u {
                    write_empty_refs(&mut w, tid_u - flushed_up_to)?;
                    flushed_up_to = tid_u;
                }
                cur_tid = Some(tid_u);
                last_pos = pos;
            }
            Some(prev_tid) if tid_u == prev_tid => {
                if pos < last_pos {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "BAM is not coordinate-sorted on refID {}: pos {} < {}",
                            tid_u, pos, last_pos
                        ),
                    ));
                }
                last_pos = pos;
            }
            Some(prev_tid) if tid_u > prev_tid => {
                cur_state.write_to(&mut w)?;
                cur_state.reset();
                flushed_up_to = prev_tid + 1;
                if flushed_up_to < tid_u {
                    write_empty_refs(&mut w, tid_u - flushed_up_to)?;
                    flushed_up_to = tid_u;
                }
                cur_tid = Some(tid_u);
                last_pos = pos;
            }
            Some(prev_tid) => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "BAM is not coordinate-sorted: refID {} follows refID {}",
                        tid_u, prev_tid
                    ),
                ));
            }
        }

        let is_unmapped = (rec.flag() & BAM_FUNMAP) != 0;
        let end = rec.end_pos();
        if pos >= BAI_MAX_COORD || end > BAI_MAX_COORD || (pos >= 0 && end <= pos) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "alignment interval [{}, {}) on refID {} exceeds BAI v1 coordinate limit {}",
                    pos, end, tid_u, BAI_MAX_COORD
                ),
            ));
        }
        cur_state.push_record(start_voff, end_voff, pos, end, is_unmapped);
    }

    if let Some(prev_tid) = cur_tid {
        cur_state.write_to(&mut w)?;
        flushed_up_to = prev_tid + 1;
    }
    if flushed_up_to < n_ref {
        write_empty_refs(&mut w, n_ref - flushed_up_to)?;
    }

    w.write_all(&n_no_coor.to_le_bytes())?;
    w.flush()?;
    Ok(())
}

/// Loaded per-reference BAI v1 index data.
#[derive(Clone, Debug, Default)]
pub struct BaiRef {
    pub bins: BTreeMap<u32, Vec<(u64, u64)>>,
    pub linear: Vec<u64>,
    pub ref_beg: u64,
    pub ref_end: u64,
    pub n_mapped: u64,
    pub n_unmapped: u64,
}

/// Loaded BAI v1 index supporting region chunk lookup and idxstats queries.
#[derive(Clone, Debug)]
pub struct BaiIndex {
    pub refs: Vec<BaiRef>,
    pub n_no_coor: Option<u64>,
}

impl BaiIndex {
    pub fn read_from_path(path: &Path) -> io::Result<Self> {
        let f = File::open(path)?;
        let mut r = BufReader::with_capacity(256 * 1024, f);
        Self::read_from(&mut r)
    }

    pub fn read_from<R: Read>(r: &mut R) -> io::Result<Self> {
        let mut magic = [0u8; 4];
        r.read_exact(&mut magic)?;
        if &magic != BAI_MAGIC {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid BAI magic (expected BAI\\x01)",
            ));
        }
        let mut b4 = [0u8; 4];
        let mut b8 = [0u8; 8];
        r.read_exact(&mut b4)?;
        let n_ref = i32::from_le_bytes(b4) as usize;
        let mut refs = Vec::with_capacity(n_ref);

        for _ in 0..n_ref {
            let mut rf = BaiRef::default();
            r.read_exact(&mut b4)?;
            let n_bin = i32::from_le_bytes(b4) as usize;
            for _ in 0..n_bin {
                r.read_exact(&mut b4)?;
                let bin = u32::from_le_bytes(b4);
                r.read_exact(&mut b4)?;
                let n_chunk = i32::from_le_bytes(b4) as usize;
                let mut chunks = Vec::with_capacity(n_chunk);
                for _ in 0..n_chunk {
                    r.read_exact(&mut b8)?;
                    let cbeg = u64::from_le_bytes(b8);
                    r.read_exact(&mut b8)?;
                    let cend = u64::from_le_bytes(b8);
                    chunks.push((cbeg, cend));
                }
                if bin == BAI_PSEUDO_BIN && chunks.len() >= 2 {
                    rf.ref_beg = chunks[0].0;
                    rf.ref_end = chunks[0].1;
                    rf.n_mapped = chunks[1].0;
                    rf.n_unmapped = chunks[1].1;
                } else {
                    rf.bins.insert(bin, chunks);
                }
            }
            r.read_exact(&mut b4)?;
            let n_intv = i32::from_le_bytes(b4) as usize;
            rf.linear = Vec::with_capacity(n_intv);
            for _ in 0..n_intv {
                r.read_exact(&mut b8)?;
                rf.linear.push(u64::from_le_bytes(b8));
            }
            refs.push(rf);
        }

        let n_no_coor = match r.read_exact(&mut b8) {
            Ok(()) => Some(u64::from_le_bytes(b8)),
            Err(e) if e.kind() == io::ErrorKind::UnexpectedEof => None,
            Err(e) => return Err(e),
        };

        Ok(Self { refs, n_no_coor })
    }

    /// Computes merged virtual-offset chunks `(beg_voff, end_voff)` covering `[beg, end)` (0-based half-open) on `tid`.
    pub fn query_chunks(&self, tid: usize, beg: i32, end: i32) -> Vec<(u64, u64)> {
        let Some(rf) = self.refs.get(tid) else {
            return Vec::new();
        };
        if rf.bins.is_empty() {
            return Vec::new();
        }
        let min_off = {
            let idx = (beg.max(0) >> 14) as usize;
            if idx < rf.linear.len() {
                rf.linear[idx]
            } else {
                0
            }
        };

        let cand_bins = reg2bins(beg, end);
        let mut chunks: Vec<(u64, u64)> = Vec::new();
        for b in cand_bins {
            if let Some(list) = rf.bins.get(&b) {
                for &(cbeg, cend) in list {
                    if cend > min_off {
                        chunks.push((cbeg.max(min_off), cend));
                    }
                }
            }
        }
        if chunks.is_empty() {
            return chunks;
        }
        chunks.sort_unstable_by_key(|c| c.0);

        let mut merged: Vec<(u64, u64)> = Vec::with_capacity(chunks.len());
        for (cbeg, cend) in chunks {
            if let Some(last) = merged.last_mut() {
                if cbeg <= last.1 {
                    if cend > last.1 {
                        last.1 = cend;
                    }
                    continue;
                }
            }
            merged.push((cbeg, cend));
        }
        merged
    }
}

/// Finds the default BAI file path for a given BAM path (`<bam>.bai` or `<stem>.bai`).
pub fn find_bai_for_bam(bam_path: &Path) -> Option<std::path::PathBuf> {
    let mut p1 = bam_path.as_os_str().to_os_string();
    p1.push(".bai");
    let pb1 = std::path::PathBuf::from(p1);
    if pb1.exists() {
        return Some(pb1);
    }
    let pb2 = bam_path.with_extension("bai");
    if pb2.exists() {
        return Some(pb2);
    }
    None
}
