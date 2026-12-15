//! Ultra-compact canonical 31-mer cache-line Blocked Bloom Filter (`.bbidx`)
//! and strictly pair-preserving host decontamination (`dehost`, equivalent to `removehuman.sh`).

use crate::gz::{open_writer_with_overwrite, OutputWriter};
use crate::minimizer::{extract_minimizers_ascii, hash64, Minimizer};
use crate::seq::{base_to_2bit, stream_fasta, ReadInput, ReadUnit};
use std::fs::File;
use std::io::{self, BufReader, BufWriter, Read, Write};
use std::path::Path;
use std::sync::atomic::{AtomicU64, Ordering};

const BBIDX_MAGIC: &[u8; 8] = b"BBIDX001";
const WORDS_PER_BLOCK: usize = 8; // 8 * 64 = 512 bits per cache line

/// Configuration for building a `.bbidx` blocked Bloom filter.
#[derive(Clone, Debug)]
pub struct DehostIndexConfig {
    pub k: usize,
    /// Minimizer window size (`1` = index every canonical k-mer; `>1` = canonical `(k, w)` minimizers).
    /// `0` selects automatically (`1` for references <= 400 Mbp, `3` for human-scale references).
    pub w: usize,
    pub bits_per_kmer: usize,
    pub max_ram_bytes: usize,
    pub threads: usize,
}

impl Default for DehostIndexConfig {
    fn default() -> Self {
        Self {
            k: 31,
            w: 0,
            bits_per_kmer: 14,
            max_ram_bytes: 3_500_000_000, // 3.5 GB cap for human-scale references
            threads: 2,
        }
    }
}

/// Configuration for streaming host decontamination.
#[derive(Clone, Debug)]
pub struct DehostFilterConfig {
    pub min_hits: usize,
    pub min_id: f64,
    pub threads: usize,
}

impl Default for DehostFilterConfig {
    fn default() -> Self {
        Self {
            min_hits: 2,
            min_id: 0.90,
            threads: 2,
        }
    }
}

/// Summary statistics from a `dehost` run.
#[derive(Clone, Debug, Default)]
pub struct DehostStats {
    pub total_units: u64,
    pub total_reads: u64,
    pub clean_units: u64,
    pub clean_reads: u64,
    pub host_units: u64,
    pub host_reads: u64,
}

/// Cache-line 512-bit Blocked Bloom Filter indexing canonical k-mers or `(k, w)` minimizers.
pub struct BlockedBloomIndex {
    pub k: usize,
    pub w: usize,
    pub k_probes: u8,
    pub num_blocks: usize,
    pub num_kmers_inserted: u64,
    pub ref_bp: u64,
    blocks: Vec<u64>,
}

impl BlockedBloomIndex {
    /// Allocates an empty blocked Bloom filter sized for `expected_kmers` within `max_ram_bytes`.
    pub fn new(
        k: usize,
        w: usize,
        expected_kmers: u64,
        bits_per_kmer: usize,
        max_ram_bytes: usize,
        ref_bp: u64,
    ) -> Self {
        let k_clamped = k.clamp(11, 31);
        let w_clamped = w.max(1);
        let max_bits = (max_ram_bytes as u64).saturating_mul(8);
        let req_bits = expected_kmers
            .max(1024)
            .saturating_mul(bits_per_kmer.max(4) as u64)
            .min(max_bits.max(512 * 16));
        let num_blocks = ((req_bits + 511) / 512).max(16) as usize;
        let eff_bpk = (num_blocks as f64 * 512.0) / (expected_kmers.max(1) as f64);
        let k_probes = (eff_bpk * std::f64::consts::LN_2)
            .round()
            .clamp(3.0, 8.0) as u8;

        Self {
            k: k_clamped,
            w: w_clamped,
            k_probes,
            num_blocks,
            num_kmers_inserted: 0,
            ref_bp,
            blocks: vec![0u64; num_blocks * WORDS_PER_BLOCK],
        }
    }

    /// Builds a blocked Bloom index from a host FASTA file (plain or gzipped).
    pub fn build_from_fasta(fasta_path: &str, cfg: &DehostIndexConfig) -> io::Result<Self> {
        // First pass: measure total reference length to size the Bloom filter accurately.
        let mut total_bp = 0u64;
        stream_fasta(fasta_path, |_name, seq| {
            total_bp += seq.len() as u64;
        })?;

        let k = cfg.k.clamp(11, 31);
        let w = if cfg.w == 0 {
            if total_bp > 400_000_000 { 3 } else { 1 }
        } else {
            cfg.w
        };
        let expected_kmers = if w == 1 {
            total_bp.max(1024)
        } else {
            ((total_bp * 2) / (w as u64 + 1)).max(1024)
        };

        let index = Self::new(k, w, expected_kmers, cfg.bits_per_kmer, cfg.max_ram_bytes, total_bp);
        let atomic_blocks: Vec<AtomicU64> = index.blocks.into_iter().map(AtomicU64::new).collect();
        let inserted = AtomicU64::new(0);
        let num_blocks = index.num_blocks;
        let k_probes = index.k_probes;
        let n_threads = cfg.threads.max(1);

        // Second pass: stream chromosomes/contigs and populate blocks in parallel chunks.
        // Chunks partition k-mer end positions disjointly with left window context so the
        // resulting Bloom filter and insertion count are identical for any thread count.
        stream_fasta(fasta_path, |_name, seq| {
            if seq.len() < k {
                return;
            }
            if n_threads == 1 || seq.len() < 131_072 {
                let cnt = insert_slice_atomic(
                    seq,
                    k,
                    w,
                    0,
                    num_blocks,
                    k_probes,
                    &atomic_blocks,
                );
                inserted.fetch_add(cnt, Ordering::Relaxed);
            } else {
                let n_kmers = seq.len() - k + 1;
                let chunk_kmers = (n_kmers + n_threads - 1) / n_threads;
                std::thread::scope(|s| {
                    for tid in 0..n_threads {
                        let p_lo = tid * chunk_kmers;
                        if p_lo >= n_kmers {
                            break;
                        }
                        let p_hi = (p_lo + chunk_kmers).min(n_kmers);
                        let scan_start = if w == 1 { p_lo } else { p_lo.saturating_sub(w) };
                        let scan_end = (p_hi + k - 1).min(seq.len());
                        let emit_from_kmer = p_lo - scan_start;
                        let sub = &seq[scan_start..scan_end];
                        let ab = &atomic_blocks;
                        let ins = &inserted;
                        s.spawn(move || {
                            let cnt = insert_slice_atomic(
                                sub,
                                k,
                                w,
                                emit_from_kmer,
                                num_blocks,
                                k_probes,
                                ab,
                            );
                            ins.fetch_add(cnt, Ordering::Relaxed);
                        });
                    }
                });
            }
        })?;

        let blocks: Vec<u64> = atomic_blocks.into_iter().map(AtomicU64::into_inner).collect();
        Ok(Self {
            k,
            w,
            k_probes,
            num_blocks,
            num_kmers_inserted: inserted.into_inner(),
            ref_bp: total_bp,
            blocks,
        })
    }

    /// Inserts a canonical k-mer hash into the filter.
    #[inline(always)]
    pub fn insert_hash(&mut self, h1: u64) {
        let block_idx = fast_range(h1, self.num_blocks);
        let base = block_idx * WORDS_PER_BLOCK;
        let h2 = hash64(h1 ^ 0x9e3779b97f4a7c15);
        let h3 = hash64(h1 ^ 0xbf58476d1ce4e5b9);
        for p in 0..self.k_probes {
            let bit = probe_bit(h2, h3, p);
            self.blocks[base + (bit >> 6)] |= 1u64 << (bit & 63);
        }
    }

    /// Queries whether canonical k-mer hash `h1` is present in the blocked Bloom filter (1 cache line).
    #[inline(always)]
    pub fn contains_hash(&self, h1: u64) -> bool {
        let block_idx = fast_range(h1, self.num_blocks);
        let base = block_idx * WORDS_PER_BLOCK;
        let h2 = hash64(h1 ^ 0x9e3779b97f4a7c15);
        let h3 = hash64(h1 ^ 0xbf58476d1ce4e5b9);
        for p in 0..self.k_probes {
            let bit = probe_bit(h2, h3, p);
            if (self.blocks[base + (bit >> 6)] & (1u64 << (bit & 63))) == 0 {
                return false;
            }
        }
        true
    }

    /// Returns `(hits, total_queries)` for an ASCII DNA read.
    pub fn count_read_hits(&self, seq: &[u8], min_buf: &mut Vec<Minimizer>) -> (usize, usize) {
        if seq.len() < self.k {
            return (0, 0);
        }
        if self.w == 1 {
            let k = self.k;
            let mask = if k == 32 { u64::MAX } else { (1u64 << (2 * k)) - 1 };
            let rc_shift = 2 * (k - 1);
            let mut fwd: u64 = 0;
            let mut rc: u64 = 0;
            let mut valid = 0usize;
            let mut hits = 0usize;
            let mut total = 0usize;

            for &b in seq {
                let code = base_to_2bit(b);
                if code >= 4 {
                    fwd = 0;
                    rc = 0;
                    valid = 0;
                    continue;
                }
                fwd = ((fwd << 2) | (code as u64)) & mask;
                rc = (rc >> 2) | (((3 - code) as u64) << rc_shift);
                valid += 1;
                if valid >= k {
                    let canon = fwd.min(rc);
                    total += 1;
                    if self.contains_hash(hash64(canon)) {
                        hits += 1;
                    }
                }
            }
            (hits, total)
        } else {
            extract_minimizers_ascii(seq, self.k, self.w, min_buf);
            let total = min_buf.len();
            let mut hits = 0usize;
            for m in min_buf.iter() {
                // Re-hash minimizer order key to restore uniform distribution across blocks.
                if self.contains_hash(hash64(m.hash ^ 0x517cc1b727220a95)) {
                    hits += 1;
                }
            }
            (hits, total)
        }
    }

    /// Classifies whether a single read matches the host index under `(min_hits, min_id)`.
    #[inline]
    pub fn is_host_read(
        &self,
        seq: &[u8],
        cfg: &DehostFilterConfig,
        min_buf: &mut Vec<Minimizer>,
    ) -> bool {
        let (hits, total) = self.count_read_hits(seq, min_buf);
        if hits < cfg.min_hits || total == 0 {
            return false;
        }
        let min_frac = cfg.min_id.clamp(0.0, 1.0).powi(self.k as i32);
        let req_hits = ((total as f64) * min_frac).ceil() as usize;
        hits >= req_hits.max(cfg.min_hits)
    }

    /// Memory size of the filter bit array in bytes.
    pub fn size_bytes(&self) -> usize {
        self.blocks.len() * std::mem::size_of::<u64>()
    }

    /// Serializes this index to a `.bbidx` binary file.
    pub fn save<P: AsRef<Path>>(&self, path: P) -> io::Result<()> {
        let f = File::create(path)?;
        let mut w = BufWriter::with_capacity(1 << 20, f);
        w.write_all(BBIDX_MAGIC)?;
        w.write_all(&[self.k as u8, self.w as u8, self.k_probes, 0u8])?;
        w.write_all(&(self.num_blocks as u64).to_le_bytes())?;
        w.write_all(&self.num_kmers_inserted.to_le_bytes())?;
        w.write_all(&self.ref_bp.to_le_bytes())?;
        // Write raw little-endian words in chunks for high throughput.
        let mut buf = Vec::with_capacity(64 * 1024);
        for chunk in self.blocks.chunks(8192) {
            buf.clear();
            for &word in chunk {
                buf.extend_from_slice(&word.to_le_bytes());
            }
            w.write_all(&buf)?;
        }
        w.flush()
    }

    /// Loads a `.bbidx` binary file from disk.
    pub fn load<P: AsRef<Path>>(path: P) -> io::Result<Self> {
        let f = File::open(path)?;
        let mut r = BufReader::with_capacity(1 << 20, f);
        let mut magic = [0u8; 8];
        r.read_exact(&mut magic)?;
        if &magic != BBIDX_MAGIC {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid .bbidx header magic",
            ));
        }
        let mut meta = [0u8; 4];
        r.read_exact(&mut meta)?;
        let k = meta[0] as usize;
        let w = meta[1] as usize;
        let k_probes = meta[2];

        let mut u64_buf = [0u8; 8];
        r.read_exact(&mut u64_buf)?;
        let num_blocks = u64::from_le_bytes(u64_buf) as usize;
        r.read_exact(&mut u64_buf)?;
        let num_kmers_inserted = u64::from_le_bytes(u64_buf);
        r.read_exact(&mut u64_buf)?;
        let ref_bp = u64::from_le_bytes(u64_buf);

        let total_words = num_blocks * WORDS_PER_BLOCK;
        let mut blocks = vec![0u64; total_words];
        let mut raw = vec![0u8; 64 * 1024];
        let mut pos = 0usize;
        while pos < total_words {
            let words_now = (total_words - pos).min(raw.len() / 8);
            let bytes_now = words_now * 8;
            r.read_exact(&mut raw[..bytes_now])?;
            for i in 0..words_now {
                let off = i * 8;
                blocks[pos + i] = u64::from_le_bytes([
                    raw[off],
                    raw[off + 1],
                    raw[off + 2],
                    raw[off + 3],
                    raw[off + 4],
                    raw[off + 5],
                    raw[off + 6],
                    raw[off + 7],
                ]);
            }
            pos += words_now;
        }

        Ok(Self {
            k,
            w,
            k_probes,
            num_blocks,
            num_kmers_inserted,
            ref_bp,
            blocks,
        })
    }
}

/// Checks whether a file begins with `BBIDX001`.
pub fn is_bbidx_file<P: AsRef<Path>>(path: P) -> bool {
    if let Ok(mut f) = File::open(path) {
        let mut magic = [0u8; 8];
        if f.read_exact(&mut magic).is_ok() {
            return &magic == BBIDX_MAGIC;
        }
    }
    false
}

#[inline(always)]
fn fast_range(hash: u64, n: usize) -> usize {
    (((hash as u128) * (n as u128)) >> 64) as usize
}

/// Extracts an independent 9-bit position in `0..512` from two 64-bit hashes (`p < 14`).
#[inline(always)]
fn probe_bit(h2: u64, h3: u64, p: u8) -> usize {
    if p < 7 {
        ((h2 >> ((p as u32) * 9)) & 511) as usize
    } else {
        ((h3 >> (((p - 7) as u32) * 9)) & 511) as usize
    }
}

fn insert_slice_atomic(
    seq: &[u8],
    k: usize,
    w: usize,
    emit_from_kmer: usize,
    num_blocks: usize,
    k_probes: u8,
    atomic_blocks: &[AtomicU64],
) -> u64 {
    let mut count = 0u64;
    let set_hash = |h1: u64| {
        let block_idx = fast_range(h1, num_blocks);
        let base = block_idx * WORDS_PER_BLOCK;
        let h2 = hash64(h1 ^ 0x9e3779b97f4a7c15);
        let h3 = hash64(h1 ^ 0xbf58476d1ce4e5b9);
        for p in 0..k_probes {
            let bit = probe_bit(h2, h3, p);
            atomic_blocks[base + (bit >> 6)].fetch_or(1u64 << (bit & 63), Ordering::Relaxed);
        }
    };

    if w == 1 {
        let mask = if k == 32 { u64::MAX } else { (1u64 << (2 * k)) - 1 };
        let rc_shift = 2 * (k - 1);
        let mut fwd: u64 = 0;
        let mut rc: u64 = 0;
        let mut valid = 0usize;
        for (i, &b) in seq.iter().enumerate() {
            let code = base_to_2bit(b);
            if code >= 4 {
                fwd = 0;
                rc = 0;
                valid = 0;
                continue;
            }
            fwd = ((fwd << 2) | (code as u64)) & mask;
            rc = (rc >> 2) | (((3 - code) as u64) << rc_shift);
            valid += 1;
            if valid >= k {
                let start_pos = i + 1 - k;
                if start_pos >= emit_from_kmer {
                    let canon = fwd.min(rc);
                    set_hash(hash64(canon));
                    count += 1;
                }
            }
        }
    } else if emit_from_kmer == 0 {
        let mut mins = Vec::with_capacity(seq.len() / w + 16);
        extract_minimizers_ascii(seq, k, w, &mut mins);
        for m in &mins {
            set_hash(hash64(m.hash ^ 0x517cc1b727220a95));
            count += 1;
        }
    } else {
        // Mirror extract_minimizers_ascii while warming up the deque over [0..emit_from_kmer)
        // and only inserting minimizers emitted at k-mer end positions >= emit_from_kmer.
        let mask = if k == 32 { u64::MAX } else { (1u64 << (2 * k)) - 1 };
        let rc_shift = 2 * (k - 1);
        let mut fwd: u64 = 0;
        let mut rc: u64 = 0;
        let mut valid_bases: usize = 0;
        let mut valid_kmers: usize = 0;
        let mut deque: std::collections::VecDeque<(u64, u32)> =
            std::collections::VecDeque::with_capacity(w + 2);
        let mut last_emitted_pos: u32 = u32::MAX;

        for (i, &b) in seq.iter().enumerate() {
            let code = base_to_2bit(b);
            if code >= 4 {
                fwd = 0;
                rc = 0;
                valid_bases = 0;
                valid_kmers = 0;
                deque.clear();
                last_emitted_pos = u32::MAX;
                continue;
            }
            fwd = ((fwd << 2) | (code as u64)) & mask;
            rc = (rc >> 2) | (((3 - code) as u64) << rc_shift);
            valid_bases += 1;
            if valid_bases < k {
                continue;
            }
            let start_pos_usize = i + 1 - k;
            let start_pos = start_pos_usize as u32;
            valid_kmers += 1;
            if fwd == rc {
                continue;
            }
            let canon = fwd.min(rc);
            let h = hash64(canon);

            while let Some(&(_, fpos)) = deque.front() {
                if fpos + (w as u32) <= start_pos {
                    deque.pop_front();
                } else {
                    break;
                }
            }
            while let Some(&(bh, _)) = deque.back() {
                if bh > h {
                    deque.pop_back();
                } else {
                    break;
                }
            }
            deque.push_back((h, start_pos));

            if valid_kmers >= w {
                if let Some(&(fh, fpos)) = deque.front() {
                    if fpos != last_emitted_pos {
                        if start_pos_usize >= emit_from_kmer {
                            set_hash(hash64(fh ^ 0x517cc1b727220a95));
                            count += 1;
                        }
                        last_emitted_pos = fpos;
                    } else if deque.len() > 1 {
                        if let Some(&(bh, bpos)) = deque.back() {
                            if bh == fh && bpos == start_pos && bpos != last_emitted_pos {
                                if start_pos_usize >= emit_from_kmer {
                                    set_hash(hash64(bh ^ 0x517cc1b727220a95));
                                    count += 1;
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    count
}

/// Output routing targets for `dehost` (either single/interleaved or separate R1/R2 files).
pub enum SplitWriter {
    Single(OutputWriter),
    Paired(OutputWriter, OutputWriter),
}

impl SplitWriter {
    pub fn open(out1: Option<&str>, out2: Option<&str>) -> io::Result<Option<Self>> {
        Self::open_with_overwrite(out1, out2, true)
    }

    pub fn open_with_overwrite(
        out1: Option<&str>,
        out2: Option<&str>,
        overwrite: bool,
    ) -> io::Result<Option<Self>> {
        match (out1, out2) {
            (None, None) => Ok(None),
            (Some(p1), None) => Ok(Some(Self::Single(open_writer_with_overwrite(
                p1, overwrite,
            )?))),
            (Some(p1), Some(p2)) => Ok(Some(Self::Paired(
                open_writer_with_overwrite(p1, overwrite)?,
                open_writer_with_overwrite(p2, overwrite)?,
            ))),
            (None, Some(_)) => Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "out2 specified without out1",
            )),
        }
    }

    pub fn write_unit(&mut self, unit: &ReadUnit) -> io::Result<()> {
        match self {
            Self::Single(w) => {
                unit.r1.write_fastq(w)?;
                if let Some(r2) = &unit.r2 {
                    r2.write_fastq(w)?;
                }
            }
            Self::Paired(w1, w2) => {
                unit.r1.write_fastq(w1)?;
                if let Some(r2) = &unit.r2 {
                    r2.write_fastq(w2)?;
                }
            }
        }
        Ok(())
    }

    pub fn flush(&mut self) -> io::Result<()> {
        match self {
            Self::Single(w) => w.flush(),
            Self::Paired(w1, w2) => {
                w1.flush()?;
                w2.flush()
            }
        }
    }

    pub fn finish(&mut self) -> io::Result<()> {
        match self {
            Self::Single(w) => w.finish(),
            Self::Paired(w1, w2) => {
                w1.finish()?;
                w2.finish()
            }
        }
    }
}

/// Streams FASTQ reads/pairs through `index` in parallel batches, splitting strictly pair-preservingly
/// into `outu` (clean unmatched) and `outm` (host-matched).
pub fn run_dehost(
    index: &BlockedBloomIndex,
    input: &mut ReadInput,
    mut outu: Option<SplitWriter>,
    mut outm: Option<SplitWriter>,
    cfg: &DehostFilterConfig,
) -> io::Result<DehostStats> {
    const BATCH_SIZE: usize = 4096;
    let mut batch: Vec<ReadUnit> = Vec::with_capacity(BATCH_SIZE);
    let mut flags: Vec<bool> = Vec::with_capacity(BATCH_SIZE);
    let mut stats = DehostStats::default();
    let n_threads = cfg.threads.max(1);

    loop {
        let n = input.read_batch(BATCH_SIZE, &mut batch)?;
        if n == 0 {
            break;
        }
        flags.clear();
        flags.resize(n, false);

        if n_threads == 1 || n < 128 {
            let mut min_buf = Vec::with_capacity(128);
            for (unit, is_host) in batch.iter().zip(flags.iter_mut()) {
                let h1 = index.is_host_read(&unit.r1.seq, cfg, &mut min_buf);
                let h2 = if h1 {
                    true
                } else if let Some(r2) = &unit.r2 {
                    index.is_host_read(&r2.seq, cfg, &mut min_buf)
                } else {
                    false
                };
                *is_host = h1 || h2;
            }
        } else {
            let chunk_size = (n + n_threads - 1) / n_threads;
            std::thread::scope(|s| {
                for (u_chunk, f_chunk) in batch.chunks(chunk_size).zip(flags.chunks_mut(chunk_size))
                {
                    s.spawn(move || {
                        let mut min_buf = Vec::with_capacity(128);
                        for (unit, is_host) in u_chunk.iter().zip(f_chunk.iter_mut()) {
                            let h1 = index.is_host_read(&unit.r1.seq, cfg, &mut min_buf);
                            let h2 = if h1 {
                                true
                            } else if let Some(r2) = &unit.r2 {
                                index.is_host_read(&r2.seq, cfg, &mut min_buf)
                            } else {
                                false
                            };
                            *is_host = h1 || h2;
                        }
                    });
                }
            });
        }

        for (unit, &is_host) in batch.iter().zip(flags.iter()) {
            let reads_in_unit = if unit.r2.is_some() { 2 } else { 1 };
            stats.total_units += 1;
            stats.total_reads += reads_in_unit;
            if is_host {
                stats.host_units += 1;
                stats.host_reads += reads_in_unit;
                if let Some(w) = outm.as_mut() {
                    w.write_unit(unit)?;
                }
            } else {
                stats.clean_units += 1;
                stats.clean_reads += reads_in_unit;
                if let Some(w) = outu.as_mut() {
                    w.write_unit(unit)?;
                }
            }
        }
    }

    if let Some(w) = outu.as_mut() {
        w.finish()?;
    }
    if let Some(w) = outm.as_mut() {
        w.finish()?;
    }
    Ok(stats)
}
