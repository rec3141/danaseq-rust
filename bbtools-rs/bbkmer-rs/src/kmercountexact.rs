//! Exact multi-threaded canonical k-mer counter (`kmercountexact.sh` / `khist.sh`),
//! k-mer frequency spectrum generator, and genome-size / heterozygosity peak estimator.
//!
//! Uses a partitioned lock-free hash-table architecture: canonical k-mers are sharded by the
//! top `B` bits of their 64-bit hash, and each worker thread exclusively owns a disjoint set
//! of shards with zero lock contention.

use std::collections::{BTreeMap, HashMap};
use std::fs::File;
use std::hash::{BuildHasher, Hasher};
use std::io::{self, Read, Seek, SeekFrom, Write};
use std::sync::mpsc;
use std::thread;
use std::time::Instant;

use crate::fastx::{FastxReader, FastxRecord};
use crate::gzip::{is_gzip_extension, open_auto_reader, AutoWriter};
use crate::kmer::{
    build_phred33_log_prob_table, decode_kmer, for_each_kmer, for_each_kmer_minprob, hash64,
    kmer_mask, BASE_ENC,
};

const SHARD_BITS: u32 = 6;
const NUM_SHARDS: usize = 1 << SHARD_BITS;
const SHARD_SHIFT: u32 = 64 - SHARD_BITS;
const BATCH_CAP: usize = 32_768;

const TAG_SHIFT: u32 = 62;
const KEY_MASK: u64 = (1u64 << TAG_SHIFT) - 1;
const TAG_ONE: u64 = 1u64 << TAG_SHIFT;
const TAG_TWO: u64 = 2u64 << TAG_SHIFT;
const TAG_OVERFLOW: u64 = 3u64 << TAG_SHIFT;

/// Fast non-cryptographic hasher for `u64` k-mer keys in per-shard overflow maps.
#[derive(Default)]
struct FastU64Hasher {
    state: u64,
}

impl Hasher for FastU64Hasher {
    #[inline(always)]
    fn finish(&self) -> u64 {
        self.state
    }

    #[inline(always)]
    fn write(&mut self, bytes: &[u8]) {
        let mut h = 0u64;
        for &b in bytes {
            h = h.wrapping_mul(0x1000_0000_01b3) ^ (b as u64);
        }
        self.state = hash64(h);
    }

    #[inline(always)]
    fn write_u64(&mut self, i: u64) {
        self.state = hash64(i);
    }
}

#[derive(Clone, Default)]
struct FastU64BuildHasher;

impl BuildHasher for FastU64BuildHasher {
    type Hasher = FastU64Hasher;

    #[inline(always)]
    fn build_hasher(&self) -> Self::Hasher {
        FastU64Hasher::default()
    }
}

/// Compact 8-byte-per-slot hash table for `k <= 31` k-mers (at most 62 bits).
///
/// The top 2 bits of each `u64` slot encode the multiplicity tag:
/// - `0`: empty slot
/// - `1`: count == 1
/// - `2`: count == 2
/// - `3`: count >= 3 (exact `u32` count stored in `overflow`)
struct ShardTable {
    slots: Vec<u64>,
    mask: usize,
    len: usize,
    grow_at: usize,
    overflow: HashMap<u64, u32, FastU64BuildHasher>,
}

impl ShardTable {
    fn new(initial_cap: usize) -> Self {
        let cap = initial_cap.max(1024).next_power_of_two();
        Self {
            slots: vec![0u64; cap],
            mask: cap - 1,
            len: 0,
            grow_at: (cap * 78) / 100,
            overflow: HashMap::with_hasher(FastU64BuildHasher),
        }
    }

    #[inline(always)]
    fn insert_hashed(&mut self, km: u64, h: u64) {
        if self.len >= self.grow_at {
            self.rehash();
        }
        let mut idx = (h as usize) & self.mask;
        loop {
            let slot = self.slots[idx];
            if slot == 0 {
                self.slots[idx] = TAG_ONE | km;
                self.len += 1;
                return;
            }
            if (slot & KEY_MASK) == km {
                let tag = slot & TAG_OVERFLOW;
                if tag == TAG_ONE {
                    self.slots[idx] = TAG_TWO | km;
                } else if tag == TAG_TWO {
                    self.slots[idx] = TAG_OVERFLOW | km;
                    self.overflow.insert(km, 3);
                } else if let Some(c) = self.overflow.get_mut(&km) {
                    *c = c.saturating_add(1);
                }
                return;
            }
            idx = (idx + 1) & self.mask;
        }
    }

    #[cold]
    fn rehash(&mut self) {
        let new_cap = self.slots.len() * 2;
        let new_mask = new_cap - 1;
        let mut new_slots = vec![0u64; new_cap];
        for &slot in &self.slots {
            if slot != 0 {
                let km = slot & KEY_MASK;
                let mut idx = (hash64(km) as usize) & new_mask;
                while new_slots[idx] != 0 {
                    idx = (idx + 1) & new_mask;
                }
                new_slots[idx] = slot;
            }
        }
        self.slots = new_slots;
        self.mask = new_mask;
        self.grow_at = (new_cap * 78) / 100;
    }

    fn accumulate_histogram(&self, dense: &mut Vec<u64>, sparse: &mut BTreeMap<u64, u64>) {
        let mut ones = 0u64;
        let mut twos = 0u64;
        for &slot in &self.slots {
            if slot != 0 {
                let tag = slot & TAG_OVERFLOW;
                if tag == TAG_ONE {
                    ones += 1;
                } else if tag == TAG_TWO {
                    twos += 1;
                }
            }
        }
        if dense.len() < 3 {
            dense.resize(3, 0);
        }
        dense[1] += ones;
        dense[2] += twos;
        for &cnt in self.overflow.values() {
            let d = cnt as usize;
            if d < dense.len() {
                dense[d] += 1;
            } else {
                *sparse.entry(cnt as u64).or_insert(0) += 1;
            }
        }
    }

    fn collect_filtered(&self, min_count: u32, max_count: u32, out: &mut Vec<(u64, u32)>) {
        out.clear();
        for &slot in &self.slots {
            if slot == 0 {
                continue;
            }
            let km = slot & KEY_MASK;
            let tag = slot & TAG_OVERFLOW;
            let count = if tag == TAG_ONE {
                1
            } else if tag == TAG_TWO {
                2
            } else {
                self.overflow.get(&km).copied().unwrap_or(3)
            };
            if count >= min_count && count <= max_count {
                out.push((km, count));
            }
        }
        out.sort_unstable_by_key(|&(km, _)| km);
    }
}

#[derive(Debug, Clone)]
pub struct KmerCountExactConfig {
    pub inputs: Vec<String>,
    pub k: usize,
    pub rcomp: bool,
    pub khist: Option<String>,
    pub hist_columns: usize,
    pub peaks: Option<String>,
    pub out: Option<String>,
    pub fasta_dump: bool,
    pub min_count: u32,
    pub max_count: u32,
    pub min_prob: f64,
    pub max_reads: Option<u64>,
    pub threads: usize,
    pub overwrite: bool,
    pub ziplevel: i32,
}

impl Default for KmerCountExactConfig {
    fn default() -> Self {
        Self {
            inputs: Vec::new(),
            k: 31,
            rcomp: true,
            khist: None,
            hist_columns: 2,
            peaks: None,
            out: None,
            fasta_dump: true,
            min_count: 1,
            max_count: u32::MAX,
            min_prob: 0.0,
            max_reads: None,
            threads: thread::available_parallelism()
                .map(|n| n.get())
                .unwrap_or(2),
            overwrite: true,
            ziplevel: 2,
        }
    }
}

#[derive(Debug, Clone)]
pub struct PeakInfo {
    pub start: u64,
    pub center: u64,
    pub stop: u64,
    pub max_height: u64,
    pub volume: u64,
}

#[derive(Debug, Clone)]
pub struct GenomeEstimate {
    pub unique_kmers: u64,
    pub haploid_fold_coverage: f64,
    pub main_peak: u64,
    pub genome_size: u64,
    pub repeat_size: u64,
    pub heterozygosity_est: f64,
    pub error_kmers: u64,
    pub peaks: Vec<PeakInfo>,
}

#[derive(Debug, Clone)]
pub struct KmerCountExactSummary {
    pub reads_in: u64,
    pub bases_in: u64,
    pub total_kmers: u64,
    pub unique_kmers: u64,
    pub avg_kmer_count: f64,
    pub estimate: GenomeEstimate,
    #[cfg_attr(not(test), allow(dead_code))]
    pub histogram: BTreeMap<u64, u64>,
    pub elapsed_secs: f64,
}

const DENSE_HIST_LEN: usize = 65_536;

struct WorkerResult {
    worker_id: usize,
    shards: Vec<ShardTable>,
    dense: Vec<u64>,
    sparse: BTreeMap<u64, u64>,
}

/// Runs exact canonical k-mer counting, histogram generation, peak/genome-size estimation,
/// and optional k-mer dumping.
pub fn run_kmercountexact(cfg: &KmerCountExactConfig) -> io::Result<KmerCountExactSummary> {
    let t0 = Instant::now();
    if cfg.inputs.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "kmercountexact requires at least one input file (in=<file>)",
        ));
    }
    if !(1..=31).contains(&cfg.k) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("k must be in 1..=31, got {}", cfg.k),
        ));
    }

    let threads = cfg.threads.max(1).min(NUM_SHARDS);
    let keep_shards = cfg.out.is_some();

    let (reads_in, bases_in, mut shards_opt, dense_hist, sparse_hist) = if threads == 1 {
        run_single_threaded(cfg)?
    } else {
        run_multi_threaded(cfg, threads, keep_shards)?
    };

    // Build unified ordered histogram.
    let mut histogram: BTreeMap<u64, u64> = BTreeMap::new();
    let mut unique_kmers = 0u64;
    let mut total_kmers = 0u64;
    for (d, &cnt) in dense_hist.iter().enumerate().skip(1) {
        if cnt > 0 {
            histogram.insert(d as u64, cnt);
            unique_kmers += cnt;
            total_kmers = total_kmers.saturating_add((d as u64).saturating_mul(cnt));
        }
    }
    for (&d, &cnt) in &sparse_hist {
        if cnt > 0 {
            *histogram.entry(d).or_insert(0) += cnt;
            unique_kmers += cnt;
            total_kmers = total_kmers.saturating_add(d.saturating_mul(cnt));
        }
    }

    let avg_kmer_count = if unique_kmers > 0 {
        (total_kmers as f64) / (unique_kmers as f64)
    } else {
        0.0
    };

    let estimate = estimate_genome_from_histogram(&histogram, cfg.k);

    if let Some(ref khist_path) = cfg.khist {
        let mut w = AutoWriter::create(khist_path, cfg.overwrite, cfg.ziplevel)?;
        if cfg.hist_columns == 2 {
            writeln!(w, "#Depth\tCount")?;
            for (&depth, &cnt) in &histogram {
                writeln!(w, "{}\t{}", depth, cnt)?;
            }
        } else {
            writeln!(w, "#Depth\tRawCount\tCount")?;
            for (&depth, &cnt) in &histogram {
                writeln!(w, "{}\t{}\t{}", depth, depth.saturating_mul(cnt), cnt)?;
            }
        }
        w.finish()?;
    }

    if let Some(ref peaks_path) = cfg.peaks {
        let mut w = AutoWriter::create(peaks_path, cfg.overwrite, cfg.ziplevel)?;
        let genomic_kmers = estimate.unique_kmers.saturating_sub(estimate.error_kmers);
        let ploidy = if estimate.heterozygosity_est > 0.001 { 2 } else { 1 };
        let pct_repeat = if estimate.genome_size > 0 {
            100.0 * (estimate.repeat_size as f64) / (estimate.genome_size as f64)
        } else {
            0.0
        };
        writeln!(w, "#k\t{}", cfg.k)?;
        writeln!(w, "#unique_kmers\t{}", estimate.unique_kmers)?;
        writeln!(w, "#error_kmers\t{}", estimate.error_kmers)?;
        writeln!(w, "#genomic_kmers\t{}", genomic_kmers)?;
        writeln!(w, "#main_peak\t{}", estimate.main_peak)?;
        writeln!(w, "#genome_size\t{}", estimate.genome_size)?;
        writeln!(w, "#haploid_genome_size\t{}", estimate.genome_size)?;
        writeln!(
            w,
            "#fold_coverage\t{}",
            estimate.haploid_fold_coverage.round() as u64
        )?;
        writeln!(
            w,
            "#haploid_fold_coverage\t{:.3}",
            estimate.haploid_fold_coverage
        )?;
        writeln!(w, "#ploidy\t{}", ploidy)?;
        if ploidy > 1 {
            writeln!(w, "#het_rate\t{:.5}", estimate.heterozygosity_est)?;
        }
        writeln!(w, "#percent_repeat\t{:.3}", pct_repeat)?;
        writeln!(w, "#start\tcenter\tstop\tmax\tvolume")?;
        for pk in &estimate.peaks {
            writeln!(
                w,
                "{}\t{}\t{}\t{}\t{}",
                pk.start, pk.center, pk.stop, pk.max_height, pk.volume
            )?;
        }
        w.finish()?;
    }

    if let Some(ref out_path) = cfg.out {
        if let Some(shards) = shards_opt.take() {
            let mut w = AutoWriter::create(out_path, cfg.overwrite, cfg.ziplevel)?;
            let mut buf: Vec<(u64, u32)> = Vec::new();
            let mut seq_buf = Vec::with_capacity(cfg.k);
            let mut line_buf = Vec::with_capacity(64);
            for shard in &shards {
                shard.collect_filtered(cfg.min_count, cfg.max_count, &mut buf);
                for &(km, cnt) in &buf {
                    decode_kmer(km, cfg.k, &mut seq_buf);
                    line_buf.clear();
                    if cfg.fasta_dump {
                        line_buf.push(b'>');
                        let _ = write!(&mut line_buf, "{}\n", cnt);
                        line_buf.extend_from_slice(&seq_buf);
                        line_buf.push(b'\n');
                    } else {
                        line_buf.extend_from_slice(&seq_buf);
                        line_buf.push(b'\t');
                        let _ = write!(&mut line_buf, "{}\n", cnt);
                    }
                    w.write_all(&line_buf)?;
                }
            }
            w.finish()?;
        }
    }

    Ok(KmerCountExactSummary {
        reads_in,
        bases_in,
        total_kmers,
        unique_kmers,
        avg_kmer_count,
        estimate,
        histogram,
        elapsed_secs: t0.elapsed().as_secs_f64(),
    })
}

fn run_single_threaded(
    cfg: &KmerCountExactConfig,
) -> io::Result<(
    u64,
    u64,
    Option<Vec<ShardTable>>,
    Vec<u64>,
    BTreeMap<u64, u64>,
)> {
    let mut shards: Vec<ShardTable> = (0..NUM_SHARDS).map(|_| ShardTable::new(4096)).collect();
    let log_table = build_phred33_log_prob_table();
    let use_min_prob = cfg.min_prob > 0.0;
    let min_log_prob = if use_min_prob {
        cfg.min_prob.ln()
    } else {
        f64::NEG_INFINITY
    };

    let mut reads_in = 0u64;
    let mut bases_in = 0u64;

    for path in &cfg.inputs {
        let reader = open_auto_reader(path)?;
        let mut fx = FastxReader::new(reader);
        let mut rec = FastxRecord::default();
        let mut file_reads = 0u64;
        while fx.next_record(&mut rec)? {
            if let Some(limit) = cfg.max_reads {
                if file_reads >= limit {
                    break;
                }
            }
            file_reads += 1;
            reads_in += 1;
            bases_in += rec.seq.len() as u64;
            if use_min_prob && rec.is_fastq {
                for_each_kmer_minprob(
                    &rec.seq,
                    &rec.qual,
                    cfg.k,
                    cfg.rcomp,
                    min_log_prob,
                    &log_table,
                    |km| {
                        let h = hash64(km);
                        let shard = (h >> SHARD_SHIFT) as usize;
                        shards[shard].insert_hashed(km, h);
                    },
                );
            } else {
                for_each_kmer(&rec.seq, cfg.k, cfg.rcomp, |km| {
                    let h = hash64(km);
                    let shard = (h >> SHARD_SHIFT) as usize;
                    shards[shard].insert_hashed(km, h);
                });
            }
        }
    }

    let mut dense = vec![0u64; DENSE_HIST_LEN];
    let mut sparse = BTreeMap::new();
    for s in &shards {
        s.accumulate_histogram(&mut dense, &mut sparse);
    }

    let keep = if cfg.out.is_some() {
        Some(shards)
    } else {
        None
    };
    Ok((reads_in, bases_in, keep, dense, sparse))
}

fn run_multi_threaded(
    cfg: &KmerCountExactConfig,
    threads: usize,
    keep_shards: bool,
) -> io::Result<(
    u64,
    u64,
    Option<Vec<ShardTable>>,
    Vec<u64>,
    BTreeMap<u64, u64>,
)> {
    // Partition shards disjointly across worker threads: worker `w` owns shard `s` iff `s % threads == w`.
    let mut worker_txs: Vec<mpsc::SyncSender<Vec<u64>>> = Vec::with_capacity(threads);
    let mut worker_handles = Vec::with_capacity(threads);

    for w in 0..threads {
        let (tx, rx) = mpsc::sync_channel::<Vec<u64>>(8);
        worker_txs.push(tx);
        let owned_count = (0..NUM_SHARDS).filter(|&s| s % threads == w).count();
        let handle = thread::spawn(move || -> WorkerResult {
            let mut local_shards: Vec<ShardTable> =
                (0..owned_count).map(|_| ShardTable::new(4096)).collect();
            while let Ok(batch) = rx.recv() {
                for km in batch {
                    let h = hash64(km);
                    let s = (h >> SHARD_SHIFT) as usize;
                    let local_idx = s / threads;
                    local_shards[local_idx].insert_hashed(km, h);
                }
            }
            let mut dense = vec![0u64; DENSE_HIST_LEN];
            let mut sparse = BTreeMap::new();
            for shard in &local_shards {
                shard.accumulate_histogram(&mut dense, &mut sparse);
            }
            WorkerResult {
                worker_id: w,
                shards: if keep_shards { local_shards } else { Vec::new() },
                dense,
                sparse,
            }
        });
        worker_handles.push(handle);
    }

    // Stream input files. For a single large plain FASTA file with no read limit or minprob,
    // split across `threads` seek-aligned byte ranges so parsing and k-mer extraction scale in parallel.
    let mut reader_handles = Vec::new();
    let use_parallel_fasta = cfg.inputs.len() == 1
        && cfg.max_reads.is_none()
        && cfg.min_prob <= 0.0
        && is_plain_fasta_large(&cfg.inputs[0]);

    if use_parallel_fasta {
        let path = &cfg.inputs[0];
        let mut f = File::open(path)?;
        let file_len = f.metadata()?.len();
        let mut bounds = Vec::with_capacity(threads + 1);
        bounds.push(0u64);
        for t in 1..threads {
            let approx = (file_len * (t as u64)) / (threads as u64);
            let b = find_next_fasta_record(&mut f, approx, file_len)?;
            if b > *bounds.last().unwrap() && b < file_len {
                bounds.push(b);
            }
        }
        bounds.push(file_len);

        for win in bounds.windows(2) {
            let (start, end) = (win[0], win[1]);
            if end <= start {
                continue;
            }
            let path_owned = path.clone();
            let txs = worker_txs.clone();
            let k = cfg.k;
            let rcomp = cfg.rcomp;
            reader_handles.push(thread::spawn(move || -> io::Result<(u64, u64)> {
                stream_plain_fasta_range(&path_owned, start, end, k, rcomp, threads, &txs)
            }));
        }
    } else {
        for path in &cfg.inputs {
            let path_owned = path.clone();
            let txs = worker_txs.clone();
            let k = cfg.k;
            let rcomp = cfg.rcomp;
            let min_prob = cfg.min_prob;
            let max_reads = cfg.max_reads;
            let handle = thread::spawn(move || -> io::Result<(u64, u64)> {
                let reader = open_auto_reader(&path_owned)?;
                let mut fx = FastxReader::new(reader);
                let mut rec = FastxRecord::default();
                let mut buffers: Vec<Vec<u64>> = (0..threads)
                    .map(|_| Vec::with_capacity(BATCH_CAP))
                    .collect();
                let log_table = build_phred33_log_prob_table();
                let use_min_prob = min_prob > 0.0;
                let min_log_prob = if use_min_prob {
                    min_prob.ln()
                } else {
                    f64::NEG_INFINITY
                };

                let mut reads = 0u64;
                let mut bases = 0u64;

                while fx.next_record(&mut rec)? {
                    if let Some(limit) = max_reads {
                        if reads >= limit {
                            break;
                        }
                    }
                    reads += 1;
                    bases += rec.seq.len() as u64;

                    let push_km = |km: u64| {
                        let h = hash64(km);
                        let w = ((h >> SHARD_SHIFT) as usize) % threads;
                        let buf = &mut buffers[w];
                        buf.push(km);
                        if buf.len() >= BATCH_CAP {
                            let full = std::mem::replace(buf, Vec::with_capacity(BATCH_CAP));
                            let _ = txs[w].send(full);
                        }
                    };

                    if use_min_prob && rec.is_fastq {
                        for_each_kmer_minprob(
                            &rec.seq,
                            &rec.qual,
                            k,
                            rcomp,
                            min_log_prob,
                            &log_table,
                            push_km,
                        );
                    } else {
                        for_each_kmer(&rec.seq, k, rcomp, push_km);
                    }
                }

                for (w, buf) in buffers.into_iter().enumerate() {
                    if !buf.is_empty() {
                        let _ = txs[w].send(buf);
                    }
                }
                Ok((reads, bases))
            });
            reader_handles.push(handle);
        }
    }

    // Drop parent copies of senders so workers observe channel closure once readers finish.
    drop(worker_txs);

    let mut reads_in = 0u64;
    let mut bases_in = 0u64;
    let mut first_err: Option<io::Error> = None;
    for h in reader_handles {
        match h.join() {
            Ok(Ok((r, b))) => {
                reads_in += r;
                bases_in += b;
            }
            Ok(Err(e)) => {
                if first_err.is_none() {
                    first_err = Some(e);
                }
            }
            Err(_) => {
                if first_err.is_none() {
                    first_err = Some(io::Error::new(io::ErrorKind::Other, "reader thread panicked"));
                }
            }
        }
    }

    let mut dense = vec![0u64; DENSE_HIST_LEN];
    let mut sparse = BTreeMap::new();
    let mut all_shards: Option<Vec<Option<ShardTable>>> = if keep_shards {
        Some((0..NUM_SHARDS).map(|_| None).collect())
    } else {
        None
    };

    for h in worker_handles {
        let res = h
            .join()
            .map_err(|_| io::Error::new(io::ErrorKind::Other, "worker thread panicked"))?;
        for (i, &c) in res.dense.iter().enumerate() {
            dense[i] += c;
        }
        for (d, c) in res.sparse {
            *sparse.entry(d).or_insert(0) += c;
        }
        if let Some(ref mut target) = all_shards {
            for (local_idx, shard) in res.shards.into_iter().enumerate() {
                let global_shard = local_idx * threads + res.worker_id;
                target[global_shard] = Some(shard);
            }
        }
    }

    if let Some(e) = first_err {
        return Err(e);
    }

    let ordered_shards = all_shards.map(|v| v.into_iter().map(|s| s.unwrap()).collect());
    Ok((reads_in, bases_in, ordered_shards, dense, sparse))
}

fn is_plain_fasta_large(path: &str) -> bool {
    if path == "-" || path == "stdin" || path.starts_with("stdin.") || is_gzip_extension(path) {
        return false;
    }
    let mut f = match File::open(path) {
        Ok(f) => f,
        Err(_) => return false,
    };
    let len = match f.metadata() {
        Ok(m) => m.len(),
        Err(_) => return false,
    };
    if len < 1_000_000 {
        return false;
    }
    let mut head = [0u8; 2];
    matches!(f.read(&mut head), Ok(n) if n >= 1 && head[0] == b'>')
}

fn find_next_fasta_record(file: &mut File, offset: u64, file_len: u64) -> io::Result<u64> {
    if offset == 0 {
        return Ok(0);
    }
    if offset >= file_len {
        return Ok(file_len);
    }
    let start = offset.saturating_sub(1);
    file.seek(SeekFrom::Start(start))?;
    let mut buf = [0u8; 65_536];
    let mut pos = start;
    let mut prev = 0u8;
    while pos < file_len {
        let n = file.read(&mut buf)?;
        if n == 0 {
            break;
        }
        for (i, &b) in buf[..n].iter().enumerate() {
            if b == b'>' && (prev == b'\n' || (pos == 0 && i == 0)) {
                return Ok(pos + i as u64);
            }
            prev = b;
        }
        pos += n as u64;
    }
    Ok(file_len)
}

fn stream_plain_fasta_range(
    path: &str,
    start: u64,
    end: u64,
    k: usize,
    rcomp: bool,
    threads: usize,
    txs: &[mpsc::SyncSender<Vec<u64>>],
) -> io::Result<(u64, u64)> {
    let mut f = File::open(path)?;
    f.seek(SeekFrom::Start(start))?;
    let mut read_buf = vec![0u8; 256 * 1024];
    let mut buffers: Vec<Vec<u64>> = (0..threads)
        .map(|_| Vec::with_capacity(BATCH_CAP))
        .collect();

    let mask = kmer_mask(k);
    let rev_shift = 2 * (k - 1);
    let mut fwd = 0u64;
    let mut rev = 0u64;
    let mut valid = 0usize;
    let mut in_header = false;
    let mut at_line_start = true;
    let mut reads = 0u64;
    let mut bases = 0u64;

    let mut remaining = (end - start) as usize;
    while remaining > 0 {
        let to_read = remaining.min(read_buf.len());
        let n = f.read(&mut read_buf[..to_read])?;
        if n == 0 {
            break;
        }
        remaining -= n;
        let bytes = &read_buf[..n];
        let mut i = 0usize;
        while i < n {
            if in_header {
                let mut j = i;
                while j < n && bytes[j] != b'\n' {
                    j += 1;
                }
                if j < n {
                    in_header = false;
                    at_line_start = true;
                    i = j + 1;
                } else {
                    i = n;
                }
                continue;
            }
            if at_line_start {
                let b = bytes[i];
                if b == b'>' {
                    in_header = true;
                    at_line_start = false;
                    fwd = 0;
                    rev = 0;
                    valid = 0;
                    reads += 1;
                    i += 1;
                    continue;
                }
                if b == b'\n' || b == b'\r' {
                    i += 1;
                    continue;
                }
                at_line_start = false;
            }
            let s_start = i;
            let mut j = i;
            while j < n {
                let byte = bytes[j];
                if byte == b'\n' {
                    at_line_start = true;
                    break;
                }
                if byte == b'\r' {
                    j += 1;
                    continue;
                }
                let enc = BASE_ENC[byte as usize];
                if enc < 4 {
                    let b = enc as u64;
                    fwd = ((fwd << 2) | b) & mask;
                    rev = (rev >> 2) | ((3u64 - b) << rev_shift);
                    valid += 1;
                    if valid >= k {
                        let km = if rcomp && rev > fwd { rev } else { fwd };
                        let h = hash64(km);
                        let w = ((h >> SHARD_SHIFT) as usize) % threads;
                        let buf = &mut buffers[w];
                        buf.push(km);
                        if buf.len() >= BATCH_CAP {
                            let full = std::mem::replace(buf, Vec::with_capacity(BATCH_CAP));
                            let _ = txs[w].send(full);
                        }
                    }
                } else {
                    fwd = 0;
                    rev = 0;
                    valid = 0;
                }
                j += 1;
            }
            bases += (j - s_start) as u64;
            i = if j < n { j + 1 } else { n };
        }
    }

    for (w, buf) in buffers.into_iter().enumerate() {
        if !buf.is_empty() {
            let _ = txs[w].send(buf);
        }
    }
    Ok((reads, bases))
}

/// Estimates genome size, main coverage peak, repeat content, and heterozygosity from
/// a k-mer depth histogram.
pub fn estimate_genome_from_histogram(hist: &BTreeMap<u64, u64>, k: usize) -> GenomeEstimate {
    let mut unique_kmers = 0u64;
    let mut total_kmers = 0u64;
    for (&d, &cnt) in hist {
        unique_kmers += cnt;
        total_kmers = total_kmers.saturating_add(d.saturating_mul(cnt));
    }

    if unique_kmers == 0 {
        return GenomeEstimate {
            unique_kmers: 0,
            haploid_fold_coverage: 0.0,
            main_peak: 0,
            genome_size: 0,
            repeat_size: 0,
            heterozygosity_est: 0.0,
            error_kmers: 0,
            peaks: Vec::new(),
        };
    }

    let max_dense_d = hist.keys().copied().max().unwrap_or(1).min(10_000) as usize;
    let mut raw = vec![0u64; max_dense_d + 2];
    for (&d, &cnt) in hist {
        if (d as usize) <= max_dense_d {
            raw[d as usize] = cnt;
        }
    }

    // Adaptive smoothing to suppress Poisson fluctuations during valley/peak detection.
    let mut smooth = vec![0.0f64; max_dense_d + 2];
    for d in 1..=max_dense_d {
        let half = if d < 8 {
            0usize
        } else if d < 40 {
            1usize
        } else {
            2usize
        };
        let lo = d.saturating_sub(half).max(1);
        let hi = (d + half).min(max_dense_d);
        let mut sum = 0.0;
        for j in lo..=hi {
            sum += raw[j] as f64;
        }
        smooth[d] = sum / ((hi - lo + 1) as f64);
    }

    // Locate the error valley: walk up from depth 1 while descending, then verify a real peak follows.
    let mut valley = 1usize;
    while valley < max_dense_d && smooth[valley + 1] <= smooth[valley] {
        valley += 1;
    }

    // Scan for local peaks beyond `valley` (or across the whole spectrum if depth 1 is already minimal).
    let mut peaks: Vec<PeakInfo> = Vec::new();
    let search_start = if valley < max_dense_d { valley + 1 } else { 2 };

    // Identify local maxima with a radius proportional to depth.
    let mut d = search_start;
    while d <= max_dense_d {
        let rad = (d / 8).clamp(1, 12);
        let lo = d.saturating_sub(rad).max(1);
        let hi = (d + rad).min(max_dense_d);
        let cur = smooth[d];
        if cur > 0.0 {
            let mut is_max = true;
            for j in lo..=hi {
                if smooth[j] > cur || (j < d && smooth[j] >= cur) {
                    is_max = false;
                    break;
                }
            }
            if is_max && raw[d] > 0 {
                // Find left and right boundaries of this peak (local minima or 10% height).
                let mut left = d;
                while left > 1 && smooth[left - 1] <= smooth[left] && smooth[left - 1] > 0.0 {
                    left -= 1;
                }
                let mut right = d;
                while right < max_dense_d
                    && smooth[right + 1] <= smooth[right]
                    && smooth[right + 1] > 0.0
                {
                    right += 1;
                }
                let mut vol = 0u64;
                let mut max_h = 0u64;
                let mut best_d = d;
                for j in left..=right {
                    vol = vol.saturating_add(raw[j]);
                    if raw[j] > max_h {
                        max_h = raw[j];
                        best_d = j;
                    }
                }
                // Retain peaks that rise meaningfully above the preceding valley.
                if (best_d as usize) > valley
                    && (smooth[best_d] > smooth[valley] * 1.15 || smooth[valley] == 0.0)
                    && vol >= 5
                {
                    peaks.push(PeakInfo {
                        start: left as u64,
                        center: best_d as u64,
                        stop: right as u64,
                        max_height: max_h,
                        volume: vol,
                    });
                }
            }
        }
        d += 1;
    }

    // Handle edge case where depth 1 has no error spike (error-free simulated data) and valley == 1.
    if peaks.is_empty() && max_dense_d >= 2 {
        let mut best_d = 0usize;
        let mut best_val = 0.0f64;
        for idx in 2..=max_dense_d {
            if smooth[idx] > best_val {
                best_val = smooth[idx];
                best_d = idx;
            }
        }
        if best_d >= 2 && best_val > 0.0 && raw[best_d] > raw[1] {
            valley = 1;
            let mut left = best_d;
            while left > 1 && raw[left - 1] <= raw[left] {
                left -= 1;
            }
            let mut right = best_d;
            while right < max_dense_d && raw[right + 1] <= raw[right] {
                right += 1;
            }
            let mut vol = 0u64;
            for j in left..=right {
                vol = vol.saturating_add(raw[j]);
            }
            peaks.push(PeakInfo {
                start: left as u64,
                center: best_d as u64,
                stop: right as u64,
                max_height: raw[best_d],
                volume: vol,
            });
        }
    }

    if peaks.is_empty() {
        // Monotonic spectrum (e.g., assembly or ultra-low coverage): no distinct sequencing coverage peak.
        let main_peak = if raw[1] > 0 { 1 } else { 0 };
        return GenomeEstimate {
            unique_kmers,
            haploid_fold_coverage: if unique_kmers > 0 {
                (total_kmers as f64) / (unique_kmers as f64)
            } else {
                0.0
            },
            main_peak,
            genome_size: unique_kmers,
            repeat_size: 0,
            heterozygosity_est: 0.0,
            error_kmers: 0,
            peaks,
        };
    }

    // Select main peak by largest volume (k-mer mass), breaking ties by peak height.
    peaks.sort_by(|a, b| {
        b.volume
            .cmp(&a.volume)
            .then_with(|| b.max_height.cmp(&a.max_height))
    });
    let primary_idx = 0usize;
    let primary = peaks[primary_idx].clone();

    // Check for a heterozygous shoulder/peak at ~0.5x of the primary peak (or 2x if primary is het).
    let mut main_peak_info = primary.clone();
    let mut het_peak_info: Option<PeakInfo> = None;

    for pk in peaks.iter().skip(1) {
        let ratio = (pk.center as f64) / (primary.center as f64);
        if (0.40..=0.60).contains(&ratio) && pk.volume > primary.volume / 50 {
            het_peak_info = Some(pk.clone());
            break;
        }
        if (1.75..=2.25).contains(&ratio) && pk.volume > primary.volume / 3 {
            // The taller peak at 0.5x is the heterozygous peak; the 2x peak is the homozygous peak.
            het_peak_info = Some(primary.clone());
            main_peak_info = pk.clone();
            break;
        }
    }

    // Refine haploid coverage via weighted centroid around the main peak.
    let c_center = main_peak_info.center as usize;
    let half_w = ((c_center as f64) * 0.25).round().max(2.0) as usize;
    let c_lo = c_center.saturating_sub(half_w).max(valley.max(1));
    let c_hi = (c_center + half_w).min(max_dense_d);
    let mut num = 0.0f64;
    let mut den = 0.0f64;
    for j in c_lo..=c_hi {
        let w = raw[j] as f64;
        num += (j as f64) * w;
        den += w;
    }
    let haploid_fold_coverage = if den > 0.0 {
        num / den
    } else {
        main_peak_info.center as f64
    };

    // Error k-mers lie strictly below the error valley.
    let error_cutoff = if let Some(ref hp) = het_peak_info {
        (hp.start as usize).min(valley).max(1)
    } else {
        valley
    };

    let mut error_kmers = 0u64;
    let mut total_solid_kmers = 0u64;
    let repeat_cutoff = ((haploid_fold_coverage * 1.5).round() as u64).max(main_peak_info.stop + 1);
    let mut repeat_solid_kmers = 0u64;

    for (&depth, &cnt) in hist {
        if depth < error_cutoff as u64 {
            error_kmers += cnt;
        } else {
            let mass = depth.saturating_mul(cnt);
            total_solid_kmers = total_solid_kmers.saturating_add(mass);
            if depth >= repeat_cutoff {
                repeat_solid_kmers = repeat_solid_kmers.saturating_add(mass);
            }
        }
    }

    let genome_size = if haploid_fold_coverage > 0.0 {
        ((total_solid_kmers as f64) / haploid_fold_coverage).round() as u64
    } else {
        0
    };
    let repeat_size = if haploid_fold_coverage > 0.0 {
        ((repeat_solid_kmers as f64) / haploid_fold_coverage).round() as u64
    } else {
        0
    };

    // Estimate heterozygosity from het vs hom unique k-mer counts when a 0.5x peak is present.
    let heterozygosity_est = if let Some(ref hp) = het_peak_info {
        let u_het: u64 = (hp.start..=hp.stop)
            .filter_map(|j| raw.get(j as usize).copied())
            .sum();
        let u_hom: u64 = (main_peak_info.start..=main_peak_info.stop)
            .filter_map(|j| raw.get(j as usize).copied())
            .sum();
        let denom = (u_het as f64) + 2.0 * (u_hom as f64);
        if denom > 0.0 && k > 0 {
            let p_het = ((u_het as f64) / denom).clamp(0.0, 0.99);
            1.0 - (1.0 - p_het).powf(1.0 / (k as f64))
        } else {
            0.0
        }
    } else {
        0.0
    };

    peaks.sort_by_key(|p| p.center);

    GenomeEstimate {
        unique_kmers,
        haploid_fold_coverage,
        main_peak: main_peak_info.center,
        genome_size,
        repeat_size,
        heterozygosity_est,
        error_kmers,
        peaks,
    }
}
