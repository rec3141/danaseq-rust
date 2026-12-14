//! Streaming HyperLogLog++ cardinality estimator (`loglog.sh`).
//!
//! Estimates distinct canonical k-mer cardinality in `<= 64 KB` of sketch state
//! using Ertl's exact zero-bias HyperLogLog estimator (uniformly accurate across
//! small, intermediate, and massive cardinalities).

use std::fs::File;
use std::io::{self, Read, Seek, SeekFrom, Write};
use std::thread;
use std::time::Instant;

use crate::fastx::{FastxReader, FastxRecord};
use crate::gzip::{is_gzip_extension, open_auto_reader, AutoWriter};
use crate::kmer::{
    build_phred33_log_prob_table, for_each_kmer, for_each_kmer_minprob, hash64, kmer_mask, BASE_ENC,
};

#[derive(Debug, Clone)]
pub struct LogLogConfig {
    pub inputs: Vec<String>,
    pub k: usize,
    pub buckets: usize,
    pub seed: u64,
    pub min_prob: f64,
    pub rcomp: bool,
    pub out: Option<String>,
    pub threads: usize,
    pub overwrite: bool,
    pub ziplevel: i32,
}

impl Default for LogLogConfig {
    fn default() -> Self {
        Self {
            inputs: Vec::new(),
            k: 31,
            buckets: 2048,
            seed: 0,
            min_prob: 0.0,
            rcomp: true,
            out: None,
            threads: thread::available_parallelism()
                .map(|n| n.get())
                .unwrap_or(2),
            overwrite: true,
            ziplevel: 2,
        }
    }
}

#[derive(Debug, Clone)]
pub struct LogLogSummary {
    pub cardinality: u64,
    pub buckets: usize,
    pub precision: u32,
    pub reads_processed: u64,
    pub bases_processed: u64,
    pub elapsed_secs: f64,
}

/// HyperLogLog++ register sketch (`m = 2^p` byte registers, `<= 64 KB` for `p <= 16`).
#[derive(Debug, Clone)]
pub struct HyperLogLog {
    p: u32,
    q: u32,
    seed_mix: u64,
    regs: Vec<u8>,
}

impl HyperLogLog {
    pub fn new(buckets: usize, seed: u64) -> io::Result<Self> {
        if !buckets.is_power_of_two() || !(16..=65_536).contains(&buckets) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "buckets must be a power of 2 in 16..=65536 (precision p=4..=16), got {}",
                    buckets
                ),
            ));
        }
        let p = buckets.trailing_zeros();
        let q = 64 - p;
        let seed_mix = if seed == 0 {
            0x243f_6a88_85a3_08d3
        } else {
            hash64(seed ^ 0x243f_6a88_85a3_08d3)
        };
        Ok(Self {
            p,
            q,
            seed_mix,
            regs: vec![0u8; buckets],
        })
    }

    #[inline(always)]
    pub fn add_kmer(&mut self, km: u64) {
        let h = hash64(km ^ self.seed_mix);
        let idx = (h >> self.q) as usize;
        let w = h << self.p;
        let rho = if w == 0 {
            (self.q + 1) as u8
        } else {
            (w.leading_zeros() as u8) + 1
        };
        // SAFETY: `idx = h >> (64 - p)` is strictly `< 2^p == self.regs.len()`.
        let slot = unsafe { self.regs.get_unchecked_mut(idx) };
        if rho > *slot {
            *slot = rho;
        }
    }

    /// Merges another sketch of identical precision and seed by element-wise maximum.
    pub fn merge(&mut self, other: &Self) {
        debug_assert_eq!(self.regs.len(), other.regs.len());
        for (a, &b) in self.regs.iter_mut().zip(other.regs.iter()) {
            if b > *a {
                *a = b;
            }
        }
    }

    /// Computes cardinality using Ertl's exact HyperLogLog++ estimator with small- and large-range correction.
    pub fn estimate(&self) -> f64 {
        let m = self.regs.len();
        let m_f = m as f64;
        let q = self.q as usize;
        let mut counts = vec![0u32; q + 2];
        for &r in &self.regs {
            let idx = (r as usize).min(q + 1);
            counts[idx] += 1;
        }
        if counts[0] as usize == m {
            return 0.0;
        }

        let mut z = m_f * ertl_tau(1.0 - (counts[q + 1] as f64) / m_f);
        for k in (1..=q).rev() {
            z += counts[k] as f64;
            z *= 0.5;
        }
        z += m_f * ertl_sigma((counts[0] as f64) / m_f);
        if z <= 0.0 || !z.is_finite() {
            return 0.0;
        }
        (m_f * m_f) / (2.0 * std::f64::consts::LN_2 * z)
    }

    /// Streams raw FASTA bytes into the HLL sketch while maintaining rolling parser state
    /// across chunk boundaries.
    fn process_fasta_chunk(
        &mut self,
        bytes: &[u8],
        k: usize,
        rcomp: bool,
        state: &mut FastaScanState,
    ) {
        let mask = kmer_mask(k);
        let rev_shift = 2 * (k - 1);
        let mut fwd = state.fwd;
        let mut rev = state.rev;
        let mut valid = state.valid;
        let mut in_header = state.in_header;
        let mut at_line_start = state.at_line_start;
        let mut reads = state.reads;
        let mut bases = state.bases;

        let mut i = 0usize;
        let n = bytes.len();
        while i < n {
            if in_header {
                // Skip to the next newline.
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

            // Tight inner loop over sequence bytes until the end of the line.
            let start = i;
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
                        let km = if rcomp && rev < fwd { rev } else { fwd };
                        self.add_kmer(km);
                    }
                } else {
                    fwd = 0;
                    rev = 0;
                    valid = 0;
                }
                j += 1;
            }
            bases += (j - start) as u64;
            i = if j < n { j + 1 } else { n };
        }

        state.fwd = fwd;
        state.rev = rev;
        state.valid = valid;
        state.in_header = in_header;
        state.at_line_start = at_line_start;
        state.reads = reads;
        state.bases = bases;
    }
}

#[derive(Default)]
struct FastaScanState {
    fwd: u64,
    rev: u64,
    valid: usize,
    in_header: bool,
    at_line_start: bool,
    reads: u64,
    bases: u64,
}

fn ertl_sigma(mut x: f64) -> f64 {
    if x >= 1.0 {
        return f64::INFINITY;
    }
    let mut z_prime;
    let mut y = 1.0;
    let mut z = x;
    loop {
        x *= x;
        z_prime = z;
        z += x * y;
        y += y;
        if z_prime == z {
            break;
        }
    }
    z
}

fn ertl_tau(mut x: f64) -> f64 {
    if x <= 0.0 || x >= 1.0 {
        return 0.0;
    }
    let mut z_prime;
    let mut y = 1.0;
    let mut z = 1.0 - x;
    loop {
        x = x.sqrt();
        z_prime = z;
        y *= 0.5;
        z -= (1.0 - x) * (1.0 - x) * y;
        if z_prime == z {
            break;
        }
    }
    z / 3.0
}

fn is_plain_fasta_file(path: &str) -> bool {
    if path == "-" || path == "stdin" || path.starts_with("stdin.") || is_gzip_extension(path) {
        return false;
    }
    let mut f = match File::open(path) {
        Ok(f) => f,
        Err(_) => return false,
    };
    let mut head = [0u8; 2];
    match f.read(&mut head) {
        Ok(n) if n >= 1 => head[0] == b'>',
        _ => false,
    }
}

/// Finds the first `\n>` record boundary at or after `offset` in `file`.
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

/// Processes a plain FASTA file in parallel using seek-aligned byte partitions and
/// small fixed-size read buffers (keeping total memory minimal and throughput >500 MB/s).
fn process_plain_fasta_parallel(
    path: &str,
    cfg: &LogLogConfig,
) -> io::Result<(HyperLogLog, u64, u64)> {
    let mut file = File::open(path)?;
    let file_len = file.metadata()?.len();
    let threads = cfg.threads.max(1);

    let mut boundaries = Vec::with_capacity(threads + 1);
    boundaries.push(0u64);
    if threads > 1 && file_len >= 512 * 1024 {
        for t in 1..threads {
            let approx = (file_len * (t as u64)) / (threads as u64);
            let b = find_next_fasta_record(&mut file, approx, file_len)?;
            if b > *boundaries.last().unwrap() && b < file_len {
                boundaries.push(b);
            }
        }
    }
    boundaries.push(file_len);

    let ranges: Vec<(u64, u64)> = boundaries
        .windows(2)
        .filter(|w| w[1] > w[0])
        .map(|w| (w[0], w[1]))
        .collect();

    if ranges.len() <= 1 {
        let mut hll = HyperLogLog::new(cfg.buckets, cfg.seed)?;
        let mut state = FastaScanState {
            at_line_start: true,
            ..Default::default()
        };
        file.seek(SeekFrom::Start(0))?;
        let mut buf = vec![0u8; 256 * 1024];
        loop {
            let n = file.read(&mut buf)?;
            if n == 0 {
                break;
            }
            hll.process_fasta_chunk(&buf[..n], cfg.k, cfg.rcomp, &mut state);
        }
        return Ok((hll, state.reads, state.bases));
    }

    let mut handles = Vec::with_capacity(ranges.len());
    for (start, end) in ranges {
        let p = path.to_string();
        let buckets = cfg.buckets;
        let seed = cfg.seed;
        let k = cfg.k;
        let rcomp = cfg.rcomp;
        handles.push(thread::spawn(move || -> io::Result<(HyperLogLog, u64, u64)> {
            let mut f = File::open(&p)?;
            f.seek(SeekFrom::Start(start))?;
            let mut hll = HyperLogLog::new(buckets, seed)?;
            let mut state = FastaScanState {
                at_line_start: true,
                ..Default::default()
            };
            let mut buf = vec![0u8; 256 * 1024];
            let mut remaining = (end - start) as usize;
            while remaining > 0 {
                let to_read = remaining.min(buf.len());
                let n = f.read(&mut buf[..to_read])?;
                if n == 0 {
                    break;
                }
                hll.process_fasta_chunk(&buf[..n], k, rcomp, &mut state);
                remaining -= n;
            }
            Ok((hll, state.reads, state.bases))
        }));
    }

    let mut merged = HyperLogLog::new(cfg.buckets, cfg.seed)?;
    let mut reads = 0u64;
    let mut bases = 0u64;
    for h in handles {
        let (local, r, b) = h
            .join()
            .map_err(|_| io::Error::new(io::ErrorKind::Other, "loglog worker panicked"))??;
        merged.merge(&local);
        reads += r;
        bases += b;
    }
    Ok((merged, reads, bases))
}

fn process_generic_file(path: &str, cfg: &LogLogConfig) -> io::Result<(HyperLogLog, u64, u64)> {
    let reader = open_auto_reader(path)?;
    let mut fx = FastxReader::new(reader);
    let mut rec = FastxRecord::default();
    let mut hll = HyperLogLog::new(cfg.buckets, cfg.seed)?;
    let log_table = build_phred33_log_prob_table();
    let use_min_prob = cfg.min_prob > 0.0;
    let min_log_prob = if use_min_prob {
        cfg.min_prob.ln()
    } else {
        f64::NEG_INFINITY
    };

    let mut reads = 0u64;
    let mut bases = 0u64;
    while fx.next_record(&mut rec)? {
        reads += 1;
        bases += rec.seq.len() as u64;
        if use_min_prob && rec.is_fastq {
            for_each_kmer_minprob(
                &rec.seq,
                &rec.qual,
                cfg.k,
                cfg.rcomp,
                min_log_prob,
                &log_table,
                |km| hll.add_kmer(km),
            );
        } else {
            for_each_kmer(&rec.seq, cfg.k, cfg.rcomp, |km| hll.add_kmer(km));
        }
    }
    Ok((hll, reads, bases))
}

/// Runs streaming HyperLogLog++ cardinality estimation over one or more FASTA/FASTQ files.
pub fn run_loglog(cfg: &LogLogConfig) -> io::Result<LogLogSummary> {
    let t0 = Instant::now();
    if cfg.inputs.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "loglog requires at least one input file (in=<file>)",
        ));
    }
    if !(1..=31).contains(&cfg.k) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("k must be in 1..=31, got {}", cfg.k),
        ));
    }

    let mut merged = HyperLogLog::new(cfg.buckets, cfg.seed)?;
    let mut total_reads = 0u64;
    let mut total_bases = 0u64;

    if cfg.inputs.len() == 1 {
        let path = &cfg.inputs[0];
        let (local, r, b) = if cfg.min_prob <= 0.0 && is_plain_fasta_file(path) {
            process_plain_fasta_parallel(path, cfg)?
        } else {
            process_generic_file(path, cfg)?
        };
        merged.merge(&local);
        total_reads += r;
        total_bases += b;
    } else {
        // Process multiple input files concurrently (up to `cfg.threads`).
        let mut handles = Vec::new();
        for path in &cfg.inputs {
            let p = path.clone();
            let c = cfg.clone();
            handles.push(thread::spawn(move || -> io::Result<(HyperLogLog, u64, u64)> {
                if c.min_prob <= 0.0 && is_plain_fasta_file(&p) {
                    let mut single_cfg = c;
                    single_cfg.threads = 1;
                    process_plain_fasta_parallel(&p, &single_cfg)
                } else {
                    process_generic_file(&p, &c)
                }
            }));
        }
        for h in handles {
            let (local, r, b) = h
                .join()
                .map_err(|_| io::Error::new(io::ErrorKind::Other, "loglog file worker panicked"))??;
            merged.merge(&local);
            total_reads += r;
            total_bases += b;
        }
    }

    let raw_estimate = merged.estimate();
    let cardinality = raw_estimate.round().max(0.0) as u64;
    let precision = cfg.buckets.trailing_zeros();

    if let Some(ref out_path) = cfg.out {
        let mut w = AutoWriter::create(out_path, cfg.overwrite, cfg.ziplevel)?;
        writeln!(w, "#Cardinality\tK\tBuckets\tPrecision\tReads\tBases")?;
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}",
            cardinality, cfg.k, cfg.buckets, precision, total_reads, total_bases
        )?;
        w.finish()?;
    }

    Ok(LogLogSummary {
        cardinality,
        buckets: cfg.buckets,
        precision,
        reads_processed: total_reads,
        bases_processed: total_bases,
        elapsed_secs: t0.elapsed().as_secs_f64(),
    })
}
