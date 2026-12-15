//! `bloomfilter`: Streaming memory-bounded k-mer Bloom filter and counting Bloom filter.
//!
//! Uses Kirsch-Mitzenmacher double hashing (`splitmix64` + `wyhash64`), supports 1-bit standard
//! Bloom filters as well as 2-bit / 4-bit conservative-update counting Bloom filters (`mincount>=2`)
//! to suppress singleton sequencing errors, and provides binary `--save-filter` / `--load-filter`
//! serialization.

use std::fs::File;
use std::io::{BufReader, BufWriter, Read, Write};
use std::path::Path;
use std::sync::Arc;
use std::thread;
use std::time::Instant;

use crate::cli::{expand_ref_paths, ParsedArgs};
use crate::io::{PairInput, PairWriter, SeqReader};
use crate::seq::{for_each_kmer, splitmix64, wyhash64};

const FILTER_MAGIC: &[u8; 8] = b"BBBF0001";
const DEFAULT_MAX_AUTO_BYTES: u64 = 64 * 1024 * 1024;
const MIN_CELLS: u64 = 1024;

/// Fixed-RAM k-mer Bloom filter with 1-bit, 2-bit, or 4-bit cells.
pub struct KmerBloomFilter {
    pub k: usize,
    pub hashes: usize,
    pub bits_per_cell: u8,
    pub mincount: u8,
    pub rcomp: bool,
    pub seed: u64,
    /// Power-of-two number of cells (`cell_mask = num_cells - 1`).
    pub num_cells: u64,
    pub kmers_inserted: u64,
    pub words: Vec<u64>,
}

impl KmerBloomFilter {
    pub fn new(
        k: usize,
        hashes: usize,
        bits_per_cell: u8,
        mincount: u8,
        rcomp: bool,
        seed: u64,
        num_cells: u64,
    ) -> Result<Self, String> {
        if !(1..=31).contains(&k) {
            return Err(format!("bloomfilter requires 1 <= k <= 31 (got {k})"));
        }
        if !matches!(bits_per_cell, 1 | 2 | 4) {
            return Err(format!(
                "bloomfilter supports bits_per_cell of 1, 2, or 4 (got {bits_per_cell})"
            ));
        }
        let cells = num_cells.max(MIN_CELLS).next_power_of_two();
        let total_bits = cells
            .checked_mul(bits_per_cell as u64)
            .ok_or_else(|| "bloomfilter size overflow".to_string())?;
        let num_words = ((total_bits + 63) / 64) as usize;
        Ok(Self {
            k,
            hashes: hashes.clamp(1, 16),
            bits_per_cell,
            mincount: mincount.max(1),
            rcomp,
            seed,
            num_cells: cells,
            kmers_inserted: 0,
            words: vec![0u64; num_words],
        })
    }

    #[inline(always)]
    fn hash_pair(&self, kmer: u64) -> (u64, u64) {
        let h1 = splitmix64(kmer ^ self.seed);
        // Ensure `h2` is odd so it is coprime to any power-of-two `num_cells`.
        let h2 = wyhash64(kmer, self.seed) | 1;
        (h1, h2)
    }

    #[inline(always)]
    fn get_cell(&self, cell_idx: u64) -> u8 {
        match self.bits_per_cell {
            1 => {
                let w = (cell_idx >> 6) as usize;
                let b = (cell_idx & 63) as u32;
                ((self.words[w] >> b) & 1) as u8
            }
            2 => {
                let bit_pos = cell_idx << 1;
                let w = (bit_pos >> 6) as usize;
                let b = (bit_pos & 63) as u32;
                ((self.words[w] >> b) & 0x3) as u8
            }
            4 => {
                let bit_pos = cell_idx << 2;
                let w = (bit_pos >> 6) as usize;
                let b = (bit_pos & 63) as u32;
                ((self.words[w] >> b) & 0xF) as u8
            }
            _ => unreachable!(),
        }
    }

    #[inline(always)]
    fn set_cell(&mut self, cell_idx: u64, val: u8) {
        match self.bits_per_cell {
            1 => {
                let w = (cell_idx >> 6) as usize;
                let b = (cell_idx & 63) as u32;
                if val != 0 {
                    self.words[w] |= 1u64 << b;
                }
            }
            2 => {
                let bit_pos = cell_idx << 1;
                let w = (bit_pos >> 6) as usize;
                let b = (bit_pos & 63) as u32;
                let mask = 0x3u64 << b;
                self.words[w] = (self.words[w] & !mask) | (((val & 0x3) as u64) << b);
            }
            4 => {
                let bit_pos = cell_idx << 2;
                let w = (bit_pos >> 6) as usize;
                let b = (bit_pos & 63) as u32;
                let mask = 0xFu64 << b;
                self.words[w] = (self.words[w] & !mask) | (((val & 0xF) as u64) << b);
            }
            _ => unreachable!(),
        }
    }

    /// Insert a canonical 2-bit k-mer into the Bloom filter (using conservative update for counting cells).
    #[inline]
    pub fn insert_kmer(&mut self, kmer: u64) {
        let mask = self.num_cells - 1;
        let (h1, h2) = self.hash_pair(kmer);
        self.kmers_inserted += 1;

        if self.bits_per_cell == 1 {
            let mut pos = h1 & mask;
            for _ in 0..self.hashes {
                let w = (pos >> 6) as usize;
                let b = (pos & 63) as u32;
                self.words[w] |= 1u64 << b;
                pos = pos.wrapping_add(h2) & mask;
            }
            return;
        }

        let max_val: u8 = (1u8 << self.bits_per_cell) - 1;
        let mut positions = [0u64; 16];
        let mut min_v = max_val;
        let mut pos = h1 & mask;
        for slot in positions.iter_mut().take(self.hashes) {
            *slot = pos;
            let v = self.get_cell(pos);
            if v < min_v {
                min_v = v;
            }
            pos = pos.wrapping_add(h2) & mask;
        }
        if min_v < max_val {
            let target = min_v + 1;
            for &p in positions.iter().take(self.hashes) {
                if self.get_cell(p) == min_v {
                    self.set_cell(p, target);
                }
            }
        }
    }

    /// Insert all valid k-mers from `seq`.
    pub fn insert_seq(&mut self, seq: &[u8]) {
        let k = self.k;
        let rcomp = self.rcomp;
        let full_mask = (1u64 << (2 * k)) - 1;
        for_each_kmer(seq, k, rcomp, full_mask, |_pos, kmer| {
            self.insert_kmer(kmer);
        });
    }

    /// Return the estimated count of `kmer` (minimum cell value across all hash positions).
    #[inline]
    pub fn query_count(&self, kmer: u64) -> u8 {
        let mask = self.num_cells - 1;
        let (h1, h2) = self.hash_pair(kmer);

        if self.bits_per_cell == 1 {
            let mut pos = h1 & mask;
            for _ in 0..self.hashes {
                let w = (pos >> 6) as usize;
                let b = (pos & 63) as u32;
                if ((self.words[w] >> b) & 1) == 0 {
                    return 0;
                }
                pos = pos.wrapping_add(h2) & mask;
            }
            return 1;
        }

        let mut min_v = u8::MAX;
        let mut pos = h1 & mask;
        for _ in 0..self.hashes {
            let v = self.get_cell(pos);
            if v < min_v {
                min_v = v;
                if min_v == 0 {
                    return 0;
                }
            }
            pos = pos.wrapping_add(h2) & mask;
        }
        min_v
    }

    /// Check whether `seq` achieves at least `minhits` k-mer matches (`count >= mincount`).
    #[inline]
    pub fn matches_seq(&self, seq: &[u8], minhits: usize, mincount: u8, consecutive: bool) -> bool {
        let k = self.k;
        if seq.len() < k {
            return false;
        }
        let full_mask = (1u64 << (2 * k)) - 1;
        let mut hits = 0usize;
        let mut run = 0usize;
        let mut matched = false;
        for_each_kmer(seq, k, self.rcomp, full_mask, |_pos, kmer| {
            if matched {
                return;
            }
            if self.query_count(kmer) >= mincount {
                hits += 1;
                run += 1;
                let cur = if consecutive { run } else { hits };
                if cur >= minhits {
                    matched = true;
                }
            } else if consecutive {
                run = 0;
            }
        });
        matched
    }

    /// Fraction of cells with non-zero occupancy.
    pub fn fill_fraction(&self) -> f64 {
        let non_zero: u64 = match self.bits_per_cell {
            1 => self.words.iter().map(|w| w.count_ones() as u64).sum(),
            2 => self
                .words
                .iter()
                .map(|&w| {
                    let nz = (w | (w >> 1)) & 0x5555_5555_5555_5555;
                    nz.count_ones() as u64
                })
                .sum(),
            4 => self
                .words
                .iter()
                .map(|&w| {
                    let nz = (w | (w >> 1) | (w >> 2) | (w >> 3)) & 0x1111_1111_1111_1111;
                    nz.count_ones() as u64
                })
                .sum(),
            _ => 0,
        };
        non_zero as f64 / self.num_cells.max(1) as f64
    }

    /// Serialize the Bloom filter to a compact binary file.
    pub fn save<P: AsRef<Path>>(&self, path: P) -> Result<(), String> {
        let p = path.as_ref();
        if let Some(parent) = p.parent() {
            if !parent.as_os_str().is_empty() {
                std::fs::create_dir_all(parent)
                    .map_err(|e| format!("failed to create dir for '{}': {e}", p.display()))?;
            }
        }
        let f = File::create(p)
            .map_err(|e| format!("failed to create filter file '{}': {e}", p.display()))?;
        let mut w = BufWriter::with_capacity(256 * 1024, f);
        w.write_all(FILTER_MAGIC).map_err(io_err)?;
        w.write_all(&(self.k as u32).to_le_bytes()).map_err(io_err)?;
        w.write_all(&(self.hashes as u32).to_le_bytes()).map_err(io_err)?;
        w.write_all(&(self.bits_per_cell as u32).to_le_bytes()).map_err(io_err)?;
        w.write_all(&(self.mincount as u32).to_le_bytes()).map_err(io_err)?;
        let flags = [self.rcomp as u8, 0, 0, 0];
        w.write_all(&flags).map_err(io_err)?;
        w.write_all(&self.seed.to_le_bytes()).map_err(io_err)?;
        w.write_all(&self.num_cells.to_le_bytes()).map_err(io_err)?;
        w.write_all(&self.kmers_inserted.to_le_bytes()).map_err(io_err)?;
        w.write_all(&(self.words.len() as u64).to_le_bytes()).map_err(io_err)?;
        for &word in &self.words {
            w.write_all(&word.to_le_bytes()).map_err(io_err)?;
        }
        w.flush().map_err(io_err)?;
        Ok(())
    }

    /// Deserialize a Bloom filter saved with `save`.
    pub fn load<P: AsRef<Path>>(path: P) -> Result<Self, String> {
        let p = path.as_ref();
        let f = File::open(p)
            .map_err(|e| format!("failed to open filter file '{}': {e}", p.display()))?;
        let mut r = BufReader::with_capacity(256 * 1024, f);
        let mut magic = [0u8; 8];
        r.read_exact(&mut magic).map_err(io_err)?;
        if &magic != FILTER_MAGIC {
            return Err(format!("invalid bloom filter magic in '{}'", p.display()));
        }
        let k = read_u32(&mut r)? as usize;
        let hashes = read_u32(&mut r)? as usize;
        let bits_per_cell = read_u32(&mut r)? as u8;
        let mincount = read_u32(&mut r)? as u8;
        let mut flags = [0u8; 4];
        r.read_exact(&mut flags).map_err(io_err)?;
        let rcomp = flags[0] != 0;
        let seed = read_u64(&mut r)?;
        let num_cells = read_u64(&mut r)?;
        let kmers_inserted = read_u64(&mut r)?;
        let num_words = read_u64(&mut r)? as usize;

        let mut words = vec![0u64; num_words];
        let mut buf = vec![0u8; 65536];
        let mut word_idx = 0usize;
        while word_idx < num_words {
            let need_words = (num_words - word_idx).min(buf.len() / 8);
            let need_bytes = need_words * 8;
            r.read_exact(&mut buf[..need_bytes]).map_err(io_err)?;
            for i in 0..need_words {
                let off = i * 8;
                words[word_idx + i] = u64::from_le_bytes([
                    buf[off],
                    buf[off + 1],
                    buf[off + 2],
                    buf[off + 3],
                    buf[off + 4],
                    buf[off + 5],
                    buf[off + 6],
                    buf[off + 7],
                ]);
            }
            word_idx += need_words;
        }

        Ok(Self {
            k,
            hashes,
            bits_per_cell,
            mincount,
            rcomp,
            seed,
            num_cells,
            kmers_inserted,
            words,
        })
    }
}

fn io_err(e: std::io::Error) -> String {
    format!("filter I/O error: {e}")
}

fn read_u32<R: Read>(r: &mut R) -> Result<u32, String> {
    let mut b = [0u8; 4];
    r.read_exact(&mut b).map_err(io_err)?;
    Ok(u32::from_le_bytes(b))
}

fn read_u64<R: Read>(r: &mut R) -> Result<u64, String> {
    let mut b = [0u8; 8];
    r.read_exact(&mut b).map_err(io_err)?;
    Ok(u64::from_le_bytes(b))
}

/// Estimate reference base count from file metadata so auto-sizing picks a low-FPR bit array
/// without reading reference files twice.
fn estimate_ref_bases(paths: &[String]) -> u64 {
    let mut est = 0u64;
    for p in paths {
        if let Ok(meta) = std::fs::metadata(p) {
            let sz = meta.len();
            if p.to_ascii_lowercase().ends_with(".gz") {
                est = est.saturating_add(sz.saturating_mul(3));
            } else {
                est = est.saturating_add(sz);
            }
        }
    }
    est.max(4096)
}

pub fn run_bloomfilter(args: &ParsedArgs) -> Result<(), String> {
    if args.kv.contains_key("help") {
        print_help();
        return Ok(());
    }

    let t0 = Instant::now();
    let threads = args.threads()?;
    let zip_level = args.zip_level()?;
    let max_reads = args.max_reads()?;
    let interleaved = args.get_opt_bool(&["interleaved", "int"])?;

    let load_filter_path = args.get_path(&["loadfilter"]);
    let save_filter_path = args.get_path(&["savefilter"]);

    let minhits = args.get_usize(&["minhits"], 3)?.max(1);
    let consecutive = args.get_bool(&["consecutive"], false)?;
    let requireboth = args.get_bool(&["requireboth"], false)?;

    let filter = if let Some(ref load_path) = load_filter_path {
        KmerBloomFilter::load(load_path)?
    } else {
        let k = args.get_usize(&["k"], 31)?;
        let hashes = args.get_usize(&["hashes"], 3)?;
        let rcomp = args.get_bool(&["rcomp"], true)?;
        let seed = args.get_u64(&["seed"], 0)?;
        let mincount = args.get_usize(&["mincount"], 1)?.clamp(1, 15) as u8;

        // Collect reference files from `ref=...` and positionals.
        let mut ref_files: Vec<String> = Vec::new();
        for (_name, spec) in &args.named_refs {
            ref_files.extend(expand_ref_paths(spec)?);
        }
        if let Some(ref_val) = args.get(&["ref"]) {
            ref_files.extend(expand_ref_paths(ref_val)?);
        }
        for pos in &args.positionals {
            if Path::new(pos).exists() {
                ref_files.extend(expand_ref_paths(pos)?);
            }
        }
        if ref_files.is_empty() {
            return Err("bloomfilter requires ref=<fasta> or --load-filter <file>".to_string());
        }

        // Determine bits per cell and total cell count from `bits=`, `mem=`, `cells=`, or auto-size.
        let mut bits_per_cell: u8 = if mincount <= 1 {
            1
        } else if mincount <= 3 {
            2
        } else {
            4
        };
        let mut explicit_total_bits: Option<u64> = None;

        if let Some(bits_raw) = args.get(&["bits"]) {
            let parsed_bits = crate::cli::parse_u64_suffix(bits_raw)
                .ok_or_else(|| format!("invalid bits value '{bits_raw}'"))?;
            if parsed_bits <= 8 && !bits_raw.chars().any(|c| c.is_ascii_alphabetic()) {
                bits_per_cell = match parsed_bits {
                    1 => 1,
                    2 => 2,
                    3 | 4 => 4,
                    _ => 4,
                };
            } else {
                explicit_total_bits = Some(parsed_bits);
            }
        }

        let num_cells: u64 = if let Some(c) = args.get(&["cells"]) {
            crate::cli::parse_u64_suffix(c)
                .ok_or_else(|| format!("invalid cells value '{c}'"))?
        } else if let Some(total_bits) = explicit_total_bits {
            (total_bits / bits_per_cell as u64).max(MIN_CELLS)
        } else if let Some(mem_raw) = args.get(&["mem"]) {
            let mem_bytes = crate::cli::parse_u64_suffix(mem_raw)
                .ok_or_else(|| format!("invalid mem value '{mem_raw}'"))?;
            let max_cells = (mem_bytes.saturating_mul(8)) / (bits_per_cell as u64);
            // Round down to nearest power of two so memory strictly respects the `mem=` bound.
            if max_cells < MIN_CELLS {
                MIN_CELLS
            } else {
                1u64 << (63 - max_cells.leading_zeros())
            }
        } else {
            // Auto-size to target FPR < 0.001 (~36 cells per k-mer for 3 hashes), bounded by 64 MB.
            let est_kmers = estimate_ref_bases(&ref_files);
            let target_cells = est_kmers.saturating_mul(36).next_power_of_two();
            let max_auto_cells = (DEFAULT_MAX_AUTO_BYTES * 8) / (bits_per_cell as u64);
            target_cells.clamp(65_536, max_auto_cells)
        };

        let mut bf = KmerBloomFilter::new(k, hashes, bits_per_cell, mincount, rcomp, seed, num_cells)?;
        for path in &ref_files {
            let mut reader = SeqReader::open(path)
                .map_err(|e| format!("failed to open reference '{path}': {e}"))?;
            while let Some(rec) = reader
                .next_record()
                .map_err(|e| format!("failed to parse reference '{path}': {e}"))?
            {
                bf.insert_seq(&rec.seq);
            }
        }
        bf
    };

    let build_secs = t0.elapsed().as_secs_f64();

    if let Some(ref save_path) = save_filter_path {
        filter.save(save_path)?;
    }

    let in1 = match args.get_path(&["in", "in1"]) {
        Some(p) => p,
        None => {
            if save_filter_path.is_some() {
                eprintln!(
                    "[bloomfilter-rs] built & saved filter k={} hashes={} bpc={} cells={} ram={:.2}MB fill={:.3}% time={:.3}s",
                    filter.k,
                    filter.hashes,
                    filter.bits_per_cell,
                    filter.num_cells,
                    (filter.words.len() * 8) as f64 / (1024.0 * 1024.0),
                    filter.fill_fraction() * 100.0,
                    build_secs
                );
                return Ok(());
            }
            return Err("bloomfilter requires in=<reads.fq> (or --save-filter <path>)".to_string());
        }
    };

    let in2 = args.get_path(&["in2"]);
    let outm1 = args.get_path(&["outm", "outm1", "out", "out1"]);
    let outm2 = args.get_path(&["outm2", "out2"]);
    let outu1 = args.get_path(&["outu", "outu1"]);
    let outu2 = args.get_path(&["outu2"]);

    let mincount_query = match args.get(&["mincount"]) {
        Some(v) => v
            .parse::<usize>()
            .map_err(|_| format!("invalid mincount '{v}'"))?
            .clamp(1, 15) as u8,
        None => filter.mincount,
    };

    let filter = Arc::new(filter);

    let mut outm_writer = match outm1 {
        Some(ref p1) => Some(
            PairWriter::open(p1, outm2.as_deref(), zip_level)
                .map_err(|e| format!("failed to open outm '{p1}': {e}"))?,
        ),
        None => None,
    };
    let mut outu_writer = match outu1 {
        Some(ref p1) => Some(
            PairWriter::open(p1, outu2.as_deref(), zip_level)
                .map_err(|e| format!("failed to open outu '{p1}': {e}"))?,
        ),
        None => None,
    };

    let mut input = PairInput::open(&in1, in2.as_deref(), interleaved, max_reads)
        .map_err(|e| format!("failed to open input '{in1}': {e}"))?;

    let mut total_reads = 0u64;
    let mut total_bases = 0u64;
    let mut matched_reads = 0u64;
    let mut matched_bases = 0u64;

    const BATCH_SIZE: usize = 8192;

    loop {
        let batch = input
            .next_batch(BATCH_SIZE)
            .map_err(|e| format!("read error: {e}"))?;
        if batch.is_empty() {
            break;
        }

        let flags: Vec<bool> = if threads <= 1 || batch.len() < 256 {
            batch
                .iter()
                .map(|u| {
                    let m1 = filter.matches_seq(&u.r1.seq, minhits, mincount_query, consecutive);
                    match &u.r2 {
                        None => m1,
                        Some(r2) => {
                            if requireboth {
                                m1 && filter.matches_seq(&r2.seq, minhits, mincount_query, consecutive)
                            } else {
                                m1 || filter.matches_seq(&r2.seq, minhits, mincount_query, consecutive)
                            }
                        }
                    }
                })
                .collect()
        } else {
            let chunk_size = (batch.len() + threads - 1) / threads;
            thread::scope(|s| {
                let mut handles = Vec::with_capacity(threads);
                for chunk in batch.chunks(chunk_size) {
                    let bf = Arc::clone(&filter);
                    handles.push(s.spawn(move || {
                        let mut out = Vec::with_capacity(chunk.len());
                        for u in chunk {
                            let m1 = bf.matches_seq(&u.r1.seq, minhits, mincount_query, consecutive);
                            let matched = match &u.r2 {
                                None => m1,
                                Some(r2) => {
                                    if requireboth {
                                        m1 && bf.matches_seq(&r2.seq, minhits, mincount_query, consecutive)
                                    } else {
                                        m1 || bf.matches_seq(&r2.seq, minhits, mincount_query, consecutive)
                                    }
                                }
                            };
                            out.push(matched);
                        }
                        out
                    }));
                }
                let mut merged = Vec::with_capacity(batch.len());
                for h in handles {
                    merged.extend(h.join().expect("worker panicked"));
                }
                merged
            })
        };

        for (unit, is_match) in batch.iter().zip(flags.into_iter()) {
            let n_reads = if unit.r2.is_some() { 2u64 } else { 1u64 };
            let n_bases = unit.r1.seq.len() as u64
                + unit.r2.as_ref().map_or(0u64, |r| r.seq.len() as u64);
            total_reads += n_reads;
            total_bases += n_bases;

            if is_match {
                matched_reads += n_reads;
                matched_bases += n_bases;
                if let Some(ref mut w) = outm_writer {
                    w.write_unit(unit).map_err(|e| format!("write error: {e}"))?;
                }
            } else if let Some(ref mut w) = outu_writer {
                w.write_unit(unit).map_err(|e| format!("write error: {e}"))?;
            }
        }
    }

    if let Some(ref mut w) = outm_writer {
        w.finish().map_err(|e| format!("flush error: {e}"))?;
    }
    if let Some(ref mut w) = outu_writer {
        w.finish().map_err(|e| format!("flush error: {e}"))?;
    }

    let elapsed = t0.elapsed().as_secs_f64();
    let pct = if total_reads > 0 {
        100.0 * matched_reads as f64 / total_reads as f64
    } else {
        0.0
    };
    eprintln!(
        "[bloomfilter-rs] k={} hashes={} bpc={} mincount={} cells={} ram={:.2}MB fill={:.3}% threads={} build={:.3}s total={:.3}s reads={} bases={} matched={} ({:.2}%) matched_bases={}",
        filter.k,
        filter.hashes,
        filter.bits_per_cell,
        mincount_query,
        filter.num_cells,
        (filter.words.len() * 8) as f64 / (1024.0 * 1024.0),
        filter.fill_fraction() * 100.0,
        threads,
        build_secs,
        elapsed,
        total_reads,
        total_bases,
        matched_reads,
        pct,
        matched_bases
    );

    Ok(())
}

fn print_help() {
    eprintln!(
        "bloomfilter (bbsplit-rs) - Streaming memory-bounded k-mer Bloom filter\n\
         \n\
         Usage:\n\
           bloomfilter ref=host.fa in=r1.fq [in2=r2.fq] outm=matched.fq.gz outu=clean.fq.gz\n\
           bloomfilter ref=host.fa --save-filter host.bf\n\
           bloomfilter --load-filter host.bf in=r1.fq outm=matched.fq outu=clean.fq\n\
         \n\
         Options:\n\
           ref=<fa,fa|fq>        Reference genomes or reads to index\n\
           in=<fq> [in2=<fq>]    Input reads to filter\n\
           outm=<fq> [outm2=<fq>] Matched reads (alias: out=/out2=)\n\
           outu=<fq> [outu2=<fq>] Unmatched reads\n\
           k=31                  K-mer length (1..31)\n\
           hashes=3              Double-hash probes per k-mer\n\
           minhits=3             Minimum k-mer hits per read\n\
           mincount=1            Minimum k-mer multiplicity (>=2 enables counting Bloom filter)\n\
           mem=<size>            Fixed RAM budget (e.g. 64m, 256m, 1g)\n\
           bits=<N>              Bits per cell (1/2/4) or total bit array size (>8)\n\
           cells=<N>             Explicit cell count\n\
           requireboth=f         Require both mates in a pair to match\n\
           --save-filter <path>  Serialize Bloom filter to binary file\n\
           --load-filter <path>  Load prebuilt Bloom filter from binary file\n\
           t=<N>                 Worker threads"
    );
}
