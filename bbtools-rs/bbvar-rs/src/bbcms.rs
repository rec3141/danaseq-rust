//! `bbcms` (`bbcms.sh`): fixed-memory lock-free packed Count-Min Sketch k-mer
//! error correction and low-depth sequencing-noise read filtering.

use std::fs::File;
use std::io::{BufWriter, Write};
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::Instant;

use crate::cli::{filter_null_path, ParsedArgs};
use crate::fastq::{PairedSeqReader, ReadRecord, ReadUnit, SeqWriter};

/// Configuration for `bbcms`.
#[derive(Debug, Clone)]
pub struct BbcmsConfig {
    pub in1: String,
    pub in2: Option<String>,
    pub out1: Option<String>,
    pub out2: Option<String>,
    pub outm1: Option<String>,
    pub outm2: Option<String>,
    pub khist: Option<String>,
    pub k: usize,
    pub mincount: u32,
    pub hcf: f64,
    pub ecc: bool,
    pub bits: u32,
    pub hashes: usize,
    pub mem_bytes: usize,
    pub requireboth: bool,
    pub interleaved: bool,
    pub zip_level: i32,
    pub max_reads: Option<usize>,
    pub threads: usize,
    pub quiet: bool,
}

impl BbcmsConfig {
    pub fn from_args(args: &ParsedArgs) -> Result<Self, String> {
        let in1 = args
            .get(&["in", "in1"])
            .map(str::to_string)
            .or_else(|| args.positionals.first().cloned())
            .ok_or_else(|| "bbcms requires in=<fastq|fasta[.gz]>".to_string())?;
        let in2 = filter_null_path(args.get(&["in2"]).map(str::to_string));
        let out1 = filter_null_path(args.get(&["out", "out1", "outu", "outu1"]).map(str::to_string));
        let out2 = filter_null_path(args.get(&["out2", "outu2"]).map(str::to_string));
        let outm1 = filter_null_path(
            args.get(&["outm", "outm1", "outb", "outb1", "outbad", "outlow"])
                .map(str::to_string),
        );
        let outm2 = filter_null_path(
            args.get(&["outm2", "outb2", "outbad2", "outlow2"])
                .map(str::to_string),
        );
        let khist = filter_null_path(args.get(&["khist", "hist"]).map(str::to_string));

        let k = args.get_usize(&["k"], 31)?;
        if k == 0 || k > 31 {
            return Err(format!("bbcms k must be in 1..=31, got {k}"));
        }
        let mincount = args.get_u32(&["mincount"], 2)?;
        let hcf = args.get_f64(&["hcf", "highcountfraction"], 0.4)?;
        let ecc = args.get_bool(&["ecc"], true)?;
        let bits = args.get_u32(&["bits"], 4)?;
        if !matches!(bits, 2 | 4 | 8) {
            return Err(format!("bbcms bits must be 2, 4, or 8, got {bits}"));
        }
        let hashes = args.get_usize(&["hashes"], 3)?.clamp(1, 8);
        let mem_bytes = args.mem_bytes(256 * 1024 * 1024)?.max(64 * 1024);
        let requireboth = args.get_bool(&["requireboth"], true)?;
        let interleaved = args.get_opt_bool(&["interleaved", "int"])?.unwrap_or(false);
        let zip_level = args.zip_level()?;
        let max_reads = args.max_reads()?;
        let threads = args.threads()?;
        let quiet = args.get_bool(&["quiet", "q"], false)?;

        Ok(Self {
            in1,
            in2,
            out1,
            out2,
            outm1,
            outm2,
            khist,
            k,
            mincount,
            hcf,
            ecc,
            bits,
            hashes,
            mem_bytes,
            requireboth,
            interleaved,
            zip_level,
            max_reads,
            threads,
            quiet,
        })
    }
}

/// Per-hash independent mixing seeds.
const HASH_SEEDS: [u64; 8] = [
    0x9E37_79B9_7F4A_7C15,
    0xBF58_476D_1CE4_E5B9,
    0x94D0_49BB_1331_11EB,
    0xA076_1D64_78BD_642F,
    0xE703_7ED1_A0B4_28DB,
    0x8EBC_6AF0_9C88_C6E3,
    0x5899_65CC_7537_4CC3,
    0x1D8E_4E27_C47D_124F,
];

#[inline(always)]
fn mix64(mut x: u64) -> u64 {
    x ^= x >> 30;
    x = x.wrapping_mul(0xBF58_476D_1CE4_E5B9);
    x ^= x >> 27;
    x = x.wrapping_mul(0x94D0_49BB_1331_11EB);
    x ^ (x >> 31)
}

#[inline(always)]
fn reduce_range(hash: u64, n: usize) -> usize {
    (((hash as u128) * (n as u128)) >> 64) as usize
}

/// Lock-free atomic bit-packed Count-Min Sketch (2-, 4-, or 8-bit saturating counters).
///
/// For `bits=4`, stores 16 counters per `AtomicU64` (2 counters per byte) with zero
/// dynamic allocations beyond the fixed memory budget.
pub struct PackedCms {
    words: Vec<AtomicU64>,
    bits: u32,
    mask: u64,
    max_val: u8,
    cells_per_word: usize,
    hashes: usize,
    cells_per_row: usize,
}

impl PackedCms {
    pub fn new(mem_bytes: usize, bits: u32, hashes: usize) -> Self {
        let cells_per_word = (64 / bits) as usize;
        let total_words = (mem_bytes / 8).max(hashes * 16);
        let words_per_row = (total_words / hashes).max(16);
        let actual_words = words_per_row * hashes;
        let cells_per_row = words_per_row * cells_per_word;
        let mut words = Vec::with_capacity(actual_words);
        words.resize_with(actual_words, || AtomicU64::new(0));
        let mask = (1u64 << bits) - 1;
        let max_val = mask as u8;
        Self {
            words,
            bits,
            mask,
            max_val,
            cells_per_word,
            hashes,
            cells_per_row,
        }
    }

    pub fn memory_bytes(&self) -> usize {
        self.words.len() * 8
    }

    pub fn total_cells(&self) -> usize {
        self.cells_per_row * self.hashes
    }

    #[inline(always)]
    fn cell_index(&self, kmer: u64, row: usize) -> (usize, u32) {
        let h = mix64(kmer ^ HASH_SEEDS[row]);
        let local_cell = reduce_range(h, self.cells_per_row);
        let global_cell = row * self.cells_per_row + local_cell;
        let word_idx = global_cell / self.cells_per_word;
        let shift = ((global_cell % self.cells_per_word) as u32) * self.bits;
        (word_idx, shift)
    }

    #[inline(always)]
    fn load_cell(&self, word_idx: usize, shift: u32) -> u8 {
        ((self.words[word_idx].load(Ordering::Relaxed) >> shift) & self.mask) as u8
    }

    /// Queries the Count-Min estimate (minimum across all hash rows) for a canonical k-mer.
    #[inline]
    pub fn query(&self, kmer: u64) -> u8 {
        let mut min_v = self.max_val;
        for row in 0..self.hashes {
            let (wi, sh) = self.cell_index(kmer, row);
            let v = self.load_cell(wi, sh);
            if v < min_v {
                min_v = v;
                if min_v == 0 {
                    return 0;
                }
            }
        }
        min_v
    }

    /// Inserts a canonical k-mer using lock-free conservative update.
    #[inline]
    pub fn insert(&self, kmer: u64) {
        let mut locs = [(0usize, 0u32); 8];
        let mut vals = [0u8; 8];
        let mut min_v = self.max_val;

        for row in 0..self.hashes {
            let (wi, sh) = self.cell_index(kmer, row);
            let v = self.load_cell(wi, sh);
            locs[row] = (wi, sh);
            vals[row] = v;
            if v < min_v {
                min_v = v;
            }
        }

        if min_v >= self.max_val {
            return;
        }

        let target = min_v + 1;
        for row in 0..self.hashes {
            if vals[row] == min_v {
                let (wi, sh) = locs[row];
                let slot_mask = self.mask << sh;
                let cell = &self.words[wi];
                let mut cur_word = cell.load(Ordering::Relaxed);
                loop {
                    let cur_val = ((cur_word >> sh) & self.mask) as u8;
                    if cur_val >= target {
                        break;
                    }
                    let next_word = (cur_word & !slot_mask) | ((target as u64) << sh);
                    match cell.compare_exchange_weak(
                        cur_word,
                        next_word,
                        Ordering::Relaxed,
                        Ordering::Relaxed,
                    ) {
                        Ok(_) => break,
                        Err(actual) => cur_word = actual,
                    }
                }
            }
        }
    }
}

/// Encodes ASCII DNA base into 2-bit code (`A=0, C=1, G=2, T=3`), returning `None` for ambiguous bases.
#[inline(always)]
fn base_to_2bit(b: u8) -> Option<u64> {
    match b {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' => Some(3),
        _ => None,
    }
}

const BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];

/// Inserts all valid canonical k-mers of `seq` into `cms` in O(len).
fn count_seq_kmers(seq: &[u8], k: usize, cms: &PackedCms) {
    if seq.len() < k {
        return;
    }
    let mask = (1u64 << (2 * k)) - 1;
    let rc_shift = 2 * (k - 1);
    let mut fwd = 0u64;
    let mut rev = 0u64;
    let mut valid = 0usize;

    for &b in seq {
        if let Some(code) = base_to_2bit(b) {
            fwd = ((fwd << 2) | code) & mask;
            rev = (rev >> 2) | ((code ^ 3) << rc_shift);
            valid += 1;
            if valid >= k {
                cms.insert(fwd.min(rev));
            }
        } else {
            fwd = 0;
            rev = 0;
            valid = 0;
        }
    }
}

/// Populates `counts` with the CMS count for each k-mer starting at `0..=seq.len()-k`.
/// Ambiguous k-mers containing non-ACGT bases are recorded as `u8::MAX` sentinel (or 0 in valid flag).
fn query_seq_profile(seq: &[u8], k: usize, cms: &PackedCms, counts: &mut Vec<u8>, valid_flags: &mut Vec<bool>) {
    counts.clear();
    valid_flags.clear();
    if seq.len() < k {
        return;
    }
    let n_kmers = seq.len() - k + 1;
    counts.resize(n_kmers, 0);
    valid_flags.resize(n_kmers, false);

    let mask = (1u64 << (2 * k)) - 1;
    let rc_shift = 2 * (k - 1);
    let mut fwd = 0u64;
    let mut rev = 0u64;
    let mut valid = 0usize;

    for (idx, &b) in seq.iter().enumerate() {
        if let Some(code) = base_to_2bit(b) {
            fwd = ((fwd << 2) | code) & mask;
            rev = (rev >> 2) | ((code ^ 3) << rc_shift);
            valid += 1;
            if valid >= k {
                let start = idx + 1 - k;
                counts[start] = cms.query(fwd.min(rev));
                valid_flags[start] = true;
            }
        } else {
            fwd = 0;
            rev = 0;
            valid = 0;
        }
    }
}

/// Evaluates all k-mers overlapping `pos` (indices `lo..=hi`) if `seq[pos]` were replaced by `alt_base`.
/// Returns `(anchor_count, min_count, sum_count, valid_count)` where `anchor_count` is the count
/// of the specific k-mer at `anchor_kmer_idx`.
fn eval_candidate_sub(
    seq: &[u8],
    pos: usize,
    alt_base: u8,
    anchor_kmer_idx: usize,
    k: usize,
    cms: &PackedCms,
    out_counts: &mut Vec<u8>,
) -> (u8, u8, u32, usize) {
    let n_kmers = seq.len() - k + 1;
    let lo = pos.saturating_sub(k - 1);
    let hi = pos.min(n_kmers - 1);
    let span_end = hi + k;

    out_counts.clear();
    out_counts.resize(hi - lo + 1, 0);

    let mask = (1u64 << (2 * k)) - 1;
    let rc_shift = 2 * (k - 1);
    let mut fwd = 0u64;
    let mut rev = 0u64;
    let mut valid = 0usize;

    let mut min_c = u8::MAX;
    let mut sum_c = 0u32;
    let mut valid_c = 0usize;
    let mut anchor_c = 0u8;

    for idx in lo..span_end {
        let b = if idx == pos { alt_base } else { seq[idx] };
        if let Some(code) = base_to_2bit(b) {
            fwd = ((fwd << 2) | code) & mask;
            rev = (rev >> 2) | ((code ^ 3) << rc_shift);
            valid += 1;
            if valid >= k {
                let k_idx = idx + 1 - k;
                let c = cms.query(fwd.min(rev));
                out_counts[k_idx - lo] = c;
                if k_idx == anchor_kmer_idx {
                    anchor_c = c;
                }
                if c < min_c {
                    min_c = c;
                }
                sum_c += c as u32;
                valid_c += 1;
            }
        } else {
            fwd = 0;
            rev = 0;
            valid = 0;
        }
    }

    if valid_c == 0 {
        min_c = 0;
    }
    (anchor_c, min_c, sum_c, valid_c)
}

/// Performs single-base substitution error correction on `rec` using `cms` support.
/// Returns the number of bases corrected.
fn correct_read(
    rec: &mut ReadRecord,
    k: usize,
    min_solid: u8,
    cms: &PackedCms,
    counts: &mut Vec<u8>,
    valid_flags: &mut Vec<bool>,
    tmp_counts: &mut Vec<u8>,
    best_counts: &mut Vec<u8>,
) -> usize {
    let seq_len = rec.seq.len();
    if seq_len < k + 1 {
        return 0;
    }
    query_seq_profile(&rec.seq, k, cms, counts, valid_flags);
    let n_kmers = counts.len();
    let max_corr = (seq_len / 20).clamp(1, 6);
    let mut total_corr = 0usize;

    // Require solid anchor to be meaningfully higher than error k-mer.
    let solid_floor = min_solid.max(3);

    for _round in 0..2 {
        let mut round_corr = 0usize;

        // Forward pass: solid anchor on the left (`i - 1`), dip at `i` -> error candidate at `p = i + k - 1`.
        for i in 1..n_kmers {
            if total_corr >= max_corr {
                break;
            }
            let left_c = counts[i - 1];
            let cur_c = counts[i];
            if !valid_flags[i - 1] || left_c < solid_floor {
                continue;
            }
            let is_dip = !valid_flags[i] || (cur_c < min_solid) || ((cur_c as u16) * 3 <= left_c as u16 && cur_c <= 2);
            if !is_dip {
                continue;
            }
            let pos = i + k - 1;
            if try_fix_pos(
                &mut rec.seq,
                pos,
                i,
                left_c,
                cur_c,
                k,
                min_solid,
                cms,
                counts,
                valid_flags,
                tmp_counts,
                best_counts,
            ) {
                total_corr += 1;
                round_corr += 1;
            }
        }

        // Reverse pass: solid anchor on the right (`i + 1`), dip at `i` -> error candidate at `p = i`.
        for i in (0..n_kmers.saturating_sub(1)).rev() {
            if total_corr >= max_corr {
                break;
            }
            let right_c = counts[i + 1];
            let cur_c = counts[i];
            if !valid_flags[i + 1] || right_c < solid_floor {
                continue;
            }
            let is_dip = !valid_flags[i] || (cur_c < min_solid) || ((cur_c as u16) * 3 <= right_c as u16 && cur_c <= 2);
            if !is_dip {
                continue;
            }
            let pos = i;
            if try_fix_pos(
                &mut rec.seq,
                pos,
                i,
                right_c,
                cur_c,
                k,
                min_solid,
                cms,
                counts,
                valid_flags,
                tmp_counts,
                best_counts,
            ) {
                total_corr += 1;
                round_corr += 1;
            }
        }

        if round_corr == 0 || total_corr >= max_corr {
            break;
        }
    }

    total_corr
}

#[allow(clippy::too_many_arguments)]
fn try_fix_pos(
    seq: &mut [u8],
    pos: usize,
    anchor_kmer_idx: usize,
    neighbor_solid: u8,
    orig_anchor_c: u8,
    k: usize,
    min_solid: u8,
    cms: &PackedCms,
    counts: &mut [u8],
    valid_flags: &mut [bool],
    tmp_counts: &mut Vec<u8>,
    best_counts: &mut Vec<u8>,
) -> bool {
    let orig = seq[pos].to_ascii_uppercase();
    let n_kmers = seq.len() - k + 1;
    let lo = pos.saturating_sub(k - 1);
    let hi = pos.min(n_kmers - 1);
    let orig_sum: u32 = counts[lo..=hi].iter().map(|&c| c as u32).sum();

    let mut best_base = 0u8;
    let mut best_anchor = 0u8;
    let mut best_min = 0u8;
    let mut best_sum = 0u32;

    let mut second_anchor = 0u8;
    let mut second_sum = 0u32;

    for &alt in &BASES {
        if alt == orig {
            continue;
        }
        let (anc_c, min_c, sum_c, valid_c) =
            eval_candidate_sub(seq, pos, alt, anchor_kmer_idx, k, cms, tmp_counts);
        if valid_c == 0 {
            continue;
        }
        let better = (anc_c, sum_c, min_c) > (best_anchor, best_sum, best_min);
        if better {
            second_anchor = best_anchor;
            second_sum = best_sum;
            best_base = alt;
            best_anchor = anc_c;
            best_min = min_c;
            best_sum = sum_c;
            best_counts.clear();
            best_counts.extend_from_slice(tmp_counts);
        } else if (anc_c, sum_c) > (second_anchor, second_sum) {
            second_anchor = anc_c;
            second_sum = sum_c;
        }
    }

    if best_base == 0 {
        return false;
    }

    // Require strong, unambiguous CMS support relative to both the original base and runner-up alternative.
    let anchor_threshold = min_solid.max(3).min(neighbor_solid);
    let strong_anchor = best_anchor >= anchor_threshold
        && (best_anchor as u16) >= ((orig_anchor_c as u16).max(1) * 3).min(cms.max_val as u16);
    let clear_gain = best_sum >= orig_sum + (best_anchor.saturating_sub(orig_anchor_c) as u32);
    let unambiguous = (second_anchor <= 1 && best_anchor >= 3)
        || ((best_anchor as u16) >= (second_anchor as u16) * 2 && best_sum > second_sum + 2)
        || (best_min >= min_solid && best_sum >= second_sum * 2);

    if strong_anchor && clear_gain && unambiguous {
        seq[pos] = best_base;
        for (off, &c) in best_counts.iter().enumerate() {
            counts[lo + off] = c;
            valid_flags[lo + off] = true;
        }
        return true;
    }
    false
}

/// Evaluates whether `counts`/`valid_flags` passes `mincount` and `hcf` depth filter.
fn passes_depth_filter(counts: &[u8], valid_flags: &[bool], mincount: u32, hcf: f64) -> bool {
    if mincount == 0 {
        return true;
    }
    let mut valid_kmers = 0usize;
    let mut high_kmers = 0usize;
    let thresh = mincount.min(255) as u8;
    for (&c, &v) in counts.iter().zip(valid_flags.iter()) {
        if v {
            valid_kmers += 1;
            if c >= thresh {
                high_kmers += 1;
            }
        }
    }
    if valid_kmers == 0 {
        return false;
    }
    (high_kmers as f64) >= hcf * (valid_kmers as f64)
}

#[derive(Default)]
struct Pass2Stats {
    reads_in: u64,
    reads_kept: u64,
    reads_discarded: u64,
    bases_corrected: u64,
    reads_corrected: u64,
    khist: Vec<u64>,
}

/// Executes the `bbcms` subcommand.
pub fn run_bbcms(args: &ParsedArgs) -> Result<(), String> {
    if args.kv.contains_key("help") {
        print_help();
        return Ok(());
    }
    let cfg = BbcmsConfig::from_args(args)?;
    let t0 = Instant::now();

    let cms = PackedCms::new(cfg.mem_bytes, cfg.bits, cfg.hashes);

    // Pass 1: stream all reads and populate the lock-free packed Count-Min Sketch.
    let mut pass1_reads = 0u64;
    {
        let mut reader = PairedSeqReader::open(&cfg.in1, cfg.in2.as_deref(), cfg.interleaved)
            .map_err(|e| format!("failed to open input '{}': {e}", cfg.in1))?;
        let batch_units = 4096 * cfg.threads;
        loop {
            if let Some(lim) = cfg.max_reads {
                if pass1_reads as usize >= lim {
                    break;
                }
            }
            let mut batch = reader
                .next_batch(batch_units)
                .map_err(|e| format!("error reading input during CMS pass 1: {e}"))?;
            if batch.is_empty() {
                break;
            }
            if let Some(lim) = cfg.max_reads {
                let rem = lim.saturating_sub(pass1_reads as usize);
                if batch.len() > rem {
                    batch.truncate(rem);
                }
            }
            pass1_reads += batch.len() as u64;

            if cfg.threads <= 1 || batch.len() < 256 {
                for unit in &batch {
                    count_seq_kmers(&unit.r1.seq, cfg.k, &cms);
                    if let Some(ref r2) = unit.r2 {
                        count_seq_kmers(&r2.seq, cfg.k, &cms);
                    }
                }
            } else {
                let chunk_size = (batch.len() + cfg.threads - 1) / cfg.threads;
                let cms_ref = &cms;
                let k = cfg.k;
                std::thread::scope(|s| {
                    for chunk in batch.chunks(chunk_size) {
                        s.spawn(move || {
                            for unit in chunk {
                                count_seq_kmers(&unit.r1.seq, k, cms_ref);
                                if let Some(ref r2) = unit.r2 {
                                    count_seq_kmers(&r2.seq, k, cms_ref);
                                }
                            }
                        });
                    }
                });
            }
        }
    }
    let t_pass1 = t0.elapsed().as_secs_f64();

    // Pass 2: error-correct and depth-filter reads in deterministic input order.
    let mut out1 = match cfg.out1 {
        Some(ref p) => Some(
            SeqWriter::create(p, cfg.zip_level)
                .map_err(|e| format!("failed to open out '{p}': {e}"))?,
        ),
        None => None,
    };
    let mut out2 = match cfg.out2 {
        Some(ref p) => Some(
            SeqWriter::create(p, cfg.zip_level)
                .map_err(|e| format!("failed to open out2 '{p}': {e}"))?,
        ),
        None => None,
    };
    let mut outm1 = match cfg.outm1 {
        Some(ref p) => Some(
            SeqWriter::create(p, cfg.zip_level)
                .map_err(|e| format!("failed to open outm '{p}': {e}"))?,
        ),
        None => None,
    };
    let mut outm2 = match cfg.outm2 {
        Some(ref p) => Some(
            SeqWriter::create(p, cfg.zip_level)
                .map_err(|e| format!("failed to open outm2 '{p}': {e}"))?,
        ),
        None => None,
    };

    let want_khist = cfg.khist.is_some();
    let hist_len = (cms.max_val as usize) + 1;
    let mut stats = Pass2Stats {
        khist: if want_khist { vec![0u64; hist_len] } else { Vec::new() },
        ..Default::default()
    };

    {
        let mut reader = PairedSeqReader::open(&cfg.in1, cfg.in2.as_deref(), cfg.interleaved)
            .map_err(|e| format!("failed to reopen input '{}' for pass 2: {e}", cfg.in1))?;
        let batch_units = 2048 * cfg.threads;
        let min_solid = cfg.mincount.max(2).min(cms.max_val as u32) as u8;
        let mut units_seen = 0u64;

        loop {
            if let Some(lim) = cfg.max_reads {
                if units_seen as usize >= lim {
                    break;
                }
            }
            let mut batch = reader
                .next_batch(batch_units)
                .map_err(|e| format!("error reading input during CMS pass 2: {e}"))?;
            if batch.is_empty() {
                break;
            }
            if let Some(lim) = cfg.max_reads {
                let rem = lim.saturating_sub(units_seen as usize);
                if batch.len() > rem {
                    batch.truncate(rem);
                }
            }
            units_seen += batch.len() as u64;

            let mut keep_flags = vec![true; batch.len()];
            let batch_stats = if cfg.threads <= 1 || batch.len() < 128 {
                process_pass2_slice(&mut batch, &mut keep_flags, &cms, &cfg, min_solid, want_khist)
            } else {
                let chunk_size = (batch.len() + cfg.threads - 1) / cfg.threads;
                let cms_ref = &cms;
                let cfg_ref = &cfg;
                let mut partials = Vec::new();
                std::thread::scope(|s| {
                    let mut handles = Vec::new();
                    for (u_chunk, k_chunk) in batch
                        .chunks_mut(chunk_size)
                        .zip(keep_flags.chunks_mut(chunk_size))
                    {
                        handles.push(s.spawn(move || {
                            process_pass2_slice(
                                u_chunk, k_chunk, cms_ref, cfg_ref, min_solid, want_khist,
                            )
                        }));
                    }
                    for h in handles {
                        partials.push(h.join().unwrap());
                    }
                });
                let mut agg = Pass2Stats {
                    khist: if want_khist { vec![0u64; hist_len] } else { Vec::new() },
                    ..Default::default()
                };
                for p in partials {
                    agg.reads_in += p.reads_in;
                    agg.reads_kept += p.reads_kept;
                    agg.reads_discarded += p.reads_discarded;
                    agg.bases_corrected += p.bases_corrected;
                    agg.reads_corrected += p.reads_corrected;
                    if want_khist {
                        for (dst, src) in agg.khist.iter_mut().zip(p.khist.iter()) {
                            *dst += *src;
                        }
                    }
                }
                agg
            };

            stats.reads_in += batch_stats.reads_in;
            stats.reads_kept += batch_stats.reads_kept;
            stats.reads_discarded += batch_stats.reads_discarded;
            stats.bases_corrected += batch_stats.bases_corrected;
            stats.reads_corrected += batch_stats.reads_corrected;
            if want_khist {
                for (dst, src) in stats.khist.iter_mut().zip(batch_stats.khist.iter()) {
                    *dst += *src;
                }
            }

            // Write outputs in exact original order.
            for (unit, keep) in batch.iter().zip(keep_flags.iter()) {
                if *keep {
                    if let Some(ref mut w1) = out1 {
                        w1.write_record(&unit.r1)
                            .map_err(|e| format!("failed writing kept R1: {e}"))?;
                        if let Some(ref r2) = unit.r2 {
                            if let Some(ref mut w2) = out2 {
                                w2.write_record(r2)
                                    .map_err(|e| format!("failed writing kept R2: {e}"))?;
                            } else {
                                w1.write_record(r2)
                                    .map_err(|e| format!("failed writing kept interleaved R2: {e}"))?;
                            }
                        }
                    }
                } else if let Some(ref mut wm1) = outm1 {
                    wm1.write_record(&unit.r1)
                        .map_err(|e| format!("failed writing discarded R1: {e}"))?;
                    if let Some(ref r2) = unit.r2 {
                        if let Some(ref mut wm2) = outm2 {
                            wm2.write_record(r2)
                                .map_err(|e| format!("failed writing discarded R2: {e}"))?;
                        } else {
                            wm1.write_record(r2)
                                .map_err(|e| format!("failed writing discarded interleaved R2: {e}"))?;
                        }
                    }
                }
            }
        }
    }

    if let Some(ref mut w) = out1 {
        w.flush().map_err(|e| format!("flush out failed: {e}"))?;
    }
    if let Some(ref mut w) = out2 {
        w.flush().map_err(|e| format!("flush out2 failed: {e}"))?;
    }
    if let Some(ref mut w) = outm1 {
        w.flush().map_err(|e| format!("flush outm failed: {e}"))?;
    }
    if let Some(ref mut w) = outm2 {
        w.flush().map_err(|e| format!("flush outm2 failed: {e}"))?;
    }

    if let Some(ref khist_path) = cfg.khist {
        let f = File::create(khist_path)
            .map_err(|e| format!("failed to create khist '{khist_path}': {e}"))?;
        let mut w = BufWriter::new(f);
        writeln!(w, "#Depth\tCount")
            .map_err(|e| format!("failed writing khist header: {e}"))?;
        for (depth, &cnt) in stats.khist.iter().enumerate() {
            if depth > 0 || cnt > 0 {
                writeln!(w, "{depth}\t{cnt}")
                    .map_err(|e| format!("failed writing khist row: {e}"))?;
            }
        }
        w.flush().map_err(|e| format!("flush khist failed: {e}"))?;
    }

    if !cfg.quiet {
        let total_s = t0.elapsed().as_secs_f64();
        let keep_pct = if stats.reads_in > 0 {
            100.0 * stats.reads_kept as f64 / stats.reads_in as f64
        } else {
            0.0
        };
        eprintln!(
            "[bbvar-rs:bbcms] k={} bits={} hashes={} mem={:.1}MB cells={} mincount={} hcf={:.2} ecc={} | reads_in={} kept={} ({:.2}%) discarded={} reads_corr={} bases_corr={} | pass1={:.3}s total={:.3}s",
            cfg.k,
            cfg.bits,
            cfg.hashes,
            cms.memory_bytes() as f64 / (1024.0 * 1024.0),
            cms.total_cells(),
            cfg.mincount,
            cfg.hcf,
            cfg.ecc,
            stats.reads_in,
            stats.reads_kept,
            keep_pct,
            stats.reads_discarded,
            stats.reads_corrected,
            stats.bases_corrected,
            t_pass1,
            total_s
        );
    }

    Ok(())
}

fn process_pass2_slice(
    units: &mut [ReadUnit],
    keep_flags: &mut [bool],
    cms: &PackedCms,
    cfg: &BbcmsConfig,
    min_solid: u8,
    want_khist: bool,
) -> Pass2Stats {
    let hist_len = (cms.max_val as usize) + 1;
    let mut st = Pass2Stats {
        khist: if want_khist { vec![0u64; hist_len] } else { Vec::new() },
        ..Default::default()
    };

    let mut counts = Vec::with_capacity(512);
    let mut valid_flags = Vec::with_capacity(512);
    let mut tmp_counts = Vec::with_capacity(64);
    let mut best_counts = Vec::with_capacity(64);

    for (unit, keep_slot) in units.iter_mut().zip(keep_flags.iter_mut()) {
        // Process R1.
        st.reads_in += 1;
        let c1 = if cfg.ecc {
            let n = correct_read(
                &mut unit.r1,
                cfg.k,
                min_solid,
                cms,
                &mut counts,
                &mut valid_flags,
                &mut tmp_counts,
                &mut best_counts,
            );
            if n > 0 {
                st.reads_corrected += 1;
                st.bases_corrected += n as u64;
            }
            n
        } else {
            query_seq_profile(&unit.r1.seq, cfg.k, cms, &mut counts, &mut valid_flags);
            0
        };
        let _ = c1;
        if want_khist {
            for (&c, &v) in counts.iter().zip(valid_flags.iter()) {
                if v {
                    st.khist[c as usize] += 1;
                }
            }
        }
        let pass1 = passes_depth_filter(&counts, &valid_flags, cfg.mincount, cfg.hcf);

        // Process optional R2.
        let keep_unit = if let Some(ref mut r2) = unit.r2 {
            st.reads_in += 1;
            if cfg.ecc {
                let n = correct_read(
                    r2,
                    cfg.k,
                    min_solid,
                    cms,
                    &mut counts,
                    &mut valid_flags,
                    &mut tmp_counts,
                    &mut best_counts,
                );
                if n > 0 {
                    st.reads_corrected += 1;
                    st.bases_corrected += n as u64;
                }
            } else {
                query_seq_profile(&r2.seq, cfg.k, cms, &mut counts, &mut valid_flags);
            }
            if want_khist {
                for (&c, &v) in counts.iter().zip(valid_flags.iter()) {
                    if v {
                        st.khist[c as usize] += 1;
                    }
                }
            }
            let pass2 = passes_depth_filter(&counts, &valid_flags, cfg.mincount, cfg.hcf);
            if cfg.requireboth {
                pass1 && pass2
            } else {
                pass1 || pass2
            }
        } else {
            pass1
        };

        *keep_slot = keep_unit;
        let unit_reads = if unit.r2.is_some() { 2 } else { 1 };
        if keep_unit {
            st.reads_kept += unit_reads;
        } else {
            st.reads_discarded += unit_reads;
        }
    }

    st
}

fn print_help() {
    eprintln!(
        "bbvar-rs bbcms (bbcms.sh) - Fixed-memory packed Count-Min Sketch error corrector & depth filter\n\
         Usage: bbcms in=<fq> [in2=<fq>] out=<fq> [out2=<fq>] [outm=<fq>] [outm2=<fq>] [khist=<txt>]\n\
         Options: k=31 mincount=2 hcf=0.4 ecc=t bits=4 hashes=3 mem=256m requireboth=t threads=<N>"
    );
}
