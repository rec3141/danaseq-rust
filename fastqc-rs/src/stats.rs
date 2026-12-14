//! Single-pass streaming QC accumulator implementing all 11 standard FastQC modules.

use std::collections::HashMap;
use std::hash::{BuildHasherDefault, Hash, Hasher};

use crate::adapters::{identify_contaminant, match_adapter_12mer, ADAPTER_K, KMER_MASK, NUM_ADAPTERS};
use crate::fastq::FastqRef;

pub const PHRED_BINS: usize = 94; // ASCII 33..=126
pub const DUP_PREFIX_LEN: usize = 50;
pub const DUP_TRACK_LIMIT: usize = 100_000;
const MAX_TILES: usize = 1000;
const BLOOM_WORDS: usize = 32_768; // 256 KiB = 2,097,152 bits
const BLOOM_MASK: usize = (BLOOM_WORDS * 64) - 1;

/// Lookup table mapping ASCII base byte -> 0=A, 1=C, 2=G, 3=T, 4=N/other.
const BASE_LUT: [u8; 256] = {
    let mut t = [4u8; 256];
    t[b'A' as usize] = 0;
    t[b'a' as usize] = 0;
    t[b'C' as usize] = 1;
    t[b'c' as usize] = 1;
    t[b'G' as usize] = 2;
    t[b'g' as usize] = 2;
    t[b'T' as usize] = 3;
    t[b't' as usize] = 3;
    t
};

/// Lookup table mapping ASCII base byte -> uppercase ACGTN byte for prefix keys.
const UPPER_LUT: [u8; 256] = {
    let mut t = [b'N'; 256];
    t[b'A' as usize] = b'A';
    t[b'a' as usize] = b'A';
    t[b'C' as usize] = b'C';
    t[b'c' as usize] = b'C';
    t[b'G' as usize] = b'G';
    t[b'g' as usize] = b'G';
    t[b'T' as usize] = b'T';
    t[b't' as usize] = b'T';
    t
};

/// Fast non-cryptographic 64-bit FxHash for the bounded 100k duplication prefix map.
#[derive(Default)]
struct FxHasher(u64);

impl Hasher for FxHasher {
    #[inline]
    fn finish(&self) -> u64 {
        self.0
    }

    #[inline]
    fn write(&mut self, bytes: &[u8]) {
        const K: u64 = 0x517c_c1b7_2722_0a95;
        let mut h = self.0;
        let mut chunks = bytes.chunks_exact(8);
        for c in &mut chunks {
            let word = u64::from_ne_bytes([c[0], c[1], c[2], c[3], c[4], c[5], c[6], c[7]]);
            h = (h.rotate_left(5) ^ word).wrapping_mul(K);
        }
        for &b in chunks.remainder() {
            h = (h.rotate_left(5) ^ (b as u64)).wrapping_mul(K);
        }
        self.0 = h;
    }
}

type FxHashMap<K, V> = HashMap<K, V, BuildHasherDefault<FxHasher>>;

/// Fixed-size stack key storing up to 50 uppercased prefix bases with zero heap allocation.
#[derive(Clone, Copy, PartialEq, Eq)]
struct PrefixKey {
    len: u8,
    bytes: [u8; DUP_PREFIX_LEN],
}

impl PrefixKey {
    #[inline]
    fn from_seq(seq: &[u8]) -> Self {
        let len = seq.len().min(DUP_PREFIX_LEN);
        let mut bytes = [0u8; DUP_PREFIX_LEN];
        let mut i = 0;
        while i < len {
            bytes[i] = UPPER_LUT[seq[i] as usize];
            i += 1;
        }
        Self {
            len: len as u8,
            bytes,
        }
    }

    #[inline]
    fn as_slice(&self) -> &[u8] {
        &self.bytes[..self.len as usize]
    }

    #[inline]
    fn fast_hash(&self) -> u64 {
        let mut h = FxHasher::default();
        h.write(self.as_slice());
        h.finish()
    }
}

impl Hash for PrefixKey {
    #[inline]
    fn hash<H: Hasher>(&self, state: &mut H) {
        state.write(self.as_slice());
    }
}

/// FastQC module status flag.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ModuleStatus {
    Pass,
    Warn,
    Fail,
    Skipped,
}

impl ModuleStatus {
    pub fn as_str(&self) -> &'static str {
        match self {
            ModuleStatus::Pass => "pass",
            ModuleStatus::Warn => "warn",
            ModuleStatus::Fail => "fail",
            ModuleStatus::Skipped => "skipped",
        }
    }

    pub fn as_upper(&self) -> &'static str {
        match self {
            ModuleStatus::Pass => "PASS",
            ModuleStatus::Warn => "WARN",
            ModuleStatus::Fail => "FAIL",
            ModuleStatus::Skipped => "SKIP",
        }
    }
}

/// Streaming single-pass QC accumulator with `O(1)` memory per cycle and zero read buffering.
pub struct QcAccumulator {
    filename: String,
    total_reads: u64,
    total_bases: u64,
    poor_quality_reads: u64,
    low_q20_reads: u64,
    min_len: usize,
    max_len: usize,
    raw_qual_min: u8,
    raw_qual_max: u8,

    // Per-cycle quality histograms `[u64; 94]` and base counts `[A, C, G, T, N]`.
    pos_qual: Vec<[u64; PHRED_BINS]>,
    pos_bases: Vec<[u64; 5]>,

    // Per-tile quality tracking (active only on native Illumina >=6-colon headers).
    tiles_disabled: bool,
    tile_index: HashMap<u32, usize>,
    tiles: Vec<(u32, Vec<(u64, u64)>)>,
    last_tile_id: u32,
    last_tile_idx: usize,

    // Per-sequence histograms.
    seq_qual_hist: [u64; PHRED_BINS],
    seq_gc_hist: [u64; 101],
    len_hist: Vec<u64>,

    // First 100k unique 50 bp prefixes for Sequence Duplication Levels and Overrepresented Sequences.
    dup_map: FxHashMap<PrefixKey, u64>,
    dup_at_limit: bool,
    count_at_limit: u64,
    dup_bloom: Vec<u64>,

    // First-occurrence positions for each of the 6 standard 12-mer adapters.
    adapter_first_hits: [Vec<u64>; NUM_ADAPTERS],
}

impl QcAccumulator {
    pub fn new(filename: impl Into<String>) -> Self {
        Self {
            filename: filename.into(),
            total_reads: 0,
            total_bases: 0,
            poor_quality_reads: 0,
            low_q20_reads: 0,
            min_len: usize::MAX,
            max_len: 0,
            raw_qual_min: u8::MAX,
            raw_qual_max: 0,
            pos_qual: Vec::with_capacity(256),
            pos_bases: Vec::with_capacity(256),
            tiles_disabled: false,
            tile_index: HashMap::new(),
            tiles: Vec::new(),
            last_tile_id: u32::MAX,
            last_tile_idx: usize::MAX,
            seq_qual_hist: [0u64; PHRED_BINS],
            seq_gc_hist: [0u64; 101],
            len_hist: Vec::with_capacity(256),
            dup_map: FxHashMap::with_capacity_and_hasher(16_384, BuildHasherDefault::default()),
            dup_at_limit: false,
            count_at_limit: 0,
            dup_bloom: Vec::new(),
            adapter_first_hits: std::array::from_fn(|_| Vec::with_capacity(256)),
        }
    }

    #[inline]
    fn ensure_pos_len(&mut self, len: usize) {
        if len > self.pos_qual.len() {
            self.pos_qual.resize(len, [0u64; PHRED_BINS]);
            self.pos_bases.resize(len, [0u64; 5]);
            for v in &mut self.adapter_first_hits {
                v.resize(len, 0);
            }
        }
        if len >= self.len_hist.len() {
            self.len_hist.resize(len + 1, 0);
        }
    }

    /// Process a single FASTQ record in one pass across all 11 QC modules.
    #[inline]
    pub fn process_record(&mut self, rec: FastqRef<'_>) {
        let seq = rec.seq;
        let qual = rec.qual;
        let len = seq.len();

        self.total_reads += 1;
        self.total_bases += len as u64;
        if len < self.min_len {
            self.min_len = len;
        }
        if len > self.max_len {
            self.max_len = len;
        }

        if is_casava_poor_quality(rec.header) {
            self.poor_quality_reads += 1;
        }

        self.ensure_pos_len(len);
        self.len_hist[len] += 1;

        if len == 0 {
            return;
        }

        // Optional Illumina tile tracking (skipped cleanly on SRA headers).
        let tile_idx = if !self.tiles_disabled {
            parse_illumina_tile(rec.header).and_then(|tile_id| self.get_or_insert_tile(tile_id, len))
        } else {
            None
        };

        // Single pass over sequence & quality bytes.
        let mut sum_q: u64 = 0;
        let mut acgt: usize = 0;
        let mut gc: usize = 0;
        let mut kmer: u32 = 0;
        let mut valid_k: usize = 0;
        let mut seen_adapters: u8 = 0;
        let mut rmin = self.raw_qual_min;
        let mut rmax = self.raw_qual_max;

        let pos_bases = &mut self.pos_bases[..len];
        let pos_qual = &mut self.pos_qual[..len];

        for i in 0..len {
            let b_idx = BASE_LUT[seq[i] as usize];
            pos_bases[i][b_idx as usize] += 1;
            if b_idx < 4 {
                acgt += 1;
                if b_idx == 1 || b_idx == 2 {
                    gc += 1;
                }
                kmer = ((kmer << 2) | (b_idx as u32)) & KMER_MASK;
                valid_k += 1;
                if valid_k >= ADAPTER_K && seen_adapters != ((1u8 << NUM_ADAPTERS) - 1) {
                    if let Some(a_idx) = match_adapter_12mer(kmer) {
                        let bit = 1u8 << a_idx;
                        if (seen_adapters & bit) == 0 {
                            seen_adapters |= bit;
                            let start_pos = i + 1 - ADAPTER_K;
                            self.adapter_first_hits[a_idx][start_pos] += 1;
                        }
                    }
                }
            } else {
                valid_k = 0;
            }

            let qb = qual[i];
            if qb < rmin {
                rmin = qb;
            }
            if qb > rmax {
                rmax = qb;
            }
            let q = qb.saturating_sub(33).min((PHRED_BINS - 1) as u8);
            pos_qual[i][q as usize] += 1;
            sum_q += q as u64;
        }

        self.raw_qual_min = rmin;
        self.raw_qual_max = rmax;

        // Update tile per-position quality sums when Illumina tile header is present.
        if let Some(tidx) = tile_idx {
            let tvec = &mut self.tiles[tidx].1;
            if tvec.len() < len {
                tvec.resize(len, (0, 0));
            }
            for i in 0..len {
                let q = qual[i].saturating_sub(33).min((PHRED_BINS - 1) as u8) as u64;
                tvec[i].0 += q;
                tvec[i].1 += 1;
            }
        }

        // Per-sequence mean quality (rounded to nearest integer).
        let mean_q_bin = ((2 * sum_q + len as u64) / (2 * len as u64)).min((PHRED_BINS - 1) as u64) as usize;
        self.seq_qual_hist[mean_q_bin] += 1;
        if sum_q < 20 * (len as u64) {
            self.low_q20_reads += 1;
        }

        // Per-sequence GC percentage (0..=100).
        if acgt > 0 {
            let gc_bin = (gc * 200 + acgt) / (2 * acgt);
            self.seq_gc_hist[gc_bin.min(100)] += 1;
        }

        // Sequence duplication & overrepresented tracking (first 100k unique 50 bp prefixes).
        let key = PrefixKey::from_seq(seq);
        if !self.dup_at_limit {
            let entry = self.dup_map.entry(key).or_insert(0);
            *entry += 1;
            self.count_at_limit = self.total_reads;
            if self.dup_map.len() >= DUP_TRACK_LIMIT {
                self.dup_at_limit = true;
                self.build_dup_bloom();
            }
        } else {
            let h = key.fast_hash();
            if self.bloom_may_contain(h) {
                if let Some(cnt) = self.dup_map.get_mut(&key) {
                    *cnt += 1;
                }
            }
        }
    }

    #[inline]
    fn get_or_insert_tile(&mut self, tile_id: u32, len: usize) -> Option<usize> {
        if tile_id == self.last_tile_id && self.last_tile_idx != usize::MAX {
            return Some(self.last_tile_idx);
        }
        if let Some(&idx) = self.tile_index.get(&tile_id) {
            self.last_tile_id = tile_id;
            self.last_tile_idx = idx;
            return Some(idx);
        }
        if self.tiles.len() >= MAX_TILES {
            self.tiles_disabled = true;
            self.tiles.clear();
            self.tile_index.clear();
            self.last_tile_id = u32::MAX;
            self.last_tile_idx = usize::MAX;
            return None;
        }
        let idx = self.tiles.len();
        self.tile_index.insert(tile_id, idx);
        self.tiles.push((tile_id, vec![(0, 0); len]));
        self.last_tile_id = tile_id;
        self.last_tile_idx = idx;
        Some(idx)
    }

    fn build_dup_bloom(&mut self) {
        self.dup_bloom = vec![0u64; BLOOM_WORDS];
        for key in self.dup_map.keys() {
            let h = key.fast_hash();
            let b1 = (h as usize) & BLOOM_MASK;
            let b2 = ((h >> 21) as usize) & BLOOM_MASK;
            self.dup_bloom[b1 >> 6] |= 1u64 << (b1 & 63);
            self.dup_bloom[b2 >> 6] |= 1u64 << (b2 & 63);
        }
    }

    #[inline]
    fn bloom_may_contain(&self, h: u64) -> bool {
        let b1 = (h as usize) & BLOOM_MASK;
        let b2 = ((h >> 21) as usize) & BLOOM_MASK;
        (self.dup_bloom[b1 >> 6] & (1u64 << (b1 & 63))) != 0
            && (self.dup_bloom[b2 >> 6] & (1u64 << (b2 & 63))) != 0
    }

    /// Finalize accumulated streaming counters into a complete 11-module `FastqcReport`.
    pub fn finalize(mut self) -> FastqcReport {
        // Detect legacy Phred+64 encoding (`Illumina 1.5`) when all quality bytes >= 64 and max > 75.
        let (encoding, phred_shift): (&'static str, usize) =
            if self.total_bases > 0 && self.raw_qual_min >= 64 && self.raw_qual_max > 75 {
                ("Illumina 1.5", 31)
            } else {
                ("Sanger / Illumina 1.9", 0)
            };

        if phred_shift > 0 {
            for hist in &mut self.pos_qual {
                let mut shifted = [0u64; PHRED_BINS];
                for q in phred_shift..PHRED_BINS {
                    shifted[q - phred_shift] += hist[q];
                }
                *hist = shifted;
            }
            let mut shifted_seq = [0u64; PHRED_BINS];
            for q in phred_shift..PHRED_BINS {
                shifted_seq[q - phred_shift] += self.seq_qual_hist[q];
            }
            self.seq_qual_hist = shifted_seq;
        }

        // 1. Basic Statistics + aggregate base/quality totals.
        let mut total_a = 0u64;
        let mut total_c = 0u64;
        let mut total_g = 0u64;
        let mut total_t = 0u64;
        let mut total_n = 0u64;
        for b in &self.pos_bases {
            total_a += b[0];
            total_c += b[1];
            total_g += b[2];
            total_t += b[3];
            total_n += b[4];
        }
        let acgt_total = total_a + total_c + total_g + total_t;
        let gc_pct = if acgt_total > 0 {
            100.0 * ((total_g + total_c) as f64) / (acgt_total as f64)
        } else {
            0.0
        };

        let mut total_qual_sum = 0u64;
        let mut q20_bases = 0u64;
        let mut q30_bases = 0u64;
        for hist in &self.pos_qual {
            for (q, &cnt) in hist.iter().enumerate() {
                if cnt > 0 {
                    total_qual_sum += (q as u64) * cnt;
                    if q >= 20 {
                        q20_bases += cnt;
                    }
                    if q >= 30 {
                        q30_bases += cnt;
                    }
                }
            }
        }
        let mean_q = if self.total_bases > 0 {
            (total_qual_sum as f64) / (self.total_bases as f64)
        } else {
            0.0
        };
        let q20_pct = if self.total_bases > 0 {
            100.0 * (q20_bases as f64) / (self.total_bases as f64)
        } else {
            0.0
        };
        let q30_pct = if self.total_bases > 0 {
            100.0 * (q30_bases as f64) / (self.total_bases as f64)
        } else {
            0.0
        };
        let min_len = if self.total_reads > 0 { self.min_len } else { 0 };
        let basic_status = if self.total_reads == 0 {
            ModuleStatus::Fail
        } else {
            ModuleStatus::Pass
        };
        let basic_stats = BasicStatistics {
            status: basic_status,
            filename: self.filename,
            file_type: "Conventional base calls",
            encoding,
            total_sequences: self.total_reads,
            total_bases: self.total_bases,
            poor_quality_sequences: self.poor_quality_reads,
            low_q20_sequences: self.low_q20_reads,
            min_length: min_len,
            max_length: self.max_len,
            gc_pct,
            gc_pct_rounded: gc_pct.round() as u64,
            q20_pct,
            q30_pct,
            mean_q,
            n_bases: total_n,
        };

        // 2. Per Base Sequence Quality.
        let mut per_base_quality = Vec::with_capacity(self.pos_qual.len());
        let mut pbq_status = ModuleStatus::Pass;
        for (i, hist) in self.pos_qual.iter().enumerate() {
            let stats = compute_hist_quartiles(hist);
            if stats.count == 0 {
                continue;
            }
            if stats.lower_quartile < 5.0 || stats.median < 20.0 {
                pbq_status = ModuleStatus::Fail;
            } else if pbq_status != ModuleStatus::Fail
                && (stats.lower_quartile < 10.0 || stats.median < 25.0)
            {
                pbq_status = ModuleStatus::Warn;
            }
            per_base_quality.push(PerBaseQualityRow {
                base: i + 1,
                mean: stats.mean,
                median: stats.median,
                lower_quartile: stats.lower_quartile,
                upper_quartile: stats.upper_quartile,
                p10: stats.p10,
                p90: stats.p90,
            });
        }

        // 3. Per Tile Sequence Quality.
        let per_tile_quality = build_per_tile_quality(&mut self.tiles, self.max_len, phred_shift);

        // 4. Per Sequence Quality Scores.
        let mut per_seq_quality_rows = Vec::new();
        let mut mode_q = 0usize;
        let mut mode_cnt = 0u64;
        for (q, &cnt) in self.seq_qual_hist.iter().enumerate() {
            if cnt > 0 {
                per_seq_quality_rows.push((q, cnt));
                if cnt > mode_cnt {
                    mode_cnt = cnt;
                    mode_q = q;
                }
            }
        }
        let psq_status = if self.total_reads == 0 {
            ModuleStatus::Pass
        } else if mode_q < 20 {
            ModuleStatus::Fail
        } else if mode_q < 27 {
            ModuleStatus::Warn
        } else {
            ModuleStatus::Pass
        };

        // 5. Per Base Sequence Content & 7. Per Base N Content.
        let mut per_base_content = Vec::with_capacity(self.pos_bases.len());
        let mut per_base_n = Vec::with_capacity(self.pos_bases.len());
        let mut pbc_status = ModuleStatus::Pass;
        let mut pbn_status = ModuleStatus::Pass;

        for (i, b) in self.pos_bases.iter().enumerate() {
            let acgt_pos = b[0] + b[1] + b[2] + b[3];
            let tot_pos = acgt_pos + b[4];
            if tot_pos == 0 {
                continue;
            }
            let (a_pct, c_pct, g_pct, t_pct) = if acgt_pos > 0 {
                let d = acgt_pos as f64;
                (
                    100.0 * (b[0] as f64) / d,
                    100.0 * (b[1] as f64) / d,
                    100.0 * (b[2] as f64) / d,
                    100.0 * (b[3] as f64) / d,
                )
            } else {
                (0.0, 0.0, 0.0, 0.0)
            };
            let max_diff = (a_pct - t_pct).abs().max((g_pct - c_pct).abs());
            if max_diff > 20.0 {
                pbc_status = ModuleStatus::Fail;
            } else if pbc_status != ModuleStatus::Fail && max_diff > 10.0 {
                pbc_status = ModuleStatus::Warn;
            }
            per_base_content.push(PerBaseContentRow {
                base: i + 1,
                g_pct,
                a_pct,
                t_pct,
                c_pct,
            });

            let n_pct = 100.0 * (b[4] as f64) / (tot_pos as f64);
            if n_pct > 20.0 {
                pbn_status = ModuleStatus::Fail;
            } else if pbn_status != ModuleStatus::Fail && n_pct > 5.0 {
                pbn_status = ModuleStatus::Warn;
            }
            per_base_n.push(PerBaseNRow {
                base: i + 1,
                n_pct,
            });
        }

        // 6. Per Sequence GC Content vs Theoretical Normal.
        let per_seq_gc = build_gc_distribution(&self.seq_gc_hist);

        // 8. Sequence Length Distribution.
        let mut length_rows = Vec::new();
        let mut len_status = ModuleStatus::Pass;
        if self.total_reads > 0 {
            if self.len_hist.first().copied().unwrap_or(0) > 0 {
                len_status = ModuleStatus::Fail;
            } else if min_len != self.max_len {
                len_status = ModuleStatus::Warn;
            }
            for l in min_len..=self.max_len {
                let cnt = self.len_hist[l];
                if cnt > 0 || min_len == self.max_len {
                    length_rows.push((l, cnt));
                }
            }
        }

        // 9. Sequence Duplication Levels (exact FastQC deduplication estimator).
        let duplication = build_duplication_levels(
            &self.dup_map,
            self.count_at_limit,
            self.total_reads,
        );

        // 10. Overrepresented Sequences (>= 0.1%).
        let overrepresented = build_overrepresented(&self.dup_map, self.total_reads);

        // 11. Adapter Content (cumulative per-position presence of 6 standard 12-mers).
        let adapter_content = build_adapter_content(
            &self.adapter_first_hits,
            self.max_len,
            self.total_reads,
        );

        FastqcReport {
            basic_stats,
            per_base_quality: PerBaseQualityModule {
                status: pbq_status,
                rows: per_base_quality,
            },
            per_tile_quality,
            per_seq_quality: PerSeqQualityModule {
                status: psq_status,
                mode: mode_q,
                rows: per_seq_quality_rows,
            },
            per_base_content: PerBaseContentModule {
                status: pbc_status,
                rows: per_base_content,
            },
            per_seq_gc,
            per_base_n: PerBaseNModule {
                status: pbn_status,
                rows: per_base_n,
            },
            length_dist: LengthDistModule {
                status: len_status,
                rows: length_rows,
            },
            duplication,
            overrepresented,
            adapter_content,
        }
    }
}

/// Detect CASAVA 1.8 `:Y:` quality-filter flag in the second header token.
#[inline]
fn is_casava_poor_quality(header: &[u8]) -> bool {
    if let Some(sp) = header.iter().position(|&b| b == b' ' || b == b'\t') {
        let rest = &header[sp + 1..];
        if rest.len() >= 4 && rest[1] == b':' && rest[2] == b'Y' && rest[3] == b':' {
            return true;
        }
    }
    false
}

/// Extract numeric Illumina tile ID from headers with >= 6 colons (`INST:RUN:FC:LANE:TILE:X:Y`).
/// Returns `None` on SRA or non-Illumina headers.
#[inline]
pub fn parse_illumina_tile(header: &[u8]) -> Option<u32> {
    let start = if header.starts_with(b"@") { 1 } else { 0 };
    let end = header[start..]
        .iter()
        .position(|&b| b == b' ' || b == b'\t')
        .map(|p| start + p)
        .unwrap_or(header.len());
    let token = &header[start..end];

    let mut colons = 0usize;
    let mut tile_start = 0usize;
    let mut tile_end = 0usize;
    for (i, &b) in token.iter().enumerate() {
        if b == b':' {
            colons += 1;
            if colons == 4 {
                tile_start = i + 1;
            } else if colons == 5 {
                tile_end = i;
            }
        }
    }
    if colons < 6 || tile_end <= tile_start {
        return None;
    }
    let slice = &token[tile_start..tile_end];
    let mut val = 0u32;
    for &b in slice {
        if !b.is_ascii_digit() {
            return None;
        }
        val = val.checked_mul(10)?.checked_add((b - b'0') as u32)?;
    }
    Some(val)
}

#[derive(Clone, Copy, Debug)]
pub struct HistQuartiles {
    pub count: u64,
    pub mean: f64,
    pub median: f64,
    pub lower_quartile: f64,
    pub upper_quartile: f64,
    pub p10: f64,
    pub p90: f64,
}

/// Compute exact mean, median, Q25/Q75 quartiles, and P10/P90 percentiles from a `[u64; 94]` Phred histogram.
pub fn compute_hist_quartiles(hist: &[u64; PHRED_BINS]) -> HistQuartiles {
    let mut total = 0u64;
    let mut weighted_sum = 0u64;
    for (q, &c) in hist.iter().enumerate() {
        total += c;
        weighted_sum += (q as u64) * c;
    }
    if total == 0 {
        return HistQuartiles {
            count: 0,
            mean: 0.0,
            median: 0.0,
            lower_quartile: 0.0,
            upper_quartile: 0.0,
            p10: 0.0,
            p90: 0.0,
        };
    }

    let kth = |rank_1based: u64| -> f64 {
        let target = rank_1based.clamp(1, total);
        let mut cum = 0u64;
        for (q, &c) in hist.iter().enumerate() {
            cum += c;
            if cum >= target {
                return q as f64;
            }
        }
        (PHRED_BINS - 1) as f64
    };

    let median = if total % 2 == 1 {
        kth((total + 1) / 2)
    } else {
        0.5 * (kth(total / 2) + kth(total / 2 + 1))
    };

    let rank = |pct: u64| -> u64 { ((total as u128 * pct as u128 + 99) / 100) as u64 };

    HistQuartiles {
        count: total,
        mean: (weighted_sum as f64) / (total as f64),
        median,
        lower_quartile: kth(rank(25)),
        upper_quartile: kth(rank(75)),
        p10: kth(rank(10)),
        p90: kth(rank(90)),
    }
}

fn build_per_tile_quality(
    tiles: &mut Vec<(u32, Vec<(u64, u64)>)>,
    max_len: usize,
    phred_shift: usize,
) -> PerTileQualityModule {
    if tiles.is_empty() || max_len == 0 {
        return PerTileQualityModule {
            status: ModuleStatus::Skipped,
            tile_ids: Vec::new(),
            rows: Vec::new(),
            min_delta: 0.0,
            max_delta: 0.0,
        };
    }

    tiles.sort_unstable_by_key(|(id, _)| *id);

    // Compute overall mean quality per cycle across all tiled reads.
    let mut pos_sum = vec![0u64; max_len];
    let mut pos_cnt = vec![0u64; max_len];
    for (_, vec) in tiles.iter() {
        for (i, &(s, c)) in vec.iter().enumerate() {
            if c > 0 {
                pos_sum[i] += s.saturating_sub(c * phred_shift as u64);
                pos_cnt[i] += c;
            }
        }
    }
    let pos_mean: Vec<f64> = (0..max_len)
        .map(|i| {
            if pos_cnt[i] > 0 {
                (pos_sum[i] as f64) / (pos_cnt[i] as f64)
            } else {
                0.0
            }
        })
        .collect();

    let mut status = ModuleStatus::Pass;
    let mut rows = Vec::new();
    let mut min_delta = 0.0f64;
    let mut max_delta = 0.0f64;
    let tile_ids: Vec<u32> = tiles.iter().map(|(id, _)| *id).collect();

    for (tile_id, vec) in tiles.iter() {
        for (i, &(s, c)) in vec.iter().enumerate() {
            if c == 0 || pos_cnt[i] == 0 {
                continue;
            }
            let adj_sum = s.saturating_sub(c * phred_shift as u64);
            let t_mean = (adj_sum as f64) / (c as f64);
            let delta = t_mean - pos_mean[i];
            if delta < min_delta {
                min_delta = delta;
            }
            if delta > max_delta {
                max_delta = delta;
            }
            if delta < -5.0 {
                status = ModuleStatus::Fail;
            } else if status != ModuleStatus::Fail && delta < -2.0 {
                status = ModuleStatus::Warn;
            }
            rows.push(PerTileRow {
                tile: *tile_id,
                base: i + 1,
                delta,
            });
        }
    }

    PerTileQualityModule {
        status,
        tile_ids,
        rows,
        min_delta,
        max_delta,
    }
}

/// Fit theoretical normal distribution centered on modal GC bin and compute FastQC deviation score.
pub fn build_gc_distribution(gc_hist: &[u64; 101]) -> PerSeqGcModule {
    let total: u64 = gc_hist.iter().sum();
    if total == 0 {
        return PerSeqGcModule {
            status: ModuleStatus::Pass,
            mode: 50,
            stdev: 0.0,
            deviation_pct: 0.0,
            observed: [0u64; 101],
            theoretical: [0.0; 101],
        };
    }

    // Find modal GC bin (FastQC uses mode of observed GC distribution).
    let mut mode = 0usize;
    let mut mode_cnt = 0u64;
    for (i, &c) in gc_hist.iter().enumerate() {
        if c > mode_cnt {
            mode_cnt = c;
            mode = i;
        }
    }

    // Estimate standard deviation around the modal GC value.
    let mut var_sum = 0.0f64;
    for (i, &c) in gc_hist.iter().enumerate() {
        if c > 0 {
            let diff = (i as f64) - (mode as f64);
            var_sum += (c as f64) * diff * diff;
        }
    }
    let stdev = (var_sum / (total as f64)).sqrt().max(1.0);

    // Normalized normal distribution over integer bins 0..=100.
    let mut pdf = [0.0f64; 101];
    let mut pdf_sum = 0.0f64;
    let inv_2s2 = 0.5 / (stdev * stdev);
    for i in 0..=100 {
        let diff = (i as f64) - (mode as f64);
        let v = (-diff * diff * inv_2s2).exp();
        pdf[i] = v;
        pdf_sum += v;
    }

    let mut theoretical = [0.0f64; 101];
    let mut sum_abs_diff = 0.0f64;
    for i in 0..=100 {
        theoretical[i] = (pdf[i] / pdf_sum) * (total as f64);
        sum_abs_diff += ((gc_hist[i] as f64) - theoretical[i]).abs();
    }

    // Total variation distance in percent = 50 * sum(|obs - exp|) / total (bounded 0..100).
    let deviation_pct = 50.0 * sum_abs_diff / (total as f64);
    let status = if deviation_pct > 30.0 {
        ModuleStatus::Fail
    } else if deviation_pct > 15.0 {
        ModuleStatus::Warn
    } else {
        ModuleStatus::Pass
    };

    PerSeqGcModule {
        status,
        mode,
        stdev,
        deviation_pct,
        observed: *gc_hist,
        theoretical,
    }
}

pub const DUP_LABELS: [&str; 16] = [
    "1", "2", "3", "4", "5", "6", "7", "8", "9", ">10", ">50", ">100", ">500", ">1k", ">5k",
    ">10k+",
];

fn dup_bin_index(level: u64) -> usize {
    match level {
        0 | 1 => 0,
        2 => 1,
        3 => 2,
        4 => 3,
        5 => 4,
        6 => 5,
        7 => 6,
        8 => 7,
        9 => 8,
        10..=49 => 9,
        50..=99 => 10,
        100..=499 => 11,
        500..=999 => 12,
        1_000..=4_999 => 13,
        5_000..=9_999 => 14,
        _ => 15,
    }
}

/// FastQC exact duplication-level correction for sequences sampled up to `count_at_limit`.
/// Uses the exact algebraic identity:
/// `prod_{i=0}^{L-1} (N - d - i)/(N - i) == prod_{j=0}^{d-1} (N - L - j)/(N - j)`.
pub fn fastqc_corrected_count(
    count_at_limit: u64,
    total_count: u64,
    dup_level: u64,
    count_of_level: u64,
) -> f64 {
    if count_at_limit >= total_count || total_count == 0 || dup_level == 0 {
        return count_of_level as f64;
    }
    if total_count.saturating_sub(dup_level) < count_at_limit {
        return count_of_level as f64;
    }

    let mut p_not_seeing = 1.0f64;
    let rem = total_count - count_at_limit;
    for j in 0..dup_level {
        p_not_seeing *= ((rem - j) as f64) / ((total_count - j) as f64);
        if p_not_seeing < 1e-12 {
            p_not_seeing = 0.0;
            break;
        }
    }
    let p_seeing = 1.0 - p_not_seeing;
    if p_seeing <= 0.0 {
        count_of_level as f64
    } else {
        (count_of_level as f64) / p_seeing
    }
}

fn build_duplication_levels(
    dup_map: &FxHashMap<PrefixKey, u64>,
    count_at_limit: u64,
    total_reads: u64,
) -> DuplicationModule {
    if total_reads == 0 || dup_map.is_empty() {
        return DuplicationModule {
            status: ModuleStatus::Pass,
            total_deduplicated_pct: 100.0,
            bins: DUP_LABELS
                .iter()
                .map(|&label| DuplicationRow {
                    label,
                    pct_dedup: 0.0,
                    pct_total: 0.0,
                })
                .collect(),
        };
    }

    // Frequency-of-frequencies: dup_level -> number of distinct tracked prefixes with that count.
    let mut level_counts: HashMap<u64, u64> = HashMap::new();
    for &cnt in dup_map.values() {
        *level_counts.entry(cnt).or_insert(0) += 1;
    }

    let mut bin_dedup = [0.0f64; 16];
    let mut bin_total = [0.0f64; 16];
    let mut sum_dedup = 0.0f64;
    let mut sum_total = 0.0f64;

    for (&level, &raw_distinct) in &level_counts {
        let corrected_distinct =
            fastqc_corrected_count(count_at_limit, total_reads, level, raw_distinct);
        let corrected_reads = corrected_distinct * (level as f64);
        let idx = dup_bin_index(level);
        bin_dedup[idx] += corrected_distinct;
        bin_total[idx] += corrected_reads;
        sum_dedup += corrected_distinct;
        sum_total += corrected_reads;
    }

    let total_dedup_pct = if sum_total > 0.0 {
        (100.0 * sum_dedup / sum_total).clamp(0.0, 100.0)
    } else {
        100.0
    };
    let non_unique_pct = 100.0 - total_dedup_pct;
    let status = if non_unique_pct > 50.0 {
        ModuleStatus::Fail
    } else if non_unique_pct > 20.0 {
        ModuleStatus::Warn
    } else {
        ModuleStatus::Pass
    };

    let bins = (0..16)
        .map(|i| DuplicationRow {
            label: DUP_LABELS[i],
            pct_dedup: if sum_dedup > 0.0 {
                100.0 * bin_dedup[i] / sum_dedup
            } else {
                0.0
            },
            pct_total: if sum_total > 0.0 {
                100.0 * bin_total[i] / sum_total
            } else {
                0.0
            },
        })
        .collect();

    DuplicationModule {
        status,
        total_deduplicated_pct: total_dedup_pct,
        bins,
    }
}

fn build_overrepresented(
    dup_map: &FxHashMap<PrefixKey, u64>,
    total_reads: u64,
) -> OverrepresentedModule {
    if total_reads == 0 {
        return OverrepresentedModule {
            status: ModuleStatus::Pass,
            rows: Vec::new(),
        };
    }

    let mut hits: Vec<(PrefixKey, u64)> = dup_map
        .iter()
        .filter_map(|(&k, &cnt)| {
            if cnt >= 2 && (cnt as u128) * 1000 >= (total_reads as u128) {
                Some((k, cnt))
            } else {
                None
            }
        })
        .collect();

    hits.sort_unstable_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.as_slice().cmp(b.0.as_slice())));

    let mut status = ModuleStatus::Pass;
    let mut rows = Vec::with_capacity(hits.len());
    for (key, cnt) in hits {
        let pct = 100.0 * (cnt as f64) / (total_reads as f64);
        if pct > 1.0 {
            status = ModuleStatus::Fail;
        } else if status != ModuleStatus::Fail && pct > 0.1 {
            status = ModuleStatus::Warn;
        }
        let seq_bytes = key.as_slice();
        let source = identify_contaminant(seq_bytes);
        rows.push(OverrepresentedRow {
            sequence: String::from_utf8_lossy(seq_bytes).into_owned(),
            count: cnt,
            percentage: pct,
            possible_source: source,
        });
    }

    OverrepresentedModule { status, rows }
}

fn build_adapter_content(
    first_hits: &[Vec<u64>; NUM_ADAPTERS],
    max_len: usize,
    total_reads: u64,
) -> AdapterContentModule {
    if total_reads == 0 || max_len < ADAPTER_K {
        return AdapterContentModule {
            status: ModuleStatus::Pass,
            max_pct: 0.0,
            rows: Vec::new(),
        };
    }

    let num_pos = max_len + 1 - ADAPTER_K;
    let mut cum = [0u64; NUM_ADAPTERS];
    let mut rows = Vec::with_capacity(num_pos);
    let mut max_pct = 0.0f64;
    let denom = total_reads as f64;

    for pos in 0..num_pos {
        let mut pcts = [0.0f64; NUM_ADAPTERS];
        for a in 0..NUM_ADAPTERS {
            if pos < first_hits[a].len() {
                cum[a] += first_hits[a][pos];
            }
            let p = 100.0 * (cum[a] as f64) / denom;
            pcts[a] = p;
            if p > max_pct {
                max_pct = p;
            }
        }
        rows.push(AdapterRow {
            position: pos + 1,
            pcts,
        });
    }

    let status = if max_pct > 10.0 {
        ModuleStatus::Fail
    } else if max_pct > 5.0 {
        ModuleStatus::Warn
    } else {
        ModuleStatus::Pass
    };

    AdapterContentModule {
        status,
        max_pct,
        rows,
    }
}

/// Complete finalized 11-module FastQC report.
pub struct FastqcReport {
    pub basic_stats: BasicStatistics,
    pub per_base_quality: PerBaseQualityModule,
    pub per_tile_quality: PerTileQualityModule,
    pub per_seq_quality: PerSeqQualityModule,
    pub per_base_content: PerBaseContentModule,
    pub per_seq_gc: PerSeqGcModule,
    pub per_base_n: PerBaseNModule,
    pub length_dist: LengthDistModule,
    pub duplication: DuplicationModule,
    pub overrepresented: OverrepresentedModule,
    pub adapter_content: AdapterContentModule,
}

impl FastqcReport {
    /// Return `(module_name, status)` for all 11 standard FastQC modules in canonical order.
    pub fn module_statuses(&self) -> Vec<(&'static str, ModuleStatus)> {
        vec![
            ("Basic Statistics", self.basic_stats.status),
            ("Per base sequence quality", self.per_base_quality.status),
            ("Per tile sequence quality", self.per_tile_quality.status),
            ("Per sequence quality scores", self.per_seq_quality.status),
            ("Per base sequence content", self.per_base_content.status),
            ("Per sequence GC content", self.per_seq_gc.status),
            ("Per base N content", self.per_base_n.status),
            ("Sequence Length Distribution", self.length_dist.status),
            ("Sequence Duplication Levels", self.duplication.status),
            ("Overrepresented sequences", self.overrepresented.status),
            ("Adapter Content", self.adapter_content.status),
        ]
    }
}

pub struct BasicStatistics {
    pub status: ModuleStatus,
    pub filename: String,
    pub file_type: &'static str,
    pub encoding: &'static str,
    pub total_sequences: u64,
    pub total_bases: u64,
    pub poor_quality_sequences: u64,
    pub low_q20_sequences: u64,
    pub min_length: usize,
    pub max_length: usize,
    pub gc_pct: f64,
    pub gc_pct_rounded: u64,
    pub q20_pct: f64,
    pub q30_pct: f64,
    pub mean_q: f64,
    pub n_bases: u64,
}

pub struct PerBaseQualityRow {
    pub base: usize,
    pub mean: f64,
    pub median: f64,
    pub lower_quartile: f64,
    pub upper_quartile: f64,
    pub p10: f64,
    pub p90: f64,
}

pub struct PerBaseQualityModule {
    pub status: ModuleStatus,
    pub rows: Vec<PerBaseQualityRow>,
}

pub struct PerTileRow {
    pub tile: u32,
    pub base: usize,
    pub delta: f64,
}

pub struct PerTileQualityModule {
    pub status: ModuleStatus,
    pub tile_ids: Vec<u32>,
    pub rows: Vec<PerTileRow>,
    pub min_delta: f64,
    pub max_delta: f64,
}

pub struct PerSeqQualityModule {
    pub status: ModuleStatus,
    pub mode: usize,
    pub rows: Vec<(usize, u64)>,
}

pub struct PerBaseContentRow {
    pub base: usize,
    pub g_pct: f64,
    pub a_pct: f64,
    pub t_pct: f64,
    pub c_pct: f64,
}

pub struct PerBaseContentModule {
    pub status: ModuleStatus,
    pub rows: Vec<PerBaseContentRow>,
}

pub struct PerSeqGcModule {
    pub status: ModuleStatus,
    pub mode: usize,
    pub stdev: f64,
    pub deviation_pct: f64,
    pub observed: [u64; 101],
    pub theoretical: [f64; 101],
}

pub struct PerBaseNRow {
    pub base: usize,
    pub n_pct: f64,
}

pub struct PerBaseNModule {
    pub status: ModuleStatus,
    pub rows: Vec<PerBaseNRow>,
}

pub struct LengthDistModule {
    pub status: ModuleStatus,
    pub rows: Vec<(usize, u64)>,
}

pub struct DuplicationRow {
    pub label: &'static str,
    pub pct_dedup: f64,
    pub pct_total: f64,
}

pub struct DuplicationModule {
    pub status: ModuleStatus,
    pub total_deduplicated_pct: f64,
    pub bins: Vec<DuplicationRow>,
}

pub struct OverrepresentedRow {
    pub sequence: String,
    pub count: u64,
    pub percentage: f64,
    pub possible_source: String,
}

pub struct OverrepresentedModule {
    pub status: ModuleStatus,
    pub rows: Vec<OverrepresentedRow>,
}

pub struct AdapterRow {
    pub position: usize,
    pub pcts: [f64; NUM_ADAPTERS],
}

pub struct AdapterContentModule {
    pub status: ModuleStatus,
    pub max_pct: f64,
    pub rows: Vec<AdapterRow>,
}
