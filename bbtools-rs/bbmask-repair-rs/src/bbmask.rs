//! Ultra-fast low-complexity Shannon entropy, tandem-repeat, and SAM coverage sequence masker.

use std::collections::HashMap;
use std::io::{self, BufRead, Write};
use std::time::Instant;

use crate::cli::{
    check_overwrite, parse_args, parse_bool, parse_f64, parse_isize, parse_threads, parse_usize,
    ArgItem,
};
use crate::io::{first_token, open_input, open_output, write_record_parts, SeqReader, SeqRecord};

const SCALE: f64 = 1e11;

#[derive(Debug, Clone)]
pub struct BbMaskConfig {
    pub input: String,
    pub output: String,
    pub sam_files: Vec<String>,
    pub mask_low_entropy: bool,
    pub entropy: f64,
    pub window: usize,
    pub min_ke: usize,
    pub max_ke: usize,
    pub mask_repeats: bool,
    pub min_kr: usize,
    pub max_kr: usize,
    pub min_len: usize,
    pub min_count: usize,
    pub repeat_1mm: bool,
    pub lowercase: bool,
    pub to_uppercase: bool,
    pub split: bool,
    pub min_cov: isize,
    pub max_cov: isize,
    pub del_cov: bool,
    pub fasta_wrap: usize,
    pub threads: usize,
    pub overwrite: bool,
    pub ziplevel: i32,
}

impl Default for BbMaskConfig {
    fn default() -> Self {
        Self {
            input: String::new(),
            output: String::new(),
            sam_files: Vec::new(),
            mask_low_entropy: true,
            entropy: 0.70,
            window: 80,
            min_ke: 5,
            max_ke: 5,
            mask_repeats: false,
            min_kr: 1,
            max_kr: 8,
            min_len: 40,
            min_count: 4,
            repeat_1mm: true,
            lowercase: false,
            to_uppercase: false,
            split: false,
            min_cov: -1,
            max_cov: -1,
            del_cov: true,
            fasta_wrap: 70,
            threads: std::thread::available_parallelism()
                .map(|n| n.get())
                .unwrap_or(1),
            overwrite: true,
            ziplevel: 2,
        }
    }
}

#[derive(Debug, Clone, Default)]
pub struct BbMaskStats {
    pub sequences: u64,
    pub total_bases: u64,
    pub masked_bases: u64,
    pub entropy_masked: u64,
    pub repeat_masked: u64,
    pub sam_masked: u64,
}

const BASE_LUT: [u8; 256] = {
    let mut lut = [4u8; 256];
    lut[b'A' as usize] = 0;
    lut[b'a' as usize] = 0;
    lut[b'C' as usize] = 1;
    lut[b'c' as usize] = 1;
    lut[b'G' as usize] = 2;
    lut[b'g' as usize] = 2;
    lut[b'T' as usize] = 3;
    lut[b't' as usize] = 3;
    lut[b'U' as usize] = 3;
    lut[b'u' as usize] = 3;
    lut
};

#[inline(always)]
fn base_to_2bit(b: u8) -> u32 {
    BASE_LUT[b as usize] as u32
}

/// Precomputed integer lookup tables for exact O(1)-per-base Shannon k-mer entropy.
struct EntropyTables {
    k: usize,
    window: usize,
    num_kmers: usize,
    table_size: usize,
    kmer_mask: u32,
    clnc_scaled: Vec<i64>,
    thresh_by_valid: Vec<i64>,
}

impl EntropyTables {
    fn new(k: usize, window: usize, entropy: f64) -> Self {
        let num_kmers = window.saturating_sub(k) + 1;
        let max_kmer_space = 1usize << (2 * k);
        let mut clnc_scaled = vec![0i64; num_kmers + 1];
        for c in 2..=num_kmers {
            let cf = c as f64;
            clnc_scaled[c] = (cf * cf.ln() * SCALE).round() as i64;
        }
        let mut thresh_by_valid = vec![i64::MAX; num_kmers + 1];
        for v in 2..=num_kmers {
            let vf = v as f64;
            let max_distinct = max_kmer_space.min(v) as f64;
            let max_h = max_distinct.ln();
            // H = (ln(v) - S/v) / ln(max_distinct) < entropy
            // <=> S > v * (ln(v) - entropy * max_h)
            let s_thresh = vf * (vf.ln() - entropy * max_h);
            thresh_by_valid[v] = (s_thresh * SCALE).floor() as i64;
        }
        Self {
            k,
            window,
            num_kmers,
            table_size: max_kmer_space,
            kmer_mask: ((1u64 << (2 * k)) - 1) as u32,
            clnc_scaled,
            thresh_by_valid,
        }
    }
}

/// Reusable per-thread scratch state avoiding any per-window or per-sequence heap churn.
struct MaskWorkspace {
    counts: Vec<u16>,
    ring: Vec<u32>,
    diff: Vec<i32>,
    mask: Vec<u8>,
    codes: Vec<u8>,
}

impl MaskWorkspace {
    fn new(max_table_size: usize, max_window: usize) -> Self {
        Self {
            counts: vec![0u16; max_table_size],
            ring: vec![u32::MAX; max_window.max(1)],
            diff: Vec::with_capacity(4096),
            mask: Vec::with_capacity(4096),
            codes: Vec::with_capacity(4096),
        }
    }

    fn ensure_len(&mut self, len: usize) {
        self.mask.clear();
        self.mask.resize(len, 0);
    }

    fn ensure_diff(&mut self, len: usize) {
        self.diff.clear();
        self.diff.resize(len + 1, 0);
    }
}

/// Sliding-window O(L) Shannon k-mer entropy scanner using exact fixed-point integer sums.
fn mark_low_entropy(seq: &[u8], tables: &EntropyTables, ws: &mut MaskWorkspace) {
    let n = seq.len();
    let w = tables.window;
    let k = tables.k;
    if n < w || k == 0 || k > 8 {
        return;
    }
    let m = tables.num_kmers;
    let min_valid = (m / 2).max(1);
    if ws.ring.len() < m {
        ws.ring.resize(m, u32::MAX);
    }
    ws.ensure_diff(n);

    let counts = &mut ws.counts;
    let ring = &mut ws.ring;
    let diff = &mut ws.diff;
    let clnc = &tables.clnc_scaled;
    let thresh_by_valid = &tables.thresh_by_valid;
    let thresh_full = thresh_by_valid[m];
    let kmer_mask = tables.kmer_mask;

    let mut rolling_kmer: u32 = 0;
    let mut valid_run: usize = 0;
    let mut ring_pos: usize = 0;
    let mut valid_in_win: usize = 0;
    let mut clnc_sum: i64 = 0;
    let mut filled: usize = 0;

    for (pos, &b) in seq.iter().enumerate() {
        let code = base_to_2bit(b);
        if code < 4 {
            rolling_kmer = ((rolling_kmer << 2) | code) & kmer_mask;
            valid_run += 1;
        } else {
            rolling_kmer = 0;
            valid_run = 0;
        }

        if pos + 1 < k {
            continue;
        }

        let new_kmer = if valid_run >= k {
            rolling_kmer
        } else {
            u32::MAX
        };

        if filled == m {
            let old_kmer = ring[ring_pos];
            if old_kmer != u32::MAX {
                let c = counts[old_kmer as usize] as usize;
                clnc_sum -= clnc[c];
                counts[old_kmer as usize] = (c - 1) as u16;
                clnc_sum += clnc[c - 1];
                valid_in_win -= 1;
            }
        } else {
            filled += 1;
        }

        ring[ring_pos] = new_kmer;
        ring_pos += 1;
        if ring_pos == m {
            ring_pos = 0;
        }

        if new_kmer != u32::MAX {
            let c = counts[new_kmer as usize] as usize;
            clnc_sum -= clnc[c];
            counts[new_kmer as usize] = (c + 1) as u16;
            clnc_sum += clnc[c + 1];
            valid_in_win += 1;
        }

        if filled == m {
            let is_low = if valid_in_win == m {
                clnc_sum > thresh_full
            } else if valid_in_win >= min_valid {
                clnc_sum > thresh_by_valid[valid_in_win]
            } else {
                false
            };
            if is_low {
                let win_end = pos + 1;
                let win_start = win_end - w;
                diff[win_start] += 1;
                diff[win_end] -= 1;
            }
        }
    }

    // Clear only the active k-mers left in the ring buffer so `counts` stays all-zero.
    for &km in &ring[..filled] {
        if km != u32::MAX {
            counts[km as usize] = 0;
        }
    }

    let mut active = 0i32;
    for i in 0..n {
        active += diff[i];
        if active > 0 {
            ws.mask[i] |= 1;
        }
    }
}

/// Pre-encode a sequence once into 0..4 codes for fast multi-period repeat scanning.
fn mark_tandem_repeats_all(
    seq: &[u8],
    min_kr: usize,
    max_kr: usize,
    min_len: usize,
    min_count: usize,
    allow_1mm: bool,
    codes: &mut Vec<u8>,
    mask: &mut [u8],
) {
    codes.clear();
    codes.reserve(seq.len());
    for &b in seq {
        codes.push(BASE_LUT[b as usize]);
    }
    for p in min_kr..=max_kr {
        mark_tandem_repeats_period_codes(codes, p, min_len, min_count, allow_1mm, mask);
    }
}

/// Fast O(L) exact / 1-mismatch tandem repeat periodicity scanner for period `p`.
fn mark_tandem_repeats_period_codes(
    codes: &[u8],
    p: usize,
    min_len: usize,
    min_count: usize,
    allow_1mm: bool,
    mask: &mut [u8],
) {
    let n = codes.len();
    let req_len = min_len.max(p.saturating_mul(min_count));
    if p == 0 || n < req_len {
        return;
    }

    if !allow_1mm {
        let mut run = 0usize;
        for i in p..n {
            let a = codes[i];
            if a < 4 && a == codes[i - p] {
                run += 1;
            } else {
                if run + p >= req_len {
                    let start = i - run - p;
                    for m in &mut mask[start..i] {
                        *m |= 2;
                    }
                }
                run = 0;
            }
        }
        if run + p >= req_len {
            let start = n - run - p;
            for m in &mut mask[start..n] {
                *m |= 2;
            }
        }
        return;
    }

    // 1-mismatch tolerant tandem repeat run scanner.
    let min_mm_gap = (2 * p).max(8);
    let mut start = 0usize;
    let mut matches = 0usize;
    let mut last_match_pos = 0usize;
    let mut last_mm_pos: Option<usize> = None;
    let mut active = false;

    for i in p..n {
        let a = codes[i];
        let b = codes[i - p];
        if a == b {
            if a < 4 {
                if !active {
                    start = i - p;
                    matches = 1;
                    last_match_pos = i;
                    last_mm_pos = None;
                    active = true;
                } else {
                    matches += 1;
                    last_match_pos = i;
                }
            } else if active {
                flush_repeat_span(start, last_match_pos, p, req_len, matches, mask);
                active = false;
                matches = 0;
            }
        } else if active {
            if a < 4 && b < 4 {
                // A single point mutation at `i - p` creates a secondary mismatch at `i`;
                // verify consensus against `i - 2*p` so one mutation is only counted once.
                if last_mm_pos == Some(i - p) && i >= 2 * p && codes[i - 2 * p] == a {
                    matches += 1;
                    last_match_pos = i;
                    continue;
                }
                let gap_ok = match last_mm_pos {
                    None => matches >= p.max(4),
                    Some(prev) => (i - prev) >= min_mm_gap,
                };
                if gap_ok {
                    last_mm_pos = Some(i);
                    continue;
                }
            }
            flush_repeat_span(start, last_match_pos, p, req_len, matches, mask);
            active = false;
            matches = 0;
        }
    }
    if active {
        flush_repeat_span(start, last_match_pos, p, req_len, matches, mask);
    }
}

#[inline]
fn flush_repeat_span(
    start: usize,
    last_match_pos: usize,
    p: usize,
    req_len: usize,
    matches: usize,
    mask: &mut [u8],
) {
    let end = last_match_pos + 1;
    let span_len = end.saturating_sub(start);
    if span_len >= req_len {
        let comps = span_len.saturating_sub(p);
        if comps > 0 && matches * 100 >= comps * 85 {
            for m in &mut mask[start..end] {
                *m |= 2;
            }
        }
    }
}

/// Parsed SAM alignment intervals per reference sequence name.
type SamIntervals = HashMap<Vec<u8>, Vec<(usize, usize)>>;

/// Parse SAM files into per-contig half-open `[start, end)` mapped coverage intervals.
fn load_sam_intervals(sam_files: &[String], del_cov: bool) -> io::Result<SamIntervals> {
    let mut map: SamIntervals = HashMap::new();
    let mut line = String::new();
    for path in sam_files {
        let mut reader = open_input(path)?;
        loop {
            line.clear();
            let n = reader.read_line(&mut line)?;
            if n == 0 {
                break;
            }
            let s = line.trim_end_matches(&['\r', '\n'][..]);
            if s.is_empty() || s.starts_with('@') {
                continue;
            }
            let mut fields = s.split('\t');
            let _qname = match fields.next() {
                Some(v) => v,
                None => continue,
            };
            let flag: u32 = match fields.next().and_then(|v| v.parse().ok()) {
                Some(v) => v,
                None => continue,
            };
            if (flag & 0x4) != 0 {
                continue;
            }
            let rname = match fields.next() {
                Some(v) if v != "*" => v,
                _ => continue,
            };
            let pos1: usize = match fields.next().and_then(|v| v.parse().ok()) {
                Some(v) if v > 0 => v,
                _ => continue,
            };
            let _mapq = fields.next();
            let cigar = match fields.next() {
                Some(v) if v != "*" => v,
                _ => continue,
            };

            let entry = map.entry(rname.as_bytes().to_vec()).or_default();
            let mut ref_pos = pos1 - 1;
            let mut num = 0usize;
            for b in cigar.bytes() {
                if b.is_ascii_digit() {
                    num = num * 10 + (b - b'0') as usize;
                } else {
                    match b {
                        b'M' | b'=' | b'X' => {
                            if num > 0 {
                                entry.push((ref_pos, ref_pos + num));
                                ref_pos += num;
                            }
                        }
                        b'D' => {
                            if num > 0 {
                                if del_cov {
                                    entry.push((ref_pos, ref_pos + num));
                                }
                                ref_pos += num;
                            }
                        }
                        b'N' => {
                            ref_pos += num;
                        }
                        _ => {}
                    }
                    num = 0;
                }
            }
        }
    }
    Ok(map)
}

fn mark_sam_coverage(
    seq_len: usize,
    intervals: Option<&[(usize, usize)]>,
    min_cov: isize,
    max_cov: isize,
    ws: &mut MaskWorkspace,
) {
    if seq_len == 0 {
        return;
    }
    if intervals.is_none() && min_cov <= 0 {
        return;
    }
    ws.ensure_diff(seq_len);
    if let Some(ivs) = intervals {
        for &(s, e) in ivs {
            let cs = s.min(seq_len);
            let ce = e.min(seq_len);
            if cs < ce {
                ws.diff[cs] += 1;
                ws.diff[ce] -= 1;
            }
        }
    }
    let mask_all_covered = min_cov < 0 && max_cov < 0;
    let mut cov: isize = 0;
    for i in 0..seq_len {
        cov += ws.diff[i] as isize;
        let hit = if mask_all_covered {
            cov > 0
        } else {
            (min_cov >= 0 && cov < min_cov) || (max_cov >= 0 && cov > max_cov)
        };
        if hit {
            ws.mask[i] |= 4;
        }
    }
}

/// Mask a single sequence record in-place and return per-category masked base counts.
fn mask_record(
    rec: &mut SeqRecord,
    cfg: &BbMaskConfig,
    entropy_tables: &[EntropyTables],
    sam_intervals: Option<&SamIntervals>,
    ws: &mut MaskWorkspace,
) -> (u64, u64, u64, u64) {
    let n = rec.seq.len();
    ws.ensure_len(n);

    if cfg.mask_low_entropy {
        for tables in entropy_tables {
            mark_low_entropy(&rec.seq, tables, ws);
        }
    }
    if cfg.mask_repeats {
        mark_tandem_repeats_all(
            &rec.seq,
            cfg.min_kr,
            cfg.max_kr,
            cfg.min_len,
            cfg.min_count,
            cfg.repeat_1mm,
            &mut ws.codes,
            &mut ws.mask,
        );
    }
    if let Some(sam) = sam_intervals {
        let name = first_token(&rec.header);
        let ivs = sam.get(name).or_else(|| sam.get(&rec.header)).map(|v| v.as_slice());
        mark_sam_coverage(n, ivs, cfg.min_cov, cfg.max_cov, ws);
    }

    let mut masked_total = 0u64;
    let mut ent_cnt = 0u64;
    let mut rep_cnt = 0u64;
    let mut sam_cnt = 0u64;

    if cfg.to_uppercase {
        for b in &mut rec.seq {
            b.make_ascii_uppercase();
        }
    }

    for (b, &m) in rec.seq.iter_mut().zip(ws.mask.iter()) {
        if m != 0 {
            masked_total += 1;
            if (m & 1) != 0 {
                ent_cnt += 1;
            }
            if (m & 2) != 0 {
                rep_cnt += 1;
            }
            if (m & 4) != 0 {
                sam_cnt += 1;
            }
            if !cfg.split {
                if cfg.lowercase {
                    b.make_ascii_lowercase();
                } else {
                    *b = b'N';
                }
            }
        }
    }

    (masked_total, ent_cnt, rep_cnt, sam_cnt)
}

/// Public entry point for programmatic testing and CLI execution.
pub fn run_bbmask_config(cfg: &BbMaskConfig) -> Result<BbMaskStats, String> {
    if cfg.input.is_empty() {
        return Err("bbmask requires in=<file>".to_string());
    }
    if cfg.output.is_empty() {
        return Err("bbmask requires out=<file>".to_string());
    }
    check_overwrite(&cfg.output, cfg.overwrite)?;

    let t0 = Instant::now();
    let sam_intervals = if cfg.sam_files.is_empty() {
        None
    } else {
        Some(
            load_sam_intervals(&cfg.sam_files, cfg.del_cov)
                .map_err(|e| format!("failed reading SAM file: {e}"))?,
        )
    };

    let mut entropy_tables = Vec::new();
    let mut max_table_size = 1024usize;
    if cfg.mask_low_entropy {
        for k in cfg.min_ke..=cfg.max_ke {
            if k == 0 || k > 8 {
                return Err(format!("bbmask entropy k={k} out of supported range 1..=8"));
            }
            let tbl = EntropyTables::new(k, cfg.window, cfg.entropy);
            max_table_size = max_table_size.max(tbl.table_size);
            entropy_tables.push(tbl);
        }
    }

    let mut reader = SeqReader::open(&cfg.input)
        .map_err(|e| format!("failed opening '{}': {e}", cfg.input))?;
    let mut writer = open_output(&cfg.output, cfg.ziplevel, false)
        .map_err(|e| format!("failed opening '{}': {e}", cfg.output))?;

    let mut stats = BbMaskStats::default();
    let threads = cfg.threads.max(1);
    const BATCH_BYTES: usize = 4 * 1024 * 1024;
    const BATCH_MAX_RECS: usize = 8192;

    if threads == 1 {
        let mut ws = MaskWorkspace::new(max_table_size, cfg.window);
        let mut rec = SeqRecord {
            header: Vec::new(),
            seq: Vec::new(),
            qual: None,
        };
        while reader
            .next_record(&mut rec)
            .map_err(|e| format!("read error: {e}"))?
        {
            stats.sequences += 1;
            stats.total_bases += rec.seq.len() as u64;
            let (m, e, r, s) = mask_record(
                &mut rec,
                cfg,
                &entropy_tables,
                sam_intervals.as_ref(),
                &mut ws,
            );
            stats.masked_bases += m;
            stats.entropy_masked += e;
            stats.repeat_masked += r;
            stats.sam_masked += s;
            write_masked_record(&mut writer, &rec, &ws.mask, cfg)
                .map_err(|err| format!("write error: {err}"))?;
        }
    } else {
        let mut batch: Vec<SeqRecord> = Vec::with_capacity(256);
        let mut eof = false;

        while !eof {
            batch.clear();
            let mut batch_bytes = 0usize;
            while batch_bytes < BATCH_BYTES && batch.len() < BATCH_MAX_RECS {
                let mut rec = SeqRecord {
                    header: Vec::new(),
                    seq: Vec::new(),
                    qual: None,
                };
                if !reader
                    .next_record(&mut rec)
                    .map_err(|e| format!("read error: {e}"))?
                {
                    eof = true;
                    break;
                }
                batch_bytes += rec.seq.len();
                batch.push(rec);
            }
            if batch.is_empty() {
                break;
            }

            // Partition records by index modulo balanced byte chunks while preserving exact order.
            let n_recs = batch.len();
            let chunk_size = (n_recs + threads - 1) / threads;
            let mut chunk_outputs: Vec<(Vec<u8>, BbMaskStats)> = (0..threads)
                .map(|_| (Vec::new(), BbMaskStats::default()))
                .collect();

            let ent_ref = &entropy_tables;
            let sam_ref = sam_intervals.as_ref();

            std::thread::scope(|scope| {
                let mut slice_rest: &mut [SeqRecord] = &mut batch;
                let mut out_iter = chunk_outputs.iter_mut();
                while !slice_rest.is_empty() {
                    let take = chunk_size.min(slice_rest.len());
                    let (chunk, rest) = slice_rest.split_at_mut(take);
                    slice_rest = rest;
                    let slot = out_iter.next().unwrap();
                    scope.spawn(move || {
                        let mut ws = MaskWorkspace::new(max_table_size, cfg.window);
                        let mut out_buf = Vec::with_capacity(chunk.iter().map(|r| r.seq.len() + 64).sum());
                        let mut st = BbMaskStats::default();
                        for rec in chunk.iter_mut() {
                            st.sequences += 1;
                            st.total_bases += rec.seq.len() as u64;
                            let (m, e, r, s) = mask_record(rec, cfg, ent_ref, sam_ref, &mut ws);
                            st.masked_bases += m;
                            st.entropy_masked += e;
                            st.repeat_masked += r;
                            st.sam_masked += s;
                            let _ = write_masked_record(&mut out_buf, rec, &ws.mask, cfg);
                        }
                        *slot = (out_buf, st);
                    });
                }
            });

            for (buf, st) in &chunk_outputs {
                if !buf.is_empty() {
                    writer
                        .write_all(buf)
                        .map_err(|e| format!("write error: {e}"))?;
                }
                stats.sequences += st.sequences;
                stats.total_bases += st.total_bases;
                stats.masked_bases += st.masked_bases;
                stats.entropy_masked += st.entropy_masked;
                stats.repeat_masked += st.repeat_masked;
                stats.sam_masked += st.sam_masked;
            }
        }
    }

    writer
        .finish()
        .map_err(|e| format!("flush error: {e}"))?;

    let elapsed = t0.elapsed().as_secs_f64();
    let pct = if stats.total_bases > 0 {
        100.0 * stats.masked_bases as f64 / stats.total_bases as f64
    } else {
        0.0
    };
    eprintln!(
        "bbmask-rs: sequences={} bases={} masked={} ({:.3}%) entropy={} repeats={} sam={} time={:.3}s",
        stats.sequences,
        stats.total_bases,
        stats.masked_bases,
        pct,
        stats.entropy_masked,
        stats.repeat_masked,
        stats.sam_masked,
        elapsed
    );

    Ok(stats)
}

fn write_masked_record<W: Write + ?Sized>(
    w: &mut W,
    rec: &SeqRecord,
    mask: &[u8],
    cfg: &BbMaskConfig,
) -> io::Result<()> {
    if !cfg.split {
        return write_record_parts(
            w,
            &rec.header,
            &rec.seq,
            rec.qual.as_deref(),
            cfg.fasta_wrap,
        );
    }
    let n = rec.seq.len();
    let mut part_idx = 0usize;
    let mut i = 0usize;
    let mut sub_hdr = Vec::with_capacity(rec.header.len() + 16);
    while i < n {
        while i < n && mask[i] != 0 {
            i += 1;
        }
        let start = i;
        while i < n && mask[i] == 0 {
            i += 1;
        }
        if i > start {
            part_idx += 1;
            sub_hdr.clear();
            sub_hdr.extend_from_slice(&rec.header);
            sub_hdr.extend_from_slice(format!("_{part_idx}").as_bytes());
            let sub_q = rec.qual.as_ref().map(|q| &q[start..i]);
            write_record_parts(w, &sub_hdr, &rec.seq[start..i], sub_q, cfg.fasta_wrap)?;
        }
    }
    Ok(())
}

pub fn run_cli(args: &[String]) -> Result<(), String> {
    let mut cfg = BbMaskConfig::default();
    let mut mr_explicit: Option<bool> = None;
    let mut repeat_param_touched = false;

    for item in parse_args(args) {
        match item {
            ArgItem::Flag(f) => match f.as_str() {
                "help" => {
                    print_help();
                    return Ok(());
                }
                "lowercase" | "lc" => cfg.lowercase = true,
                "split" => cfg.split = true,
                "maskrepeats" | "mr" => mr_explicit = Some(true),
                _ => return Err(format!("unknown bbmask flag: --{f}")),
            },
            ArgItem::Kv { key, val } => match key.as_str() {
                "in" | "in1" => cfg.input = val,
                "out" | "out1" => cfg.output = val,
                "sam" => {
                    for s in val.split(',').filter(|x| !x.is_empty()) {
                        cfg.sam_files.push(s.to_string());
                    }
                }
                "entropy" | "e" => cfg.entropy = parse_f64(&val, "entropy")?,
                "window" | "w" => cfg.window = parse_usize(&val, "window")?,
                "k" | "ke" => {
                    let k = parse_usize(&val, "k")?;
                    cfg.min_ke = k;
                    cfg.max_ke = k;
                }
                "minke" => cfg.min_ke = parse_usize(&val, "minke")?,
                "maxke" => cfg.max_ke = parse_usize(&val, "maxke")?,
                "masklowentropy" | "mle" => cfg.mask_low_entropy = parse_bool(&val)?,
                "maskrepeats" | "mr" => mr_explicit = Some(parse_bool(&val)?),
                "kr" => {
                    let kr = parse_usize(&val, "kr")?;
                    cfg.min_kr = 1;
                    cfg.max_kr = kr;
                    repeat_param_touched = true;
                }
                "minkr" => {
                    cfg.min_kr = parse_usize(&val, "minkr")?;
                    repeat_param_touched = true;
                }
                "maxkr" | "maxk" => {
                    cfg.max_kr = parse_usize(&val, "maxk")?;
                    repeat_param_touched = true;
                }
                "minlen" => {
                    cfg.min_len = parse_usize(&val, "minlen")?;
                }
                "mincount" => {
                    cfg.min_count = parse_usize(&val, "mincount")?;
                    repeat_param_touched = true;
                }
                "r1mm" => {
                    cfg.repeat_1mm = parse_bool(&val)?;
                    repeat_param_touched = true;
                }
                "lowercase" | "lc" => cfg.lowercase = parse_bool(&val)?,
                "touppercase" | "tuc" => cfg.to_uppercase = parse_bool(&val)?,
                "split" => cfg.split = parse_bool(&val)?,
                "mincov" => cfg.min_cov = parse_isize(&val, "mincov")?,
                "maxcov" => cfg.max_cov = parse_isize(&val, "maxcov")?,
                "delcov" => cfg.del_cov = parse_bool(&val)?,
                "fastawrap" => cfg.fasta_wrap = parse_usize(&val, "fastawrap")?,
                "threads" | "t" => cfg.threads = parse_threads(&val)?,
                "overwrite" | "ow" => cfg.overwrite = parse_bool(&val)?,
                "ziplevel" | "zl" => cfg.ziplevel = parse_usize(&val, "ziplevel")? as i32,
                "pigz" | "unpigz" | "qin" | "qout" | "interleaved" | "int" => {}
                _ => return Err(format!("unknown bbmask parameter: {key}={val}")),
            },
            ArgItem::Positional(p) => {
                if p.ends_with(".sam") || p.ends_with(".sam.gz") {
                    cfg.sam_files.push(p);
                } else if cfg.input.is_empty() {
                    cfg.input = p;
                } else if cfg.output.is_empty() {
                    cfg.output = p;
                } else {
                    return Err(format!("unexpected positional argument: {p}"));
                }
            }
        }
    }

    cfg.mask_repeats = match mr_explicit {
        Some(v) => v,
        None => repeat_param_touched,
    };

    run_bbmask_config(&cfg).map(|_| ())
}

fn print_help() {
    eprintln!(
        "Usage: bbmask in=<fa|fq[.gz]> out=<fa|fq[.gz]> [options]\n\
         \n\
         Options:\n\
           entropy=0.70          Shannon k-mer entropy threshold (0..1)\n\
           window=80             Sliding window length\n\
           k=5 (ke=5)            Entropy k-mer length (1..8)\n\
           masklowentropy=t      Enable sliding-window Shannon entropy masking\n\
           maskrepeats=f (mr)    Enable exact/1-mm tandem repeat periodicity masking\n\
           kr=5, maxk=8          Tandem repeat k-mer period upper bound (minkr..maxk)\n\
           minlen=40             Minimum tandem repeat length to mask\n\
           mincount=4            Minimum tandem repeat copy count\n\
           lowercase=f (lc)      Soft-mask to lowercase instead of hard-masking to N\n\
           sam=<file,file>       Optional SAM file(s) for coverage masking\n\
           mincov=-1, maxcov=-1  SAM coverage bounds (mask outside range; both -1 masks cov>0)\n\
           threads=auto          Number of worker threads\n\
           ow=t, zl=2            Overwrite output, gzip compression level"
    );
}
