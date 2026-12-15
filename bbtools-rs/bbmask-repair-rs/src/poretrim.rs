//! Nanopore adapter trimmer and middle-adapter chimera splitter (`poretrim`).
//!
//! Uses bit-parallel Myers semi-global edit-distance alignment on read ends and
//! k=9 seeded semi-global alignment across read interiors to trim ONT adapters
//! and split (or discard) chimeric reads.

use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;
use std::time::Instant;

use crate::cli::{
    check_overwrite, parse_args, parse_bool, parse_f64, parse_threads, parse_usize, ArgItem,
};
use crate::io::{open_output_async, revcomp, write_record_parts, SeqReader, SeqRecord};

const SEED_K: usize = 9;
const SEED_TABLE_SIZE: usize = 1usize << (2 * SEED_K);
const SEED_MASK: u32 = ((1u32 << (2 * SEED_K)) - 1) as u32;

/// Built-in authentic ONT LSK109/LSK110/LSK114 ligation, SQK-NBD114 native barcoding,
/// SQK-RBK004/RBK114 rapid transposase, and SQK-RPB/PCB PCR adapter sequences.
const BUILTIN_ADAPTERS: &[(&str, &str)] = &[
    // Ligation kits (SQK-LSK109 / LSK110 / LSK114)
    ("SQK-LSK114_Top", "AATGTACTTCGTTCAGTTACGTATTGCT"),
    ("SQK-NSK007_Y_Top", "AATGTACTTCGTTCAGTTACGTATTGCTAAGGTTAA"),
    (
        "SQK-LSK109_Y_Top",
        "GGCGTCTGCTTGGGTGTTTAACCTTTTTTTTTTAATGTACTTCGTTCAGTTACGTATTGCT",
    ),
    // Rapid kits (SQK-RBK004 / RBK110 / RBK114)
    (
        "SQK-RBK114_Rapid",
        "GCTTGGGTGTTTAACCGTTTTCGCATTTATCGTGAAACGCTTTCGCGTTTTTCGTGCGCCGCTTCA",
    ),
    (
        "SQK-RBK114_3p",
        "GTTTTCGCATTTATCGTGAAACGCTTTCGCGTTTTTCGTGCGCCGCTTCA",
    ),
    // Rapid PCR / cDNA kits (SQK-RPB004 / RPB114 / PCB114)
    ("SQK-RPB_5p", "TTTCTGTTGGTGCTGATATTGC"),
    ("SQK-RPB_3p", "ACTTGCCTGTCGCTCTATCTTC"),
    // Native Barcoding (EXP-NBD104/114, SQK-NBD114) NB01..NB12 with flanking motifs
    ("NBD114_NB01", "AAGGTTAACACAAAGACACCGACAACTTTCTTCAGCACCT"),
    ("NBD114_NB02", "AAGGTTAAACAGACGACTACAAACGGAATCGACAGCACCT"),
    ("NBD114_NB03", "AAGGTTAACCTGGTAACTGGGACACAAGACTCCAGCACCT"),
    ("NBD114_NB04", "AAGGTTAATAGGGAAACACGATAGAATCCGAACAGCACCT"),
    ("NBD114_NB05", "AAGGTTAAAAGGTTACACAAACCCTGGACAAGCAGCACCT"),
    ("NBD114_NB06", "AAGGTTAAGACTACTTTCTGCCTTTGCGAGAACAGCACCT"),
    ("NBD114_NB07", "AAGGTTAAAAGGATTCATTCCCACGGTAACACCAGCACCT"),
    ("NBD114_NB08", "AAGGTTAAACGTAACTTGGTTTGTTCCCTGAACAGCACCT"),
    ("NBD114_NB09", "AAGGTTAAAACCAAGACTCGCTGTGCCTAGTTCAGCACCT"),
    ("NBD114_NB10", "AAGGTTAAGAGAGGACAAAGGTTTCAACGCTTCAGCACCT"),
    ("NBD114_NB11", "AAGGTTAATCCATTCCCTCCGATAGATGAAACCAGCACCT"),
    ("NBD114_NB11_v14", "AAGGTTAAGTTGAGTTACAAAGCACCGATCAGCAGCACCT"),
    ("NBD114_NB12", "AAGGTTAACAGGTAGAAAGAAGCAGAATCGGACAGCACCT"),
];

#[derive(Debug, Clone)]
pub struct PoreTrimConfig {
    pub input: String,
    pub output: String,
    pub adapters_path: Option<String>,
    pub stats_path: Option<String>,
    pub end_threshold: f64,
    pub middle_threshold: f64,
    pub end_size: usize,
    pub discard_middle: bool,
    pub min_len: usize,
    pub extra_end_trim: usize,
    pub extra_middle_trim: usize,
    pub threads: usize,
    pub fasta_wrap: usize,
    pub overwrite: bool,
    pub ziplevel: i32,
}

impl Default for PoreTrimConfig {
    fn default() -> Self {
        Self {
            input: String::new(),
            output: String::new(),
            adapters_path: None,
            stats_path: None,
            end_threshold: 0.75,
            middle_threshold: 0.85,
            end_size: 150,
            discard_middle: false,
            min_len: 200,
            extra_end_trim: 0,
            extra_middle_trim: 0,
            threads: std::thread::available_parallelism()
                .map(|n| n.get())
                .unwrap_or(1),
            fasta_wrap: 0,
            overwrite: true,
            ziplevel: 2,
        }
    }
}

#[derive(Debug, Clone, Default)]
pub struct PoreTrimStats {
    pub reads_in: u64,
    pub bases_in: u64,
    pub reads_out: u64,
    pub bases_out: u64,
    pub start_trimmed_reads: u64,
    pub end_trimmed_reads: u64,
    pub end_trimmed_bases: u64,
    pub middle_chimera_reads: u64,
    pub middle_splits: u64,
    pub middle_discarded: u64,
    pub too_short_discarded: u64,
}

#[inline]
fn base_to_2bit(b: u8) -> usize {
    match b {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' | b'U' | b'u' => 3,
        _ => 4,
    }
}

/// Compiled adapter pattern with Myers bitmasks for forward and reversed orientation.
struct AdapterPattern {
    #[allow(dead_code)]
    name: String,
    seq: Vec<u8>,
    peq_fwd: [u64; 4],
    peq_rev: [u64; 4],
    myers_len: usize,
}

impl AdapterPattern {
    fn new(name: String, seq: Vec<u8>) -> Self {
        let rev_seq: Vec<u8> = seq.iter().copied().rev().collect();
        let myers_len = seq.len().min(64);
        let peq_fwd = build_peq(&seq[..myers_len]);
        let peq_rev = build_peq(&rev_seq[..myers_len]);
        Self {
            name,
            seq,
            peq_fwd,
            peq_rev,
            myers_len,
        }
    }
}

fn build_peq(pat: &[u8]) -> [u64; 4] {
    let mut peq = [0u64; 4];
    for (i, &b) in pat.iter().enumerate() {
        let c = base_to_2bit(b);
        if c < 4 {
            peq[c] |= 1u64 << i;
        }
    }
    peq
}

/// Precompiled adapter library and flat k=9 CSR seed index.
struct AdapterIndex {
    patterns: Vec<AdapterPattern>,
    seed_offsets: Vec<u32>,
    seed_entries: Vec<(u16, u16)>,
}

impl AdapterIndex {
    fn build(adapters_path: Option<&str>) -> Result<Self, String> {
        let mut raw: Vec<(String, Vec<u8>)> = Vec::new();
        if let Some(path) = adapters_path {
            let mut reader = SeqReader::open(path)
                .map_err(|e| format!("failed opening adapters file '{path}': {e}"))?;
            let mut rec = SeqRecord {
                header: Vec::new(),
                seq: Vec::new(),
                qual: None,
            };
            while reader
                .next_record(&mut rec)
                .map_err(|e| format!("error reading adapters '{path}': {e}"))?
            {
                let seq: Vec<u8> = rec.seq.iter().map(|b| b.to_ascii_uppercase()).collect();
                if seq.len() >= 12 {
                    let name = String::from_utf8_lossy(&rec.header).into_owned();
                    raw.push((name, seq));
                }
            }
            if raw.is_empty() {
                return Err(format!("no valid adapter sequences (>=12 bp) in '{path}'"));
            }
        } else {
            for &(name, seq) in BUILTIN_ADAPTERS {
                raw.push((name.to_string(), seq.as_bytes().to_vec()));
            }
        }

        // Add forward and reverse-complement patterns, deduplicating exact sequences.
        let mut patterns: Vec<AdapterPattern> = Vec::with_capacity(raw.len() * 2);
        let mut seen: std::collections::HashSet<Vec<u8>> = std::collections::HashSet::new();
        for (name, seq) in raw {
            if seen.insert(seq.clone()) {
                patterns.push(AdapterPattern::new(name.clone(), seq.clone()));
            }
            let rc = revcomp(&seq);
            if seen.insert(rc.clone()) {
                patterns.push(AdapterPattern::new(format!("{name}_rc"), rc));
            }
        }

        // Build k=9 CSR seed table across all adapter patterns with length >= 18.
        let mut counts = vec![0u32; SEED_TABLE_SIZE];
        for pat in &patterns {
            if pat.seq.len() < 18 {
                continue;
            }
            for_each_kmer(&pat.seq, |kmer, _| {
                counts[kmer as usize] += 1;
            });
        }
        let mut seed_offsets = vec![0u32; SEED_TABLE_SIZE + 1];
        let mut total = 0u32;
        for i in 0..SEED_TABLE_SIZE {
            seed_offsets[i] = total;
            total += counts[i];
        }
        seed_offsets[SEED_TABLE_SIZE] = total;

        let mut cursors = seed_offsets[..SEED_TABLE_SIZE].to_vec();
        let mut seed_entries = vec![(0u16, 0u16); total as usize];
        for (pid, pat) in patterns.iter().enumerate() {
            if pat.seq.len() < 18 {
                continue;
            }
            for_each_kmer(&pat.seq, |kmer, pos| {
                let slot = cursors[kmer as usize] as usize;
                cursors[kmer as usize] += 1;
                seed_entries[slot] = (pid as u16, pos as u16);
            });
        }

        Ok(Self {
            patterns,
            seed_offsets,
            seed_entries,
        })
    }
}

#[inline]
fn for_each_kmer<F: FnMut(u32, usize)>(seq: &[u8], mut f: F) {
    let mut kmer: u32 = 0;
    let mut valid = 0usize;
    for (i, &b) in seq.iter().enumerate() {
        let c = base_to_2bit(b);
        if c < 4 {
            kmer = ((kmer << 2) | (c as u32)) & SEED_MASK;
            valid += 1;
            if valid >= SEED_K {
                f(kmer, i + 1 - SEED_K);
            }
        } else {
            kmer = 0;
            valid = 0;
        }
    }
}

/// Bit-parallel Myers semi-global edit-distance scan of pattern `peq` (length `m <= 64`)
/// against `text`. Returns `(min_dist, best_end_exclusive)`.
#[inline]
fn myers_semiglobal(peq: &[u64; 4], m: usize, text: &[u8]) -> (usize, usize) {
    let mut pv: u64 = !0u64;
    let mut mv: u64 = 0u64;
    let mut score = m;
    let high_bit: u64 = 1u64 << (m - 1);
    let mut best_dist = m;
    let mut best_end = 0usize;

    for (j, &b) in text.iter().enumerate() {
        let c = base_to_2bit(b);
        let eq = if c < 4 { peq[c] } else { 0u64 };
        let xv = eq | mv;
        let xh = (((eq & pv).wrapping_add(pv)) ^ pv) | eq;
        let mut ph = mv | !(xh | pv);
        let mut mh = pv & xh;
        if (ph & high_bit) != 0 {
            score += 1;
        } else if (mh & high_bit) != 0 {
            score -= 1;
        }
        // Semi-global free start: row 0 horizontal delta is 0.
        ph <<= 1;
        mh <<= 1;
        pv = mh | !(xv | ph);
        mv = ph & xv;

        if score < best_dist {
            best_dist = score;
            best_end = j + 1;
        }
    }
    (best_dist, best_end)
}

/// Exact semi-global edit-distance DP returning `(min_dist, best_start, best_end)` for any length.
fn dp_semiglobal_coords(pat: &[u8], text: &[u8], prev: &mut Vec<u16>, curr: &mut Vec<u16>) -> (usize, usize, usize) {
    let m = pat.len();
    let n = text.len();
    if m == 0 || n == 0 {
        return (m, 0, 0);
    }
    // Track (cost, start_col) in flat vectors of size m+1.
    prev.clear();
    prev.resize(m + 1, 0);
    curr.clear();
    curr.resize(m + 1, 0);
    let mut prev_start = vec![0u32; m + 1];
    let mut curr_start = vec![0u32; m + 1];

    for i in 0..=m {
        prev[i] = i as u16;
        prev_start[i] = 0;
    }

    let mut best_dist = m as u16;
    let mut best_start = 0usize;
    let mut best_end = 0usize;

    for j in 1..=n {
        let tb = text[j - 1].to_ascii_uppercase();
        curr[0] = 0;
        curr_start[0] = j as u32;
        for i in 1..=m {
            let sub_cost = if pat[i - 1] == tb { 0u16 } else { 1u16 };
            let diag = prev[i - 1] + sub_cost;
            let up = curr[i - 1] + 1;
            let left = prev[i] + 1;
            if diag <= up && diag <= left {
                curr[i] = diag;
                curr_start[i] = prev_start[i - 1];
            } else if left <= up {
                curr[i] = left;
                curr_start[i] = prev_start[i];
            } else {
                curr[i] = up;
                curr_start[i] = curr_start[i - 1];
            }
        }
        if curr[m] < best_dist {
            best_dist = curr[m];
            best_start = curr_start[m] as usize;
            best_end = j;
        }
        std::mem::swap(prev, curr);
        std::mem::swap(&mut prev_start, &mut curr_start);
    }

    (best_dist as usize, best_start, best_end)
}

#[derive(Debug, Clone, Copy)]
struct AdapterHit {
    start: usize,
    end: usize,
    identity: f64,
}

/// Align one adapter pattern against `window` using Myers fast filter + exact coordinate recovery.
fn align_pattern_in_window(
    pat: &AdapterPattern,
    window: &[u8],
    threshold: f64,
    dp_prev: &mut Vec<u16>,
    dp_curr: &mut Vec<u16>,
) -> Option<AdapterHit> {
    let m = pat.seq.len();
    if window.len() < m / 2 || m == 0 {
        return None;
    }
    // Enforce higher identity on short primers (<24 bp) to avoid spurious random matches.
    let eff_threshold = if m < 24 {
        threshold.max(0.84)
    } else {
        threshold
    };
    let max_dist = ((1.0 - eff_threshold) * m as f64).floor() as usize;

    // Fast lossless Myers lower-bound check on first min(m, 64) bases.
    let (myers_dist, myers_end) = myers_semiglobal(&pat.peq_fwd, pat.myers_len, window);
    if myers_dist > max_dist {
        return None;
    }

    if m <= 64 {
        // Recover exact start coordinate by running Myers in reverse from `myers_end`.
        let sub_start = myers_end.saturating_sub(m + max_dist + 2);
        let slice = &window[sub_start..myers_end];
        let mut rev_pv: u64 = !0u64;
        let mut rev_mv: u64 = 0u64;
        let mut score = m;
        let high_bit: u64 = 1u64 << (m - 1);
        let mut best_rev_dist = m;
        let mut best_rev_len = m.min(slice.len());

        for (step, &b) in slice.iter().rev().enumerate() {
            let c = base_to_2bit(b);
            let eq = if c < 4 { pat.peq_rev[c] } else { 0u64 };
            let xv = eq | rev_mv;
            let xh = (((eq & rev_pv).wrapping_add(rev_pv)) ^ rev_pv) | eq;
            let mut ph = rev_mv | !(xh | rev_pv);
            let mut mh = rev_pv & xh;
            if (ph & high_bit) != 0 {
                score += 1;
            } else if (mh & high_bit) != 0 {
                score -= 1;
            }
            ph = (ph << 1) | 1;
            mh <<= 1;
            rev_pv = mh | !(xv | ph);
            rev_mv = ph & xv;
            if score < best_rev_dist {
                best_rev_dist = score;
                best_rev_len = step + 1;
            }
        }
        let start = myers_end.saturating_sub(best_rev_len);
        let id = 1.0 - (myers_dist as f64 / m as f64);
        if id >= threshold {
            return Some(AdapterHit {
                start,
                end: myers_end,
                identity: id,
            });
        }
        None
    } else {
        // Full exact semi-global DP on localized window around Myers hit.
        let win_s = myers_end.saturating_sub(pat.myers_len + max_dist + 4);
        let win_e = (myers_end + (m - pat.myers_len) + max_dist + 4).min(window.len());
        let (dist, rel_s, rel_e) = dp_semiglobal_coords(&pat.seq, &window[win_s..win_e], dp_prev, dp_curr);
        let id = 1.0 - (dist as f64 / m as f64);
        if dist <= max_dist && id >= threshold {
            Some(AdapterHit {
                start: win_s + rel_s,
                end: win_s + rel_e,
                identity: id,
            })
        } else {
            None
        }
    }
}

/// Find best adapter hit in a 5' or 3' end window.
fn find_best_end_hit(
    window: &[u8],
    index: &AdapterIndex,
    threshold: f64,
    is_start: bool,
    dp_prev: &mut Vec<u16>,
    dp_curr: &mut Vec<u16>,
) -> Option<AdapterHit> {
    let mut best: Option<AdapterHit> = None;
    for pat in &index.patterns {
        if let Some(hit) = align_pattern_in_window(pat, window, threshold, dp_prev, dp_curr) {
            let better = match best {
                None => true,
                Some(prev) => {
                    // Prefer higher identity, then deeper trim on the target end.
                    if (hit.identity - prev.identity).abs() > 0.02 {
                        hit.identity > prev.identity
                    } else if is_start {
                        hit.end > prev.end
                    } else {
                        hit.start < prev.start
                    }
                }
            };
            if better {
                best = Some(hit);
            }
        }
    }
    best
}

/// Find non-overlapping internal (middle) adapter hits using k=9 seeding + semi-global alignment.
fn find_middle_hits(
    seq: &[u8],
    interior_start: usize,
    interior_end: usize,
    index: &AdapterIndex,
    threshold: f64,
    candidates: &mut Vec<(u16, usize)>,
    dp_prev: &mut Vec<u16>,
    dp_curr: &mut Vec<u16>,
) -> Vec<AdapterHit> {
    let mut hits: Vec<AdapterHit> = Vec::new();
    if interior_end <= interior_start + 20 {
        return hits;
    }

    candidates.clear();
    let sub = &seq[interior_start..interior_end];
    for_each_kmer(sub, |kmer, rel_pos| {
        let s = index.seed_offsets[kmer as usize] as usize;
        let e = index.seed_offsets[kmer as usize + 1] as usize;
        for &(pid, a_off) in &index.seed_entries[s..e] {
            let abs_pos = interior_start + rel_pos;
            let est_start = abs_pos.saturating_sub(a_off as usize);
            candidates.push((pid, est_start));
        }
    });

    if candidates.is_empty() {
        return hits;
    }

    candidates.sort_unstable();
    let mut last_pid = u16::MAX;
    let mut last_bucket = usize::MAX;

    for &(pid, est_start) in candidates.iter() {
        let bucket = est_start / 16;
        if pid == last_pid && (bucket == last_bucket || bucket == last_bucket + 1) {
            continue;
        }
        last_pid = pid;
        last_bucket = bucket;

        let pat = &index.patterns[pid as usize];
        let m = pat.seq.len();
        let pad = ((1.0 - threshold) * m as f64).ceil() as usize + 6;
        let win_s = est_start.saturating_sub(pad).max(interior_start);
        let win_e = (est_start + m + pad).min(interior_end);
        if win_e <= win_s {
            continue;
        }
        if let Some(rel_hit) =
            align_pattern_in_window(pat, &seq[win_s..win_e], threshold, dp_prev, dp_curr)
        {
            hits.push(AdapterHit {
                start: win_s + rel_hit.start,
                end: win_s + rel_hit.end,
                identity: rel_hit.identity,
            });
        }
    }

    if hits.is_empty() {
        return hits;
    }

    // Sort and merge overlapping internal adapter hits.
    hits.sort_by_key(|h| (h.start, h.end));
    let mut merged: Vec<AdapterHit> = Vec::with_capacity(hits.len());
    for h in hits {
        if let Some(last) = merged.last_mut() {
            if h.start <= last.end + 15 {
                last.end = last.end.max(h.end);
                last.identity = last.identity.max(h.identity);
                continue;
            }
        }
        merged.push(h);
    }
    merged
}

/// Process a single ONT read: trim 5'/3' end adapters and split/discard internal chimeras.
fn process_read(
    rec: &SeqRecord,
    cfg: &PoreTrimConfig,
    index: &AdapterIndex,
    out_buf: &mut Vec<u8>,
    stats: &mut PoreTrimStats,
    candidates: &mut Vec<(u16, usize)>,
    dp_prev: &mut Vec<u16>,
    dp_curr: &mut Vec<u16>,
) {
    let len = rec.seq.len();
    stats.reads_in += 1;
    stats.bases_in += len as u64;

    if len == 0 {
        stats.too_short_discarded += 1;
        return;
    }

    // 1. 5' end adapter scan.
    let start_win_len = cfg.end_size.min(len);
    let mut trim_start = 0usize;
    if let Some(hit) = find_best_end_hit(
        &rec.seq[..start_win_len],
        index,
        cfg.end_threshold,
        true,
        dp_prev,
        dp_curr,
    ) {
        trim_start = (hit.end + cfg.extra_end_trim).min(len);
        stats.start_trimmed_reads += 1;
        stats.end_trimmed_bases += trim_start as u64;
    }

    // 2. 3' end adapter scan.
    let mut trim_end = len;
    if trim_end > trim_start {
        let rem = trim_end - trim_start;
        let end_win_len = cfg.end_size.min(rem);
        let end_win_start = trim_end - end_win_len;
        if let Some(hit) = find_best_end_hit(
            &rec.seq[end_win_start..trim_end],
            index,
            cfg.end_threshold,
            false,
            dp_prev,
            dp_curr,
        ) {
            let abs_start = (end_win_start + hit.start).saturating_sub(cfg.extra_end_trim);
            let cut = trim_end.saturating_sub(abs_start.max(trim_start));
            trim_end = abs_start.max(trim_start);
            stats.end_trimmed_reads += 1;
            stats.end_trimmed_bases += cut as u64;
        }
    }

    if trim_end.saturating_sub(trim_start) < cfg.min_len {
        stats.too_short_discarded += 1;
        return;
    }

    // 3. Internal (middle) chimera scan.
    let margin = (cfg.end_size / 3).max(20);
    let mid_start = trim_start + margin;
    let mid_end = trim_end.saturating_sub(margin);
    let mid_hits = find_middle_hits(
        &rec.seq,
        mid_start,
        mid_end,
        index,
        cfg.middle_threshold,
        candidates,
        dp_prev,
        dp_curr,
    );

    if !mid_hits.is_empty() {
        stats.middle_chimera_reads += 1;
        if cfg.discard_middle {
            stats.middle_discarded += 1;
            return;
        }

        // Split chimeric read into clean sub-reads around internal adapter spans.
        let mut segments: Vec<(usize, usize)> = Vec::with_capacity(mid_hits.len() + 1);
        let mut cursor = trim_start;
        for h in &mid_hits {
            let seg_end = h.start.saturating_sub(cfg.extra_middle_trim);
            if seg_end > cursor && seg_end - cursor >= cfg.min_len {
                segments.push((cursor, seg_end));
            }
            cursor = (h.end + cfg.extra_middle_trim).min(trim_end);
        }
        if trim_end > cursor && trim_end - cursor >= cfg.min_len {
            segments.push((cursor, trim_end));
        }

        if segments.is_empty() {
            stats.too_short_discarded += 1;
            return;
        }

        stats.middle_splits += 1;
        let (id_part, rest_part) = split_header_id(&rec.header);
        let mut sub_hdr = Vec::with_capacity(rec.header.len() + 16);
        for (idx, &(s, e)) in segments.iter().enumerate() {
            sub_hdr.clear();
            sub_hdr.extend_from_slice(id_part);
            sub_hdr.extend_from_slice(format!("_{}", idx + 1).as_bytes());
            if !rest_part.is_empty() {
                sub_hdr.extend_from_slice(rest_part);
            }
            let sub_q = rec.qual.as_ref().map(|q| &q[s..e]);
            let _ = write_record_parts(out_buf, &sub_hdr, &rec.seq[s..e], sub_q, cfg.fasta_wrap);
            stats.reads_out += 1;
            stats.bases_out += (e - s) as u64;
        }
    } else {
        let sub_q = rec.qual.as_ref().map(|q| &q[trim_start..trim_end]);
        let _ = write_record_parts(
            out_buf,
            &rec.header,
            &rec.seq[trim_start..trim_end],
            sub_q,
            cfg.fasta_wrap,
        );
        stats.reads_out += 1;
        stats.bases_out += (trim_end - trim_start) as u64;
    }
}

#[inline]
fn split_header_id(header: &[u8]) -> (&[u8], &[u8]) {
    for (i, &b) in header.iter().enumerate() {
        if b == b' ' || b == b'\t' {
            return (&header[..i], &header[i..]);
        }
    }
    (header, &[])
}

fn merge_stats(dst: &mut PoreTrimStats, src: &PoreTrimStats) {
    dst.reads_in += src.reads_in;
    dst.bases_in += src.bases_in;
    dst.reads_out += src.reads_out;
    dst.bases_out += src.bases_out;
    dst.start_trimmed_reads += src.start_trimmed_reads;
    dst.end_trimmed_reads += src.end_trimmed_reads;
    dst.end_trimmed_bases += src.end_trimmed_bases;
    dst.middle_chimera_reads += src.middle_chimera_reads;
    dst.middle_splits += src.middle_splits;
    dst.middle_discarded += src.middle_discarded;
    dst.too_short_discarded += src.too_short_discarded;
}

pub fn run_poretrim_config(cfg: &PoreTrimConfig) -> Result<PoreTrimStats, String> {
    if cfg.input.is_empty() {
        return Err("poretrim requires in=<ont.fq[.gz]>".to_string());
    }
    if cfg.output.is_empty() {
        return Err("poretrim requires out=<trimmed.fq[.gz]>".to_string());
    }
    check_overwrite(&cfg.output, cfg.overwrite)?;

    let t0 = Instant::now();
    let index = AdapterIndex::build(cfg.adapters_path.as_deref())?;
    let mut reader = SeqReader::open(&cfg.input)
        .map_err(|e| format!("failed opening '{}': {e}", cfg.input))?;
    let mut writer = open_output_async(&cfg.output, cfg.ziplevel, false, cfg.threads >= 2)
        .map_err(|e| format!("failed opening '{}': {e}", cfg.output))?;

    let mut stats = PoreTrimStats::default();
    let threads = cfg.threads.max(1);
    const BATCH_READS: usize = 512;
    const BATCH_BYTES: usize = 4 * 1024 * 1024;

    if threads == 1 {
        let mut rec = SeqRecord {
            header: Vec::new(),
            seq: Vec::new(),
            qual: None,
        };
        let mut out_buf = Vec::with_capacity(64 * 1024);
        let mut candidates = Vec::with_capacity(64);
        let mut dp_prev = Vec::with_capacity(128);
        let mut dp_curr = Vec::with_capacity(128);

        while reader
            .next_record(&mut rec)
            .map_err(|e| format!("read error: {e}"))?
        {
            out_buf.clear();
            process_read(
                &rec,
                cfg,
                &index,
                &mut out_buf,
                &mut stats,
                &mut candidates,
                &mut dp_prev,
                &mut dp_curr,
            );
            if !out_buf.is_empty() {
                writer
                    .write_all(&out_buf)
                    .map_err(|e| format!("write error: {e}"))?;
            }
        }
    } else {
        let mut batch: Vec<SeqRecord> = Vec::with_capacity(BATCH_READS);
        let mut eof = false;
        while !eof {
            batch.clear();
            let mut batch_bytes = 0usize;
            while batch.len() < BATCH_READS && batch_bytes < BATCH_BYTES {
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

            let chunk_size = (batch.len() + threads - 1) / threads;
            let mut results: Vec<(Vec<u8>, PoreTrimStats)> = (0..threads)
                .map(|_| (Vec::new(), PoreTrimStats::default()))
                .collect();
            let idx_ref = &index;

            std::thread::scope(|scope| {
                let mut slice_rest: &[SeqRecord] = &batch;
                let mut res_iter = results.iter_mut();
                while !slice_rest.is_empty() {
                    let take = chunk_size.min(slice_rest.len());
                    let (chunk, rest) = slice_rest.split_at(take);
                    slice_rest = rest;
                    let slot = res_iter.next().unwrap();
                    scope.spawn(move || {
                        let mut out_buf = Vec::with_capacity(
                            chunk.iter().map(|r| r.seq.len() * 2 + 128).sum(),
                        );
                        let mut st = PoreTrimStats::default();
                        let mut candidates = Vec::with_capacity(64);
                        let mut dp_prev = Vec::with_capacity(128);
                        let mut dp_curr = Vec::with_capacity(128);
                        for rec in chunk {
                            process_read(
                                rec,
                                cfg,
                                idx_ref,
                                &mut out_buf,
                                &mut st,
                                &mut candidates,
                                &mut dp_prev,
                                &mut dp_curr,
                            );
                        }
                        *slot = (out_buf, st);
                    });
                }
            });

            for (buf, st) in &results {
                if !buf.is_empty() {
                    writer
                        .write_all(buf)
                        .map_err(|e| format!("write error: {e}"))?;
                }
                merge_stats(&mut stats, st);
            }
        }
    }

    writer.finish().map_err(|e| format!("flush error: {e}"))?;

    if let Some(ref sp) = cfg.stats_path {
        write_poretrim_stats(sp, &stats)?;
    }

    let elapsed = t0.elapsed().as_secs_f64();
    eprintln!(
        "poretrim-rs: in={} out={} start_trim={} end_trim={} end_trim_bp={} chimeras={} splits={} discarded_mid={} short_drop={} time={:.3}s",
        stats.reads_in,
        stats.reads_out,
        stats.start_trimmed_reads,
        stats.end_trimmed_reads,
        stats.end_trimmed_bases,
        stats.middle_chimera_reads,
        stats.middle_splits,
        stats.middle_discarded,
        stats.too_short_discarded,
        elapsed
    );

    Ok(stats)
}

fn write_poretrim_stats(path: &str, s: &PoreTrimStats) -> Result<(), String> {
    if let Some(parent) = Path::new(path).parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent).map_err(|e| format!("{e}"))?;
        }
    }
    let f = File::create(path).map_err(|e| format!("failed creating stats '{path}': {e}"))?;
    let mut w = BufWriter::new(f);
    writeln!(w, "metric\tvalue").map_err(|e| format!("{e}"))?;
    writeln!(w, "reads_in\t{}", s.reads_in).map_err(|e| format!("{e}"))?;
    writeln!(w, "bases_in\t{}", s.bases_in).map_err(|e| format!("{e}"))?;
    writeln!(w, "reads_out\t{}", s.reads_out).map_err(|e| format!("{e}"))?;
    writeln!(w, "bases_out\t{}", s.bases_out).map_err(|e| format!("{e}"))?;
    writeln!(w, "start_trimmed_reads\t{}", s.start_trimmed_reads).map_err(|e| format!("{e}"))?;
    writeln!(w, "end_trimmed_reads\t{}", s.end_trimmed_reads).map_err(|e| format!("{e}"))?;
    writeln!(w, "end_trimmed_bases\t{}", s.end_trimmed_bases).map_err(|e| format!("{e}"))?;
    writeln!(w, "middle_chimera_reads\t{}", s.middle_chimera_reads).map_err(|e| format!("{e}"))?;
    writeln!(w, "middle_splits\t{}", s.middle_splits).map_err(|e| format!("{e}"))?;
    writeln!(w, "middle_discarded\t{}", s.middle_discarded).map_err(|e| format!("{e}"))?;
    writeln!(w, "too_short_discarded\t{}", s.too_short_discarded).map_err(|e| format!("{e}"))?;
    w.flush().map_err(|e| format!("{e}"))
}

pub fn run_cli(args: &[String]) -> Result<(), String> {
    let mut cfg = PoreTrimConfig::default();

    for item in parse_args(args) {
        match item {
            ArgItem::Flag(f) => match f.as_str() {
                "help" => {
                    print_help();
                    return Ok(());
                }
                "discard-middle" | "discard_middle" => cfg.discard_middle = true,
                _ => return Err(format!("unknown poretrim flag: --{f}")),
            },
            ArgItem::Kv { key, val } => match key.as_str() {
                "in" | "input" => cfg.input = val,
                "out" | "output" => cfg.output = val,
                "adapters" => cfg.adapters_path = Some(val),
                "stats" => cfg.stats_path = Some(val),
                "end-threshold" | "end_threshold" => {
                    cfg.end_threshold = parse_f64(&val, "end-threshold")?
                }
                "middle-threshold" | "middle_threshold" => {
                    cfg.middle_threshold = parse_f64(&val, "middle-threshold")?
                }
                "end-size" | "end_size" => cfg.end_size = parse_usize(&val, "end-size")?,
                "discard-middle" | "discard_middle" => cfg.discard_middle = parse_bool(&val)?,
                "min-len" | "min_len" | "minlen" => cfg.min_len = parse_usize(&val, "min-len")?,
                "extra-end-trim" | "extra_end_trim" => {
                    cfg.extra_end_trim = parse_usize(&val, "extra-end-trim")?
                }
                "extra-middle-trim" | "extra_middle_trim" => {
                    cfg.extra_middle_trim = parse_usize(&val, "extra-middle-trim")?
                }
                "threads" | "t" => cfg.threads = parse_threads(&val)?,
                "overwrite" | "ow" => cfg.overwrite = parse_bool(&val)?,
                "ziplevel" | "zl" => cfg.ziplevel = parse_usize(&val, "ziplevel")? as i32,
                _ => return Err(format!("unknown poretrim parameter: {key}={val}")),
            },
            ArgItem::Positional(p) => {
                if cfg.input.is_empty() {
                    cfg.input = p;
                } else if cfg.output.is_empty() {
                    cfg.output = p;
                } else {
                    return Err(format!("unexpected positional argument: {p}"));
                }
            }
        }
    }

    run_poretrim_config(&cfg).map(|_| ())
}

fn print_help() {
    eprintln!(
        "Usage: poretrim in=<ont.fq[.gz]> out=<trimmed.fq[.gz]> [options]\n\
         \n\
         Options:\n\
           --adapters <file.fa>      Custom adapter FASTA (default: built-in ONT LSK/NBD/RBK/RPB)\n\
           --end-threshold 0.75      Min alignment identity on 5'/3' ends (0..1)\n\
           --middle-threshold 0.85   Min alignment identity for internal chimera adapters (0..1)\n\
           --end-size 150            End search window size in bp\n\
           --discard-middle          Discard chimeric reads instead of splitting them\n\
           --min-len 200             Minimum read/sub-read length to retain\n\
           --threads <N>             Number of worker threads\n\
           --stats <file.tsv>        Optional summary statistics TSV\n\
           ow=t, zl=2                Overwrite output, gzip compression level"
    );
}
