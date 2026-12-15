//! CRISPR direct-repeat/spacer array detector (minced / CRT essence).
//! Finds exact or 1-mismatch `23–47 bp` direct repeats separated by `20–60 bp` unique spacers
//! occurring at least `3` times on a contig.

use crate::fasta::{decode_base, Contig};

/// Configuration for CRISPR array detection.
#[derive(Clone, Copy, Debug)]
pub struct CrisprConfig {
    pub min_repeat_len: usize,
    pub max_repeat_len: usize,
    pub min_spacer_len: usize,
    pub max_spacer_len: usize,
    pub min_repeats: usize,
    pub max_mismatches: usize,
}

impl Default for CrisprConfig {
    fn default() -> Self {
        Self {
            min_repeat_len: 23,
            max_repeat_len: 47,
            min_spacer_len: 20,
            max_spacer_len: 60,
            min_repeats: 3,
            max_mismatches: 1,
        }
    }
}

/// A detected CRISPR array in 0-based half-open genomic coordinates `[start, end)`.
#[derive(Clone, Debug)]
pub struct CrisprArray {
    pub contig_index: usize,
    /// 0-based inclusive start of the first repeat.
    pub start: usize,
    /// 0-based exclusive end of the last repeat.
    pub end: usize,
    pub repeat_consensus: String,
    pub repeat_len: usize,
    pub num_repeats: usize,
    pub num_spacers: usize,
    pub avg_spacer_len: f64,
    /// 0-based start positions of each repeat copy in the array.
    pub repeat_starts: Vec<usize>,
}

/// Detect all non-overlapping CRISPR arrays on `contig`.
pub fn scan_crispr_contig(contig: &Contig, cfg: &CrisprConfig) -> Vec<CrisprArray> {
    let seq = &contig.seq;
    let n = seq.len();
    let min_period = cfg.min_repeat_len + cfg.min_spacer_len; // 43
    let max_period = cfg.max_repeat_len + cfg.max_spacer_len; // 107
    if n < cfg.min_repeats * cfg.min_repeat_len + (cfg.min_repeats - 1) * cfg.min_spacer_len {
        return Vec::new();
    }

    // Use 8-mer exact seeds (65,536-slot last-seen table) to locate periodic repeats in O(N).
    // Any 23-bp repeat with <= 1 mismatch contains at least one exact 11-mer, hence always an exact 8-mer.
    const K: usize = 8;
    const MASK: usize = (1 << (2 * K)) - 1;
    let mut last_pos = vec![u32::MAX; 1 << (2 * K)];
    let mut prev_pos = vec![u32::MAX; 1 << (2 * K)];

    let mut raw_arrays: Vec<CrisprArray> = Vec::new();
    let mut kmer = 0usize;
    let mut valid = 0usize;
    let mut skip_until = 0usize;

    for i in 0..n {
        let b = seq[i];
        if b > 3 {
            valid = 0;
            kmer = 0;
            continue;
        }
        kmer = ((kmer << 2) | (b as usize)) & MASK;
        valid += 1;
        if valid < K {
            continue;
        }
        let pos = i + 1 - K;
        let p1 = last_pos[kmer];
        let p0 = prev_pos[kmer];
        prev_pos[kmer] = p1;
        last_pos[kmer] = pos as u32;

        if pos < skip_until || p1 == u32::MAX {
            continue;
        }

        // Check if `pos` forms a periodic pair with `p1` (or `p0`) within `[min_period, max_period]`.
        let mut seed_pair: Option<(usize, usize)> = None;
        for cand_p in [p1, p0] {
            if cand_p == u32::MAX {
                continue;
            }
            let cp = cand_p as usize;
            let dist = pos - cp;
            if dist >= min_period && dist <= max_period {
                seed_pair = Some((cp, pos));
                break;
            }
        }

        let Some((s1, s2)) = seed_pair else {
            continue;
        };

        if let Some(arr) = extend_crispr_seed(seq, contig.index, s1, s2, K, cfg) {
            skip_until = arr.end;
            raw_arrays.push(arr);
        }
    }

    // Deduplicate any overlapping CRISPR arrays (keep the one with more repeats / longer span).
    raw_arrays.sort_by(|a, b| {
        b.num_repeats
            .cmp(&a.num_repeats)
            .then_with(|| (b.end - b.start).cmp(&(a.end - a.start)))
    });
    let mut kept: Vec<CrisprArray> = Vec::new();
    for arr in raw_arrays {
        if kept.iter().all(|k| arr.end <= k.start || arr.start >= k.end) {
            kept.push(arr);
        }
    }
    kept.sort_by_key(|a| (a.start, a.end));
    kept
}

/// Extend a pair of 8-mer hits `(s1, s2)` into a full direct-repeat CRISPR array.
fn extend_crispr_seed(
    seq: &[u8],
    contig_index: usize,
    s1: usize,
    s2: usize,
    k: usize,
    cfg: &CrisprConfig,
) -> Option<CrisprArray> {
    let n = seq.len();
    let period = s2 - s1;

    // Extend the initial pair left and right allowing up to `cfg.max_mismatches` mismatches.
    let mut left_ext = 0usize;
    let mut right_ext = k;
    let mut mism = 0usize;

    // Greedy left extension (prefer exact matches, accept at most 1 mismatch if >= 3 matches follow).
    while left_ext < s1 && left_ext + right_ext < cfg.max_repeat_len {
        let p1 = s1 - left_ext - 1;
        let p2 = s2 - left_ext - 1;
        if seq[p1] < 4 && seq[p1] == seq[p2] {
            left_ext += 1;
        } else if mism < cfg.max_mismatches
            && p1 >= 3
            && seq[p1 - 1] < 4
            && seq[p1 - 1] == seq[p2 - 1]
            && seq[p1 - 2] < 4
            && seq[p1 - 2] == seq[p2 - 2]
            && seq[p1 - 3] < 4
            && seq[p1 - 3] == seq[p2 - 3]
        {
            mism += 1;
            left_ext += 1;
        } else {
            break;
        }
    }

    // Greedy right extension.
    while s2 + right_ext < n && left_ext + right_ext < cfg.max_repeat_len {
        let p1 = s1 + right_ext;
        let p2 = s2 + right_ext;
        if seq[p1] < 4 && seq[p1] == seq[p2] {
            right_ext += 1;
        } else if mism < cfg.max_mismatches
            && p2 + 3 < n
            && seq[p1 + 1] < 4
            && seq[p1 + 1] == seq[p2 + 1]
            && seq[p1 + 2] < 4
            && seq[p1 + 2] == seq[p2 + 2]
            && seq[p1 + 3] < 4
            && seq[p1 + 3] == seq[p2 + 3]
        {
            mism += 1;
            right_ext += 1;
        } else {
            break;
        }
    }

    let init_len = left_ext + right_ext;
    if init_len < cfg.min_repeat_len || init_len > cfg.max_repeat_len {
        return None;
    }

    let r1 = s1 - left_ext;
    let r2 = s2 - left_ext;
    let sp1 = r2.checked_sub(r1 + init_len)?;
    if sp1 < cfg.min_spacer_len || sp1 > cfg.max_spacer_len {
        return None;
    }

    // Collect all repeat occurrences scanning forward from `r2` and backward from `r1`.
    let template = &seq[r1..r1 + init_len];
    let mut starts = vec![r1, r2];

    // Forward scan.
    let mut cur = r2;
    loop {
        let min_next = cur + init_len + cfg.min_spacer_len;
        let max_next = (cur + init_len + cfg.max_spacer_len).min(n.saturating_sub(init_len));
        if min_next > max_next {
            break;
        }
        // Check expected period first, then scan window `[min_next..=max_next]`.
        let mut best_p: Option<(usize, usize)> = None;
        let approx = cur + period;
        for cand in min_next..=max_next {
            let hd = hamming_bounded(&seq[cand..cand + init_len], template, cfg.max_mismatches);
            if hd <= cfg.max_mismatches {
                let d_err = cand.abs_diff(approx);
                if best_p.map_or(true, |(bp, bhd)| {
                    hd < bhd || (hd == bhd && d_err < bp.abs_diff(approx))
                }) {
                    best_p = Some((cand, hd));
                }
            }
        }
        if let Some((next_p, _)) = best_p {
            starts.push(next_p);
            cur = next_p;
        } else {
            break;
        }
    }

    // Backward scan from `r1`.
    let mut cur_back = r1;
    loop {
        if cur_back < init_len + cfg.min_spacer_len {
            break;
        }
        let max_prev = cur_back - init_len - cfg.min_spacer_len;
        let min_prev = cur_back.saturating_sub(init_len + cfg.max_spacer_len);
        let approx = cur_back.saturating_sub(period);
        let mut best_p: Option<(usize, usize)> = None;
        for cand in min_prev..=max_prev {
            let hd = hamming_bounded(&seq[cand..cand + init_len], template, cfg.max_mismatches);
            if hd <= cfg.max_mismatches {
                let d_err = cand.abs_diff(approx);
                if best_p.map_or(true, |(bp, bhd)| {
                    hd < bhd || (hd == bhd && d_err < bp.abs_diff(approx))
                }) {
                    best_p = Some((cand, hd));
                }
            }
        }
        if let Some((prev_p, _)) = best_p {
            starts.push(prev_p);
            cur_back = prev_p;
        } else {
            break;
        }
    }

    if starts.len() < cfg.min_repeats {
        return None;
    }
    starts.sort_unstable();

    // Refine repeat boundaries across all copies using majority-rule column consensus.
    let mut r_len = init_len;
    // Try expanding left across all copies if >= 80% agree on a non-N base.
    while r_len < cfg.max_repeat_len && starts[0] > 0 {
        let mut counts = [0usize; 4];
        for &st in &starts {
            let b = seq[st - 1];
            if b < 4 {
                counts[b as usize] += 1;
            }
        }
        let max_c = *counts.iter().max().unwrap();
        if max_c * 5 >= starts.len() * 4 {
            // Check spacer lengths remain >= min_spacer_len.
            if starts.windows(2).all(|w| w[1] >= w[0] + r_len + 1 + cfg.min_spacer_len) {
                for st in &mut starts {
                    *st -= 1;
                }
                r_len += 1;
                continue;
            }
        }
        break;
    }
    // Try expanding right across all copies if >= 80% agree on a non-N base.
    while r_len < cfg.max_repeat_len && *starts.last().unwrap() + r_len < n {
        let mut counts = [0usize; 4];
        for &st in &starts {
            let b = seq[st + r_len];
            if b < 4 {
                counts[b as usize] += 1;
            }
        }
        let max_c = *counts.iter().max().unwrap();
        if max_c * 5 >= starts.len() * 4 {
            if starts.windows(2).all(|w| w[1] >= w[0] + r_len + 1 + cfg.min_spacer_len) {
                r_len += 1;
                continue;
            }
        }
        break;
    }

    // If the repeat hit `max_repeat_len` and flanking columns still match >= 80% across copies,
    // this is a longer (> max_repeat_len) tandem repeat rather than a CRISPR direct repeat.
    if r_len == cfg.max_repeat_len {
        let mut left_cont = false;
        if starts[0] > 0 {
            let mut counts = [0usize; 4];
            for &st in &starts {
                let b = seq[st - 1];
                if b < 4 {
                    counts[b as usize] += 1;
                }
            }
            if *counts.iter().max().unwrap() * 5 >= starts.len() * 4 {
                left_cont = true;
            }
        }
        let mut right_cont = false;
        if *starts.last().unwrap() + r_len < n {
            let mut counts = [0usize; 4];
            for &st in &starts {
                let b = seq[st + r_len];
                if b < 4 {
                    counts[b as usize] += 1;
                }
            }
            if *counts.iter().max().unwrap() * 5 >= starts.len() * 4 {
                right_cont = true;
            }
        }
        if left_cont || right_cont {
            return None;
        }
    }

    // Trim ragged boundary columns where consensus agreement < 75%.
    while r_len > cfg.min_repeat_len {
        let mut counts = [0usize; 4];
        for &st in &starts {
            let b = seq[st];
            if b < 4 {
                counts[b as usize] += 1;
            }
        }
        if *counts.iter().max().unwrap() * 4 < starts.len() * 3 {
            for st in &mut starts {
                *st += 1;
            }
            r_len -= 1;
        } else {
            break;
        }
    }
    while r_len > cfg.min_repeat_len {
        let mut counts = [0usize; 4];
        for &st in &starts {
            let b = seq[st + r_len - 1];
            if b < 4 {
                counts[b as usize] += 1;
            }
        }
        if *counts.iter().max().unwrap() * 4 < starts.len() * 3 {
            r_len -= 1;
        } else {
            break;
        }
    }

    if r_len < cfg.min_repeat_len || r_len > cfg.max_repeat_len {
        return None;
    }

    // Build majority consensus repeat sequence.
    let mut consensus_enc = Vec::with_capacity(r_len);
    for col in 0..r_len {
        let mut counts = [0usize; 4];
        for &st in &starts {
            let b = seq[st + col];
            if b < 4 {
                counts[b as usize] += 1;
            }
        }
        let best_b = counts
            .iter()
            .enumerate()
            .max_by_key(|&(_, &c)| c)
            .map(|(idx, _)| idx as u8)
            .unwrap_or(0);
        consensus_enc.push(best_b);
    }

    // Reject low-complexity / microsatellite / homopolymer repeats.
    if is_low_complexity_repeat(&consensus_enc) {
        return None;
    }

    // Verify core copies are within `cfg.max_mismatches` of consensus and spacers are valid & non-identical.
    let mut valid_starts: Vec<usize> = starts
        .into_iter()
        .filter(|&st| hamming_bounded(&seq[st..st + r_len], &consensus_enc, cfg.max_mismatches) <= cfg.max_mismatches)
        .collect();
    if valid_starts.len() < cfg.min_repeats {
        return None;
    }

    // Check one flanking degenerate leader/trailer repeat at the expected array period (matching
    // MinCED/CRT terminal repeat extension, where the final repeat often accumulates mutations).
    let core_sp_sum: usize = valid_starts
        .windows(2)
        .map(|w| w[1].saturating_sub(w[0] + r_len))
        .sum();
    let avg_sp = core_sp_sum / (valid_starts.len() - 1).max(1);
    let max_term_mism = r_len / 3; // >= 67% positional identity
    if avg_sp >= cfg.min_spacer_len && avg_sp <= cfg.max_spacer_len {
        // Right trailer repeat check
        let last_st = *valid_starts.last().unwrap();
        let approx_r = last_st + r_len + avg_sp;
        let r_lo = (last_st + r_len + cfg.min_spacer_len).max(approx_r.saturating_sub(5));
        let r_hi = (last_st + r_len + cfg.max_spacer_len)
            .min(approx_r + 5)
            .min(n.saturating_sub(r_len));
        let mut best_r: Option<(usize, usize)> = None;
        for cand in r_lo..=r_hi {
            let hd = hamming_bounded(&seq[cand..cand + r_len], &consensus_enc, max_term_mism);
            if hd <= max_term_mism {
                let d_err = cand.abs_diff(approx_r);
                if best_r.map_or(true, |(bp, bhd)| {
                    hd < bhd || (hd == bhd && d_err < bp.abs_diff(approx_r))
                }) {
                    best_r = Some((cand, hd));
                }
            }
        }
        if let Some((cand, _)) = best_r {
            valid_starts.push(cand);
        }

        // Left leader repeat check
        let first_st = valid_starts[0];
        if first_st >= r_len + cfg.min_spacer_len {
            let approx_l = first_st.saturating_sub(r_len + avg_sp);
            let l_lo = first_st
                .saturating_sub(r_len + cfg.max_spacer_len)
                .max(approx_l.saturating_sub(5));
            let l_hi = (first_st - r_len - cfg.min_spacer_len).min(approx_l + 5);
            let mut best_l: Option<(usize, usize)> = None;
            for cand in l_lo..=l_hi {
                let hd = hamming_bounded(&seq[cand..cand + r_len], &consensus_enc, max_term_mism);
                if hd <= max_term_mism {
                    let d_err = cand.abs_diff(approx_l);
                    if best_l.map_or(true, |(bp, bhd)| {
                        hd < bhd || (hd == bhd && d_err < bp.abs_diff(approx_l))
                    }) {
                        best_l = Some((cand, hd));
                    }
                }
            }
            if let Some((cand, _)) = best_l {
                valid_starts.insert(0, cand);
            }
        }
    }

    let mut spacer_sum = 0usize;
    let mut spacers: Vec<&[u8]> = Vec::with_capacity(valid_starts.len() - 1);
    for w in valid_starts.windows(2) {
        let sp_start = w[0] + r_len;
        let sp_end = w[1];
        if sp_end <= sp_start {
            return None;
        }
        let sp_len = sp_end - sp_start;
        if sp_len < cfg.min_spacer_len || sp_len > cfg.max_spacer_len {
            return None;
        }
        spacer_sum += sp_len;
        spacers.push(&seq[sp_start..sp_end]);
    }

    // Real CRISPR spacers are distinct; reject tandem protein/DNA repeats where adjacent spacers
    // share >= 70% positional identity.
    let mut high_sim_pairs = 0usize;
    for w in spacers.windows(2) {
        let min_l = w[0].len().min(w[1].len());
        let matches = w[0]
            .iter()
            .zip(w[1].iter())
            .filter(|&(a, b)| *a < 4 && a == b)
            .count();
        if matches * 10 >= min_l * 7 {
            high_sim_pairs += 1;
        }
    }
    if !spacers.is_empty() && high_sim_pairs * 2 >= spacers.len() {
        return None;
    }

    let repeat_consensus =
        String::from_utf8(consensus_enc.iter().map(|&b| decode_base(b)).collect()).unwrap();
    let arr_start = valid_starts[0];
    let arr_end = *valid_starts.last().unwrap() + r_len;
    let num_repeats = valid_starts.len();
    let num_spacers = num_repeats - 1;
    let avg_spacer_len = spacer_sum as f64 / num_spacers as f64;

    Some(CrisprArray {
        contig_index,
        start: arr_start,
        end: arr_end,
        repeat_consensus,
        repeat_len: r_len,
        num_repeats,
        num_spacers,
        avg_spacer_len,
        repeat_starts: valid_starts,
    })
}

#[inline(always)]
fn hamming_bounded(a: &[u8], b: &[u8], limit: usize) -> usize {
    let mut d = 0usize;
    for (&x, &y) in a.iter().zip(b.iter()) {
        if x >= 4 || y >= 4 || x != y {
            d += 1;
            if d > limit {
                return d;
            }
        }
    }
    d
}

/// Reject homopolymers, dinucleotide/trinucleotide microsatellites, and low-entropy repeats.
fn is_low_complexity_repeat(seq: &[u8]) -> bool {
    let len = seq.len();
    if len < 12 {
        return true;
    }
    // Check base composition: no single base > 65% and at least 3 distinct bases.
    let mut counts = [0usize; 4];
    for &b in seq {
        if b < 4 {
            counts[b as usize] += 1;
        }
    }
    let distinct = counts.iter().filter(|&&c| c > 0).count();
    if distinct < 3 {
        return true;
    }
    if *counts.iter().max().unwrap() * 100 > len * 65 {
        return true;
    }
    // Reject short internal periodicity (period 1..=6 matching >= 80%).
    for p in 1..=6usize {
        let mut eq = 0usize;
        for i in p..len {
            if seq[i] == seq[i - p] {
                eq += 1;
            }
        }
        if eq * 10 >= (len - p) * 8 {
            return true;
        }
    }
    false
}
