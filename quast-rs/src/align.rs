//! Parallel minimizer seed-chaining, anchor-guided banded Gotoh alignment, and optimal contig tiling.

use std::sync::atomic::{AtomicUsize, Ordering};

use crate::index::{unpack_posting, RefIndex};
use crate::minimizer::{extract_minimizers, Minimizer};
use crate::seq::{comp_nt4, get_4bit, FastaRecord, NT4_TABLE};

/// Parameters controlling alignment, chaining, and misassembly thresholds.
#[derive(Clone, Copy, Debug)]
pub struct AlignParams {
    pub min_alignment: usize,
    pub min_identity: f64,
    pub extensive_mis_size: usize,
    pub local_mis_size: usize,
    pub circular: bool,
    pub threads: usize,
}

/// A verified collinear alignment block between a contig and a reference sequence.
#[derive(Clone, Debug)]
pub struct AlignmentBlock {
    pub ref_id: u32,
    pub species_id: u32,
    pub strand: u8,
    /// 0-based half-open coordinates on the forward contig.
    pub q_start: usize,
    pub q_end: usize,
    /// 0-based half-open coordinates on the forward reference sequence.
    pub r_start: usize,
    pub r_end: usize,
    pub matches: usize,
    pub mismatches: usize,
    pub n_aligned: usize,
    pub short_indels: usize,
    pub long_indels: usize,
    pub indel_bases: usize,
    pub identity: f64,
}

impl AlignmentBlock {
    #[inline]
    pub fn q_len(&self) -> usize {
        self.q_end.saturating_sub(self.q_start)
    }

    #[inline]
    pub fn r_len(&self) -> usize {
        self.r_end.saturating_sub(self.r_start)
    }

    #[inline]
    pub fn total_indels(&self) -> usize {
        self.short_indels + self.long_indels
    }

    #[inline]
    pub fn aligned_bases(&self) -> usize {
        self.matches + self.mismatches + self.indel_bases
    }

    #[inline]
    fn base_score(&self) -> f64 {
        (self.matches as f64) - 2.0 * ((self.mismatches + self.indel_bases) as f64)
    }
}

/// Alignment result for one contig.
#[derive(Clone, Debug)]
pub struct ContigAlignment {
    pub contig_idx: usize,
    pub contig_name: String,
    pub contig_len: usize,
    pub blocks: Vec<AlignmentBlock>,
}

/// Aligns all kept contigs against `index` in parallel with deterministic ordering.
pub fn align_contigs(
    contigs: &[FastaRecord],
    index: &RefIndex,
    params: AlignParams,
) -> Vec<ContigAlignment> {
    let n = contigs.len();
    if n == 0 {
        return Vec::new();
    }
    let threads = params.threads.max(1).min(n);

    // Pre-allocate result slots; each thread writes exclusively to its claimed indices.
    let mut results: Vec<Option<ContigAlignment>> = (0..n).map(|_| None).collect();
    let next_idx = AtomicUsize::new(0);

    std::thread::scope(|scope| {
        let res_base = results.as_mut_ptr() as usize;
        let next_ref = &next_idx;
        let mut handles = Vec::with_capacity(threads);

        for _ in 0..threads {
            handles.push(scope.spawn(move || {
                let mut scratch = WorkerScratch::default();
                loop {
                    let idx = next_ref.fetch_add(1, Ordering::Relaxed);
                    if idx >= n {
                        break;
                    }
                    let rec = &contigs[idx];
                    let blocks = align_single_contig(&rec.seq, index, params, &mut scratch);
                    let aln = ContigAlignment {
                        contig_idx: idx,
                        contig_name: rec.name.clone(),
                        contig_len: rec.seq.len(),
                        blocks,
                    };
                    // Safety: each `idx` is claimed by at most one worker thread.
                    unsafe {
                        *(res_base as *mut Option<ContigAlignment>).add(idx) = Some(aln);
                    }
                }
            }));
        }

        for h in handles {
            h.join().expect("alignment worker panicked");
        }
    });

    results
        .into_iter()
        .map(|opt| opt.expect("missing contig alignment result"))
        .collect()
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct Anchor {
    ref_strand: u32,
    r_start: u32,
    q_so: u32,
}

#[derive(Clone, Debug)]
struct CandidateChain {
    ref_id: u32,
    strand: u8,
    score: f32,
    q_start_est: usize,
    q_end_est: usize,
    anchors: Vec<(u32, u32)>,
}

#[derive(Default)]
struct WorkerScratch {
    mins: Vec<Minimizer>,
    anchors: Vec<Anchor>,
    dp: Vec<f32>,
    prev: Vec<i32>,
    used: Vec<bool>,
    order: Vec<usize>,
    gotoh: GotohScratch,
    q_slice: Vec<u8>,
    r_slice: Vec<u8>,
}

fn align_single_contig(
    seq: &[u8],
    index: &RefIndex,
    params: AlignParams,
    scratch: &mut WorkerScratch,
) -> Vec<AlignmentBlock> {
    let q_len = seq.len();
    let k = index.k;
    if q_len < k {
        return Vec::new();
    }

    extract_minimizers(seq, k, index.w, &mut scratch.mins);
    if scratch.mins.is_empty() {
        return Vec::new();
    }

    scratch.anchors.clear();
    let k_u32 = k as u32;
    let q_len_u32 = q_len as u32;

    for m in &scratch.mins {
        let posts = index.get_postings(m.hash);
        if posts.is_empty() {
            continue;
        }
        for &word in posts {
            let (ref_id, r_pos, r_strand) = unpack_posting(word);
            let strand = m.strand ^ r_strand;
            let r_start = r_pos + 1 - k_u32;
            let q_so = if strand == 0 {
                m.pos + 1 - k_u32
            } else {
                (q_len_u32 - 1) - m.pos
            };
            scratch.anchors.push(Anchor {
                ref_strand: (ref_id << 1) | (strand as u32),
                r_start,
                q_so,
            });
        }
    }

    if scratch.anchors.is_empty() {
        return Vec::new();
    }

    scratch.anchors.sort_unstable();
    scratch.anchors.dedup();

    // Extract collinear chains independently per `(ref_id, strand)` group.
    let mut candidates: Vec<CandidateChain> = Vec::new();
    let max_seed_gap: i32 = 1000;
    let max_diag_jump: i32 = params.local_mis_size as i32;
    let min_anchors: usize = if q_len < 120 { 1 } else { 2 };
    let min_est_span: usize = params.min_alignment.saturating_sub(40);

    let mut g_start = 0usize;
    while g_start < scratch.anchors.len() {
        let rs = scratch.anchors[g_start].ref_strand;
        let mut g_end = g_start + 1;
        while g_end < scratch.anchors.len() && scratch.anchors[g_end].ref_strand == rs {
            g_end += 1;
        }
        let group = &scratch.anchors[g_start..g_end];
        let m = group.len();
        if m >= min_anchors {
            let ref_id = rs >> 1;
            let strand = (rs & 1) as u8;
            chain_group(
                group,
                ref_id,
                strand,
                q_len,
                k,
                max_seed_gap,
                max_diag_jump,
                min_anchors,
                min_est_span,
                &mut scratch.dp,
                &mut scratch.prev,
                &mut scratch.used,
                &mut scratch.order,
                &mut candidates,
            );
        }
        g_start = g_end;
    }

    if candidates.is_empty() {
        return Vec::new();
    }

    // Prune heavily dominated secondary chains before base-level alignment.
    let kept_candidates = prune_candidates(candidates, q_len);

    // Perform anchor-guided base-level alignment + end extension on each kept chain.
    let mut blocks: Vec<AlignmentBlock> = Vec::with_capacity(kept_candidates.len());
    for cand in &kept_candidates {
        if let Some(blk) = verify_and_align_chain(
            seq,
            index,
            cand,
            params,
            &mut scratch.q_slice,
            &mut scratch.r_slice,
            &mut scratch.gotoh,
        ) {
            blocks.push(blk);
        }
    }

    if blocks.is_empty() {
        return Vec::new();
    }

    // Select the optimal tiling of alignment blocks along the contig.
    select_best_blocks(blocks, params)
}

#[allow(clippy::too_many_arguments)]
fn chain_group(
    group: &[Anchor],
    ref_id: u32,
    strand: u8,
    q_len: usize,
    k: usize,
    max_seed_gap: i32,
    max_diag_jump: i32,
    min_anchors: usize,
    min_est_span: usize,
    dp: &mut Vec<f32>,
    prev: &mut Vec<i32>,
    used: &mut Vec<bool>,
    order: &mut Vec<usize>,
    out: &mut Vec<CandidateChain>,
) {
    let m = group.len();
    dp.clear();
    dp.resize(m, k as f32);
    prev.clear();
    prev.resize(m, -1);

    let k_i32 = k as i32;
    const MAX_LOOKBACK: usize = 64;
    const MAX_SKIPS: usize = 20;

    for i in 0..m {
        let ri = group[i].r_start as i32;
        let qi = group[i].q_so as i32;
        let mut best_sc = k as f32;
        let mut best_p = -1i32;
        let mut best_diff = i32::MAX;
        let mut checked = 0usize;
        let mut skips = 0usize;

        let mut j = i;
        while j > 0 {
            j -= 1;
            let dr = ri - (group[j].r_start as i32);
            if dr > max_seed_gap {
                break;
            }
            if dr <= 0 {
                continue;
            }
            let dq = qi - (group[j].q_so as i32);
            if dq <= 0 || dq > max_seed_gap {
                continue;
            }
            let diff = (dr - dq).abs();
            if diff > max_diag_jump {
                continue;
            }
            checked += 1;
            let gain = dr.min(dq).min(k_i32) as f32;
            let pen = if diff == 0 {
                0.0
            } else {
                0.5 * (diff as f32) + 2.0 * (diff as f32).ln()
            };
            let sc = dp[j] + gain - pen;
            if sc > best_sc || (sc == best_sc && diff < best_diff) {
                best_sc = sc;
                best_p = j as i32;
                best_diff = diff;
                skips = 0;
            } else {
                skips += 1;
                if skips >= MAX_SKIPS {
                    break;
                }
            }
            if checked >= MAX_LOOKBACK {
                break;
            }
        }
        dp[i] = best_sc;
        prev[i] = best_p;
    }

    order.clear();
    order.extend(0..m);
    order.sort_unstable_by(|&a, &b| {
        dp[b]
            .total_cmp(&dp[a])
            .then_with(|| group[a].r_start.cmp(&group[b].r_start))
            .then_with(|| group[a].q_so.cmp(&group[b].q_so))
    });

    used.clear();
    used.resize(m, false);

    for &end_idx in order.iter() {
        if used[end_idx] {
            continue;
        }
        let mut chain_indices: Vec<usize> = Vec::new();
        let mut cur = end_idx as i32;
        while cur >= 0 {
            let idx = cur as usize;
            if used[idx] {
                break;
            }
            chain_indices.push(idx);
            cur = prev[idx];
        }
        if chain_indices.len() < min_anchors {
            for &idx in &chain_indices {
                used[idx] = true;
            }
            continue;
        }
        for &idx in &chain_indices {
            used[idx] = true;
        }
        chain_indices.reverse();

        let first = group[chain_indices[0]];
        let last = group[*chain_indices.last().unwrap()];
        let q_so_start = first.q_so as usize;
        let q_so_end = (last.q_so as usize) + k;
        let r_span = (last.r_start as usize) + k - (first.r_start as usize);
        let q_span = q_so_end.saturating_sub(q_so_start);
        if r_span < min_est_span && q_span < min_est_span {
            continue;
        }

        let (q_start_est, q_end_est) = if strand == 0 {
            (q_so_start, q_so_end)
        } else {
            (q_len.saturating_sub(q_so_end), q_len.saturating_sub(q_so_start))
        };

        let anchors: Vec<(u32, u32)> = chain_indices
            .iter()
            .map(|&idx| (group[idx].r_start, group[idx].q_so))
            .collect();

        out.push(CandidateChain {
            ref_id,
            strand,
            score: dp[end_idx],
            q_start_est,
            q_end_est,
            anchors,
        });
    }
}

/// Retains top competing chains across every region of the contig while discarding noise.
fn prune_candidates(mut cands: Vec<CandidateChain>, q_len: usize) -> Vec<CandidateChain> {
    if cands.len() <= 16 {
        return cands;
    }
    cands.sort_unstable_by(|a, b| {
        b.score
            .total_cmp(&a.score)
            .then_with(|| (b.q_end_est - b.q_start_est).cmp(&(a.q_end_est - a.q_start_est)))
            .then_with(|| a.ref_id.cmp(&b.ref_id))
            .then_with(|| a.strand.cmp(&b.strand))
            .then_with(|| a.q_start_est.cmp(&b.q_start_est))
    });

    let bin_size = (q_len / 4096).max(64);
    let n_bins = (q_len / bin_size) + 1;
    let mut bin_count = vec![0u16; n_bins];
    let mut bin_best = vec![0.0f32; n_bins];

    let mut kept = Vec::with_capacity(cands.len().min(64));
    for c in cands {
        let b0 = (c.q_start_est / bin_size).min(n_bins - 1);
        let b1 = (c.q_end_est.saturating_sub(1) / bin_size).min(n_bins - 1);
        let mut keep = false;
        for b in b0..=b1 {
            if bin_count[b] < 6 || (bin_count[b] < 10 && c.score >= 0.85 * bin_best[b]) {
                keep = true;
                break;
            }
        }
        if keep {
            for b in b0..=b1 {
                bin_count[b] = bin_count[b].saturating_add(1);
                if c.score > bin_best[b] {
                    bin_best[b] = c.score;
                }
            }
            kept.push(c);
        }
    }
    kept
}

/// Reads base at oriented position `p` on query (`strand == 0`: forward, `strand == 1`: RC).
#[inline(always)]
fn query_nt4(seq: &[u8], strand: u8, p: usize) -> u8 {
    if strand == 0 {
        NT4_TABLE[seq[p] as usize]
    } else {
        comp_nt4(NT4_TABLE[seq[seq.len() - 1 - p] as usize])
    }
}

/// Performs anchor-guided exact base-level alignment and X-drop end extension for a candidate chain.
fn verify_and_align_chain(
    seq: &[u8],
    index: &RefIndex,
    cand: &CandidateChain,
    params: AlignParams,
    q_slice: &mut Vec<u8>,
    r_slice: &mut Vec<u8>,
    gotoh: &mut GotohScratch,
) -> Option<AlignmentBlock> {
    let ref_seq = &index.refs[cand.ref_id as usize];
    let r_len = ref_seq.len as usize;
    let r_off = ref_seq.offset;
    let q_len = seq.len();
    let k = index.k;
    let strand = cand.strand;

    let (first_r, first_q) = (cand.anchors[0].0 as usize, cand.anchors[0].1 as usize);
    let (last_r, last_q) = (
        cand.anchors.last().unwrap().0 as usize,
        cand.anchors.last().unwrap().1 as usize,
    );

    // Left X-drop ungapped extension from the first anchor.
    let (left_ext, l_eq, l_mm, l_ns) = extend_left(seq, strand, index, r_off, first_r, first_q);
    // Right X-drop ungapped extension from the last anchor.
    let (right_ext, r_eq, r_mm, r_ns) =
        extend_right(seq, strand, index, r_off, r_len, last_r + k, last_q + k);

    let mut matches: usize = l_eq + r_eq + k;
    let mut mismatches: usize = l_mm + r_mm;
    let mut n_aligned: usize = l_ns + r_ns;
    let mut short_indels: usize = 0;
    let mut long_indels: usize = 0;
    let mut indel_bases: usize = 0;

    let mut cur_r = first_r + k;
    let mut cur_q = first_q + k;

    for &(nr_u32, nq_u32) in &cand.anchors[1..] {
        let nr = nr_u32 as usize;
        let nq = nq_u32 as usize;
        let gap_r = (nr as i64) - (cur_r as i64);
        let gap_q = (nq as i64) - (cur_q as i64);

        if gap_r <= 0 && gap_q <= 0 && gap_r == gap_q {
            // Overlapping or abutting anchors on the exact same diagonal.
            let added = (k as i64) + gap_r;
            if added > 0 {
                matches += added as usize;
            }
            cur_r = nr + k;
            cur_q = nq + k;
            continue;
        }

        if gap_r == gap_q && gap_r > 0 {
            let len = gap_r as usize;
            let mut eq = 0usize;
            let mut mm = 0usize;
            let mut ns = 0usize;
            for d in 0..len {
                let rb = get_4bit(&index.ref_4bit, r_off, cur_r + d);
                let qb = query_nt4(seq, strand, cur_q + d);
                if rb < 4 && qb < 4 {
                    if rb == qb {
                        eq += 1;
                    } else {
                        mm += 1;
                    }
                } else {
                    ns += 1;
                }
            }
            if mm * 4 <= len || len <= 4 {
                matches += eq + k;
                mismatches += mm;
                n_aligned += ns;
                cur_r = nr + k;
                cur_q = nq + k;
                continue;
            }
        }

        // Indel or dense substitution gap: run banded Gotoh DP on the small inter-anchor slice.
        let mut s_r = cur_r;
        let mut s_q = cur_q;
        if gap_r < 0 || gap_q < 0 {
            let backup = ((-gap_r).max(-gap_q) as usize)
                .min(cur_r.saturating_sub(first_r))
                .min(cur_q.saturating_sub(first_q))
                .min(k);
            s_r -= backup;
            s_q -= backup;
            matches = matches.saturating_sub(backup);
        }

        r_slice.clear();
        for p in s_r..nr {
            r_slice.push(get_4bit(&index.ref_4bit, r_off, p));
        }
        q_slice.clear();
        for p in s_q..nq {
            q_slice.push(query_nt4(seq, strand, p));
        }

        let stats = banded_gotoh_align(r_slice, q_slice, gotoh);
        matches += stats.matches + k;
        mismatches += stats.mismatches;
        n_aligned += stats.n_aligned;
        short_indels += stats.short_indels;
        long_indels += stats.long_indels;
        indel_bases += stats.indel_bases;

        cur_r = nr + k;
        cur_q = nq + k;
    }

    let r_start = first_r - left_ext;
    let r_end = last_r + k + right_ext;
    let q_so_start = first_q - left_ext;
    let q_so_end = last_q + k + right_ext;

    let (q_start, q_end) = if strand == 0 {
        (q_so_start, q_so_end)
    } else {
        (q_len - q_so_end, q_len - q_so_start)
    };

    let q_span = q_end.saturating_sub(q_start);
    let r_span = r_end.saturating_sub(r_start);
    if q_span < params.min_alignment || r_span < params.min_alignment {
        return None;
    }

    let denom = (matches + mismatches + indel_bases).max(1);
    let identity = 100.0 * (matches as f64) / (denom as f64);
    if identity < params.min_identity {
        return None;
    }

    Some(AlignmentBlock {
        ref_id: cand.ref_id,
        species_id: ref_seq.species_id,
        strand,
        q_start,
        q_end,
        r_start,
        r_end,
        matches,
        mismatches,
        n_aligned,
        short_indels,
        long_indels,
        indel_bases,
        identity,
    })
}

fn extend_left(
    seq: &[u8],
    strand: u8,
    index: &RefIndex,
    r_off: u64,
    r_start: usize,
    q_start: usize,
) -> (usize, usize, usize, usize) {
    let max_d = r_start.min(q_start).min(2000);
    let mut score: i32 = 0;
    let mut best_score: i32 = 0;
    let mut best_d: usize = 0;
    let mut eq = 0usize;
    let mut mm = 0usize;
    let mut ns = 0usize;
    let mut best_eq = 0usize;
    let mut best_mm = 0usize;
    let mut best_ns = 0usize;

    for d in 1..=max_d {
        let rb = get_4bit(&index.ref_4bit, r_off, r_start - d);
        let qb = query_nt4(seq, strand, q_start - d);
        if rb < 4 && qb < 4 {
            if rb == qb {
                score += 2;
                eq += 1;
            } else {
                score -= 4;
                mm += 1;
            }
        } else {
            score -= 1;
            ns += 1;
        }
        if score >= best_score {
            best_score = score;
            best_d = d;
            best_eq = eq;
            best_mm = mm;
            best_ns = ns;
        } else if best_score - score > 24 {
            break;
        }
    }
    (best_d, best_eq, best_mm, best_ns)
}

fn extend_right(
    seq: &[u8],
    strand: u8,
    index: &RefIndex,
    r_off: u64,
    r_len: usize,
    r_end: usize,
    q_end: usize,
) -> (usize, usize, usize, usize) {
    let max_d = (r_len.saturating_sub(r_end))
        .min(seq.len().saturating_sub(q_end))
        .min(2000);
    let mut score: i32 = 0;
    let mut best_score: i32 = 0;
    let mut best_d: usize = 0;
    let mut eq = 0usize;
    let mut mm = 0usize;
    let mut ns = 0usize;
    let mut best_eq = 0usize;
    let mut best_mm = 0usize;
    let mut best_ns = 0usize;

    for d in 0..max_d {
        let rb = get_4bit(&index.ref_4bit, r_off, r_end + d);
        let qb = query_nt4(seq, strand, q_end + d);
        if rb < 4 && qb < 4 {
            if rb == qb {
                score += 2;
                eq += 1;
            } else {
                score -= 4;
                mm += 1;
            }
        } else {
            score -= 1;
            ns += 1;
        }
        if score >= best_score {
            best_score = score;
            best_d = d + 1;
            best_eq = eq;
            best_mm = mm;
            best_ns = ns;
        } else if best_score - score > 24 {
            break;
        }
    }
    (best_d, best_eq, best_mm, best_ns)
}

#[derive(Default)]
struct GotohScratch {
    h_prev: Vec<i32>,
    e_prev: Vec<i32>,
    f_prev: Vec<i32>,
    h_cur: Vec<i32>,
    e_cur: Vec<i32>,
    f_cur: Vec<i32>,
    tb: Vec<u8>,
    row_lo: Vec<usize>,
    row_off: Vec<usize>,
}

#[derive(Clone, Copy, Debug, Default)]
struct GapAlignStats {
    matches: usize,
    mismatches: usize,
    n_aligned: usize,
    short_indels: usize,
    long_indels: usize,
    indel_bases: usize,
}

/// Banded Gotoh affine-gap global alignment between two short inter-anchor slices.
fn banded_gotoh_align(r: &[u8], q: &[u8], sc: &mut GotohScratch) -> GapAlignStats {
    let m = r.len();
    let n = q.len();
    if m == 0 && n == 0 {
        return GapAlignStats::default();
    }
    if m == 0 {
        return GapAlignStats {
            short_indels: usize::from(n <= 5),
            long_indels: usize::from(n > 5),
            indel_bases: n,
            ..Default::default()
        };
    }
    if n == 0 {
        return GapAlignStats {
            short_indels: usize::from(m <= 5),
            long_indels: usize::from(m > 5),
            indel_bases: m,
            ..Default::default()
        };
    }

    const MATCH: i32 = 2;
    const MISMATCH: i32 = -4;
    const N_SCORE: i32 = -1;
    const GAP_OPEN: i32 = 4;
    const GAP_EXT: i32 = 1;
    const NEG_INF: i32 = -1_000_000_000;

    let half_band = (m.abs_diff(n) + 16).min(128);
    let band_width = 2 * half_band + 1;

    sc.row_lo.clear();
    sc.row_off.clear();
    sc.row_lo.reserve(m + 1);
    sc.row_off.reserve(m + 1);

    let mut total_cells = 0usize;
    for i in 0..=m {
        let center = (i * n) / m;
        let lo = center.saturating_sub(half_band);
        let hi = (center + half_band).min(n);
        sc.row_lo.push(lo);
        sc.row_off.push(total_cells);
        total_cells += hi - lo + 1;
    }

    sc.tb.clear();
    sc.tb.resize(total_cells, 0);

    sc.h_prev.clear();
    sc.h_prev.resize(band_width + 2, NEG_INF);
    sc.e_prev.clear();
    sc.e_prev.resize(band_width + 2, NEG_INF);
    sc.f_prev.clear();
    sc.f_prev.resize(band_width + 2, NEG_INF);
    sc.h_cur.clear();
    sc.h_cur.resize(band_width + 2, NEG_INF);
    sc.e_cur.clear();
    sc.e_cur.resize(band_width + 2, NEG_INF);
    sc.f_cur.clear();
    sc.f_cur.resize(band_width + 2, NEG_INF);

    // Traceback encoding per cell:
    // bits 0..2: H source (0 = diag, 1 = E/ins in query, 2 = F/del in query)
    // bit 2: E extends previous E (1) vs opens from H (0)
    // bit 3: F extends previous F (1) vs opens from H (0)
    let lo0 = sc.row_lo[0];
    let hi0 = (half_band).min(n);
    for j in lo0..=hi0 {
        let k = j - lo0;
        if j == 0 {
            sc.h_prev[k] = 0;
            sc.tb[sc.row_off[0] + k] = 0;
        } else {
            let cost = -(GAP_OPEN + GAP_EXT * (j as i32));
            sc.e_prev[k] = cost;
            sc.h_prev[k] = cost;
            sc.tb[sc.row_off[0] + k] = 1 | if j > 1 { 4 } else { 0 };
        }
    }

    let mut prev_lo = lo0;
    let mut prev_hi = hi0;

    for i in 1..=m {
        let center = (i * n) / m;
        let lo = center.saturating_sub(half_band);
        let hi = (center + half_band).min(n);
        let width = hi - lo + 1;
        for v in &mut sc.h_cur[..width] {
            *v = NEG_INF;
        }
        for v in &mut sc.e_cur[..width] {
            *v = NEG_INF;
        }
        for v in &mut sc.f_cur[..width] {
            *v = NEG_INF;
        }

        let rb = r[i - 1];
        let row_base = sc.row_off[i];

        for j in lo..=hi {
            let idx = j - lo;
            let mut tb_byte: u8 = 0;

            // F[i][j]: deletion in query (step from i-1, j).
            let f_val = if j >= prev_lo && j <= prev_hi {
                let pj = j - prev_lo;
                let open = sc.h_prev[pj] - GAP_OPEN - GAP_EXT;
                let ext = sc.f_prev[pj] - GAP_EXT;
                if ext >= open {
                    tb_byte |= 8;
                    ext
                } else {
                    open
                }
            } else {
                NEG_INF
            };
            sc.f_cur[idx] = f_val;

            // E[i][j]: insertion in query (step from i, j-1).
            let e_val = if j > lo {
                let open = sc.h_cur[idx - 1] - GAP_OPEN - GAP_EXT;
                let ext = sc.e_cur[idx - 1] - GAP_EXT;
                if ext >= open {
                    tb_byte |= 4;
                    ext
                } else {
                    open
                }
            } else {
                NEG_INF
            };
            sc.e_cur[idx] = e_val;

            // Diagonal match/mismatch (step from i-1, j-1).
            let diag = if j > 0 && (j - 1) >= prev_lo && (j - 1) <= prev_hi {
                let pj = (j - 1) - prev_lo;
                let qb = q[j - 1];
                let sub = if rb < 4 && qb < 4 {
                    if rb == qb { MATCH } else { MISMATCH }
                } else {
                    N_SCORE
                };
                sc.h_prev[pj] + sub
            } else {
                NEG_INF
            };

            let (best_h, h_src) = if diag >= e_val && diag >= f_val {
                (diag, 0u8)
            } else if e_val >= f_val {
                (e_val, 1u8)
            } else {
                (f_val, 2u8)
            };
            sc.h_cur[idx] = best_h;
            sc.tb[row_base + idx] = tb_byte | h_src;
        }

        std::mem::swap(&mut sc.h_prev, &mut sc.h_cur);
        std::mem::swap(&mut sc.e_prev, &mut sc.e_cur);
        std::mem::swap(&mut sc.f_prev, &mut sc.f_cur);
        prev_lo = lo;
        prev_hi = hi;
    }

    // Backtrack from (m, n) to (0, 0).
    let mut i = m;
    let mut j = n;
    let mut state: u8 = 0; // 0 = H, 1 = E (ins), 2 = F (del)
    let mut stats = GapAlignStats::default();
    let mut cur_gap_type: u8 = 0; // 0 = none, 1 = ins, 2 = del
    let mut cur_gap_len: usize = 0;

    let flush_gap = |g_type: &mut u8, g_len: &mut usize, st: &mut GapAlignStats| {
        if *g_type != 0 && *g_len > 0 {
            if *g_len <= 5 {
                st.short_indels += 1;
            } else {
                st.long_indels += 1;
            }
            st.indel_bases += *g_len;
        }
        *g_type = 0;
        *g_len = 0;
    };

    while i > 0 || j > 0 {
        let lo = sc.row_lo[i];
        let cell = sc.tb[sc.row_off[i] + (j - lo)];
        if state == 0 {
            let src = cell & 3;
            if src == 0 && i > 0 && j > 0 {
                flush_gap(&mut cur_gap_type, &mut cur_gap_len, &mut stats);
                let rb = r[i - 1];
                let qb = q[j - 1];
                if rb < 4 && qb < 4 {
                    if rb == qb {
                        stats.matches += 1;
                    } else {
                        stats.mismatches += 1;
                    }
                } else {
                    stats.n_aligned += 1;
                }
                i -= 1;
                j -= 1;
            } else if src == 1 && j > 0 {
                state = 1;
            } else if i > 0 {
                state = 2;
            } else {
                state = 1;
            }
        } else if state == 1 {
            if cur_gap_type != 1 {
                flush_gap(&mut cur_gap_type, &mut cur_gap_len, &mut stats);
                cur_gap_type = 1;
            }
            cur_gap_len += 1;
            let ext = (cell & 4) != 0;
            j -= 1;
            if !ext {
                state = 0;
            }
        } else {
            if cur_gap_type != 2 {
                flush_gap(&mut cur_gap_type, &mut cur_gap_len, &mut stats);
                cur_gap_type = 2;
            }
            cur_gap_len += 1;
            let ext = (cell & 8) != 0;
            i -= 1;
            if !ext {
                state = 0;
            }
        }
    }
    flush_gap(&mut cur_gap_type, &mut cur_gap_len, &mut stats);
    stats
}

/// Selects the optimal non-redundant ordered set of alignment blocks covering a contig.
fn select_best_blocks(mut blocks: Vec<AlignmentBlock>, params: AlignParams) -> Vec<AlignmentBlock> {
    if blocks.len() <= 1 {
        return blocks;
    }

    // Remove blocks strictly dominated (>95% query covered by >=4 higher-scoring blocks).
    if blocks.len() > 64 {
        blocks.sort_unstable_by(|a, b| {
            b.base_score()
                .total_cmp(&a.base_score())
                .then_with(|| a.ref_id.cmp(&b.ref_id))
                .then_with(|| a.r_start.cmp(&b.r_start))
        });
        let mut filtered: Vec<AlignmentBlock> = Vec::with_capacity(blocks.len().min(256));
        for blk in blocks {
            let mut dominators = 0usize;
            for kept in &filtered {
                let ov = blk.q_end.min(kept.q_end).saturating_sub(blk.q_start.max(kept.q_start));
                if ov * 100 >= blk.q_len() * 95 && kept.base_score() >= blk.base_score() * 0.99 {
                    dominators += 1;
                    if dominators >= 4 {
                        break;
                    }
                }
            }
            if dominators < 4 {
                filtered.push(blk);
            }
        }
        blocks = filtered;
    }

    blocks.sort_unstable_by(|a, b| {
        a.q_start
            .cmp(&b.q_start)
            .then_with(|| a.q_end.cmp(&b.q_end))
            .then_with(|| a.ref_id.cmp(&b.ref_id))
            .then_with(|| a.r_start.cmp(&b.r_start))
            .then_with(|| a.strand.cmp(&b.strand))
    });

    let n = blocks.len();
    let mut dp = vec![0.0f64; n];
    let mut prev = vec![-1i32; n];

    // Active predecessors whose `q_end + 50_000 >= bj.q_start`; retired blocks feed `far_best`.
    // Because `blocks` is sorted by `q_start`, retirement is monotonic and overlap-free.
    let mut active: Vec<usize> = Vec::with_capacity(n.min(64));
    let mut far_best_idx: i32 = -1;
    let mut far_best_val: f64 = f64::NEG_INFINITY;

    for j in 0..n {
        let bj = &blocks[j];
        let base_j = bj.base_score();
        let mut best_val = base_j;
        let mut best_p = -1i32;

        let mut keep = 0usize;
        for a_idx in 0..active.len() {
            let idx = active[a_idx];
            if blocks[idx].q_end + 50_000 < bj.q_start {
                if dp[idx] > far_best_val {
                    far_best_val = dp[idx];
                    far_best_idx = idx as i32;
                }
            } else {
                active[keep] = idx;
                keep += 1;
            }
        }
        active.truncate(keep);

        if far_best_idx >= 0 {
            let bi = &blocks[far_best_idx as usize];
            let pen = transition_penalty(bi, bj, params);
            let cand = far_best_val + base_j - pen;
            if cand > best_val {
                best_val = cand;
                best_p = far_best_idx;
            }
        }

        let len_j = bj.q_len();
        for &i in &active {
            let bi = &blocks[i];
            if bi.q_start >= bj.q_start || bi.q_end >= bj.q_end {
                continue;
            }
            let len_i = bi.q_len();
            let overlap = bi.q_end.saturating_sub(bj.q_start);
            let max_ov = (len_i.min(len_j) / 4).min(15_000);
            if overlap > max_ov {
                continue;
            }
            let new_bases = len_j - overlap;
            if new_bases < (params.min_alignment / 2).max(10) {
                continue;
            }
            let frac = (new_bases as f64) / (len_j as f64);
            let pen = transition_penalty(bi, bj, params);
            let cand = dp[i] + base_j * frac - pen;
            if cand > best_val {
                best_val = cand;
                best_p = i as i32;
            }
        }

        dp[j] = best_val;
        prev[j] = best_p;
        active.push(j);
    }

    let mut best_end = 0usize;
    for j in 1..n {
        if dp[j] > dp[best_end] {
            best_end = j;
        }
    }

    let mut chosen_idx = Vec::new();
    let mut cur = best_end as i32;
    while cur >= 0 {
        chosen_idx.push(cur as usize);
        cur = prev[cur as usize];
    }
    chosen_idx.reverse();

    chosen_idx.into_iter().map(|i| blocks[i].clone()).collect()
}

fn transition_penalty(a: &AlignmentBlock, b: &AlignmentBlock, params: AlignParams) -> f64 {
    if a.ref_id != b.ref_id {
        if a.species_id != b.species_id {
            400.0
        } else {
            300.0
        }
    } else if a.strand != b.strand {
        250.0
    } else {
        let q_gap = (b.q_start as i64) - (a.q_end as i64);
        let r_gap = if a.strand == 0 {
            (b.r_start as i64) - (a.r_end as i64)
        } else {
            (a.r_start as i64) - (b.r_end as i64)
        };
        let incon = (r_gap - q_gap).abs() as usize;
        if incon <= params.local_mis_size {
            0.0
        } else if incon <= params.extensive_mis_size {
            50.0
        } else {
            200.0
        }
    }
}
