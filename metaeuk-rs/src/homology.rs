//! Homology-guided eukaryotic intron-aware gene predictor (MetaEuk essence).
//!
//! Indexes reference eukaryotic proteins using Murphy-11 reduced-alphabet spaced seeds,
//! translates query contigs in all 6 reading frames, discovers ungapped BLOSUM62 exon HSPs,
//! chains collinear exons across reading frames on the same strand within `--max-intron`,
//! rescues missed internal short exons, and refines exact exon-intron boundaries to canonical
//! `GT-AG` (or `GC-AG`) splice sites across phase 0, 1, and 2 introns.

use std::collections::HashMap;
use std::path::Path;

use crate::fasta::{read_fasta, FastaRecord};
use crate::seq::{
    blosum62, compute_spaced_seed, encode_dna, encode_protein, is_start_codon, is_stop_codon,
    raw_to_bitscore, raw_to_evalue, reduce_murphy11, revcomp_encoded, translate_codon,
    translate_codon_aa_idx, AA_STOP, SEED_SHAPES, SEED_SPAN,
};
use crate::splice::{
    intron_length_score, is_gt_donor, is_valid_acceptor, score_acceptor, score_donor, Exon,
    PredictConfig, PredictedGene,
};

const BUCKET_BITS: u32 = 21;
const NUM_BUCKETS: usize = 1 << BUCKET_BITS;
const BUCKET_MASK: u32 = (NUM_BUCKETS as u32) - 1;
const MAX_KEY_OCC: usize = 256;

/// Prefix-bucketed CSR table for a single Murphy-11 spaced seed shape.
/// Each entry packs `(key_hi: 7 bits) << 42 | (target_id: 26 bits) << 16 | (target_pos: 16 bits)`.
struct SeedTable {
    offsets: Vec<u32>,
    entries: Vec<u64>,
}

impl SeedTable {
    fn build(proteins: &[Vec<u8>], shape_idx: usize) -> Self {
        let mut counts = vec![0u32; NUM_BUCKETS];
        let mut red = Vec::new();
        for seq in proteins {
            if seq.len() < SEED_SPAN {
                continue;
            }
            reduce_murphy11(seq, &mut red);
            let max_pos = (seq.len() - SEED_SPAN + 1).min(u16::MAX as usize);
            for pos in 0..max_pos {
                if let Some(key) = compute_spaced_seed(&red, pos, shape_idx) {
                    let b = (key & BUCKET_MASK) as usize;
                    counts[b] = counts[b].saturating_add(1);
                }
            }
        }

        let mut offsets = vec![0u32; NUM_BUCKETS + 1];
        let mut total = 0usize;
        for b in 0..NUM_BUCKETS {
            offsets[b] = total as u32;
            total += counts[b] as usize;
        }
        offsets[NUM_BUCKETS] = total as u32;

        let mut entries = vec![0u64; total];
        let mut cursor = offsets[..NUM_BUCKETS].to_vec();

        for (tid, seq) in proteins.iter().enumerate() {
            if seq.len() < SEED_SPAN || tid >= (1 << 26) {
                continue;
            }
            reduce_murphy11(seq, &mut red);
            let max_pos = (seq.len() - SEED_SPAN + 1).min(u16::MAX as usize);
            for pos in 0..max_pos {
                if let Some(key) = compute_spaced_seed(&red, pos, shape_idx) {
                    let b = (key & BUCKET_MASK) as usize;
                    let key_hi = (key >> BUCKET_BITS) as u64;
                    let packed = (key_hi << 42) | ((tid as u64) << 16) | (pos as u64);
                    let idx = cursor[b] as usize;
                    entries[idx] = packed;
                    cursor[b] += 1;
                }
            }
        }

        // Cap overly frequent exact keys within each bucket by sorting each small bucket on key_hi
        // and compacting buckets that exceed MAX_KEY_OCC per exact key.
        let mut compacted_entries = Vec::with_capacity(entries.len());
        let mut new_offsets = vec![0u32; NUM_BUCKETS + 1];
        for b in 0..NUM_BUCKETS {
            new_offsets[b] = compacted_entries.len() as u32;
            let s = offsets[b] as usize;
            let e = offsets[b + 1] as usize;
            let slice = &mut entries[s..e];
            if slice.len() <= MAX_KEY_OCC {
                compacted_entries.extend_from_slice(slice);
            } else {
                // Group by 7-bit key_hi (0..128) and deterministically stride-subsample keys
                // exceeding MAX_KEY_OCC so redundant protein families remain indexed.
                let mut hi_counts = [0usize; 128];
                for &v in slice.iter() {
                    hi_counts[((v >> 42) & 0x7F) as usize] += 1;
                }
                let mut hi_seen = [0usize; 128];
                let mut hi_kept = [0usize; 128];
                for &v in slice.iter() {
                    let hi = ((v >> 42) & 0x7F) as usize;
                    let cnt = hi_counts[hi];
                    if cnt <= MAX_KEY_OCC {
                        compacted_entries.push(v);
                    } else {
                        let stride = (cnt + MAX_KEY_OCC - 1) / MAX_KEY_OCC;
                        let idx = hi_seen[hi];
                        hi_seen[hi] = idx + 1;
                        if idx % stride == 0 && hi_kept[hi] < MAX_KEY_OCC {
                            compacted_entries.push(v);
                            hi_kept[hi] += 1;
                        }
                    }
                }
            }
        }
        new_offsets[NUM_BUCKETS] = compacted_entries.len() as u32;

        Self {
            offsets: new_offsets,
            entries: compacted_entries,
        }
    }

    #[inline]
    fn lookup(&self, key: u32) -> (&[u64], u64) {
        let b = (key & BUCKET_MASK) as usize;
        let s = self.offsets[b] as usize;
        let e = self.offsets[b + 1] as usize;
        (&self.entries[s..e], (key >> BUCKET_BITS) as u64)
    }
}

/// Indexed eukaryotic reference protein database.
pub struct ProteinIndex {
    pub ids: Vec<String>,
    pub seqs: Vec<Vec<u8>>,
    pub total_aa: usize,
    tables: [SeedTable; 2],
}

impl ProteinIndex {
    /// Builds an index directly from in-memory FASTA protein records.
    pub fn from_records(records: &[FastaRecord]) -> Self {
        let mut ids = Vec::with_capacity(records.len());
        let mut seqs = Vec::with_capacity(records.len());
        let mut total_aa = 0usize;
        for rec in records {
            let enc = encode_protein(&rec.seq);
            if enc.len() >= SEED_SPAN {
                total_aa += enc.len();
                ids.push(rec.id.clone());
                seqs.push(enc);
            }
        }
        let t0 = SeedTable::build(&seqs, 0);
        let t1 = SeedTable::build(&seqs, 1);
        Self {
            ids,
            seqs,
            total_aa,
            tables: [t0, t1],
        }
    }

    /// Reads a plain or `.gz` protein FASTA database and builds the Murphy-11 spaced-seed index.
    pub fn from_fasta(path: &Path) -> std::io::Result<Self> {
        let records = read_fasta(path, None, SEED_SPAN)?;
        Ok(Self::from_records(&records))
    }
}

#[derive(Debug, Clone)]
struct ExonHsp {
    target_id: u32,
    frame: u8,
    /// 0-based half-open nucleotide coordinates on the working strand (`q_nt_start % 3 == frame`).
    q_nt_start: usize,
    q_nt_end: usize,
    /// 0-based half-open amino-acid coordinates on the target protein.
    t_start: usize,
    t_end: usize,
    score: i32,
}

#[derive(Debug, Clone, Copy)]
struct RawHit {
    target_id: u32,
    frame: u8,
    diag: i32,
    q_pos: u32,
    t_pos: u16,
}

/// Translates all 3 reading frames of an encoded DNA strand into BLOSUM62 indices (`0..24`).
fn translate_3_frames(dna: &[u8]) -> [Vec<u8>; 3] {
    let n = dna.len();
    let mut frames = [Vec::new(), Vec::new(), Vec::new()];
    for f in 0..3 {
        if n < f + 3 {
            continue;
        }
        let n_codons = (n - f) / 3;
        let mut aa = Vec::with_capacity(n_codons);
        for c in 0..n_codons {
            let p = f + 3 * c;
            aa.push(translate_codon_aa_idx(dna[p], dna[p + 1], dna[p + 2]));
        }
        frames[f] = aa;
    }
    frames
}

/// Performs ungapped BLOSUM62 extension around `(q_seed, t_seed)` without crossing stop codons.
fn ungapped_extend(
    q_aa: &[u8],
    t_aa: &[u8],
    q_seed: usize,
    t_seed: usize,
) -> Option<(usize, usize, usize, usize, i32)> {
    const X_DROP: i32 = 22;

    if q_seed >= q_aa.len() || t_seed >= t_aa.len() {
        return None;
    }
    if q_aa[q_seed] == AA_STOP {
        return None;
    }

    // Score initial seed core (stopping at any stop codon)
    let init_len = SEED_SPAN
        .min(q_aa.len() - q_seed)
        .min(t_aa.len() - t_seed);
    let mut core_score = 0i32;
    let mut best_right_score = 0i32;
    let mut best_right_len = 0usize;
    for k in 0..init_len {
        let qa = q_aa[q_seed + k];
        if qa == AA_STOP {
            break;
        }
        core_score += blosum62(qa, t_aa[t_seed + k]);
        if core_score > best_right_score {
            best_right_score = core_score;
            best_right_len = k + 1;
        }
    }
    if best_right_len == 0 {
        return None;
    }

    // Extend right from q_seed + best_right_len
    let mut score = best_right_score;
    let mut max_r = best_right_score;
    let mut q_end = q_seed + best_right_len;
    let mut qr = q_end;
    let mut tr = t_seed + best_right_len;
    while qr < q_aa.len() && tr < t_aa.len() {
        let qa = q_aa[qr];
        if qa == AA_STOP {
            break;
        }
        score += blosum62(qa, t_aa[tr]);
        if score > max_r {
            max_r = score;
            q_end = qr + 1;
        } else if max_r - score > X_DROP {
            break;
        }
        qr += 1;
        tr += 1;
    }

    // Extend left from q_seed
    let mut score_l = 0i32;
    let mut max_l = 0i32;
    let mut q_start = q_seed;
    let mut t_start = t_seed;
    let mut ql = q_seed;
    let mut tl = t_seed;
    while ql > 0 && tl > 0 {
        ql -= 1;
        tl -= 1;
        let qa = q_aa[ql];
        if qa == AA_STOP {
            break;
        }
        score_l += blosum62(qa, t_aa[tl]);
        if score_l > max_l {
            max_l = score_l;
            q_start = ql;
            t_start = tl;
        } else if max_l - score_l > X_DROP {
            break;
        }
    }

    let total_score = max_r + max_l;
    // Trim negative-scoring ends (rarely needed, guarantees clean local HSP boundaries)
    let mut cur = 0i32;
    let mut best = 0i32;
    let mut trim_s = q_start;
    let mut best_s = q_start;
    let mut best_e = q_start;
    for i in q_start..q_end {
        let ti = t_start + (i - q_start);
        cur += blosum62(q_aa[i], t_aa[ti]);
        if cur <= 0 {
            cur = 0;
            trim_s = i + 1;
        } else if cur > best {
            best = cur;
            best_s = trim_s;
            best_e = i + 1;
        }
    }
    if best <= 0 || best_e <= best_s {
        return None;
    }
    let final_t_start = t_start + (best_s - q_start);
    let final_t_end = final_t_start + (best_e - best_s);
    let final_score = best.max(total_score);
    Some((best_s, best_e, final_t_start, final_t_end, final_score))
}

/// Discovers candidate exon HSPs on one strand across all 3 reading frames.
fn find_strand_hsps(frames: &[Vec<u8>; 3], index: &ProteinIndex) -> HashMap<u32, Vec<ExonHsp>> {
    let mut hits: Vec<RawHit> = Vec::new();
    let mut red = Vec::new();

    for (f, aa) in frames.iter().enumerate() {
        if aa.len() < SEED_SPAN {
            continue;
        }
        reduce_murphy11(aa, &mut red);
        let max_q = aa.len() - SEED_SPAN + 1;
        for shape_idx in 0..SEED_SHAPES.len() {
            let table = &index.tables[shape_idx];
            for q_pos in 0..max_q {
                if let Some(key) = compute_spaced_seed(&red, q_pos, shape_idx) {
                    let (bucket, key_hi) = table.lookup(key);
                    for &packed in bucket {
                        if (packed >> 42) == key_hi {
                            let target_id = ((packed >> 16) & 0x3FF_FFFF) as u32;
                            let t_pos = (packed & 0xFFFF) as u16;
                            let diag = (q_pos as i32) - (t_pos as i32);
                            hits.push(RawHit {
                                target_id,
                                frame: f as u8,
                                diag,
                                q_pos: q_pos as u32,
                                t_pos,
                            });
                        }
                    }
                }
            }
        }
    }

    if hits.is_empty() {
        return HashMap::new();
    }

    hits.sort_unstable_by_key(|h| (h.target_id, h.frame, h.diag, h.q_pos));

    let mut by_target: HashMap<u32, Vec<ExonHsp>> = HashMap::new();
    let mut i = 0;
    while i < hits.len() {
        let tid = hits[i].target_id;
        let frame = hits[i].frame;
        let diag = hits[i].diag;
        let mut j = i + 1;
        while j < hits.len()
            && hits[j].target_id == tid
            && hits[j].frame == frame
            && hits[j].diag == diag
        {
            j += 1;
        }

        let q_aa = &frames[frame as usize];
        let t_aa = &index.seqs[tid as usize];
        let run_len = j - i;

        // Extend non-redundant seed positions along this diagonal
        let mut last_q_end = 0usize;
        for h in &hits[i..j] {
            let qp = h.q_pos as usize;
            let tp = h.t_pos as usize;
            if qp < last_q_end {
                continue;
            }
            // For single-hit diagonals, require a strong seed-window BLOSUM62 score (catches short 10-15 aa exons).
            if run_len == 1 {
                let mut w_score = 0i32;
                let mut has_stop = false;
                let max_k = SEED_SPAN.min(q_aa.len() - qp).min(t_aa.len() - tp);
                for k in 0..max_k {
                    if q_aa[qp + k] == AA_STOP {
                        has_stop = true;
                        break;
                    }
                    w_score += blosum62(q_aa[qp + k], t_aa[tp + k]);
                }
                if has_stop || w_score < 24 {
                    continue;
                }
            }
            if let Some((qs, qe, ts, te, sc)) = ungapped_extend(q_aa, t_aa, qp, tp) {
                last_q_end = qe;
                if sc >= 28 && qe - qs >= 6 {
                    let entry = by_target.entry(tid).or_default();
                    entry.push(ExonHsp {
                        target_id: tid,
                        frame,
                        q_nt_start: qs * 3 + (frame as usize),
                        q_nt_end: qe * 3 + (frame as usize),
                        t_start: ts,
                        t_end: te,
                        score: sc,
                    });
                }
            }
        }
        i = j;
    }

    // Merge close same-frame, same-diagonal HSPs with no intervening stop codon
    for hsps in by_target.values_mut() {
        if hsps.len() <= 1 {
            continue;
        }
        hsps.sort_unstable_by_key(|h| (h.frame, h.q_nt_start, h.t_start));
        let mut merged: Vec<ExonHsp> = Vec::with_capacity(hsps.len());
        for h in hsps.drain(..) {
            if let Some(prev) = merged.last_mut() {
                let same_diag = prev.frame == h.frame
                    && (prev.q_nt_start as i64 - prev.t_start as i64 * 3)
                        == (h.q_nt_start as i64 - h.t_start as i64 * 3);
                if same_diag && h.q_nt_start <= prev.q_nt_end + 60 {
                    // Check no stop codon in between
                    let q_aa = &frames[h.frame as usize];
                    let prev_qe = (prev.q_nt_end - prev.frame as usize) / 3;
                    let cur_qs = (h.q_nt_start - h.frame as usize) / 3;
                    let has_stop = if cur_qs > prev_qe {
                        q_aa[prev_qe..cur_qs].iter().any(|&a| a == AA_STOP)
                    } else {
                        false
                    };
                    if !has_stop {
                        let new_qe = prev.q_nt_end.max(h.q_nt_end);
                        let new_te = prev.t_end.max(h.t_end);
                        let q_s_aa = (prev.q_nt_start - prev.frame as usize) / 3;
                        let q_e_aa = (new_qe - prev.frame as usize) / 3;
                        let t_aa = &index.seqs[h.target_id as usize];
                        let mut re_score = 0i32;
                        for k in 0..(q_e_aa - q_s_aa) {
                            re_score += blosum62(q_aa[q_s_aa + k], t_aa[prev.t_start + k]);
                        }
                        prev.q_nt_end = new_qe;
                        prev.t_end = new_te;
                        prev.score = re_score.max(prev.score).max(h.score);
                        continue;
                    }
                }
            }
            merged.push(h);
        }
        *hsps = merged;
    }

    by_target
}

/// Collinear multi-frame exon chaining DP for a single target on one strand.
/// Extracts all non-overlapping chains above minimum score (supports tandem gene duplicates).
fn chain_exons(hsps: &[ExonHsp], cfg: &PredictConfig) -> Vec<Vec<ExonHsp>> {
    if hsps.is_empty() {
        return Vec::new();
    }
    let mut sorted = hsps.to_vec();
    sorted.sort_unstable_by_key(|h| (h.q_nt_start, h.t_start));
    let n = sorted.len();
    let mut used = vec![false; n];
    let mut chains = Vec::new();

    loop {
        let mut dp = vec![f64::NEG_INFINITY; n];
        let mut prev = vec![usize::MAX; n];
        let mut best_idx = usize::MAX;
        let mut best_val = 40.0_f64;

        for j in 0..n {
            if used[j] {
                continue;
            }
            let hj = &sorted[j];
            let mut val = hj.score as f64;
            let mut p_idx = usize::MAX;

            for i in (0..j).rev() {
                if used[i] {
                    continue;
                }
                let hi = &sorted[i];
                if hj.q_nt_start > hi.q_nt_end + cfg.max_intron + 80 {
                    // Since sorted by q_nt_start, earlier HSPs could still have large q_nt_end,
                    // so break only when q_nt_start distance is way past max_intron + max_exon.
                    if hj.q_nt_start.saturating_sub(hi.q_nt_start) > cfg.max_intron + 15_000 {
                        break;
                    }
                    continue;
                }
                // Genomic order with modest intron-overhang allowance (up to 27 nt)
                if hj.q_nt_start + 27 < hi.q_nt_end
                    || hj.q_nt_start <= hi.q_nt_start
                    || hj.q_nt_end <= hi.q_nt_end
                {
                    continue;
                }
                // Target collinearity with modest overlap allowance (up to 15 aa)
                if hj.t_start + 15 < hi.t_end
                    || hj.t_start <= hi.t_start
                    || hj.t_end <= hi.t_end
                {
                    continue;
                }
                let t_gap = hj.t_start.saturating_sub(hi.t_end);
                if t_gap > 180 {
                    continue;
                }
                let t_ov = hi.t_end.saturating_sub(hj.t_start);
                let g_gap = hj.q_nt_start.saturating_sub(hi.q_nt_end);

                // Penalize overlapping target coverage (prevents double-counting) and target gaps
                let ov_pen = (t_ov as f64) * 5.0;
                let t_gap_pen = (t_gap as f64) * 0.75;
                let intron_pen = 4.0 + 0.6 * (1.0 + (g_gap as f64) / 60.0).ln();

                let cand = dp[i] + (hj.score as f64) - ov_pen - t_gap_pen - intron_pen;
                if cand > val {
                    val = cand;
                    p_idx = i;
                }
            }

            dp[j] = val;
            prev[j] = p_idx;
            if val > best_val {
                best_val = val;
                best_idx = j;
            }
        }

        if best_idx == usize::MAX {
            break;
        }

        let mut chain = Vec::new();
        let mut cur = best_idx;
        while cur != usize::MAX {
            used[cur] = true;
            chain.push(sorted[cur].clone());
            cur = prev[cur];
        }
        chain.reverse();

        // Mark HSPs overlapping the chain's genomic span as used so we don't emit duplicates
        let span_s = chain.first().unwrap().q_nt_start;
        let span_e = chain.last().unwrap().q_nt_end;
        for (idx, h) in sorted.iter().enumerate() {
            if !used[idx] && h.q_nt_start < span_e && h.q_nt_end > span_s {
                used[idx] = true;
            }
        }

        chains.push(chain);
    }

    chains
}

/// Scans an intervening intron region for an unseeded short internal exon matching `target[t_s..t_e]`.
fn rescue_internal_exon(
    frames: &[Vec<u8>; 3],
    target: &[u8],
    left: &ExonHsp,
    right: &ExonHsp,
) -> Option<ExonHsp> {
    if right.t_start <= left.t_end + 7 {
        return None;
    }
    let t_s = left.t_end;
    let t_e = right.t_start;
    let t_len = t_e - t_s;
    if t_len > 120 {
        return None;
    }
    if right.q_nt_start <= left.q_nt_end + 50 || right.q_nt_start - left.q_nt_end > 2500 {
        return None;
    }
    let win_s = left.q_nt_end + 15;
    let win_e = right.q_nt_start - 15;
    if win_e <= win_s + 18 {
        return None;
    }

    let mut best: Option<ExonHsp> = None;
    let mut best_sc = 27i32;

    for f in 0..3usize {
        let q_aa = &frames[f];
        let qa_s = (win_s.saturating_sub(f) + 2) / 3;
        let qa_e = (win_e.saturating_sub(f)) / 3;
        if qa_e <= qa_s + 5 || qa_e > q_aa.len() {
            continue;
        }
        // Scan diagonals aligning q_aa[qa_s..qa_e] against target[t_s..t_e]
        let min_d = (qa_s as i32) - (t_e as i32) + 5;
        let max_d = (qa_e as i32) - (t_s as i32) - 5;
        for d in min_d..=max_d {
            let qs_lo = qa_s.max((t_s as i32 + d).max(0) as usize);
            let qs_hi = qa_e.min((t_e as i32 + d).max(0) as usize);
            if qs_hi <= qs_lo + 4 {
                continue;
            }
            // Kadane max-subarray without crossing stop codons
            let mut cur = 0i32;
            let mut cur_s = qs_lo;
            for q in qs_lo..qs_hi {
                let qa = q_aa[q];
                if qa == AA_STOP {
                    cur = 0;
                    cur_s = q + 1;
                    continue;
                }
                let t = (q as i32 - d) as usize;
                cur += blosum62(qa, target[t]);
                if cur <= 0 {
                    cur = 0;
                    cur_s = q + 1;
                } else if cur > best_sc && (q + 1 - cur_s) >= 5 {
                    best_sc = cur;
                    let ts_hit = (cur_s as i32 - d) as usize;
                    let te_hit = ((q + 1) as i32 - d) as usize;
                    best = Some(ExonHsp {
                        target_id: left.target_id,
                        frame: f as u8,
                        q_nt_start: cur_s * 3 + f,
                        q_nt_end: (q + 1) * 3 + f,
                        t_start: ts_hit,
                        t_end: te_hit,
                        score: cur,
                    });
                }
            }
        }
    }
    best
}

#[derive(Debug, Clone)]
struct StrandExon {
    /// 0-based half-open coordinates on the working strand.
    start: usize,
    end: usize,
    frame: u8,
    t_start: usize,
    t_end: usize,
    score: f64,
}

/// Refines the splice junction between exon `A` and exon `B` to exact canonical `GT-AG` (or `GC-AG`)
/// coordinates preserving reading frame across phase 0, 1, or 2 introns.
/// Returns `Some((donor_d, acceptor_a, is_gt_ag))` where exon A ends at `d` (exclusive) and
/// exon B starts at `a` (inclusive).
fn refine_splice_junction(
    dna: &[u8],
    target: &[u8],
    a_ex: &StrandExon,
    b_ex: &StrandExon,
    cfg: &PredictConfig,
) -> Option<(usize, usize, bool, f32)> {
    let n = dna.len();
    let f_a = a_ex.frame as usize;
    let f_b = b_ex.frame as usize;
    let req_mod = (f_b + 3 - f_a) % 3;

    // Pick safe codon-aligned anchors inside exon A and exon B (pulling back 60 bp to clear any
    // ungapped alignment overhang into the intron)
    let mut anc_a = a_ex.end.saturating_sub(60).max(a_ex.start);
    // Align anc_a to frame f_a
    let rem_a = (anc_a + 3 - f_a) % 3;
    if rem_a != 0 {
        anc_a += 3 - rem_a;
    }
    if anc_a > a_ex.end {
        anc_a = a_ex.start;
        let r = (anc_a + 3 - f_a) % 3;
        if r != 0 {
            anc_a += 3 - r;
        }
    }
    if anc_a >= n {
        return None;
    }
    let t_anc_a = a_ex.t_start + (anc_a.saturating_sub(a_ex.start)) / 3;
    if t_anc_a >= target.len() {
        return None;
    }

    let mut anc_b = (b_ex.start + 60).min(b_ex.end);
    let rem_b = (anc_b + 3 - f_b) % 3;
    if rem_b != 0 {
        anc_b = anc_b.saturating_sub(rem_b);
    }
    if anc_b < b_ex.start {
        anc_b = b_ex.end;
        let r = (anc_b + 3 - f_b) % 3;
        if r != 0 {
            anc_b = anc_b.saturating_sub(r);
        }
    }
    if anc_b <= anc_a + cfg.min_intron || anc_b > n {
        return None;
    }
    let t_anc_b = (b_ex.t_start + (anc_b.saturating_sub(b_ex.start)) / 3).min(target.len());
    if t_anc_b <= t_anc_a {
        return None;
    }

    // Distinguish true biological introns from sequencing frameshift indels:
    // a real intron adds extra genomic span beyond the aligned target codon distance.
    let g_span = anc_b - anc_a;
    let t_span_nt = (t_anc_b - t_anc_a) * 3;
    if g_span + 15 < t_span_nt + cfg.min_intron {
        return None;
    }

    // Donor search upper bound: stop at first in-frame stop codon after anc_a
    let mut max_d = (a_ex.end + 75).min(anc_b.saturating_sub(cfg.min_intron));
    let mut scan_p = anc_a;
    while scan_p + 3 <= max_d + 2 && scan_p + 3 <= n {
        if is_stop_codon(dna[scan_p], dna[scan_p + 1], dna[scan_p + 2]) {
            max_d = max_d.min(scan_p + 2);
            break;
        }
        scan_p += 3;
    }
    let min_d = (anc_a + 3).min(max_d);

    // Precompute prefix BLOSUM62 scores for full codons starting at anc_a
    let max_k_a = (max_d.saturating_sub(anc_a)) / 3 + 1;
    let mut pref_a = vec![0i32; max_k_a + 1];
    for k in 0..max_k_a {
        let p = anc_a + 3 * k;
        if p + 3 <= n && t_anc_a + k < target.len() {
            let qa = translate_codon_aa_idx(dna[p], dna[p + 1], dna[p + 2]);
            pref_a[k + 1] = pref_a[k] + blosum62(qa, target[t_anc_a + k]);
        } else {
            pref_a[k + 1] = pref_a[k];
        }
    }

    // Collect candidate donors
    let mut donors: Vec<(usize, f32, bool)> = Vec::new();
    for d in min_d..=max_d {
        if d + 2 > n {
            break;
        }
        let phase = (d + 3 - f_a) % 3;
        if d < anc_a + phase {
            continue;
        }
        // Make sure no stop codon before d - phase (already ensured by scan_p, double check exact codon)
        if let Some(sc) = score_donor(dna, d, cfg.allow_gc_ag) {
            let is_gt = is_gt_donor(dna, d);
            donors.push((d, sc, is_gt));
        }
    }
    if donors.is_empty() {
        return None;
    }

    // Acceptor search lower bound: stop walking backward from anc_b at first in-frame stop codon
    let mut min_a = b_ex
        .start
        .saturating_sub(75)
        .max(min_d + cfg.min_intron);
    let mut scan_b = anc_b;
    while scan_b >= 3 && scan_b - 3 >= min_a.saturating_sub(2) {
        scan_b -= 3;
        if is_stop_codon(dna[scan_b], dna[scan_b + 1], dna[scan_b + 2]) {
            min_a = min_a.max(scan_b + 1);
            break;
        }
    }
    let max_a = anc_b.saturating_sub(3);
    if min_a > max_a {
        return None;
    }

    // Precompute suffix BLOSUM62 scores for full codons ending at anc_b
    let max_k_b = (anc_b.saturating_sub(min_a)) / 3 + 1;
    let mut suff_b = vec![0i32; max_k_b + 1];
    for m in 0..max_k_b {
        if anc_b >= 3 * (m + 1) && t_anc_b >= m + 1 {
            let p = anc_b - 3 * (m + 1);
            let qa = translate_codon_aa_idx(dna[p], dna[p + 1], dna[p + 2]);
            suff_b[m + 1] = suff_b[m] + blosum62(qa, target[t_anc_b - 1 - m]);
        } else {
            suff_b[m + 1] = suff_b[m];
        }
    }

    // Collect candidate acceptors
    let mut acceptors: Vec<(usize, f32)> = Vec::new();
    for a in min_a..=max_a {
        if is_valid_acceptor(dna, a) {
            if let Some(sc) = score_acceptor(dna, a) {
                acceptors.push((a, sc));
            }
        }
    }
    if acceptors.is_empty() {
        return None;
    }

    let n_t = t_anc_b - t_anc_a;
    let mut best_pair: Option<(usize, usize, bool, f32)> = None;
    let mut best_total = f32::NEG_INFINITY;

    for &(d, d_sc, is_gt) in &donors {
        let phase = (d + 3 - f_a) % 3;
        let k_a = (d - phase - anc_a) / 3;
        let has_split = usize::from(phase != 0);
        let k_a_clamped = k_a.min(n_t);
        let sc_a = pref_a[k_a_clamped.min(max_k_a)];
        for &(a, a_sc) in &acceptors {
            if a <= d {
                continue;
            }
            let intron_len = a - d;
            if intron_len < cfg.min_intron || intron_len > cfg.max_intron {
                continue;
            }
            if intron_len % 3 != req_mod {
                continue;
            }

            // Check split codon (for phase 1 and 2) is not a stop codon and compute its BLOSUM62 score
            let split_rem_b = (3 - phase) % 3;
            if a + split_rem_b > anc_b {
                continue;
            }
            let split_sc = if phase == 0 {
                0i32
            } else {
                let (sb0, sb1, sb2) = if phase == 1 {
                    (dna[d - 1], dna[a], dna[a + 1])
                } else {
                    (dna[d - 2], dna[d - 1], dna[a])
                };
                if is_stop_codon(sb0, sb1, sb2) {
                    continue;
                }
                if k_a < n_t && t_anc_a + k_a < target.len() {
                    let qa = translate_codon_aa_idx(sb0, sb1, sb2);
                    blosum62(qa, target[t_anc_a + k_a])
                } else {
                    0
                }
            };

            let k_b = (anc_b - (a + split_rem_b)) / 3;
            // Prevent double-counting target residues when k_a + has_split + k_b > n_t
            let rem_t_for_b = n_t.saturating_sub(k_a_clamped + has_split);
            let k_b_eff = k_b.min(rem_t_for_b);
            let sc_b = suff_b[k_b_eff.min(max_k_b)];
            let n_q = k_a + k_b + has_split;

            // Reject artificial deletion-introns that excise >4 aligned target residues
            // solely to jump across a sequencing frameshift.
            if n_q + 4 < n_t && intron_len < 45 {
                continue;
            }

            // Affine gap penalty if spliced codon count differs from target residue count
            let diff = n_q.abs_diff(n_t);
            let gap_pen = if diff == 0 {
                0.0_f32
            } else {
                11.0 + 2.5 * (diff as f32)
            };

            let aln_sc = (sc_a + split_sc + sc_b) as f32 - gap_pen;
            let splice_sc = 2.2 * (d_sc + a_sc) + intron_length_score(intron_len);
            let total = aln_sc + splice_sc;

            if total > best_total {
                best_total = total;
                best_pair = Some((d, a, is_gt, d_sc + a_sc));
            }
        }
    }

    best_pair
}

/// Refines a single chained multi-exon candidate on one strand into a `PredictedGene`.
fn build_gene_from_chain(
    dna: &[u8],
    contig_id: &str,
    contig_idx: usize,
    strand: char,
    target_id: u32,
    index: &ProteinIndex,
    chain: &[ExonHsp],
    frames: &[Vec<u8>; 3],
    cfg: &PredictConfig,
) -> Option<PredictedGene> {
    let target = &index.seqs[target_id as usize];
    let n = dna.len();

    // Optional internal short-exon rescue between adjacent chained exons with a target gap
    let mut full_chain: Vec<ExonHsp> = Vec::with_capacity(chain.len() + 2);
    for (idx, h) in chain.iter().enumerate() {
        full_chain.push(h.clone());
        if idx + 1 < chain.len() {
            if let Some(rescued) = rescue_internal_exon(frames, target, h, &chain[idx + 1]) {
                full_chain.push(rescued);
            }
        }
    }

    let exons: Vec<StrandExon> = full_chain
        .iter()
        .map(|h| StrandExon {
            start: h.q_nt_start,
            end: h.q_nt_end,
            frame: h.frame,
            t_start: h.t_start,
            t_end: h.t_end,
            score: h.score as f64,
        })
        .collect();

    // Refine each consecutive exon-exon junction; if no canonical splice exists, keep best sub-chain
    let mut clean_exons: Vec<StrandExon> = Vec::with_capacity(exons.len());
    let mut n_gt_ag = 0usize;
    let mut n_gc_ag = 0usize;

    // Collect valid splice segments (splitting if an invalid junction occurs)
    let mut segments: Vec<(Vec<StrandExon>, usize, usize)> = Vec::new();
    clean_exons.push(exons[0].clone());

    for i in 1..exons.len() {
        let prev = clean_exons.last().unwrap().clone();
        let next = exons[i].clone();

    // Check if same-frame unbroken single exon (no stop codon and genomic gap explained by target gap/insertion).
        if prev.frame == next.frame && next.start <= prev.end + 450 {
            let f = prev.frame as usize;
            let s_aa = (prev.end.saturating_sub(f)) / 3;
            let e_aa = (next.start.saturating_sub(f)) / 3;
            let q_aa = &frames[f];
            let no_stop = e_aa <= s_aa || !q_aa[s_aa..e_aa.min(q_aa.len())].contains(&AA_STOP);
            if no_stop {
                let g_gap = next.start.saturating_sub(prev.end);
                let t_gap_nt = next.t_start.saturating_sub(prev.t_end) * 3;
                // Merge directly if gap is <= 30 bp OR there is insufficient extra genomic span
                // above the target gap for a genuine intron, OR if it is a moderate same-frame
                // open reading frame without a strong canonical splice junction.
                let force_merge = g_gap <= 30 || g_gap <= t_gap_nt + cfg.min_intron + 15;
                if force_merge {
                    let last = clean_exons.last_mut().unwrap();
                    last.end = last.end.max(next.end);
                    last.t_end = last.t_end.max(next.t_end);
                    last.score += next.score;
                    continue;
                }
            }
        }

        if let Some((d, a, is_gt, splice_motif_sc)) =
            refine_splice_junction(dna, target, &prev, &next, cfg)
        {
            // For same-frame segments with no intervening stop codon, require a strong canonical
            // GT-AG splice signal so divergent loops/insertions inside a single exon are not
            // falsely excised as phase-0 introns.
            let same_frame_no_stop = if prev.frame == next.frame && next.start <= prev.end + 450 {
                let f = prev.frame as usize;
                let s_aa = (prev.end.saturating_sub(f)) / 3;
                let e_aa = (next.start.saturating_sub(f)) / 3;
                let q_aa = &frames[f];
                e_aa <= s_aa || !q_aa[s_aa..e_aa.min(q_aa.len())].contains(&AA_STOP)
            } else {
                false
            };
            if same_frame_no_stop && (!is_gt || splice_motif_sc < 4.5) {
                let last = clean_exons.last_mut().unwrap();
                last.end = last.end.max(next.end);
                last.t_end = last.t_end.max(next.t_end);
                last.score += next.score;
                continue;
            }
            clean_exons.last_mut().unwrap().end = d;
            let mut next_adj = next;
            next_adj.start = a;
            clean_exons.push(next_adj);
            if is_gt {
                n_gt_ag += 1;
            } else {
                n_gc_ag += 1;
            }
        } else {
            // Cannot form a valid canonical splice here: flush current segment and start new one
            segments.push((std::mem::take(&mut clean_exons), n_gt_ag, n_gc_ag));
            n_gt_ag = 0;
            n_gc_ag = 0;
            clean_exons.push(next);
        }
    }
    segments.push((clean_exons, n_gt_ag, n_gc_ag));

    // Select the highest-scoring valid splice segment
    let (mut final_exons, n_gt_ag, n_gc_ag) = segments
        .into_iter()
        .max_by(|a, b| {
            let sa: f64 = a.0.iter().map(|e| e.score).sum();
            let sb: f64 = b.0.iter().map(|e| e.score).sum();
            sa.partial_cmp(&sb).unwrap_or(std::cmp::Ordering::Equal)
        })?;

    if final_exons.is_empty() {
        return None;
    }

    // Refine 5' start of first exon: extend upstream in-frame up to ATG or target start
    // (capped tightly past target start to avoid over-extending into non-coding DNA).
    {
        let first = &mut final_exons[0];
        let max_up_codons = first.t_start + 6;
        let mut p = first.start;
        let mut best_atg: Option<usize> = None;
        let mut best_ext = first.start;
        let mut best_ext_sc = 0i32;
        let mut cur_sc = 0i32;

        if first.t_start == 0 && first.start + 3 <= first.end {
            if is_start_codon(dna[first.start], dna[first.start + 1], dna[first.start + 2]) {
                best_atg = Some(first.start);
            }
        }

        if best_atg.is_none() {
            let mut step = 0usize;
            while p >= 3 && step < max_up_codons {
                p -= 3;
                step += 1;
                if is_stop_codon(dna[p], dna[p + 1], dna[p + 2]) {
                    break;
                }
                if first.t_start >= step {
                    let qa = translate_codon_aa_idx(dna[p], dna[p + 1], dna[p + 2]);
                    cur_sc += blosum62(qa, target[first.t_start - step]);
                    if cur_sc > best_ext_sc {
                        best_ext_sc = cur_sc;
                        best_ext = p;
                    }
                }
                if is_start_codon(dna[p], dna[p + 1], dna[p + 2]) {
                    best_atg = Some(p);
                    if step >= first.t_start {
                        break;
                    }
                }
            }
        }

        if let Some(atg_pos) = best_atg {
            first.start = atg_pos;
        } else {
            first.start = best_ext;
        }
    }

    // Refine 3' end of last exon: extend downstream in-frame up to stop codon or target end
    // (capped tightly past target end to avoid appending unaligned 3' tails).
    {
        let last = final_exons.last_mut().unwrap();
        let rem_t = target.len().saturating_sub(last.t_end);
        let max_dn_codons = rem_t + 6;
        let mut p = last.end;
        let mut best_end = last.end;
        let mut best_sc = 0i32;
        let mut cur_sc = 0i32;
        let mut hit_stop = None;
        let mut step = 0usize;

        while p + 3 <= n && step < max_dn_codons {
            if is_stop_codon(dna[p], dna[p + 1], dna[p + 2]) {
                hit_stop = Some(p);
                break;
            }
            if last.t_end + step < target.len() {
                let qa = translate_codon_aa_idx(dna[p], dna[p + 1], dna[p + 2]);
                cur_sc += blosum62(qa, target[last.t_end + step]);
                if cur_sc >= best_sc {
                    best_sc = cur_sc;
                    best_end = p + 3;
                }
            } else if cur_sc >= best_sc - 8 {
                best_end = p + 3;
            }
            p += 3;
            step += 1;
        }
        if let Some(stop_pos) = hit_stop {
            if stop_pos <= last.end + (rem_t + 6) * 3 {
                last.end = stop_pos;
            } else {
                last.end = best_end;
            }
        } else {
            last.end = best_end;
        }
    }

    // Extract spliced CDS in 5' -> 3' strand orientation
    let mut spliced_enc: Vec<u8> = Vec::new();
    for ex in &final_exons {
        if ex.end <= ex.start || ex.end > n {
            return None;
        }
        spliced_enc.extend_from_slice(&dna[ex.start..ex.end]);
    }
    // Trim any incomplete trailing bases (should be 0 because of exact frame invariant)
    let rem_trail = spliced_enc.len() % 3;
    if rem_trail != 0 {
        if let Some(last) = final_exons.last_mut() {
            if last.end - last.start > rem_trail {
                last.end -= rem_trail;
                spliced_enc.truncate(spliced_enc.len() - rem_trail);
            } else {
                return None;
            }
        }
    }

    let n_aa = spliced_enc.len() / 3;
    if n_aa < cfg.min_length_aa {
        return None;
    }

    // Translate and reject any spliced CDS with an internal stop codon
    let mut cds_ascii = Vec::with_capacity(spliced_enc.len());
    let mut prot_ascii = Vec::with_capacity(n_aa);
    let mut prot_enc = Vec::with_capacity(n_aa);
    for c in 0..n_aa {
        let b0 = spliced_enc[3 * c];
        let b1 = spliced_enc[3 * c + 1];
        let b2 = spliced_enc[3 * c + 2];
        if is_stop_codon(b0, b1, b2) {
            return None;
        }
        for &b in &[b0, b1, b2] {
            cds_ascii.push(match b {
                0 => b'A',
                1 => b'C',
                2 => b'G',
                3 => b'T',
                _ => b'N',
            });
        }
        let aa_ch = translate_codon(b0, b1, b2);
        prot_ascii.push(aa_ch);
        prot_enc.push(translate_codon_aa_idx(b0, b1, b2));
    }

    // Compute target coverage and final BLOSUM62 score over aligned exons
    let t_cov_start = final_exons.iter().map(|e| e.t_start).min().unwrap_or(0);
    let t_cov_end = final_exons
        .iter()
        .map(|e| e.t_end)
        .max()
        .unwrap_or(0)
        .min(target.len());
    // Account for 5'/3' extensions when computing target coverage
    let ext_cov_aa = n_aa.min(target.len());
    let raw_t_span = t_cov_end.saturating_sub(t_cov_start);
    let aligned_t_aa = raw_t_span.max(ext_cov_aa.min(raw_t_span + 30));
    let tcov = (aligned_t_aa as f64) / (target.len().max(1) as f64);
    if tcov < cfg.metaeuk_tcov {
        return None;
    }

    // Score the spliced protein against target using fast banded affine local alignment
    let raw_score = banded_local_score(&prot_enc, target, t_cov_start, t_cov_end)
        .max(final_exons.iter().map(|e| e.score).sum::<f64>());
    let bitscore_f = raw_to_bitscore(raw_score);
    let evalue = raw_to_evalue(raw_score, n_aa, index.total_aa);
    if evalue > cfg.metaeuk_eval || bitscore_f < 25.0 {
        return None;
    }

    // Compute GFF3 phases and convert coordinates back to forward-contig 0-based inclusive
    let mut out_exons = Vec::with_capacity(final_exons.len());
    let mut cur_phase = 0u8;
    for ex in &final_exons {
        let len = ex.end - ex.start;
        let (fwd_start, fwd_end) = if strand == '+' {
            (ex.start, ex.end - 1)
        } else {
            (n - ex.end, n - ex.start - 1)
        };
        out_exons.push(Exon {
            start: fwd_start,
            end: fwd_end,
            score: ex.score,
            phase: cur_phase,
        });
        let rem = (len + 3 - (cur_phase as usize)) % 3;
        cur_phase = ((3 - rem) % 3) as u8;
    }

    Some(PredictedGene {
        target_id: index.ids[target_id as usize].clone(),
        target_idx: target_id as usize,
        contig_id: contig_id.to_string(),
        contig_idx,
        strand,
        bitscore: bitscore_f.round() as i32,
        evalue,
        raw_score,
        exons: out_exons,
        cds_seq: cds_ascii,
        protein_seq: prot_ascii,
        n_gt_ag,
        n_gc_ag,
    })
}

/// Fast banded affine Smith-Waterman score (gap open 11, gap ext 1) between spliced query protein
/// and the relevant slice of the reference target protein.
fn banded_local_score(query: &[u8], target: &[u8], t_lo: usize, t_hi: usize) -> f64 {
    let ts = t_lo.saturating_sub(25);
    let te = (t_hi + 25).min(target.len());
    let t_slice = &target[ts..te];
    let m = query.len();
    let n = t_slice.len();
    if m == 0 || n == 0 {
        return 0.0;
    }
    const GAP_OPEN: i32 = 11;
    const GAP_EXT: i32 = 1;
    let band = 48usize.max(m.abs_diff(n) + 24);
    let neg_inf = -1_000_000_i32;

    let mut h_prev = vec![0i32; n + 1];
    let mut h_cur = vec![0i32; n + 1];
    let mut f_col = vec![neg_inf; n + 1];
    let mut best = 0i32;

    for i in 1..=m {
        let qa = query[i - 1];
        let j_lo = i.saturating_sub(band).max(1);
        let j_hi = (i + band).min(n);
        let mut e_val = neg_inf;

        // Clear band edges
        if j_lo > 1 {
            h_cur[j_lo - 1] = 0;
        }
        h_cur[0] = 0;

        for j in j_lo..=j_hi {
            let sub = h_prev[j - 1] + blosum62(qa, t_slice[j - 1]);
            f_col[j] = (h_prev[j] - GAP_OPEN).max(f_col[j] - GAP_EXT);
            e_val = (h_cur[j - 1] - GAP_OPEN).max(e_val - GAP_EXT);
            let h = 0.max(sub).max(f_col[j]).max(e_val);
            h_cur[j] = h;
            if h > best {
                best = h;
            }
        }
        if j_hi < n {
            h_cur[j_hi + 1] = 0;
        }
        std::mem::swap(&mut h_prev, &mut h_cur);
    }

    best as f64
}

/// Resolves overlapping candidate genes on a contig by keeping highest-bitscore non-overlapping calls.
pub fn resolve_overlaps(mut genes: Vec<PredictedGene>) -> Vec<PredictedGene> {
    genes.sort_by(|a, b| {
        b.raw_score
            .partial_cmp(&a.raw_score)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then_with(|| b.cds_len().cmp(&a.cds_len()))
            .then_with(|| a.gene_start().cmp(&b.gene_start()))
            .then_with(|| a.strand.cmp(&b.strand))
            .then_with(|| a.target_id.cmp(&b.target_id))
    });

    let mut kept: Vec<PredictedGene> = Vec::new();
    for g in genes {
        let gs = g.gene_start();
        let ge = g.gene_end();
        let g_cds = g.cds_len().max(1);
        let mut conflict = false;

        for k in &kept {
            if ge < k.gene_start() || gs > k.gene_end() {
                continue;
            }
            // Compute exact coding-base overlap between exons of g and k
            let mut ov_bp = 0usize;
            for eg in &g.exons {
                for ek in &k.exons {
                    let lo = eg.start.max(ek.start);
                    let hi = eg.end.min(ek.end);
                    if lo <= hi {
                        ov_bp += hi - lo + 1;
                    }
                }
            }
            let ov_frac = (ov_bp as f64) / (g_cds.min(k.cds_len().max(1)) as f64);
            let limit = if g.strand == k.strand { 0.10 } else { 0.30 };
            if ov_frac > limit {
                conflict = true;
                break;
            }
        }

        if !conflict {
            kept.push(g);
        }
    }

    // Sort output deterministically by genomic start coordinate
    kept.sort_by_key(|g| (g.gene_start(), g.strand));
    kept
}

/// Predicts eukaryotic genes on a single contig using homology guidance from `index`.
pub fn predict_contig_homology(
    contig_id: &str,
    contig_idx: usize,
    seq: &[u8],
    index: &ProteinIndex,
    cfg: &PredictConfig,
) -> Vec<PredictedGene> {
    if seq.len() < cfg.min_length_aa * 3 {
        return Vec::new();
    }
    let fwd_dna = encode_dna(seq);
    let rev_dna = revcomp_encoded(&fwd_dna);

    let mut candidates = Vec::new();

    for (strand, dna) in [('+', &fwd_dna), ('-', &rev_dna)] {
        let frames = translate_3_frames(dna);
        let hsps_by_target = find_strand_hsps(&frames, index);
        if hsps_by_target.is_empty() {
            continue;
        }

        // Rank targets by aggregate HSP score so best-matching homologs claim loci first
        let mut ranked: Vec<(u32, i32)> = hsps_by_target
            .iter()
            .map(|(&tid, hsps)| (tid, hsps.iter().map(|h| h.score).sum::<i32>()))
            .filter(|&(_, sc)| sc >= 45)
            .collect();
        ranked.sort_unstable_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));

        // Track already-claimed high-scoring loci on this strand (start, end, raw_score)
        // to avoid redundant splice refinement and banded alignment on lower-scoring paralogs.
        let mut claimed: Vec<(usize, usize, f64)> = Vec::new();

        for (tid, _) in ranked {
            let hsps = &hsps_by_target[&tid];
            let chains = chain_exons(hsps, cfg);
            for chain in chains {
                let c_start = chain.first().map(|h| h.q_nt_start).unwrap_or(0);
                let c_end = chain.last().map(|h| h.q_nt_end).unwrap_or(0);
                let c_hsp_score: f64 = chain.iter().map(|h| h.score as f64).sum();
                let c_span = c_end.saturating_sub(c_start).max(1);

                let shadowed = claimed.iter().any(|&(ks, ke, ksc)| {
                    if ksc < c_hsp_score * 1.15 {
                        return false;
                    }
                    let lo = c_start.max(ks);
                    let hi = c_end.min(ke);
                    hi > lo && (hi - lo) * 100 >= c_span * 80
                });
                if shadowed {
                    continue;
                }

                if let Some(gene) = build_gene_from_chain(
                    dna, contig_id, contig_idx, strand, tid, index, &chain, &frames, cfg,
                ) {
                    claimed.push((c_start, c_end, gene.raw_score));
                    candidates.push(gene);
                }
            }
        }
    }

    resolve_overlaps(candidates)
}
