use crate::bam::{
    AlignRecord, CIGAR_D, CIGAR_EQ, CIGAR_H, CIGAR_I, CIGAR_M, CIGAR_N, CIGAR_P, CIGAR_S, CIGAR_X,
};

/// Default quality weight when read base qualities are absent.
pub const DEFAULT_QUAL: u32 = 15;
/// Maximum per-base quality weight to prevent a single high-Q base from dominating consensus.
pub const MAX_QUAL_WEIGHT: u32 = 40;

#[inline]
pub fn base_to_idx(b: u8) -> Option<usize> {
    match b {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' => Some(3),
        _ => None,
    }
}

#[inline]
pub fn idx_to_base(idx: usize) -> u8 {
    match idx {
        0 => b'A',
        1 => b'C',
        2 => b'G',
        3 => b'T',
        _ => b'N',
    }
}

/// Packs a 1..=28 bp ACGT insertion into a single `u64` (top 6 bits = length, low 2*len bits = bases).
#[inline]
pub fn pack_short_ins(seq: &[u8]) -> Option<u64> {
    let len = seq.len();
    if len == 0 || len > 28 {
        return None;
    }
    let mut bits: u64 = 0;
    for &b in seq {
        let code = base_to_idx(b)? as u64;
        bits = (bits << 2) | code;
    }
    Some(((len as u64) << 58) | bits)
}

/// Unpacks a `u64`-packed short insertion back into ASCII bases.
#[inline]
pub fn unpack_short_ins(key: u64, out: &mut Vec<u8>) {
    let len = (key >> 58) as usize;
    out.clear();
    out.reserve(len);
    for i in (0..len).rev() {
        let code = ((key >> (i * 2)) & 3) as usize;
        out.push(idx_to_base(code));
    }
}

/// Normalized alignment segment produced from a read's CIGAR string.
#[derive(Clone, Copy, Debug)]
pub enum NormOp {
    /// Aligned read bases matching/mismatching `draft[rpos..rpos+len]` from `seq[qpos..qpos+len]`.
    Match { rpos: usize, qpos: usize, len: usize },
    /// Deletion of `draft[rpos..rpos+len]`.
    Del { rpos: usize, len: usize, weight: u32 },
    /// Insertion of `seq[qpos..qpos+len]` immediately after `draft[gap_after]`.
    Ins {
        gap_after: usize,
        qpos: usize,
        len: usize,
        weight: u32,
    },
}

/// Left-normalizes homopolymer deletions and insertions along a read alignment against `draft`.
pub fn normalize_cigar(rec: &AlignRecord, draft: &[u8], out: &mut Vec<NormOp>) {
    out.clear();
    let mut rpos = rec.pos;
    let mut qpos = 0usize;
    let seq = &rec.seq;
    let draft_len = draft.len();

    let qual_at = |qi: usize| -> u32 {
        if rec.has_qual && qi < rec.qual.len() {
            (rec.qual[qi] as u32).clamp(1, MAX_QUAL_WEIGHT)
        } else {
            DEFAULT_QUAL
        }
    };

    let flank_qual = |qi: usize| -> u32 {
        if !rec.has_qual || rec.qual.is_empty() {
            return DEFAULT_QUAL;
        }
        let q_left = if qi > 0 {
            qual_at(qi - 1)
        } else {
            qual_at(0)
        };
        let q_right = if qi < rec.qual.len() {
            qual_at(qi)
        } else {
            qual_at(rec.qual.len() - 1)
        };
        ((q_left + q_right) / 2).clamp(1, MAX_QUAL_WEIGHT)
    };

    for &raw in &rec.cigar {
        let op = (raw & 0xF) as u8;
        let len = (raw >> 4) as usize;
        if len == 0 {
            continue;
        }
        match op {
            CIGAR_M | CIGAR_EQ | CIGAR_X => {
                let avail_r = draft_len.saturating_sub(rpos);
                let avail_q = seq.len().saturating_sub(qpos);
                let mlen = len.min(avail_r).min(avail_q);
                if mlen > 0 {
                    if let Some(NormOp::Match {
                        rpos: pr,
                        qpos: pq,
                        len: plen,
                    }) = out.last_mut()
                    {
                        if *pr + *plen == rpos && *pq + *plen == qpos {
                            *plen += mlen;
                        } else {
                            out.push(NormOp::Match {
                                rpos,
                                qpos,
                                len: mlen,
                            });
                        }
                    } else {
                        out.push(NormOp::Match {
                            rpos,
                            qpos,
                            len: mlen,
                        });
                    }
                }
                rpos += len;
                qpos += len;
            }
            CIGAR_D => {
                let avail_r = draft_len.saturating_sub(rpos);
                let dlen = len.min(avail_r);
                if dlen > 0 {
                    let w = flank_qual(qpos);
                    let mut del_r = rpos;
                    let mut shifted = 0usize;
                    if let Some(NormOp::Match {
                        rpos: pr,
                        qpos: pq,
                        len: plen,
                    }) = out.last_mut()
                    {
                        while *plen > 0
                            && del_r > 0
                            && del_r + dlen <= draft_len
                            && *pr + *plen == del_r
                        {
                            let prev_r = del_r - 1;
                            let prev_q = *pq + *plen - 1;
                            if draft[prev_r] == seq[prev_q]
                                && draft[prev_r] == draft[del_r + dlen - 1]
                            {
                                *plen -= 1;
                                del_r -= 1;
                                shifted += 1;
                            } else {
                                break;
                            }
                        }
                    }
                    let tail_q = if shifted > 0 {
                        if let Some(NormOp::Match { qpos: pq, len: plen, .. }) = out.last() {
                            Some(*pq + *plen)
                        } else {
                            None
                        }
                    } else {
                        None
                    };
                    if matches!(out.last(), Some(NormOp::Match { len: 0, .. })) {
                        out.pop();
                    }
                    out.push(NormOp::Del {
                        rpos: del_r,
                        len: dlen,
                        weight: w,
                    });
                    if shifted > 0 {
                        if let Some(tq) = tail_q {
                            out.push(NormOp::Match {
                                rpos: del_r + dlen,
                                qpos: tq,
                                len: shifted,
                            });
                        }
                    }
                }
                rpos += len;
            }
            CIGAR_I => {
                let avail_q = seq.len().saturating_sub(qpos);
                let ilen = len.min(avail_q);
                // Ignore insertions at contig start (rpos == 0) or past contig end.
                if ilen > 0 && rpos > 0 && rpos < draft_len {
                    let mut qsum = 0u32;
                    for qi in qpos..qpos + ilen {
                        qsum += qual_at(qi);
                    }
                    let w = (qsum / ilen as u32).clamp(1, MAX_QUAL_WEIGHT);
                    let mut gap_after = rpos - 1;
                    let mut ins_q = qpos;
                    let mut shifted = 0usize;
                    if let Some(NormOp::Match {
                        rpos: pr,
                        qpos: pq,
                        len: plen,
                    }) = out.last_mut()
                    {
                        while *plen > 0
                            && gap_after > 0
                            && *pr + *plen == gap_after + 1
                            && *pq + *plen == ins_q
                        {
                            let prev_r = gap_after;
                            let prev_q = ins_q - 1;
                            let ins_last = seq[ins_q + ilen - 1];
                            if draft[prev_r] == seq[prev_q] && ins_last == draft[prev_r] {
                                *plen -= 1;
                                gap_after -= 1;
                                ins_q -= 1;
                                shifted += 1;
                            } else {
                                break;
                            }
                        }
                    }
                    if matches!(out.last(), Some(NormOp::Match { len: 0, .. })) {
                        out.pop();
                    }
                    out.push(NormOp::Ins {
                        gap_after,
                        qpos: ins_q,
                        len: ilen,
                        weight: w,
                    });
                    if shifted > 0 {
                        out.push(NormOp::Match {
                            rpos: gap_after + 1,
                            qpos: ins_q + ilen,
                            len: shifted,
                        });
                    }
                }
                qpos += len;
            }
            CIGAR_N => {
                rpos += len;
            }
            CIGAR_S => {
                qpos += len;
            }
            CIGAR_H | CIGAR_P => {}
            _ => {}
        }
    }
}

/// Per-window pileup accumulator covering core reference positions `[core_start, core_end)`.
#[derive(Clone, Debug)]
pub struct WindowPileup {
    pub core_start: usize,
    pub core_end: usize,
    /// Per-position quality-weighted counts `[A, C, G, T, DEL]`.
    pub base_weights: Vec<[u32; 5]>,
    /// Per-position raw read coverage count.
    pub raw_depth: Vec<u32>,
    /// Per-gap `(p, p+1)` total spanning quality weight.
    pub gap_total_weight: Vec<u32>,
    /// Per-gap `(p, p+1)` raw spanning read count.
    pub gap_depth: Vec<u32>,
    /// Short `1..=28 bp` ACGT insertion events `(local_gap, packed_key, weight)`.
    pub short_ins: Vec<(u32, u64, u32)>,
    /// Long (`> 28 bp` or containing `N`) insertion events `(local_gap, seq, weight)`.
    pub long_ins: Vec<(u32, Vec<u8>, u32)>,
}

/// Aggregated editing metrics for a single polished window.
#[derive(Default, Clone, Debug)]
pub struct WindowEditStats {
    pub draft_bases: u64,
    pub polished_bases: u64,
    pub low_cov_bases: u64,
    pub snps_fixed: u64,
    pub dels_fixed: u64,
    pub ins_events_fixed: u64,
    pub ins_bases_added: u64,
    pub homopolymer_edits: u64,
    pub indel_discordance: f64,
    pub used_poa: bool,
}

impl WindowEditStats {
    pub fn add_assign(&mut self, other: &WindowEditStats) {
        self.draft_bases += other.draft_bases;
        self.polished_bases += other.polished_bases;
        self.low_cov_bases += other.low_cov_bases;
        self.snps_fixed += other.snps_fixed;
        self.dels_fixed += other.dels_fixed;
        self.ins_events_fixed += other.ins_events_fixed;
        self.ins_bases_added += other.ins_bases_added;
        self.homopolymer_edits += other.homopolymer_edits;
    }
}

impl WindowPileup {
    pub fn new(core_start: usize, core_end: usize) -> Self {
        let len = core_end - core_start;
        Self {
            core_start,
            core_end,
            base_weights: vec![[0u32; 5]; len],
            raw_depth: vec![0u32; len],
            gap_total_weight: vec![0u32; len],
            gap_depth: vec![0u32; len],
            short_ins: Vec::new(),
            long_ins: Vec::new(),
        }
    }

    #[inline]
    pub fn add_base(&mut self, global_pos: usize, base: u8, weight: u32) {
        let idx = global_pos - self.core_start;
        self.raw_depth[idx] = self.raw_depth[idx].saturating_add(1);
        if let Some(b_idx) = base_to_idx(base) {
            self.base_weights[idx][b_idx] = self.base_weights[idx][b_idx].saturating_add(weight);
        }
    }

    #[inline]
    pub fn add_del(&mut self, global_pos: usize, weight: u32) {
        let idx = global_pos - self.core_start;
        self.raw_depth[idx] = self.raw_depth[idx].saturating_add(1);
        self.base_weights[idx][4] = self.base_weights[idx][4].saturating_add(weight);
    }

    #[inline]
    pub fn add_gap_span(&mut self, global_gap_after: usize, weight: u32) {
        let idx = global_gap_after - self.core_start;
        self.gap_depth[idx] = self.gap_depth[idx].saturating_add(1);
        self.gap_total_weight[idx] = self.gap_total_weight[idx].saturating_add(weight);
    }

    #[inline]
    pub fn add_ins(&mut self, global_gap_after: usize, seq: &[u8], weight: u32) {
        let idx = u32::try_from(global_gap_after - self.core_start)
            .expect("window local gap index exceeds u32::MAX");
        if let Some(key) = pack_short_ins(seq) {
            self.short_ins.push((idx, key, weight));
        } else {
            self.long_ins.push((idx, seq.to_vec(), weight));
        }
    }

    /// Computes window indel discordance: fraction of covered positions with >= 25% indel disagreement.
    pub fn compute_indel_discordance(&mut self, min_cov: usize) -> f64 {
        let len = self.core_end - self.core_start;
        if len == 0 {
            return 0.0;
        }
        self.short_ins.sort_unstable_by_key(|&(g, k, _)| (g, k));
        self.long_ins.sort_by(|a, b| a.0.cmp(&b.0).then_with(|| a.1.cmp(&b.1)));

        let mut covered = 0usize;
        let mut discordant = 0usize;
        let mut si = 0usize;
        let mut li = 0usize;

        for pos in 0..len {
            let depth = self.raw_depth[pos] as usize;
            let gdepth = self.gap_depth[pos] as usize;
            if depth < min_cov && gdepth < min_cov {
                while si < self.short_ins.len() && (self.short_ins[si].0 as usize) <= pos {
                    si += 1;
                }
                while li < self.long_ins.len() && (self.long_ins[li].0 as usize) <= pos {
                    li += 1;
                }
                continue;
            }
            covered += 1;
            let mut is_disc = false;

            if depth >= min_cov {
                let w = self.base_weights[pos];
                let w_del = w[4];
                let w_base = w[0] + w[1] + w[2] + w[3];
                let w_tot = w_del + w_base;
                if w_tot > 0 {
                    let minority = w_del.min(w_base) as f64 / w_tot as f64;
                    if minority >= 0.25 {
                        is_disc = true;
                    }
                }
            }

            // Aggregate insertion weights at gap `pos`.
            let mut w_ins_total = 0u32;
            let mut w_top_allele = 0u32;

            while si < self.short_ins.len() && (self.short_ins[si].0 as usize) == pos {
                let key = self.short_ins[si].1;
                let mut allele_w = 0u32;
                while si < self.short_ins.len()
                    && (self.short_ins[si].0 as usize) == pos
                    && self.short_ins[si].1 == key
                {
                    allele_w = allele_w.saturating_add(self.short_ins[si].2);
                    si += 1;
                }
                w_ins_total = w_ins_total.saturating_add(allele_w);
                if allele_w > w_top_allele {
                    w_top_allele = allele_w;
                }
            }
            while li < self.long_ins.len() && (self.long_ins[li].0 as usize) == pos {
                let start = li;
                let mut allele_w = 0u32;
                while li < self.long_ins.len()
                    && (self.long_ins[li].0 as usize) == pos
                    && self.long_ins[li].1 == self.long_ins[start].1
                {
                    allele_w = allele_w.saturating_add(self.long_ins[li].2);
                    li += 1;
                }
                w_ins_total = w_ins_total.saturating_add(allele_w);
                if allele_w > w_top_allele {
                    w_top_allele = allele_w;
                }
            }

            if !is_disc && gdepth >= min_cov && self.gap_total_weight[pos] > 0 {
                let w_tot = self.gap_total_weight[pos].max(w_ins_total);
                let w_empty = w_tot.saturating_sub(w_ins_total);
                let ins_min = w_ins_total.min(w_empty);
                let ins_split = w_ins_total.saturating_sub(w_top_allele);
                let disc_frac = (ins_min + ins_split) as f64 / w_tot as f64;
                if disc_frac >= 0.25 {
                    is_disc = true;
                }
            }

            if is_disc {
                discordant += 1;
            }
        }

        if covered == 0 {
            0.0
        } else {
            discordant as f64 / covered as f64
        }
    }

    /// Generates consensus sequence for `[core_start, core_end)` via quality-weighted CIGAR pileup.
    pub fn call_consensus(
        &mut self,
        full_draft: &[u8],
        min_cov: usize,
    ) -> (Vec<u8>, WindowEditStats) {
        let len = self.core_end - self.core_start;
        self.short_ins.sort_unstable_by_key(|&(g, k, _)| (g, k));
        self.long_ins.sort_by(|a, b| a.0.cmp(&b.0).then_with(|| a.1.cmp(&b.1)));

        let mut out = Vec::with_capacity(len + len / 16);
        let mut stats = WindowEditStats {
            draft_bases: len as u64,
            ..Default::default()
        };

        let mut si = 0usize;
        let mut li = 0usize;
        let mut alleles: Vec<(Vec<u8>, u32)> = Vec::new();
        let mut tmp_seq: Vec<u8> = Vec::new();

        for local_pos in 0..len {
            let gpos = self.core_start + local_pos;
            let draft_base = full_draft[gpos];
            let depth = self.raw_depth[local_pos] as usize;

            if depth < min_cov {
                out.push(draft_base);
                stats.low_cov_bases += 1;
            } else {
                let w = self.base_weights[local_pos];
                let total_w = w[0] + w[1] + w[2] + w[3] + w[4];
                if total_w == 0 {
                    out.push(draft_base);
                    stats.low_cov_bases += 1;
                } else {
                    // Find majority base among A/C/G/T vs deletion (*).
                    let draft_idx = base_to_idx(draft_base);
                    let mut best_idx = 0usize;
                    let mut best_w = w[0];
                    for idx in 1..5 {
                        if w[idx] > best_w
                            || (w[idx] == best_w && Some(idx) == draft_idx)
                        {
                            best_w = w[idx];
                            best_idx = idx;
                        }
                    }

                    if best_idx == 4 {
                        // Deletion wins.
                        stats.dels_fixed += 1;
                        if is_homopolymer_base(full_draft, gpos) {
                            stats.homopolymer_edits += 1;
                        }
                    } else {
                        let called = idx_to_base(best_idx);
                        out.push(called);
                        if called != draft_base {
                            stats.snps_fixed += 1;
                        }
                    }
                }
            }

            // Collect insertion alleles at gap `(gpos, gpos + 1)`.
            alleles.clear();
            let mut w_ins_total = 0u32;
            while si < self.short_ins.len() && (self.short_ins[si].0 as usize) == local_pos {
                let key = self.short_ins[si].1;
                let mut allele_w = 0u32;
                while si < self.short_ins.len()
                    && (self.short_ins[si].0 as usize) == local_pos
                    && self.short_ins[si].1 == key
                {
                    allele_w = allele_w.saturating_add(self.short_ins[si].2);
                    si += 1;
                }
                unpack_short_ins(key, &mut tmp_seq);
                alleles.push((tmp_seq.clone(), allele_w));
                w_ins_total = w_ins_total.saturating_add(allele_w);
            }
            while li < self.long_ins.len() && (self.long_ins[li].0 as usize) == local_pos {
                let start = li;
                let mut allele_w = 0u32;
                while li < self.long_ins.len()
                    && (self.long_ins[li].0 as usize) == local_pos
                    && self.long_ins[li].1 == self.long_ins[start].1
                {
                    allele_w = allele_w.saturating_add(self.long_ins[li].2);
                    li += 1;
                }
                alleles.push((self.long_ins[start].1.clone(), allele_w));
                w_ins_total = w_ins_total.saturating_add(allele_w);
            }

            let gdepth = self.gap_depth[local_pos] as usize;
            if gdepth >= min_cov && w_ins_total > 0 {
                let w_total = self.gap_total_weight[local_pos].max(w_ins_total);
                let w_empty = w_total.saturating_sub(w_ins_total);
                if w_ins_total > w_empty {
                    if let Some(called_ins) = call_insertion_consensus(&alleles, w_total) {
                        if !called_ins.is_empty() {
                            stats.ins_events_fixed += 1;
                            stats.ins_bases_added += called_ins.len() as u64;
                            if is_homopolymer_ins(full_draft, gpos, &called_ins) {
                                stats.homopolymer_edits += 1;
                            }
                            out.extend_from_slice(&called_ins);
                        }
                    }
                }
            }
        }

        stats.polished_bases = out.len() as u64;
        (out, stats)
    }
}

/// Resolves the consensus insertion sequence given `(allele_seq, weight)` pairs and total gap weight.
fn call_insertion_consensus(alleles: &[(Vec<u8>, u32)], w_total: u32) -> Option<Vec<u8>> {
    if alleles.is_empty() {
        return None;
    }
    let half_total = w_total / 2;

    // Fast path: a single exact insertion string exceeds 50% of all spanning weight.
    let mut best_idx = 0usize;
    let mut best_w = alleles[0].1;
    let mut max_len = alleles[0].0.len();
    for (i, (seq, w)) in alleles.iter().enumerate() {
        if *w > best_w {
            best_w = *w;
            best_idx = i;
        }
        if seq.len() > max_len {
            max_len = seq.len();
        }
    }
    if best_w > half_total {
        return Some(alleles[best_idx].0.clone());
    }

    // Weighted-median insertion length across all spanning reads (symmetric with deletion length voting).
    let mut consensus_len = 0usize;
    for k in 1..=max_len {
        let mut w_ge_k = 0u32;
        for (seq, w) in alleles {
            if seq.len() >= k {
                w_ge_k = w_ge_k.saturating_add(*w);
            }
        }
        if w_ge_k > half_total {
            consensus_len = k;
        } else {
            break;
        }
    }
    if consensus_len == 0 {
        return None;
    }

    // Per-column quality-weighted majority base for each position `0..consensus_len`.
    let mut called = Vec::with_capacity(consensus_len);
    for col in 0..consensus_len {
        let mut col_w = [0u32; 4];
        for (seq, w) in alleles {
            if col < seq.len() {
                if let Some(bi) = base_to_idx(seq[col]) {
                    col_w[bi] = col_w[bi].saturating_add(*w);
                }
            }
        }
        let mut bi_best = 0usize;
        for bi in 1..4 {
            if col_w[bi] > col_w[bi_best] {
                bi_best = bi;
            }
        }
        called.push(idx_to_base(bi_best));
    }
    Some(called)
}

#[inline]
fn is_homopolymer_base(draft: &[u8], pos: usize) -> bool {
    let b = draft[pos];
    (pos > 0 && draft[pos - 1] == b) || (pos + 1 < draft.len() && draft[pos + 1] == b)
}

#[inline]
fn is_homopolymer_ins(draft: &[u8], gap_after: usize, ins: &[u8]) -> bool {
    if ins.is_empty() {
        return false;
    }
    let first = ins[0];
    if !ins.iter().all(|&b| b == first) {
        return false;
    }
    draft[gap_after] == first || (gap_after + 1 < draft.len() && draft[gap_after + 1] == first)
}
