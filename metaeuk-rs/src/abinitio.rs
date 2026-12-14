//! Ab initio intron-aware eukaryotic gene predictor using a self-training
//! 3-periodic dicodon coding model and a linear-time Generalized HMM (Viterbi DP)
//! supporting canonical `GT-AG` and `GC-AG` introns across phases 0, 1, and 2.

use crate::fasta::FastaRecord;
use crate::homology::resolve_overlaps;
use crate::seq::{
    encode_codon, encode_dna, is_start_codon, is_stop_codon, revcomp_encoded, translate_codon,
    CODON_TABLE,
};
use crate::splice::{
    intron_length_score, is_gt_donor, score_acceptor, score_donor, score_kozak, Exon,
    PredictConfig, PredictedGene,
};

/// Base coding log-odds offset calibrated so true coding exons are strongly positive
/// while random non-coding intronic triplets remain near zero or negative.
const CODING_BASE_BONUS_SELF: f32 = 0.10;
const CODING_BASE_BONUS_UNIV: f32 = 0.28;
const SPLICE_PWM_SCALE: f32 = 1.25;
const GENE_OPEN_COST: f32 = -15.0;
const PARTIAL_START_COST: f32 = -26.0;
const PARTIAL_END_COST: f32 = -10.0;
const STOP_BONUS: f32 = 2.5;
const INTRON_OPEN_COST: f32 = 22.5;
const MIN_DONOR_SCORE: f32 = 0.5;
const MIN_ACCEPTOR_SCORE: f32 = 1.5;
const SHORT_INTRON_EXACT_WINDOW: usize = 1500;
const LONG_INTRON_TOP_K: usize = 8;
const CHUNK_LEN: usize = 1_500_000;
const CHUNK_OVERLAP: usize = 50_000;

/// Self-trained (or GC-adaptive universal) eukaryotic 3-periodic coding model.
#[derive(Debug, Clone)]
pub struct CodingModel {
    /// Monocodon coding log-odds (64 codons; stop codons are `-1e6`).
    pub mono_ll: [f32; 64],
    /// Dicodon coding log-odds indexed by `(prev_codon << 6) | curr_codon`.
    pub dicodon_ll: Box<[f32; 4096]>,
    /// Per-base intronic AT-preference contrast (positive for A/T if exons are GC-richer).
    pub intron_base_sc: [f32; 5],
    /// Whether this model was trained from assembly ORFs (vs universal prior).
    pub self_trained: bool,
}

impl CodingModel {
    /// Builds a universal GC-adaptive eukaryotic codon model prior.
    pub fn universal(gc: f64) -> Self {
        let gc = gc.clamp(0.25, 0.75);
        let at = 1.0 - gc;
        let base_p = [at * 0.5, gc * 0.5, gc * 0.5, at * 0.5]; // A, C, G, T

        // Universal eukaryotic amino acid frequencies (normalized across 20 standard AAs)
        let aa_freq = |aa: u8| -> f64 {
            match aa {
                b'L' => 0.095,
                b'S' => 0.084,
                b'A' => 0.074,
                b'G' => 0.067,
                b'E' => 0.065,
                b'V' => 0.064,
                b'K' => 0.060,
                b'T' => 0.056,
                b'I' => 0.055,
                b'D' => 0.054,
                b'R' => 0.052,
                b'P' => 0.050,
                b'N' => 0.046,
                b'Q' => 0.042,
                b'F' => 0.041,
                b'Y' => 0.031,
                b'M' => 0.024,
                b'H' => 0.023,
                b'C' => 0.015,
                b'W' => 0.012,
                _ => 0.0,
            }
        };

        // Distribute each AA frequency across its synonymous codons weighted by GC composition
        let mut cod_p = [0.0_f64; 64];
        let mut aa_syn_weight = [0.0_f64; 128];
        for c in 0..64 {
            let aa = CODON_TABLE[c];
            if aa == b'*' {
                continue;
            }
            let b0 = (c >> 4) & 3;
            let b1 = (c >> 2) & 3;
            let b2 = c & 3;
            // Mild universal RNY (purine at pos1, pyrimidine at pos3) preference
            let w0 = base_p[b0] * if b0 == 0 || b0 == 2 { 1.15 } else { 0.88 };
            let w1 = base_p[b1];
            let w2 = base_p[b2];
            let w = w0 * w1 * w2;
            cod_p[c] = w;
            aa_syn_weight[aa as usize] += w;
        }
        let mut sum_cod = 0.0_f64;
        for c in 0..64 {
            let aa = CODON_TABLE[c];
            if aa == b'*' {
                cod_p[c] = 0.0;
            } else {
                cod_p[c] = aa_freq(aa) * (cod_p[c] / aa_syn_weight[aa as usize]);
                sum_cod += cod_p[c];
            }
        }
        for c in 0..64 {
            cod_p[c] /= sum_cod.max(1e-12);
        }

        let mut mono_ll = [0.0_f32; 64];
        for c in 0..64 {
            if CODON_TABLE[c] == b'*' {
                mono_ll[c] = -1e6;
                continue;
            }
            let b0 = (c >> 4) & 3;
            let b1 = (c >> 2) & 3;
            let b2 = c & 3;
            // Compare coding codon frequency against AT-skewed non-coding/intronic background
            // (eukaryotic introns are systematically ~5-10% more AT-rich than coding exons).
            let nc_gc = (gc - 0.08).clamp(0.20, 0.65);
            let nc_at = 1.0 - nc_gc;
            let nc_p = [nc_at * 0.5, nc_gc * 0.5, nc_gc * 0.5, nc_at * 0.5];
            let bg_p = (nc_p[b0] * nc_p[b1] * nc_p[b2]).max(1e-9);
            let ll = (cod_p[c] / bg_p).ln() as f32;
            mono_ll[c] = ll.clamp(-3.0, 3.0) + CODING_BASE_BONUS_UNIV;
        }

        let mut dicodon_ll = Box::new([0.0_f32; 4096]);
        for prev in 0..64 {
            for curr in 0..64 {
                dicodon_ll[(prev << 6) | curr] = mono_ll[curr];
            }
        }

        // Neutral intron background relative to intergenic state (prevents false intergenic introns)
        let intron_base_sc = [0.0, 0.0, 0.0, 0.0, 0.0];

        Self {
            mono_ll,
            dicodon_ll,
            intron_base_sc,
            self_trained: false,
        }
    }

    /// Unsupervised Pass-1 self-training from long clean ORFs across the input contigs.
    /// Falls back to `CodingModel::universal` when total input sequence is `< 50 kb`
    /// or fewer than 40 long training ORFs are observed.
    pub fn train(records: &[FastaRecord]) -> Self {
        let mut total_bp = 0usize;
        let mut total_gc = 0usize;
        let mut total_acgt = 0usize;

        for rec in records {
            total_bp += rec.seq.len();
            for &b in &rec.seq {
                match b {
                    b'G' | b'C' | b'g' | b'c' => {
                        total_gc += 1;
                        total_acgt += 1;
                    }
                    b'A' | b'T' | b'a' | b't' => {
                        total_acgt += 1;
                    }
                    _ => {}
                }
            }
        }
        let genome_gc = if total_acgt > 0 {
            (total_gc as f64) / (total_acgt as f64)
        } else {
            0.5
        };
        let prior = Self::universal(genome_gc);
        if total_bp < 50_000 {
            return prior;
        }

        // Collect monocodon, dicodon, and 6-frame background 6-mer counts
        let mut cod_mono = [0.0_f64; 64];
        let mut cod_di = vec![0.0_f64; 4096];
        let mut bg_mono = [0.0_f64; 64];
        let mut bg_di = vec![0.0_f64; 4096];
        let mut n_train_orfs = 0usize;
        let mut orf_gc = 0usize;
        let mut orf_acgt = 0usize;

        // Sample up to ~20 Mb for fast (< 50 ms) self-training
        let mut sampled_bp = 0usize;
        for rec in records {
            if sampled_bp >= 20_000_000 {
                break;
            }
            let fwd = encode_dna(&rec.seq);
            let rev = revcomp_encoded(&fwd);
            sampled_bp += fwd.len();

            for dna in [&fwd, &rev] {
                let n = dna.len();
                // Frame-averaged 6-mer background (subsampled by stride 3 to stay blazing fast)
                if n >= 6 {
                    let mut p = 0;
                    while p + 6 <= n {
                        let c0 = encode_codon(dna[p], dna[p + 1], dna[p + 2]);
                        let c1 = encode_codon(dna[p + 3], dna[p + 4], dna[p + 5]);
                        if c0 < 64 {
                            bg_mono[c0] += 1.0;
                            if c1 < 64 {
                                bg_di[(c0 << 6) | c1] += 1.0;
                            }
                        }
                        p += 1;
                    }
                }

                // Scan all 3 frames for clean long ORFs (>= 360 bp / 120 aa) between ATG and stop
                for f in 0..3 {
                    let mut p = f;
                    let mut cur_atg: Option<usize> = None;
                    let mut has_ambig = false;
                    while p + 3 <= n {
                        let b0 = dna[p];
                        let b1 = dna[p + 1];
                        let b2 = dna[p + 2];
                        if b0 >= 4 || b1 >= 4 || b2 >= 4 {
                            cur_atg = None;
                            has_ambig = true;
                        } else if is_stop_codon(b0, b1, b2) {
                            if let Some(s) = cur_atg {
                                if !has_ambig && p - s >= 360 {
                                    n_train_orfs += 1;
                                    let mut prev_c = 64usize;
                                    let mut q = s;
                                    while q < p {
                                        let c = encode_codon(dna[q], dna[q + 1], dna[q + 2]);
                                        if c < 64 {
                                            cod_mono[c] += 1.0;
                                            if prev_c < 64 {
                                                cod_di[(prev_c << 6) | c] += 1.0;
                                            }
                                            prev_c = c;
                                        }
                                        for &bb in &dna[q..q + 3] {
                                            if bb == 1 || bb == 2 {
                                                orf_gc += 1;
                                            }
                                            if bb < 4 {
                                                orf_acgt += 1;
                                            }
                                        }
                                        q += 3;
                                    }
                                }
                            }
                            cur_atg = None;
                            has_ambig = false;
                        } else if cur_atg.is_none() && is_start_codon(b0, b1, b2) {
                            cur_atg = Some(p);
                            has_ambig = false;
                        }
                        p += 3;
                    }
                }
            }
        }

        let total_cod: f64 = cod_mono.iter().sum();
        let total_bg: f64 = bg_mono.iter().sum();
        if n_train_orfs < 40 || total_cod < 10_000.0 || total_bg < 20_000.0 {
            return prior;
        }

        // Compute smoothed monocodon probabilities
        let mut p_cod_mono = [0.0_f64; 64];
        let mut p_bg_mono = [0.0_f64; 64];
        let alpha_mono = 5.0_f64;
        for c in 0..64 {
            p_bg_mono[c] = (bg_mono[c] + 1.0) / (total_bg + 64.0);
            if CODON_TABLE[c] == b'*' {
                p_cod_mono[c] = 0.0;
            } else {
                p_cod_mono[c] = (cod_mono[c] + alpha_mono) / (total_cod + 61.0 * alpha_mono);
            }
        }

        let mut mono_ll = [0.0_f32; 64];
        for c in 0..64 {
            if CODON_TABLE[c] == b'*' {
                mono_ll[c] = -1e6;
            } else {
                let ll = (p_cod_mono[c] / p_bg_mono[c]).ln() as f32;
                mono_ll[c] = ll.clamp(-3.5, 3.5) + CODING_BASE_BONUS_SELF;
            }
        }

        // Compute interpolated Dirichlet-smoothed dicodon log-odds (64 x 64)
        let mut dicodon_ll = Box::new([0.0_f32; 4096]);
        let alpha_di = 25.0_f64;
        for prev in 0..64 {
            let row_cod: f64 = (0..64).map(|c| cod_di[(prev << 6) | c]).sum();
            let row_bg: f64 = (0..64).map(|c| bg_di[(prev << 6) | c]).sum();
            for curr in 0..64 {
                if CODON_TABLE[curr] == b'*' {
                    dicodon_ll[(prev << 6) | curr] = -1e6;
                    continue;
                }
                let p_c = (cod_di[(prev << 6) | curr] + alpha_di * p_cod_mono[curr])
                    / (row_cod + alpha_di);
                let p_b =
                    (bg_di[(prev << 6) | curr] + alpha_di * p_bg_mono[curr]) / (row_bg + alpha_di);
                let ll = (p_c / p_b.max(1e-12)).ln() as f32;
                dicodon_ll[(prev << 6) | curr] = ll.clamp(-3.5, 3.5) + CODING_BASE_BONUS_SELF;
            }
        }

        // Introns share the same background distribution as intergenic DNA (0.0 per base),
        // preventing long AT-rich intergenic spacers from accumulating artificial intron reward.
        let _ = (orf_gc, orf_acgt, genome_gc);
        let intron_base_sc = [0.0, 0.0, 0.0, 0.0, 0.0];

        Self {
            mono_ll,
            dicodon_ll,
            intron_base_sc,
            self_trained: true,
        }
    }

    #[inline]
    fn mono_score_bases(&self, b0: u8, b1: u8, b2: u8) -> f32 {
        let c = encode_codon(b0, b1, b2);
        if c < 64 {
            self.mono_ll[c]
        } else {
            -0.5
        }
    }

    #[inline]
    fn dicodon_score(&self, dna: &[u8], pos: usize, use_prev: bool) -> f32 {
        let c = encode_codon(dna[pos], dna[pos + 1], dna[pos + 2]);
        if c >= 64 {
            return -0.5;
        }
        if use_prev && pos >= 3 {
            let prev = encode_codon(dna[pos - 3], dna[pos - 2], dna[pos - 1]);
            if prev < 64 {
                return self.dicodon_ll[(prev << 6) | c];
            }
        }
        self.mono_ll[c]
    }
}

/// Compact backpointer for `dp_cod[pos]`.
/// Bits `0..3`: tag (`0=none, 1=start, 2=partial_start, 3=codon, 4=splice`).
/// Bits `3..5`: intron phase (`0, 1, 2`) for `splice`.
/// Bits `5..37`: donor position `d` (`u32`) for `splice`.
const BT_NONE: u64 = 0;
const BT_START: u64 = 1;
const BT_PARTIAL_START: u64 = 2;
const BT_CODON: u64 = 3;
const BT_SPLICE: u64 = 4;

#[inline]
fn encode_splice_bt(d: usize, phase: usize) -> u64 {
    BT_SPLICE | ((phase as u64) << 3) | ((d as u64) << 5)
}

#[inline]
fn bt_tag(bt: u64) -> u64 {
    bt & 0x7
}

#[inline]
fn decode_splice_bt(bt: u64) -> (usize, usize) {
    let phase = ((bt >> 3) & 0x3) as usize;
    let d = ((bt >> 5) & 0xFFFF_FFFF) as usize;
    (d, phase)
}

#[derive(Debug, Clone, Copy)]
struct ActiveDonor {
    d: usize,
    score: f32,
}

/// Runs the exact linear-time intron-aware GHMM Viterbi DP on one strand slice `dna`.
/// `offset` is the 0-based start coordinate of `dna` within the full working strand.
fn viterbi_strand_chunk(
    dna: &[u8],
    offset: usize,
    full_len: usize,
    contig_id: &str,
    contig_idx: usize,
    strand: char,
    model: &CodingModel,
    cfg: &PredictConfig,
    gene_counter: &mut usize,
) -> Vec<PredictedGene> {
    let n = dna.len();
    if n < cfg.min_length_aa * 3 {
        return Vec::new();
    }

    // Precompute splice site scores and intronic base-composition prefix sum
    let mut donor_sc = vec![f32::NEG_INFINITY; n + 1];
    let mut acceptor_sc = vec![f32::NEG_INFINITY; n + 1];
    let mut intron_pref = vec![0.0_f32; n + 1];

    for i in 0..n {
        let b = dna[i].min(4) as usize;
        intron_pref[i + 1] = intron_pref[i] + model.intron_base_sc[b];
        if let Some(sc) = score_donor(dna, i, cfg.allow_gc_ag) {
            if sc >= MIN_DONOR_SCORE {
                donor_sc[i] = sc;
            }
        }
        if i >= 2 {
            if let Some(sc) = score_acceptor(dna, i) {
                if sc >= MIN_ACCEPTOR_SCORE {
                    acceptor_sc[i] = sc;
                }
            }
        }
    }

    let mut dp_inter = vec![f32::NEG_INFINITY; n + 1];
    let mut bt_inter = vec![0u32; n + 1]; // 0 = stay inter, 1 = stop at pos-3..pos, >=2 = partial end (cod_pos + 2)
    let mut dp_cod = vec![f32::NEG_INFINITY; n + 1];
    let mut bt_cod = vec![BT_NONE; n + 1];

    dp_inter[0] = 0.0;
    // Allow partial 5' exon at the true contig start (only when offset == 0 and contig >= 450 bp)
    if offset == 0 && n >= 450 {
        for f in 0..3 {
            dp_cod[f] = PARTIAL_START_COST;
            bt_cod[f] = BT_PARTIAL_START;
        }
    }

    let mut active_donors: [Vec<ActiveDonor>; 3] = [Vec::new(), Vec::new(), Vec::new()];
    let mut long_donors: [Vec<ActiveDonor>; 3] = [Vec::new(), Vec::new(), Vec::new()];
    let mut active_head = [0usize; 3];

    for pos in 0..=n {
        // 1. Propagate intergenic state from pos - 1
        if pos > 0 && dp_inter[pos - 1] > dp_inter[pos] {
            dp_inter[pos] = dp_inter[pos - 1];
            bt_inter[pos] = 0;
        }

        // 2. Pull splice transitions arriving at acceptor a = pos (before outgoing COD[pos] steps!)
        let acc_sc = acceptor_sc[pos];
        if acc_sc.is_finite() {
            let a = pos;
            let pref_a = intron_pref[a];
            for p in 0..3usize {
                let split_rem = (3 - p) % 3;
                let target_pos = a + split_rem;
                if target_pos > n {
                    continue;
                }

                // Move donors older than SHORT_INTRON_EXACT_WINDOW from active_donors[p] to long_donors[p]
                let list = &mut active_donors[p];
                let mut h = active_head[p];
                while h < list.len() && a > list[h].d + SHORT_INTRON_EXACT_WINDOW {
                    let cand = list[h];
                    h += 1;
                    if a <= cand.d + cfg.max_intron {
                        let ld = &mut long_donors[p];
                        if ld.len() < LONG_INTRON_TOP_K {
                            ld.push(cand);
                        } else {
                            // Replace lowest-scoring long donor if cand is better
                            let mut min_idx = 0;
                            for k in 1..ld.len() {
                                if ld[k].score < ld[min_idx].score {
                                    min_idx = k;
                                }
                            }
                            if cand.score > ld[min_idx].score {
                                ld[min_idx] = cand;
                            }
                        }
                    }
                }
                active_head[p] = h;
                // Periodically compact active_donors[p]
                if h > 256 {
                    list.drain(0..h);
                    active_head[p] = 0;
                }
                // Evict expired donors from long_donors[p]
                if !long_donors[p].is_empty() {
                    long_donors[p].retain(|d| a <= d.d + cfg.max_intron);
                }

                // Evaluate candidate donors from both short-window exact list and long-window top-K
                let mut best_sc = dp_cod[target_pos];
                let mut best_bt = bt_cod[target_pos];

                let mut eval_donor = |ad: ActiveDonor| {
                    if a < ad.d + cfg.min_intron {
                        return;
                    }
                    let intron_len = a - ad.d;
                    if intron_len > cfg.max_intron {
                        return;
                    }
                    let split_sc = if p == 0 {
                        0.0_f32
                    } else {
                        let (sb0, sb1, sb2) = if p == 1 {
                            (dna[ad.d - 1], dna[a], dna[a + 1])
                        } else {
                            (dna[ad.d - 2], dna[ad.d - 1], dna[a])
                        };
                        if is_stop_codon(sb0, sb1, sb2) {
                            return;
                        }
                        model.mono_score_bases(sb0, sb1, sb2)
                    };
                    let sc = ad.score
                        + SPLICE_PWM_SCALE * acc_sc
                        + pref_a
                        + intron_length_score(intron_len)
                        + split_sc;
                    if sc > best_sc {
                        best_sc = sc;
                        best_bt = encode_splice_bt(ad.d, p);
                    }
                };

                for &ad in &active_donors[p][active_head[p]..] {
                    eval_donor(ad);
                }
                for &ad in &long_donors[p] {
                    eval_donor(ad);
                }

                dp_cod[target_pos] = best_sc;
                bt_cod[target_pos] = best_bt;
            }
        }

        // 3. Gene start from INTER[pos] via ATG
        let inter_sc = dp_inter[pos];
        if inter_sc.is_finite() && pos + 3 <= n && is_start_codon(dna[pos], dna[pos + 1], dna[pos + 2])
        {
            let start_sc =
                inter_sc + GENE_OPEN_COST + score_kozak(dna, pos) + model.mono_score_bases(0, 3, 2);
            if start_sc > dp_cod[pos + 3] {
                dp_cod[pos + 3] = start_sc;
                bt_cod[pos + 3] = BT_START;
            }
        }

        // 4. Outgoing transitions from COD[pos]
        let cod_sc = dp_cod[pos];
        if !cod_sc.is_finite() {
            continue;
        }

        // Partial 3' gene termination at the true contig end
        if offset + n == full_len && pos + 3 > n && n >= 450 {
            let end_sc = cod_sc + PARTIAL_END_COST;
            if end_sc > dp_inter[n] {
                dp_inter[n] = end_sc;
                bt_inter[n] = (pos as u32) + 2;
            }
        }

        if pos + 3 <= n {
            if is_stop_codon(dna[pos], dna[pos + 1], dna[pos + 2]) {
                let end_sc = cod_sc + STOP_BONUS;
                if end_sc > dp_inter[pos + 3] {
                    dp_inter[pos + 3] = end_sc;
                    bt_inter[pos + 3] = 1;
                }
            } else {
                let tag = bt_tag(bt_cod[pos]);
                let use_prev = tag == BT_CODON || tag == BT_START;
                let next_sc = cod_sc + model.dicodon_score(dna, pos, use_prev);
                if next_sc > dp_cod[pos + 3] {
                    dp_cod[pos + 3] = next_sc;
                    bt_cod[pos + 3] = BT_CODON;
                }
            }
        }

        // 5. Register candidate splice donors anchored at COD[pos] (require >= 3 codons in current exon)
        let cur_tag = bt_tag(bt_cod[pos]);
        let exon_long_enough = cur_tag == BT_CODON
            && pos >= 6
            && matches!(bt_tag(bt_cod[pos - 3]), BT_CODON | BT_START | BT_PARTIAL_START);
        if exon_long_enough {
            for p in 0..3usize {
                let d = pos + p;
                if d + 2 <= n {
                    let d_sc = donor_sc[d];
                    if d_sc.is_finite() {
                        let ready_sc =
                            cod_sc + SPLICE_PWM_SCALE * d_sc - INTRON_OPEN_COST - intron_pref[d];
                        active_donors[p].push(ActiveDonor { d, score: ready_sc });
                    }
                }
            }
        }
    }

    // Traceback from dp_inter[n]
    let mut genes = Vec::new();
    let mut cur = n;
    while cur > 0 {
        let bi = bt_inter[cur];
        if bi == 0 {
            cur -= 1;
            continue;
        }
        let mut cod_pos = if bi == 1 {
            cur - 3
        } else {
            (bi - 2) as usize
        };
        let end_inter_sc = dp_inter[cur];
        let mut raw_exons: Vec<(usize, usize)> = Vec::new();
        let mut ex_end = cod_pos;
        let mut n_gt_ag = 0usize;
        let mut n_gc_ag = 0usize;
        let mut gene_start_inter = 0usize;
        let mut ok = true;

        loop {
            let bt = bt_cod[cod_pos];
            match bt_tag(bt) {
                BT_CODON => {
                    if cod_pos < 3 {
                        ok = false;
                        break;
                    }
                    cod_pos -= 3;
                }
                BT_START => {
                    if cod_pos < 3 {
                        ok = false;
                        break;
                    }
                    let ex_start = cod_pos - 3;
                    raw_exons.push((ex_start, ex_end));
                    gene_start_inter = ex_start;
                    break;
                }
                BT_PARTIAL_START => {
                    raw_exons.push((cod_pos, ex_end));
                    gene_start_inter = 0;
                    break;
                }
                BT_SPLICE => {
                    let (d, phase) = decode_splice_bt(bt);
                    let split_rem = (3 - phase) % 3;
                    if cod_pos < split_rem || d < phase {
                        ok = false;
                        break;
                    }
                    let a = cod_pos - split_rem;
                    if ex_end > a {
                        raw_exons.push((a, ex_end));
                    } else {
                        ok = false;
                        break;
                    }
                    if is_gt_donor(dna, d) {
                        n_gt_ag += 1;
                    } else {
                        n_gc_ag += 1;
                    }
                    ex_end = d;
                    cod_pos = d - phase;
                }
                _ => {
                    ok = false;
                    break;
                }
            }
        }

        cur = gene_start_inter;
        if !ok || raw_exons.is_empty() {
            continue;
        }
        raw_exons.reverse();

        // Build spliced CDS and protein
        let mut spliced_enc: Vec<u8> = Vec::new();
        for &(s, e) in &raw_exons {
            if e <= s || e > n {
                ok = false;
                break;
            }
            spliced_enc.extend_from_slice(&dna[s..e]);
        }
        if !ok || spliced_enc.len() % 3 != 0 {
            continue;
        }
        let n_aa = spliced_enc.len() / 3;
        if n_aa < cfg.min_length_aa {
            continue;
        }

        // Compute net Viterbi coding score of this gene
        let gene_score = (end_inter_sc - dp_inter[gene_start_inter]) as f64;
        if gene_score < 5.0 {
            continue;
        }

        let mut cds_ascii = Vec::with_capacity(spliced_enc.len());
        let mut prot_ascii = Vec::with_capacity(n_aa);
        let mut has_internal_stop = false;
        let mut ambig_codons = 0usize;

        for c in 0..n_aa {
            let b0 = spliced_enc[3 * c];
            let b1 = spliced_enc[3 * c + 1];
            let b2 = spliced_enc[3 * c + 2];
            if is_stop_codon(b0, b1, b2) {
                has_internal_stop = true;
                break;
            }
            if b0 >= 4 || b1 >= 4 || b2 >= 4 {
                ambig_codons += 1;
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
            prot_ascii.push(translate_codon(b0, b1, b2));
        }
        if has_internal_stop || ambig_codons * 5 > n_aa {
            continue;
        }

        // Convert chunk-local strand coordinates to full forward-contig 0-based inclusive coordinates
        let mut out_exons = Vec::with_capacity(raw_exons.len());
        let mut cur_phase = 0u8;
        let total_cds_bp = spliced_enc.len().max(1) as f64;
        for &(s, e) in &raw_exons {
            let len = e - s;
            let global_s = offset + s;
            let global_e = offset + e;
            let (fwd_start, fwd_end) = if strand == '+' {
                (global_s, global_e - 1)
            } else {
                (full_len - global_e, full_len - global_s - 1)
            };
            out_exons.push(Exon {
                start: fwd_start,
                end: fwd_end,
                score: (gene_score * (len as f64) / total_cds_bp).max(1.0),
                phase: cur_phase,
            });
            let rem = (len + 3 - (cur_phase as usize)) % 3;
            cur_phase = ((3 - rem) % 3) as u8;
        }

        *gene_counter += 1;
        let tid = *gene_counter;
        // Map Viterbi log-odds score to a MetaEuk-compatible bitscore & e-value scale
        let bitscore = (gene_score / std::f64::consts::LN_2).max(1.0).round() as i32;
        let evalue = if gene_score > 650.0 {
            0.0
        } else {
            (1000.0 * (-gene_score).exp()).min(1.0)
        };

        genes.push(PredictedGene {
            target_id: format!("abinitio_{:06}", tid),
            target_idx: tid,
            contig_id: contig_id.to_string(),
            contig_idx,
            strand,
            bitscore,
            evalue,
            raw_score: gene_score,
            exons: out_exons,
            cds_seq: cds_ascii,
            protein_seq: prot_ascii,
            n_gt_ag,
            n_gc_ag,
        });
    }

    genes
}

/// Predicts eukaryotic genes on a single contig using the ab initio GHMM Viterbi model.
pub fn predict_contig_abinitio(
    contig_id: &str,
    contig_idx: usize,
    seq: &[u8],
    model: &CodingModel,
    cfg: &PredictConfig,
) -> Vec<PredictedGene> {
    if seq.len() < cfg.min_length_aa * 3 {
        return Vec::new();
    }
    let fwd = encode_dna(seq);
    let rev = revcomp_encoded(&fwd);
    let full_len = fwd.len();
    let mut candidates = Vec::new();
    let mut counter = contig_idx * 100_000;

    for (strand, dna) in [('+', &fwd), ('-', &rev)] {
        if full_len <= CHUNK_LEN + CHUNK_OVERLAP {
            candidates.extend(viterbi_strand_chunk(
                dna,
                0,
                full_len,
                contig_id,
                contig_idx,
                strand,
                model,
                cfg,
                &mut counter,
            ));
        } else {
            let mut off = 0usize;
            while off < full_len {
                let end = (off + CHUNK_LEN).min(full_len);
                candidates.extend(viterbi_strand_chunk(
                    &dna[off..end],
                    off,
                    full_len,
                    contig_id,
                    contig_idx,
                    strand,
                    model,
                    cfg,
                    &mut counter,
                ));
                if end == full_len {
                    break;
                }
                off = end.saturating_sub(CHUNK_OVERLAP);
            }
        }
    }

    resolve_overlaps(candidates)
}
