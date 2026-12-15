//! SEG low-complexity masking and Altschul composition-based statistics (CBS) for protein search.

use crate::blosum::BLOSUM62;

/// Encoded BLOSUM62 index for masked / unknown residue `X`.
pub const MASK_AA_IDX: u8 = 22;

/// SEG window size and trigger / extension Shannon entropy thresholds in bits.
/// Tuned for untrimmed seed-only soft-masking (~1-2% bacterial proteome masking rate,
/// matching DIAMOND's `tantan` default while masking homopolymers and simple repeats).
pub const SEG_WINDOW: usize = 12;
pub const SEG_K1: f64 = 1.9;
pub const SEG_K2: f64 = 2.2;

/// Standard Robinson & Robinson (1991) background amino acid frequencies for BLOSUM62
/// in NCBI 20-AA order `A R N D C Q E G H I L K M F P S T W Y V`.
pub const BLOSUM62_BG: [f64; 20] = [
    0.07805, 0.05129, 0.04487, 0.05364, 0.01925,
    0.04264, 0.06295, 0.07377, 0.02199, 0.05142,
    0.09019, 0.05744, 0.02243, 0.03856, 0.05203,
    0.07120, 0.05841, 0.01330, 0.03216, 0.06441,
];

/// Ungapped Karlin-Altschul lambda for BLOSUM62 under standard `BLOSUM62_BG` frequencies.
/// Exact root of `sum_{a,b} p0[a] p0[b] exp(lambda * BLOSUM62[a][b]) = 1`.
pub const BLOSUM62_UNGAPPED_LAMBDA: f64 = 0.31760595763573063;

/// Pseudocount weight toward standard background frequencies for CBS frequency smoothing.
const CBS_PSEUDOCOUNT: f64 = 20.0;

/// Precomputed `c * log2(c)` for `c in 0..=32` (`0 * log2(0) = 0`) to eliminate `f64::log2`
/// calls inside the SEG sliding window.
const C_LOG2_C: [f64; 33] = [
    0.0,
    0.0,
    2.0,
    4.754887502163468,
    8.0,
    11.609640474436812,
    15.509775004326936,
    19.651484454403228,
    24.0,
    28.529325012980813,
    33.219280948873624,
    38.05374780501028,
    43.01955000865387,
    48.10571633583419,
    53.302968908806455,
    58.60335893412777,
    64.0,
    69.4868683232541,
    75.05865002596163,
    80.71062041573026,
    86.43856189774725,
    92.23865928379594,
    98.10749561002055,
    104.04193769426577,
    110.03910001730775,
    116.09640474436812,
    122.21143267166838,
    128.38196255841366,
    134.6059378176129,
    140.8814415091727,
    147.20671786825555,
    153.58009887817194,
    160.0,
];

/// Precomputed `log2(n)` for `n in 0..=32` (`log2(0) = 0`).
const LOG2_N: [f64; 33] = [
    0.0,
    0.0,
    1.0,
    1.584962500721156,
    2.0,
    2.321928094887362,
    2.584962500721156,
    2.807354922057604,
    3.0,
    3.169925001442312,
    3.321928094887362,
    3.4594316186372973,
    3.584962500721156,
    3.700439718141092,
    3.807354922057604,
    3.9068905956085187,
    4.0,
    4.087462841250339,
    4.169925001442312,
    4.247927513443585,
    4.321928094887362,
    4.392317422778761,
    4.459431618637297,
    4.523561956057013,
    4.584962500721156,
    4.643856189774724,
    4.700439718141092,
    4.754887502163468,
    4.807354922057604,
    4.857980995127572,
    4.906890595608519,
    4.954196310386875,
    5.0,
];

/// Computes Shannon entropy in bits over amino-acid counts summing to `n`.
#[inline]
fn window_entropy(counts: &[u16; 20], n: usize) -> f64 {
    if n <= 1 {
        return 0.0;
    }
    if n < C_LOG2_C.len() {
        let mut sum = 0.0_f64;
        for &c in counts {
            sum += C_LOG2_C[c as usize];
        }
        return (LOG2_N[n] - sum / (n as f64)).max(0.0);
    }
    let inv_n = 1.0 / (n as f64);
    let mut h = 0.0_f64;
    for &c in counts {
        if c > 0 {
            let p = (c as f64) * inv_n;
            h -= p * p.log2();
        }
    }
    h
}

/// Identifies low-complexity and short-period tandem-repeat positions in an encoded protein
/// sequence (`0..24` BLOSUM62 indices).
///
/// Combines Wootton & Federhen SEG (`W = 12, K1 = 2.2, K2 = 2.5`) with a short-period
/// tandem-repeat screen (`period in 1..=12`, window 24, `>= 75%` self-match) to catch
/// simple repeats whose per-window Shannon entropy sits just above `K1`.
pub fn detect_low_complexity_mask(seq: &[u8], window: usize, k1: f64, k2: f64) -> Vec<bool> {
    let len = seq.len();
    let mut mask = vec![false; len];

    // 1. Wootton & Federhen SEG sliding-window entropy masking.
    if len >= window && window >= 2 {
        let n_win = len - window + 1;
        let mut entropies = vec![0.0_f64; n_win];
        let mut counts = [0u16; 20];
        let mut valid = 0usize;

        for &aa in &seq[..window] {
            if (aa as usize) < 20 {
                counts[aa as usize] += 1;
                valid += 1;
            }
        }
        entropies[0] = window_entropy(&counts, valid);

        for i in 1..n_win {
            let out_aa = seq[i - 1] as usize;
            if out_aa < 20 {
                counts[out_aa] -= 1;
                valid -= 1;
            }
            let in_aa = seq[i + window - 1] as usize;
            if in_aa < 20 {
                counts[in_aa] += 1;
                valid += 1;
            }
            entropies[i] = window_entropy(&counts, valid);
        }

        // Trigger on windows with H <= k1 and extend while neighboring windows have H <= k2.
        let mut i = 0usize;
        while i < n_win {
            if entropies[i] <= k1 {
                let mut left = i;
                while left > 0 && entropies[left - 1] <= k2 {
                    left -= 1;
                }
                let mut right = i;
                while right + 1 < n_win && entropies[right + 1] <= k2 {
                    right += 1;
                }
                let end_pos = (right + window).min(len);
                for slot in &mut mask[left..end_pos] {
                    *slot = true;
                }
                i = right + 1;
            } else {
                i += 1;
            }
        }
    }

    // 2. Short-period tandem repeat screen (periods 1..=12, 24-aa span, >= 75% periodicity).
    const REP_SPAN: usize = 24;
    const REP_MIN_MATCHES: usize = 18;
    if len >= REP_SPAN + 1 {
        for period in 1..=12usize {
            if len < REP_SPAN + period {
                break;
            }
            let max_i = len - period;
            let mut run_matches = 0usize;
            for i in 0..max_i {
                let a = seq[i];
                let b = seq[i + period];
                if a < 20 && a == b {
                    run_matches += 1;
                }
                if i >= REP_SPAN {
                    let old_a = seq[i - REP_SPAN];
                    let old_b = seq[i - REP_SPAN + period];
                    if old_a < 20 && old_a == old_b {
                        run_matches -= 1;
                    }
                }
                if i + 1 >= REP_SPAN && run_matches >= REP_MIN_MATCHES {
                    let start = i + 1 - REP_SPAN;
                    let end = (i + 1 + period).min(len);
                    for slot in &mut mask[start..end] {
                        *slot = true;
                    }
                }
            }
        }
    }

    mask
}

/// Returns a copy of encoded protein `seq` with low-complexity / simple-repeat residues
/// replaced by `X` (`MASK_AA_IDX = 22`).
pub fn mask_low_complexity(seq: &[u8]) -> Vec<u8> {
    let flags = detect_low_complexity_mask(seq, SEG_WINDOW, SEG_K1, SEG_K2);
    let mut out = seq.to_vec();
    for (aa, &is_low) in out.iter_mut().zip(flags.iter()) {
        if is_low {
            *aa = MASK_AA_IDX;
        }
    }
    out
}

/// Computes smoothed 20-AA composition frequencies for an encoded protein sequence.
pub fn smoothed_composition(seq: &[u8]) -> [f64; 20] {
    let bg_sum: f64 = BLOSUM62_BG.iter().sum();
    let mut counts = [0.0_f64; 20];
    let mut total = CBS_PSEUDOCOUNT;
    for a in 0..20 {
        counts[a] = CBS_PSEUDOCOUNT * (BLOSUM62_BG[a] / bg_sum);
    }
    for &aa in seq {
        let idx = aa as usize;
        if idx < 20 {
            counts[idx] += 1.0;
            total += 1.0;
        }
    }
    let inv_total = 1.0 / total;
    for c in &mut counts {
        *c *= inv_total;
    }
    counts
}

/// Solves `sum_{a,b} p_q[a] * p_s[b] * exp(lambda * BLOSUM62[a][b]) = 1` for the unique
/// positive ungapped Karlin-Altschul scale parameter `lambda`.
/// Returns `0.0` if the expected random score is non-negative (`E[S] >= 0`).
pub fn compositional_ungapped_lambda(p_q: &[f64; 20], p_s: &[f64; 20]) -> f64 {
    // BLOSUM62 standard entries span -4..=11 (16 distinct integer scores).
    let mut bins = [0.0_f64; 16];
    let mut exp_score = 0.0_f64;
    let mut max_pos = 0i32;

    for a in 0..20 {
        let pa = p_q[a];
        if pa <= 0.0 {
            continue;
        }
        let row = &BLOSUM62[a];
        for b in 0..20 {
            let p = pa * p_s[b];
            let sc = row[b] as i32;
            bins[(sc + 4) as usize] += p;
            exp_score += p * (sc as f64);
            if p > 0.0 && sc > max_pos {
                max_pos = sc;
            }
        }
    }

    if exp_score >= -1e-6 || max_pos <= 0 {
        return 0.0;
    }

    // Bracket root where f(lam) = sum_s bins[s]*exp(lam*s) - 1 crosses from negative to positive.
    let mut lo = 0.0_f64;
    let mut hi = 0.5_f64;
    while hi < 10.0 {
        let mut f = -1.0_f64;
        for (idx, &p) in bins.iter().enumerate() {
            if p > 0.0 {
                let s = (idx as i32 - 4) as f64;
                f += p * (hi * s).exp();
            }
        }
        if f > 0.0 {
            break;
        }
        lo = hi;
        hi *= 2.0;
    }

    // Safeguarded Newton-Raphson (falls back to bisection if a step leaves (lo, hi)).
    let mut lam = BLOSUM62_UNGAPPED_LAMBDA.clamp(lo + 1e-6, hi - 1e-6);
    for _ in 0..32 {
        let mut f = -1.0_f64;
        let mut df = 0.0_f64;
        for (idx, &p) in bins.iter().enumerate() {
            if p > 0.0 {
                let s = (idx as i32 - 4) as f64;
                let term = p * (lam * s).exp();
                f += term;
                df += s * term;
            }
        }
        if f.abs() < 1e-12 {
            break;
        }
        if f < 0.0 {
            lo = lam;
        } else {
            hi = lam;
        }
        let next = if df.abs() > 1e-15 { lam - f / df } else { 0.5 * (lo + hi) };
        lam = if next > lo && next < hi {
            next
        } else {
            0.5 * (lo + hi)
        };
    }
    lam
}

/// Applies Schäffer/Altschul composition-based score rescaling (`--comp-based-stats 1`)
/// to a raw BLOSUM62 alignment score, never inflating the score above `raw_score`.
pub fn cbs_adjust_score(raw_score: i32, q_seq: &[u8], s_seq: &[u8]) -> i32 {
    if raw_score <= 0 {
        return raw_score;
    }
    let p_q = smoothed_composition(q_seq);
    cbs_adjust_score_with_query(raw_score, &p_q, s_seq)
}

/// Applies CBS rescaling using a precomputed smoothed query composition `p_q`.
#[inline]
pub fn cbs_adjust_score_with_query(raw_score: i32, p_q: &[f64; 20], s_seq: &[u8]) -> i32 {
    if raw_score <= 0 {
        return raw_score;
    }
    let p_s = smoothed_composition(s_seq);
    let lam_c = compositional_ungapped_lambda(p_q, &p_s);
    let ratio = (lam_c / BLOSUM62_UNGAPPED_LAMBDA).clamp(0.0, 1.0);
    ((raw_score as f64) * ratio).round() as i32
}
