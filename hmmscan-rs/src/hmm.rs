//! HMMER3 ASCII `.hmm` parser and precomputed Plan-7 profile builder.
//! Supports `HMMER3/f` (and compatible HMMER3 versions), `GA`/`TC`/`NC` thresholds,
//! `STATS LOCAL` Gumbel/exponential calibration parameters, `COMPO`, and striped SIMD tables.

use std::io::{self, BufRead, BufReader, Read};
use std::path::Path;

use crate::fasta::{ALPH_SIZE, DEGEN_IDX};
use crate::zlib::open_maybe_gzip;

/// Canonical HMMER3 amino acid background frequencies (`p7_bg_Create`, Swiss-Prot).
/// Order: `A C D E F G H I K L M N P Q R S T V W Y`.
pub const AA_BG: [f64; ALPH_SIZE] = [
    0.0787945, // A
    0.0151600, // C
    0.0535222, // D
    0.0668298, // E
    0.0397062, // F
    0.0695071, // G
    0.0229198, // H
    0.0590092, // I
    0.0594422, // K
    0.0963728, // L
    0.0237718, // M
    0.0414386, // N
    0.0482904, // P
    0.0395639, // Q
    0.0540978, // R
    0.0683364, // S
    0.0540687, // T
    0.0673417, // V
    0.0114135, // W
    0.0304133, // Y
];

/// Large finite negative sentinel for log-space DP (avoids `-inf + (-inf)` NaNs or subnormals).
pub const NEG_INF: f32 = -1.0e30_f32;
pub const MSV_SCALE: f32 = 3.0_f32;

/// 32-byte aligned block of 32 unsigned bytes for AVX2 striped MSV profiles.
#[repr(C, align(32))]
#[derive(Debug, Clone, Copy)]
pub struct Align32U8(pub [u8; 32]);

/// 16-byte aligned block of 16 unsigned bytes for SSE2 striped MSV profiles.
#[repr(C, align(16))]
#[derive(Debug, Clone, Copy)]
pub struct Align16U8(pub [u8; 16]);

/// 32-byte aligned block of 8 `f32` lanes for AVX2 striped Viterbi profiles.
#[repr(C, align(32))]
#[derive(Debug, Clone, Copy)]
pub struct Align32F32(pub [f32; 8]);

/// Extreme-value / exponential distribution calibration parameters `(location, lambda)`.
#[derive(Debug, Clone, Copy)]
pub struct EvdStats {
    pub param1: f64, // mu for Gumbel (MSV/Viterbi), tau for Exponential (Forward)
    pub lambda: f64,
}

/// Bitscore cutoff pair `(full_sequence, single_domain)` from `GA`, `TC`, or `NC` lines.
#[derive(Debug, Clone, Copy)]
pub struct CutoffPair {
    pub seq: f64,
    pub dom: f64,
}

/// Raw parsed HMMER3 Profile HMM prior to profile configuration.
#[derive(Debug, Clone)]
pub struct HmmModel {
    pub name: String,
    pub acc: String,
    pub desc: String,
    pub length: usize,
    pub ga: Option<CutoffPair>,
    pub tc: Option<CutoffPair>,
    pub nc: Option<CutoffPair>,
    pub stats_msv: EvdStats,
    pub stats_vit: EvdStats,
    pub stats_fwd: EvdStats,
    pub compo: [f64; ALPH_SIZE],
    /// Node 0..=M match emissions (index 0 unused; 1..=M hold probabilities).
    pub mat_emit: Vec<[f64; ALPH_SIZE]>,
    /// Node 0..=M insert emissions (0..=M hold probabilities).
    pub ins_emit: Vec<[f64; ALPH_SIZE]>,
    /// Node 0..=M core transitions `[m->m, m->i, m->d, i->m, i->i, d->m, d->d]`.
    pub trans: Vec<[f64; 7]>,
}

/// Precomputed Plan-7 local profile ready for MSV, Viterbi, Forward, Backward, and Null2.
#[derive(Debug, Clone)]
pub struct Profile {
    pub index: usize,
    pub name: String,
    pub acc: String,
    pub desc: String,
    pub length: usize,
    pub ga: Option<CutoffPair>,
    pub tc: Option<CutoffPair>,
    pub nc: Option<CutoffPair>,
    pub stats_msv: EvdStats,
    pub stats_vit: EvdStats,
    pub stats_fwd: EvdStats,

    /// Residue-major match log-odds in nats: `em_lod[a * (M + 1) + k]` for `a in 0..=20`, `k in 1..=M`.
    pub em_lod: Vec<f32>,
    /// Residue-major insert log-odds in nats: `ei_lod[a * (M + 1) + k]`.
    pub ei_lod: Vec<f32>,
    /// Residue-major match odds ratio `e_M[k][a] / f[a]` for Null2 bias calculation.
    pub em_ratio: Vec<f32>,
    /// Residue-major insert odds ratio `e_I[k][a] / f[a]` for Null2 bias calculation.
    pub ei_ratio: Vec<f32>,
    /// Composition log-odds `ln(compo[a] / f[a])` for fast bias screening.
    pub compo_lod: [f32; ALPH_SIZE + 1],
    /// Composition odds ratios `compo[a] / f[a]` for exact probability-space bias screening.
    pub compo_ratio: [f64; ALPH_SIZE + 1],

    /// Core transition log-probabilities in nats indexed by `k in 0..=M`.
    pub t_mm: Vec<f32>,
    pub t_mi: Vec<f32>,
    pub t_md: Vec<f32>,
    pub t_im: Vec<f32>,
    pub t_ii: Vec<f32>,
    pub t_dm: Vec<f32>,
    pub t_dd: Vec<f32>,
    /// Local entry log-probabilities `ln(occ[k] / Z)` for `k in 1..=M`.
    pub t_bm: Vec<f32>,

    // Quantized MSV parameters (Eddy 2011 `u8` striped representation).
    pub msv_scale: f32,
    pub msv_bias_b: u8,
    pub msv_tbm_b: u8,
    pub msv_tej_b: u8,
    pub msv_tbm_bits: f32,
    pub msv_tec_bits: f32,
    /// AVX2 striped MSV scores (`W = 32`, `q32 = ceil(M / 32)`), indexed as `a * q32 + q`.
    pub q32: usize,
    pub rbv32: Vec<Align32U8>,
    /// SSE2 striped MSV scores (`W = 16`, `q16 = ceil(M / 16)`), indexed as `a * q16 + q`.
    pub q16: usize,
    pub rbv16: Vec<Align16U8>,

    // AVX2 striped `f32` Viterbi tables (`W = 8`, `q8 = ceil(M / 8)`).
    pub q8: usize,
    pub vit_em: Vec<Align32F32>,
    pub vit_ei: Vec<Align32F32>,
    pub vit_tmm: Vec<Align32F32>,
    pub vit_tmi: Vec<Align32F32>,
    pub vit_tmd: Vec<Align32F32>,
    pub vit_tim: Vec<Align32F32>,
    pub vit_tii: Vec<Align32F32>,
    pub vit_tdm: Vec<Align32F32>,
    pub vit_tdd: Vec<Align32F32>,
    pub vit_tbm: Vec<Align32F32>,
    /// Interleaved Viterbi transitions `[tbm, tmm, tim, tdm, tmi, tii, tmd, tdd]` per stripe `q`.
    pub vit_trans: Vec<Align32F32>,

    // AVX2 striped `f32` probability-space Forward tables (`W = 8`, `q8 = ceil(M / 8)`).
    pub fwd_em: Vec<Align32F32>,
    pub fwd_ei: Vec<Align32F32>,
    pub fwd_tmm: Vec<Align32F32>,
    pub fwd_tmi: Vec<Align32F32>,
    pub fwd_tmd: Vec<Align32F32>,
    pub fwd_tim: Vec<Align32F32>,
    pub fwd_tii: Vec<Align32F32>,
    pub fwd_tdm: Vec<Align32F32>,
    pub fwd_tdd: Vec<Align32F32>,
    pub fwd_tbm: Vec<Align32F32>,

    // AVX2 striped `f32` probability-space Backward tables (`W = 8`, outgoing from node `k`).
    pub bwd_tmm: Vec<Align32F32>,
    pub bwd_tmd: Vec<Align32F32>,
    pub bwd_tim: Vec<Align32F32>,
    pub bwd_tdm: Vec<Align32F32>,
    pub bwd_tdd: Vec<Align32F32>,
    pub bwd_valid: Vec<Align32F32>,
    pub bwd_valid_d: Vec<Align32F32>,
}

impl Profile {
    /// Builds a fully configured local Plan-7 profile from a parsed `HmmModel`.
    pub fn from_model(model: &HmmModel, index: usize) -> Self {
        let m = model.length;
        let stride = m + 1;
        let n_alph = ALPH_SIZE + 1;

        let mut em_lod = vec![0.0_f32; n_alph * stride];
        let mut ei_lod = vec![0.0_f32; n_alph * stride];
        let mut em_ratio = vec![1.0_f32; n_alph * stride];
        let mut ei_ratio = vec![1.0_f32; n_alph * stride];

        for k in 1..=m {
            for a in 0..ALPH_SIZE {
                let ratio_m = (model.mat_emit[k][a] / AA_BG[a]).max(1e-30);
                em_ratio[a * stride + k] = ratio_m as f32;
                em_lod[a * stride + k] = ratio_m.ln() as f32;

                // HMMER3 hardwires insert emissions to background f (odds ratio 1.0, log-odds 0.0).
                ei_ratio[a * stride + k] = 1.0;
                ei_lod[a * stride + k] = 0.0;
            }
            // Degenerate residue index 20 gets neutral log-odds 0.0 (odds ratio 1.0).
            em_lod[(DEGEN_IDX as usize) * stride + k] = 0.0;
            ei_lod[(DEGEN_IDX as usize) * stride + k] = 0.0;
            em_ratio[(DEGEN_IDX as usize) * stride + k] = 1.0;
            ei_ratio[(DEGEN_IDX as usize) * stride + k] = 1.0;
        }

        let mut compo_lod = [0.0_f32; ALPH_SIZE + 1];
        let mut compo_ratio = [1.0_f64; ALPH_SIZE + 1];
        for a in 0..ALPH_SIZE {
            let r = (model.compo[a] / AA_BG[a]).max(1e-30);
            compo_ratio[a] = r;
            compo_lod[a] = r.ln() as f32;
        }

        // Exact HMMER3 occupancy and local entry probabilities (p7_hmm_CalculateOccupancy + p7_profile_ConfigLocal).
        let mut occ = vec![0.0_f64; m + 1];
        if m >= 1 {
            occ[1] = model.trans[0][0] + model.trans[0][1];
            for k in 2..=m {
                occ[k] = occ[k - 1] * (model.trans[k - 1][0] + model.trans[k - 1][1])
                    + (1.0 - occ[k - 1]) * model.trans[k - 1][5];
            }
        }
        let mut z_entry = 0.0_f64;
        for k in 1..=m {
            z_entry += occ[k] * ((m - k + 1) as f64);
        }
        if z_entry <= 0.0 {
            z_entry = (m * (m + 1)) as f64 * 0.5;
        }

        let mut t_bm = vec![NEG_INF; m + 1];
        for k in 1..=m {
            let p = (occ[k] / z_entry).max(1e-30);
            t_bm[k] = p.ln() as f32;
        }

        let log_or_neg = |p: f64| -> f32 {
            if p > 0.0 {
                p.ln() as f32
            } else {
                NEG_INF
            }
        };

        let mut t_mm = vec![NEG_INF; m + 1];
        let mut t_mi = vec![NEG_INF; m + 1];
        let mut t_md = vec![NEG_INF; m + 1];
        let mut t_im = vec![NEG_INF; m + 1];
        let mut t_ii = vec![NEG_INF; m + 1];
        let mut t_dm = vec![NEG_INF; m + 1];
        let mut t_dd = vec![NEG_INF; m + 1];

        for k in 0..=m {
            t_mm[k] = log_or_neg(model.trans[k][0]);
            t_mi[k] = log_or_neg(model.trans[k][1]);
            t_md[k] = log_or_neg(model.trans[k][2]);
            t_im[k] = log_or_neg(model.trans[k][3]);
            t_ii[k] = log_or_neg(model.trans[k][4]);
            t_dm[k] = log_or_neg(model.trans[k][5]);
            t_dd[k] = log_or_neg(model.trans[k][6]);
        }
        // Local mode never enters node 1 from node 0 core states, and node M has no outgoing insert/core transitions.
        t_mm[0] = NEG_INF;
        t_im[0] = NEG_INF;
        t_dm[0] = NEG_INF;
        t_md[0] = NEG_INF;
        t_dd[0] = NEG_INF;
        if m >= 1 {
            t_mm[m] = NEG_INF;
            t_mi[m] = NEG_INF;
            t_md[m] = NEG_INF;
            t_im[m] = NEG_INF;
            t_ii[m] = NEG_INF;
            t_dm[m] = NEG_INF;
            t_dd[m] = NEG_INF;
        }

        // Quantized u8 MSV parameters.
        let inv_ln2 = std::f64::consts::LOG2_E as f32;
        let mut max_pos_bits = 0.0_f32;
        for a in 0..ALPH_SIZE {
            for k in 1..=m {
                let b = em_lod[a * stride + k] * inv_ln2;
                if b > max_pos_bits {
                    max_pos_bits = b;
                }
            }
        }
        let msv_scale = MSV_SCALE;
        let bias_f = (max_pos_bits * msv_scale).ceil().clamp(1.0, 200.0);
        let msv_bias_b = bias_f as u8;

        let tbm_bits = (((m as f64) * ((m + 1) as f64)) * 0.5).log2() as f32;
        let tec_bits = 1.0_f32; // -log2(0.5)
        let msv_tbm_b = (tbm_bits * msv_scale).round().clamp(1.0, 200.0) as u8;
        let msv_tej_b = (1.0_f32 * msv_scale).round() as u8;

        // Build AVX2 (W=32) and SSE2 (W=16) striped MSV penalty tables.
        let q32 = (m + 31) / 32;
        let mut rbv32 = vec![Align32U8([255u8; 32]); n_alph * q32];
        for a in 0..n_alph {
            for q in 0..q32 {
                let mut block = [255u8; 32];
                for r in 0..32 {
                    let k0 = r * q32 + q;
                    if k0 < m {
                        let bits = em_lod[a * stride + (k0 + 1)] * inv_ln2;
                        let pen = (msv_bias_b as f32 - (bits * msv_scale).round()).clamp(0.0, 255.0);
                        block[r] = pen as u8;
                    }
                }
                rbv32[a * q32 + q] = Align32U8(block);
            }
        }

        let q16 = (m + 15) / 16;
        let mut rbv16 = vec![Align16U8([255u8; 16]); n_alph * q16];
        for a in 0..n_alph {
            for q in 0..q16 {
                let mut block = [255u8; 16];
                for r in 0..16 {
                    let k0 = r * q16 + q;
                    if k0 < m {
                        let bits = em_lod[a * stride + (k0 + 1)] * inv_ln2;
                        let pen = (msv_bias_b as f32 - (bits * msv_scale).round()).clamp(0.0, 255.0);
                        block[r] = pen as u8;
                    }
                }
                rbv16[a * q16 + q] = Align16U8(block);
            }
        }

        // Build AVX2 (W=8) striped f32 Viterbi (log-space) and Forward (probability-space) tables.
        let q8 = (m + 7) / 8;
        let mut vit_em = vec![Align32F32([NEG_INF; 8]); n_alph * q8];
        let mut vit_ei = vec![Align32F32([NEG_INF; 8]); n_alph * q8];
        let mut fwd_em = vec![Align32F32([0.0; 8]); n_alph * q8];
        let mut fwd_ei = vec![Align32F32([0.0; 8]); n_alph * q8];
        for a in 0..n_alph {
            for q in 0..q8 {
                let mut bm = [NEG_INF; 8];
                let mut bi = [NEG_INF; 8];
                let mut fm = [0.0_f32; 8];
                let mut fi = [0.0_f32; 8];
                for r in 0..8 {
                    let k0 = r * q8 + q;
                    if k0 < m {
                        let k = k0 + 1;
                        bm[r] = em_lod[a * stride + k];
                        fm[r] = em_ratio[a * stride + k];
                        if k < m {
                            bi[r] = ei_lod[a * stride + k];
                            fi[r] = ei_ratio[a * stride + k];
                        }
                    }
                }
                vit_em[a * q8 + q] = Align32F32(bm);
                vit_ei[a * q8 + q] = Align32F32(bi);
                fwd_em[a * q8 + q] = Align32F32(fm);
                fwd_ei[a * q8 + q] = Align32F32(fi);
            }
        }

        let mut vit_tmm = vec![Align32F32([NEG_INF; 8]); q8];
        let mut vit_tmi = vec![Align32F32([NEG_INF; 8]); q8];
        let mut vit_tmd = vec![Align32F32([NEG_INF; 8]); q8];
        let mut vit_tim = vec![Align32F32([NEG_INF; 8]); q8];
        let mut vit_tii = vec![Align32F32([NEG_INF; 8]); q8];
        let mut vit_tdm = vec![Align32F32([NEG_INF; 8]); q8];
        let mut vit_tdd = vec![Align32F32([NEG_INF; 8]); q8];
        let mut vit_tbm = vec![Align32F32([NEG_INF; 8]); q8];
        let mut vit_trans = vec![Align32F32([NEG_INF; 8]); q8 * 8];

        let mut fwd_tmm = vec![Align32F32([0.0; 8]); q8];
        let mut fwd_tmi = vec![Align32F32([0.0; 8]); q8];
        let mut fwd_tmd = vec![Align32F32([0.0; 8]); q8];
        let mut fwd_tim = vec![Align32F32([0.0; 8]); q8];
        let mut fwd_tii = vec![Align32F32([0.0; 8]); q8];
        let mut fwd_tdm = vec![Align32F32([0.0; 8]); q8];
        let mut fwd_tdd = vec![Align32F32([0.0; 8]); q8];
        let mut fwd_tbm = vec![Align32F32([0.0; 8]); q8];

        let mut bwd_tmm = vec![Align32F32([0.0; 8]); q8];
        let mut bwd_tmd = vec![Align32F32([0.0; 8]); q8];
        let mut bwd_tim = vec![Align32F32([0.0; 8]); q8];
        let mut bwd_tdm = vec![Align32F32([0.0; 8]); q8];
        let mut bwd_tdd = vec![Align32F32([0.0; 8]); q8];
        let mut bwd_valid = vec![Align32F32([0.0; 8]); q8];
        let mut bwd_valid_d = vec![Align32F32([0.0; 8]); q8];

        let exp_or_zero = |lp: f32| -> f32 {
            if lp <= NEG_INF * 0.5 { 0.0 } else { lp.exp() }
        };

        for q in 0..q8 {
            let mut b_mm = [NEG_INF; 8];
            let mut b_mi = [NEG_INF; 8];
            let mut b_md = [NEG_INF; 8];
            let mut b_im = [NEG_INF; 8];
            let mut b_ii = [NEG_INF; 8];
            let mut b_dm = [NEG_INF; 8];
            let mut b_dd = [NEG_INF; 8];
            let mut b_bm = [NEG_INF; 8];

            let mut p_mm = [0.0_f32; 8];
            let mut p_mi = [0.0_f32; 8];
            let mut p_md = [0.0_f32; 8];
            let mut p_im = [0.0_f32; 8];
            let mut p_ii = [0.0_f32; 8];
            let mut p_dm = [0.0_f32; 8];
            let mut p_dd = [0.0_f32; 8];
            let mut p_bm = [0.0_f32; 8];

            let mut bw_mm = [0.0_f32; 8];
            let mut bw_md = [0.0_f32; 8];
            let mut bw_im = [0.0_f32; 8];
            let mut bw_dm = [0.0_f32; 8];
            let mut bw_dd = [0.0_f32; 8];
            let mut bw_val = [0.0_f32; 8];
            let mut bw_vald = [0.0_f32; 8];

            for r in 0..8 {
                let k0 = r * q8 + q;
                if k0 < m {
                    let k = k0 + 1;
                    b_mm[r] = t_mm[k - 1];
                    b_im[r] = t_im[k - 1];
                    b_dm[r] = t_dm[k - 1];
                    b_md[r] = t_md[k - 1];
                    b_dd[r] = t_dd[k - 1];
                    b_mi[r] = t_mi[k];
                    b_ii[r] = t_ii[k];
                    b_bm[r] = t_bm[k];

                    p_mm[r] = exp_or_zero(t_mm[k - 1]);
                    p_im[r] = exp_or_zero(t_im[k - 1]);
                    p_dm[r] = exp_or_zero(t_dm[k - 1]);
                    p_md[r] = exp_or_zero(t_md[k - 1]);
                    p_dd[r] = exp_or_zero(t_dd[k - 1]);
                    p_mi[r] = exp_or_zero(t_mi[k]);
                    p_ii[r] = exp_or_zero(t_ii[k]);
                    p_bm[r] = exp_or_zero(t_bm[k]);

                    bw_val[r] = 1.0;
                    if k < m {
                        bw_mm[r] = exp_or_zero(t_mm[k]);
                        bw_md[r] = exp_or_zero(t_md[k]);
                        bw_im[r] = exp_or_zero(t_im[k]);
                    }
                    if k >= 2 {
                        bw_vald[r] = 1.0;
                        if k < m {
                            bw_dm[r] = exp_or_zero(t_dm[k]);
                            bw_dd[r] = exp_or_zero(t_dd[k]);
                        }
                    }
                }
            }
            vit_tmm[q] = Align32F32(b_mm);
            vit_tmi[q] = Align32F32(b_mi);
            vit_tmd[q] = Align32F32(b_md);
            vit_tim[q] = Align32F32(b_im);
            vit_tii[q] = Align32F32(b_ii);
            vit_tdm[q] = Align32F32(b_dm);
            vit_tdd[q] = Align32F32(b_dd);
            vit_tbm[q] = Align32F32(b_bm);
            vit_trans[q * 8] = Align32F32(b_bm);
            vit_trans[q * 8 + 1] = Align32F32(b_mm);
            vit_trans[q * 8 + 2] = Align32F32(b_im);
            vit_trans[q * 8 + 3] = Align32F32(b_dm);
            vit_trans[q * 8 + 4] = Align32F32(b_mi);
            vit_trans[q * 8 + 5] = Align32F32(b_ii);
            vit_trans[q * 8 + 6] = Align32F32(b_md);
            vit_trans[q * 8 + 7] = Align32F32(b_dd);

            fwd_tmm[q] = Align32F32(p_mm);
            fwd_tmi[q] = Align32F32(p_mi);
            fwd_tmd[q] = Align32F32(p_md);
            fwd_tim[q] = Align32F32(p_im);
            fwd_tii[q] = Align32F32(p_ii);
            fwd_tdm[q] = Align32F32(p_dm);
            fwd_tdd[q] = Align32F32(p_dd);
            fwd_tbm[q] = Align32F32(p_bm);

            bwd_tmm[q] = Align32F32(bw_mm);
            bwd_tmd[q] = Align32F32(bw_md);
            bwd_tim[q] = Align32F32(bw_im);
            bwd_tdm[q] = Align32F32(bw_dm);
            bwd_tdd[q] = Align32F32(bw_dd);
            bwd_valid[q] = Align32F32(bw_val);
            bwd_valid_d[q] = Align32F32(bw_vald);
        }

        Self {
            index,
            name: model.name.clone(),
            acc: model.acc.clone(),
            desc: model.desc.clone(),
            length: m,
            ga: model.ga,
            tc: model.tc,
            nc: model.nc,
            stats_msv: model.stats_msv,
            stats_vit: model.stats_vit,
            stats_fwd: model.stats_fwd,
            em_lod,
            ei_lod,
            em_ratio,
            ei_ratio,
            compo_lod,
            compo_ratio,
            t_mm,
            t_mi,
            t_md,
            t_im,
            t_ii,
            t_dm,
            t_dd,
            t_bm,
            msv_scale,
            msv_bias_b,
            msv_tbm_b,
            msv_tej_b,
            msv_tbm_bits: tbm_bits,
            msv_tec_bits: tec_bits,
            q32,
            rbv32,
            q16,
            rbv16,
            q8,
            vit_em,
            vit_ei,
            vit_tmm,
            vit_tmi,
            vit_tmd,
            vit_tim,
            vit_tii,
            vit_tdm,
            vit_tdd,
            vit_tbm,
            vit_trans,
            fwd_em,
            fwd_ei,
            fwd_tmm,
            fwd_tmi,
            fwd_tmd,
            fwd_tim,
            fwd_tii,
            fwd_tdm,
            fwd_tdd,
            fwd_tbm,
            bwd_tmm,
            bwd_tmd,
            bwd_tim,
            bwd_tdm,
            bwd_tdd,
            bwd_valid,
            bwd_valid_d,
        }
    }
}

/// Parses all HMMER3 models from a `.hmm` or `.hmm.gz` file on disk.
pub fn parse_hmm_file(path: &Path) -> io::Result<Vec<HmmModel>> {
    let reader = open_maybe_gzip(path)?;
    parse_hmm_reader(reader)
}

/// Loads and builds configured `Profile`s from a `.hmm` or `.hmm.gz` file,
/// parallelizing record parsing and profile construction across `threads` workers.
pub fn load_profiles_parallel(path: &Path, threads: usize) -> io::Result<Vec<Profile>> {
    let mut reader = open_maybe_gzip(path)?;
    let mut raw = Vec::new();
    if let Ok(meta) = std::fs::metadata(path) {
        let len = meta.len() as usize;
        if len > 0 && len <= 2 * 1024 * 1024 * 1024 {
            raw.reserve(len);
        }
    }
    reader.read_to_end(&mut raw)?;

    let n_threads = threads.max(1);
    if n_threads <= 1 || raw.len() < 64 * 1024 {
        let models = parse_hmm_reader_inner(io::Cursor::new(raw.as_slice()), true)?;
        return Ok(models
            .iter()
            .enumerate()
            .map(|(i, m)| Profile::from_model(m, i))
            .collect());
    }

    // Locate byte offsets immediately after every `//` record-terminator line.
    let mut rec_ends: Vec<usize> = Vec::new();
    let mut pos = 0usize;
    let bytes = raw.as_slice();
    while pos < bytes.len() {
        let line_start = pos;
        let mut line_end = pos;
        while line_end < bytes.len() && bytes[line_end] != b'\n' {
            line_end += 1;
        }
        let next_pos = if line_end < bytes.len() { line_end + 1 } else { line_end };
        // Trim ASCII whitespace on the line and check for exact `//`.
        let mut s = line_start;
        let mut e = line_end;
        while s < e && bytes[s].is_ascii_whitespace() {
            s += 1;
        }
        while e > s && bytes[e - 1].is_ascii_whitespace() {
            e -= 1;
        }
        if e - s == 2 && bytes[s] == b'/' && bytes[s + 1] == b'/' {
            rec_ends.push(next_pos);
        }
        pos = next_pos;
    }

    // Fewer than 2 terminated records: parse directly so exact error diagnostics are preserved.
    if rec_ends.len() < 2 {
        let models = parse_hmm_reader_inner(io::Cursor::new(bytes), true)?;
        return Ok(models
            .iter()
            .enumerate()
            .map(|(i, m)| Profile::from_model(m, i))
            .collect());
    }

    let n_workers = n_threads.min(rec_ends.len());
    let mut chunks: Vec<&[u8]> = Vec::with_capacity(n_workers);
    let mut start = 0usize;
    for w in 0..n_workers {
        let is_last = w + 1 == n_workers;
        let end = if is_last {
            bytes.len()
        } else {
            let rec_idx = ((w + 1) * rec_ends.len()) / n_workers - 1;
            rec_ends[rec_idx]
        };
        if start < end {
            chunks.push(&bytes[start..end]);
            start = end;
        }
    }

    let worker_results: Vec<io::Result<Vec<Profile>>> = std::thread::scope(|s| {
        let mut handles = Vec::with_capacity(chunks.len());
        for chunk in chunks {
            handles.push(s.spawn(move || -> io::Result<Vec<Profile>> {
                let models = parse_hmm_reader_inner(io::Cursor::new(chunk), true)?;
                Ok(models
                    .iter()
                    .enumerate()
                    .map(|(i, m)| Profile::from_model(m, i))
                    .collect())
            }));
        }
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });

    let mut profiles = Vec::with_capacity(rec_ends.len());
    for res in worker_results {
        let mut part = res?;
        profiles.append(&mut part);
    }
    for (idx, p) in profiles.iter_mut().enumerate() {
        p.index = idx;
    }
    Ok(profiles)
}

/// Parses all HMMER3 models from any `Read` stream.
pub fn parse_hmm_reader<R: Read>(reader: R) -> io::Result<Vec<HmmModel>> {
    parse_hmm_reader_inner(reader, false)
}

fn parse_hmm_reader_inner<R: Read>(reader: R, skip_ins_emit: bool) -> io::Result<Vec<HmmModel>> {
    let mut br = BufReader::with_capacity(256 * 1024, reader);
    let mut models = Vec::new();
    let mut line = String::with_capacity(512);

    loop {
        // Advance to next HMMER3 record header, rejecting unexpected non-blank text.
        let mut found_header = false;
        loop {
            line.clear();
            let n = br.read_line(&mut line)?;
            if n == 0 {
                break;
            }
            let t = line.trim();
            if t.is_empty() {
                continue;
            }
            if t.starts_with("HMMER3/") {
                found_header = true;
                break;
            }
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("unexpected text before HMMER3 header: '{}'", t),
            ));
        }
        if !found_header {
            break;
        }

        let mut name = String::new();
        let mut acc = "-".to_string();
        let mut desc = String::new();
        let mut length: usize = 0;
        let mut alph = String::new();
        let mut ga = None;
        let mut tc = None;
        let mut nc = None;
        let mut stats_msv = EvdStats { param1: -9.0, lambda: 0.71 };
        let mut stats_vit = EvdStats { param1: -9.5, lambda: 0.71 };
        let mut stats_fwd = EvdStats { param1: -4.0, lambda: 0.71 };

        // Read header tags until the `HMM` table header line.
        let mut reached_hmm_body = false;
        loop {
            line.clear();
            let n = br.read_line(&mut line)?;
            if n == 0 {
                break;
            }
            let trimmed = line.trim();
            if trimmed.is_empty() {
                continue;
            }
            if trimmed.starts_with("HMM ") || trimmed == "HMM" {
                reached_hmm_body = true;
                break;
            }
            if let Some(rest) = trimmed.strip_prefix("NAME") {
                name = rest.trim().to_string();
            } else if let Some(rest) = trimmed.strip_prefix("ACC") {
                let v = rest.trim();
                if !v.is_empty() {
                    acc = v.to_string();
                }
            } else if let Some(rest) = trimmed.strip_prefix("DESC") {
                desc = rest.trim().to_string();
            } else if let Some(rest) = trimmed.strip_prefix("LENG") {
                length = rest.trim().parse::<usize>().map_err(|e| {
                    io::Error::new(io::ErrorKind::InvalidData, format!("invalid LENG: {}", e))
                })?;
            } else if let Some(rest) = trimmed.strip_prefix("ALPH") {
                alph = rest.trim().to_ascii_lowercase();
            } else if let Some(rest) = trimmed.strip_prefix("GA").filter(|r| r.starts_with(char::is_whitespace)) {
                ga = Some(parse_cutoff_pair("GA", rest)?);
            } else if let Some(rest) = trimmed.strip_prefix("TC").filter(|r| r.starts_with(char::is_whitespace)) {
                tc = Some(parse_cutoff_pair("TC", rest)?);
            } else if let Some(rest) = trimmed.strip_prefix("NC").filter(|r| r.starts_with(char::is_whitespace)) {
                nc = Some(parse_cutoff_pair("NC", rest)?);
            } else if let Some(rest) = trimmed.strip_prefix("STATS LOCAL") {
                let parts: Vec<&str> = rest.split_whitespace().collect();
                if parts.len() >= 3 {
                    let p1 = parts[1].parse::<f64>().map_err(|_| {
                        io::Error::new(
                            io::ErrorKind::InvalidData,
                            format!("invalid STATS LOCAL param1 '{}'", parts[1]),
                        )
                    })?;
                    let lam = parts[2].parse::<f64>().map_err(|_| {
                        io::Error::new(
                            io::ErrorKind::InvalidData,
                            format!("invalid STATS LOCAL lambda '{}'", parts[2]),
                        )
                    })?;
                    if !p1.is_finite() || !lam.is_finite() || lam <= 0.0 {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            format!("non-finite or non-positive STATS LOCAL ({}, {})", p1, lam),
                        ));
                    }
                    let evd = EvdStats { param1: p1, lambda: lam };
                    match parts[0] {
                        "MSV" => stats_msv = evd,
                        "VITERBI" => stats_vit = evd,
                        "FORWARD" => stats_fwd = evd,
                        _ => {}
                    }
                }
            }
        }

        if !reached_hmm_body || length == 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("malformed HMM record '{}': missing HMM body or LENG", name),
            ));
        }
        if !alph.is_empty() && alph != "amino" {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("unsupported ALPH '{}' in model '{}' (expected amino)", alph, name),
            ));
        }

        // Skip transition column header line (`m->m m->i ...`).
        line.clear();
        br.read_line(&mut line)?;

        // Node 0: optional `COMPO` line, then insert-0 emissions, then node-0 transitions.
        let mut compo = AA_BG;
        let mut has_compo = false;
        line.clear();
        br.read_line(&mut line)?;
        let mut trimmed = line.trim();
        if trimmed.starts_with("COMPO") {
            let toks: Vec<&str> = trimmed.split_whitespace().collect();
            if toks.len() >= ALPH_SIZE + 1 {
                for a in 0..ALPH_SIZE {
                    compo[a] = parse_neg_ln_prob(toks[a + 1])?;
                }
                has_compo = true;
            }
            line.clear();
            br.read_line(&mut line)?;
            trimmed = line.trim();
        }

        let mut mat_emit = vec![AA_BG; length + 1];
        let mut ins_emit = vec![AA_BG; length + 1];
        let mut trans = vec![[0.0_f64; 7]; length + 1];

        // Parse insert-0 emissions (current `trimmed`).
        if skip_ins_emit {
            validate_20_probs(trimmed, 0)?;
        } else {
            ins_emit[0] = parse_20_probs(trimmed, 0)?;
        }

        // Parse node-0 transitions.
        line.clear();
        br.read_line(&mut line)?;
        trans[0] = parse_7_probs(line.trim())?;

        // Parse nodes 1..=length (3 lines per node: match emissions, insert emissions, transitions).
        for k in 1..=length {
            line.clear();
            if br.read_line(&mut line)? == 0 {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    format!("truncated HMM '{}' at node {}", name, k),
                ));
            }
            mat_emit[k] = parse_20_probs(line.trim(), 1)?;

            line.clear();
            br.read_line(&mut line)?;
            if skip_ins_emit {
                validate_20_probs(line.trim(), 0)?;
            } else {
                ins_emit[k] = parse_20_probs(line.trim(), 0)?;
            }

            line.clear();
            br.read_line(&mut line)?;
            trans[k] = parse_7_probs(line.trim())?;
        }

        // Require trailing record terminator `//` before any next header or EOF.
        let mut found_term = false;
        loop {
            line.clear();
            let n = br.read_line(&mut line)?;
            if n == 0 {
                break;
            }
            let t = line.trim();
            if t.is_empty() {
                continue;
            }
            if t == "//" {
                found_term = true;
                break;
            }
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("expected '//' terminator after HMM '{}', got '{}'", name, t),
            ));
        }
        if !found_term {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                format!("missing '//' terminator at end of HMM '{}'", name),
            ));
        }

        if !has_compo {
            compo = [0.0; ALPH_SIZE];
            for k in 1..=length {
                for a in 0..ALPH_SIZE {
                    compo[a] += mat_emit[k][a];
                }
            }
            let inv_m = 1.0 / (length as f64);
            for c in &mut compo {
                *c *= inv_m;
            }
        }

        models.push(HmmModel {
            name,
            acc,
            desc,
            length,
            ga,
            tc,
            nc,
            stats_msv,
            stats_vit,
            stats_fwd,
            compo,
            mat_emit,
            ins_emit,
            trans,
        });
    }

    if models.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "no HMMER3 models found in input",
        ));
    }

    Ok(models)
}

#[inline]
fn parse_cutoff_pair(label: &str, s: &str) -> io::Result<CutoffPair> {
    let clean = s.trim().trim_end_matches(';');
    let mut it = clean.split_whitespace();
    let seq_tok = it.next().ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            format!("missing sequence cutoff in {} line", label),
        )
    })?;
    let dom_tok = it.next().ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            format!("missing domain cutoff in {} line", label),
        )
    })?;
    let seq = seq_tok.parse::<f64>().map_err(|_| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            format!("invalid {} sequence cutoff '{}'", label, seq_tok),
        )
    })?;
    let dom = dom_tok.parse::<f64>().map_err(|_| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            format!("invalid {} domain cutoff '{}'", label, dom_tok),
        )
    })?;
    if !seq.is_finite() || !dom.is_finite() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("non-finite {} cutoff ({}, {})", label, seq_tok, dom_tok),
        ));
    }
    Ok(CutoffPair { seq, dom })
}

const POW10_INV: [f64; 10] = [
    1.0,
    1e-1,
    1e-2,
    1e-3,
    1e-4,
    1e-5,
    1e-6,
    1e-7,
    1e-8,
    1e-9,
];

/// Fast exact parser for simple non-negative ASCII decimals (`d+.d+`, up to 15 digits, <= 9 frac digits),
/// returning `None` to fall back to `str::parse::<f64>()` for exponents, signs, or malformed inputs.
#[inline(always)]
fn parse_pos_decimal_fast(tok: &str) -> Option<f64> {
    let bytes = tok.as_bytes();
    if bytes.is_empty() || bytes.len() > 16 {
        return None;
    }
    let mut acc: u64 = 0;
    let mut digits = 0usize;
    let mut frac_digits = 0usize;
    let mut seen_dot = false;
    for &b in bytes {
        if b.is_ascii_digit() {
            acc = acc * 10 + (b - b'0') as u64;
            digits += 1;
            if seen_dot {
                frac_digits += 1;
            }
        } else if b == b'.' && !seen_dot {
            seen_dot = true;
        } else {
            return None;
        }
    }
    if digits == 0 || digits > 15 || frac_digits >= POW10_INV.len() {
        return None;
    }
    Some((acc as f64) * POW10_INV[frac_digits])
}

#[inline]
fn parse_neg_ln_val(tok: &str) -> io::Result<Option<f64>> {
    if tok == "*" {
        return Ok(None);
    }
    let val = if let Some(v) = parse_pos_decimal_fast(tok) {
        v
    } else {
        tok.parse::<f64>().map_err(|e| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("invalid HMM probability '{}': {}", tok, e),
            )
        })?
    };
    if !val.is_finite() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("non-finite HMM probability '{}'", tok),
        ));
    }
    Ok(Some(val))
}

#[inline]
fn parse_neg_ln_prob(tok: &str) -> io::Result<f64> {
    match parse_neg_ln_val(tok)? {
        None => Ok(0.0),
        Some(val) => Ok((-val).exp()),
    }
}

fn validate_20_probs(line: &str, skip: usize) -> io::Result<()> {
    let mut it = line.split_whitespace().skip(skip);
    for _ in 0..ALPH_SIZE {
        let tok = it.next().ok_or_else(|| {
            io::Error::new(io::ErrorKind::InvalidData, "short HMM emission line")
        })?;
        let _ = parse_neg_ln_val(tok)?;
    }
    Ok(())
}

fn parse_20_probs(line: &str, skip: usize) -> io::Result<[f64; ALPH_SIZE]> {
    let mut out = [0.0_f64; ALPH_SIZE];
    let mut it = line.split_whitespace().skip(skip);
    for slot in &mut out {
        let tok = it.next().ok_or_else(|| {
            io::Error::new(io::ErrorKind::InvalidData, "short HMM emission line")
        })?;
        *slot = parse_neg_ln_prob(tok)?;
    }
    Ok(out)
}

fn parse_7_probs(line: &str) -> io::Result<[f64; 7]> {
    let mut out = [0.0_f64; 7];
    let mut it = line.split_whitespace();
    for slot in &mut out {
        let tok = it.next().ok_or_else(|| {
            io::Error::new(io::ErrorKind::InvalidData, "short HMM transition line")
        })?;
        *slot = parse_neg_ln_prob(tok)?;
    }
    Ok(out)
}
