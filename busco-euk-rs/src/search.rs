//! High-speed Plan-7 Profile HMM search engine (AVX2 striped `u8` MSV prefilter + HMMER3-aligned
//! Plan-7 local Forward scoring + local Viterbi envelope traceback), 6-frame spliced exon-chaining
//! gene recovery for `genome` mode, optional `metaeuk-rs` external gene-caller integration, and
//! banded Gotoh pairwise AA alignment.

use std::collections::HashMap;
use std::path::Path;
use std::process::Command;
use std::sync::atomic::{AtomicUsize, Ordering};

use crate::fasta::{
    aa_to_idx, extract_six_frame_orfs, read_fasta, revcomp, translate_dna_frame0, FastaRecord,
    TranslatedOrf, ALPH_SIZE, DEGEN_IDX,
};
use crate::hmm::{MarkerProfile, BLOSUM62, QUANT_SCALE};
use crate::odb::EukOdb;

const NEG_INF: f32 = -1.0e30_f32;
const MSV_SCALE: f32 = 3.0_f32;
const LN2: f32 = std::f32::consts::LN_2;
const INV_LN2: f32 = std::f32::consts::LOG2_E;

#[repr(C, align(32))]
#[derive(Clone, Copy)]
struct Align32U8([u8; 32]);

/// Reusable per-thread DP scratch buffers eliminating per-pair heap allocations.
pub struct SearchScratch {
    dpx_u8: Vec<Align32U8>,
    prev_m: Vec<f32>,
    prev_i: Vec<f32>,
    prev_d: Vec<f32>,
    curr_m: Vec<f32>,
    curr_i: Vec<f32>,
    curr_d: Vec<f32>,
}

impl SearchScratch {
    pub fn new(max_len: usize) -> Self {
        let q32 = max_len.div_ceil(32).max(1);
        let stride = max_len + 1;
        Self {
            dpx_u8: vec![Align32U8([0u8; 32]); q32],
            prev_m: vec![NEG_INF; stride],
            prev_i: vec![NEG_INF; stride],
            prev_d: vec![NEG_INF; stride],
            curr_m: vec![NEG_INF; stride],
            curr_i: vec![NEG_INF; stride],
            curr_d: vec![NEG_INF; stride],
        }
    }
}

/// Runtime-optimized Plan-7 profile with striped `u8` MSV tables and unpacked `f32` Viterbi tables.
pub struct PreparedProfile {
    pub index: usize,
    pub id: String,
    pub name: String,
    pub length: usize,
    pub score_cutoff: f32,
    pub length_mean: f32,
    pub length_sigma: f32,
    pub min_complete_frac: f32,
    pub consensus: Vec<u8>,

    /// Residue-major match log-odds in nats (`(ALPH_SIZE + 1) * (M + 1)`).
    pub em_lod: Vec<f32>,
    /// Core transitions in nats (`0..=M`).
    pub t_mm: Vec<f32>,
    pub t_mi: Vec<f32>,
    pub t_md: Vec<f32>,
    pub t_im: Vec<f32>,
    pub t_ii: Vec<f32>,
    pub t_dm: Vec<f32>,
    pub t_dd: Vec<f32>,
    pub t_bm: f32,

    // Quantized striped MSV parameters (`W = 32` for AVX2 and portable scalar loop).
    msv_bias_b: u8,
    msv_tbm_b: u8,
    msv_tej_b: u8,
    msv_tbm_bits: f32,
    msv_tec_bits: f32,
    q32: usize,
    rbv32: Vec<Align32U8>,
    msv_min_bits: f32,
}

/// Prepared collection of profiles ready for multi-threaded search.
pub struct PreparedOdb {
    pub profiles: Vec<PreparedProfile>,
}

impl PreparedOdb {
    pub fn from_odb(odb: &EukOdb) -> Self {
        let profiles = odb
            .markers
            .iter()
            .enumerate()
            .map(|(i, m)| PreparedProfile::from_marker(i, m))
            .collect();
        Self { profiles }
    }
}

impl PreparedProfile {
    pub fn from_marker(index: usize, m: &MarkerProfile) -> Self {
        let len = m.length;
        let stride = len + 1;
        let n_alph = ALPH_SIZE + 1;
        let mut em_lod = vec![0.0_f32; n_alph * stride];

        let use_exact_em = m.em_lod_exact.len() == len * ALPH_SIZE;
        let mut max_pos_bits = 0.0_f32;
        for k in 0..len {
            for a in 0..ALPH_SIZE {
                let nat = if use_exact_em {
                    m.em_lod_exact[k * ALPH_SIZE + a]
                } else {
                    (m.em_lod_q[k * ALPH_SIZE + a] as f32) / QUANT_SCALE
                };
                em_lod[a * stride + (k + 1)] = nat;
                let bits = nat * INV_LN2;
                if bits > max_pos_bits {
                    max_pos_bits = bits;
                }
            }
            // Degenerate residue (X) emits neutral 0.0 nats
            em_lod[DEGEN_IDX as usize * stride + (k + 1)] = 0.0;
        }

        let mut t_mm = vec![NEG_INF; stride];
        let mut t_mi = vec![NEG_INF; stride];
        let mut t_md = vec![NEG_INF; stride];
        let mut t_im = vec![NEG_INF; stride];
        let mut t_ii = vec![NEG_INF; stride];
        let mut t_dm = vec![NEG_INF; stride];
        let mut t_dd = vec![NEG_INF; stride];

        let unpack_tr = |q: i8| -> f32 {
            if q <= -126 {
                NEG_INF
            } else {
                (q as f32) / QUANT_SCALE
            }
        };

        let use_exact_tr = m.trans_exact.len() == len * 7;
        for k in 0..len {
            let base = k * 7;
            let node = k + 1;
            if use_exact_tr {
                t_mm[node] = m.trans_exact[base];
                t_mi[node] = m.trans_exact[base + 1];
                t_md[node] = m.trans_exact[base + 2];
                t_im[node] = m.trans_exact[base + 3];
                t_ii[node] = m.trans_exact[base + 4];
                t_dm[node] = m.trans_exact[base + 5];
                t_dd[node] = m.trans_exact[base + 6];
            } else {
                t_mm[node] = unpack_tr(m.trans_q[base]);
                t_mi[node] = unpack_tr(m.trans_q[base + 1]);
                t_md[node] = unpack_tr(m.trans_q[base + 2]);
                t_im[node] = unpack_tr(m.trans_q[base + 3]);
                t_ii[node] = unpack_tr(m.trans_q[base + 4]);
                t_dm[node] = unpack_tr(m.trans_q[base + 5]);
                t_dd[node] = unpack_tr(m.trans_q[base + 6]);
            }
        }
        // Node M has no outgoing core transitions
        if len >= 1 {
            t_mm[len] = NEG_INF;
            t_mi[len] = NEG_INF;
            t_md[len] = NEG_INF;
            t_im[len] = NEG_INF;
            t_ii[len] = NEG_INF;
            t_dm[len] = NEG_INF;
            t_dd[len] = NEG_INF;
        }

        // Uniform local entry probability `2 / (M * (M + 1))`
        let t_bm = (2.0_f64 / ((len as f64) * ((len + 1) as f64))).ln() as f32;

        // Quantized striped MSV parameters (`W = 32`)
        let bias_f = (max_pos_bits * MSV_SCALE).ceil().clamp(1.0, 200.0);
        let msv_bias_b = bias_f as u8;
        let msv_tbm_bits = (((len as f64) * ((len + 1) as f64)) * 0.5).log2() as f32;
        let msv_tec_bits = 1.0_f32;
        let msv_tbm_b = (msv_tbm_bits * MSV_SCALE).round().clamp(1.0, 200.0) as u8;
        let msv_tej_b = (1.0_f32 * MSV_SCALE).round() as u8;

        let q32 = len.div_ceil(32);
        let mut rbv32 = vec![Align32U8([255u8; 32]); n_alph * q32];
        for a in 0..n_alph {
            for q in 0..q32 {
                let mut block = [255u8; 32];
                for r in 0..32 {
                    let k0 = r * q32 + q;
                    if k0 < len {
                        let bits = em_lod[a * stride + (k0 + 1)] * INV_LN2;
                        let pen = (msv_bias_b as f32 - (bits * MSV_SCALE).round()).clamp(0.0, 255.0);
                        block[r] = pen as u8;
                    }
                }
                rbv32[a * q32 + q] = Align32U8(block);
            }
        }

        // MSV prefilter threshold: generous enough to catch remote homologs while rejecting noise
        let msv_min_bits = (m.score_cutoff * 0.35).clamp(22.0, 58.0);

        Self {
            index,
            id: m.id.clone(),
            name: m.name.clone(),
            length: len,
            score_cutoff: m.score_cutoff,
            length_mean: m.length_mean,
            length_sigma: m.length_sigma,
            min_complete_frac: m.min_complete_frac,
            consensus: m.consensus.clone(),
            em_lod,
            t_mm,
            t_mi,
            t_md,
            t_im,
            t_ii,
            t_dm,
            t_dd,
            t_bm,
            msv_bias_b,
            msv_tbm_b,
            msv_tej_b,
            msv_tbm_bits,
            msv_tec_bits,
            q32,
            rbv32,
            msv_min_bits,
        }
    }

    /// Runs quantized striped `u8` MSV using reusable scratch memory.
    #[inline]
    pub fn msv_score(&self, seq: &[u8], scratch: &mut SearchScratch) -> f32 {
        #[cfg(target_arch = "x86_64")]
        {
            if std::is_x86_feature_detected!("avx2") {
                return unsafe { self.msv_avx2(seq, scratch) };
            }
        }
        self.msv_scalar(seq, scratch)
    }

    fn msv_scalar(&self, seq: &[u8], scratch: &mut SearchScratch) -> f32 {
        let q32 = self.q32;
        if q32 == 0 || seq.is_empty() {
            return -100.0;
        }
        if scratch.dpx_u8.len() < q32 {
            scratch.dpx_u8.resize(q32, Align32U8([0u8; 32]));
        }
        for block in &mut scratch.dpx_u8[..q32] {
            block.0 = [0u8; 32];
        }
        let dpx = &mut scratch.dpx_u8[..q32];
        let mut xj: u8 = 0;
        let tbm = self.msv_tbm_b;
        let tej = self.msv_tej_b;
        let bias = self.msv_bias_b;

        for &a in seq {
            let a_idx = (a as usize).min(ALPH_SIZE);
            let row_base = a_idx * q32;
            let xb = xj.saturating_sub(tbm);

            let mut prev = [0u8; 32];
            let last = dpx[q32 - 1].0;
            prev[0] = 0;
            prev[1..32].copy_from_slice(&last[..31]);

            let mut xe = 0u8;
            for q in 0..q32 {
                let mut cur = dpx[q].0;
                let pen = self.rbv32[row_base + q].0;
                for r in 0..32 {
                    let s = prev[r].max(xb).saturating_add(bias).saturating_sub(pen[r]);
                    prev[r] = cur[r];
                    cur[r] = s;
                    if s > xe {
                        xe = s;
                    }
                }
                dpx[q].0 = cur;
            }
            if xe == 255 {
                return 250.0;
            }
            xj = xj.max(xe.saturating_sub(tej));
        }

        let sc_u8 = xj.saturating_add(tej);
        if sc_u8 == 0 {
            return -50.0;
        }
        let bits = (sc_u8 as f32) / MSV_SCALE - self.msv_tbm_bits - self.msv_tec_bits;
        let l = seq.len() as f32;
        let null_bits = ((3.0 / (l + 3.0)).ln() + l * (l / (l + 3.0)).ln()
            - (1.0 / (l + 1.0)).ln()
            - l * (l / (l + 1.0)).ln())
            * INV_LN2;
        bits + null_bits
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2")]
    unsafe fn msv_avx2(&self, seq: &[u8], scratch: &mut SearchScratch) -> f32 {
        use std::arch::x86_64::*;

        let q32 = self.q32;
        if q32 == 0 || seq.is_empty() {
            return -100.0;
        }
        if scratch.dpx_u8.len() < q32 {
            scratch.dpx_u8.resize(q32, Align32U8([0u8; 32]));
        }
        let v_zero = _mm256_setzero_si256();
        let dpx_ptr = scratch.dpx_u8.as_mut_ptr() as *mut __m256i;
        for q in 0..q32 {
            _mm256_store_si256(dpx_ptr.add(q), v_zero);
        }

        let v_bias = _mm256_set1_epi8(self.msv_bias_b as i8);
        let v_tbm = _mm256_set1_epi8(self.msv_tbm_b as i8);
        let v_tej = _mm256_set1_epi8(self.msv_tej_b as i8);
        let mut v_xj = v_zero;
        let mut overflow = false;

        for &a in seq {
            let a_idx = (a as usize).min(ALPH_SIZE);
            let rbv_ptr = self.rbv32.as_ptr().add(a_idx * q32) as *const __m256i;
            let v_xb = _mm256_subs_epu8(v_xj, v_tbm);

            let last = _mm256_load_si256(dpx_ptr.add(q32 - 1));
            let lo_shift = _mm256_slli_si256(last, 1);
            let carry = _mm256_permute2x128_si256(last, v_zero, 0x08);
            let carry_byte = _mm256_srli_si256(carry, 15);
            let mut v_prev = _mm256_or_si256(lo_shift, carry_byte);

            let mut v_xe = v_zero;
            for q in 0..q32 {
                let cur_ptr = dpx_ptr.add(q);
                let v_old = _mm256_load_si256(cur_ptr);
                let v_pen = _mm256_load_si256(rbv_ptr.add(q));

                let v_m = _mm256_max_epu8(v_prev, v_xb);
                let v_s = _mm256_subs_epu8(_mm256_adds_epu8(v_m, v_bias), v_pen);
                _mm256_store_si256(cur_ptr, v_s);
                v_xe = _mm256_max_epu8(v_xe, v_s);
                v_prev = v_old;
            }

            let hi128 = _mm256_extracti128_si256(v_xe, 1);
            let lo128 = _mm256_castsi256_si128(v_xe);
            let m128 = _mm_max_epu8(lo128, hi128);
            let m64 = _mm_max_epu8(m128, _mm_srli_si128(m128, 8));
            let m32 = _mm_max_epu8(m64, _mm_srli_si128(m64, 4));
            let m16 = _mm_max_epu8(m32, _mm_srli_si128(m32, 2));
            let m8 = _mm_max_epu8(m16, _mm_srli_si128(m16, 1));
            let xe = _mm_extract_epi8(m8, 0) as u8;

            if xe == 255 {
                overflow = true;
                break;
            }
            let v_xe_bcast = _mm256_set1_epi8(xe as i8);
            v_xj = _mm256_max_epu8(v_xj, _mm256_subs_epu8(v_xe_bcast, v_tej));
        }

        if overflow {
            return 250.0;
        }
        let xj = _mm_extract_epi8(_mm256_castsi256_si128(v_xj), 0) as u8;
        let sc_u8 = xj.saturating_add(self.msv_tej_b);
        if sc_u8 == 0 {
            return -50.0;
        }
        let bits = (sc_u8 as f32) / MSV_SCALE - self.msv_tbm_bits - self.msv_tec_bits;
        let l = seq.len() as f32;
        let null_bits = ((3.0 / (l + 3.0)).ln() + l * (l / (l + 3.0)).ln()
            - (1.0 / (l + 1.0)).ln()
            - l * (l / (l + 1.0)).ln())
            * INV_LN2;
        bits + null_bits
    }

    /// Fast score-only Plan-7 Local Viterbi (Pass A) using reusable L1-resident scratch buffers.
    pub fn viterbi_score_fast(&self, seq: &[u8], scratch: &mut SearchScratch) -> f32 {
        let m = self.length;
        let l = seq.len();
        if m == 0 || l == 0 {
            return 0.0;
        }
        let stride = m + 1;
        if scratch.prev_m.len() < stride {
            scratch.prev_m.resize(stride, NEG_INF);
            scratch.prev_i.resize(stride, NEG_INF);
            scratch.prev_d.resize(stride, NEG_INF);
            scratch.curr_m.resize(stride, NEG_INF);
            scratch.curr_i.resize(stride, NEG_INF);
            scratch.curr_d.resize(stride, NEG_INF);
        }
        scratch.prev_m[..stride].fill(NEG_INF);
        scratch.prev_i[..stride].fill(NEG_INF);
        scratch.prev_d[..stride].fill(NEG_INF);

        let t_bm = self.t_bm;
        let t_mm = &self.t_mm;
        let t_mi = &self.t_mi;
        let t_md = &self.t_md;
        let t_im = &self.t_im;
        let t_ii = &self.t_ii;
        let t_dm = &self.t_dm;
        let t_dd = &self.t_dd;
        let t_ej = -LN2;
        let mut xj = NEG_INF;
        let mut best_full_score = NEG_INF;

        for &res_raw in seq {
            let a = (res_raw as usize).min(ALPH_SIZE);
            let em_row = &self.em_lod[a * stride..(a + 1) * stride];
            let entry_base = xj.max(0.0) + t_bm;

            let pm = &scratch.prev_m[..stride];
            let pi = &scratch.prev_i[..stride];
            let pd = &scratch.prev_d[..stride];
            let cm = &mut scratch.curr_m[..stride];
            let ci = &mut scratch.curr_i[..stride];
            let cd = &mut scratch.curr_d[..stride];

            cm[0] = NEG_INF;
            ci[0] = NEG_INF;
            cd[0] = NEG_INF;

            let mut row_e = NEG_INF;
            let mut prev_cd = NEG_INF;
            let mut prev_cm = NEG_INF;

            for k in 1..=m {
                let km1 = k - 1;
                let sc = entry_base
                    .max(pm[km1] + t_mm[km1])
                    .max(pi[km1] + t_im[km1])
                    .max(pd[km1] + t_dm[km1]);
                let m_sc = sc + em_row[k];
                cm[k] = m_sc;
                if m_sc > row_e {
                    row_e = m_sc;
                }
                ci[k] = (pm[k] + t_mi[k]).max(pi[k] + t_ii[k]);
                let d_sc = (prev_cm + t_md[km1]).max(prev_cd + t_dd[km1]);
                cd[k] = d_sc;
                prev_cm = m_sc;
                prev_cd = d_sc;
            }

            if row_e > best_full_score {
                best_full_score = row_e;
            }
            if row_e + t_ej > xj {
                xj = row_e + t_ej;
            }
            std::mem::swap(&mut scratch.prev_m, &mut scratch.curr_m);
            std::mem::swap(&mut scratch.prev_i, &mut scratch.curr_i);
            std::mem::swap(&mut scratch.prev_d, &mut scratch.curr_d);
        }

        if best_full_score <= NEG_INF * 0.5 {
            return 0.0;
        }
        let lf = l as f32;
        let len_corr = (3.0 / (lf + 3.0)).ln() + lf * (lf / (lf + 3.0)).ln()
            - (1.0 / (lf + 1.0)).ln()
            - lf * (lf / (lf + 1.0)).ln();
        let bitscore = (best_full_score - LN2 + len_corr) * INV_LN2;
        (bitscore - estimate_composition_bias(seq)).max(0.0)
    }

    /// Computes the HMMER3 Plan-7 local multihit Forward full-sequence bitscore using reusable
    /// scratch buffers, aligned with `hmmsearch` full-sequence scores used by BUSCO `scores_cutoff`.
    pub fn forward_score_fast(&self, seq: &[u8], scratch: &mut SearchScratch) -> f32 {
        let m = self.length;
        let l = seq.len();
        if m == 0 || l == 0 {
            return 0.0;
        }
        let stride = m + 1;
        if scratch.prev_m.len() < stride {
            scratch.prev_m.resize(stride, NEG_INF);
            scratch.prev_i.resize(stride, NEG_INF);
            scratch.prev_d.resize(stride, NEG_INF);
            scratch.curr_m.resize(stride, NEG_INF);
            scratch.curr_i.resize(stride, NEG_INF);
            scratch.curr_d.resize(stride, NEG_INF);
        }
        scratch.prev_m[..stride].fill(NEG_INF);
        scratch.prev_i[..stride].fill(NEG_INF);
        scratch.prev_d[..stride].fill(NEG_INF);

        let lf = l as f64;
        let ln_loop = (lf / (lf + 3.0)).ln() as f32;
        let ln_move = (3.0 / (lf + 3.0)).ln() as f32;
        let ln_half = -LN2;

        let t_bm = self.t_bm;
        let t_mm = &self.t_mm;
        let t_mi = &self.t_mi;
        let t_md = &self.t_md;
        let t_im = &self.t_im;
        let t_ii = &self.t_ii;
        let t_dm = &self.t_dm;
        let t_dd = &self.t_dd;

        let mut xn: f32 = 0.0;
        let mut xb: f32 = ln_move;
        let mut xj: f32 = NEG_INF;
        let mut xc: f32 = NEG_INF;

        for &res_raw in seq {
            let a = (res_raw as usize).min(ALPH_SIZE);
            let em_row = &self.em_lod[a * stride..(a + 1) * stride];
            let entry_base = xb + t_bm;

            let pm = &scratch.prev_m[..stride];
            let pi = &scratch.prev_i[..stride];
            let pd = &scratch.prev_d[..stride];
            let cm = &mut scratch.curr_m[..stride];
            let ci = &mut scratch.curr_i[..stride];
            let cd = &mut scratch.curr_d[..stride];

            cm[0] = NEG_INF;
            ci[0] = NEG_INF;
            cd[0] = NEG_INF;

            let mut xe = NEG_INF;
            let mut prev_cm = NEG_INF;
            let mut prev_cd = NEG_INF;

            for k in 1..=m {
                let km1 = k - 1;
                let mut s = entry_base;
                if km1 >= 1 {
                    s = log_add(s, pm[km1] + t_mm[km1]);
                    s = log_add(s, pi[km1] + t_im[km1]);
                    s = log_add(s, pd[km1] + t_dm[km1]);
                }
                let m_sc = s + em_row[k];
                cm[k] = m_sc;
                xe = log_add(xe, m_sc);

                ci[k] = if k < m {
                    log_add(pm[k] + t_mi[k], pi[k] + t_ii[k])
                } else {
                    NEG_INF
                };
                let d_sc = if k >= 2 {
                    log_add(prev_cm + t_md[km1], prev_cd + t_dd[km1])
                } else {
                    NEG_INF
                };
                cd[k] = d_sc;
                prev_cm = m_sc;
                prev_cd = d_sc;
            }

            // Local exit includes terminal delete state D_M -> E.
            xe = log_add(xe, prev_cd);
            xj = log_add(xj + ln_loop, xe + ln_half);
            xc = log_add(xc + ln_loop, xe + ln_half);
            xn += ln_loop;
            xb = log_add(xn + ln_move, xj + ln_move);

            std::mem::swap(&mut scratch.prev_m, &mut scratch.curr_m);
            std::mem::swap(&mut scratch.prev_i, &mut scratch.curr_i);
            std::mem::swap(&mut scratch.prev_d, &mut scratch.curr_d);
        }

        if xc <= NEG_INF * 0.5 {
            return 0.0;
        }
        let sc_fwd = (xc as f64) + (3.0 / (lf + 3.0)).ln();
        let null1 = lf * (lf / (lf + 1.0)).ln() + (1.0 / (lf + 1.0)).ln();
        let bitscore = ((sc_fwd - null1) / std::f64::consts::LN_2) as f32;
        (bitscore - estimate_composition_bias(seq)).max(0.0)
    }

    /// Runs Plan-7 Local Viterbi (single-hit / multi-segment with envelope span and identity).
    pub fn viterbi_align(&self, seq: &[u8]) -> ViterbiAlignment {
        let m = self.length;
        let l = seq.len();
        if m == 0 || l == 0 {
            return ViterbiAlignment::default();
        }
        let stride = m + 1;

        let mut prev_m = vec![NEG_INF; stride];
        let mut prev_i = vec![NEG_INF; stride];
        let mut prev_d = vec![NEG_INF; stride];
        let mut curr_m = vec![NEG_INF; stride];
        let mut curr_i = vec![NEG_INF; stride];
        let mut curr_d = vec![NEG_INF; stride];

        // Track start coordinates `(seq_start, hmm_start, match_count, ident_count)` for every DP cell
        // so we recover exact local alignment bounds and identity in O(M) memory without a full L*M matrix!
        let mut pm_s = vec![0u32; stride];
        let mut pm_h = vec![0u32; stride];
        let mut pm_n = vec![0u32; stride];
        let mut pm_id = vec![0u32; stride];

        let mut pi_s = vec![0u32; stride];
        let mut pi_h = vec![0u32; stride];
        let mut pi_n = vec![0u32; stride];
        let mut pi_id = vec![0u32; stride];

        let mut pd_s = vec![0u32; stride];
        let mut pd_h = vec![0u32; stride];
        let mut pd_n = vec![0u32; stride];
        let mut pd_id = vec![0u32; stride];

        let mut cm_s = vec![0u32; stride];
        let mut cm_h = vec![0u32; stride];
        let mut cm_n = vec![0u32; stride];
        let mut cm_id = vec![0u32; stride];

        let mut ci_s = vec![0u32; stride];
        let mut ci_h = vec![0u32; stride];
        let mut ci_n = vec![0u32; stride];
        let mut ci_id = vec![0u32; stride];

        let mut cd_s = vec![0u32; stride];
        let mut cd_h = vec![0u32; stride];
        let mut cd_n = vec![0u32; stride];
        let mut cd_id = vec![0u32; stride];

        let t_bm = self.t_bm;
        let t_mm = &self.t_mm;
        let t_mi = &self.t_mi;
        let t_md = &self.t_md;
        let t_im = &self.t_im;
        let t_ii = &self.t_ii;
        let t_dm = &self.t_dm;
        let t_dd = &self.t_dd;

        let mut best_score = NEG_INF;
        let mut best_seq_from = 0usize;
        let mut best_seq_to = 0usize;
        let mut best_hmm_from = 0usize;
        let mut best_hmm_to = 0usize;
        let mut best_matches = 0u32;
        let mut best_idents = 0u32;

        // Multi-domain J-state accumulation for local Viterbi envelope traceback
        let t_ej = -LN2; // ln(0.5)
        let ln_move = (3.0_f32 / (l as f32 + 3.0_f32)).ln();
        let mut xj = NEG_INF;
        let mut xj_s = 0u32;
        let mut xj_h = 0u32;
        let mut xj_n = 0u32;
        let mut xj_id = 0u32;
        let mut best_full_score = NEG_INF;

        for (i0, &res_raw) in seq.iter().enumerate() {
            let i1 = i0 + 1;
            let a = (res_raw as usize).min(ALPH_SIZE);
            let em_row = &self.em_lod[a * stride..(a + 1) * stride];
            let j_entry = xj + ln_move;
            let use_j = j_entry > 0.0;
            let entry_base = if use_j { j_entry } else { 0.0 } + t_bm;

            curr_m[0] = NEG_INF;
            curr_i[0] = NEG_INF;
            curr_d[0] = NEG_INF;

            let mut row_e = NEG_INF;
            let mut row_e_s = 0u32;
            let mut row_e_h = 0u32;
            let mut row_e_n = 0u32;
            let mut row_e_id = 0u32;

            for k in 1..=m {
                let km1 = k - 1;
                let emit = em_row[k];
                let is_id = if (res_raw as usize) < ALPH_SIZE && res_raw == self.consensus[km1] {
                    1u32
                } else {
                    0u32
                };

                // M[i][k] from entry, M[i-1][k-1], I[i-1][k-1], D[i-1][k-1]
                let mut sc = entry_base;
                let mut s0 = if use_j && xj_s > 0 { xj_s } else { i1 as u32 };
                let mut h0 = if use_j && xj_h > 0 { xj_h.min(k as u32) } else { k as u32 };
                let mut mn = if use_j { xj_n } else { 0u32 };
                let mut mid = if use_j { xj_id } else { 0u32 };

                let s_mm = prev_m[km1] + t_mm[km1];
                if s_mm > sc {
                    sc = s_mm;
                    s0 = pm_s[km1];
                    h0 = pm_h[km1];
                    mn = pm_n[km1];
                    mid = pm_id[km1];
                }
                let s_im = prev_i[km1] + t_im[km1];
                if s_im > sc {
                    sc = s_im;
                    s0 = pi_s[km1];
                    h0 = pi_h[km1];
                    mn = pi_n[km1];
                    mid = pi_id[km1];
                }
                let s_dm = prev_d[km1] + t_dm[km1];
                if s_dm > sc {
                    sc = s_dm;
                    s0 = pd_s[km1];
                    h0 = pd_h[km1];
                    mn = pd_n[km1];
                    mid = pd_id[km1];
                }

                let m_sc = sc + emit;
                curr_m[k] = m_sc;
                cm_s[k] = s0;
                cm_h[k] = h0;
                cm_n[k] = mn + 1;
                cm_id[k] = mid + is_id;

                if m_sc > row_e {
                    row_e = m_sc;
                    row_e_s = s0;
                    row_e_h = h0;
                    row_e_n = mn + 1;
                    row_e_id = mid + is_id;
                }
                if m_sc > best_score {
                    best_score = m_sc;
                    best_seq_from = s0 as usize;
                    best_seq_to = i1;
                    best_hmm_from = h0 as usize;
                    best_hmm_to = k;
                    best_matches = mn + 1;
                    best_idents = mid + is_id;
                }

                // I[i][k] from M[i-1][k], I[i-1][k] (insert emission log-odds = 0.0)
                let i_from_m = prev_m[k] + t_mi[k];
                let i_from_i = prev_i[k] + t_ii[k];
                if i_from_m >= i_from_i {
                    curr_i[k] = i_from_m;
                    ci_s[k] = pm_s[k];
                    ci_h[k] = pm_h[k];
                    ci_n[k] = pm_n[k];
                    ci_id[k] = pm_id[k];
                } else {
                    curr_i[k] = i_from_i;
                    ci_s[k] = pi_s[k];
                    ci_h[k] = pi_h[k];
                    ci_n[k] = pi_n[k];
                    ci_id[k] = pi_id[k];
                }

                // D[i][k] from M[i][k-1], D[i][k-1]
                let d_from_m = curr_m[km1] + t_md[km1];
                let d_from_d = curr_d[km1] + t_dd[km1];
                if d_from_m >= d_from_d {
                    curr_d[k] = d_from_m;
                    cd_s[k] = cm_s[km1];
                    cd_h[k] = cm_h[km1];
                    cd_n[k] = cm_n[km1];
                    cd_id[k] = cm_id[km1];
                } else {
                    curr_d[k] = d_from_d;
                    cd_s[k] = cd_s[km1];
                    cd_h[k] = cd_h[km1];
                    cd_n[k] = cd_n[km1];
                    cd_id[k] = cd_id[km1];
                }
            }

            if row_e > best_full_score {
                best_full_score = row_e;
            }
            if row_e + t_ej > xj {
                xj = row_e + t_ej;
                xj_s = row_e_s;
                xj_h = row_e_h;
                xj_n = row_e_n;
                xj_id = row_e_id;
            }

            std::mem::swap(&mut prev_m, &mut curr_m);
            std::mem::swap(&mut prev_i, &mut curr_i);
            std::mem::swap(&mut prev_d, &mut curr_d);
            std::mem::swap(&mut pm_s, &mut cm_s);
            std::mem::swap(&mut pm_h, &mut cm_h);
            std::mem::swap(&mut pm_n, &mut cm_n);
            std::mem::swap(&mut pm_id, &mut cm_id);
            std::mem::swap(&mut pi_s, &mut ci_s);
            std::mem::swap(&mut pi_h, &mut ci_h);
            std::mem::swap(&mut pi_n, &mut ci_n);
            std::mem::swap(&mut pi_id, &mut ci_id);
            std::mem::swap(&mut pd_s, &mut cd_s);
            std::mem::swap(&mut pd_h, &mut cd_h);
            std::mem::swap(&mut pd_n, &mut cd_n);
            std::mem::swap(&mut pd_id, &mut cd_id);
        }

        if best_full_score <= NEG_INF * 0.5 {
            return ViterbiAlignment::default();
        }

        // Convert nats to HMMER3 local bitscore (`E->C` costs ln(0.5); length correction vs null1)
        let lf = l as f32;
        let len_corr = (3.0 / (lf + 3.0)).ln() + lf * (lf / (lf + 3.0)).ln()
            - (1.0 / (lf + 1.0)).ln()
            - lf * (lf / (lf + 1.0)).ln();
        let bitscore = (best_full_score - LN2 + len_corr) * INV_LN2;

        // Composition bias correction (lightweight null2 safeguard against low-complexity bias)
        let bias = estimate_composition_bias(seq);
        let adj_bits = (bitscore - bias).max(0.0);

        let aligned_len = (best_matches as usize).min(self.length);
        let identity = if best_matches > 0 {
            best_idents as f32 / best_matches as f32
        } else {
            0.0
        };

        ViterbiAlignment {
            bitscore: adj_bits,
            hmm_from: best_hmm_from,
            hmm_to: best_hmm_to,
            seq_from: best_seq_from,
            seq_to: best_seq_to,
            aligned_len,
            identity,
        }
    }
}

#[inline]
fn log_add(a: f32, b: f32) -> f32 {
    if a <= NEG_INF * 0.5 {
        return b;
    }
    if b <= NEG_INF * 0.5 {
        return a;
    }
    let (hi, lo) = if a >= b { (a, b) } else { (b, a) };
    let diff = lo - hi;
    if diff < -20.0 {
        hi
    } else {
        hi + diff.exp().ln_1p()
    }
}

/// Estimates composition bias penalty (in bits) for strongly biased / homopolymer sequences.
fn estimate_composition_bias(seq: &[u8]) -> f32 {
    if seq.len() < 20 {
        return 0.0;
    }
    let mut counts = [0u32; ALPH_SIZE];
    let mut total = 0u32;
    for &a in seq {
        if (a as usize) < ALPH_SIZE {
            counts[a as usize] += 1;
            total += 1;
        }
    }
    if total == 0 {
        return 0.0;
    }
    let tf = total as f32;
    let mut entropy = 0.0_f32;
    for &c in &counts {
        if c > 0 {
            let p = c as f32 / tf;
            entropy -= p * p.log2();
        }
    }
    // Typical globular protein entropy is ~4.0-4.2 bits; penalize low-complexity (< 2.8 bits)
    if entropy < 2.8 {
        (2.8 - entropy) * (tf * 0.15)
    } else {
        0.0
    }
}

/// Result of aligning one protein/ORF sequence against one marker HMM.
#[derive(Debug, Clone, Default)]
pub struct ViterbiAlignment {
    pub bitscore: f32,
    pub hmm_from: usize,
    pub hmm_to: usize,
    pub seq_from: usize,
    pub seq_to: usize,
    pub aligned_len: usize,
    pub identity: f32,
}

/// A validated marker hit on a protein or genomic locus.
#[derive(Debug, Clone)]
pub struct MarkerHit {
    pub marker_idx: usize,
    pub seq_id: String,
    pub contig_idx: Option<usize>,
    pub gene_start: usize,
    pub gene_end: usize,
    pub strand: i8,
    pub bitscore: f32,
    pub aligned_len: usize,
    pub hmm_from: usize,
    pub hmm_to: usize,
    pub identity: f32,
    pub protein_seq: Vec<u8>,
}

/// Searches a slice of protein FASTA records against a `PreparedOdb` using `threads` worker threads.
/// If `best_hmm_per_protein` is true, each protein is assigned exclusively to its highest-scoring marker.
pub fn search_proteins(
    odb: &PreparedOdb,
    proteins: &[FastaRecord],
    threads: usize,
    best_hmm_per_protein: bool,
) -> Vec<MarkerHit> {
    let n_threads = threads.max(1).min(proteins.len().max(1));
    let encoded: Vec<Vec<u8>> = proteins
        .iter()
        .map(|p| p.seq.iter().map(|&b| aa_to_idx(b)).collect())
        .collect();

    let max_m = odb.profiles.iter().map(|p| p.length).max().unwrap_or(64);
    let next_idx = AtomicUsize::new(0);
    let mut per_thread: Vec<Vec<MarkerHit>> = vec![Vec::new(); n_threads];

    std::thread::scope(|s| {
        for slot in per_thread.iter_mut() {
            let next_ref = &next_idx;
            let enc_ref = &encoded;
            s.spawn(move || {
                let mut local = Vec::new();
                let mut scratch = SearchScratch::new(max_m);
                loop {
                    let i = next_ref.fetch_add(1, Ordering::Relaxed);
                    if i >= enc_ref.len() {
                        break;
                    }
                    let seq = &enc_ref[i];
                    if seq.len() < 25 {
                        continue;
                    }
                    let mut best_for_prot: Option<MarkerHit> = None;
                    for prof in &odb.profiles {
                        let msv = prof.msv_score(seq, &mut scratch);
                        if msv < prof.msv_min_bits {
                            continue;
                        }
                        let fwd_bits = prof.forward_score_fast(seq, &mut scratch);
                        if fwd_bits < prof.score_cutoff {
                            continue;
                        }
                        let ali = prof.viterbi_align(seq);
                        let hit = MarkerHit {
                            marker_idx: prof.index,
                            seq_id: proteins[i].id.clone(),
                            contig_idx: None,
                            gene_start: ali.seq_from,
                            gene_end: ali.seq_to,
                            strand: 1,
                            bitscore: fwd_bits,
                            aligned_len: ali.aligned_len,
                            hmm_from: ali.hmm_from,
                            hmm_to: ali.hmm_to,
                            identity: ali.identity,
                            protein_seq: proteins[i].seq.clone(),
                        };
                        if best_hmm_per_protein {
                            let replace = match &best_for_prot {
                                None => true,
                                Some(prev) => {
                                    hit.bitscore > prev.bitscore
                                        || (hit.bitscore == prev.bitscore
                                            && hit.marker_idx < prev.marker_idx)
                                }
                            };
                            if replace {
                                best_for_prot = Some(hit);
                            }
                        } else {
                            local.push(hit);
                        }
                    }
                    if let Some(h) = best_for_prot {
                        local.push(h);
                    }
                }
                *slot = local;
            });
        }
    });

    let mut all: Vec<MarkerHit> = per_thread.into_iter().flatten().collect();
    // Deterministic ordering independent of thread count
    all.sort_by(|a, b| {
        a.marker_idx
            .cmp(&b.marker_idx)
            .then_with(|| b.bitscore.total_cmp(&a.bitscore))
            .then_with(|| a.seq_id.cmp(&b.seq_id))
            .then_with(|| a.gene_start.cmp(&b.gene_start))
    });
    all
}

/// Candidate single-exon HMM hit on a genomic contig prior to multi-exon splice chaining.
#[derive(Debug, Clone)]
struct ExonCandidate {
    start_bp: usize,
    end_bp: usize,
    hmm_from: usize,
    hmm_to: usize,
    bitscore: f32,
    aligned_len: usize,
    identity: f32,
    aa_idx: Vec<u8>,
    aa_ascii: Vec<u8>,
}

/// Searches unannotated eukaryotic genomic contigs directly in `genome` mode using 6-frame
/// exon-seed homology discovery + collinear multi-exon DP splice chaining with canonical
/// `GT-AG`/`GC-AG` junction refinement.
pub fn search_genome_spliced(
    odb: &PreparedOdb,
    contigs: &[FastaRecord],
    threads: usize,
) -> Vec<MarkerHit> {
    if contigs.is_empty() {
        return Vec::new();
    }

    // 1. Extract all 6-frame stop-to-stop ORFs (`>= 30 aa`) across contigs in parallel
    let max_m = odb.profiles.iter().map(|p| p.length).max().unwrap_or(64);
    let n_threads = threads.max(1).min(contigs.len());
    let next_c = AtomicUsize::new(0);
    let mut thread_hits: Vec<Vec<MarkerHit>> = vec![Vec::new(); n_threads];

    std::thread::scope(|s| {
        for slot in thread_hits.iter_mut() {
            let next_ref = &next_c;
            s.spawn(move || {
                let mut local_hits = Vec::new();
                let mut orfs: Vec<TranslatedOrf> = Vec::new();
                let mut scratch = SearchScratch::new(max_m);
                loop {
                    let ci = next_ref.fetch_add(1, Ordering::Relaxed);
                    if ci >= contigs.len() {
                        break;
                    }
                    orfs.clear();
                    extract_six_frame_orfs(ci, &contigs[ci].seq, 30, &mut orfs);
                    if orfs.is_empty() {
                        continue;
                    }

                    // Discover exon candidates for each marker on this contig
                    let mut exons_by_marker: HashMap<(usize, i8), Vec<ExonCandidate>> =
                        HashMap::new();

                    for orf in &orfs {
                        for prof in &odb.profiles {
                            let msv = prof.msv_score(&orf.aa_idx, &mut scratch);
                            let exon_msv_floor = (prof.score_cutoff * 0.20).clamp(15.0, 32.0);
                            if msv < exon_msv_floor {
                                continue;
                            }
                            let exon_vit_floor = (prof.score_cutoff * 0.22).clamp(18.0, 50.0);
                            let fast_bits = prof.viterbi_score_fast(&orf.aa_idx, &mut scratch);
                            if fast_bits < exon_vit_floor {
                                continue;
                            }
                            let ali = prof.viterbi_align(&orf.aa_idx);
                            if ali.bitscore < exon_vit_floor || ali.aligned_len < 18 {
                                continue;
                            }
                            // Trim ORF coordinates to aligned segment (plus modest exon flank)
                            let aa_s = ali.seq_from.saturating_sub(1);
                            let aa_e = ali.seq_to.min(orf.aa_idx.len());
                            if aa_e <= aa_s {
                                continue;
                            }
                            let (bp_s, bp_e) = if orf.strand == 1 {
                                (orf.start_bp + aa_s * 3, (orf.start_bp + aa_e * 3).min(orf.end_bp))
                            } else {
                                (
                                    orf.end_bp.saturating_sub(aa_e * 3).max(orf.start_bp),
                                    orf.end_bp.saturating_sub(aa_s * 3),
                                )
                            };

                            exons_by_marker
                                .entry((prof.index, orf.strand))
                                .or_default()
                                .push(ExonCandidate {
                                    start_bp: bp_s,
                                    end_bp: bp_e,
                                    hmm_from: ali.hmm_from,
                                    hmm_to: ali.hmm_to,
                                    bitscore: ali.bitscore,
                                    aligned_len: ali.aligned_len,
                                    identity: ali.identity,
                                    aa_idx: orf.aa_idx[aa_s..aa_e].to_vec(),
                                    aa_ascii: orf.aa_ascii[aa_s..aa_e].to_vec(),
                                });
                        }
                    }

                    // Chain collinear exons per (marker, strand) and refine GT-AG / GC-AG junctions
                    let mut contig_candidates: Vec<MarkerHit> = Vec::new();
                    for ((m_idx, strand), mut exons) in exons_by_marker {
                        let prof = &odb.profiles[m_idx];
                        let chained = chain_and_stitch_exons(
                            prof,
                            &contigs[ci],
                            ci,
                            strand,
                            &mut exons,
                            &mut scratch,
                        );
                        contig_candidates.extend(chained);
                    }

                    // Resolve overlapping genomic loci on the same contig: assign best-scoring marker
                    resolve_overlapping_loci(&mut contig_candidates);
                    local_hits.extend(contig_candidates);
                }
                *slot = local_hits;
            });
        }
    });

    let mut all: Vec<MarkerHit> = thread_hits.into_iter().flatten().collect();
    all.sort_by(|a, b| {
        a.marker_idx
            .cmp(&b.marker_idx)
            .then_with(|| b.bitscore.total_cmp(&a.bitscore))
            .then_with(|| a.seq_id.cmp(&b.seq_id))
            .then_with(|| a.gene_start.cmp(&b.gene_start))
    });
    all
}

/// Chains collinear exon hits on one `(contig, strand, marker)` into spliced multi-exon gene models,
/// refining splice junctions to canonical `GT-AG`/`GC-AG` boundaries where available.
fn chain_and_stitch_exons(
    prof: &PreparedProfile,
    contig: &FastaRecord,
    contig_idx: usize,
    strand: i8,
    exons: &mut [ExonCandidate],
    scratch: &mut SearchScratch,
) -> Vec<MarkerHit> {
    if exons.is_empty() {
        return Vec::new();
    }
    // Sort in transcription order (ascending genomic coord on + strand, descending on - strand)
    if strand == 1 {
        exons.sort_by_key(|e| (e.start_bp, e.hmm_from));
    } else {
        exons.sort_by(|a, b| b.end_bp.cmp(&a.end_bp).then_with(|| a.hmm_from.cmp(&b.hmm_from)));
    }

    let n = exons.len();
    let mut used = vec![false; n];
    let mut results = Vec::new();

    // Iteratively extract highest-scoring collinear exon chains (supports tandem copies on one contig)
    loop {
        let mut dp = vec![0.0_f32; n];
        let mut prev = vec![None::<usize>; n];
        let mut best_end = None;
        let mut best_val = 0.0_f32;

        for i in 0..n {
            if used[i] {
                continue;
            }
            dp[i] = exons[i].bitscore;
            for j in 0..i {
                if used[j] {
                    continue;
                }
                // Check genomic intron distance (20 bp .. 8000 bp) and collinear HMM order
                let intron_gap: isize = if strand == 1 {
                    exons[i].start_bp as isize - exons[j].end_bp as isize
                } else {
                    exons[j].start_bp as isize - exons[i].end_bp as isize
                };
                if !(-30..=8000).contains(&intron_gap) {
                    continue;
                }
                // Collinear in HMM coordinates (allow small <= 25 aa overlap across splice site)
                if exons[i].hmm_from + 25 < exons[j].hmm_to {
                    continue;
                }
                if exons[i].hmm_to <= exons[j].hmm_to {
                    continue;
                }
                let hmm_overlap = exons[j].hmm_to.saturating_sub(exons[i].hmm_from) as f32;
                let cand = dp[j] + exons[i].bitscore - hmm_overlap * 0.5;
                if cand > dp[i] {
                    dp[i] = cand;
                    prev[i] = Some(j);
                }
            }
            if dp[i] > best_val {
                best_val = dp[i];
                best_end = Some(i);
            }
        }

        let Some(end_idx) = best_end else {
            break;
        };
        if best_val < prof.score_cutoff * 0.75 {
            break;
        }

        // Backtrack chain
        let mut chain = Vec::new();
        let mut cur = Some(end_idx);
        while let Some(idx) = cur {
            used[idx] = true;
            chain.push(idx);
            cur = prev[idx];
        }
        chain.reverse();

        if chain.len() == 1 {
            let ex = &exons[chain[0]];
            let fwd_bits = prof.forward_score_fast(&ex.aa_idx, scratch);
            if fwd_bits >= prof.score_cutoff {
                results.push(MarkerHit {
                    marker_idx: prof.index,
                    seq_id: contig.id.clone(),
                    contig_idx: Some(contig_idx),
                    gene_start: ex.start_bp + 1,
                    gene_end: ex.end_bp,
                    strand,
                    bitscore: fwd_bits,
                    aligned_len: ex.aligned_len,
                    hmm_from: ex.hmm_from,
                    hmm_to: ex.hmm_to,
                    identity: ex.identity,
                    protein_seq: ex.aa_ascii.clone(),
                });
            }
        } else {
            // Stitch multi-exon protein with canonical GT-AG / GC-AG junction trimming where possible
            let (stitched_idx, stitched_asc, g_start, g_end) =
                stitch_chain_protein(&contig.seq, strand, exons, &chain);
            let fwd_bits = prof.forward_score_fast(&stitched_idx, scratch);
            if fwd_bits >= prof.score_cutoff {
                let ali = prof.viterbi_align(&stitched_idx);
                results.push(MarkerHit {
                    marker_idx: prof.index,
                    seq_id: contig.id.clone(),
                    contig_idx: Some(contig_idx),
                    gene_start: g_start + 1,
                    gene_end: g_end,
                    strand,
                    bitscore: fwd_bits,
                    aligned_len: ali.aligned_len,
                    hmm_from: ali.hmm_from,
                    hmm_to: ali.hmm_to,
                    identity: ali.identity,
                    protein_seq: stitched_asc,
                });
            }
        }
    }

    results
}

/// Stitches chained exons into a spliced protein, searching +/- 18 bp around internal exon
/// boundaries for canonical `GT-AG` / `GC-AG` intron motifs to keep the reading frame clean.
fn stitch_chain_protein(
    dna: &[u8],
    strand: i8,
    exons: &[ExonCandidate],
    chain: &[usize],
) -> (Vec<u8>, Vec<u8>, usize, usize) {
    let mut g_start = usize::MAX;
    let mut g_end = 0usize;
    for &idx in chain {
        g_start = g_start.min(exons[idx].start_bp);
        g_end = g_end.max(exons[idx].end_bp);
    }

    // Attempt canonical splice-boundary CDS assembly on the strand-oriented slice
    let sub = &dna[g_start..g_end.min(dna.len())];
    let oriented = if strand == 1 { sub.to_vec() } else { revcomp(sub) };
    let total_len = oriented.len();

    let mut rel_exons: Vec<(usize, usize)> = chain
        .iter()
        .map(|&idx| {
            let e = &exons[idx];
            if strand == 1 {
                (e.start_bp - g_start, e.end_bp - g_start)
            } else {
                (g_end - e.end_bp, g_end - e.start_bp)
            }
        })
        .collect();

    // Refine internal junctions toward canonical GT..AG or GC..AG while preserving codon phase
    for k in 0..rel_exons.len().saturating_sub(1) {
        let (s1, e1) = rel_exons[k];
        let (s2, e2) = rel_exons[k + 1];
        if s2 > e1 + 20 && e2 <= total_len {
            if let Some((best_d, best_a)) = find_canonical_intron(&oriented, s1, e1, s2, e2) {
                rel_exons[k].1 = best_d;
                rel_exons[k + 1].0 = best_a;
            }
        }
    }

    let mut cds = Vec::new();
    for &(s, e) in &rel_exons {
        if e > s && e <= oriented.len() {
            cds.extend_from_slice(&oriented[s..e]);
        }
    }
    let (cand_idx, cand_asc) = translate_dna_frame0(&cds);

    // Fallback to direct exon amino acid concatenation if frameshift introduced a premature stop
    let direct_len: usize = chain.iter().map(|&idx| exons[idx].aa_idx.len()).sum();
    if cand_idx.len() * 10 >= direct_len * 8 {
        (cand_idx, cand_asc, g_start, g_end)
    } else {
        let mut idx_cat = Vec::with_capacity(direct_len);
        let mut asc_cat = Vec::with_capacity(direct_len);
        for (pos, &c_i) in chain.iter().enumerate() {
            let ex = &exons[c_i];
            let skip = if pos > 0 {
                let prev_ex = &exons[chain[pos - 1]];
                prev_ex
                    .hmm_to
                    .saturating_sub(ex.hmm_from)
                    .min(ex.aa_idx.len().saturating_sub(5))
            } else {
                0
            };
            idx_cat.extend_from_slice(&ex.aa_idx[skip..]);
            asc_cat.extend_from_slice(&ex.aa_ascii[skip..]);
        }
        (idx_cat, asc_cat, g_start, g_end)
    }
}

/// Scans within +/- 18 bp of `(e1, s2)` for a canonical `GT..AG` (or `GC..AG`) intron whose
/// total spliced CDS phase stays in-frame (`(d - s1) + (e2 - a) ≡ 0 mod 3`).
fn find_canonical_intron(
    seq: &[u8],
    s1: usize,
    e1: usize,
    s2: usize,
    e2: usize,
) -> Option<(usize, usize)> {
    let d_lo = e1.saturating_sub(18).max(s1 + 9);
    let d_hi = (e1 + 18).min(s2.saturating_sub(20));
    let a_lo = s2.saturating_sub(18).max(e1 + 20);
    let a_hi = (s2 + 18).min(e2.saturating_sub(9));
    if d_lo >= d_hi || a_lo >= a_hi || a_hi + 2 > seq.len() {
        return None;
    }

    let mut best: Option<(i32, usize, usize)> = None;
    for d in d_lo..=d_hi {
        if d + 2 > seq.len() {
            continue;
        }
        let is_gt = seq[d] == b'G' && seq[d + 1] == b'T';
        let is_gc = seq[d] == b'G' && seq[d + 1] == b'C';
        if !is_gt && !is_gc {
            continue;
        }
        for a in a_lo..=a_hi {
            if a < d + 20 || a < 2 {
                continue;
            }
            if seq[a - 2] != b'A' || seq[a - 1] != b'G' {
                continue;
            }
            if ((d - s1) + (e2 - a)) % 3 != 0 {
                continue;
            }
            let dist = (d as i32 - e1 as i32).abs() + (a as i32 - s2 as i32).abs();
            let bonus = if is_gt { 0 } else { 8 };
            let cost = dist + bonus;
            if best.map_or(true, |b| cost < b.0) {
                best = Some((cost, d, a));
            }
        }
    }
    best.map(|(_, d, a)| (d, a))
}

/// Resolves overlapping hits on the same contig (and strand) by retaining the highest-scoring marker.
fn resolve_overlapping_loci(hits: &mut Vec<MarkerHit>) {
    hits.sort_by(|a, b| {
        b.bitscore
            .total_cmp(&a.bitscore)
            .then_with(|| a.marker_idx.cmp(&b.marker_idx))
            .then_with(|| a.gene_start.cmp(&b.gene_start))
    });
    let mut kept: Vec<MarkerHit> = Vec::with_capacity(hits.len());
    for h in hits.drain(..) {
        let overlaps = kept.iter().any(|k| {
            if k.contig_idx != h.contig_idx || k.strand != h.strand {
                return false;
            }
            let ov_s = k.gene_start.max(h.gene_start);
            let ov_e = k.gene_end.min(h.gene_end);
            if ov_e <= ov_s {
                return false;
            }
            let ov = ov_e - ov_s;
            let min_len = (k.gene_end - k.gene_start).min(h.gene_end - h.gene_start).max(1);
            ov * 2 >= min_len
        });
        if !overlaps {
            kept.push(h);
        }
    }
    *hits = kept;
}

/// Invokes external `metaeuk-rs` on a genome FASTA, reads its predicted proteins, attaches host
/// contig indices, and searches them against the `PreparedOdb`.
pub fn search_genome_via_metaeuk(
    metaeuk_bin: &Path,
    genome_path: &Path,
    contigs: &[FastaRecord],
    odb: &PreparedOdb,
    threads: usize,
) -> Result<Vec<MarkerHit>, String> {
    let tmp_dir = std::env::temp_dir().join(format!(
        "busco_euk_metaeuk_{}_{}",
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .map(|d| d.as_nanos())
            .unwrap_or(0)
    ));
    std::fs::create_dir_all(&tmp_dir)
        .map_err(|e| format!("Failed to create temp dir for metaeuk-rs: {}", e))?;
    let prefix = tmp_dir.join("pred");

    let status = Command::new(metaeuk_bin)
        .arg("predict")
        .arg("-i")
        .arg(genome_path)
        .arg("-o")
        .arg(&prefix)
        .arg("--mode")
        .arg("abinitio")
        .arg("-t")
        .arg(threads.max(1).to_string())
        .stdout(std::process::Stdio::null())
        .stderr(std::process::Stdio::null())
        .status()
        .map_err(|e| format!("Failed to run metaeuk-rs ({}): {}", metaeuk_bin.display(), e))?;

    if !status.success() {
        let _ = std::fs::remove_dir_all(&tmp_dir);
        return Err(format!("metaeuk-rs exited with status {}", status));
    }

    let prot_path = tmp_dir.join("pred_proteins.fas");
    let prots = read_fasta(&prot_path)
        .map_err(|e| format!("Failed to read metaeuk-rs output {}: {}", prot_path.display(), e))?;
    let _ = std::fs::remove_dir_all(&tmp_dir);

    // Map contig ID -> contig index (metaeuk-rs headers encode contig ID before `|` or `_g`)
    let contig_map: HashMap<&str, usize> = contigs
        .iter()
        .enumerate()
        .map(|(i, c)| (c.id.as_str(), i))
        .collect();

    let mut hits = search_proteins(odb, &prots, threads, true);
    for h in &mut hits {
        let cid = extract_contig_from_metaeuk_id(&h.seq_id);
        if let Some(&idx) = contig_map.get(cid) {
            h.contig_idx = Some(idx);
        }
    }
    Ok(hits)
}

fn extract_contig_from_metaeuk_id(id: &str) -> &str {
    // metaeuk-rs formats headers like `<target>|<contig>|+|<start>|<end>` or `<contig>_g1`
    let parts: Vec<&str> = id.split('|').collect();
    if parts.len() >= 2 {
        return parts[1];
    }
    if let Some((left, _)) = id.rsplit_once("_g") {
        return left;
    }
    id
}

/// Banded Gotoh semi-global / global BLOSUM62 pairwise amino acid identity (`0.0..=1.0`)
/// between two marker protein copies for diploid-vs-chimera discrimination (`--ploidy-check`).
pub fn pairwise_aa_identity(seq_a: &[u8], seq_b: &[u8]) -> f64 {
    if seq_a.is_empty() || seq_b.is_empty() {
        return 0.0;
    }
    // Keep shorter sequence as `a` to bound DP work
    let (a_raw, b_raw) = if seq_a.len() <= seq_b.len() {
        (seq_a, seq_b)
    } else {
        (seq_b, seq_a)
    };
    let n = a_raw.len();
    let m = b_raw.len();

    // Fast path for identical sequences
    if n == m && a_raw == b_raw {
        return 1.0;
    }

    let a: Vec<u8> = a_raw.iter().map(|&c| aa_to_idx(c)).collect();
    let b: Vec<u8> = b_raw.iter().map(|&c| aa_to_idx(c)).collect();

    // Band half-width accommodates length difference + indels up to 64 aa
    let len_diff = m - n;
    let band = (len_diff + 64).min(m);
    let neg = -1_000_000_i32;
    let gap_open = -11_i32;
    let gap_ext = -1_i32;

    // Banded affine-gap Gotoh over `j in [i.saturating_sub(band) ..= (i + band).min(m)]`
    // Store match/identical counts alongside DP score to avoid full matrix traceback allocation
    let w = 2 * band + 3;
    let mut prev_h = vec![neg; w];
    let mut prev_e = vec![neg; w];
    let mut prev_id = vec![0u32; w];
    let mut prev_len = vec![0u32; w];

    let mut curr_h = vec![neg; w];
    let mut curr_e = vec![neg; w];
    let mut curr_id = vec![0u32; w];
    let mut curr_len = vec![0u32; w];

    // Free leading gap in longer sequence (semi-global)
    for j in 0..=band.min(m) {
        let slot = j + band - 0;
        prev_h[slot] = 0;
        prev_id[slot] = 0;
        prev_len[slot] = 0;
    }

    let mut best_score = neg;
    let mut best_id = 0u32;
    let mut best_len = 1u32;

    for i in 1..=n {
        let j_lo = i.saturating_sub(band).max(1);
        let j_hi = (i + band).min(m);

        curr_h.fill(neg);
        curr_e.fill(neg);
        curr_id.fill(0);
        curr_len.fill(0);

        // Initialize column `j = 0` when inside band
        if i <= band {
            let s0 = band - i;
            curr_h[s0] = gap_open + gap_ext * (i as i32 - 1);
            curr_len[s0] = i as u32;
        }

        let mut f_sc = neg;
        let mut f_id = 0u32;
        let mut f_len = 0u32;

        let ai = a[i - 1] as usize;
        for j in j_lo..=j_hi {
            let slot = j + band - i;
            let bj = b[j - 1] as usize;
            let sub = if ai < ALPH_SIZE && bj < ALPH_SIZE {
                BLOSUM62[ai][bj] as i32
            } else {
                0
            };
            let is_match = if ai < ALPH_SIZE && ai == bj { 1u32 } else { 0u32 };

            // Diagonal `(i-1, j-1)` has the same band slot index `slot`
            let diag_h = prev_h[slot] + sub;
            let diag_id = prev_id[slot] + is_match;
            let diag_len = prev_len[slot] + 1;

            // Vertical gap `E(i, j)` from `(i-1, j)` which is at `slot + 1` in `prev`
            let up_slot = slot + 1;
            let (e_sc, e_id, e_len) = if up_slot < w {
                let open = prev_h[up_slot] + gap_open;
                let ext = prev_e[up_slot] + gap_ext;
                if open >= ext {
                    (open, prev_id[up_slot], prev_len[up_slot] + 1)
                } else {
                    (ext, prev_id[up_slot], prev_len[up_slot] + 1)
                }
            } else {
                (neg, 0, 0)
            };
            curr_e[slot] = e_sc;

            // Horizontal gap `F(i, j)` from `(i, j-1)` which is at `slot - 1` in `curr`
            if slot > 0 {
                let open = curr_h[slot - 1] + gap_open;
                let ext = f_sc + gap_ext;
                if open >= ext {
                    f_sc = open;
                    f_id = curr_id[slot - 1];
                    f_len = curr_len[slot - 1] + 1;
                } else {
                    f_sc = ext;
                    f_len += 1;
                }
            } else {
                f_sc = neg;
            }

            let mut best_c = diag_h;
            let mut best_cid = diag_id;
            let mut best_clen = diag_len;
            if e_sc > best_c {
                best_c = e_sc;
                best_cid = e_id;
                best_clen = e_len;
            }
            if f_sc > best_c {
                best_c = f_sc;
                best_cid = f_id;
                best_clen = f_len;
            }

            curr_h[slot] = best_c;
            curr_id[slot] = best_cid;
            curr_len[slot] = best_clen;

            // Semi-global: free trailing gap on final row `i == n`
            if i == n && best_c > best_score {
                best_score = best_c;
                best_id = best_cid;
                best_len = best_clen.max(1);
            }
        }

        std::mem::swap(&mut prev_h, &mut curr_h);
        std::mem::swap(&mut prev_e, &mut curr_e);
        std::mem::swap(&mut prev_id, &mut curr_id);
        std::mem::swap(&mut prev_len, &mut curr_len);
    }

    if best_score <= neg / 2 {
        return 0.0;
    }
    (best_id as f64 / best_len as f64).clamp(0.0, 1.0)
}
