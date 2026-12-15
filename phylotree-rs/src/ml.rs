//! Fast maximum-likelihood (WAG + CAT-20 per-site rate heterogeneity) NNI topology
//! and branch-length refinement for protein phylogenetic trees.

use crate::msa::{Alignment, WagModel};
use crate::tree::Tree;
use std::collections::HashMap;
use std::thread;

const MIN_BLEN: f64 = 1e-5;
const MAX_BLEN: f64 = 5.0;
const N_STATES: usize = 20;
const N_CAT_BINS: usize = 20;

/// Summary statistics from ML NNI + branch-length refinement.
#[derive(Clone, Debug, Default)]
pub struct MlStats {
    pub initial_ll: f64,
    pub final_ll: f64,
    pub nni_swaps: usize,
    pub gamma_alpha: f64,
    pub rounds: usize,
}

/// Precomputed f32/f64 WAG eigensystem tables for fast conditional likelihood evaluation.
struct WagTables {
    pi: [f64; N_STATES],
    eigvals: [f64; N_STATES],
    /// `u_row[i][k] = sqrt_pi[i] * eigvecs[i][k]` for eigenspace projection.
    u_row: [[f32; N_STATES]; N_STATES],
    /// `v_mode[k][i] = inv_sqrt_pi[i] * eigvecs[i][k]` for vectorized transition-matrix build.
    v_mode: [[f32; N_STATES]; N_STATES],
    /// `u_mode[k][j] = sqrt_pi[j] * eigvecs[j][k]` for vectorized transition-matrix build.
    u_mode: [[f32; N_STATES]; N_STATES],
    /// Eigenspace projection of an all-ones (gap/ambiguous) vector.
    u_gap: [f32; N_STATES],
}

impl WagTables {
    fn new(wag: &WagModel) -> Self {
        let mut u_row = [[0.0f32; N_STATES]; N_STATES];
        let mut v_mode = [[0.0f32; N_STATES]; N_STATES];
        let mut u_mode = [[0.0f32; N_STATES]; N_STATES];
        let mut u_gap = [0.0f32; N_STATES];
        for i in 0..N_STATES {
            for k in 0..N_STATES {
                let u_ik = (wag.sqrt_pi[i] * wag.eigvecs[i][k]) as f32;
                let v_ik = (wag.inv_sqrt_pi[i] * wag.eigvecs[i][k]) as f32;
                u_row[i][k] = u_ik;
                u_mode[k][i] = u_ik;
                v_mode[k][i] = v_ik;
                u_gap[k] += u_ik;
            }
        }
        Self {
            pi: wag.pi,
            eigvals: wag.eigvals,
            u_row,
            v_mode,
            u_mode,
            u_gap,
        }
    }

    /// Computes column-major transition matrix `p_col[j][i] = P_{i, j}(t)` for branch length `t`.
    #[inline]
    fn transition_cols(&self, t: f64) -> [[f32; N_STATES]; N_STATES] {
        let mut ex = [0.0f32; N_STATES];
        for k in 0..N_STATES {
            ex[k] = (self.eigvals[k] * t).exp() as f32;
        }
        let mut p_col = [[0.0f32; N_STATES]; N_STATES];
        for k in 0..N_STATES {
            let ek = ex[k];
            let vk = &self.v_mode[k];
            let uk = &self.u_mode[k];
            for j in 0..N_STATES {
                let coeff = ek * uk[j];
                let dst = &mut p_col[j];
                for i in 0..N_STATES {
                    dst[i] += coeff * vk[i];
                }
            }
        }
        for j in 0..N_STATES {
            for i in 0..N_STATES {
                if p_col[j][i] < 1e-12 {
                    p_col[j][i] = 1e-12;
                }
            }
        }
        p_col
    }

    /// Computes column-major transition matrices for every active rate category.
    fn transition_cols_by_cat(&self, t: f64, rates: &[f64]) -> Vec<[[f32; N_STATES]; N_STATES]> {
        rates.iter().map(|&r| self.transition_cols(t * r)).collect()
    }
}

/// Site-pattern-compressed protein alignment, grouped by discrete rate category.
struct PatternData {
    n_taxa: usize,
    n_patterns: usize,
    /// `leaf_states[taxon][pattern]` in `0..20` or `255` for gap/ambiguous.
    leaf_states: Vec<Vec<u8>>,
    /// Multiplicities of each unique alignment column.
    weights: Vec<f64>,
    /// Rate category index per pattern (`0..cat_rates.len()`).
    cats: Vec<usize>,
    /// Contiguous `(cat, start, end)` ranges of patterns sorted by rate category.
    cat_ranges: Vec<(usize, usize, usize)>,
    /// Rate multiplier for each category (weighted mean 1.0 across all columns).
    cat_rates: Vec<f64>,
}

impl PatternData {
    fn from_alignment(aln: &Alignment) -> Self {
        let n_taxa = aln.names.len();
        let n_cols = aln.kept_columns;
        let mut map: HashMap<Vec<u8>, usize> = HashMap::with_capacity(n_cols);
        let mut pat_cols: Vec<Vec<u8>> = Vec::with_capacity(n_cols);
        let mut weights: Vec<f64> = Vec::with_capacity(n_cols);

        let mut col_buf = vec![0u8; n_taxa];
        for c in 0..n_cols {
            for t in 0..n_taxa {
                let b = aln.seqs[t][c];
                col_buf[t] = if b < N_STATES as u8 { b } else { 255 };
            }
            if let Some(&idx) = map.get(&col_buf) {
                weights[idx] += 1.0;
            } else {
                let idx = pat_cols.len();
                map.insert(col_buf.clone(), idx);
                pat_cols.push(col_buf.clone());
                weights.push(1.0);
            }
        }

        let n_patterns = pat_cols.len();
        let mut leaf_states = vec![vec![255u8; n_patterns]; n_taxa];
        for (p, col) in pat_cols.iter().enumerate() {
            for t in 0..n_taxa {
                leaf_states[t][p] = col[t];
            }
        }

        Self {
            n_taxa,
            n_patterns,
            leaf_states,
            weights,
            cats: vec![0usize; n_patterns],
            cat_ranges: vec![(0, 0, n_patterns)],
            cat_rates: vec![1.0],
        }
    }

    /// Reorders patterns so patterns sharing a rate category are contiguous in memory.
    fn assign_categories(&mut self, new_cats: &[usize], new_rates: Vec<f64>) {
        let n_cats = new_rates.len();
        let mut order: Vec<usize> = (0..self.n_patterns).collect();
        order.sort_by_key(|&p| new_cats[p]);

        let mut new_weights = Vec::with_capacity(self.n_patterns);
        let mut sorted_cats = Vec::with_capacity(self.n_patterns);
        for &p in &order {
            new_weights.push(self.weights[p]);
            sorted_cats.push(new_cats[p]);
        }

        let mut new_leaf_states = vec![vec![255u8; self.n_patterns]; self.n_taxa];
        for t in 0..self.n_taxa {
            let src = &self.leaf_states[t];
            let dst = &mut new_leaf_states[t];
            for (new_p, &old_p) in order.iter().enumerate() {
                dst[new_p] = src[old_p];
            }
        }

        let mut cat_ranges = Vec::with_capacity(n_cats);
        let mut p = 0;
        while p < self.n_patterns {
            let c = sorted_cats[p];
            let start = p;
            while p < self.n_patterns && sorted_cats[p] == c {
                p += 1;
            }
            cat_ranges.push((c, start, p));
        }

        self.leaf_states = new_leaf_states;
        self.weights = new_weights;
        self.cats = sorted_cats;
        self.cat_ranges = cat_ranges;
        self.cat_rates = new_rates;
    }
}

/// Propagates a child node (leaf or internal) across an edge of length `t` into `dst` (`P * 20` floats).
fn propagate_node(
    node: usize,
    t: f64,
    pats: &PatternData,
    wag: &WagTables,
    down: &[Vec<f32>],
    dst: &mut [f32],
) {
    let p_mats = wag.transition_cols_by_cat(t.clamp(MIN_BLEN, MAX_BLEN), &pats.cat_rates);
    if node < pats.n_taxa {
        let states = &pats.leaf_states[node];
        for &(cat, start, end) in &pats.cat_ranges {
            let p_col = &p_mats[cat];
            for p in start..end {
                let s = states[p];
                let out = &mut dst[p * N_STATES..(p + 1) * N_STATES];
                if s < N_STATES as u8 {
                    out.copy_from_slice(&p_col[s as usize]);
                } else {
                    out.fill(1.0);
                }
            }
        }
    } else {
        let src = &down[node];
        for &(cat, start, end) in &pats.cat_ranges {
            let p_col = &p_mats[cat];
            for p in start..end {
                let x = &src[p * N_STATES..(p + 1) * N_STATES];
                let mut acc = [0.0f32; N_STATES];
                for j in 0..N_STATES {
                    let xj = x[j];
                    let col = &p_col[j];
                    for i in 0..N_STATES {
                        acc[i] += xj * col[i];
                    }
                }
                dst[p * N_STATES..(p + 1) * N_STATES].copy_from_slice(&acc);
            }
        }
    }
}

/// Propagates an arbitrary conditional likelihood vector across an edge of length `t`.
fn propagate_clv(
    src: &[f32],
    t: f64,
    pats: &PatternData,
    wag: &WagTables,
    dst: &mut [f32],
) {
    let p_mats = wag.transition_cols_by_cat(t.clamp(MIN_BLEN, MAX_BLEN), &pats.cat_rates);
    for &(cat, start, end) in &pats.cat_ranges {
        let p_col = &p_mats[cat];
        for p in start..end {
            let x = &src[p * N_STATES..(p + 1) * N_STATES];
            let mut acc = [0.0f32; N_STATES];
            for j in 0..N_STATES {
                let xj = x[j];
                let col = &p_col[j];
                for i in 0..N_STATES {
                    acc[i] += xj * col[i];
                }
            }
            dst[p * N_STATES..(p + 1) * N_STATES].copy_from_slice(&acc);
        }
    }
}

/// Multiplies two conditional likelihood vectors elementwise and normalizes each site by its max,
/// returning the sum of `weight[p] * ln(max_p)` so log-likelihood comparisons stay exact.
fn combine_clv_norm(a: &[f32], b: &[f32], weights: &[f64], out: &mut [f32]) -> f64 {
    let n_pat = weights.len();
    let mut scale_ll = 0.0f64;
    for p in 0..n_pat {
        let base = p * N_STATES;
        let mut mx = 0.0f32;
        for i in 0..N_STATES {
            let v = a[base + i] * b[base + i];
            out[base + i] = v;
            if v > mx {
                mx = v;
            }
        }
        if mx > 1e-30 {
            let inv = 1.0 / mx;
            for i in 0..N_STATES {
                out[base + i] *= inv;
            }
            scale_ll += weights[p] * (mx as f64).ln();
        } else {
            // Avoid zero division; leave tiny floor.
            for i in 0..N_STATES {
                out[base + i] = 1e-30;
            }
            scale_ll += weights[p] * (-69.07755278982137);
        }
    }
    scale_ll
}

/// Multiplies two CLVs into `out` and normalizes each site by its max without tracking log-scale.
fn combine_clv_inplace(a: &[f32], b: &[f32], n_pat: usize, out: &mut [f32]) {
    for p in 0..n_pat {
        let base = p * N_STATES;
        let mut mx = 0.0f32;
        for i in 0..N_STATES {
            let v = a[base + i] * b[base + i];
            out[base + i] = v;
            if v > mx {
                mx = v;
            }
        }
        if mx > 1e-30 {
            let inv = 1.0 / mx;
            for i in 0..N_STATES {
                out[base + i] *= inv;
            }
        }
    }
}

/// Projects `left` and `right` CLVs into WAG eigenspace and fills `w_buf[p * 20 + k] = a_k * b_k`.
fn project_pair_eigenspace(
    left: &[f32],
    right: &[f32],
    n_pat: usize,
    wag: &WagTables,
    w_buf: &mut [f32],
) {
    for p in 0..n_pat {
        let base = p * N_STATES;
        let lx = &left[base..base + N_STATES];
        let rx = &right[base..base + N_STATES];
        let mut a = [0.0f32; N_STATES];
        let mut b = [0.0f32; N_STATES];
        for i in 0..N_STATES {
            let li = lx[i];
            let ri = rx[i];
            let ur = &wag.u_row[i];
            for k in 0..N_STATES {
                a[k] += li * ur[k];
                b[k] += ri * ur[k];
            }
        }
        let w = &mut w_buf[base..base + N_STATES];
        for k in 0..N_STATES {
            w[k] = a[k] * b[k];
        }
    }
}

/// Projects `left` CLV and a leaf's observed states into WAG eigenspace (`w_buf[p * 20 + k]`).
fn project_leaf_eigenspace(
    left: &[f32],
    leaf_states: &[u8],
    wag: &WagTables,
    w_buf: &mut [f32],
) {
    let n_pat = leaf_states.len();
    for p in 0..n_pat {
        let base = p * N_STATES;
        let lx = &left[base..base + N_STATES];
        let mut a = [0.0f32; N_STATES];
        for i in 0..N_STATES {
            let li = lx[i];
            let ur = &wag.u_row[i];
            for k in 0..N_STATES {
                a[k] += li * ur[k];
            }
        }
        let s = leaf_states[p];
        let b = if s < N_STATES as u8 {
            &wag.u_row[s as usize]
        } else {
            &wag.u_gap
        };
        let w = &mut w_buf[base..base + N_STATES];
        for k in 0..N_STATES {
            w[k] = a[k] * b[k];
        }
    }
}

/// Evaluates `(ll, d1, d2)` at branch length `t` from pre-projected eigenspace products `w_buf`.
#[inline]
fn eval_eig_ll_derivs(
    t: f64,
    w_buf: &[f32],
    pats: &PatternData,
    wag: &WagTables,
) -> (f64, f64, f64) {
    let n_cats = pats.cat_rates.len();
    let mut e0 = [[0.0f64; N_STATES]; N_CAT_BINS];
    let mut e1 = [[0.0f64; N_STATES]; N_CAT_BINS];
    let mut e2 = [[0.0f64; N_STATES]; N_CAT_BINS];
    for c in 0..n_cats {
        let r = pats.cat_rates[c];
        for k in 0..N_STATES {
            let lr = wag.eigvals[k] * r;
            let ex = (lr * t).exp();
            e0[c][k] = ex;
            e1[c][k] = lr * ex;
            e2[c][k] = lr * lr * ex;
        }
    }

    let mut ll = 0.0f64;
    let mut g1 = 0.0f64;
    let mut g2 = 0.0f64;
    for &(cat, start, end) in &pats.cat_ranges {
        let c0 = &e0[cat];
        let c1 = &e1[cat];
        let c2 = &e2[cat];
        for p in start..end {
            let w = &w_buf[p * N_STATES..(p + 1) * N_STATES];
            let mut s0 = 0.0f64;
            let mut s1 = 0.0f64;
            let mut s2 = 0.0f64;
            for k in 0..N_STATES {
                let wk = w[k] as f64;
                s0 += wk * c0[k];
                s1 += wk * c1[k];
                s2 += wk * c2[k];
            }
            let wp = pats.weights[p];
            if s0 > 1e-300 {
                ll += wp * s0.ln();
                let r1 = s1 / s0;
                g1 += wp * r1;
                g2 += wp * (s2 / s0 - r1 * r1);
            } else {
                ll += wp * (-690.7755278982137);
            }
        }
    }
    (ll, g1, g2)
}

/// Evaluates `ll` only at branch length `t` from pre-projected eigenspace products `w_buf`.
#[inline]
fn eval_eig_ll_only(t: f64, w_buf: &[f32], pats: &PatternData, wag: &WagTables) -> f64 {
    let n_cats = pats.cat_rates.len();
    let mut e0 = [[0.0f64; N_STATES]; N_CAT_BINS];
    for c in 0..n_cats {
        let r = pats.cat_rates[c];
        for k in 0..N_STATES {
            e0[c][k] = (wag.eigvals[k] * r * t).exp();
        }
    }
    let mut ll = 0.0f64;
    for &(cat, start, end) in &pats.cat_ranges {
        let c0 = &e0[cat];
        for p in start..end {
            let w = &w_buf[p * N_STATES..(p + 1) * N_STATES];
            let mut s0 = 0.0f64;
            for k in 0..N_STATES {
                s0 += (w[k] as f64) * c0[k];
            }
            let wp = pats.weights[p];
            if s0 > 1e-300 {
                ll += wp * s0.ln();
            } else {
                ll += wp * (-690.7755278982137);
            }
        }
    }
    ll
}

/// Safeguarded Newton-Raphson 1D branch-length optimizer in WAG eigenspace.
fn optimize_branch_eig(
    init_t: f64,
    w_buf: &[f32],
    pats: &PatternData,
    wag: &WagTables,
    max_iters: usize,
    cutoff_ll: f64,
) -> (f64, f64) {
    let mut t = init_t.clamp(MIN_BLEN, MAX_BLEN);
    let (mut best_ll, mut g1, mut g2) = eval_eig_ll_derivs(t, w_buf, pats, wag);

    // Quick check at small branch length if current t is large and derivative is strongly negative.
    if t > 0.02 && g1 < 0.0 {
        let ll_min = eval_eig_ll_only(MIN_BLEN, w_buf, pats, wag);
        if ll_min > best_ll {
            t = MIN_BLEN;
            let (ll, d1, d2) = eval_eig_ll_derivs(t, w_buf, pats, wag);
            best_ll = ll;
            g1 = d1;
            g2 = d2;
        }
    }

    for iter in 0..max_iters {
        if g1.abs() < 1e-4 {
            break;
        }
        if t <= MIN_BLEN && g1 <= 0.0 {
            break;
        }
        if t >= MAX_BLEN && g1 >= 0.0 {
            break;
        }
        // Early bailout for clearly uncompetitive alternative NNI topologies.
        if iter >= 1 && cutoff_ll.is_finite() && best_ll + 15.0 < cutoff_ll {
            let est_gain = if g2 < -1e-6 { -0.5 * g1 * g1 / g2 } else { 100.0 };
            if best_ll + est_gain + 5.0 < cutoff_ll {
                break;
            }
        }

        let raw_step = if g2 < -1e-9 {
            -g1 / g2
        } else if g1 > 0.0 {
            (0.5 * t).max(0.01)
        } else {
            -(0.5 * t).max(0.005)
        };
        let mut step = raw_step.clamp(-0.5 * t.max(0.05), 2.0 * t.max(0.05));
        let mut accepted = false;
        for _ in 0..5 {
            let cand_t = (t + step).clamp(MIN_BLEN, MAX_BLEN);
            if (cand_t - t).abs() < 1e-7 {
                break;
            }
            let cand_ll = eval_eig_ll_only(cand_t, w_buf, pats, wag);
            if cand_ll > best_ll {
                t = cand_t;
                let (ll, d1, d2) = eval_eig_ll_derivs(t, w_buf, pats, wag);
                best_ll = ll;
                g1 = d1;
                g2 = d2;
                accepted = true;
                break;
            }
            step *= 0.5;
        }
        if !accepted || step.abs() < 1e-5 {
            break;
        }
    }
    (best_ll, t)
}

/// Evaluates exact per-pattern log-likelihoods on the current tree at a single scalar rate `rate`.
fn site_log_likelihoods_at_rate(
    tree: &Tree,
    orient_root: usize,
    pats: &PatternData,
    wag: &WagTables,
    rate: f64,
) -> Vec<f64> {
    let m = tree.nodes.len();
    let n = pats.n_taxa;
    let n_pat = pats.n_patterns;

    // Build postorder traversal rooted at orient_root.
    let mut parent = vec![usize::MAX; m];
    let mut order = Vec::with_capacity(m);
    let mut stack = vec![orient_root];
    while let Some(u) = stack.pop() {
        order.push(u);
        for e in &tree.nodes[u].neighbors {
            if e.to != parent[u] {
                parent[e.to] = u;
                stack.push(e.to);
            }
        }
    }

    let mut down: Vec<Vec<f32>> = (0..m)
        .map(|u| {
            if u < n {
                Vec::new()
            } else {
                vec![0.0f32; n_pat * N_STATES]
            }
        })
        .collect();
    let mut log_scale: Vec<Vec<f64>> = (0..m)
        .map(|u| {
            if u < n {
                Vec::new()
            } else {
                vec![0.0f64; n_pat]
            }
        })
        .collect();

    let mut prop_buf = vec![0.0f32; n_pat * N_STATES];

    for &u in order.iter().rev() {
        if u < n {
            continue;
        }
        let mut first = true;
        for e in &tree.nodes[u].neighbors {
            let c = e.to;
            if c == parent[u] {
                continue;
            }
            let p_col = wag.transition_cols(e.len.clamp(MIN_BLEN, MAX_BLEN) * rate);
            if c < n {
                let states = &pats.leaf_states[c];
                for p in 0..n_pat {
                    let s = states[p];
                    let out = &mut prop_buf[p * N_STATES..(p + 1) * N_STATES];
                    if s < N_STATES as u8 {
                        out.copy_from_slice(&p_col[s as usize]);
                    } else {
                        out.fill(1.0);
                    }
                }
            } else {
                let src = &down[c];
                for p in 0..n_pat {
                    let x = &src[p * N_STATES..(p + 1) * N_STATES];
                    let mut acc = [0.0f32; N_STATES];
                    for j in 0..N_STATES {
                        let xj = x[j];
                        let col = &p_col[j];
                        for i in 0..N_STATES {
                            acc[i] += xj * col[i];
                        }
                    }
                    prop_buf[p * N_STATES..(p + 1) * N_STATES].copy_from_slice(&acc);
                }
                for p in 0..n_pat {
                    log_scale[u][p] += log_scale[c][p];
                }
            }

            if first {
                down[u].copy_from_slice(&prop_buf);
                first = false;
            } else {
                let du = &mut down[u];
                for p in 0..n_pat {
                    let base = p * N_STATES;
                    let mut mx = 0.0f32;
                    for i in 0..N_STATES {
                        let v = du[base + i] * prop_buf[base + i];
                        du[base + i] = v;
                        if v > mx {
                            mx = v;
                        }
                    }
                    if mx > 1e-30 {
                        let inv = 1.0 / mx;
                        for i in 0..N_STATES {
                            du[base + i] *= inv;
                        }
                        log_scale[u][p] += (mx as f64).ln();
                    }
                }
            }
        }
    }

    let mut site_ll = vec![0.0f64; n_pat];
    let root_clv = &down[orient_root];
    let root_sc = &log_scale[orient_root];
    for p in 0..n_pat {
        let base = p * N_STATES;
        let mut s = 0.0f64;
        for i in 0..N_STATES {
            s += wag.pi[i] * (root_clv[base + i] as f64);
        }
        site_ll[p] = s.max(1e-300).ln() + root_sc[p];
    }
    site_ll
}

/// Evaluates total tree log-likelihood under the current per-pattern `cat_rates`.
fn total_tree_ll(tree: &Tree, orient_root: usize, pats: &PatternData, wag: &WagTables) -> f64 {
    let m = tree.nodes.len();
    let n = pats.n_taxa;
    let n_pat = pats.n_patterns;

    let mut parent = vec![usize::MAX; m];
    let mut order = Vec::with_capacity(m);
    let mut stack = vec![orient_root];
    while let Some(u) = stack.pop() {
        order.push(u);
        for e in &tree.nodes[u].neighbors {
            if e.to != parent[u] {
                parent[e.to] = u;
                stack.push(e.to);
            }
        }
    }

    let mut down: Vec<Vec<f32>> = (0..m)
        .map(|u| {
            if u < n {
                Vec::new()
            } else {
                vec![0.0f32; n_pat * N_STATES]
            }
        })
        .collect();
    let mut log_scale: Vec<Vec<f64>> = (0..m)
        .map(|u| {
            if u < n {
                Vec::new()
            } else {
                vec![0.0f64; n_pat]
            }
        })
        .collect();
    let mut prop_buf = vec![0.0f32; n_pat * N_STATES];

    for &u in order.iter().rev() {
        if u < n {
            continue;
        }
        let mut first = true;
        for e in &tree.nodes[u].neighbors {
            let c = e.to;
            if c == parent[u] {
                continue;
            }
            propagate_node(c, e.len, pats, wag, &down, &mut prop_buf);
            if c >= n {
                for p in 0..n_pat {
                    log_scale[u][p] += log_scale[c][p];
                }
            }
            if first {
                down[u].copy_from_slice(&prop_buf);
                first = false;
            } else {
                let du = &mut down[u];
                for p in 0..n_pat {
                    let base = p * N_STATES;
                    let mut mx = 0.0f32;
                    for i in 0..N_STATES {
                        let v = du[base + i] * prop_buf[base + i];
                        du[base + i] = v;
                        if v > mx {
                            mx = v;
                        }
                    }
                    if mx > 1e-30 {
                        let inv = 1.0 / mx;
                        for i in 0..N_STATES {
                            du[base + i] *= inv;
                        }
                        log_scale[u][p] += (mx as f64).ln();
                    }
                }
            }
        }
    }

    let root_clv = &down[orient_root];
    let root_sc = &log_scale[orient_root];
    let mut ll = 0.0f64;
    for p in 0..n_pat {
        let base = p * N_STATES;
        let mut s = 0.0f64;
        for i in 0..N_STATES {
            s += wag.pi[i] * (root_clv[base + i] as f64);
        }
        ll += pats.weights[p] * (s.max(1e-300).ln() + root_sc[p]);
    }
    ll
}

/// Estimates FastTree-style empirical Bayes CAT-20 per-site rates using a Gamma prior
/// whose shape `alpha` is chosen by maximizing the discrete-Gamma marginal log-likelihood.
fn estimate_cat20_rates(
    tree: &Tree,
    orient_root: usize,
    pats: &mut PatternData,
    wag: &WagTables,
    threads: usize,
) -> f64 {
    // 20 log-spaced grid rates spanning [0.05, 5.5].
    let mut grid_rates = [0.0f64; N_CAT_BINS];
    let r_min = 0.05f64;
    let r_max = 5.5f64;
    let ratio = (r_max / r_min).powf(1.0 / (N_CAT_BINS - 1) as f64);
    for k in 0..N_CAT_BINS {
        grid_rates[k] = r_min * ratio.powi(k as i32);
    }

    // Evaluate site log-likelihoods across all 20 rates (parallelized across threads).
    let n_threads = threads.clamp(1, N_CAT_BINS);
    let mut ll_grid: Vec<Vec<f64>> = vec![Vec::new(); N_CAT_BINS];
    if n_threads == 1 {
        for k in 0..N_CAT_BINS {
            ll_grid[k] = site_log_likelihoods_at_rate(tree, orient_root, pats, wag, grid_rates[k]);
        }
    } else {
        let chunk = (N_CAT_BINS + n_threads - 1) / n_threads;
        thread::scope(|s| {
            let mut handles = Vec::new();
            for t in 0..n_threads {
                let lo = t * chunk;
                let hi = (lo + chunk).min(N_CAT_BINS);
                if lo >= hi {
                    continue;
                }
                let tree_ref = tree;
                let pats_ref = &*pats;
                let wag_ref = wag;
                handles.push(s.spawn(move || {
                    let mut out = Vec::with_capacity(hi - lo);
                    for k in lo..hi {
                        out.push((
                            k,
                            site_log_likelihoods_at_rate(
                                tree_ref,
                                orient_root,
                                pats_ref,
                                wag_ref,
                                grid_rates[k],
                            ),
                        ));
                    }
                    out
                }));
            }
            for h in handles {
                for (k, v) in h.join().expect("CAT rate worker panicked") {
                    ll_grid[k] = v;
                }
            }
        });
    }

    // Trapezoidal log-rate widths dr_k proportional to r_k (since grid is log-spaced).
    let mut dr = [0.0f64; N_CAT_BINS];
    for k in 0..N_CAT_BINS {
        let lo = if k == 0 {
            0.0
        } else {
            0.5 * (grid_rates[k - 1] + grid_rates[k])
        };
        let hi = if k + 1 == N_CAT_BINS {
            grid_rates[k] * ratio.sqrt()
        } else {
            0.5 * (grid_rates[k] + grid_rates[k + 1])
        };
        dr[k] = (hi - lo).max(1e-6);
    }

    // Optimize Gamma shape alpha on a log grid [0.15, 10.0].
    let mut best_alpha = 1.0f64;
    let mut best_marg_ll = f64::NEG_INFINITY;
    let mut best_prior = [1.0 / N_CAT_BINS as f64; N_CAT_BINS];
    for step in 0..32 {
        let alpha = 0.15 * (10.0 / 0.15f64).powf(step as f64 / 31.0);
        // Log Gamma(alpha, alpha) density up to constant: (alpha - 1) ln(r) - alpha * r + ln(dr).
        let mut lp = [0.0f64; N_CAT_BINS];
        let mut mx = f64::NEG_INFINITY;
        for k in 0..N_CAT_BINS {
            let v = (alpha - 1.0) * grid_rates[k].ln() - alpha * grid_rates[k] + dr[k].ln();
            lp[k] = v;
            if v > mx {
                mx = v;
            }
        }
        let mut prior = [0.0f64; N_CAT_BINS];
        let mut psum = 0.0;
        for k in 0..N_CAT_BINS {
            let v = (lp[k] - mx).exp();
            prior[k] = v;
            psum += v;
        }
        let mut log_prior = [0.0f64; N_CAT_BINS];
        for k in 0..N_CAT_BINS {
            prior[k] /= psum;
            log_prior[k] = prior[k].max(1e-300).ln();
        }

        let mut marg_ll = 0.0;
        for p in 0..pats.n_patterns {
            let mut m = f64::NEG_INFINITY;
            for k in 0..N_CAT_BINS {
                let v = log_prior[k] + ll_grid[k][p];
                if v > m {
                    m = v;
                }
            }
            let mut sum_e = 0.0;
            for k in 0..N_CAT_BINS {
                sum_e += (log_prior[k] + ll_grid[k][p] - m).exp();
            }
            marg_ll += pats.weights[p] * (m + sum_e.ln());
        }
        if marg_ll > best_marg_ll {
            best_marg_ll = marg_ll;
            best_alpha = alpha;
            best_prior = prior;
        }
    }

    // Compute posterior mean rate per pattern under best Gamma(alpha, alpha) prior.
    let mut log_prior = [0.0f64; N_CAT_BINS];
    for k in 0..N_CAT_BINS {
        log_prior[k] = best_prior[k].max(1e-300).ln();
    }
    let mut post_rate = vec![1.0f64; pats.n_patterns];
    let mut w_total = 0.0;
    let mut r_weighted = 0.0;
    for p in 0..pats.n_patterns {
        let mut m = f64::NEG_INFINITY;
        for k in 0..N_CAT_BINS {
            let v = log_prior[k] + ll_grid[k][p];
            if v > m {
                m = v;
            }
        }
        let mut num = 0.0;
        let mut den = 0.0;
        for k in 0..N_CAT_BINS {
            let prob = (log_prior[k] + ll_grid[k][p] - m).exp();
            num += prob * grid_rates[k];
            den += prob;
        }
        let r_hat = (num / den.max(1e-300)).clamp(0.05, 10.0);
        post_rate[p] = r_hat;
        w_total += pats.weights[p];
        r_weighted += pats.weights[p] * r_hat;
    }
    let mean_r = (r_weighted / w_total.max(1.0)).max(1e-6);
    for r in &mut post_rate {
        *r /= mean_r;
    }

    // Quantize patterns into 20 bins by sorted posterior rate (equal-weight quantiles).
    let mut idx: Vec<usize> = (0..pats.n_patterns).collect();
    idx.sort_by(|&a, &b| post_rate[a].total_cmp(&post_rate[b]));
    let mut new_cats = vec![0usize; pats.n_patterns];
    let mut bin_w = [0.0f64; N_CAT_BINS];
    let mut bin_rw = [0.0f64; N_CAT_BINS];
    let mut cum_w = 0.0;
    for &p in &idx {
        let b = (((cum_w + 0.5 * pats.weights[p]) / w_total) * N_CAT_BINS as f64)
            .floor()
            .clamp(0.0, (N_CAT_BINS - 1) as f64) as usize;
        new_cats[p] = b;
        bin_w[b] += pats.weights[p];
        bin_rw[b] += pats.weights[p] * post_rate[p];
        cum_w += pats.weights[p];
    }

    // Compact non-empty bins and normalize weighted mean rate to 1.0.
    let mut remap = [0usize; N_CAT_BINS];
    let mut rates = Vec::with_capacity(N_CAT_BINS);
    for b in 0..N_CAT_BINS {
        if bin_w[b] > 0.0 {
            remap[b] = rates.len();
            rates.push((bin_rw[b] / bin_w[b]).clamp(0.05, 10.0));
        }
    }
    for c in &mut new_cats {
        *c = remap[*c];
    }
    let mut check_r = 0.0;
    for p in 0..pats.n_patterns {
        check_r += pats.weights[p] * rates[new_cats[p]];
    }
    let norm = (check_r / w_total.max(1.0)).max(1e-6);
    for r in &mut rates {
        *r /= norm;
    }

    pats.assign_categories(&new_cats, rates);
    best_alpha
}

/// Scratch buffers reused across all edges in a DFS sweep to eliminate per-edge heap allocations.
struct SweepWork {
    down: Vec<Vec<f32>>,
    prop_a: Vec<f32>,
    prop_b: Vec<f32>,
    prop_c: Vec<f32>,
    prop_d: Vec<f32>,
    comb_l: Vec<f32>,
    comb_r: Vec<f32>,
    w_buf: Vec<f32>,
    up_stack: Vec<Vec<f32>>,
}

impl SweepWork {
    fn new(m: usize, n_taxa: usize, n_pat: usize) -> Self {
        let len = n_pat * N_STATES;
        let down = (0..m)
            .map(|u| if u < n_taxa { Vec::new() } else { vec![0.0f32; len] })
            .collect();
        Self {
            down,
            prop_a: vec![0.0f32; len],
            prop_b: vec![0.0f32; len],
            prop_c: vec![0.0f32; len],
            prop_d: vec![0.0f32; len],
            comb_l: vec![0.0f32; len],
            comb_r: vec![0.0f32; len],
            w_buf: vec![0.0f32; len],
            up_stack: Vec::new(),
        }
    }

    fn ensure_up_depth(&mut self, depth: usize, n_pat: usize) {
        let len = n_pat * N_STATES;
        while self.up_stack.len() <= depth {
            self.up_stack.push(vec![0.0f32; len]);
        }
    }
}

/// Computes `down[u]` for every internal node `u` in postorder from `orient_root`.
fn fill_down_postorder(
    tree: &Tree,
    orient_root: usize,
    pats: &PatternData,
    wag: &WagTables,
    work: &mut SweepWork,
) {
    let m = tree.nodes.len();
    let n = pats.n_taxa;
    let n_pat = pats.n_patterns;

    let mut parent = vec![usize::MAX; m];
    let mut order = Vec::with_capacity(m);
    let mut stack = vec![orient_root];
    while let Some(u) = stack.pop() {
        order.push(u);
        for e in &tree.nodes[u].neighbors {
            if e.to != parent[u] {
                parent[e.to] = u;
                stack.push(e.to);
            }
        }
    }

    for &u in order.iter().rev() {
        if u < n || u == orient_root {
            continue;
        }
        let mut ch = [usize::MAX; 2];
        let mut ch_len = [0.0f64; 2];
        let mut k = 0;
        for e in &tree.nodes[u].neighbors {
            if e.to != parent[u] {
                ch[k] = e.to;
                ch_len[k] = e.len;
                k += 1;
            }
        }
        debug_assert_eq!(k, 2);
        propagate_node(ch[0], ch_len[0], pats, wag, &work.down, &mut work.prop_a);
        propagate_node(ch[1], ch_len[1], pats, wag, &work.down, &mut work.prop_b);
        combine_clv_inplace(&work.prop_a, &work.prop_b, n_pat, &mut work.down[u]);
    }
}

#[inline]
fn edge_len(tree: &Tree, u: usize, v: usize) -> f64 {
    tree.nodes[u]
        .neighbors
        .iter()
        .find(|e| e.to == v)
        .map(|e| e.len)
        .unwrap_or(0.01)
}

#[inline]
fn other_two_neighbors(tree: &Tree, u: usize, exclude: usize) -> (usize, usize) {
    let mut out = [usize::MAX; 2];
    let mut k = 0;
    for e in &tree.nodes[u].neighbors {
        if e.to != exclude {
            out[k] = e.to;
            k += 1;
        }
    }
    debug_assert_eq!(k, 2);
    (out[0], out[1])
}

/// Computes `subtree_active[u]` = true iff node `u` or any descendant of `u` is marked active.
fn compute_subtree_active(
    tree: &Tree,
    orient_root: usize,
    active: &[bool],
) -> Vec<bool> {
    let m = tree.nodes.len();
    let mut parent = vec![usize::MAX; m];
    let mut order = Vec::with_capacity(m);
    let mut stack = vec![orient_root];
    while let Some(u) = stack.pop() {
        order.push(u);
        for e in &tree.nodes[u].neighbors {
            if e.to != parent[u] {
                parent[e.to] = u;
                stack.push(e.to);
            }
        }
    }
    let mut sub = active.to_vec();
    for &u in order.iter().rev() {
        let p = parent[u];
        if p != usize::MAX && sub[u] {
            sub[p] = true;
        }
    }
    sub
}

#[inline]
fn mark_neighborhood(tree: &Tree, u: usize, v: usize, next_active: &mut [bool]) {
    next_active[u] = true;
    next_active[v] = true;
    for e in &tree.nodes[u].neighbors {
        next_active[e.to] = true;
    }
    for e in &tree.nodes[v].neighbors {
        next_active[e.to] = true;
    }
}

/// Runs one full preorder DFS sweep optimizing active branch lengths and optionally performing ML-NNI.
#[allow(clippy::too_many_arguments)]
fn dfs_sweep(
    tree: &mut Tree,
    u: usize,
    parent: usize,
    depth: usize,
    do_nni: bool,
    opt_iters: usize,
    active: &[bool],
    subtree_active: &[bool],
    next_active: &mut [bool],
    pats: &PatternData,
    wag: &WagTables,
    work: &mut SweepWork,
    swaps: &mut usize,
) {
    let n = pats.n_taxa;
    let n_pat = pats.n_patterns;
    let is_root = parent == usize::MAX;
    let n_slots = if is_root { 3 } else { 2 };

    work.ensure_up_depth(depth + 1, n_pat);
    let mut touched_u = false;

    for slot in 0..n_slots {
        // Re-read current non-parent children of `u` because an earlier slot's NNI swap can change them.
        let mut children = [usize::MAX; 3];
        let mut nc = 0;
        for e in &tree.nodes[u].neighbors {
            if e.to != parent {
                children[nc] = e.to;
                nc += 1;
            }
        }
        debug_assert_eq!(nc, n_slots);
        let c = children[slot];
        let edge_active = active[u] || active[c];

        if c < n {
            if !edge_active {
                continue;
            }
            // Terminal edge (u, c): compute un-propagated CLV at u looking away from c.
            if is_root {
                let s1 = children[(slot + 1) % 3];
                let s2 = children[(slot + 2) % 3];
                let t1 = edge_len(tree, u, s1);
                let t2 = edge_len(tree, u, s2);
                propagate_node(s1, t1, pats, wag, &work.down, &mut work.prop_a);
                propagate_node(s2, t2, pats, wag, &work.down, &mut work.prop_b);
                combine_clv_inplace(&work.prop_a, &work.prop_b, n_pat, &mut work.comb_l);
            } else {
                let sib = children[1 - slot];
                let t_sib = edge_len(tree, u, sib);
                propagate_node(sib, t_sib, pats, wag, &work.down, &mut work.prop_b);
                combine_clv_inplace(&work.up_stack[depth], &work.prop_b, n_pat, &mut work.comb_l);
            }
            project_leaf_eigenspace(&work.comb_l, &pats.leaf_states[c], wag, &mut work.w_buf);
            let cur_t = edge_len(tree, u, c);
            let (_, best_t) =
                optimize_branch_eig(cur_t, &work.w_buf, pats, wag, opt_iters, f64::NEG_INFINITY);
            tree.set_edge_len(u, c, best_t);
            if (best_t - cur_t).abs() > 0.01 && (best_t - cur_t).abs() > 0.15 * cur_t.max(0.01) {
                next_active[u] = true;
            }
            touched_u = true;
            continue;
        }

        // Skip entire inactive internal subtree when neither edge (u, c) nor anything inside c is active.
        if !edge_active && !subtree_active[c] {
            continue;
        }

        // Fast pass-through when edge (u, c) itself is inactive but a deeper edge in c is active.
        if !edge_active {
            if is_root {
                let s1 = children[(slot + 1) % 3];
                let s2 = children[(slot + 2) % 3];
                let t1 = edge_len(tree, u, s1);
                let t2 = edge_len(tree, u, s2);
                propagate_node(s1, t1, pats, wag, &work.down, &mut work.prop_a);
                propagate_node(s2, t2, pats, wag, &work.down, &mut work.prop_b);
                combine_clv_inplace(&work.prop_a, &work.prop_b, n_pat, &mut work.comb_l);
            } else {
                let sib = children[1 - slot];
                let t_sib = edge_len(tree, u, sib);
                propagate_node(sib, t_sib, pats, wag, &work.down, &mut work.prop_b);
                combine_clv_inplace(&work.up_stack[depth], &work.prop_b, n_pat, &mut work.comb_l);
            }
            let cur_t = edge_len(tree, u, c);
            propagate_clv(&work.comb_l, cur_t, pats, wag, &mut work.up_stack[depth + 1]);
            dfs_sweep(
                tree,
                c,
                u,
                depth + 1,
                do_nni,
                opt_iters,
                active,
                subtree_active,
                next_active,
                pats,
                wag,
                work,
                swaps,
            );
            touched_u = true;
            continue;
        }

        // Internal edge (u, c): fast branch-length-only path reuses `down[c]` directly without re-propagating d1/d2.
        if !do_nni {
            if is_root {
                let s1 = children[(slot + 1) % 3];
                let s2 = children[(slot + 2) % 3];
                let t1 = edge_len(tree, u, s1);
                let t2 = edge_len(tree, u, s2);
                propagate_node(s1, t1, pats, wag, &work.down, &mut work.prop_a);
                propagate_node(s2, t2, pats, wag, &work.down, &mut work.prop_b);
                combine_clv_inplace(&work.prop_a, &work.prop_b, n_pat, &mut work.comb_l);
            } else {
                let sib = children[1 - slot];
                let t_sib = edge_len(tree, u, sib);
                propagate_node(sib, t_sib, pats, wag, &work.down, &mut work.prop_b);
                combine_clv_inplace(&work.up_stack[depth], &work.prop_b, n_pat, &mut work.comb_l);
            }
            project_pair_eigenspace(&work.comb_l, &work.down[c], n_pat, wag, &mut work.w_buf);
            let cur_t = edge_len(tree, u, c);
            let (_, best_t) =
                optimize_branch_eig(cur_t, &work.w_buf, pats, wag, opt_iters, f64::NEG_INFINITY);
            tree.set_edge_len(u, c, best_t);
            touched_u = true;
            propagate_clv(&work.comb_l, best_t, pats, wag, &mut work.up_stack[depth + 1]);
            dfs_sweep(
                tree,
                c,
                u,
                depth + 1,
                false,
                opt_iters,
                active,
                subtree_active,
                next_active,
                pats,
                wag,
                work,
                swaps,
            );
            continue;
        }

        // Internal edge (u, c): collect the 4 subtrees (A, B) at u and (C, D) at c.
        // We always keep A attached to u (A = parent when u != root) and test swapping B with C or D.
        let (sib_b, a_node_opt) = if is_root {
            let s1 = children[(slot + 1) % 3];
            let s2 = children[(slot + 2) % 3];
            (s2, Some(s1))
        } else {
            (children[1 - slot], None)
        };
        let (d1, d2) = other_two_neighbors(tree, c, u);

        // Compute propagated CLVs L_A, L_B, L_C, L_D.
        if let Some(a_node) = a_node_opt {
            let ta = edge_len(tree, u, a_node);
            propagate_node(a_node, ta, pats, wag, &work.down, &mut work.prop_a);
        } else {
            work.prop_a.copy_from_slice(&work.up_stack[depth]);
        }
        let tb = edge_len(tree, u, sib_b);
        let tc = edge_len(tree, c, d1);
        let td = edge_len(tree, c, d2);
        propagate_node(sib_b, tb, pats, wag, &work.down, &mut work.prop_b);
        propagate_node(d1, tc, pats, wag, &work.down, &mut work.prop_c);
        propagate_node(d2, td, pats, wag, &work.down, &mut work.prop_d);

        let cur_t = edge_len(tree, u, c);

        // Topology 0: (A, B) | (C, D)
        let sc0_l = combine_clv_norm(&work.prop_a, &work.prop_b, &pats.weights, &mut work.comb_l);
        let sc0_r = combine_clv_norm(&work.prop_c, &work.prop_d, &pats.weights, &mut work.comb_r);
        project_pair_eigenspace(&work.comb_l, &work.comb_r, n_pat, wag, &mut work.w_buf);
        let (ll0_raw, t0) =
            optimize_branch_eig(cur_t, &work.w_buf, pats, wag, opt_iters, f64::NEG_INFINITY);
        let ll0 = ll0_raw + sc0_l + sc0_r;

        let mut best_topo = 0u8;
        let mut best_ll = ll0;
        let mut best_t = t0;

        if do_nni {
            let alt_init = t0.max(0.01);
            // Topology 1: (A, C) | (B, D) — swap B <-> C (d1)
            let sc1_l = combine_clv_norm(&work.prop_a, &work.prop_c, &pats.weights, &mut work.comb_l);
            let sc1_r = combine_clv_norm(&work.prop_b, &work.prop_d, &pats.weights, &mut work.comb_r);
            project_pair_eigenspace(&work.comb_l, &work.comb_r, n_pat, wag, &mut work.w_buf);
            let (ll1_raw, t1) = optimize_branch_eig(
                alt_init,
                &work.w_buf,
                pats,
                wag,
                opt_iters,
                best_ll - sc1_l - sc1_r,
            );
            let ll1 = ll1_raw + sc1_l + sc1_r;
            if ll1 > best_ll + 1e-3 {
                best_ll = ll1;
                best_t = t1;
                best_topo = 1;
            }

            // Topology 2: (A, D) | (B, C) — swap B <-> D (d2)
            let sc2_l = combine_clv_norm(&work.prop_a, &work.prop_d, &pats.weights, &mut work.comb_l);
            let sc2_r = combine_clv_norm(&work.prop_b, &work.prop_c, &pats.weights, &mut work.comb_r);
            project_pair_eigenspace(&work.comb_l, &work.comb_r, n_pat, wag, &mut work.w_buf);
            let (ll2_raw, t2) = optimize_branch_eig(
                alt_init,
                &work.w_buf,
                pats,
                wag,
                opt_iters,
                best_ll - sc2_l - sc2_r,
            );
            let ll2 = ll2_raw + sc2_l + sc2_r;
            if ll2 > best_ll + 1e-3 {
                best_t = t2;
                best_topo = 2;
            }
        }

        // Apply best topology and prepare `comb_l` (= un-propagated CLV at u toward c) and `down[c]`.
        match best_topo {
            0 => {
                tree.set_edge_len(u, c, best_t);
                combine_clv_inplace(&work.prop_a, &work.prop_b, n_pat, &mut work.comb_l);
                combine_clv_inplace(&work.prop_c, &work.prop_d, n_pat, &mut work.down[c]);
                if (best_t - cur_t).abs() > 0.01
                    && (best_t - cur_t).abs() > 0.15 * cur_t.max(0.01)
                {
                    mark_neighborhood(tree, u, c, next_active);
                }
            }
            1 => {
                tree.swap_nni_neighbors(u, c, sib_b, d1);
                tree.set_edge_len(u, c, best_t);
                combine_clv_inplace(&work.prop_a, &work.prop_c, n_pat, &mut work.comb_l);
                combine_clv_inplace(&work.prop_b, &work.prop_d, n_pat, &mut work.down[c]);
                mark_neighborhood(tree, u, c, next_active);
                *swaps += 1;
            }
            _ => {
                tree.swap_nni_neighbors(u, c, sib_b, d2);
                tree.set_edge_len(u, c, best_t);
                combine_clv_inplace(&work.prop_a, &work.prop_d, n_pat, &mut work.comb_l);
                combine_clv_inplace(&work.prop_b, &work.prop_c, n_pat, &mut work.down[c]);
                mark_neighborhood(tree, u, c, next_active);
                *swaps += 1;
            }
        }
        touched_u = true;

        // Propagate u -> c into up_stack[depth + 1] and recurse into child c.
        if best_topo != 0 || subtree_active[c] || active[c] {
            propagate_clv(
                &work.comb_l,
                best_t,
                pats,
                wag,
                &mut work.up_stack[depth + 1],
            );
            dfs_sweep(
                tree,
                c,
                u,
                depth + 1,
                do_nni,
                opt_iters,
                active,
                subtree_active,
                next_active,
                pats,
                wag,
                work,
                swaps,
            );
        }
    }

    // Recompute `down[u]` after finishing all children so `u`'s sibling sees fresh CLVs.
    if !is_root && touched_u {
        let (c1, c2) = other_two_neighbors(tree, u, parent);
        let t1 = edge_len(tree, u, c1);
        let t2 = edge_len(tree, u, c2);
        propagate_node(c1, t1, pats, wag, &work.down, &mut work.prop_a);
        propagate_node(c2, t2, pats, wag, &work.down, &mut work.prop_b);
        combine_clv_inplace(&work.prop_a, &work.prop_b, n_pat, &mut work.down[u]);
    }
}

/// Refines an unrooted binary protein tree using WAG + CAT-20 Maximum Likelihood NNI and
/// branch-length optimization.
pub fn ml_refine_wag(tree: &mut Tree, aln: &Alignment, threads: usize) -> MlStats {
    let n = aln.names.len();
    if n < 4 || tree.is_rooted || tree.nodes.len() != 2 * n - 2 {
        return MlStats::default();
    }
    // Verify expected unrooted binary leaf/internal layout.
    let orient_root = match (n..tree.nodes.len()).find(|&u| tree.nodes[u].neighbors.len() == 3) {
        Some(r) => r,
        None => return MlStats::default(),
    };
    for u in 0..n {
        if tree.nodes[u].neighbors.len() != 1 {
            return MlStats::default();
        }
    }
    for u in n..tree.nodes.len() {
        if tree.nodes[u].neighbors.len() != 3 {
            return MlStats::default();
        }
    }

    // Clamp initial branch lengths away from zero so ML derivatives are well-behaved.
    let m = tree.nodes.len();
    for u in 0..m {
        for e in &mut tree.nodes[u].neighbors {
            if !e.len.is_finite() || e.len < MIN_BLEN {
                e.len = 0.005;
            } else if e.len > MAX_BLEN {
                e.len = MAX_BLEN;
            }
        }
    }

    let wag_model = WagModel::new();
    let wag = WagTables::new(&wag_model);
    let mut pats = PatternData::from_alignment(aln);
    let initial_ll = total_tree_ll(tree, orient_root, &pats, &wag);

    let mut work = SweepWork::new(m, n, pats.n_patterns);
    let mut total_swaps = 0usize;
    let mut rounds = 0usize;
    let all_active = vec![true; m];

    // Stage 1: Uniform-rate WAG ML warm-start (1 branch-len sweep + up to 3 NNI sweeps).
    fill_down_postorder(tree, orient_root, &pats, &wag, &mut work);
    {
        let mut dummy_next = vec![false; m];
        let mut dummy = 0usize;
        dfs_sweep(
            tree,
            orient_root,
            usize::MAX,
            0,
            false,
            3,
            &all_active,
            &all_active,
            &mut dummy_next,
            &pats,
            &wag,
            &mut work,
            &mut dummy,
        );
    }
    let mut active = all_active.clone();
    for r in 0..3 {
        fill_down_postorder(tree, orient_root, &pats, &wag, &mut work);
        let cur_active = if r < 2 { &all_active } else { &active };
        let sub_act = if r < 2 {
            all_active.clone()
        } else {
            compute_subtree_active(tree, orient_root, cur_active)
        };
        let mut next_active = vec![false; m];
        let mut round_swaps = 0usize;
        dfs_sweep(
            tree,
            orient_root,
            usize::MAX,
            0,
            true,
            4,
            cur_active,
            &sub_act,
            &mut next_active,
            &pats,
            &wag,
            &mut work,
            &mut round_swaps,
        );
        total_swaps += round_swaps;
        rounds += 1;
        if round_swaps == 0 {
            break;
        }
        active = next_active;
    }

    // Stage 2: Estimate Gamma(alpha) + empirical Bayes CAT-20 per-site rates.
    let gamma_alpha = estimate_cat20_rates(tree, orient_root, &mut pats, &wag, threads);

    // Stage 3: WAG + CAT-20 ML-NNI + branch-length optimization to local convergence.
    let mut active = all_active.clone();
    for r in 0..10 {
        fill_down_postorder(tree, orient_root, &pats, &wag, &mut work);
        let cur_active = if r < 3 { &all_active } else { &active };
        let sub_act = if r < 3 {
            all_active.clone()
        } else {
            compute_subtree_active(tree, orient_root, cur_active)
        };
        let mut next_active = vec![false; m];
        let mut round_swaps = 0usize;
        dfs_sweep(
            tree,
            orient_root,
            usize::MAX,
            0,
            true,
            if r == 0 { 4 } else { 5 },
            cur_active,
            &sub_act,
            &mut next_active,
            &pats,
            &wag,
            &mut work,
            &mut round_swaps,
        );
        total_swaps += round_swaps;
        rounds += 1;
        if round_swaps == 0 {
            break;
        }
        active = next_active;
    }

    // Final full branch-length polish under WAG + CAT-20.
    fill_down_postorder(tree, orient_root, &pats, &wag, &mut work);
    let mut dummy_next = vec![false; m];
    let mut dummy = 0usize;
    dfs_sweep(
        tree,
        orient_root,
        usize::MAX,
        0,
        false,
        6,
        &all_active,
        &all_active,
        &mut dummy_next,
        &pats,
        &wag,
        &mut work,
        &mut dummy,
    );

    let final_ll = total_tree_ll(tree, orient_root, &pats, &wag);
    tree.root = orient_root;
    MlStats {
        initial_ll,
        final_ll,
        nni_swaps: total_swaps,
        gamma_alpha,
        rounds,
    }
}
