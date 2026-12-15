//! Pure-Rust hybrid eukaryotic/organelle classifier:
//! L2-regularized 2-layer MLP (Tiara-style k-mer + structure NN) ensembled with
//! second-order histogram GBDT (Whokaryote-style gene-structure + k-mer trees)
//! and a biophysical organelle detector.

use crate::fasta::ClassLabel;
use crate::features::{
    ContigFeatures, IDX_CODING_DENSITY_300, IDX_ENTROPY_4MER, IDX_GC, IDX_HOMOPOLYMER_5,
    IDX_STOP_TGA_FRAC, NUM_FEATURES, NUM_UNIVERSAL_FEATURES,
};
use crate::prok_structure::apply_prok_structure_gate;

pub const H1: usize = 48;
pub const H2: usize = 24;

#[inline]
pub fn sigmoid(x: f64) -> f64 {
    if x >= 0.0 {
        1.0 / (1.0 + (-x).exp())
    } else {
        let e = x.exp();
        e / (1.0 + e)
    }
}

#[inline]
fn silu(x: f64) -> f64 {
    x * sigmoid(x)
}

#[inline]
fn silu_grad(x: f64) -> f64 {
    let s = sigmoid(x);
    s * (1.0 + x * (1.0 - s))
}

#[derive(Debug, Clone)]
pub struct Rng {
    state: u64,
}

impl Rng {
    pub fn new(seed: u64) -> Self {
        Self {
            state: if seed == 0 { 0x9E3779B97F4A7C15 } else { seed },
        }
    }

    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        let mut x = self.state;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.state = x;
        x
    }

    #[inline]
    pub fn next_f64(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 * (1.0 / ((1u64 << 53) as f64))
    }

    pub fn shuffle<T>(&mut self, slice: &mut [T]) {
        for i in (1..slice.len()).rev() {
            let j = (self.next_u64() as usize) % (i + 1);
            slice.swap(i, j);
        }
    }
}

#[derive(Debug, Clone)]
pub struct MlpModel {
    pub mean: Vec<f64>,
    pub inv_std: Vec<f64>,
    pub w1: Vec<f64>, // H1 * NUM_FEATURES
    pub b1: Vec<f64>, // H1
    pub w2: Vec<f64>, // H2 * H1
    pub b2: Vec<f64>, // H2
    pub w3: Vec<f64>, // H2
    pub b3: f64,
}

impl MlpModel {
    pub fn predict_logit(&self, x: &[f64; NUM_FEATURES]) -> f64 {
        let mut xn = [0.0f64; NUM_FEATURES];
        for j in 0..NUM_FEATURES {
            xn[j] = ((x[j] - self.mean[j]) * self.inv_std[j]).clamp(-8.0, 8.0);
        }
        let mut h1 = [0.0f64; H1];
        for i in 0..H1 {
            let mut acc = self.b1[i];
            let row = &self.w1[i * NUM_FEATURES..(i + 1) * NUM_FEATURES];
            for j in 0..NUM_FEATURES {
                acc += row[j] * xn[j];
            }
            h1[i] = silu(acc);
        }
        let mut h2 = [0.0f64; H2];
        for i in 0..H2 {
            let mut acc = self.b2[i];
            let row = &self.w2[i * H1..(i + 1) * H1];
            for j in 0..H1 {
                acc += row[j] * h1[j];
            }
            h2[i] = silu(acc);
        }
        let mut out = self.b3;
        for i in 0..H2 {
            out += self.w3[i] * h2[i];
        }
        out
    }

    /// Trains a regularized 2-layer SiLU MLP using AdamW, cosine LR decay, and input/hidden dropout.
    /// Features at indices `>= active_features` are masked to zero so the model schema stays fixed.
    pub fn train(
        xs: &[[f64; NUM_FEATURES]],
        ys: &[bool],
        weights: &[f64],
        epochs: usize,
        active_features: usize,
        seed: u64,
    ) -> Self {
        let active_features = active_features.min(NUM_FEATURES);
        let n = xs.len();
        assert_eq!(n, ys.len());
        assert_eq!(n, weights.len());

        // Compute weighted feature standardization statistics.
        let mut mean = vec![0.0f64; NUM_FEATURES];
        let mut var = vec![0.0f64; NUM_FEATURES];
        let wsum: f64 = weights.iter().sum::<f64>().max(1e-9);
        for (x, &w) in xs.iter().zip(weights.iter()) {
            for j in 0..active_features {
                mean[j] += w * x[j];
            }
        }
        for j in 0..active_features {
            mean[j] /= wsum;
        }
        for (x, &w) in xs.iter().zip(weights.iter()) {
            for j in 0..active_features {
                let d = x[j] - mean[j];
                var[j] += w * d * d;
            }
        }
        let mut inv_std = vec![0.0f64; NUM_FEATURES];
        for j in 0..active_features {
            let sd = (var[j] / wsum).sqrt();
            inv_std[j] = if sd > 1e-6 { 1.0 / sd } else { 1.0 };
        }

        // Pre-standardize training matrix for fast epoch loops.
        let mut xnorm: Vec<[f64; NUM_FEATURES]> = Vec::with_capacity(n);
        for x in xs {
            let mut row = [0.0f64; NUM_FEATURES];
            for j in 0..active_features {
                row[j] = ((x[j] - mean[j]) * inv_std[j]).clamp(-8.0, 8.0);
            }
            xnorm.push(row);
        }

        let mut rng = Rng::new(seed);
        let init_uniform = |rng: &mut Rng, len: usize, scale: f64| -> Vec<f64> {
            (0..len).map(|_| (rng.next_f64() * 2.0 - 1.0) * scale).collect()
        };

        let mut w1 = init_uniform(
            &mut rng,
            H1 * NUM_FEATURES,
            (2.0 / active_features.max(1) as f64).sqrt(),
        );
        for i in 0..H1 {
            for j in active_features..NUM_FEATURES {
                w1[i * NUM_FEATURES + j] = 0.0;
            }
        }
        let mut b1 = vec![0.0f64; H1];
        let mut w2 = init_uniform(&mut rng, H2 * H1, (2.0 / H1 as f64).sqrt());
        let mut b2 = vec![0.0f64; H2];
        let mut w3 = init_uniform(&mut rng, H2, (2.0 / H2 as f64).sqrt());
        let mut b3 = 0.0f64;

        // AdamW moment buffers.
        let mut mw1 = vec![0.0f64; w1.len()];
        let mut vw1 = vec![0.0f64; w1.len()];
        let mut mb1 = vec![0.0f64; b1.len()];
        let mut vb1 = vec![0.0f64; b1.len()];
        let mut mw2 = vec![0.0f64; w2.len()];
        let mut vw2 = vec![0.0f64; w2.len()];
        let mut mb2 = vec![0.0f64; b2.len()];
        let mut vb2 = vec![0.0f64; b2.len()];
        let mut mw3 = vec![0.0f64; w3.len()];
        let mut vw3 = vec![0.0f64; w3.len()];
        let mut mb3 = 0.0f64;
        let mut vb3 = 0.0f64;

        let batch_size = 256usize.min(n.max(1));
        let mut order: Vec<usize> = (0..n).collect();
        let mut step = 0usize;
        let base_lr = 2.5e-3;
        let min_lr = 1.0e-4;
        let wd = 0.08; // Strong AdamW weight decay to avoid memorizing species-specific 4-mers.
        let beta1: f64 = 0.9;
        let beta2: f64 = 0.999;
        let eps: f64 = 1e-8;

        let mut gw1 = vec![0.0f64; w1.len()];
        let mut gb1 = vec![0.0f64; b1.len()];
        let mut gw2 = vec![0.0f64; w2.len()];
        let mut gb2 = vec![0.0f64; b2.len()];
        let mut gw3 = vec![0.0f64; w3.len()];

        for ep in 0..epochs {
            rng.shuffle(&mut order);
            let frac = ep as f64 / epochs.max(1) as f64;
            let lr = min_lr + 0.5 * (base_lr - min_lr) * (1.0 + (std::f64::consts::PI * frac).cos());

            let mut start = 0usize;
            while start < n {
                let end = (start + batch_size).min(n);
                gw1.fill(0.0);
                gb1.fill(0.0);
                gw2.fill(0.0);
                gb2.fill(0.0);
                gw3.fill(0.0);
                let mut gb3 = 0.0f64;
                let mut bw = 0.0f64;

                for &idx in &order[start..end] {
                    let x = &xnorm[idx];
                    let y = if ys[idx] { 1.0 } else { 0.0 };
                    let w = weights[idx];
                    bw += w;

                    // Feature dropout (p = 0.20 on k-mers 40..218, p = 0.05 on gene structure 0..40).
                    let mut xd = [0.0f64; NUM_FEATURES];
                    for j in 0..NUM_FEATURES {
                        let drop_p = if j < 40 { 0.05 } else { 0.25 };
                        if rng.next_f64() >= drop_p {
                            xd[j] = x[j] / (1.0 - drop_p);
                        }
                    }

                    let mut z1 = [0.0f64; H1];
                    let mut a1 = [0.0f64; H1];
                    let mut m1 = [0.0f64; H1];
                    for i in 0..H1 {
                        let mut acc = b1[i];
                        let row = &w1[i * NUM_FEATURES..(i + 1) * NUM_FEATURES];
                        for j in 0..NUM_FEATURES {
                            acc += row[j] * xd[j];
                        }
                        z1[i] = acc;
                        if rng.next_f64() >= 0.15 {
                            m1[i] = 1.0 / 0.85;
                            a1[i] = silu(acc) * m1[i];
                        }
                    }

                    let mut z2 = [0.0f64; H2];
                    let mut a2 = [0.0f64; H2];
                    for i in 0..H2 {
                        let mut acc = b2[i];
                        let row = &w2[i * H1..(i + 1) * H1];
                        for j in 0..H1 {
                            acc += row[j] * a1[j];
                        }
                        z2[i] = acc;
                        a2[i] = silu(acc);
                    }

                    let mut logit = b3;
                    for i in 0..H2 {
                        logit += w3[i] * a2[i];
                    }
                    let p = sigmoid(logit);
                    let dl = w * (p - y);
                    gb3 += dl;

                    let mut dz2 = [0.0f64; H2];
                    for i in 0..H2 {
                        gw3[i] += dl * a2[i];
                        dz2[i] = dl * w3[i] * silu_grad(z2[i]);
                        gb2[i] += dz2[i];
                    }

                    let mut da1 = [0.0f64; H1];
                    for i in 0..H2 {
                        let row = &w2[i * H1..(i + 1) * H1];
                        let grow = &mut gw2[i * H1..(i + 1) * H1];
                        let d2 = dz2[i];
                        for j in 0..H1 {
                            grow[j] += d2 * a1[j];
                            da1[j] += d2 * row[j];
                        }
                    }

                    for i in 0..H1 {
                        if m1[i] == 0.0 {
                            continue;
                        }
                        let d1 = da1[i] * m1[i] * silu_grad(z1[i]);
                        gb1[i] += d1;
                        let grow = &mut gw1[i * NUM_FEATURES..(i + 1) * NUM_FEATURES];
                        for j in 0..NUM_FEATURES {
                            grow[j] += d1 * xd[j];
                        }
                    }
                }

                let inv_bw = 1.0 / bw.max(1e-9);
                step += 1;
                let bc1 = 1.0 - beta1.powi(step as i32);
                let bc2 = 1.0 - beta2.powi(step as i32);

                let adamw_update = |params: &mut [f64],
                                    grads: &[f64],
                                    m: &mut [f64],
                                    v: &mut [f64],
                                    decay: f64| {
                    for i in 0..params.len() {
                        let g = (grads[i] * inv_bw).clamp(-5.0, 5.0);
                        m[i] = beta1 * m[i] + (1.0 - beta1) * g;
                        v[i] = beta2 * v[i] + (1.0 - beta2) * g * g;
                        let mh = m[i] / bc1;
                        let vh = v[i] / bc2;
                        params[i] -= lr * (mh / (vh.sqrt() + eps) + decay * params[i]);
                    }
                };

                adamw_update(&mut w1, &gw1, &mut mw1, &mut vw1, wd);
                adamw_update(&mut b1, &gb1, &mut mb1, &mut vb1, 0.0);
                adamw_update(&mut w2, &gw2, &mut mw2, &mut vw2, wd);
                adamw_update(&mut b2, &gb2, &mut mb2, &mut vb2, 0.0);
                adamw_update(&mut w3, &gw3, &mut mw3, &mut vw3, wd);
                let g3 = (gb3 * inv_bw).clamp(-5.0, 5.0);
                mb3 = beta1 * mb3 + (1.0 - beta1) * g3;
                vb3 = beta2 * vb3 + (1.0 - beta2) * g3 * g3;
                b3 -= lr * ((mb3 / bc1) / ((vb3 / bc2).sqrt() + eps));

                start = end;
            }
        }

        Self {
            mean,
            inv_std,
            w1,
            b1,
            w2,
            b2,
            w3,
            b3,
        }
    }
}

/// Compact decision tree node for pure-Rust GBDT inference.
#[derive(Debug, Clone)]
pub struct TreeNode {
    /// Feature index when internal; negative (`-1`) when leaf.
    pub feature: i32,
    pub threshold: f64,
    pub left: u32,
    pub right: u32,
    pub value: f64,
}

#[derive(Debug, Clone)]
pub struct GbdtModel {
    pub base_score: f64,
    pub learning_rate: f64,
    pub trees: Vec<Vec<TreeNode>>,
}

impl GbdtModel {
    pub fn predict_logit(&self, x: &[f64; NUM_FEATURES]) -> f64 {
        let mut score = self.base_score;
        for tree in &self.trees {
            let mut idx = 0usize;
            loop {
                let node = &tree[idx];
                if node.feature < 0 {
                    score += self.learning_rate * node.value;
                    break;
                }
                idx = if x[node.feature as usize] <= node.threshold {
                    node.left as usize
                } else {
                    node.right as usize
                };
            }
        }
        score
    }

    /// Trains a second-order histogram GBDT for binary logistic loss using features `0..active_features`.
    pub fn train(
        xs: &[[f64; NUM_FEATURES]],
        ys: &[bool],
        weights: &[f64],
        n_trees: usize,
        max_depth: usize,
        learning_rate: f64,
        active_features: usize,
        seed: u64,
    ) -> Self {
        let active_features = active_features.min(NUM_FEATURES);
        let n = xs.len();
        let n_bins = 32usize;
        let lambda = 12.0f64;
        let gamma = 0.25f64;
        let min_child_hess = 8.0f64;

        // Precompute midpoint quantile bin edges and quantized feature columns.
        let mut bin_edges: Vec<Vec<f64>> = vec![Vec::new(); NUM_FEATURES];
        let mut qcols: Vec<Vec<u8>> = vec![vec![0u8; n]; NUM_FEATURES];
        let mut col_vals = vec![0.0f64; n];

        for f in 0..active_features {
            for i in 0..n {
                col_vals[i] = xs[i][f];
            }
            col_vals.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
            let mut edges = Vec::with_capacity(n_bins);
            for b in 1..n_bins {
                let idx = (b * n) / n_bins;
                let lo = col_vals[idx.saturating_sub(1)];
                let hi = col_vals[idx.min(n - 1)];
                let v = 0.5 * (lo + hi);
                if edges.last().map(|&prev| v > prev + 1e-10).unwrap_or(true) {
                    edges.push(v);
                }
            }
            for i in 0..n {
                let v = xs[i][f];
                let bin = edges.partition_point(|&e| e < v) as u8;
                qcols[f][i] = bin;
            }
            bin_edges[f] = edges;
        }

        // Initial log-odds from weighted class prior.
        let mut w_pos = 0.0f64;
        let mut w_tot = 0.0f64;
        for (&y, &w) in ys.iter().zip(weights.iter()) {
            w_tot += w;
            if y {
                w_pos += w;
            }
        }
        let prior = (w_pos / w_tot.max(1e-9)).clamp(1e-4, 1.0 - 1e-4);
        let base_score = (prior / (1.0 - prior)).ln();

        let mut preds = vec![base_score; n];
        let mut grad = vec![0.0f64; n];
        let mut hess = vec![0.0f64; n];
        let mut trees = Vec::with_capacity(n_trees);
        let mut rng = Rng::new(seed);

        for _t in 0..n_trees {
            // Subsample 80% of rows and column-sample (heavier inclusion of gene-structure 0..40).
            let mut root_indices = Vec::with_capacity((n * 4) / 5 + 1);
            for i in 0..n {
                let p = sigmoid(preds[i]);
                let y = if ys[i] { 1.0 } else { 0.0 };
                let w = weights[i];
                grad[i] = w * (p - y);
                hess[i] = (w * p * (1.0 - p)).max(1e-6);
                if rng.next_f64() < 0.80 {
                    root_indices.push(i);
                }
            }
            if root_indices.len() < 16 {
                root_indices = (0..n).collect();
            }

            let mut cand_feats = Vec::with_capacity(96);
            for f in 0..active_features {
                let keep_p = if active_features <= NUM_UNIVERSAL_FEATURES {
                    0.70
                } else if f < 40 {
                    0.65
                } else {
                    0.25
                };
                if rng.next_f64() < keep_p {
                    cand_feats.push(f);
                }
            }
            if cand_feats.is_empty() {
                cand_feats.push(0);
            }

            let mut nodes = Vec::with_capacity((1 << (max_depth + 1)) - 1);
            build_gbdt_node(
                &root_indices,
                0,
                max_depth,
                &cand_feats,
                &qcols,
                &bin_edges,
                &grad,
                &hess,
                lambda,
                gamma,
                min_child_hess,
                &mut nodes,
            );

            // Update predictions for all training rows.
            for i in 0..n {
                let mut idx = 0usize;
                loop {
                    let node = &nodes[idx];
                    if node.feature < 0 {
                        preds[i] += learning_rate * node.value;
                        break;
                    }
                    idx = if xs[i][node.feature as usize] <= node.threshold {
                        node.left as usize
                    } else {
                        node.right as usize
                    };
                }
            }

            trees.push(nodes);
        }

        Self {
            base_score,
            learning_rate,
            trees,
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn build_gbdt_node(
    indices: &[usize],
    depth: usize,
    max_depth: usize,
    cand_feats: &[usize],
    qcols: &[Vec<u8>],
    bin_edges: &[Vec<f64>],
    grad: &[f64],
    hess: &[f64],
    lambda: f64,
    gamma: f64,
    min_child_hess: f64,
    nodes: &mut Vec<TreeNode>,
) -> u32 {
    let mut g_sum = 0.0f64;
    let mut h_sum = 0.0f64;
    for &i in indices {
        g_sum += grad[i];
        h_sum += hess[i];
    }
    let leaf_val = (-g_sum / (h_sum + lambda)).clamp(-3.0, 3.0);
    let node_id = nodes.len() as u32;
    nodes.push(TreeNode {
        feature: -1,
        threshold: 0.0,
        left: 0,
        right: 0,
        value: leaf_val,
    });

    if depth >= max_depth || indices.len() < 20 || h_sum < 2.0 * min_child_hess {
        return node_id;
    }

    let parent_score = (g_sum * g_sum) / (h_sum + lambda);
    let mut best_gain = 0.0f64;
    let mut best_feat = -1i32;
    let mut best_bin = 0usize;

    let mut hist_g = [0.0f64; 33];
    let mut hist_h = [0.0f64; 33];

    for &f in cand_feats {
        let n_edges = bin_edges[f].len();
        if n_edges == 0 {
            continue;
        }
        let n_buckets = n_edges + 1;
        for b in 0..n_buckets {
            hist_g[b] = 0.0;
            hist_h[b] = 0.0;
        }
        let col = &qcols[f];
        for &i in indices {
            let b = col[i] as usize;
            hist_g[b] += grad[i];
            hist_h[b] += hess[i];
        }

        let mut gl = 0.0f64;
        let mut hl = 0.0f64;
        for b in 0..n_edges {
            gl += hist_g[b];
            hl += hist_h[b];
            let gr = g_sum - gl;
            let hr = h_sum - hl;
            if hl < min_child_hess || hr < min_child_hess {
                continue;
            }
            let gain = 0.5 * ((gl * gl) / (hl + lambda) + (gr * gr) / (hr + lambda) - parent_score)
                - gamma;
            if gain > best_gain {
                best_gain = gain;
                best_feat = f as i32;
                best_bin = b;
            }
        }
    }

    if best_feat < 0 {
        return node_id;
    }

    let f_idx = best_feat as usize;
    let threshold = bin_edges[f_idx][best_bin];
    let col = &qcols[f_idx];
    let mut left_idx = Vec::with_capacity(indices.len() / 2);
    let mut right_idx = Vec::with_capacity(indices.len() / 2);
    for &i in indices {
        if (col[i] as usize) <= best_bin {
            left_idx.push(i);
        } else {
            right_idx.push(i);
        }
    }

    if left_idx.is_empty() || right_idx.is_empty() {
        return node_id;
    }

    let left_id = build_gbdt_node(
        &left_idx,
        depth + 1,
        max_depth,
        cand_feats,
        qcols,
        bin_edges,
        grad,
        hess,
        lambda,
        gamma,
        min_child_hess,
        nodes,
    );
    let right_id = build_gbdt_node(
        &right_idx,
        depth + 1,
        max_depth,
        cand_feats,
        qcols,
        bin_edges,
        grad,
        hess,
        lambda,
        gamma,
        min_child_hess,
        nodes,
    );

    nodes[node_id as usize] = TreeNode {
        feature: best_feat,
        threshold,
        left: left_id,
        right: right_id,
        value: leaf_val,
    };
    node_id
}

/// Prediction summary for a single contig.
#[derive(Debug, Clone, Copy)]
pub struct Prediction {
    pub class_label: ClassLabel,
    pub prob_prok: f64,
    pub prob_euk: f64,
    pub prob_org: f64,
}

#[derive(Debug, Clone)]
pub struct EnsembleModel {
    pub mlp_weight: f64,
    pub mlp: MlpModel,
    pub gbdt: GbdtModel,
}

impl EnsembleModel {
    pub fn train(
        xs: &[[f64; NUM_FEATURES]],
        ys: &[bool],
        weights: &[f64],
        mlp_features: usize,
        gbdt_features: usize,
        seed: u64,
    ) -> Self {
        let mlp = MlpModel::train(xs, ys, weights, 45, mlp_features, seed);
        let gbdt = GbdtModel::train(
            xs,
            ys,
            weights,
            140,
            4,
            0.08,
            gbdt_features,
            seed ^ 0xA5A5_5A5A,
        );
        Self {
            mlp_weight: 0.45,
            mlp,
            gbdt,
        }
    }

    pub fn predict_non_prok_logit(&self, x: &[f64; NUM_FEATURES]) -> f64 {
        let l_mlp = self.mlp.predict_logit(x);
        let l_gbdt = self.gbdt.predict_logit(x);
        self.mlp_weight * l_mlp + (1.0 - self.mlp_weight) * l_gbdt
    }

    /// Computes calibrated (prokarya, eukarya, organelle) probabilities and final class label
    /// with the prokaryotic structure gate enabled.
    #[cfg(test)]
    pub fn predict(
        &self,
        feat: &ContigFeatures,
        rel_depth: Option<f64>,
        euk_threshold: f64,
    ) -> Prediction {
        self.predict_with_gate(feat, rel_depth, euk_threshold, true)
    }

    /// Computes calibrated (prokarya, eukarya, organelle) probabilities and final class label,
    /// optionally applying the prokaryotic-structure gate to prevent false eukaryotic calls
    /// on streamlined prokaryotes with unusual k-mer composition.
    pub fn predict_with_gate(
        &self,
        feat: &ContigFeatures,
        rel_depth: Option<f64>,
        euk_threshold: f64,
        use_structure_gate: bool,
    ) -> Prediction {
        // Contigs with no or almost no unambiguous A/C/G/T bases cannot be reliably classified.
        if feat.valid_bases == 0 || feat.valid_bases * 10 < feat.length {
            return Prediction {
                prob_prok: 1.0 / 3.0,
                prob_euk: 1.0 / 3.0,
                prob_org: 1.0 / 3.0,
                class_label: ClassLabel::Unknown,
            };
        }

        let raw_logit = self.predict_non_prok_logit(&feat.values);
        let p_non_prok_raw = sigmoid(raw_logit);

        // Biophysical organelle detector (mitochondria / plastids):
        // Extreme AT-richness + low 4-mer entropy + disrupted code-11 coding density,
        // optionally reinforced by high relative depth and small organelle genome size.
        let gc = feat.values[IDX_GC];
        let cd = feat.values[IDX_CODING_DENSITY_300];
        let ent4 = feat.values[IDX_ENTROPY_4MER];
        let homo5 = feat.values[IDX_HOMOPOLYMER_5];
        let tga_frac = feat.values[IDX_STOP_TGA_FRAC];

        let mut org_evidence = 0.0f64;
        // Extreme AT-rich fungal/protozoan mitochondrial signature (e.g. yeast mtDNA ~16-24% GC).
        if gc < 0.25 && (cd < 0.72 || ent4 < 0.80 || homo5 > 0.14) {
            let at_strength = ((0.25 - gc) / 0.08).clamp(0.0, 1.0);
            let low_comp = ((0.84 - ent4) / 0.14).clamp(0.0, 1.0);
            let disrupted_cd = ((0.75 - cd) / 0.35).clamp(0.0, 1.0);
            org_evidence += 0.55 + 0.45 * at_strength.max(0.5 * (low_comp + disrupted_cd));
        } else if gc < 0.30 && cd < 0.55 && ent4 < 0.80 && tga_frac > 0.25 {
            org_evidence += 0.60;
        }

        // Optional high-copy-number circular/small-genome organelle boost when --depths is supplied.
        if let Some(rd) = rel_depth {
            if rd >= 4.0 && feat.length <= 250_000 && gc < 0.38 && (p_non_prok_raw >= 0.45 || cd < 0.65) {
                let depth_boost = ((rd.ln() - 4.0f64.ln()) / 2.5).clamp(0.0, 0.55);
                org_evidence += 0.35 + depth_boost;
            }
        }

        let org_frac = org_evidence.clamp(0.0, 0.96);

        // Apply prokaryotic-structure gate only to non-organelle contigs.
        let p_non_prok_gated = if use_structure_gate && org_frac < 0.50 {
            let (adj_logit, _) = apply_prok_structure_gate(raw_logit, gc, &feat.prok_structure);
            sigmoid(adj_logit)
        } else {
            p_non_prok_raw
        };

        let p_non_prok = p_non_prok_gated.max(org_frac);
        let prob_org = (p_non_prok * org_frac).clamp(0.0, 1.0);
        let prob_euk = (p_non_prok - prob_org).clamp(0.0, 1.0);
        let prob_prok = (1.0 - prob_euk - prob_org).clamp(0.0, 1.0);

        let class_label = if prob_org >= 0.50 {
            ClassLabel::Organelle
        } else if prob_euk + prob_org >= euk_threshold {
            if prob_org > prob_euk {
                ClassLabel::Organelle
            } else {
                ClassLabel::Eukarya
            }
        } else {
            ClassLabel::Prokarya
        };

        Prediction {
            class_label,
            prob_prok,
            prob_euk,
            prob_org,
        }
    }

    /// Serializes model to compact deterministic JSON (5 decimal places).
    pub fn to_json(&self) -> String {
        let mut s = String::with_capacity(200_000);
        s.push_str("{\"mlp_weight\":");
        push_f64(&mut s, self.mlp_weight);
        s.push_str(",\"mlp\":{\"mean\":");
        push_f64_slice(&mut s, &self.mlp.mean);
        s.push_str(",\"inv_std\":");
        push_f64_slice(&mut s, &self.mlp.inv_std);
        s.push_str(",\"w1\":");
        push_f64_slice(&mut s, &self.mlp.w1);
        s.push_str(",\"b1\":");
        push_f64_slice(&mut s, &self.mlp.b1);
        s.push_str(",\"w2\":");
        push_f64_slice(&mut s, &self.mlp.w2);
        s.push_str(",\"b2\":");
        push_f64_slice(&mut s, &self.mlp.b2);
        s.push_str(",\"w3\":");
        push_f64_slice(&mut s, &self.mlp.w3);
        s.push_str(",\"b3\":");
        push_f64(&mut s, self.mlp.b3);
        s.push_str("},\"gbdt\":{\"base_score\":");
        push_f64(&mut s, self.gbdt.base_score);
        s.push_str(",\"lr\":");
        push_f64(&mut s, self.gbdt.learning_rate);
        s.push_str(",\"trees\":[");
        for (ti, tree) in self.gbdt.trees.iter().enumerate() {
            if ti > 0 {
                s.push(',');
            }
            s.push('[');
            for (ni, node) in tree.iter().enumerate() {
                if ni > 0 {
                    s.push(',');
                }
                s.push('[');
                s.push_str(&node.feature.to_string());
                s.push(',');
                push_f64_prec(&mut s, node.threshold, 9);
                s.push(',');
                s.push_str(&node.left.to_string());
                s.push(',');
                s.push_str(&node.right.to_string());
                s.push(',');
                push_f64(&mut s, node.value);
                s.push(']');
            }
            s.push(']');
        }
        s.push_str("]}}");
        s
    }

    pub fn from_json(text: &str) -> Result<Self, String> {
        let mut p = JsonParser::new(text);
        let root = p.parse_value()?;
        let mlp_weight = root.get_f64("mlp_weight")?;
        let mlp_obj = root.get_obj("mlp")?;
        let mean = mlp_obj.get_f64_vec("mean")?;
        let inv_std = mlp_obj.get_f64_vec("inv_std")?;
        let w1 = mlp_obj.get_f64_vec("w1")?;
        let b1 = mlp_obj.get_f64_vec("b1")?;
        let w2 = mlp_obj.get_f64_vec("w2")?;
        let b2 = mlp_obj.get_f64_vec("b2")?;
        let w3 = mlp_obj.get_f64_vec("w3")?;
        let b3 = mlp_obj.get_f64("b3")?;

        if mean.len() != NUM_FEATURES || inv_std.len() != NUM_FEATURES {
            return Err(format!(
                "model feature count mismatch: expected {}, got {}",
                NUM_FEATURES,
                mean.len()
            ));
        }

        let gbdt_obj = root.get_obj("gbdt")?;
        let base_score = gbdt_obj.get_f64("base_score")?;
        let learning_rate = gbdt_obj.get_f64("lr")?;
        let trees_val = gbdt_obj.get_arr("trees")?;
        let mut trees = Vec::with_capacity(trees_val.len());
        for tval in trees_val {
            let nodes_arr = tval.as_arr()?;
            let mut tree = Vec::with_capacity(nodes_arr.len());
            for nval in nodes_arr {
                let items = nval.as_arr()?;
                if items.len() != 5 {
                    return Err("invalid tree node array length".to_string());
                }
                tree.push(TreeNode {
                    feature: items[0].as_f64()? as i32,
                    threshold: items[1].as_f64()?,
                    left: items[2].as_f64()? as u32,
                    right: items[3].as_f64()? as u32,
                    value: items[4].as_f64()?,
                });
            }
            trees.push(tree);
        }

        Ok(Self {
            mlp_weight,
            mlp: MlpModel {
                mean,
                inv_std,
                w1,
                b1,
                w2,
                b2,
                w3,
                b3,
            },
            gbdt: GbdtModel {
                base_score,
                learning_rate,
                trees,
            },
        })
    }
}

fn push_f64(out: &mut String, v: f64) {
    push_f64_prec(out, v, 6);
}

fn push_f64_prec(out: &mut String, v: f64, prec: usize) {
    use std::fmt::Write;
    let rounded = if v.abs() < 1e-10 { 0.0 } else { v };
    let _ = write!(out, "{:.*}", prec, rounded);
}

fn push_f64_slice(out: &mut String, vals: &[f64]) {
    out.push('[');
    for (i, &v) in vals.iter().enumerate() {
        if i > 0 {
            out.push(',');
        }
        push_f64(out, v);
    }
    out.push(']');
}

// Minimal recursive-descent JSON parser for model deserialization (zero dependencies).
enum JVal {
    Num(f64),
    Arr(Vec<JVal>),
    Obj(Vec<(String, JVal)>),
}

impl JVal {
    fn as_f64(&self) -> Result<f64, String> {
        match self {
            JVal::Num(v) => Ok(*v),
            _ => Err("expected JSON number".to_string()),
        }
    }

    fn as_arr(&self) -> Result<&[JVal], String> {
        match self {
            JVal::Arr(a) => Ok(a),
            _ => Err("expected JSON array".to_string()),
        }
    }

    fn get_field(&self, key: &str) -> Result<&JVal, String> {
        match self {
            JVal::Obj(entries) => entries
                .iter()
                .find(|(k, _)| k == key)
                .map(|(_, v)| v)
                .ok_or_else(|| format!("missing JSON key '{}'", key)),
            _ => Err("expected JSON object".to_string()),
        }
    }

    fn get_f64(&self, key: &str) -> Result<f64, String> {
        self.get_field(key)?.as_f64()
    }

    fn get_obj(&self, key: &str) -> Result<&JVal, String> {
        self.get_field(key)
    }

    fn get_arr(&self, key: &str) -> Result<&[JVal], String> {
        self.get_field(key)?.as_arr()
    }

    fn get_f64_vec(&self, key: &str) -> Result<Vec<f64>, String> {
        let arr = self.get_arr(key)?;
        arr.iter().map(|v| v.as_f64()).collect()
    }
}

struct JsonParser<'a> {
    bytes: &'a [u8],
    pos: usize,
}

impl<'a> JsonParser<'a> {
    fn new(s: &'a str) -> Self {
        Self {
            bytes: s.as_bytes(),
            pos: 0,
        }
    }

    fn skip_ws(&mut self) {
        while self.pos < self.bytes.len() && self.bytes[self.pos].is_ascii_whitespace() {
            self.pos += 1;
        }
    }

    fn parse_value(&mut self) -> Result<JVal, String> {
        self.skip_ws();
        if self.pos >= self.bytes.len() {
            return Err("unexpected EOF in JSON".to_string());
        }
        match self.bytes[self.pos] {
            b'{' => self.parse_obj(),
            b'[' => self.parse_arr(),
            b'-' | b'0'..=b'9' => self.parse_num(),
            ch => Err(format!("unexpected JSON token '{}' at {}", ch as char, self.pos)),
        }
    }

    fn parse_string(&mut self) -> Result<String, String> {
        self.skip_ws();
        if self.pos >= self.bytes.len() || self.bytes[self.pos] != b'"' {
            return Err(format!("expected '\"' at {}", self.pos));
        }
        self.pos += 1;
        let start = self.pos;
        while self.pos < self.bytes.len() && self.bytes[self.pos] != b'"' {
            self.pos += 1;
        }
        let s = std::str::from_utf8(&self.bytes[start..self.pos])
            .map_err(|_| "invalid UTF-8 in JSON string".to_string())?
            .to_string();
        self.pos += 1;
        Ok(s)
    }

    fn parse_num(&mut self) -> Result<JVal, String> {
        let start = self.pos;
        while self.pos < self.bytes.len() {
            let b = self.bytes[self.pos];
            if b.is_ascii_digit() || matches!(b, b'-' | b'+' | b'.' | b'e' | b'E') {
                self.pos += 1;
            } else {
                break;
            }
        }
        let s = std::str::from_utf8(&self.bytes[start..self.pos])
            .map_err(|_| "invalid number utf8".to_string())?;
        let v = s
            .parse::<f64>()
            .map_err(|_| format!("invalid float '{}'", s))?;
        Ok(JVal::Num(v))
    }

    fn parse_arr(&mut self) -> Result<JVal, String> {
        self.pos += 1; // '['
        let mut items = Vec::new();
        loop {
            self.skip_ws();
            if self.pos >= self.bytes.len() {
                return Err("unterminated JSON array".to_string());
            }
            if self.bytes[self.pos] == b']' {
                self.pos += 1;
                return Ok(JVal::Arr(items));
            }
            items.push(self.parse_value()?);
            self.skip_ws();
            if self.pos < self.bytes.len() && self.bytes[self.pos] == b',' {
                self.pos += 1;
            }
        }
    }

    fn parse_obj(&mut self) -> Result<JVal, String> {
        self.pos += 1; // '{'
        let mut entries = Vec::new();
        loop {
            self.skip_ws();
            if self.pos >= self.bytes.len() {
                return Err("unterminated JSON object".to_string());
            }
            if self.bytes[self.pos] == b'}' {
                self.pos += 1;
                return Ok(JVal::Obj(entries));
            }
            let key = self.parse_string()?;
            self.skip_ws();
            if self.pos >= self.bytes.len() || self.bytes[self.pos] != b':' {
                return Err(format!("expected ':' after key '{}'", key));
            }
            self.pos += 1;
            let val = self.parse_value()?;
            entries.push((key, val));
            self.skip_ws();
            if self.pos < self.bytes.len() && self.bytes[self.pos] == b',' {
                self.pos += 1;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn train_predict_and_json_roundtrip() {
        let mut rng = Rng::new(42);
        let mut xs = Vec::new();
        let mut ys = Vec::new();
        let mut ws = Vec::new();
        for i in 0..200 {
            let is_euk = i >= 100;
            let mut f = [0.0f64; NUM_FEATURES];
            for j in 0..NUM_FEATURES {
                f[j] = rng.next_f64() * 0.2;
            }
            f[IDX_CODING_DENSITY_300] = if is_euk {
                0.45 + 0.1 * rng.next_f64()
            } else {
                0.88 + 0.08 * rng.next_f64()
            };
            f[IDX_GC] = 0.45 + 0.1 * rng.next_f64();
            f[IDX_ENTROPY_4MER] = 0.90;
            xs.push(f);
            ys.push(is_euk);
            ws.push(1.0);
        }

        let model = EnsembleModel::train(&xs, &ys, &ws, NUM_UNIVERSAL_FEATURES, NUM_UNIVERSAL_FEATURES, 7);
        let json = model.to_json();
        let loaded = EnsembleModel::from_json(&json).expect("json roundtrip must succeed");

        let mut correct = 0usize;
        for (x, &y) in xs.iter().zip(ys.iter()) {
            let l1 = model.predict_non_prok_logit(x);
            let l2 = loaded.predict_non_prok_logit(x);
            assert!((l1 - l2).abs() < 1e-3, "roundtrip drift {} vs {}", l1, l2);
            if (l2 >= 0.0) == y {
                correct += 1;
            }
        }
        assert!(correct >= 195, "expected >=195/200, got {}", correct);
    }

    #[test]
    fn organelle_vs_at_rich_prokaryote() {
        let mut rng = Rng::new(99);
        let mut xs = Vec::new();
        let mut ys = Vec::new();
        let mut ws = Vec::new();
        for i in 0..120 {
            let is_euk = i >= 60;
            let mut f = [0.0f64; NUM_FEATURES];
            f[IDX_CODING_DENSITY_300] = if is_euk { 0.45 } else { 0.90 };
            f[IDX_GC] = 0.40 + 0.1 * rng.next_f64();
            f[IDX_ENTROPY_4MER] = 0.92;
            xs.push(f);
            ys.push(is_euk);
            ws.push(1.0);
        }
        let model = EnsembleModel::train(&xs, &ys, &ws, NUM_UNIVERSAL_FEATURES, NUM_UNIVERSAL_FEATURES, 11);

        // Yeast-like mitochondrial contig: 17% GC, low coding density under code 11, low 4-mer entropy.
        let mut mt_vals = [0.0f64; NUM_FEATURES];
        mt_vals[IDX_CODING_DENSITY_300] = 0.08;
        mt_vals[IDX_GC] = 0.17;
        mt_vals[IDX_ENTROPY_4MER] = 0.65;
        mt_vals[IDX_HOMOPOLYMER_5] = 0.22;
        let mt_feat = ContigFeatures {
            values: mt_vals,
            coding_density: 0.08,
            mean_orf_bp: 400.0,
            gc: 0.17,
            length: 80_000,
            valid_bases: 80_000,
            prok_structure: crate::prok_structure::ProkStructure::default(),
        };
        let mt_pred = model.predict(&mt_feat, None, 0.5);
        assert_eq!(mt_pred.class_label, ClassLabel::Organelle);
        assert!(mt_pred.prob_org > 0.70);

        // AT-rich bacterium (e.g., Clostridium / Fusobacterium): 28% GC, 90% coding density, high 4-mer entropy.
        let mut bac_vals = [0.0f64; NUM_FEATURES];
        bac_vals[IDX_CODING_DENSITY_300] = 0.90;
        bac_vals[IDX_GC] = 0.28;
        bac_vals[IDX_ENTROPY_4MER] = 0.89;
        bac_vals[IDX_HOMOPOLYMER_5] = 0.06;
        let bac_feat = ContigFeatures {
            values: bac_vals,
            coding_density: 0.90,
            mean_orf_bp: 950.0,
            gc: 0.28,
            length: 50_000,
            valid_bases: 50_000,
            prok_structure: crate::prok_structure::ProkStructure::default(),
        };
        let bac_pred = model.predict(&bac_feat, None, 0.5);
        assert_eq!(bac_pred.class_label, ClassLabel::Prokarya);
        assert!(bac_pred.prob_org < 0.05);

        // All-N gap scaffold must be classified as Unknown rather than Organelle.
        let tables = crate::features::KmerTables::build();
        let all_n_feat = crate::features::extract_features(&vec![b'N'; 5000], &tables);
        assert_eq!(all_n_feat.valid_bases, 0);
        let all_n_pred = model.predict(&all_n_feat, None, 0.5);
        assert_eq!(all_n_pred.class_label, ClassLabel::Unknown);
        assert!(!all_n_pred.class_label.is_non_prok());
        assert!((all_n_pred.prob_prok + all_n_pred.prob_euk + all_n_pred.prob_org - 1.0).abs() < 1e-6);
    }
}
