use crate::features::FeatureDataset;
use crate::markers::MarkerIndex;
use crate::rng::Rng;
use std::thread;

pub const HIDDEN_DIM: usize = 128;
pub const EMB_DIM: usize = 64;
const LEAKY_ALPHA: f32 = 0.1;
const LN_EPS: f32 = 1e-5;
const MARKER_MARGIN: f32 = 0.25;

/// Lightweight 2-layer MLP encoder (`D_in -> 128 (LayerNorm + LeakyReLU) -> 64 (L2-norm)`).
#[derive(Clone)]
pub struct ContrastiveEncoder {
    pub in_dim: usize,
    pub w1: Vec<f32>,    // [HIDDEN_DIM * in_dim]
    pub b1: Vec<f32>,    // [HIDDEN_DIM]
    pub gamma: Vec<f32>, // [HIDDEN_DIM]
    pub beta: Vec<f32>,  // [HIDDEN_DIM]
    pub w2: Vec<f32>,    // [EMB_DIM * HIDDEN_DIM]
    pub b2: Vec<f32>,    // [EMB_DIM]
}

struct Grads {
    w1: Vec<f32>,
    b1: Vec<f32>,
    gamma: Vec<f32>,
    beta: Vec<f32>,
    w2: Vec<f32>,
    b2: Vec<f32>,
}

impl Grads {
    fn zeros(in_dim: usize) -> Self {
        Self {
            w1: vec![0.0; HIDDEN_DIM * in_dim],
            b1: vec![0.0; HIDDEN_DIM],
            gamma: vec![0.0; HIDDEN_DIM],
            beta: vec![0.0; HIDDEN_DIM],
            w2: vec![0.0; EMB_DIM * HIDDEN_DIM],
            b2: vec![0.0; EMB_DIM],
        }
    }

    fn clear(&mut self) {
        self.w1.fill(0.0);
        self.b1.fill(0.0);
        self.gamma.fill(0.0);
        self.beta.fill(0.0);
        self.w2.fill(0.0);
        self.b2.fill(0.0);
    }

    fn add_assign(&mut self, other: &Self) {
        for (a, &b) in self.w1.iter_mut().zip(&other.w1) {
            *a += b;
        }
        for (a, &b) in self.b1.iter_mut().zip(&other.b1) {
            *a += b;
        }
        for (a, &b) in self.gamma.iter_mut().zip(&other.gamma) {
            *a += b;
        }
        for (a, &b) in self.beta.iter_mut().zip(&other.beta) {
            *a += b;
        }
        for (a, &b) in self.w2.iter_mut().zip(&other.w2) {
            *a += b;
        }
        for (a, &b) in self.b2.iter_mut().zip(&other.b2) {
            *a += b;
        }
    }

    fn scale(&mut self, s: f32) {
        for v in &mut self.w1 {
            *v *= s;
        }
        for v in &mut self.b1 {
            *v *= s;
        }
        for v in &mut self.gamma {
            *v *= s;
        }
        for v in &mut self.beta {
            *v *= s;
        }
        for v in &mut self.w2 {
            *v *= s;
        }
        for v in &mut self.b2 {
            *v *= s;
        }
    }

    fn l2_norm(&self) -> f32 {
        let mut sq = 0.0f32;
        for &v in &self.w1 {
            sq += v * v;
        }
        for &v in &self.b1 {
            sq += v * v;
        }
        for &v in &self.gamma {
            sq += v * v;
        }
        for &v in &self.beta {
            sq += v * v;
        }
        for &v in &self.w2 {
            sq += v * v;
        }
        for &v in &self.b2 {
            sq += v * v;
        }
        sq.sqrt()
    }
}

struct AdamState {
    m: Grads,
    v: Grads,
    step: usize,
}

impl AdamState {
    fn new(in_dim: usize) -> Self {
        Self {
            m: Grads::zeros(in_dim),
            v: Grads::zeros(in_dim),
            step: 0,
        }
    }

    fn update(&mut self, model: &mut ContrastiveEncoder, grads: &Grads, lr: f32, weight_decay: f32) {
        self.step += 1;
        let b1 = 0.9f32;
        let b2 = 0.999f32;
        let eps = 1e-8f32;
        let bc1 = 1.0 - b1.powi(self.step as i32);
        let bc2 = 1.0 - b2.powi(self.step as i32);
        let step_lr = lr * bc2.sqrt() / bc1;

        adam_slice(&mut model.w1, &mut self.m.w1, &mut self.v.w1, &grads.w1, step_lr, lr * weight_decay, b1, b2, eps);
        adam_slice(&mut model.b1, &mut self.m.b1, &mut self.v.b1, &grads.b1, step_lr, 0.0, b1, b2, eps);
        adam_slice(&mut model.gamma, &mut self.m.gamma, &mut self.v.gamma, &grads.gamma, step_lr, 0.0, b1, b2, eps);
        adam_slice(&mut model.beta, &mut self.m.beta, &mut self.v.beta, &grads.beta, step_lr, 0.0, b1, b2, eps);
        adam_slice(&mut model.w2, &mut self.m.w2, &mut self.v.w2, &grads.w2, step_lr, lr * weight_decay, b1, b2, eps);
        adam_slice(&mut model.b2, &mut self.m.b2, &mut self.v.b2, &grads.b2, step_lr, 0.0, b1, b2, eps);
    }
}

#[inline]
#[allow(clippy::too_many_arguments)]
fn adam_slice(
    params: &mut [f32],
    m: &mut [f32],
    v: &mut [f32],
    g: &[f32],
    step_lr: f32,
    wd_lr: f32,
    b1: f32,
    b2: f32,
    eps: f32,
) {
    let om1 = 1.0 - b1;
    let om2 = 1.0 - b2;
    for i in 0..params.len() {
        let gi = g[i];
        let mi = b1 * m[i] + om1 * gi;
        let vi = b2 * v[i] + om2 * gi * gi;
        m[i] = mi;
        v[i] = vi;
        params[i] -= wd_lr * params[i] + step_lr * mi / (vi.sqrt() + eps);
    }
}

/// Forward activations cached for one view sample during backpropagation.
struct SampleCache {
    u_hat: [f32; HIDDEN_DIM],
    inv_std: f32,
    ln_out: [f32; HIDDEN_DIM],
    act: [f32; HIDDEN_DIM],
    z: [f32; EMB_DIM],
    norm: f32,
}

impl Default for SampleCache {
    fn default() -> Self {
        Self {
            u_hat: [0.0; HIDDEN_DIM],
            inv_std: 1.0,
            ln_out: [0.0; HIDDEN_DIM],
            act: [0.0; HIDDEN_DIM],
            z: [0.0; EMB_DIM],
            norm: 1.0,
        }
    }
}

#[inline]
fn dot_slice(a: &[f32], b: &[f32]) -> f32 {
    let n = a.len();
    let mut s0 = 0.0f32;
    let mut s1 = 0.0f32;
    let mut s2 = 0.0f32;
    let mut s3 = 0.0f32;
    let mut i = 0;
    let n4 = n & !3;
    while i < n4 {
        s0 += a[i] * b[i];
        s1 += a[i + 1] * b[i + 1];
        s2 += a[i + 2] * b[i + 2];
        s3 += a[i + 3] * b[i + 3];
        i += 4;
    }
    let mut sum = (s0 + s1) + (s2 + s3);
    while i < n {
        sum += a[i] * b[i];
        i += 1;
    }
    sum
}

#[inline]
fn axpy_slice(dst: &mut [f32], src: &[f32], alpha: f32) {
    let n = dst.len();
    let mut i = 0;
    let n4 = n & !3;
    while i < n4 {
        dst[i] += alpha * src[i];
        dst[i + 1] += alpha * src[i + 1];
        dst[i + 2] += alpha * src[i + 2];
        dst[i + 3] += alpha * src[i + 3];
        i += 4;
    }
    while i < n {
        dst[i] += alpha * src[i];
        i += 1;
    }
}

/// Fixed number of deterministic backward-pass gradient tiles per mini-batch,
/// guaranteeing bit-for-bit identical weights across all `--threads` counts.
const GRAD_TILES: usize = 16;

impl ContrastiveEncoder {
    pub fn new(in_dim: usize, seed: u64) -> Self {
        let mut rng = Rng::from_seed(seed);
        let scale1 = (2.0 / (in_dim as f32)).sqrt();
        let scale2 = (1.0 / (HIDDEN_DIM as f32)).sqrt();

        let mut w1 = vec![0.0f32; HIDDEN_DIM * in_dim];
        for v in &mut w1 {
            *v = rng.next_normal_f32() * scale1;
        }
        let mut w2 = vec![0.0f32; EMB_DIM * HIDDEN_DIM];
        for v in &mut w2 {
            *v = rng.next_normal_f32() * scale2;
        }

        Self {
            in_dim,
            w1,
            b1: vec![0.0; HIDDEN_DIM],
            gamma: vec![1.0; HIDDEN_DIM],
            beta: vec![0.0; HIDDEN_DIM],
            w2,
            b2: vec![0.0; EMB_DIM],
        }
    }

    /// Forward pass for a single input vector, storing intermediate activations in `cache`.
    fn forward_one(&self, x: &[f32], cache: &mut SampleCache) {
        let d = self.in_dim;
        let mut u = [0.0f32; HIDDEN_DIM];
        let mut mean = 0.0f32;
        for h in 0..HIDDEN_DIM {
            let row = &self.w1[h * d..(h + 1) * d];
            let val = self.b1[h] + dot_slice(row, x);
            u[h] = val;
            mean += val;
        }
        mean /= HIDDEN_DIM as f32;

        let mut var = 0.0f32;
        for h in 0..HIDDEN_DIM {
            let diff = u[h] - mean;
            var += diff * diff;
        }
        var /= HIDDEN_DIM as f32;
        let inv_std = (var + LN_EPS).sqrt().recip();
        cache.inv_std = inv_std;

        for h in 0..HIDDEN_DIM {
            let uh = (u[h] - mean) * inv_std;
            let lo = self.gamma[h] * uh + self.beta[h];
            cache.u_hat[h] = uh;
            cache.ln_out[h] = lo;
            cache.act[h] = if lo >= 0.0 { lo } else { LEAKY_ALPHA * lo };
        }

        let mut y = [0.0f32; EMB_DIM];
        let mut sq = 0.0f32;
        for e in 0..EMB_DIM {
            let row = &self.w2[e * HIDDEN_DIM..(e + 1) * HIDDEN_DIM];
            let val = self.b2[e] + dot_slice(row, &cache.act);
            y[e] = val;
            sq += val * val;
        }
        let norm = (sq + 1e-12).sqrt();
        let inv_norm = norm.recip();
        cache.norm = norm;
        for e in 0..EMB_DIM {
            cache.z[e] = y[e] * inv_norm;
        }
    }

    /// Evaluates InfoNCE (NT-Xent) loss and accumulates analytical gradients for one mini-batch
    /// of `2B` paired views (`(2b, 2b+1)` are positive views of the same contig).
    #[cfg(test)]
    fn batch_infonce_grad(
        &self,
        xs: &[&[f32]],
        contig_ids: &[usize],
        tau: f32,
        markers: &MarkerIndex,
        grads: &mut Grads,
    ) -> f32 {
        let mut tile_grads: Vec<Grads> = (0..GRAD_TILES.min(xs.len().max(1)))
            .map(|_| Grads::zeros(self.in_dim))
            .collect();
        self.batch_infonce_grad_tiled(xs, contig_ids, tau, markers, 1, &mut tile_grads, grads)
    }

    /// Evaluates InfoNCE (NT-Xent) loss and analytical gradients for one mini-batch using a fixed
    /// number of deterministic tiles (`GRAD_TILES`) reduced in fixed index order so results are
    /// bit-for-bit identical across any thread count.
    #[allow(clippy::too_many_arguments)]
    fn batch_infonce_grad_tiled(
        &self,
        xs: &[&[f32]],
        contig_ids: &[usize],
        tau: f32,
        markers: &MarkerIndex,
        threads: usize,
        tile_grads: &mut [Grads],
        grads: &mut Grads,
    ) -> f32 {
        let m = xs.len();
        debug_assert!(m >= 2 && m % 2 == 0);
        let inv_tau = 1.0 / tau;
        let inv_m = 1.0 / (m as f32);
        let use_markers = !markers.is_empty();
        let n_threads = threads.max(1);

        // 1. Forward pass over all 2B views (independent per view).
        let mut caches: Vec<SampleCache> = (0..m).map(|_| SampleCache::default()).collect();
        if n_threads == 1 || m < 16 {
            for p in 0..m {
                self.forward_one(xs[p], &mut caches[p]);
            }
        } else {
            let nw = n_threads.min(m);
            let chunk = (m + nw - 1) / nw;
            thread::scope(|sc| {
                let mut rem = caches.as_mut_slice();
                for t in 0..nw {
                    let start = t * chunk;
                    if start >= m {
                        break;
                    }
                    let end = (start + chunk).min(m);
                    let (sl, rest) = rem.split_at_mut(end - start);
                    rem = rest;
                    sc.spawn(move || {
                        for (li, p) in (start..end).enumerate() {
                            self.forward_one(xs[p], &mut sl[li]);
                        }
                    });
                }
            });
        }

        // 2. Pairwise scaled cosine similarity softmax rows and per-view InfoNCE loss.
        let mut g_s = vec![0.0f32; m * m];
        let mut row_losses = vec![0.0f64; m];
        let eval_softmax_row = |p: usize, g_row: &mut [f32]| -> f64 {
            let zp = &caches[p].z;
            let cp = contig_ids[p];
            let mut max_s = f32::NEG_INFINITY;
            for q in 0..m {
                if q == p {
                    g_row[q] = 0.0;
                    continue;
                }
                let mut cos = dot_slice(zp, &caches[q].z);
                if use_markers && (p ^ 1) != q && markers.has_conflict(cp, contig_ids[q]) {
                    cos += MARKER_MARGIN;
                }
                let s = cos * inv_tau;
                g_row[q] = s;
                if s > max_s {
                    max_s = s;
                }
            }
            let pos = p ^ 1;
            let pos_s = g_row[pos] as f64;
            let mut sum_exp = 0.0f64;
            for q in 0..m {
                if q != p {
                    let e = ((g_row[q] - max_s) as f64).exp();
                    g_row[q] = e as f32;
                    sum_exp += e;
                }
            }
            let log_denom = (max_s as f64) + sum_exp.ln();
            let inv_denom = sum_exp.recip() as f32;
            let scale = inv_m * inv_tau;
            for q in 0..m {
                if q != p {
                    let prob = g_row[q] * inv_denom;
                    let target = if q == pos { 1.0 } else { 0.0 };
                    g_row[q] = (prob - target) * scale;
                }
            }
            -pos_s + log_denom
        };

        if n_threads == 1 || m < 16 {
            for p in 0..m {
                row_losses[p] = eval_softmax_row(p, &mut g_s[p * m..(p + 1) * m]);
            }
        } else {
            let nw = n_threads.min(m);
            let chunk = (m + nw - 1) / nw;
            thread::scope(|sc| {
                let mut g_rem = g_s.as_mut_slice();
                let mut l_rem = row_losses.as_mut_slice();
                for t in 0..nw {
                    let start = t * chunk;
                    if start >= m {
                        break;
                    }
                    let end = (start + chunk).min(m);
                    let cnt = end - start;
                    let (g_sl, g_rest) = g_rem.split_at_mut(cnt * m);
                    g_rem = g_rest;
                    let (l_sl, l_rest) = l_rem.split_at_mut(cnt);
                    l_rem = l_rest;
                    let eval_row = &eval_softmax_row;
                    sc.spawn(move || {
                        for (li, p) in (start..end).enumerate() {
                            l_sl[li] = eval_row(p, &mut g_sl[li * m..(li + 1) * m]);
                        }
                    });
                }
            });
        }
        let loss_sum: f64 = row_losses.iter().sum();

        // 3. Backpropagate dL/dZ over fixed deterministic sample tiles, then reduce tiles in index order.
        let d = self.in_dim;
        let inv_h = 1.0 / (HIDDEN_DIM as f32);
        let n_tiles = GRAD_TILES.min(m).min(tile_grads.len()).max(1);
        let eval_tile = |tile_idx: usize, g: &mut Grads| {
            g.clear();
            let t_start = (tile_idx * m) / n_tiles;
            let t_end = ((tile_idx + 1) * m) / n_tiles;
            let mut g_z = [0.0f32; EMB_DIM];
            let mut g_y = [0.0f32; EMB_DIM];
            let mut g_a = [0.0f32; HIDDEN_DIM];
            let mut dxhat = [0.0f32; HIDDEN_DIM];

            for p in t_start..t_end {
                g_z.fill(0.0);
                for q in 0..m {
                    if q != p {
                        let coeff = g_s[p * m + q] + g_s[q * m + p];
                        axpy_slice(&mut g_z, &caches[q].z, coeff);
                    }
                }

                let cache = &caches[p];
                let dot_gz_z = dot_slice(&g_z, &cache.z);
                let inv_norm = cache.norm.recip();
                for e in 0..EMB_DIM {
                    g_y[e] = (g_z[e] - dot_gz_z * cache.z[e]) * inv_norm;
                }

                // Linear2 backward.
                g_a.fill(0.0);
                for e in 0..EMB_DIM {
                    let gy = g_y[e];
                    g.b2[e] += gy;
                    let w2_row = &self.w2[e * HIDDEN_DIM..(e + 1) * HIDDEN_DIM];
                    let gw2_row = &mut g.w2[e * HIDDEN_DIM..(e + 1) * HIDDEN_DIM];
                    axpy_slice(gw2_row, &cache.act, gy);
                    axpy_slice(&mut g_a, w2_row, gy);
                }

                // LeakyReLU + LayerNorm backward.
                let mut sum_dxhat = 0.0f32;
                let mut sum_dxhat_uhat = 0.0f32;
                for h in 0..HIDDEN_DIM {
                    let g_ln = if cache.ln_out[h] >= 0.0 {
                        g_a[h]
                    } else {
                        LEAKY_ALPHA * g_a[h]
                    };
                    g.gamma[h] += g_ln * cache.u_hat[h];
                    g.beta[h] += g_ln;
                    let dx = g_ln * self.gamma[h];
                    dxhat[h] = dx;
                    sum_dxhat += dx;
                    sum_dxhat_uhat += dx * cache.u_hat[h];
                }

                let factor = cache.inv_std * inv_h;
                let x = xs[p];
                for h in 0..HIDDEN_DIM {
                    let g_u = factor
                        * ((HIDDEN_DIM as f32) * dxhat[h]
                            - sum_dxhat
                            - cache.u_hat[h] * sum_dxhat_uhat);
                    g.b1[h] += g_u;
                    let gw1_row = &mut g.w1[h * d..(h + 1) * d];
                    axpy_slice(gw1_row, x, g_u);
                }
            }
        };

        if n_threads == 1 || n_tiles == 1 {
            for k in 0..n_tiles {
                eval_tile(k, &mut tile_grads[k]);
            }
        } else {
            let nw = n_threads.min(n_tiles);
            let t_chunk = (n_tiles + nw - 1) / nw;
            thread::scope(|sc| {
                let mut rem = &mut tile_grads[..n_tiles];
                for w in 0..nw {
                    let start = w * t_chunk;
                    if start >= n_tiles {
                        break;
                    }
                    let end = (start + t_chunk).min(n_tiles);
                    let (sl, rest) = rem.split_at_mut(end - start);
                    rem = rest;
                    let eval_t = &eval_tile;
                    sc.spawn(move || {
                        for (li, tile_idx) in (start..end).enumerate() {
                            eval_t(tile_idx, &mut sl[li]);
                        }
                    });
                }
            });
        }

        grads.clear();
        for g in &tile_grads[..n_tiles] {
            grads.add_assign(g);
        }

        (loss_sum * (inv_m as f64)) as f32
    }

    /// Encodes all contigs in `ds` in parallel, returning `[N * EMB_DIM]` L2-normalized embeddings.
    pub fn encode_all(&self, ds: &FeatureDataset, threads: usize) -> Vec<f32> {
        let n = ds.n_contigs;
        let d = self.in_dim;
        let mut out = vec![0.0f32; n * EMB_DIM];
        if n == 0 {
            return out;
        }
        let n_threads = threads.max(1).min(n);
        let chunk = (n + n_threads - 1) / n_threads;

        thread::scope(|sc| {
            let mut rem = out.as_mut_slice();
            let feats = &ds.features;
            for t in 0..n_threads {
                let start = t * chunk;
                if start >= n {
                    break;
                }
                let end = (start + chunk).min(n);
                let (sl, rest) = rem.split_at_mut((end - start) * EMB_DIM);
                rem = rest;
                sc.spawn(move || {
                    let mut cache = SampleCache::default();
                    for (li, i) in (start..end).enumerate() {
                        let x = &feats[i * d..(i + 1) * d];
                        self.forward_one(x, &mut cache);
                        sl[li * EMB_DIM..(li + 1) * EMB_DIM].copy_from_slice(&cache.z);
                    }
                });
            }
        });
        out
    }
}

pub struct TrainConfig {
    pub epochs: usize,
    pub batch_size: usize,
    pub temperature: f32,
    pub lr: f32,
    pub weight_decay: f32,
    pub seed: u64,
    pub threads: usize,
}

/// Trains a `ContrastiveEncoder` using synchronous data-parallel mini-batch InfoNCE (NT-Xent).
/// Returns `(trained_encoder, final_epoch_avg_loss)`.
pub fn train_contrastive_encoder(
    ds: &FeatureDataset,
    markers: &MarkerIndex,
    cfg: &TrainConfig,
) -> (ContrastiveEncoder, f32) {
    let mut model = ContrastiveEncoder::new(ds.feat_dim, cfg.seed);
    let n_train = ds.train_indices.len();
    if n_train < 4 || cfg.epochs == 0 {
        return (model, 0.0);
    }

    let n_threads = cfg.threads.max(1);
    let bs = cfg.batch_size.clamp(16, (n_train / 2).max(16));
    let n_views = ds.n_views;
    let d = ds.feat_dim;

    let mut adam = AdamState::new(d);
    let mut order: Vec<usize> = (0..n_train).collect();
    let mut rng = Rng::from_seed(cfg.seed ^ 0xa076_1d64_78bd_642f);

    let total_batches_per_epoch = (n_train / bs).max(1);
    let steps_per_epoch = total_batches_per_epoch;
    let total_steps = (cfg.epochs * steps_per_epoch).max(1);
    let mut global_step = 0usize;
    let mut final_loss = 0.0f32;

    let mut agg_grads = Grads::zeros(d);
    let mut tile_grads: Vec<Grads> = (0..GRAD_TILES).map(|_| Grads::zeros(d)).collect();
    let mut xs: Vec<&[f32]> = Vec::with_capacity(bs * 2);
    let mut cids: Vec<usize> = Vec::with_capacity(bs * 2);

    for _epoch in 0..cfg.epochs {
        rng.shuffle(&mut order);

        // Pre-sample two distinct augmented view indices (v1, v2) per training contig deterministically.
        let mut view_pairs: Vec<(usize, usize)> = Vec::with_capacity(n_train);
        for _ in 0..n_train {
            let v1 = rng.gen_range_usize(n_views);
            let mut v2 = rng.gen_range_usize(n_views - 1);
            if v2 >= v1 {
                v2 += 1;
            }
            view_pairs.push((v1, v2));
        }

        let mut epoch_loss_sum = 0.0f64;
        let mut epoch_batches = 0usize;

        for batch_idx in 0..total_batches_per_epoch {
            let b_start = batch_idx * bs;
            let b_end = (b_start + bs).min(n_train);
            xs.clear();
            cids.clear();
            for slot in b_start..b_end {
                let ti = order[slot];
                let (v1, v2) = view_pairs[slot];
                let cid = ds.train_indices[ti];
                let off1 = (ti * n_views + v1) * d;
                let off2 = (ti * n_views + v2) * d;
                xs.push(&ds.views[off1..off1 + d]);
                xs.push(&ds.views[off2..off2 + d]);
                cids.push(cid);
                cids.push(cid);
            }

            let loss = model.batch_infonce_grad_tiled(
                &xs,
                &cids,
                cfg.temperature,
                markers,
                n_threads,
                &mut tile_grads,
                &mut agg_grads,
            );
            epoch_loss_sum += loss as f64;
            epoch_batches += 1;

            // Global gradient norm clipping for stability.
            let gnorm = agg_grads.l2_norm();
            if gnorm > 5.0 {
                agg_grads.scale(5.0 / gnorm);
            }

            // Cosine learning rate decay from cfg.lr to 0.05 * cfg.lr.
            let progress = (global_step as f32) / (total_steps as f32);
            let cos_fac = 0.5 * (1.0 + (std::f32::consts::PI * progress).cos());
            let lr = cfg.lr * (0.05 + 0.95 * cos_fac);
            adam.update(&mut model, &agg_grads, lr, cfg.weight_decay);

            global_step += 1;
        }

        final_loss = (epoch_loss_sum / (epoch_batches.max(1) as f64)) as f32;
    }

    (model, final_loss)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn infonce_analytical_grad_matches_finite_diff() {
        let in_dim = 12;
        let model = ContrastiveEncoder::new(in_dim, 12345);
        let mut rng = Rng::from_seed(999);
        let n_views = 8; // 4 pairs
        let mut data = vec![0.0f32; n_views * in_dim];
        for v in &mut data {
            *v = rng.next_normal_f32() * 0.5;
        }
        let xs: Vec<&[f32]> = (0..n_views)
            .map(|i| &data[i * in_dim..(i + 1) * in_dim])
            .collect();
        let cids = vec![0, 0, 1, 1, 2, 2, 3, 3];
        let conflicts = MarkerIndex::empty(4);
        let tau = 0.15;

        let mut grads = Grads::zeros(in_dim);
        let _loss = model.batch_infonce_grad(&xs, &cids, tau, &conflicts, &mut grads);

        let eps = 3e-3f32;
        let mut dummy = Grads::zeros(in_dim);

        // Spot-check W1, gamma, W2 parameters against central finite differences.
        for &idx in &[0usize, 17, 63, 120] {
            let mut m_plus = model.clone();
            m_plus.w1[idx] += eps;
            let lp = m_plus.batch_infonce_grad(&xs, &cids, tau, &conflicts, &mut dummy);

            let mut m_minus = model.clone();
            m_minus.w1[idx] -= eps;
            let lm = m_minus.batch_infonce_grad(&xs, &cids, tau, &conflicts, &mut dummy);

            let num = (lp - lm) / (2.0 * eps);
            let ana = grads.w1[idx];
            let err = (num - ana).abs() / (num.abs().max(ana.abs()).max(1e-2));
            assert!(
                err < 3e-2,
                "W1[{}] grad mismatch: num={} ana={} rel_err={}",
                idx,
                num,
                ana,
                err
            );
        }

        for &idx in &[0usize, 31, 95] {
            let mut m_plus = model.clone();
            m_plus.gamma[idx] += eps;
            let lp = m_plus.batch_infonce_grad(&xs, &cids, tau, &conflicts, &mut dummy);

            let mut m_minus = model.clone();
            m_minus.gamma[idx] -= eps;
            let lm = m_minus.batch_infonce_grad(&xs, &cids, tau, &conflicts, &mut dummy);

            let num = (lp - lm) / (2.0 * eps);
            let ana = grads.gamma[idx];
            let err = (num - ana).abs() / (num.abs().max(ana.abs()).max(1e-2));
            assert!(
                err < 3e-2,
                "gamma[{}] grad mismatch: num={} ana={} rel_err={}",
                idx,
                num,
                ana,
                err
            );
        }

        for &idx in &[0usize, 100, 511] {
            let mut m_plus = model.clone();
            m_plus.w2[idx] += eps;
            let lp = m_plus.batch_infonce_grad(&xs, &cids, tau, &conflicts, &mut dummy);

            let mut m_minus = model.clone();
            m_minus.w2[idx] -= eps;
            let lm = m_minus.batch_infonce_grad(&xs, &cids, tau, &conflicts, &mut dummy);

            let num = (lp - lm) / (2.0 * eps);
            let ana = grads.w2[idx];
            let err = (num - ana).abs() / (num.abs().max(ana.abs()).max(1e-2));
            assert!(
                err < 3e-2,
                "W2[{}] grad mismatch: num={} ana={} rel_err={}",
                idx,
                num,
                ana,
                err
            );
        }
    }
}
