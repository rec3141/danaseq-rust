use crate::features::{FeatureDataset, TNF_DIM};
use std::collections::HashMap;
use std::thread;

pub const HIDDEN_DIM: usize = 128;
pub const EMB_DIM: usize = 64;
const LEAKY_SLOPE: f32 = 0.01;
const LN_EPS: f32 = 1e-5;
const NORM_EPS: f32 = 1e-8;

/// Deterministic SplitMix64 + Xoshiro256++ PRNG for reproducible training and clustering.
#[derive(Clone)]
pub struct Rng {
    s: [u64; 4],
}

impl Rng {
    pub fn from_seed(mut seed: u64) -> Self {
        let mut next_sm = || -> u64 {
            seed = seed.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut z = seed;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            z ^ (z >> 31)
        };
        Self {
            s: [next_sm(), next_sm(), next_sm(), next_sm()],
        }
    }

    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        let res = (self.s[0].wrapping_add(self.s[3]))
            .rotate_left(23)
            .wrapping_add(self.s[0]);
        let t = self.s[1] << 17;
        self.s[2] ^= self.s[0];
        self.s[3] ^= self.s[1];
        self.s[1] ^= self.s[2];
        self.s[0] ^= self.s[3];
        self.s[2] ^= t;
        self.s[3] = self.s[3].rotate_left(45);
        res
    }

    #[inline]
    pub fn next_usize(&mut self, bound: usize) -> usize {
        (self.next_u64() % (bound as u64)) as usize
    }

    #[inline]
    pub fn next_f32(&mut self) -> f32 {
        ((self.next_u64() >> 40) as f32) * (1.0 / 16_777_216.0)
    }

    /// Approximate standard normal N(0, 1) via Irwin-Hall sum of 6 uniforms.
    #[inline]
    pub fn next_normal(&mut self) -> f32 {
        let s = self.next_f32()
            + self.next_f32()
            + self.next_f32()
            + self.next_f32()
            + self.next_f32()
            + self.next_f32();
        (s - 3.0) * 1.414_213_5
    }

    pub fn shuffle<T>(&mut self, slice: &mut [T]) {
        for i in (1..slice.len()).rev() {
            let j = self.next_usize(i + 1);
            slice.swap(i, j);
        }
    }
}

/// Two-layer MLP contrastive encoder: D_in -> 128 (LayerNorm + LeakyReLU) -> 64 (L2-normalized).
pub struct ContrastiveMlp {
    pub d_in: usize,
    pub w1: Vec<f32>,     // [HIDDEN_DIM * d_in]
    pub b1: Vec<f32>,     // [HIDDEN_DIM]
    pub gamma1: Vec<f32>, // [HIDDEN_DIM]
    pub beta1: Vec<f32>,  // [HIDDEN_DIM]
    pub w2: Vec<f32>,     // [EMB_DIM * HIDDEN_DIM]
    pub b2: Vec<f32>,     // [EMB_DIM]
}

struct Grads {
    w1: Vec<f32>,
    b1: Vec<f32>,
    gamma1: Vec<f32>,
    beta1: Vec<f32>,
    w2: Vec<f32>,
    b2: Vec<f32>,
}

impl Grads {
    fn zeros(d_in: usize) -> Self {
        Self {
            w1: vec![0.0; HIDDEN_DIM * d_in],
            b1: vec![0.0; HIDDEN_DIM],
            gamma1: vec![0.0; HIDDEN_DIM],
            beta1: vec![0.0; HIDDEN_DIM],
            w2: vec![0.0; EMB_DIM * HIDDEN_DIM],
            b2: vec![0.0; EMB_DIM],
        }
    }

    fn zero_out(&mut self) {
        self.w1.fill(0.0);
        self.b1.fill(0.0);
        self.gamma1.fill(0.0);
        self.beta1.fill(0.0);
        self.w2.fill(0.0);
        self.b2.fill(0.0);
    }

    fn add_assign(&mut self, other: &Grads) {
        for (a, &b) in self.w1.iter_mut().zip(&other.w1) {
            *a += b;
        }
        for (a, &b) in self.b1.iter_mut().zip(&other.b1) {
            *a += b;
        }
        for (a, &b) in self.gamma1.iter_mut().zip(&other.gamma1) {
            *a += b;
        }
        for (a, &b) in self.beta1.iter_mut().zip(&other.beta1) {
            *a += b;
        }
        for (a, &b) in self.w2.iter_mut().zip(&other.w2) {
            *a += b;
        }
        for (a, &b) in self.b2.iter_mut().zip(&other.b2) {
            *a += b;
        }
    }
}

struct RowCache {
    n1: [f32; HIDDEN_DIM],
    inv_std1: f32,
    h1: [f32; HIDDEN_DIM],
    lrelu_slope: [f32; HIDDEN_DIM],
    out_norm_inv: f32,
    out: [f32; EMB_DIM],
}

impl Default for RowCache {
    fn default() -> Self {
        Self {
            n1: [0.0; HIDDEN_DIM],
            inv_std1: 1.0,
            h1: [0.0; HIDDEN_DIM],
            lrelu_slope: [1.0; HIDDEN_DIM],
            out_norm_inv: 1.0,
            out: [0.0; EMB_DIM],
        }
    }
}

#[inline]
fn dot_f32(a: &[f32], b: &[f32]) -> f32 {
    let n = a.len().min(b.len());
    let mut s0 = 0.0f32;
    let mut s1 = 0.0f32;
    let mut s2 = 0.0f32;
    let mut s3 = 0.0f32;
    let mut i = 0usize;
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

impl ContrastiveMlp {
    pub fn new(d_in: usize, seed: u64) -> Self {
        let mut rng = Rng::from_seed(seed);
        let scale1 = (2.0 / (d_in as f32)).sqrt();
        let scale2 = (1.0 / (HIDDEN_DIM as f32)).sqrt();
        let mut w1 = vec![0.0f32; HIDDEN_DIM * d_in];
        for v in &mut w1 {
            *v = (rng.next_f32() * 2.0 - 1.0) * scale1;
        }
        let mut w2 = vec![0.0f32; EMB_DIM * HIDDEN_DIM];
        for v in &mut w2 {
            *v = (rng.next_f32() * 2.0 - 1.0) * scale2;
        }
        Self {
            d_in,
            w1,
            b1: vec![0.0; HIDDEN_DIM],
            gamma1: vec![1.0; HIDDEN_DIM],
            beta1: vec![0.0; HIDDEN_DIM],
            w2,
            b2: vec![0.0; EMB_DIM],
        }
    }

    #[inline]
    fn forward_row(&self, x: &[f32], cache: &mut RowCache) {
        let mut z1 = [0.0f32; HIDDEN_DIM];
        let mut sum = 0.0f32;
        for j in 0..HIDDEN_DIM {
            let row = &self.w1[j * self.d_in..(j + 1) * self.d_in];
            let v = dot_f32(row, x) + self.b1[j];
            z1[j] = v;
            sum += v;
        }
        let mean = sum / (HIDDEN_DIM as f32);
        let mut var = 0.0f32;
        for j in 0..HIDDEN_DIM {
            let d = z1[j] - mean;
            var += d * d;
        }
        let inv_std = 1.0 / (var / (HIDDEN_DIM as f32) + LN_EPS).sqrt();
        cache.inv_std1 = inv_std;

        for j in 0..HIDDEN_DIM {
            let n = (z1[j] - mean) * inv_std;
            cache.n1[j] = n;
            let y = self.gamma1[j] * n + self.beta1[j];
            if y > 0.0 {
                cache.h1[j] = y;
                cache.lrelu_slope[j] = 1.0;
            } else {
                cache.h1[j] = LEAKY_SLOPE * y;
                cache.lrelu_slope[j] = LEAKY_SLOPE;
            }
        }

        let mut e = [0.0f32; EMB_DIM];
        let mut norm2 = 0.0f32;
        for j in 0..EMB_DIM {
            let row = &self.w2[j * HIDDEN_DIM..(j + 1) * HIDDEN_DIM];
            let v = dot_f32(row, &cache.h1) + self.b2[j];
            e[j] = v;
            norm2 += v * v;
        }
        let inv_norm = 1.0 / (norm2.sqrt() + NORM_EPS);
        cache.out_norm_inv = inv_norm;
        for j in 0..EMB_DIM {
            cache.out[j] = e[j] * inv_norm;
        }
    }

    #[inline]
    fn backward_row(&self, x: &[f32], cache: &RowCache, d_out: &[f32; EMB_DIM], g: &mut Grads) {
        // Backprop through L2 normalization: out = e * inv_norm.
        let dot = dot_f32(d_out, &cache.out);
        let mut de = [0.0f32; EMB_DIM];
        for j in 0..EMB_DIM {
            de[j] = (d_out[j] - dot * cache.out[j]) * cache.out_norm_inv;
            g.b2[j] += de[j];
        }

        let mut dh1 = [0.0f32; HIDDEN_DIM];
        for j in 0..EMB_DIM {
            let dej = de[j];
            let w2_row = &self.w2[j * HIDDEN_DIM..(j + 1) * HIDDEN_DIM];
            let gw2_row = &mut g.w2[j * HIDDEN_DIM..(j + 1) * HIDDEN_DIM];
            for k in 0..HIDDEN_DIM {
                gw2_row[k] += dej * cache.h1[k];
                dh1[k] += dej * w2_row[k];
            }
        }

        // Backprop through LeakyReLU and LayerNorm.
        let mut dn = [0.0f32; HIDDEN_DIM];
        let mut sum_dn = 0.0f32;
        let mut sum_dn_n = 0.0f32;
        for k in 0..HIDDEN_DIM {
            let dy = dh1[k] * cache.lrelu_slope[k];
            g.beta1[k] += dy;
            g.gamma1[k] += dy * cache.n1[k];
            let dnk = dy * self.gamma1[k];
            dn[k] = dnk;
            sum_dn += dnk;
            sum_dn_n += dnk * cache.n1[k];
        }
        let mean_dn = sum_dn / (HIDDEN_DIM as f32);
        let mean_dn_n = sum_dn_n / (HIDDEN_DIM as f32);

        for k in 0..HIDDEN_DIM {
            let dzk = cache.inv_std1 * (dn[k] - mean_dn - cache.n1[k] * mean_dn_n);
            g.b1[k] += dzk;
            let gw1_row = &mut g.w1[k * self.d_in..(k + 1) * self.d_in];
            for d in 0..self.d_in {
                gw1_row[d] += dzk * x[d];
            }
        }
    }

    /// Computes L2-normalized 64-d embeddings for all N rows in parallel.
    pub fn embed_all(&self, x: &[f32], n: usize, threads: usize) -> Vec<f32> {
        let mut out = vec![0.0f32; n * EMB_DIM];
        if n == 0 {
            return out;
        }
        let n_threads = threads.max(1).min(n);
        let chunk = (n + n_threads - 1) / n_threads;
        thread::scope(|s| {
            let mut rem = out.as_mut_slice();
            for t in 0..n_threads {
                let start = t * chunk;
                if start >= n {
                    break;
                }
                let end = (start + chunk).min(n);
                let (slice, rest) = rem.split_at_mut((end - start) * EMB_DIM);
                rem = rest;
                s.spawn(move || {
                    let mut cache = RowCache::default();
                    for (local_i, i) in (start..end).enumerate() {
                        let row = &x[i * self.d_in..(i + 1) * self.d_in];
                        self.forward_row(row, &mut cache);
                        slice[local_i * EMB_DIM..(local_i + 1) * EMB_DIM]
                            .copy_from_slice(&cache.out);
                    }
                });
            }
        });
        out
    }

    /// Trains the encoder with self-supervised must-link cosine attraction (`1 - cos`)
    /// and divergent/marker-conflict cannot-link cosine margin repulsion.
    pub fn train(
        &mut self,
        ds: &FeatureDataset,
        marker_conflicts: &[(usize, usize)],
        epochs: usize,
        seed: u64,
        threads: usize,
    ) -> f32 {
        let n_ml = ds.ml_parent.len();
        let n = ds.n_contigs;
        if n_ml < 4 || n < 4 || epochs == 0 {
            return 0.0;
        }

        let b_ml = n_ml.min(128).max(8);
        let b_cl = n.min(128).max(8);
        let b_total = 2 * b_ml + 2 * b_cl;
        let d_in = self.d_in;

        let mut rng = Rng::from_seed(seed ^ 0xA5A5_5A5A_1234_5678);
        let mut perm: Vec<usize> = (0..n_ml).collect();

        // AdamW state mirrors parameter layout.
        let mut m = Grads::zeros(d_in);
        let mut v = Grads::zeros(d_in);
        let mut total_g = Grads::zeros(d_in);

        let max_steps_per_epoch = 180usize;
        let steps_per_epoch = (n_ml / b_ml).max(1).min(max_steps_per_epoch);
        let total_steps = (epochs * steps_per_epoch).max(1);
        let lr_max = 3.0e-3f32;
        let lr_min = 3.0e-4f32;
        let weight_decay = 1.0e-4f32;
        let cl_margin = 0.0f32;
        let ml_weight = 1.0f32;
        let cl_weight = 1.5f32;
        let depth_dim = d_in.saturating_sub(ds.depth_start).max(1);
        let depth_jitter_std = 0.06f32 / (depth_dim as f32).sqrt();

        // Partition backward gradient accumulation into a fixed number of slices
        // independent of worker thread count so f32 reduction order is bit-identical
        // across any `--threads` setting.
        const GRAD_CHUNKS: usize = 8;
        let n_threads = threads.max(1).min(GRAD_CHUNKS);
        let mut xb = vec![0.0f32; b_total * d_in];
        let mut batch_parents = vec![0usize; b_ml];
        let mut ib_pairs: Vec<(usize, usize)> = Vec::with_capacity(b_ml * b_ml / 2);
        let mut caches: Vec<RowCache> = (0..b_total).map(|_| RowCache::default()).collect();
        let mut d_outs: Vec<[f32; EMB_DIM]> = vec![[0.0f32; EMB_DIM]; b_total];
        let mut chunk_grads: Vec<Grads> = (0..GRAD_CHUNKS).map(|_| Grads::zeros(d_in)).collect();
        let mut step = 0usize;
        let mut last_loss = 0.0f32;

        for _ep in 0..epochs {
            rng.shuffle(&mut perm);
            let mut s_idx = 0usize;
            let mut ep_steps = 0usize;
            while s_idx < n_ml && ep_steps < max_steps_per_epoch {
                let cur_ml = if s_idx + b_ml <= n_ml {
                    b_ml
                } else if s_idx == 0 {
                    n_ml
                } else {
                    break;
                };
                ep_steps += 1;
                let cur_total = 2 * cur_ml + 2 * b_cl;

                // Pack must-link split pairs [0..cur_ml) = left, [cur_ml..2*cur_ml) = right.
                // Scale depth jitter inversely with sqrt(depth_dim) so multi-sample depth
                // profiles remain sharp while still preventing scalar depth memorization.
                for i in 0..cur_ml {
                    let pid = perm[s_idx + i];
                    batch_parents[i] = ds.ml_parent[pid];
                    {
                        let dst_l = &mut xb[i * d_in..(i + 1) * d_in];
                        dst_l.copy_from_slice(&ds.ml_left[pid * d_in..(pid + 1) * d_in]);
                        for d in ds.depth_start..d_in {
                            dst_l[d] += depth_jitter_std * rng.next_normal();
                        }
                    }
                    {
                        let dst_r = &mut xb[(cur_ml + i) * d_in..(cur_ml + i + 1) * d_in];
                        dst_r.copy_from_slice(&ds.ml_right[pid * d_in..(pid + 1) * d_in]);
                        for d in ds.depth_start..d_in {
                            dst_r[d] += depth_jitter_std * rng.next_normal();
                        }
                    }
                }

                // Pack explicit cannot-link pairs [2*cur_ml .. 2*cur_ml + 2*b_cl).
                let cl_base = 2 * cur_ml;
                for i in 0..b_cl {
                    let (u, w) = if !marker_conflicts.is_empty() && i % 4 == 0 {
                        marker_conflicts[rng.next_usize(marker_conflicts.len())]
                    } else {
                        sample_divergent_pair(ds, &mut rng)
                    };
                    let dst_u = &mut xb[(cl_base + 2 * i) * d_in..(cl_base + 2 * i + 1) * d_in];
                    dst_u.copy_from_slice(&ds.x[u * d_in..(u + 1) * d_in]);
                    let dst_w =
                        &mut xb[(cl_base + 2 * i + 1) * d_in..(cl_base + 2 * i + 2) * d_in];
                    dst_w.copy_from_slice(&ds.x[w * d_in..(w + 1) * d_in]);
                }

                // Forward pass across batch in parallel.
                let chunk = (cur_total + n_threads - 1) / n_threads;
                thread::scope(|sc| {
                    let mut rem = &mut caches[..cur_total];
                    for t in 0..n_threads {
                        let start = t * chunk;
                        if start >= cur_total {
                            break;
                        }
                        let end = (start + chunk).min(cur_total);
                        let (sl, rest) = rem.split_at_mut(end - start);
                        rem = rest;
                        let xb_ref = &xb[start * d_in..end * d_in];
                        let model_ref = &*self;
                        sc.spawn(move || {
                            for (li, c) in sl.iter_mut().enumerate() {
                                model_ref.forward_row(&xb_ref[li * d_in..(li + 1) * d_in], c);
                            }
                        });
                    }
                });

                // Compute loss and d_out for every row in the batch.
                for d_row in &mut d_outs[..cur_total] {
                    *d_row = [0.0f32; EMB_DIM];
                }

                // 1) Must-link cosine attraction: pull split halves (left, right) together.
                let mut ml_loss = 0.0f32;
                let inv_ml = ml_weight / (cur_ml as f32);
                for i in 0..cur_ml {
                    let el = caches[i].out;
                    let er = caches[cur_ml + i].out;
                    let cos = dot_f32(&el, &er);
                    ml_loss += (1.0 - cos) * inv_ml;
                    for d in 0..EMB_DIM {
                        d_outs[i][d] -= inv_ml * er[d];
                        d_outs[cur_ml + i][d] -= inv_ml * el[d];
                    }
                }

                // 2) In-batch divergent cannot-link repulsion: collect divergent pairs once
                // so low-diversity same-genome pairs are never split while minimizing work.
                let mut ib_cl_loss = 0.0f32;
                ib_pairs.clear();
                for p in 0..cur_ml {
                    let par_p = batch_parents[p];
                    for q in (p + 1)..cur_ml {
                        let par_q = batch_parents[q];
                        if par_p != par_q && is_divergent_pair(ds, par_p, par_q) {
                            ib_pairs.push((p, q));
                        }
                    }
                }
                if !ib_pairs.is_empty() {
                    let inv_ib = (0.5 * cl_weight) / (ib_pairs.len() as f32);
                    for &(p, q) in &ib_pairs {
                        let ep = caches[p].out;
                        let eq = caches[q].out;
                        let cos = dot_f32(&ep, &eq);
                        if cos > cl_margin {
                            let diff = cos - cl_margin;
                            ib_cl_loss += diff * diff * inv_ib;
                            let g_coeff = 2.0 * diff * inv_ib;
                            for d in 0..EMB_DIM {
                                d_outs[p][d] += g_coeff * eq[d];
                                d_outs[q][d] += g_coeff * ep[d];
                            }
                        }
                    }
                }

                // 3) Explicit hard cannot-link cosine margin loss (divergent + marker-conflict pairs).
                let mut cl_loss = 0.0f32;
                let inv_cl = cl_weight / (b_cl as f32);
                for i in 0..b_cl {
                    let idx_u = cl_base + 2 * i;
                    let idx_w = cl_base + 2 * i + 1;
                    let eu = caches[idx_u].out;
                    let ew = caches[idx_w].out;
                    let cos = dot_f32(&eu, &ew);
                    if cos > cl_margin {
                        let diff = cos - cl_margin;
                        cl_loss += diff * diff * inv_cl;
                        let g_coeff = 2.0 * diff * inv_cl;
                        for d in 0..EMB_DIM {
                            d_outs[idx_u][d] += g_coeff * ew[d];
                            d_outs[idx_w][d] += g_coeff * eu[d];
                        }
                    }
                }
                last_loss = ml_loss + ib_cl_loss + cl_loss;

                // Backward pass over fixed deterministic slices distributed across workers,
                // then reduced in fixed slice index order 0..GRAD_CHUNKS.
                for cg in &mut chunk_grads {
                    cg.zero_out();
                }
                let grad_chunk = (cur_total + GRAD_CHUNKS - 1) / GRAD_CHUNKS;
                let chunks_per_worker = (GRAD_CHUNKS + n_threads - 1) / n_threads;
                thread::scope(|sc| {
                    let mut rem_g = chunk_grads.as_mut_slice();
                    for t in 0..n_threads {
                        let c_start = t * chunks_per_worker;
                        if c_start >= GRAD_CHUNKS {
                            break;
                        }
                        let c_end = (c_start + chunks_per_worker).min(GRAD_CHUNKS);
                        let (worker_gs, rest_g) = rem_g.split_at_mut(c_end - c_start);
                        rem_g = rest_g;
                        let xb_all = &xb[..cur_total * d_in];
                        let caches_all = &caches[..cur_total];
                        let douts_all = &d_outs[..cur_total];
                        let model_ref = &*self;
                        sc.spawn(move || {
                            for (offset, g_slot) in worker_gs.iter_mut().enumerate() {
                                let c_idx = c_start + offset;
                                let start = c_idx * grad_chunk;
                                if start >= cur_total {
                                    break;
                                }
                                let end = (start + grad_chunk).min(cur_total);
                                for row_idx in start..end {
                                    model_ref.backward_row(
                                        &xb_all[row_idx * d_in..(row_idx + 1) * d_in],
                                        &caches_all[row_idx],
                                        &douts_all[row_idx],
                                        g_slot,
                                    );
                                }
                            }
                        });
                    }
                });

                total_g.zero_out();
                for cg in &chunk_grads {
                    total_g.add_assign(cg);
                }

                // Cosine learning-rate schedule + AdamW update.
                step += 1;
                let progress = ((step - 1) as f32 / (total_steps as f32)).min(1.0);
                let lr = lr_min + 0.5 * (lr_max - lr_min) * (1.0 + (std::f32::consts::PI * progress).cos());
                let bc1 = 1.0 - 0.9f32.powi(step as i32);
                let bc2 = 1.0 - 0.999f32.powi(step as i32);
                let step_lr = lr * bc2.sqrt() / bc1;

                adamw_step(&mut self.w1, &total_g.w1, &mut m.w1, &mut v.w1, step_lr, lr * weight_decay);
                adamw_step(&mut self.b1, &total_g.b1, &mut m.b1, &mut v.b1, step_lr, 0.0);
                adamw_step(&mut self.gamma1, &total_g.gamma1, &mut m.gamma1, &mut v.gamma1, step_lr, 0.0);
                adamw_step(&mut self.beta1, &total_g.beta1, &mut m.beta1, &mut v.beta1, step_lr, 0.0);
                adamw_step(&mut self.w2, &total_g.w2, &mut m.w2, &mut v.w2, step_lr, lr * weight_decay);
                adamw_step(&mut self.b2, &total_g.b2, &mut m.b2, &mut v.b2, step_lr, 0.0);

                s_idx += cur_ml;
            }
        }
        last_loss
    }
}

#[inline]
fn adamw_step(p: &mut [f32], g: &[f32], m: &mut [f32], v: &mut [f32], step_lr: f32, wd: f32) {
    for i in 0..p.len() {
        let gi = g[i];
        m[i] = 0.9 * m[i] + 0.1 * gi;
        v[i] = 0.999 * v[i] + 0.001 * gi * gi;
        p[i] -= wd * p[i] + step_lr * m[i] / (v[i].sqrt() + 1e-8);
    }
}

#[inline]
fn tnf_cos(ds: &FeatureDataset, a: usize, b: usize) -> f32 {
    dot_f32(
        &ds.tnf_norm[a * TNF_DIM..(a + 1) * TNF_DIM],
        &ds.tnf_norm[b * TNF_DIM..(b + 1) * TNF_DIM],
    )
}

#[inline]
fn is_depth_divergent(ds: &FeatureDataset, a: usize, b: usize) -> bool {
    let ns = ds.n_samples;
    if ns == 0 {
        return false;
    }
    if ns == 1 {
        return (ds.log_depth[a] - ds.log_depth[b]).abs() > 1.25;
    }
    let off_a = a * ns;
    let off_b = b * ns;
    let mut dot = 0.0f32;
    let mut wsq_sum = 0.0f32;
    let denom_sum = ds.depth_sum[a] + ds.depth_sum[b];
    for s in 0..ns {
        let da = ds.depth_mean[off_a + s];
        let db = ds.depth_mean[off_b + s];
        dot += da * db;
        let ws = da + db;
        if ws > 0.0 {
            let dl = ds.log_depth[off_a + s] - ds.log_depth[off_b + s];
            wsq_sum += ws * dl * dl;
        }
    }
    let denom = ds.depth_l2[a] * ds.depth_l2[b];
    if denom > 1e-12 && (dot / denom) < 0.85 {
        return true;
    }
    if denom_sum > 1e-6 && (wsq_sum / denom_sum) > 0.90 * 0.90 {
        return true;
    }
    false
}

#[inline]
fn is_divergent_pair(ds: &FeatureDataset, a: usize, b: usize) -> bool {
    is_depth_divergent(ds, a, b) || tnf_cos(ds, a, b) < 0.68
}

#[inline]
fn sample_divergent_pair(ds: &FeatureDataset, rng: &mut Rng) -> (usize, usize) {
    let n = ds.n_contigs;
    let mut best = (0usize, 1usize);
    for _ in 0..8 {
        let u = rng.next_usize(n);
        let mut w = rng.next_usize(n - 1);
        if w >= u {
            w += 1;
        }
        best = (u, w);
        if is_divergent_pair(ds, u, w) {
            return best;
        }
    }
    best
}

/// Builds a deterministic list of marker-conflict cannot-link contig pairs sharing an SCG marker.
pub fn build_marker_conflict_pairs(
    contig_names: &[String],
    markers: &HashMap<String, Vec<String>>,
    max_pairs: usize,
) -> Vec<(usize, usize)> {
    let mut by_marker: HashMap<&str, Vec<usize>> = HashMap::new();
    for (idx, name) in contig_names.iter().enumerate() {
        if let Some(ms) = markers.get(name) {
            for m in ms {
                by_marker.entry(m.as_str()).or_default().push(idx);
            }
        }
    }
    let mut keys: Vec<&str> = by_marker.keys().copied().collect();
    keys.sort_unstable();

    let mut pairs = Vec::new();
    for k in keys {
        let list = &by_marker[k];
        if list.len() < 2 {
            continue;
        }
        // Cap per-marker pairs to avoid quadratic blowup on ubiquitous domains.
        let lim = list.len().min(32);
        for i in 0..lim {
            for j in (i + 1)..lim {
                pairs.push((list[i], list[j]));
                if pairs.len() >= max_pairs {
                    return pairs;
                }
            }
        }
    }
    pairs
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn finite_difference_gradient_check() {
        let d_in = 16;
        let mut model = ContrastiveMlp::new(d_in, 123);
        let mut rng = Rng::from_seed(456);
        let x: Vec<f32> = (0..d_in).map(|_| rng.next_f32() * 2.0 - 1.0).collect();
        let target: [f32; EMB_DIM] = std::array::from_fn(|_| rng.next_f32() * 2.0 - 1.0);

        let eval_loss = |m: &ContrastiveMlp| -> f32 {
            let mut c = RowCache::default();
            m.forward_row(&x, &mut c);
            let mut l = 0.0f32;
            for j in 0..EMB_DIM {
                let d = c.out[j] - target[j];
                l += 0.5 * d * d;
            }
            l
        };

        let mut cache = RowCache::default();
        model.forward_row(&x, &mut cache);
        let mut d_out = [0.0f32; EMB_DIM];
        for j in 0..EMB_DIM {
            d_out[j] = cache.out[j] - target[j];
        }
        let mut g = Grads::zeros(d_in);
        model.backward_row(&x, &cache, &d_out, &mut g);

        let eps = 1e-3f32;
        for &idx in &[0usize, 7, 15, 64, 127] {
            let orig = model.w1[idx];
            model.w1[idx] = orig + eps;
            let lp = eval_loss(&model);
            model.w1[idx] = orig - eps;
            let lm = eval_loss(&model);
            model.w1[idx] = orig;
            let num = (lp - lm) / (2.0 * eps);
            assert!(
                (num - g.w1[idx]).abs() < 2e-3,
                "w1[{}] analytic={} numeric={}",
                idx,
                g.w1[idx],
                num
            );
        }
        for &idx in &[0usize, 31, 63] {
            let orig = model.gamma1[idx];
            model.gamma1[idx] = orig + eps;
            let lp = eval_loss(&model);
            model.gamma1[idx] = orig - eps;
            let lm = eval_loss(&model);
            model.gamma1[idx] = orig;
            let num = (lp - lm) / (2.0 * eps);
            assert!(
                (num - g.gamma1[idx]).abs() < 2e-3,
                "gamma1[{}] analytic={} numeric={}",
                idx,
                g.gamma1[idx],
                num
            );
        }
        for &idx in &[0usize, 13, 63] {
            let orig = model.w2[idx];
            model.w2[idx] = orig + eps;
            let lp = eval_loss(&model);
            model.w2[idx] = orig - eps;
            let lm = eval_loss(&model);
            model.w2[idx] = orig;
            let num = (lp - lm) / (2.0 * eps);
            assert!(
                (num - g.w2[idx]).abs() < 2e-3,
                "w2[{}] analytic={} numeric={}",
                idx,
                g.w2[idx],
                num
            );
        }
    }
}
