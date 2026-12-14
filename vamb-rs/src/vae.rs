//! Pure-Rust latent encoders:
//! 1. VAMB-style Variational Autoencoder (mini-batch Adam, BatchNorm, LeakyReLU,
//!    Dropout, TNF MSE + Abundance CE/MSE + KL divergence) accelerated with
//!    register-blocked AVX2+FMA SGEMM, pre-allocated zero-heap workspaces, and a
//!    persistent worker pool.
//! 2. Regularized whitened PCA joint TNF + abundance linear encoder.

use crate::features::FeatureDataset;
use crate::pool::{SyncMutPtr, WorkerPool};
use crate::rng::Rng;
use crate::simd::{
    adam_update_f32, add_assign_f32, dropout_apply_f32, has_avx2_fma, leaky_relu_bwd_inplace_f32,
    leaky_relu_fwd_f32, mul_inplace_f32, sgemm_f32, sum_rows_add_f32, transpose_f32, SgemmInit,
};
use crate::tnf::N_TNF_KERNEL;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum EncoderKind {
    Vae,
    Linear,
}

#[derive(Clone, Debug)]
pub struct VaeConfig {
    pub hidden_dim: usize,
    pub hidden_layers: usize,
    pub latent_dim: usize,
    pub epochs: usize,
    pub batch_size: usize,
    pub lr: f32,
    pub dropout: f32,
    pub beta: f32,
    pub alpha_override: Option<f32>,
    pub seed: u64,
    pub threads: usize,
}

impl Default for VaeConfig {
    fn default() -> Self {
        Self {
            hidden_dim: 256,
            hidden_layers: 2,
            latent_dim: 32,
            epochs: 60,
            batch_size: 256,
            lr: 1e-3,
            dropout: 0.2,
            beta: 200.0,
            alpha_override: None,
            seed: 42,
            threads: 4,
        }
    }
}

pub struct EncodeResult {
    /// Row-major `(n_contigs, latent_dim)` L2-normalized latent vectors.
    pub embeddings: Vec<f32>,
    pub latent_dim: usize,
    pub final_loss: f32,
}

/// Linear layer storing `w` as `[in_dim, out_dim]` and its transpose `w_t` as
/// `[out_dim, in_dim]` so forward, input-gradient, and weight-gradient passes all
/// execute through the register-blocked SGEMM kernel.
struct Linear {
    in_dim: usize,
    out_dim: usize,
    w: Vec<f32>,
    w_t: Vec<f32>,
    b: Vec<f32>,
    mw: Vec<f32>,
    vw: Vec<f32>,
    mb: Vec<f32>,
    vb: Vec<f32>,
}

impl Linear {
    fn new(in_dim: usize, out_dim: usize, rng: &mut Rng) -> Self {
        let scale = (2.0 / (in_dim as f32)).sqrt();
        let mut w = Vec::with_capacity(in_dim * out_dim);
        for _ in 0..(in_dim * out_dim) {
            w.push(rng.next_normal() * scale);
        }
        let mut w_t = vec![0.0f32; out_dim * in_dim];
        transpose_f32(&w, in_dim, out_dim, &mut w_t);
        let b = vec![0.0f32; out_dim];
        Self {
            in_dim,
            out_dim,
            w,
            w_t,
            b,
            mw: vec![0.0; in_dim * out_dim],
            vw: vec![0.0; in_dim * out_dim],
            mb: vec![0.0; out_dim],
            vb: vec![0.0; out_dim],
        }
    }

    #[inline]
    fn forward(&self, x: &[f32], batch: usize, out: &mut [f32]) {
        sgemm_f32(
            x,
            &self.w,
            out,
            batch,
            self.in_dim,
            self.out_dim,
            SgemmInit::Bias(&self.b),
        );
    }

    #[inline]
    fn backward(
        &self,
        x: &[f32],
        dy: &[f32],
        batch: usize,
        dx: Option<&mut [f32]>,
        gw: &mut [f32],
        gb: &mut [f32],
        x_t_scratch: &mut [f32],
    ) {
        let in_d = self.in_dim;
        let out_d = self.out_dim;

        // Bias gradient: gb[o] += sum_b dy[b, o].
        sum_rows_add_f32(dy, batch, out_d, &mut gb[..out_d]);

        // Weight gradient: gw[in_d, out_d] += X^T[in_d, batch] * dY[batch, out_d].
        let x_t = &mut x_t_scratch[..in_d * batch];
        transpose_f32(x, batch, in_d, x_t);
        sgemm_f32(x_t, dy, gw, in_d, batch, out_d, SgemmInit::Accumulate);

        // Input gradient: dx[batch, in_d] = dY[batch, out_d] * W^T[out_d, in_d].
        if let Some(dx_buf) = dx {
            sgemm_f32(dy, &self.w_t, dx_buf, batch, out_d, in_d, SgemmInit::Zero);
        }
    }

    fn adam_step(&mut self, gw: &[f32], gb: &[f32], lr: f32, inv_batch: f32, bc1: f32, bc2: f32) {
        let step_lr = lr * bc2.sqrt() / bc1;
        adam_update_f32(&mut self.w, &mut self.mw, &mut self.vw, gw, step_lr, inv_batch);
        adam_update_f32(&mut self.b, &mut self.mb, &mut self.vb, gb, step_lr, inv_batch);
        transpose_f32(&self.w, self.in_dim, self.out_dim, &mut self.w_t);
    }
}

/// 1D BatchNorm layer with learnable affine scale (gamma) and shift (beta).
struct BatchNorm {
    dim: usize,
    gamma: Vec<f32>,
    beta: Vec<f32>,
    running_mean: Vec<f32>,
    running_var: Vec<f32>,
    mg: Vec<f32>,
    vg: Vec<f32>,
    mb: Vec<f32>,
    vb: Vec<f32>,
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "avx2,fma")]
unsafe fn bn_forward_train_avx2(
    gamma: &[f32],
    beta: &[f32],
    x: &[f32],
    batch: usize,
    d: usize,
    out: &mut [f32],
    x_hat: &mut [f32],
    mean: &mut [f32],
    inv_std: &mut [f32],
    var_out: &mut [f32],
) {
    mean[..d].fill(0.0);
    for b in 0..batch {
        let xr = &x[b * d..(b + 1) * d];
        for j in 0..d {
            mean[j] += xr[j];
        }
    }
    let inv_b = 1.0 / (batch.max(1) as f32);
    for j in 0..d {
        mean[j] *= inv_b;
    }
    var_out[..d].fill(0.0);
    for b in 0..batch {
        let xr = &x[b * d..(b + 1) * d];
        for j in 0..d {
            let diff = xr[j] - mean[j];
            var_out[j] += diff * diff;
        }
    }
    for j in 0..d {
        var_out[j] *= inv_b;
        inv_std[j] = 1.0 / (var_out[j] + 1e-5).sqrt();
    }
    for b in 0..batch {
        let xr = &x[b * d..(b + 1) * d];
        let xh = &mut x_hat[b * d..(b + 1) * d];
        let yr = &mut out[b * d..(b + 1) * d];
        for j in 0..d {
            let h = (xr[j] - mean[j]) * inv_std[j];
            xh[j] = h;
            yr[j] = gamma[j] * h + beta[j];
        }
    }
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "avx2,fma")]
unsafe fn bn_backward_avx2(
    gamma: &[f32],
    dy: &[f32],
    x_hat: &[f32],
    inv_std: &[f32],
    batch: usize,
    d: usize,
    dx: &mut [f32],
    gg: &mut [f32],
    gb: &mut [f32],
    sum_dy: &mut [f32],
    sum_dy_xh: &mut [f32],
) {
    let inv_b = 1.0 / (batch.max(1) as f32);
    sum_dy[..d].fill(0.0);
    sum_dy_xh[..d].fill(0.0);

    for b in 0..batch {
        let dyr = &dy[b * d..(b + 1) * d];
        let xhr = &x_hat[b * d..(b + 1) * d];
        for j in 0..d {
            sum_dy[j] += dyr[j];
            sum_dy_xh[j] += dyr[j] * xhr[j];
        }
    }
    for j in 0..d {
        gg[j] += sum_dy_xh[j];
        gb[j] += sum_dy[j];
    }
    for b in 0..batch {
        let dyr = &dy[b * d..(b + 1) * d];
        let xhr = &x_hat[b * d..(b + 1) * d];
        let dxr = &mut dx[b * d..(b + 1) * d];
        for j in 0..d {
            dxr[j] = gamma[j]
                * inv_std[j]
                * (dyr[j] - inv_b * (sum_dy[j] + xhr[j] * sum_dy_xh[j]));
        }
    }
}

impl BatchNorm {
    fn new(dim: usize) -> Self {
        Self {
            dim,
            gamma: vec![1.0; dim],
            beta: vec![0.0; dim],
            running_mean: vec![0.0; dim],
            running_var: vec![1.0; dim],
            mg: vec![0.0; dim],
            vg: vec![0.0; dim],
            mb: vec![0.0; dim],
            vb: vec![0.0; dim],
        }
    }

    fn forward_train(
        &self,
        x: &[f32],
        batch: usize,
        out: &mut [f32],
        x_hat: &mut [f32],
        mean: &mut [f32],
        inv_std: &mut [f32],
        var_out: &mut [f32],
    ) {
        let d = self.dim;
        #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
        {
            if has_avx2_fma() {
                unsafe {
                    bn_forward_train_avx2(
                        &self.gamma,
                        &self.beta,
                        x,
                        batch,
                        d,
                        out,
                        x_hat,
                        mean,
                        inv_std,
                        var_out,
                    );
                }
                return;
            }
        }
        mean[..d].fill(0.0);
        for b in 0..batch {
            let xr = &x[b * d..(b + 1) * d];
            for j in 0..d {
                mean[j] += xr[j];
            }
        }
        let inv_b = 1.0 / (batch.max(1) as f32);
        for j in 0..d {
            mean[j] *= inv_b;
        }
        var_out[..d].fill(0.0);
        for b in 0..batch {
            let xr = &x[b * d..(b + 1) * d];
            for j in 0..d {
                let diff = xr[j] - mean[j];
                var_out[j] += diff * diff;
            }
        }
        for j in 0..d {
            var_out[j] *= inv_b;
            inv_std[j] = 1.0 / (var_out[j] + 1e-5).sqrt();
        }
        for b in 0..batch {
            let xr = &x[b * d..(b + 1) * d];
            let xh = &mut x_hat[b * d..(b + 1) * d];
            let yr = &mut out[b * d..(b + 1) * d];
            for j in 0..d {
                let h = (xr[j] - mean[j]) * inv_std[j];
                xh[j] = h;
                yr[j] = self.gamma[j] * h + self.beta[j];
            }
        }
    }

    fn forward_eval(&self, x: &[f32], batch: usize, out: &mut [f32]) {
        let d = self.dim;
        let inv_std: Vec<f32> = (0..d)
            .map(|j| 1.0 / (self.running_var[j] + 1e-5).sqrt())
            .collect();
        for b in 0..batch {
            let xr = &x[b * d..(b + 1) * d];
            let yr = &mut out[b * d..(b + 1) * d];
            for j in 0..d {
                yr[j] = self.gamma[j] * (xr[j] - self.running_mean[j]) * inv_std[j] + self.beta[j];
            }
        }
    }

    fn backward(
        &self,
        dy: &[f32],
        x_hat: &[f32],
        inv_std: &[f32],
        batch: usize,
        dx: &mut [f32],
        gg: &mut [f32],
        gb: &mut [f32],
        sum_dy: &mut [f32],
        sum_dy_xh: &mut [f32],
    ) {
        let d = self.dim;
        #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
        {
            if has_avx2_fma() {
                unsafe {
                    bn_backward_avx2(
                        &self.gamma,
                        dy,
                        x_hat,
                        inv_std,
                        batch,
                        d,
                        dx,
                        gg,
                        gb,
                        sum_dy,
                        sum_dy_xh,
                    );
                }
                return;
            }
        }
        let inv_b = 1.0 / (batch.max(1) as f32);
        sum_dy[..d].fill(0.0);
        sum_dy_xh[..d].fill(0.0);

        for b in 0..batch {
            let dyr = &dy[b * d..(b + 1) * d];
            let xhr = &x_hat[b * d..(b + 1) * d];
            for j in 0..d {
                sum_dy[j] += dyr[j];
                sum_dy_xh[j] += dyr[j] * xhr[j];
            }
        }
        for j in 0..d {
            gg[j] += sum_dy_xh[j];
            gb[j] += sum_dy[j];
        }
        for b in 0..batch {
            let dyr = &dy[b * d..(b + 1) * d];
            let xhr = &x_hat[b * d..(b + 1) * d];
            let dxr = &mut dx[b * d..(b + 1) * d];
            for j in 0..d {
                dxr[j] = self.gamma[j]
                    * inv_std[j]
                    * (dyr[j] - inv_b * (sum_dy[j] + xhr[j] * sum_dy_xh[j]));
            }
        }
    }

    fn update_running_scaled(&mut self, mean_sum: &[f32], var_sum: &[f32], inv_stats: f32, momentum: f32) {
        let keep = 1.0 - momentum;
        let ms = momentum * inv_stats;
        for j in 0..self.dim {
            self.running_mean[j] = keep * self.running_mean[j] + ms * mean_sum[j];
            self.running_var[j] = keep * self.running_var[j] + ms * var_sum[j];
        }
    }

    fn adam_step(&mut self, gg: &[f32], gb: &[f32], lr: f32, inv_batch: f32, bc1: f32, bc2: f32) {
        let step_lr = lr * bc2.sqrt() / bc1;
        adam_update_f32(&mut self.gamma, &mut self.mg, &mut self.vg, gg, step_lr, inv_batch);
        adam_update_f32(&mut self.beta, &mut self.mb, &mut self.vb, gb, step_lr, inv_batch);
    }
}

struct HiddenBlock {
    lin: Linear,
    bn: BatchNorm,
}

struct HiddenGrads {
    gw: Vec<f32>,
    gb: Vec<f32>,
    gg: Vec<f32>,
    gbeta: Vec<f32>,
    batch_mean: Vec<f32>,
    batch_var: Vec<f32>,
}

impl HiddenGrads {
    fn new(in_dim: usize, out_dim: usize) -> Self {
        Self {
            gw: vec![0.0; in_dim * out_dim],
            gb: vec![0.0; out_dim],
            gg: vec![0.0; out_dim],
            gbeta: vec![0.0; out_dim],
            batch_mean: vec![0.0; out_dim],
            batch_var: vec![0.0; out_dim],
        }
    }

    fn zero(&mut self) {
        self.gw.fill(0.0);
        self.gb.fill(0.0);
        self.gg.fill(0.0);
        self.gbeta.fill(0.0);
        self.batch_mean.fill(0.0);
        self.batch_var.fill(0.0);
    }

    fn add_assign(&mut self, other: &Self) {
        add_assign_f32(&mut self.gw, &other.gw);
        add_assign_f32(&mut self.gb, &other.gb);
        add_assign_f32(&mut self.gg, &other.gg);
        add_assign_f32(&mut self.gbeta, &other.gbeta);
        add_assign_f32(&mut self.batch_mean, &other.batch_mean);
        add_assign_f32(&mut self.batch_var, &other.batch_var);
    }
}

/// Reusable activation buffers for one hidden block (zero per-batch allocations).
struct BlockWorkspace {
    out_dim: usize,
    lin_out: Vec<f32>,
    act_out: Vec<f32>,
    bn_out: Vec<f32>,
    xhat: Vec<f32>,
    mean: Vec<f32>,
    invstd: Vec<f32>,
    var: Vec<f32>,
    drop_mask: Vec<f32>,
}

impl BlockWorkspace {
    fn new(out_dim: usize, max_batch: usize) -> Self {
        let cap = max_batch * out_dim;
        Self {
            out_dim,
            lin_out: vec![0.0; cap],
            act_out: vec![0.0; cap],
            bn_out: vec![0.0; cap],
            xhat: vec![0.0; cap],
            mean: vec![0.0; out_dim],
            invstd: vec![0.0; out_dim],
            var: vec![0.0; out_dim],
            drop_mask: vec![1.0; cap],
        }
    }

    fn ensure_batch(&mut self, batch: usize) {
        let need = batch * self.out_dim;
        if self.lin_out.len() < need {
            self.lin_out.resize(need, 0.0);
            self.act_out.resize(need, 0.0);
            self.bn_out.resize(need, 0.0);
            self.xhat.resize(need, 0.0);
            self.drop_mask.resize(need, 1.0);
        }
    }
}

/// Per-worker pre-allocated scratchpad for zero-allocation VAE forward+backward passes.
struct VaeWorkspace {
    in_dim: usize,
    lat_dim: usize,
    max_dim: usize,
    x_in: Vec<f32>,
    enc: Vec<BlockWorkspace>,
    dec: Vec<BlockWorkspace>,
    mu: Vec<f32>,
    logvar: Vec<f32>,
    eps: Vec<f32>,
    std_z: Vec<f32>,
    z: Vec<f32>,
    logvar_clamped: Vec<f32>,
    recon: Vec<f32>,
    d_recon: Vec<f32>,
    d_mu: Vec<f32>,
    d_lv: Vec<f32>,
    grad_a: Vec<f32>,
    grad_b: Vec<f32>,
    d_act: Vec<f32>,
    d_enc_last_lv: Vec<f32>,
    bn_sum_dy: Vec<f32>,
    bn_sum_dy_xh: Vec<f32>,
    x_t_scratch: Vec<f32>,
    ab_exp: Vec<f32>,
}

impl VaeWorkspace {
    fn new(model: &VaeModel, init_batch: usize) -> Self {
        let in_d = model.in_dim;
        let lat_d = model.latent_dim;
        let mut max_dim = in_d.max(lat_d);
        let mut max_hid = 1usize;
        for b in &model.enc_blocks {
            max_dim = max_dim.max(b.lin.in_dim).max(b.lin.out_dim);
            max_hid = max_hid.max(b.lin.out_dim);
        }
        for b in &model.dec_blocks {
            max_dim = max_dim.max(b.lin.in_dim).max(b.lin.out_dim);
            max_hid = max_hid.max(b.lin.out_dim);
        }

        let enc = model
            .enc_blocks
            .iter()
            .map(|b| BlockWorkspace::new(b.lin.out_dim, init_batch))
            .collect();
        let dec = model
            .dec_blocks
            .iter()
            .map(|b| BlockWorkspace::new(b.lin.out_dim, init_batch))
            .collect();

        Self {
            in_dim: in_d,
            lat_dim: lat_d,
            max_dim,
            x_in: vec![0.0; init_batch * in_d],
            enc,
            dec,
            mu: vec![0.0; init_batch * lat_d],
            logvar: vec![0.0; init_batch * lat_d],
            eps: vec![0.0; init_batch * lat_d],
            std_z: vec![0.0; init_batch * lat_d],
            z: vec![0.0; init_batch * lat_d],
            logvar_clamped: vec![0.0; init_batch * lat_d],
            recon: vec![0.0; init_batch * in_d],
            d_recon: vec![0.0; init_batch * in_d],
            d_mu: vec![0.0; init_batch * lat_d],
            d_lv: vec![0.0; init_batch * lat_d],
            grad_a: vec![0.0; init_batch * max_dim],
            grad_b: vec![0.0; init_batch * max_dim],
            d_act: vec![0.0; init_batch * max_hid],
            d_enc_last_lv: vec![0.0; init_batch * max_hid],
            bn_sum_dy: vec![0.0; max_hid],
            bn_sum_dy_xh: vec![0.0; max_hid],
            x_t_scratch: vec![0.0; init_batch * max_dim],
            ab_exp: vec![0.0; in_d],
        }
    }

    fn ensure_batch(&mut self, batch: usize) {
        for b in &mut self.enc {
            b.ensure_batch(batch);
        }
        for b in &mut self.dec {
            b.ensure_batch(batch);
        }
        let need_lat = batch * self.lat_dim;
        if self.mu.len() < need_lat {
            self.mu.resize(need_lat, 0.0);
            self.logvar.resize(need_lat, 0.0);
            self.eps.resize(need_lat, 0.0);
            self.std_z.resize(need_lat, 0.0);
            self.z.resize(need_lat, 0.0);
            self.logvar_clamped.resize(need_lat, 0.0);
            self.d_mu.resize(need_lat, 0.0);
            self.d_lv.resize(need_lat, 0.0);
        }
        let need_in = batch * self.in_dim;
        if self.recon.len() < need_in {
            self.x_in.resize(need_in, 0.0);
            self.recon.resize(need_in, 0.0);
            self.d_recon.resize(need_in, 0.0);
        }
        let need_max = batch * self.max_dim;
        if self.grad_a.len() < need_max {
            self.grad_a.resize(need_max, 0.0);
            self.grad_b.resize(need_max, 0.0);
            self.x_t_scratch.resize(need_max, 0.0);
        }
        let need_hid = batch * self.bn_sum_dy.len();
        if self.d_act.len() < need_hid {
            self.d_act.resize(need_hid, 0.0);
            self.d_enc_last_lv.resize(need_hid, 0.0);
        }
    }
}

struct VaeModel {
    in_dim: usize,
    latent_dim: usize,
    enc_blocks: Vec<HiddenBlock>,
    mu_head: Linear,
    logvar_head: Linear,
    dec_blocks: Vec<HiddenBlock>,
    out_head: Linear,
}

struct VaeGrads {
    enc: Vec<HiddenGrads>,
    mu_gw: Vec<f32>,
    mu_gb: Vec<f32>,
    lv_gw: Vec<f32>,
    lv_gb: Vec<f32>,
    dec: Vec<HiddenGrads>,
    out_gw: Vec<f32>,
    out_gb: Vec<f32>,
    loss_sum: f64,
    n_stats: usize,
}

impl VaeGrads {
    fn zero(&mut self) {
        for g in &mut self.enc {
            g.zero();
        }
        self.mu_gw.fill(0.0);
        self.mu_gb.fill(0.0);
        self.lv_gw.fill(0.0);
        self.lv_gb.fill(0.0);
        for g in &mut self.dec {
            g.zero();
        }
        self.out_gw.fill(0.0);
        self.out_gb.fill(0.0);
        self.loss_sum = 0.0;
        self.n_stats = 0;
    }
}

impl VaeModel {
    fn new(in_dim: usize, hidden_dim: usize, hidden_layers: usize, latent_dim: usize, rng: &mut Rng) -> Self {
        let n_hid = hidden_layers.max(1);
        let mut enc_blocks = Vec::with_capacity(n_hid);
        let mut cur = in_dim;
        for _ in 0..n_hid {
            enc_blocks.push(HiddenBlock {
                lin: Linear::new(cur, hidden_dim, rng),
                bn: BatchNorm::new(hidden_dim),
            });
            cur = hidden_dim;
        }
        let mu_head = Linear::new(cur, latent_dim, rng);
        let logvar_head = Linear::new(cur, latent_dim, rng);

        let mut dec_blocks = Vec::with_capacity(n_hid);
        cur = latent_dim;
        for _ in 0..n_hid {
            dec_blocks.push(HiddenBlock {
                lin: Linear::new(cur, hidden_dim, rng),
                bn: BatchNorm::new(hidden_dim),
            });
            cur = hidden_dim;
        }
        let out_head = Linear::new(cur, in_dim, rng);

        Self {
            in_dim,
            latent_dim,
            enc_blocks,
            mu_head,
            logvar_head,
            dec_blocks,
            out_head,
        }
    }

    fn new_grads(&self) -> VaeGrads {
        let enc = self
            .enc_blocks
            .iter()
            .map(|b| HiddenGrads::new(b.lin.in_dim, b.lin.out_dim))
            .collect();
        let dec = self
            .dec_blocks
            .iter()
            .map(|b| HiddenGrads::new(b.lin.in_dim, b.lin.out_dim))
            .collect();
        VaeGrads {
            enc,
            mu_gw: vec![0.0; self.mu_head.w.len()],
            mu_gb: vec![0.0; self.mu_head.b.len()],
            lv_gw: vec![0.0; self.logvar_head.w.len()],
            lv_gb: vec![0.0; self.logvar_head.b.len()],
            dec,
            out_gw: vec![0.0; self.out_head.w.len()],
            out_gb: vec![0.0; self.out_head.b.len()],
            loss_sum: 0.0,
            n_stats: 0,
        }
    }

    /// Run one zero-allocation forward + backward pass on `x_all` rows given by `indices`.
    fn forward_backward_chunk(
        &self,
        x_all: &[f32],
        indices: &[usize],
        n_samples: usize,
        alpha: f32,
        beta: f32,
        dropout: f32,
        rng: &mut Rng,
        ws: &mut VaeWorkspace,
        grads: &mut VaeGrads,
    ) {
        const LEAKY: f32 = 0.01;
        let batch = indices.len();
        ws.ensure_batch(batch);

        let in_d = self.in_dim;
        let lat_d = self.latent_dim;
        let keep_prob = 1.0 - dropout;
        let inv_keep = if keep_prob > 0.0 { 1.0 / keep_prob } else { 1.0 };

        // Parallel cache-local gather of this chunk's input rows.
        for (bi, &ci) in indices.iter().enumerate() {
            ws.x_in[bi * in_d..(bi + 1) * in_d]
                .copy_from_slice(&x_all[ci * in_d..(ci + 1) * in_d]);
        }

        // Encoder forward through hidden blocks.
        let n_enc = self.enc_blocks.len();
        for idx in 0..n_enc {
            let blk = &self.enc_blocks[idx];
            let h = blk.lin.out_dim;
            let bh = batch * h;

            if idx == 0 {
                blk.lin
                    .forward(&ws.x_in[..batch * in_d], batch, &mut ws.enc[0].lin_out[..bh]);
            } else {
                let (left, right) = ws.enc.split_at_mut(idx);
                let prev_in = &left[idx - 1].bn_out[..batch * blk.lin.in_dim];
                blk.lin.forward(prev_in, batch, &mut right[0].lin_out[..bh]);
            }

            let bw = &mut ws.enc[idx];
            leaky_relu_fwd_f32(&bw.lin_out[..bh], &mut bw.act_out[..bh], LEAKY);

            blk.bn.forward_train(
                &bw.act_out[..bh],
                batch,
                &mut bw.bn_out[..bh],
                &mut bw.xhat[..bh],
                &mut bw.mean[..h],
                &mut bw.invstd[..h],
                &mut bw.var[..h],
            );
            add_assign_f32(&mut grads.enc[idx].batch_mean[..h], &bw.mean[..h]);
            add_assign_f32(&mut grads.enc[idx].batch_var[..h], &bw.var[..h]);

            dropout_apply_f32(
                &mut bw.bn_out[..bh],
                &mut bw.drop_mask[..bh],
                dropout,
                inv_keep,
                rng,
            );
        }

        let enc_last_dim = self.mu_head.in_dim;
        let enc_last = &ws.enc[n_enc - 1].bn_out[..batch * enc_last_dim];
        let b_lat = batch * lat_d;
        self.mu_head.forward(enc_last, batch, &mut ws.mu[..b_lat]);
        self.logvar_head
            .forward(enc_last, batch, &mut ws.logvar[..b_lat]);

        // Reparameterization trick: z = mu + eps * exp(0.5 * logvar).
        for i in 0..b_lat {
            let lv = ws.logvar[i].clamp(-10.0, 4.0);
            ws.logvar_clamped[i] = lv;
            let s = (0.5 * lv).exp();
            let e = rng.next_normal();
            ws.eps[i] = e;
            ws.std_z[i] = s;
            ws.z[i] = ws.mu[i] + e * s;
        }

        // Decoder forward through hidden blocks.
        let n_dec = self.dec_blocks.len();
        for idx in 0..n_dec {
            let blk = &self.dec_blocks[idx];
            let h = blk.lin.out_dim;
            let bh = batch * h;

            if idx == 0 {
                blk.lin
                    .forward(&ws.z[..b_lat], batch, &mut ws.dec[0].lin_out[..bh]);
            } else {
                let (left, right) = ws.dec.split_at_mut(idx);
                let prev_in = &left[idx - 1].bn_out[..batch * blk.lin.in_dim];
                blk.lin.forward(prev_in, batch, &mut right[0].lin_out[..bh]);
            }

            let bw = &mut ws.dec[idx];
            leaky_relu_fwd_f32(&bw.lin_out[..bh], &mut bw.act_out[..bh], LEAKY);

            blk.bn.forward_train(
                &bw.act_out[..bh],
                batch,
                &mut bw.bn_out[..bh],
                &mut bw.xhat[..bh],
                &mut bw.mean[..h],
                &mut bw.invstd[..h],
                &mut bw.var[..h],
            );
            add_assign_f32(&mut grads.dec[idx].batch_mean[..h], &bw.mean[..h]);
            add_assign_f32(&mut grads.dec[idx].batch_var[..h], &bw.var[..h]);

            dropout_apply_f32(
                &mut bw.bn_out[..bh],
                &mut bw.drop_mask[..bh],
                dropout,
                inv_keep,
                rng,
            );
        }

        let dec_last_dim = self.out_head.in_dim;
        let dec_last = &ws.dec[n_dec - 1].bn_out[..batch * dec_last_dim];
        self.out_head
            .forward(dec_last, batch, &mut ws.recon[..batch * in_d]);

        // Compute VAMB-style reconstruction loss (TNF SSE, co-abundance cross-entropy,
        // log-total-depth MSE) and output gradients.
        let w_tnf = alpha / (N_TNF_KERNEL as f32);
        let w_kld = 1.0 / ((lat_d as f32) * beta);
        let mut total_loss = 0.0f64;

        if n_samples > 1 {
            let s_f = n_samples as f32;
            let ln_s = s_f.ln().max(1e-6);
            let w_coab = (1.0 - alpha) * (s_f - 1.0) / (s_f * ln_s);
            let w_tot = (1.0 - alpha) / s_f;
            let tot_idx = N_TNF_KERNEL + n_samples;
            if ws.ab_exp.len() < n_samples {
                ws.ab_exp.resize(n_samples, 0.0);
            }

            for b in 0..batch {
                let x_row = &ws.x_in[b * in_d..(b + 1) * in_d];
                let r_row = &ws.recon[b * in_d..(b + 1) * in_d];
                let dr_row = &mut ws.d_recon[b * in_d..(b + 1) * in_d];

                let mut tnf_loss = 0.0f32;
                let w_tnf2 = 2.0 * w_tnf;
                for j in 0..N_TNF_KERNEL {
                    let diff = r_row[j] - x_row[j];
                    tnf_loss += diff * diff;
                    dr_row[j] = w_tnf2 * diff;
                }
                total_loss += (w_tnf * tnf_loss) as f64;

                let ab_logits = &r_row[N_TNF_KERNEL..N_TNF_KERNEL + n_samples];
                let ab_target = &x_row[N_TNF_KERNEL..N_TNF_KERNEL + n_samples];
                let max_l = ab_logits.iter().copied().fold(f32::NEG_INFINITY, f32::max);
                let mut sum_e = 0.0f32;
                for s in 0..n_samples {
                    let ev = (ab_logits[s] - max_l).exp();
                    ws.ab_exp[s] = ev;
                    sum_e += ev;
                }
                let inv_sum_e = 1.0 / sum_e;
                let log_sum_e = max_l + sum_e.ln();
                let mut ce = 0.0f32;
                for s in 0..n_samples {
                    let log_q = ab_logits[s] - log_sum_e;
                    let q = ws.ab_exp[s] * inv_sum_e;
                    ce -= ab_target[s] * log_q;
                    dr_row[N_TNF_KERNEL + s] = w_coab * (q - ab_target[s]);
                }
                total_loss += (w_coab * ce) as f64;

                let diff_t = r_row[tot_idx] - x_row[tot_idx];
                dr_row[tot_idx] = 2.0 * w_tot * diff_t;
                total_loss += (w_tot * diff_t * diff_t) as f64;
            }
        } else {
            let w_ab = 1.0 - alpha;
            let w_tnf2 = 2.0 * w_tnf;
            for b in 0..batch {
                let x_row = &ws.x_in[b * in_d..(b + 1) * in_d];
                let r_row = &ws.recon[b * in_d..(b + 1) * in_d];
                let dr_row = &mut ws.d_recon[b * in_d..(b + 1) * in_d];

                let mut tnf_loss = 0.0f32;
                for j in 0..N_TNF_KERNEL {
                    let diff = r_row[j] - x_row[j];
                    tnf_loss += diff * diff;
                    dr_row[j] = w_tnf2 * diff;
                }
                total_loss += (w_tnf * tnf_loss) as f64;

                let diff_a = r_row[N_TNF_KERNEL] - x_row[N_TNF_KERNEL];
                dr_row[N_TNF_KERNEL] = 2.0 * w_ab * diff_a;
                total_loss += (w_ab * diff_a * diff_a) as f64;
            }
        }

        // Decoder output head backward -> ws.grad_a holds dL/d(dec_last).
        self.out_head.backward(
            &ws.dec[n_dec - 1].bn_out[..batch * dec_last_dim],
            &ws.d_recon[..batch * in_d],
            batch,
            Some(&mut ws.grad_a[..batch * dec_last_dim]),
            &mut grads.out_gw,
            &mut grads.out_gb,
            &mut ws.x_t_scratch,
        );

        let mut use_a = true;
        for idx in (0..n_dec).rev() {
            let blk = &self.dec_blocks[idx];
            let h = blk.lin.out_dim;
            let bh = batch * h;
            let (g_cur, g_next) = if use_a {
                (&mut ws.grad_a[..bh], &mut ws.grad_b[..batch * blk.lin.in_dim])
            } else {
                (&mut ws.grad_b[..bh], &mut ws.grad_a[..batch * blk.lin.in_dim])
            };

            let bw = &ws.dec[idx];
            mul_inplace_f32(g_cur, &bw.drop_mask[..bh]);
            let dg = &mut grads.dec[idx];
            blk.bn.backward(
                g_cur,
                &bw.xhat[..bh],
                &bw.invstd[..h],
                batch,
                &mut ws.d_act[..bh],
                &mut dg.gg,
                &mut dg.gbeta,
                &mut ws.bn_sum_dy[..h],
                &mut ws.bn_sum_dy_xh[..h],
            );
            leaky_relu_bwd_inplace_f32(&bw.lin_out[..bh], &mut ws.d_act[..bh], LEAKY);
            let dec_in = if idx == 0 {
                &ws.z[..b_lat]
            } else {
                &ws.dec[idx - 1].bn_out[..batch * blk.lin.in_dim]
            };
            blk.lin.backward(
                dec_in,
                &ws.d_act[..bh],
                batch,
                Some(g_next),
                &mut dg.gw,
                &mut dg.gb,
                &mut ws.x_t_scratch,
            );
            use_a = !use_a;
        }

        // Active gradient buffer now holds dL/dz of shape (batch, latent_dim).
        let g_z = if use_a {
            &ws.grad_a[..b_lat]
        } else {
            &ws.grad_b[..b_lat]
        };

        // KL divergence loss and gradients to mu and logvar (`exp(lv) = std_z^2`).
        let mut kld_loss = 0.0f64;
        for i in 0..b_lat {
            let m = ws.mu[i];
            let lv = ws.logvar_clamped[i];
            let s = ws.std_z[i];
            let exp_lv = s * s;
            kld_loss += (-0.5 * (1.0 + lv - m * m - exp_lv)) as f64;
            ws.d_mu[i] = g_z[i] + w_kld * m;
            let d_lv_raw = g_z[i] * ws.eps[i] * 0.5 * s + w_kld * 0.5 * (exp_lv - 1.0);
            ws.d_lv[i] = if ws.logvar[i] >= -10.0 && ws.logvar[i] <= 4.0 {
                d_lv_raw
            } else {
                0.0
            };
        }
        total_loss += (w_kld as f64) * kld_loss;
        grads.loss_sum += total_loss;
        grads.n_stats += 1;

        // Encoder heads backward -> ws.grad_a holds dL/d(enc_last).
        let enc_last_buf = &ws.enc[n_enc - 1].bn_out[..batch * enc_last_dim];
        self.mu_head.backward(
            enc_last_buf,
            &ws.d_mu[..b_lat],
            batch,
            Some(&mut ws.grad_a[..batch * enc_last_dim]),
            &mut grads.mu_gw,
            &mut grads.mu_gb,
            &mut ws.x_t_scratch,
        );
        self.logvar_head.backward(
            enc_last_buf,
            &ws.d_lv[..b_lat],
            batch,
            Some(&mut ws.d_enc_last_lv[..batch * enc_last_dim]),
            &mut grads.lv_gw,
            &mut grads.lv_gb,
            &mut ws.x_t_scratch,
        );
        add_assign_f32(
            &mut ws.grad_a[..batch * enc_last_dim],
            &ws.d_enc_last_lv[..batch * enc_last_dim],
        );

        // Encoder hidden blocks backward.
        use_a = true;
        for idx in (0..n_enc).rev() {
            let blk = &self.enc_blocks[idx];
            let h = blk.lin.out_dim;
            let bh = batch * h;
            let need_dx = idx > 0;
            let (g_cur, g_next) = if use_a {
                (&mut ws.grad_a[..bh], &mut ws.grad_b[..batch * blk.lin.in_dim])
            } else {
                (&mut ws.grad_b[..bh], &mut ws.grad_a[..batch * blk.lin.in_dim])
            };

            let bw = &ws.enc[idx];
            mul_inplace_f32(g_cur, &bw.drop_mask[..bh]);
            let eg = &mut grads.enc[idx];
            blk.bn.backward(
                g_cur,
                &bw.xhat[..bh],
                &bw.invstd[..h],
                batch,
                &mut ws.d_act[..bh],
                &mut eg.gg,
                &mut eg.gbeta,
                &mut ws.bn_sum_dy[..h],
                &mut ws.bn_sum_dy_xh[..h],
            );
            leaky_relu_bwd_inplace_f32(&bw.lin_out[..bh], &mut ws.d_act[..bh], LEAKY);
            let enc_in = if idx == 0 {
                &ws.x_in[..batch * in_d]
            } else {
                &ws.enc[idx - 1].bn_out[..batch * blk.lin.in_dim]
            };
            blk.lin.backward(
                enc_in,
                &ws.d_act[..bh],
                batch,
                if need_dx { Some(g_next) } else { None },
                &mut eg.gw,
                &mut eg.gb,
                &mut ws.x_t_scratch,
            );
            use_a = !use_a;
        }
    }

    /// Reduce gradients across `n_chunks` in deterministic order `1..n_chunks` and
    /// apply Adam + weight transpose in parallel across disjoint parameter layers.
    fn reduce_and_apply_parallel(
        &mut self,
        pool: &mut WorkerPool,
        chunk_grads: &mut [VaeGrads],
        n_chunks: usize,
        task_order: &[usize],
        batch_total: usize,
        lr: f32,
        step: usize,
    ) -> f64 {
        let mut total_loss = 0.0f64;
        let mut total_stats = 0usize;
        for g in &chunk_grads[..n_chunks] {
            total_loss += g.loss_sum;
            total_stats += g.n_stats;
        }

        let inv_batch = 1.0 / (batch_total.max(1) as f32);
        let bc1 = 1.0 - 0.9f32.powi(step as i32);
        let bc2 = 1.0 - 0.999f32.powi(step as i32);
        let inv_stats = 1.0 / (total_stats.max(1) as f32);

        let n_enc = self.enc_blocks.len();
        let n_dec = self.dec_blocks.len();
        let n_tasks = task_order.len();
        let active_workers = pool.num_threads().min(n_tasks);

        let enc_ptr = SyncMutPtr::new(self.enc_blocks.as_mut_ptr());
        let dec_ptr = SyncMutPtr::new(self.dec_blocks.as_mut_ptr());
        let mu_ptr = SyncMutPtr::new(&mut self.mu_head as *mut Linear);
        let lv_ptr = SyncMutPtr::new(&mut self.logvar_head as *mut Linear);
        let out_ptr = SyncMutPtr::new(&mut self.out_head as *mut Linear);
        let cg_ptr = SyncMutPtr::new(chunk_grads.as_mut_ptr());
        let order_ref = task_order;

        pool.run(active_workers, |tid| {
            let mut slot = tid;
            while slot < n_tasks {
                let task = order_ref[slot];
                // SAFETY: each `task` operates on a strictly disjoint layer of `self` and
                // its corresponding disjoint gradient fields in `chunk_grads[0]`, while only
                // reading the matching disjoint fields of `chunk_grads[1..n_chunks]`.
                unsafe {
                    let agg = &mut *cg_ptr.as_ptr();
                    if task < n_enc {
                        let idx = task;
                        for c in 1..n_chunks {
                            let other = &*cg_ptr.as_ptr().add(c);
                            agg.enc[idx].add_assign(&other.enc[idx]);
                        }
                        let blk = &mut *enc_ptr.as_ptr().add(idx);
                        let g = &agg.enc[idx];
                        blk.lin.adam_step(&g.gw, &g.gb, lr, inv_batch, bc1, bc2);
                        blk.bn.adam_step(&g.gg, &g.gbeta, lr, inv_batch, bc1, bc2);
                        blk.bn
                            .update_running_scaled(&g.batch_mean, &g.batch_var, inv_stats, 0.1);
                    } else if task < n_enc + n_dec {
                        let idx = task - n_enc;
                        for c in 1..n_chunks {
                            let other = &*cg_ptr.as_ptr().add(c);
                            agg.dec[idx].add_assign(&other.dec[idx]);
                        }
                        let blk = &mut *dec_ptr.as_ptr().add(idx);
                        let g = &agg.dec[idx];
                        blk.lin.adam_step(&g.gw, &g.gb, lr, inv_batch, bc1, bc2);
                        blk.bn.adam_step(&g.gg, &g.gbeta, lr, inv_batch, bc1, bc2);
                        blk.bn
                            .update_running_scaled(&g.batch_mean, &g.batch_var, inv_stats, 0.1);
                    } else if task == n_enc + n_dec {
                        for c in 1..n_chunks {
                            let other = &*cg_ptr.as_ptr().add(c);
                            add_assign_f32(&mut agg.out_gw, &other.out_gw);
                            add_assign_f32(&mut agg.out_gb, &other.out_gb);
                        }
                        let out_h = &mut *out_ptr.as_ptr();
                        out_h.adam_step(&agg.out_gw, &agg.out_gb, lr, inv_batch, bc1, bc2);
                    } else {
                        for c in 1..n_chunks {
                            let other = &*cg_ptr.as_ptr().add(c);
                            add_assign_f32(&mut agg.mu_gw, &other.mu_gw);
                            add_assign_f32(&mut agg.mu_gb, &other.mu_gb);
                            add_assign_f32(&mut agg.lv_gw, &other.lv_gw);
                            add_assign_f32(&mut agg.lv_gb, &other.lv_gb);
                        }
                        let mu_h = &mut *mu_ptr.as_ptr();
                        let lv_h = &mut *lv_ptr.as_ptr();
                        mu_h.adam_step(&agg.mu_gw, &agg.mu_gb, lr, inv_batch, bc1, bc2);
                        lv_h.adam_step(&agg.lv_gw, &agg.lv_gb, lr, inv_batch, bc1, bc2);
                    }
                }
                slot += active_workers;
            }
        });

        total_loss
    }

    /// Encode a contiguous chunk of contigs in eval mode (returning raw `mu`).
    fn encode_eval(&self, x_chunk: &[f32], n_rows: usize, out_mu: &mut [f32]) {
        const LEAKY: f32 = 0.01;
        const CHUNK: usize = 512;
        let in_d = self.in_dim;
        let lat_d = self.latent_dim;
        let max_h = self
            .enc_blocks
            .iter()
            .map(|b| b.lin.out_dim)
            .max()
            .unwrap_or(1);

        let mut buf_a = vec![0.0f32; CHUNK * max_h];
        let mut buf_b = vec![0.0f32; CHUNK * max_h];

        let mut row = 0usize;
        while row < n_rows {
            let b = (n_rows - row).min(CHUNK);
            let x_sub = &x_chunk[row * in_d..(row + b) * in_d];
            let mut cur_in_a = false;
            for (idx, blk) in self.enc_blocks.iter().enumerate() {
                let h = blk.lin.out_dim;
                let bh = b * h;
                if idx == 0 {
                    blk.lin.forward(x_sub, b, &mut buf_a[..bh]);
                } else if cur_in_a {
                    blk.lin
                        .forward(&buf_a[..b * blk.lin.in_dim], b, &mut buf_b[..bh]);
                } else {
                    blk.lin
                        .forward(&buf_b[..b * blk.lin.in_dim], b, &mut buf_a[..bh]);
                }
                let lin_buf = if idx == 0 || !cur_in_a {
                    &mut buf_a[..bh]
                } else {
                    &mut buf_b[..bh]
                };
                for v in lin_buf.iter_mut() {
                    if *v <= 0.0 {
                        *v *= LEAKY;
                    }
                }
                if idx == 0 || !cur_in_a {
                    blk.bn.forward_eval(&buf_a[..bh], b, &mut buf_b[..bh]);
                    cur_in_a = false;
                } else {
                    blk.bn.forward_eval(&buf_b[..bh], b, &mut buf_a[..bh]);
                    cur_in_a = true;
                }
            }
            let enc_last = if cur_in_a {
                &buf_a[..b * self.mu_head.in_dim]
            } else {
                &buf_b[..b * self.mu_head.in_dim]
            };
            self.mu_head
                .forward(enc_last, b, &mut out_mu[row * lat_d..(row + b) * lat_d]);
            row += b;
        }
    }
}

/// Train the pure-Rust VAMB VAE and return L2-normalized latent embeddings.
/// Fixed virtual GhostBN chunking (`VIRTUAL_CHUNKS = 4`, independent of `--threads`)
/// yields bit-identical training and embeddings for any `--threads >= 1`.
pub fn train_and_encode_vae(dataset: &FeatureDataset, cfg: &VaeConfig) -> EncodeResult {
    const VIRTUAL_CHUNKS: usize = 4;
    let n = dataset.n_contigs;
    let in_d = dataset.input_dim();
    let lat_d = cfg.latent_dim;
    let alpha = cfg
        .alpha_override
        .unwrap_or_else(|| if dataset.n_samples > 1 { 0.15 } else { 0.50 });

    let x_all = dataset.build_input_matrix();
    let mut rng = Rng::seed_from_u64(cfg.seed);
    let mut model = VaeModel::new(in_d, cfg.hidden_dim, cfg.hidden_layers, lat_d, &mut rng);

    let n_threads = cfg.threads.max(1);
    let max_chunks = VIRTUAL_CHUNKS;
    let mut pool = WorkerPool::new(n_threads);

    let mut order: Vec<usize> = (0..n).collect();
    let mut step = 0usize;
    let mut final_loss = 0.0f32;

    // VAMB-style batch-size doubling schedule (128 -> 256 -> 512 -> 1024 for default 256).
    let base_bs = cfg.batch_size.max(32).min(n.max(32));
    let mut cur_bs = (base_bs / 2).max(64).min(n.max(16));
    let double_ep1 = (cfg.epochs / 4).max(1);
    let double_ep2 = (cfg.epochs / 2).max(2);
    let double_ep3 = ((cfg.epochs * 3) / 4).max(3);

    // Pre-allocate per-worker workspaces and per-chunk gradient buffers once.
    let init_sub_b = ((cur_bs + max_chunks - 1) / max_chunks).max(64);
    let mut workspaces: Vec<VaeWorkspace> = (0..n_threads)
        .map(|_| VaeWorkspace::new(&model, init_sub_b))
        .collect();
    let mut chunk_grads: Vec<VaeGrads> = (0..max_chunks).map(|_| model.new_grads()).collect();
    let mut chunk_seeds: Vec<u64> = vec![0u64; max_chunks];

    // Precompute load-balanced parameter-update task order (heaviest hidden layers first).
    let n_enc = model.enc_blocks.len();
    let n_dec = model.dec_blocks.len();
    let mut task_order: Vec<usize> = Vec::with_capacity(n_enc + n_dec + 2);
    for i in (0..n_enc).rev() {
        task_order.push(i);
        if i < n_dec {
            task_order.push(n_enc + i);
        }
    }
    for i in (n_enc..n_dec).rev() {
        task_order.push(n_enc + i);
    }
    task_order.push(n_enc + n_dec);
    task_order.push(n_enc + n_dec + 1);

    for ep in 0..cfg.epochs {
        if ep == double_ep1 || ep == double_ep2 || ep == double_ep3 {
            cur_bs = (cur_bs * 2).min(1024).min(n.max(16));
        }
        rng.shuffle(&mut order);

        // Cosine learning rate decay down to 0.1 * lr over the last half of training.
        let progress = (ep as f32) / (cfg.epochs.max(1) as f32);
        let lr = if progress > 0.5 {
            let p = (progress - 0.5) * 2.0;
            cfg.lr * (0.1 + 0.45 * (1.0 + (std::f32::consts::PI * p).cos()))
        } else {
            cfg.lr
        };

        let mut ep_loss = 0.0f64;
        let mut ep_count = 0usize;
        let mut pos = 0usize;

        while pos < n {
            let end = (pos + cur_bs).min(n);
            let b_total = end - pos;
            if b_total < 4 && pos > 0 {
                break;
            }
            let batch_indices = &order[pos..end];
            pos = end;

            // Deterministic virtual GhostBN chunking: keeping each chunk >= 32 rows
            // yields bit-identical training trajectories across all thread counts.
            let n_chunks = max_chunks.min((b_total / 32).max(1));
            let chunk_rows = (b_total + n_chunks - 1) / n_chunks;
            for c in 0..n_chunks {
                chunk_seeds[c] = rng.next_u64();
            }

            let active_workers = n_threads.min(n_chunks);
            let model_ref = &model;
            let x_all_ref = &x_all;
            let seeds_ref = &chunk_seeds[..n_chunks];
            let ws_ptr = SyncMutPtr::new(workspaces.as_mut_ptr());
            let cg_ptr = SyncMutPtr::new(chunk_grads.as_mut_ptr());
            let n_samp = dataset.n_samples;
            let drop_p = cfg.dropout;
            let beta_v = cfg.beta;

            pool.run(active_workers, |tid| {
                // SAFETY: each worker exclusively owns `workspaces[tid]` and disjoint
                // chunk indices `c = tid, tid + active_workers, ...` in `chunk_grads`.
                let ws = unsafe { &mut *ws_ptr.as_ptr().add(tid) };
                let mut c = tid;
                while c < n_chunks {
                    let tg = unsafe { &mut *cg_ptr.as_ptr().add(c) };
                    tg.zero();
                    let r_start = c * chunk_rows;
                    if r_start < b_total {
                        let r_end = (r_start + chunk_rows).min(b_total);
                        let sub_indices = &batch_indices[r_start..r_end];
                        let mut trng = Rng::seed_from_u64(seeds_ref[c]);
                        model_ref.forward_backward_chunk(
                            x_all_ref,
                            sub_indices,
                            n_samp,
                            alpha,
                            beta_v,
                            drop_p,
                            &mut trng,
                            ws,
                            tg,
                        );
                    }
                    c += active_workers;
                }
            });

            step += 1;
            let batch_loss = model.reduce_and_apply_parallel(
                &mut pool,
                &mut chunk_grads,
                n_chunks,
                &task_order,
                b_total,
                lr,
                step,
            );
            ep_loss += batch_loss;
            ep_count += b_total;
        }
        final_loss = (ep_loss / (ep_count.max(1) as f64)) as f32;
    }

    // Parallel eval inference producing L2-normalized latent vectors.
    let mut embeddings = vec![0.0f32; n * lat_d];
    let eff_threads = n_threads.min(n.max(1));
    let chunk_rows = (n + eff_threads - 1) / eff_threads;
    let model_ref = &model;
    let x_ref = &x_all;
    let emb_ptr = SyncMutPtr::new(embeddings.as_mut_ptr());

    pool.run(eff_threads, |tid| {
        let r_start = tid * chunk_rows;
        if r_start >= n {
            return;
        }
        let r_end = (r_start + chunk_rows).min(n);
        let n_rows = r_end - r_start;
        let sub_x = &x_ref[r_start * in_d..r_end * in_d];
        // SAFETY: each worker writes strictly disjoint output rows `[r_start..r_end]`.
        let out_slice = unsafe {
            std::slice::from_raw_parts_mut(emb_ptr.as_ptr().add(r_start * lat_d), n_rows * lat_d)
        };
        model_ref.encode_eval(sub_x, n_rows, out_slice);
    });

    l2_normalize_rows(&mut embeddings, n, lat_d);

    EncodeResult {
        embeddings,
        latent_dim: lat_d,
        final_loss,
    }
}

/// Fast whitened joint TNF + abundance linear encoder using exact covariance
/// Jacobi eigendecomposition and regularized whitening.
pub fn encode_linear_whitened(
    dataset: &FeatureDataset,
    latent_dim: usize,
    alpha_override: Option<f32>,
    threads: usize,
) -> EncodeResult {
    let n = dataset.n_contigs;
    let s = dataset.n_samples;
    let alpha = alpha_override.unwrap_or_else(|| if s > 1 { 0.20 } else { 0.50 });
    let d = if s > 1 {
        N_TNF_KERNEL + s + 1
    } else {
        N_TNF_KERNEL + 1
    };

    let mut x = vec![0.0f32; n * d];
    let w_tnf = (alpha / (N_TNF_KERNEL as f32)).sqrt();

    if s > 1 {
        let mut mean_ab = vec![0.0f64; s];
        for i in 0..n {
            let ab = &dataset.abundance[i * s..(i + 1) * s];
            for j in 0..s {
                mean_ab[j] += (ab[j].max(0.0) as f64).sqrt();
            }
        }
        for m in &mut mean_ab {
            *m /= n.max(1) as f64;
        }
        let mut total_ab_var = 0.0f64;
        for i in 0..n {
            let ab = &dataset.abundance[i * s..(i + 1) * s];
            for j in 0..s {
                let diff = (ab[j].max(0.0) as f64).sqrt() - mean_ab[j];
                total_ab_var += diff * diff;
            }
        }
        total_ab_var /= n.max(1) as f64;
        let s_f = s as f32;
        let w_coab =
            (((1.0 - alpha) * (s_f - 1.0) / s_f) as f64 / total_ab_var.max(1e-8)).sqrt() as f32;
        let w_tot = ((1.0 - alpha) / s_f).sqrt();

        for i in 0..n {
            let row = &mut x[i * d..(i + 1) * d];
            let tnf = &dataset.tnf[i * N_TNF_KERNEL..(i + 1) * N_TNF_KERNEL];
            for j in 0..N_TNF_KERNEL {
                row[j] = tnf[j] * w_tnf;
            }
            let ab = &dataset.abundance[i * s..(i + 1) * s];
            for j in 0..s {
                row[N_TNF_KERNEL + j] = ((ab[j].max(0.0)).sqrt() - mean_ab[j] as f32) * w_coab;
            }
            row[N_TNF_KERNEL + s] = dataset.log_total_depth[i] * w_tot;
        }
    } else {
        let w_ab = (1.0 - alpha).sqrt();
        for i in 0..n {
            let row = &mut x[i * d..(i + 1) * d];
            let tnf = &dataset.tnf[i * N_TNF_KERNEL..(i + 1) * N_TNF_KERNEL];
            for j in 0..N_TNF_KERNEL {
                row[j] = tnf[j] * w_tnf;
            }
            row[N_TNF_KERNEL] = dataset.abundance[i] * w_ab;
        }
    }

    let n_threads = threads.max(1).min(n.max(1));
    let chunk_rows = (n + n_threads - 1) / n_threads;
    let x_ref = &x;
    let mut partial_covs: Vec<Vec<f64>> = (0..n_threads).map(|_| vec![0.0f64; d * d]).collect();

    std::thread::scope(|sc| {
        for (t_idx, cov) in partial_covs.iter_mut().enumerate() {
            let r_start = t_idx * chunk_rows;
            if r_start >= n {
                continue;
            }
            let r_end = (r_start + chunk_rows).min(n);
            sc.spawn(move || {
                for r in r_start..r_end {
                    let row = &x_ref[r * d..(r + 1) * d];
                    for i in 0..d {
                        let xi = row[i] as f64;
                        let ci = &mut cov[i * d..(i + 1) * d];
                        for j in i..d {
                            ci[j] += xi * (row[j] as f64);
                        }
                    }
                }
            });
        }
    });

    let mut cov = vec![0.0f64; d * d];
    let inv_n = 1.0 / (n.max(1) as f64);
    for p in &partial_covs {
        for i in 0..d {
            for j in i..d {
                cov[i * d + j] += p[i * d + j];
            }
        }
    }
    for i in 0..d {
        for j in i..d {
            let v = cov[i * d + j] * inv_n;
            cov[i * d + j] = v;
            cov[j * d + i] = v;
        }
    }

    let (eigvals, eigvecs) = jacobi_eigen_sym(&mut cov, d);

    let mut idx_order: Vec<usize> = (0..d).collect();
    idx_order.sort_by(|&a, &b| eigvals[b].total_cmp(&eigvals[a]));

    let k = latent_dim.min(d);
    let trace: f64 = eigvals.iter().map(|&v| v.max(0.0)).sum();
    let lam_max = idx_order
        .first()
        .map(|&i| eigvals[i].max(0.0))
        .unwrap_or(1.0);
    let reg = 0.05 * lam_max + 1e-6;

    // Projection matrix P_T stored as [d, k] for fast SGEMM X * P_T.
    let mut proj_t = vec![0.0f32; d * k];
    for (out_j, &eig_idx) in idx_order.iter().take(k).enumerate() {
        let lam = eigvals[eig_idx].max(0.0);
        let scale = (lam.sqrt() / (lam + reg).powf(0.75)) as f32;
        for row in 0..d {
            proj_t[row * k + out_j] = (eigvecs[row * d + eig_idx] as f32) * scale;
        }
    }

    let mut embeddings = vec![0.0f32; n * k];
    let proj_ref = &proj_t;
    std::thread::scope(|sc| {
        for (t_idx, out_chunk) in embeddings.chunks_mut(chunk_rows * k).enumerate() {
            let r_start = t_idx * chunk_rows;
            let n_rows = out_chunk.len() / k;
            let sub_x = &x_ref[r_start * d..(r_start + n_rows) * d];
            sc.spawn(move || {
                sgemm_f32(sub_x, proj_ref, out_chunk, n_rows, d, k, SgemmInit::Zero);
            });
        }
    });

    l2_normalize_rows(&mut embeddings, n, k);

    let explained: f64 = idx_order
        .iter()
        .take(k)
        .map(|&i| eigvals[i].max(0.0))
        .sum::<f64>()
        / trace.max(1e-12);

    EncodeResult {
        embeddings,
        latent_dim: k,
        final_loss: (1.0 - explained) as f32,
    }
}

/// L2-normalize every contig latent vector to unit length without mean-centering
/// (matching upstream VAMB `cluster._normalize`, with uniform unit fallback for zero rows).
pub fn l2_normalize_rows(mat: &mut [f32], n_rows: usize, dim: usize) {
    if n_rows == 0 || dim == 0 {
        return;
    }
    let zero_fill = 1.0 / (dim as f32).sqrt();
    for i in 0..n_rows {
        let row = &mut mat[i * dim..(i + 1) * dim];
        let mut n2 = 0.0f32;
        for &v in row.iter() {
            n2 += v * v;
        }
        if n2 > 1e-12 {
            let inv = 1.0 / n2.sqrt();
            for v in row.iter_mut() {
                *v *= inv;
            }
        } else {
            for v in row.iter_mut() {
                *v = zero_fill;
            }
        }
    }
}

/// Cyclic Jacobi eigendecomposition for a symmetric `n x n` matrix.
fn jacobi_eigen_sym(a: &mut [f64], n: usize) -> (Vec<f64>, Vec<f64>) {
    let mut v = vec![0.0f64; n * n];
    for i in 0..n {
        v[i * n + i] = 1.0;
    }

    let max_sweeps = 60;
    for _sweep in 0..max_sweeps {
        let mut off_max = 0.0f64;
        for p in 0..n {
            for q in (p + 1)..n {
                let apq = a[p * n + q];
                let abs_apq = apq.abs();
                if abs_apq > off_max {
                    off_max = abs_apq;
                }
                if abs_apq < 1e-12 {
                    continue;
                }
                let app = a[p * n + p];
                let aqq = a[q * n + q];
                let tau = (aqq - app) / (2.0 * apq);
                let t = if tau >= 0.0 {
                    1.0 / (tau + (1.0 + tau * tau).sqrt())
                } else {
                    -1.0 / (-tau + (1.0 + tau * tau).sqrt())
                };
                let c = 1.0 / (1.0 + t * t).sqrt();
                let s = t * c;

                a[p * n + p] = app - t * apq;
                a[q * n + q] = aqq + t * apq;
                a[p * n + q] = 0.0;
                a[q * n + p] = 0.0;

                for r in 0..n {
                    if r != p && r != q {
                        let arp = a[r * n + p];
                        let arq = a[r * n + q];
                        let nrp = c * arp - s * arq;
                        let nrq = s * arp + c * arq;
                        a[r * n + p] = nrp;
                        a[p * n + r] = nrp;
                        a[r * n + q] = nrq;
                        a[q * n + r] = nrq;
                    }
                    let vrp = v[r * n + p];
                    let vrq = v[r * n + q];
                    v[r * n + p] = c * vrp - s * vrq;
                    v[r * n + q] = s * vrp + c * vrq;
                }
            }
        }
        if off_max < 1e-11 {
            break;
        }
    }

    let eigvals: Vec<f64> = (0..n).map(|i| a[i * n + i]).collect();
    (eigvals, v)
}
