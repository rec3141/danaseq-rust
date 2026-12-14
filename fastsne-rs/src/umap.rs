//! Pure-Rust UMAP: fuzzy simplicial set construction and deterministic negative-sampling SGD.

use crate::knn::KnnGraph;
use crate::rng::Rng;

/// Configuration for UMAP 2D embedding.
#[derive(Clone, Debug)]
pub struct UmapConfig {
    pub n_neighbors: usize,
    pub min_dist: f64,
    pub spread: f64,
    pub epochs: usize,
    pub neg_sample_rate: usize,
    pub learning_rate: f64,
    pub seed: u64,
    pub threads: usize,
}

impl Default for UmapConfig {
    fn default() -> Self {
        Self {
            n_neighbors: 15,
            min_dist: 0.1,
            spread: 1.0,
            epochs: 200,
            neg_sample_rate: 5,
            learning_rate: 1.0,
            seed: 42,
            threads: 2,
        }
    }
}

/// Directed edge of the symmetrized fuzzy simplicial set.
#[derive(Clone, Copy, Debug)]
struct FuzzyEdge {
    head: u32,
    tail: u32,
    weight: f64,
}

/// Fits UMAP curve parameters `(a, b)` for `1 / (1 + a * x^(2b))` via damped Gauss-Newton.
pub fn fit_ab_params(spread: f64, min_dist: f64) -> (f64, f64) {
    if (spread - 1.0).abs() < 1e-12 && (min_dist - 0.1).abs() < 1e-12 {
        return (1.576943460405378, 0.8950608781227859);
    }
    let n_pts = 300usize;
    let mut xv = Vec::with_capacity(n_pts);
    let mut yv = Vec::with_capacity(n_pts);
    let max_x = 3.0 * spread;
    for i in 0..n_pts {
        let x = max_x * (i as f64) / ((n_pts - 1) as f64);
        let y = if x <= min_dist {
            1.0
        } else {
            (-(x - min_dist) / spread).exp()
        };
        xv.push(x);
        yv.push(y);
    }

    let mut a = 1.5f64;
    let mut b = 0.9f64;
    let mut lambda = 1e-3f64;

    let eval_loss = |aa: f64, bb: f64| -> f64 {
        let mut sse = 0.0;
        for (&x, &y) in xv.iter().zip(yv.iter()) {
            let pred = if x == 0.0 {
                1.0
            } else {
                1.0 / (1.0 + aa * x.powf(2.0 * bb))
            };
            let r = pred - y;
            sse += r * r;
        }
        sse
    };

    let mut cur_loss = eval_loss(a, b);
    for _ in 0..100 {
        let mut h00 = 0.0f64;
        let mut h01 = 0.0f64;
        let mut h11 = 0.0f64;
        let mut g0 = 0.0f64;
        let mut g1 = 0.0f64;

        for (&x, &y) in xv.iter().zip(yv.iter()) {
            if x <= 0.0 {
                continue;
            }
            let x2b = x.powf(2.0 * b);
            let denom = 1.0 + a * x2b;
            let pred = 1.0 / denom;
            let r = pred - y;
            let inv_d2 = pred * pred;
            let ja = -x2b * inv_d2;
            let jb = -2.0 * a * x2b * x.ln() * inv_d2;

            h00 += ja * ja;
            h01 += ja * jb;
            h11 += jb * jb;
            g0 += ja * r;
            g1 += jb * r;
        }

        let d00 = h00 + lambda;
        let d11 = h11 + lambda;
        let det = d00 * d11 - h01 * h01;
        if det.abs() < 1e-18 {
            break;
        }
        let step_a = -(d11 * g0 - h01 * g1) / det;
        let step_b = -(-h01 * g0 + d00 * g1) / det;

        let na = (a + step_a).max(1e-4);
        let nb = (b + step_b).clamp(1e-3, 10.0);
        let new_loss = eval_loss(na, nb);
        if new_loss < cur_loss {
            let improvement = cur_loss - new_loss;
            a = na;
            b = nb;
            cur_loss = new_loss;
            lambda = (lambda * 0.5).max(1e-9);
            if improvement < 1e-12 {
                break;
            }
        } else {
            lambda = (lambda * 5.0).min(1e6);
        }
    }
    (a, b)
}

/// Computes local connectivity `rho_i` and smooth bandwidth `sigma_i` for every node in parallel.
fn smooth_knn_dists(knn: &KnnGraph, threads: usize) -> (Vec<f64>, Vec<f64>) {
    let n = knn.n_rows;
    let k = knn.k;
    let mut rhos = vec![0.0f64; n];
    let mut sigmas = vec![1.0f64; n];
    if n == 0 || k == 0 {
        return (rhos, sigmas);
    }

    let mut mean_dist = 0.0f64;
    for &d2 in &knn.dist_sq {
        mean_dist += (d2.max(0.0) as f64).sqrt();
    }
    mean_dist /= (n * k) as f64;
    let min_k_dist_scale = 1e-3 * mean_dist.max(1e-6);

    let target = (k as f64).log2().max(1.0);
    let eff_threads = threads.max(1).min(n);
    let chunk = (n + eff_threads - 1) / eff_threads;

    std::thread::scope(|s| {
        let mut r_chunks = rhos.chunks_mut(chunk);
        let mut s_chunks = sigmas.chunks_mut(chunk);
        let d_ref = &knn.dist_sq;
        for t in 0..eff_threads {
            let start = t * chunk;
            if start >= n {
                break;
            }
            let end = (start + chunk).min(n);
            let rc = r_chunks.next().unwrap();
            let sc = s_chunks.next().unwrap();
            s.spawn(move || {
                let mut dists = vec![0.0f64; k];
                for (local_i, i) in (start..end).enumerate() {
                    let row = &d_ref[i * k..(i + 1) * k];
                    let mut row_mean = 0.0f64;
                    let mut rho = 0.0f64;
                    for m in 0..k {
                        let d = (row[m].max(0.0) as f64).sqrt();
                        dists[m] = d;
                        row_mean += d;
                        if rho == 0.0 && d > 0.0 {
                            rho = d;
                        }
                    }
                    row_mean /= k as f64;
                    rc[local_i] = rho;

                    let mut lo = 0.0f64;
                    let mut hi = f64::INFINITY;
                    let mut mid = 1.0f64;
                    for _ in 0..64 {
                        let mut psum = 0.0f64;
                        for &d in &dists {
                            let diff = d - rho;
                            if diff > 0.0 {
                                psum += (-diff / mid).exp();
                            } else {
                                psum += 1.0;
                            }
                        }
                        if (psum - target).abs() < 1e-5 {
                            break;
                        }
                        if psum > target {
                            hi = mid;
                            mid = 0.5 * (lo + hi);
                        } else {
                            lo = mid;
                            if hi.is_infinite() {
                                mid *= 2.0;
                            } else {
                                mid = 0.5 * (lo + hi);
                            }
                        }
                    }

                    let floor = if rho > 0.0 {
                        1e-3 * row_mean.max(1e-6)
                    } else {
                        min_k_dist_scale
                    };
                    sc[local_i] = mid.max(floor);
                }
            });
        }
    });

    (rhos, sigmas)
}

/// Constructs the symmetrized fuzzy simplicial set edge list (`w_ij = w_{i->j} + w_{j->i} - w_{i->j} w_{j->i}`).
fn build_fuzzy_graph(knn: &KnnGraph, rhos: &[f64], sigmas: &[f64], epochs: usize) -> Vec<FuzzyEdge> {
    let n = knn.n_rows;
    let k = knn.k;
    let mut row_edges: Vec<Vec<(u32, f64)>> = vec![Vec::with_capacity(k * 2); n];

    for i in 0..n {
        let idx_row = &knn.indices[i * k..(i + 1) * k];
        let d2_row = &knn.dist_sq[i * k..(i + 1) * k];
        let rho = rhos[i];
        let sigma = sigmas[i];
        for m in 0..k {
            let j = idx_row[m] as usize;
            if i == j {
                continue;
            }
            let d = (d2_row[m].max(0.0) as f64).sqrt();
            let w = if d <= rho {
                1.0
            } else {
                (-(d - rho) / sigma).exp()
            };
            if w > 0.0 {
                row_edges[i].push((j as u32, w));
                row_edges[j].push((i as u32, w));
            }
        }
    }

    let mut edges = Vec::with_capacity(n * k * 2);
    let mut max_w = 0.0f64;

    for (i, entries) in row_edges.iter_mut().enumerate() {
        entries.sort_unstable_by_key(|&(j, _)| j);
        let mut idx = 0usize;
        while idx < entries.len() {
            let col = entries[idx].0;
            let w1 = entries[idx].1;
            idx += 1;
            let w = if idx < entries.len() && entries[idx].0 == col {
                let w2 = entries[idx].1;
                idx += 1;
                while idx < entries.len() && entries[idx].0 == col {
                    idx += 1;
                }
                w1 + w2 - w1 * w2
            } else {
                w1
            };
            if w > max_w {
                max_w = w;
            }
            edges.push(FuzzyEdge {
                head: i as u32,
                tail: col,
                weight: w,
            });
        }
    }

    let min_w = max_w / (epochs.max(1) as f64);
    edges.retain(|e| e.weight >= min_w);
    edges
}

/// Runs pure-Rust UMAP optimization starting from `init_coords` and returns final 2D coordinates.
pub fn run_umap(
    knn: &KnnGraph,
    init_coords: Vec<[f64; 2]>,
    cfg: &UmapConfig,
) -> Vec<[f64; 2]> {
    let n = knn.n_rows;
    if n <= 1 || knn.k == 0 {
        return init_coords;
    }

    let (rhos, sigmas) = smooth_knn_dists(knn, cfg.threads);
    let edges = build_fuzzy_graph(knn, &rhos, &sigmas, cfg.epochs);
    if edges.is_empty() {
        return init_coords;
    }

    let (a, b) = fit_ab_params(cfg.spread, cfg.min_dist);
    let max_weight = edges.iter().map(|e| e.weight).fold(0.0f64, f64::max);
    let n_edges = edges.len();

    let mut epochs_per_sample = Vec::with_capacity(n_edges);
    let mut epoch_of_next_sample = Vec::with_capacity(n_edges);
    let mut epochs_per_neg_sample = Vec::with_capacity(n_edges);
    let mut epoch_of_next_neg_sample = Vec::with_capacity(n_edges);
    let neg_rate = cfg.neg_sample_rate.max(1) as f64;

    for e in &edges {
        let eps = max_weight / e.weight;
        epochs_per_sample.push(eps);
        epoch_of_next_sample.push(eps);
        let epns = eps / neg_rate;
        epochs_per_neg_sample.push(epns);
        epoch_of_next_neg_sample.push(epns);
    }

    let mut y = init_coords;
    let mut rng = Rng::from_stream(cfg.seed, 0x554d41505f534744);
    let epochs = cfg.epochs.max(1);
    let inv_epochs = 1.0 / (epochs as f64);

    for ep in 0..epochs {
        let ep_f = ep as f64;
        let alpha = cfg.learning_rate * (1.0 - ep_f * inv_epochs);

        for ei in 0..n_edges {
            if epoch_of_next_sample[ei] > ep_f {
                continue;
            }
            let i = edges[ei].head as usize;
            let j = edges[ei].tail as usize;

            // Attractive update along fuzzy simplicial edge (i, j).
            let dx = y[i][0] - y[j][0];
            let dy = y[i][1] - y[j][1];
            let d2 = dx * dx + dy * dy;
            if d2 > 0.0 {
                let d2_b = d2.powf(b);
                let grad_coeff = (-2.0 * a * b * (d2_b / d2)) / (1.0 + a * d2_b);
                let gx = (grad_coeff * dx).clamp(-4.0, 4.0);
                let gy = (grad_coeff * dy).clamp(-4.0, 4.0);
                y[i][0] += alpha * gx;
                y[i][1] += alpha * gy;
                y[j][0] -= alpha * gx;
                y[j][1] -= alpha * gy;
            }

            epoch_of_next_sample[ei] += epochs_per_sample[ei];

            // Negative sampling repulsive updates on i.
            let n_neg = ((ep_f - epoch_of_next_neg_sample[ei]) / epochs_per_neg_sample[ei])
                .floor()
                .max(0.0) as usize;
            let mut yi0 = y[i][0];
            let mut yi1 = y[i][1];
            for _ in 0..n_neg {
                let k = rng.next_usize(n);
                if k == i {
                    continue;
                }
                let rx = yi0 - y[k][0];
                let ry = yi1 - y[k][1];
                let rd2 = rx * rx + ry * ry;
                let (gx, gy) = if rd2 > 0.0 {
                    let grad_coeff = (2.0 * b) / ((0.001 + rd2) * (1.0 + a * rd2.powf(b)));
                    (
                        (grad_coeff * rx).clamp(-4.0, 4.0),
                        (grad_coeff * ry).clamp(-4.0, 4.0),
                    )
                } else {
                    (0.0, 0.0)
                };
                yi0 += alpha * gx;
                yi1 += alpha * gy;
            }
            y[i][0] = yi0;
            y[i][1] = yi1;
            epoch_of_next_neg_sample[ei] += (n_neg as f64) * epochs_per_neg_sample[ei];
        }
    }

    // Center final coordinates around origin.
    let mut mx = 0.0f64;
    let mut my = 0.0f64;
    for pt in &y {
        mx += pt[0];
        my += pt[1];
    }
    mx /= n as f64;
    my /= n as f64;
    for pt in &mut y {
        pt[0] -= mx;
        pt[1] -= my;
    }
    y
}
