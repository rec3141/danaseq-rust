//! Multi-threaded Barnes-Hut 2D t-SNE with perplexity calibration and sparse symmetric P.

use crate::knn::KnnGraph;

/// Configuration for Barnes-Hut 2D t-SNE optimization.
#[derive(Clone, Debug)]
pub struct TsneConfig {
    pub perplexity: f64,
    pub theta: f64,
    pub max_iter: usize,
    pub early_exag: f64,
    pub early_exag_iter: usize,
    pub learning_rate: Option<f64>,
    pub threads: usize,
}

impl Default for TsneConfig {
    fn default() -> Self {
        Self {
            perplexity: 30.0,
            theta: 0.5,
            max_iter: 750,
            early_exag: 12.0,
            early_exag_iter: 250,
            learning_rate: None,
            threads: 2,
        }
    }
}

/// Symmetrized sparse affinity matrix `P` in CSR format.
#[derive(Clone, Debug)]
pub struct SparseP {
    pub n: usize,
    pub row_ptr: Vec<usize>,
    pub col_idx: Vec<u32>,
    pub val: Vec<f64>,
}

/// Computes row conditional Gaussian probabilities `p_{j|i}` matching `perplexity` via bisection.
///
/// Returns `(probs, entropies_bits)` where `probs` is row-major `(n * k)`.
pub fn calibrate_perplexity(knn: &KnnGraph, perplexity: f64, threads: usize) -> (Vec<f64>, Vec<f64>) {
    let n = knn.n_rows;
    let k = knn.k;
    let mut probs = vec![0.0f64; n * k];
    let mut entropies = vec![0.0f64; n];
    if n == 0 || k == 0 {
        return (probs, entropies);
    }

    let eff_perp = perplexity.clamp(1.0, ((k as f64) - 1e-3).max(1.0));
    let target_h = eff_perp.ln();
    let eff_threads = threads.max(1).min(n);
    let chunk = (n + eff_threads - 1) / eff_threads;

    std::thread::scope(|s| {
        let mut p_chunks = probs.chunks_mut(chunk * k);
        let mut h_chunks = entropies.chunks_mut(chunk);
        for t in 0..eff_threads {
            let start = t * chunk;
            if start >= n {
                break;
            }
            let end = (start + chunk).min(n);
            let pc = p_chunks.next().unwrap();
            let hc = h_chunks.next().unwrap();
            let d_ref = &knn.dist_sq;
            s.spawn(move || {
                for (local_i, i) in (start..end).enumerate() {
                    let dists = &d_ref[i * k..(i + 1) * k];
                    let out_row = &mut pc[local_i * k..(local_i + 1) * k];
                    hc[local_i] = solve_row_perplexity(dists, target_h, out_row);
                }
            });
        }
    });

    (probs, entropies)
}

/// Solves `H(p_i(beta)) = target_h` (in nats) via bisection and returns achieved entropy in bits.
pub fn solve_row_perplexity(dist_sq: &[f32], target_h_nats: f64, out_p: &mut [f64]) -> f64 {
    let k = dist_sq.len();
    if k == 0 {
        return 0.0;
    }
    let min_d2 = dist_sq.iter().copied().fold(f32::INFINITY, f32::min) as f64;
    let max_d2 = dist_sq.iter().copied().fold(0.0f32, f32::max) as f64;
    if (max_d2 - min_d2) <= 1e-18 {
        let inv = 1.0 / (k as f64);
        out_p.fill(inv);
        return (k as f64).log2();
    }

    let mut beta = 1.0f64;
    let mut beta_min = 0.0f64;
    let mut beta_max = f64::INFINITY;
    let mut sum_e = 0.0f64;

    for _ in 0..64 {
        sum_e = 0.0;
        let mut sum_de = 0.0f64;
        for m in 0..k {
            let d = (dist_sq[m] as f64 - min_d2).max(0.0);
            let e = (-beta * d).exp();
            out_p[m] = e;
            sum_e += e;
            sum_de += d * e;
        }
        if sum_e <= 1e-300 {
            beta_max = beta;
            beta = 0.5 * (beta_min + beta_max);
            continue;
        }
        let h_nats = sum_e.ln() + beta * (sum_de / sum_e);
        let diff = h_nats - target_h_nats;
        if diff.abs() < 1e-7 {
            break;
        }
        if diff > 0.0 {
            beta_min = beta;
            beta = if beta_max.is_infinite() {
                beta * 2.0
            } else {
                0.5 * (beta + beta_max)
            };
        } else {
            beta_max = beta;
            beta = 0.5 * (beta + beta_min);
        }
    }

    if sum_e <= 1e-300 {
        let inv = 1.0 / (k as f64);
        out_p.fill(inv);
    } else {
        let inv = 1.0 / sum_e;
        for p in out_p.iter_mut() {
            *p *= inv;
        }
    }

    let mut h_bits = 0.0f64;
    for &p in out_p.iter() {
        if p > 1e-300 {
            h_bits -= p * p.log2();
        }
    }
    h_bits
}

/// Builds symmetrized sparse matrix `P_{ij} = (p_{j|i} + p_{i|j}) / (2N)` normalized to sum 1.
pub fn build_symmetric_p(knn: &KnnGraph, cond_probs: &[f64]) -> SparseP {
    let n = knn.n_rows;
    let k = knn.k;
    if n == 0 || k == 0 {
        return SparseP {
            n,
            row_ptr: vec![0; n + 1],
            col_idx: Vec::new(),
            val: Vec::new(),
        };
    }

    // Collect directed entries (i, j, p) and transpose (j, i, p) into buckets per row.
    let mut row_entries: Vec<Vec<(u32, f64)>> = vec![Vec::with_capacity(k * 2); n];
    for i in 0..n {
        let idx_row = &knn.indices[i * k..(i + 1) * k];
        let p_row = &cond_probs[i * k..(i + 1) * k];
        for m in 0..k {
            let j = idx_row[m] as usize;
            let p = p_row[m];
            if p > 0.0 && i != j {
                row_entries[i].push((j as u32, p));
                row_entries[j].push((i as u32, p));
            }
        }
    }

    let mut row_ptr = Vec::with_capacity(n + 1);
    let mut col_idx = Vec::with_capacity(n * k * 2);
    let mut val = Vec::with_capacity(n * k * 2);
    row_ptr.push(0);

    let mut total_sum = 0.0f64;
    let denom = 2.0 * (n as f64);

    for entries in &mut row_entries {
        entries.sort_unstable_by_key(|&(j, _)| j);
        let mut idx = 0usize;
        while idx < entries.len() {
            let col = entries[idx].0;
            let mut sum_p = entries[idx].1;
            idx += 1;
            while idx < entries.len() && entries[idx].0 == col {
                sum_p += entries[idx].1;
                idx += 1;
            }
            let sym = (sum_p / denom).max(1e-12);
            col_idx.push(col);
            val.push(sym);
            total_sum += sym;
        }
        row_ptr.push(col_idx.len());
    }

    if total_sum > 0.0 {
        let inv = 1.0 / total_sum;
        for v in &mut val {
            *v *= inv;
        }
    }

    SparseP {
        n,
        row_ptr,
        col_idx,
        val,
    }
}

/// Arena node used while constructing the 2D Quadtree.
#[derive(Clone, Copy, Debug)]
struct QuadNode {
    cx: f64,
    cy: f64,
    half_width: f64,
    com_x: f64,
    com_y: f64,
    mass: u32,
    point_idx: i32,
    children: [u32; 4],
}

/// Cache-compact DFS pre-order threaded Barnes-Hut node (24 bytes, stackless f32 traversal).
#[repr(C)]
#[derive(Clone, Copy, Debug)]
struct FlatNode {
    com_x: f32,
    com_y: f32,
    diag2: f32,
    mass: f32,
    skip_next: u32,
    point_idx: i32,
}

/// Reusable 2D Quadtree flattened into DFS pre-order with skip pointers for stackless traversal.
pub struct QuadTree {
    nodes: Vec<QuadNode>,
    flat: Vec<FlatNode>,
    /// DFS spatial point ordering for cache-coherent parallel repulsive force evaluation.
    spatial_order: Vec<u32>,
}

const MAX_QUAD_DEPTH: usize = 42;

impl QuadTree {
    pub fn with_capacity(n: usize) -> Self {
        Self {
            nodes: Vec::with_capacity(n * 3),
            flat: Vec::with_capacity(n * 3),
            spatial_order: Vec::with_capacity(n),
        }
    }

    /// Rebuilds the quadtree over 2D coordinates `y` and flattens it into DFS pre-order.
    pub fn build(&mut self, y: &[[f64; 2]]) {
        self.nodes.clear();
        self.flat.clear();
        self.spatial_order.clear();
        if y.is_empty() {
            return;
        }
        let mut min_x = f64::INFINITY;
        let mut max_x = f64::NEG_INFINITY;
        let mut min_y = f64::INFINITY;
        let mut max_y = f64::NEG_INFINITY;
        for p in y {
            if p[0] < min_x {
                min_x = p[0];
            }
            if p[0] > max_x {
                max_x = p[0];
            }
            if p[1] < min_y {
                min_y = p[1];
            }
            if p[1] > max_y {
                max_y = p[1];
            }
        }
        let cx = 0.5 * (min_x + max_x);
        let cy = 0.5 * (min_y + max_y);
        let half_w = (0.5 * (max_x - min_x))
            .max(0.5 * (max_y - min_y))
            .max(1e-6)
            * 1.0001
            + 1e-6;

        self.nodes.push(QuadNode {
            cx,
            cy,
            half_width: half_w,
            com_x: 0.0,
            com_y: 0.0,
            mass: 0,
            point_idx: -1,
            children: [0; 4],
        });

        for (i, p) in y.iter().enumerate() {
            self.insert(0, i as i32, p[0], p[1], y, 0);
        }

        // Convert accumulated sums to centers of mass and flatten into DFS pre-order.
        for node in &mut self.nodes {
            if node.mass > 0 {
                let inv = 1.0 / (node.mass as f64);
                node.com_x *= inv;
                node.com_y *= inv;
            }
        }
        self.flatten_dfs(0);
    }

    fn flatten_dfs(&mut self, node_idx: usize) {
        let node = self.nodes[node_idx];
        if node.mass == 0 {
            return;
        }
        let flat_pos = self.flat.len();
        // Square cell diagonal squared (8 * half_width^2) bounds quadrupole error tightly.
        let diag2 = (8.0 * node.half_width * node.half_width) as f32;
        self.flat.push(FlatNode {
            com_x: node.com_x as f32,
            com_y: node.com_y as f32,
            diag2,
            mass: node.mass as f32,
            skip_next: 0,
            point_idx: node.point_idx,
        });
        if node.point_idx >= 0 {
            self.spatial_order.push(node.point_idx as u32);
        }
        for c in node.children {
            if c != 0 {
                self.flatten_dfs(c as usize);
            }
        }
        self.flat[flat_pos].skip_next = self.flat.len() as u32;
    }

    fn insert(
        &mut self,
        mut node_idx: usize,
        pid: i32,
        px: f64,
        py: f64,
        y: &[[f64; 2]],
        mut depth: usize,
    ) {
        loop {
            let n = &mut self.nodes[node_idx];
            n.com_x += px;
            n.com_y += py;
            let prev_mass = n.mass;
            n.mass = prev_mass + 1;

            if prev_mass == 0 {
                n.point_idx = pid;
                return;
            }

            if depth >= MAX_QUAD_DEPTH {
                n.point_idx = -1;
                return;
            }

            if prev_mass == 1 && n.point_idx >= 0 {
                let existing_pid = n.point_idx;
                n.point_idx = -1;
                let ex = y[existing_pid as usize][0];
                let ey = y[existing_pid as usize][1];
                let child = self.get_or_create_child(node_idx, ex, ey);
                self.insert(child, existing_pid, ex, ey, y, depth + 1);
            }

            let child = self.get_or_create_child(node_idx, px, py);
            node_idx = child;
            depth += 1;
        }
    }

    #[inline]
    fn get_or_create_child(&mut self, parent_idx: usize, px: f64, py: f64) -> usize {
        let p = self.nodes[parent_idx];
        let q = quadrant(px, py, p.cx, p.cy);
        let existing = p.children[q];
        if existing != 0 {
            return existing as usize;
        }
        let hw = p.half_width * 0.5;
        let cx = if (q & 1) != 0 { p.cx + hw } else { p.cx - hw };
        let cy = if (q & 2) != 0 { p.cy + hw } else { p.cy - hw };
        let new_idx = self.nodes.len();
        self.nodes.push(QuadNode {
            cx,
            cy,
            half_width: hw,
            com_x: 0.0,
            com_y: 0.0,
            mass: 0,
            point_idx: -1,
            children: [0; 4],
        });
        self.nodes[parent_idx].children[q] = new_idx as u32;
        new_idx
    }

    /// Evaluates Barnes-Hut unnormalized repulsive force `(fx, fy)` and normalization term `z_i`
    /// using stackless DFS pre-order traversal with skip pointers in compact `f32` arithmetic.
    #[inline]
    pub fn repulsive_force(&self, i: usize, px: f64, py: f64, theta2: f64) -> (f64, f64, f64) {
        let flat = &self.flat;
        let len = flat.len();
        let mut idx = 0usize;
        let px32 = px as f32;
        let py32 = py as f32;
        let theta2_32 = theta2 as f32;
        let mut fx = 0.0f32;
        let mut fy = 0.0f32;
        let mut z = 0.0f32;
        let i_i32 = i as i32;

        while idx < len {
            // SAFETY: `idx < len` is checked by the loop condition, and `skip_next <= len`.
            let node = unsafe { *flat.get_unchecked(idx) };
            let skip = node.skip_next as usize;
            if node.point_idx == i_i32 {
                idx = skip;
                continue;
            }
            let dx = px32 - node.com_x;
            let dy = py32 - node.com_y;
            let dist2 = dx * dx + dy * dy;
            if skip == idx + 1 || node.diag2 < theta2_32 * dist2 {
                let q = 1.0f32 / (1.0f32 + dist2);
                let mq = node.mass * q;
                z += mq;
                let mq2 = mq * q;
                fx += mq2 * dx;
                fy += mq2 * dy;
                idx = skip;
            } else {
                idx += 1;
            }
        }
        (fx as f64, fy as f64, z as f64)
    }
}

#[inline(always)]
fn quadrant(px: f64, py: f64, cx: f64, cy: f64) -> usize {
    let bx = if px >= cx { 1 } else { 0 };
    let by = if py >= cy { 2 } else { 0 };
    bx | by
}

/// Evaluates exact `O(N^2)` unnormalized repulsive forces and `Z` (used for `theta == 0` and tests).
pub fn exact_repulsive_forces(y: &[[f64; 2]]) -> (Vec<[f64; 2]>, f64) {
    let n = y.len();
    let mut rep = vec![[0.0f64; 2]; n];
    let mut z_total = 0.0f64;
    for i in 0..n {
        let px = y[i][0];
        let py = y[i][1];
        let mut fx = 0.0f64;
        let mut fy = 0.0f64;
        let mut zi = 0.0f64;
        for j in 0..n {
            if i == j {
                continue;
            }
            let dx = px - y[j][0];
            let dy = py - y[j][1];
            let q = 1.0 / (1.0 + dx * dx + dy * dy);
            zi += q;
            let q2 = q * q;
            fx += q2 * dx;
            fy += q2 * dy;
        }
        rep[i] = [fx, fy];
        z_total += zi;
    }
    (rep, z_total)
}

/// Evaluates Barnes-Hut repulsive forces in parallel over all points (using spatial order when complete).
pub fn barnes_hut_repulsive_forces(
    tree: &QuadTree,
    y: &[[f64; 2]],
    theta: f64,
    threads: usize,
    rep_out: &mut [[f64; 2]],
    z_out: &mut [f64],
) -> f64 {
    let n = y.len();
    let theta2 = theta * theta;
    let eff_threads = threads.max(1).min(n);

    if eff_threads == 1 {
        if tree.spatial_order.len() == n {
            for &pt in &tree.spatial_order {
                let i = pt as usize;
                let (fx, fy, zi) = tree.repulsive_force(i, y[i][0], y[i][1], theta2);
                rep_out[i] = [fx, fy];
                z_out[i] = zi;
            }
        } else {
            for i in 0..n {
                let (fx, fy, zi) = tree.repulsive_force(i, y[i][0], y[i][1], theta2);
                rep_out[i] = [fx, fy];
                z_out[i] = zi;
            }
        }
    } else if tree.spatial_order.len() == n {
        let chunk = (n + eff_threads - 1) / eff_threads;
        let partials: Vec<Vec<(u32, [f64; 2], f64)>> = std::thread::scope(|s| {
            let order_ref = &tree.spatial_order;
            let mut handles = Vec::with_capacity(eff_threads);
            for t in 0..eff_threads {
                let start = t * chunk;
                if start >= n {
                    break;
                }
                let end = (start + chunk).min(n);
                handles.push(s.spawn(move || {
                    let mut out = Vec::with_capacity(end - start);
                    for &pt in &order_ref[start..end] {
                        let i = pt as usize;
                        let (fx, fy, zi) = tree.repulsive_force(i, y[i][0], y[i][1], theta2);
                        out.push((pt, [fx, fy], zi));
                    }
                    out
                }));
            }
            handles.into_iter().map(|h| h.join().unwrap()).collect()
        });
        for chunk_res in partials {
            for (pt, f, zi) in chunk_res {
                let i = pt as usize;
                rep_out[i] = f;
                z_out[i] = zi;
            }
        }
    } else {
        let chunk = (n + eff_threads - 1) / eff_threads;
        std::thread::scope(|s| {
            let mut rep_chunks = rep_out.chunks_mut(chunk);
            let mut z_chunks = z_out.chunks_mut(chunk);
            for t in 0..eff_threads {
                let start = t * chunk;
                if start >= n {
                    break;
                }
                let end = (start + chunk).min(n);
                let rc = rep_chunks.next().unwrap();
                let zc = z_chunks.next().unwrap();
                s.spawn(move || {
                    for (local_i, i) in (start..end).enumerate() {
                        let (fx, fy, zi) = tree.repulsive_force(i, y[i][0], y[i][1], theta2);
                        rc[local_i] = [fx, fy];
                        zc[local_i] = zi;
                    }
                });
            }
        });
    }

    let mut z_sum = 0.0f64;
    for &zi in z_out.iter() {
        z_sum += zi;
    }
    z_sum
}

/// Internal wrapper for barrier-synchronized shared read/write state across persistent workers.
struct SyncCell<T>(std::cell::UnsafeCell<T>);
unsafe impl<T: Send> Sync for SyncCell<T> {}

impl<T> SyncCell<T> {
    fn new(v: T) -> Self {
        Self(std::cell::UnsafeCell::new(v))
    }
    #[inline]
    #[allow(clippy::mut_from_ref)]
    unsafe fn get_mut(&self) -> &mut T {
        &mut *self.0.get()
    }
}

struct SharedTsneState {
    y: Vec<[f64; 2]>,
    tree: QuadTree,
    exag: f64,
    rep_ord: Vec<[f64; 2]>,
    z_ord: Vec<f64>,
    attr: Vec<[f64; 2]>,
}

/// Runs Barnes-Hut 2D t-SNE starting from `init_coords` and returns final 2D coordinates.
///
/// Uses a single persistent worker pool synchronized via `std::sync::Barrier` across all
/// iterations to eliminate per-iteration thread creation overhead.
pub fn run_tsne(
    p: &SparseP,
    init_coords: Vec<[f64; 2]>,
    cfg: &TsneConfig,
) -> Vec<[f64; 2]> {
    let n = p.n;
    if n <= 1 {
        return init_coords;
    }
    let lr = cfg
        .learning_rate
        .unwrap_or_else(|| ((n as f64) / cfg.early_exag / 4.0).max(50.0));
    let threads = cfg.threads.max(1).min(n);

    // Exact O(N^2) path when theta <= 0 or single-threaded path.
    if cfg.theta <= 0.0 || threads == 1 {
        let mut y = init_coords;
        let mut vel = vec![[0.0f64; 2]; n];
        let mut gains = vec![[1.0f64; 2]; n];
        let mut rep = vec![[0.0f64; 2]; n];
        let mut z_buf = vec![0.0f64; n];
        let mut attr = vec![[0.0f64; 2]; n];
        let mut tree = QuadTree::with_capacity(n);

        for iter in 0..cfg.max_iter {
            let exag = if iter < cfg.early_exag_iter {
                cfg.early_exag
            } else {
                1.0
            };
            let momentum = if iter < cfg.early_exag_iter { 0.5 } else { 0.8 };
            let z_sum = if cfg.theta <= 0.0 {
                let (exact_rep, z) = exact_repulsive_forces(&y);
                rep.copy_from_slice(&exact_rep);
                z
            } else {
                tree.build(&y);
                barnes_hut_repulsive_forces(&tree, &y, cfg.theta, 1, &mut rep, &mut z_buf)
            };
            compute_attractive_chunk(p, &y, exag, 0, n, &mut attr);
            apply_tsne_step(
                &mut y,
                &mut vel,
                &mut gains,
                &attr,
                &rep,
                1.0 / z_sum.max(1e-12),
                lr,
                momentum,
            );
        }
        return y;
    }

    // Persistent multi-threaded Barnes-Hut pool: spawns workers once for all iterations.
    let chunk = (n + threads - 1) / threads;
    let active_threads = (n + chunk - 1) / chunk;
    let state = SyncCell::new(SharedTsneState {
        y: init_coords,
        tree: QuadTree::with_capacity(n),
        exag: cfg.early_exag,
        rep_ord: vec![[0.0f64; 2]; n],
        z_ord: vec![0.0f64; n],
        attr: vec![[0.0f64; 2]; n],
    });

    let mut rep = vec![[0.0f64; 2]; n];
    let mut z_buf = vec![0.0f64; n];
    let mut vel = vec![[0.0f64; 2]; n];
    let mut gains = vec![[1.0f64; 2]; n];

    let theta2 = cfg.theta * cfg.theta;
    let barrier = std::sync::Barrier::new(active_threads);

    std::thread::scope(|s| {
        let state_ref = &state;
        let barrier_ref = &barrier;

        let mut handles = Vec::with_capacity(active_threads.saturating_sub(1));
        for t in 1..active_threads {
            let start = t * chunk;
            let end = (start + chunk).min(n);
            handles.push(s.spawn(move || {
                for _iter in 0..cfg.max_iter {
                    // Barrier 1: wait for thread 0 to build quadtree.
                    barrier_ref.wait();
                    // SAFETY: Between barriers 1 and 2, `y`, `tree`, and `exag` are read-only,
                    // and thread `t` writes exclusively to disjoint index range `start..end`.
                    unsafe {
                        let ptr = state_ref.0.get();
                        let y_ref = &(*ptr).y;
                        let tree_ref = &(*ptr).tree;
                        let exag = (*ptr).exag;
                        let r_slice =
                            std::slice::from_raw_parts_mut((*ptr).rep_ord.as_mut_ptr().add(start), end - start);
                        let z_slice =
                            std::slice::from_raw_parts_mut((*ptr).z_ord.as_mut_ptr().add(start), end - start);
                        let a_slice =
                            std::slice::from_raw_parts_mut((*ptr).attr.as_mut_ptr().add(start), end - start);
                        eval_worker_slice(
                            p, tree_ref, y_ref, exag, theta2, start, end, r_slice, z_slice, a_slice,
                        );
                    }
                    // Barrier 2: signal completion of force slice.
                    barrier_ref.wait();
                }
            }));
        }

        let end0 = chunk.min(n);
        for iter in 0..cfg.max_iter {
            let exag = if iter < cfg.early_exag_iter {
                cfg.early_exag
            } else {
                1.0
            };
            let momentum = if iter < cfg.early_exag_iter { 0.5 } else { 0.8 };

            // SAFETY: Workers are parked before barrier 1; thread 0 owns `state` exclusively.
            unsafe {
                let st = state_ref.get_mut();
                st.exag = exag;
                st.tree.build(&st.y);
            }
            barrier_ref.wait();

            // SAFETY: Thread 0 writes exclusively to disjoint range `0..end0`.
            unsafe {
                let ptr = state_ref.0.get();
                let y_ref = &(*ptr).y;
                let tree_ref = &(*ptr).tree;
                let exag_cur = (*ptr).exag;
                let r_slice = std::slice::from_raw_parts_mut((*ptr).rep_ord.as_mut_ptr(), end0);
                let z_slice = std::slice::from_raw_parts_mut((*ptr).z_ord.as_mut_ptr(), end0);
                let a_slice = std::slice::from_raw_parts_mut((*ptr).attr.as_mut_ptr(), end0);
                eval_worker_slice(
                    p, tree_ref, y_ref, exag_cur, theta2, 0, end0, r_slice, z_slice, a_slice,
                );
            }
            barrier_ref.wait();

            // SAFETY: All workers have crossed barrier 2 and are parked before next barrier 1.
            unsafe {
                let st = state_ref.get_mut();
                if st.tree.spatial_order.len() == n {
                    for (pos, &pt) in st.tree.spatial_order.iter().enumerate() {
                        let idx = pt as usize;
                        rep[idx] = st.rep_ord[pos];
                        z_buf[idx] = st.z_ord[pos];
                    }
                } else {
                    rep.copy_from_slice(&st.rep_ord);
                    z_buf.copy_from_slice(&st.z_ord);
                }
                let mut z_sum = 0.0f64;
                for &zi in &z_buf {
                    z_sum += zi;
                }
                let inv_z = 1.0 / z_sum.max(1e-12);
                apply_tsne_step(
                    &mut st.y,
                    &mut vel,
                    &mut gains,
                    &st.attr,
                    &rep,
                    inv_z,
                    lr,
                    momentum,
                );
            }
        }

        for h in handles {
            h.join().unwrap();
        }
    });

    state.0.into_inner().y
}

#[allow(clippy::too_many_arguments)]
fn eval_worker_slice(
    p: &SparseP,
    tree: &QuadTree,
    y: &[[f64; 2]],
    exag: f64,
    theta2: f64,
    start: usize,
    end: usize,
    rep_ord_out: &mut [[f64; 2]],
    z_ord_out: &mut [f64],
    attr_out: &mut [[f64; 2]],
) {
    let n = y.len();
    if tree.spatial_order.len() == n {
        for (local_pos, &pt) in tree.spatial_order[start..end].iter().enumerate() {
            let i = pt as usize;
            let (fx, fy, zi) = tree.repulsive_force(i, y[i][0], y[i][1], theta2);
            rep_ord_out[local_pos] = [fx, fy];
            z_ord_out[local_pos] = zi;
        }
    } else {
        for (local_i, i) in (start..end).enumerate() {
            let (fx, fy, zi) = tree.repulsive_force(i, y[i][0], y[i][1], theta2);
            rep_ord_out[local_i] = [fx, fy];
            z_ord_out[local_i] = zi;
        }
    }
    compute_attractive_chunk(p, y, exag, start, end, attr_out);
}

fn compute_attractive_chunk(
    p: &SparseP,
    y: &[[f64; 2]],
    exag: f64,
    start: usize,
    end: usize,
    attr_out: &mut [[f64; 2]],
) {
    for (local_i, i) in (start..end).enumerate() {
        let px = y[i][0];
        let py = y[i][1];
        let mut ax = 0.0f64;
        let mut ay = 0.0f64;
        let r0 = p.row_ptr[i];
        let r1 = p.row_ptr[i + 1];
        for idx in r0..r1 {
            let j = p.col_idx[idx] as usize;
            let dx = px - y[j][0];
            let dy = py - y[j][1];
            let q = 1.0 / (1.0 + dx * dx + dy * dy);
            let w = exag * p.val[idx] * q;
            ax += w * dx;
            ay += w * dy;
        }
        attr_out[local_i] = [ax, ay];
    }
}

#[allow(clippy::too_many_arguments)]
fn apply_tsne_step(
    y: &mut [[f64; 2]],
    vel: &mut [[f64; 2]],
    gains: &mut [[f64; 2]],
    attr: &[[f64; 2]],
    rep: &[[f64; 2]],
    inv_z: f64,
    lr: f64,
    momentum: f64,
) {
    let n = y.len();
    let mut mean_x = 0.0f64;
    let mut mean_y = 0.0f64;
    for i in 0..n {
        let g0 = 4.0 * (attr[i][0] - rep[i][0] * inv_z);
        let g1 = 4.0 * (attr[i][1] - rep[i][1] * inv_z);
        let grads = [g0, g1];
        for d in 0..2 {
            let g = grads[d];
            let v = vel[i][d];
            let same_dir = (g > 0.0) != (v > 0.0);
            let new_gain = if same_dir {
                gains[i][d] + 0.2
            } else {
                (gains[i][d] * 0.8).max(0.01)
            };
            gains[i][d] = new_gain;
            let new_v = momentum * v - lr * new_gain * g;
            vel[i][d] = new_v;
            y[i][d] += new_v;
        }
        mean_x += y[i][0];
        mean_y += y[i][1];
    }
    mean_x /= n as f64;
    mean_y /= n as f64;
    for pt in y.iter_mut() {
        pt[0] -= mean_x;
        pt[1] -= mean_y;
    }
}
