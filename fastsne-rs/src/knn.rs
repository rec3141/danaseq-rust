//! Parallel exact k-NN (`N <= threshold`) and RP-Tree + NN-Descent (`N > threshold`).

use crate::rng::{splitmix64, Rng};

/// Distance metric used for k-NN graph construction.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Metric {
    Euclidean,
    Cosine,
}

impl Metric {
    pub fn parse(s: &str) -> Result<Self, String> {
        match s.to_ascii_lowercase().as_str() {
            "euclidean" | "l2" => Ok(Metric::Euclidean),
            "cosine" | "cos" => Ok(Metric::Cosine),
            _ => Err(format!(
                "unsupported metric '{s}' (expected euclidean or cosine)"
            )),
        }
    }
}

/// Directed k-nearest neighbor graph stored in dense `(n_rows x k)` row-major layout.
#[derive(Clone, Debug)]
pub struct KnnGraph {
    pub n_rows: usize,
    pub k: usize,
    /// Neighbor indices (`n_rows * k`), sorted by ascending distance within each row.
    pub indices: Vec<u32>,
    /// Squared Euclidean (or cosine) distances (`n_rows * k`), matching `indices`.
    pub dist_sq: Vec<f32>,
}

/// Computes `k` nearest neighbors per point (excluding self).
///
/// Uses exact parallel search when `n_rows <= exact_threshold` or `force_exact` is true,
/// and RP-Tree forest initialization followed by deterministic parallel NN-Descent otherwise.
pub fn build_knn(
    data: &[f32],
    n_rows: usize,
    n_dims: usize,
    k: usize,
    metric: Metric,
    exact_threshold: usize,
    force_exact: bool,
    seed: u64,
    threads: usize,
) -> KnnGraph {
    assert_eq!(data.len(), n_rows * n_dims);
    let k = k.min(n_rows.saturating_sub(1));
    if n_rows <= 1 || k == 0 {
        return KnnGraph {
            n_rows,
            k: 0,
            indices: Vec::new(),
            dist_sq: Vec::new(),
        };
    }

    // For cosine metric, L2-normalize rows so `0.5 * ||u - v||^2 == 1 - cos(u, v)`.
    let normalized_buf: Vec<f32>;
    let work_data: &[f32] = if metric == Metric::Cosine {
        normalized_buf = l2_normalize_rows(data, n_rows, n_dims);
        &normalized_buf
    } else {
        data
    };

    let threads = threads.max(1);
    let mut graph = if force_exact || n_rows <= exact_threshold {
        exact_knn_parallel(work_data, n_rows, n_dims, k, threads)
    } else {
        nndescent_knn(work_data, n_rows, n_dims, k, seed, threads)
    };

    if metric == Metric::Cosine {
        // Convert squared Euclidean on unit sphere (`2*(1-cos)`) to cosine distance squared (`(1-cos)^2`)
        // so `dist = sqrt(dist_sq) = 1 - cos(u, v)` cleanly for both t-SNE and UMAP.
        for d2 in &mut graph.dist_sq {
            let cos_d = (0.5 * (*d2)).clamp(0.0, 2.0);
            *d2 = cos_d * cos_d;
        }
    }

    graph
}

fn l2_normalize_rows(data: &[f32], n_rows: usize, n_dims: usize) -> Vec<f32> {
    let mut out = vec![0.0f32; n_rows * n_dims];
    for i in 0..n_rows {
        let src = &data[i * n_dims..(i + 1) * n_dims];
        let dst = &mut out[i * n_dims..(i + 1) * n_dims];
        let mut norm2 = 0.0f64;
        for &v in src {
            let vf = v as f64;
            norm2 += vf * vf;
        }
        let norm = norm2.sqrt();
        if norm > 1e-12 {
            let inv = (1.0 / norm) as f32;
            for j in 0..n_dims {
                dst[j] = src[j] * inv;
            }
        }
    }
    out
}

#[inline(always)]
fn sq_euclidean(a: &[f32], b: &[f32]) -> f32 {
    let mut s0 = 0.0f32;
    let mut s1 = 0.0f32;
    let mut s2 = 0.0f32;
    let mut s3 = 0.0f32;
    let n = a.len();
    let chunks = n / 4;
    for i in 0..chunks {
        let o = i * 4;
        let d0 = a[o] - b[o];
        let d1 = a[o + 1] - b[o + 1];
        let d2 = a[o + 2] - b[o + 2];
        let d3 = a[o + 3] - b[o + 3];
        s0 += d0 * d0;
        s1 += d1 * d1;
        s2 += d2 * d2;
        s3 += d3 * d3;
    }
    let mut rem = 0.0f32;
    for i in (chunks * 4)..n {
        let d = a[i] - b[i];
        rem += d * d;
    }
    (s0 + s1) + (s2 + s3) + rem
}

/// Fixed-capacity binary max-heap storing `(dist_sq, neighbor_id, is_new)` entries.
struct NeighborHeap {
    k: usize,
    len: usize,
    dist: Vec<f32>,
    idx: Vec<u32>,
    is_new: Vec<u8>,
}

impl NeighborHeap {
    fn new(k: usize) -> Self {
        Self {
            k,
            len: 0,
            dist: vec![f32::INFINITY; k],
            idx: vec![u32::MAX; k],
            is_new: vec![0; k],
        }
    }

    #[inline(always)]
    fn max_dist(&self) -> f32 {
        if self.len < self.k {
            f32::INFINITY
        } else {
            self.dist[0]
        }
    }

    /// Inserts `(d, id)` without checking for duplicates (used when candidates are already unique).
    #[inline]
    fn push_unique(&mut self, d: f32, id: u32, flag: u8) -> bool {
        if self.len < self.k {
            let mut pos = self.len;
            self.dist[pos] = d;
            self.idx[pos] = id;
            self.is_new[pos] = flag;
            self.len += 1;
            // Sift up
            while pos > 0 {
                let parent = (pos - 1) >> 1;
                if is_worse(self.dist[pos], self.idx[pos], self.dist[parent], self.idx[parent]) {
                    self.swap(pos, parent);
                    pos = parent;
                } else {
                    break;
                }
            }
            true
        } else if is_worse(self.dist[0], self.idx[0], d, id) {
            self.dist[0] = d;
            self.idx[0] = id;
            self.is_new[0] = flag;
            self.sift_down(0);
            true
        } else {
            false
        }
    }

    /// Inserts `(d, id)` while rejecting duplicates already in the heap.
    #[inline]
    fn push_checked(&mut self, d: f32, id: u32, flag: u8) -> bool {
        if self.len == self.k && !is_worse(self.dist[0], self.idx[0], d, id) {
            return false;
        }
        for i in 0..self.len {
            if self.idx[i] == id {
                return false;
            }
        }
        self.push_unique(d, id, flag)
    }

    #[inline(always)]
    fn swap(&mut self, a: usize, b: usize) {
        self.dist.swap(a, b);
        self.idx.swap(a, b);
        self.is_new.swap(a, b);
    }

    #[inline]
    fn sift_down(&mut self, mut pos: usize) {
        let len = self.len;
        loop {
            let left = (pos << 1) + 1;
            if left >= len {
                break;
            }
            let right = left + 1;
            let mut largest = left;
            if right < len
                && is_worse(
                    self.dist[right],
                    self.idx[right],
                    self.dist[left],
                    self.idx[left],
                )
            {
                largest = right;
            }
            if is_worse(
                self.dist[largest],
                self.idx[largest],
                self.dist[pos],
                self.idx[pos],
            ) {
                self.swap(pos, largest);
                pos = largest;
            } else {
                break;
            }
        }
    }

    fn write_sorted(&self, out_idx: &mut [u32], out_dist: &mut [f32]) {
        let mut pairs: Vec<(f32, u32)> = (0..self.len)
            .map(|i| (self.dist[i], self.idx[i]))
            .collect();
        pairs.sort_by(|a, b| {
            a.0.total_cmp(&b.0).then_with(|| a.1.cmp(&b.1))
        });
        for (slot, &(d, id)) in pairs.iter().enumerate() {
            out_idx[slot] = id;
            out_dist[slot] = d;
        }
    }
}

/// Returns true if `(d_a, id_a)` should sit higher in a max-heap than `(d_b, id_b)`.
#[inline(always)]
fn is_worse(d_a: f32, id_a: u32, d_b: f32, id_b: u32) -> bool {
    d_a > d_b || (d_a == d_b && id_a > id_b)
}

/// Exact parallel all-pairs k-NN search.
fn exact_knn_parallel(
    data: &[f32],
    n_rows: usize,
    n_dims: usize,
    k: usize,
    threads: usize,
) -> KnnGraph {
    let mut indices = vec![0u32; n_rows * k];
    let mut dist_sq = vec![0.0f32; n_rows * k];
    let eff_threads = threads.min(n_rows).max(1);
    let chunk = (n_rows + eff_threads - 1) / eff_threads;

    std::thread::scope(|s| {
        let mut idx_chunks = indices.chunks_mut(chunk * k);
        let mut dist_chunks = dist_sq.chunks_mut(chunk * k);
        for t in 0..eff_threads {
            let start = t * chunk;
            if start >= n_rows {
                break;
            }
            let end = (start + chunk).min(n_rows);
            let ic = idx_chunks.next().unwrap();
            let dc = dist_chunks.next().unwrap();
            s.spawn(move || {
                let mut heap = NeighborHeap::new(k);
                for (local_i, i) in (start..end).enumerate() {
                    heap.len = 0;
                    let row_i = &data[i * n_dims..(i + 1) * n_dims];
                    for j in 0..n_rows {
                        if i == j {
                            continue;
                        }
                        let row_j = &data[j * n_dims..(j + 1) * n_dims];
                        let d2 = sq_euclidean(row_i, row_j);
                        if d2 <= heap.max_dist() {
                            heap.push_unique(d2, j as u32, 0);
                        }
                    }
                    heap.write_sorted(
                        &mut ic[local_i * k..(local_i + 1) * k],
                        &mut dc[local_i * k..(local_i + 1) * k],
                    );
                }
            });
        }
    });

    KnnGraph {
        n_rows,
        k,
        indices,
        dist_sq,
    }
}

/// Builds one Random Projection tree by recursively bisecting at median hyperplane projection.
fn build_rp_tree_leaves(
    data: &[f32],
    n_rows: usize,
    n_dims: usize,
    leaf_size: usize,
    seed: u64,
) -> Vec<Vec<u32>> {
    let mut rng = Rng::new(seed);
    let mut leaves = Vec::new();
    let mut stack: Vec<Vec<u32>> = vec![(0..n_rows as u32).collect()];
    let mut normal = vec![0.0f32; n_dims];
    let mut projs: Vec<(f32, u32)> = Vec::new();

    while let Some(mut subset) = stack.pop() {
        if subset.len() <= leaf_size {
            leaves.push(subset);
            continue;
        }
        let m = subset.len();
        let ia = subset[rng.next_usize(m)] as usize;
        let mut ib = subset[rng.next_usize(m)] as usize;
        if ib == ia {
            ib = subset[(rng.next_usize(m - 1) + 1) % m] as usize;
        }
        let ra = &data[ia * n_dims..(ia + 1) * n_dims];
        let rb = &data[ib * n_dims..(ib + 1) * n_dims];
        let mut norm_sq = 0.0f32;
        for d in 0..n_dims {
            let diff = ra[d] - rb[d];
            normal[d] = diff;
            norm_sq += diff * diff;
        }
        if norm_sq <= 1e-12 {
            // Points coincide; split evenly by index to prevent infinite recursion.
            let mid = m / 2;
            let right = subset.split_off(mid);
            stack.push(subset);
            stack.push(right);
            continue;
        }

        projs.clear();
        projs.reserve(m);
        for &idx in &subset {
            let row = &data[(idx as usize) * n_dims..((idx as usize) + 1) * n_dims];
            let mut dot = 0.0f32;
            for d in 0..n_dims {
                dot += row[d] * normal[d];
            }
            projs.push((dot, idx));
        }

        let mid = m / 2;
        projs.select_nth_unstable_by(mid, |a, b| a.0.total_cmp(&b.0).then_with(|| a.1.cmp(&b.1)));
        let mut left = Vec::with_capacity(mid);
        let mut right = Vec::with_capacity(m - mid);
        for &(_, idx) in &projs[..mid] {
            left.push(idx);
        }
        for &(_, idx) in &projs[mid..] {
            right.push(idx);
        }
        stack.push(left);
        stack.push(right);
    }
    leaves
}

/// Approximate k-NN via parallel RP-Tree forest initialization + deterministic parallel NN-Descent.
fn nndescent_knn(
    data: &[f32],
    n_rows: usize,
    n_dims: usize,
    k: usize,
    seed: u64,
    threads: usize,
) -> KnnGraph {
    let n_trees = (5 + ((n_rows as f64).powf(0.25).round() as usize)).clamp(8, 16);
    let leaf_size = k.max(48).min(96);

    // 1. Build RP-tree forest in parallel with deterministic per-tree seeds.
    let tree_leaves: Vec<Vec<Vec<u32>>> = if threads == 1 {
        (0..n_trees)
            .map(|t| {
                let tseed = splitmix64(seed ^ ((t as u64 + 1).wrapping_mul(0x9e3779b97f4a7c15)));
                build_rp_tree_leaves(data, n_rows, n_dims, leaf_size, tseed)
            })
            .collect()
    } else {
        let eff_t = threads.min(n_trees);
        let chunk = (n_trees + eff_t - 1) / eff_t;
        let parts: Vec<Vec<Vec<Vec<u32>>>> = std::thread::scope(|s| {
            let mut handles = Vec::with_capacity(eff_t);
            for th in 0..eff_t {
                let start = th * chunk;
                if start >= n_trees {
                    break;
                }
                let end = (start + chunk).min(n_trees);
                handles.push(s.spawn(move || {
                    let mut out = Vec::with_capacity(end - start);
                    for t in start..end {
                        let tseed =
                            splitmix64(seed ^ ((t as u64 + 1).wrapping_mul(0x9e3779b97f4a7c15)));
                        out.push(build_rp_tree_leaves(data, n_rows, n_dims, leaf_size, tseed));
                    }
                    out
                }));
            }
            handles.into_iter().map(|h| h.join().unwrap()).collect()
        });
        parts.into_iter().flatten().collect()
    };

    // Flatten leaves and record which leaf each point occupies per tree.
    let mut all_leaves: Vec<Vec<u32>> = Vec::new();
    let mut point_leaves = vec![0u32; n_rows * n_trees];
    for (t, leaves) in tree_leaves.into_iter().enumerate() {
        for leaf in leaves {
            let leaf_id = all_leaves.len() as u32;
            for &pt in &leaf {
                point_leaves[(pt as usize) * n_trees + t] = leaf_id;
            }
            all_leaves.push(leaf);
        }
    }

    // 2. Initialize each point's k-heap from the union of its RP-tree leaves in parallel.
    let eff_threads = threads.min(n_rows).max(1);
    let chunk = (n_rows + eff_threads - 1) / eff_threads;
    let mut heaps: Vec<NeighborHeap> = std::thread::scope(|s| {
        let leaves_ref = &all_leaves;
        let pl_ref = &point_leaves;
        let mut handles = Vec::with_capacity(eff_threads);
        for th in 0..eff_threads {
            let start = th * chunk;
            if start >= n_rows {
                break;
            }
            let end = (start + chunk).min(n_rows);
            handles.push(s.spawn(move || {
                let mut seen = vec![0u32; n_rows];
                let mut stamp = 0u32;
                let mut local_heaps = Vec::with_capacity(end - start);
                for i in start..end {
                    stamp = stamp.wrapping_add(1);
                    if stamp == 0 {
                        seen.fill(0);
                        stamp = 1;
                    }
                    seen[i] = stamp;
                    let mut heap = NeighborHeap::new(k);
                    let row_i = &data[i * n_dims..(i + 1) * n_dims];
                    let pl = &pl_ref[i * n_trees..(i + 1) * n_trees];
                    for &leaf_id in pl {
                        for &cand in &leaves_ref[leaf_id as usize] {
                            let c = cand as usize;
                            if seen[c] != stamp {
                                seen[c] = stamp;
                                let d2 = sq_euclidean(row_i, &data[c * n_dims..(c + 1) * n_dims]);
                                if d2 <= heap.max_dist() {
                                    heap.push_unique(d2, cand, 1);
                                }
                            }
                        }
                    }
                    // Top up with deterministic random points if leaves had fewer than k unique items.
                    if heap.len < k {
                        let mut rng = Rng::from_stream(seed, i as u64 + 10_000);
                        while heap.len < k {
                            let c = rng.next_usize(n_rows);
                            if seen[c] != stamp {
                                seen[c] = stamp;
                                let d2 = sq_euclidean(row_i, &data[c * n_dims..(c + 1) * n_dims]);
                                heap.push_unique(d2, c as u32, 1);
                            }
                        }
                    }
                    local_heaps.push(heap);
                }
                local_heaps
            }));
        }
        handles.into_iter().flat_map(|h| h.join().unwrap()).collect()
    });

    // 3. Iterative deterministic parallel NN-Descent refinement (batched over hubs to bound RSS).
    let max_candidates = k.min(24);
    let max_iters = 10usize;
    let delta_thresh = ((n_rows * k) as f64 * 0.002).max(1.0) as usize;
    let hub_batch_size = 1024usize;

    let mut new_lists: Vec<Vec<(f32, u32)>> = vec![Vec::new(); n_rows];
    let mut old_lists: Vec<Vec<(f32, u32)>> = vec![Vec::new(); n_rows];
    let mut heap_max = vec![0.0f32; n_rows];

    for _iter in 0..max_iters {
        for v in &mut new_lists {
            v.clear();
        }
        for v in &mut old_lists {
            v.clear();
        }
        for i in 0..n_rows {
            heap_max[i] = heaps[i].max_dist();
            let h = &mut heaps[i];
            for slot in 0..h.len {
                let nb = h.idx[slot];
                let d = h.dist[slot];
                if h.is_new[slot] != 0 {
                    new_lists[i].push((d, nb));
                    new_lists[nb as usize].push((d, i as u32));
                } else {
                    old_lists[i].push((d, nb));
                    old_lists[nb as usize].push((d, i as u32));
                }
            }
        }

        // Deterministically cap candidate lists by smallest distance and mark chosen new edges old.
        let mut new_ids: Vec<Vec<u32>> = vec![Vec::new(); n_rows];
        let mut old_ids: Vec<Vec<u32>> = vec![Vec::new(); n_rows];
        for i in 0..n_rows {
            trim_and_dedup(&mut new_lists[i], max_candidates, &mut new_ids[i]);
            trim_and_dedup(&mut old_lists[i], max_candidates, &mut old_ids[i]);
            let h = &mut heaps[i];
            let chosen = &new_ids[i];
            for slot in 0..h.len {
                if h.is_new[slot] != 0 && chosen.binary_search(&h.idx[slot]).is_ok() {
                    h.is_new[slot] = 0;
                }
            }
        }

        // Process hubs in bounded batches to keep update buffers small and tighten heap_max early.
        let mut n_applied = 0usize;
        let mut batch_start = 0usize;
        while batch_start < n_rows {
            let batch_end = (batch_start + hub_batch_size).min(n_rows);
            let batch_len = batch_end - batch_start;
            let b_threads = eff_threads.min(batch_len).max(1);
            let b_chunk = (batch_len + b_threads - 1) / b_threads;

            let updates_per_thread: Vec<Vec<(u32, u32, f32)>> = std::thread::scope(|s| {
                let new_ref = &new_ids;
                let old_ref = &old_ids;
                let max_ref = &heap_max;
                let mut handles = Vec::with_capacity(b_threads);
                for th in 0..b_threads {
                    let start = batch_start + th * b_chunk;
                    if start >= batch_end {
                        break;
                    }
                    let end = (start + b_chunk).min(batch_end);
                    handles.push(s.spawn(move || {
                        let mut local_updates: Vec<(u32, u32, f32)> = Vec::new();
                        for hub in start..end {
                            let nl = &new_ref[hub];
                            let ol = &old_ref[hub];
                            if nl.is_empty() {
                                continue;
                            }
                            for a in 0..nl.len() {
                                let p = nl[a] as usize;
                                let row_p = &data[p * n_dims..(p + 1) * n_dims];
                                let mp = max_ref[p];
                                for b in (a + 1)..nl.len() {
                                    let q = nl[b] as usize;
                                    if p == q {
                                        continue;
                                    }
                                    let d2 =
                                        sq_euclidean(row_p, &data[q * n_dims..(q + 1) * n_dims]);
                                    if d2 < mp {
                                        local_updates.push((p as u32, q as u32, d2));
                                    }
                                    if d2 < max_ref[q] {
                                        local_updates.push((q as u32, p as u32, d2));
                                    }
                                }
                                for &q_u32 in ol {
                                    let q = q_u32 as usize;
                                    if p == q {
                                        continue;
                                    }
                                    let d2 =
                                        sq_euclidean(row_p, &data[q * n_dims..(q + 1) * n_dims]);
                                    if d2 < mp {
                                        local_updates.push((p as u32, q as u32, d2));
                                    }
                                    if d2 < max_ref[q] {
                                        local_updates.push((q as u32, p as u32, d2));
                                    }
                                }
                            }
                        }
                        local_updates
                    }));
                }
                handles.into_iter().map(|h| h.join().unwrap()).collect()
            });

            // Apply surviving batch updates in deterministic thread order and tighten heap bounds.
            for chunk_updates in updates_per_thread {
                for (target, cand, d2) in chunk_updates {
                    let t_idx = target as usize;
                    if d2 < heap_max[t_idx] && heaps[t_idx].push_checked(d2, cand, 1) {
                        heap_max[t_idx] = heaps[t_idx].max_dist();
                        n_applied += 1;
                    }
                }
            }
            batch_start = batch_end;
        }
        if n_applied <= delta_thresh {
            break;
        }
    }

    // Export sorted dense k-NN arrays.
    let mut indices = vec![0u32; n_rows * k];
    let mut dist_sq = vec![0.0f32; n_rows * k];
    for i in 0..n_rows {
        heaps[i].write_sorted(
            &mut indices[i * k..(i + 1) * k],
            &mut dist_sq[i * k..(i + 1) * k],
        );
    }

    KnnGraph {
        n_rows,
        k,
        indices,
        dist_sq,
    }
}

fn trim_and_dedup(list: &mut Vec<(f32, u32)>, cap: usize, out_sorted_ids: &mut Vec<u32>) {
    out_sorted_ids.clear();
    if list.is_empty() {
        return;
    }
    list.sort_by(|a, b| a.0.total_cmp(&b.0).then_with(|| a.1.cmp(&b.1)));
    let mut seen_last = u32::MAX;
    // Deduplicate by id while keeping closest candidates first (small cap <= 48).
    for &(_, id) in list.iter() {
        if id == seen_last {
            continue;
        }
        if !out_sorted_ids.contains(&id) {
            out_sorted_ids.push(id);
            seen_last = id;
            if out_sorted_ids.len() >= cap {
                break;
            }
        }
    }
    out_sorted_ids.sort_unstable();
}
