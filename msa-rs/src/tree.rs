//! Guide tree construction: exact `O(N^2)` UPGMA for `N <= 1,000` and divisive `O(N log N)` PartTree for `N > 1,000`.

use crate::kmer::{compute_distance_matrix, KmerSketch};

/// Threshold above which guide tree construction switches from exact UPGMA to divisive PartTree.
pub const PARTTREE_THRESHOLD: usize = 1000;
/// Number of seed clusters per divisive PartTree partition step.
const PARTTREE_SEEDS: usize = 24;
/// Sub-cluster size below which PartTree switches to exact UPGMA.
const PARTTREE_LEAF_UPGMA: usize = 64;

/// Algorithm used to construct the guide tree.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum GuideTreeMethod {
    Single,
    Upgma,
    PartTree,
}

impl GuideTreeMethod {
    pub fn as_str(self) -> &'static str {
        match self {
            GuideTreeMethod::Single => "single",
            GuideTreeMethod::Upgma => "upgma",
            GuideTreeMethod::PartTree => "parttree",
        }
    }
}

/// Node in a rooted binary guide tree.
/// Leaves occupy indices `0..n_seqs`, internal nodes occupy `n_seqs..2*n_seqs - 1`.
#[derive(Clone, Debug)]
pub struct TreeNode {
    pub left: Option<usize>,
    pub right: Option<usize>,
    pub parent: Option<usize>,
    /// Number of leaf sequences under this node.
    pub size: usize,
    /// Cluster distance at the merge that formed this node (`0.0` for leaves).
    pub merge_dist: f32,
}

/// Rooted binary guide tree over `n_seqs` input sequences.
#[derive(Clone, Debug)]
pub struct GuideTree {
    pub n_seqs: usize,
    pub nodes: Vec<TreeNode>,
    pub root: usize,
    pub method: GuideTreeMethod,
}

impl GuideTree {
    /// Builds the guide tree using exact UPGMA for `N <= 1,000` and divisive PartTree for `N > 1,000`.
    pub fn build(sketches: &[KmerSketch], threads: usize) -> Self {
        Self::build_with_threshold(sketches, threads, PARTTREE_THRESHOLD)
    }

    /// Builds the guide tree with a configurable PartTree switching threshold.
    pub fn build_with_threshold(
        sketches: &[KmerSketch],
        threads: usize,
        parttree_threshold: usize,
    ) -> Self {
        let n = sketches.len();
        if n == 0 {
            return Self {
                n_seqs: 0,
                nodes: Vec::new(),
                root: 0,
                method: GuideTreeMethod::Single,
            };
        }
        if n == 1 {
            return Self {
                n_seqs: 1,
                nodes: vec![TreeNode {
                    left: None,
                    right: None,
                    parent: None,
                    size: 1,
                    merge_dist: 0.0,
                }],
                root: 0,
                method: GuideTreeMethod::Single,
            };
        }

        let mut nodes = Vec::with_capacity(2 * n - 1);
        for _ in 0..n {
            nodes.push(TreeNode {
                left: None,
                right: None,
                parent: None,
                size: 1,
                merge_dist: 0.0,
            });
        }

        let indices: Vec<usize> = (0..n).collect();
        let (root, method) = if n <= parttree_threshold {
            let root = build_upgma_into(sketches, &indices, threads, &mut nodes);
            (root, GuideTreeMethod::Upgma)
        } else {
            let root = build_parttree_into(sketches, &indices, threads, &mut nodes);
            (root, GuideTreeMethod::PartTree)
        };

        Self {
            n_seqs: n,
            nodes,
            root,
            method,
        }
    }

    /// Extracts unique nontrivial bipartitions `(group_a, group_b)` induced by edges of the guide tree.
    /// Internal subtree splits are ordered first (most balanced first), followed by singleton splits.
    pub fn extract_refinement_splits(&self) -> Vec<(Vec<usize>, Vec<usize>)> {
        let n = self.n_seqs;
        if n < 3 {
            return Vec::new();
        }
        // Compute leaf sets bottom-up (nodes are created in topological child-before-parent order).
        let total = self.nodes.len();
        let mut leaves: Vec<Vec<usize>> = vec![Vec::new(); total];
        for id in 0..total {
            match (self.nodes[id].left, self.nodes[id].right) {
                (None, None) => leaves[id].push(id),
                (Some(l), Some(r)) => {
                    let mut merged = Vec::with_capacity(leaves[l].len() + leaves[r].len());
                    merged.extend_from_slice(&leaves[l]);
                    merged.extend_from_slice(&leaves[r]);
                    merged.sort_unstable();
                    leaves[id] = merged;
                }
                _ => {}
            }
        }

        // Skip root and root's right child (its complement is root's left child).
        let skip_root_right = self.nodes[self.root].right;
        let mut candidates: Vec<(usize, usize, Vec<usize>)> = Vec::new();
        for id in 0..total {
            if id == self.root || Some(id) == skip_root_right {
                continue;
            }
            let sz = leaves[id].len();
            if sz == 0 || sz >= n {
                continue;
            }
            let balance = sz.min(n - sz);
            let is_internal = if sz > 1 && (n - sz) > 1 { 1usize } else { 0usize };
            candidates.push((is_internal, balance, leaves[id].clone()));
        }

        // Internal splits first (descending balance), then singleton splits.
        candidates.sort_by(|a, b| b.0.cmp(&a.0).then_with(|| b.1.cmp(&a.1)).then_with(|| a.2.cmp(&b.2)));

        let mut splits = Vec::with_capacity(candidates.len());
        let mut in_a = vec![false; n];
        for (_, _, group_a) in candidates {
            in_a.fill(false);
            for &idx in &group_a {
                in_a[idx] = true;
            }
            let mut group_b = Vec::with_capacity(n - group_a.len());
            for i in 0..n {
                if !in_a[i] {
                    group_b.push(i);
                }
            }
            splits.push((group_a, group_b));
        }
        splits
    }
}

/// Runs exact `O(M^2)` UPGMA on `indices`, appending `M - 1` internal nodes into `nodes`,
/// and returns the root node ID.
fn build_upgma_into(
    sketches: &[KmerSketch],
    indices: &[usize],
    threads: usize,
    nodes: &mut Vec<TreeNode>,
) -> usize {
    let m = indices.len();
    assert!(m >= 1);
    if m == 1 {
        return indices[0];
    }
    let dist = compute_distance_matrix(sketches, indices, threads);
    build_upgma_from_matrix(&dist, indices, nodes)
}

/// Exact UPGMA from a precomputed symmetric `m x m` distance matrix over `leaf_node_ids`.
fn build_upgma_from_matrix(
    init_dist: &[f32],
    leaf_node_ids: &[usize],
    nodes: &mut Vec<TreeNode>,
) -> usize {
    let m = leaf_node_ids.len();
    assert!(m >= 1);
    if m == 1 {
        return leaf_node_ids[0];
    }

    let mut dist = init_dist.to_vec();
    let mut active = vec![true; m];
    let mut cluster_node = leaf_node_ids.to_vec();
    let mut cluster_size = vec![1usize; m];
    for i in 0..m {
        cluster_size[i] = nodes[leaf_node_ids[i]].size;
    }

    // Track nearest active neighbor for each active cluster for O(M^2) amortized runtime.
    let mut nn_idx = vec![0usize; m];
    let mut nn_dist = vec![f32::INFINITY; m];

    let recompute_nn = |i: usize,
                        active: &[bool],
                        dist: &[f32],
                        nn_idx: &mut [usize],
                        nn_dist: &mut [f32]| {
        let mut best_j = i;
        let mut best_d = f32::INFINITY;
        let row = i * m;
        for j in 0..m {
            if j != i && active[j] {
                let d = dist[row + j];
                if d < best_d || (d == best_d && j < best_j) {
                    best_d = d;
                    best_j = j;
                }
            }
        }
        nn_idx[i] = best_j;
        nn_dist[i] = best_d;
    };

    for i in 0..m {
        recompute_nn(i, &active, &dist, &mut nn_idx, &mut nn_dist);
    }

    let mut last_node = leaf_node_ids[0];

    for _step in 0..(m - 1) {
        // Find global minimum active pair `(best_i, best_j)` with `best_i < best_j`.
        let mut best_i = 0usize;
        let mut best_j = 0usize;
        let mut best_d = f32::INFINITY;
        for i in 0..m {
            if !active[i] {
                continue;
            }
            let d = nn_dist[i];
            let j = nn_idx[i];
            let (a, b) = if i < j { (i, j) } else { (j, i) };
            if d < best_d || (d == best_d && (a < best_i || (a == best_i && b < best_j))) {
                best_d = d;
                best_i = a;
                best_j = b;
            }
        }

        let left_id = cluster_node[best_i];
        let right_id = cluster_node[best_j];
        let sz_i = cluster_size[best_i];
        let sz_j = cluster_size[best_j];
        let new_sz = sz_i + sz_j;
        let new_id = nodes.len();

        nodes[left_id].parent = Some(new_id);
        nodes[right_id].parent = Some(new_id);
        nodes.push(TreeNode {
            left: Some(left_id),
            right: Some(right_id),
            parent: None,
            size: new_sz,
            merge_dist: best_d,
        });
        last_node = new_id;

        // Merge `best_j` into slot `best_i` and deactivate `best_j`.
        active[best_j] = false;
        cluster_node[best_i] = new_id;
        cluster_size[best_i] = new_sz;

        let wi = sz_i as f32 / new_sz as f32;
        let wj = sz_j as f32 / new_sz as f32;

        for k in 0..m {
            if !active[k] || k == best_i {
                continue;
            }
            let new_d = wi * dist[best_i * m + k] + wj * dist[best_j * m + k];
            dist[best_i * m + k] = new_d;
            dist[k * m + best_i] = new_d;
        }

        recompute_nn(best_i, &active, &dist, &mut nn_idx, &mut nn_dist);
        for k in 0..m {
            if !active[k] || k == best_i {
                continue;
            }
            if nn_idx[k] == best_i || nn_idx[k] == best_j {
                recompute_nn(k, &active, &dist, &mut nn_idx, &mut nn_dist);
            } else {
                let d_new = dist[k * m + best_i];
                if d_new < nn_dist[k] || (d_new == nn_dist[k] && best_i < nn_idx[k]) {
                    nn_dist[k] = d_new;
                    nn_idx[k] = best_i;
                }
            }
        }
    }

    last_node
}

/// Divisive `O(N log N)` PartTree builder: selects diverse seeds, partitions sequences to nearest
/// seed in parallel, recursively builds subtrees, and connects subtrees via UPGMA over seeds.
fn build_parttree_into(
    sketches: &[KmerSketch],
    indices: &[usize],
    threads: usize,
    nodes: &mut Vec<TreeNode>,
) -> usize {
    let m = indices.len();
    if m <= PARTTREE_LEAF_UPGMA {
        return build_upgma_into(sketches, indices, threads, nodes);
    }

    // 1. Select `k_seeds` diverse seeds via deterministic farthest-point sampling starting from the longest sequence.
    let k_seeds = PARTTREE_SEEDS.min(m);
    let mut seeds: Vec<usize> = Vec::with_capacity(k_seeds);
    let mut is_seed = vec![false; m];

    let mut first_local = 0usize;
    let mut best_len = sketches[indices[0]].seq_len();
    for (li, &seq_id) in indices.iter().enumerate().skip(1) {
        let sl = sketches[seq_id].seq_len();
        if sl > best_len || (sl == best_len && seq_id < indices[first_local]) {
            best_len = sl;
            first_local = li;
        }
    }
    seeds.push(indices[first_local]);
    is_seed[first_local] = true;

    let mut min_dist_to_seed = vec![f32::INFINITY; m];
    let mut nearest_seed_slot = vec![0usize; m];

    for seed_slot in 0..k_seeds {
        let seed_seq = seeds[seed_slot];
        let seed_sketch = &sketches[seed_seq];

        // Update min distance to seeds in parallel when partition is large.
        if threads > 1 && m >= 512 {
            let chunk = (m + threads - 1) / threads;
            let next_seed_local: Option<usize> = std::thread::scope(|s| {
                let mut handles = Vec::new();
                for (ci, (md_chunk, ns_chunk)) in min_dist_to_seed
                    .chunks_mut(chunk)
                    .zip(nearest_seed_slot.chunks_mut(chunk))
                    .enumerate()
                {
                    let start = ci * chunk;
                    let idx_slice = &indices[start..(start + md_chunk.len())];
                    let is_seed_slice = &is_seed[start..(start + md_chunk.len())];
                    handles.push(s.spawn(move || {
                        let mut local_far_li = usize::MAX;
                        let mut local_far_d = -1.0f32;
                        for j in 0..idx_slice.len() {
                            let d = sketches[idx_slice[j]].distance(seed_sketch);
                            if d < md_chunk[j] {
                                md_chunk[j] = d;
                                ns_chunk[j] = seed_slot;
                            }
                            if !is_seed_slice[j] && md_chunk[j] > local_far_d {
                                local_far_d = md_chunk[j];
                                local_far_li = start + j;
                            }
                        }
                        (local_far_li, local_far_d)
                    }));
                }
                if seed_slot + 1 < k_seeds {
                    let mut best_li = usize::MAX;
                    let mut best_d = -1.0f32;
                    for h in handles {
                        let (li, d) = h.join().expect("parttree seed worker panicked");
                        if li != usize::MAX && (d > best_d || (d == best_d && li < best_li)) {
                            best_d = d;
                            best_li = li;
                        }
                    }
                    if best_li != usize::MAX {
                        Some(best_li)
                    } else {
                        None
                    }
                } else {
                    for h in handles {
                        h.join().expect("parttree seed worker panicked");
                    }
                    None
                }
            });
            if let Some(best_li) = next_seed_local {
                seeds.push(indices[best_li]);
                is_seed[best_li] = true;
            }
        } else {
            let mut best_li = usize::MAX;
            let mut best_d = -1.0f32;
            for j in 0..m {
                let d = sketches[indices[j]].distance(seed_sketch);
                if d < min_dist_to_seed[j] {
                    min_dist_to_seed[j] = d;
                    nearest_seed_slot[j] = seed_slot;
                }
                if !is_seed[j] && min_dist_to_seed[j] > best_d {
                    best_d = min_dist_to_seed[j];
                    best_li = j;
                }
            }
            if seed_slot + 1 < k_seeds && best_li != usize::MAX {
                seeds.push(indices[best_li]);
                is_seed[best_li] = true;
            }
        }
    }

    let actual_k = seeds.len();
    let mut clusters: Vec<Vec<usize>> = vec![Vec::new(); actual_k];
    for (j, &seq_id) in indices.iter().enumerate() {
        let slot = nearest_seed_slot[j];
        clusters[slot].push(seq_id);
    }

    // Guard against degenerate near-identical partitions where one cluster holds almost everything.
    let max_cluster_len = clusters.iter().map(|c| c.len()).max().unwrap_or(0);
    if max_cluster_len > (m * 9) / 10 {
        let mut balanced: Vec<Vec<usize>> = Vec::with_capacity(actual_k);
        let chunk = (m + actual_k - 1) / actual_k;
        let mut flat = Vec::with_capacity(m);
        for mut c in clusters {
            flat.append(&mut c);
        }
        let mut new_seeds = Vec::new();
        for part in flat.chunks(chunk) {
            if !part.is_empty() {
                new_seeds.push(part[0]);
                balanced.push(part.to_vec());
            }
        }
        seeds = new_seeds;
        clusters = balanced;
    }

    // Filter out any empty clusters and build child subtrees recursively.
    let mut nonempty_seeds = Vec::with_capacity(clusters.len());
    let mut subtree_roots = Vec::with_capacity(clusters.len());
    for (slot, cluster) in clusters.into_iter().enumerate() {
        if cluster.is_empty() {
            continue;
        }
        nonempty_seeds.push(seeds[slot]);
        let sub_root = build_parttree_into(sketches, &cluster, threads, nodes);
        subtree_roots.push(sub_root);
    }

    if subtree_roots.len() == 1 {
        return subtree_roots[0];
    }

    // Connect the subtree roots via exact UPGMA on the representative seed sequences.
    let seed_dist = compute_distance_matrix(sketches, &nonempty_seeds, threads);
    build_upgma_from_matrix(&seed_dist, &subtree_roots, nodes)
}
