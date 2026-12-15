//! Phylogenetic tree data structure, BioNJ / Neighbor-Joining, BME-NNI refinement, and rooting.

use crate::io::DistanceMatrix;

/// Edge in an undirected adjacency-list phylogenetic tree.
#[derive(Clone, Debug)]
pub struct Edge {
    pub to: usize,
    pub len: f64,
    pub support: Option<f64>,
}

/// Node in a phylogenetic tree. Leaves have `name: Some(...)` and degree 1 (unless N <= 1).
#[derive(Clone, Debug)]
pub struct Node {
    pub name: Option<String>,
    pub neighbors: Vec<Edge>,
}

/// Tree inference method.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BuildMethod {
    BioNj,
    Nj,
}

/// Rooting mode for tree output.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum RootMode {
    None,
    Midpoint,
    Outgroup(String),
}

/// Summary statistics from BME-NNI refinement.
#[derive(Clone, Debug, Default)]
pub struct BmeStats {
    pub initial_length: f64,
    pub final_length: f64,
    pub nni_swaps: usize,
}

/// General phylogenetic tree supporting both unrooted and rooted topologies.
#[derive(Clone, Debug)]
pub struct Tree {
    pub nodes: Vec<Node>,
    pub root: usize,
    pub is_rooted: bool,
}

impl Tree {
    /// Creates an empty tree.
    pub fn new() -> Self {
        Self {
            nodes: Vec::new(),
            root: 0,
            is_rooted: false,
        }
    }

    /// Adds a node and returns its index.
    pub fn add_node(&mut self, name: Option<String>) -> usize {
        let id = self.nodes.len();
        self.nodes.push(Node {
            name,
            neighbors: Vec::new(),
        });
        id
    }

    /// Adds an undirected edge between `u` and `v`.
    pub fn add_edge(&mut self, u: usize, v: usize, len: f64, support: Option<f64>) {
        self.nodes[u].neighbors.push(Edge {
            to: v,
            len,
            support,
        });
        self.nodes[v].neighbors.push(Edge {
            to: u,
            len,
            support,
        });
    }

    /// Sets the length of undirected edge `(u, v)`.
    pub fn set_edge_len(&mut self, u: usize, v: usize, len: f64) {
        if let Some(e) = self.nodes[u].neighbors.iter_mut().find(|e| e.to == v) {
            e.len = len;
        }
        if let Some(e) = self.nodes[v].neighbors.iter_mut().find(|e| e.to == u) {
            e.len = len;
        }
    }

    /// Sets the bootstrap support on undirected edge `(u, v)`.
    pub fn set_edge_support(&mut self, u: usize, v: usize, support: Option<f64>) {
        if let Some(e) = self.nodes[u].neighbors.iter_mut().find(|e| e.to == v) {
            e.support = support;
        }
        if let Some(e) = self.nodes[v].neighbors.iter_mut().find(|e| e.to == u) {
            e.support = support;
        }
    }

    /// Returns true if `id` is a leaf node.
    #[inline]
    pub fn is_leaf(&self, id: usize) -> bool {
        self.nodes[id].name.is_some() && self.nodes[id].neighbors.len() <= 1
    }

    /// Returns indices of all leaf nodes.
    pub fn leaf_ids(&self) -> Vec<usize> {
        (0..self.nodes.len())
            .filter(|&id| self.is_leaf(id))
            .collect()
    }

    /// Counts leaf nodes.
    pub fn num_leaves(&self) -> usize {
        (0..self.nodes.len()).filter(|&id| self.is_leaf(id)).count()
    }

    /// Counts undirected edges.
    pub fn num_edges(&self) -> usize {
        self.nodes.iter().map(|n| n.neighbors.len()).sum::<usize>() / 2
    }

    /// Sum of all edge lengths in the tree.
    pub fn total_branch_length(&self) -> f64 {
        let sum: f64 = self
            .nodes
            .iter()
            .flat_map(|n| n.neighbors.iter())
            .map(|e| e.len)
            .sum();
        0.5 * sum
    }

    /// Computes all-pairs patristic distance matrix over leaves (ordered by `leaf_ids()`).
    pub fn patristic_matrix(&self) -> DistanceMatrix {
        let leaves = self.leaf_ids();
        let names: Vec<String> = leaves
            .iter()
            .map(|&id| self.nodes[id].name.clone().unwrap_or_default())
            .collect();
        let mut dm = DistanceMatrix::new(names);
        let mut leaf_slot = vec![usize::MAX; self.nodes.len()];
        for (slot, &id) in leaves.iter().enumerate() {
            leaf_slot[id] = slot;
        }
        let mut stack: Vec<(usize, usize, f64)> = Vec::with_capacity(self.nodes.len());
        for (i, &start) in leaves.iter().enumerate() {
            stack.clear();
            stack.push((start, usize::MAX, 0.0));
            while let Some((u, parent, dist)) = stack.pop() {
                let slot = leaf_slot[u];
                if slot != usize::MAX {
                    dm.set(i, slot, dist);
                }
                for e in &self.nodes[u].neighbors {
                    if e.to != parent {
                        stack.push((e.to, u, dist + e.len));
                    }
                }
            }
        }
        dm
    }

    /// Builds an unrooted tree via BioNJ (Gascuel 1997) or classic Neighbor-Joining (Saitou & Nei 1987).
    /// Leaves are assigned node indices `0..dm.n()` in the exact order of `dm.names`.
    pub fn build_distance_tree(dm: &DistanceMatrix, method: BuildMethod) -> Self {
        let n = dm.n();
        let mut tree = Tree::new();
        for name in &dm.names {
            tree.add_node(Some(name.clone()));
        }
        if n <= 1 {
            tree.root = 0;
            tree.is_rooted = false;
            return tree;
        }
        if n == 2 {
            tree.add_edge(0, 1, dm.get(0, 1).max(0.0), None);
            tree.root = 0;
            tree.is_rooted = false;
            return tree;
        }

        // Maintain active nodes in compact index space `0..r` with working distance & variance tables.
        let mut active: Vec<usize> = (0..n).collect();
        let mut d = dm.data.clone();
        let mut v = dm.data.clone();
        let mut row_sum = vec![0.0f64; n];

        let mut r = n;
        while r > 3 {
            // Compute row sums S_i = sum_k D[i][k].
            for i in 0..r {
                let mut s = 0.0;
                let base = i * r;
                for j in 0..r {
                    s += d[base + j];
                }
                row_sum[i] = s;
            }

            // Find pair (a, b) minimizing Q(a, b) = (r - 2) * D[a][b] - S_a - S_b.
            let rf = (r - 2) as f64;
            let mut best_q = f64::INFINITY;
            let mut best_a = 0usize;
            let mut best_b = 1usize;
            for i in 0..r {
                let base = i * r;
                let si = row_sum[i];
                for j in (i + 1)..r {
                    let q = rf * d[base + j] - si - row_sum[j];
                    if q < best_q {
                        best_q = q;
                        best_a = i;
                        best_b = j;
                    }
                }
            }

            let dab = d[best_a * r + best_b];
            let da = 0.5 * dab + (row_sum[best_a] - row_sum[best_b]) / (2.0 * rf);
            let db = dab - da;

            // Compute BioNJ optimal variance weight lambda in [0, 1], or 0.5 for classic NJ.
            let lambda = match method {
                BuildMethod::Nj => 0.5,
                BuildMethod::BioNj => {
                    let vab = v[best_a * r + best_b];
                    if vab <= 1e-15 {
                        0.5
                    } else {
                        let mut diff_sum = 0.0;
                        let base_a = best_a * r;
                        let base_b = best_b * r;
                        for k in 0..r {
                            if k != best_a && k != best_b {
                                diff_sum += v[base_b + k] - v[base_a + k];
                            }
                        }
                        (0.5 + diff_sum / (2.0 * rf * vab)).clamp(0.0, 1.0)
                    }
                }
            };
            let one_minus_lambda = 1.0 - lambda;

            // Create new internal node u and connect to active[best_a] and active[best_b].
            let u_node = tree.add_node(None);
            let node_a = active[best_a];
            let node_b = active[best_b];
            tree.add_edge(u_node, node_a, da.max(0.0), None);
            tree.add_edge(u_node, node_b, db.max(0.0), None);

            // Compute updated distances and variances from u to remaining active taxa.
            let new_r = r - 1;
            let mut new_active = Vec::with_capacity(new_r);
            let mut old_indices = Vec::with_capacity(new_r - 1);
            for k in 0..r {
                if k != best_a && k != best_b {
                    new_active.push(active[k]);
                    old_indices.push(k);
                }
            }
            new_active.push(u_node);

            let mut new_d = vec![0.0f64; new_r * new_r];
            let mut new_v = vec![0.0f64; new_r * new_r];

            // Copy surviving submatrix.
            for (ni, &oi) in old_indices.iter().enumerate() {
                let src_row = oi * r;
                let dst_row = ni * new_r;
                for (nj, &oj) in old_indices.iter().enumerate() {
                    new_d[dst_row + nj] = d[src_row + oj];
                    new_v[dst_row + nj] = v[src_row + oj];
                }
            }

            // Fill last row/col for u_node.
            let u_slot = new_r - 1;
            let vab = v[best_a * r + best_b];
            for (nk, &ok) in old_indices.iter().enumerate() {
                let dak = d[best_a * r + ok];
                let dbk = d[best_b * r + ok];
                let duk = lambda * (dak - da) + one_minus_lambda * (dbk - db);
                new_d[u_slot * new_r + nk] = duk;
                new_d[nk * new_r + u_slot] = duk;

                if method == BuildMethod::BioNj {
                    let vak = v[best_a * r + ok];
                    let vbk = v[best_b * r + ok];
                    let vuk = (lambda * vak + one_minus_lambda * vbk
                        - lambda * one_minus_lambda * vab)
                        .max(0.0);
                    new_v[u_slot * new_r + nk] = vuk;
                    new_v[nk * new_r + u_slot] = vuk;
                }
            }

            active = new_active;
            d = new_d;
            v = new_v;
            r = new_r;
        }

        // Connect the final 3 active nodes to one central internal node.
        let d01 = d[0 * 3 + 1];
        let d02 = d[0 * 3 + 2];
        let d12 = d[1 * 3 + 2];
        let l0 = 0.5 * (d01 + d02 - d12);
        let l1 = 0.5 * (d01 + d12 - d02);
        let l2 = 0.5 * (d02 + d12 - d01);

        let center = tree.add_node(None);
        tree.add_edge(center, active[0], l0.max(0.0), None);
        tree.add_edge(center, active[1], l1.max(0.0), None);
        tree.add_edge(center, active[2], l2.max(0.0), None);

        tree.root = center;
        tree.is_rooted = false;
        tree
    }

    /// Computes Pauplin's exact Balanced Minimum Evolution (BME) tree length directly:
    /// `L_BME(T) = sum_{i < j} 2^(1 - p_ij) * D_ij`, where `p_ij` is the edge count between leaves `i` and `j`.
    /// Assumes unrooted binary tree with leaf IDs `0..dm.n()`.
    pub fn pauplin_bme_length(&self, dm: &DistanceMatrix) -> f64 {
        let n = dm.n();
        if n <= 1 {
            return 0.0;
        }
        if n == 2 {
            return dm.get(0, 1);
        }
        let mut total = 0.0;
        let mut stack: Vec<(usize, usize, i32)> = Vec::with_capacity(self.nodes.len());
        for i in 0..n {
            stack.clear();
            stack.push((i, usize::MAX, 0));
            while let Some((u, parent, depth)) = stack.pop() {
                if u < n && u > i {
                    let w = 2.0f64.powi(1 - depth);
                    total += w * dm.get(i, u);
                }
                for e in &self.nodes[u].neighbors {
                    if e.to != parent {
                        stack.push((e.to, u, depth + 1));
                    }
                }
            }
        }
        total
    }

    /// Refines an unrooted binary tree by Balanced Minimum Evolution (BME) Nearest-Neighbor
    /// Interchange (NNI) branch swaps (Desper & Gascuel 2002), then recomputes exact BME
    /// branch lengths.
    pub fn bme_nni_refine(&mut self, dm: &DistanceMatrix) -> BmeStats {
        let n = dm.n();
        if n < 4 || self.is_rooted {
            let len = self.pauplin_bme_length(dm);
            return BmeStats {
                initial_length: len,
                final_length: len,
                nni_swaps: 0,
            };
        }

        let m = self.nodes.len();
        let root_node = self.root;
        // Ensure root_node is an internal degree-3 node.
        let orient_root = if self.nodes[root_node].neighbors.len() == 3 {
            root_node
        } else {
            match (0..m).find(|&u| self.nodes[u].neighbors.len() == 3) {
                Some(u) => u,
                None => {
                    let len = self.pauplin_bme_length(dm);
                    return BmeStats {
                        initial_length: len,
                        final_length: len,
                        nni_swaps: 0,
                    };
                }
            }
        };

        let mut down = vec![0.0f64; m * m];
        let mut up = vec![0.0f64; m * m];
        let mut parent = vec![usize::MAX; m];
        let mut children: Vec<[usize; 3]> = vec![[usize::MAX; 3]; m];
        let mut n_children = vec![0usize; m];
        let mut tin = vec![0usize; m];
        let mut tout = vec![0usize; m];
        let mut euler = vec![0usize; m];
        let mut postorder = Vec::with_capacity(m);
        let mut preorder = Vec::with_capacity(m);

        let max_iters = (10 * n).max(50);
        let mut swaps = 0usize;
        let mut initial_len = 0.0f64;
        let mut current_len;

        for iter in 0..=max_iters {
            // 1. Orient tree from `orient_root` via iterative DFS.
            parent.fill(usize::MAX);
            n_children.fill(0);
            postorder.clear();
            preorder.clear();
            let mut timer = 0usize;

            // Stack entries: (node, entered_flag)
            let mut dfs_stack: Vec<(usize, bool)> = Vec::with_capacity(2 * m);
            dfs_stack.push((orient_root, false));
            while let Some((u, entered)) = dfs_stack.pop() {
                if !entered {
                    tin[u] = timer;
                    euler[timer] = u;
                    timer += 1;
                    preorder.push(u);
                    dfs_stack.push((u, true));
                    let p = parent[u];
                    for e in &self.nodes[u].neighbors {
                        if e.to != p {
                            parent[e.to] = u;
                            let idx = n_children[u];
                            children[u][idx] = e.to;
                            n_children[u] = idx + 1;
                            dfs_stack.push((e.to, false));
                        }
                    }
                } else {
                    tout[u] = timer - 1;
                    postorder.push(u);
                }
            }

            // 2. Bottom-up pass: compute balanced distance down[x, y] = D_bar(S(x), S(y)) for disjoint x, y.
            for &x in &postorder {
                if x == orient_root {
                    continue;
                }
                let x_tin = tin[x];
                let x_tout = tout[x];
                let row_x = x * m;
                if n_children[x] == 0 {
                    // Leaf x
                    for &y in &postorder {
                        if y == orient_root {
                            continue;
                        }
                        let y_tin = tin[y];
                        let y_tout = tout[y];
                        // Disjoint iff neither contains the other.
                        if (x_tin <= y_tin && y_tout <= x_tout)
                            || (y_tin <= x_tin && x_tout <= y_tout)
                        {
                            continue;
                        }
                        let val = if n_children[y] == 0 {
                            dm.get(x, y)
                        } else {
                            let y1 = children[y][0];
                            let y2 = children[y][1];
                            0.5 * (down[row_x + y1] + down[row_x + y2])
                        };
                        down[row_x + y] = val;
                    }
                } else {
                    // Internal non-root x with 2 children.
                    let x1 = children[x][0];
                    let x2 = children[x][1];
                    let row_x1 = x1 * m;
                    let row_x2 = x2 * m;
                    for &y in &postorder {
                        if y == orient_root {
                            continue;
                        }
                        let y_tin = tin[y];
                        let y_tout = tout[y];
                        if (x_tin <= y_tin && y_tout <= x_tout)
                            || (y_tin <= x_tin && x_tout <= y_tout)
                        {
                            continue;
                        }
                        down[row_x + y] = 0.5 * (down[row_x1 + y] + down[row_x2 + y]);
                    }
                }
            }

            // 3. Top-down pass: compute up[x, y] = D_bar(U(x), S(y)) for all y in S(x).
            for &x in &preorder {
                if x == orient_root {
                    continue;
                }
                let p = parent[x];
                let row_x = x * m;
                let start = tin[x];
                let end = tout[x];
                if p == orient_root {
                    // Identify the other two children of orient_root.
                    let mut s1 = usize::MAX;
                    let mut s2 = usize::MAX;
                    for k in 0..3 {
                        let c = children[orient_root][k];
                        if c != x {
                            if s1 == usize::MAX {
                                s1 = c;
                            } else {
                                s2 = c;
                            }
                        }
                    }
                    let row_s1 = s1 * m;
                    let row_s2 = s2 * m;
                    for &y in &euler[start..=end] {
                        up[row_x + y] = 0.5 * (down[row_s1 + y] + down[row_s2 + y]);
                    }
                } else {
                    let sib = if children[p][0] == x {
                        children[p][1]
                    } else {
                        children[p][0]
                    };
                    let row_p = p * m;
                    let row_sib = sib * m;
                    for &y in &euler[start..=end] {
                        up[row_x + y] = 0.5 * (up[row_p + y] + down[row_sib + y]);
                    }
                }
            }

            // 4. Evaluate exact BME length and best improving NNI swap across all internal edges.
            let mut total_bme = 0.0;
            let mut best_delta = -1e-11f64;
            let mut best_move: Option<(usize, usize, usize, usize)> = None; // (p, v, b_node, c_node)

            for &v in &preorder {
                if v == orient_root {
                    continue;
                }
                let p = parent[v];
                if n_children[v] == 0 {
                    // Terminal edge (p, v).
                    let len = if p == orient_root {
                        let mut s1 = usize::MAX;
                        let mut s2 = usize::MAX;
                        for k in 0..3 {
                            let c = children[orient_root][k];
                            if c != v {
                                if s1 == usize::MAX {
                                    s1 = c;
                                } else {
                                    s2 = c;
                                }
                            }
                        }
                        0.5 * (down[v * m + s1] + down[v * m + s2] - down[s1 * m + s2])
                    } else {
                        let sib = if children[p][0] == v {
                            children[p][1]
                        } else {
                            children[p][0]
                        };
                        0.5 * (up[p * m + v] + down[v * m + sib] - up[p * m + sib])
                    };
                    total_bme += len;
                } else {
                    // Internal edge (p, v): subtrees C = S(c1), D = S(c2) below v.
                    let c1 = children[v][0];
                    let c2 = children[v][1];
                    let (b_node, d_ab, d_ac, d_ad, d_bc, d_bd) = if p == orient_root {
                        let mut s1 = usize::MAX;
                        let mut s2 = usize::MAX;
                        for k in 0..3 {
                            let c = children[orient_root][k];
                            if c != v {
                                if s1 == usize::MAX {
                                    s1 = c;
                                } else {
                                    s2 = c;
                                }
                            }
                        }
                        (
                            s2,
                            down[s1 * m + s2],
                            down[s1 * m + c1],
                            down[s1 * m + c2],
                            down[s2 * m + c1],
                            down[s2 * m + c2],
                        )
                    } else {
                        let sib = if children[p][0] == v {
                            children[p][1]
                        } else {
                            children[p][0]
                        };
                        (
                            sib,
                            up[p * m + sib],
                            up[p * m + c1],
                            up[p * m + c2],
                            down[sib * m + c1],
                            down[sib * m + c2],
                        )
                    };
                    let d_cd = down[c1 * m + c2];
                    let len = 0.25 * (d_ac + d_ad + d_bc + d_bd) - 0.5 * (d_ab + d_cd);
                    total_bme += len;

                    // Swap 1: exchange b_node and c1 -> (A, C) --- (B, D).
                    let delta1 = 0.25 * (d_ac + d_bd - d_ab - d_cd);
                    if delta1 < best_delta {
                        best_delta = delta1;
                        best_move = Some((p, v, b_node, c1));
                    }
                    // Swap 2: exchange b_node and c2 -> (A, D) --- (B, C).
                    let delta2 = 0.25 * (d_ad + d_bc - d_ab - d_cd);
                    if delta2 < best_delta {
                        best_delta = delta2;
                        best_move = Some((p, v, b_node, c2));
                    }
                }
            }

            if iter == 0 {
                initial_len = total_bme;
            }
            current_len = total_bme;

            if iter == max_iters || best_move.is_none() {
                // Recompute and assign final exact BME branch lengths (clamped >= 0).
                for &v in &preorder {
                    if v == orient_root {
                        continue;
                    }
                    let p = parent[v];
                    let len = if n_children[v] == 0 {
                        if p == orient_root {
                            let mut s1 = usize::MAX;
                            let mut s2 = usize::MAX;
                            for k in 0..3 {
                                let c = children[orient_root][k];
                                if c != v {
                                    if s1 == usize::MAX {
                                        s1 = c;
                                    } else {
                                        s2 = c;
                                    }
                                }
                            }
                            0.5 * (down[v * m + s1] + down[v * m + s2] - down[s1 * m + s2])
                        } else {
                            let sib = if children[p][0] == v {
                                children[p][1]
                            } else {
                                children[p][0]
                            };
                            0.5 * (up[p * m + v] + down[v * m + sib] - up[p * m + sib])
                        }
                    } else {
                        let c1 = children[v][0];
                        let c2 = children[v][1];
                        let (d_ab, d_ac, d_ad, d_bc, d_bd) = if p == orient_root {
                            let mut s1 = usize::MAX;
                            let mut s2 = usize::MAX;
                            for k in 0..3 {
                                let c = children[orient_root][k];
                                if c != v {
                                    if s1 == usize::MAX {
                                        s1 = c;
                                    } else {
                                        s2 = c;
                                    }
                                }
                            }
                            (
                                down[s1 * m + s2],
                                down[s1 * m + c1],
                                down[s1 * m + c2],
                                down[s2 * m + c1],
                                down[s2 * m + c2],
                            )
                        } else {
                            let sib = if children[p][0] == v {
                                children[p][1]
                            } else {
                                children[p][0]
                            };
                            (
                                up[p * m + sib],
                                up[p * m + c1],
                                up[p * m + c2],
                                down[sib * m + c1],
                                down[sib * m + c2],
                            )
                        };
                        let d_cd = down[c1 * m + c2];
                        0.25 * (d_ac + d_ad + d_bc + d_bd) - 0.5 * (d_ab + d_cd)
                    };
                    self.set_edge_len(p, v, len.max(0.0));
                }
                return BmeStats {
                    initial_length: initial_len,
                    final_length: current_len,
                    nni_swaps: swaps,
                };
            }

            // Apply best NNI swap: swap attachment of `b_node` (currently on `p`) and `c_node` (currently on `v`).
            let (p, v, b_node, c_node) = best_move.unwrap();
            self.swap_nni_neighbors(p, v, b_node, c_node);
            swaps += 1;
        }

        BmeStats {
            initial_length: initial_len,
            final_length: initial_len,
            nni_swaps: swaps,
        }
    }

    pub(crate) fn swap_nni_neighbors(&mut self, p: usize, v: usize, b_node: usize, c_node: usize) {
        let len_pb = self.nodes[p]
            .neighbors
            .iter()
            .find(|e| e.to == b_node)
            .map(|e| e.len)
            .unwrap_or(0.0);
        let sup_pb = self.nodes[p]
            .neighbors
            .iter()
            .find(|e| e.to == b_node)
            .and_then(|e| e.support);
        let len_vc = self.nodes[v]
            .neighbors
            .iter()
            .find(|e| e.to == c_node)
            .map(|e| e.len)
            .unwrap_or(0.0);
        let sup_vc = self.nodes[v]
            .neighbors
            .iter()
            .find(|e| e.to == c_node)
            .and_then(|e| e.support);

        // Detach b_node from p, attach c_node to p preserving c_node's edge length/support.
        if let Some(e) = self.nodes[p].neighbors.iter_mut().find(|e| e.to == b_node) {
            e.to = c_node;
            e.len = len_vc;
            e.support = sup_vc;
        }
        // Detach c_node from v, attach b_node to v preserving b_node's edge length/support.
        if let Some(e) = self.nodes[v].neighbors.iter_mut().find(|e| e.to == c_node) {
            e.to = b_node;
            e.len = len_pb;
            e.support = sup_pb;
        }
        // Update reverse pointers on b_node and c_node.
        if let Some(e) = self.nodes[b_node].neighbors.iter_mut().find(|e| e.to == p) {
            e.to = v;
        }
        if let Some(e) = self.nodes[c_node].neighbors.iter_mut().find(|e| e.to == v) {
            e.to = p;
        }
    }

    /// Removes a degree-2 root node (if present), collapsing its two incident edges into one.
    pub fn unroot(&mut self) {
        if !self.is_rooted {
            return;
        }
        let r = self.root;
        if self.nodes[r].neighbors.len() == 2 {
            let e0 = self.nodes[r].neighbors[0].clone();
            let e1 = self.nodes[r].neighbors[1].clone();
            let combined_len = e0.len + e1.len;
            let combined_sup = e0.support.or(e1.support);
            let u = e0.to;
            let v = e1.to;
            self.nodes[u].neighbors.retain(|e| e.to != r);
            self.nodes[v].neighbors.retain(|e| e.to != r);
            self.nodes[r].neighbors.clear();
            self.add_edge(u, v, combined_len, combined_sup);
            self.root = if !self.is_leaf(u) { u } else { v };
        }
        self.is_rooted = false;
    }

    /// Inserts a degree-2 root node on edge `(u, v)` at distance `offset_from_u` from `u`.
    fn insert_root_on_edge(&mut self, u: usize, v: usize, offset_from_u: f64) {
        let edge_uv = self.nodes[u]
            .neighbors
            .iter()
            .find(|e| e.to == v)
            .cloned()
            .expect("edge (u, v) must exist");
        let total = edge_uv.len;
        let len_u = offset_from_u.clamp(0.0, total);
        let len_v = (total - len_u).max(0.0);
        let sup = edge_uv.support;

        self.nodes[u].neighbors.retain(|e| e.to != v);
        self.nodes[v].neighbors.retain(|e| e.to != u);

        let r = self.add_node(None);
        // Preserve split bootstrap support on the non-leaf side(s) of the root.
        let sup_u = if !self.is_leaf(u) { sup } else { None };
        let sup_v = if !self.is_leaf(v) { sup } else { None };
        self.add_edge(r, u, len_u, sup_u);
        self.add_edge(r, v, len_v, sup_v);
        self.root = r;
        self.is_rooted = true;
    }

    /// Finds the farthest leaf from `start` via DFS and returns `(leaf_id, distance, parent_vec, edge_len_vec)`.
    fn farthest_leaf(&self, start: usize) -> (usize, f64, Vec<usize>, Vec<f64>) {
        let m = self.nodes.len();
        let mut parent = vec![usize::MAX; m];
        let mut parent_len = vec![0.0f64; m];
        let mut dist = vec![0.0f64; m];
        let mut stack = Vec::with_capacity(m);
        stack.push((start, usize::MAX));

        let mut best_leaf = start;
        let mut best_dist = -1.0f64;

        while let Some((u, p)) = stack.pop() {
            if self.is_leaf(u) && dist[u] > best_dist {
                best_dist = dist[u];
                best_leaf = u;
            }
            for e in &self.nodes[u].neighbors {
                if e.to != p {
                    parent[e.to] = u;
                    parent_len[e.to] = e.len;
                    dist[e.to] = dist[u] + e.len;
                    stack.push((e.to, u));
                }
            }
        }
        (best_leaf, best_dist.max(0.0), parent, parent_len)
    }

    /// Returns the tree diameter (maximum patristic distance between any two leaves).
    pub fn diameter(&self) -> f64 {
        let leaves = self.leaf_ids();
        if leaves.len() < 2 {
            return 0.0;
        }
        let (a, _, _, _) = self.farthest_leaf(leaves[0]);
        let (_, diam, _, _) = self.farthest_leaf(a);
        diam
    }

    /// Applies midpoint rooting at the exact midpoint of the longest leaf-to-leaf path.
    pub fn root_midpoint(&mut self) {
        self.unroot();
        let leaves = self.leaf_ids();
        if leaves.len() < 2 {
            return;
        }
        let (a, _, _, _) = self.farthest_leaf(leaves[0]);
        let (b, diam, parent, parent_len) = self.farthest_leaf(a);
        if a == b {
            return;
        }
        // Reconstruct path from a to b.
        let mut path = Vec::new();
        let mut cur = b;
        while cur != usize::MAX {
            path.push(cur);
            if cur == a {
                break;
            }
            cur = parent[cur];
        }
        path.reverse();

        let half = 0.5 * diam;
        let mut acc = 0.0;
        for win in path.windows(2) {
            let u = win[0];
            let v = win[1];
            let w = parent_len[v];
            if acc + w >= half || v == b {
                let offset = (half - acc).clamp(0.0, w);
                self.insert_root_on_edge(u, v, offset);
                return;
            }
            acc += w;
        }
    }

    /// Roots the tree on the terminal branch of the specified outgroup taxon.
    pub fn root_outgroup(&mut self, taxon: &str) -> Result<(), String> {
        self.unroot();
        let exact: Vec<usize> = (0..self.nodes.len())
            .filter(|&id| self.is_leaf(id) && self.nodes[id].name.as_deref() == Some(taxon))
            .collect();
        let leaf_id = if exact.len() == 1 {
            exact[0]
        } else {
            // Fall back to unambiguous case-insensitive substring match.
            let needle = taxon.to_ascii_lowercase();
            let matches: Vec<usize> = (0..self.nodes.len())
                .filter(|&id| {
                    self.is_leaf(id)
                        && self.nodes[id]
                            .name
                            .as_deref()
                            .map(|s| s.to_ascii_lowercase().contains(&needle))
                            .unwrap_or(false)
                })
                .collect();
            if matches.len() == 1 {
                matches[0]
            } else if matches.is_empty() {
                return Err(format!("outgroup taxon '{}' not found in tree", taxon));
            } else {
                let names: Vec<&str> = matches
                    .iter()
                    .filter_map(|&id| self.nodes[id].name.as_deref())
                    .collect();
                return Err(format!(
                    "outgroup taxon '{}' is ambiguous; matches: {}",
                    taxon,
                    names.join(", ")
                ));
            }
        };

        if self.nodes[leaf_id].neighbors.is_empty() {
            return Ok(());
        }
        let neighbor = self.nodes[leaf_id].neighbors[0].to;
        let len = self.nodes[leaf_id].neighbors[0].len;
        self.insert_root_on_edge(leaf_id, neighbor, 0.5 * len);
        Ok(())
    }

    /// Applies the requested rooting mode.
    pub fn apply_rooting(&mut self, mode: &RootMode) -> Result<(), String> {
        match mode {
            RootMode::None => Ok(()),
            RootMode::Midpoint => {
                self.root_midpoint();
                Ok(())
            }
            RootMode::Outgroup(t) => self.root_outgroup(t),
        }
    }

    /// Returns `(min_root_to_tip, max_root_to_tip)` distances from the current root node.
    pub fn root_to_tip_range(&self) -> (f64, f64) {
        if self.nodes.is_empty() {
            return (0.0, 0.0);
        }
        let mut min_d = f64::INFINITY;
        let mut max_d = 0.0f64;
        let mut stack = vec![(self.root, usize::MAX, 0.0f64)];
        while let Some((u, p, d)) = stack.pop() {
            if self.is_leaf(u) {
                if d < min_d {
                    min_d = d;
                }
                if d > max_d {
                    max_d = d;
                }
            }
            for e in &self.nodes[u].neighbors {
                if e.to != p {
                    stack.push((e.to, u, d + e.len));
                }
            }
        }
        if !min_d.is_finite() {
            min_d = 0.0;
        }
        (min_d, max_d)
    }

    /// Computes mean bootstrap support across all internal edges carrying support values.
    pub fn mean_bootstrap_support(&self) -> Option<f64> {
        let mut sum = 0.0;
        let mut count = 0usize;
        for (u, node) in self.nodes.iter().enumerate() {
            for e in &node.neighbors {
                if u < e.to {
                    if let Some(s) = e.support {
                        if !self.is_leaf(u) && !self.is_leaf(e.to) {
                            sum += s;
                            count += 1;
                        }
                    }
                }
            }
        }
        if count == 0 {
            None
        } else {
            Some(sum / count as f64)
        }
    }
}

impl Default for Tree {
    fn default() -> Self {
        Self::new()
    }
}
