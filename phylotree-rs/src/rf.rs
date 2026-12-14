//! Canonical bipartitions (splits) and exact Robinson-Foulds distance metrics.

use crate::tree::Tree;
use std::collections::{HashMap, HashSet};

/// Canonical bipartition of taxa `0..n_taxa`, normalized so taxon 0 is always in the 0-side.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct Split {
    pub bits: Vec<u64>,
}

impl Split {
    fn from_mask(mut bits: Vec<u64>, n_taxa: usize) -> Option<Self> {
        let pop: usize = bits.iter().map(|w| w.count_ones() as usize).sum();
        if pop == 0 || pop == n_taxa {
            return None;
        }
        // Normalize so taxon 0 is always in the 0-side.
        if (bits[0] & 1) != 0 {
            for w in &mut bits {
                *w = !*w;
            }
            // Clear unused high bits in the last word.
            let rem = n_taxa % 64;
            if rem != 0 {
                let mask = (1u64 << rem) - 1;
                if let Some(last) = bits.last_mut() {
                    *last &= mask;
                }
            }
        }
        Some(Self { bits })
    }

    /// Returns true if this split is nontrivial (both sides have at least 2 taxa).
    pub fn is_nontrivial(&self, n_taxa: usize) -> bool {
        let pop: usize = self.bits.iter().map(|w| w.count_ones() as usize).sum();
        pop >= 2 && pop <= n_taxa.saturating_sub(2)
    }
}

/// Robinson-Foulds comparison metrics between two trees over identical taxon sets.
#[derive(Clone, Debug)]
pub struct RfResult {
    pub n_taxa: usize,
    pub splits_t1: usize,
    pub splits_t2: usize,
    pub shared_splits: usize,
    pub rf_distance: usize,
    pub max_rf: usize,
    pub normalized_rf: f64,
    pub weighted_rf: f64,
    pub shared_branch_mae: f64,
}

/// Extracts all canonical bipartitions (both trivial and nontrivial) with their branch lengths
/// from a tree, collapsing any degree-2 root node so unrooted splits are exact.
pub fn extract_splits_with_lengths(
    tree: &Tree,
    taxon_to_idx: &HashMap<String, usize>,
) -> Result<HashMap<Split, f64>, String> {
    let n_taxa = taxon_to_idx.len();
    if n_taxa < 2 {
        return Ok(HashMap::new());
    }
    let words = (n_taxa + 63) / 64;
    let m = tree.nodes.len();

    // Pick a leaf as arbitrary root for DFS orientation (handles degree-2 root naturally).
    let start = (0..m)
        .find(|&id| tree.is_leaf(id))
        .ok_or_else(|| "tree contains no leaves".to_string())?;

    // Build postorder traversal from `start`.
    let mut parent = vec![usize::MAX; m];
    let mut parent_len = vec![0.0f64; m];
    let mut order = Vec::with_capacity(m);
    let mut stack = vec![(start, usize::MAX)];
    while let Some((u, p)) = stack.pop() {
        parent[u] = p;
        order.push(u);
        for e in &tree.nodes[u].neighbors {
            if e.to != p {
                parent_len[e.to] = e.len;
                stack.push((e.to, u));
            }
        }
    }

    let mut sub_bits: Vec<Vec<u64>> = vec![vec![0u64; words]; m];
    let mut splits: HashMap<Split, f64> = HashMap::new();

    for &u in order.iter().rev() {
        if tree.is_leaf(u) {
            let name = tree.nodes[u]
                .name
                .as_deref()
                .ok_or_else(|| "unnamed leaf in tree".to_string())?;
            let &idx = taxon_to_idx
                .get(name)
                .ok_or_else(|| format!("taxon '{}' not found in reference taxon set", name))?;
            sub_bits[u][idx / 64] |= 1u64 << (idx % 64);
        }
        let p = parent[u];
        if p != usize::MAX {
            if let Some(split) = Split::from_mask(sub_bits[u].clone(), n_taxa) {
                // Accumulate lengths if a degree-2 root splits the same bipartition into two edges.
                *splits.entry(split).or_insert(0.0) += parent_len[u];
            }
            for w in 0..words {
                sub_bits[p][w] |= sub_bits[u][w];
            }
        }
    }

    Ok(splits)
}

/// Extracts nontrivial canonical splits and maps each internal undirected edge `(min(u,v), max(u,v))`
/// to its canonical split.
pub fn extract_nontrivial_edge_splits(
    tree: &Tree,
    taxon_to_idx: &HashMap<String, usize>,
) -> Result<Vec<((usize, usize), Split)>, String> {
    let n_taxa = taxon_to_idx.len();
    if n_taxa < 4 {
        return Ok(Vec::new());
    }
    let words = (n_taxa + 63) / 64;
    let m = tree.nodes.len();
    let start = (0..m)
        .find(|&id| tree.is_leaf(id))
        .ok_or_else(|| "tree contains no leaves".to_string())?;

    let mut parent = vec![usize::MAX; m];
    let mut order = Vec::with_capacity(m);
    let mut stack = vec![(start, usize::MAX)];
    while let Some((u, p)) = stack.pop() {
        parent[u] = p;
        order.push(u);
        for e in &tree.nodes[u].neighbors {
            if e.to != p {
                stack.push((e.to, u));
            }
        }
    }

    let mut sub_bits: Vec<Vec<u64>> = vec![vec![0u64; words]; m];
    let mut out = Vec::new();

    for &u in order.iter().rev() {
        if tree.is_leaf(u) {
            let name = tree.nodes[u].name.as_deref().unwrap_or("");
            if let Some(&idx) = taxon_to_idx.get(name) {
                sub_bits[u][idx / 64] |= 1u64 << (idx % 64);
            }
        }
        let p = parent[u];
        if p != usize::MAX {
            if let Some(split) = Split::from_mask(sub_bits[u].clone(), n_taxa) {
                if split.is_nontrivial(n_taxa) {
                    let edge = if u < p { (u, p) } else { (p, u) };
                    out.push((edge, split));
                }
            }
            for w in 0..words {
                sub_bits[p][w] |= sub_bits[u][w];
            }
        }
    }

    Ok(out)
}

/// Extracts the set of nontrivial canonical splits of a tree for fast bootstrap counting.
pub fn extract_nontrivial_split_set(
    tree: &Tree,
    taxon_to_idx: &HashMap<String, usize>,
) -> Result<HashSet<Split>, String> {
    let edges = extract_nontrivial_edge_splits(tree, taxon_to_idx)?;
    Ok(edges.into_iter().map(|(_, s)| s).collect())
}

/// Computes exact unweighted and weighted Robinson-Foulds distances between two trees.
pub fn robinson_foulds(t1: &Tree, t2: &Tree) -> Result<RfResult, String> {
    let mut taxa1: Vec<String> = t1
        .leaf_ids()
        .into_iter()
        .filter_map(|id| t1.nodes[id].name.clone())
        .collect();
    let mut taxa2: Vec<String> = t2
        .leaf_ids()
        .into_iter()
        .filter_map(|id| t2.nodes[id].name.clone())
        .collect();
    taxa1.sort();
    taxa2.sort();

    if taxa1 != taxa2 {
        let s1: HashSet<&str> = taxa1.iter().map(|s| s.as_str()).collect();
        let s2: HashSet<&str> = taxa2.iter().map(|s| s.as_str()).collect();
        let only1 = s1.difference(&s2).count();
        let only2 = s2.difference(&s1).count();
        return Err(format!(
            "trees do not share the same taxon set ({} vs {} taxa; {} only in tree1, {} only in tree2)",
            taxa1.len(),
            taxa2.len(),
            only1,
            only2
        ));
    }
    let n_taxa = taxa1.len();
    let taxon_to_idx: HashMap<String, usize> = taxa1
        .iter()
        .enumerate()
        .map(|(i, s)| (s.clone(), i))
        .collect();

    let all1 = extract_splits_with_lengths(t1, &taxon_to_idx)?;
    let all2 = extract_splits_with_lengths(t2, &taxon_to_idx)?;

    // Unweighted RF uses nontrivial splits only.
    let nt1: HashSet<&Split> = all1.keys().filter(|s| s.is_nontrivial(n_taxa)).collect();
    let nt2: HashSet<&Split> = all2.keys().filter(|s| s.is_nontrivial(n_taxa)).collect();
    let shared_nt = nt1.intersection(&nt2).count();
    let rf = (nt1.len() - shared_nt) + (nt2.len() - shared_nt);
    let max_rf = nt1.len() + nt2.len();
    let nrf = if max_rf == 0 {
        0.0
    } else {
        rf as f64 / max_rf as f64
    };

    // Weighted RF sums |len1 - len2| across all splits (both trivial and nontrivial).
    let mut wrf = 0.0;
    let mut shared_err = 0.0;
    let mut shared_all = 0usize;
    for (s, &l1) in &all1 {
        if let Some(&l2) = all2.get(s) {
            let diff = (l1 - l2).abs();
            wrf += diff;
            shared_err += diff;
            shared_all += 1;
        } else {
            wrf += l1.abs();
        }
    }
    for (s, &l2) in &all2 {
        if !all1.contains_key(s) {
            wrf += l2.abs();
        }
    }
    let shared_branch_mae = if shared_all == 0 {
        0.0
    } else {
        shared_err / shared_all as f64
    };

    Ok(RfResult {
        n_taxa,
        splits_t1: nt1.len(),
        splits_t2: nt2.len(),
        shared_splits: shared_nt,
        rf_distance: rf,
        max_rf,
        normalized_rf: nrf,
        weighted_rf: wrf,
        shared_branch_mae,
    })
}

/// Checks whether a given list of taxon names forms a monophyletic clade in an unrooted or rooted tree.
/// In an unrooted tree, a subset `S` (`1 <= |S| <= N - 1`) is monophyletic iff there exists an edge
/// whose bipartition separates `S` from `X \ S`.
pub fn is_monophyletic_clade(tree: &Tree, clade_taxa: &[&str]) -> bool {
    let mut all_taxa: Vec<String> = tree
        .leaf_ids()
        .into_iter()
        .filter_map(|id| tree.nodes[id].name.clone())
        .collect();
    all_taxa.sort();
    let n_taxa = all_taxa.len();
    if clade_taxa.is_empty() || clade_taxa.len() >= n_taxa {
        return clade_taxa.len() == n_taxa;
    }
    if clade_taxa.len() == 1 {
        return all_taxa.iter().any(|t| t == clade_taxa[0]);
    }
    let taxon_to_idx: HashMap<String, usize> = all_taxa
        .iter()
        .enumerate()
        .map(|(i, s)| (s.clone(), i))
        .collect();

    let words = (n_taxa + 63) / 64;
    let mut mask = vec![0u64; words];
    for &t in clade_taxa {
        match taxon_to_idx.get(t) {
            Some(&idx) => mask[idx / 64] |= 1u64 << (idx % 64),
            None => return false,
        }
    }
    let target = match Split::from_mask(mask, n_taxa) {
        Some(s) => s,
        None => return false,
    };
    match extract_splits_with_lengths(tree, &taxon_to_idx) {
        Ok(splits) => splits.contains_key(&target),
        Err(_) => false,
    }
}
