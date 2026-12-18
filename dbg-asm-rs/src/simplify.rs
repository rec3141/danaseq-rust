//! Iterative de Bruijn graph simplification: tip clipping, bubble popping, chimeric link pruning.

use std::collections::HashMap;

use crate::graph::{Oriented, Strand, UnitigGraph};

#[derive(Debug, Clone, Default)]
pub struct SimplifyStats {
    pub rounds: usize,
    pub tips_clipped: usize,
    pub bubbles_popped: usize,
    pub chimeric_links_pruned: usize,
    pub low_local_removed: usize,
}

/// Depth-relative pruning thresholds; 0 disables a step.
#[derive(Debug, Clone, Copy)]
pub struct PruneConfig {
    /// Cut a branch link whose target carries at most this share of the branch's total coverage.
    pub weak_link_ratio: f64,
    /// Remove a short unitig whose coverage is below this share of its neighbours' mean.
    pub low_local_ratio: f64,
    /// Pop a bubble arm only at or below this share of the stronger arm's coverage (or at a
    /// coverage of 2.5, where repeats of one error are common). Arms above it are strain variants
    /// and stay in the graph. 1 pops every arm that is similar enough.
    pub bubble_ratio: f64,
}

/// Run iterative tip clipping, bubble popping, chimeric link pruning, and re-compaction.
pub fn simplify_graph(mut graph: UnitigGraph, prune: PruneConfig) -> (UnitigGraph, SimplifyStats) {
    let mut stats = SimplifyStats::default();
    let max_rounds = 12;

    for round in 0..max_rounds {
        let mut changed = false;

        let tips = clip_tips(&mut graph);
        if tips > 0 {
            stats.tips_clipped += tips;
            graph = graph.recompact();
            changed = true;
        }

        let bubbles = pop_bubbles(&mut graph, prune.bubble_ratio);
        if bubbles > 0 {
            stats.bubbles_popped += bubbles;
            graph = graph.recompact();
            changed = true;
        }

        if prune.low_local_ratio > 0.0 {
            let low = remove_low_local(&mut graph, prune.low_local_ratio);
            if low > 0 {
                stats.low_local_removed += low;
                graph = graph.recompact();
                changed = true;
            }
        }

        let chim = prune_chimeric_links(&mut graph, prune.weak_link_ratio);
        if chim > 0 {
            stats.chimeric_links_pruned += chim;
            graph = graph.recompact();
            changed = true;
        }

        stats.rounds = round + 1;
        if !changed {
            break;
        }
    }

    let isolated = prune_isolated_error_unitigs(&mut graph);
    if isolated > 0 {
        stats.tips_clipped += isolated;
        graph = graph.recompact();
    }

    (graph, stats)
}

/// Remove isolated short low-coverage error fragments (`len < 2*k`, `cov <= 2.5`, degree 0)
/// when the graph contains real longer or higher-coverage unitigs.
fn prune_isolated_error_unitigs(graph: &mut UnitigGraph) -> usize {
    let max_err_len = 2 * graph.k;
    let has_substantial = graph.unitigs.iter().any(|u| {
        u.alive && (u.len() >= max_err_len || u.mean_coverage(graph.k) > 2.5)
    });
    if !has_substantial {
        return 0;
    }

    let mut removed = 0usize;
    for id in 0..graph.unitigs.len() {
        if !graph.is_alive(id) {
            continue;
        }
        let out_p = graph.out_deg(Oriented::plus(id));
        let out_m = graph.out_deg(Oriented::minus(id));
        if out_p == 0 && out_m == 0 {
            let len = graph.unitigs[id].len();
            let cov = graph.unitigs[id].mean_coverage(graph.k);
            if len < max_err_len && cov <= 2.5 {
                graph.delete_unitig(id);
                removed += 1;
            }
        }
    }
    removed
}

/// Remove short dead-end tips (`len < 2*k`) with lower coverage than an alternative branch.
fn clip_tips(graph: &mut UnitigGraph) -> usize {
    let max_tip_len = 2 * graph.k;
    let n = graph.unitigs.len();

    // Candidate dead-end tips sorted by ascending coverage, then ascending length.
    let mut candidates: Vec<(usize, Strand, f64, usize)> = Vec::new();
    for id in 0..n {
        if !graph.is_alive(id) {
            continue;
        }
        let len = graph.unitigs[id].len();
        if len >= max_tip_len {
            continue;
        }
        let out_p = graph.out_deg(Oriented::plus(id));
        let out_m = graph.out_deg(Oriented::minus(id));
        // Skip isolated fragments (dead end on both sides) and internal nodes.
        if out_p == 0 && out_m > 0 {
            candidates.push((id, Strand::Plus, graph.unitigs[id].mean_coverage(graph.k), len));
        } else if out_m == 0 && out_p > 0 {
            candidates.push((id, Strand::Minus, graph.unitigs[id].mean_coverage(graph.k), len));
        }
    }

    candidates.sort_by(|a, b| {
        a.2.partial_cmp(&b.2)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then_with(|| a.3.cmp(&b.3))
            .then_with(|| a.0.cmp(&b.0))
    });

    let mut clipped = 0usize;
    for (id, dead_strand, cov, len) in candidates {
        if !graph.is_alive(id) {
            continue;
        }
        let u = Oriented::new(id, dead_strand);
        if graph.out_deg(u) != 0 || graph.in_deg(u) == 0 {
            continue;
        }

        // Verify at least one predecessor has a stronger/continuing alternative branch.
        let preds = graph.in_neighbors(u);
        let mut has_stronger_alt = false;
        for p in preds {
            if !graph.is_alive(p.id) {
                continue;
            }
            for &alt in graph.out_edges(p) {
                if alt.id == id || !graph.is_alive(alt.id) {
                    continue;
                }
                let alt_len = graph.unitigs[alt.id].len();
                let alt_cov = graph.unitigs[alt.id].mean_coverage(graph.k);
                let alt_continues = graph.out_deg(alt) > 0;
                if (alt_continues && cov <= alt_cov * 0.9)
                    || (alt_len > len && cov <= alt_cov)
                    || (alt_continues && cov <= 2.5 && alt_cov >= cov)
                {
                    has_stronger_alt = true;
                    break;
                }
            }
            if has_stronger_alt {
                break;
            }
        }

        if has_stronger_alt {
            graph.delete_unitig(id);
            clipped += 1;
        }
    }

    clipped
}

/// Pop simple parallel bubbles (`s -> a -> t` and `s -> b -> t`) caused by SNPs or small indels.
fn pop_bubbles(graph: &mut UnitigGraph, ratio: f64) -> usize {
    let max_bubble_len = 3 * graph.k + 20;
    let max_len_diff = (graph.k / 2).max(15);
    let n = graph.unitigs.len();
    let mut popped = 0usize;

    for id in 0..n {
        if !graph.is_alive(id) {
            continue;
        }
        for strand in [Strand::Plus, Strand::Minus] {
            let s = Oriented::new(id, strand);
            if graph.out_deg(s) < 2 {
                continue;
            }

            let mut by_sink: HashMap<Oriented, Vec<Oriented>> = HashMap::new();
            for &b in graph.out_edges(s) {
                if !graph.is_alive(b.id) || b.id == id {
                    continue;
                }
                if graph.in_deg(b) != 1 || graph.out_deg(b) != 1 {
                    continue;
                }
                if graph.unitigs[b.id].len() > max_bubble_len {
                    continue;
                }
                let t = graph.out_edges(b)[0];
                if !graph.is_alive(t.id) || t.id == b.id || t.id == id {
                    continue;
                }
                by_sink.entry(t).or_default().push(b);
            }

            for (_sink, mut branches) in by_sink {
                if branches.len() < 2 {
                    continue;
                }
                branches.sort_by(|a, b| {
                    let ca = graph.unitigs[a.id].mean_coverage(graph.k);
                    let cb = graph.unitigs[b.id].mean_coverage(graph.k);
                    cb.partial_cmp(&ca)
                        .unwrap_or(std::cmp::Ordering::Equal)
                        .then_with(|| graph.unitigs[b.id].len().cmp(&graph.unitigs[a.id].len()))
                        .then_with(|| a.id.cmp(&b.id))
                });

                let winner = branches[0];
                if !graph.is_alive(winner.id) {
                    continue;
                }
                let winner_seq = graph.oriented_seq(winner);
                let max_error_cov = (ratio * graph.unitigs[winner.id].mean_coverage(graph.k)).max(2.5);

                for &loser in &branches[1..] {
                    if !graph.is_alive(loser.id) || loser.id == winner.id {
                        continue;
                    }
                    if graph.unitigs[loser.id].mean_coverage(graph.k) > max_error_cov {
                        continue;
                    }
                    let loser_seq = graph.oriented_seq(loser);
                    if winner_seq.len().abs_diff(loser_seq.len()) > max_len_diff {
                        continue;
                    }
                    if sequence_identity(&winner_seq, &loser_seq) >= 0.85 {
                        // The reads of the popped arm still count towards the depth of the locus.
                        graph.unitigs[winner.id].kmer_count_sum += graph.unitigs[loser.id].kmer_count_sum;
                        graph.delete_unitig(loser.id);
                        popped += 1;
                    }
                }
            }
        }
    }

    popped
}

/// Remove linked short unitigs (`len < 4*k`) covered far below their neighbours.
///
/// The number of times a sequencing error recurs grows with the depth of the genome it came from,
/// so in a metagenome no fixed count separates errors from rare species; only local depth does.
fn remove_low_local(graph: &mut UnitigGraph, ratio: f64) -> usize {
    const WINDOW: usize = 1000;
    let k = graph.k;
    let mut short: Vec<(f64, usize)> = (0..graph.unitigs.len())
        .filter(|&id| graph.is_alive(id) && graph.unitigs[id].len() < 4 * k)
        .map(|id| (graph.unitigs[id].mean_coverage(k), id))
        .collect();
    // Weakest first, so an error is judged before the real sequence it touches.
    short.sort_by(|a, b| a.0.total_cmp(&b.0).then_with(|| a.1.cmp(&b.1)));

    let mut removed = 0usize;
    for (cov, id) in short {
        let (mut sum, mut weight) = (0.0f64, 0usize);
        for strand in [Strand::Plus, Strand::Minus] {
            for &v in graph.out_edges(Oriented::new(id, strand)) {
                if v.id != id && graph.is_alive(v.id) {
                    let w = graph.unitigs[v.id].n_kmers(k).min(WINDOW);
                    sum += graph.unitigs[v.id].mean_coverage(k) * w as f64;
                    weight += w;
                }
            }
        }
        if weight > 0 && cov < ratio * sum / weight as f64 {
            graph.delete_unitig(id);
            removed += 1;
        }
    }
    removed
}

/// Prune low-coverage chimeric branch links where a high-coverage node connects to a very weak bridge.
fn prune_chimeric_links(graph: &mut UnitigGraph, weak_link_ratio: f64) -> usize {
    let n = graph.unitigs.len();
    let short_thresh = 2 * graph.k;
    let mut to_remove: Vec<(Oriented, Oriented)> = Vec::new();

    for id in 0..n {
        if !graph.is_alive(id) {
            continue;
        }
        for strand in [Strand::Plus, Strand::Minus] {
            let s = Oriented::new(id, strand);
            let outs = graph.out_edges(s);
            if outs.len() < 2 {
                continue;
            }
            let mut max_cov = 0.0f64;
            for &v in outs {
                if v.id != id && graph.is_alive(v.id) {
                    let c = graph.unitigs[v.id].mean_coverage(graph.k);
                    if c > max_cov {
                        max_cov = c;
                    }
                }
            }
            let total_cov: f64 = outs
                .iter()
                .filter(|v| v.id != id && graph.is_alive(v.id))
                .map(|v| graph.unitigs[v.id].mean_coverage(graph.k))
                .sum();
            for &v in outs {
                if v.id == id || !graph.is_alive(v.id) {
                    continue;
                }
                let vc = graph.unitigs[v.id].mean_coverage(graph.k);
                let vlen = graph.unitigs[v.id].len();
                let chimeric = max_cov >= 10.0
                    && vc <= 2.5
                    && vc < 0.08 * max_cov
                    && (graph.in_deg(v) >= 2 || vlen < short_thresh);
                if chimeric || vc <= weak_link_ratio * total_cov
                {
                    to_remove.push((s, v));
                }
            }
        }
    }

    let mut pruned = 0usize;
    for (u, v) in to_remove {
        if graph.is_alive(u.id) && graph.is_alive(v.id) && graph.out_edges(u).contains(&v) {
            graph.remove_link(u, v);
            pruned += 1;
        }
    }
    pruned
}

/// Compute global sequence identity `1 - edit_distance / max_len` via Levenshtein DP.
pub fn sequence_identity(a: &[u8], b: &[u8]) -> f64 {
    let max_len = a.len().max(b.len());
    if max_len == 0 {
        return 1.0;
    }
    if a == b {
        return 1.0;
    }
    let m = a.len();
    let n = b.len();
    let mut prev: Vec<usize> = (0..=n).collect();
    let mut curr = vec![0usize; n + 1];
    for i in 1..=m {
        curr[0] = i;
        let ai = a[i - 1];
        for j in 1..=n {
            let cost = usize::from(ai != b[j - 1]);
            curr[j] = (prev[j] + 1).min(curr[j - 1] + 1).min(prev[j - 1] + cost);
        }
        std::mem::swap(&mut prev, &mut curr);
    }
    let dist = prev[n];
    1.0 - (dist as f64 / max_len as f64)
}
