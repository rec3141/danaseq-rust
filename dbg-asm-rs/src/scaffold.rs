//! Paired-end read-end mapping, FR insert-size estimation, repeat resolution, and scaffolding.

use std::collections::{HashMap, HashSet};

use crate::fastq::ReadStore;
use crate::graph::{Oriented, UnitigGraph};
use crate::kmer::{encode_base, revcomp_dna, Kmer, Kmer64};

const AMBIG_ENTRY: u64 = u64::MAX;

#[derive(Debug, Clone, Default)]
pub struct ScaffoldStats {
    pub pairs_total: usize,
    pub pairs_both_mapped: usize,
    pub concordant_intra_pairs: usize,
    pub insert_mean: f64,
    pub insert_std: f64,
    pub repeats_resolved: usize,
    pub scaffolds_joined: usize,
    pub exact_overlaps_merged: usize,
    pub n_gaps_inserted: usize,
}

#[derive(Copy, Clone, Debug)]
struct ReadHit {
    unitig: Oriented,
    /// 0-based start coordinate of the read aligned forward along `unitig`.
    start: isize,
}

/// Fast O(1) exact k-mer lookup table mapping unique canonical k-mers to unitig positions.
struct EndKmerIndex {
    k_map: usize,
    /// Packed entry: `(unitig_id as u64) << 32 | ((pos as u64) << 1) | (u_is_fwd as u64)`,
    /// or `AMBIG_ENTRY` for multi-copy k-mers.
    keys: Vec<u64>,
    vals: Vec<u64>,
    mask: usize,
    unitig_lens: Vec<usize>,
}

impl EndKmerIndex {
    fn build(graph: &UnitigGraph) -> Self {
        let k_map = graph.k.min(31);
        let total_bp = graph.total_alive_bp();
        let end_window = if total_bp <= 10_000_000 {
            usize::MAX
        } else {
            1500usize
        };

        // Estimate number of indexed k-mers to size the flat open-addressing table once.
        let mut est_kmers = 0usize;
        let mut unitig_lens = vec![0usize; graph.unitigs.len()];
        for (id, u) in graph.unitigs.iter().enumerate() {
            if !u.alive || u.seq.len() < k_map {
                continue;
            }
            unitig_lens[id] = u.seq.len();
            let n_km = u.seq.len() - k_map + 1;
            if end_window == usize::MAX || u.seq.len() <= 2 * end_window {
                est_kmers += n_km;
            } else {
                est_kmers += 2 * (end_window - k_map + 1);
            }
        }

        let cap = ((est_kmers * 10) / 6 + 64).next_power_of_two();
        let mut idx = Self {
            k_map,
            keys: vec![0u64; cap],
            vals: vec![0u64; cap],
            mask: cap - 1,
            unitig_lens,
        };

        for (id, u) in graph.unitigs.iter().enumerate() {
            if !u.alive || u.seq.len() < k_map {
                continue;
            }
            let seq = &u.seq;
            if end_window == usize::MAX || seq.len() <= 2 * end_window {
                idx.index_slice(id, seq, 0, seq.len());
            } else {
                idx.index_slice(id, seq, 0, end_window);
                let tail_start = seq.len() - end_window;
                idx.index_slice(id, seq, tail_start, seq.len());
            }
        }
        idx
    }

    fn index_slice(&mut self, id: usize, seq: &[u8], start: usize, end: usize) {
        let k = self.k_map;
        if end < start + k {
            return;
        }
        let mut fwd = Kmer64::zero();
        let mut rc = Kmer64::zero();
        let mut valid = 0usize;
        for pos in start..end {
            match encode_base(seq[pos]) {
                Some(b) => {
                    fwd = fwd.push_right(b, k);
                    rc = rc.push_left(b ^ 3, k);
                    valid += 1;
                    if valid >= k {
                        let km_start = pos + 1 - k;
                        let (canon, u_is_fwd) = if fwd <= rc { (fwd, true) } else { (rc, false) };
                        let packed = ((id as u64) << 32)
                            | ((km_start as u64) << 1)
                            | u64::from(u_is_fwd);
                        // Store `packed + 1` so `0` unambiguously means empty slot.
                        let stored = packed.saturating_add(1).min(AMBIG_ENTRY - 1);
                        self.insert(canon.0, stored);
                    }
                }
                None => {
                    valid = 0;
                    fwd = Kmer64::zero();
                    rc = Kmer64::zero();
                }
            }
        }
    }

    #[inline]
    fn insert(&mut self, key: u64, val: u64) {
        let mut slot = (Kmer64(key).hash64() as usize) & self.mask;
        loop {
            let cur = self.vals[slot];
            if cur == 0 {
                self.keys[slot] = key;
                self.vals[slot] = val;
                return;
            }
            if self.keys[slot] == key {
                self.vals[slot] = AMBIG_ENTRY;
                return;
            }
            slot = (slot + 1) & self.mask;
        }
    }

    #[inline]
    fn lookup(&self, key: u64) -> Option<(usize, usize, bool)> {
        let mut slot = (Kmer64(key).hash64() as usize) & self.mask;
        loop {
            let cur = self.vals[slot];
            if cur == 0 {
                return None;
            }
            if self.keys[slot] == key {
                if cur == AMBIG_ENTRY {
                    return None;
                }
                let packed = cur - 1;
                let id = (packed >> 32) as usize;
                let pos = ((packed >> 1) & 0x7fff_ffff) as usize;
                let u_is_fwd = (packed & 1) != 0;
                return Some((id, pos, u_is_fwd));
            }
            slot = (slot + 1) & self.mask;
        }
    }

    /// Map a read in O(1) by probing up to 5 evenly-spaced k-mers across the read.
    fn map_read(&self, seq: &[u8]) -> Option<ReadHit> {
        let k = self.k_map;
        if seq.len() < k {
            return None;
        }
        let max_off = seq.len() - k;
        let offsets = [0, max_off / 4, max_off / 2, (3 * max_off) / 4, max_off];

        let mut hit: Option<ReadHit> = None;
        let mut prev_off = usize::MAX;
        for &off in &offsets {
            if off == prev_off {
                continue;
            }
            prev_off = off;
            let Some(km) = Kmer64::from_slice(&seq[off..off + k]) else {
                continue;
            };
            let (canon, r_is_fwd) = km.canonical(k);
            let Some((id, pos, u_is_fwd)) = self.lookup(canon.0) else {
                continue;
            };
            let candidate = if r_is_fwd == u_is_fwd {
                ReadHit {
                    unitig: Oriented::plus(id),
                    start: pos as isize - off as isize,
                }
            } else {
                let p_minus = self.unitig_lens[id] - pos - k;
                ReadHit {
                    unitig: Oriented::minus(id),
                    start: p_minus as isize - off as isize,
                }
            };
            match hit {
                None => hit = Some(candidate),
                Some(prev) => {
                    if prev.unitig != candidate.unitig || (prev.start - candidate.start).abs() > 3 {
                        // Inconsistent hits across the read indicate chimeric or repeat alignment.
                        return None;
                    }
                }
            }
        }
        hit
    }
}

/// Resolve repeats and scaffold dead-end unitigs using paired-end FR read pairs.
pub fn resolve_and_scaffold(
    mut graph: UnitigGraph,
    reads: &ReadStore,
    min_pe_links: usize,
) -> (UnitigGraph, ScaffoldStats) {
    let mut stats = ScaffoldStats {
        pairs_total: reads.n_pairs,
        ..ScaffoldStats::default()
    };

    if reads.n_pairs == 0 || graph.alive_count() == 0 {
        return (graph, stats);
    }

    // Phase 1: Iterative paired-end repeat unrolling (up to 2 passes).
    for pass in 0..2 {
        let idx = EndKmerIndex::build(&graph);
        let (mean, std, both_mapped, concordant, links) =
            collect_pair_links(&graph, &idx, reads, None);
        if pass == 0 {
            stats.pairs_both_mapped = both_mapped;
            stats.concordant_intra_pairs = concordant;
            stats.insert_mean = mean;
            stats.insert_std = std;
        }
        if links.is_empty() {
            break;
        }
        let resolved = unroll_repeats(&mut graph, &links, mean, std, min_pe_links);
        if resolved == 0 {
            break;
        }
        stats.repeats_resolved += resolved;
        graph = graph.recompact();
    }

    // Phase 2: Dead-end paired-end scaffolding (exact overlap merge or N-gap).
    let idx = EndKmerIndex::build(&graph);
    let fallback_dist = if stats.concordant_intra_pairs >= 5 {
        Some((stats.insert_mean, stats.insert_std))
    } else {
        None
    };
    let (mean, std, both_mapped, concordant, links) =
        collect_pair_links(&graph, &idx, reads, fallback_dist);
    if stats.concordant_intra_pairs == 0 && concordant > 0 {
        stats.pairs_both_mapped = both_mapped;
        stats.concordant_intra_pairs = concordant;
        stats.insert_mean = mean;
        stats.insert_std = std;
    }

    if !links.is_empty() {
        let (new_graph, joined, ov_merged, n_gaps) =
            scaffold_dead_ends(&graph, &links, mean, std, min_pe_links);
        if joined > 0 {
            graph = new_graph;
            stats.scaffolds_joined += joined;
            stats.exact_overlaps_merged += ov_merged;
            stats.n_gaps_inserted += n_gaps;
        }
    }

    (graph, stats)
}

/// Map all read pairs, estimate FR insert size, and aggregate inter-unitig gap estimates.
fn collect_pair_links(
    graph: &UnitigGraph,
    idx: &EndKmerIndex,
    reads: &ReadStore,
    fallback_dist: Option<(f64, f64)>,
) -> (
    f64,
    f64,
    usize,
    usize,
    HashMap<(Oriented, Oriented), Vec<f64>>,
) {
    let mut intra_inserts: Vec<f64> = Vec::new();
    let mut raw_inter: Vec<(Oriented, Oriented, f64, f64)> = Vec::new();
    let mut both_mapped = 0usize;

    for p in 0..reads.n_pairs {
        let (r1, r2) = reads.pair_seqs(p);
        let (Some(h1), Some(h2)) = (idx.map_read(r1), idx.map_read(r2)) else {
            continue;
        };
        both_mapped += 1;

        if h1.unitig.id == h2.unitig.id {
            if h1.unitig == h2.unitig.flip() {
                let u_len = graph.unitigs[h1.unitig.id].len() as isize;
                let ins = u_len - h1.start - h2.start;
                if (50..=2500).contains(&ins) {
                    intra_inserts.push(ins as f64);
                }
            }
        } else {
            let u = h1.unitig;
            let v = h2.unitig.flip();
            let d1 = graph.unitigs[u.id].len() as f64 - h1.start as f64;
            let d2 = graph.unitigs[v.id].len() as f64 - h2.start as f64;
            if d1 >= 0.0 && d2 >= 0.0 && d1 <= 2500.0 && d2 <= 2500.0 {
                raw_inter.push((u, v, d1, d2));
            }
        }
    }

    let concordant = intra_inserts.len();
    let (mean, std) = if concordant >= 5 {
        robust_mean_std(&mut intra_inserts)
    } else if let Some(fb) = fallback_dist {
        fb
    } else {
        (350.0, 100.0)
    };

    let max_d = mean + 4.0 * std;
    let min_g = -(graph.k as f64) - 3.0 * std;
    let max_g = mean + 3.0 * std;

    let mut links: HashMap<(Oriented, Oriented), Vec<f64>> = HashMap::new();
    for (u, v, d1, d2) in raw_inter {
        if d1 > max_d || d2 > max_d {
            continue;
        }
        let g_est = mean - d1 - d2;
        if g_est < min_g || g_est > max_g {
            continue;
        }
        links.entry((u, v)).or_default().push(g_est);
        links.entry((v.flip(), u.flip())).or_default().push(g_est);
    }

    (mean, std, both_mapped, concordant, links)
}

fn robust_mean_std(vals: &mut [f64]) -> (f64, f64) {
    vals.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    let med = vals[vals.len() / 2];
    let mut devs: Vec<f64> = vals.iter().map(|&x| (x - med).abs()).collect();
    devs.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    let mad = devs[devs.len() / 2];
    let mad_std = (1.4826 * mad).max(20.0);

    let lo = med - 3.0 * mad_std;
    let hi = med + 3.0 * mad_std;
    let mut sum = 0.0;
    let mut cnt = 0usize;
    for &x in vals.iter() {
        if x >= lo && x <= hi {
            sum += x;
            cnt += 1;
        }
    }
    if cnt == 0 {
        return (med, mad_std);
    }
    let mean = sum / cnt as f64;
    let mut var = 0.0;
    for &x in vals.iter() {
        if x >= lo && x <= hi {
            let d = x - mean;
            var += d * d;
        }
    }
    let std = (var / cnt.max(1) as f64).sqrt().max(15.0);
    (mean, std)
}

/// Unroll repeat unitigs bridged unambiguously by `>= min_pe_links` consistent read pairs.
fn unroll_repeats(
    graph: &mut UnitigGraph,
    links: &HashMap<(Oriented, Oriented), Vec<f64>>,
    insert_mean: f64,
    insert_std: f64,
    min_pe_links: usize,
) -> usize {
    let orig_n = graph.unitigs.len();
    let max_repeat_len = (insert_mean + 2.0 * insert_std) as usize + 2 * graph.k;
    let tol = (3.0 * insert_std).max(150.0);
    let ov = graph.k - 1;
    let mut resolved_total = 0usize;

    for r_id in 0..orig_n {
        if !graph.is_alive(r_id) {
            continue;
        }
        let r_len = graph.unitigs[r_id].len();
        if r_len > max_repeat_len {
            continue;
        }
        let r = Oriented::plus(r_id);
        let ins = graph.in_neighbors(r);
        let outs = graph.out_edges(r).to_vec();
        if ins.is_empty() || outs.is_empty() || ins.len() + outs.len() < 3 {
            continue;
        }
        // Skip self-looping repeats (handled only if non-self links exist).
        if ins.iter().any(|x| x.id == r_id) || outs.iter().any(|x| x.id == r_id) {
            continue;
        }

        let expected_gap = r_len as f64 - 2.0 * ov as f64;

        // Build support matrix `support[i][j]` for `ins[i] -> r -> outs[j]`.
        let mut support = vec![vec![0usize; outs.len()]; ins.len()];
        for (i, &u) in ins.iter().enumerate() {
            for (j, &v) in outs.iter().enumerate() {
                if u.id == v.id {
                    continue;
                }
                if let Some(gaps) = links.get(&(u, v)) {
                    let good = gaps
                        .iter()
                        .filter(|&&g| (g - expected_gap).abs() <= tol)
                        .count();
                    support[i][j] = good;
                }
            }
        }

        // Select mutually dominant 1-to-1 pairs `(i, j)` with `support >= min_pe_links`.
        let mut pairs: Vec<(usize, usize)> = Vec::new();
        for i in 0..ins.len() {
            let mut best_j = None;
            let mut best_c = 0usize;
            let mut second_c = 0usize;
            for j in 0..outs.len() {
                let c = support[i][j];
                if c > best_c {
                    second_c = best_c;
                    best_c = c;
                    best_j = Some(j);
                } else if c > second_c {
                    second_c = c;
                }
            }
            let Some(j) = best_j else { continue };
            if best_c < min_pe_links || best_c < 3 * second_c {
                continue;
            }
            // Check column dominance for `outs[j]`.
            let mut col_best = 0usize;
            let mut col_second = 0usize;
            for ii in 0..ins.len() {
                let c = support[ii][j];
                if c > col_best {
                    col_second = col_best;
                    col_best = c;
                } else if c > col_second {
                    col_second = c;
                }
            }
            if best_c == col_best && best_c >= 3 * col_second {
                pairs.push((i, j));
            }
        }

        if pairs.is_empty() {
            continue;
        }

        let r_seq = graph.unitigs[r_id].seq.clone();
        let r_kc = graph.unitigs[r_id].kmer_count_sum;
        let denom = ins.len().max(outs.len()).max(1) as u64;
        let copy_kc = (r_kc / denom).max(1);

        let mut peeled = 0usize;
        for (i, j) in pairs {
            let u = ins[i];
            let v = outs[j];
            if !graph.is_alive(u.id) || !graph.is_alive(v.id) {
                continue;
            }
            if !graph.out_edges(u).contains(&r) || !graph.out_edges(r).contains(&v) {
                continue;
            }
            let copy_id = graph.add_unitig(r_seq.clone(), copy_kc);
            let copy = Oriented::plus(copy_id);
            graph.remove_link(u, r);
            graph.remove_link(r, v);
            graph.add_link(u, copy);
            graph.add_link(copy, v);
            peeled += 1;
        }

        if peeled > 0 {
            resolved_total += 1;
            // Remove the original repeat stub if no paired connections remain through it.
            if graph.in_deg(r) == 0 && graph.out_deg(r) == 0 {
                graph.delete_unitig(r_id);
            }
        }
    }

    resolved_total
}

/// Scaffold dead-end oriented unitigs joined by `>= min_pe_links` consistent mate pairs.
fn scaffold_dead_ends(
    graph: &UnitigGraph,
    links: &HashMap<(Oriented, Oriented), Vec<f64>>,
    _insert_mean: f64,
    insert_std: f64,
    min_pe_links: usize,
) -> (UnitigGraph, usize, usize, usize) {
    let tol = (2.5 * insert_std).max(100.0);

    // Filter to dead-end candidates `(u, v)` where `out_deg(u) == 0` and `in_deg(v) == 0`.
    let mut best_out: HashMap<Oriented, Vec<(Oriented, usize, f64)>> = HashMap::new();
    let mut best_in: HashMap<Oriented, Vec<(Oriented, usize, f64)>> = HashMap::new();

    for (&(u, v), raw_gaps) in links {
        if u.id == v.id || !graph.is_alive(u.id) || !graph.is_alive(v.id) {
            continue;
        }
        if graph.out_deg(u) != 0 || graph.in_deg(v) != 0 {
            continue;
        }
        if raw_gaps.len() < min_pe_links {
            continue;
        }
        let mut sorted = raw_gaps.clone();
        sorted.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
        let med = sorted[sorted.len() / 2];
        let mut sum = 0.0;
        let mut cnt = 0usize;
        for &g in &sorted {
            if (g - med).abs() <= tol {
                sum += g;
                cnt += 1;
            }
        }
        if cnt < min_pe_links {
            continue;
        }
        let gap_mean = sum / cnt as f64;
        best_out.entry(u).or_default().push((v, cnt, gap_mean));
        best_in.entry(v).or_default().push((u, cnt, gap_mean));
    }

    for vec in best_out.values_mut() {
        vec.sort_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
    }
    for vec in best_in.values_mut() {
        vec.sort_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
    }

    // Keep mutually unambiguous edges.
    let mut candidates: Vec<(usize, Oriented, Oriented, f64)> = Vec::new();
    for (&u, outs) in &best_out {
        let (v, cnt, gap) = outs[0];
        let second_out = outs.get(1).map(|x| x.1).unwrap_or(0);
        if cnt < 2 * second_out {
            continue;
        }
        let Some(ins) = best_in.get(&v) else { continue };
        if ins[0].0 != u {
            continue;
        }
        let second_in = ins.get(1).map(|x| x.1).unwrap_or(0);
        if cnt < 2 * second_in {
            continue;
        }
        // Emit each bidirected edge once in canonical order.
        if (u.id, u.strand, v.id, v.strand) <= (v.id, v.strand.flip(), u.id, u.strand.flip()) {
            candidates.push((cnt, u, v, gap));
        }
    }

    candidates.sort_by(|a, b| b.0.cmp(&a.0).then_with(|| a.1.cmp(&b.1)).then_with(|| a.2.cmp(&b.2)));

    // Greedy cycle-free linear scaffold chain selection.
    let n = graph.unitigs.len();
    let mut dsu: Vec<usize> = (0..n).collect();
    let mut next_edge: HashMap<Oriented, (Oriented, f64)> = HashMap::new();
    let mut prev_edge: HashMap<Oriented, Oriented> = HashMap::new();
    let mut joined = 0usize;

    for (_cnt, u, v, gap) in candidates {
        if next_edge.contains_key(&u) || prev_edge.contains_key(&v) {
            continue;
        }
        if next_edge.contains_key(&v.flip()) || prev_edge.contains_key(&u.flip()) {
            continue;
        }
        let ru = dsu_find(&mut dsu, u.id);
        let rv = dsu_find(&mut dsu, v.id);
        if ru == rv {
            // Avoid closing a scaffold cycle.
            continue;
        }
        dsu[ru] = rv;
        next_edge.insert(u, (v, gap));
        prev_edge.insert(v, u);
        next_edge.insert(v.flip(), (u.flip(), gap));
        prev_edge.insert(u.flip(), v.flip());
        joined += 1;
    }

    if joined == 0 {
        return (graph.clone(), 0, 0, 0);
    }

    // Materialize scaffolded chains into a fresh `UnitigGraph`.
    let mut visited: HashSet<usize> = HashSet::new();
    let mut built: Vec<(Vec<u8>, u64, Oriented, Oriented)> = Vec::new();
    let mut exact_ov_merged = 0usize;
    let mut n_gaps_inserted = 0usize;

    for id in 0..n {
        if !graph.is_alive(id) || visited.contains(&id) {
            continue;
        }
        // Walk backwards to chain head.
        let mut head = Oriented::plus(id);
        while let Some(&p) = prev_edge.get(&head) {
            head = p;
        }

        let mut chain: Vec<(Oriented, Option<f64>)> = Vec::new();
        let mut cur = head;
        loop {
            visited.insert(cur.id);
            if let Some(&(nxt, gap)) = next_edge.get(&cur) {
                chain.push((cur, Some(gap)));
                cur = nxt;
            } else {
                chain.push((cur, None));
                break;
            }
        }

        let mut seq = graph.oriented_seq(chain[0].0);
        let mut kc = graph.unitigs[chain[0].0.id].kmer_count_sum;
        for w in 0..chain.len() - 1 {
            let gap_est = chain[w].1.unwrap_or(10.0);
            let nxt_node = chain[w + 1].0;
            let nxt_seq = graph.oriented_seq(nxt_node);
            kc = kc.saturating_add(graph.unitigs[nxt_node.id].kmer_count_sum);

            if let Some(ov) = find_exact_overlap(&seq, &nxt_seq, graph.k, gap_est) {
                seq.extend_from_slice(&nxt_seq[ov..]);
                exact_ov_merged += 1;
            } else {
                let n_len = (gap_est.round() as isize).max(10) as usize;
                seq.resize(seq.len() + n_len, b'N');
                seq.extend_from_slice(&nxt_seq);
                n_gaps_inserted += 1;
            }
        }

        let first = chain[0].0;
        let last = chain.last().unwrap().0;
        let rc = revcomp_dna(&seq);
        if rc < seq {
            built.push((rc, kc, last.flip(), first.flip()));
        } else {
            built.push((seq, kc, first, last));
        }
    }

    built.sort_by(|a, b| b.0.len().cmp(&a.0.len()).then_with(|| a.0.cmp(&b.0)));

    let mut new_graph = UnitigGraph::new(graph.k);
    let mut start_map: HashMap<Oriented, Oriented> = HashMap::with_capacity(built.len() * 2);
    for (new_id, (seq, kc, first, last)) in built.iter().enumerate() {
        new_graph.add_unitig(seq.clone(), *kc);
        start_map.insert(*first, Oriented::plus(new_id));
        start_map.insert(last.flip(), Oriented::minus(new_id));
    }

    for (new_id, (_, _, first, last)) in built.iter().enumerate() {
        for &t in graph.out_edges(*last) {
            if graph.is_alive(t.id) {
                if let Some(&mapped) = start_map.get(&t) {
                    new_graph.add_link(Oriented::plus(new_id), mapped);
                }
            }
        }
        for &t in graph.out_edges(first.flip()) {
            if graph.is_alive(t.id) {
                if let Some(&mapped) = start_map.get(&t) {
                    new_graph.add_link(Oriented::minus(new_id), mapped);
                }
            }
        }
    }

    (new_graph, joined, exact_ov_merged, n_gaps_inserted)
}

fn find_exact_overlap(left: &[u8], right: &[u8], k: usize, gap_est: f64) -> Option<usize> {
    if gap_est > 25.0 {
        return None;
    }
    let min_ov = 12usize;
    let max_ov = (k - 1).min(left.len()).min(right.len());
    if max_ov < min_ov {
        return None;
    }
    for ov in (min_ov..=max_ov).rev() {
        if left[left.len() - ov..] == right[..ov] {
            return Some(ov);
        }
    }
    None
}

fn dsu_find(parent: &mut [usize], mut x: usize) -> usize {
    while parent[x] != x {
        parent[x] = parent[parent[x]];
        x = parent[x];
    }
    x
}
