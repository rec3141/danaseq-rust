//! Path-aware sequence and marker search across single GFA nodes and oriented multi-node paths.

use std::collections::{HashMap, VecDeque};
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::Path;

use crate::gfa::{json_escape, orient_idx, GfaGraph};
use crate::zlib::open_maybe_gz;

/// A FASTA query sequence.
#[derive(Debug, Clone)]
pub struct QuerySeq {
    pub id: String,
    pub seq: Vec<u8>,
}

/// Parameters controlling `bandage-rs querypaths`.
#[derive(Debug, Clone)]
pub struct QueryConfig {
    pub k: usize,
    pub window: usize,
    pub min_identity: f64,
    pub min_coverage: f64,
    pub max_nodes: usize,
    pub max_paths: usize,
    pub threads: usize,
}

impl Default for QueryConfig {
    fn default() -> Self {
        Self {
            k: 15,
            window: 5,
            min_identity: 85.0,
            min_coverage: 70.0,
            max_nodes: 8,
            max_paths: 20,
            threads: 1,
        }
    }
}

/// A verified query hit along a single node or an oriented multi-node GFA path.
#[derive(Debug, Clone)]
pub struct PathHit {
    pub query_id: String,
    pub query_len: usize,
    pub query_start: usize,
    pub query_end: usize,
    pub path: Vec<(usize, bool)>,
    pub path_str: String,
    pub node_start: usize,
    pub node_end: usize,
    pub aligned_bp: usize,
    pub matches: usize,
    pub mismatches: usize,
    pub gaps: usize,
    pub query_cov_pct: f64,
    pub identity_pct: f64,
    pub score: i32,
}

#[derive(Debug, Clone, Copy)]
struct QuerySeed {
    qidx: u32,
    qpos: u32,
    q_fwd: bool,
}

#[derive(Debug, Clone, Copy)]
struct Anchor {
    seg: usize,
    orient: bool,
    q_start: usize,
    t_start: usize,
    n_seeds: usize,
}

/// Loads plain or gzip-compressed FASTA query sequences.
pub fn load_fasta(path: &Path) -> io::Result<Vec<QuerySeq>> {
    let mut reader = open_maybe_gz(path)?;
    let mut queries = Vec::new();
    let mut cur_id: Option<String> = None;
    let mut cur_seq: Vec<u8> = Vec::new();
    let mut line = String::new();
    loop {
        line.clear();
        let n = reader.read_line(&mut line)?;
        if n == 0 {
            break;
        }
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        if let Some(hdr) = trimmed.strip_prefix('>') {
            if let Some(id) = cur_id.take() {
                if !cur_seq.is_empty() {
                    queries.push(QuerySeq {
                        id,
                        seq: std::mem::take(&mut cur_seq),
                    });
                }
            }
            let name = hdr.split_whitespace().next().unwrap_or("query").to_string();
            cur_id = Some(name);
            cur_seq.clear();
        } else {
            for &b in trimmed.as_bytes() {
                if !b.is_ascii_whitespace() {
                    cur_seq.push(b.to_ascii_uppercase());
                }
            }
        }
    }
    if let Some(id) = cur_id {
        if !cur_seq.is_empty() {
            queries.push(QuerySeq { id, seq: cur_seq });
        }
    }
    Ok(queries)
}

#[inline]
fn base_to_2bit(b: u8) -> Option<u64> {
    match b {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' => Some(3),
        _ => None,
    }
}

#[inline]
fn mix64(mut x: u64) -> u64 {
    x ^= x >> 33;
    x = x.wrapping_mul(0xff51afd7ed558ccd);
    x ^= x >> 33;
    x = x.wrapping_mul(0xc4ceb9fe1a85ec53);
    x ^= x >> 33;
    x
}

/// Extracts canonical minimizers `(pos, canon_kmer, is_fwd)` from `seq`.
fn extract_minimizers(seq: &[u8], k: usize, w: usize) -> Vec<(u32, u64, bool)> {
    if seq.len() < k || k == 0 || k > 31 {
        return Vec::new();
    }
    let mask = (1u64 << (2 * k)) - 1;
    let shift = 2 * (k - 1);
    let mut fwd = 0u64;
    let mut rev = 0u64;
    let mut valid = 0usize;

    let mut kmers: Vec<(u32, u64, u64, bool)> = Vec::with_capacity(seq.len().saturating_sub(k) + 1);
    for (i, &b) in seq.iter().enumerate() {
        if let Some(v) = base_to_2bit(b) {
            fwd = ((fwd << 2) | v) & mask;
            rev = (rev >> 2) | ((3 - v) << shift);
            valid += 1;
            if valid >= k {
                let pos = (i + 1 - k) as u32;
                let (canon, is_fwd) = if fwd <= rev { (fwd, true) } else { (rev, false) };
                kmers.push((pos, mix64(canon), canon, is_fwd));
            }
        } else {
            valid = 0;
            fwd = 0;
            rev = 0;
        }
    }

    if kmers.is_empty() {
        return Vec::new();
    }
    let w = w.max(1);
    if w == 1 || kmers.len() <= w {
        return kmers.into_iter().map(|(p, _, c, f)| (p, c, f)).collect();
    }

    let mut deque: VecDeque<(usize, u64)> = VecDeque::with_capacity(w + 1);
    let mut out = Vec::with_capacity(kmers.len() / (w / 2).max(1) + 4);
    let mut last_emitted = usize::MAX;

    for (idx, &(_, h, _, _)) in kmers.iter().enumerate() {
        while let Some(&(_, back_h)) = deque.back() {
            if back_h > h {
                deque.pop_back();
            } else {
                break;
            }
        }
        deque.push_back((idx, h));
        if idx + 1 >= w {
            let win_start = idx + 1 - w;
            while let Some(&(front_idx, _)) = deque.front() {
                if front_idx < win_start {
                    deque.pop_front();
                } else {
                    break;
                }
            }
            if let Some(&(min_idx, _)) = deque.front() {
                if min_idx != last_emitted {
                    last_emitted = min_idx;
                    let (p, _, c, f) = kmers[min_idx];
                    out.push((p, c, f));
                }
            }
        }
    }
    out
}

/// Compact L2-resident bitset + inverted index over query minimizers.
struct QueryIndex {
    bloom: Vec<u64>,
    bloom_mask: usize,
    table: HashMap<u64, Vec<QuerySeed>>,
}

impl QueryIndex {
    fn build(queries: &[QuerySeq], k: usize, w: usize) -> Self {
        let mut table: HashMap<u64, Vec<QuerySeed>> = HashMap::new();
        for (qidx, q) in queries.iter().enumerate() {
            if q.seq.len() < k {
                continue;
            }
            let qw = if q.seq.len() <= 250 { 1 } else { w.clamp(1, 5) };
            for (qpos, canon, q_fwd) in extract_minimizers(&q.seq, k, qw) {
                table.entry(canon).or_default().push(QuerySeed {
                    qidx: qidx as u32,
                    qpos,
                    q_fwd,
                });
            }
        }

        // Size bitset to ~16x unique query seeds (minimum 128 KB = 1M bits, fits in L2 cache).
        let target_bits = (table.len().saturating_mul(16)).max(1 << 20).next_power_of_two();
        let bloom_mask = target_bits - 1;
        let mut bloom = vec![0u64; target_bits >> 6];
        for &canon in table.keys() {
            let h = mix64(canon);
            let b1 = (h as usize) & bloom_mask;
            let b2 = ((h >> 21) as usize) & bloom_mask;
            bloom[b1 >> 6] |= 1u64 << (b1 & 63);
            bloom[b2 >> 6] |= 1u64 << (b2 & 63);
        }

        Self {
            bloom,
            bloom_mask,
            table,
        }
    }

    #[inline]
    fn may_contain(&self, canon: u64) -> bool {
        let h = mix64(canon);
        let b1 = (h as usize) & self.bloom_mask;
        if (self.bloom[b1 >> 6] & (1u64 << (b1 & 63))) == 0 {
            return false;
        }
        let b2 = ((h >> 21) as usize) & self.bloom_mask;
        (self.bloom[b2 >> 6] & (1u64 << (b2 & 63))) != 0
    }
}

/// Scans a slice of GFA segments against `qindex` using a zero-allocation rolling 2-bit k-mer
/// cursor gated by the L2-resident bitset, returning per-query raw seed hits.
fn scan_segments_for_hits(
    graph: &GfaGraph,
    seg_indices: &[usize],
    qindex: &QueryIndex,
    n_queries: usize,
    k: usize,
) -> Vec<Vec<(usize, bool, i64, usize, usize)>> {
    let mut per_query: Vec<Vec<(usize, bool, i64, usize, usize)>> = vec![Vec::new(); n_queries];
    let mask = (1u64 << (2 * k)) - 1;
    let shift = 2 * (k - 1);

    for &seg_idx in seg_indices {
        let seq = &graph.segments[seg_idx].seq;
        let slen = seq.len();
        if slen < k {
            continue;
        }
        let mut fwd = 0u64;
        let mut rev = 0u64;
        let mut valid = 0usize;
        for (i, &b) in seq.iter().enumerate() {
            if let Some(v) = base_to_2bit(b) {
                fwd = ((fwd << 2) | v) & mask;
                rev = (rev >> 2) | ((3 - v) << shift);
                valid += 1;
                if valid >= k {
                    let (canon, seg_fwd) = if fwd <= rev { (fwd, true) } else { (rev, false) };
                    if qindex.may_contain(canon) {
                        if let Some(qseeds) = qindex.table.get(&canon) {
                            let pos_fwd = i + 1 - k;
                            for &qs in qseeds {
                                let orient = qs.q_fwd == seg_fwd;
                                let tpos = if orient {
                                    pos_fwd
                                } else {
                                    slen.saturating_sub(k).saturating_sub(pos_fwd)
                                };
                                let qpos = qs.qpos as usize;
                                let diag = tpos as i64 - qpos as i64;
                                per_query[qs.qidx as usize].push((
                                    seg_idx, orient, diag, qpos, tpos,
                                ));
                            }
                        }
                    }
                }
            } else {
                valid = 0;
                fwd = 0;
                rev = 0;
            }
        }
    }
    per_query
}

/// Runs `querypaths` across all queries with parallel segment scanning and deterministic ordering.
pub fn search_queries(
    graph: &GfaGraph,
    queries: &[QuerySeq],
    cfg: &QueryConfig,
) -> Vec<PathHit> {
    if queries.is_empty() || graph.segments.is_empty() {
        return Vec::new();
    }
    let k = cfg.k.clamp(9, 31);
    let w = cfg.window.max(1);
    let qindex = QueryIndex::build(queries, k, w);
    if qindex.table.is_empty() {
        return Vec::new();
    }

    let n_threads = cfg.threads.max(1);
    let n_segs = graph.segments.len();

    // Balance segment scanning by base-pair load across worker threads.
    let mut seg_order: Vec<usize> = (0..n_segs).collect();
    seg_order.sort_by(|&a, &b| graph.segments[b].len.cmp(&graph.segments[a].len).then_with(|| a.cmp(&b)));

    let scan_threads = n_threads.min(n_segs);
    let mut per_query_hits: Vec<Vec<(usize, bool, i64, usize, usize)>> =
        vec![Vec::new(); queries.len()];

    if scan_threads <= 1 {
        per_query_hits = scan_segments_for_hits(graph, &seg_order, &qindex, queries.len(), k);
    } else {
        let mut buckets: Vec<Vec<usize>> = vec![Vec::new(); scan_threads];
        let mut loads = vec![0usize; scan_threads];
        for seg_idx in seg_order {
            let mut best_t = 0usize;
            for t in 1..scan_threads {
                if loads[t] < loads[best_t] {
                    best_t = t;
                }
            }
            buckets[best_t].push(seg_idx);
            loads[best_t] += graph.segments[seg_idx].len;
        }

        let mut partial_results: Vec<Vec<Vec<(usize, bool, i64, usize, usize)>>> =
            Vec::with_capacity(scan_threads);
        std::thread::scope(|scope| {
            let mut handles = Vec::with_capacity(scan_threads);
            for bucket in &buckets {
                let qi_ref = &qindex;
                let nq = queries.len();
                handles.push(scope.spawn(move || {
                    scan_segments_for_hits(graph, bucket, qi_ref, nq, k)
                }));
            }
            for h in handles {
                partial_results.push(h.join().expect("segment scan worker panicked"));
            }
        });
        for part in partial_results {
            for (qidx, mut hits) in part.into_iter().enumerate() {
                per_query_hits[qidx].append(&mut hits);
            }
        }
    }

    // Chain and verify candidate paths per query in parallel, preserving deterministic query order.
    let verify_threads = n_threads.min(queries.len());
    if verify_threads <= 1 {
        let mut all_hits = Vec::new();
        for (qidx, q) in queries.iter().enumerate() {
            all_hits.extend(chain_and_verify_query(
                graph,
                q,
                std::mem::take(&mut per_query_hits[qidx]),
                k,
                cfg,
            ));
        }
        return all_hits;
    }

    let chunk_size = (queries.len() + verify_threads - 1) / verify_threads;
    let mut chunk_results: Vec<Vec<PathHit>> = Vec::with_capacity(verify_threads);
    std::thread::scope(|scope| {
        let mut handles = Vec::with_capacity(verify_threads);
        let mut hits_iter = per_query_hits.into_iter();
        for t in 0..verify_threads {
            let start = t * chunk_size;
            let end = (start + chunk_size).min(queries.len());
            if start >= end {
                continue;
            }
            let q_slice = &queries[start..end];
            let local_raw: Vec<Vec<(usize, bool, i64, usize, usize)>> =
                hits_iter.by_ref().take(end - start).collect();
            handles.push(scope.spawn(move || {
                let mut local = Vec::new();
                for (q, raw) in q_slice.iter().zip(local_raw.into_iter()) {
                    local.extend(chain_and_verify_query(graph, q, raw, k, cfg));
                }
                local
            }));
        }
        for h in handles {
            chunk_results.push(h.join().expect("querypaths verification worker panicked"));
        }
    });
    chunk_results.into_iter().flatten().collect()
}

fn chain_and_verify_query(
    graph: &GfaGraph,
    query: &QuerySeq,
    mut raw_hits: Vec<(usize, bool, i64, usize, usize)>,
    k: usize,
    cfg: &QueryConfig,
) -> Vec<PathHit> {
    let qlen = query.seq.len();
    if qlen < k || raw_hits.is_empty() {
        return Vec::new();
    }

    // Cluster hits by `(seg, orient)` and diagonal proximity.
    raw_hits.sort_unstable_by_key(|&(seg, orient, diag, qpos, _)| (seg, orient, diag, qpos));
    let diag_tol = (qlen / 10).clamp(32, 200) as i64;

    let mut anchors: Vec<Anchor> = Vec::new();
    let mut i = 0usize;
    while i < raw_hits.len() {
        let (seg, orient, d0, q0, t0) = raw_hits[i];
        let mut q_min = q0;
        let mut t_min = t0;
        let mut last_d = d0;
        let mut cnt = 1usize;
        i += 1;
        while i < raw_hits.len() {
            let (s2, o2, d2, q2, t2) = raw_hits[i];
            if s2 == seg && o2 == orient && (d2 - last_d).abs() <= diag_tol {
                q_min = q_min.min(q2);
                t_min = t_min.min(t2);
                last_d = d2;
                cnt += 1;
                i += 1;
            } else {
                break;
            }
        }
        anchors.push(Anchor {
            seg,
            orient,
            q_start: q_min,
            t_start: t_min,
            n_seeds: cnt,
        });
    }

    let mut seg_anchors: HashMap<(usize, bool), Vec<Anchor>> = HashMap::new();
    for &a in &anchors {
        seg_anchors.entry((a.seg, a.orient)).or_default().push(a);
    }

    anchors.sort_by(|a, b| {
        b.n_seeds
            .cmp(&a.n_seeds)
            .then_with(|| a.q_start.cmp(&b.q_start))
            .then_with(|| a.seg.cmp(&b.seg))
            .then_with(|| a.orient.cmp(&b.orient))
    });

    let max_start_anchors = 120usize;
    let margin = (qlen / 8).clamp(48, 256);

    let mut start_cands: Vec<(usize, bool, usize)> = Vec::new();
    let mut seen_starts: HashMap<(usize, bool, usize), ()> = HashMap::new();

    for &anc in anchors.iter().take(max_start_anchors) {
        let est_t0 = anc.t_start.saturating_sub(anc.q_start);
        let bucket = est_t0 / 64;
        if seen_starts.insert((anc.seg, anc.orient, bucket), ()).is_none() {
            start_cands.push((anc.seg, anc.orient, est_t0));
        }

        // Check incoming links when the query starts before the 5' end of this oriented node.
        if anc.q_start > 0 && anc.t_start <= anc.q_start + margin {
            let needed_prefix = anc.q_start.saturating_sub(anc.t_start);
            let incoming = &graph.out_adj[orient_idx(anc.seg, !anc.orient)];
            for &inc in incoming {
                let prev_seg = inc.to;
                let prev_orient = !inc.to_orient;
                let prev_len = graph.segments[prev_seg].seq.len();
                let eff_prev = prev_len.saturating_sub(inc.overlap_bp);
                let prev_t0 = eff_prev.saturating_sub(needed_prefix);
                let pb = prev_t0 / 64;
                if seen_starts.insert((prev_seg, prev_orient, pb), ()).is_none() {
                    start_cands.push((prev_seg, prev_orient, prev_t0));
                }
            }
        }
    }

    let mut raw_verified: Vec<PathHit> = Vec::new();
    for (start_seg, start_orient, est_t0) in start_cands {
        let first_len = graph.segments[start_seg].seq.len();
        let rem_first = first_len.saturating_sub(est_t0);

        if rem_first >= qlen + margin {
            if let Some(hit) = verify_path_candidate(
                graph,
                query,
                &[(start_seg, start_orient, 0usize)],
                est_t0,
                cfg,
            ) {
                raw_verified.push(hit);
            }
            continue;
        }

        let mut stack: Vec<(Vec<(usize, bool, usize)>, usize)> =
            vec![(vec![(start_seg, start_orient, 0usize)], rem_first)];
        let mut explored = 0usize;
        const MAX_DFS_STATES: usize = 192;

        while let Some((path, acc_bp)) = stack.pop() {
            explored += 1;
            if explored > MAX_DFS_STATES {
                break;
            }
            let &(cur_seg, cur_orient, _) = path.last().unwrap();
            let outs = &graph.out_adj[orient_idx(cur_seg, cur_orient)];

            let should_eval = acc_bp >= qlen + margin
                || outs.is_empty()
                || path.len() >= cfg.max_nodes;

            if should_eval {
                if let Some(hit) = verify_path_candidate(graph, query, &path, est_t0, cfg) {
                    raw_verified.push(hit);
                }
                if acc_bp >= qlen + margin || path.len() >= cfg.max_nodes {
                    continue;
                }
            }

            if outs.is_empty() {
                continue;
            }

            let mut nexts: Vec<(usize, bool, usize, usize)> = Vec::new();
            for &edge in outs {
                let visits = path
                    .iter()
                    .filter(|&&(s, o, _)| s == edge.to && o == edge.to_orient)
                    .count();
                if visits >= 2 {
                    continue;
                }
                let next_len = graph.segments[edge.to].seq.len();
                let eff_add = next_len.saturating_sub(edge.overlap_bp);
                if eff_add == 0 {
                    continue;
                }
                let mut priority = 0usize;
                if let Some(alist) = seg_anchors.get(&(edge.to, edge.to_orient)) {
                    for a in alist {
                        let pred_q = acc_bp;
                        let anchor_q_at_seg_start = a.q_start.saturating_sub(a.t_start);
                        let diff = anchor_q_at_seg_start.abs_diff(pred_q);
                        if diff <= qlen / 3 + 128 {
                            priority = priority.max(a.n_seeds + 10);
                        }
                    }
                }
                if priority == 0 && (next_len <= 3 * k || outs.len() <= 2) {
                    priority = 1;
                }
                if priority > 0 {
                    nexts.push((edge.to, edge.to_orient, edge.overlap_bp, priority));
                }
            }

            nexts.sort_by_key(|&(_, _, _, prio)| prio);
            for (to, to_o, ovl, _) in nexts {
                let next_len = graph.segments[to].seq.len();
                let eff_add = next_len.saturating_sub(ovl);
                let mut next_path = path.clone();
                next_path.push((to, to_o, ovl));
                stack.push((next_path, acc_bp + eff_add));
            }
        }
    }

    let mut best_by_key: HashMap<(String, usize, usize, usize), PathHit> = HashMap::new();
    for hit in raw_verified {
        let key = (
            hit.path_str.clone(),
            hit.query_start / 16,
            hit.query_end / 16,
            hit.node_start / 32,
        );
        match best_by_key.get_mut(&key) {
            Some(existing) => {
                if hit.score > existing.score
                    || (hit.score == existing.score && hit.identity_pct > existing.identity_pct)
                {
                    *existing = hit;
                }
            }
            None => {
                best_by_key.insert(key, hit);
            }
        }
    }

    let mut hits: Vec<PathHit> = best_by_key.into_values().collect();
    hits.sort_by(|a, b| {
        b.score
            .cmp(&a.score)
            .then_with(|| b.identity_pct.total_cmp(&a.identity_pct))
            .then_with(|| b.query_cov_pct.total_cmp(&a.query_cov_pct))
            .then_with(|| a.path_str.cmp(&b.path_str))
            .then_with(|| a.node_start.cmp(&b.node_start))
    });
    hits.truncate(cfg.max_paths);
    hits
}

/// Concatenates only the aligned window of the oriented path sequence (accounting for GFA overlaps)
/// and verifies the query alignment with banded Smith-Waterman + exact node-span trimming.
fn verify_path_candidate(
    graph: &GfaGraph,
    query: &QuerySeq,
    path: &[(usize, bool, usize)],
    est_t0: usize,
    cfg: &QueryConfig,
) -> Option<PathHit> {
    if path.is_empty() {
        return None;
    }
    let qlen = query.seq.len();
    let pad = (qlen / 8).clamp(48, 200);
    let max_target_len = qlen + 2 * pad + 64;

    let (first_seg, first_orient, _) = path[0];
    let first_len = graph.segments[first_seg].seq.len();
    let slice_start = est_t0.saturating_sub(pad);
    if slice_start >= first_len {
        return None;
    }

    let mut target = Vec::with_capacity(max_target_len);
    struct NodeSpan {
        seg: usize,
        orient: bool,
        t_start: usize,
        t_end: usize,
        node_base_offset: usize,
    }
    let mut spans: Vec<NodeSpan> = Vec::with_capacity(path.len());

    let first_slice = graph.oriented_slice(first_seg, first_orient, slice_start, max_target_len);
    target.extend_from_slice(&first_slice);
    spans.push(NodeSpan {
        seg: first_seg,
        orient: first_orient,
        t_start: 0,
        t_end: target.len(),
        node_base_offset: slice_start,
    });

    for &(seg, orient, ovl) in &path[1..] {
        if target.len() >= max_target_len {
            break;
        }
        let seg_len = graph.segments[seg].seq.len();
        let skip = ovl.min(seg_len);
        let need = max_target_len - target.len();
        let slice = graph.oriented_slice(seg, orient, skip, need);
        let t_s = target.len();
        target.extend_from_slice(&slice);
        spans.push(NodeSpan {
            seg,
            orient,
            t_start: t_s,
            t_end: target.len(),
            node_base_offset: skip,
        });
    }

    if target.is_empty() {
        return None;
    }

    let center_offset = est_t0.saturating_sub(slice_start) as isize;
    let band = (qlen / 8).clamp(48, 192) as isize;
    let aln = banded_sw(&query.seq, &target, center_offset, band)?;

    let aligned_q = aln.q_end.saturating_sub(aln.q_start);
    if aln.aln_cols == 0 || aligned_q == 0 {
        return None;
    }
    let query_cov_pct = 100.0 * (aligned_q as f64) / (qlen as f64);
    let identity_pct = 100.0 * (aln.matches as f64) / (aln.aln_cols as f64);

    if query_cov_pct + 1e-9 < cfg.min_coverage || identity_pct + 1e-9 < cfg.min_identity {
        return None;
    }

    let mut trimmed_path = Vec::new();
    let mut first_node_start = 1usize;
    let mut last_node_end = 1usize;
    let mut first_set = false;

    for sp in &spans {
        if sp.t_end <= aln.t_start || sp.t_start >= aln.t_end {
            continue;
        }
        if !first_set {
            let local_start = aln.t_start.saturating_sub(sp.t_start);
            first_node_start = sp.node_base_offset + local_start + 1;
            first_set = true;
        }
        let overlap_end = aln.t_end.min(sp.t_end);
        let local_end = overlap_end.saturating_sub(sp.t_start);
        last_node_end = sp.node_base_offset + local_end;
        trimmed_path.push((sp.seg, sp.orient));
    }
    if trimmed_path.is_empty() {
        return None;
    }

    let path_str = trimmed_path
        .iter()
        .map(|&(s, o)| format!("{}{}", graph.segments[s].id, if o { '+' } else { '-' }))
        .collect::<Vec<_>>()
        .join(", ");

    Some(PathHit {
        query_id: query.id.clone(),
        query_len: qlen,
        query_start: aln.q_start + 1,
        query_end: aln.q_end,
        path: trimmed_path,
        path_str,
        node_start: first_node_start,
        node_end: last_node_end,
        aligned_bp: aln.aln_cols,
        matches: aln.matches,
        mismatches: aln.mismatches,
        gaps: aln.gaps,
        query_cov_pct,
        identity_pct,
        score: aln.score,
    })
}

struct SwAlignment {
    score: i32,
    q_start: usize,
    q_end: usize,
    t_start: usize,
    t_end: usize,
    matches: usize,
    mismatches: usize,
    gaps: usize,
    aln_cols: usize,
}

/// Banded Smith-Waterman local alignment around diagonal `j = i + center_offset` with half-band `band`.
fn banded_sw(query: &[u8], target: &[u8], center_offset: isize, band: isize) -> Option<SwAlignment> {
    const MATCH: i32 = 2;
    const MISMATCH: i32 = -4;
    const GAP: i32 = -5;

    let qlen = query.len();
    let tlen = target.len();
    if qlen == 0 || tlen == 0 {
        return None;
    }

    let width = (2 * band + 1) as usize;
    let mut prev_row = vec![0i32; width];
    let mut curr_row = vec![0i32; width];
    let mut trace = vec![0u8; qlen * width];

    let mut best_score = 0i32;
    let mut best_i = 0usize;
    let mut best_j = 0usize;

    for i in 1..=qlen {
        let qb = query[i - 1].to_ascii_uppercase();
        let j_center = (i as isize) + center_offset;
        let j_min = j_center - band;
        let row_off = (i - 1) * width;

        for k in 0..width {
            curr_row[k] = 0;
            let j_signed = j_min + (k as isize);
            if j_signed < 1 || (j_signed as usize) > tlen {
                continue;
            }
            let j = j_signed as usize;
            let tb = target[j - 1].to_ascii_uppercase();
            let sub = if qb == tb && qb != b'N' {
                MATCH
            } else {
                MISMATCH
            };

            let diag_score = prev_row[k] + sub;
            let up_score = if k + 1 < width {
                prev_row[k + 1] + GAP
            } else {
                i32::MIN / 2
            };
            let left_score = if k > 0 {
                curr_row[k - 1] + GAP
            } else {
                i32::MIN / 2
            };

            let mut sc = 0i32;
            let mut dir = 0u8;
            if diag_score > sc {
                sc = diag_score;
                dir = 1;
            }
            if up_score > sc {
                sc = up_score;
                dir = 2;
            }
            if left_score > sc {
                sc = left_score;
                dir = 3;
            }
            curr_row[k] = sc;
            trace[row_off + k] = dir;

            if sc > best_score {
                best_score = sc;
                best_i = i;
                best_j = j;
            }
        }
        std::mem::swap(&mut prev_row, &mut curr_row);
    }

    if best_score <= 0 {
        return None;
    }

    let mut i = best_i;
    let mut j = best_j;
    let mut matches = 0usize;
    let mut mismatches = 0usize;
    let mut gaps = 0usize;

    while i > 0 && j > 0 {
        let j_min = (i as isize) + center_offset - band;
        let k_signed = (j as isize) - j_min;
        if k_signed < 0 || (k_signed as usize) >= width {
            break;
        }
        let dir = trace[(i - 1) * width + (k_signed as usize)];
        match dir {
            1 => {
                let qb = query[i - 1].to_ascii_uppercase();
                let tb = target[j - 1].to_ascii_uppercase();
                if qb == tb && qb != b'N' {
                    matches += 1;
                } else {
                    mismatches += 1;
                }
                i -= 1;
                j -= 1;
            }
            2 => {
                gaps += 1;
                i -= 1;
            }
            3 => {
                gaps += 1;
                j -= 1;
            }
            _ => break,
        }
    }

    let aln_cols = matches + mismatches + gaps;
    Some(SwAlignment {
        score: best_score,
        q_start: i,
        q_end: best_i,
        t_start: j,
        t_end: best_j,
        matches,
        mismatches,
        gaps,
        aln_cols,
    })
}

/// Writes `querypaths` hits in Bandage-compatible TSV format.
pub fn write_hits_tsv(hits: &[PathHit], out: Option<&Path>) -> io::Result<()> {
    let mut buf = String::new();
    buf.push_str(
        "Query\tPath\tQuery_len\tQuery_start\tQuery_end\tNode_start\tNode_end\tAligned_bp\tMatches\tMismatches\tGaps\tQuery_cov_pct\tIdentity_pct\tScore\n",
    );
    for h in hits {
        buf.push_str(&format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.2}\t{:.2}\t{}\n",
            h.query_id,
            h.path_str,
            h.query_len,
            h.query_start,
            h.query_end,
            h.node_start,
            h.node_end,
            h.aligned_bp,
            h.matches,
            h.mismatches,
            h.gaps,
            h.query_cov_pct,
            h.identity_pct,
            h.score
        ));
    }
    if let Some(p) = out {
        let mut w = BufWriter::new(File::create(p)?);
        w.write_all(buf.as_bytes())?;
        w.flush()
    } else {
        let stdout = io::stdout();
        let mut handle = stdout.lock();
        handle.write_all(buf.as_bytes())?;
        handle.flush()
    }
}

/// Formats `querypaths` hits as JSON.
pub fn format_hits_json(hits: &[PathHit]) -> String {
    let mut s = String::new();
    s.push_str("{\n");
    s.push_str(&format!("  \"hit_count\": {},\n", hits.len()));
    s.push_str("  \"hits\": [\n");
    for (i, h) in hits.iter().enumerate() {
        let comma = if i + 1 < hits.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"query\": {}, \"path\": {}, \"n_nodes\": {}, \"query_len\": {}, \"query_start\": {}, \"query_end\": {}, \"node_start\": {}, \"node_end\": {}, \"aligned_bp\": {}, \"matches\": {}, \"mismatches\": {}, \"gaps\": {}, \"query_cov_pct\": {:.2}, \"identity_pct\": {:.2}, \"score\": {}}}{}\n",
            json_escape(&h.query_id),
            json_escape(&h.path_str),
            h.path.len(),
            h.query_len,
            h.query_start,
            h.query_end,
            h.node_start,
            h.node_end,
            h.aligned_bp,
            h.matches,
            h.mismatches,
            h.gaps,
            h.query_cov_pct,
            h.identity_pct,
            h.score,
            comma
        ));
    }
    s.push_str("  ]\n");
    s.push_str("}\n");
    s
}
