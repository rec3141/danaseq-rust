//! H14 assembly-graph neighborhood extractor, topology analyzer, and mixed-bin detangler.

use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet, VecDeque};
use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::path::Path;

use crate::gfa::{canonical_link_key, GfaGraph, Orient, OrientedSeg};
use crate::zlib::open_maybe_gz;

/// Configuration for assembly-graph bin neighborhood extraction and detangling.
#[derive(Debug, Clone)]
pub struct DetangleConfig {
    /// External neighborhood radius in graph hops around each bin (default 1).
    pub hops: usize,
    /// Minimum GFA link `RC:i:` required to traverse an annotated link (unannotated links pass).
    pub min_link_rc: u64,
    /// Depth ratio threshold for splitting depth-separated sub-clusters within a component.
    pub depth_split_ratio: f64,
    /// Undirected degree above which a shared repeat hub is excluded from merging contigs.
    pub max_hub_degree: usize,
    /// Minimum component length (bp) to qualify as a distinct major sub-bin.
    pub min_component_bp: usize,
    /// Write per-bin induced + k-hop neighborhood GFAs into `<out_dir>/subgraphs/`.
    pub write_subgraphs: bool,
}

impl Default for DetangleConfig {
    fn default() -> Self {
        Self {
            hops: 1,
            min_link_rc: 1,
            depth_split_ratio: 2.5,
            max_hub_degree: 8,
            min_component_bp: 1000,
            write_subgraphs: false,
        }
    }
}

/// Assignment of a single contig after detangling.
#[derive(Debug, Clone)]
pub struct DetangledAssignment {
    pub contig: String,
    pub original_bin: String,
    pub detangled_bin: String,
    pub component_id: usize,
    pub length_bp: usize,
    pub depth: f64,
}

/// Machine-readable graph topology and detangling report for one input bin.
#[derive(Debug, Clone)]
pub struct BinTopologyReport {
    pub bin: String,
    pub n_contigs: usize,
    pub n_segments: usize,
    pub total_bp: usize,
    pub n_components: usize,
    pub n_sub_bins: usize,
    pub n_bubbles: usize,
    pub n_dead_ends: usize,
    pub n_internal_links: usize,
    pub n_external_links: usize,
    pub n_external_neighbors: usize,
    pub depth_median: f64,
    pub depth_cv: f64,
    pub comp_depth_ratio: f64,
    pub topology_class: String,
    pub external_bins: Vec<String>,
    /// Segment IDs in the induced bin subgraph and its k-hop neighborhood (for subgraph export).
    pub neighborhood_segs: BTreeSet<usize>,
}

/// Overall detangling run result.
#[derive(Debug, Clone)]
pub struct DetangleResult {
    pub reports: Vec<BinTopologyReport>,
    pub assignments: Vec<DetangledAssignment>,
}

/// Loads a bin membership table (`contig\tbin` or `bin\tcontig`, with or without header).
///
/// Auto-detects column orientation by matching column 0 vs column 1 against `graph` segment and
/// path names. Returns `BTreeMap<bin_id, Vec<contig_name>>`.
pub fn load_bins_tsv<P: AsRef<Path>>(
    path: P,
    graph: &GfaGraph,
) -> io::Result<BTreeMap<String, Vec<String>>> {
    let reader = BufReader::with_capacity(131_072, open_maybe_gz(path)?);
    let mut rows: Vec<(String, String)> = Vec::new();
    let mut col0_hits = 0usize;
    let mut col1_hits = 0usize;

    for (idx, line_res) in reader.lines().enumerate() {
        let line = line_res?;
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        if cols.len() < 2 {
            continue;
        }
        let c0 = cols[0].trim();
        let c1 = cols[1].trim();
        if idx == 0 {
            let l0 = c0.to_ascii_lowercase();
            let l1 = c1.to_ascii_lowercase();
            if matches!(
                l0.as_str(),
                "contig" | "contig_id" | "seq" | "segment" | "bin" | "bin_id" | "mag"
            ) || matches!(
                l1.as_str(),
                "contig" | "contig_id" | "seq" | "segment" | "bin" | "bin_id" | "mag"
            ) {
                continue;
            }
        }
        if graph.seg_by_name.contains_key(c0) || graph.path_by_name.contains_key(c0) {
            col0_hits += 1;
        }
        if graph.seg_by_name.contains_key(c1) || graph.path_by_name.contains_key(c1) {
            col1_hits += 1;
        }
        rows.push((c0.to_string(), c1.to_string()));
    }

    let swap_cols = col1_hits > col0_hits;
    let mut bins: BTreeMap<String, Vec<String>> = BTreeMap::new();
    for (a, b) in rows {
        let (contig, bin) = if swap_cols { (b, a) } else { (a, b) };
        bins.entry(bin).or_default().push(contig);
    }
    for members in bins.values_mut() {
        members.sort();
        members.dedup();
    }
    Ok(bins)
}

fn link_passes_rc(gfa_rc: Option<u64>, min_rc: u64) -> bool {
    match gfa_rc {
        Some(v) => v >= min_rc,
        None => true,
    }
}

fn weighted_median(items: &[(f64, usize)]) -> f64 {
    let mut valid: Vec<(f64, usize)> = items
        .iter()
        .copied()
        .filter(|(d, _)| d.is_finite() && *d > 0.0)
        .collect();
    if valid.is_empty() {
        return 0.0;
    }
    valid.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
    let total_w: usize = valid.iter().map(|(_, w)| (*w).max(1)).sum();
    let half = total_w.div_ceil(2);
    let mut acc = 0usize;
    for (d, w) in valid {
        acc += w.max(1);
        if acc >= half {
            return d;
        }
    }
    0.0
}

fn weighted_cv(items: &[(f64, usize)]) -> f64 {
    let mut wsum = 0.0;
    let mut vsum = 0.0;
    for &(d, w) in items {
        if d.is_finite() && d > 0.0 {
            let wf = w.max(1) as f64;
            wsum += wf;
            vsum += d * wf;
        }
    }
    if wsum <= 0.0 {
        return 0.0;
    }
    let mean = vsum / wsum;
    if mean <= 0.0 {
        return 0.0;
    }
    let mut var_sum = 0.0;
    for &(d, w) in items {
        if d.is_finite() && d > 0.0 {
            let wf = w.max(1) as f64;
            let diff = d - mean;
            var_sum += wf * diff * diff;
        }
    }
    (var_sum / wsum).sqrt() / mean
}

/// Counts canonical bidirected bubbles `(u -> {a, b} -> v)` inside `seg_set`.
fn count_induced_bubbles(graph: &GfaGraph, seg_set: &HashSet<usize>, min_rc: u64) -> usize {
    let mut bubbles: HashSet<(OrientedSeg, OrientedSeg, OrientedSeg, OrientedSeg)> = HashSet::new();

    for &sid in seg_set {
        for orient in [Orient::Plus, Orient::Minus] {
            let u = OrientedSeg::new(sid, orient);
            let outs: Vec<OrientedSeg> = graph
                .out_edges(u)
                .iter()
                .filter(|e| {
                    seg_set.contains(&e.to.id)
                        && e.to.id != sid
                        && link_passes_rc(e.gfa_rc, min_rc)
                })
                .map(|e| e.to)
                .collect();
            if outs.len() < 2 {
                continue;
            }

            // Collect 1-hop and 2-hop sinks reachable from each branch `a` in `outs`.
            let mut branch_sinks: Vec<HashSet<OrientedSeg>> = Vec::with_capacity(outs.len());
            for &a in &outs {
                let mut sinks = HashSet::new();
                for e1 in graph.out_edges(a) {
                    if seg_set.contains(&e1.to.id)
                        && e1.to.id != sid
                        && e1.to.id != a.id
                        && link_passes_rc(e1.gfa_rc, min_rc)
                    {
                        sinks.insert(e1.to);
                        for e2 in graph.out_edges(e1.to) {
                            if seg_set.contains(&e2.to.id)
                                && e2.to.id != sid
                                && e2.to.id != a.id
                                && e2.to.id != e1.to.id
                                && link_passes_rc(e2.gfa_rc, min_rc)
                            {
                                sinks.insert(e2.to);
                            }
                        }
                    }
                }
                branch_sinks.push(sinks);
            }

            for i in 0..outs.len() {
                for j in (i + 1)..outs.len() {
                    let a = outs[i];
                    let b = outs[j];
                    if a.id == b.id {
                        continue;
                    }
                    // Find a common sink `v` distinct from `a` and `b`.
                    let mut common_v: Option<OrientedSeg> = None;
                    for &v in &branch_sinks[i] {
                        if v.id != a.id && v.id != b.id && branch_sinks[j].contains(&v) {
                            common_v = match common_v {
                                None => Some(v),
                                Some(cur) => Some(cur.min(v)),
                            };
                        }
                    }
                    if let Some(v) = common_v {
                        let (lo, hi) = if a <= b { (a, b) } else { (b, a) };
                        let fwd = (u, lo, hi, v);
                        let (rlo, rhi) = if lo.rev() <= hi.rev() {
                            (lo.rev(), hi.rev())
                        } else {
                            (hi.rev(), lo.rev())
                        };
                        let rev = (v.rev(), rlo, rhi, u.rev());
                        bubbles.insert(if fwd <= rev { fwd } else { rev });
                    }
                }
            }
        }
    }

    bubbles.len()
}

/// Runs H14 mixed-bin neighborhood extraction, topology classification, and component detangling.
pub fn detangle_bins(
    graph: &GfaGraph,
    bins: &BTreeMap<String, Vec<String>>,
    seg_depths: &[Option<f64>],
    raw_contig_depths: &HashMap<String, f64>,
    cfg: &DetangleConfig,
) -> DetangleResult {
    // Build undirected adjacency and segment-to-bin lookup for hub filtering and external bin mapping.
    let n_segs = graph.segments.len();
    let mut undir_adj: Vec<Vec<(usize, Option<u64>)>> = vec![Vec::new(); n_segs];
    let mut seg_degree = vec![0usize; n_segs];

    for u_idx in 0..graph.out_adj.len() {
        let u = OrientedSeg::from_node_idx(u_idx);
        for e in &graph.out_adj[u_idx] {
            if (u, e.to) <= (e.to.rev(), u.rev()) {
                let a = u.id;
                let b = e.to.id;
                if a != b {
                    undir_adj[a].push((b, e.gfa_rc));
                    undir_adj[b].push((a, e.gfa_rc));
                }
            }
        }
    }
    for sid in 0..n_segs {
        undir_adj[sid].sort_by_key(|&(nb, _)| nb);
        undir_adj[sid].dedup_by(|a, b| {
            if a.0 == b.0 {
                b.1 = match (a.1, b.1) {
                    (Some(x), Some(y)) => Some(x.max(y)),
                    (Some(x), None) => Some(x),
                    (None, Some(y)) => Some(y),
                    (None, None) => None,
                };
                true
            } else {
                false
            }
        });
        seg_degree[sid] = undir_adj[sid].len();
    }

    // Map each segment to the set of bins that include it.
    let mut seg_to_bins: Vec<BTreeSet<String>> = vec![BTreeSet::new(); n_segs];
    for (bin_name, contigs) in bins {
        for c in contigs {
            for sid in graph.resolve_name_to_segments(c) {
                seg_to_bins[sid].insert(bin_name.clone());
            }
        }
    }

    let get_contig_len_depth = |cname: &str, segs: &[usize]| -> (usize, f64) {
        let len = if let Some(&sid) = graph.seg_by_name.get(cname) {
            graph.segments[sid].len
        } else if let Some(&pid) = graph.path_by_name.get(cname) {
            graph.paths[pid].total_len
        } else {
            segs.iter().map(|&sid| graph.segments[sid].len).sum()
        };

        let depth = if let Some(&d) = raw_contig_depths.get(cname) {
            d
        } else if !segs.is_empty() {
            let mut wsum = 0.0;
            let mut lsum = 0.0;
            for &sid in segs {
                let d = seg_depths
                    .get(sid)
                    .and_then(|x| *x)
                    .unwrap_or_else(|| graph.segments[sid].gfa_depth());
                let l = graph.segments[sid].len.max(1) as f64;
                if d > 0.0 {
                    wsum += d * l;
                    lsum += l;
                }
            }
            if lsum > 0.0 {
                wsum / lsum
            } else {
                0.0
            }
        } else {
            0.0
        };
        (len, depth)
    };

    let mut reports: Vec<BinTopologyReport> = Vec::with_capacity(bins.len());
    let mut assignments: Vec<DetangledAssignment> = Vec::new();

    for (bin_name, contigs) in bins {
        let k = contigs.len();
        let mut contig_segs: Vec<Vec<usize>> = Vec::with_capacity(k);
        let mut contig_lens: Vec<usize> = Vec::with_capacity(k);
        let mut contig_depths: Vec<f64> = Vec::with_capacity(k);
        let mut bin_seg_set: HashSet<usize> = HashSet::new();
        let mut seg_to_local_contigs: HashMap<usize, Vec<usize>> = HashMap::new();

        for (ci, cname) in contigs.iter().enumerate() {
            let segs = graph.resolve_name_to_segments(cname);
            let (clen, cdep) = get_contig_len_depth(cname, &segs);
            for &sid in &segs {
                bin_seg_set.insert(sid);
                seg_to_local_contigs.entry(sid).or_default().push(ci);
            }
            contig_segs.push(segs);
            contig_lens.push(clen);
            contig_depths.push(cdep);
        }

        // Count internal links, external links, dead ends, and k-hop neighborhood.
        let mut internal_links: HashSet<(OrientedSeg, OrientedSeg)> = HashSet::new();
        let mut external_links: HashSet<(OrientedSeg, OrientedSeg)> = HashSet::new();
        let mut n_dead_ends = 0usize;
        let mut has_self_loop = false;

        for &sid in &bin_seg_set {
            for orient in [Orient::Plus, Orient::Minus] {
                let u = OrientedSeg::new(sid, orient);
                let mut internal_out = 0usize;
                for e in graph.out_edges(u) {
                    if !link_passes_rc(e.gfa_rc, cfg.min_link_rc) {
                        continue;
                    }
                    let key = canonical_link_key(u, e.to);
                    if bin_seg_set.contains(&e.to.id) {
                        internal_links.insert(key);
                        internal_out += 1;
                        if e.to == u {
                            has_self_loop = true;
                        }
                    } else {
                        external_links.insert(key);
                    }
                }
                if internal_out == 0 {
                    n_dead_ends += 1;
                }
            }
        }

        // BFS k-hop external neighborhood around `bin_seg_set`.
        let mut neighborhood: BTreeSet<usize> = bin_seg_set.iter().copied().collect();
        let mut external_neighbors: HashSet<usize> = HashSet::new();
        let mut external_bins_set: BTreeSet<String> = BTreeSet::new();
        if cfg.hops > 0 {
            let mut queue: VecDeque<(usize, usize)> =
                bin_seg_set.iter().map(|&s| (s, 0usize)).collect();
            let mut visited: HashSet<usize> = bin_seg_set.clone();
            while let Some((cur, dist)) = queue.pop_front() {
                if dist >= cfg.hops {
                    continue;
                }
                for &(nb, rc) in &undir_adj[cur] {
                    if !link_passes_rc(rc, cfg.min_link_rc) {
                        continue;
                    }
                    if visited.insert(nb) {
                        neighborhood.insert(nb);
                        if !bin_seg_set.contains(&nb) {
                            external_neighbors.insert(nb);
                            for b in &seg_to_bins[nb] {
                                if b != bin_name {
                                    external_bins_set.insert(b.clone());
                                }
                            }
                        }
                        queue.push_back((nb, dist + 1));
                    }
                }
            }
        }

        let n_bubbles = count_induced_bubbles(graph, &bin_seg_set, cfg.min_link_rc);

        // Build contig-level adjacency graph inside the bin, ignoring ultra-high-degree hubs.
        let mut contig_adj: Vec<Vec<usize>> = vec![Vec::new(); k];
        for (&sid, local_cs) in &seg_to_local_contigs {
            let is_hub = seg_degree[sid] > cfg.max_hub_degree && seg_to_bins[sid].len() >= 3;
            if !is_hub && local_cs.len() >= 2 {
                for i in 0..local_cs.len() {
                    for j in (i + 1)..local_cs.len() {
                        contig_adj[local_cs[i]].push(local_cs[j]);
                        contig_adj[local_cs[j]].push(local_cs[i]);
                    }
                }
            }
            if is_hub {
                continue;
            }
            for &(nb, rc) in &undir_adj[sid] {
                if !link_passes_rc(rc, cfg.min_link_rc) {
                    continue;
                }
                if let Some(nb_cs) = seg_to_local_contigs.get(&nb) {
                    let nb_hub = seg_degree[nb] > cfg.max_hub_degree && seg_to_bins[nb].len() >= 3;
                    if nb_hub {
                        continue;
                    }
                    for &c1 in local_cs {
                        for &c2 in nb_cs {
                            if c1 != c2 {
                                contig_adj[c1].push(c2);
                                contig_adj[c2].push(c1);
                            }
                        }
                    }
                }
            }
        }
        for adj in &mut contig_adj {
            adj.sort_unstable();
            adj.dedup();
        }

        // Step A: Connected components on the bin's induced contig graph.
        let mut comp_of = vec![usize::MAX; k];
        let mut raw_components: Vec<Vec<usize>> = Vec::new();
        for start in 0..k {
            if comp_of[start] != usize::MAX {
                continue;
            }
            let cid = raw_components.len();
            let mut members = Vec::new();
            let mut q = VecDeque::new();
            comp_of[start] = cid;
            q.push_back(start);
            while let Some(u) = q.pop_front() {
                members.push(u);
                for &v in &contig_adj[u] {
                    if comp_of[v] == usize::MAX {
                        comp_of[v] = cid;
                        q.push_back(v);
                    }
                }
            }
            raw_components.push(members);
        }
        let n_components = raw_components.len();

        // Step B: Depth-separated sub-cluster splitting within connected components.
        let mut sub_bins: Vec<Vec<usize>> = Vec::new();
        for comp in &raw_components {
            if comp.len() < 2 {
                sub_bins.push(comp.clone());
                continue;
            }
            let mut sub_visited: HashSet<usize> = HashSet::new();
            let mut parts: Vec<Vec<usize>> = Vec::new();
            let comp_set: HashSet<usize> = comp.iter().copied().collect();

            for &start in comp {
                if !sub_visited.insert(start) {
                    continue;
                }
                let mut part = Vec::new();
                let mut q = VecDeque::new();
                q.push_back(start);
                while let Some(u) = q.pop_front() {
                    part.push(u);
                    let du = contig_depths[u];
                    for &v in &contig_adj[u] {
                        if !comp_set.contains(&v) || sub_visited.contains(&v) {
                            continue;
                        }
                        let dv = contig_depths[v];
                        let depth_compatible = if du > 0.0 && dv > 0.0 {
                            (du.max(dv) / du.min(dv)) < cfg.depth_split_ratio
                        } else {
                            true
                        };
                        if depth_compatible {
                            sub_visited.insert(v);
                            q.push_back(v);
                        }
                    }
                }
                parts.push(part);
            }

            if parts.len() >= 2 {
                // Accept depth split only when resulting major parts truly diverge in median depth.
                let part_medians: Vec<f64> = parts
                    .iter()
                    .map(|p| {
                        let pairs: Vec<(f64, usize)> =
                            p.iter().map(|&c| (contig_depths[c], contig_lens[c])).collect();
                        weighted_median(&pairs)
                    })
                    .filter(|&d| d > 0.0)
                    .collect();
                let split_valid = if part_medians.len() >= 2 {
                    let lo = part_medians.iter().copied().fold(f64::INFINITY, f64::min);
                    let hi = part_medians.iter().copied().fold(0.0f64, f64::max);
                    lo > 0.0 && (hi / lo) >= cfg.depth_split_ratio
                } else {
                    false
                };
                if split_valid {
                    sub_bins.extend(parts);
                } else {
                    sub_bins.push(comp.clone());
                }
            } else {
                sub_bins.push(comp.clone());
            }
        }

        // Sort sub-bins deterministically by descending total bp.
        sub_bins.sort_by(|a, b| {
            let bp_a: usize = a.iter().map(|&c| contig_lens[c]).sum();
            let bp_b: usize = b.iter().map(|&c| contig_lens[c]).sum();
            bp_b.cmp(&bp_a).then_with(|| a.first().cmp(&b.first()))
        });

        let total_bp: usize = contig_lens.iter().sum();
        let depth_pairs: Vec<(f64, usize)> = contig_depths
            .iter()
            .copied()
            .zip(contig_lens.iter().copied())
            .collect();
        let depth_median = weighted_median(&depth_pairs);
        let depth_cv = weighted_cv(&depth_pairs);

        // Compute depth spread across major sub-bins (`>= min_component_bp`).
        let major_depths: Vec<f64> = sub_bins
            .iter()
            .filter_map(|sb| {
                let bp: usize = sb.iter().map(|&c| contig_lens[c]).sum();
                if bp < cfg.min_component_bp {
                    return None;
                }
                let pairs: Vec<(f64, usize)> =
                    sb.iter().map(|&c| (contig_depths[c], contig_lens[c])).collect();
                let md = weighted_median(&pairs);
                if md > 0.0 {
                    Some(md)
                } else {
                    None
                }
            })
            .collect();
        let comp_depth_ratio = if major_depths.len() >= 2 {
            let lo = major_depths.iter().copied().fold(f64::INFINITY, f64::min);
            let hi = major_depths.iter().copied().fold(0.0f64, f64::max);
            if lo > 0.0 {
                hi / lo
            } else {
                1.0
            }
        } else {
            1.0
        };

        let topology_class = if k == 1 && has_self_loop && n_dead_ends == 0 {
            "circular_complete"
        } else if n_bubbles > 0 {
            "strain_bubble_tangle"
        } else if sub_bins.len() <= 1 {
            "single_component"
        } else if comp_depth_ratio >= cfg.depth_split_ratio {
            "multi_component_depth_divergent"
        } else {
            "multi_component_uniform_depth"
        };

        let n_sub_bins = sub_bins.len();
        for (sb_idx, sb) in sub_bins.iter().enumerate() {
            let detangled_name = if n_sub_bins <= 1 {
                bin_name.clone()
            } else {
                format!("{bin_name}__sub{}", sb_idx + 1)
            };
            for &ci in sb {
                assignments.push(DetangledAssignment {
                    contig: contigs[ci].clone(),
                    original_bin: bin_name.clone(),
                    detangled_bin: detangled_name.clone(),
                    component_id: sb_idx + 1,
                    length_bp: contig_lens[ci],
                    depth: contig_depths[ci],
                });
            }
        }

        reports.push(BinTopologyReport {
            bin: bin_name.clone(),
            n_contigs: k,
            n_segments: bin_seg_set.len(),
            total_bp,
            n_components,
            n_sub_bins,
            n_bubbles,
            n_dead_ends,
            n_internal_links: internal_links.len(),
            n_external_links: external_links.len(),
            n_external_neighbors: external_neighbors.len(),
            depth_median,
            depth_cv,
            comp_depth_ratio,
            topology_class: topology_class.to_string(),
            external_bins: external_bins_set.into_iter().collect(),
            neighborhood_segs: neighborhood,
        });
    }

    DetangleResult {
        reports,
        assignments,
    }
}

/// Encodes a bin name into a collision-free, filesystem-safe filename stem using
/// reversible percent-encoding for bytes outside `[A-Za-z0-9_-]` (and leading `.`).
pub fn encode_subgraph_stem(bin: &str) -> String {
    if bin.is_empty() {
        return "%empty".to_string();
    }
    let mut out = String::with_capacity(bin.len());
    for (i, &b) in bin.as_bytes().iter().enumerate() {
        if b.is_ascii_alphanumeric() || b == b'_' || b == b'-' || (b == b'.' && i > 0) {
            out.push(b as char);
        } else {
            out.push_str(&format!("%{:02X}", b));
        }
    }
    out
}

/// Writes `detangled_bins.tsv`, `detangle_report.tsv`, and optional neighborhood subgraphs.
pub fn write_detangle_outputs<P: AsRef<Path>>(
    out_dir: P,
    graph: &GfaGraph,
    result: &DetangleResult,
    cfg: &DetangleConfig,
) -> io::Result<()> {
    fs::create_dir_all(&out_dir)?;
    let bins_path = out_dir.as_ref().join("detangled_bins.tsv");
    let report_path = out_dir.as_ref().join("detangle_report.tsv");

    let mut bf = BufWriter::with_capacity(65_536, File::create(bins_path)?);
    writeln!(
        bf,
        "contig\toriginal_bin\tdetangled_bin\tcomponent_id\tlength_bp\tdepth"
    )?;
    for a in &result.assignments {
        writeln!(
            bf,
            "{}\t{}\t{}\t{}\t{}\t{:.2}",
            a.contig, a.original_bin, a.detangled_bin, a.component_id, a.length_bp, a.depth
        )?;
    }
    bf.flush()?;

    let mut rf = BufWriter::with_capacity(65_536, File::create(report_path)?);
    writeln!(
        rf,
        "bin\tn_contigs\tn_segments\ttotal_bp\tn_components\tn_sub_bins\tn_bubbles\tn_dead_ends\tn_internal_links\tn_external_links\tn_external_neighbors\tdepth_median\tdepth_cv\tcomp_depth_ratio\ttopology_class\texternal_bins"
    )?;
    for r in &result.reports {
        let ext_str = if r.external_bins.is_empty() {
            "none".to_string()
        } else {
            r.external_bins.join(",")
        };
        writeln!(
            rf,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.2}\t{:.3}\t{:.3}\t{}\t{}",
            r.bin,
            r.n_contigs,
            r.n_segments,
            r.total_bp,
            r.n_components,
            r.n_sub_bins,
            r.n_bubbles,
            r.n_dead_ends,
            r.n_internal_links,
            r.n_external_links,
            r.n_external_neighbors,
            r.depth_median,
            r.depth_cv,
            r.comp_depth_ratio,
            r.topology_class,
            ext_str
        )?;
    }
    rf.flush()?;

    if cfg.write_subgraphs {
        let sg_dir = out_dir.as_ref().join("subgraphs");
        let mut planned: Vec<(String, &BinTopologyReport)> =
            Vec::with_capacity(result.reports.len());
        let mut seen_files: HashSet<String> = HashSet::with_capacity(result.reports.len());
        for r in &result.reports {
            let fname = format!("{}.gfa", encode_subgraph_stem(&r.bin));
            if !seen_files.insert(fname.clone()) {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!(
                        "subgraph filename collision for bin '{}' (-> '{}')",
                        r.bin, fname
                    ),
                ));
            }
            planned.push((fname, r));
        }
        fs::create_dir_all(&sg_dir)?;
        for (fname, r) in planned {
            let sg_path = sg_dir.join(fname);
            let mut w = BufWriter::with_capacity(65_536, File::create(sg_path)?);
            writeln!(w, "H\tVN:Z:1.0")?;
            for &sid in &r.neighborhood_segs {
                let seg = &graph.segments[sid];
                let seq_disp = if seg.seq.is_empty() {
                    "*".to_string()
                } else {
                    String::from_utf8_lossy(&seg.seq).into_owned()
                };
                write!(w, "S\t{}\t{}\tLN:i:{}", seg.name, seq_disp, seg.len)?;
                if let Some(d) = seg.dp {
                    write!(w, "\tdp:f:{:.2}", d)?;
                }
                writeln!(w)?;
            }
            for &sid in &r.neighborhood_segs {
                for &link_idx in &graph.raw_links_by_from[sid] {
                    let link = &graph.raw_links[link_idx];
                    if r.neighborhood_segs.contains(&link.to.id) {
                        write!(
                            w,
                            "L\t{}\t{}\t{}\t{}\t{}",
                            graph.segments[link.from.id].name,
                            link.from.orient.as_char(),
                            graph.segments[link.to.id].name,
                            link.to.orient.as_char(),
                            link.cigar
                        )?;
                        for tag in &link.raw_tags {
                            write!(w, "\t{tag}")?;
                        }
                        writeln!(w)?;
                    }
                }
            }
            w.flush()?;
        }
    }

    Ok(())
}
