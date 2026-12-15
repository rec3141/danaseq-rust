use std::collections::{BTreeMap, HashMap, HashSet, VecDeque};
use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::path::Path;
use std::sync::{Arc, Mutex};
use std::thread;

use crate::bam::{
    AlignHeader, AlignRecord, AlignSource, BaiIndex, BamReader, ReadRecordStatus, CIGAR_D,
    CIGAR_EQ, CIGAR_H, CIGAR_I, CIGAR_M, CIGAR_N, CIGAR_P, CIGAR_S, CIGAR_X,
};
use crate::fasta::FastaContig;
use crate::pileup::{run_profile, ProfileConfig, SnvRecord};

/// Configuration for read-backed haplotype phasing and contig clustering.
#[derive(Clone, Debug)]
pub struct PhaseConfig {
    pub profile: ProfileConfig,
    /// Minimum biallelic SNVs on a contig to perform read-backed phasing.
    pub min_snvs: usize,
    /// Maximum neighbor window along a single read when adding co-occurrence edges.
    pub edge_window: usize,
    /// Minimum total reads (`cis + trans`) to retain an edge in the phasing graph.
    pub min_edge_reads: u32,
}

impl Default for PhaseConfig {
    fn default() -> Self {
        Self {
            profile: ProfileConfig::default(),
            min_snvs: 5,
            edge_window: 16,
            min_edge_reads: 1,
        }
    }
}

/// Phased allele assignment for one biallelic SNV site.
#[derive(Clone, Debug)]
pub struct PhasedSnv {
    pub contig: String,
    /// 0-based reference position.
    pub pos: usize,
    pub block_id: usize,
    pub hap_a: u8,
    pub hap_b: u8,
    /// `+1` when `hap_a == major`, `-1` when `hap_a == minor`.
    pub phase_sign: i8,
    pub vaf: f64,
    pub depth: u32,
}

/// Per-contig read-backed phasing and strain-multiplicity summary.
#[derive(Clone, Debug)]
pub struct ContigPhaseSummary {
    pub contig: String,
    pub bin: String,
    pub n_snvs: usize,
    pub phased_snvs: usize,
    pub n_blocks: usize,
    pub max_block_snvs: usize,
    pub max_block_span_bp: usize,
    pub spanning_fragments: u64,
    pub hap_a_fragments: u64,
    pub hap_b_fragments: u64,
    pub ambiguous_fragments: u64,
    pub hap_a_frac: f64,
    pub edge_consistency: f64,
    pub read_consistency: f64,
    pub discordant_edge_frac: f64,
    pub discordant_read_frac: f64,
    pub mean_vaf: f64,
    pub est_strains: String,
    pub cluster_id: usize,
}

/// Complete phasing output across all eligible contigs.
#[derive(Clone, Debug)]
pub struct PhaseResult {
    pub contigs: Vec<ContigPhaseSummary>,
    pub phased_snvs: Vec<PhasedSnv>,
}

/// Loads biallelic SNVs from a `snvs.tsv` file, rejecting duplicate `(contig, pos)` rows.
pub fn load_snvs_tsv(path: &Path, header: &AlignHeader) -> io::Result<Vec<SnvRecord>> {
    let mut reader = BufReader::with_capacity(256 * 1024, File::open(path)?);
    let mut line = String::new();
    let mut snvs = Vec::new();
    let mut seen_positions: HashSet<(usize, usize)> = HashSet::new();
    let mut first = true;

    loop {
        line.clear();
        if reader.read_line(&mut line)? == 0 {
            break;
        }
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        if first {
            first = false;
            if cols.first().copied() == Some("contig") {
                continue;
            }
        }
        if cols.len() < 9 {
            continue;
        }
        let contig = cols[0].to_string();
        let ref_id = match header.name_to_id.get(&contig) {
            Some(&id) => id,
            None => continue,
        };
        let pos_1based: usize = match cols[1].parse() {
            Ok(v) if v > 0 => v,
            _ => continue,
        };
        let pos_0 = pos_1based - 1;
        if !seen_positions.insert((ref_id, pos_0)) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "duplicate SNV position {}:{} in {}",
                    contig,
                    pos_1based,
                    path.display()
                ),
            ));
        }
        let ref_base = cols[2].as_bytes().first().copied().unwrap_or(b'N');
        let major_base = cols[3].as_bytes().first().copied().unwrap_or(b'N');
        let minor_base = cols[4].as_bytes().first().copied().unwrap_or(b'N');
        let depth: u32 = cols[5].parse().unwrap_or(0);
        let minor_count: u32 = cols[6].parse().unwrap_or(0);
        let vaf: f64 = cols[7].parse().unwrap_or(0.0);
        let pi: f64 = cols[8].parse().unwrap_or(0.0);
        if !vaf.is_finite() || !pi.is_finite() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "non-finite numeric field at {}:{} in {}",
                    contig,
                    pos_1based,
                    path.display()
                ),
            ));
        }
        snvs.push(SnvRecord {
            contig,
            ref_id,
            pos: pos_0,
            ref_base,
            major_base,
            minor_base,
            depth,
            minor_count,
            vaf,
            pi,
        });
    }

    Ok(snvs)
}

/// Extracts `(snv_idx, allele_bit)` observations from one alignment against sorted contig SNVs.
/// `allele_bit = 0` for `major_base`, `1` for `minor_base`.
fn extract_read_snv_obs(
    rec: &AlignRecord,
    ref_seq: &[u8],
    snvs: &[SnvRecord],
    min_baseq: u8,
    out: &mut Vec<(usize, u8)>,
) {
    out.clear();
    if snvs.is_empty() {
        return;
    }
    let read_start = rec.pos;
    let first_idx = snvs.partition_point(|s| s.pos < read_start);
    if first_idx >= snvs.len() {
        return;
    }

    let seq_len = rec.seq.len();
    let check_qual = rec.has_qual && rec.qual.len() == seq_len;
    let mut rpos = rec.pos;
    let mut qpos = 0usize;
    let mut sidx = first_idx;

    for &raw in &rec.cigar {
        if sidx >= snvs.len() {
            break;
        }
        let op = (raw & 0xF) as u8;
        let len = (raw >> 4) as usize;
        match op {
            CIGAR_M | CIGAR_EQ | CIGAR_X => {
                let seg_end = rpos + len;
                while sidx < snvs.len() && snvs[sidx].pos < seg_end {
                    let spos = snvs[sidx].pos;
                    if spos >= rpos {
                        let offset = spos - rpos;
                        let qi = qpos + offset;
                        if qi < seq_len && (!check_qual || rec.qual[qi] >= min_baseq) {
                            let mut base = rec.seq[qi];
                            if base == b'=' && spos < ref_seq.len() {
                                base = ref_seq[spos];
                            }
                            if base == snvs[sidx].major_base {
                                out.push((sidx, 0));
                            } else if base == snvs[sidx].minor_base {
                                out.push((sidx, 1));
                            }
                        }
                    }
                    sidx += 1;
                }
                rpos = seg_end;
                qpos += len;
            }
            CIGAR_I | CIGAR_S => {
                qpos += len;
            }
            CIGAR_D | CIGAR_N => {
                rpos += len;
                while sidx < snvs.len() && snvs[sidx].pos < rpos {
                    sidx += 1;
                }
            }
            CIGAR_H | CIGAR_P => {}
            _ => {}
        }
    }
}

/// Per-contig allele co-occurrence graph and fragment observation store.
struct ContigPhaseGraph {
    /// Edge map `(u, v)` (`u < v`) -> `(cis_count, trans_count)`.
    edges: HashMap<(usize, usize), (u32, u32)>,
    /// Multi-SNV fragment observations (`>= 2` distinct SNVs).
    fragments: Vec<Vec<(usize, u8)>>,
    /// Pending paired-end mate observations keyed by `qname_hash`.
    pending_mates: HashMap<u64, Vec<(usize, u8)>>,
}

impl ContigPhaseGraph {
    fn new() -> Self {
        Self {
            edges: HashMap::new(),
            fragments: Vec::new(),
            pending_mates: HashMap::new(),
        }
    }

    /// Registers one alignment's SNV observations, merging paired mates sharing `qname_hash`.
    fn add_alignment(
        &mut self,
        is_paired: bool,
        qname_hash: u64,
        obs: &[(usize, u8)],
        edge_window: usize,
    ) {
        if obs.is_empty() {
            return;
        }
        if is_paired {
            if let Some(mut first) = self.pending_mates.remove(&qname_hash) {
                first.extend_from_slice(obs);
                first.sort_unstable_by_key(|&(idx, _)| idx);
                // Deduplicate overlapping mate positions (keep consistent calls, drop conflicts).
                let mut merged: Vec<(usize, u8)> = Vec::with_capacity(first.len());
                let mut i = 0usize;
                while i < first.len() {
                    if i + 1 < first.len() && first[i].0 == first[i + 1].0 {
                        if first[i].1 == first[i + 1].1 {
                            merged.push(first[i]);
                        }
                        i += 2;
                    } else {
                        merged.push(first[i]);
                        i += 1;
                    }
                }
                if merged.len() >= 2 {
                    self.record_fragment(merged, edge_window);
                }
            } else {
                self.pending_mates.insert(qname_hash, obs.to_vec());
            }
        } else if obs.len() >= 2 {
            self.record_fragment(obs.to_vec(), edge_window);
        }
    }

    /// Flushes remaining single-mate paired observations that individually span `>= 2` SNVs.
    fn finish_mates(&mut self, edge_window: usize) {
        let pending = std::mem::take(&mut self.pending_mates);
        for (_hash, obs) in pending {
            if obs.len() >= 2 {
                self.record_fragment(obs, edge_window);
            }
        }
    }

    fn record_fragment(&mut self, obs: Vec<(usize, u8)>, edge_window: usize) {
        let k = obs.len();
        for i in 0..k {
            let (u, au) = obs[i];
            let j_end = (i + 1 + edge_window).min(k);
            for &(v, av) in &obs[(i + 1)..j_end] {
                if u == v {
                    continue;
                }
                let key = if u < v { (u, v) } else { (v, u) };
                let e = self.edges.entry(key).or_insert((0, 0));
                if au == av {
                    e.0 = e.0.saturating_add(1);
                } else {
                    e.1 = e.1.saturating_add(1);
                }
            }
        }
        self.fragments.push(obs);
    }
}

/// Evaluates the signed Max-Cut objective `sum(w_uv * s_u * s_v)` on a connected component.
fn signed_objective(comp_edges: &[(usize, usize, f64)], signs: &[i8]) -> f64 {
    let mut score = 0.0f64;
    for &(u, v, w) in comp_edges {
        score += w * (signs[u] as f64) * (signs[v] as f64);
    }
    score
}

/// Solves 2-way signed Max-Cut phasing on one connected component using spanning-tree + spectral
/// initialization followed by greedy 1-flip and genomic prefix-flip refinement.
fn solve_component_maxcut(
    comp_nodes: &[usize],
    adj_global: &[Vec<(usize, f64)>],
    snvs: &[SnvRecord],
) -> Vec<i8> {
    let m = comp_nodes.len();
    let mut local_id: HashMap<usize, usize> = HashMap::with_capacity(m);
    for (li, &gi) in comp_nodes.iter().enumerate() {
        local_id.insert(gi, li);
    }

    let mut local_adj: Vec<Vec<(usize, f64)>> = vec![Vec::new(); m];
    let mut comp_edges: Vec<(usize, usize, f64)> = Vec::new();
    let mut deg_abs = vec![0.0f64; m];

    for (lu, &gu) in comp_nodes.iter().enumerate() {
        for &(gv, w) in &adj_global[gu] {
            if let Some(&lv) = local_id.get(&gv) {
                local_adj[lu].push((lv, w));
                deg_abs[lu] += w.abs();
                if lu < lv {
                    comp_edges.push((lu, lv, w));
                }
            }
        }
    }

    // Init 1: Maximum-weight BFS spanning-tree sign propagation from highest-degree node.
    let seed = deg_abs
        .iter()
        .enumerate()
        .max_by(|a, b| a.1.total_cmp(b.1).then_with(|| b.0.cmp(&a.0)))
        .map(|(i, _)| i)
        .unwrap_or(0);
    let mut signs_bfs = vec![0i8; m];
    signs_bfs[seed] = 1;
    let mut q = VecDeque::new();
    q.push_back(seed);
    while let Some(u) = q.pop_front() {
        // Traverse strongest edges first (tie-breaking by neighbor index) for deterministic propagation.
        let mut nbrs = local_adj[u].clone();
        nbrs.sort_by(|a, b| {
            b.1.abs()
                .total_cmp(&a.1.abs())
                .then_with(|| a.0.cmp(&b.0))
        });
        for (v, w) in nbrs {
            if signs_bfs[v] == 0 {
                signs_bfs[v] = if w >= 0.0 { signs_bfs[u] } else { -signs_bfs[u] };
                q.push_back(v);
            }
        }
    }
    for s in &mut signs_bfs {
        if *s == 0 {
            *s = 1;
        }
    }

    // Init 2: Spectral power iteration on shifted normalized signed adjacency `I + D^-1/2 W D^-1/2`.
    let inv_sqrt_d: Vec<f64> = deg_abs
        .iter()
        .map(|&d| if d > 0.0 { 1.0 / d.sqrt() } else { 0.0 })
        .collect();
    let mut vec_x: Vec<f64> = (0..m)
        .map(|i| {
            let v = signs_bfs[i] as f64;
            v + 0.05 * (((i * 7 + 3) % 11) as f64 - 5.0) / 5.0
        })
        .collect();
    let mut vec_y = vec![0.0f64; m];
    for _ in 0..30 {
        let mut norm_sq = 0.0f64;
        for u in 0..m {
            let mut acc = vec_x[u];
            let su = inv_sqrt_d[u];
            for &(v, w) in &local_adj[u] {
                acc += w * su * inv_sqrt_d[v] * vec_x[v];
            }
            vec_y[u] = acc;
            norm_sq += acc * acc;
        }
        let norm = norm_sq.sqrt();
        if norm <= 1e-12 {
            break;
        }
        for u in 0..m {
            vec_x[u] = vec_y[u] / norm;
        }
    }
    let signs_spec: Vec<i8> = vec_x
        .iter()
        .map(|&x| if x >= 0.0 { 1 } else { -1 })
        .collect();

    let mut signs = if signed_objective(&comp_edges, &signs_spec)
        > signed_objective(&comp_edges, &signs_bfs)
    {
        signs_spec
    } else {
        signs_bfs
    };

    // Refinement: alternating single-node 1-flips and genomic-order suffix flips (switch-error removal).
    for _pass in 0..20 {
        let mut improved = false;

        // 1-flip coordinate ascent.
        for u in 0..m {
            let mut local_score = 0.0f64;
            for &(v, w) in &local_adj[u] {
                local_score += w * (signs[v] as f64);
            }
            if (signs[u] as f64) * local_score < -1e-9 {
                signs[u] = -signs[u];
                improved = true;
            }
        }

        // Genomic-order suffix cut scan: finds any switch-error boundary `k` in O(E).
        if m >= 4 {
            let mut cut_balance = vec![0.0f64; m];
            for &(u, v, w) in &comp_edges {
                // `comp_nodes` is sorted by genomic SNV index, so `u < v` is genomic order.
                let contrib = w * (signs[u] as f64) * (signs[v] as f64);
                // Edges crossing cut `k` (`u < k <= v`) change sign when suffix `k..m` is flipped.
                cut_balance[u + 1] += contrib;
                if v + 1 < m {
                    cut_balance[v + 1] -= contrib;
                }
            }
            let mut running = 0.0f64;
            let mut worst_cut: Option<(usize, f64)> = None;
            for (k, &delta) in cut_balance.iter().enumerate().skip(1) {
                running += delta;
                if running < -1e-9 {
                    if worst_cut.is_none_or(|(_, best)| running < best) {
                        worst_cut = Some((k, running));
                    }
                }
            }
            if let Some((cut_k, _)) = worst_cut {
                for s in &mut signs[cut_k..] {
                    *s = -*s;
                }
                improved = true;
            }
        }

        if !improved {
            break;
        }
    }

    // Canonical orientation: align Haplotype A (+1) with the higher-abundance (major) alleles.
    let mut major_bias = 0.0f64;
    for (li, &gi) in comp_nodes.iter().enumerate() {
        major_bias += (signs[li] as f64) * (1.0 - 2.0 * snvs[gi].vaf);
    }
    if major_bias < -1e-9 || (major_bias.abs() <= 1e-9 && signs[0] < 0) {
        for s in &mut signs {
            *s = -*s;
        }
    }

    signs
}

/// Solves phasing and strain multiplicity metrics for one contig from its co-occurrence graph.
fn solve_contig_phase(
    contig_name: &str,
    bin_name: &str,
    snvs: &[SnvRecord],
    graph: &ContigPhaseGraph,
    cfg: &PhaseConfig,
) -> (ContigPhaseSummary, Vec<PhasedSnv>) {
    let n = snvs.len();
    let mean_vaf = if n > 0 {
        snvs.iter().map(|s| s.vaf).sum::<f64>() / n as f64
    } else {
        0.0
    };

    let mut adj: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n];
    let mut strong_edges = 0u64;
    let mut discordant_edges = 0u64;

    for (&(u, v), &(cis, trans)) in &graph.edges {
        let tot = cis + trans;
        if tot < cfg.min_edge_reads {
            continue;
        }
        let w = (cis as f64) - (trans as f64);
        adj[u].push((v, w));
        adj[v].push((u, w));
        // 4-gamete test: edges with substantial support for both cis and trans indicate >= 3 haplotypes.
        if tot >= 8 {
            strong_edges += 1;
            let minor_pair = cis.min(trans);
            if minor_pair >= 3 && (minor_pair as f64 / tot as f64) >= 0.15 {
                discordant_edges += 1;
            }
        }
    }
    // Sort adjacency lists by neighbor index so traversal and floating-point summation are
    // invariant to HashMap iteration order.
    for list in &mut adj {
        list.sort_unstable_by_key(|&(v, _)| v);
    }

    // Connected components (phase blocks) of nodes with at least one edge.
    let mut visited = vec![false; n];
    let mut block_of: Vec<Option<usize>> = vec![None; n];
    let mut sign_of = vec![0i8; n];
    let mut block_id = 0usize;
    let mut max_block_snvs = 0usize;
    let mut max_block_span_bp = 0usize;

    for start in 0..n {
        if visited[start] || adj[start].is_empty() {
            continue;
        }
        let mut comp = Vec::new();
        let mut q = VecDeque::new();
        visited[start] = true;
        q.push_back(start);
        while let Some(u) = q.pop_front() {
            comp.push(u);
            for &(v, _) in &adj[u] {
                if !visited[v] {
                    visited[v] = true;
                    q.push_back(v);
                }
            }
        }
        comp.sort_unstable();
        if comp.len() < 2 {
            continue;
        }

        let comp_signs = solve_component_maxcut(&comp, &adj, snvs);
        for (&gi, &sgn) in comp.iter().zip(comp_signs.iter()) {
            block_of[gi] = Some(block_id);
            sign_of[gi] = sgn;
        }
        let span = snvs[*comp.last().unwrap()].pos - snvs[comp[0]].pos + 1;
        if comp.len() > max_block_snvs {
            max_block_snvs = comp.len();
        }
        if span > max_block_span_bp {
            max_block_span_bp = span;
        }
        block_id += 1;
    }

    let phased_snvs_count = block_of.iter().filter(|b| b.is_some()).count();

    // Compute edge consistency against the phased solution.
    let mut edge_agree = 0u64;
    let mut edge_total = 0u64;
    for (&(u, v), &(cis, trans)) in &graph.edges {
        if let (Some(bu), Some(bv)) = (block_of[u], block_of[v]) {
            if bu == bv {
                let same_phase = sign_of[u] == sign_of[v];
                edge_agree += if same_phase { cis as u64 } else { trans as u64 };
                edge_total += (cis + trans) as u64;
            }
        }
    }
    let edge_consistency = if edge_total > 0 {
        edge_agree as f64 / edge_total as f64
    } else {
        0.0
    };

    // Partition spanning fragments into Haplotype A / Haplotype B and score read consistency.
    let mut spanning_fragments = 0u64;
    let mut hap_a_fragments = 0u64;
    let mut hap_b_fragments = 0u64;
    let mut ambiguous_fragments = 0u64;
    let mut read_match_sum = 0u64;
    let mut read_total_sum = 0u64;
    let mut multi3_frags = 0u64;
    let mut discordant_frags = 0u64;

    for frag in &graph.fragments {
        // Group fragment observations by phase block and score the largest covered block.
        let mut best_block: Option<usize> = None;
        let mut best_cnt = 0usize;
        let mut counts_per_block: HashMap<usize, usize> = HashMap::new();
        for &(sidx, _) in frag {
            if let Some(b) = block_of[sidx] {
                let c = counts_per_block.entry(b).or_insert(0);
                *c += 1;
                if *c > best_cnt || (*c == best_cnt && best_block.is_some_and(|bb| b < bb)) {
                    best_cnt = *c;
                    best_block = Some(b);
                }
            }
        }
        let target_b = match best_block {
            Some(b) if best_cnt >= 2 => b,
            _ => continue,
        };

        let mut match_a = 0u64;
        let mut match_b = 0u64;
        for &(sidx, allele_bit) in frag {
            if block_of[sidx] != Some(target_b) {
                continue;
            }
            // Haplotype A carries major (0) when sign == +1, minor (1) when sign == -1.
            let hap_a_bit = if sign_of[sidx] >= 0 { 0u8 } else { 1u8 };
            if allele_bit == hap_a_bit {
                match_a += 1;
            } else {
                match_b += 1;
            }
        }

        let tot = match_a + match_b;
        if tot < 2 {
            continue;
        }
        spanning_fragments += 1;
        read_match_sum += match_a.max(match_b);
        read_total_sum += tot;
        if match_a > match_b {
            hap_a_fragments += 1;
        } else if match_b > match_a {
            hap_b_fragments += 1;
        } else {
            ambiguous_fragments += 1;
        }

        // Fragment spanning >= 4 phased SNVs with >= 2 alleles matching A AND >= 2 matching B
        // signals a third haplotype beyond base-calling noise.
        if tot >= 4 {
            multi3_frags += 1;
            if match_a.min(match_b) >= 2 && (match_a.min(match_b) as f64 / tot as f64) >= 0.20 {
                discordant_frags += 1;
            }
        }
    }

    let hap_a_frac = if hap_a_fragments + hap_b_fragments > 0 {
        hap_a_fragments as f64 / (hap_a_fragments + hap_b_fragments) as f64
    } else {
        0.0
    };
    let read_consistency = if read_total_sum > 0 {
        read_match_sum as f64 / read_total_sum as f64
    } else {
        0.0
    };
    let discordant_edge_frac = if strong_edges > 0 {
        discordant_edges as f64 / strong_edges as f64
    } else {
        0.0
    };
    let discordant_read_frac = if multi3_frags > 0 {
        discordant_frags as f64 / multi3_frags as f64
    } else {
        0.0
    };

    let est_strains = if n < cfg.min_snvs || phased_snvs_count < 2 {
        "1".to_string()
    } else if discordant_edge_frac >= 0.12
        || (multi3_frags >= 10 && discordant_read_frac >= 0.08)
        || (edge_total >= 20 && edge_consistency < 0.88)
    {
        "3+".to_string()
    } else {
        "2".to_string()
    };

    let mut phased_snvs = Vec::with_capacity(phased_snvs_count);
    for (i, s) in snvs.iter().enumerate() {
        if let Some(bid) = block_of[i] {
            let sgn = sign_of[i];
            let (hap_a, hap_b) = if sgn >= 0 {
                (s.major_base, s.minor_base)
            } else {
                (s.minor_base, s.major_base)
            };
            phased_snvs.push(PhasedSnv {
                contig: contig_name.to_string(),
                pos: s.pos,
                block_id: bid,
                hap_a,
                hap_b,
                phase_sign: sgn,
                vaf: s.vaf,
                depth: s.depth,
            });
        }
    }

    let summary = ContigPhaseSummary {
        contig: contig_name.to_string(),
        bin: bin_name.to_string(),
        n_snvs: n,
        phased_snvs: phased_snvs_count,
        n_blocks: block_id,
        max_block_snvs,
        max_block_span_bp,
        spanning_fragments,
        hap_a_fragments,
        hap_b_fragments,
        ambiguous_fragments,
        hap_a_frac,
        edge_consistency,
        read_consistency,
        discordant_edge_frac,
        discordant_read_frac,
        mean_vaf,
        est_strains,
        cluster_id: 0,
    };

    (summary, phased_snvs)
}

/// Clusters phased contigs within each bin by `(mean_vaf, hap_a_frac)` using greedy single-linkage.
fn cluster_phased_contigs(summaries: &mut [ContigPhaseSummary]) {
    let mut by_bin: BTreeMap<String, Vec<usize>> = BTreeMap::new();
    for (i, s) in summaries.iter().enumerate() {
        by_bin.entry(s.bin.clone()).or_default().push(i);
    }

    for (_bin, indices) in by_bin {
        // Sort contigs by mean_vaf so similar-mixture contigs group deterministically.
        let mut sorted = indices;
        sorted.sort_by(|&a, &b| {
            summaries[a]
                .mean_vaf
                .partial_cmp(&summaries[b].mean_vaf)
                .unwrap_or(std::cmp::Ordering::Equal)
        });

        let mut centroids: Vec<(f64, f64, usize)> = Vec::new();
        for idx in sorted {
            let mv = summaries[idx].mean_vaf;
            let hf = summaries[idx].hap_a_frac;
            let mut best_c: Option<usize> = None;
            let mut best_dist = f64::INFINITY;
            for (ci, &(cmv, chf, _)) in centroids.iter().enumerate() {
                let d = ((mv - cmv).powi(2) + 0.25 * (hf - chf).powi(2)).sqrt();
                if d < 0.08 && d < best_dist {
                    best_dist = d;
                    best_c = Some(ci);
                }
            }
            if let Some(ci) = best_c {
                let (cmv, chf, cnt) = centroids[ci];
                let ncnt = cnt + 1;
                centroids[ci] = (
                    (cmv * cnt as f64 + mv) / ncnt as f64,
                    (chf * cnt as f64 + hf) / ncnt as f64,
                    ncnt,
                );
                summaries[idx].cluster_id = ci + 1;
            } else {
                centroids.push((mv, hf, 1));
                summaries[idx].cluster_id = centroids.len();
            }
        }
    }
}

/// Runs read-backed strain haplotype phasing and contig clustering.
pub fn run_phase(
    bam_path: &Path,
    fasta_contigs: &[FastaContig],
    bins_map: &HashMap<String, String>,
    snvs_tsv: Option<&Path>,
    cfg: &PhaseConfig,
) -> io::Result<PhaseResult> {
    let header = {
        let src = AlignSource::open(bam_path, 1)?;
        src.header().clone()
    };

    // Step 1: load or call biallelic SNVs.
    let all_snvs = if let Some(path) = snvs_tsv {
        load_snvs_tsv(path, &header)?
    } else {
        run_profile(bam_path, fasta_contigs, bins_map, &cfg.profile)?.snvs
    };

    // Group SNVs by BAM ref_id and retain contigs with >= min_snvs biallelic SNVs.
    let mut snvs_by_ref: HashMap<usize, Vec<SnvRecord>> = HashMap::new();
    for s in all_snvs {
        if let Some(&rid) = header.name_to_id.get(&s.contig) {
            snvs_by_ref.entry(rid).or_default().push(s);
        }
    }
    let mut eligible_refs: Vec<usize> = Vec::new();
    for (&rid, list) in &mut snvs_by_ref {
        list.sort_unstable_by_key(|s| s.pos);
        if let Some(dup) = list.windows(2).find(|w| w[0].pos == w[1].pos) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("duplicate SNV position {}:{}", dup[0].contig, dup[0].pos + 1),
            ));
        }
        if list.len() >= cfg.min_snvs {
            eligible_refs.push(rid);
        }
    }
    eligible_refs.sort_unstable();

    if eligible_refs.is_empty() {
        return Ok(PhaseResult {
            contigs: Vec::new(),
            phased_snvs: Vec::new(),
        });
    }

    let n_refs = header.refs.len();
    let mut ref_to_fasta: Vec<Option<usize>> = vec![None; n_refs];
    for (fi, fc) in fasta_contigs.iter().enumerate() {
        if let Some(&rid) = header.name_to_id.get(&fc.name) {
            ref_to_fasta[rid] = Some(fi);
        }
    }

    let is_bam = AlignSource::open(bam_path, 1)?.is_bam();
    let bai_opt = if is_bam {
        BaiIndex::load_for_bam(bam_path)
    } else {
        None
    };
    let use_bai = bai_opt.as_ref().is_some_and(|bai| {
        header.coordinate_sorted
            && bai.ref_min_voffset.len() == n_refs
            && (eligible_refs.len() * 2 < n_refs || (cfg.profile.threads > 1 && eligible_refs.len() >= 2))
    });

    let (mut summaries, mut phased_snvs) = if use_bai {
        phase_with_bai(
            bam_path,
            &header,
            bai_opt.as_ref().unwrap(),
            fasta_contigs,
            &ref_to_fasta,
            &eligible_refs,
            &snvs_by_ref,
            bins_map,
            cfg,
        )?
    } else {
        phase_streaming(
            bam_path,
            fasta_contigs,
            &ref_to_fasta,
            &eligible_refs,
            &snvs_by_ref,
            bins_map,
            cfg,
        )?
    };

    let fasta_order: HashMap<&str, usize> = fasta_contigs
        .iter()
        .enumerate()
        .map(|(i, c)| (c.name.as_str(), i))
        .collect();
    summaries.sort_by_key(|s| {
        fasta_order
            .get(s.contig.as_str())
            .copied()
            .unwrap_or(usize::MAX)
    });
    phased_snvs.sort_by(|a, b| {
        let oa = fasta_order
            .get(a.contig.as_str())
            .copied()
            .unwrap_or(usize::MAX);
        let ob = fasta_order
            .get(b.contig.as_str())
            .copied()
            .unwrap_or(usize::MAX);
        oa.cmp(&ob).then_with(|| a.pos.cmp(&b.pos))
    });

    cluster_phased_contigs(&mut summaries);

    Ok(PhaseResult {
        contigs: summaries,
        phased_snvs,
    })
}

#[allow(clippy::too_many_arguments)]
fn phase_with_bai(
    bam_path: &Path,
    header: &AlignHeader,
    bai: &BaiIndex,
    fasta_contigs: &[FastaContig],
    ref_to_fasta: &[Option<usize>],
    eligible_refs: &[usize],
    snvs_by_ref: &HashMap<usize, Vec<SnvRecord>>,
    bins_map: &HashMap<String, String>,
    cfg: &PhaseConfig,
) -> io::Result<(Vec<ContigPhaseSummary>, Vec<PhasedSnv>)> {
    let n_workers = cfg.profile.threads.max(1).min(eligible_refs.len().max(1));
    let queue = Arc::new(Mutex::new(eligible_refs.to_vec()));
    let results: Arc<Mutex<Vec<(ContigPhaseSummary, Vec<PhasedSnv>)>>> =
        Arc::new(Mutex::new(Vec::with_capacity(eligible_refs.len())));
    let first_err: Arc<Mutex<Option<io::Error>>> = Arc::new(Mutex::new(None));

    thread::scope(|scope| {
        for _ in 0..n_workers {
            let queue = Arc::clone(&queue);
            let results = Arc::clone(&results);
            let first_err = Arc::clone(&first_err);
            scope.spawn(move || {
                let mut rec = AlignRecord::default();
                let mut mask = vec![false; header.refs.len()];
                let mut obs = Vec::with_capacity(64);

                loop {
                    let rid = {
                        let mut q = queue.lock().unwrap();
                        match q.pop() {
                            Some(id) => id,
                            None => break,
                        }
                    };
                    if first_err.lock().unwrap().is_some() {
                        break;
                    }
                    let fi = match ref_to_fasta[rid] {
                        Some(idx) => idx,
                        None => continue,
                    };
                    let fc = &fasta_contigs[fi];
                    let snvs = match snvs_by_ref.get(&rid) {
                        Some(s) => s,
                        None => continue,
                    };
                    let bin = bins_map
                        .get(&fc.name)
                        .map(|s| s.as_str())
                        .unwrap_or("unbinned");

                    let mut graph = ContigPhaseGraph::new();
                    if let Some(voff) = bai.ref_min_voffset[rid] {
                        mask[rid] = true;
                        let mut reader =
                            match BamReader::open_at_voffset(bam_path, header.clone(), voff) {
                                Ok(r) => r,
                                Err(e) => {
                                    *first_err.lock().unwrap() = Some(e);
                                    mask[rid] = false;
                                    break;
                                }
                            };
                        let mut seen_target = false;
                        loop {
                            match reader.read_next(cfg.profile.min_mapq, &mask, &mut rec) {
                                Ok(ReadRecordStatus::Record) => {
                                    seen_target = true;
                                    extract_read_snv_obs(
                                        &rec,
                                        &fc.seq,
                                        snvs,
                                        cfg.profile.min_baseq,
                                        &mut obs,
                                    );
                                    graph.add_alignment(
                                        rec.is_paired(),
                                        rec.qname_hash,
                                        &obs,
                                        cfg.edge_window,
                                    );
                                }
                                Ok(ReadRecordStatus::Filtered { ref_id }) => {
                                    if ref_id < 0 || (ref_id as usize) > rid {
                                        break;
                                    }
                                    if seen_target && (ref_id as usize) != rid {
                                        break;
                                    }
                                }
                                Ok(ReadRecordStatus::Eof) => break,
                                Err(e) => {
                                    *first_err.lock().unwrap() = Some(e);
                                    break;
                                }
                            }
                        }
                        mask[rid] = false;
                    }
                    graph.finish_mates(cfg.edge_window);
                    let res = solve_contig_phase(&fc.name, bin, snvs, &graph, cfg);
                    results.lock().unwrap().push(res);
                }
            });
        }
    });

    if let Some(e) = first_err.lock().unwrap().take() {
        return Err(e);
    }

    let mut summaries = Vec::with_capacity(eligible_refs.len());
    let mut phased = Vec::new();
    for (s, mut ps) in Arc::try_unwrap(results).unwrap().into_inner().unwrap() {
        summaries.push(s);
        phased.append(&mut ps);
    }

    Ok((summaries, phased))
}

fn phase_streaming(
    bam_path: &Path,
    fasta_contigs: &[FastaContig],
    ref_to_fasta: &[Option<usize>],
    eligible_refs: &[usize],
    snvs_by_ref: &HashMap<usize, Vec<SnvRecord>>,
    bins_map: &HashMap<String, String>,
    cfg: &PhaseConfig,
) -> io::Result<(Vec<ContigPhaseSummary>, Vec<PhasedSnv>)> {
    let mut source = AlignSource::open(bam_path, cfg.profile.threads)?;
    let n_refs = source.header().refs.len();
    let coord_sorted = source.header().coordinate_sorted;

    let mut target_mask = vec![false; n_refs];
    for &rid in eligible_refs {
        target_mask[rid] = true;
    }

    let mut rec = AlignRecord::default();
    let mut obs = Vec::with_capacity(64);
    let mut summaries = Vec::with_capacity(eligible_refs.len());
    let mut phased_all = Vec::new();

    if coord_sorted {
        let mut active_rid: Option<usize> = None;
        let mut graph = ContigPhaseGraph::new();
        let mut solved = vec![false; n_refs];

        loop {
            match source.read_next(cfg.profile.min_mapq, &target_mask, &mut rec)? {
                ReadRecordStatus::Record => {
                    let rid = rec.ref_id;
                    if active_rid != Some(rid) {
                        if let Some(prev_rid) = active_rid {
                            if let (Some(fi), Some(snvs)) =
                                (ref_to_fasta[prev_rid], snvs_by_ref.get(&prev_rid))
                            {
                                let fc = &fasta_contigs[fi];
                                let bin = bins_map
                                    .get(&fc.name)
                                    .map(|s| s.as_str())
                                    .unwrap_or("unbinned");
                                graph.finish_mates(cfg.edge_window);
                                let (s, mut ps) =
                                    solve_contig_phase(&fc.name, bin, snvs, &graph, cfg);
                                summaries.push(s);
                                phased_all.append(&mut ps);
                                solved[prev_rid] = true;
                            }
                        }
                        graph = ContigPhaseGraph::new();
                        active_rid = Some(rid);
                    }
                    if let (Some(fi), Some(snvs)) = (ref_to_fasta[rid], snvs_by_ref.get(&rid)) {
                        extract_read_snv_obs(
                            &rec,
                            &fasta_contigs[fi].seq,
                            snvs,
                            cfg.profile.min_baseq,
                            &mut obs,
                        );
                        graph.add_alignment(rec.is_paired(), rec.qname_hash, &obs, cfg.edge_window);
                    }
                }
                ReadRecordStatus::Filtered { .. } => {}
                ReadRecordStatus::Eof => break,
            }
        }

        if let Some(prev_rid) = active_rid {
            if let (Some(fi), Some(snvs)) = (ref_to_fasta[prev_rid], snvs_by_ref.get(&prev_rid)) {
                let fc = &fasta_contigs[fi];
                let bin = bins_map
                    .get(&fc.name)
                    .map(|s| s.as_str())
                    .unwrap_or("unbinned");
                graph.finish_mates(cfg.edge_window);
                let (s, mut ps) = solve_contig_phase(&fc.name, bin, snvs, &graph, cfg);
                summaries.push(s);
                phased_all.append(&mut ps);
                solved[prev_rid] = true;
            }
        }

        for &rid in eligible_refs {
            if !solved[rid] {
                if let (Some(fi), Some(snvs)) = (ref_to_fasta[rid], snvs_by_ref.get(&rid)) {
                    let fc = &fasta_contigs[fi];
                    let bin = bins_map
                        .get(&fc.name)
                        .map(|s| s.as_str())
                        .unwrap_or("unbinned");
                    let empty = ContigPhaseGraph::new();
                    let (s, _) = solve_contig_phase(&fc.name, bin, snvs, &empty, cfg);
                    summaries.push(s);
                }
            }
        }
    } else {
        let mut graphs: HashMap<usize, ContigPhaseGraph> = HashMap::new();
        loop {
            match source.read_next(cfg.profile.min_mapq, &target_mask, &mut rec)? {
                ReadRecordStatus::Record => {
                    let rid = rec.ref_id;
                    if let (Some(fi), Some(snvs)) = (ref_to_fasta[rid], snvs_by_ref.get(&rid)) {
                        extract_read_snv_obs(
                            &rec,
                            &fasta_contigs[fi].seq,
                            snvs,
                            cfg.profile.min_baseq,
                            &mut obs,
                        );
                        graphs
                            .entry(rid)
                            .or_insert_with(ContigPhaseGraph::new)
                            .add_alignment(rec.is_paired(), rec.qname_hash, &obs, cfg.edge_window);
                    }
                }
                ReadRecordStatus::Filtered { .. } => {}
                ReadRecordStatus::Eof => break,
            }
        }

        for &rid in eligible_refs {
            if let (Some(fi), Some(snvs)) = (ref_to_fasta[rid], snvs_by_ref.get(&rid)) {
                let fc = &fasta_contigs[fi];
                let bin = bins_map
                    .get(&fc.name)
                    .map(|s| s.as_str())
                    .unwrap_or("unbinned");
                let mut g = graphs.remove(&rid).unwrap_or_else(ContigPhaseGraph::new);
                g.finish_mates(cfg.edge_window);
                let (s, mut ps) = solve_contig_phase(&fc.name, bin, snvs, &g, cfg);
                summaries.push(s);
                phased_all.append(&mut ps);
            }
        }
    }

    Ok((summaries, phased_all))
}

/// Writes `contig_haplotypes.tsv` and `phased_snvs.tsv` to `outdir`.
pub fn write_phase_outputs(outdir: &Path, result: &PhaseResult) -> io::Result<()> {
    fs::create_dir_all(outdir)?;

    {
        let mut w = BufWriter::new(File::create(outdir.join("contig_haplotypes.tsv"))?);
        writeln!(
            w,
            "contig\tbin\tn_snvs\tphased_snvs\tn_blocks\tmax_block_snvs\tmax_block_span_bp\tspanning_fragments\thap_a_fragments\thap_b_fragments\tambiguous_fragments\thap_a_frac\tedge_consistency\tread_consistency\tdiscordant_edge_frac\tdiscordant_read_frac\tmean_vaf\test_strains\tcluster_id"
        )?;
        for c in &result.contigs {
            writeln!(
                w,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{:.4}\t{:.4}\t{:.4}\t{:.4}\t{:.4}\t{}\t{}",
                c.contig,
                c.bin,
                c.n_snvs,
                c.phased_snvs,
                c.n_blocks,
                c.max_block_snvs,
                c.max_block_span_bp,
                c.spanning_fragments,
                c.hap_a_fragments,
                c.hap_b_fragments,
                c.ambiguous_fragments,
                c.hap_a_frac,
                c.edge_consistency,
                c.read_consistency,
                c.discordant_edge_frac,
                c.discordant_read_frac,
                c.mean_vaf,
                c.est_strains,
                c.cluster_id,
            )?;
        }
    }

    {
        let mut w = BufWriter::new(File::create(outdir.join("phased_snvs.tsv"))?);
        writeln!(
            w,
            "contig\tpos\tblock_id\thap_a\thap_b\tphase_sign\tvaf\tdepth"
        )?;
        for s in &result.phased_snvs {
            writeln!(
                w,
                "{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{}",
                s.contig,
                s.pos + 1,
                s.block_id,
                s.hap_a as char,
                s.hap_b as char,
                s.phase_sign,
                s.vaf,
                s.depth,
            )?;
        }
    }

    Ok(())
}
