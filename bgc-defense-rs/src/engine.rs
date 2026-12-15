//! MacSyFinder v2 syntenic cluster engine with circular contig wrap-around, forbidden-gene exclusion,
//! exact MWIS overlap arbitration (Defense/MacSy), antiSMASH hybrid BGC merging, and multithreaded scanning.

use std::collections::BTreeSet;
use std::sync::atomic::{AtomicUsize, Ordering};

use crate::io::FxHashMap;
use crate::model::{Contig, GenomeDataset};
use crate::rules::{GeneRole, SlotMatch, SpaceMode, SystemDomain, SystemRule};

/// Single gene hit belonging to a detected system or BGC region.
#[derive(Debug, Clone)]
pub struct DetectedGeneHit {
    pub gene_idx: usize,
    pub gene_id: String,
    pub start: u64,
    pub end: u64,
    pub strand: i8,
    pub aa_len: u32,
    pub slot_name: String,
    pub role: GeneRole,
    pub multi_model: bool,
    pub evidence: String,
    pub hmm_score: f64,
    pub hmm_evalue: f64,
    pub hmm_profile_cov: f64,
    pub hmm_seq_cov: f64,
    pub hmm_begin: u32,
    pub hmm_end: u32,
}

/// Detected prokaryotic defense system or MacSyFinder macromolecular system.
#[derive(Debug, Clone)]
pub struct DetectedSystem {
    pub sys_id: String,
    pub contig: String,
    pub system_type: String,
    pub subtype: String,
    pub activity: String,
    pub arbitration_group: String,
    pub sys_beg: String,
    pub sys_end: String,
    pub start_bp: u64,
    pub end_bp: u64,
    pub is_wrapped: bool,
    pub genes_count: usize,
    pub mandatory_slots_found: usize,
    pub wholeness: f64,
    pub score: f64,
    pub profiles: Vec<String>,
    pub hits: Vec<DetectedGeneHit>,
}

/// Detected antiSMASH-compatible BGC region (supports hybrid multi-product regions).
#[derive(Debug, Clone)]
pub struct DetectedBgcRegion {
    pub region_id: String,
    pub contig: String,
    pub start: u64,
    pub end: u64,
    pub length_bp: u64,
    pub products: Vec<String>,
    pub is_hybrid: bool,
    pub is_wrapped: bool,
    pub core_genes: Vec<String>,
    pub profiles: Vec<String>,
    pub score: f64,
    pub hits: Vec<DetectedGeneHit>,
}

/// Aggregated results from scanning all contigs in one pass.
#[derive(Debug, Default)]
pub struct ScanResults {
    pub defense_systems: Vec<DetectedSystem>,
    pub macsy_systems: Vec<DetectedSystem>,
    pub bgc_regions: Vec<DetectedBgcRegion>,
}

struct GeneMatchBundle {
    gene_idx: usize,
    matches: Vec<SlotMatch>,
    has_forbidden: bool,
    slot_space: Option<usize>,
}

#[inline]
fn pair_max_space(rule: &SystemRule, s1: Option<usize>, s2: Option<usize>) -> usize {
    match (s1, s2) {
        (None, None) => rule.inter_gene_max_space,
        (Some(d1), None) => d1,
        (None, Some(d2)) => d2,
        (Some(d1), Some(d2)) => d1.min(d2),
    }
}

#[inline]
fn within_space(
    rule: &SystemRule,
    s1: Option<usize>,
    s2: Option<usize>,
    gap_genes: usize,
    gap_bp: u64,
) -> bool {
    if gap_genes <= pair_max_space(rule, s1, s2) {
        return true;
    }
    if rule.space_mode == SpaceMode::GeneOrBp {
        if let Some(max_bp) = rule.max_bp_space {
            if gap_bp <= max_bp {
                return true;
            }
        }
    }
    false
}

/// Evaluates a single rule across one contig, returning all valid candidate clusters before arbitration.
fn evaluate_rule_on_contig(contig: &Contig, rule: &SystemRule) -> Vec<DetectedSystem> {
    let n_genes = contig.genes.len();
    if n_genes == 0 {
        return Vec::new();
    }

    let mut bundles: Vec<GeneMatchBundle> = Vec::new();
    let mut any_mandatory = false;

    for g in &contig.genes {
        let matches = rule.match_gene(g);
        if matches.is_empty() {
            continue;
        }
        let mut has_forbidden = false;
        let mut slot_space: Option<usize> = None;
        for m in &matches {
            let s = &rule.slots[m.slot_idx];
            match s.role {
                GeneRole::Mandatory => any_mandatory = true,
                GeneRole::Forbidden => has_forbidden = true,
                GeneRole::Accessory | GeneRole::Neutral => {}
            }
            if let Some(sp) = s.inter_gene_max_space {
                slot_space = Some(slot_space.map_or(sp, |cur| cur.min(sp)));
            }
        }
        bundles.push(GeneMatchBundle {
            gene_idx: g.idx,
            matches,
            has_forbidden,
            slot_space,
        });
    }

    if !any_mandatory || bundles.is_empty() {
        return Vec::new();
    }

    // Partition matched genes into syntenic linear clusters.
    let mut clusters: Vec<Vec<usize>> = Vec::new();
    let mut current: Vec<usize> = vec![0];
    for i in 1..bundles.len() {
        let prev_g = &contig.genes[bundles[i - 1].gene_idx];
        let curr_g = &contig.genes[bundles[i].gene_idx];
        let gap_genes = curr_g.idx.saturating_sub(prev_g.idx).saturating_sub(1);
        let gap_bp = curr_g.start.saturating_sub(prev_g.end);
        if within_space(
            rule,
            bundles[i - 1].slot_space,
            bundles[i].slot_space,
            gap_genes,
            gap_bp,
        ) {
            current.push(i);
        } else {
            clusters.push(current);
            current = vec![i];
        }
    }
    clusters.push(current);

    // Track circular wrap-around flags per cluster.
    let mut wrapped_flags: Vec<bool> = vec![false; clusters.len()];
    if contig.circular && clusters.len() >= 2 {
        let first_b = *clusters[0].first().unwrap();
        let last_b = *clusters.last().unwrap().last().unwrap();
        let first_g = &contig.genes[bundles[first_b].gene_idx];
        let last_g = &contig.genes[bundles[last_b].gene_idx];
        let wrap_genes = (n_genes - 1 - last_g.idx) + first_g.idx;
        let wrap_bp = contig
            .length
            .saturating_sub(last_g.end)
            .saturating_add(first_g.start.saturating_sub(1));
        if within_space(
            rule,
            bundles[last_b].slot_space,
            bundles[first_b].slot_space,
            wrap_genes,
            wrap_bp,
        ) {
            let mut merged = clusters.pop().unwrap();
            let first_cluster = clusters.remove(0);
            merged.extend(first_cluster);
            clusters.insert(0, merged);
            wrapped_flags.pop();
            wrapped_flags[0] = true;
        }
    }

    // Validate quorum, reject forbidden clusters, and score valid systems.
    let mut out = Vec::new();
    for (cluster, is_wrapped) in clusters.into_iter().zip(wrapped_flags.into_iter()) {
        if cluster.iter().any(|&bi| bundles[bi].has_forbidden) {
            continue;
        }

        let mut mand_slots: Vec<bool> = vec![false; rule.slots.len()];
        let mut acc_slots: Vec<bool> = vec![false; rule.slots.len()];
        let mut hits: Vec<DetectedGeneHit> = Vec::new();
        let mut unique_gene_indices: BTreeSet<usize> = BTreeSet::new();
        let mut tier_sum = 0.0f64;

        for &bi in &cluster {
            let b = &bundles[bi];
            let g = &contig.genes[b.gene_idx];
            unique_gene_indices.insert(g.idx);
            for m in &b.matches {
                let slot = &rule.slots[m.slot_idx];
                match slot.role {
                    GeneRole::Mandatory => mand_slots[m.slot_idx] = true,
                    GeneRole::Accessory => acc_slots[m.slot_idx] = true,
                    GeneRole::Neutral | GeneRole::Forbidden => {}
                }
                tier_sum += m.evidence_tier as f64;
                hits.push(DetectedGeneHit {
                    gene_idx: g.idx,
                    gene_id: g.id.clone(),
                    start: g.start,
                    end: g.end,
                    strand: g.strand,
                    aa_len: g.aa_len(),
                    slot_name: slot.name.clone(),
                    role: slot.role,
                    multi_model: slot.multi_model,
                    evidence: m.evidence.clone(),
                    hmm_score: m.hmm_score,
                    hmm_evalue: m.hmm_evalue,
                    hmm_profile_cov: m.hmm_profile_cov,
                    hmm_seq_cov: m.hmm_seq_cov,
                    hmm_begin: m.hmm_begin,
                    hmm_end: m.hmm_end,
                });
            }
        }

        let n_mand = mand_slots.iter().filter(|&&v| v).count();
        let n_acc = acc_slots.iter().filter(|&&v| v).count();
        let n_distinct = n_mand + n_acc;
        let genes_count = unique_gene_indices.len();
        if n_mand < rule.min_mandatory_genes_required || n_distinct < rule.min_genes_required {
            continue;
        }
        // Defense and MacSy systems require distinct genes to satisfy min_genes_required;
        // BGC rules allow a single multi-domain polypeptide (e.g. NRPS/PKS) to satisfy multiple slots.
        if rule.domain != SystemDomain::Bgc && genes_count < rule.min_genes_required {
            continue;
        }

        let denom = rule
            .max_nb_genes
            .unwrap_or_else(|| rule.total_non_forbidden_slots())
            .max(1);
        let wholeness = (n_distinct as f64 / denom as f64).min(1.0);
        let mut slot_weight_sum = 0.0f64;
        for (si, s) in rule.slots.iter().enumerate() {
            if mand_slots[si] || acc_slots[si] {
                slot_weight_sum += s.weight;
            }
        }
        let score = if rule.single_slot_per_gene {
            // Exact MacSyFinder cluster score: sum of distinct satisfied mandatory/accessory weights.
            slot_weight_sum
        } else {
            let extra_copies = genes_count.saturating_sub(n_distinct) as f64;
            let avg_tier = if hits.is_empty() {
                0.0
            } else {
                tier_sum / hits.len() as f64
            };
            slot_weight_sum + 0.05 * extra_copies + 0.01 * avg_tier
        };

        let first_g = &contig.genes[bundles[*cluster.first().unwrap()].gene_idx];
        let last_g = &contig.genes[bundles[*cluster.last().unwrap()].gene_idx];
        let (start_bp, end_bp) = if is_wrapped {
            (first_g.start, last_g.end)
        } else {
            let s = hits.iter().map(|h| h.start).min().unwrap_or(first_g.start);
            let e = hits.iter().map(|h| h.end).max().unwrap_or(last_g.end);
            (s, e)
        };

        let mut profiles: Vec<String> = Vec::new();
        for h in &hits {
            let prof_label = if rule.single_slot_per_gene {
                h.evidence
                    .strip_prefix("HMM:")
                    .unwrap_or(&h.slot_name)
                    .to_string()
            } else {
                h.slot_name.clone()
            };
            if !profiles.iter().any(|p| p == &prof_label) {
                profiles.push(prof_label);
            }
        }

        out.push(DetectedSystem {
            sys_id: String::new(),
            contig: contig.name.clone(),
            system_type: rule.system_type.clone(),
            subtype: rule.subtype.clone(),
            activity: rule.activity.clone(),
            arbitration_group: rule.arbitration_group.clone(),
            sys_beg: first_g.id.clone(),
            sys_end: last_g.id.clone(),
            start_bp,
            end_bp,
            is_wrapped,
            genes_count,
            mandatory_slots_found: n_mand,
            wholeness,
            score,
            profiles,
            hits,
        });
    }

    out
}

/// Checks whether two candidate systems conflict (share at least one non-multi_model gene
/// within the same arbitration group).
fn systems_conflict(a: &DetectedSystem, b: &DetectedSystem) -> bool {
    if a.arbitration_group != b.arbitration_group {
        return false;
    }
    let same_model = a.subtype == b.subtype && a.system_type == b.system_type;
    for ha in &a.hits {
        for hb in &b.hits {
            if hb.gene_idx == ha.gene_idx {
                if same_model || !(ha.multi_model && hb.multi_model) {
                    return true;
                }
            }
        }
    }
    false
}

/// Exact Maximum-Weight Independent Set solver per conflict component for MacSyFinder/DefenseFinder arbitration.
fn arbitrate_overlapping_systems(mut candidates: Vec<DetectedSystem>) -> Vec<DetectedSystem> {
    if candidates.len() <= 1 {
        return candidates;
    }

    // Deterministic canonical sort: higher score, wholeness, mandatory count, gene count, subtype name.
    candidates.sort_by(|a, b| {
        b.score
            .partial_cmp(&a.score)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then_with(|| {
                b.wholeness
                    .partial_cmp(&a.wholeness)
                    .unwrap_or(std::cmp::Ordering::Equal)
            })
            .then_with(|| b.mandatory_slots_found.cmp(&a.mandatory_slots_found))
            .then_with(|| b.genes_count.cmp(&a.genes_count))
            .then_with(|| a.subtype.cmp(&b.subtype))
            .then_with(|| a.start_bp.cmp(&b.start_bp))
    });

    let n = candidates.len();
    let mut adj: Vec<Vec<usize>> = vec![Vec::new(); n];
    for i in 0..n {
        for j in (i + 1)..n {
            if systems_conflict(&candidates[i], &candidates[j]) {
                adj[i].push(j);
                adj[j].push(i);
            }
        }
    }

    let mut visited = vec![false; n];
    let mut keep = vec![false; n];

    for start in 0..n {
        if visited[start] {
            continue;
        }
        // BFS connected component.
        let mut comp = Vec::new();
        let mut queue = vec![start];
        visited[start] = true;
        while let Some(u) = queue.pop() {
            comp.push(u);
            for &v in &adj[u] {
                if !visited[v] {
                    visited[v] = true;
                    queue.push(v);
                }
            }
        }
        comp.sort_unstable();

        if comp.len() == 1 {
            keep[comp[0]] = true;
        } else if comp.len() <= 24 {
            // Exact branch-and-bound MWIS over bitmask adjacency.
            let m = comp.len();
            let mut local_adj = vec![0u32; m];
            let mut weights = vec![0.0f64; m];
            for (li, &gi) in comp.iter().enumerate() {
                weights[li] = candidates[gi].score + 1e-6 * candidates[gi].wholeness;
                for (lj, &gj) in comp.iter().enumerate() {
                    if li != lj && adj[gi].binary_search(&gj).is_ok() {
                        local_adj[li] |= 1u32 << lj;
                    }
                }
            }
            let mut suffix_sum = vec![0.0f64; m + 1];
            for i in (0..m).rev() {
                suffix_sum[i] = suffix_sum[i + 1] + weights[i];
            }

            let mut best_weight = -1.0f64;
            let mut best_mask = 0u32;

            fn dfs(
                idx: usize,
                m: usize,
                cur_mask: u32,
                blocked: u32,
                cur_weight: f64,
                weights: &[f64],
                local_adj: &[u32],
                suffix_sum: &[f64],
                best_weight: &mut f64,
                best_mask: &mut u32,
            ) {
                if cur_weight + suffix_sum[idx] <= *best_weight + 1e-12 {
                    return;
                }
                if idx == m {
                    if cur_weight > *best_weight + 1e-12 {
                        *best_weight = cur_weight;
                        *best_mask = cur_mask;
                    }
                    return;
                }
                // Branch 1: include idx if not blocked.
                if (blocked & (1u32 << idx)) == 0 {
                    dfs(
                        idx + 1,
                        m,
                        cur_mask | (1u32 << idx),
                        blocked | local_adj[idx],
                        cur_weight + weights[idx],
                        weights,
                        local_adj,
                        suffix_sum,
                        best_weight,
                        best_mask,
                    );
                }
                // Branch 2: exclude idx.
                dfs(
                    idx + 1,
                    m,
                    cur_mask,
                    blocked,
                    cur_weight,
                    weights,
                    local_adj,
                    suffix_sum,
                    best_weight,
                    best_mask,
                );
            }

            dfs(
                0,
                m,
                0,
                0,
                0.0,
                &weights,
                &local_adj,
                &suffix_sum,
                &mut best_weight,
                &mut best_mask,
            );
            for (li, &gi) in comp.iter().enumerate() {
                if (best_mask & (1u32 << li)) != 0 {
                    keep[gi] = true;
                }
            }
        } else {
            // Greedy fallback by descending score for very large components.
            let mut chosen: Vec<usize> = Vec::new();
            for &gi in &comp {
                if !chosen.iter().any(|&c| adj[gi].binary_search(&c).is_ok()) {
                    chosen.push(gi);
                    keep[gi] = true;
                }
            }
        }
    }

    let mut winners: Vec<DetectedSystem> = candidates
        .into_iter()
        .enumerate()
        .filter_map(|(i, s)| if keep[i] { Some(s) } else { None })
        .collect();
    winners.sort_by(|a, b| a.start_bp.cmp(&b.start_bp).then(a.subtype.cmp(&b.subtype)));
    winners
}

/// Converts candidate BGC protoclusters into antiSMASH-style flanked regions, merging overlapping
/// protoclusters into hybrid regions (e.g., `NRPS,T1PKS`).
fn merge_bgc_regions(
    contig: &Contig,
    mut protoclusters: Vec<(DetectedSystem, u64)>,
) -> Vec<DetectedBgcRegion> {
    if protoclusters.is_empty() {
        return Vec::new();
    }

    struct RawRegion {
        start: u64,
        end: u64,
        is_wrapped: bool,
        products: BTreeSet<String>,
        core_genes: BTreeSet<String>,
        profiles: BTreeSet<String>,
        score: f64,
        hits: Vec<DetectedGeneHit>,
    }

    let mut raw: Vec<RawRegion> = protoclusters
        .drain(..)
        .map(|(sys, flank)| {
            let (start, end) = if sys.is_wrapped {
                (sys.start_bp, sys.end_bp)
            } else {
                let s = sys.start_bp.saturating_sub(flank).max(1);
                let e = sys.end_bp.saturating_add(flank).min(contig.length.max(sys.end_bp));
                (s, e)
            };
            let mut products = BTreeSet::new();
            products.insert(sys.subtype.clone());
            let mut core_genes = BTreeSet::new();
            for h in &sys.hits {
                core_genes.insert(h.gene_id.clone());
            }
            let mut profiles = BTreeSet::new();
            for p in &sys.profiles {
                profiles.insert(p.clone());
            }
            RawRegion {
                start,
                end,
                is_wrapped: sys.is_wrapped,
                products,
                core_genes,
                profiles,
                score: sys.score,
                hits: sys.hits,
            }
        })
        .collect();

    // Merge overlapping linear and origin-wrapping intervals on linear or circular contigs.
    fn regions_overlap(a: &RawRegion, b: &RawRegion) -> bool {
        match (a.is_wrapped, b.is_wrapped) {
            (false, false) => a.start <= b.end && b.start <= a.end,
            (true, true) => true,
            (true, false) => b.end >= a.start || b.start <= a.end,
            (false, true) => a.end >= b.start || a.start <= b.end,
        }
    }

    fn merge_raw_region(dst: &mut RawRegion, src: RawRegion, contig_len: u64) {
        match (dst.is_wrapped, src.is_wrapped) {
            (false, false) => {
                dst.start = dst.start.min(src.start);
                dst.end = dst.end.max(src.end);
            }
            (true, true) => {
                dst.start = dst.start.min(src.start);
                dst.end = dst.end.max(src.end);
            }
            (true, false) => {
                if src.end >= dst.start {
                    dst.start = dst.start.min(src.start);
                }
                if src.start <= dst.end {
                    dst.end = dst.end.max(src.end);
                }
            }
            (false, true) => {
                let mut ws = src.start;
                let mut we = src.end;
                if dst.end >= ws {
                    ws = ws.min(dst.start);
                }
                if dst.start <= we {
                    we = we.max(dst.end);
                }
                dst.is_wrapped = true;
                dst.start = ws;
                dst.end = we;
            }
        }
        if dst.is_wrapped && dst.start <= dst.end.saturating_add(1) {
            dst.is_wrapped = false;
            dst.start = 1;
            dst.end = contig_len.max(dst.end);
        }
        dst.products.extend(src.products);
        dst.core_genes.extend(src.core_genes);
        dst.profiles.extend(src.profiles);
        dst.score += src.score;
        dst.hits.extend(src.hits);
    }

    raw.sort_by(|a, b| a.is_wrapped.cmp(&b.is_wrapped).then(a.start.cmp(&b.start)).then(a.end.cmp(&b.end)));

    let mut merged: Vec<RawRegion> = Vec::new();
    for r in raw {
        if let Some(pos) = merged.iter().position(|m| regions_overlap(m, &r)) {
            merge_raw_region(&mut merged[pos], r, contig.length);
            // Collapse any remaining regions that now overlap the expanded interval.
            let mut idx = pos + 1;
            while idx < merged.len() {
                if regions_overlap(&merged[pos], &merged[idx]) {
                    let other = merged.remove(idx);
                    merge_raw_region(&mut merged[pos], other, contig.length);
                } else {
                    idx += 1;
                }
            }
        } else {
            merged.push(r);
        }
    }
    merged.sort_by(|a, b| a.is_wrapped.cmp(&b.is_wrapped).then(a.start.cmp(&b.start)).then(a.end.cmp(&b.end)));

    merged
        .into_iter()
        .enumerate()
        .map(|(i, mut r)| {
            r.hits.sort_by(|a, b| a.gene_idx.cmp(&b.gene_idx).then(a.slot_name.cmp(&b.slot_name)));
            r.hits.dedup_by(|a, b| a.gene_idx == b.gene_idx && a.slot_name == b.slot_name);
            let products: Vec<String> = r.products.into_iter().collect();
            let is_hybrid = products.len() > 1;
            let length_bp = if r.is_wrapped {
                contig
                    .length
                    .saturating_sub(r.start)
                    .saturating_add(1)
                    .saturating_add(r.end)
            } else {
                r.end.saturating_sub(r.start).saturating_add(1)
            };
            DetectedBgcRegion {
                region_id: format!("{}.region{:03}", contig.name, i + 1),
                contig: contig.name.clone(),
                start: r.start,
                end: r.end,
                length_bp,
                products,
                is_hybrid,
                is_wrapped: r.is_wrapped,
                core_genes: r.core_genes.into_iter().collect(),
                profiles: r.profiles.into_iter().collect(),
                score: r.score,
                hits: r.hits,
            }
        })
        .collect()
}

struct ContigScanOut {
    defense: Vec<DetectedSystem>,
    macsy: Vec<DetectedSystem>,
    bgc: Vec<DetectedBgcRegion>,
}

/// Inverted index over mandatory slots of active rules for fast per-contig candidate triggering.
struct RuleIndex<'a> {
    rules: Vec<&'a SystemRule>,
    pfam_to_rules: FxHashMap<String, Vec<usize>>,
    symbol_to_rules: FxHashMap<String, Vec<usize>>,
    exact_hmm_to_rules: FxHashMap<String, Vec<usize>>,
    hmm_rules: Vec<usize>,
    product_rules: Vec<usize>,
    always_run: Vec<usize>,
}

impl<'a> RuleIndex<'a> {
    fn build(rules: Vec<&'a SystemRule>) -> Self {
        let mut pfam_to_rules: FxHashMap<String, Vec<usize>> = FxHashMap::default();
        let mut symbol_to_rules: FxHashMap<String, Vec<usize>> = FxHashMap::default();
        let mut exact_hmm_to_rules: FxHashMap<String, Vec<usize>> = FxHashMap::default();
        let mut hmm_rules: Vec<usize> = Vec::new();
        let mut product_rules: Vec<usize> = Vec::new();
        let mut always_run: Vec<usize> = Vec::new();

        for (r_idx, rule) in rules.iter().enumerate() {
            if rule.min_mandatory_genes_required == 0 {
                always_run.push(r_idx);
                continue;
            }
            let mut has_fuzzy_hmm = false;
            let mut has_prod = false;
            for slot in &rule.slots {
                if slot.role != GeneRole::Mandatory {
                    continue;
                }
                for pf in &slot.matcher.pfams {
                    let entry = pfam_to_rules.entry(pf.clone()).or_default();
                    if entry.last() != Some(&r_idx) {
                        entry.push(r_idx);
                    }
                    has_fuzzy_hmm = true;
                }
                for sym in &slot.matcher.symbols {
                    let entry = symbol_to_rules.entry(sym.clone()).or_default();
                    if entry.last() != Some(&r_idx) {
                        entry.push(r_idx);
                    }
                }
                if !slot.matcher.hmms.is_empty() {
                    if slot.matcher.exact_hmm_only {
                        for h in &slot.matcher.hmms {
                            let entry = exact_hmm_to_rules.entry(h.clone()).or_default();
                            if entry.last() != Some(&r_idx) {
                                entry.push(r_idx);
                            }
                        }
                    } else {
                        has_fuzzy_hmm = true;
                    }
                }
                if !slot.matcher.products.is_empty() {
                    has_prod = true;
                }
            }
            if has_fuzzy_hmm {
                hmm_rules.push(r_idx);
            }
            if has_prod {
                product_rules.push(r_idx);
            }
        }

        Self {
            rules,
            pfam_to_rules,
            symbol_to_rules,
            exact_hmm_to_rules,
            hmm_rules,
            product_rules,
            always_run,
        }
    }

    /// Returns rule indices triggered by at least one mandatory product pattern for `product_lc`.
    fn match_product_rules(&self, product_lc: &str) -> Vec<usize> {
        let mut hits = Vec::new();
        if product_lc.is_empty() || product_lc == "hypothetical protein" {
            return hits;
        }
        for &r_idx in &self.product_rules {
            let rule = self.rules[r_idx];
            let matched = rule.slots.iter().any(|s| {
                s.role == GeneRole::Mandatory
                    && !s.matcher.products.is_empty()
                    && !s.matcher.exclude_products.iter().any(|ex| {
                        if !ex.contains('+') {
                            product_lc.contains(ex.as_str())
                        } else {
                            ex.split('+').all(|p| product_lc.contains(p))
                        }
                    })
                    && s.matcher.products.iter().any(|pat| {
                        if !pat.contains('+') {
                            product_lc.contains(pat.as_str())
                        } else {
                            pat.split('+').all(|p| product_lc.contains(p))
                        }
                    })
            });
            if matched {
                hits.push(r_idx);
            }
        }
        hits
    }
}

#[inline]
fn strip_symbol_copy(sym_lc: &str) -> &str {
    if let Some((base, suf)) = sym_lc.rsplit_once('_') {
        if !base.is_empty() && !suf.is_empty() && suf.bytes().all(|b| b.is_ascii_digit()) {
            return base;
        }
    }
    sym_lc
}

fn scan_single_contig<'a>(
    contig: &'a Contig,
    index: &RuleIndex<'a>,
    prod_cache: &mut FxHashMap<&'a str, Vec<usize>>,
    triggered: &mut Vec<bool>,
) -> ContigScanOut {
    if contig.genes.is_empty() || index.rules.is_empty() {
        return ContigScanOut {
            defense: Vec::new(),
            macsy: Vec::new(),
            bgc: Vec::new(),
        };
    }

    triggered.fill(false);
    for &r_idx in &index.always_run {
        triggered[r_idx] = true;
    }

    let mut any_triggered = !index.always_run.is_empty();
    for g in &contig.genes {
        let has_prod = !g.product_lc.is_empty() && g.product_lc != "hypothetical protein";
        if g.hmms.is_empty() && g.pfams.is_empty() && g.gene_symbol_lc.is_empty() && !has_prod {
            continue;
        }
        if !g.hmms.is_empty() {
            for hit in &g.hmms {
                if let Some(list) = index.exact_hmm_to_rules.get(&hit.profile_name_lc) {
                    for &r_idx in list {
                        if !triggered[r_idx] {
                            triggered[r_idx] = true;
                            any_triggered = true;
                        }
                    }
                }
                if !hit.profile_acc.is_empty() {
                    let acc_lc = hit.profile_acc.to_ascii_lowercase();
                    if let Some(list) = index.exact_hmm_to_rules.get(&acc_lc) {
                        for &r_idx in list {
                            if !triggered[r_idx] {
                                triggered[r_idx] = true;
                                any_triggered = true;
                            }
                        }
                    }
                }
            }
            for &r_idx in &index.hmm_rules {
                if !triggered[r_idx] {
                    triggered[r_idx] = true;
                    any_triggered = true;
                }
            }
        }
        for pf in &g.pfams {
            if let Some(list) = index.pfam_to_rules.get(pf) {
                for &r_idx in list {
                    triggered[r_idx] = true;
                    any_triggered = true;
                }
            }
        }
        if !g.gene_symbol_lc.is_empty() {
            let base = strip_symbol_copy(&g.gene_symbol_lc);
            if let Some(list) = index.symbol_to_rules.get(base) {
                for &r_idx in list {
                    triggered[r_idx] = true;
                    any_triggered = true;
                }
            }
            if base != g.gene_symbol_lc {
                if let Some(list) = index.symbol_to_rules.get(&g.gene_symbol_lc) {
                    for &r_idx in list {
                        triggered[r_idx] = true;
                        any_triggered = true;
                    }
                }
            }
        }
        if has_prod {
            let matched = prod_cache
                .entry(g.product_lc.as_str())
                .or_insert_with(|| index.match_product_rules(&g.product_lc));
            for &r_idx in matched.iter() {
                triggered[r_idx] = true;
                any_triggered = true;
            }
        }
    }

    if !any_triggered {
        return ContigScanOut {
            defense: Vec::new(),
            macsy: Vec::new(),
            bgc: Vec::new(),
        };
    }

    let mut def_cands = Vec::new();
    let mut msf_cands = Vec::new();
    let mut bgc_cands: Vec<(DetectedSystem, u64)> = Vec::new();

    for (r_idx, &is_trig) in triggered.iter().enumerate() {
        if !is_trig {
            continue;
        }
        let rule = index.rules[r_idx];
        let found = evaluate_rule_on_contig(contig, rule);
        if found.is_empty() {
            continue;
        }
        match rule.domain {
            SystemDomain::Defense => def_cands.extend(found),
            SystemDomain::MacSy => msf_cands.extend(found),
            SystemDomain::Bgc => {
                for sys in found {
                    bgc_cands.push((sys, rule.flank_bp));
                }
            }
        }
    }

    let defense = arbitrate_overlapping_systems(def_cands);
    let macsy = arbitrate_overlapping_systems(msf_cands);
    let bgc = merge_bgc_regions(contig, bgc_cands);

    ContigScanOut { defense, macsy, bgc }
}

/// Scans all contigs in parallel using `threads` workers, producing deterministic contig-ordered results.
pub fn scan_dataset(
    dataset: &GenomeDataset,
    rules: &[SystemRule],
    run_defense: bool,
    run_macsy: bool,
    run_bgc: bool,
    threads: usize,
) -> ScanResults {
    let active_rules: Vec<&SystemRule> = rules
        .iter()
        .filter(|r| match r.domain {
            SystemDomain::Defense => run_defense,
            SystemDomain::MacSy => run_macsy,
            SystemDomain::Bgc => run_bgc,
        })
        .collect();
    let index = RuleIndex::build(active_rules);
    let n_rules = index.rules.len();

    let n_contigs = dataset.contigs.len();
    let n_workers = threads.max(1).min(n_contigs.max(1));

    let per_contig: Vec<ContigScanOut> = if n_workers <= 1 || n_contigs <= 1 {
        let mut prod_cache: FxHashMap<&str, Vec<usize>> = FxHashMap::default();
        let mut triggered = vec![false; n_rules];
        dataset
            .contigs
            .iter()
            .map(|c| scan_single_contig(c, &index, &mut prod_cache, &mut triggered))
            .collect()
    } else {
        let next_idx = AtomicUsize::new(0);
        let mut buckets: Vec<Vec<(usize, ContigScanOut)>> = (0..n_workers).map(|_| Vec::new()).collect();
        std::thread::scope(|s| {
            for bucket in buckets.iter_mut() {
                let next_ref = &next_idx;
                let contigs = &dataset.contigs;
                let idx_ref = &index;
                s.spawn(move || {
                    let mut prod_cache: FxHashMap<&str, Vec<usize>> = FxHashMap::default();
                    let mut triggered = vec![false; n_rules];
                    loop {
                        let idx = next_ref.fetch_add(1, Ordering::Relaxed);
                        if idx >= contigs.len() {
                            break;
                        }
                        let res = scan_single_contig(&contigs[idx], idx_ref, &mut prod_cache, &mut triggered);
                        if !res.defense.is_empty() || !res.macsy.is_empty() || !res.bgc.is_empty() {
                            bucket.push((idx, res));
                        }
                    }
                });
            }
        });
        let mut flat: Vec<(usize, ContigScanOut)> = buckets.into_iter().flatten().collect();
        flat.sort_unstable_by_key(|(idx, _)| *idx);
        flat.into_iter().map(|(_, out)| out).collect()
    };

    let mut results = ScanResults::default();
    let mut def_counter = 0usize;
    let mut msf_counter = 0usize;

    for out in per_contig {
        for mut sys in out.defense {
            def_counter += 1;
            sys.sys_id = format!("{}_{}_{}", sys.contig, sys.subtype, def_counter);
            results.defense_systems.push(sys);
        }
        for mut sys in out.macsy {
            msf_counter += 1;
            sys.sys_id = format!("{}_{}_{}", sys.contig, sys.system_type, msf_counter);
            results.macsy_systems.push(sys);
        }
        results.bgc_regions.extend(out.bgc);
    }

    results
}
