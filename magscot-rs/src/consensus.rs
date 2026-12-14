use std::cmp::Ordering;
use std::collections::{BinaryHeap, HashMap};
use std::thread;

use crate::io::{ContigIndex, InputBin, SummaryRow};
use crate::markers::{BinScore, ContigMarkers, MarkerModel};

/// Floating-point tolerance for `min_score` and `max_contamination` threshold comparisons
/// so exact fractional boundaries (e.g., 29/58 = 0.4999999999999998 in IEEE-754) are not dropped.
const SCORE_EPS: f64 = 1e-9;

/// Configuration for the MAGScoT consensus bin refinement engine.
#[derive(Debug, Clone)]
pub struct ConsensusConfig {
    pub weight_c: f64,
    pub weight_x: f64,
    pub min_score: f64,
    pub max_contamination: f64,
    pub min_size_bp: u64,
    pub min_markers: usize,
    pub min_sharing: f64,
    pub max_iterations: usize,
    pub refine: bool,
    pub prefix: String,
    pub threads: usize,
}

/// Telemetry counters produced by one consensus run.
#[derive(Debug, Clone, Default)]
pub struct ConsensusStats {
    pub input_bins: usize,
    pub dedup_input_bins: usize,
    pub merge_iterations_run: usize,
    pub merged_candidates_added: usize,
    pub total_candidates: usize,
    pub selected_bins: usize,
    pub selected_input: usize,
    pub selected_merged: usize,
    pub selected_subtracted: usize,
    pub total_refined_dropped: usize,
    pub rescored_events: usize,
}

/// Output of the consensus engine.
#[derive(Debug)]
pub struct ConsensusOutput {
    pub bin_names: Vec<String>,
    /// `(contig_id, bin_slot_index)` for FASTA extraction.
    pub contig_slots: Vec<(u32, usize)>,
    /// `(contig_id, bin_name)` for TSV output.
    pub assignments: Vec<(u32, String)>,
    pub summary: Vec<SummaryRow>,
    pub stats: ConsensusStats,
}

#[derive(Debug, Clone)]
struct Candidate {
    contigs: Vec<u32>,
    total_bp: u64,
    binner_mask: u64,
    is_merged: bool,
    merge_iter: u8,
    source_label: String,
    score: BinScore,
    version: u32,
    excluded: bool,
    was_subtracted: bool,
}

/// Priority-queue entry ordered by MAGScoT tie-breaking rules:
/// higher score -> higher completeness -> fewer contigs -> original before merged -> lower id.
#[derive(Debug, Clone, Copy)]
struct HeapEntry {
    score_bits: i64,
    comp_bits: i64,
    n_contigs: u32,
    is_merged: bool,
    cand_id: u32,
    version: u32,
}

impl HeapEntry {
    fn from_candidate(cand_id: usize, c: &Candidate) -> Self {
        Self {
            score_bits: (c.score.score * 1e9).round() as i64,
            comp_bits: (c.score.completeness * 1e9).round() as i64,
            n_contigs: c.contigs.len() as u32,
            is_merged: c.is_merged,
            cand_id: cand_id as u32,
            version: c.version,
        }
    }
}

impl PartialEq for HeapEntry {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}
impl Eq for HeapEntry {}

impl PartialOrd for HeapEntry {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for HeapEntry {
    fn cmp(&self, other: &Self) -> Ordering {
        self.score_bits
            .cmp(&other.score_bits)
            .then_with(|| self.comp_bits.cmp(&other.comp_bits))
            .then_with(|| other.n_contigs.cmp(&self.n_contigs))
            .then_with(|| other.is_merged.cmp(&self.is_merged))
            .then_with(|| other.cand_id.cmp(&self.cand_id))
    }
}

/// Compact CSR inverted index `contig_id -> &[bin_id]`.
struct ContigToBinsCsr {
    offsets: Vec<u32>,
    bins: Vec<u32>,
}

impl ContigToBinsCsr {
    fn build(num_contigs: usize, bins: &[Candidate], only_marker_contigs: Option<&ContigMarkers>) -> Self {
        let mut counts = vec![0u32; num_contigs];
        for (bid, c) in bins.iter().enumerate() {
            if c.excluded {
                continue;
            }
            let _ = bid;
            for &cid in &c.contigs {
                if let Some(cm) = only_marker_contigs {
                    if cm.markers_of(cid).is_empty() {
                        continue;
                    }
                }
                counts[cid as usize] += 1;
            }
        }
        let mut offsets = Vec::with_capacity(num_contigs + 1);
        let mut sum = 0u32;
        offsets.push(0);
        for &cnt in &counts {
            sum += cnt;
            offsets.push(sum);
        }
        let mut cursor = offsets[..num_contigs].to_vec();
        let mut flat = vec![0u32; sum as usize];
        for (bid, c) in bins.iter().enumerate() {
            if c.excluded {
                continue;
            }
            for &cid in &c.contigs {
                if let Some(cm) = only_marker_contigs {
                    if cm.markers_of(cid).is_empty() {
                        continue;
                    }
                }
                let pos = cursor[cid as usize] as usize;
                flat[pos] = bid as u32;
                cursor[cid as usize] += 1;
            }
        }
        Self {
            offsets,
            bins: flat,
        }
    }

    #[inline]
    fn bins_of(&self, cid: u32) -> &[u32] {
        let start = self.offsets[cid as usize] as usize;
        let end = self.offsets[cid as usize + 1] as usize;
        &self.bins[start..end]
    }
}

#[inline]
fn splitmix64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9E37_79B9_7F4A_7C15);
    x = (x ^ (x >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    x ^ (x >> 31)
}

fn hash_contigs(contigs: &[u32]) -> u64 {
    let mut h = splitmix64(contigs.len() as u64);
    for &c in contigs {
        h = splitmix64(h ^ splitmix64(c as u64));
    }
    h
}

fn union_sorted(a: &[u32], b: &[u32]) -> Vec<u32> {
    let mut out = Vec::with_capacity(a.len() + b.len());
    let (mut i, mut j) = (0, 0);
    while i < a.len() && j < b.len() {
        match a[i].cmp(&b[j]) {
            Ordering::Less => {
                out.push(a[i]);
                i += 1;
            }
            Ordering::Greater => {
                out.push(b[j]);
                j += 1;
            }
            Ordering::Equal => {
                out.push(a[i]);
                i += 1;
                j += 1;
            }
        }
    }
    out.extend_from_slice(&a[i..]);
    out.extend_from_slice(&b[j..]);
    out
}

fn binner_bit(binner_idx: u16) -> u64 {
    if binner_idx < 64 {
        1u64 << binner_idx
    } else {
        0
    }
}

/// Runs MAGScoT-style iterative cross-binner merging, greedy selection with dynamic
/// incremental re-scoring, and optional single-contig pruning (`--refine`).
pub fn run_consensus(
    input_bins: Vec<InputBin>,
    num_binners: usize,
    contigs: &ContigIndex,
    model: &MarkerModel,
    contig_markers: &ContigMarkers,
    cfg: &ConsensusConfig,
) -> ConsensusOutput {
    let mut stats = ConsensusStats {
        input_bins: input_bins.len(),
        ..ConsensusStats::default()
    };

    // 1. Deduplicate identical input bins while retaining provenance.
    let mut candidates: Vec<Candidate> = Vec::with_capacity(input_bins.len());
    let mut hash_buckets: HashMap<u64, Vec<usize>> = HashMap::with_capacity(input_bins.len() * 2);

    for ib in input_bins {
        if ib.contigs.is_empty() {
            continue;
        }
        let h = hash_contigs(&ib.contigs);
        let entry = hash_buckets.entry(h).or_default();
        if let Some(&existing_idx) = entry
            .iter()
            .find(|&&idx| candidates[idx].contigs == ib.contigs)
        {
            candidates[existing_idx].binner_mask |= binner_bit(ib.binner_idx);
            continue;
        }
        let idx = candidates.len();
        entry.push(idx);
        candidates.push(Candidate {
            contigs: ib.contigs,
            total_bp: ib.total_bp,
            binner_mask: binner_bit(ib.binner_idx),
            is_merged: false,
            merge_iter: 0,
            source_label: ib.name,
            score: BinScore::default(),
            version: 0,
            excluded: false,
            was_subtracted: false,
        });
    }
    stats.dedup_input_bins = candidates.len();
    let num_input_cands = candidates.len();

    // 2. Parallel initial scoring of all deduplicated input bins.
    score_slice_parallel(&mut candidates, model, contig_markers, cfg);

    // 3. Iterative cross-binner bin merging (building hybrid candidate bins).
    let effective_iters = if num_binners <= 1 {
        0
    } else {
        cfg.max_iterations.min(num_binners - 1)
    };

    // Scale min_markers gracefully when the marker set has fewer markers than default 25.
    let min_markers_eff = cfg.min_markers.min(model.num_markers.max(1));

    if effective_iters > 0 && num_input_cands > 1 {
        // Index only marker-bearing contigs across original input bins for fast overlap lookup.
        let marker_index = ContigToBinsCsr::build(
            contigs.names.len(),
            &candidates[..num_input_cands],
            Some(contig_markers),
        );

        let mut seed_range_start = 0usize;
        let mut seed_range_end = num_input_cands;

        for it in 1..=effective_iters {
            let seeds: Vec<usize> = (seed_range_start..seed_range_end)
                .filter(|&idx| {
                    let c = &candidates[idx];
                    (c.score.unique_markers as usize) >= min_markers_eff
                        && c.score.contamination <= cfg.max_contamination.max(0.5) + SCORE_EPS
                })
                .collect();

            if seeds.is_empty() {
                break;
            }
            stats.merge_iterations_run = it;

            let merge_pairs = find_improving_merges_parallel(
                &seeds,
                &candidates,
                num_input_cands,
                &marker_index,
                model,
                contig_markers,
                min_markers_eff,
                cfg,
            );

            if merge_pairs.is_empty() {
                break;
            }

            let new_start = candidates.len();
            for (seed_idx, other_idx, union_score) in merge_pairs {
                let merged_contigs =
                    union_sorted(&candidates[seed_idx].contigs, &candidates[other_idx].contigs);
                let h = hash_contigs(&merged_contigs);
                let entry = hash_buckets.entry(h).or_default();
                if entry
                    .iter()
                    .any(|&idx| candidates[idx].contigs == merged_contigs)
                {
                    continue;
                }
                let total_bp: u64 = merged_contigs
                    .iter()
                    .map(|&c| contigs.lengths[c as usize] as u64)
                    .sum();
                let mask = candidates[seed_idx].binner_mask | candidates[other_idx].binner_mask;
                let label = format!(
                    "merge{}:({}+{})",
                    it, candidates[seed_idx].source_label, candidates[other_idx].source_label
                );
                let idx = candidates.len();
                entry.push(idx);
                candidates.push(Candidate {
                    contigs: merged_contigs,
                    total_bp,
                    binner_mask: mask,
                    is_merged: true,
                    merge_iter: it as u8,
                    source_label: label,
                    score: union_score,
                    version: 0,
                    excluded: false,
                    was_subtracted: false,
                });
                stats.merged_candidates_added += 1;
            }

            if candidates.len() == new_start {
                break;
            }
            seed_range_start = new_start;
            seed_range_end = candidates.len();
        }
    }

    stats.total_candidates = candidates.len();

    // 4. Filter candidates whose upper bound (completeness * w_c) or size can never pass.
    for c in &mut candidates {
        if c.total_bp < cfg.min_size_bp
            || (cfg.weight_c * c.score.completeness) < cfg.min_score - SCORE_EPS
        {
            c.excluded = true;
        }
    }

    // Build reverse index over all surviving candidates for dynamic incremental re-scoring.
    let contig_to_cands = ContigToBinsCsr::build(contigs.names.len(), &candidates, None);

    // Initialize max-heap with all currently eligible candidates.
    let mut heap: BinaryHeap<HeapEntry> = BinaryHeap::with_capacity(candidates.len());
    for (idx, c) in candidates.iter().enumerate() {
        if !c.excluded
            && c.score.score >= cfg.min_score - SCORE_EPS
            && c.score.contamination <= cfg.max_contamination + SCORE_EPS
        {
            heap.push(HeapEntry::from_candidate(idx, c));
        }
    }

    // 5. Greedy selection with dynamic incremental re-scoring and optional `--refine`.
    let mut assigned = vec![false; contigs.names.len()];
    let mut counts = vec![0u16; model.num_markers];
    let mut touched = Vec::with_capacity(model.num_markers);

    let mut cand_stamp = vec![0u32; candidates.len()];
    let mut stamp_epoch: u32 = 0;
    let mut affected: Vec<usize> = Vec::new();

    let mut bin_names: Vec<String> = Vec::new();
    let mut contig_slots: Vec<(u32, usize)> = Vec::new();
    let mut assignments: Vec<(u32, String)> = Vec::new();
    let mut summary: Vec<SummaryRow> = Vec::new();

    while let Some(top) = heap.pop() {
        let cand_id = top.cand_id as usize;
        if candidates[cand_id].excluded || candidates[cand_id].version != top.version {
            continue;
        }
        if candidates[cand_id].score.score < cfg.min_score - SCORE_EPS {
            break;
        }
        if candidates[cand_id].score.contamination > cfg.max_contamination + SCORE_EPS
            || candidates[cand_id].total_bp < cfg.min_size_bp
        {
            continue;
        }

        // Extract winning candidate's contigs and optionally run single-contig refinement.
        let mut chosen_contigs = std::mem::take(&mut candidates[cand_id].contigs);
        candidates[cand_id].excluded = true;

        let (refined_dropped, final_score) = if cfg.refine {
            model.refine_contigs(
                &mut chosen_contigs,
                &contigs.lengths,
                contig_markers,
                cfg.weight_c,
                cfg.weight_x,
                cfg.min_size_bp,
                &mut counts,
                &mut touched,
            )
        } else {
            (0, candidates[cand_id].score)
        };

        let final_bp: u64 = chosen_contigs
            .iter()
            .map(|&c| contigs.lengths[c as usize] as u64)
            .sum();

        if chosen_contigs.is_empty()
            || final_bp < cfg.min_size_bp
            || final_score.score < cfg.min_score - SCORE_EPS
            || final_score.contamination > cfg.max_contamination + SCORE_EPS
        {
            continue;
        }

        let slot = bin_names.len();
        let bin_name = format!("{}_{:04}", cfg.prefix, slot + 1);
        bin_names.push(bin_name.clone());

        stats.selected_bins += 1;
        stats.total_refined_dropped += refined_dropped;
        if candidates[cand_id].is_merged {
            stats.selected_merged += 1;
        } else {
            stats.selected_input += 1;
        }
        if candidates[cand_id].was_subtracted {
            stats.selected_subtracted += 1;
        }

        let dom_name = model
            .domain_names
            .get(final_score.domain_idx as usize)
            .cloned()
            .unwrap_or_else(|| "Unknown".to_string());
        let source_kind = if candidates[cand_id].is_merged {
            format!("merged_it{}", candidates[cand_id].merge_iter)
        } else {
            "input".to_string()
        };

        summary.push(SummaryRow {
            bin_id: bin_name.clone(),
            domain: dom_name,
            completeness_pct: final_score.completeness * 100.0,
            contamination_pct: final_score.contamination * 100.0,
            score_pct: final_score.score * 100.0,
            q5_pct: final_score.q5 * 100.0,
            n_contigs: chosen_contigs.len(),
            total_bp: final_bp,
            unique_markers: final_score.unique_markers,
            total_markers: final_score.total_markers,
            source_kind,
            source_label: candidates[cand_id].source_label.clone(),
            refined_dropped,
        });

        // Commit winning contigs and collect affected remaining candidates.
        stamp_epoch = stamp_epoch.wrapping_add(1);
        if stamp_epoch == 0 {
            cand_stamp.fill(0);
            stamp_epoch = 1;
        }
        affected.clear();

        for &cid in &chosen_contigs {
            assigned[cid as usize] = true;
            contig_slots.push((cid, slot));
            assignments.push((cid, bin_name.clone()));

            for &other_cand in contig_to_cands.bins_of(cid) {
                let oc = other_cand as usize;
                if !candidates[oc].excluded && cand_stamp[oc] != stamp_epoch {
                    cand_stamp[oc] = stamp_epoch;
                    affected.push(oc);
                }
            }
        }

        // Dynamically re-score affected candidates after removing assigned contigs.
        for &oc in &affected {
            let c = &mut candidates[oc];
            let prev_len = c.contigs.len();
            c.contigs.retain(|&cid| !assigned[cid as usize]);
            if c.contigs.len() == prev_len {
                continue;
            }
            c.was_subtracted = true;
            if c.contigs.is_empty() {
                c.excluded = true;
                continue;
            }
            c.total_bp = c
                .contigs
                .iter()
                .map(|&cid| contigs.lengths[cid as usize] as u64)
                .sum();
            if c.total_bp < cfg.min_size_bp {
                c.excluded = true;
                c.contigs.clear();
                continue;
            }
            c.score = model.score_contigs(
                &c.contigs,
                contig_markers,
                cfg.weight_c,
                cfg.weight_x,
                &mut counts,
                &mut touched,
            );
            stats.rescored_events += 1;

            if (cfg.weight_c * c.score.completeness) < cfg.min_score - SCORE_EPS {
                c.excluded = true;
                c.contigs.clear();
                continue;
            }

            c.version = c.version.wrapping_add(1);
            if c.score.score >= cfg.min_score - SCORE_EPS
                && c.score.contamination <= cfg.max_contamination + SCORE_EPS
            {
                heap.push(HeapEntry::from_candidate(oc, c));
            }
        }
    }

    ConsensusOutput {
        bin_names,
        contig_slots,
        assignments,
        summary,
        stats,
    }
}

fn score_slice_parallel(
    candidates: &mut [Candidate],
    model: &MarkerModel,
    contig_markers: &ContigMarkers,
    cfg: &ConsensusConfig,
) {
    let n_threads = cfg.threads.max(1).min(candidates.len().max(1));
    if n_threads <= 1 || candidates.len() < 64 {
        let mut counts = vec![0u16; model.num_markers];
        let mut touched = Vec::with_capacity(model.num_markers);
        for c in candidates.iter_mut() {
            c.score = model.score_contigs(
                &c.contigs,
                contig_markers,
                cfg.weight_c,
                cfg.weight_x,
                &mut counts,
                &mut touched,
            );
        }
        return;
    }

    let chunk_size = (candidates.len() + n_threads - 1) / n_threads;
    thread::scope(|s| {
        for chunk in candidates.chunks_mut(chunk_size) {
            s.spawn(move || {
                let mut counts = vec![0u16; model.num_markers];
                let mut touched = Vec::with_capacity(model.num_markers);
                for c in chunk.iter_mut() {
                    c.score = model.score_contigs(
                        &c.contigs,
                        contig_markers,
                        cfg.weight_c,
                        cfg.weight_x,
                        &mut counts,
                        &mut touched,
                    );
                }
            });
        }
    });
}

fn find_improving_merges_parallel(
    seeds: &[usize],
    candidates: &[Candidate],
    num_input_cands: usize,
    marker_index: &ContigToBinsCsr,
    model: &MarkerModel,
    contig_markers: &ContigMarkers,
    min_markers_eff: usize,
    cfg: &ConsensusConfig,
) -> Vec<(usize, usize, BinScore)> {
    let n_threads = cfg.threads.max(1).min(seeds.len().max(1));
    let chunk_size = (seeds.len() + n_threads - 1) / n_threads;

    let per_thread: Vec<Vec<(usize, usize, BinScore)>> = if n_threads <= 1 || seeds.len() < 16 {
        vec![eval_merge_seeds(
            seeds,
            candidates,
            num_input_cands,
            marker_index,
            model,
            contig_markers,
            min_markers_eff,
            cfg,
        )]
    } else {
        thread::scope(|s| {
            let mut handles = Vec::with_capacity(n_threads);
            for chunk in seeds.chunks(chunk_size) {
                handles.push(s.spawn(move || {
                    eval_merge_seeds(
                        chunk,
                        candidates,
                        num_input_cands,
                        marker_index,
                        model,
                        contig_markers,
                        min_markers_eff,
                        cfg,
                    )
                }));
            }
            handles.into_iter().map(|h| h.join().unwrap()).collect()
        })
    };

    // Deduplicate unordered pairs `(a, b)` deterministically.
    let mut combined: Vec<(usize, usize, BinScore)> = per_thread.into_iter().flatten().collect();
    combined.sort_unstable_by(|x, y| {
        let px = (x.0.min(x.1), x.0.max(x.1));
        let py = (y.0.min(y.1), y.0.max(y.1));
        px.cmp(&py)
    });
    combined.dedup_by(|x, y| {
        (x.0.min(x.1), x.0.max(x.1)) == (y.0.min(y.1), y.0.max(y.1))
    });
    combined
}

fn eval_merge_seeds(
    seeds: &[usize],
    candidates: &[Candidate],
    num_input_cands: usize,
    marker_index: &ContigToBinsCsr,
    model: &MarkerModel,
    contig_markers: &ContigMarkers,
    min_markers_eff: usize,
    cfg: &ConsensusConfig,
) -> Vec<(usize, usize, BinScore)> {
    let mut results = Vec::new();
    let mut counts = vec![0u16; model.num_markers];
    let mut touched = Vec::with_capacity(model.num_markers);

    // Per-other-bin distinct shared marker tracking with O(1) epoch stamps.
    let mut bin_seen_epoch = vec![0u32; num_input_cands];
    let mut bin_shared_markers = vec![0u16; num_input_cands];
    let mut marker_bin_epoch = vec![0u32; num_input_cands * model.num_markers.max(1)];
    let mut touched_others: Vec<usize> = Vec::new();
    let mut epoch: u32 = 0;

    for &seed_idx in seeds {
        let seed = &candidates[seed_idx];
        let seed_dom = seed.score.domain_idx as usize;
        let wmap = &model.domain_weights[seed_dom];

        epoch = epoch.wrapping_add(1);
        if epoch == 0 {
            bin_seen_epoch.fill(0);
            marker_bin_epoch.fill(0);
            epoch = 1;
        }
        touched_others.clear();

        // Walk marker-bearing contigs in `seed` and count distinct shared domain markers per overlapping input bin.
        for &cid in &seed.contigs {
            let ms = contig_markers.markers_of(cid);
            if ms.is_empty() {
                continue;
            }
            let others = marker_index.bins_of(cid);
            if others.is_empty() {
                continue;
            }
            for &mid in ms {
                if wmap[mid as usize] <= 0.0 {
                    continue;
                }
                let m_base = (mid as usize) * num_input_cands;
                for &other_u32 in others {
                    let other_idx = other_u32 as usize;
                    if other_idx == seed_idx {
                        continue;
                    }
                    // Require disjoint binner sets so merges combine distinct binners.
                    if (seed.binner_mask & candidates[other_idx].binner_mask) != 0 {
                        continue;
                    }
                    // On iteration 1 (input x input), evaluate each unordered pair once when both could be seeds.
                    if !seed.is_merged
                        && other_idx < seed_idx
                        && (candidates[other_idx].score.unique_markers as usize) >= min_markers_eff
                        && candidates[other_idx].score.contamination
                            <= cfg.max_contamination.max(0.5) + SCORE_EPS
                    {
                        continue;
                    }

                    if bin_seen_epoch[other_idx] != epoch {
                        bin_seen_epoch[other_idx] = epoch;
                        bin_shared_markers[other_idx] = 0;
                        touched_others.push(other_idx);
                    }
                    let mb_slot = m_base + other_idx;
                    if marker_bin_epoch[mb_slot] != epoch {
                        marker_bin_epoch[mb_slot] = epoch;
                        bin_shared_markers[other_idx] =
                            bin_shared_markers[other_idx].saturating_add(1);
                    }
                }
            }
        }

        for &other_idx in &touched_others {
            let shared = bin_shared_markers[other_idx] as usize;
            if shared < min_markers_eff {
                continue;
            }
            let other = &candidates[other_idx];
            let denom = seed.score.unique_markers.min(other.score.unique_markers).max(1) as f64;
            if (shared as f64 / denom) < cfg.min_sharing {
                continue;
            }

            let union_score = model.score_union_sorted(
                &seed.contigs,
                &other.contigs,
                contig_markers,
                cfg.weight_c,
                cfg.weight_x,
                &mut counts,
                &mut touched,
            );

            let best_parent = seed.score.score.max(other.score.score);
            if union_score.score > best_parent + 1e-9
                && union_score.contamination <= cfg.max_contamination + SCORE_EPS
            {
                results.push((seed_idx, other_idx, union_score));
            }
        }
    }

    results
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::BTreeMap;

    fn make_4_marker_model() -> MarkerModel {
        let mut sets = BTreeMap::new();
        sets.insert(
            "Bacteria".to_string(),
            vec![
                vec!["M1".to_string()],
                vec!["M2".to_string()],
                vec!["M3".to_string()],
                vec!["M4".to_string()],
            ],
        );
        MarkerModel::from_marker_sets(&sets)
    }

    fn make_contigs(n: usize, len: u32) -> ContigIndex {
        let mut names = Vec::with_capacity(n);
        let mut lengths = Vec::with_capacity(n);
        let mut name_to_id = HashMap::new();
        for i in 0..n {
            let nm = format!("ctg_{}", i);
            name_to_id.insert(nm.clone(), i as u32);
            names.push(nm);
            lengths.push(len);
        }
        ContigIndex {
            names,
            lengths,
            name_to_id,
            is_fasta: false,
        }
    }

    #[test]
    fn test_cross_binner_merge_improves_completeness() {
        let model = make_4_marker_model();
        let m = |s: &str| model.lookup_marker(s).unwrap();
        let contigs = make_contigs(4, 100_000);
        // Genome A spans contigs 0..4 with markers M1..M4.
        // Binner 0 has {0, 1, 2} (C=0.75); Binner 1 has {1, 2, 3} (C=0.75).
        // Shared markers = {M2, M3} (2/3 = 0.67). Union {0,1,2,3} has C=1.0, X=0.0!
        let cm = ContigMarkers::from_per_contig(
            4,
            vec![vec![m("M1")], vec![m("M2")], vec![m("M3")], vec![m("M4")]],
        );
        let inputs = vec![
            InputBin {
                binner_idx: 0,
                name: "b0:bin1".to_string(),
                contigs: vec![0, 1, 2],
                total_bp: 300_000,
            },
            InputBin {
                binner_idx: 1,
                name: "b1:bin1".to_string(),
                contigs: vec![1, 2, 3],
                total_bp: 300_000,
            },
        ];
        let cfg = ConsensusConfig {
            weight_c: 1.0,
            weight_x: 0.5,
            min_score: 0.5,
            max_contamination: 1.0,
            min_size_bp: 0,
            min_markers: 2,
            min_sharing: 0.5,
            max_iterations: 2,
            refine: false,
            prefix: "magscot_rs".to_string(),
            threads: 2,
        };
        let out = run_consensus(inputs, 2, &contigs, &model, &cm, &cfg);
        assert_eq!(out.summary.len(), 1);
        assert_eq!(out.summary[0].n_contigs, 4);
        assert!((out.summary[0].completeness_pct - 100.0).abs() < 1e-6);
        assert!((out.summary[0].contamination_pct - 0.0).abs() < 1e-6);
        assert_eq!(out.stats.selected_merged, 1);
    }

    #[test]
    fn test_dynamic_rescoring_decontaminates_second_bin() {
        let model = make_4_marker_model();
        let m = |s: &str| model.lookup_marker(s).unwrap();
        let contigs = make_contigs(8, 100_000);
        // Genome A: contigs 0..4 (M1..M4). Genome B: contigs 4..8 (M1..M4).
        // Binner 0 has clean Genome A {0,1,2,3} (C=1.0, X=0.0).
        // Binner 1 has chimeric bin {0,1, 4,5,6,7} (C=1.0, X=0.50 -> Q5 = -1.50!).
        // Once Genome A is selected and contigs {0,1} are subtracted, Binner 1's bin becomes
        // {4,5,6,7} (C=1.0, X=0.0 -> Q5 = 1.00) and must be rescued by dynamic re-scoring!
        let cm = ContigMarkers::from_per_contig(
            8,
            vec![
                vec![m("M1")],
                vec![m("M2")],
                vec![m("M3")],
                vec![m("M4")],
                vec![m("M1")],
                vec![m("M2")],
                vec![m("M3")],
                vec![m("M4")],
            ],
        );
        let inputs = vec![
            InputBin {
                binner_idx: 0,
                name: "b0:cleanA".to_string(),
                contigs: vec![0, 1, 2, 3],
                total_bp: 400_000,
            },
            InputBin {
                binner_idx: 1,
                name: "b1:chimB".to_string(),
                contigs: vec![0, 1, 4, 5, 6, 7],
                total_bp: 600_000,
            },
        ];
        let cfg = ConsensusConfig {
            weight_c: 1.0,
            weight_x: 5.0,
            min_score: 0.5,
            max_contamination: 0.1,
            min_size_bp: 0,
            min_markers: 2,
            min_sharing: 0.8,
            max_iterations: 1,
            refine: false,
            prefix: "magscot_rs".to_string(),
            threads: 1,
        };
        let out = run_consensus(inputs, 2, &contigs, &model, &cm, &cfg);
        assert_eq!(out.summary.len(), 2);
        assert_eq!(out.stats.selected_subtracted, 1);
        assert!((out.summary[1].completeness_pct - 100.0).abs() < 1e-6);
        assert!((out.summary[1].contamination_pct - 0.0).abs() < 1e-6);
    }

    #[test]
    fn test_refine_releases_contaminant_to_true_genome() {
        let model = make_4_marker_model();
        let m = |s: &str| model.lookup_marker(s).unwrap();
        let mut contigs = make_contigs(8, 100_000);
        // Contig 4 is a smaller contaminating fragment in Bin 0, so --refine drops contig 4
        // rather than contig 0 and releases it back for Bin 1.
        contigs.lengths[4] = 20_000;
        let cm = ContigMarkers::from_per_contig(
            8,
            vec![
                vec![m("M1")],
                vec![m("M2")],
                vec![m("M3")],
                vec![m("M4")],
                vec![m("M1")],
                vec![m("M2")],
                vec![m("M3")],
                vec![m("M4")],
            ],
        );
        let inputs = vec![
            InputBin {
                binner_idx: 0,
                name: "b0:binA".to_string(),
                contigs: vec![0, 1, 2, 3, 4],
                total_bp: 420_000,
            },
            InputBin {
                binner_idx: 1,
                name: "b1:binB".to_string(),
                contigs: vec![4, 5, 6],
                total_bp: 220_000,
            },
        ];
        let cfg = ConsensusConfig {
            weight_c: 1.0,
            weight_x: 0.5,
            min_score: 0.5,
            max_contamination: 1.0,
            min_size_bp: 0,
            min_markers: 2,
            min_sharing: 0.8,
            max_iterations: 0,
            refine: true,
            prefix: "magscot_rs".to_string(),
            threads: 1,
        };
        let out = run_consensus(inputs, 2, &contigs, &model, &cm, &cfg);
        assert_eq!(out.summary.len(), 2);
        assert_eq!(out.summary[0].refined_dropped, 1);
        assert_eq!(out.summary[0].n_contigs, 4);
        // Bin 1 kept contig 4 because Bin 0 released it!
        assert_eq!(out.summary[1].n_contigs, 3);
        assert!((out.summary[1].completeness_pct - 75.0).abs() < 1e-6);
    }

    #[test]
    fn test_exact_50pct_58_marker_sets_not_dropped() {
        // Production CheckM1 Bacteria model has 58 collocated sets; summing 1.0/58.0 29 times
        // evaluates to 0.4999999999999998 in IEEE-754 f64 and must still pass min_score = 0.5.
        let mut sets = std::collections::BTreeMap::new();
        let bacteria_sets: Vec<Vec<String>> = (0..58)
            .map(|i| vec![format!("B{:03}", i)])
            .collect();
        sets.insert("Bacteria".to_string(), bacteria_sets);
        let model = MarkerModel::from_marker_sets(&sets);

        // Two bins: bin_exact has 29/58 markers (50.0%), bin_below has 28/58 markers (48.28%).
        let contigs = make_contigs(57, 10_000);
        let mut per_contig = Vec::with_capacity(57);
        for i in 0..29 {
            per_contig.push(vec![model.lookup_marker(&format!("B{:03}", i)).unwrap()]);
        }
        for i in 0..28 {
            per_contig.push(vec![model.lookup_marker(&format!("B{:03}", i)).unwrap()]);
        }
        let cm = ContigMarkers::from_per_contig(57, per_contig);

        let inputs = vec![
            InputBin {
                binner_idx: 0,
                name: "b0:exact50".to_string(),
                contigs: (0..29u32).collect(),
                total_bp: 290_000,
            },
            InputBin {
                binner_idx: 0,
                name: "b0:below50".to_string(),
                contigs: (29..57u32).collect(),
                total_bp: 280_000,
            },
        ];
        let cfg = ConsensusConfig {
            weight_c: 1.0,
            weight_x: 0.5,
            min_score: 0.5,
            max_contamination: 0.1,
            min_size_bp: 0,
            min_markers: 1,
            min_sharing: 0.5,
            max_iterations: 0,
            refine: false,
            prefix: "magscot_rs".to_string(),
            threads: 1,
        };
        let out = run_consensus(inputs, 1, &contigs, &model, &cm, &cfg);
        assert_eq!(out.summary.len(), 1, "exact 29/58 bin must be kept and 28/58 dropped");
        assert_eq!(out.summary[0].source_label, "b0:exact50");
        assert!((out.summary[0].completeness_pct - 50.0).abs() < 1e-9);
    }
}
