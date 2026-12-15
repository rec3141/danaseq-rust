use std::cmp::{Ordering, Reverse};
use std::collections::{BinaryHeap, HashMap};
use std::thread;

use crate::io::{ContigIndex, InputBin};
use crate::markers::{CheckmScore, ContigMarkers, MarkerModel};

/// Configuration parameters for `binette-rs`.
#[derive(Debug, Clone)]
pub struct BinetteConfig {
    pub min_input_bp: u64,
    pub min_bp: u64,
    pub min_q5: f64,
    pub synth_min_q5: f64,
    pub synth_max_contam: f64,
    pub min_overlap_bp: u64,
    pub min_overlap_jaccard: f64,
    pub min_consensus_frac: f64,
    pub prefer_smaller_on_q5_tie: bool,
    pub threads: usize,
}

impl Default for BinetteConfig {
    fn default() -> Self {
        Self {
            min_input_bp: 50_000,
            min_bp: 200_000,
            min_q5: 20.0,
            synth_min_q5: 50.0,
            synth_max_contam: 15.0,
            min_overlap_bp: 50_000,
            min_overlap_jaccard: 0.05,
            min_consensus_frac: 0.50,
            prefer_smaller_on_q5_tie: false,
            threads: 1,
        }
    }
}

/// Returns the minimum binner vote count `ceil(k * frac)` (at least 2, at most `k`) for consensus synthesis.
pub fn min_consensus_votes(k_binners: usize, min_consensus_frac: f64) -> usize {
    if k_binners <= 2 {
        return k_binners;
    }
    let raw = ((k_binners as f64) * min_consensus_frac - 1e-9).ceil();
    let votes = if raw.is_finite() && raw > 2.0 {
        raw as usize
    } else {
        2
    };
    votes.min(k_binners)
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CandidateKind {
    Input,
    Intersect,
    Union,
    Diff,
    Consensus,
    ConsensusStrict,
    Bridge,
}

impl CandidateKind {
    pub fn as_str(&self) -> &'static str {
        match self {
            CandidateKind::Input => "input",
            CandidateKind::Intersect => "intersect",
            CandidateKind::Union => "union",
            CandidateKind::Diff => "diff",
            CandidateKind::Consensus => "consensus",
            CandidateKind::ConsensusStrict => "consensus_maj",
            CandidateKind::Bridge => "bridge",
        }
    }

    /// Tie-break priority among candidates with equal CheckM1 Q5, contamination, and consensus
    /// agreement support: majority consensus (`>= ceil(K/2)`) preserves contigs missed by a single
    /// higher-cutoff binner while avoiding single-binner bloat, ahead of weaker consensus, input,
    /// and unanimous intersection.
    pub fn tie_priority(&self) -> u8 {
        match self {
            CandidateKind::ConsensusStrict => 5,
            CandidateKind::Consensus => 4,
            CandidateKind::Input => 3,
            CandidateKind::Intersect => 2,
            CandidateKind::Bridge | CandidateKind::Diff | CandidateKind::Union => 0,
        }
    }
}

#[derive(Debug, Clone)]
pub struct SelectedBin {
    pub bin_id: String,
    pub origin_kind: CandidateKind,
    pub was_subtracted: bool,
    pub contigs: Vec<u32>,
    pub total_bp: u64,
    pub n50: u32,
    pub domain: String,
    pub completeness: f64,
    pub contamination: f64,
    pub q5: f64,
    pub maj_bp_frac: f64,
    pub mean_agree_frac: f64,
}

#[derive(Debug, Clone, Default)]
pub struct RunStats {
    pub n_input_bins_loaded: usize,
    pub n_overlap_pairs: usize,
    pub n_candidates_generated: usize,
    pub n_candidates_deduped: usize,
    pub n_candidates_retained: usize,
    pub n_selected_bins: usize,
    pub selected_by_kind: HashMap<String, usize>,
    pub n_selected_subtracted: usize,
}

#[inline]
fn splitmix64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9e37_79b9_7f4a_7c15);
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^ (x >> 31)
}

#[inline]
fn contig_hash_pair(cid: u32) -> (u64, u64) {
    let x = cid as u64;
    let h1 = splitmix64(x);
    let h2 = splitmix64(x.wrapping_mul(0x517c_c1b7_2722_0a95) ^ 0xd6e8_feb8_6659_fd93);
    (h1, h2)
}

/// Computes exact N50 from contig IDs and a reusable scratch length buffer.
pub fn compute_n50(contigs: &[u32], lengths: &[u32], scratch: &mut Vec<u32>) -> u32 {
    if contigs.is_empty() {
        return 0;
    }
    scratch.clear();
    let mut total: u64 = 0;
    for &c in contigs {
        let l = lengths[c as usize];
        scratch.push(l);
        total += l as u64;
    }
    scratch.sort_unstable_by(|a, b| b.cmp(a));
    let half = (total + 1) / 2;
    let mut acc: u64 = 0;
    for &l in scratch.iter() {
        acc += l as u64;
        if acc >= half {
            return l;
        }
    }
    *scratch.last().unwrap_or(&0)
}

fn sorted_intersect(a: &[u32], b: &[u32], out: &mut Vec<u32>) {
    out.clear();
    let (mut i, mut j) = (0, 0);
    while i < a.len() && j < b.len() {
        match a[i].cmp(&b[j]) {
            Ordering::Less => i += 1,
            Ordering::Greater => j += 1,
            Ordering::Equal => {
                out.push(a[i]);
                i += 1;
                j += 1;
            }
        }
    }
}

fn sorted_union(a: &[u32], b: &[u32], out: &mut Vec<u32>) {
    out.clear();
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
}

fn sorted_diff(a: &[u32], b: &[u32], out: &mut Vec<u32>) {
    out.clear();
    let (mut i, mut j) = (0, 0);
    while i < a.len() && j < b.len() {
        match a[i].cmp(&b[j]) {
            Ordering::Less => {
                out.push(a[i]);
                i += 1;
            }
            Ordering::Greater => j += 1,
            Ordering::Equal => {
                i += 1;
                j += 1;
            }
        }
    }
    out.extend_from_slice(&a[i..]);
}

struct Candidate {
    contigs: Vec<u32>,
    marked_contigs: Vec<u32>,
    orig_bp: u64,
    total_bp: u64,
    n50: u32,
    score: CheckmScore,
    kind: CandidateKind,
    maj_bps: u16,
    agree_bps: u16,
    was_subtracted: bool,
    dirty_markers: bool,
    alive: bool,
    version: u32,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct HeapEntry {
    q5_centi: i64,
    neg_contam_centi: i64,
    maj_bps: u16,
    kind_prio: u8,
    n50: u32,
    bp_key: i64,
    rev_id: Reverse<u32>,
    version: u32,
}

impl Ord for HeapEntry {
    fn cmp(&self, other: &Self) -> Ordering {
        self.q5_centi
            .cmp(&other.q5_centi)
            .then_with(|| self.neg_contam_centi.cmp(&other.neg_contam_centi))
            .then_with(|| self.maj_bps.cmp(&other.maj_bps))
            .then_with(|| self.kind_prio.cmp(&other.kind_prio))
            .then_with(|| self.bp_key.cmp(&other.bp_key))
            .then_with(|| self.n50.cmp(&other.n50))
            .then_with(|| self.rev_id.cmp(&other.rev_id))
    }
}

impl PartialOrd for HeapEntry {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl HeapEntry {
    fn new(id: u32, c: &Candidate, prefer_smaller: bool) -> Self {
        let q5_centi = (c.score.q5 * 100.0).round() as i64;
        let neg_contam_centi = -((c.score.contamination * 100.0).round() as i64);
        let bp_key = if prefer_smaller {
            -(c.total_bp as i64)
        } else {
            c.total_bp as i64
        };
        Self {
            q5_centi,
            neg_contam_centi,
            // Quantize majority support in 2% bands (treating >=98% as full support) so a single
            // boundary contig does not let a truncated intersection override a full consensus bin.
            maj_bps: c.maj_bps.min(9_800) / 200,
            kind_prio: c.kind.tie_priority(),
            n50: c.n50,
            bp_key,
            rev_id: Reverse(id),
            version: c.version,
        }
    }
}

/// Flat CSR index from dense contig ID to input bin IDs containing that contig.
struct ContigInputIndex {
    offsets: Vec<u32>,
    bins: Vec<u32>,
}

impl ContigInputIndex {
    fn build(num_contigs: usize, input_bins: &[InputBin]) -> Self {
        let mut counts = vec![0u32; num_contigs];
        let mut total = 0usize;
        for b in input_bins {
            for &c in &b.contigs {
                counts[c as usize] += 1;
                total += 1;
            }
        }
        let mut offsets = Vec::with_capacity(num_contigs + 1);
        let mut acc = 0u32;
        offsets.push(0);
        for &cnt in &counts {
            acc += cnt;
            offsets.push(acc);
        }
        let mut bins = vec![0u32; total];
        let mut cursor = offsets[..num_contigs].to_vec();
        for (bid, b) in input_bins.iter().enumerate() {
            let bid_u32 = bid as u32;
            for &c in &b.contigs {
                let ci = c as usize;
                bins[cursor[ci] as usize] = bid_u32;
                cursor[ci] += 1;
            }
        }
        Self { offsets, bins }
    }

    #[inline]
    fn bins_of(&self, contig: u32) -> &[u32] {
        let s = self.offsets[contig as usize] as usize;
        let e = self.offsets[contig as usize + 1] as usize;
        &self.bins[s..e]
    }
}

struct AgreementScratch {
    shared_bp: Vec<u64>,
    touched_bins: Vec<u32>,
    best_bid: Vec<Option<u32>>,
    best_shared: Vec<u64>,
    is_active_bin: Vec<u8>,
}

impl AgreementScratch {
    fn new(n_bins: usize, n_binners: usize) -> Self {
        Self {
            shared_bp: vec![0u64; n_bins],
            touched_bins: Vec::with_capacity(64),
            best_bid: vec![None; n_binners.max(1)],
            best_shared: vec![0u64; n_binners.max(1)],
            is_active_bin: vec![0u8; n_bins],
        }
    }

    /// Computes `(maj_bps, agree_bps)` in basis points (`0..=10000`) relative to the primary
    /// overlapping bin from each active input binner. Clean minor split fragments (`>= 75%`
    /// contained, `<= 1/6` of primary bin bp, completeness `< 50%`) count as supporting their
    /// binner rather than conflicting. When at least two clean (`X <= 5%`) active binners overlap
    /// the candidate, contaminated input bins (`X > 5%`) do not cast positive agreement votes.
    #[allow(clippy::too_many_arguments)]
    fn compute(
        &mut self,
        contigs: &[u32],
        total_bp: u64,
        lengths: &[u32],
        input_bins: &[InputBin],
        input_scores: &[CheckmScore],
        idx: &ContigInputIndex,
        n_binners: usize,
        cfg: &BinetteConfig,
    ) -> (u16, u16) {
        if contigs.is_empty() || total_bp == 0 || n_binners == 0 {
            return (10_000, 10_000);
        }
        self.touched_bins.clear();
        for &c in contigs {
            let len = lengths[c as usize] as u64;
            for &bid in idx.bins_of(c) {
                let slot = &mut self.shared_bp[bid as usize];
                if *slot == 0 {
                    self.touched_bins.push(bid);
                }
                *slot += len;
            }
        }

        self.best_bid.fill(None);
        self.best_shared.fill(0);
        for &bid in &self.touched_bins {
            let s = self.shared_bp[bid as usize];
            let bj = input_bins[bid as usize].binner_idx as usize;
            if bj < self.best_bid.len()
                && (s > self.best_shared[bj]
                    || (s == self.best_shared[bj]
                        && self.best_bid[bj].map_or(true, |prev| bid < prev)))
            {
                self.best_shared[bj] = s;
                self.best_bid[bj] = Some(bid);
            }
        }

        let mut k_act: usize = 0;
        let mut n_clean_act: usize = 0;
        for bj in 0..n_binners.min(self.best_bid.len()) {
            if let Some(bid) = self.best_bid[bj] {
                let s = self.best_shared[bj];
                let union_bp = total_bp + input_bins[bid as usize].total_bp - s;
                let jaccard = if union_bp > 0 {
                    s as f64 / union_bp as f64
                } else {
                    0.0
                };
                if s >= cfg.min_overlap_bp || jaccard >= cfg.min_overlap_jaccard {
                    self.is_active_bin[bid as usize] = 1;
                    k_act += 1;
                    if input_scores[bid as usize].contamination <= 5.0 {
                        n_clean_act += 1;
                    }
                }
            }
        }

        // Mark contaminated active bins (state 2 = neutral, neither positive vote nor conflict)
        // when at least two clean active binners exist.
        let mut k_voters = k_act;
        if n_clean_act >= 2 {
            for bj in 0..n_binners.min(self.best_bid.len()) {
                if let Some(bid) = self.best_bid[bj] {
                    if self.is_active_bin[bid as usize] == 1
                        && input_scores[bid as usize].contamination > 5.0
                    {
                        self.is_active_bin[bid as usize] = 2;
                        k_voters -= 1;
                    }
                }
            }
        }

        // Recognize clean minor split fragments of an active binner so they support rather than conflict.
        let mut split_bins: Vec<u32> = Vec::new();
        for &bid in &self.touched_bins {
            if self.is_active_bin[bid as usize] != 0 {
                continue;
            }
            let bj = input_bins[bid as usize].binner_idx as usize;
            if bj < self.best_bid.len() {
                if let Some(prim) = self.best_bid[bj] {
                    if self.is_active_bin[prim as usize] == 1 {
                        let s = self.shared_bp[bid as usize];
                        let b_bp = input_bins[bid as usize].total_bp;
                        let p_bp = input_bins[prim as usize].total_bp;
                        if s * 4 >= b_bp * 3
                            && b_bp * 6 <= p_bp
                            && input_scores[bid as usize].completeness < 50.0
                        {
                            self.is_active_bin[bid as usize] = 1;
                            split_bins.push(bid);
                        }
                    }
                }
            }
        }

        let (maj_bps, agree_bps) = if k_voters == 0 {
            (0, 0)
        } else {
            let min_q = if k_voters <= 2 { 1 } else { 2 };
            let mut maj_bp: u64 = 0;
            let mut weighted_votes: u128 = 0;
            for &c in contigs {
                let len = lengths[c as usize] as u64;
                let mut votes: usize = 0;
                let mut conflicts: usize = 0;
                for &bid in idx.bins_of(c) {
                    match self.is_active_bin[bid as usize] {
                        1 => votes += 1,
                        2 => {}
                        _ => conflicts += 1,
                    }
                }
                let votes = votes.min(k_voters);
                weighted_votes += (len as u128) * (votes as u128);
                let eff_k = if cfg.min_consensus_frac > 0.50 + 1e-9 {
                    k_voters
                } else {
                    votes + conflicts
                };
                let req = if eff_k <= 2 {
                    min_q
                } else {
                    min_consensus_votes(eff_k, cfg.min_consensus_frac)
                };
                if votes >= min_q && votes >= req && votes > conflicts {
                    maj_bp += len;
                }
            }
            let maj = ((maj_bp as f64 / total_bp as f64) * 10_000.0)
                .round()
                .clamp(0.0, 10_000.0) as u16;
            let agree =
                ((weighted_votes as f64 / ((k_voters as f64) * (total_bp as f64))) * 10_000.0)
                    .round()
                    .clamp(0.0, 10_000.0) as u16;
            (maj, agree)
        };

        for bid in split_bins {
            self.is_active_bin[bid as usize] = 0;
        }

        for slot in &self.best_bid {
            if let Some(bid) = *slot {
                self.is_active_bin[bid as usize] = 0;
            }
        }
        for &bid in &self.touched_bins {
            self.shared_bp[bid as usize] = 0;
        }
        self.touched_bins.clear();

        (maj_bps, agree_bps)
    }
}

struct CandidatePool<'a> {
    lengths: &'a [u32],
    model: &'a MarkerModel,
    contig_markers: &'a ContigMarkers,
    cfg: &'a BinetteConfig,
    /// Maps contig-set fingerprint to candidate index (if retained) or `u32::MAX` (if pruned).
    seen: HashMap<(u64, u64, u32, u64), u32>,
    candidates: Vec<Candidate>,
    n_generated: usize,
    counts_scratch: Vec<u16>,
    touched_markers: Vec<u16>,
    n50_scratch: Vec<u32>,
}

impl<'a> CandidatePool<'a> {
    fn new(
        lengths: &'a [u32],
        model: &'a MarkerModel,
        contig_markers: &'a ContigMarkers,
        cfg: &'a BinetteConfig,
    ) -> Self {
        Self {
            lengths,
            model,
            contig_markers,
            cfg,
            seen: HashMap::with_capacity(32_768),
            candidates: Vec::with_capacity(16_384),
            n_generated: 0,
            counts_scratch: vec![0u16; model.num_markers],
            touched_markers: Vec::with_capacity(model.num_markers),
            n50_scratch: Vec::with_capacity(1024),
        }
    }

    /// Evaluates, deduplicates, and adds a candidate contig set if it meets size, completeness,
    /// and optional parent-improvement guards. If an identical contig set is already retained,
    /// upgrades its kind when the new provenance has higher consensus tie-break priority.
    fn consider_guarded(
        &mut self,
        contigs: &[u32],
        kind: CandidateKind,
        min_required_q5: Option<f64>,
        max_required_contam: Option<f64>,
    ) {
        if contigs.is_empty() {
            return;
        }
        self.n_generated += 1;

        let mut total_bp: u64 = 0;
        let mut h1: u64 = 0;
        let mut h2: u64 = 0;
        for &c in contigs {
            total_bp += self.lengths[c as usize] as u64;
            let (a, b) = contig_hash_pair(c);
            h1 ^= a;
            h2 ^= b;
        }
        if total_bp < self.cfg.min_bp {
            return;
        }
        let fp = (h1, h2, contigs.len() as u32, total_bp);
        if let Some(&existing_idx) = self.seen.get(&fp) {
            if existing_idx != u32::MAX {
                let existing = &mut self.candidates[existing_idx as usize];
                if kind.tie_priority() > existing.kind.tie_priority() {
                    existing.kind = kind;
                }
            }
            return;
        }

        let score = self.model.score_contigs(
            contigs,
            self.contig_markers,
            &mut self.counts_scratch,
            &mut self.touched_markers,
        );
        // Completeness is monotone under contig removal, so candidates with max domain
        // completeness below min_q5 can never reach Q5 >= min_q5.
        if score.max_domain_completeness < self.cfg.min_q5 {
            self.seen.insert(fp, u32::MAX);
            return;
        }
        if let Some(req_q5) = min_required_q5 {
            if score.q5 <= req_q5 + 1e-6 {
                return;
            }
        }
        if let Some(max_x) = max_required_contam {
            if score.contamination >= max_x - 1e-6 {
                return;
            }
        }
        // Synthetic candidates require `Q5 >= max(min_q5, synth_min_q5)` and
        // `contamination <= synth_max_contam` (default MQ precision guard: 50.0 / 15.0).
        // Unmodified input bins remain eligible down to `min_q5`.
        if kind != CandidateKind::Input {
            let synth_min_q5 = self.cfg.min_q5.max(self.cfg.synth_min_q5);
            if score.q5 < synth_min_q5 || score.contamination > self.cfg.synth_max_contam {
                return;
            }
        }

        let n50 = if score.q5 >= self.cfg.min_q5 {
            compute_n50(contigs, self.lengths, &mut self.n50_scratch)
        } else {
            0
        };
        let mut marked_contigs = Vec::new();
        for &c in contigs {
            let s = self.contig_markers.offsets[c as usize];
            let e = self.contig_markers.offsets[c as usize + 1];
            if e > s {
                marked_contigs.push(c);
            }
        }
        let new_idx = self.candidates.len() as u32;
        self.seen.insert(fp, new_idx);
        self.candidates.push(Candidate {
            contigs: contigs.to_vec(),
            marked_contigs,
            orig_bp: total_bp,
            total_bp,
            n50,
            score,
            kind,
            maj_bps: 0,
            agree_bps: 0,
            was_subtracted: false,
            dirty_markers: false,
            alive: true,
            version: 0,
        });
    }

    fn consider(&mut self, contigs: &[u32], kind: CandidateKind) {
        self.consider_guarded(contigs, kind, None, None);
    }
}

const MAX_CLEAN_CONTAM: f64 = 25.0;

#[inline]
fn candidate_meets_thresholds(kind: CandidateKind, score: &CheckmScore, cfg: &BinetteConfig) -> bool {
    if kind == CandidateKind::Input {
        score.q5 >= cfg.min_q5
    } else {
        let synth_min_q5 = cfg.min_q5.max(cfg.synth_min_q5);
        score.q5 >= synth_min_q5 && score.contamination <= cfg.synth_max_contam
    }
}

#[inline]
fn candidate_min_required_comp(kind: CandidateKind, cfg: &BinetteConfig) -> f64 {
    if kind == CandidateKind::Input {
        cfg.min_q5
    } else {
        cfg.min_q5.max(cfg.synth_min_q5)
    }
}

#[allow(clippy::too_many_arguments)]
fn synthesize_group(
    group_ids: &[u32],
    include_union: bool,
    include_unique_first: bool,
    input_bins: &[InputBin],
    input_scores: &[CheckmScore],
    contig_assigned_binners: &[u16],
    contig_votes: &mut [u16],
    contig_clean_votes: &mut [u16],
    contig_last_binner: &mut [u16],
    touched_contigs: &mut Vec<u32>,
    scratch: &mut Vec<u32>,
    pool: &mut CandidatePool,
) {
    if group_ids.len() < 3 {
        return;
    }
    let first_id = group_ids[0] as usize;
    let mut sorted_group: Vec<u32> = group_ids.to_vec();
    sorted_group.sort_unstable_by_key(|&bid| (input_bins[bid as usize].binner_idx, bid));

    // Count distinct binners in the group; each binner casts at most one vote per contig.
    let mut k_binners: usize = 0;
    let mut n_clean_binners: usize = 0;
    let mut prev_binner: Option<u16> = None;
    let mut prev_binner_clean = false;
    let mut best_parent_q5 = f64::NEG_INFINITY;
    let mut all_clean_for_union = true;
    for &bid in &sorted_group {
        let binner = input_bins[bid as usize].binner_idx;
        let sc = input_scores[bid as usize];
        let is_clean = sc.contamination <= 5.0;
        if prev_binner != Some(binner) {
            k_binners += 1;
            prev_binner = Some(binner);
            prev_binner_clean = is_clean;
            if is_clean {
                n_clean_binners += 1;
            }
        } else if is_clean && !prev_binner_clean {
            prev_binner_clean = true;
            n_clean_binners += 1;
        }
        if sc.q5 > best_parent_q5 {
            best_parent_q5 = sc.q5;
        }
        if sc.contamination >= MAX_CLEAN_CONTAM {
            all_clean_for_union = false;
        }
    }
    if k_binners < 3 {
        return;
    }

    touched_contigs.clear();
    for &bid in &sorted_group {
        let binner = input_bins[bid as usize].binner_idx;
        let is_clean = input_scores[bid as usize].contamination <= 5.0;
        for &c in &input_bins[bid as usize].contigs {
            let ci = c as usize;
            if contig_last_binner[ci] == binner {
                continue;
            }
            contig_last_binner[ci] = binner;
            let slot = &mut contig_votes[ci];
            if *slot == 0 {
                touched_contigs.push(c);
            }
            *slot += 1;
            if is_clean {
                contig_clean_votes[ci] += 1;
            }
        }
    }
    touched_contigs.sort_unstable();

    if include_union && all_clean_for_union {
        pool.consider_guarded(
            touched_contigs,
            CandidateKind::Union,
            Some(best_parent_q5),
            None,
        );
    }

    let min_m = min_consensus_votes(k_binners, pool.cfg.min_consensus_frac);
    for m in min_m..=k_binners {
        scratch.clear();
        let m_u16 = m as u16;
        for &c in touched_contigs.iter() {
            if contig_votes[c as usize] >= m_u16 {
                scratch.push(c);
            }
        }
        if m == k_binners {
            pool.consider(scratch, CandidateKind::Intersect);
        } else if m * 2 >= k_binners {
            pool.consider(scratch, CandidateKind::ConsensusStrict);
        } else {
            pool.consider(scratch, CandidateKind::Consensus);
        }
    }

    // Conflict-aware consensus (at default <= 0.50 threshold): keep contigs supported by >= 2
    // binners (using clean binners when >= 2 clean binners are present) where group support is
    // not outnumbered by external assignments; `AgreementScratch` distinguishes splits from conflicts.
    if pool.cfg.min_consensus_frac <= 0.50 + 1e-9 {
        scratch.clear();
        let use_clean = n_clean_binners >= 2;
        for &c in touched_contigs.iter() {
            let ci = c as usize;
            let v_all = contig_votes[ci] as usize;
            let v = if use_clean {
                contig_clean_votes[ci] as usize
            } else {
                v_all
            };
            let tot = contig_assigned_binners[ci] as usize;
            let conflicts = tot.saturating_sub(v_all);
            if v >= 2 && v >= conflicts {
                scratch.push(c);
            }
        }
        pool.consider(scratch, CandidateKind::ConsensusStrict);
    }

    if include_unique_first {
        let first_sc = input_scores[first_id];
        let others_clean = group_ids[1..]
            .iter()
            .all(|&bid| input_scores[bid as usize].contamination < MAX_CLEAN_CONTAM);
        if first_sc.contamination > 0.0 && others_clean {
            let first = &input_bins[first_id].contigs;
            scratch.clear();
            for &c in first {
                if contig_votes[c as usize] == 1 {
                    scratch.push(c);
                }
            }
            pool.consider_guarded(
                scratch,
                CandidateKind::Diff,
                Some(first_sc.q5),
                Some(first_sc.contamination),
            );
        }
    }

    for &c in touched_contigs.iter() {
        contig_votes[c as usize] = 0;
        contig_clean_votes[c as usize] = 0;
        contig_last_binner[c as usize] = u16::MAX;
    }
    touched_contigs.clear();
}

/// Runs cross-binner set-operation bin synthesis and observable CheckM1 Q5 greedy dereplication.
pub fn run_binette(
    contigs: &ContigIndex,
    model: &MarkerModel,
    contig_markers: &ContigMarkers,
    input_bins: &[InputBin],
    n_binners: usize,
    cfg: &BinetteConfig,
) -> (Vec<SelectedBin>, RunStats) {
    let num_contigs = contigs.names.len();
    let n_bins = input_bins.len();

    let mut pool = CandidatePool::new(&contigs.lengths, model, contig_markers, cfg);

    // 1. Pre-score all input bins once (in parallel when threads > 1) and add them as baseline candidates.
    let n_threads = cfg.threads.max(1);
    let input_scores: Vec<CheckmScore> = if n_threads > 1 && n_bins > 1 {
        let workers = n_threads.min(n_bins);
        let chunk_sz = (n_bins + workers - 1) / workers;
        let parts: Vec<Vec<CheckmScore>> = thread::scope(|s| {
            let mut handles = Vec::with_capacity(workers);
            for chunk in input_bins.chunks(chunk_sz) {
                handles.push(s.spawn(move || {
                    let mut counts = vec![0u16; model.num_markers];
                    let mut touched = Vec::with_capacity(128);
                    chunk
                        .iter()
                        .map(|b| model.score_contigs(&b.contigs, contig_markers, &mut counts, &mut touched))
                        .collect::<Vec<_>>()
                }));
            }
            handles.into_iter().map(|h| h.join().unwrap()).collect()
        });
        let mut out = Vec::with_capacity(n_bins);
        for p in parts {
            out.extend(p);
        }
        out
    } else {
        input_bins
            .iter()
            .map(|b| {
                model.score_contigs(
                    &b.contigs,
                    contig_markers,
                    &mut pool.counts_scratch,
                    &mut pool.touched_markers,
                )
            })
            .collect()
    };
    for b in input_bins {
        pool.consider(&b.contigs, CandidateKind::Input);
    }

    // 2. Build flat CSR contig -> input bins index and compute cross-binner overlap bp.
    let contig_input_idx = ContigInputIndex::build(num_contigs, input_bins);
    let mut contig_assigned_binners: Vec<u16> = vec![0u16; num_contigs];

    let mut pair_shared_bp: HashMap<(u32, u32), u64> = HashMap::with_capacity(n_bins * 6);
    let mut binner_seen_mask: Vec<u32> = vec![0u32; n_binners.max(1)];
    for c in 0..num_contigs {
        let blist = contig_input_idx.bins_of(c as u32);
        let k = blist.len();
        if k == 0 {
            continue;
        }
        let stamp = (c as u32).wrapping_add(1);
        let mut distinct = 0u16;
        for &bid in blist {
            let bj = input_bins[bid as usize].binner_idx as usize;
            if bj < binner_seen_mask.len() && binner_seen_mask[bj] != stamp {
                binner_seen_mask[bj] = stamp;
                distinct += 1;
            }
        }
        contig_assigned_binners[c] = distinct;
        if k < 2 {
            continue;
        }
        let len = contigs.lengths[c] as u64;
        for i in 0..k {
            let a = blist[i];
            let ba = input_bins[a as usize].binner_idx;
            for j in (i + 1)..k {
                let b = blist[j];
                if ba != input_bins[b as usize].binner_idx {
                    let key = if a < b { (a, b) } else { (b, a) };
                    *pair_shared_bp.entry(key).or_insert(0) += len;
                }
            }
        }
    }

    // Filter to significant overlap edges and sort deterministically.
    let mut edges: Vec<(u32, u32, u64, f64)> = Vec::new();
    for ((a, b), shared) in pair_shared_bp {
        let union_bp = input_bins[a as usize].total_bp + input_bins[b as usize].total_bp - shared;
        let jaccard = if union_bp > 0 {
            shared as f64 / union_bp as f64
        } else {
            0.0
        };
        if shared >= cfg.min_overlap_bp || jaccard >= cfg.min_overlap_jaccard {
            edges.push((a, b, shared, jaccard));
        }
    }
    edges.sort_unstable_by(|x, y| (x.0, x.1).cmp(&(y.0, y.1)));
    let n_overlap_pairs = edges.len();

    // Build adjacency list per input bin: Vec<(neighbor_id, shared_bp, jaccard)>.
    let mut adj: Vec<Vec<(u32, u64, f64)>> = vec![Vec::new(); n_bins];
    for &(a, b, shared, jaccard) in &edges {
        adj[a as usize].push((b, shared, jaccard));
        adj[b as usize].push((a, shared, jaccard));
    }
    for nbrs in &mut adj {
        nbrs.sort_unstable_by(|x, y| y.1.cmp(&x.1).then_with(|| x.0.cmp(&y.0)));
    }

    // 3. Pairwise Binette operations: A ∩ B, guarded A ∪ B, and contamination-reducing A \ B, B \ A.
    let mut scratch_a: Vec<u32> = Vec::with_capacity(2048);
    let mut scratch_b: Vec<u32> = Vec::with_capacity(2048);
    for &(a, b, shared, jaccard) in &edges {
        let ca = &input_bins[a as usize].contigs;
        let cb = &input_bins[b as usize].contigs;
        let sa = input_scores[a as usize];
        let sb = input_scores[b as usize];
        let min_bp_ab = input_bins[a as usize]
            .total_bp
            .min(input_bins[b as usize].total_bp);

        sorted_intersect(ca, cb, &mut scratch_a);
        pool.consider(&scratch_a, CandidateKind::Intersect);

        // Guard unions against combining mega-chimeras or weakly overlapping unrelated bins.
        let strong_overlap = jaccard >= 0.10 || shared * 4 >= min_bp_ab;
        if strong_overlap
            && sa.contamination < MAX_CLEAN_CONTAM
            && sb.contamination < MAX_CLEAN_CONTAM
        {
            sorted_union(ca, cb, &mut scratch_a);
            pool.consider_guarded(
                &scratch_a,
                CandidateKind::Union,
                Some(sa.q5.max(sb.q5)),
                None,
            );
        }

        // Only peel clean/low-contamination partner out of a contaminated bin when it reduces X and improves Q5.
        if sa.contamination > 0.0 && sb.contamination < MAX_CLEAN_CONTAM {
            sorted_diff(ca, cb, &mut scratch_a);
            pool.consider_guarded(
                &scratch_a,
                CandidateKind::Diff,
                Some(sa.q5),
                Some(sa.contamination),
            );
        }
        if sb.contamination > 0.0 && sa.contamination < MAX_CLEAN_CONTAM {
            sorted_diff(cb, ca, &mut scratch_a);
            pool.consider_guarded(
                &scratch_a,
                CandidateKind::Diff,
                Some(sb.q5),
                Some(sb.contamination),
            );
        }
    }

    // Reusable O(sum |b|) vote counter for multi-binner set operations.
    let mut contig_votes: Vec<u16> = vec![0u16; num_contigs];
    let mut contig_clean_votes: Vec<u16> = vec![0u16; num_contigs];
    let mut contig_last_binner: Vec<u16> = vec![u16::MAX; num_contigs];
    let mut touched_contigs: Vec<u32> = Vec::with_capacity(4096);

    // 4. Same-binner split bridging: if binner j split bin A into {B1, B2, ...}, synthesize
    //    U = B1 ∪ B2 ..., A ∩ U, guarded A ∪ U, and contamination-reducing diffs.
    let mut by_binner: Vec<Vec<u32>> = vec![Vec::new(); n_binners.max(1)];
    for a in 0..n_bins {
        for v in &mut by_binner {
            v.clear();
        }
        for &(nbr, shared, jaccard) in &adj[a] {
            let min_bp_an = input_bins[a]
                .total_bp
                .min(input_bins[nbr as usize].total_bp);
            // Only bridge fragments with genuine overlap to A.
            if jaccard >= 0.10 || shared * 4 >= min_bp_an {
                let bj = input_bins[nbr as usize].binner_idx as usize;
                if bj < by_binner.len() {
                    by_binner[bj].push(nbr);
                }
            }
        }
        let ca = &input_bins[a].contigs;
        let sa = input_scores[a];
        for group in &by_binner {
            if group.len() < 2 {
                continue;
            }
            let group_clean = group
                .iter()
                .all(|&bid| input_scores[bid as usize].contamination < MAX_CLEAN_CONTAM);
            let best_grp_q5 = group
                .iter()
                .map(|&bid| input_scores[bid as usize].q5)
                .fold(f64::NEG_INFINITY, f64::max);

            touched_contigs.clear();
            for &bid in group {
                for &c in &input_bins[bid as usize].contigs {
                    if contig_votes[c as usize] == 0 {
                        contig_votes[c as usize] = 1;
                        touched_contigs.push(c);
                    }
                }
            }
            touched_contigs.sort_unstable();
            if group_clean {
                pool.consider_guarded(
                    &touched_contigs,
                    CandidateKind::Bridge,
                    Some(best_grp_q5),
                    None,
                );
            }

            sorted_intersect(ca, &touched_contigs, &mut scratch_b);
            pool.consider(&scratch_b, CandidateKind::Intersect);

            if group_clean && sa.contamination < MAX_CLEAN_CONTAM {
                sorted_union(ca, &touched_contigs, &mut scratch_b);
                pool.consider_guarded(
                    &scratch_b,
                    CandidateKind::Bridge,
                    Some(sa.q5.max(best_grp_q5)),
                    None,
                );
            }

            if sa.contamination > 0.0 && group_clean {
                sorted_diff(ca, &touched_contigs, &mut scratch_b);
                pool.consider_guarded(
                    &scratch_b,
                    CandidateKind::Diff,
                    Some(sa.q5),
                    Some(sa.contamination),
                );
            }

            for &c in &touched_contigs {
                contig_votes[c as usize] = 0;
            }
            touched_contigs.clear();
        }
    }

    // 5. Ego-neighborhood multi-binner clusters (A + strongest partner per other binner).
    let mut ego_group: Vec<u32> = Vec::with_capacity(n_binners);
    let mut best_per_binner: Vec<Option<u32>> = vec![None; n_binners.max(1)];
    for a in 0..n_bins {
        best_per_binner.fill(None);
        for &(nbr, _, _) in &adj[a] {
            let bj = input_bins[nbr as usize].binner_idx as usize;
            if bj < best_per_binner.len() && best_per_binner[bj].is_none() {
                // `adj[a]` is sorted by shared_bp descending, so the first seen is strongest.
                best_per_binner[bj] = Some(nbr);
            }
        }
        ego_group.clear();
        ego_group.push(a as u32);
        for slot in &best_per_binner {
            if let Some(nbr) = *slot {
                ego_group.push(nbr);
            }
        }
        if ego_group.len() >= 3 {
            synthesize_group(
                &ego_group,
                true,
                true,
                input_bins,
                &input_scores,
                &contig_assigned_binners,
                &mut contig_votes,
                &mut contig_clean_votes,
                &mut contig_last_binner,
                &mut touched_contigs,
                &mut scratch_a,
                &mut pool,
            );
        }
    }

    // 6. Cross-binner 3-cliques (triangles) over top-2 neighbors per other binner.
    if n_binners >= 3 {
        let mut top_adj: Vec<Vec<u32>> = vec![Vec::new(); n_bins];
        let mut binner_count: Vec<u8> = vec![0; n_binners];
        for a in 0..n_bins {
            binner_count.fill(0);
            for &(nbr, _, _) in &adj[a] {
                let bj = input_bins[nbr as usize].binner_idx as usize;
                if binner_count[bj] < 2 {
                    binner_count[bj] += 1;
                    top_adj[a].push(nbr);
                }
            }
            top_adj[a].sort_unstable();
        }

        let mut triple = [0u32; 3];
        for a in 0..n_bins {
            let a_u32 = a as u32;
            let ba = input_bins[a].binner_idx;
            let na = &top_adj[a];
            for idx_b in 0..na.len() {
                let b = na[idx_b];
                if b <= a_u32 {
                    continue;
                }
                let bb = input_bins[b as usize].binner_idx;
                if bb == ba {
                    continue;
                }
                let nb = &top_adj[b as usize];
                // Intersect na[idx_b+1..] with nb to find c > b with edges (a, c) and (b, c).
                let (mut i, mut j) = (idx_b + 1, 0);
                while i < na.len() && j < nb.len() {
                    match na[i].cmp(&nb[j]) {
                        Ordering::Less => i += 1,
                        Ordering::Greater => j += 1,
                        Ordering::Equal => {
                            let c = na[i];
                            let bc = input_bins[c as usize].binner_idx;
                            if c > b && bc != ba && bc != bb {
                                triple[0] = a_u32;
                                triple[1] = b;
                                triple[2] = c;
                                synthesize_group(
                                    &triple,
                                    true,
                                    false,
                                    input_bins,
                                    &input_scores,
                                    &contig_assigned_binners,
                                    &mut contig_votes,
                                    &mut contig_clean_votes,
                                    &mut contig_last_binner,
                                    &mut touched_contigs,
                                    &mut scratch_a,
                                    &mut pool,
                                );
                            }
                            i += 1;
                            j += 1;
                        }
                    }
                }
            }
        }
    }

    // 7. Strong-overlap connected components (3 <= K <= 16).
    let mut visited = vec![false; n_bins];
    let mut queue = Vec::new();
    let mut comp = Vec::new();
    for start in 0..n_bins {
        if visited[start] {
            continue;
        }
        visited[start] = true;
        queue.clear();
        comp.clear();
        queue.push(start as u32);
        let mut head = 0;
        while head < queue.len() {
            let u = queue[head];
            head += 1;
            comp.push(u);
            for &(v, shared, jaccard) in &adj[u as usize] {
                if !visited[v as usize]
                    && (jaccard >= 0.15
                        || shared * 4
                            >= input_bins[u as usize]
                                .total_bp
                                .min(input_bins[v as usize].total_bp))
                {
                    visited[v as usize] = true;
                    queue.push(v);
                }
            }
        }
        if comp.len() >= 3 && comp.len() <= 16 {
            let include_union = comp.len() <= n_binners;
            synthesize_group(
                &comp,
                include_union,
                false,
                input_bins,
                &input_scores,
                &contig_assigned_binners,
                &mut contig_votes,
                &mut contig_clean_votes,
                &mut contig_last_binner,
                &mut touched_contigs,
                &mut scratch_a,
                &mut pool,
            );
        }
    }

    drop(contig_votes);
    drop(contig_clean_votes);
    drop(contig_last_binner);
    drop(touched_contigs);

    let n_candidates_generated = pool.n_generated;
    let n_candidates_deduped = pool.seen.len();
    let mut candidates = pool.candidates;
    let n_candidates_retained = candidates.len();
    let mut counts_scratch = pool.counts_scratch;
    let mut touched_markers = pool.touched_markers;
    let mut n50_scratch = pool.n50_scratch;
    drop(pool.seen);

    // 8. Compute cross-binner agreement support (in parallel when threads > 1) and run greedy CheckM1 Q5 dereplication.
    let mut agree_scratch = AgreementScratch::new(n_bins, n_binners);
    if n_threads > 1 && candidates.len() > 1 {
        let workers = n_threads.min(candidates.len());
        let chunk_sz = (candidates.len() + workers - 1) / workers;
        let input_scores_ref = &input_scores;
        let contig_input_idx_ref = &contig_input_idx;
        let lengths_ref = &contigs.lengths;
        thread::scope(|s| {
            for chunk in candidates.chunks_mut(chunk_sz) {
                s.spawn(move || {
                    let mut local_scratch = AgreementScratch::new(n_bins, n_binners);
                    for cand in chunk.iter_mut() {
                        if candidate_meets_thresholds(cand.kind, &cand.score, cfg) {
                            let (maj_bps, agree_bps) = local_scratch.compute(
                                &cand.contigs,
                                cand.total_bp,
                                lengths_ref,
                                input_bins,
                                input_scores_ref,
                                contig_input_idx_ref,
                                n_binners,
                                cfg,
                            );
                            cand.maj_bps = maj_bps;
                            cand.agree_bps = agree_bps;
                        }
                    }
                });
            }
        });
    } else {
        for cand in candidates.iter_mut() {
            if candidate_meets_thresholds(cand.kind, &cand.score, cfg) {
                let (maj_bps, agree_bps) = agree_scratch.compute(
                    &cand.contigs,
                    cand.total_bp,
                    &contigs.lengths,
                    input_bins,
                    &input_scores,
                    &contig_input_idx,
                    n_binners,
                    cfg,
                );
                cand.maj_bps = maj_bps;
                cand.agree_bps = agree_bps;
            }
        }
    }

    let mut contig_to_cands: Vec<Vec<u32>> = vec![Vec::new(); num_contigs];
    let mut heap: BinaryHeap<HeapEntry> = BinaryHeap::with_capacity(candidates.len());
    for (id, cand) in candidates.iter().enumerate() {
        let id_u32 = id as u32;
        for &c in &cand.contigs {
            contig_to_cands[c as usize].push(id_u32);
        }
        if candidate_meets_thresholds(cand.kind, &cand.score, cfg) {
            heap.push(HeapEntry::new(id_u32, cand, cfg.prefer_smaller_on_q5_tie));
        }
    }

    let mut removed_contig = vec![false; num_contigs];
    let mut affected_stamp = vec![0u32; candidates.len()];
    let mut cur_stamp: u32 = 0;
    let mut affected_ids: Vec<u32> = Vec::with_capacity(512);

    let mut selected: Vec<SelectedBin> = Vec::new();
    let mut selected_by_kind: HashMap<String, usize> = HashMap::new();
    let mut n_selected_subtracted = 0usize;

    while let Some(top) = heap.pop() {
        let id = top.rev_id.0 as usize;
        if !candidates[id].alive || candidates[id].version != top.version {
            continue;
        }
        if !candidate_meets_thresholds(candidates[id].kind, &candidates[id].score, cfg)
            || candidates[id].total_bp < cfg.min_bp
        {
            continue;
        }

        // Select this candidate.
        candidates[id].alive = false;
        let mut sel_contigs = std::mem::take(&mut candidates[id].contigs);
        sel_contigs.retain(|&c| !removed_contig[c as usize]);
        candidates[id].marked_contigs.clear();
        let sel_kind = candidates[id].kind;
        let sel_sub = candidates[id].was_subtracted;
        let sel_score = candidates[id].score;
        let sel_bp = candidates[id].total_bp;
        let sel_n50 = candidates[id].n50;
        let sel_maj = candidates[id].maj_bps as f64 / 10_000.0;
        let sel_agree = candidates[id].agree_bps as f64 / 10_000.0;

        let bin_id = format!("binette_rs_{:04}", selected.len() + 1);
        *selected_by_kind
            .entry(sel_kind.as_str().to_owned())
            .or_insert(0) += 1;
        if sel_sub {
            n_selected_subtracted += 1;
        }
        let dom_name = model
            .domain_names
            .get(sel_score.domain_idx as usize)
            .cloned()
            .unwrap_or_else(|| "Bacteria".to_owned());

        // Mark selected contigs as claimed and update affected candidates' bp in O(1).
        cur_stamp = cur_stamp.wrapping_add(1);
        affected_ids.clear();
        for &c in &sel_contigs {
            removed_contig[c as usize] = true;
            let len = contigs.lengths[c as usize] as u64;
            let has_markers =
                contig_markers.offsets[c as usize + 1] > contig_markers.offsets[c as usize];
            let cands = std::mem::take(&mut contig_to_cands[c as usize]);
            for aid in cands {
                let a = aid as usize;
                let cand = &mut candidates[a];
                if !cand.alive {
                    continue;
                }
                cand.total_bp = cand.total_bp.saturating_sub(len);
                cand.was_subtracted = true;
                // Discard heavily depleted synthetic remnants so disjoint scraps do not turn into
                // chimeric leftovers; unmodified input bins remain tracked independently.
                let depleted_synth =
                    cand.kind != CandidateKind::Input && cand.total_bp * 2 < cand.orig_bp;
                if cand.total_bp < cfg.min_bp || depleted_synth {
                    cand.alive = false;
                    cand.contigs.clear();
                    cand.marked_contigs.clear();
                    continue;
                }
                if has_markers {
                    cand.dirty_markers = true;
                }
                if (has_markers || candidate_meets_thresholds(cand.kind, &cand.score, cfg))
                    && affected_stamp[a] != cur_stamp
                {
                    affected_stamp[a] = cur_stamp;
                    affected_ids.push(aid);
                }
            }
        }

        selected.push(SelectedBin {
            bin_id,
            origin_kind: sel_kind,
            was_subtracted: sel_sub,
            contigs: sel_contigs,
            total_bp: sel_bp,
            n50: sel_n50,
            domain: dom_name,
            completeness: sel_score.completeness,
            contamination: sel_score.contamination,
            q5: sel_score.q5,
            maj_bp_frac: sel_maj,
            mean_agree_frac: sel_agree,
        });

        // Incrementally re-score only affected candidates whose markers changed or that are above min_q5.
        for &aid in &affected_ids {
            let a = aid as usize;
            let cand = &mut candidates[a];
            if !cand.alive {
                continue;
            }
            if cand.dirty_markers {
                cand.marked_contigs.retain(|&c| !removed_contig[c as usize]);
                let new_score = model.score_contigs(
                    &cand.marked_contigs,
                    contig_markers,
                    &mut counts_scratch,
                    &mut touched_markers,
                );
                if new_score.max_domain_completeness < candidate_min_required_comp(cand.kind, cfg) {
                    cand.alive = false;
                    cand.contigs.clear();
                    cand.marked_contigs.clear();
                    continue;
                }
                cand.score = new_score;
                cand.dirty_markers = false;
            }
            if candidate_meets_thresholds(cand.kind, &cand.score, cfg) {
                cand.contigs.retain(|&c| !removed_contig[c as usize]);
                cand.n50 = compute_n50(&cand.contigs, &contigs.lengths, &mut n50_scratch);
                let (maj_bps, agree_bps) = agree_scratch.compute(
                    &cand.contigs,
                    cand.total_bp,
                    &contigs.lengths,
                    input_bins,
                    &input_scores,
                    &contig_input_idx,
                    n_binners,
                    cfg,
                );
                cand.maj_bps = maj_bps;
                cand.agree_bps = agree_bps;
                cand.version += 1;
                heap.push(HeapEntry::new(aid, cand, cfg.prefer_smaller_on_q5_tie));
            } else {
                // Invalidate any stale heap entry for this candidate.
                cand.version += 1;
            }
        }
    }

    let stats = RunStats {
        n_input_bins_loaded: n_bins,
        n_overlap_pairs,
        n_candidates_generated,
        n_candidates_deduped,
        n_candidates_retained,
        n_selected_bins: selected.len(),
        selected_by_kind,
        n_selected_subtracted,
    };

    (selected, stats)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::BTreeMap;

    fn make_test_model(n_markers: usize) -> MarkerModel {
        let mut sets = BTreeMap::new();
        let bact: Vec<Vec<String>> = (0..n_markers).map(|i| vec![format!("M{}", i)]).collect();
        sets.insert("Bacteria".to_string(), bact);
        MarkerModel::from_marker_sets(&sets)
    }

    fn make_contigs(n: usize, len: u32) -> ContigIndex {
        let mut names = Vec::with_capacity(n);
        let mut lengths = Vec::with_capacity(n);
        let mut name_to_id = HashMap::with_capacity(n);
        for i in 0..n {
            let name = format!("c{}", i);
            name_to_id.insert(name.clone(), i as u32);
            names.push(name);
            lengths.push(len);
        }
        ContigIndex {
            names,
            lengths,
            name_to_id,
        }
    }

    #[test]
    fn test_intersection_strips_contamination() {
        // 10 markers, 100kb per contig.
        // True genome G: contigs 0..10 (markers M0..M9, C=100%, X=0%).
        // Binner 1: G + contaminant contig 10 (has M0, so X=10%, Q5=50).
        // Binner 2: G + contaminant contig 11 (has M1, so X=10%, Q5=50).
        // Intersection A ∩ B = 0..10 (C=100%, X=0%, Q5=100) must win!
        let model = make_test_model(10);
        let contigs = make_contigs(12, 100_000);
        let mut per_contig = Vec::new();
        for i in 0..10 {
            per_contig.push(vec![model.marker_to_id[&format!("M{}", i)]]);
        }
        per_contig.push(vec![model.marker_to_id["M0"]]); // contig 10
        per_contig.push(vec![model.marker_to_id["M1"]]); // contig 11
        let cm = ContigMarkers::from_per_contig(12, per_contig);

        let b1 = InputBin {
            binner_idx: 0,
            contigs: vec![0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10],
            total_bp: 1_100_000,
        };
        let b2 = InputBin {
            binner_idx: 1,
            contigs: vec![0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 11],
            total_bp: 1_100_000,
        };

        let cfg = BinetteConfig::default();
        let (sel, _) = run_binette(&contigs, &model, &cm, &[b1, b2], 2, &cfg);
        assert_eq!(sel.len(), 1);
        assert_eq!(sel[0].contigs, vec![0, 1, 2, 3, 4, 5, 6, 7, 8, 9]);
        assert!((sel[0].q5 - 100.0).abs() < 1e-6);
        assert_eq!(sel[0].origin_kind, CandidateKind::Intersect);
    }

    #[test]
    fn test_union_recovers_missing_fragments() {
        // Genome G: contigs 0..10 (markers M0..M9).
        // Binner 1: contigs 0..7 (C=70%, X=0%, Q5=70).
        // Binner 2: contigs 3..10 (C=70%, X=0%, Q5=70).
        // Union A ∪ B = 0..10 (C=100%, X=0%, Q5=100) must win!
        let model = make_test_model(10);
        let contigs = make_contigs(10, 100_000);
        let per_contig: Vec<Vec<u16>> = (0..10)
            .map(|i| vec![model.marker_to_id[&format!("M{}", i)]])
            .collect();
        let cm = ContigMarkers::from_per_contig(10, per_contig);

        let b1 = InputBin {
            binner_idx: 0,
            contigs: (0..7).collect(),
            total_bp: 700_000,
        };
        let b2 = InputBin {
            binner_idx: 1,
            contigs: (3..10).collect(),
            total_bp: 700_000,
        };

        let cfg = BinetteConfig::default();
        let (sel, _) = run_binette(&contigs, &model, &cm, &[b1, b2], 2, &cfg);
        assert_eq!(sel.len(), 1);
        assert_eq!(sel[0].contigs, (0..10).collect::<Vec<u32>>());
        assert!((sel[0].q5 - 100.0).abs() < 1e-6);
        assert_eq!(sel[0].origin_kind, CandidateKind::Union);
    }

    #[test]
    fn test_difference_peels_chimera_halves() {
        // Two genomes G1 (contigs 0..5, M0..M4) and G2 (contigs 5..10, M0..M4).
        // Binner 1 has a chimera: G1 ∪ G2 (C=100%, X=100%, Q5=-400).
        // Binner 2 has clean G1 only (C=100%, X=0%, Q5=100).
        // Difference (B1 \ B2) recovers clean G2 (C=100%, X=0%, Q5=100)!
        let model = make_test_model(5);
        let contigs = make_contigs(10, 100_000);
        let per_contig: Vec<Vec<u16>> = (0..10)
            .map(|i| vec![model.marker_to_id[&format!("M{}", i % 5)]])
            .collect();
        let cm = ContigMarkers::from_per_contig(10, per_contig);

        let chimera = InputBin {
            binner_idx: 0,
            contigs: (0..10).collect(),
            total_bp: 1_000_000,
        };
        let clean_g1 = InputBin {
            binner_idx: 1,
            contigs: (0..5).collect(),
            total_bp: 500_000,
        };

        let cfg = BinetteConfig::default();
        let (sel, _) = run_binette(&contigs, &model, &cm, &[chimera, clean_g1], 2, &cfg);
        assert_eq!(sel.len(), 2);
        let mut sets: Vec<Vec<u32>> = sel.into_iter().map(|b| b.contigs).collect();
        sets.sort();
        assert_eq!(sets, vec![vec![0, 1, 2, 3, 4], vec![5, 6, 7, 8, 9]]);
    }

    #[test]
    fn test_consensus_across_three_binners() {
        // 3 binners each have a different subset of 4/5 contigs of G (0..5) plus a unique contaminant!
        // B1: {0,1,2,3} + c5 (dup M0)
        // B2: {1,2,3,4} + c6 (dup M1)
        // B3: {0,2,3,4} + c7 (dup M2)
        // Pairwise intersections each have only 3/5 contigs (C=60%),
        // pairwise unions have contamination (Q5<=50%),
        // but 3-binner consensus (>=2 of 3) has ALL 5 contigs {0,1,2,3,4} with 0 contamination (Q5=100%)!
        let model = make_test_model(5);
        let contigs = make_contigs(8, 100_000);
        let per_contig = vec![
            vec![model.marker_to_id["M0"]],
            vec![model.marker_to_id["M1"]],
            vec![model.marker_to_id["M2"]],
            vec![model.marker_to_id["M3"]],
            vec![model.marker_to_id["M4"]],
            vec![model.marker_to_id["M0"]],
            vec![model.marker_to_id["M1"]],
            vec![model.marker_to_id["M2"]],
        ];
        let cm = ContigMarkers::from_per_contig(8, per_contig);

        let bins = vec![
            InputBin {
                binner_idx: 0,
                contigs: vec![0, 1, 2, 3, 5],
                total_bp: 500_000,
            },
            InputBin {
                binner_idx: 1,
                contigs: vec![1, 2, 3, 4, 6],
                total_bp: 500_000,
            },
            InputBin {
                binner_idx: 2,
                contigs: vec![0, 2, 3, 4, 7],
                total_bp: 500_000,
            },
        ];

        let cfg = BinetteConfig::default();
        let (sel, _) = run_binette(&contigs, &model, &cm, &bins, 3, &cfg);
        assert_eq!(sel.len(), 1);
        assert_eq!(sel[0].contigs, vec![0, 1, 2, 3, 4]);
        assert!((sel[0].q5 - 100.0).abs() < 1e-6);
        assert!(matches!(
            sel[0].origin_kind,
            CandidateKind::Consensus | CandidateKind::ConsensusStrict
        ));
    }

    #[test]
    fn test_tie_break_blocks_unmarked_union_bloat() {
        // Two binners share clean 5-contig genome (0..5, M0..M4, Q5=100).
        // Binner 2 also includes unmarked foreign contig 5 (0 markers, +100kb).
        // A ∪ B has the exact same Q5=100; it must not beat the clean input bin A
        // or bloat on a zero-marker-gain tie.
        let model = make_test_model(5);
        let contigs = make_contigs(6, 100_000);
        let per_contig = vec![
            vec![model.marker_to_id["M0"]],
            vec![model.marker_to_id["M1"]],
            vec![model.marker_to_id["M2"]],
            vec![model.marker_to_id["M3"]],
            vec![model.marker_to_id["M4"]],
            vec![], // unmarked foreign contig
        ];
        let cm = ContigMarkers::from_per_contig(6, per_contig);

        let b1 = InputBin {
            binner_idx: 0,
            contigs: vec![0, 1, 2, 3, 4],
            total_bp: 500_000,
        };
        let b2 = InputBin {
            binner_idx: 1,
            contigs: vec![0, 1, 2, 3, 4, 5],
            total_bp: 600_000,
        };
        let b3 = InputBin {
            binner_idx: 2,
            contigs: vec![0, 1, 2, 3, 4],
            total_bp: 500_000,
        };

        let cfg = BinetteConfig::default();
        let (sel, _) = run_binette(&contigs, &model, &cm, &[b1, b2, b3], 3, &cfg);
        assert_eq!(sel.len(), 1);
        // 3-binner consensus (>=2 of 3) excludes unmarked single-binner contig 5.
        assert_eq!(sel[0].contigs, vec![0, 1, 2, 3, 4]);
    }

    #[test]
    fn test_min_consensus_votes_scaling() {
        assert_eq!(min_consensus_votes(2, 0.50), 2);
        assert_eq!(min_consensus_votes(3, 0.50), 2);
        assert_eq!(min_consensus_votes(4, 0.50), 2);
        assert_eq!(min_consensus_votes(5, 0.50), 3);
        assert_eq!(min_consensus_votes(6, 0.50), 3);
        assert_eq!(min_consensus_votes(7, 0.50), 4);
        assert_eq!(min_consensus_votes(8, 0.50), 4);

        assert_eq!(min_consensus_votes(4, 0.60), 3);
        assert_eq!(min_consensus_votes(5, 0.60), 3);
        assert_eq!(min_consensus_votes(6, 0.60), 4);
        assert_eq!(min_consensus_votes(5, 0.80), 4);
    }

    #[test]
    fn test_k5_consensus_rejects_two_of_five_foreign_inflation() {
        // 5 binners share clean genome G1 {0..5} (markers M0..M4, Q5=100).
        // Two binners (b0 and b4) also co-bin unmarked foreign contig 5 (+300kb, 0 markers) into G1,
        // while the other three binners (b1, b2, b3) assign contig 5 to a separate foreign bin.
        // With K=5, consensus requires ceil(5 * 0.50) = 3 votes and conflict-aware majority
        // tie-breaking rejects the 2-of-5 foreign-inflated candidate despite identical Q5=100.
        let model = make_test_model(5);
        let mut names = Vec::with_capacity(7);
        let mut lengths = Vec::with_capacity(7);
        let mut name_to_id = HashMap::with_capacity(7);
        for i in 0..7 {
            let name = format!("c{}", i);
            name_to_id.insert(name.clone(), i as u32);
            names.push(name);
            lengths.push(if i >= 5 { 300_000 } else { 100_000 });
        }
        let contigs = ContigIndex {
            names,
            lengths,
            name_to_id,
        };
        let per_contig = vec![
            vec![model.marker_to_id["M0"]],
            vec![model.marker_to_id["M1"]],
            vec![model.marker_to_id["M2"]],
            vec![model.marker_to_id["M3"]],
            vec![model.marker_to_id["M4"]],
            vec![], // unmarked foreign contig from another genome
            vec![], // companion contig in that foreign genome
        ];
        let cm = ContigMarkers::from_per_contig(7, per_contig);

        let bins = vec![
            InputBin {
                binner_idx: 0,
                contigs: vec![0, 1, 2, 3, 4, 5],
                total_bp: 800_000,
            },
            InputBin {
                binner_idx: 1,
                contigs: vec![0, 1, 2, 3, 4],
                total_bp: 500_000,
            },
            InputBin {
                binner_idx: 1,
                contigs: vec![5, 6],
                total_bp: 600_000,
            },
            InputBin {
                binner_idx: 2,
                contigs: vec![0, 1, 2, 3, 4],
                total_bp: 500_000,
            },
            InputBin {
                binner_idx: 2,
                contigs: vec![5, 6],
                total_bp: 600_000,
            },
            InputBin {
                binner_idx: 3,
                contigs: vec![0, 1, 2, 3, 4],
                total_bp: 500_000,
            },
            InputBin {
                binner_idx: 3,
                contigs: vec![5, 6],
                total_bp: 600_000,
            },
            InputBin {
                binner_idx: 4,
                contigs: vec![0, 1, 2, 3, 4, 5],
                total_bp: 800_000,
            },
        ];

        let cfg = BinetteConfig::default();
        let (sel, _) = run_binette(&contigs, &model, &cm, &bins, 5, &cfg);
        assert_eq!(sel.len(), 1);
        assert_eq!(sel[0].contigs, vec![0, 1, 2, 3, 4]);
        assert!((sel[0].q5 - 100.0).abs() < 1e-6);
        assert!((sel[0].maj_bp_frac - 1.0).abs() < 1e-6);
    }

    #[test]
    fn test_k4_tie_break_prefers_three_of_four_over_conflicting_two_of_four() {
        // 4 binners share core {0..5} (markers M0..M4, Q5=100).
        // Contig 5 (unmarked, true) is supported by 3 of 4 binners (b0, b1, b2) and unbinned in b3.
        // Contig 6 (unmarked, foreign) is placed in G1 by b0 and b3, but assigned to a separate
        // foreign bin by b1 and b2 (2 agree vs 2 conflict).
        // Strict majority (3/4 -> {0..6}) beats both conflicting 2/4 ({0..7}) and 4/4 ({0..5}).
        let model = make_test_model(5);
        let contigs = make_contigs(8, 100_000);
        let per_contig = vec![
            vec![model.marker_to_id["M0"]],
            vec![model.marker_to_id["M1"]],
            vec![model.marker_to_id["M2"]],
            vec![model.marker_to_id["M3"]],
            vec![model.marker_to_id["M4"]],
            vec![], // true unmarked contig in 3/4 binners
            vec![], // foreign unmarked contig in 2/4 binners, conflicting in b1 and b2
            vec![], // companion contig in foreign bin
        ];
        let cm = ContigMarkers::from_per_contig(8, per_contig);

        let bins = vec![
            InputBin {
                binner_idx: 0,
                contigs: vec![0, 1, 2, 3, 4, 5, 6],
                total_bp: 700_000,
            },
            InputBin {
                binner_idx: 1,
                contigs: vec![0, 1, 2, 3, 4, 5],
                total_bp: 600_000,
            },
            InputBin {
                binner_idx: 1,
                contigs: vec![6, 7],
                total_bp: 200_000,
            },
            InputBin {
                binner_idx: 2,
                contigs: vec![0, 1, 2, 3, 4, 5],
                total_bp: 600_000,
            },
            InputBin {
                binner_idx: 2,
                contigs: vec![6, 7],
                total_bp: 200_000,
            },
            InputBin {
                binner_idx: 3,
                contigs: vec![0, 1, 2, 3, 4, 6],
                total_bp: 600_000,
            },
        ];

        let cfg = BinetteConfig::default();
        let (sel, _) = run_binette(&contigs, &model, &cm, &bins, 4, &cfg);
        assert_eq!(sel.len(), 1);
        assert_eq!(sel[0].contigs, vec![0, 1, 2, 3, 4, 5]);
        assert_eq!(sel[0].origin_kind, CandidateKind::ConsensusStrict);
        assert!((sel[0].maj_bp_frac - 1.0).abs() < 1e-6);
    }

    #[test]
    fn test_contaminated_binner_does_not_inflate_clean_consensus_on_tie() {
        // 5 binners share clean 5-contig genome {0..5} (markers M0..M4, Q5=100).
        // b0 (clean) and b4 (contaminated: includes duplicate M0 on contig 6, X=20%) both include
        // unmarked foreign contig 5 (+300kb), while b1, b2, b3 leave contig 5 unbinned.
        // Because b4 has X > 5% and >= 2 clean binners exist, b4 cannot cast a positive vote,
        // so clean {0..5} wins over {0..6} on identical Q5=100.
        let model = make_test_model(5);
        let mut names = Vec::with_capacity(7);
        let mut lengths = Vec::with_capacity(7);
        let mut name_to_id = HashMap::with_capacity(7);
        for i in 0..7 {
            let name = format!("c{}", i);
            name_to_id.insert(name.clone(), i as u32);
            names.push(name);
            let len = match i {
                5 => 150_000,
                6 => 40_000,
                _ => 100_000,
            };
            lengths.push(len);
        }
        let contigs = ContigIndex {
            names,
            lengths,
            name_to_id,
        };
        let per_contig = vec![
            vec![model.marker_to_id["M0"]],
            vec![model.marker_to_id["M1"]],
            vec![model.marker_to_id["M2"]],
            vec![model.marker_to_id["M3"]],
            vec![model.marker_to_id["M4"]],
            vec![],                         // unmarked foreign contig
            vec![model.marker_to_id["M0"]], // duplicate marker making b4 contaminated (X=20%)
        ];
        let cm = ContigMarkers::from_per_contig(7, per_contig);

        let bins = vec![
            InputBin {
                binner_idx: 0,
                contigs: vec![0, 1, 2, 3, 4, 5],
                total_bp: 650_000,
            },
            InputBin {
                binner_idx: 1,
                contigs: vec![0, 1, 2, 3, 4],
                total_bp: 500_000,
            },
            InputBin {
                binner_idx: 2,
                contigs: vec![0, 1, 2, 3, 4],
                total_bp: 500_000,
            },
            InputBin {
                binner_idx: 3,
                contigs: vec![0, 1, 2, 3, 4],
                total_bp: 500_000,
            },
            InputBin {
                binner_idx: 4,
                contigs: vec![0, 1, 2, 3, 4, 5, 6],
                total_bp: 690_000,
            },
        ];

        let cfg = BinetteConfig::default();
        let (sel, _) = run_binette(&contigs, &model, &cm, &bins, 5, &cfg);
        assert_eq!(sel.len(), 1);
        assert_eq!(sel[0].contigs, vec![0, 1, 2, 3, 4]);
        assert!((sel[0].q5 - 100.0).abs() < 1e-6);
    }

    #[test]
    fn test_equal_q5_tie_prefers_lower_contamination_and_is_deterministic() {
        // 25 markers (4% each):
        //   Bin A: 20 markers (C=80%, X=0%, Q5=80).
        //   Bin B: 25 markers + 1 duplicate (C=100%, X=4%, Q5=80).
        // Both have identical Q5=80; lower contamination (X=0% vs X=4%) wins.
        let model = make_test_model(25);
        let contigs = make_contigs(26, 25_000);
        let mut per_contig: Vec<Vec<u16>> = (0..25)
            .map(|i| vec![model.marker_to_id[&format!("M{}", i)]])
            .collect();
        per_contig.push(vec![model.marker_to_id["M0"]]); // duplicate M0 on contig 25
        let cm = ContigMarkers::from_per_contig(26, per_contig);

        let b1 = InputBin {
            binner_idx: 0,
            contigs: (0..20).collect(),
            total_bp: 500_000,
        };
        let b2 = InputBin {
            binner_idx: 1,
            contigs: (0..26).collect(),
            total_bp: 650_000,
        };

        let mut cfg1 = BinetteConfig::default();
        cfg1.threads = 1;
        let mut cfg4 = BinetteConfig::default();
        cfg4.threads = 4;

        let (sel1, _) = run_binette(&contigs, &model, &cm, &[b1.clone(), b2.clone()], 2, &cfg1);
        let (sel4, _) = run_binette(&contigs, &model, &cm, &[b1, b2], 2, &cfg4);

        assert_eq!(sel1.len(), 1);
        assert_eq!(sel4.len(), 1);
        assert_eq!(sel1[0].contigs, sel4[0].contigs);
        assert!((sel1[0].contamination - 0.0).abs() < 1e-6);
        assert_eq!(sel1[0].contigs, (0..20).collect::<Vec<u32>>());
    }

    #[test]
    fn test_multithread_parity_across_multiple_genomes_and_candidates() {
        // Construct 4 distinct genomes x 3 binners = 12 overlapping input bins so both
        // Stage 1 parallel input scoring and Stage 8 parallel candidate agreement scoring
        // dispatch real work across multiple threads when threads = 4.
        let model = make_test_model(20);
        let n_genomes = 4usize;
        let ctgs_per_genome = 20usize;
        let total_ctgs = n_genomes * ctgs_per_genome;
        let contigs = make_contigs(total_ctgs, 25_000);
        let mut per_contig: Vec<Vec<u16>> = Vec::with_capacity(total_ctgs);
        for _g in 0..n_genomes {
            for m in 0..ctgs_per_genome {
                per_contig.push(vec![model.marker_to_id[&format!("M{}", m)]]);
            }
        }
        let cm = ContigMarkers::from_per_contig(total_ctgs, per_contig);

        let mut input_bins = Vec::new();
        for g in 0..n_genomes {
            let base = (g * ctgs_per_genome) as u32;
            let next_base = (((g + 1) % n_genomes) * ctgs_per_genome) as u32;
            // Binner 0: clean 18-contig genome bin.
            let c0: Vec<u32> = (base..base + 18).collect();
            input_bins.push(InputBin {
                binner_idx: 0,
                total_bp: (c0.len() as u64) * 25_000,
                contigs: c0,
            });
            // Binner 1: 18-contig shifted genome bin (union with binner 0 gives 20/20 markers).
            let c1: Vec<u32> = (base + 2..base + 20).collect();
            input_bins.push(InputBin {
                binner_idx: 1,
                total_bp: (c1.len() as u64) * 25_000,
                contigs: c1,
            });
            // Binner 2: chimeric bin merging 16 contigs of genome g + 4 contigs of next genome.
            let mut c2: Vec<u32> = (base..base + 16).collect();
            c2.extend(next_base..next_base + 4);
            c2.sort_unstable();
            input_bins.push(InputBin {
                binner_idx: 2,
                total_bp: (c2.len() as u64) * 25_000,
                contigs: c2,
            });
        }

        let mut cfg1 = BinetteConfig::default();
        cfg1.threads = 1;
        let mut cfg4 = BinetteConfig::default();
        cfg4.threads = 4;

        let (sel1, stats1) = run_binette(&contigs, &model, &cm, &input_bins, 3, &cfg1);
        let (sel4, stats4) = run_binette(&contigs, &model, &cm, &input_bins, 3, &cfg4);

        assert_eq!(sel1.len(), 4);
        assert!(stats1.n_candidates_retained > 4);
        assert_eq!(stats1.n_candidates_generated, stats4.n_candidates_generated);
        assert_eq!(stats1.n_candidates_retained, stats4.n_candidates_retained);
        assert_eq!(sel1.len(), sel4.len());
        for (a, b) in sel1.iter().zip(&sel4) {
            assert_eq!(a.bin_id, b.bin_id);
            assert_eq!(a.contigs, b.contigs);
            assert_eq!(a.q5.to_bits(), b.q5.to_bits());
            assert_eq!(a.maj_bp_frac.to_bits(), b.maj_bp_frac.to_bits());
            assert_eq!(a.mean_agree_frac.to_bits(), b.mean_agree_frac.to_bits());
        }
    }

    #[test]
    fn test_synth_min_q5_and_synth_max_contam_controls() {
        // 10 markers (10% each):
        //   Shared core (contigs 0..4): 4 markers -> C=40%, X=0%, Q5=40 (clean intersection).
        //   Bin 1 (contigs 0..4 + 4..6): core + 2 dup markers (M0, M1) -> C=40%, X=20%, Q5=-60.
        //   Bin 2 (contigs 0..4 + 6..8): core + 2 dup markers (M2, M3) -> C=40%, X=20%, Q5=-60.
        // Neither input bin passes min_q5=10, while their intersection has Q5=40, X=0.
        let model = make_test_model(10);
        let contigs = make_contigs(8, 60_000);
        let per_contig = vec![
            vec![model.marker_to_id["M0"]],
            vec![model.marker_to_id["M1"]],
            vec![model.marker_to_id["M2"]],
            vec![model.marker_to_id["M3"]],
            vec![model.marker_to_id["M0"]],
            vec![model.marker_to_id["M1"]],
            vec![model.marker_to_id["M2"]],
            vec![model.marker_to_id["M3"]],
        ];
        let cm = ContigMarkers::from_per_contig(8, per_contig);
        let b1 = InputBin {
            binner_idx: 0,
            contigs: vec![0, 1, 2, 3, 4, 5],
            total_bp: 360_000,
        };
        let b2 = InputBin {
            binner_idx: 1,
            contigs: vec![0, 1, 2, 3, 6, 7],
            total_bp: 360_000,
        };

        // Under default synth_min_q5=50.0, even with min_q5=10.0, the Q5=40 intersection is gated out.
        let mut cfg_default_guard = BinetteConfig::default();
        cfg_default_guard.min_q5 = 10.0;
        let (sel_gated, _) = run_binette(
            &contigs,
            &model,
            &cm,
            &[b1.clone(), b2.clone()],
            2,
            &cfg_default_guard,
        );
        assert!(
            sel_gated.is_empty(),
            "Default synth_min_q5=50 guard should block Q5=40 synthetic bin"
        );

        // Lowering synth_min_q5 to 10.0 admits the clean Q5=40 intersection.
        let mut cfg_lowered = BinetteConfig::default();
        cfg_lowered.min_q5 = 10.0;
        cfg_lowered.synth_min_q5 = 10.0;
        let (sel_ok, _) = run_binette(&contigs, &model, &cm, &[b1, b2], 2, &cfg_lowered);
        assert_eq!(sel_ok.len(), 1);
        assert_eq!(sel_ok[0].origin_kind, CandidateKind::Intersect);
        assert_eq!(sel_ok[0].contigs, vec![0, 1, 2, 3]);
        assert!((sel_ok[0].q5 - 40.0).abs() < 1e-6);

        // Verify synth_max_contam gates synthetic bins with X > synth_max_contam.
        // 25 markers (4% each): 25 unique + 4 dups in shared core => C=100%, X=16%, Q5=20.0.
        let model25 = make_test_model(25);
        let contigs25 = make_contigs(33, 20_000);
        let mut pc25: Vec<Vec<u16>> = (0..25)
            .map(|i| vec![model25.marker_to_id[&format!("M{}", i)]])
            .collect();
        // Contigs 25..29 carry 4 duplicate markers (X=16% in the shared core 0..29).
        for i in 0..4 {
            pc25.push(vec![model25.marker_to_id[&format!("M{}", i)]]);
        }
        // Contigs 29..31 extra dups in Bin A; 31..33 extra dups in Bin B (input bins have X=24%, Q5=-20).
        pc25.push(vec![model25.marker_to_id["M5"]]);
        pc25.push(vec![model25.marker_to_id["M6"]]);
        pc25.push(vec![model25.marker_to_id["M7"]]);
        pc25.push(vec![model25.marker_to_id["M8"]]);
        let cm25 = ContigMarkers::from_per_contig(33, pc25);
        let mut c_a: Vec<u32> = (0..29).collect();
        c_a.extend([29, 30]);
        let mut c_b: Vec<u32> = (0..29).collect();
        c_b.extend([31, 32]);
        let bin_a = InputBin {
            binner_idx: 0,
            total_bp: (c_a.len() as u64) * 20_000,
            contigs: c_a,
        };
        let bin_b = InputBin {
            binner_idx: 1,
            total_bp: (c_b.len() as u64) * 20_000,
            contigs: c_b,
        };

        let mut cfg_strict_x = BinetteConfig::default();
        cfg_strict_x.min_q5 = 10.0;
        cfg_strict_x.synth_min_q5 = 10.0;
        cfg_strict_x.synth_max_contam = 15.0;
        let (sel_strict_x, _) = run_binette(
            &contigs25,
            &model25,
            &cm25,
            &[bin_a.clone(), bin_b.clone()],
            2,
            &cfg_strict_x,
        );
        assert!(
            sel_strict_x.is_empty(),
            "synth_max_contam=15.0 should reject synthetic intersection with X=16%"
        );

        let mut cfg_relaxed_x = cfg_strict_x;
        cfg_relaxed_x.synth_max_contam = 20.0;
        let (sel_relaxed_x, _) = run_binette(
            &contigs25,
            &model25,
            &cm25,
            &[bin_a, bin_b],
            2,
            &cfg_relaxed_x,
        );
        assert_eq!(sel_relaxed_x.len(), 1);
        assert_eq!(sel_relaxed_x[0].origin_kind, CandidateKind::Intersect);
        assert!((sel_relaxed_x[0].contamination - 16.0).abs() < 1e-6);
    }

    #[test]
    fn test_synth_thresholds_enforced_after_subtraction() {
        // Part 1: Synthetic candidate starts at Q5=60 (>= synth_min_q5=50), then loses
        // two markers to a higher-Q5 bin and drops to Q5=40 (< 50, >= min_q5=20).
        let model = make_test_model(10);
        let contigs = make_contigs(22, 30_000);
        let mut pc: Vec<Vec<u16>> = vec![vec![]; 22];
        // Shared core contigs 0..10: contigs 0..6 carry M0..M5 (Q5=60), contigs 6..10 unmarked.
        for i in 0..6 {
            pc[i] = vec![model.marker_to_id[&format!("M{}", i)]];
        }
        // Contigs 10,11 (Bin 0 extras) and 12,13 (Bin 1 extras) add duplicate markers on
        // contigs NOT claimed by Bin 2 (M2..M5) so both input bins stay X=20% (Q5=-40 / -60)
        // before and after subtraction, while their intersection 0..10 has C=60%, X=0%, Q5=60.
        pc[10] = vec![model.marker_to_id["M2"]];
        pc[11] = vec![model.marker_to_id["M3"]];
        pc[12] = vec![model.marker_to_id["M4"]];
        pc[13] = vec![model.marker_to_id["M5"]];
        // Contigs 14..22 + shared 0,1 form Bin 2 with all 10 markers (C=100%, X=0%, Q5=100).
        for i in 0..8 {
            pc[14 + i] = vec![model.marker_to_id[&format!("M{}", i + 2)]];
        }
        let cm = ContigMarkers::from_per_contig(22, pc);

        let bin0 = InputBin {
            binner_idx: 0,
            total_bp: 12 * 30_000,
            contigs: vec![0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11],
        };
        let bin1 = InputBin {
            binner_idx: 1,
            total_bp: 12 * 30_000,
            contigs: vec![0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 12, 13],
        };
        let bin2 = InputBin {
            binner_idx: 2,
            total_bp: 10 * 30_000,
            contigs: vec![0, 1, 14, 15, 16, 17, 18, 19, 20, 21],
        };

        let cfg = BinetteConfig::default(); // min_q5=20, synth_min_q5=50, synth_max_contam=15
        let (sel, _) = run_binette(
            &contigs,
            &model,
            &cm,
            &[bin0.clone(), bin1.clone(), bin2.clone()],
            3,
            &cfg,
        );
        for b in &sel {
            if b.origin_kind != CandidateKind::Input {
                assert!(
                    b.q5 >= cfg.min_q5.max(cfg.synth_min_q5),
                    "subtracted synthetic bin violated synth_min_q5: {:?}",
                    b
                );
                assert!(
                    b.contamination <= cfg.synth_max_contam,
                    "subtracted synthetic bin violated synth_max_contam: {:?}",
                    b
                );
            }
        }
        assert_eq!(sel.len(), 1, "Q5=40 subtracted synthetic remnant must be rejected");

        // Lowering synth_min_q5 to 35 admits the Q5=40 subtracted synthetic remnant.
        let mut cfg_low = cfg.clone();
        cfg_low.synth_min_q5 = 35.0;
        let (sel_low, _) = run_binette(&contigs, &model, &cm, &[bin0, bin1, bin2], 3, &cfg_low);
        assert_eq!(sel_low.len(), 2);
        let sub_synth = sel_low
            .iter()
            .find(|b| b.origin_kind != CandidateKind::Input)
            .expect("expected subtracted synthetic bin under lowered synth_min_q5");
        assert!(sub_synth.was_subtracted);
        assert!((sub_synth.q5 - 40.0).abs() < 1e-6);

        // Part 2: Contamination guard after subtraction via domain switch.
        // Domain 0 ("D0") has 10 markers; Domain 1 ("D1") has 25 markers.
        let mut domains: BTreeMap<String, Vec<Vec<String>>> = BTreeMap::new();
        domains.insert(
            "D0".to_string(),
            (0..10).map(|i| vec![format!("A{}", i)]).collect(),
        );
        domains.insert(
            "D1".to_string(),
            (0..25).map(|i| vec![format!("B{}", i)]).collect(),
        );
        let model2 = MarkerModel::from_marker_sets(&domains);
        // Contigs 0..9: carry A0..A8 (so shared core 0..38 has D0 C=90%, X=0%, Q5=90).
        // Contigs 9..38: carry B0..B24 plus 4 duplicates B0..B3 (D1 C=100%, X=16%, Q5=20).
        // Contigs 38..42: extra A/B dups for Bin A (38,39) and Bin B (40,41) so both input bins
        //   fail Q5 (D0 X=20% Q5=-10, D1 X=24% Q5=-20), while intersection 0..38 has D0 Q5=90, X=0%.
        // Bin C has 0..9 + 42 (carrying A9) + 43 -> D0 C=100%, X=0%, Q5=100, selected first!
        // After Bin C claims 0..9, intersection 0..38 drops to 9..38 (29/38 > 50% bp, 580kb >= 200kb)
        // and switches to D1 (C=100%, X=16%, Q5=20 >= synth_min_q5=15, X=16% > synth_max_contam=15).
        let contigs2 = make_contigs(44, 20_000);
        let mut pc2: Vec<Vec<u16>> = vec![vec![]; 44];
        for i in 0..9 {
            pc2[i] = vec![model2.marker_to_id[&format!("A{}", i)]];
        }
        for i in 0..25 {
            pc2[9 + i] = vec![model2.marker_to_id[&format!("B{}", i)]];
        }
        for i in 0..4 {
            pc2[34 + i] = vec![model2.marker_to_id[&format!("B{}", i)]];
        }
        pc2[38] = vec![model2.marker_to_id["A0"], model2.marker_to_id["B4"]];
        pc2[39] = vec![model2.marker_to_id["A1"], model2.marker_to_id["B5"]];
        pc2[40] = vec![model2.marker_to_id["A2"], model2.marker_to_id["B6"]];
        pc2[41] = vec![model2.marker_to_id["A3"], model2.marker_to_id["B7"]];
        pc2[42] = vec![model2.marker_to_id["A9"]];
        let cm2 = ContigMarkers::from_per_contig(44, pc2);

        let mut ca: Vec<u32> = (0..38).collect();
        ca.extend([38, 39]);
        let mut cb: Vec<u32> = (0..38).collect();
        cb.extend([40, 41]);
        let mut cc: Vec<u32> = (0..9).collect();
        cc.extend([42, 43]);

        let ba = InputBin {
            binner_idx: 0,
            total_bp: (ca.len() as u64) * 20_000,
            contigs: ca,
        };
        let bb = InputBin {
            binner_idx: 1,
            total_bp: (cb.len() as u64) * 20_000,
            contigs: cb,
        };
        let bc = InputBin {
            binner_idx: 2,
            total_bp: (cc.len() as u64) * 20_000,
            contigs: cc,
        };

        let mut cfg_x = BinetteConfig::default();
        cfg_x.min_q5 = 15.0;
        cfg_x.synth_min_q5 = 15.0;
        cfg_x.synth_max_contam = 15.0;
        let (sel_x, _) = run_binette(
            &contigs2,
            &model2,
            &cm2,
            &[ba.clone(), bb.clone(), bc.clone()],
            3,
            &cfg_x,
        );
        assert_eq!(
            sel_x.len(),
            1,
            "subtracted synthetic bin with X=16% > synth_max_contam=15% must be rejected: {:?}",
            sel_x
        );

        let mut cfg_x_ok = cfg_x;
        cfg_x_ok.synth_max_contam = 20.0;
        let (sel_x_ok, _) = run_binette(&contigs2, &model2, &cm2, &[ba, bb, bc], 3, &cfg_x_ok);
        assert_eq!(sel_x_ok.len(), 2);
        let sub_d1 = sel_x_ok
            .iter()
            .find(|b| b.origin_kind != CandidateKind::Input)
            .expect("expected subtracted synthetic bin when synth_max_contam=20");
        assert!(sub_d1.was_subtracted);
        assert!((sub_d1.contamination - 16.0).abs() < 1e-6);
    }
}
