//! `bbsplit`: Multi-reference competitive read binning and decontamination.
//!
//! Builds a single unified CSR minimizer seed index tagged by `(contig_id, pos, strand)`
//! across all references, scores each read or read pair competitively against all
//! references in one lookup pass using fast gapless checking plus banded DP verification,
//! and writes synchronized split FASTQ outputs along with `refstats` and `scafstats`.

use std::collections::HashMap;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;
use std::sync::Arc;
use std::thread;
use std::time::Instant;

use crate::cli::{expand_ref_paths, ref_name_from_path, ParsedArgs};
use crate::io::{load_fasta_records, normalize_output_key, PairInput, PairWriter, ReadUnit};
use crate::seq::{for_each_minimizer, normalize_dna, revcomp_into, splitmix64};

const SCORE_MATCH: i32 = 100;
const SCORE_MISMATCH: i32 = -150;
const SCORE_GAP: i32 = -200;
const PAIR_CONCORDANT_BONUS: i32 = 200;
const MAX_INSERT_CONCORDANT: i32 = 2000;
const MAX_SEED_OCC: u32 = 256;
const MASKED_COUNT: u32 = u32::MAX;
const EMPTY_KEY: u32 = u32::MAX;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AmbigMode {
    Best,
    Toss,
    All,
    Random,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Ambig2Mode {
    Best,
    Toss,
    All,
    Split,
    Random,
}

impl AmbigMode {
    fn parse(s: &str) -> Result<Self, String> {
        match s.to_ascii_lowercase().as_str() {
            "best" | "first" => Ok(Self::Best),
            "toss" => Ok(Self::Toss),
            "all" => Ok(Self::All),
            "random" => Ok(Self::Random),
            other => Err(format!("invalid ambiguous mode '{other}'")),
        }
    }
}

impl Ambig2Mode {
    fn parse(s: &str) -> Result<Self, String> {
        match s.to_ascii_lowercase().as_str() {
            "best" | "first" => Ok(Self::Best),
            "toss" => Ok(Self::Toss),
            "all" => Ok(Self::All),
            "split" => Ok(Self::Split),
            "random" => Ok(Self::Random),
            other => Err(format!("invalid ambiguous2 mode '{other}'")),
        }
    }
}

struct RefInfo {
    name: String,
    #[allow(dead_code)]
    total_bases: u64,
}

struct Scaffold {
    ref_id: u32,
    name: String,
    seq: Vec<u8>,
}

#[derive(Clone, Copy)]
struct Bucket {
    key: u32,
    offset: u32,
    count: u32,
}

/// Unified CSR seed index spanning all references simultaneously.
struct UnifiedSeedIndex {
    k: usize,
    w: usize,
    refs: Vec<RefInfo>,
    scaffolds: Vec<Scaffold>,
    mask: usize,
    buckets: Vec<Bucket>,
    /// Packed `(contig_id << 32) | ((is_rev as u64) << 31) | (pos as u64)`.
    postings: Vec<u64>,
}

impl UnifiedSeedIndex {
    fn build(ref_specs: &[(String, Vec<String>)], k: usize, w_opt: Option<usize>) -> Result<Self, String> {
        let mut refs = Vec::with_capacity(ref_specs.len());
        let mut scaffolds = Vec::new();
        let mut total_ref_bases = 0u64;

        for (ref_idx, (ref_name, paths)) in ref_specs.iter().enumerate() {
            let mut ref_bases = 0u64;
            for p in paths {
                let recs = load_fasta_records(p)
                    .map_err(|e| format!("failed to read reference '{p}': {e}"))?;
                for (header, raw_seq) in recs {
                    let seq = normalize_dna(&raw_seq);
                    if seq.len() < k {
                        continue;
                    }
                    let scaf_name = header
                        .split_whitespace()
                        .next()
                        .unwrap_or(&header)
                        .to_string();
                    ref_bases += seq.len() as u64;
                    scaffolds.push(Scaffold {
                        ref_id: ref_idx as u32,
                        name: scaf_name,
                        seq,
                    });
                }
            }
            total_ref_bases += ref_bases;
            refs.push(RefInfo {
                name: ref_name.clone(),
                total_bases: ref_bases,
            });
        }

        // Choose minimizer window automatically based on total reference length unless overridden.
        let w = w_opt.unwrap_or_else(|| {
            if total_ref_bases < 250_000 {
                1
            } else if total_ref_bases < 4_000_000 {
                2
            } else {
                3
            }
        });

        let est_entries = ((total_ref_bases as f64) * 2.0 / (w as f64 + 1.0)) as usize;
        let init_cap = ((est_entries.max(512) * 3) / 2)
            .next_power_of_two()
            .max(1024);

        let mut buckets = vec![
            Bucket {
                key: EMPTY_KEY,
                offset: 0,
                count: 0,
            };
            init_cap
        ];
        let mut mask = init_cap - 1;
        let mut occupied = 0usize;

        // Pass 1: count occurrences per canonical minimizer key across all references.
        for scaf in &scaffolds {
            for_each_minimizer(&scaf.seq, k, w, |kmer, _pos, _is_rev| {
                if occupied * 10 >= buckets.len() * 7 {
                    grow_buckets(&mut buckets, &mut mask);
                }
                let mut idx = (splitmix64(kmer as u64) as usize) & mask;
                loop {
                    let b = &mut buckets[idx];
                    if b.key == EMPTY_KEY {
                        b.key = kmer;
                        b.count = 1;
                        occupied += 1;
                        break;
                    } else if b.key == kmer {
                        if b.count != MASKED_COUNT {
                            if b.count >= MAX_SEED_OCC {
                                b.count = MASKED_COUNT;
                            } else {
                                b.count += 1;
                            }
                        }
                        break;
                    }
                    idx = (idx + 1) & mask;
                }
            });
        }

        // Prefix sum to assign contiguous CSR slices for all non-masked keys.
        let mut total_postings = 0u64;
        for b in &mut buckets {
            if b.key != EMPTY_KEY && b.count != MASKED_COUNT {
                b.offset = total_postings as u32;
                total_postings += b.count as u64;
                b.count = 0; // Reuse `count` as the write cursor during Pass 2.
            }
        }

        let mut postings = vec![0u64; total_postings as usize];

        // Pass 2: populate CSR postings with `(contig_id, pos, is_rev)`.
        for (cid, scaf) in scaffolds.iter().enumerate() {
            let cid_hi = (cid as u64) << 32;
            for_each_minimizer(&scaf.seq, k, w, |kmer, pos, is_rev| {
                let mut idx = (splitmix64(kmer as u64) as usize) & mask;
                loop {
                    let b = &mut buckets[idx];
                    if b.key == kmer {
                        if b.count != MASKED_COUNT {
                            let write_pos = (b.offset + b.count) as usize;
                            let packed = cid_hi | ((is_rev as u64) << 31) | (pos as u64);
                            postings[write_pos] = packed;
                            b.count += 1;
                        }
                        break;
                    }
                    idx = (idx + 1) & mask;
                }
            });
        }

        Ok(Self {
            k,
            w,
            refs,
            scaffolds,
            mask,
            buckets,
            postings,
        })
    }

    #[inline]
    fn lookup(&self, kmer: u32) -> &[u64] {
        let mut idx = (splitmix64(kmer as u64) as usize) & self.mask;
        loop {
            let b = &self.buckets[idx];
            if b.key == kmer {
                if b.count == MASKED_COUNT || b.count == 0 {
                    return &[];
                }
                let start = b.offset as usize;
                let end = start + b.count as usize;
                return &self.postings[start..end];
            }
            if b.key == EMPTY_KEY {
                return &[];
            }
            idx = (idx + 1) & self.mask;
        }
    }
}

fn grow_buckets(buckets: &mut Vec<Bucket>, mask: &mut usize) {
    let new_cap = buckets.len() * 2;
    let new_mask = new_cap - 1;
    let mut new_buckets = vec![
        Bucket {
            key: EMPTY_KEY,
            offset: 0,
            count: 0,
        };
        new_cap
    ];
    for b in buckets.iter() {
        if b.key != EMPTY_KEY {
            let mut idx = (splitmix64(b.key as u64) as usize) & new_mask;
            while new_buckets[idx].key != EMPTY_KEY {
                idx = (idx + 1) & new_mask;
            }
            new_buckets[idx] = *b;
        }
    }
    *buckets = new_buckets;
    *mask = new_mask;
}

#[derive(Clone, Copy, Debug)]
struct AlignHit {
    ref_id: u32,
    contig_id: u32,
    ref_start: i32,
    is_rev: bool,
    score: i32,
}

#[derive(Clone, Copy)]
struct SeedVote {
    key: u64,
    contig_id: u32,
    is_rev: bool,
    diag: i32,
    votes: u16,
}

/// Reusable thread-local scratch buffers to eliminate per-read allocations.
struct WorkerScratch {
    fwd: Vec<u8>,
    rc: Vec<u8>,
    raw_hits: Vec<(u64, i32)>,
    candidates: Vec<SeedVote>,
    dp_prev: Vec<(i32, u16)>,
    dp_curr: Vec<(i32, u16)>,
}

impl WorkerScratch {
    fn new() -> Self {
        Self {
            fwd: Vec::with_capacity(512),
            rc: Vec::with_capacity(512),
            raw_hits: Vec::with_capacity(1024),
            candidates: Vec::with_capacity(64),
            dp_prev: Vec::with_capacity(64),
            dp_curr: Vec::with_capacity(64),
        }
    }
}

#[derive(Clone, Copy)]
struct AlignParams {
    minid: f64,
    minratio: f64,
    maxindel: usize,
    minhits: usize,
    ambiguous: AmbigMode,
    ambiguous2: Ambig2Mode,
}

/// Align a single read against the unified multi-reference index, returning verified hits
/// (keeping top sites across all candidate references).
fn align_read(
    index: &UnifiedSeedIndex,
    raw_seq: &[u8],
    params: AlignParams,
    scratch: &mut WorkerScratch,
) -> Vec<AlignHit> {
    let read_len = raw_seq.len();
    if read_len < index.k {
        return Vec::new();
    }

    scratch.fwd.clear();
    scratch.fwd.reserve(read_len);
    for &b in raw_seq {
        scratch.fwd.push(match b {
            b'a' | b'A' => b'A',
            b'c' | b'C' => b'C',
            b'g' | b'G' => b'G',
            b't' | b'T' | b'u' | b'U' => b'T',
            _ => b'N',
        });
    }

    scratch.raw_hits.clear();
    let k = index.k;
    for_each_minimizer(&scratch.fwd, k, index.w, |kmer, read_pos, read_is_rev| {
        let plist = index.lookup(kmer);
        if plist.is_empty() {
            return;
        }
        for &packed in plist {
            let contig_id = (packed >> 32) as u32;
            let ref_is_rev = ((packed >> 31) & 1) != 0;
            let ref_pos = (packed & 0x7FFF_FFFF) as i32;
            let align_rev = read_is_rev ^ ref_is_rev;
            let q_pos = if !align_rev {
                read_pos as i32
            } else {
                (read_len - k) as i32 - (read_pos as i32)
            };
            let diag = ref_pos - q_pos;
            // Bin diagonals into 16 bp buckets so indels up to maxindel still cluster.
            let diag_bin = ((diag >> 4) + (1 << 29)) as u32 & 0x7FFF_FFFF;
            let key = ((contig_id as u64) << 32) | ((align_rev as u64) << 31) | (diag_bin as u64);
            scratch.raw_hits.push((key, diag));
        }
    });

    if scratch.raw_hits.is_empty() {
        return Vec::new();
    }

    scratch.raw_hits.sort_unstable_by_key(|x| x.0);

    // Aggregate seed votes per `(contig_id, strand, diag_bin)`.
    scratch.candidates.clear();
    let mut i = 0;
    let mut max_votes = 0u16;
    while i < scratch.raw_hits.len() {
        let key = scratch.raw_hits[i].0;
        let mut j = i + 1;
        while j < scratch.raw_hits.len() && scratch.raw_hits[j].0 == key {
            j += 1;
        }
        let votes = (j - i).min(u16::MAX as usize) as u16;
        if (votes as usize) >= params.minhits {
            let diag = scratch.raw_hits[i + (j - i) / 2].1;
            let contig_id = (key >> 32) as u32;
            let is_rev = ((key >> 31) & 1) != 0;
            if votes > max_votes {
                max_votes = votes;
            }
            scratch.candidates.push(SeedVote {
                key,
                contig_id,
                is_rev,
                diag,
                votes,
            });
        }
        i = j;
    }

    if scratch.candidates.is_empty() {
        return Vec::new();
    }

    // Sort candidates descending by vote count.
    scratch
        .candidates
        .sort_unstable_by(|a, b| b.votes.cmp(&a.votes).then_with(|| a.key.cmp(&b.key)));

    // Skip single-hit noise when strong multi-hit candidates exist, and cap candidates per read.
    let vote_floor = if max_votes >= 3 {
        (max_votes / 3).max(2).max(params.minhits as u16)
    } else {
        params.minhits as u16
    };
    let max_total_cands = if max_votes <= 1 && read_len >= 80 {
        3usize
    } else {
        8usize
    };
    let mut selected: Vec<SeedVote> = Vec::with_capacity(max_total_cands + 4);
    let mut per_ref_count: HashMap<u32, u8> = HashMap::new();
    for cand in &scratch.candidates {
        if cand.votes < vote_floor {
            break;
        }
        let ref_id = index.scaffolds[cand.contig_id as usize].ref_id;
        let dup = selected.iter().any(|s| {
            s.contig_id == cand.contig_id
                && s.is_rev == cand.is_rev
                && (s.diag - cand.diag).abs() <= (params.maxindel as i32 + 16)
        });
        if dup {
            continue;
        }
        let rc_entry = per_ref_count.entry(ref_id).or_insert(0);
        if selected.len() < max_total_cands || (*rc_entry == 0 && cand.votes * 2 >= max_votes) {
            selected.push(*cand);
            *rc_entry += 1;
            if selected.len() >= max_total_cands + 4 {
                break;
            }
        }
    }

    let need_rc = selected.iter().any(|c| c.is_rev);
    if need_rc {
        revcomp_into(&scratch.fwd, &mut scratch.rc);
    }

    let max_possible_score = (read_len as f64) * (SCORE_MATCH as f64);
    let min_score = (max_possible_score * params.minratio).floor() as i32;
    let band = params.maxindel.clamp(1, 20);

    let mut verified = Vec::with_capacity(selected.len());
    for cand in selected {
        let scaf = &index.scaffolds[cand.contig_id as usize];
        let q: &[u8] = if cand.is_rev {
            &scratch.rc
        } else {
            &scratch.fwd
        };
        let (score, matches, start_pos) = verify_candidate(
            q,
            &scaf.seq,
            cand.diag,
            cand.votes,
            band,
            &mut scratch.dp_prev,
            &mut scratch.dp_curr,
        );
        let identity = matches as f64 / read_len as f64;
        if identity >= params.minid && score >= min_score {
            verified.push(AlignHit {
                ref_id: scaf.ref_id,
                contig_id: cand.contig_id,
                ref_start: start_pos,
                is_rev: cand.is_rev,
                score,
            });
        }
    }

    verified
}

/// Verify a candidate alignment via an O(L) gapless fast path with fallback to banded semi-global DP.
fn verify_candidate(
    q: &[u8],
    r: &[u8],
    diag: i32,
    votes: u16,
    band: usize,
    dp_prev: &mut Vec<(i32, u16)>,
    dp_curr: &mut Vec<(i32, u16)>,
) -> (i32, usize, i32) {
    let qlen = q.len();
    let rlen = r.len();

    // Fast gapless path when the read falls inside the contig at `diag`.
    let mut gapless_matches = 0usize;
    let mut gapless_checked = false;
    if diag >= 0 && (diag as usize) + qlen <= rlen {
        gapless_checked = true;
        let rslice = &r[diag as usize..diag as usize + qlen];
        let mid = qlen / 2;
        let mut left_m = 0usize;
        let mut right_m = 0usize;
        for (idx, (&qb, &rb)) in q.iter().zip(rslice.iter()).enumerate() {
            if qb == rb && qb != b'N' {
                if idx < mid {
                    left_m += 1;
                } else {
                    right_m += 1;
                }
            }
        }
        gapless_matches = left_m + right_m;
        let mismatches = qlen - gapless_matches;
        let gapless_score = (gapless_matches as i32) * SCORE_MATCH + (mismatches as i32) * SCORE_MISMATCH;
        // Gapless is optimal for <= 1 mismatch, and near-exact (>= 94% with <= 4 mismatches) avoids DP overhead.
        if mismatches <= 1 || (mismatches <= 4 && gapless_matches * 100 >= qlen * 94) {
            return (gapless_score, gapless_matches, diag);
        }
        // Reject random 1-seed-hit noise early when neither half aligns.
        if votes <= 1
            && qlen >= 60
            && gapless_matches * 100 < qlen * 45
            && left_m * 100 < mid.max(1) * 60
            && right_m * 100 < (qlen - mid).max(1) * 60
        {
            return (i32::MIN / 2, 0, diag);
        }
    }

    // Use a tighter band when gapless identity is already high to accelerate small-indel verification.
    let eff_band = if gapless_checked && gapless_matches * 100 >= qlen * 72 {
        band.min(8)
    } else {
        band
    };

    // Banded semi-global DP around `diag` with window `[diag - eff_band, diag + qlen + eff_band]`.
    let band_i = eff_band as i32;
    let r_start = (diag - band_i).max(0) as usize;
    let r_end = (diag + (qlen as i32) + band_i + 1).min(rlen as i32).max(r_start as i32) as usize;
    let sub_r = &r[r_start..r_end];
    if sub_r.is_empty() {
        return (i32::MIN / 2, 0, diag);
    }

    let width = 2 * eff_band + 1;
    let neg_inf = i32::MIN / 4;
    dp_prev.clear();
    dp_prev.resize(width, (neg_inf, 0));
    dp_curr.clear();
    dp_curr.resize(width, (neg_inf, 0));

    // Free starting position within the initial band in `sub_r`.
    let base_offset = diag - (r_start as i32);
    for b_idx in 0..width {
        let j = base_offset + (b_idx as i32) - band_i;
        if j >= 0 && (j as usize) <= sub_r.len() {
            dp_prev[b_idx] = (0, 0);
        }
    }

    for (i, &qb) in q.iter().enumerate() {
        for slot in dp_curr.iter_mut() {
            *slot = (neg_inf, 0);
        }
        let center_j = base_offset + (i as i32) + 1;
        for b_idx in 0..width {
            let j = center_j + (b_idx as i32) - band_i;
            if j < 0 || (j as usize) > sub_r.len() {
                continue;
            }
            let mut best_score = neg_inf;
            let mut best_matches = 0u16;

            // Diagonal match/mismatch: from `(i, j - 1)`, which has the same band index `b_idx`.
            if j > 0 {
                let (ps, pm) = dp_prev[b_idx];
                if ps > neg_inf / 2 {
                    let rb = sub_r[(j - 1) as usize];
                    let is_match = qb == rb && qb != b'N';
                    let s = ps + if is_match { SCORE_MATCH } else { SCORE_MISMATCH };
                    let m = pm + if is_match { 1 } else { 0 };
                    if s > best_score {
                        best_score = s;
                        best_matches = m;
                    }
                }
            }

            // Insertion in query (consume query base, stay at `j`): from `(i, j)` at `b_idx + 1`.
            if b_idx + 1 < width {
                let (ps, pm) = dp_prev[b_idx + 1];
                if ps > neg_inf / 2 {
                    let s = ps + SCORE_GAP;
                    if s > best_score {
                        best_score = s;
                        best_matches = pm;
                    }
                }
            }

            // Deletion from query (consume ref base, stay at `i + 1`): from `(i + 1, j - 1)` at `b_idx - 1`.
            if b_idx > 0 && j > 0 {
                let (cs, cm) = dp_curr[b_idx - 1];
                if cs > neg_inf / 2 {
                    let s = cs + SCORE_GAP;
                    if s > best_score {
                        best_score = s;
                        best_matches = cm;
                    }
                }
            }

            dp_curr[b_idx] = (best_score, best_matches);
        }
        std::mem::swap(dp_prev, dp_curr);
    }

    let mut best_score = neg_inf;
    let mut best_matches = 0usize;
    let mut best_end_j = base_offset + (qlen as i32);
    let final_center = base_offset + (qlen as i32);
    for (b_idx, &(s, m)) in dp_prev.iter().enumerate() {
        if s > best_score {
            best_score = s;
            best_matches = m as usize;
            best_end_j = final_center + (b_idx as i32) - band_i;
        }
    }
    let est_start = (r_start as i32) + best_end_j - (qlen as i32);
    (best_score, best_matches, est_start)
}

#[derive(Clone)]
enum RouteAction {
    Unmapped,
    Unambiguous {
        ref_id: u32,
        scaf_id: u32,
    },
    AmbigSingle {
        ref_id: u32,
        scaf_id: u32,
        all_refs: Vec<(u32, u32)>,
    },
    AmbigAll {
        refs: Vec<(u32, u32)>,
    },
    AmbigSplit {
        refs: Vec<(u32, u32)>,
    },
    AmbigToss {
        refs: Vec<(u32, u32)>,
    },
}

fn classify_unit(
    index: &UnifiedSeedIndex,
    unit: &ReadUnit,
    params: AlignParams,
    scratch: &mut WorkerScratch,
) -> RouteAction {
    let hits1 = align_read(index, &unit.r1.seq, params, scratch);
    let hits2 = match &unit.r2 {
        Some(r2) => align_read(index, &r2.seq, params, scratch),
        None => Vec::new(),
    };

    if hits1.is_empty() && hits2.is_empty() {
        return RouteAction::Unmapped;
    }

    // Aggregate best score per reference across R1 and R2.
    let mut ref_best: Vec<(u32, i32, u32, bool)> = Vec::with_capacity(8);

    // Collect distinct touched references.
    let mut touched_refs: Vec<u32> = Vec::with_capacity(8);
    for h in hits1.iter().chain(hits2.iter()) {
        if !touched_refs.contains(&h.ref_id) {
            touched_refs.push(h.ref_id);
        }
    }
    touched_refs.sort_unstable();

    for &rid in &touched_refs {
        let mut best_s1 = 0i32;
        let mut best_c1 = u32::MAX;
        let mut ties_in_r1 = 0u32;
        for h in &hits1 {
            if h.ref_id == rid {
                if h.score > best_s1 {
                    best_s1 = h.score;
                    best_c1 = h.contig_id;
                    ties_in_r1 = 1;
                } else if h.score == best_s1 {
                    ties_in_r1 += 1;
                }
            }
        }

        let mut best_s2 = 0i32;
        let mut best_c2 = u32::MAX;
        let mut ties_in_r2 = 0u32;
        for h in &hits2 {
            if h.ref_id == rid {
                if h.score > best_s2 {
                    best_s2 = h.score;
                    best_c2 = h.contig_id;
                    ties_in_r2 = 1;
                } else if h.score == best_s2 {
                    ties_in_r2 += 1;
                }
            }
        }

        // Check for concordant pair on the same contig within this reference.
        let mut best_pair_score = best_s1 + best_s2;
        let mut best_scaf = if best_c1 != u32::MAX { best_c1 } else { best_c2 };
        let mut within_ref_ambig = (ties_in_r1 > 1 && best_s2 == 0)
            || (ties_in_r2 > 1 && best_s1 == 0)
            || (ties_in_r1 > 1 && ties_in_r2 > 1);

        if best_s1 > 0 && best_s2 > 0 {
            let mut conc_ties = 0u32;
            for h1 in &hits1 {
                if h1.ref_id != rid {
                    continue;
                }
                for h2 in &hits2 {
                    if h2.ref_id != rid || h2.contig_id != h1.contig_id {
                        continue;
                    }
                    let dist = (h1.ref_start - h2.ref_start).abs();
                    if h1.is_rev != h2.is_rev && dist <= MAX_INSERT_CONCORDANT {
                        let ps = h1.score + h2.score + PAIR_CONCORDANT_BONUS;
                        if ps > best_pair_score {
                            best_pair_score = ps;
                            best_scaf = h1.contig_id;
                            conc_ties = 1;
                        } else if ps == best_pair_score {
                            conc_ties += 1;
                        }
                    }
                }
            }
            if conc_ties > 0 {
                within_ref_ambig = conc_ties > 1;
            }
        }

        ref_best.push((rid, best_pair_score, best_scaf, within_ref_ambig));
    }

    let max_score = ref_best.iter().map(|x| x.1).max().unwrap_or(0);
    let tied: Vec<(u32, u32, bool)> = ref_best
        .into_iter()
        .filter(|x| x.1 == max_score)
        .map(|x| (x.0, x.2, x.3))
        .collect();

    if tied.len() == 1 {
        let (rid, scaf_id, within_ambig) = tied[0];
        if within_ambig && params.ambiguous == AmbigMode::Toss {
            return RouteAction::Unmapped;
        }
        return RouteAction::Unambiguous {
            ref_id: rid,
            scaf_id,
        };
    }

    let pairs: Vec<(u32, u32)> = tied.iter().map(|&(r, s, _)| (r, s)).collect();
    match params.ambiguous2 {
        Ambig2Mode::Best => RouteAction::AmbigSingle {
            ref_id: pairs[0].0,
            scaf_id: pairs[0].1,
            all_refs: pairs,
        },
        Ambig2Mode::Random => {
            let pick = (splitmix64(unit.idx ^ 0x517C_C1B7_2722_0A95) as usize) % pairs.len();
            RouteAction::AmbigSingle {
                ref_id: pairs[pick].0,
                scaf_id: pairs[pick].1,
                all_refs: pairs,
            }
        }
        Ambig2Mode::Toss => RouteAction::AmbigToss { refs: pairs },
        Ambig2Mode::All => RouteAction::AmbigAll { refs: pairs },
        Ambig2Mode::Split => RouteAction::AmbigSplit { refs: pairs },
    }
}

#[derive(Default, Clone)]
struct StatRow {
    unambig_reads: u64,
    unambig_bases: u64,
    ambig_reads: u64,
    ambig_bases: u64,
    assigned_reads: u64,
    assigned_bases: u64,
}

pub fn run_bbsplit(args: &ParsedArgs) -> Result<(), String> {
    if args.kv.contains_key("help") {
        print_help();
        return Ok(());
    }

    let t0 = Instant::now();
    let threads = args.threads()?;
    let zip_level = args.zip_level()?;
    let max_reads = args.max_reads()?;
    let interleaved = args.get_opt_bool(&["interleaved", "int"])?;

    let k = args.get_usize(&["k"], 15)?;
    if !(9..=15).contains(&k) {
        return Err(format!("bbsplit requires 9 <= k <= 15 (got {k})"));
    }
    let w_opt = match args.get(&["w"]) {
        Some(v) => Some(
            v.parse::<usize>()
                .map_err(|_| format!("invalid window size w='{v}'"))?,
        ),
        None => None,
    };

    let minid = normalize_minid(args.get_f64(&["minid"], 0.76)?);
    let minratio = args.get_f64(&["minratio"], 0.56)?;
    let maxindel = args.get_usize(&["maxindel"], 20)?;
    let minhits = args.get_usize(&["minhits"], 1)?.max(1);
    let ambiguous = match args.get(&["ambiguous", "ambig"]) {
        Some(s) => AmbigMode::parse(s)?,
        None => AmbigMode::Best,
    };
    let ambiguous2 = match args.get(&["ambiguous2", "ambig2"]) {
        Some(s) => Ambig2Mode::parse(s)?,
        None => match ambiguous {
            AmbigMode::Best => Ambig2Mode::Best,
            AmbigMode::Toss => Ambig2Mode::Toss,
            AmbigMode::All => Ambig2Mode::All,
            AmbigMode::Random => Ambig2Mode::Random,
        },
    };
    let nzo = args.get_bool(&["nzo"], true)?;

    // Collect references from `ref=...`, `ref_<name>=...`, and positionals.
    let mut ref_specs: Vec<(String, Vec<String>)> = Vec::new();
    for (name, spec) in &args.named_refs {
        let paths = expand_ref_paths(spec)?;
        ref_specs.push((name.clone(), paths));
    }
    if let Some(ref_val) = args.get(&["ref"]) {
        let paths = expand_ref_paths(ref_val)?;
        for p in paths {
            let name = ref_name_from_path(&p);
            ref_specs.push((name, vec![p]));
        }
    }
    for pos in &args.positionals {
        if Path::new(pos).exists() {
            let paths = expand_ref_paths(pos)?;
            for p in paths {
                let name = ref_name_from_path(&p);
                ref_specs.push((name, vec![p]));
            }
        }
    }
    if ref_specs.is_empty() {
        return Err("bbsplit requires at least one reference via ref=<file,file> or ref_<name>=<file>".to_string());
    }

    let in1 = args
        .get_path(&["in", "in1"])
        .ok_or_else(|| "bbsplit requires in=<reads.fq>".to_string())?;
    let in2 = args.get_path(&["in2"]);
    let basename = args.get_path(&["basename"]);
    let outu1 = args.get_path(&["outu", "outu1"]);
    let outu2 = args.get_path(&["outu2"]);
    let refstats_path = args.get_path(&["refstats"]);
    let scafstats_path = args.get_path(&["scafstats"]);

    let index = Arc::new(UnifiedSeedIndex::build(&ref_specs, k, w_opt)?);
    let idx_secs = t0.elapsed().as_secs_f64();

    // Build per-reference output writers from `out_<name>=` and `basename=`.
    let mut named_out_map: HashMap<String, String> = HashMap::new();
    for (name, path) in &args.named_outs {
        named_out_map.insert(name.clone(), path.clone());
    }

    // Validate all output destinations up front so no two writers target the same file.
    let mut claimed_outputs: HashMap<String, String> = HashMap::new();
    let mut claim_output = |path: &str, label: String| -> Result<(), String> {
        let key = normalize_output_key(path);
        if let Some(prev) = claimed_outputs.insert(key, label.clone()) {
            return Err(format!(
                "bbsplit output collision: '{path}' is assigned to both {prev} and {label}"
            ));
        }
        Ok(())
    };
    if let Some(ref p) = outu1 {
        claim_output(p, "outu".to_string())?;
    }
    if let Some(ref p) = outu2 {
        claim_output(p, "outu2".to_string())?;
    }
    if let Some(ref p) = refstats_path {
        claim_output(p, "refstats".to_string())?;
    }
    if let Some(ref p) = scafstats_path {
        claim_output(p, "scafstats".to_string())?;
    }
    for rinfo in &index.refs {
        if let Some(explicit) = named_out_map.get(&rinfo.name) {
            let (p1, p2) = PairWriter::resolve_pattern_paths(explicit, &rinfo.name);
            claim_output(&p1, format!("ref '{}'", rinfo.name))?;
            if let Some(ref p2s) = p2 {
                claim_output(p2s, format!("ref '{}' (R2)", rinfo.name))?;
            }
        } else if let Some(ref pat) = basename {
            let (p1, p2) = PairWriter::resolve_pattern_paths(pat, &rinfo.name);
            claim_output(&p1, format!("ref '{}'", rinfo.name))?;
            if let Some(ref p2s) = p2 {
                claim_output(p2s, format!("ref '{}' (R2)", rinfo.name))?;
            }
        }
        if ambiguous2 == Ambig2Mode::Split {
            if let Some(ref pat) = basename {
                let amb_name = format!("AMBIGUOUS_{}", rinfo.name);
                let (p1, p2) = PairWriter::resolve_pattern_paths(pat, &amb_name);
                claim_output(&p1, format!("ambiguous ref '{}'", rinfo.name))?;
                if let Some(ref p2s) = p2 {
                    claim_output(p2s, format!("ambiguous ref '{}' (R2)", rinfo.name))?;
                }
            }
        }
    }

    let n_refs = index.refs.len();
    let mut ref_writers: Vec<Option<PairWriter>> = Vec::with_capacity(n_refs);
    let mut ambig_split_writers: Vec<Option<PairWriter>> = Vec::with_capacity(n_refs);

    for rinfo in &index.refs {
        let writer = if let Some(explicit) = named_out_map.get(&rinfo.name) {
            Some(
                PairWriter::open_from_pattern(explicit, &rinfo.name, zip_level)
                    .map_err(|e| format!("failed to open output for '{}': {e}", rinfo.name))?,
            )
        } else if let Some(ref pat) = basename {
            Some(
                PairWriter::open_from_pattern(pat, &rinfo.name, zip_level)
                    .map_err(|e| format!("failed to open basename output for '{}': {e}", rinfo.name))?,
            )
        } else {
            None
        };
        ref_writers.push(writer);

        let split_w = if ambiguous2 == Ambig2Mode::Split {
            if let Some(ref pat) = basename {
                let amb_name = format!("AMBIGUOUS_{}", rinfo.name);
                Some(
                    PairWriter::open_from_pattern(pat, &amb_name, zip_level)
                        .map_err(|e| format!("failed to open ambiguous split output for '{}': {e}", rinfo.name))?,
                )
            } else {
                None
            }
        } else {
            None
        };
        ambig_split_writers.push(split_w);
    }

    let mut outu_writer = match outu1 {
        Some(ref p1) => Some(
            PairWriter::open(p1, outu2.as_deref(), zip_level)
                .map_err(|e| format!("failed to open outu '{p1}': {e}"))?,
        ),
        None => None,
    };

    let mut input = PairInput::open(&in1, in2.as_deref(), interleaved, max_reads)
        .map_err(|e| format!("failed to open input '{in1}': {e}"))?;

    let mut ref_stats = vec![StatRow::default(); n_refs];
    let mut scaf_stats = vec![StatRow::default(); index.scaffolds.len()];
    let mut total_reads = 0u64;
    let mut total_bases = 0u64;
    let mut total_mapped_reads = 0u64;

    let params = AlignParams {
        minid,
        minratio,
        maxindel,
        minhits,
        ambiguous,
        ambiguous2,
    };

    const BATCH_SIZE: usize = 4096;
    let mut single_scratch = WorkerScratch::new();

    loop {
        let batch = input
            .next_batch(BATCH_SIZE)
            .map_err(|e| format!("read error: {e}"))?;
        if batch.is_empty() {
            break;
        }

        let actions: Vec<RouteAction> = if threads <= 1 || batch.len() < 128 {
            batch
                .iter()
                .map(|u| classify_unit(&index, u, params, &mut single_scratch))
                .collect()
        } else {
            let chunk_size = (batch.len() + threads - 1) / threads;
            thread::scope(|s| {
                let mut handles = Vec::with_capacity(threads);
                for chunk in batch.chunks(chunk_size) {
                    let idx_ref = Arc::clone(&index);
                    handles.push(s.spawn(move || {
                        let mut scratch = WorkerScratch::new();
                        let mut out = Vec::with_capacity(chunk.len());
                        for u in chunk {
                            out.push(classify_unit(&idx_ref, u, params, &mut scratch));
                        }
                        out
                    }));
                }
                let mut merged = Vec::with_capacity(batch.len());
                for h in handles {
                    merged.extend(h.join().expect("worker panicked"));
                }
                merged
            })
        };

        for (unit, action) in batch.iter().zip(actions.into_iter()) {
            let n_reads = if unit.r2.is_some() { 2u64 } else { 1u64 };
            let n_bases = unit.r1.seq.len() as u64
                + unit.r2.as_ref().map_or(0u64, |r| r.seq.len() as u64);
            total_reads += n_reads;
            total_bases += n_bases;

            match action {
                RouteAction::Unmapped => {
                    if let Some(ref mut w) = outu_writer {
                        w.write_unit(unit).map_err(|e| format!("write error: {e}"))?;
                    }
                }
                RouteAction::Unambiguous { ref_id, scaf_id } => {
                    total_mapped_reads += n_reads;
                    let r = &mut ref_stats[ref_id as usize];
                    r.unambig_reads += n_reads;
                    r.unambig_bases += n_bases;
                    r.assigned_reads += n_reads;
                    r.assigned_bases += n_bases;

                    let sc = &mut scaf_stats[scaf_id as usize];
                    sc.unambig_reads += n_reads;
                    sc.unambig_bases += n_bases;
                    sc.assigned_reads += n_reads;
                    sc.assigned_bases += n_bases;

                    if let Some(ref mut w) = ref_writers[ref_id as usize] {
                        w.write_unit(unit).map_err(|e| format!("write error: {e}"))?;
                    }
                }
                RouteAction::AmbigSingle {
                    ref_id,
                    scaf_id,
                    all_refs,
                } => {
                    total_mapped_reads += n_reads;
                    // Credit ambiguous counts to every tied reference and scaffold, matching
                    // BBTools BBSplitter, while assigning and writing only to the chosen target.
                    for (rid, sid) in all_refs {
                        let r = &mut ref_stats[rid as usize];
                        r.ambig_reads += n_reads;
                        r.ambig_bases += n_bases;

                        let sc = &mut scaf_stats[sid as usize];
                        sc.ambig_reads += n_reads;
                        sc.ambig_bases += n_bases;
                    }

                    let r = &mut ref_stats[ref_id as usize];
                    r.assigned_reads += n_reads;
                    r.assigned_bases += n_bases;

                    let sc = &mut scaf_stats[scaf_id as usize];
                    sc.assigned_reads += n_reads;
                    sc.assigned_bases += n_bases;

                    if let Some(ref mut w) = ref_writers[ref_id as usize] {
                        w.write_unit(unit).map_err(|e| format!("write error: {e}"))?;
                    }
                }
                RouteAction::AmbigAll { refs } => {
                    total_mapped_reads += n_reads;
                    for (ref_id, scaf_id) in refs {
                        let r = &mut ref_stats[ref_id as usize];
                        r.ambig_reads += n_reads;
                        r.ambig_bases += n_bases;
                        r.assigned_reads += n_reads;
                        r.assigned_bases += n_bases;

                        let sc = &mut scaf_stats[scaf_id as usize];
                        sc.ambig_reads += n_reads;
                        sc.ambig_bases += n_bases;
                        sc.assigned_reads += n_reads;
                        sc.assigned_bases += n_bases;

                        if let Some(ref mut w) = ref_writers[ref_id as usize] {
                            w.write_unit(unit).map_err(|e| format!("write error: {e}"))?;
                        }
                    }
                }
                RouteAction::AmbigSplit { refs } => {
                    total_mapped_reads += n_reads;
                    for (ref_id, scaf_id) in refs {
                        let r = &mut ref_stats[ref_id as usize];
                        r.ambig_reads += n_reads;
                        r.ambig_bases += n_bases;

                        let sc = &mut scaf_stats[scaf_id as usize];
                        sc.ambig_reads += n_reads;
                        sc.ambig_bases += n_bases;

                        if let Some(ref mut w) = ambig_split_writers[ref_id as usize] {
                            w.write_unit(unit).map_err(|e| format!("write error: {e}"))?;
                        }
                    }
                }
                RouteAction::AmbigToss { refs } => {
                    for (ref_id, scaf_id) in refs {
                        let r = &mut ref_stats[ref_id as usize];
                        r.ambig_reads += n_reads;
                        r.ambig_bases += n_bases;

                        let sc = &mut scaf_stats[scaf_id as usize];
                        sc.ambig_reads += n_reads;
                        sc.ambig_bases += n_bases;
                    }
                    if let Some(ref mut w) = outu_writer {
                        w.write_unit(unit).map_err(|e| format!("write error: {e}"))?;
                    }
                }
            }
        }
    }

    for w in ref_writers.iter_mut().flatten() {
        w.finish().map_err(|e| format!("flush error: {e}"))?;
    }
    for w in ambig_split_writers.iter_mut().flatten() {
        w.finish().map_err(|e| format!("flush error: {e}"))?;
    }
    if let Some(ref mut w) = outu_writer {
        w.finish().map_err(|e| format!("flush error: {e}"))?;
    }

    if let Some(ref path) = refstats_path {
        let rows: Vec<(&str, &StatRow)> = index
            .refs
            .iter()
            .zip(ref_stats.iter())
            .map(|(ri, st)| (ri.name.as_str(), st))
            .collect();
        write_bb_stats_table(path, &rows, total_reads, nzo)?;
    }
    if let Some(ref path) = scafstats_path {
        let rows: Vec<(&str, &StatRow)> = index
            .scaffolds
            .iter()
            .zip(scaf_stats.iter())
            .map(|(sc, st)| (sc.name.as_str(), st))
            .collect();
        write_bb_stats_table(path, &rows, total_reads, nzo)?;
    }

    let elapsed = t0.elapsed().as_secs_f64();
    let pct = if total_reads > 0 {
        100.0 * total_mapped_reads as f64 / total_reads as f64
    } else {
        0.0
    };
    eprintln!(
        "[bbsplit-rs] refs={} scaffolds={} k={} w={} threads={} index={:.3}s total={:.3}s reads={} bases={} mapped={} ({:.2}%)",
        index.refs.len(),
        index.scaffolds.len(),
        index.k,
        index.w,
        threads,
        idx_secs,
        elapsed,
        total_reads,
        total_bases,
        total_mapped_reads,
        pct
    );

    Ok(())
}

fn normalize_minid(v: f64) -> f64 {
    if v > 1.0 {
        (v / 100.0).clamp(0.0, 1.0)
    } else {
        v.clamp(0.0, 1.0)
    }
}

fn write_bb_stats_table(
    path: &str,
    rows: &[(&str, &StatRow)],
    total_reads: u64,
    nzo: bool,
) -> Result<(), String> {
    if let Some(parent) = Path::new(path).parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent)
                .map_err(|e| format!("failed to create dir for '{path}': {e}"))?;
        }
    }
    let f = File::create(path).map_err(|e| format!("failed to create '{path}': {e}"))?;
    let mut w = BufWriter::new(f);
    writeln!(
        w,
        "#name\t%unambiguousReads\tunambiguousMB\t%ambiguousReads\tambiguousMB\tunambiguousReads\tambiguousReads\tassignedReads\tassignedBases"
    )
    .map_err(|e| format!("write error: {e}"))?;

    let mut order: Vec<usize> = (0..rows.len()).collect();
    order.sort_by(|&a, &b| {
        let sa = rows[a].1;
        let sb = rows[b].1;
        sb.unambig_reads
            .cmp(&sa.unambig_reads)
            .then_with(|| sb.assigned_reads.cmp(&sa.assigned_reads))
            .then_with(|| sb.ambig_reads.cmp(&sa.ambig_reads))
            .then_with(|| rows[a].0.cmp(rows[b].0))
    });

    let denom = total_reads.max(1) as f64;
    for idx in order {
        let (name, st) = rows[idx];
        if nzo && st.unambig_reads == 0 && st.ambig_reads == 0 && st.assigned_reads == 0 {
            continue;
        }
        let pct_unambig = 100.0 * st.unambig_reads as f64 / denom;
        let unambig_mb = st.unambig_bases as f64 / 1_000_000.0;
        let pct_ambig = 100.0 * st.ambig_reads as f64 / denom;
        let ambig_mb = st.ambig_bases as f64 / 1_000_000.0;
        writeln!(
            w,
            "{name}\t{pct_unambig:.5}\t{unambig_mb:.6}\t{pct_ambig:.5}\t{ambig_mb:.6}\t{}\t{}\t{}\t{}",
            st.unambig_reads, st.ambig_reads, st.assigned_reads, st.assigned_bases
        )
        .map_err(|e| format!("write error: {e}"))?;
    }
    w.flush().map_err(|e| format!("flush error: {e}"))
}

fn print_help() {
    eprintln!(
        "bbsplit (bbsplit-rs) - Multi-reference competitive read binning\n\
         \n\
         Usage:\n\
           bbsplit ref=a.fa,b.fa in=r1.fq [in2=r2.fq] basename=out_%.fq.gz [outu=unmapped.fq.gz]\n\
           bbsplit ref_a=a.fa ref_b=b.fa in=r1.fq out_a=a.fq out_b=b.fq refstats=refstats.txt\n\
         \n\
         Options:\n\
           ref=<a.fa,b.fa|dir>   Reference FASTAs or directories\n\
           ref_<name>=<file>     Named reference FASTA(s)\n\
           in=<fq> [in2=<fq>]    Input reads (SE, twin PE, or interleaved=t)\n\
           basename=<out_%.fq>   Per-reference split output (% = ref name, # = mate 1/2)\n\
           out_<name>=<fq>       Explicit per-reference output\n\
           outu=<fq> [outu2=<fq>] Unmapped reads output\n\
           refstats=<txt>        Per-reference assignment table\n\
           scafstats=<txt>       Per-scaffold assignment table\n\
           ambiguous=best|toss|all|random\n\
           ambiguous2=best|toss|all|split|random\n\
           minid=0.76            Minimum alignment identity\n\
           minratio=0.56         Minimum alignment score ratio\n\
           maxindel=20           Maximum indel band width\n\
           k=15                  Seed k-mer length (9..15)\n\
           t=<N>                 Worker threads"
    );
}
