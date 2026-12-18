//! Multi-threaded shape-streaming protein search engine.
//!
//! Stage 1 streams one spaced-seed CSR shape table at a time across query batches,
//! performs O(1) lookup with generation-stamped diagonal deduplication, and runs
//! fast ungapped BLOSUM62 X-drop extension.
//! Stage 2 runs L1-cache-resident banded Gotoh affine-gap Smith-Waterman alignment
//! in parallel across candidate subjects, applies Karlin-Altschul E-value / identity /
//! coverage cutoffs, and ranks hits per query.

use std::collections::{HashMap, VecDeque};
use std::fs::File;
use std::io::{self, Write};
use std::path::Path;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;

use crate::align::{banded_gotoh_align, banded_gotoh_max_score, ungapped_extend, AlignScratch};
use crate::blosum::{bitscore, evalue, evalue_spouge, KA_K, KA_LAMBDA};
use crate::complexity::{cbs_adjust_score, mask_low_complexity};
use crate::fasta::ProteinRecord;
use crate::index::{PdbIndexMeta, ShapeTable};
use crate::seeds::{reduce_seq, split_seed_key};

/// X-drop threshold (raw BLOSUM62 score) for ungapped diagonal extension.
const UNGAPPED_XDROP: i32 = 20;
/// Size of per-worker open-addressed diagonal deduplication cache (power of two).
const DIAG_CACHE_SIZE: usize = 4096;
const DIAG_CACHE_MASK: usize = DIAG_CACHE_SIZE - 1;

/// Supported tabular output fields for `--outfmt 6`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OutField {
    Qseqid,
    Sseqid,
    Pident,
    Length,
    Mismatch,
    Gapopen,
    Qstart,
    Qend,
    Sstart,
    Send,
    Evalue,
    Bitscore,
    Score,
    Stitle,
    Qlen,
    Slen,
    Qcovhsp,
    Scovhsp,
}

impl OutField {
    pub fn parse(name: &str) -> Option<Self> {
        match name {
            "qseqid" => Some(Self::Qseqid),
            "sseqid" => Some(Self::Sseqid),
            "pident" => Some(Self::Pident),
            "length" => Some(Self::Length),
            "mismatch" => Some(Self::Mismatch),
            "gapopen" => Some(Self::Gapopen),
            "qstart" => Some(Self::Qstart),
            "qend" => Some(Self::Qend),
            "sstart" => Some(Self::Sstart),
            "send" => Some(Self::Send),
            "evalue" => Some(Self::Evalue),
            "bitscore" => Some(Self::Bitscore),
            "score" => Some(Self::Score),
            "stitle" => Some(Self::Stitle),
            "qlen" => Some(Self::Qlen),
            "slen" => Some(Self::Slen),
            "qcovhsp" => Some(Self::Qcovhsp),
            "scovhsp" => Some(Self::Scovhsp),
            _ => None,
        }
    }
}

/// Default BLAST/DIAMOND `--outfmt 6` tabular columns:
/// `qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore`.
pub fn default_outfmt_fields() -> Vec<OutField> {
    vec![
        OutField::Qseqid,
        OutField::Sseqid,
        OutField::Pident,
        OutField::Length,
        OutField::Mismatch,
        OutField::Gapopen,
        OutField::Qstart,
        OutField::Qend,
        OutField::Sstart,
        OutField::Send,
        OutField::Evalue,
        OutField::Bitscore,
    ]
}

/// Parameters controlling `blastp` search sensitivity, filtering, and parallelism.
#[derive(Debug, Clone)]
pub struct SearchOptions {
    pub max_target_seqs: usize,
    pub max_evalue: f64,
    pub min_pident: f64,
    pub min_qcov: f64,
    pub min_scov: f64,
    pub min_length: usize,
    /// Enable SEG + short-period low-complexity query masking (matches DIAMOND `--masking 1`).
    pub masking: bool,
    /// Enable composition-based statistics score rescaling (matches DIAMOND `--comp-based-stats 1`).
    pub comp_based_stats: bool,
    pub threads: usize,
    /// Target ceiling for stage 1 candidate memory; larger query sets run in several batches.
    pub max_candidate_bytes: usize,
}

impl Default for SearchOptions {
    fn default() -> Self {
        Self {
            max_target_seqs: 25,
            max_evalue: 1e-5,
            min_pident: 0.0,
            min_qcov: 0.0,
            min_scov: 0.0,
            min_length: 0,
            masking: true,
            comp_based_stats: true,
            threads: 2,
            max_candidate_bytes: 16 << 30,
        }
    }
}

/// A validated gapped hit returned by `search_queries`.
#[derive(Debug, Clone)]
pub struct SearchHit {
    pub query_idx: usize,
    pub subject_idx: u32,
    pub raw_score: i32,
    pub bitscore: f64,
    pub evalue: f64,
    pub pident: f64,
    pub aln_len: usize,
    pub mismatches: usize,
    pub gap_opens: usize,
    /// 1-based inclusive alignment coordinates.
    pub qstart: usize,
    pub qend: usize,
    pub sstart: usize,
    pub send: usize,
    pub qlen: usize,
    pub slen: usize,
    pub qcovhsp: f64,
    pub scovhsp: f64,
}

#[derive(Debug, Clone, Copy)]
struct DiagCandidate {
    seq_id: u32,
    diag: i32,
    score: i32,
    q_start: u32,
    q_end: u32,
}

#[derive(Clone, Copy)]
struct DiagCacheSlot {
    stamp: u32,
    seq_id: u32,
    diag: i32,
    q_end: u32,
}

impl Default for DiagCacheSlot {
    fn default() -> Self {
        Self {
            stamp: 0,
            seq_id: 0,
            diag: 0,
            q_end: 0,
        }
    }
}

#[inline(always)]
fn diag_slot_idx(seq_id: u32, diag: i32) -> usize {
    let x = (seq_id as u64).wrapping_mul(0x9e37_79b9_7f4a_7c15)
        ^ ((diag as u32 as u64).wrapping_mul(0xbf58_476d_1ce4_e5b9));
    ((x ^ (x >> 32)) as usize) & DIAG_CACHE_MASK
}

/// Validates `SearchOptions` before performing alignment work.
pub fn validate_search_options(opts: &SearchOptions) -> io::Result<()> {
    if opts.max_target_seqs == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "--max-target-seqs (-k) must be >= 1",
        ));
    }
    if !opts.max_evalue.is_finite() || opts.max_evalue <= 0.0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "--evalue (-e) must be a finite value > 0, got {}",
                opts.max_evalue
            ),
        ));
    }
    for (name, v) in [
        ("--min-pident", opts.min_pident),
        ("--query-cover", opts.min_qcov),
        ("--subject-cover", opts.min_scov),
    ] {
        if !v.is_finite() || !(0.0..=100.0).contains(&v) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("{} must be a finite value in [0, 100], got {}", name, v),
            ));
        }
    }
    Ok(())
}

/// Unique queries in the first batch; its measured candidate memory sizes the later ones.
const FIRST_BATCH: usize = 16_384;

/// Runs the two-stage DIAMOND-style protein search for `queries` against `.pdbidx` at `db_path`.
/// Returns a flat vector of hits ordered by `(query_idx, -raw_score, evalue, subject_idx)`.
///
/// Identical query sequences are searched once. Stage 1 holds every candidate diagonal of a batch
/// in memory, so batches are sized to keep that under `opts.max_candidate_bytes`. Queries are
/// independent of each other, so neither step changes the hits.
pub fn search_queries(
    meta: &PdbIndexMeta,
    db_path: &Path,
    queries: &[ProteinRecord],
    opts: &SearchOptions,
) -> io::Result<Vec<SearchHit>> {
    validate_search_options(opts)?;
    if queries.is_empty() || meta.num_seqs == 0 {
        return Ok(Vec::new());
    }

    let mut first_seen: HashMap<&[u8], usize> = HashMap::with_capacity(queries.len());
    let mut unique: Vec<&ProteinRecord> = Vec::new();
    let mut unique_of: Vec<usize> = Vec::with_capacity(queries.len());
    for q in queries {
        let u = *first_seen.entry(q.seq.as_slice()).or_insert_with(|| {
            unique.push(q);
            unique.len() - 1
        });
        unique_of.push(u);
    }
    drop(first_seen);

    let mut unique_hits: Vec<Vec<SearchHit>> = Vec::with_capacity(unique.len());
    let mut batch_len = FIRST_BATCH;
    while unique_hits.len() < unique.len() {
        let lo = unique_hits.len();
        let hi = lo.saturating_add(batch_len).min(unique.len());
        let (hits, cand_bytes) = search_batch(meta, db_path, &unique[lo..hi], opts)?;
        unique_hits.extend(hits);
        let per_query = (cand_bytes / (hi - lo)).max(1);
        batch_len = (opts.max_candidate_bytes / per_query).max(1024);
    }

    let mut all_hits = Vec::with_capacity(unique_hits.iter().map(|v| v.len()).sum());
    for (query_idx, &u) in unique_of.iter().enumerate() {
        all_hits.extend(unique_hits[u].iter().map(|h| SearchHit {
            query_idx,
            ..h.clone()
        }));
    }
    Ok(all_hits)
}

/// Searches one batch. Returns the hits of each query and the bytes its candidates occupied.
fn search_batch(
    meta: &PdbIndexMeta,
    db_path: &Path,
    queries: &[&ProteinRecord],
    opts: &SearchOptions,
) -> io::Result<(Vec<Vec<SearchHit>>, usize)> {
    let threads = opts.threads.max(1);
    let typical_min_raw =
        min_raw_score_for_evalue(250, meta.total_residues, meta.num_seqs as u64, opts.max_evalue);
    let stage1_min_ungapped = (((typical_min_raw as i64) * 34) / 100).clamp(24, 38) as i32;

    // Precompute Murphy-11 reduced query sequences in parallel.
    // When `opts.masking` is enabled, low-complexity regions are soft-masked for seeding only
    // (suppressing spurious low-complexity seeds while keeping original residues for alignment,
    // matching DIAMOND default `--masking 1`).
    let query_reduced: Vec<Vec<u8>> = if threads > 1 && queries.len() >= 256 {
        let chunk_size = (queries.len() + threads - 1) / threads;
        let parts: Vec<Vec<Vec<u8>>> = std::thread::scope(|s| {
            let mut handles = Vec::with_capacity(threads);
            for t in 0..threads {
                let lo = t * chunk_size;
                if lo >= queries.len() {
                    break;
                }
                let hi = (lo + chunk_size).min(queries.len());
                let q_slice = &queries[lo..hi];
                let do_mask = opts.masking;
                handles.push(s.spawn(move || {
                    let mut reduced = Vec::with_capacity(q_slice.len());
                    for q in q_slice {
                        if do_mask {
                            let m = mask_low_complexity(&q.seq);
                            let mut r = Vec::with_capacity(m.len());
                            reduce_seq(&m, &mut r);
                            reduced.push(r);
                        } else {
                            let mut r = Vec::with_capacity(q.seq.len());
                            reduce_seq(&q.seq, &mut r);
                            reduced.push(r);
                        }
                    }
                    reduced
                }));
            }
            handles.into_iter().map(|h| h.join().unwrap()).collect()
        });
        let mut all_reduced = Vec::with_capacity(queries.len());
        for mut r in parts {
            all_reduced.append(&mut r);
        }
        all_reduced
    } else {
        let mut reduced = Vec::with_capacity(queries.len());
        for q in queries {
            if opts.masking {
                let m = mask_low_complexity(&q.seq);
                let mut r = Vec::with_capacity(m.len());
                reduce_seq(&m, &mut r);
                reduced.push(r);
            } else {
                let mut r = Vec::with_capacity(q.seq.len());
                reduce_seq(&q.seq, &mut r);
                reduced.push(r);
            }
        }
        reduced
    };

    let query_aln_seqs: Vec<&[u8]> = queries.iter().map(|q| q.seq.as_slice()).collect();

    // Per-query surviving ungapped diagonal candidates accumulated across shapes.
    let mut per_query_cands: Vec<Vec<DiagCandidate>> =
        (0..queries.len()).map(|_| Vec::new()).collect();

    // Stage 1: stream one shape CSR table at a time into a single reusable buffer to bound peak RSS
    // and avoid repeated large allocations/page-faults across shapes.
    let mut db_file = File::open(db_path)?;
    let mut table = ShapeTable::empty(meta.prefix_bits);
    let s1_batch = 64usize;

    for shape_idx in 0..meta.shapes.len() {
        let shape = meta.shapes[shape_idx].shape;
        meta.read_shape_into(&mut db_file, shape_idx, &mut table)?;

        if threads > 1 && queries.len() > s1_batch {
            let mut work_items: VecDeque<(usize, &mut [Vec<DiagCandidate>])> =
                VecDeque::with_capacity((queries.len() + s1_batch - 1) / s1_batch);
            let mut rem_cands = per_query_cands.as_mut_slice();
            let mut start_q = 0usize;
            while !rem_cands.is_empty() {
                let take = s1_batch.min(rem_cands.len());
                let (slice, rest) = rem_cands.split_at_mut(take);
                work_items.push_back((start_q, slice));
                rem_cands = rest;
                start_q += take;
            }
            let queue = Mutex::new(work_items);
            let table_ref: &ShapeTable = &table;
            let aln_ref = &query_aln_seqs;
            let red_ref = &query_reduced;

            std::thread::scope(|s| {
                for _ in 0..threads {
                    let q_ref = &queue;
                    s.spawn(move || {
                        let mut diag_cache = vec![DiagCacheSlot::default(); DIAG_CACHE_SIZE];
                        let mut stamp = 1u32;
                        let mut seeds_buf: Vec<(u32, u32, u16)> = Vec::new();
                        let mut ranges_buf: Vec<(u32, u32)> = Vec::new();
                        while let Some((lo, slice)) = {
                            let mut guard = q_ref.lock().unwrap();
                            guard.pop_front()
                        } {
                            let hi = lo + slice.len();
                            seed_extend_batch(
                                meta,
                                table_ref,
                                shape,
                                stage1_min_ungapped,
                                &aln_ref[lo..hi],
                                &red_ref[lo..hi],
                                slice,
                                &mut diag_cache,
                                &mut stamp,
                                &mut seeds_buf,
                                &mut ranges_buf,
                            );
                        }
                    });
                }
            });
        } else {
            let mut diag_cache = vec![DiagCacheSlot::default(); DIAG_CACHE_SIZE];
            let mut stamp = 1u32;
            let mut seeds_buf: Vec<(u32, u32, u16)> = Vec::new();
            let mut ranges_buf: Vec<(u32, u32)> = Vec::new();
            seed_extend_batch(
                meta,
                &table,
                shape,
                stage1_min_ungapped,
                &query_aln_seqs,
                &query_reduced,
                &mut per_query_cands,
                &mut diag_cache,
                &mut stamp,
                &mut seeds_buf,
                &mut ranges_buf,
            );
        }
    }
    drop(table);
    drop(db_file);
    let cand_bytes = per_query_cands
        .iter()
        .map(|c| c.capacity() * std::mem::size_of::<DiagCandidate>())
        .sum();

    // Stage 2: parallel banded Gotoh affine-gap alignment with dynamic chunk stealing.
    let mut per_query_hits: Vec<Vec<SearchHit>> = (0..queries.len()).map(|_| Vec::new()).collect();
    let next_idx = AtomicUsize::new(0);
    let batch = 32usize;

    // Collect results into per-thread buckets, then merge in query order.
    let thread_results: Vec<Vec<(usize, Vec<SearchHit>)>> = std::thread::scope(|s| {
        let mut handles = Vec::with_capacity(threads);
        for _ in 0..threads {
            let next_ref = &next_idx;
            let cands_ref = &per_query_cands;
            let aln_seqs_ref = &query_aln_seqs;
            handles.push(s.spawn(move || {
                let mut scratch = AlignScratch::default();
                let mut local = Vec::new();
                loop {
                    let lo = next_ref.fetch_add(batch, Ordering::Relaxed);
                    if lo >= queries.len() {
                        break;
                    }
                    let hi = (lo + batch).min(queries.len());
                    for qi in lo..hi {
                        if cands_ref[qi].is_empty() {
                            continue;
                        }
                        let hits = align_query_candidates(
                            meta,
                            qi,
                            aln_seqs_ref[qi],
                            &queries[qi].seq,
                            &cands_ref[qi],
                            opts,
                            &mut scratch,
                        );
                        if !hits.is_empty() {
                            local.push((qi, hits));
                        }
                    }
                }
                local
            }));
        }
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });

    for bucket in thread_results {
        for (qi, hits) in bucket {
            per_query_hits[qi] = hits;
        }
    }

    Ok((per_query_hits, cand_bytes))
}

#[inline(always)]
fn prefetch_read<T>(ptr: *const T) {
    #[cfg(target_arch = "x86_64")]
    unsafe {
        std::arch::x86_64::_mm_prefetch(ptr as *const i8, std::arch::x86_64::_MM_HINT_T0);
    }
    #[cfg(not(target_arch = "x86_64"))]
    let _ = ptr;
}

fn seed_extend_batch(
    meta: &PdbIndexMeta,
    table: &ShapeTable,
    shape: crate::seeds::SpacedSeed,
    min_ungapped_score: i32,
    query_seqs: &[&[u8]],
    query_reduced: &[Vec<u8>],
    out_cands: &mut [Vec<DiagCandidate>],
    diag_cache: &mut [DiagCacheSlot],
    stamp: &mut u32,
    seeds_buf: &mut Vec<(u32, u32, u16)>,
    ranges_buf: &mut Vec<(u32, u32)>,
) {
    const PREFETCH_DIST: usize = 8;
    let span = shape.span as usize;
    let prefix_bits = table.prefix_bits;
    let bucket_offsets = &table.bucket_offsets;
    let entries_all = &table.entries;

    for idx in 0..query_seqs.len() {
        let q_seq = query_seqs[idx];
        let q_red = &query_reduced[idx];
        if q_seq.len() < span {
            continue;
        }
        *stamp = stamp.wrapping_add(1);
        if *stamp == 0 {
            for slot in diag_cache.iter_mut() {
                slot.stamp = 0;
            }
            *stamp = 1;
        }
        let cur_stamp = *stamp;

        let cands = &mut out_cands[idx];
        // Pre-populate cache with diagonals already discovered by previous shapes.
        for c in cands.iter() {
            let sidx = diag_slot_idx(c.seq_id, c.diag);
            diag_cache[sidx] = DiagCacheSlot {
                stamp: cur_stamp,
                seq_id: c.seq_id,
                diag: c.diag,
                q_end: c.q_end,
            };
        }

        // Phase A: extract all valid spaced-seed (q_pos, bucket, rem) keys for this query.
        seeds_buf.clear();
        let max_q = q_seq.len() - span;
        for q_pos in 0..=max_q {
            if let Some(key) = shape.extract(q_red, q_pos) {
                let (bucket, rem) = split_seed_key(key, prefix_bits);
                seeds_buf.push((q_pos as u32, bucket as u32, rem));
            }
        }
        let n_seeds = seeds_buf.len();
        if n_seeds == 0 {
            continue;
        }

        // Phase B: software-prefetched CSR directory lookup (`bucket_offsets` is ~4 MB).
        ranges_buf.clear();
        ranges_buf.reserve(n_seeds);
        let bo_ptr = bucket_offsets.as_ptr();
        for k in 0..n_seeds {
            if k + PREFETCH_DIST < n_seeds {
                let nb = seeds_buf[k + PREFETCH_DIST].1 as usize;
                prefetch_read(unsafe { bo_ptr.add(nb) });
            }
            let b = seeds_buf[k].1 as usize;
            ranges_buf.push((bucket_offsets[b], bucket_offsets[b + 1]));
        }

        // Phase C: software-prefetched CSR posting lookup (`entries` is ~120 MB) + ungapped extend.
        let ent_ptr = entries_all.as_ptr();
        for k in 0..n_seeds {
            if k + PREFETCH_DIST < n_seeds {
                let (ns, ne) = ranges_buf[k + PREFETCH_DIST];
                if ns < ne {
                    prefetch_read(unsafe { ent_ptr.add(ns as usize) });
                }
            }
            let (start, end) = ranges_buf[k];
            if start == end {
                continue;
            }
            let (qp32, _, rem) = seeds_buf[k];
            let entries = table.lookup_range(start as usize, end as usize, rem);
            if entries.is_empty() {
                continue;
            }
            let q_pos = qp32 as usize;
            for entry in entries {
                let seq_id = entry.seq_id;
                let s_pos = entry.pos as usize;
                let diag = s_pos as i32 - q_pos as i32;
                let sidx = diag_slot_idx(seq_id, diag);
                let slot = diag_cache[sidx];
                if slot.stamp == cur_stamp
                    && slot.seq_id == seq_id
                    && slot.diag == diag
                    && qp32 < slot.q_end
                {
                    continue;
                }

                let s_seq = meta.seq(seq_id);
                let hit = ungapped_extend(q_seq, s_seq, q_pos, s_pos, UNGAPPED_XDROP);
                let cover_end = hit.q_end.max(qp32 + span as u32);
                diag_cache[sidx] = DiagCacheSlot {
                    stamp: cur_stamp,
                    seq_id,
                    diag,
                    q_end: cover_end,
                };

                if hit.score >= min_ungapped_score {
                    cands.push(DiagCandidate {
                        seq_id,
                        diag,
                        score: hit.score,
                        q_start: hit.q_start,
                        q_end: hit.q_end,
                    });
                }
            }
        }
    }
}

struct SubjectGroup {
    seq_id: u32,
    rank_score: i32,
    best_ungapped: i32,
    d_lo_core: i32,
    d_hi_core: i32,
}

/// Computes the minimum integer raw score that can satisfy `evalue <= max_evalue` for a query.
fn min_raw_score_for_evalue(qlen: usize, db_residues: u64, db_seqs: u64, max_evalue: f64) -> i32 {
    if max_evalue <= 0.0 {
        return i32::MAX;
    }
    // Analytic conservative lower bound using unadjusted space, then tighten downward if needed.
    let eff = (qlen as f64 * db_residues as f64).max(1.0);
    let raw_est = ((eff * KA_K / max_evalue).ln() / KA_LAMBDA).floor() as i32;
    let mut s = raw_est.max(1);
    while s > 1 && evalue(s - 1, qlen, db_residues, db_seqs) <= max_evalue {
        s -= 1;
    }
    while evalue(s, qlen, db_residues, db_seqs) > max_evalue && s < 100_000 {
        s += 1;
    }
    s
}

/// Whether an alignment near the group's diagonals could span enough of both sequences.
///
/// On diagonal `d` (subject minus query position) at most the overlap of the two sequences can be
/// aligned; indels can stretch either side of it by the slack.
fn coverage_possible(qlen: usize, slen: usize, g: &SubjectGroup, opts: &SearchOptions) -> bool {
    let (q, s) = (qlen as i64, slen as i64);
    let slack = (q.min(s) / 8).max(16);
    let (lo, hi) = (g.d_lo_core as i64 - slack, g.d_hi_core as i64 + slack);
    let q_span = q.min(s - lo) - (-hi).max(0);
    let s_span = s.min(q + hi) - lo.max(0);
    q_span as f64 * 100.0 >= opts.min_qcov * q as f64
        && s_span as f64 * 100.0 >= opts.min_scov * s as f64
}

fn align_query_candidates(
    meta: &PdbIndexMeta,
    query_idx: usize,
    q_seq: &[u8],
    q_raw_seq: &[u8],
    raw_cands: &[DiagCandidate],
    opts: &SearchOptions,
    scratch: &mut AlignScratch,
) -> Vec<SearchHit> {
    let qlen = q_seq.len();
    let min_raw = min_raw_score_for_evalue(qlen, meta.total_residues, meta.num_seqs as u64, opts.max_evalue);

    // Group diagonal hits by subject and deduplicate identical diagonals.
    let mut sorted = raw_cands.to_vec();
    sorted.sort_unstable_by(|a, b| {
        a.seq_id
            .cmp(&b.seq_id)
            .then_with(|| b.score.cmp(&a.score))
            .then_with(|| a.diag.cmp(&b.diag))
    });

    let min_chain_score = (((min_raw as i64) * 38) / 100).clamp(24, 44) as i32;
    let mut groups: Vec<SubjectGroup> = Vec::new();
    let mut idx = 0usize;
    while idx < sorted.len() {
        let sid = sorted[idx].seq_id;
        let start = idx;
        while idx < sorted.len() && sorted[idx].seq_id == sid {
            idx += 1;
        }
        let slice = &sorted[start..idx];
        let best = slice[0];

        // Chain non-overlapping ungapped HSPs within +-192 of the best diagonal to rank indel-rich homologs accurately.
        let mut chain_score = best.score;
        let mut d_lo = best.diag;
        let mut d_hi = best.diag;
        let mut kept: [(u32, u32); 4] = [(best.q_start, best.q_end), (0, 0), (0, 0), (0, 0)];
        let mut kept_n = 1usize;

        for c in &slice[1..] {
            if (c.diag - best.diag).abs() > 192 {
                continue;
            }
            if c.diag == best.diag && c.q_start < best.q_end && c.q_end > best.q_start {
                continue;
            }
            let overlaps = kept[..kept_n]
                .iter()
                .any(|&(qs, qe)| c.q_start < qe && c.q_end > qs);
            if !overlaps && kept_n < 4 {
                chain_score += c.score.saturating_sub(12);
                d_lo = d_lo.min(c.diag);
                d_hi = d_hi.max(c.diag);
                kept[kept_n] = (c.q_start, c.q_end);
                kept_n += 1;
            }
        }

        if chain_score < min_chain_score {
            continue;
        }

        groups.push(SubjectGroup {
            seq_id: sid,
            rank_score: chain_score,
            best_ungapped: best.score,
            d_lo_core: d_lo,
            d_hi_core: d_hi,
        });
    }

    groups.sort_unstable_by(|a, b| {
        b.rank_score
            .cmp(&a.rank_score)
            .then_with(|| b.best_ungapped.cmp(&a.best_ungapped))
            .then_with(|| a.seq_id.cmp(&b.seq_id))
    });

    // Identity, coverage and length cutoffs reject whole alignments, so the best-scoring subjects
    // can all fail while a weaker one passes: a fragment of a gene scores highest against long
    // proteins that contain it. Subjects that cannot reach the coverage are dropped before the
    // evaluation limit applies, and the limit is relaxed while too few subjects have passed.
    let max_eval = (opts.max_target_seqs.saturating_mul(8)).clamp(20, 128);
    let filtered = opts.min_pident > 0.0
        || opts.min_qcov > 0.0
        || opts.min_scov > 0.0
        || opts.min_length > 0;
    if opts.min_qcov > 0.0 || opts.min_scov > 0.0 {
        groups.retain(|g| coverage_possible(qlen, meta.seq(g.seq_id).len(), g, opts));
    }
    groups.truncate(if filtered { max_eval * 32 } else { max_eval });

    let mut hits: Vec<SearchHit> = Vec::with_capacity(opts.max_target_seqs.min(groups.len()));
    let mut worst_kept_score = min_raw;

    for (rank, g) in groups.iter().enumerate() {
        if rank >= max_eval && hits.len() >= opts.max_target_seqs {
            break;
        }
        // Early stop if we already filled max_target_seqs and remaining ungapped ranks are far weaker.
        if hits.len() >= opts.max_target_seqs
            && rank >= opts.max_target_seqs.max(6)
            && (g.rank_score * 2 + 30) < worst_kept_score
        {
            break;
        }

        let s_seq = meta.seq(g.seq_id);
        let min_len = qlen.min(s_seq.len());
        // Skip score-only gapped screening when the ungapped score alone already guarantees
        // passing both the E-value cutoff and top-k threshold (gapped score >= best_ungapped).
        let ungapped_passes = g.best_ungapped > 0
            && (hits.len() < opts.max_target_seqs || g.best_ungapped >= worst_kept_score)
            && evalue_spouge(g.best_ungapped, qlen, s_seq.len(), meta.total_residues)
                <= opts.max_evalue;
        if !ungapped_passes {
            let screen_pad = (min_len / 14).clamp(28, 56) as i32;
            let raw_score = banded_gotoh_max_score(
                q_seq,
                s_seq,
                g.d_lo_core - screen_pad,
                g.d_hi_core + screen_pad,
                scratch,
            );
            // Exact per-subject Spouge FSC upper bound (CBS never inflates score above raw_score).
            if raw_score <= 0
                || evalue_spouge(raw_score, qlen, s_seq.len(), meta.total_residues)
                    > opts.max_evalue
            {
                continue;
            }
            if hits.len() >= opts.max_target_seqs && raw_score < worst_kept_score {
                continue;
            }
        }

        let align_pad = (min_len / 8).clamp(48, 128) as i32;
        let aln = match banded_gotoh_align(
            q_seq,
            s_seq,
            g.d_lo_core - align_pad,
            g.d_hi_core + align_pad,
            scratch,
        ) {
            Some(a) => a,
            None => continue,
        };
        let final_score = if opts.comp_based_stats {
            cbs_adjust_score(
                aln.score,
                &q_raw_seq[aln.q_start..aln.q_end],
                &s_seq[aln.s_start..aln.s_end],
            )
        } else {
            aln.score
        };
        if final_score <= 0 {
            continue;
        }
        let ev = evalue_spouge(final_score, qlen, s_seq.len(), meta.total_residues);
        if ev > opts.max_evalue {
            continue;
        }
        let pid = aln.pident();
        let qcov = aln.qcov(qlen);
        let scov = aln.scov(s_seq.len());
        if pid < opts.min_pident
            || qcov < opts.min_qcov
            || scov < opts.min_scov
            || aln.aln_len < opts.min_length
        {
            continue;
        }

        hits.push(SearchHit {
            query_idx,
            subject_idx: g.seq_id,
            raw_score: final_score,
            bitscore: bitscore(final_score),
            evalue: ev,
            pident: pid,
            aln_len: aln.aln_len,
            mismatches: aln.mismatches,
            gap_opens: aln.gap_opens,
            qstart: aln.q_start + 1,
            qend: aln.q_end,
            sstart: aln.s_start + 1,
            send: aln.s_end,
            qlen,
            slen: s_seq.len(),
            qcovhsp: qcov,
            scovhsp: scov,
        });

        if hits.len() > opts.max_target_seqs {
            hits.sort_unstable_by(|a, b| {
                b.raw_score
                    .cmp(&a.raw_score)
                    .then_with(|| a.evalue.total_cmp(&b.evalue))
                    .then_with(|| a.subject_idx.cmp(&b.subject_idx))
            });
            hits.truncate(opts.max_target_seqs);
            worst_kept_score = hits.last().map(|h| h.raw_score).unwrap_or(min_raw);
        } else if hits.len() == opts.max_target_seqs {
            worst_kept_score = hits
                .iter()
                .map(|h| h.raw_score)
                .min()
                .unwrap_or(min_raw)
                .max(min_raw);
        }
    }

    hits.sort_unstable_by(|a, b| {
        b.raw_score
            .cmp(&a.raw_score)
            .then_with(|| a.evalue.total_cmp(&b.evalue))
            .then_with(|| a.subject_idx.cmp(&b.subject_idx))
    });
    hits.truncate(opts.max_target_seqs);
    hits
}

/// Formats bitscore matching DIAMOND/BLAST conventions (`690` for `>= 100`, `51.6` for `< 100`).
pub fn format_bitscore(bs: f64) -> String {
    if bs >= 100.0 {
        format!("{:.0}", bs)
    } else {
        format!("{:.1}", bs)
    }
}

/// Formats E-value in compact scientific notation matching DIAMOND/BLAST (`2.02e-46` or `0.0`).
pub fn format_evalue(ev: f64) -> String {
    if ev == 0.0 {
        "0.0".to_string()
    } else if ev < 1e-3 || ev >= 1e4 {
        format!("{:.2e}", ev)
    } else {
        format!("{:.4}", ev)
    }
}

fn push_sanitized_tab_field(dst: &mut String, s: &str) {
    if !s.bytes().any(|b| matches!(b, b'\t' | b'\r' | b'\n')) {
        dst.push_str(s);
        return;
    }
    for ch in s.chars() {
        match ch {
            '\t' | '\r' | '\n' => dst.push(' '),
            other => dst.push(other),
        }
    }
}

fn write_sanitized_tab_field<W: Write>(w: &mut W, s: &str) -> io::Result<()> {
    if !s.bytes().any(|b| matches!(b, b'\t' | b'\r' | b'\n')) {
        return w.write_all(s.as_bytes());
    }
    let mut buf = String::with_capacity(s.len());
    push_sanitized_tab_field(&mut buf, s);
    w.write_all(buf.as_bytes())
}

/// Writes a single `SearchHit` as a tab-separated `--outfmt 6` line directly to `w` with no
/// intermediate per-field `String` heap allocations.
pub fn write_outfmt6_line<W: Write>(
    w: &mut W,
    hit: &SearchHit,
    queries: &[ProteinRecord],
    meta: &PdbIndexMeta,
    fields: &[OutField],
) -> io::Result<()> {
    for (idx, field) in fields.iter().enumerate() {
        if idx > 0 {
            w.write_all(b"\t")?;
        }
        match field {
            OutField::Qseqid => write_sanitized_tab_field(w, &queries[hit.query_idx].id)?,
            OutField::Sseqid => write_sanitized_tab_field(w, meta.id(hit.subject_idx))?,
            OutField::Pident => write!(w, "{:.1}", hit.pident)?,
            OutField::Length => write!(w, "{}", hit.aln_len)?,
            OutField::Mismatch => write!(w, "{}", hit.mismatches)?,
            OutField::Gapopen => write!(w, "{}", hit.gap_opens)?,
            OutField::Qstart => write!(w, "{}", hit.qstart)?,
            OutField::Qend => write!(w, "{}", hit.qend)?,
            OutField::Sstart => write!(w, "{}", hit.sstart)?,
            OutField::Send => write!(w, "{}", hit.send)?,
            OutField::Evalue => {
                if hit.evalue == 0.0 {
                    w.write_all(b"0.0")?;
                } else if hit.evalue < 1e-3 || hit.evalue >= 1e4 {
                    write!(w, "{:.2e}", hit.evalue)?;
                } else {
                    write!(w, "{:.4}", hit.evalue)?;
                }
            }
            OutField::Bitscore => {
                if hit.bitscore >= 100.0 {
                    write!(w, "{:.0}", hit.bitscore)?;
                } else {
                    write!(w, "{:.1}", hit.bitscore)?;
                }
            }
            OutField::Score => write!(w, "{}", hit.raw_score)?,
            OutField::Stitle => write_sanitized_tab_field(w, meta.title(hit.subject_idx))?,
            OutField::Qlen => write!(w, "{}", hit.qlen)?,
            OutField::Slen => write!(w, "{}", hit.slen)?,
            OutField::Qcovhsp => write!(w, "{:.1}", hit.qcovhsp)?,
            OutField::Scovhsp => write!(w, "{:.1}", hit.scovhsp)?,
        }
    }
    w.write_all(b"\n")
}

/// Formats a single `SearchHit` as a tab-separated `--outfmt 6` line.
pub fn format_outfmt6_line(
    hit: &SearchHit,
    queries: &[ProteinRecord],
    meta: &PdbIndexMeta,
    fields: &[OutField],
) -> String {
    let mut buf = Vec::with_capacity(128);
    let _ = write_outfmt6_line(&mut buf, hit, queries, meta, fields);
    if buf.last() == Some(&b'\n') {
        buf.pop();
    }
    String::from_utf8(buf).unwrap_or_default()
}
