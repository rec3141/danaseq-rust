//! Steinegger & Söding (2018) O(N) Linclust engine:
//! - Stage 0: O(N) exact-duplicate (and RC-duplicate for DNA) pre-collapse
//! - Stage 1: Parallel lowest-hash k-mer extraction
//! - Stage 2: Parallel 256-bucket radix sort + O(G) center-star candidate generation
//! - Stage 3: Parallel ungapped diagonal filter + banded Gotoh alignment verification
//! - Stage 4: Greedy / Set-Cover / Connected-Component clustering with direct-edge rescue
//! - Stage 5: Optional cascaded 2nd pass on surviving representatives with strict member re-verification

use crate::align::{length_ratio_possible, verify_pair, verify_pair_no_diag, CovMode, GotohWorkspace};
use crate::blosum::comp_nt;
use crate::fasta::{SeqDb, SeqType};
use crate::kmer::{extract_kmers, mix64, KmerEntry, KmerScheme};
use std::collections::{BinaryHeap, HashMap};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::thread;

/// Clustering algorithm mode.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ClusterMode {
    /// Greedy longest-first clustering (CD-HIT / MMseqs2 `--cluster-mode 2`).
    Greedy,
    /// Greedy set-cover clustering by degree (MMseqs2 `--cluster-mode 0`).
    SetCover,
    /// Connected-component single-linkage clustering (MMseqs2 `--cluster-mode 1`).
    Connected,
}

impl ClusterMode {
    pub fn as_str(self) -> &'static str {
        match self {
            ClusterMode::Greedy => "greedy",
            ClusterMode::SetCover => "set-cover",
            ClusterMode::Connected => "connected",
        }
    }

    pub fn parse(s: &str) -> Option<Self> {
        match s.to_ascii_lowercase().as_str() {
            "greedy" | "cdhit" | "cd-hit" | "2" => Some(ClusterMode::Greedy),
            "set-cover" | "setcover" | "set_cover" | "0" => Some(ClusterMode::SetCover),
            "connected" | "connected-component" | "cc" | "1" => Some(ClusterMode::Connected),
            _ => None,
        }
    }
}

/// Configuration for `linclust`.
#[derive(Debug, Clone)]
pub struct LinclustConfig {
    pub min_seq_id: f64,
    pub min_cov: f64,
    pub cov_mode: CovMode,
    pub cluster_mode: ClusterMode,
    pub kmer_per_seq: usize,
    /// Optional length-proportional k-mer scaling (`None` selects automatic default).
    pub kmer_per_seq_scale: Option<f64>,
    pub cascaded: bool,
    pub threads: usize,
}

impl Default for LinclustConfig {
    fn default() -> Self {
        Self {
            min_seq_id: 0.90,
            min_cov: 0.80,
            cov_mode: CovMode::Bidirectional,
            cluster_mode: ClusterMode::Greedy,
            kmer_per_seq: 20,
            kmer_per_seq_scale: None,
            cascaded: true,
            threads: 1,
        }
    }
}

/// Diagnostic counters and final clustering assignments (`rep_of[i]` is the rep index in `SeqDb`).
#[derive(Debug, Clone)]
pub struct ClusterOutput {
    pub rep_of: Vec<u32>,
    pub exact_dups_collapsed: usize,
    pub pass1_kmers: usize,
    pub pass1_candidates: usize,
    pub pass1_verified_edges: usize,
    pub pass1_clusters: usize,
    pub pass2_kmers: usize,
    pub pass2_candidates: usize,
    pub pass2_verified_edges: usize,
}

#[derive(Debug, Clone, Copy)]
struct RawEdge {
    center: u32,
    member: u32,
    diag: i32,
    strand: u8,
}

#[derive(Debug, Clone, Copy)]
struct CandEdge {
    center: u32,
    member: u32,
    diag: i32,
    strand: u8,
}

#[derive(Debug, Clone, Copy)]
struct VerifiedEdge {
    center: u32,
    member: u32,
    diag: i32,
    strand: u8,
    seq_id: f32,
    score: i32,
}

/// Composes alignment `(strand, diag)` across `r -> p` (`s1, d1`) and `p -> u` (`s2, d2`).
#[inline]
fn compose_diag(s1: u8, d1: i32, s2: u8, d2: i32, len_p: usize, len_u: usize) -> (u8, i32) {
    let strand = s1 ^ s2;
    let diag = if s1 == 0 {
        d1.saturating_add(d2)
    } else {
        d1.saturating_sub(d2)
            .saturating_add(len_p as i32 - len_u as i32)
    };
    (strand, diag)
}

/// Runs the full O(N) Linclust pipeline on `db`.
pub fn run_linclust(db: &SeqDb, cfg: &LinclustConfig) -> ClusterOutput {
    let n = db.len();
    if n == 0 {
        return ClusterOutput {
            rep_of: Vec::new(),
            exact_dups_collapsed: 0,
            pass1_kmers: 0,
            pass1_candidates: 0,
            pass1_verified_edges: 0,
            pass1_clusters: 0,
            pass2_kmers: 0,
            pass2_candidates: 0,
            pass2_verified_edges: 0,
        };
    }

    let threads = cfg.threads.max(1);
    let scale = cfg.kmer_per_seq_scale.unwrap_or_else(|| {
        match (db.seq_type, cfg.cov_mode) {
            (SeqType::Nucleotide, CovMode::Query | CovMode::Target) => 0.02,
            (SeqType::Nucleotide, CovMode::Bidirectional) => 0.01,
            (SeqType::Protein, CovMode::Query | CovMode::Target) => 0.05,
            (SeqType::Protein, CovMode::Bidirectional) => 0.0,
        }
    });

    // Stage 0: O(N) exact-duplicate (and RC-duplicate for DNA) collapse.
    let (canon_of, unique_ids, weights) = collapse_exact_duplicates(db, threads);
    let exact_dups_collapsed = n - unique_ids.len();

    // Pass 1: Stages 1-3 on unique sequences.
    let scheme1 = KmerScheme::choose(
        db.seq_type,
        cfg.min_seq_id,
        cfg.kmer_per_seq,
        scale,
        0,
    );
    let (pass1_kmers, pass1_candidates, edges1) =
        find_verified_edges(db, &unique_ids, scheme1, cfg, threads);
    let pass1_verified_edges = edges1.len();

    // Stage 4: Cluster unique sequences from Pass 1 verified edges.
    let mut rep_of: Vec<u32> = (0..n as u32).collect();
    let mut rep_align: Vec<(i32, u8)> = vec![(0, 0); n];
    cluster_active(
        db,
        &unique_ids,
        &weights,
        &edges1,
        cfg,
        threads,
        &mut rep_of,
        &mut rep_align,
    );

    let mut active_reps: Vec<u32> = unique_ids
        .iter()
        .copied()
        .filter(|&u| rep_of[u as usize] == u)
        .collect();
    let pass1_clusters = active_reps.len();

    let mut pass2_kmers = 0usize;
    let mut pass2_candidates = 0usize;
    let mut pass2_verified_edges = 0usize;

    // Stage 5: Optional cascaded 2nd pass on surviving representatives.
    if cfg.cascaded && active_reps.len() > 1 {
        let scheme2 = KmerScheme::choose(
            db.seq_type,
            cfg.min_seq_id,
            cfg.kmer_per_seq,
            scale,
            1,
        );
        let (k2, c2, edges2) = find_verified_edges(db, &active_reps, scheme2, cfg, threads);
        pass2_kmers = k2;
        pass2_candidates = c2;
        pass2_verified_edges = edges2.len();

        if !edges2.is_empty() {
            // Compute cluster sizes on current reps for set-cover weighting.
            let mut rep_weights = vec![0u32; n];
            for &u in &unique_ids {
                rep_weights[rep_of[u as usize] as usize] += weights[u as usize];
            }
            let mut rep_map = rep_of.clone();
            let mut rep_map_align: Vec<(i32, u8)> = vec![(0, 0); n];
            cluster_active(
                db,
                &active_reps,
                &rep_weights,
                &edges2,
                cfg,
                threads,
                &mut rep_map,
                &mut rep_map_align,
            );

            // Apply representative merges while strictly re-verifying non-rep members
            // in greedy / set-cover modes so zero identity or coverage violations occur.
            apply_cascaded_merges(
                db,
                &unique_ids,
                &mut rep_of,
                &rep_align,
                &rep_map,
                &rep_map_align,
                cfg,
                threads,
            );
            active_reps.retain(|&u| rep_of[u as usize] == u);
        }
    }

    // Expand Stage 0 exact duplicates onto their canonical twin's final representative.
    for i in 0..n {
        let c = canon_of[i] as usize;
        rep_of[i] = rep_of[c];
    }

    ClusterOutput {
        rep_of,
        exact_dups_collapsed,
        pass1_kmers,
        pass1_candidates,
        pass1_verified_edges,
        pass1_clusters,
        pass2_kmers,
        pass2_candidates,
        pass2_verified_edges,
    }
}

/// Computes canonical 64-bit FNV/SplitMix fingerprint of a sequence (RC-invariant for DNA).
#[inline]
fn hash_seq_canonical(seq: &[u8], seq_type: SeqType) -> u64 {
    let mut h_fwd: u64 = 0xcbf2_9ce4_8422_2325;
    for &b in seq {
        h_fwd ^= b as u64;
        h_fwd = h_fwd.wrapping_mul(0x0000_0100_0000_01b3);
    }
    h_fwd = mix64(h_fwd ^ (seq.len() as u64));
    if seq_type == SeqType::Nucleotide {
        let mut h_rev: u64 = 0xcbf2_9ce4_8422_2325;
        for &b in seq.iter().rev() {
            h_rev ^= comp_nt(b) as u64;
            h_rev = h_rev.wrapping_mul(0x0000_0100_0000_01b3);
        }
        h_rev = mix64(h_rev ^ (seq.len() as u64));
        h_fwd.min(h_rev)
    } else {
        h_fwd
    }
}

#[inline]
fn seqs_equal_or_rc(a: &[u8], b: &[u8], seq_type: SeqType) -> bool {
    if a.len() != b.len() {
        return false;
    }
    if a == b {
        return true;
    }
    if seq_type == SeqType::Nucleotide {
        let n = a.len();
        for i in 0..n {
            if a[i] != comp_nt(b[n - 1 - i]) {
                return false;
            }
        }
        return true;
    }
    false
}

/// Collapses 100%-identical sequences (and exact reverse complements for nucleotides) in O(N).
fn collapse_exact_duplicates(db: &SeqDb, threads: usize) -> (Vec<u32>, Vec<u32>, Vec<u32>) {
    let n = db.len();
    let seq_type = db.seq_type;
    let n_threads = threads.max(1).min(n.max(1));
    let chunk_size = (n + n_threads - 1) / n_threads;

    let hashes: Vec<u64> = thread::scope(|s| {
        let mut handles = Vec::with_capacity(n_threads);
        for start in (0..n).step_by(chunk_size) {
            let end = (start + chunk_size).min(n);
            handles.push(s.spawn(move || {
                let mut local = Vec::with_capacity(end - start);
                for i in start..end {
                    local.push(hash_seq_canonical(db.enc_seq(i), seq_type));
                }
                local
            }));
        }
        let mut all = Vec::with_capacity(n);
        for h in handles {
            all.extend(h.join().unwrap());
        }
        all
    });

    let mut canon_of = vec![0u32; n];
    let mut weights = vec![0u32; n];
    let mut unique_ids = Vec::with_capacity(n);
    // Map (len, hash) -> list of canonical seq_ids (normally length 1).
    let mut table: HashMap<(u32, u64), Vec<u32>> = HashMap::with_capacity(n);

    for i in 0..n {
        let seq_i = db.enc_seq(i);
        let key = (seq_i.len() as u32, hashes[i]);
        let bucket = table.entry(key).or_default();
        let mut matched: Option<u32> = None;
        for &rep in bucket.iter() {
            if seqs_equal_or_rc(db.enc_seq(rep as usize), seq_i, seq_type) {
                matched = Some(rep);
                break;
            }
        }
        if let Some(rep) = matched {
            canon_of[i] = rep;
            weights[rep as usize] += 1;
        } else {
            let id = i as u32;
            bucket.push(id);
            canon_of[i] = id;
            weights[i] = 1;
            unique_ids.push(id);
        }
    }

    (canon_of, unique_ids, weights)
}

/// Runs Stages 1-3 (k-mer extraction, O(N) center-star grouping, deduplication, and
/// parallel ungapped + banded Gotoh alignment verification) on `active_ids`.
fn find_verified_edges(
    db: &SeqDb,
    active_ids: &[u32],
    scheme: KmerScheme,
    cfg: &LinclustConfig,
    threads: usize,
) -> (usize, usize, Vec<VerifiedEdge>) {
    // Stage 1: Parallel lowest-hash k-mer extraction.
    let kmers = extract_kmers(db, active_ids, scheme, threads);
    let n_kmers = kmers.len();
    if n_kmers < 2 {
        return (n_kmers, 0, Vec::new());
    }

    // Stage 2a: Parallel 256-bucket MSB radix partition + per-bucket sort by (hash, seq_id, pos_strand).
    let mut buckets = partition_kmers_256(kmers, threads);
    sort_kmer_buckets_parallel(&mut buckets, threads);

    // Stage 2b: O(G) center-star candidate edge emission across the 256 sorted buckets.
    let raw_edges = emit_center_star_edges(db, &buckets, scheme.k, cfg, threads);
    drop(buckets);
    if raw_edges.is_empty() {
        return (n_kmers, 0, Vec::new());
    }

    // Stage 2c: Deduplicate (center, member, strand) keeping the densest observed diagonal cluster.
    let cand_edges = deduplicate_edges(raw_edges, db.len(), db.seq_type, threads);
    let n_cands = cand_edges.len();
    if n_cands == 0 {
        return (n_kmers, 0, Vec::new());
    }

    // Stage 3: Parallel ungapped diagonal + banded Gotoh alignment verification.
    let verified = verify_candidates_parallel(db, &cand_edges, cfg, threads);
    (n_kmers, n_cands, verified)
}

fn partition_kmers_256(kmers: Vec<KmerEntry>, _threads: usize) -> Vec<Vec<KmerEntry>> {
    let mut counts = [0usize; 256];
    for e in &kmers {
        counts[(e.hash >> 56) as usize] += 1;
    }
    let mut buckets: Vec<Vec<KmerEntry>> = counts.iter().map(|&c| Vec::with_capacity(c)).collect();
    for e in kmers {
        buckets[(e.hash >> 56) as usize].push(e);
    }
    buckets
}

fn sort_kmer_buckets_parallel(buckets: &mut [Vec<KmerEntry>], threads: usize) {
    let n_threads = threads.max(1).min(buckets.len());
    if n_threads <= 1 {
        for b in buckets.iter_mut() {
            b.sort_unstable_by(|a, c| {
                a.hash
                    .cmp(&c.hash)
                    .then_with(|| a.seq_id.cmp(&c.seq_id))
                    .then_with(|| a.pos_strand.cmp(&c.pos_strand))
            });
        }
        return;
    }
    let next_idx = AtomicUsize::new(0);
    let ptr = buckets.as_mut_ptr() as usize;
    let len = buckets.len();
    thread::scope(|s| {
        for _ in 0..n_threads {
            let next_ref = &next_idx;
            s.spawn(move || loop {
                let idx = next_ref.fetch_add(1, Ordering::Relaxed);
                if idx >= len {
                    break;
                }
                // Safety: each index `idx` is claimed uniquely by a single worker.
                let bucket = unsafe { &mut *(ptr as *mut Vec<KmerEntry>).add(idx) };
                bucket.sort_unstable_by(|a, c| {
                    a.hash
                        .cmp(&c.hash)
                        .then_with(|| a.seq_id.cmp(&c.seq_id))
                        .then_with(|| a.pos_strand.cmp(&c.pos_strand))
                });
            });
        }
    });
}

fn emit_center_star_edges(
    db: &SeqDb,
    buckets: &[Vec<KmerEntry>],
    k: usize,
    cfg: &LinclustConfig,
    threads: usize,
) -> Vec<RawEdge> {
    let n_threads = threads.max(1).min(buckets.len());
    let next_idx = AtomicUsize::new(0);
    let k_i32 = k as i32;

    let per_thread: Vec<Vec<RawEdge>> = thread::scope(|s| {
        let mut handles = Vec::with_capacity(n_threads);
        for _ in 0..n_threads {
            let next_ref = &next_idx;
            handles.push(s.spawn(move || {
                let mut local = Vec::new();
                loop {
                    let b_idx = next_ref.fetch_add(1, Ordering::Relaxed);
                    if b_idx >= buckets.len() {
                        break;
                    }
                    let slice = &buckets[b_idx];
                    let mut i = 0;
                    while i < slice.len() {
                        let h = slice[i].hash;
                        let mut j = i + 1;
                        while j < slice.len() && slice[j].hash == h {
                            j += 1;
                        }
                        if j - i >= 2 {
                            // `seq_id` is sorted by descending length: first element is longest center.
                            let center_entry = slice[i];
                            let c_id = center_entry.seq_id;
                            let c_len = db.seq_len(c_id as usize);
                            let c_pos = center_entry.pos() as i32;
                            let c_rev = center_entry.is_rev();

                            for m_entry in &slice[i + 1..j] {
                                let m_id = m_entry.seq_id;
                                if m_id == c_id {
                                    continue;
                                }
                                let m_len = db.seq_len(m_id as usize);
                                if !length_ratio_possible(
                                    c_len,
                                    m_len,
                                    cfg.min_seq_id,
                                    cfg.min_cov,
                                    cfg.cov_mode,
                                ) {
                                    continue;
                                }
                                let m_pos = m_entry.pos() as i32;
                                let m_rev = m_entry.is_rev();
                                let (strand, diag) = if db.seq_type == SeqType::Nucleotide {
                                    if c_rev == m_rev {
                                        (0u8, c_pos - m_pos)
                                    } else {
                                        (1u8, c_pos - (m_len as i32 - k_i32 - m_pos))
                                    }
                                } else {
                                    (0u8, c_pos - m_pos)
                                };
                                local.push(RawEdge {
                                    center: c_id,
                                    member: m_id,
                                    diag,
                                    strand,
                                });
                            }
                        }
                        i = j;
                    }
                }
                local
            }));
        }
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });

    let total: usize = per_thread.iter().map(|v| v.len()).sum();
    let mut all = Vec::with_capacity(total);
    for mut v in per_thread {
        all.append(&mut v);
    }
    all
}

fn deduplicate_edges(
    raw: Vec<RawEdge>,
    n_seqs: usize,
    seq_type: SeqType,
    threads: usize,
) -> Vec<CandEdge> {
    let diag_win: i32 = match seq_type {
        SeqType::Protein => 16,
        SeqType::Nucleotide => 32,
    };
    let n_buckets = 256usize;
    let denom = n_seqs.max(1) as u64;
    let mut counts = [0usize; 256];
    for e in &raw {
        let b = ((e.center as u64 * n_buckets as u64) / denom).min(255) as usize;
        counts[b] += 1;
    }
    let mut buckets: Vec<Vec<RawEdge>> = counts.iter().map(|&c| Vec::with_capacity(c)).collect();
    for e in raw {
        let b = ((e.center as u64 * n_buckets as u64) / denom).min(255) as usize;
        buckets[b].push(e);
    }

    let n_threads = threads.max(1).min(n_buckets);
    let next_idx = AtomicUsize::new(0);
    let ptr = buckets.as_mut_ptr() as usize;

    let mut bucket_cands: Vec<Vec<CandEdge>> = vec![Vec::new(); n_buckets];
    let out_ptr = bucket_cands.as_mut_ptr() as usize;

    thread::scope(|s| {
        for _ in 0..n_threads {
            let next_ref = &next_idx;
            s.spawn(move || loop {
                let idx = next_ref.fetch_add(1, Ordering::Relaxed);
                if idx >= n_buckets {
                    break;
                }
                // Safety: each bucket `idx` is owned exclusively by one thread.
                let b = unsafe { &mut *(ptr as *mut Vec<RawEdge>).add(idx) };
                if b.is_empty() {
                    continue;
                }
                b.sort_unstable_by(|a, c| {
                    a.center
                        .cmp(&c.center)
                        .then_with(|| a.member.cmp(&c.member))
                        .then_with(|| a.strand.cmp(&c.strand))
                        .then_with(|| a.diag.cmp(&c.diag))
                });
                let out = unsafe { &mut *(out_ptr as *mut Vec<CandEdge>).add(idx) };
                let mut i = 0;
                while i < b.len() {
                    let c_id = b[i].center;
                    let m_id = b[i].member;
                    let strand = b[i].strand;
                    let mut j = i + 1;
                    while j < b.len()
                        && b[j].center == c_id
                        && b[j].member == m_id
                        && b[j].strand == strand
                    {
                        j += 1;
                    }
                    // Pick an observed diagonal at the median of the densest sliding window.
                    let best_diag = if j - i == 1 {
                        b[i].diag
                    } else {
                        let mut best_cnt = 0usize;
                        let mut best_l = i;
                        let mut best_r = i;
                        let mut r = i;
                        for l in i..j {
                            while r < j && b[r].diag - b[l].diag <= diag_win {
                                r += 1;
                            }
                            let cnt = r - l;
                            if cnt > best_cnt {
                                best_cnt = cnt;
                                best_l = l;
                                best_r = r;
                            }
                        }
                        b[(best_l + best_r - 1) / 2].diag
                    };
                    out.push(CandEdge {
                        center: c_id,
                        member: m_id,
                        diag: best_diag,
                        strand,
                    });
                    i = j;
                }
                // Free raw bucket memory promptly.
                b.clear();
                b.shrink_to_fit();
            });
        }
    });

    let total: usize = bucket_cands.iter().map(|v| v.len()).sum();
    let mut all = Vec::with_capacity(total);
    for mut v in bucket_cands {
        all.append(&mut v);
    }
    all
}

fn verify_candidates_parallel(
    db: &SeqDb,
    cands: &[CandEdge],
    cfg: &LinclustConfig,
    threads: usize,
) -> Vec<VerifiedEdge> {
    let n_threads = threads.max(1).min(cands.len().max(1));
    let chunk_size = 512usize;
    let n_chunks = (cands.len() + chunk_size - 1) / chunk_size;
    let next_chunk = AtomicUsize::new(0);

    let per_thread: Vec<Vec<VerifiedEdge>> = thread::scope(|s| {
        let mut handles = Vec::with_capacity(n_threads);
        for _ in 0..n_threads {
            let next_ref = &next_chunk;
            handles.push(s.spawn(move || {
                let mut ws = GotohWorkspace::new();
                let mut local = Vec::new();
                loop {
                    let ch = next_ref.fetch_add(1, Ordering::Relaxed);
                    if ch >= n_chunks {
                        break;
                    }
                    let start = ch * chunk_size;
                    let end = (start + chunk_size).min(cands.len());
                    for e in &cands[start..end] {
                        let seq_t = db.enc_seq(e.center as usize);
                        let seq_q = db.enc_seq(e.member as usize);
                        if let Some(res) = verify_pair(
                            &mut ws,
                            seq_t,
                            seq_q,
                            e.strand != 0,
                            e.diag,
                            db.seq_type,
                            cfg.min_seq_id,
                            cfg.min_cov,
                            cfg.cov_mode,
                        ) {
                            local.push(VerifiedEdge {
                                center: e.center,
                                member: e.member,
                                diag: e.diag,
                                strand: e.strand,
                                seq_id: res.seq_id as f32,
                                score: res.score,
                            });
                        }
                    }
                }
                local
            }));
        }
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });

    let total: usize = per_thread.iter().map(|v| v.len()).sum();
    let mut all = Vec::with_capacity(total);
    for mut v in per_thread {
        all.append(&mut v);
    }

    // Deduplicate (center, member) when both strands matched with deterministic tie-breaking.
    all.sort_unstable_by(|a, b| {
        a.center
            .cmp(&b.center)
            .then_with(|| a.member.cmp(&b.member))
            .then_with(|| b.score.cmp(&a.score))
            .then_with(|| b.seq_id.total_cmp(&a.seq_id))
            .then_with(|| a.strand.cmp(&b.strand))
            .then_with(|| a.diag.cmp(&b.diag))
    });
    all.dedup_by(|a, b| a.center == b.center && a.member == b.member);
    all
}

/// Stage 4 clustering on `active_ids` (sorted ascending = descending sequence length).
fn cluster_active(
    db: &SeqDb,
    active_ids: &[u32],
    weights: &[u32],
    edges: &[VerifiedEdge],
    cfg: &LinclustConfig,
    threads: usize,
    rep_of: &mut [u32],
    rep_align: &mut [(i32, u8)],
) {
    match cfg.cluster_mode {
        ClusterMode::Greedy => cluster_greedy(db, active_ids, edges, cfg, threads, rep_of, rep_align),
        ClusterMode::SetCover => cluster_set_cover(db, active_ids, weights, edges, cfg, rep_of, rep_align),
        ClusterMode::Connected => cluster_connected(active_ids, edges, rep_of),
    }
}

/// Greedy longest-first clustering with O(1)-diagonal direct-alignment transitive rescue.
fn cluster_greedy(
    db: &SeqDb,
    active_ids: &[u32],
    edges: &[VerifiedEdge],
    cfg: &LinclustConfig,
    threads: usize,
    rep_of: &mut [u32],
    rep_align: &mut [(i32, u8)],
) {
    let n = db.len();
    let mut incoming: Vec<Vec<(u32, i32, u8, f32, i32)>> = vec![Vec::new(); n];
    for e in edges {
        incoming[e.member as usize].push((e.center, e.diag, e.strand, e.seq_id, e.score));
    }

    // `active_ids` is in ascending order (longest sequence first).
    let mut is_rep = vec![false; n];
    let mut rescue_cands: Vec<CandEdge> = Vec::new();

    for &u in active_ids {
        let u_idx = u as usize;
        let mut best_rep: Option<(u32, i32, u8, f32, i32)> = None;
        for &(c, diag, strand, sid, score) in &incoming[u_idx] {
            if is_rep[c as usize] {
                let better = match best_rep {
                    None => true,
                    Some((bc, _, _, bsid, bscore)) => {
                        sid > bsid
                            || (sid == bsid && (score > bscore || (score == bscore && c < bc)))
                    }
                };
                if better {
                    best_rep = Some((c, diag, strand, sid, score));
                }
            }
        }
        if let Some((r, diag, strand, _, _)) = best_rep {
            rep_of[u_idx] = r;
            rep_align[u_idx] = (diag, strand);
        } else {
            // Queue `(r, u)` with composed diagonal for direct verification when center `c`
            // was absorbed into a longer rep `r`.
            for &(c, d2, s2, _, _) in &incoming[u_idx] {
                let r = rep_of[c as usize];
                if r != c && is_rep[r as usize] {
                    let (d1, s1) = rep_align[c as usize];
                    let (strand_ru, diag_ru) =
                        compose_diag(s1, d1, s2, d2, db.seq_len(c as usize), db.seq_len(u_idx));
                    rescue_cands.push(CandEdge {
                        center: r,
                        member: u,
                        diag: diag_ru,
                        strand: strand_ru,
                    });
                }
            }
            is_rep[u_idx] = true;
            rep_of[u_idx] = u;
            rep_align[u_idx] = (0, 0);
        }
    }

    if !rescue_cands.is_empty() {
        rescue_cands.sort_unstable_by(|a, b| {
            a.center
                .cmp(&b.center)
                .then_with(|| a.member.cmp(&b.member))
                .then_with(|| a.strand.cmp(&b.strand))
                .then_with(|| a.diag.cmp(&b.diag))
        });
        rescue_cands.dedup_by(|a, b| a.center == b.center && a.member == b.member && a.strand == b.strand);
        let verified_rescue = verify_candidates_parallel(db, &rescue_cands, cfg, threads);

        let mut has_children = vec![false; n];
        for &u in active_ids {
            let r = rep_of[u as usize];
            if r != u {
                has_children[r as usize] = true;
            }
        }
        let mut best_for_u: HashMap<u32, VerifiedEdge> = HashMap::new();
        for e in verified_rescue {
            if is_rep[e.center as usize] && !has_children[e.member as usize] {
                best_for_u
                    .entry(e.member)
                    .and_modify(|cur| {
                        if e.seq_id > cur.seq_id
                            || (e.seq_id == cur.seq_id
                                && (e.score > cur.score
                                    || (e.score == cur.score && e.center < cur.center)))
                        {
                            *cur = e;
                        }
                    })
                    .or_insert(e);
            }
        }
        for &u in active_ids {
            if let Some(&e) = best_for_u.get(&u) {
                let r = e.center;
                if is_rep[r as usize] && r != u {
                    rep_of[u as usize] = r;
                    rep_align[u as usize] = (e.diag, e.strand);
                    is_rep[u as usize] = false;
                    has_children[r as usize] = true;
                }
            }
        }
    }
}

/// Greedy set-cover clustering (MMseqs2 `--cluster-mode 0`).
fn cluster_set_cover(
    db: &SeqDb,
    active_ids: &[u32],
    weights: &[u32],
    edges: &[VerifiedEdge],
    cfg: &LinclustConfig,
    rep_of: &mut [u32],
    rep_align: &mut [(i32, u8)],
) {
    let n = db.len();
    let symmetric = cfg.cov_mode == CovMode::Bidirectional;

    // Adjacency list `adj[r]` = `(neighbor, diag, strand)` that `r` can directly cover.
    let mut adj: Vec<Vec<(u32, i32, u8)>> = vec![Vec::new(); n];
    let mut rev_adj: Vec<Vec<u32>> = vec![Vec::new(); n];

    for e in edges {
        adj[e.center as usize].push((e.member, e.diag, e.strand));
        rev_adj[e.member as usize].push(e.center);
        if symmetric {
            let rev_diag = if e.strand == 0 {
                -e.diag
            } else {
                e.diag + (db.seq_len(e.member as usize) as i32 - db.seq_len(e.center as usize) as i32)
            };
            adj[e.member as usize].push((e.center, rev_diag, e.strand));
            rev_adj[e.center as usize].push(e.member);
        }
    }

    let mut covered = vec![false; n];
    let mut deg: Vec<u64> = vec![0; n];
    let mut heap: BinaryHeap<(u64, u32, u32)> = BinaryHeap::with_capacity(active_ids.len());

    for &u in active_ids {
        let mut d = weights[u as usize] as u64;
        for &(v, _, _) in &adj[u as usize] {
            d += weights[v as usize] as u64;
        }
        deg[u as usize] = d;
        heap.push((d, db.seq_len(u as usize) as u32, u32::MAX - u));
    }

    while let Some((d, _, inv_u)) = heap.pop() {
        let u = u32::MAX - inv_u;
        let u_idx = u as usize;
        if covered[u_idx] || d != deg[u_idx] {
            continue;
        }
        let mut newly_covered = Vec::new();
        covered[u_idx] = true;
        rep_of[u_idx] = u;
        rep_align[u_idx] = (0, 0);
        newly_covered.push(u);

        for &(v, diag, strand) in &adj[u_idx] {
            let v_idx = v as usize;
            if !covered[v_idx] {
                covered[v_idx] = true;
                rep_of[v_idx] = u;
                rep_align[v_idx] = (diag, strand);
                newly_covered.push(v);
            }
        }

        for v in newly_covered {
            let wv = weights[v as usize] as u64;
            for &p in &rev_adj[v as usize] {
                let p_idx = p as usize;
                if !covered[p_idx] && deg[p_idx] >= wv {
                    deg[p_idx] -= wv;
                    heap.push((deg[p_idx], db.seq_len(p_idx) as u32, u32::MAX - p));
                }
            }
        }
    }
}

/// Connected-component single-linkage clustering (MMseqs2 `--cluster-mode 1`).
fn cluster_connected(active_ids: &[u32], edges: &[VerifiedEdge], rep_of: &mut [u32]) {
    let n = rep_of.len();
    let mut parent: Vec<u32> = (0..n as u32).collect();

    fn find(parent: &mut [u32], mut x: u32) -> u32 {
        while parent[x as usize] != x {
            let p = parent[x as usize];
            parent[x as usize] = parent[p as usize];
            x = p;
        }
        x
    }

    for e in edges {
        let ra = find(&mut parent, e.center);
        let rb = find(&mut parent, e.member);
        if ra != rb {
            // Smaller seq_id is always the longer (and lex-first) representative.
            if ra < rb {
                parent[rb as usize] = ra;
            } else {
                parent[ra as usize] = rb;
            }
        }
    }

    for &u in active_ids {
        rep_of[u as usize] = find(&mut parent, u);
    }
}

/// Applies cascaded Pass-2 representative merges (`rep_map`) back to all `unique_ids`.
/// In `Greedy` and `SetCover` modes, every non-rep member of a merged cluster is directly
/// re-verified against the new representative using the O(1) composed diagonal.
fn apply_cascaded_merges(
    db: &SeqDb,
    unique_ids: &[u32],
    rep_of: &mut [u32],
    rep_align: &[(i32, u8)],
    rep_map: &[u32],
    rep_map_align: &[(i32, u8)],
    cfg: &LinclustConfig,
    threads: usize,
) {
    if cfg.cluster_mode == ClusterMode::Connected {
        for &u in unique_ids {
            let old_r = rep_of[u as usize];
            rep_of[u as usize] = rep_map[old_r as usize];
        }
        return;
    }

    let mut to_check: Vec<CandEdge> = Vec::new();
    let mut displaced_by_old_rep: HashMap<u32, Vec<u32>> = HashMap::new();

    for &u in unique_ids {
        let old_r = rep_of[u as usize];
        let new_r = rep_map[old_r as usize];
        if new_r == old_r {
            continue;
        }
        if u == old_r {
            rep_of[u as usize] = new_r;
        } else {
            let (d1, s1) = rep_map_align[old_r as usize];
            let (d2, s2) = rep_align[u as usize];
            let (strand_ru, diag_ru) = compose_diag(
                s1,
                d1,
                s2,
                d2,
                db.seq_len(old_r as usize),
                db.seq_len(u as usize),
            );
            to_check.push(CandEdge {
                center: new_r,
                member: u,
                diag: diag_ru,
                strand: strand_ru,
            });
            displaced_by_old_rep.entry(old_r).or_default().push(u);
        }
    }

    if to_check.is_empty() {
        return;
    }

    to_check.sort_unstable_by(|a, b| a.center.cmp(&b.center).then_with(|| a.member.cmp(&b.member)));
    to_check.dedup_by(|a, b| a.center == b.center && a.member == b.member);
    let verified = verify_candidates_parallel(db, &to_check, cfg, threads);
    let mut ok_set: HashMap<(u32, u32), bool> = HashMap::with_capacity(verified.len());
    for e in verified {
        ok_set.insert((e.center, e.member), true);
    }

    let mut old_reps: Vec<u32> = displaced_by_old_rep.keys().copied().collect();
    old_reps.sort_unstable();

    let mut fallback_checks: Vec<(u32, u32)> = Vec::new();
    let mut unverified_groups: Vec<(u32, Vec<u32>)> = Vec::new();

    for old_r in old_reps {
        let new_r = rep_map[old_r as usize];
        let mut members = displaced_by_old_rep.remove(&old_r).unwrap();
        members.sort_unstable();
        let mut failed = Vec::new();
        for m in members {
            if ok_set.contains_key(&(new_r, m)) {
                rep_of[m as usize] = new_r;
            } else {
                failed.push(m);
            }
        }
        if !failed.is_empty() {
            let sub_rep = failed[0];
            rep_of[sub_rep as usize] = sub_rep;
            for &m in &failed[1..] {
                fallback_checks.push((sub_rep, m));
            }
            unverified_groups.push((sub_rep, failed));
        }
    }

    if !fallback_checks.is_empty() {
        let fb_ok = verify_pairs_no_diag_parallel(db, &fallback_checks, cfg, threads);
        let mut fb_set: HashMap<(u32, u32), bool> = HashMap::with_capacity(fb_ok.len());
        for e in fb_ok {
            fb_set.insert((e.center, e.member), true);
        }
        for (sub_rep, failed) in unverified_groups {
            for &m in &failed[1..] {
                if fb_set.contains_key(&(sub_rep, m)) {
                    rep_of[m as usize] = sub_rep;
                } else {
                    rep_of[m as usize] = m;
                }
            }
        }
    }
}

fn verify_pairs_no_diag_parallel(
    db: &SeqDb,
    pairs: &[(u32, u32)],
    cfg: &LinclustConfig,
    threads: usize,
) -> Vec<VerifiedEdge> {
    if pairs.is_empty() {
        return Vec::new();
    }
    let n_threads = threads.max(1).min(pairs.len());
    let chunk_size = (pairs.len() + n_threads - 1) / n_threads;

    let per_thread: Vec<Vec<VerifiedEdge>> = thread::scope(|s| {
        let mut handles = Vec::with_capacity(n_threads);
        for chunk in pairs.chunks(chunk_size) {
            handles.push(s.spawn(move || {
                let mut ws = GotohWorkspace::new();
                let mut local = Vec::new();
                for &(t_id, q_id) in chunk {
                    let seq_t = db.enc_seq(t_id as usize);
                    let seq_q = db.enc_seq(q_id as usize);
                    if let Some(res) = verify_pair_no_diag(
                        &mut ws,
                        seq_t,
                        seq_q,
                        db.seq_type,
                        cfg.min_seq_id,
                        cfg.min_cov,
                        cfg.cov_mode,
                    ) {
                        local.push(VerifiedEdge {
                            center: t_id,
                            member: q_id,
                            diag: 0,
                            strand: 0,
                            seq_id: res.seq_id as f32,
                            score: res.score,
                        });
                    }
                }
                local
            }));
        }
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });

    let mut all = Vec::new();
    for mut v in per_thread {
        all.append(&mut v);
    }
    all.sort_unstable_by(|a, b| a.center.cmp(&b.center).then_with(|| a.member.cmp(&b.member)));
    all
}
