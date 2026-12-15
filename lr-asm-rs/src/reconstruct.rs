//! Pass 3: Base-space sequence reconstruction via banded pileup consensus,
//! FASTA emission (`circular=yes|no`), and GFA v1.0 graph generation.

use std::collections::HashMap;
use std::fs::{self, File};
use std::io::{self, BufWriter, Write};
use std::path::Path;

use crate::mdbg::{FxHashMap, Pass2Result, UnitigLink};
use crate::minimizer::ReadMin;
use crate::seq::{revcomp, SeqReader, BASE_TO_2BIT};

const MAX_OBS_PER_EDGE: usize = 15;
const MAX_CONSENSUS_LEN: usize = 3500;
const CTX_RADIUS: usize = 3;

/// Per-unitig-edge slot with local flanking minimizer context in canonical edge orientation.
#[derive(Clone, Debug)]
struct EdgeSlot {
    is_rev: bool,
    left_ctx: [u32; CTX_RADIUS],
    left_len: u8,
    right_ctx: [u32; CTX_RADIUS],
    right_len: u8,
}

impl EdgeSlot {
    #[inline]
    fn has_ctx(&self) -> bool {
        self.left_len > 0 || self.right_len > 0
    }

    #[inline]
    fn score_read(&self, r_left: &[u32], r_right: &[u32]) -> u8 {
        let mut hits = 0u8;
        for &m in &self.left_ctx[..self.left_len as usize] {
            if r_left.contains(&m) {
                hits += 1;
            }
        }
        for &m in &self.right_ctx[..self.right_len as usize] {
            if r_right.contains(&m) {
                hits += 1;
            }
        }
        hits
    }
}

/// Raw base-space observation of a unitig edge slot with its context match score.
#[derive(Clone, Debug)]
struct EdgeObs {
    seq: Vec<u8>,
    left_len: usize,
    right_len: usize,
    ctx_score: u8,
}

/// Consensus base-space sequence for a canonical minimizer-pair edge.
#[derive(Clone, Debug)]
struct EdgeConsensus {
    seq: Vec<u8>,
    left_len: usize,
    right_len: usize,
}

/// Assembled base-space contig ready for FASTA and GFA output.
#[derive(Clone, Debug)]
pub struct AssembledContig {
    pub name: String,
    pub orig_unitig_id: usize,
    pub seq: Vec<u8>,
    pub cov: f32,
    pub is_circular: bool,
    pub num_edges: usize,
}

/// Summary metrics of the final base-space assembly.
#[derive(Clone, Debug)]
pub struct Pass3Result {
    pub contigs: Vec<AssembledContig>,
    pub gfa_links: usize,
    pub total_bp: usize,
    pub n50: usize,
    pub max_contig: usize,
    pub circular_contigs: usize,
    pub needed_edges: usize,
    pub fallback_edges: usize,
}

#[inline]
fn canon_edge(a: u32, b: u32) -> ((u32, u32), bool) {
    let fwd = (a, b);
    let rev = (b ^ 1, a ^ 1);
    if fwd <= rev {
        (fwd, false)
    } else {
        (rev, true)
    }
}

/// Runs Pass 3 base-space reconstruction and writes `contigs.fasta` and
/// `assembly_graph.gfa` into `out_dir`.
#[allow(clippy::too_many_arguments)]
pub fn run_pass3<P: AsRef<Path>, Q: AsRef<Path>>(
    input_path: P,
    out_dir: Q,
    read_mins: &[Vec<ReadMin>],
    _solid_codes: &[u64],
    pass2: &Pass2Result,
    min_l: usize,
    min_contig: usize,
    threads: usize,
) -> io::Result<Pass3Result> {
    // 1. Register one context-bearing slot per unitig edge so unrelated genomes sharing a
    //    minimizer pair never pool observations into the same edge consensus.
    let mut slots: Vec<EdgeSlot> = Vec::new();
    let mut pair_to_slots: FxHashMap<(u32, u32), Vec<usize>> = Default::default();
    // Half-open range of slot indices in `slots` for each unitig in `pass2.unitigs`.
    let mut unitig_slot_ranges: Vec<(usize, usize)> = Vec::with_capacity(pass2.unitigs.len());

    for u in &pass2.unitigs {
        let m = u.seq.len();
        let start = slots.len();
        if m >= 2 {
            let n_edges = if u.is_circular { m } else { m - 1 };
            for idx in 0..n_edges {
                let a = u.seq[idx];
                let b = u.seq[(idx + 1) % m];
                let (key, is_rev) = canon_edge(a, b);

                let mut u_left = [0u32; CTX_RADIUS];
                let mut u_left_len = 0u8;
                let mut u_right = [0u32; CTX_RADIUS];
                let mut u_right_len = 0u8;

                for off in 1..=CTX_RADIUS {
                    if idx >= off {
                        u_left[u_left_len as usize] = u.seq[idx - off];
                        u_left_len += 1;
                    } else if u.is_circular && m > off + 1 {
                        u_left[u_left_len as usize] = u.seq[(idx + m - off) % m];
                        u_left_len += 1;
                    }
                    if idx + 1 + off < m {
                        u_right[u_right_len as usize] = u.seq[idx + 1 + off];
                        u_right_len += 1;
                    } else if u.is_circular && m > off + 1 {
                        u_right[u_right_len as usize] = u.seq[(idx + 1 + off) % m];
                        u_right_len += 1;
                    }
                }

                let (left_ctx, left_len, right_ctx, right_len) = if !is_rev {
                    (u_left, u_left_len, u_right, u_right_len)
                } else {
                    let mut lc = [0u32; CTX_RADIUS];
                    for k in 0..u_right_len as usize {
                        lc[k] = u_right[k] ^ 1;
                    }
                    let mut rc = [0u32; CTX_RADIUS];
                    for k in 0..u_left_len as usize {
                        rc[k] = u_left[k] ^ 1;
                    }
                    (lc, u_right_len, rc, u_left_len)
                };

                let sid = slots.len();
                slots.push(EdgeSlot {
                    is_rev,
                    left_ctx,
                    left_len,
                    right_ctx,
                    right_len,
                });
                pair_to_slots.entry(key).or_default().push(sid);
            }
        }
        unitig_slot_ranges.push((start, slots.len()));
    }

    let needed_edges = slots.len();
    let mut obs: Vec<Vec<EdgeObs>> = (0..needed_edges).map(|_| Vec::new()).collect();

    // 2. Re-stream input reads once to collect context-matched base-space spans per edge slot.
    if needed_edges > 0 {
        let mut reader = SeqReader::open(input_path)?;
        let mut seq_buf: Vec<u8> = Vec::with_capacity(16384);
        let mut read_idx = 0usize;
        let mut cand_scores: Vec<(usize, u8)> = Vec::new();
        while reader.next_seq(&mut seq_buf)? {
            if read_idx >= read_mins.len() {
                break;
            }
            let mins = &read_mins[read_idx];
            read_idx += 1;

            for i in 0..mins.len().saturating_sub(1) {
                let a = mins[i];
                let b = mins[i + 1];
                if a.synthetic || b.synthetic {
                    continue;
                }
                if a.pos >= b.pos || a.end >= b.end || (b.end as usize) > seq_buf.len() {
                    continue;
                }
                let (key, read_rev) = canon_edge(a.oriented, b.oriented);
                let Some(slot_ids) = pair_to_slots.get(&key) else {
                    continue;
                };

                // Gather read's flanking minimizers in canonical `key` orientation.
                let mut raw_left = [0u32; CTX_RADIUS];
                let mut raw_left_len = 0usize;
                for off in 1..=CTX_RADIUS {
                    if i >= off {
                        raw_left[raw_left_len] = mins[i - off].oriented;
                        raw_left_len += 1;
                    }
                }
                let mut raw_right = [0u32; CTX_RADIUS];
                let mut raw_right_len = 0usize;
                for off in 1..=CTX_RADIUS {
                    if i + 1 + off < mins.len() {
                        raw_right[raw_right_len] = mins[i + 1 + off].oriented;
                        raw_right_len += 1;
                    }
                }

                let mut r_left = [0u32; CTX_RADIUS];
                let mut r_right = [0u32; CTX_RADIUS];
                let (r_left_len, r_right_len) = if !read_rev {
                    r_left[..raw_left_len].copy_from_slice(&raw_left[..raw_left_len]);
                    r_right[..raw_right_len].copy_from_slice(&raw_right[..raw_right_len]);
                    (raw_left_len, raw_right_len)
                } else {
                    for k in 0..raw_right_len {
                        r_left[k] = raw_right[k] ^ 1;
                    }
                    for k in 0..raw_left_len {
                        r_right[k] = raw_left[k] ^ 1;
                    }
                    (raw_right_len, raw_left_len)
                };
                let read_has_ctx = r_left_len > 0 || r_right_len > 0;

                cand_scores.clear();
                let mut best_score = 0u8;
                for &sid in slot_ids {
                    let sc = slots[sid].score_read(&r_left[..r_left_len], &r_right[..r_right_len]);
                    if sc > best_score {
                        best_score = sc;
                    }
                    cand_scores.push((sid, sc));
                }

                let raw = &seq_buf[a.pos as usize..b.end as usize];
                let left_len = (a.end - a.pos) as usize;
                let right_len = (b.end - b.pos) as usize;
                let mut oriented_obs: Option<EdgeObs> = None;

                for &(sid, sc) in &cand_scores {
                    let slot = &slots[sid];
                    let accept = if slot.has_ctx() && read_has_ctx {
                        sc >= 1 && sc == best_score
                    } else {
                        best_score == 0
                    };
                    if !accept {
                        continue;
                    }

                    let bucket = &mut obs[sid];
                    let replace_pos = if bucket.len() < MAX_OBS_PER_EDGE {
                        None
                    } else {
                        // Replace a lower-context observation if this read has strictly stronger context.
                        bucket
                            .iter()
                            .enumerate()
                            .min_by_key(|(_, o)| o.ctx_score)
                            .and_then(|(pos, o)| if sc > o.ctx_score { Some(pos) } else { None })
                    };
                    if bucket.len() >= MAX_OBS_PER_EDGE && replace_pos.is_none() {
                        continue;
                    }

                    let template = oriented_obs.get_or_insert_with(|| {
                        if read_rev {
                            EdgeObs {
                                seq: revcomp(raw),
                                left_len: right_len,
                                right_len: left_len,
                                ctx_score: sc,
                            }
                        } else {
                            EdgeObs {
                                seq: raw.to_vec(),
                                left_len,
                                right_len,
                                ctx_score: sc,
                            }
                        }
                    });
                    let mut entry = template.clone();
                    entry.ctx_score = sc;
                    if let Some(pos) = replace_pos {
                        bucket[pos] = entry;
                    } else {
                        bucket.push(entry);
                    }
                }
            }
        }
    }

    // 3. Compute base-space consensus for every observed edge slot in parallel.
    let fallback_edges = obs.iter().filter(|v| v.is_empty()).count();
    if fallback_edges > 0 {
        eprintln!(
            "[lr-asm-rs] warning: {} unitig edge(s) lacked context-matched base-space read observations; breaking affected contig(s) at unobserved edge(s)",
            fallback_edges
        );
    }
    let consensuses = compute_all_consensuses(&obs, min_l, threads);

    // 4. Stitch every final unitig into base-space contig(s), breaking at any unobserved edge.
    let mut raw_contigs: Vec<AssembledContig> = Vec::new();
    let mut intact_unitig: Vec<bool> = vec![false; pass2.unitigs.len()];
    for (uid, u) in pass2.unitigs.iter().enumerate() {
        let (s_start, s_end) = unitig_slot_ranges[uid];
        if s_start == s_end {
            continue;
        }
        let u_slots = &slots[s_start..s_end];
        let u_cons = &consensuses[s_start..s_end];
        let all_observed = u_cons.iter().all(|c| !c.seq.is_empty());
        if all_observed {
            intact_unitig[uid] = true;
            let seq = stitch_edge_run(u_slots, u_cons, u.is_circular);
            if seq.len() >= min_contig {
                raw_contigs.push(AssembledContig {
                    name: String::new(),
                    orig_unitig_id: uid,
                    seq,
                    cov: u.cov,
                    is_circular: u.is_circular,
                    num_edges: u.num_edges,
                });
            }
        } else {
            // Break the unitig at every unobserved edge into linear contiguous observed segments.
            let n_edges = u_slots.len();
            let ordered_indices: Vec<usize> = if u.is_circular {
                let break_at = u_cons.iter().position(|c| c.seq.is_empty()).unwrap();
                (1..n_edges).map(|step| (break_at + step) % n_edges).collect()
            } else {
                (0..n_edges).collect()
            };
            let mut run_slots: Vec<EdgeSlot> = Vec::new();
            let mut run_cons: Vec<EdgeConsensus> = Vec::new();
            for eidx in ordered_indices {
                if u_cons[eidx].seq.is_empty() {
                    if !run_slots.is_empty() {
                        let seq = stitch_edge_run(&run_slots, &run_cons, false);
                        if seq.len() >= min_contig {
                            raw_contigs.push(AssembledContig {
                                name: String::new(),
                                orig_unitig_id: uid,
                                seq,
                                cov: u.cov,
                                is_circular: false,
                                num_edges: run_slots.len(),
                            });
                        }
                        run_slots.clear();
                        run_cons.clear();
                    }
                } else {
                    run_slots.push(u_slots[eidx].clone());
                    run_cons.push(u_cons[eidx].clone());
                }
            }
            if !run_slots.is_empty() {
                let seq = stitch_edge_run(&run_slots, &run_cons, false);
                if seq.len() >= min_contig {
                    raw_contigs.push(AssembledContig {
                        name: String::new(),
                        orig_unitig_id: uid,
                        seq,
                        cov: u.cov,
                        is_circular: false,
                        num_edges: run_slots.len(),
                    });
                }
            }
        }
    }

    // Sort longest first, circular first on ties, coverage descending, then sequence lexicographically.
    raw_contigs.sort_unstable_by(|a, b| {
        b.seq
            .len()
            .cmp(&a.seq.len())
            .then_with(|| b.is_circular.cmp(&a.is_circular))
            .then_with(|| b.cov.total_cmp(&a.cov))
            .then_with(|| a.seq.cmp(&b.seq))
    });

    let mut orig_to_emitted: FxHashMap<usize, usize> = Default::default();
    for (idx, c) in raw_contigs.iter_mut().enumerate() {
        c.name = format!("ctg{}", idx + 1);
        if intact_unitig[c.orig_unitig_id] {
            orig_to_emitted.insert(c.orig_unitig_id, idx);
        }
    }

    // 5. Write `contigs.fasta` and `assembly_graph.gfa` (GFA v1.0).
    let out_path = out_dir.as_ref();
    fs::create_dir_all(out_path)?;
    write_contigs_fasta(&out_path.join("contigs.fasta"), &raw_contigs)?;
    let gfa_links = write_assembly_gfa(
        &out_path.join("assembly_graph.gfa"),
        &raw_contigs,
        &orig_to_emitted,
        &pass2.links,
        &unitig_slot_ranges,
        &slots,
        &consensuses,
    )?;

    // 6. Compute assembly summary metrics.
    let total_bp: usize = raw_contigs.iter().map(|c| c.seq.len()).sum();
    let max_contig = raw_contigs.first().map(|c| c.seq.len()).unwrap_or(0);
    let circular_contigs = raw_contigs.iter().filter(|c| c.is_circular).count();
    let n50 = compute_n50(&raw_contigs, total_bp);

    Ok(Pass3Result {
        contigs: raw_contigs,
        gfa_links,
        total_bp,
        n50,
        max_contig,
        circular_contigs,
        needed_edges,
        fallback_edges,
    })
}

fn compute_n50(contigs: &[AssembledContig], total_bp: usize) -> usize {
    if total_bp == 0 {
        return 0;
    }
    let half = (total_bp + 1) / 2;
    let mut acc = 0usize;
    for c in contigs {
        acc += c.seq.len();
        if acc >= half {
            return c.seq.len();
        }
    }
    0
}

fn compute_all_consensuses(
    obs: &[Vec<EdgeObs>],
    min_l: usize,
    threads: usize,
) -> Vec<EdgeConsensus> {
    let n = obs.len();
    let threads = threads.max(1);

    if threads <= 1 || n < 64 {
        return (0..n)
            .map(|i| compute_edge_consensus(&obs[i], min_l))
            .collect();
    }

    let chunk_size = (n + threads - 1) / threads;
    let mut parts: Vec<Vec<EdgeConsensus>> = Vec::with_capacity(threads);
    std::thread::scope(|s| {
        let mut handles = Vec::new();
        for start in (0..n).step_by(chunk_size) {
            let end = (start + chunk_size).min(n);
            handles.push(s.spawn(move || {
                let mut local = Vec::with_capacity(end - start);
                for i in start..end {
                    local.push(compute_edge_consensus(&obs[i], min_l));
                }
                local
            }));
        }
        for h in handles {
            parts.push(h.join().expect("consensus worker panicked"));
        }
    });

    let mut out = Vec::with_capacity(n);
    for p in parts {
        out.extend(p);
    }
    out
}

fn compute_edge_consensus(obs: &[EdgeObs], min_l: usize) -> EdgeConsensus {
    if obs.is_empty() {
        return EdgeConsensus {
            seq: Vec::new(),
            left_len: 0,
            right_len: 0,
        };
    }
    if obs.len() == 1 {
        let o = &obs[0];
        return EdgeConsensus {
            seq: o.seq.clone(),
            left_len: o.left_len.min(o.seq.len().saturating_sub(1)),
            right_len: o.right_len.min(o.seq.len().saturating_sub(1)),
        };
    }

    // Median-length outlier filtering.
    let mut lens: Vec<usize> = obs.iter().map(|o| o.seq.len()).collect();
    lens.sort_unstable();
    let med_len = lens[lens.len() / 2];
    let tol = (med_len / 4).max(30);

    let filtered: Vec<&EdgeObs> = obs
        .iter()
        .filter(|o| o.seq.len().abs_diff(med_len) <= tol)
        .collect();
    let pool: Vec<&EdgeObs> = if filtered.is_empty() {
        obs.iter().collect()
    } else {
        filtered
    };

    // Fast path for very few observations or exceptionally long spans.
    if pool.len() <= 2 || med_len > MAX_CONSENSUS_LEN {
        let best = pool
            .iter()
            .min_by_key(|o| o.seq.len().abs_diff(med_len))
            .unwrap();
        return EdgeConsensus {
            seq: best.seq.clone(),
            left_len: best.left_len.min(best.seq.len().saturating_sub(1)),
            right_len: best.right_len.min(best.seq.len().saturating_sub(1)),
        };
    }

    // Choose backbone: among sequences near median length, pick highest 7-mer agreement.
    let backbone_idx = choose_backbone(&pool, med_len);
    let backbone = &pool[backbone_idx].seq;
    let m = backbone.len();

    // Pileup accumulators: votes[pos] = [A, C, G, T, DEL]
    let mut votes: Vec<[u16; 5]> = vec![[0u16; 5]; m];
    let mut ins_slots: Vec<Vec<Vec<u8>>> = (0..=m).map(|_| Vec::new()).collect();

    for (pos, &b) in backbone.iter().enumerate() {
        let code = BASE_TO_2BIT[b as usize];
        if code < 4 {
            votes[pos][code as usize] += 1;
        }
    }

    for (idx, item) in pool.iter().enumerate() {
        if idx == backbone_idx {
            continue;
        }
        banded_nw_accumulate(backbone, &item.seq, &mut votes, &mut ins_slots);
    }

    let n_obs = pool.len();
    let maj = n_obs / 2;
    let mut cons: Vec<u8> = Vec::with_capacity(m + 8);
    const BASE_LUT: [u8; 4] = [b'A', b'C', b'G', b'T'];

    for pos in 0..=m {
        if ins_slots[pos].len() > maj {
            if let Some(best_ins) = majority_insertion(&ins_slots[pos]) {
                cons.extend_from_slice(best_ins);
            }
        }
        if pos < m {
            let v = votes[pos];
            if (v[4] as usize) > maj {
                continue;
            }
            let bb_code = BASE_TO_2BIT[backbone[pos] as usize].min(3) as usize;
            let mut best_b = bb_code;
            let mut best_c = v[bb_code];
            for b in 0..4 {
                if v[b] > best_c {
                    best_c = v[b];
                    best_b = b;
                }
            }
            cons.push(BASE_LUT[best_b]);
        }
    }

    if cons.len() < 2 {
        let fb = pool[backbone_idx];
        return EdgeConsensus {
            seq: fb.seq.clone(),
            left_len: fb.left_len.min(fb.seq.len().saturating_sub(1)),
            right_len: fb.right_len.min(fb.seq.len().saturating_sub(1)),
        };
    }

    // Recompute HPC l-mer boundary lengths on the polished consensus sequence.
    let mut left_lens: Vec<usize> = pool.iter().map(|o| o.left_len).collect();
    let mut right_lens: Vec<usize> = pool.iter().map(|o| o.right_len).collect();
    left_lens.sort_unstable();
    right_lens.sort_unstable();
    let med_left = left_lens[left_lens.len() / 2];
    let med_right = right_lens[right_lens.len() / 2];

    let left_len = prefix_hpc_runs_len(&cons, min_l)
        .filter(|&x| x < cons.len())
        .unwrap_or_else(|| med_left.min(cons.len() - 1));
    let right_len = suffix_hpc_runs_len(&cons, min_l)
        .filter(|&x| x < cons.len())
        .unwrap_or_else(|| med_right.min(cons.len() - 1));

    EdgeConsensus {
        seq: cons,
        left_len,
        right_len,
    }
}

/// Returns byte length of the first `runs` homopolymer runs in `seq`.
fn prefix_hpc_runs_len(seq: &[u8], runs: usize) -> Option<usize> {
    if runs == 0 || seq.is_empty() {
        return Some(0);
    }
    let mut count = 0usize;
    let mut i = 0usize;
    while i < seq.len() {
        let b = seq[i];
        i += 1;
        while i < seq.len() && seq[i] == b {
            i += 1;
        }
        count += 1;
        if count == runs {
            return Some(i);
        }
    }
    None
}

/// Returns byte length of the last `runs` homopolymer runs in `seq`.
fn suffix_hpc_runs_len(seq: &[u8], runs: usize) -> Option<usize> {
    if runs == 0 || seq.is_empty() {
        return Some(0);
    }
    let mut count = 0usize;
    let mut i = seq.len();
    while i > 0 {
        let b = seq[i - 1];
        i -= 1;
        while i > 0 && seq[i - 1] == b {
            i -= 1;
        }
        count += 1;
        if count == runs {
            return Some(seq.len() - i);
        }
    }
    None
}

fn choose_backbone(pool: &[&EdgeObs], med_len: usize) -> usize {
    // Compare candidates using shared 7-mer counts weighted against length deviation.
    let k7_sets: Vec<Vec<u32>> = pool
        .iter()
        .map(|o| {
            let mut ks = Vec::new();
            if o.seq.len() >= 7 {
                let mut code: u32 = 0;
                let mut valid = 0usize;
                for &b in &o.seq {
                    let c = BASE_TO_2BIT[b as usize];
                    if c >= 4 {
                        valid = 0;
                        code = 0;
                    } else {
                        code = ((code << 2) | (c as u32)) & 0x3FFF;
                        valid += 1;
                        if valid >= 7 {
                            ks.push(code);
                        }
                    }
                }
                ks.sort_unstable();
                ks.dedup();
            }
            ks
        })
        .collect();

    let mut best_idx = 0usize;
    let mut best_score: i64 = i64::MIN;
    for i in 0..pool.len() {
        let mut shared: i64 = 0;
        for j in 0..pool.len() {
            if i == j {
                continue;
            }
            shared += sorted_intersection_len(&k7_sets[i], &k7_sets[j]) as i64;
        }
        let len_pen = (pool[i].seq.len().abs_diff(med_len) as i64) * 4;
        let score = shared - len_pen;
        if score > best_score {
            best_score = score;
            best_idx = i;
        }
    }
    best_idx
}

#[inline]
fn sorted_intersection_len(a: &[u32], b: &[u32]) -> usize {
    let mut i = 0;
    let mut j = 0;
    let mut c = 0;
    while i < a.len() && j < b.len() {
        if a[i] == b[j] {
            c += 1;
            i += 1;
            j += 1;
        } else if a[i] < b[j] {
            i += 1;
        } else {
            j += 1;
        }
    }
    c
}

fn majority_insertion<'a>(list: &'a [Vec<u8>]) -> Option<&'a [u8]> {
    let mut counts: HashMap<&[u8], usize> = HashMap::new();
    for s in list {
        *counts.entry(s.as_slice()).or_insert(0) += 1;
    }
    counts
        .into_iter()
        .max_by(|a, b| a.1.cmp(&b.1).then_with(|| a.0.len().cmp(&b.0.len())).then_with(|| b.0.cmp(a.0)))
        .map(|(s, _)| s)
}

/// Banded global Needleman-Wunsch alignment of `query` against `backbone`,
/// accumulating substitution/deletion votes and insertion strings.
fn banded_nw_accumulate(
    backbone: &[u8],
    query: &[u8],
    votes: &mut [[u16; 5]],
    ins_slots: &mut [Vec<Vec<u8>>],
) {
    let m = backbone.len();
    let n = query.len();
    let diff = m.abs_diff(n);
    let band = (diff + 16).min(72);
    if diff > band {
        return;
    }

    const MATCH: i32 = 2;
    const MISMATCH: i32 = -2;
    const GAP: i32 = -3;
    const NEG_INF: i32 = -1_000_000_000;

    let stride = 2 * band + 1;
    let mut dp = vec![NEG_INF; (m + 1) * stride];
    // Trace bits: 0 = diag, 1 = up (deletion in query), 2 = left (insertion in query)
    let mut tb = vec![0u8; (m + 1) * stride];

    #[inline]
    fn col_to_idx(i: usize, j: usize, band: usize) -> Option<usize> {
        let j_min = i.saturating_sub(band);
        let off = j.checked_sub(j_min)?;
        if off < 2 * band + 1 {
            Some(off)
        } else {
            None
        }
    }

    // Initialize row 0.
    for j in 0..=band.min(n) {
        dp[j] = (j as i32) * GAP;
        tb[j] = 2;
    }
    dp[0] = 0;

    for i in 1..=m {
        let j_min = i.saturating_sub(band);
        let j_max = (i + band).min(n);
        let row_off = i * stride;
        let prev_off = (i - 1) * stride;
        let bi = backbone[i - 1];

        for j in j_min..=j_max {
            let off = j - j_min;
            let mut best = NEG_INF;
            let mut dir = 0u8;

            // Diagonal (i-1, j-1)
            if j > 0 {
                if let Some(poff) = col_to_idx(i - 1, j - 1, band) {
                    let prev = dp[prev_off + poff];
                    if prev > NEG_INF / 2 {
                        let score = prev + if bi == query[j - 1] { MATCH } else { MISMATCH };
                        if score > best {
                            best = score;
                            dir = 0;
                        }
                    }
                }
            }
            // Up (i-1, j): deletion in query
            if let Some(poff) = col_to_idx(i - 1, j, band) {
                let prev = dp[prev_off + poff];
                if prev > NEG_INF / 2 {
                    let score = prev + GAP;
                    if score > best {
                        best = score;
                        dir = 1;
                    }
                }
            }
            // Left (i, j-1): insertion in query
            if j > j_min {
                let prev = dp[row_off + (off - 1)];
                if prev > NEG_INF / 2 {
                    let score = prev + GAP;
                    if score > best {
                        best = score;
                        dir = 2;
                    }
                }
            }

            dp[row_off + off] = best;
            tb[row_off + off] = dir;
        }
    }

    // Backtrack from (m, n) to (0, 0).
    let mut i = m;
    let mut j = n;
    let mut cur_ins: Vec<u8> = Vec::new();

    while i > 0 || j > 0 {
        let Some(off) = col_to_idx(i, j, band) else {
            return;
        };
        let dir = if i == 0 {
            2
        } else if j == 0 {
            1
        } else {
            tb[i * stride + off]
        };

        match dir {
            0 => {
                if !cur_ins.is_empty() {
                    cur_ins.reverse();
                    ins_slots[i].push(std::mem::take(&mut cur_ins));
                }
                i -= 1;
                j -= 1;
                let code = BASE_TO_2BIT[query[j] as usize];
                if code < 4 {
                    votes[i][code as usize] += 1;
                }
            }
            1 => {
                if !cur_ins.is_empty() {
                    cur_ins.reverse();
                    ins_slots[i].push(std::mem::take(&mut cur_ins));
                }
                i -= 1;
                votes[i][4] += 1;
            }
            _ => {
                j -= 1;
                cur_ins.push(query[j]);
            }
        }
    }
    if !cur_ins.is_empty() {
        cur_ins.reverse();
        ins_slots[0].push(cur_ins);
    }
}

/// Stitches a contiguous run of observed edge slots into its base-space DNA sequence.
fn stitch_edge_run(
    u_slots: &[EdgeSlot],
    u_cons: &[EdgeConsensus],
    is_circular: bool,
) -> Vec<u8> {
    let n_edges = u_slots.len();
    let mut out: Vec<u8> = Vec::with_capacity(n_edges * 280);

    for idx in 0..n_edges {
        let is_rev = u_slots[idx].is_rev;
        let ec = &u_cons[idx];

        let (oriented_seq, right_len) = if is_rev {
            (revcomp(&ec.seq), ec.left_len)
        } else {
            (ec.seq.clone(), ec.right_len)
        };

        let step = oriented_seq.len().saturating_sub(right_len);
        out.extend_from_slice(&oriented_seq[..step]);

        if !is_circular && idx + 1 == n_edges {
            out.extend_from_slice(&oriented_seq[step..]);
        }
    }
    out
}

fn write_contigs_fasta(path: &Path, contigs: &[AssembledContig]) -> io::Result<()> {
    let mut w = BufWriter::with_capacity(256 * 1024, File::create(path)?);
    for c in contigs {
        let circ_str = if c.is_circular { "yes" } else { "no" };
        writeln!(
            w,
            ">{} length={} circular={} coverage={:.1}",
            c.name,
            c.seq.len(),
            circ_str,
            c.cov
        )?;
        for chunk in c.seq.chunks(80) {
            w.write_all(chunk)?;
            w.write_all(b"\n")?;
        }
    }
    w.flush()
}

fn write_assembly_gfa(
    path: &Path,
    contigs: &[AssembledContig],
    orig_to_emitted: &FxHashMap<usize, usize>,
    links: &[UnitigLink],
    unitig_slot_ranges: &[(usize, usize)],
    slots: &[EdgeSlot],
    consensuses: &[EdgeConsensus],
) -> io::Result<usize> {
    let mut w = BufWriter::with_capacity(256 * 1024, File::create(path)?);
    writeln!(w, "H\tVN:Z:1.0")?;

    for c in contigs {
        let kc = ((c.seq.len() as f64) * (c.cov as f64)).round() as u64;
        write!(w, "S\t{}\t", c.name)?;
        w.write_all(&c.seq)?;
        writeln!(w, "\tLN:i:{}\tKC:i:{}\tdp:f:{:.2}", c.seq.len(), kc, c.cov)?;
    }

    let mut emitted_links = 0usize;
    for l in links {
        let Some(&c1_idx) = orig_to_emitted.get(&l.from_id) else {
            continue;
        };
        let Some(&c2_idx) = orig_to_emitted.get(&l.to_id) else {
            continue;
        };
        let c1 = &contigs[c1_idx];
        let c2 = &contigs[c2_idx];
        let d1 = if l.from_fwd { '+' } else { '-' };
        let d2 = if l.to_fwd { '+' } else { '-' };

        let (s_start, s_end) = unitig_slot_ranges[l.from_id];
        let ovl_bp = if l.overlap_mins == 0 {
            0
        } else {
            verify_junction_overlap(
                c1,
                l.from_fwd,
                c2,
                l.to_fwd,
                l.overlap_mins,
                &slots[s_start..s_end],
                &consensuses[s_start..s_end],
            )
        };

        writeln!(w, "L\t{}\t{}\t{}\t{}\t{}M", c1.name, d1, c2.name, d2, ovl_bp)?;
        emitted_links += 1;
    }

    w.flush()?;
    Ok(emitted_links)
}

#[allow(clippy::too_many_arguments)]
fn verify_junction_overlap(
    c1: &AssembledContig,
    from_fwd: bool,
    c2: &AssembledContig,
    to_fwd: bool,
    overlap_mins: usize,
    from_slots: &[EdgeSlot],
    from_cons: &[EdgeConsensus],
) -> usize {
    let ovl_edges = overlap_mins.saturating_sub(1);
    if ovl_edges == 0 || from_slots.len() < ovl_edges {
        return 0;
    }
    // Expected base-space span of the shared `(k'-1)`-min-mer junction.
    let mut expected_bp = 0usize;
    if from_fwd {
        let start = from_slots.len() - ovl_edges;
        for (i, idx) in (start..from_slots.len()).enumerate() {
            let ec = &from_cons[idx];
            let rlen = if from_slots[idx].is_rev { ec.left_len } else { ec.right_len };
            expected_bp += ec.seq.len().saturating_sub(rlen);
            if i + 1 == ovl_edges {
                expected_bp += rlen;
            }
        }
    } else {
        for (i, idx) in (0..ovl_edges).rev().enumerate() {
            let ec = &from_cons[idx];
            let rlen = if from_slots[idx].is_rev { ec.right_len } else { ec.left_len };
            expected_bp += ec.seq.len().saturating_sub(rlen);
            if i + 1 == ovl_edges {
                expected_bp += rlen;
            }
        }
    }

    let s1 = if from_fwd {
        c1.seq.as_slice()
    } else {
        // Compute oriented copy only when needed.
        return verify_oriented_overlap(&revcomp(&c1.seq), c2, to_fwd, expected_bp);
    };
    verify_oriented_overlap(s1, c2, to_fwd, expected_bp)
}

fn verify_oriented_overlap(
    s1: &[u8],
    c2: &AssembledContig,
    to_fwd: bool,
    expected_bp: usize,
) -> usize {
    let s2_owned;
    let s2: &[u8] = if to_fwd {
        c2.seq.as_slice()
    } else {
        s2_owned = revcomp(&c2.seq);
        s2_owned.as_slice()
    };

    let max_ovl = s1.len().min(s2.len()).saturating_sub(1);
    if max_ovl == 0 || expected_bp == 0 {
        return 0;
    }

    // Check exact suffix-prefix match around expected_bp (accounts for boundary HP length).
    let lo = expected_bp.saturating_sub(16).max(1);
    let hi = (expected_bp + 16).min(max_ovl);
    for ovl in (lo..=hi).rev() {
        if s1[s1.len() - ovl..] == s2[..ovl] {
            return ovl;
        }
    }
    // Check shorter interior match without the final minimizer's homopolymer tail.
    let lo2 = expected_bp.saturating_sub(64).max(1);
    for ovl in (lo2..lo).rev() {
        if s1[s1.len() - ovl..] == s2[..ovl] {
            return ovl;
        }
    }
    0
}
