//! Pass 1: Homopolymer-compressed (HPC) universal minimizer extraction,
//! solid-minimizer filtering, and distance-checked multi-hop drop-healing.

use std::collections::HashMap;
use std::io;
use std::path::Path;

use crate::seq::{SeqReader, BASE_TO_2BIT};

/// Raw minimizer hit extracted from a single read before dense ID compaction.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct RawMinOcc {
    pub canon_code: u64,
    pub hash: u64,
    pub pos: u32,
    pub end: u32,
    pub strand: bool,
}

/// Compact oriented minimizer occurrence stored per read.
///
/// `oriented = (dense_id << 1) | (if strand { 0 } else { 1 })`, so `oriented ^ 1`
/// flips strand orientation.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ReadMin {
    pub oriented: u32,
    pub pos: u32,
    pub end: u32,
    pub synthetic: bool,
}

/// Summary of Pass 1 extraction across the input reads.
#[derive(Clone, Debug)]
pub struct Pass1Result {
    pub read_mins: Vec<Vec<ReadMin>>,
    pub solid_codes: Vec<u64>,
    pub num_reads: usize,
    pub total_bp: u64,
    pub raw_min_occurrences: u64,
    pub solid_min_occurrences: u64,
    pub healed_insertions: u64,
}

/// Bijective 64-bit SplitMix64 mixing function for universal minimizer hashing.
#[inline]
pub fn splitmix64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9e3779b97f4a7c15);
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d049bb133111eb);
    x ^ (x >> 31)
}

/// Converts a minimizer density `d in (0, 1]` into the `u64` hash threshold.
#[inline]
pub fn density_threshold(density: f64) -> u64 {
    if density >= 1.0 {
        u64::MAX
    } else if density <= 0.0 {
        0
    } else {
        (density * (u64::MAX as f64)) as u64
    }
}

/// Extracts canonical homopolymer-compressed (HPC) universal `l`-mer minimizers
/// from a DNA sequence.
///
/// Consecutive identical bases collapse to one HPC base so homopolymer-length
/// indels preserve the HPC `l`-mer sequence. Palindromic `l`-mers (possible only
/// for even `l`) are skipped so every emitted minimizer has a unique strand.
pub fn extract_hpc_minimizers(
    seq: &[u8],
    l: usize,
    threshold: u64,
    out: &mut Vec<RawMinOcc>,
) {
    out.clear();
    if l == 0 || l > 31 || seq.len() < l {
        return;
    }

    let mask: u64 = if l == 32 { u64::MAX } else { (1u64 << (2 * l)) - 1 };
    let rc_shift: u32 = (2 * (l - 1)) as u32;

    // Collect HPC runs in contiguous A/C/G/T segments separated by invalid bases.
    let mut hpc_bases: Vec<u8> = Vec::with_capacity((seq.len() * 3) / 4 + 16);
    let mut hpc_start: Vec<u32> = Vec::with_capacity((seq.len() * 3) / 4 + 16);
    let mut hpc_end: Vec<u32> = Vec::with_capacity((seq.len() * 3) / 4 + 16);

    let mut i = 0usize;
    let n = seq.len();
    while i < n {
        let code = BASE_TO_2BIT[seq[i] as usize];
        if code >= 4 {
            emit_segment_minimizers(&hpc_bases, &hpc_start, &hpc_end, l, mask, rc_shift, threshold, out);
            hpc_bases.clear();
            hpc_start.clear();
            hpc_end.clear();
            i += 1;
            continue;
        }
        let start = i;
        i += 1;
        while i < n && BASE_TO_2BIT[seq[i] as usize] == code {
            i += 1;
        }
        hpc_bases.push(code);
        hpc_start.push(start as u32);
        hpc_end.push(i as u32);
    }
    emit_segment_minimizers(&hpc_bases, &hpc_start, &hpc_end, l, mask, rc_shift, threshold, out);
}

#[inline]
#[allow(clippy::too_many_arguments)]
fn emit_segment_minimizers(
    hpc_bases: &[u8],
    hpc_start: &[u32],
    hpc_end: &[u32],
    l: usize,
    mask: u64,
    rc_shift: u32,
    threshold: u64,
    out: &mut Vec<RawMinOcc>,
) {
    if hpc_bases.len() < l {
        return;
    }
    let mut fwd: u64 = 0;
    let mut rc: u64 = 0;
    for (idx, &b) in hpc_bases.iter().enumerate() {
        let b64 = b as u64;
        fwd = ((fwd << 2) | b64) & mask;
        rc = (rc >> 2) | ((3u64 - b64) << rc_shift);
        if idx + 1 >= l {
            if fwd == rc {
                continue;
            }
            let strand = fwd < rc;
            let canon = if strand { fwd } else { rc };
            let h = splitmix64(canon);
            if h < threshold {
                let first = idx + 1 - l;
                out.push(RawMinOcc {
                    canon_code: canon,
                    hash: h,
                    pos: hpc_start[first],
                    end: hpc_end[idx],
                    strand,
                });
            }
        }
    }
}

/// Runs Pass 1 (parallel HPC minimizer extraction, solid filtering, and
/// distance-checked multi-hop drop-healing) over an input FASTA/FASTQ file.
pub fn run_pass1<P: AsRef<Path>>(
    input_path: P,
    min_l: usize,
    density: f64,
    min_abund: u32,
    threads: usize,
    enable_healing: bool,
) -> io::Result<Pass1Result> {
    let threshold = density_threshold(density);
    let threads = threads.max(1);

    let mut reader = SeqReader::open(input_path)?;
    let mut raw_reads: Vec<Vec<RawMinOcc>> = Vec::new();
    let mut num_reads: usize = 0;
    let mut total_bp: u64 = 0;
    let mut raw_min_occurrences: u64 = 0;

    const BATCH_SIZE: usize = 512;
    let mut seq_batch: Vec<Vec<u8>> = Vec::with_capacity(BATCH_SIZE);
    let mut seq_buf: Vec<u8> = Vec::with_capacity(16384);

    loop {
        seq_batch.clear();
        while seq_batch.len() < BATCH_SIZE {
            if !reader.next_seq(&mut seq_buf)? {
                break;
            }
            num_reads += 1;
            total_bp += seq_buf.len() as u64;
            seq_batch.push(seq_buf.clone());
        }
        if seq_batch.is_empty() {
            break;
        }

        let batch_mins = extract_batch_parallel(&seq_batch, min_l, threshold, threads);
        for v in batch_mins {
            raw_min_occurrences += v.len() as u64;
            raw_reads.push(v);
        }
    }

    // Pass 1a: Count canonical minimizers and retain only solid minimizers (`count >= min_abund`).
    let mut counts: HashMap<u64, u32> = HashMap::with_capacity(raw_reads.len().saturating_mul(4));
    for mins in &raw_reads {
        for m in mins {
            let entry = counts.entry(m.canon_code).or_insert(0);
            *entry = entry.saturating_add(1);
        }
    }

    let min_keep = min_abund.max(1);
    let mut solid_codes: Vec<u64> = counts
        .into_iter()
        .filter_map(|(code, cnt)| if cnt >= min_keep { Some(code) } else { None })
        .collect();
    // Deterministic dense ID assignment across thread counts.
    solid_codes.sort_unstable();

    let mut code_to_id: HashMap<u64, u32> = HashMap::with_capacity(solid_codes.len());
    for (idx, &code) in solid_codes.iter().enumerate() {
        code_to_id.insert(code, idx as u32);
    }

    let mut solid_min_occurrences: u64 = 0;
    let mut read_mins: Vec<Vec<ReadMin>> = Vec::with_capacity(raw_reads.len());
    for mins in raw_reads {
        let mut out = Vec::with_capacity(mins.len());
        for m in mins {
            if let Some(&id) = code_to_id.get(&m.canon_code) {
                let oriented = (id << 1) | if m.strand { 0 } else { 1 };
                out.push(ReadMin {
                    oriented,
                    pos: m.pos,
                    end: m.end,
                    synthetic: false,
                });
            }
        }
        solid_min_occurrences += out.len() as u64;
        read_mins.push(out);
    }

    // Pass 1b: Distance-checked multi-hop minimizer drop-healing (2 rounds).
    let healed_insertions = if enable_healing && !solid_codes.is_empty() && min_abund >= 2 {
        let r1 = heal_dropped_minimizers(
            &mut read_mins,
            solid_codes.len(),
            density,
            min_abund,
            threads,
        );
        let r2 = if r1 > 0 {
            heal_dropped_minimizers(
                &mut read_mins,
                solid_codes.len(),
                density,
                min_abund,
                threads,
            )
        } else {
            0
        };
        r1 + r2
    } else {
        0
    };

    Ok(Pass1Result {
        read_mins,
        solid_codes,
        num_reads,
        total_bp,
        raw_min_occurrences,
        solid_min_occurrences,
        healed_insertions,
    })
}

fn extract_batch_parallel(
    batch: &[Vec<u8>],
    min_l: usize,
    threshold: u64,
    threads: usize,
) -> Vec<Vec<RawMinOcc>> {
    if threads <= 1 || batch.len() < 16 {
        let mut res = Vec::with_capacity(batch.len());
        for seq in batch {
            let mut v = Vec::new();
            extract_hpc_minimizers(seq, min_l, threshold, &mut v);
            res.push(v);
        }
        return res;
    }

    let chunk_size = (batch.len() + threads - 1) / threads;
    let mut parts: Vec<Vec<Vec<RawMinOcc>>> = Vec::with_capacity(threads);
    std::thread::scope(|s| {
        let mut handles = Vec::new();
        for chunk in batch.chunks(chunk_size) {
            handles.push(s.spawn(move || {
                let mut local = Vec::with_capacity(chunk.len());
                for seq in chunk {
                    let mut v = Vec::new();
                    extract_hpc_minimizers(seq, min_l, threshold, &mut v);
                    local.push(v);
                }
                local
            }));
        }
        for h in handles {
            parts.push(h.join().expect("pass1 worker panicked"));
        }
    });

    let mut out = Vec::with_capacity(batch.len());
    for part in parts {
        out.extend(part);
    }
    out
}

/// Strand-symmetric midpoint distance between two minimizer hits in the same read.
#[inline]
fn mid_dist(a: ReadMin, b: ReadMin) -> u32 {
    let ma = (a.pos as u64 + a.end as u64) / 2;
    let mb = (b.pos as u64 + b.end as u64) / 2;
    mb.saturating_sub(ma) as u32
}

#[derive(Clone, Debug)]
struct EdgeStat {
    count: u32,
    dists: Vec<u32>,
}

/// Heals error-deleted minimizers inside reads using solid 1-step transitions
/// verified by base-space distance consistency.
pub fn heal_dropped_minimizers(
    read_mins: &mut [Vec<ReadMin>],
    num_solid: usize,
    density: f64,
    min_abund: u32,
    threads: usize,
) -> u64 {
    let expected_spacing = 1.0 / (0.75 * density.max(1e-5));
    let max_step_bp = (15.0 * expected_spacing).clamp(2000.0, 20000.0) as u32;
    let n_oriented = num_solid * 2;

    // Build strand-symmetric 1-step transition statistics from real adjacent minimizers.
    let mut edge_stats: HashMap<(u32, u32), EdgeStat> = HashMap::with_capacity(n_oriented * 2);
    for mins in read_mins.iter() {
        for w in mins.windows(2) {
            let a = w[0];
            let b = w[1];
            if a.oriented == b.oriented || a.oriented == (b.oriented ^ 1) {
                continue;
            }
            let d = mid_dist(a, b);
            if d == 0 || d > max_step_bp {
                continue;
            }
            record_edge(&mut edge_stats, a.oriented, b.oriented, d);
            record_edge(&mut edge_stats, b.oriented ^ 1, a.oriented ^ 1, d);
        }
    }

    // Build direct edge count lookup and solid adjacency list sorted by descending support.
    let mut direct_counts: HashMap<(u32, u32), u32> = HashMap::with_capacity(edge_stats.len());
    let mut adj: Vec<Vec<(u32, u32, u32)>> = vec![Vec::new(); n_oriented];

    for ((u, v), mut st) in edge_stats {
        direct_counts.insert((u, v), st.count);
        if st.count >= min_abund && !st.dists.is_empty() {
            st.dists.sort_unstable();
            let med = st.dists[st.dists.len() / 2];
            adj[u as usize].push((v, st.count, med));
        }
    }

    for nbrs in &mut adj {
        nbrs.sort_unstable_by(|x, y| y.1.cmp(&x.1).then_with(|| x.0.cmp(&y.0)));
        if nbrs.len() > 32 {
            nbrs.truncate(32);
        }
    }

    // Heal reads in parallel.
    let adj_ref = &adj;
    let direct_ref = &direct_counts;
    let threads = threads.max(1);

    if threads <= 1 || read_mins.len() < 128 {
        let mut total_healed = 0u64;
        for mins in read_mins.iter_mut() {
            total_healed += heal_single_read(mins, adj_ref, direct_ref);
        }
        return total_healed;
    }

    let chunk_size = (read_mins.len() + threads - 1) / threads;
    let mut total_healed = 0u64;
    std::thread::scope(|s| {
        let mut handles = Vec::new();
        for chunk in read_mins.chunks_mut(chunk_size) {
            handles.push(s.spawn(move || {
                let mut local = 0u64;
                for mins in chunk.iter_mut() {
                    local += heal_single_read(mins, adj_ref, direct_ref);
                }
                local
            }));
        }
        for h in handles {
            total_healed += h.join().expect("heal worker panicked");
        }
    });
    total_healed
}

#[inline]
fn record_edge(map: &mut HashMap<(u32, u32), EdgeStat>, u: u32, v: u32, d: u32) {
    let e = map.entry((u, v)).or_insert_with(|| EdgeStat {
        count: 0,
        dists: Vec::with_capacity(8),
    });
    e.count = e.count.saturating_add(1);
    if e.dists.len() < 15 {
        e.dists.push(d);
    }
}

fn heal_single_read(
    mins: &mut Vec<ReadMin>,
    adj: &[Vec<(u32, u32, u32)>],
    direct_counts: &HashMap<(u32, u32), u32>,
) -> u64 {
    if mins.len() < 2 {
        return 0;
    }

    let mut healed: Vec<ReadMin> = Vec::with_capacity(mins.len() + 8);
    let mut inserted = 0u64;
    healed.push(mins[0]);

    for w in mins.windows(2) {
        let a = w[0];
        let z = w[1];
        let d_obs = mid_dist(a, z);
        let direct = direct_counts.get(&(a.oriented, z.oriented)).copied().unwrap_or(0);

        if let Some(mid_nodes) = find_healing_path(a.oriented, z.oriented, d_obs, direct, adj) {
            let steps = (mid_nodes.len() + 1) as u64;
            for (idx, m_orient) in mid_nodes.into_iter().enumerate() {
                let frac = (idx + 1) as u64;
                let interp_pos = a.pos as u64 + ((z.pos.saturating_sub(a.pos)) as u64 * frac) / steps;
                let interp_end = a.end as u64 + ((z.end.saturating_sub(a.end)) as u64 * frac) / steps;
                healed.push(ReadMin {
                    oriented: m_orient,
                    pos: interp_pos as u32,
                    end: interp_end.max(interp_pos + 1) as u32,
                    synthetic: true,
                });
                inserted += 1;
            }
        }
        healed.push(z);
    }

    if inserted > 0 {
        *mins = healed;
    }
    inserted
}

/// Bounded DFS searching for a unique distance-consistent path `a -> m_1 -> ... -> m_h -> z`
/// (`1 <= h <= 3`) where every step has strictly higher support than `direct`.
fn find_healing_path(
    a: u32,
    z: u32,
    d_obs: u32,
    direct: u32,
    adj: &[Vec<(u32, u32, u32)>],
) -> Option<Vec<u32>> {
    let nbrs_a = &adj[a as usize];
    if nbrs_a.is_empty() {
        return None;
    }
    // Fast path: if the strongest outgoing edge from `a` cannot beat `direct`, skip.
    if nbrs_a[0].1 <= direct {
        return None;
    }
    // Also fast path: if `z` is already the top neighbor of `a` with `direct` count.
    if nbrs_a[0].0 == z && nbrs_a[0].1 == direct {
        return None;
    }

    let tol: u32 = (d_obs / 5).max(80);
    let min_dist = d_obs.saturating_sub(tol);
    let max_dist = d_obs.saturating_add(tol);

    // Candidate paths: (intermediate_nodes, bottleneck_count, abs_dist_err)
    let mut best: Option<(Vec<u32>, u32, u32)> = None;
    let mut second_bottleneck: u32 = 0;

    let mut stack: Vec<(u32, u8, u32, u32, [u32; 3])> = Vec::with_capacity(24);
    // Start by expanding 1st hop from `a` to an intermediate node `m1 != z`.
    for &(m1, c1, d1) in nbrs_a {
        if c1 <= direct {
            break;
        }
        if m1 == z || m1 == a || m1 == (a ^ 1) || m1 == (z ^ 1) {
            continue;
        }
        if d1 > max_dist {
            continue;
        }
        stack.push((m1, 1, c1, d1, [m1, 0, 0]));
    }

    let mut expansions = 0usize;
    while let Some((curr, depth, bottleneck, dist_acc, path)) = stack.pop() {
        expansions += 1;
        if expansions > 48 {
            break;
        }
        for &(nxt, cn, dn) in &adj[curr as usize] {
            if cn <= direct {
                break;
            }
            let new_dist = dist_acc.saturating_add(dn);
            if new_dist > max_dist {
                continue;
            }
            let new_bn = bottleneck.min(cn);
            if nxt == z {
                if new_dist >= min_dist {
                    let err = new_dist.abs_diff(d_obs);
                    let cand = path[..depth as usize].to_vec();
                    match &best {
                        None => best = Some((cand, new_bn, err)),
                        Some((_, b_bn, b_err)) => {
                            if new_bn > *b_bn || (new_bn == *b_bn && err < *b_err) {
                                second_bottleneck = second_bottleneck.max(*b_bn);
                                best = Some((cand, new_bn, err));
                            } else {
                                second_bottleneck = second_bottleneck.max(new_bn);
                            }
                        }
                    }
                }
            } else if depth < 3 {
                if nxt == a || nxt == (a ^ 1) || nxt == (z ^ 1) {
                    continue;
                }
                let mut seen = false;
                for &p in &path[..depth as usize] {
                    if p == nxt || p == (nxt ^ 1) {
                        seen = true;
                        break;
                    }
                }
                if seen {
                    continue;
                }
                let mut next_path = path;
                next_path[depth as usize] = nxt;
                stack.push((nxt, depth + 1, new_bn, new_dist, next_path));
            }
        }
    }

    if let Some((path, best_bn, _)) = best {
        if second_bottleneck == 0 || best_bn >= second_bottleneck.saturating_mul(2) {
            return Some(path);
        }
    }
    None
}
