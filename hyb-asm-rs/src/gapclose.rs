//! Paired-end local de Bruijn (`k=25`) gap closer and GFA dead-end scaffolder.

use std::cmp::Reverse;
use std::collections::{BinaryHeap, HashMap, HashSet};
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::Path;
use std::time::Instant;

use crate::align::{detect_format, for_each_alignment_raw, AlignFormat};
use crate::fasta::{
    base_to_2bit, bit2_to_base, contig_index_map, reverse_complement, Contig, GfaGraph,
};

/// Configuration for the `gapclose` subcommand.
#[derive(Clone, Debug)]
pub struct GapCloseConfig {
    pub min_gap: usize,
    pub k: usize,
    pub flank: usize,
    pub max_gap_len: usize,
    pub min_kmer_depth: u32,
    pub threads: usize,
    pub quiet: bool,
}

impl Default for GapCloseConfig {
    fn default() -> Self {
        Self {
            min_gap: 10,
            k: 25,
            flank: 500,
            max_gap_len: 2000,
            min_kmer_depth: 2,
            threads: 2,
            quiet: false,
        }
    }
}

#[derive(Clone, Debug)]
pub struct GapRecord {
    pub kind: &'static str, // "N_GAP" or "GFA_JOIN"
    pub contig_name: String,
    pub partner_name: Option<String>,
    pub gap_start: usize,
    pub gap_end: usize,
    pub old_n_len: usize,
    pub closed: bool,
    pub filled_bp: usize,
    pub bridging_reads: usize,
    pub min_path_cov: u32,
}

#[derive(Clone, Debug, Default)]
pub struct GapCloseStats {
    pub contigs_in: usize,
    pub contigs_out: usize,
    pub bp_in: usize,
    pub bp_out: usize,
    pub n_gaps_found: usize,
    pub n_gaps_closed: usize,
    pub n_bases_resolved: usize,
    pub gfa_joins_attempted: usize,
    pub gfa_joins_closed: usize,
    pub wall_s: f64,
}

#[derive(Clone, Debug)]
struct NGap {
    contig_idx: usize,
    start: usize,
    end: usize,
}

/// Scans contigs for consecutive `N` runs of length `>= min_gap`.
fn find_n_gaps(contigs: &[Contig], min_gap: usize) -> Vec<NGap> {
    let mut gaps = Vec::new();
    for (cid, c) in contigs.iter().enumerate() {
        let seq = &c.seq;
        let mut i = 0usize;
        while i < seq.len() {
            if seq[i] == b'N' || seq[i] == b'n' {
                let start = i;
                while i < seq.len() && (seq[i] == b'N' || seq[i] == b'n') {
                    i += 1;
                }
                if i - start >= min_gap {
                    gaps.push(NGap {
                        contig_idx: cid,
                        start,
                        end: i,
                    });
                }
            } else {
                i += 1;
            }
        }
    }
    gaps
}

#[inline]
fn encode_kmer(seq: &[u8]) -> Option<u64> {
    let mut v = 0u64;
    for &b in seq {
        let b2 = base_to_2bit(b)? as u64;
        v = (v << 2) | b2;
    }
    Some(v)
}

fn count_kmers_into(seq: &[u8], k: usize, weight: u32, counts: &mut HashMap<u64, u32>) {
    if seq.len() < k {
        return;
    }
    let mask: u64 = if k >= 32 { u64::MAX } else { (1u64 << (2 * k)) - 1 };
    let mut cur = 0u64;
    let mut valid = 0usize;
    for &b in seq {
        if let Some(b2) = base_to_2bit(b) {
            cur = ((cur << 2) | (b2 as u64)) & mask;
            valid += 1;
            if valid >= k {
                *counts.entry(cur).or_insert(0) += weight;
            }
        } else {
            cur = 0;
            valid = 0;
        }
    }
}

/// Checks whether `start_kmer` can reach any k-mer in `targets` via a positive-length
/// walk (`dist >= 1`) in `counts` (`>= min_kmer_depth`), detecting tandem-repeat cycles and
/// ambiguous repeat-flanked 0-step shortcuts.
fn has_positive_walk(
    start_kmer: u64,
    targets: &HashSet<u64>,
    counts: &HashMap<u64, u32>,
    k: usize,
    min_kmer_depth: u32,
    max_steps: usize,
    max_expansions: usize,
) -> bool {
    let mask: u64 = if k >= 32 { u64::MAX } else { (1u64 << (2 * k)) - 1 };
    let mut visited: HashSet<u64> = HashSet::new();
    let mut queue: std::collections::VecDeque<(u64, usize)> = std::collections::VecDeque::new();
    queue.push_back((start_kmer, 0));
    let mut expansions = 0usize;

    while let Some((cur, dist)) = queue.pop_front() {
        if dist >= max_steps {
            continue;
        }
        expansions += 1;
        if expansions > max_expansions {
            break;
        }
        let shifted = (cur << 2) & mask;
        for b2 in 0u64..4u64 {
            let next = shifted | b2;
            if counts.get(&next).copied().unwrap_or(0) < min_kmer_depth {
                continue;
            }
            if targets.contains(&next) {
                return true;
            }
            if visited.insert(next) {
                queue.push_back((next, dist + 1));
            }
        }
    }
    false
}

/// Attempts a local `k`-mer widest-path de Bruijn walk from `left_flank` into `right_flank`.
///
/// Returns `Some((trim_left, trim_right_after_k, walked_seq, bottleneck_cov))` where the closed
/// junction sequence replaces `left_flank[len - trim_left ..]` + gap + `right_flank[.. trim_right + k]`
/// with `walked_seq`.
fn close_flank_pair(
    left_flank: &[u8],
    right_flank: &[u8],
    reads: &[Vec<u8>],
    k: usize,
    max_gap_len: usize,
    min_kmer_depth: u32,
) -> Option<(usize, usize, Vec<u8>, u32)> {
    if left_flank.len() < k || right_flank.len() < k {
        return None;
    }
    let mut read_counts: HashMap<u64, u32> = HashMap::with_capacity(4096);
    for r in reads {
        count_kmers_into(r, k, 1, &mut read_counts);
    }

    // Count flank k-mers separately so repeated flank anchors (e.g., tandem repeats) are rejected.
    let mut lf_counts: HashMap<u64, u32> = HashMap::new();
    let mut rf_counts: HashMap<u64, u32> = HashMap::new();
    count_kmers_into(left_flank, k, 1, &mut lf_counts);
    count_kmers_into(right_flank, k, 1, &mut rf_counts);

    let mut counts = read_counts.clone();
    // Seed immediate flank k-mers so boundary anchors are guaranteed present.
    let lf_tail = &left_flank[left_flank.len().saturating_sub(150)..];
    let rf_head = &right_flank[..right_flank.len().min(150)];
    count_kmers_into(lf_tail, k, min_kmer_depth, &mut counts);
    count_kmers_into(rf_head, k, min_kmer_depth, &mut counts);

    let anchor_slack = 40usize;
    let mut left_anchors: Vec<(u64, usize)> = Vec::new();
    for dl in 0..=anchor_slack {
        if left_flank.len() >= dl + k {
            let s = left_flank.len() - dl - k;
            if let Some(km) = encode_kmer(&left_flank[s..s + k]) {
                if lf_counts.get(&km).copied().unwrap_or(0) == 1 {
                    left_anchors.push((km, dl));
                }
            }
        }
    }
    let mut right_anchors: HashMap<u64, usize> = HashMap::new();
    for dr in 0..=anchor_slack {
        if dr + k <= right_flank.len() {
            if let Some(km) = encode_kmer(&right_flank[dr..dr + k]) {
                if rf_counts.get(&km).copied().unwrap_or(0) == 1 {
                    right_anchors.entry(km).or_insert(dr);
                }
            }
        }
    }
    if left_anchors.is_empty() || right_anchors.is_empty() {
        return None;
    }

    let right_anchor_set: HashSet<u64> = right_anchors.keys().copied().collect();
    let mask: u64 = if k >= 32 { u64::MAX } else { (1u64 << (2 * k)) - 1 };
    let max_steps = max_gap_len + k + anchor_slack;
    let max_expansions = 100_000usize;

    // Try closest unique left anchor first (`dl = 0`), falling back slightly inside the flank if noisy.
    for &(start_kmer, dl) in &left_anchors {
        // Reject direct 0-step overlap if the shared anchor participates in a repeat cycle or has
        // a supported positive-length path to the right flank (e.g., direct repeat around a gap).
        if let Some(&dr) = right_anchors.get(&start_kmer) {
            let mut cycle_or_spacer_targets = right_anchor_set.clone();
            cycle_or_spacer_targets.insert(start_kmer);
            if has_positive_walk(
                start_kmer,
                &cycle_or_spacer_targets,
                &read_counts,
                k,
                min_kmer_depth,
                max_steps,
                10_000,
            ) {
                return None;
            }
            let cov = *counts.get(&start_kmer).unwrap_or(&min_kmer_depth);
            return Some((dl, dr, Vec::new(), cov));
        }

        // Widest-path Dijkstra (maximizes bottleneck k-mer coverage, breaks ties by shortest walk).
        let start_cov = *counts.get(&start_kmer).unwrap_or(&min_kmer_depth);
        let mut heap: BinaryHeap<(u32, Reverse<usize>, u64)> = BinaryHeap::new();
        let mut parent: HashMap<u64, (u64, u8)> = HashMap::new();
        let mut best_cov: HashMap<u64, (u32, usize)> = HashMap::new();

        best_cov.insert(start_kmer, (start_cov, 0));
        heap.push((start_cov, Reverse(0), start_kmer));

        let mut expansions = 0usize;
        let mut found: Option<(u64, usize, u32)> = None;

        while let Some((cov, Reverse(dist), cur)) = heap.pop() {
            expansions += 1;
            if expansions > max_expansions {
                break;
            }
            if let Some(&(bc, bd)) = best_cov.get(&cur) {
                if cov < bc || (cov == bc && dist > bd) {
                    continue;
                }
            }
            if dist > 0 {
                if let Some(&dr) = right_anchors.get(&cur) {
                    found = Some((cur, dr, cov));
                    break;
                }
            }
            if dist >= max_steps {
                continue;
            }
            let shifted = (cur << 2) & mask;
            for b2 in 0u64..4u64 {
                let next = shifted | b2;
                let Some(&ncov) = counts.get(&next) else {
                    continue;
                };
                if ncov < min_kmer_depth {
                    continue;
                }
                let next_bot = cov.min(ncov);
                let next_dist = dist + 1;
                let better = match best_cov.get(&next) {
                    None => true,
                    Some(&(old_c, old_d)) => {
                        next_bot > old_c || (next_bot == old_c && next_dist < old_d)
                    }
                };
                if better {
                    best_cov.insert(next, (next_bot, next_dist));
                    parent.insert(next, (cur, bit2_to_base(b2 as u8)));
                    heap.push((next_bot, Reverse(next_dist), next));
                }
            }
        }

        if let Some((target, dr, bot_cov)) = found {
            let mut walk: Vec<u8> = Vec::new();
            let mut path_kmers: HashSet<u64> = HashSet::new();
            let mut cur = target;
            path_kmers.insert(cur);
            while cur != start_kmer {
                let &(prev, base) = parent.get(&cur)?;
                walk.push(base);
                cur = prev;
                path_kmers.insert(cur);
            }
            walk.reverse();
            // Reject walks traversing a local tandem-repeat cycle whose copy count is ambiguous.
            if has_positive_walk(
                target,
                &path_kmers,
                &read_counts,
                k,
                min_kmer_depth,
                max_steps,
                5_000,
            ) {
                return None;
            }
            return Some((dl, dr, walk, bot_cov));
        }
    }

    None
}

/// Closes internal `N`-gaps and optional GFA dead-end joins using local paired-end reads.
pub fn close_gaps<P: AsRef<Path>>(
    draft_contigs: &[Contig],
    align_path: P,
    explicit_format: Option<AlignFormat>,
    gfa_path: Option<&Path>,
    cfg: &GapCloseConfig,
) -> io::Result<(Vec<Contig>, Vec<GapRecord>, GapCloseStats)> {
    let t0 = Instant::now();
    if !(15..=31).contains(&cfg.k) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("k-mer size must be in 15..=31, got {}", cfg.k),
        ));
    }
    let k = cfg.k;
    let format = detect_format(&align_path, explicit_format)?;
    let contig_map = contig_index_map(draft_contigs);
    let bp_in: usize = draft_contigs.iter().map(|c| c.seq.len()).sum();

    let n_gaps = find_n_gaps(draft_contigs, cfg.min_gap);

    // Index gaps per contig for fast overlap checks while streaming alignments.
    let mut contig_gaps: Vec<Vec<usize>> = vec![Vec::new(); draft_contigs.len()];
    for (gid, g) in n_gaps.iter().enumerate() {
        contig_gaps[g.contig_idx].push(gid);
    }

    // Collect reads overlapping gap flanks and track mate hashes pointing into gaps.
    let mut gap_reads: Vec<Vec<Vec<u8>>> = vec![Vec::new(); n_gaps.len()];
    let mut gap_seen_reads: Vec<HashSet<(u64, bool)>> = vec![HashSet::new(); n_gaps.len()];
    // Map `(qname_hash, want_read2)` -> Vec<(gap_id, need_rc)>
    let mut mate_interest: HashMap<(u64, bool), Vec<(usize, bool)>> = HashMap::new();

    // Optional GFA dead-end tracking covering all four orientation pairs and mate rescue.
    let gfa_opt = match gfa_path {
        Some(p) => Some(GfaGraph::read(p)?),
        None => None,
    };
    // Outward-pointing reads at dead ends: qhash -> Vec<(cid, is_right, is_r2)>.
    let mut end_outward_reads: HashMap<u64, Vec<(usize, bool, bool)>> = HashMap::new();
    // Sequences in contig forward orientation anchored at dead-end `(cid, is_right)`.
    let mut end_flank_seqs: HashMap<(usize, bool), Vec<Vec<u8>>> = HashMap::new();
    let mut end_seen_reads: HashMap<(usize, bool), HashSet<(u64, bool)>> = HashMap::new();
    // Map `(qname_hash, want_read2)` -> Vec<((cid, is_right), need_rc)> for dead-end mate rescue.
    let mut end_mate_interest: HashMap<(u64, bool), Vec<((usize, bool), bool)>> = HashMap::new();

    let gfa_right_dead: Vec<bool> = match &gfa_opt {
        Some(g) => draft_contigs
            .iter()
            .map(|c| g.is_right_dead_end(&c.name))
            .collect(),
        None => vec![false; draft_contigs.len()],
    };
    let gfa_left_dead: Vec<bool> = match &gfa_opt {
        Some(g) => draft_contigs
            .iter()
            .map(|c| g.is_left_dead_end(&c.name))
            .collect(),
        None => vec![false; draft_contigs.len()],
    };

    if !n_gaps.is_empty() || gfa_opt.is_some() {
        // Pass 1: Collect mapped reads in gap flanks (and GFA dead-end flanks).
        for_each_alignment_raw(&align_path, format, &contig_map, cfg.threads, false, false, |aln| {
            if aln.is_unmapped() || aln.is_qc_or_dup() || aln.seq.is_empty() {
                return;
            }
            let Some(cid) = aln.contig_idx else {
                return;
            };
            let pos = aln.pos as usize;
            let ref_end = aln.ref_end as usize;
            let is_r2 = aln.is_read2();

            for &gid in &contig_gaps[cid] {
                let g = &n_gaps[gid];
                let w_start = g.start.saturating_sub(cfg.flank);
                let w_end = g.end.saturating_add(cfg.flank);
                if ref_end >= w_start && pos <= w_end {
                    if gap_seen_reads[gid].insert((aln.qname_hash, is_r2)) {
                        gap_reads[gid].push(aln.seq.clone());
                    }
                    if aln.is_paired() {
                        // Forward read in left flank points right -> mate needs RC.
                        if !aln.is_reverse() && pos < g.start && ref_end >= w_start {
                            mate_interest
                                .entry((aln.qname_hash, !is_r2))
                                .or_default()
                                .push((gid, true));
                        }
                        // Reverse read in right flank points left -> mate is already forward.
                        if aln.is_reverse() && ref_end > g.end && pos <= w_end {
                            mate_interest
                                .entry((aln.qname_hash, !is_r2))
                                .or_default()
                                .push((gid, false));
                        }
                    }
                }
            }

            if gfa_opt.is_some() {
                let clen = draft_contigs[cid].seq.len();
                if gfa_right_dead[cid] && ref_end >= clen.saturating_sub(cfg.flank) {
                    if end_seen_reads
                        .entry((cid, true))
                        .or_default()
                        .insert((aln.qname_hash, is_r2))
                    {
                        end_flank_seqs.entry((cid, true)).or_default().push(aln.seq.clone());
                    }
                    if aln.is_paired() && !aln.is_reverse() {
                        end_outward_reads
                            .entry(aln.qname_hash)
                            .or_default()
                            .push((cid, true, is_r2));
                        end_mate_interest
                            .entry((aln.qname_hash, !is_r2))
                            .or_default()
                            .push(((cid, true), true));
                    }
                }
                if gfa_left_dead[cid] && pos <= cfg.flank {
                    if end_seen_reads
                        .entry((cid, false))
                        .or_default()
                        .insert((aln.qname_hash, is_r2))
                    {
                        end_flank_seqs.entry((cid, false)).or_default().push(aln.seq.clone());
                    }
                    if aln.is_paired() && aln.is_reverse() {
                        end_outward_reads
                            .entry(aln.qname_hash)
                            .or_default()
                            .push((cid, false, is_r2));
                        end_mate_interest
                            .entry((aln.qname_hash, !is_r2))
                            .or_default()
                            .push(((cid, false), false));
                    }
                }
            }
        })?;

        // Pass 2: Pull unmapped or displaced mates anchored by Pass 1 reads (for N-gaps and GFA dead ends).
        if !mate_interest.is_empty() || !end_mate_interest.is_empty() {
            for_each_alignment_raw(
                &align_path,
                format,
                &contig_map,
                cfg.threads,
                true,
                false,
                |aln| {
                    if aln.is_qc_or_dup() || aln.seq.is_empty() {
                        return;
                    }
                    let key = (aln.qname_hash, aln.is_read2());
                    if let Some(targets) = mate_interest.get(&key) {
                        for &(gid, need_rc) in targets {
                            if gap_seen_reads[gid].insert(key) {
                                let flip = if aln.is_unmapped() {
                                    need_rc
                                } else if aln.contig_idx == Some(n_gaps[gid].contig_idx) {
                                    false
                                } else {
                                    // Convert mapped SEQ back to raw read orientation via `is_reverse`,
                                    // then orient into the target contig's forward frame via `need_rc`.
                                    aln.is_reverse() ^ need_rc
                                };
                                let oriented = if flip {
                                    reverse_complement(&aln.seq)
                                } else {
                                    aln.seq.clone()
                                };
                                gap_reads[gid].push(oriented);
                            }
                        }
                    }
                    if let Some(end_targets) = end_mate_interest.get(&key) {
                        for &(end_key, need_rc) in end_targets {
                            if end_seen_reads.entry(end_key).or_default().insert(key) {
                                let flip = if aln.is_unmapped() {
                                    need_rc
                                } else if aln.contig_idx == Some(end_key.0) {
                                    false
                                } else {
                                    aln.is_reverse() ^ need_rc
                                };
                                let oriented = if flip {
                                    reverse_complement(&aln.seq)
                                } else {
                                    aln.seq.clone()
                                };
                                end_flank_seqs.entry(end_key).or_default().push(oriented);
                            }
                        }
                    }
                },
            )?;
        }
    }

    // Solve each N-gap using local k-mer de Bruijn walks (parallel across threads if multiple gaps).
    let mut solved: Vec<Option<(usize, usize, Vec<u8>, u32)>> = vec![None; n_gaps.len()];
    if cfg.threads > 1 && n_gaps.len() > 1 {
        std::thread::scope(|s| {
            let n_workers = cfg.threads.min(n_gaps.len());
            let chunk_sz = (n_gaps.len() + n_workers - 1) / n_workers;
            for (wi, out_chunk) in solved.chunks_mut(chunk_sz).enumerate() {
                let start_gid = wi * chunk_sz;
                let n_gaps_ref = &n_gaps;
                let gap_reads_ref = &gap_reads;
                s.spawn(move || {
                    for (off, slot) in out_chunk.iter_mut().enumerate() {
                        let gid = start_gid + off;
                        let g = &n_gaps_ref[gid];
                        let seq = &draft_contigs[g.contig_idx].seq;
                        let lf_start = g.start.saturating_sub(cfg.flank);
                        let rf_end = g.end.saturating_add(cfg.flank).min(seq.len());
                        *slot = close_flank_pair(
                            &seq[lf_start..g.start],
                            &seq[g.end..rf_end],
                            &gap_reads_ref[gid],
                            k,
                            cfg.max_gap_len,
                            cfg.min_kmer_depth,
                        );
                    }
                });
            }
        });
    } else {
        for (gid, g) in n_gaps.iter().enumerate() {
            let seq = &draft_contigs[g.contig_idx].seq;
            let lf_start = g.start.saturating_sub(cfg.flank);
            let rf_end = g.end.saturating_add(cfg.flank).min(seq.len());
            solved[gid] = close_flank_pair(
                &seq[lf_start..g.start],
                &seq[g.end..rf_end],
                &gap_reads[gid],
                k,
                cfg.max_gap_len,
                cfg.min_kmer_depth,
            );
        }
    }

    // Reconstruct contigs with closed N-gaps applied left-to-right.
    let mut closed_contigs: Vec<Contig> = draft_contigs.to_vec();
    let mut records: Vec<GapRecord> = Vec::with_capacity(n_gaps.len());
    let mut n_gaps_closed = 0usize;
    let mut n_bases_resolved = 0usize;

    for (cid, gids) in contig_gaps.iter().enumerate() {
        if gids.is_empty() {
            continue;
        }
        let orig = &draft_contigs[cid].seq;
        let mut out_seq: Vec<u8> = Vec::with_capacity(orig.len());
        let mut cursor = 0usize;

        for &gid in gids {
            let g = &n_gaps[gid];
            let old_n_len = g.end - g.start;
            let bridging_reads = gap_reads[gid].len();
            if let Some((dl, dr, ref walk, bot_cov)) = solved[gid] {
                let left_cut = g.start.saturating_sub(dl);
                let right_resume = g.end.saturating_add(dr).saturating_add(k).min(orig.len());
                if left_cut >= cursor && right_resume <= orig.len() {
                    out_seq.extend_from_slice(&orig[cursor..left_cut]);
                    out_seq.extend_from_slice(walk);
                    cursor = right_resume;
                    n_gaps_closed += 1;
                    n_bases_resolved += old_n_len;
                    let filled_bp = walk.len().saturating_sub(k);
                    records.push(GapRecord {
                        kind: "N_GAP",
                        contig_name: draft_contigs[cid].name.clone(),
                        partner_name: None,
                        gap_start: g.start,
                        gap_end: g.end,
                        old_n_len,
                        closed: true,
                        filled_bp,
                        bridging_reads,
                        min_path_cov: bot_cov,
                    });
                    continue;
                }
            }
            // Leave unclosed gap intact.
            if g.end > cursor {
                out_seq.extend_from_slice(&orig[cursor..g.end]);
                cursor = g.end;
            }
            records.push(GapRecord {
                kind: "N_GAP",
                contig_name: draft_contigs[cid].name.clone(),
                partner_name: None,
                gap_start: g.start,
                gap_end: g.end,
                old_n_len,
                closed: false,
                filled_bp: 0,
                bridging_reads,
                min_path_cov: 0,
            });
        }
        if cursor < orig.len() {
            out_seq.extend_from_slice(&orig[cursor..]);
        }
        closed_contigs[cid].seq = out_seq;
    }

    // Optional GFA dead-end scaffolding for all four orientation pairs linked by >= 3 mate pairs.
    let mut gfa_joins_attempted = 0usize;
    let mut gfa_joins_closed = 0usize;
    if gfa_opt.is_some() {
        // Canonical undirected dead-end pair `((cid_a, is_right_a), (cid_b, is_right_b))` -> support.
        let mut pair_links: HashMap<((usize, bool), (usize, bool)), usize> = HashMap::new();
        for hits in end_outward_reads.values() {
            if hits.len() < 2 {
                continue;
            }
            let mut counted_this_pair: HashSet<((usize, bool), (usize, bool))> = HashSet::new();
            for i in 0..hits.len() {
                for j in (i + 1)..hits.len() {
                    let (cid_a, is_right_a, r2_a) = hits[i];
                    let (cid_b, is_right_b, r2_b) = hits[j];
                    if cid_a == cid_b || r2_a == r2_b {
                        continue;
                    }
                    let e1 = (cid_a, is_right_a);
                    let e2 = (cid_b, is_right_b);
                    let canon = if e1 <= e2 { (e1, e2) } else { (e2, e1) };
                    if counted_this_pair.insert(canon) {
                        *pair_links.entry(canon).or_insert(0) += 1;
                    }
                }
            }
        }
        let mut candidates: Vec<(((usize, bool), (usize, bool)), usize)> = pair_links
            .into_iter()
            .filter(|&(_, cnt)| cnt >= 3)
            .collect();
        candidates.sort_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));

        let mut used_ends: HashSet<(usize, bool)> = HashSet::new();
        let mut merged_into: HashSet<usize> = HashSet::new();

        for ((mut e_a, mut e_b), support) in candidates {
            // Prefer keeping `(Right, Left)` as `(A+, B+)` without reverse-complementing either contig.
            if !e_a.1 && e_b.1 {
                std::mem::swap(&mut e_a, &mut e_b);
            }
            let (cid_a, is_right_a) = e_a;
            let (cid_b, is_right_b) = e_b;
            if used_ends.contains(&e_a)
                || used_ends.contains(&e_b)
                || merged_into.contains(&cid_a)
                || merged_into.contains(&cid_b)
            {
                continue;
            }
            // If `cid_a` will be reverse-complemented, ensure its opposite end has not been joined already.
            let a_rc = !is_right_a;
            let b_rc = is_right_b;
            if a_rc && used_ends.contains(&(cid_a, !is_right_a)) {
                continue;
            }

            gfa_joins_attempted += 1;
            let mut reads = Vec::new();
            if let Some(v) = end_flank_seqs.get(&e_a) {
                for r in v {
                    reads.push(if a_rc { reverse_complement(r) } else { r.clone() });
                }
            }
            if let Some(v) = end_flank_seqs.get(&e_b) {
                for r in v {
                    reads.push(if b_rc { reverse_complement(r) } else { r.clone() });
                }
            }

            let seq_a_oriented = if a_rc {
                reverse_complement(&closed_contigs[cid_a].seq)
            } else {
                closed_contigs[cid_a].seq.clone()
            };
            let seq_b_oriented = if b_rc {
                reverse_complement(&closed_contigs[cid_b].seq)
            } else {
                closed_contigs[cid_b].seq.clone()
            };
            let lf = &seq_a_oriented[seq_a_oriented.len().saturating_sub(cfg.flank)..];
            let rf = &seq_b_oriented[..seq_b_oriented.len().min(cfg.flank)];

            if let Some((dl, dr, walk, bot_cov)) =
                close_flank_pair(lf, rf, &reads, k, cfg.max_gap_len, cfg.min_kmer_depth)
            {
                let cut_a = seq_a_oriented.len().saturating_sub(dl);
                let resume_b = dr.saturating_add(k).min(seq_b_oriented.len());
                let mut joined =
                    Vec::with_capacity(cut_a + walk.len() + (seq_b_oriented.len() - resume_b));
                joined.extend_from_slice(&seq_a_oriented[..cut_a]);
                joined.extend_from_slice(&walk);
                joined.extend_from_slice(&seq_b_oriented[resume_b..]);
                let orig_len_a = seq_a_oriented.len();
                let name_a = closed_contigs[cid_a].name.clone();
                let name_b = closed_contigs[cid_b].name.clone();
                closed_contigs[cid_a].seq = joined;
                closed_contigs[cid_a].desc = format!("joined_with={}", name_b);
                used_ends.insert(e_a);
                used_ends.insert(e_b);
                if a_rc {
                    used_ends.insert((cid_a, !is_right_a));
                }
                merged_into.insert(cid_b);
                gfa_joins_closed += 1;
                records.push(GapRecord {
                    kind: "GFA_JOIN",
                    contig_name: name_a,
                    partner_name: Some(name_b),
                    gap_start: orig_len_a,
                    gap_end: orig_len_a,
                    old_n_len: 0,
                    closed: true,
                    filled_bp: walk.len().saturating_sub(k),
                    bridging_reads: support,
                    min_path_cov: bot_cov,
                });
            }
        }
        if !merged_into.is_empty() {
            let mut filtered = Vec::with_capacity(closed_contigs.len() - merged_into.len());
            for (i, c) in closed_contigs.into_iter().enumerate() {
                if !merged_into.contains(&i) {
                    filtered.push(c);
                }
            }
            closed_contigs = filtered;
        }
    }

    let bp_out: usize = closed_contigs.iter().map(|c| c.seq.len()).sum();
    let stats = GapCloseStats {
        contigs_in: draft_contigs.len(),
        contigs_out: closed_contigs.len(),
        bp_in,
        bp_out,
        n_gaps_found: n_gaps.len(),
        n_gaps_closed,
        n_bases_resolved,
        gfa_joins_attempted,
        gfa_joins_closed,
        wall_s: t0.elapsed().as_secs_f64(),
    };

    Ok((closed_contigs, records, stats))
}

/// Writes gap closure audit table as TSV.
pub fn write_gap_changes_tsv<P: AsRef<Path>>(path: P, records: &[GapRecord]) -> io::Result<()> {
    let file = File::create(path)?;
    let mut w = BufWriter::new(file);
    writeln!(
        w,
        "kind\tcontig\tpartner\tgap_start\tgap_end\told_n_len\tstatus\tfilled_bp\tbridging_reads\tmin_path_cov"
    )?;
    for r in records {
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            r.kind,
            r.contig_name,
            r.partner_name.as_deref().unwrap_or("-"),
            r.gap_start,
            r.gap_end,
            r.old_n_len,
            if r.closed { "closed" } else { "unclosed" },
            r.filled_bp,
            r.bridging_reads,
            r.min_path_cov
        )?;
    }
    w.flush()
}

/// Writes gap closure summary statistics as JSON.
pub fn write_gap_stats_json<P: AsRef<Path>>(path: P, stats: &GapCloseStats) -> io::Result<()> {
    let json = format!(
        "{{\n  \"tool\": \"hyb-asm-rs\",\n  \"command\": \"gapclose\",\n  \"contigs_in\": {},\n  \"contigs_out\": {},\n  \"bp_in\": {},\n  \"bp_out\": {},\n  \"n_gaps_found\": {},\n  \"n_gaps_closed\": {},\n  \"n_bases_resolved\": {},\n  \"gfa_joins_attempted\": {},\n  \"gfa_joins_closed\": {},\n  \"wall_s\": {:.4}\n}}\n",
        stats.contigs_in,
        stats.contigs_out,
        stats.bp_in,
        stats.bp_out,
        stats.n_gaps_found,
        stats.n_gaps_closed,
        stats.n_bases_resolved,
        stats.gfa_joins_attempted,
        stats.gfa_joins_closed,
        stats.wall_s
    );
    std::fs::write(path, json)
}
