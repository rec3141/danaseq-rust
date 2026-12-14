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
    let mut counts: HashMap<u64, u32> = HashMap::with_capacity(4096);
    for r in reads {
        count_kmers_into(r, k, 1, &mut counts);
    }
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
                left_anchors.push((km, dl));
            }
        }
    }
    let mut right_anchors: HashMap<u64, usize> = HashMap::new();
    for dr in 0..=anchor_slack {
        if dr + k <= right_flank.len() {
            if let Some(km) = encode_kmer(&right_flank[dr..dr + k]) {
                right_anchors.entry(km).or_insert(dr);
            }
        }
    }
    if left_anchors.is_empty() || right_anchors.is_empty() {
        return None;
    }

    let mask: u64 = if k >= 32 { u64::MAX } else { (1u64 << (2 * k)) - 1 };
    let max_steps = max_gap_len + k + anchor_slack;
    let max_expansions = 100_000usize;

    // Try closest left anchor first (`dl = 0`), falling back slightly inside the flank if noisy.
    for &(start_kmer, dl) in &left_anchors {
        // Check direct 0-step overlap first.
        if let Some(&dr) = right_anchors.get(&start_kmer) {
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
            let mut cur = target;
            while cur != start_kmer {
                let &(prev, base) = parent.get(&cur)?;
                walk.push(base);
                cur = prev;
            }
            walk.reverse();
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
    let k = cfg.k.clamp(15, 31);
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

    // Optional GFA dead-end tracking.
    let gfa_opt = match gfa_path {
        Some(p) => Some(GfaGraph::read(p)?),
        None => None,
    };
    // For GFA dead-end scaffolding: track forward reads in 3' flanks and reverse reads in 5' flanks.
    let mut right_end_reads: HashMap<u64, (usize, bool)> = HashMap::new(); // qhash -> (cid, is_r2)
    let mut left_end_reads: HashMap<u64, (usize, bool)> = HashMap::new();
    let mut end_flank_seqs: HashMap<(usize, bool), Vec<Vec<u8>>> = HashMap::new(); // (cid, is_right) -> seqs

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
                    end_flank_seqs.entry((cid, true)).or_default().push(aln.seq.clone());
                    if aln.is_paired() && !aln.is_reverse() {
                        right_end_reads.insert(aln.qname_hash, (cid, is_r2));
                    }
                }
                if gfa_left_dead[cid] && pos <= cfg.flank {
                    end_flank_seqs.entry((cid, false)).or_default().push(aln.seq.clone());
                    if aln.is_paired() && aln.is_reverse() {
                        left_end_reads.insert(aln.qname_hash, (cid, is_r2));
                    }
                }
            }
        })?;

        // Pass 2: Pull unmapped or displaced mates anchored by Pass 1 reads.
        if !mate_interest.is_empty() {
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
                    let Some(targets) = mate_interest.get(&key) else {
                        return;
                    };
                    for &(gid, need_rc) in targets {
                        if gap_seen_reads[gid].insert(key) {
                            let oriented = if aln.is_unmapped() {
                                if need_rc {
                                    reverse_complement(&aln.seq)
                                } else {
                                    aln.seq.clone()
                                }
                            } else {
                                // Mapped read in SAM/BAM is already in reference forward orientation
                                // if mapped on the same contig; if mapped elsewhere, orient via need_rc.
                                if aln.contig_idx == Some(n_gaps[gid].contig_idx) {
                                    aln.seq.clone()
                                } else if need_rc {
                                    reverse_complement(&aln.seq)
                                } else {
                                    aln.seq.clone()
                                }
                            };
                            gap_reads[gid].push(oriented);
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
                        let rf_end = (g.end + cfg.flank).min(seq.len());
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
            let rf_end = (g.end + cfg.flank).min(seq.len());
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
                let right_resume = (g.end + dr + k).min(orig.len());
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

    // Optional GFA dead-end scaffolding for pairs linked by >= 3 mate pairs.
    let mut gfa_joins_attempted = 0usize;
    let mut gfa_joins_closed = 0usize;
    if gfa_opt.is_some() {
        let mut pair_links: HashMap<(usize, usize), usize> = HashMap::new();
        for (qhash, &(cid_a, r2_a)) in &right_end_reads {
            if let Some(&(cid_b, r2_b)) = left_end_reads.get(qhash) {
                if cid_a != cid_b && r2_a != r2_b {
                    *pair_links.entry((cid_a, cid_b)).or_insert(0) += 1;
                }
            }
        }
        let mut candidates: Vec<((usize, usize), usize)> = pair_links
            .into_iter()
            .filter(|&(_, cnt)| cnt >= 3)
            .collect();
        candidates.sort_by(|a, b| b.1.cmp(&a.1));

        let mut used_right: HashSet<usize> = HashSet::new();
        let mut used_left: HashSet<usize> = HashSet::new();
        let mut merged_into: HashSet<usize> = HashSet::new();

        for ((cid_a, cid_b), support) in candidates {
            if used_right.contains(&cid_a)
                || used_left.contains(&cid_b)
                || merged_into.contains(&cid_a)
                || merged_into.contains(&cid_b)
            {
                continue;
            }
            gfa_joins_attempted += 1;
            let mut reads = Vec::new();
            if let Some(v) = end_flank_seqs.get(&(cid_a, true)) {
                reads.extend(v.iter().cloned());
            }
            if let Some(v) = end_flank_seqs.get(&(cid_b, false)) {
                reads.extend(v.iter().cloned());
            }
            let seq_a = &closed_contigs[cid_a].seq;
            let seq_b = &closed_contigs[cid_b].seq;
            let lf = &seq_a[seq_a.len().saturating_sub(cfg.flank)..];
            let rf = &seq_b[..seq_b.len().min(cfg.flank)];

            if let Some((dl, dr, walk, bot_cov)) =
                close_flank_pair(lf, rf, &reads, k, cfg.max_gap_len, cfg.min_kmer_depth)
            {
                let cut_a = seq_a.len().saturating_sub(dl);
                let resume_b = (dr + k).min(seq_b.len());
                let mut joined = Vec::with_capacity(cut_a + walk.len() + (seq_b.len() - resume_b));
                joined.extend_from_slice(&seq_a[..cut_a]);
                joined.extend_from_slice(&walk);
                joined.extend_from_slice(&seq_b[resume_b..]);
                let orig_len_a = seq_a.len();
                let name_a = closed_contigs[cid_a].name.clone();
                let name_b = closed_contigs[cid_b].name.clone();
                closed_contigs[cid_a].seq = joined;
                closed_contigs[cid_a].desc = format!("joined_with={}", name_b);
                used_right.insert(cid_a);
                used_left.insert(cid_b);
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
