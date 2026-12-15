//! `myloasm-rs`: Zero-dependency pure-Rust strain-aware long-read OLC string-graph assembler.

pub mod align;
pub mod consensus;
pub mod graph;
pub mod gz;
pub mod io;
pub mod minimizer;
pub mod overlap;

use std::collections::HashSet;
use std::fs;
use std::path::Path;
use std::time::Instant;

use crate::consensus::{layout_and_polish_unitigs, PolishedUnitig};
use crate::graph::{GraphStats, RawUnitigLink, StringGraph};
use crate::io::{
    assembly_metrics, format_contig_id, load_reads, write_fasta, write_gfa, AssembledContig,
    GfaLink, ReadRecord,
};
use crate::minimizer::MinimizerIndex;
use crate::overlap::{find_and_filter_overlaps, OverlapParams, OverlapStageStats};

/// Top-level configuration for the `myloasm-rs` assembler pipeline.
#[derive(Clone, Debug)]
pub struct AssemblyConfig {
    pub k: usize,
    pub w: usize,
    pub drop_top_frac: f64,
    pub min_overlap: usize,
    pub min_id: f32,
    pub contain_id: f32,
    pub snp_filter: bool,
    pub min_contig: usize,
    pub threads: usize,
}

impl Default for AssemblyConfig {
    fn default() -> Self {
        Self {
            k: 17,
            w: 10,
            drop_top_frac: 0.0002,
            min_overlap: 2000,
            min_id: 0.97,
            contain_id: 0.97,
            snp_filter: false,
            min_contig: 5000,
            threads: 2,
        }
    }
}

/// Complete telemetry and metrics from an assembly run.
#[derive(Clone, Debug)]
pub struct AssemblyReport {
    pub input_reads_total: usize,
    pub reads_used: usize,
    pub input_bp_used: usize,
    pub distinct_minimizers: usize,
    pub dropped_repetitive_minimizers: usize,
    pub max_occ_cutoff: usize,
    pub overlap_stats: OverlapStageStats,
    pub graph_stats: GraphStats,
    pub contigs_emitted: usize,
    pub circular_contigs: usize,
    pub total_bp: usize,
    pub n50: usize,
    pub max_contig: usize,
    pub gfa_links: usize,
    pub stage_index_sec: f64,
    pub stage_overlap_sec: f64,
    pub stage_graph_sec: f64,
    pub stage_consensus_sec: f64,
    pub total_sec: f64,
}

/// Runs the complete OLC assembly pipeline on an in-memory read slice.
pub fn assemble_reads(
    reads: &[ReadRecord],
    input_reads_total: usize,
    cfg: &AssemblyConfig,
) -> (Vec<AssembledContig>, Vec<GfaLink>, AssemblyReport) {
    let t_total = Instant::now();
    let input_bp_used: usize = reads.iter().map(|r| r.seq.len()).sum();

    // Stage 1a: HPC minimizer indexing.
    let t0 = Instant::now();
    let index = MinimizerIndex::build(reads, cfg.k, cfg.w, cfg.drop_top_frac, cfg.threads);
    let stage_index_sec = t0.elapsed().as_secs_f64();

    // Stage 1b + Stage 2: All-vs-all seed chaining, optional informative-SNP filtering, containment removal.
    let t1 = Instant::now();
    let ovl_params = OverlapParams {
        min_overlap: cfg.min_overlap,
        min_id: cfg.min_id,
        contain_id: cfg.contain_id,
        snp_filter: cfg.snp_filter,
        min_snp_allele_depth: 3,
        max_snp_conflicts: 1,
        threads: cfg.threads,
    };
    let (dovetails, _is_contained, attachments, overlap_stats) =
        find_and_filter_overlaps(reads, &index, &ovl_params);
    let stage_overlap_sec = t1.elapsed().as_secs_f64();

    // Drop the minimizer index before Stage 3 & consensus to minimize peak RSS.
    let distinct_minimizers = index.total_distinct;
    let dropped_repetitive_minimizers = index.dropped_repetitive;
    let max_occ_cutoff = index.max_occ_cutoff;
    drop(index);

    // Stage 3: Bidirected string graph construction, Myers transitive reduction, tip/bubble cleanup, unitigs.
    let t2 = Instant::now();
    let read_lens: Vec<u32> = reads.iter().map(|r| r.seq.len() as u32).collect();
    let mut graph = StringGraph::build(read_lens, &dovetails, &attachments);
    let (unitigs, raw_links, graph_stats) = graph.simplify_and_extract(cfg.snp_filter);
    let stage_graph_sec = t2.elapsed().as_secs_f64();

    // Stage 4: Unitig layout + lightweight pileup consensus polishing.
    let t3 = Instant::now();
    let polished = layout_and_polish_unitigs(&unitigs, reads, &graph, cfg.threads);
    let stage_consensus_sec = t3.elapsed().as_secs_f64();

    // Filter contigs by `--min-contig` and sort descending by length.
    let mut kept_indices: Vec<usize> = polished
        .iter()
        .enumerate()
        .filter(|(_, p)| {
            p.seq.len() >= cfg.min_contig
                && (p.circular || p.backbone_reads >= 2 || p.n_reads >= 2)
        })
        .map(|(idx, _)| idx)
        .collect();

    kept_indices.sort_by(|&a, &b| {
        polished[b]
            .seq
            .len()
            .cmp(&polished[a].seq.len())
            .then_with(|| polished[b].circular.cmp(&polished[a].circular))
            .then_with(|| {
                polished[b]
                    .depth
                    .partial_cmp(&polished[a].depth)
                    .unwrap_or(std::cmp::Ordering::Equal)
            })
            .then_with(|| polished[a].seq.cmp(&polished[b].seq))
            .then_with(|| a.cmp(&b))
    });

    // Drop redundant low-depth linear fragments contained inside strictly longer retained contigs.
    filter_contained_linear_contigs(&polished, &mut kept_indices, &raw_links, cfg.snp_filter);

    let mut old_to_new: Vec<Option<usize>> = vec![None; polished.len()];
    let mut contigs: Vec<AssembledContig> = Vec::with_capacity(kept_indices.len());
    for (new_idx, &old_idx) in kept_indices.iter().enumerate() {
        old_to_new[old_idx] = Some(new_idx);
        let p = &polished[old_idx];
        let id = format_contig_id(new_idx + 1, p.seq.len(), p.circular, p.depth);
        contigs.push(AssembledContig {
            id,
            seq: p.seq.clone(),
            circular: p.circular,
            depth: p.depth,
            n_reads: p.n_reads,
            backbone_reads: p.backbone_reads,
        });
    }

    // Remap GFA links to surviving contigs.
    let mut gfa_links: Vec<GfaLink> = Vec::new();
    for rl in raw_links {
        let (Some(from_new), Some(to_new)) = (old_to_new[rl.from_utg], old_to_new[rl.to_utg])
        else {
            continue;
        };
        let max_valid_ovl = contigs[from_new]
            .seq
            .len()
            .min(contigs[to_new].seq.len())
            .saturating_sub(1) as u32;
        let ovl = if rl.overlap_bp == 0 {
            0
        } else {
            rl.overlap_bp.min(max_valid_ovl)
        };
        gfa_links.push(GfaLink {
            from_id: contigs[from_new].id.clone(),
            from_orient: if rl.from_rev { '-' } else { '+' },
            to_id: contigs[to_new].id.clone(),
            to_orient: if rl.to_rev { '-' } else { '+' },
            overlap_bp: ovl,
        });
    }

    let (total_bp, n50, max_contig) = assembly_metrics(&contigs);
    let circular_contigs = contigs.iter().filter(|c| c.circular).count();
    let total_sec = t_total.elapsed().as_secs_f64();

    let report = AssemblyReport {
        input_reads_total,
        reads_used: reads.len(),
        input_bp_used,
        distinct_minimizers,
        dropped_repetitive_minimizers,
        max_occ_cutoff,
        overlap_stats,
        graph_stats,
        contigs_emitted: contigs.len(),
        circular_contigs,
        total_bp,
        n50,
        max_contig,
        gfa_links: gfa_links.len(),
        stage_index_sec,
        stage_overlap_sec,
        stage_graph_sec,
        stage_consensus_sec,
        total_sec,
    };

    (contigs, gfa_links, report)
}

#[inline]
fn mix64(mut x: u64) -> u64 {
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^ (x >> 31)
}

#[inline]
fn base_2bit(b: u8) -> Option<u64> {
    match b {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' => Some(3),
        _ => None,
    }
}

/// Calls `f(canon_kmer)` for every canonical 21-mer whose SplitMix64 hash satisfies `(h & 3) == 0`
/// (shift- and strand-invariant 1-in-4 FracMinHash sketch).
fn for_each_sketch_kmer21(seq: &[u8], circular: bool, mut f: impl FnMut(u64)) {
    const K: usize = 21;
    const MASK: u64 = (1u64 << (2 * K)) - 1;
    const RC_SHIFT: u32 = (2 * (K - 1)) as u32;

    if seq.len() < K {
        return;
    }
    let extra = if circular { K - 1 } else { 0 };
    let total = seq.len() + extra;
    let mut fwd = 0u64;
    let mut rev = 0u64;
    let mut valid = 0usize;

    for i in 0..total {
        let b = if i < seq.len() { seq[i] } else { seq[i - seq.len()] };
        if let Some(code) = base_2bit(b) {
            fwd = ((fwd << 2) | code) & MASK;
            rev = (rev >> 2) | ((3 - code) << RC_SHIFT);
            valid += 1;
            if valid >= K {
                let canon = fwd.min(rev);
                if (mix64(canon) & 3) == 0 {
                    f(canon);
                }
            }
        } else {
            fwd = 0;
            rev = 0;
            valid = 0;
        }
    }
}

/// Drops redundant, unlinked, low-depth linear contigs that are heavily contained inside strictly
/// longer retained contigs, preserving circular replicons, graph-linked contigs, and 99%-ANI strains.
fn filter_contained_linear_contigs(
    polished: &[PolishedUnitig],
    kept_indices: &mut Vec<usize>,
    raw_links: &[RawUnitigLink],
    snp_filter: bool,
) {
    if kept_indices.len() <= 1 || kept_indices.iter().all(|&i| polished[i].circular) {
        return;
    }

    // Never filter out a contig connected to another surviving contig by a GFA link.
    let kept_set: HashSet<usize> = kept_indices.iter().copied().collect();
    let mut linked_utgs: HashSet<usize> = HashSet::new();
    for rl in raw_links {
        if rl.from_utg != rl.to_utg
            && kept_set.contains(&rl.from_utg)
            && kept_set.contains(&rl.to_utg)
        {
            linked_utgs.insert(rl.from_utg);
            linked_utgs.insert(rl.to_utg);
        }
    }

    // 1% SNP divergence yields (0.99)^21 = 0.810 shared 21-mers; redundant error fragments
    // (>= 99.5% identity) share >= 0.90 (and >= 0.96 under strict SNP filtering).
    let min_contain_frac: f64 = if snp_filter { 0.96 } else { 0.90 };
    let mut retained_kmers: HashSet<u64> = HashSet::new();
    let mut retained_meta: Vec<(usize, f64)> = Vec::with_capacity(kept_indices.len());
    let mut survivors: Vec<usize> = Vec::with_capacity(kept_indices.len());

    for &idx in kept_indices.iter() {
        let p = &polished[idx];
        let can_be_contained = !p.circular
            && !linked_utgs.contains(&idx)
            && retained_meta
                .iter()
                .any(|&(rlen, rdepth)| rlen >= p.seq.len().saturating_mul(2) && p.depth < rdepth * 0.55);

        if can_be_contained {
            let mut total = 0usize;
            let mut matched = 0usize;
            for_each_sketch_kmer21(&p.seq, false, |km| {
                total += 1;
                if retained_kmers.contains(&km) {
                    matched += 1;
                }
            });
            if total >= 50 && (matched as f64) / (total as f64) >= min_contain_frac {
                continue;
            }
        }

        for_each_sketch_kmer21(&p.seq, p.circular, |km| {
            retained_kmers.insert(km);
        });
        retained_meta.push((p.seq.len(), p.depth));
        survivors.push(idx);
    }

    *kept_indices = survivors;
}

/// Loads reads from `input_path`, runs the assembler, and writes `assembly_primary.fa` and
/// `assembly_graph.gfa` into `out_dir`.
pub fn run_pipeline<P: AsRef<Path>, Q: AsRef<Path>>(
    input_path: P,
    out_dir: Q,
    cfg: &AssemblyConfig,
) -> std::io::Result<AssemblyReport> {
    if !cfg.min_id.is_finite() || !(0.0..=1.0).contains(&cfg.min_id) {
        return Err(std::io::Error::new(
            std::io::ErrorKind::InvalidInput,
            format!(
                "invalid min_id {} (must be a finite number in 0..=1)",
                cfg.min_id
            ),
        ));
    }
    if !cfg.contain_id.is_finite() || !(0.0..=1.0).contains(&cfg.contain_id) {
        return Err(std::io::Error::new(
            std::io::ErrorKind::InvalidInput,
            format!(
                "invalid contain_id {} (must be a finite number in 0..=1)",
                cfg.contain_id
            ),
        ));
    }
    if !cfg.drop_top_frac.is_finite() || !(0.0..=1.0).contains(&cfg.drop_top_frac) {
        return Err(std::io::Error::new(
            std::io::ErrorKind::InvalidInput,
            format!(
                "invalid drop_top_frac {} (must be a finite number in 0..=1)",
                cfg.drop_top_frac
            ),
        ));
    }
    fs::create_dir_all(out_dir.as_ref())?;
    let (reads, total_in) = load_reads(input_path, cfg.min_overlap)?;
    let (contigs, links, report) = assemble_reads(&reads, total_in, cfg);

    let fa_path = out_dir.as_ref().join("assembly_primary.fa");
    let gfa_path = out_dir.as_ref().join("assembly_graph.gfa");
    write_fasta(&fa_path, &contigs)?;
    write_gfa(&gfa_path, &contigs, &links)?;
    Ok(report)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::{rc_vertex, Edge};
    use crate::io::{revcomp, ReadRecord};
    use crate::minimizer::extract_hpc_minimizers;
    use crate::overlap::{classify_overlap_geometry, OverlapKind};
    use std::collections::HashSet;

    /// Deterministic xorshift64* PRNG for reproducible simulation tests.
    struct Rng(u64);
    impl Rng {
        fn new(seed: u64) -> Self {
            Self(seed.max(1))
        }
        fn next_u64(&mut self) -> u64 {
            let mut x = self.0;
            x ^= x >> 12;
            x ^= x << 25;
            x ^= x >> 27;
            self.0 = x;
            x.wrapping_mul(0x2545_f491_4f6c_dd1d)
        }
        fn next_usize(&mut self, bound: usize) -> usize {
            (self.next_u64() as usize) % bound
        }
        fn next_f64(&mut self) -> f64 {
            (self.next_u64() >> 11) as f64 / ((1u64 << 53) as f64)
        }
    }

    fn random_dna(rng: &mut Rng, len: usize) -> Vec<u8> {
        const BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];
        (0..len).map(|_| BASES[rng.next_usize(4)]).collect()
    }

    fn mutate_snps(rng: &mut Rng, seq: &[u8], snp_rate: f64) -> (Vec<u8>, Vec<usize>) {
        const BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];
        let mut out = seq.to_vec();
        let mut snp_positions = Vec::new();
        for (i, b) in out.iter_mut().enumerate() {
            if rng.next_f64() < snp_rate {
                let mut nb = BASES[rng.next_usize(4)];
                while nb == *b {
                    nb = BASES[rng.next_usize(4)];
                }
                *b = nb;
                snp_positions.push(i);
            }
        }
        (out, snp_positions)
    }

    fn simulate_circular_hifi_reads(
        rng: &mut Rng,
        genome: &[u8],
        prefix: &str,
        coverage: usize,
        read_len: usize,
        err_rate: f64,
    ) -> Vec<ReadRecord> {
        const BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];
        let g_len = genome.len();
        let n_reads = (g_len * coverage) / read_len;
        let mut reads = Vec::with_capacity(n_reads);

        for i in 0..n_reads {
            // Stratified + jittered start positions guarantee uniform circular coverage.
            let base_start = (i * g_len) / n_reads;
            let jitter = rng.next_usize((g_len / n_reads).max(1));
            let start = (base_start + jitter) % g_len;
            let cur_len = read_len + rng.next_usize(1001) - 500;
            let mut seq = Vec::with_capacity(cur_len + 32);

            for k in 0..cur_len {
                let b = genome[(start + k) % g_len];
                let r = rng.next_f64();
                if r < err_rate {
                    let kind = rng.next_f64();
                    if kind < 0.6 {
                        // Substitution.
                        let mut nb = BASES[rng.next_usize(4)];
                        while nb == b {
                            nb = BASES[rng.next_usize(4)];
                        }
                        seq.push(nb);
                    } else if kind < 0.8 {
                        // Deletion (skip base).
                    } else {
                        // Insertion.
                        seq.push(b);
                        seq.push(BASES[rng.next_usize(4)]);
                    }
                } else {
                    seq.push(b);
                }
            }

            if rng.next_u64() & 1 == 1 {
                seq = revcomp(&seq);
            }
            reads.push(ReadRecord {
                name: format!("{}_r{}", prefix, i),
                seq,
            });
        }
        reads
    }

    /// Computes best circular alignment identity of `contig` against `reference` (testing both strands)
    /// by anchoring on a shared 25-mer and comparing around the circle.
    fn circular_identity(contig: &[u8], reference: &[u8]) -> f64 {
        let mut best = 0.0f64;
        for strand in 0..2 {
            let q = if strand == 0 {
                contig.to_vec()
            } else {
                revcomp(contig)
            };
            // Build k=25 index on doubled reference.
            let r_len = reference.len();
            let mut doubled = Vec::with_capacity(r_len * 2);
            doubled.extend_from_slice(reference);
            doubled.extend_from_slice(reference);

            let mut ref_kmer = std::collections::HashMap::new();
            for p in (0..r_len).step_by(50) {
                ref_kmer.insert(&doubled[p..p + 25], p);
            }

            // Find rotation offset from first matching 25-mer (scanning every base guarantees a hit).
            let mut offset: Option<usize> = None;
            let scan_limit = q.len().saturating_sub(25).min(5000);
            for qp in 0..scan_limit {
                if let Some(&rp) = ref_kmer.get(&q[qp..qp + 25]) {
                    offset = Some((rp + r_len - (qp % r_len)) % r_len);
                    break;
                }
            }
            if let Some(off) = offset {
                let rotated: Vec<u8> = (0..r_len).map(|i| reference[(off + i) % r_len]).collect();
                // Align with 500 bp chunks or banded identity via anchor alignment.
                let cmp_len = q.len().min(r_len);
                let mut anchors = Vec::new();
                for p in (0..cmp_len.saturating_sub(25)).step_by(500) {
                    if &q[p..p + 25] == &rotated[p..p + 25] {
                        anchors.push((p as u32, p as u32));
                    }
                }
                let res = crate::align::align_anchored_overlap(
                    &q,
                    &rotated,
                    false,
                    &anchors,
                    0,
                    q.len(),
                    0,
                    r_len,
                    false,
                );
                if (res.identity as f64) > best {
                    best = res.identity as f64;
                }
            }
        }
        best
    }

    #[test]
    fn test_hpc_minimizer_revcomp_symmetry() {
        let mut rng = Rng::new(42);
        let seq = random_dna(&mut rng, 4000);
        let rc = revcomp(&seq);

        let m_fwd = extract_hpc_minimizers(&seq, 17, 10);
        let m_rev = extract_hpc_minimizers(&rc, 17, 10);
        assert!(m_fwd.len() > 200);
        assert_eq!(m_fwd.len(), m_rev.len());

        let set_f: HashSet<u64> = m_fwd.iter().map(|m| m.hash).collect();
        let set_r: HashSet<u64> = m_rev.iter().map(|m| m.hash).collect();
        assert_eq!(set_f, set_r);
    }

    #[test]
    fn test_dovetail_vs_containment_classification() {
        // Dovetail Q -> T: Q[3000..8000] overlaps T[0..5000] (len 8000 each).
        let (kind, _, _, _, _, ovl) =
            classify_overlap_geometry(3020, 7980, 8000, 20, 4980, 8000, 2000);
        assert_eq!(kind, OverlapKind::DovetailQtoT);
        assert_eq!(ovl, 5000);

        // Dovetail T -> Q: T[3000..8000] overlaps Q[0..5000].
        let (kind, _, _, _, _, ovl) =
            classify_overlap_geometry(15, 4985, 8000, 3015, 7985, 8000, 2000);
        assert_eq!(kind, OverlapKind::DovetailTtoQ);
        assert_eq!(ovl, 5000);

        // T fully contained inside Q: Q[1500..6500] covers T[0..5000].
        let (kind, _, _, _, _, ovl) =
            classify_overlap_geometry(1510, 6490, 9000, 10, 4990, 5000, 2000);
        assert_eq!(kind, OverlapKind::TContainedInQ);
        assert_eq!(ovl, 5000);

        // Q fully contained inside T: T[1500..6500] covers Q[0..5000].
        let (kind, _, _, _, _, ovl) =
            classify_overlap_geometry(10, 4990, 5000, 1510, 6490, 9000, 2000);
        assert_eq!(kind, OverlapKind::QContainedInT);
        assert_eq!(ovl, 5000);

        // Internal repeat match (large overhangs on both sides): rejected as Internal.
        let (kind, _, _, _, _, _) =
            classify_overlap_geometry(2000, 5000, 9000, 2500, 5500, 9000, 2000);
        assert_eq!(kind, OverlapKind::Internal);
    }

    #[test]
    fn test_myers_transitive_edge_reduction() {
        // 5 reads of length 5000 spaced by 1000 bp (starts 0, 1000, 2000, 3000, 4000).
        // Pairwise dovetail overlaps exist whenever `j - i <= 3` (overhang = 1000*(j-i)).
        let read_lens = vec![5000u32; 5];
        let mut dovetails = Vec::new();
        for i in 0..5u32 {
            for j in (i + 1)..5u32 {
                let shift = (j - i) * 1000;
                if 5000 - shift >= 2000 {
                    dovetails.push(crate::overlap::Overlap {
                        q_id: i,
                        t_id: j,
                        q_len: 5000,
                        t_len: 5000,
                        q_s: shift,
                        q_e: 5000,
                        t_s: 0,
                        t_e: 5000 - shift,
                        rev: false,
                        ovl_len: 5000 - shift,
                        identity: 0.999,
                        kind: OverlapKind::DovetailQtoT,
                        snp_conflicts: 0,
                    });
                }
            }
        }
        let mut g = StringGraph::build(read_lens, &dovetails, &[]);
        // 4 + 3 + 2 = 9 forward pairs => 18 directed edges before reduction.
        assert_eq!(g.edge_count(), 18);

        let removed = g.transitive_reduce();
        // Only the 4 immediate backbone edges (`0->1->2->3->4`) and their 4 RC twins survive (8 edges).
        assert_eq!(removed, 10);
        assert_eq!(g.edge_count(), 8);

        for i in 0..4u32 {
            assert_eq!(g.out_deg(2 * i), 1);
            assert_eq!(g.out_edges[(2 * i) as usize][0].to, 2 * (i + 1));
            // Verify reverse-complement skew-symmetry.
            assert_eq!(g.out_deg(rc_vertex(2 * (i + 1))), 1);
            assert_eq!(
                g.out_edges[rc_vertex(2 * (i + 1)) as usize][0].to,
                rc_vertex(2 * i)
            );
        }
    }

    #[test]
    fn test_tip_clipping_and_bubble_popping() {
        // Construct a backbone 0 -> 1 -> 2 -> 3 with:
        // - a 1-node dead-end tip 1 -> 4
        // - a 1-node bubble 1 -> 5 -> 3 parallel to 1 -> 2 -> 3 (with higher support on 2).
        let read_lens = vec![5000u32; 6];
        let mut g = StringGraph::build(read_lens, &[], &[]);
        let add = |g: &mut StringGraph, u: u32, w: u32, oh: u32| {
            g.out_edges[u as usize].push(Edge {
                to: w,
                overhang: oh,
                ovl_len: 5000 - oh,
                identity: 0.995,
            });
            g.out_edges[rc_vertex(w) as usize].push(Edge {
                to: rc_vertex(u),
                overhang: oh,
                ovl_len: 5000 - oh,
                identity: 0.995,
            });
        };
        add(&mut g, 0, 2, 1000);
        add(&mut g, 2, 4, 1000);
        add(&mut g, 4, 6, 1000);
        // Tip: 1+ (v=2) -> 4+ (v=8)
        add(&mut g, 2, 8, 1000);
        // Bubble: 1+ (v=2) -> 5+ (v=10) -> 3+ (v=6)
        add(&mut g, 2, 10, 1000);
        add(&mut g, 10, 6, 1000);
        g.read_support[2] = 5;
        g.read_support[5] = 1;

        let tips = g.clip_tips(4, 20_000);
        assert!(tips >= 1);
        let popped = g.pop_bubbles(16, 40_000, false);
        assert!(popped >= 1);

        let (unitigs, _links) = g.extract_unitigs();
        assert_eq!(unitigs.len(), 1);
        assert_eq!(unitigs[0].vertices.len(), 4);
        assert!(!unitigs[0].circular);
    }

    #[test]
    fn test_circular_100kb_hifi_genome_assembly() {
        let mut rng = Rng::new(20261211);
        let genome = random_dna(&mut rng, 100_000);
        let mut reads = simulate_circular_hifi_reads(&mut rng, &genome, "g1", 20, 10_000, 0.003);
        reads.sort_by(|a, b| b.seq.len().cmp(&a.seq.len()));

        let cfg = AssemblyConfig {
            min_overlap: 2000,
            min_id: 0.97,
            snp_filter: true,
            min_contig: 5000,
            threads: 2,
            ..Default::default()
        };

        let (contigs, links, report) = assemble_reads(&reads, reads.len(), &cfg);
        assert_eq!(
            contigs.len(),
            1,
            "expected 1 exact circular contig, got {} (report: {:?})",
            contigs.len(),
            report
        );
        assert!(contigs[0].circular, "contig must be circular");
        let len_diff = contigs[0].seq.len().abs_diff(100_000);
        assert!(
            len_diff <= 100,
            "expected ~100,000 bp circular contig, got {}",
            contigs[0].seq.len()
        );
        let id = circular_identity(&contigs[0].seq, &genome);
        assert!(
            id >= 0.999,
            "expected >= 99.9% circular consensus identity, got {:.5}",
            id
        );
        // Verify circular self-link in GFA.
        assert_eq!(links.len(), 1);
        assert_eq!(links[0].from_id, contigs[0].id);
        assert_eq!(links[0].to_id, contigs[0].id);
        assert_eq!(links[0].overlap_bp, 0);
    }

    #[test]
    fn test_two_strain_99pct_ani_separation() {
        let mut rng = Rng::new(7777);
        let strain_a = random_dna(&mut rng, 100_000);
        let (strain_b, snps) = mutate_snps(&mut rng, &strain_a, 0.010);
        assert!(snps.len() >= 850 && snps.len() <= 1150);

        let mut reads = simulate_circular_hifi_reads(&mut rng, &strain_a, "sA", 20, 10_000, 0.003);
        reads.extend(simulate_circular_hifi_reads(
            &mut rng, &strain_b, "sB", 20, 10_000, 0.003,
        ));
        reads.sort_by(|a, b| b.seq.len().cmp(&a.seq.len()));

        // With `--snp-filter`: both 99.0% ANI strains MUST separate cleanly into 2 circular contigs!
        let cfg_snp = AssemblyConfig {
            min_overlap: 2000,
            min_id: 0.97,
            snp_filter: true,
            min_contig: 5000,
            threads: 2,
            ..Default::default()
        };
        let (contigs_snp, links_snp, report_snp) = assemble_reads(&reads, reads.len(), &cfg_snp);
        assert_eq!(
            contigs_snp.len(),
            2,
            "expected 2 cleanly separated circular strain contigs with --snp-filter, got {} (report: {:?})",
            contigs_snp.len(),
            report_snp
        );
        assert!(contigs_snp[0].circular && contigs_snp[1].circular);
        assert!(report_snp.overlap_stats.snp_rejected_overlaps > 500);
        assert_eq!(links_snp.len(), 2);

        let id0_a = circular_identity(&contigs_snp[0].seq, &strain_a);
        let id0_b = circular_identity(&contigs_snp[0].seq, &strain_b);
        let id1_a = circular_identity(&contigs_snp[1].seq, &strain_a);
        let id1_b = circular_identity(&contigs_snp[1].seq, &strain_b);

        // One contig must match Strain A (>= 99.9%) and the other Strain B (>= 99.9%).
        let match_direct = id0_a >= 0.999 && id1_b >= 0.999 && id0_b < 0.995 && id1_a < 0.995;
        let match_swapped = id0_b >= 0.999 && id1_a >= 0.999 && id0_a < 0.995 && id1_b < 0.995;
        assert!(
            match_direct || match_swapped,
            "expected clean 1-to-1 strain separation: c0=(A:{:.4}, B:{:.4}), c1=(A:{:.4}, B:{:.4})",
            id0_a,
            id0_b,
            id1_a,
            id1_b
        );

        // Without `--snp-filter`: cross-strain overlaps are NOT filtered, so naive OLC cannot emit
        // two pure circular >= 99.9% contigs for both strains.
        let cfg_nosnp = AssemblyConfig {
            snp_filter: false,
            ..cfg_snp
        };
        let (contigs_nosnp, _, report_nosnp) = assemble_reads(&reads, reads.len(), &cfg_nosnp);
        assert_eq!(report_nosnp.overlap_stats.snp_rejected_overlaps, 0);
        let clean_two_without_snp = contigs_nosnp.len() == 2
            && contigs_nosnp[0].circular
            && contigs_nosnp[1].circular
            && ((circular_identity(&contigs_nosnp[0].seq, &strain_a) >= 0.999
                && circular_identity(&contigs_nosnp[1].seq, &strain_b) >= 0.999)
                || (circular_identity(&contigs_nosnp[0].seq, &strain_b) >= 0.999
                    && circular_identity(&contigs_nosnp[1].seq, &strain_a) >= 0.999));
        assert!(
            !clean_two_without_snp,
            "naive OLC without --snp-filter should tangle or collapse 99% ANI strains"
        );
    }

    #[test]
    fn test_gfa_v1_and_fasta_output_validity() {
        let mut rng = Rng::new(999);
        let genome = random_dna(&mut rng, 40_000);
        let reads = simulate_circular_hifi_reads(&mut rng, &genome, "gfa", 20, 8_000, 0.002);

        let tmp = std::env::temp_dir().join("myloasm_rs_unit_gfa_test");
        let _ = fs::remove_dir_all(&tmp);
        fs::create_dir_all(&tmp).unwrap();
        let reads_fa = tmp.join("reads.fa");
        {
            use std::io::Write;
            let mut f = fs::File::create(&reads_fa).unwrap();
            for r in &reads {
                writeln!(f, ">{}", r.name).unwrap();
                f.write_all(&r.seq).unwrap();
                writeln!(f).unwrap();
            }
        }

        let out_dir = tmp.join("out");
        let cfg = AssemblyConfig {
            min_overlap: 2000,
            min_id: 0.97,
            snp_filter: true,
            min_contig: 5000,
            threads: 2,
            ..Default::default()
        };
        let report = run_pipeline(&reads_fa, &out_dir, &cfg).unwrap();
        assert_eq!(report.contigs_emitted, 1);
        assert_eq!(report.circular_contigs, 1);

        let fa_txt = fs::read_to_string(out_dir.join("assembly_primary.fa")).unwrap();
        let first_hdr = fa_txt.lines().next().unwrap();
        assert!(first_hdr.starts_with('>'));
        assert!(first_hdr.contains("circular=yes"));
        assert!(first_hdr.contains("depth="));

        let gfa_txt = fs::read_to_string(out_dir.join("assembly_graph.gfa")).unwrap();
        let lines: Vec<&str> = gfa_txt.lines().collect();
        assert_eq!(lines[0], "H\tVN:Z:1.0");
        let mut segs = HashSet::new();
        let mut n_links = 0usize;
        for line in &lines[1..] {
            let cols: Vec<&str> = line.split('\t').collect();
            match cols[0] {
                "S" => {
                    assert!(cols.len() >= 3);
                    segs.insert(cols[1].to_string());
                    assert!(cols[2].len() >= 39_500);
                }
                "L" => {
                    assert_eq!(cols.len(), 6);
                    assert!(segs.contains(cols[1]));
                    assert!(segs.contains(cols[3]));
                    assert!(cols[2] == "+" || cols[2] == "-");
                    assert!(cols[4] == "+" || cols[4] == "-");
                    assert!(cols[5].ends_with('M'));
                    n_links += 1;
                }
                other => panic!("unexpected GFA record type: {}", other),
            }
        }
        assert_eq!(segs.len(), 1);
        assert_eq!(n_links, 1);
        let _ = fs::remove_dir_all(&tmp);
    }

    #[test]
    fn test_default_config_hifi_08pct_error_containment_and_plasmid() {
        let mut rng = Rng::new(20260501);
        let chrom = random_dna(&mut rng, 60_000);
        let plasmid = random_dna(&mut rng, 20_000);
        let mut reads = simulate_circular_hifi_reads(&mut rng, &chrom, "chr", 25, 9_000, 0.008);
        reads.extend(simulate_circular_hifi_reads(
            &mut rng, &plasmid, "p1", 30, 8_000, 0.008,
        ));
        reads.sort_by(|a, b| b.seq.len().cmp(&a.seq.len()));

        // Use default AssemblyConfig (snp_filter=false, default contain_id=0.97).
        let cfg = AssemblyConfig::default();
        assert!((cfg.contain_id - 0.97).abs() < 1e-6);
        let (contigs, _links, report) = assemble_reads(&reads, reads.len(), &cfg);

        assert!(
            report.overlap_stats.contained_reads > 50,
            "expected containment to absorb redundant reads at 0.8% HiFi error, got contained={}",
            report.overlap_stats.contained_reads
        );
        assert_eq!(
            contigs.len(),
            2,
            "expected 2 circular contigs (chromosome + 20 kb plasmid), got {} (report: {:?})",
            contigs.len(),
            report
        );
        assert!(
            contigs[0].circular && contigs[1].circular,
            "both chromosome and plasmid must be circular"
        );
        let (c_chr, c_pl) = if contigs[0].seq.len() > contigs[1].seq.len() {
            (&contigs[0], &contigs[1])
        } else {
            (&contigs[1], &contigs[0])
        };
        assert!(
            c_chr.seq.len().abs_diff(60_000) <= 150,
            "expected ~60 kb chromosome, got {}",
            c_chr.seq.len()
        );
        assert!(
            c_pl.seq.len().abs_diff(20_000) <= 150,
            "expected ~20 kb plasmid, got {}",
            c_pl.seq.len()
        );
        assert!(
            circular_identity(&c_chr.seq, &chrom) >= 0.999,
            "chromosome consensus identity must be >= 0.999"
        );
        assert!(
            circular_identity(&c_pl.seq, &plasmid) >= 0.999,
            "plasmid consensus identity must be >= 0.999"
        );
    }

    #[test]
    fn test_determinism_across_threads_and_insertion_ties() {
        let mut rng = Rng::new(424242);
        let genome = random_dna(&mut rng, 30_000);
        let mut reads = simulate_circular_hifi_reads(&mut rng, &genome, "det", 20, 8_000, 0.008);
        reads.sort_by(|a, b| b.seq.len().cmp(&a.seq.len()));

        let cfg1 = AssemblyConfig {
            threads: 1,
            ..Default::default()
        };
        let cfg4 = AssemblyConfig {
            threads: 4,
            ..Default::default()
        };
        let (c1, l1, _) = assemble_reads(&reads, reads.len(), &cfg1);
        let (c4_a, l4_a, _) = assemble_reads(&reads, reads.len(), &cfg4);
        let (c4_b, l4_b, _) = assemble_reads(&reads, reads.len(), &cfg4);

        assert_eq!(c1.len(), c4_a.len());
        assert_eq!(c1.len(), c4_b.len());
        for i in 0..c1.len() {
            assert_eq!(c1[i].id, c4_a[i].id);
            assert_eq!(c1[i].seq, c4_a[i].seq);
            assert_eq!(c1[i].seq, c4_b[i].seq);
        }
        assert_eq!(l1.len(), l4_a.len());
        assert_eq!(l1.len(), l4_b.len());

        // Direct pileup insertion tie test: 2 reads insert "A" and 2 reads insert "T" at the same site.
        let mut base_seq = random_dna(&mut rng, 4_000);
        base_seq[1998..2002].copy_from_slice(b"CGCG");
        let mut r_ins_a = Vec::with_capacity(base_seq.len() + 1);
        r_ins_a.extend_from_slice(&base_seq[..2000]);
        r_ins_a.push(b'A');
        r_ins_a.extend_from_slice(&base_seq[2000..]);

        let mut r_ins_t = Vec::with_capacity(base_seq.len() + 1);
        r_ins_t.extend_from_slice(&base_seq[..2000]);
        r_ins_t.push(b'T');
        r_ins_t.extend_from_slice(&base_seq[2000..]);

        let tie_reads = vec![
            ReadRecord { name: "bb".into(), seq: base_seq.clone() },
            ReadRecord { name: "a1".into(), seq: r_ins_a.clone() },
            ReadRecord { name: "a2".into(), seq: r_ins_a.clone() },
            ReadRecord { name: "t1".into(), seq: r_ins_t.clone() },
            ReadRecord { name: "t2".into(), seq: r_ins_t.clone() },
        ];
        let mut attachments = Vec::new();
        for cid in 1u32..5u32 {
            attachments.push(crate::overlap::ContainedAttachment {
                contained_id: cid,
                container_id: 0,
                offset_in_container: 0,
                rev: false,
                identity: 0.999,
            });
        }
        let read_lens: Vec<u32> = tie_reads.iter().map(|r| r.seq.len() as u32).collect();
        let graph = StringGraph::build(read_lens, &[], &attachments);
        let utg = crate::graph::Unitig {
            vertices: vec![0],
            edges: Vec::new(),
            circular: false,
            approx_len: base_seq.len(),
        };
        let first = layout_and_polish_unitigs(&[utg.clone()], &tie_reads, &graph, 1);
        // Lexicographically smallest tied insertion ("A" < "T") must win deterministically.
        assert_eq!(first[0].seq, r_ins_a);
        for _ in 0..8 {
            let again = layout_and_polish_unitigs(&[utg.clone()], &tie_reads, &graph, 2);
            assert_eq!(again[0].seq, first[0].seq);
        }
    }

    #[test]
    fn test_post_assembly_containment_filter_drops_redundant_preserves_strain_and_novel() {
        let mut rng = Rng::new(20261215);
        let chrom = random_dna(&mut rng, 60_000);
        // 1. Redundant low-depth error fragment (10 kb slice of chrom with 0.2% error, revcomped)
        let (err_frag, _) = mutate_snps(&mut rng, &chrom[10_000..20_000], 0.002);
        let err_frag_rc = revcomp(&err_frag);
        // 2. Divergent 99.0% ANI strain fragment (1.0% SNP rate) -> must be preserved
        let (strain_frag, _) = mutate_snps(&mut rng, &chrom[25_000..35_000], 0.010);
        // 3. Novel unrelated linear plasmid (10 kb) -> must be preserved
        let novel_plasmid = random_dna(&mut rng, 10_000);

        let polished = vec![
            PolishedUnitig {
                seq: chrom,
                circular: true,
                depth: 30.0,
                n_reads: 180,
                backbone_reads: 60,
            },
            PolishedUnitig {
                seq: err_frag_rc,
                circular: false,
                depth: 3.0,
                n_reads: 3,
                backbone_reads: 2,
            },
            PolishedUnitig {
                seq: strain_frag,
                circular: false,
                depth: 4.0,
                n_reads: 4,
                backbone_reads: 2,
            },
            PolishedUnitig {
                seq: novel_plasmid,
                circular: false,
                depth: 3.5,
                n_reads: 4,
                backbone_reads: 2,
            },
        ];

        let mut kept = vec![0usize, 1, 2, 3];
        filter_contained_linear_contigs(&polished, &mut kept, &[], false);
        assert_eq!(
            kept,
            vec![0, 2, 3],
            "must drop redundant contained error fragment (1) while keeping chrom (0), 99%-ANI strain (2), and novel plasmid (3)"
        );
    }
}
