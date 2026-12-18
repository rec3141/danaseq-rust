//! Zero-dependency pure-Rust multi-k iterative metagenomic de Bruijn graph assembler.

pub mod count;
pub mod fastq;
pub mod graph;
pub mod gzip;
pub mod kmer;
pub mod scaffold;
pub mod simplify;

use std::fs;
use std::io;
use std::path::PathBuf;
use std::time::Instant;

use crate::count::{
    bridge_gaps, count_solid_kmers, mark_present, unitig_kmers, CountStats, PresenceFn, PrevGraph,
};
use crate::fastq::ReadStore;
use crate::graph::{compact_from_kmers, AssemblyStats, UnitigGraph};
use crate::kmer::{Kmer, Kmer128, Kmer256, Kmer64};
use crate::scaffold::{resolve_and_scaffold, ScaffoldStats};
use crate::simplify::{simplify_graph, PruneConfig, SimplifyStats};

/// Which k-mers enter the graph at each k after the first.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Junctions {
    /// Those reaching `min_count` in the reads.
    Recount,
    /// Those, plus any a single read spells out through the previous graph. At the first k, plus
    /// coverage gaps a single read crosses (also in `GraphOnly`).
    Rescue,
    /// Only those spelled out through the previous graph.
    GraphOnly,
}

#[derive(Debug, Clone)]
pub struct AssembleConfig {
    pub k_list: Vec<usize>,
    pub min_count: u32,
    pub min_contig: usize,
    pub threads: usize,
    pub min_pe_links: usize,
    pub enable_scaffold: bool,
    pub keep_all_k_gfa: Option<PathBuf>,
    pub prune: PruneConfig,
    pub junctions: Junctions,
}

impl Default for AssembleConfig {
    fn default() -> Self {
        Self {
            k_list: vec![21, 33, 55, 77],
            min_count: 2,
            min_contig: 500,
            threads: 2,
            min_pe_links: 3,
            enable_scaffold: true,
            keep_all_k_gfa: None,
            prune: PruneConfig { weak_link_ratio: 0.05, low_local_ratio: 0.05, bubble_ratio: 0.05 },
            junctions: Junctions::Rescue,
        }
    }
}

#[derive(Debug, Clone)]
pub struct KIterReport {
    pub k: usize,
    pub count_stats: CountStats,
    pub raw_unitigs: usize,
    pub raw_links: usize,
    pub simplify_stats: SimplifyStats,
    pub final_unitigs: usize,
    pub final_links: usize,
    pub total_bp: usize,
    pub n50: usize,
    pub gfa_overlaps_verified: usize,
    pub gfa_path: Option<String>,
    pub elapsed_secs: f64,
}

#[derive(Debug, Clone)]
pub struct AssembleResult {
    pub graph: UnitigGraph,
    pub k_reports: Vec<KIterReport>,
    pub scaffold_stats: ScaffoldStats,
    pub assembly_stats: AssemblyStats,
    pub gfa_overlaps_verified: usize,
    pub total_elapsed_secs: f64,
}

fn presence(unitigs: &[Vec<u8>], k: usize) -> Box<PresenceFn> {
    fn of<K: Kmer + 'static>(unitigs: &[Vec<u8>], k: usize) -> Box<PresenceFn> {
        let table = unitig_kmers::<K>(unitigs, k);
        Box::new(move |seq, out| mark_present(&table, k, seq, out))
    }
    match k {
        0..=31 => of::<Kmer64>(unitigs, k),
        32..=63 => of::<Kmer128>(unitigs, k),
        _ => of::<Kmer256>(unitigs, k),
    }
}

fn build_and_simplify_k<K: Kmer>(
    reads: &ReadStore,
    prev_unitigs: &[Vec<u8>],
    prev: Option<&PrevGraph>,
    k: usize,
    min_count: u32,
    threads: usize,
    prune: PruneConfig,
    bridge: bool,
) -> (UnitigGraph, CountStats, usize, usize, SimplifyStats) {
    let (mut table, mut count_stats) = count_solid_kmers::<K>(reads, prev_unitigs, prev, k, min_count, threads);
    if bridge {
        count_stats.gap_kmers = bridge_gaps(&mut table, reads, k, threads);
        count_stats.solid_kmers = table.len();
    }
    let raw_graph = compact_from_kmers(&mut table, k);
    drop(table);
    let raw_unitigs = raw_graph.alive_count();
    let raw_links = raw_graph.link_count();
    let (simplified, simplify_stats) = simplify_graph(raw_graph, prune);
    (simplified, count_stats, raw_unitigs, raw_links, simplify_stats)
}

/// Run the full multi-k iterative de Bruijn assembly + paired-end repeat resolution & scaffolding.
pub fn assemble(reads: &ReadStore, cfg: &AssembleConfig) -> io::Result<AssembleResult> {
    if cfg.k_list.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "k-list cannot be empty",
        ));
    }
    let mut k_list = cfg.k_list.clone();
    k_list.sort_unstable();
    k_list.dedup();
    for &k in &k_list {
        if k < 3 || k > 127 || k % 2 == 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("invalid k={k}: k must be odd and in 3..=127"),
            ));
        }
    }

    if let Some(dir) = &cfg.keep_all_k_gfa {
        fs::create_dir_all(dir)?;
    }

    let t_total = Instant::now();
    let mut prev_unitigs: Vec<Vec<u8>> = Vec::new();
    let mut k_reports: Vec<KIterReport> = Vec::with_capacity(k_list.len());
    let mut current_graph: Option<UnitigGraph> = None;

    for &k in &k_list {
        let t_k = Instant::now();
        let present: Option<Box<PresenceFn>> = match (cfg.junctions, k_reports.last()) {
            (Junctions::Recount, _) | (_, None) => None,
            (_, Some(r)) => Some(presence(&prev_unitigs, r.k)),
        };
        let prev = present.as_deref().map(|present| PrevGraph {
            k: k_reports[k_reports.len() - 1].k,
            present,
            only: cfg.junctions == Junctions::GraphOnly,
        });
        // Later k inherit the bridged gaps through the previous graph.
        let bridge = k_reports.is_empty() && cfg.junctions != Junctions::Recount;
        let (graph, count_stats, raw_unitigs, raw_links, simplify_stats) = if k <= 31 {
            build_and_simplify_k::<Kmer64>(reads, &prev_unitigs, prev.as_ref(), k, cfg.min_count, cfg.threads, cfg.prune, bridge)
        } else if k <= 63 {
            build_and_simplify_k::<Kmer128>(reads, &prev_unitigs, prev.as_ref(), k, cfg.min_count, cfg.threads, cfg.prune, bridge)
        } else {
            build_and_simplify_k::<Kmer256>(reads, &prev_unitigs, prev.as_ref(), k, cfg.min_count, cfg.threads, cfg.prune, bridge)
        };

        let verified = graph.verify_gfa_overlaps().map_err(|e| {
            io::Error::new(
                io::ErrorKind::Other,
                format!("GFA overlap verification failed at k={k}: {e}"),
            )
        })?;

        let gfa_path = if let Some(dir) = &cfg.keep_all_k_gfa {
            let p = dir.join(format!("assembly_graph_k{k}.gfa"));
            graph.write_gfa(&p)?;
            Some(p.to_string_lossy().into_owned())
        } else {
            None
        };

        let st = graph.compute_stats(1);
        k_reports.push(KIterReport {
            k,
            count_stats,
            raw_unitigs,
            raw_links,
            simplify_stats,
            final_unitigs: graph.alive_count(),
            final_links: graph.link_count(),
            total_bp: st.total_bp,
            n50: st.n50,
            gfa_overlaps_verified: verified,
            gfa_path,
            elapsed_secs: t_k.elapsed().as_secs_f64(),
        });

        let r = k_reports.last().expect("report pushed above");
        eprintln!(
            "[dbg-asm-rs] k={} solid_kmers={} gap_kmers={} raw_unitigs={} unitigs={} links={} bp={} n50={} wall={:.1}s",
            k, r.count_stats.solid_kmers, r.count_stats.gap_kmers, r.raw_unitigs, r.final_unitigs, r.final_links, r.total_bp, r.n50,
            r.elapsed_secs
        );

        prev_unitigs = graph.unitig_sequences();
        current_graph = Some(graph);
    }

    let mut final_graph = current_graph.expect("non-empty k_list produces a graph");

    let scaffold_stats = if cfg.enable_scaffold && reads.n_pairs > 0 {
        let (scaf_graph, scaf_stats) =
            resolve_and_scaffold(final_graph, reads, cfg.min_pe_links);
        final_graph = scaf_graph;
        scaf_stats
    } else {
        ScaffoldStats {
            pairs_total: reads.n_pairs,
            ..ScaffoldStats::default()
        }
    };

    let final_verified = final_graph.verify_gfa_overlaps().map_err(|e| {
        io::Error::new(
            io::ErrorKind::Other,
            format!("Final GFA overlap verification failed: {e}"),
        )
    })?;

    let assembly_stats = final_graph.compute_stats(cfg.min_contig);

    Ok(AssembleResult {
        graph: final_graph,
        k_reports,
        scaffold_stats,
        assembly_stats,
        gfa_overlaps_verified: final_verified,
        total_elapsed_secs: t_total.elapsed().as_secs_f64(),
    })
}
