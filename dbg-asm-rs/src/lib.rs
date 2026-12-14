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

use crate::count::{count_solid_kmers, CountStats};
use crate::fastq::ReadStore;
use crate::graph::{compact_from_kmers, AssemblyStats, UnitigGraph};
use crate::kmer::{Kmer, Kmer128, Kmer256, Kmer64};
use crate::scaffold::{resolve_and_scaffold, ScaffoldStats};
use crate::simplify::{simplify_graph, SimplifyStats};

#[derive(Debug, Clone)]
pub struct AssembleConfig {
    pub k_list: Vec<usize>,
    pub min_count: u32,
    pub min_contig: usize,
    pub threads: usize,
    pub min_pe_links: usize,
    pub enable_scaffold: bool,
    pub keep_all_k_gfa: Option<PathBuf>,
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

fn build_and_simplify_k<K: Kmer>(
    reads: &ReadStore,
    prev_unitigs: &[Vec<u8>],
    k: usize,
    min_count: u32,
    threads: usize,
) -> (UnitigGraph, CountStats, usize, usize, SimplifyStats) {
    let (mut table, count_stats) = count_solid_kmers::<K>(reads, prev_unitigs, k, min_count, threads);
    let raw_graph = compact_from_kmers(&mut table, k);
    drop(table);
    let raw_unitigs = raw_graph.alive_count();
    let raw_links = raw_graph.link_count();
    let (simplified, simplify_stats) = simplify_graph(raw_graph);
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
        let (graph, count_stats, raw_unitigs, raw_links, simplify_stats) = if k <= 31 {
            build_and_simplify_k::<Kmer64>(reads, &prev_unitigs, k, cfg.min_count, cfg.threads)
        } else if k <= 63 {
            build_and_simplify_k::<Kmer128>(reads, &prev_unitigs, k, cfg.min_count, cfg.threads)
        } else {
            build_and_simplify_k::<Kmer256>(reads, &prev_unitigs, k, cfg.min_count, cfg.threads)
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
