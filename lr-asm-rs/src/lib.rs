//! `lr-asm-rs`: Zero-dependency pure-Rust minimizer-space multi-k' de Bruijn graph
//! long-read metagenomic assembler (metaMDBG essence) with GFA v1.0 output and
//! circular genome detection.

pub mod gz;
pub mod mdbg;
pub mod minimizer;
pub mod reconstruct;
pub mod seq;

use std::io;
use std::path::PathBuf;
use std::time::Instant;

use crate::mdbg::{run_pass2, Pass2Result};
use crate::minimizer::{run_pass1, Pass1Result};
use crate::reconstruct::{run_pass3, Pass3Result};

/// Full assembler configuration.
#[derive(Clone, Debug)]
pub struct AsmConfig {
    pub input_path: PathBuf,
    pub out_dir: PathBuf,
    pub min_l: usize,
    pub density: f64,
    pub k_list: Vec<usize>,
    pub min_abund: u32,
    pub min_contig: usize,
    pub threads: usize,
    pub enable_healing: bool,
}

impl Default for AsmConfig {
    fn default() -> Self {
        Self {
            input_path: PathBuf::new(),
            out_dir: PathBuf::from("lr_asm_out"),
            min_l: 13,
            density: 0.005,
            k_list: vec![8, 15, 25],
            min_abund: 2,
            min_contig: 2000,
            threads: 2,
            enable_healing: true,
        }
    }
}

/// Complete assembly run report including timing and per-pass statistics.
#[derive(Clone, Debug)]
pub struct AsmReport {
    pub pass1: Pass1Result,
    pub pass2: Pass2Result,
    pub pass3: Pass3Result,
    pub pass1_secs: f64,
    pub pass2_secs: f64,
    pub pass3_secs: f64,
    pub total_secs: f64,
}

/// Executes the complete 3-pass MDBG assembly pipeline.
pub fn assemble(cfg: &AsmConfig) -> io::Result<AsmReport> {
    let t_total = Instant::now();

    let t1 = Instant::now();
    let pass1 = run_pass1(
        &cfg.input_path,
        cfg.min_l,
        cfg.density,
        cfg.min_abund,
        cfg.threads,
        cfg.enable_healing,
    )?;
    let pass1_secs = t1.elapsed().as_secs_f64();

    let t2 = Instant::now();
    let pass2 = run_pass2(&pass1.read_mins, &cfg.k_list, cfg.min_abund);
    let pass2_secs = t2.elapsed().as_secs_f64();

    let t3 = Instant::now();
    let pass3 = run_pass3(
        &cfg.input_path,
        &cfg.out_dir,
        &pass1.read_mins,
        &pass1.solid_codes,
        &pass2,
        cfg.min_l,
        cfg.min_contig,
        cfg.threads,
    )?;
    let pass3_secs = t3.elapsed().as_secs_f64();

    let total_secs = t_total.elapsed().as_secs_f64();
    Ok(AsmReport {
        pass1,
        pass2,
        pass3,
        pass1_secs,
        pass2_secs,
        pass3_secs,
        total_secs,
    })
}

/// Formats an `AsmReport` as pretty-printed JSON with zero external dependencies.
pub fn format_stats_json(cfg: &AsmConfig, rep: &AsmReport) -> String {
    let mut s = String::with_capacity(2048);
    s.push_str("{\n");
    s.push_str(&format!(
        "  \"input\": \"{}\",\n",
        escape_json(&cfg.input_path.to_string_lossy())
    ));
    s.push_str(&format!(
        "  \"out_dir\": \"{}\",\n",
        escape_json(&cfg.out_dir.to_string_lossy())
    ));
    s.push_str("  \"params\": {\n");
    s.push_str(&format!("    \"min_l\": {},\n", cfg.min_l));
    s.push_str(&format!("    \"density\": {},\n", cfg.density));
    let k_str: Vec<String> = cfg.k_list.iter().map(|k| k.to_string()).collect();
    s.push_str(&format!("    \"k_list\": [{}],\n", k_str.join(", ")));
    s.push_str(&format!("    \"min_abund\": {},\n", cfg.min_abund));
    s.push_str(&format!("    \"min_contig\": {},\n", cfg.min_contig));
    s.push_str(&format!("    \"threads\": {}\n", cfg.threads));
    s.push_str("  },\n");
    s.push_str("  \"reads\": {\n");
    s.push_str(&format!("    \"count\": {},\n", rep.pass1.num_reads));
    s.push_str(&format!("    \"total_bp\": {},\n", rep.pass1.total_bp));
    s.push_str(&format!(
        "    \"raw_minimizers\": {},\n",
        rep.pass1.raw_min_occurrences
    ));
    s.push_str(&format!(
        "    \"solid_minimizers\": {},\n",
        rep.pass1.solid_min_occurrences
    ));
    s.push_str(&format!(
        "    \"distinct_solid_minimizers\": {},\n",
        rep.pass1.solid_codes.len()
    ));
    s.push_str(&format!(
        "    \"healed_insertions\": {}\n",
        rep.pass1.healed_insertions
    ));
    s.push_str("  },\n");
    s.push_str("  \"k_passes\": [\n");
    for (idx, p) in rep.pass2.pass_stats.iter().enumerate() {
        s.push_str("    {\n");
        s.push_str(&format!("      \"k\": {},\n", p.k));
        s.push_str(&format!("      \"solid_kmers\": {},\n", p.solid_kmers));
        s.push_str(&format!("      \"initial_unitigs\": {},\n", p.initial_unitigs));
        s.push_str(&format!("      \"final_unitigs\": {},\n", p.final_unitigs));
        s.push_str(&format!("      \"circular_unitigs\": {},\n", p.circular_unitigs));
        s.push_str(&format!("      \"tips_clipped\": {},\n", p.tips_clipped));
        s.push_str(&format!("      \"bubbles_popped\": {},\n", p.bubbles_popped));
        s.push_str(&format!("      \"local_filtered\": {}\n", p.local_filtered));
        if idx + 1 < rep.pass2.pass_stats.len() {
            s.push_str("    },\n");
        } else {
            s.push_str("    }\n");
        }
    }
    s.push_str("  ],\n");
    s.push_str("  \"assembly\": {\n");
    s.push_str(&format!("    \"contigs\": {},\n", rep.pass3.contigs.len()));
    s.push_str(&format!("    \"total_bp\": {},\n", rep.pass3.total_bp));
    s.push_str(&format!("    \"n50\": {},\n", rep.pass3.n50));
    s.push_str(&format!("    \"max_contig\": {},\n", rep.pass3.max_contig));
    s.push_str(&format!(
        "    \"circular_contigs\": {},\n",
        rep.pass3.circular_contigs
    ));
    s.push_str(&format!("    \"gfa_links\": {},\n", rep.pass3.gfa_links));
    s.push_str(&format!("    \"needed_edges\": {},\n", rep.pass3.needed_edges));
    s.push_str(&format!(
        "    \"fallback_edges\": {}\n",
        rep.pass3.fallback_edges
    ));
    s.push_str("  },\n");
    s.push_str("  \"timing_secs\": {\n");
    s.push_str(&format!("    \"pass1\": {:.4},\n", rep.pass1_secs));
    s.push_str(&format!("    \"pass2\": {:.4},\n", rep.pass2_secs));
    s.push_str(&format!("    \"pass3\": {:.4},\n", rep.pass3_secs));
    s.push_str(&format!("    \"total\": {:.4}\n", rep.total_secs));
    s.push_str("  }\n");
    s.push_str("}\n");
    s
}

fn escape_json(raw: &str) -> String {
    let mut out = String::with_capacity(raw.len());
    for ch in raw.chars() {
        match ch {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c => out.push(c),
        }
    }
    out
}
