//! End-to-end 100% pure-Rust MAG pipeline driver (`danaseq-rs mag-run`).

use crate::doctor::discover_binaries;
use crate::fasta::{
    compute_star_metrics, extract_bins_fasta, filter_fasta_min_len, read_contig2bin, StarMetrics,
};
use crate::json::{escape_str, format_opt_str, format_str_array};
use crate::markers::{tblout_to_markers_json, write_embedded_marker_sets};
use crate::process::{in_process_stage, run_stage, StageRecord};
use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};
use std::time::Instant;

/// Resolves the default crates workspace or flat binary directory from
/// `DANASEQ_RUST_ROOT`, `DANASEQ_BIN_DIR`, sibling binaries next to the running executable,
/// an ancestor workspace directory, or the current working directory.
pub fn default_crates_root() -> PathBuf {
    if let Ok(val) = std::env::var("DANASEQ_RUST_ROOT") {
        let trimmed = val.trim();
        if !trimmed.is_empty() {
            return PathBuf::from(trimmed);
        }
    }
    if let Ok(val) = std::env::var("DANASEQ_BIN_DIR") {
        let trimmed = val.trim();
        if !trimmed.is_empty() {
            return PathBuf::from(trimmed);
        }
    }
    if let Ok(exe) = std::env::current_exe() {
        if let Some(dir) = exe.parent() {
            if dir.join("orfcall-rs").is_file() || dir.join("metabat-rs").is_file() {
                return dir.to_path_buf();
            }
        }
        for anc in exe.ancestors().skip(1) {
            if anc.join("danaseq-rs").is_dir() || anc.join("orfcall-rs").is_dir() {
                return anc.to_path_buf();
            }
        }
    }
    PathBuf::from(".")
}

#[derive(Debug, Clone)]
pub struct MagRunConfig {
    pub fasta: PathBuf,
    pub depths: Option<PathBuf>,
    pub bams: Vec<PathBuf>,
    pub outdir: PathBuf,
    pub threads: usize,
    pub root: PathBuf,
    pub hmm_db: Option<PathBuf>,
    pub precomputed_markers: Option<PathBuf>,
    pub min_contig_len: usize,
    pub auto_code: bool,
    pub filter_euk: bool,
    pub euk_threshold: f64,
    pub fast4: bool,
    pub seed: u64,
}

fn require_bin(bins: &BTreeMap<String, PathBuf>, name: &str) -> Result<PathBuf, String> {
    bins.get(name)
        .cloned()
        .ok_or_else(|| format!("required pure-Rust binary '{}' not found", name))
}

fn resolve_hmm_db(explicit: Option<&Path>) -> Result<PathBuf, String> {
    if let Some(p) = explicit {
        if p.is_file() {
            return Ok(p.to_path_buf());
        }
        return Err(format!("HMM database not found: {}", p.display()));
    }
    if let Ok(env_p) = std::env::var("DANASEQ_HMM_DB") {
        let p = PathBuf::from(env_p);
        if p.is_file() {
            return Ok(p);
        }
    }
    Err(
        "CheckM1 207-marker HMM database not found; pass --hmm-db <domain_207.hmm> or set DANASEQ_HMM_DB"
            .to_string(),
    )
}

fn count_binned_contigs(tsv: &Path) -> usize {
    read_contig2bin(tsv).map(|m| m.len()).unwrap_or(0)
}

fn record_stage_or_fail(
    stages: &mut Vec<StageRecord>,
    rec: StageRecord,
    fatal: bool,
) -> Result<(), String> {
    eprintln!(
        "[danaseq-rs] stage={:<26} tool={:<16} status={:<6} wall={:>7.2}s peak_rss={:>7.1} MiB",
        rec.name, rec.tool, rec.status, rec.wall_sec, rec.peak_rss_mb
    );
    let failed = rec.exit_code != 0;
    let msg = format!(
        "stage '{}' ({}) failed with exit code {} (see {:?})",
        rec.name, rec.tool, rec.exit_code, rec.log_path
    );
    stages.push(rec);
    if failed && fatal {
        return Err(msg);
    }
    Ok(())
}

fn format_star_json(sm: Option<&StarMetrics>) -> String {
    let Some(s) = sm else {
        return "null".to_string();
    };
    format!(
        "{{\n      \"n_bins\": {},\n      \"contigs_total\": {},\n      \"contigs_binned\": {},\n      \"ctg_out_pct\": {:.4},\n      \"bp_total\": {},\n      \"bp_binned\": {},\n      \"bp_out_pct\": {:.4},\n      \"depth_proxy_out_pct\": {:.4}\n    }}",
        s.n_bins,
        s.contigs_total,
        s.contigs_binned,
        s.ctg_out_pct,
        s.bp_total,
        s.bp_binned,
        s.bp_out_pct,
        s.depth_proxy_out_pct
    )
}

fn write_trace_json(
    trace_path: &Path,
    cfg: &MagRunConfig,
    depths_used: &Path,
    hmm_used: Option<&Path>,
    total_wall_sec: f64,
    stages: &[StageRecord],
    binette_stars: Option<&StarMetrics>,
    magscot_stars: Option<&StarMetrics>,
    active_binners: &[String],
) -> Result<(), String> {
    let sum_stage_wall: f64 = stages.iter().map(|s| s.wall_sec).sum();
    let max_rss_kb: u64 = stages.iter().map(|s| s.peak_rss_kb).max().unwrap_or(0);
    let max_rss_mb: f64 = (max_rss_kb as f64) / 1024.0;
    let total_user_sec: f64 = stages.iter().map(|s| s.user_sec).sum();
    let total_sys_sec: f64 = stages.iter().map(|s| s.sys_sec).sum();

    let mut out = String::from("{\n");
    out.push_str("  \"pipeline\": \"danaseq-rs mag-run\",\n");
    out.push_str(&format!(
        "  \"version\": {},\n",
        escape_str(env!("CARGO_PKG_VERSION"))
    ));
    out.push_str(&format!("  \"threads\": {},\n", cfg.threads));
    out.push_str(&format!("  \"seed\": {},\n", cfg.seed));
    out.push_str(&format!("  \"filter_euk\": {},\n", cfg.filter_euk));
    if cfg.auto_code {
        out.push_str("  \"auto_code\": true,\n");
    }
    out.push_str(&format!("  \"fast4\": {},\n", cfg.fast4));
    out.push_str(&format!(
        "  \"binner_preset\": {},\n",
        escape_str(if cfg.fast4 { "fast4" } else { "default" })
    ));
    out.push_str(&format!(
        "  \"fasta\": {},\n",
        escape_str(&cfg.fasta.display().to_string())
    ));
    out.push_str(&format!(
        "  \"depths\": {},\n",
        escape_str(&depths_used.display().to_string())
    ));
    out.push_str(&format!(
        "  \"hmm_db\": {},\n",
        format_opt_str(hmm_used.map(|p| p.to_str().unwrap_or("")))
    ));
    out.push_str(&format!(
        "  \"outdir\": {},\n",
        escape_str(&cfg.outdir.display().to_string())
    ));
    out.push_str(&format!(
        "  \"binners_used\": {},\n",
        format_str_array(active_binners)
    ));
    out.push_str(&format!("  \"total_wall_sec\": {:.4},\n", total_wall_sec));
    out.push_str(&format!(
        "  \"sum_stage_wall_sec\": {:.4},\n",
        sum_stage_wall
    ));
    out.push_str(&format!("  \"total_user_sec\": {:.4},\n", total_user_sec));
    out.push_str(&format!("  \"total_sys_sec\": {:.4},\n", total_sys_sec));
    out.push_str(&format!("  \"peak_rss_kb\": {},\n", max_rss_kb));
    out.push_str(&format!("  \"peak_rss_mb\": {:.2},\n", max_rss_mb));
    out.push_str("  \"star_metrics\": {\n");
    out.push_str(&format!(
        "    \"binette_rs\": {},\n",
        format_star_json(binette_stars)
    ));
    out.push_str(&format!(
        "    \"magscot_rs\": {}\n",
        format_star_json(magscot_stars)
    ));
    out.push_str("  },\n");
    out.push_str("  \"stages\": [\n");
    for (i, st) in stages.iter().enumerate() {
        out.push_str("    {\n");
        out.push_str(&format!("      \"name\": {},\n", escape_str(&st.name)));
        out.push_str(&format!("      \"tool\": {},\n", escape_str(&st.tool)));
        out.push_str(&format!("      \"status\": {},\n", escape_str(&st.status)));
        out.push_str(&format!("      \"exit_code\": {},\n", st.exit_code));
        out.push_str(&format!("      \"wall_sec\": {:.4},\n", st.wall_sec));
        out.push_str(&format!("      \"user_sec\": {:.4},\n", st.user_sec));
        out.push_str(&format!("      \"sys_sec\": {:.4},\n", st.sys_sec));
        out.push_str(&format!("      \"peak_rss_kb\": {},\n", st.peak_rss_kb));
        out.push_str(&format!("      \"peak_rss_mb\": {:.2},\n", st.peak_rss_mb));
        out.push_str(&format!(
            "      \"log_path\": {},\n",
            format_opt_str(st.log_path.as_deref())
        ));
        out.push_str(&format!(
            "      \"note\": {},\n",
            format_opt_str(st.note.as_deref())
        ));
        out.push_str(&format!(
            "      \"command\": {}\n",
            format_str_array(&st.command)
        ));
        if i + 1 < stages.len() {
            out.push_str("    },\n");
        } else {
            out.push_str("    }\n");
        }
    }
    out.push_str("  ]\n}\n");

    fs::write(trace_path, out)
        .map_err(|e| format!("failed to write {}: {}", trace_path.display(), e))
}

/// Runs the 8-stage 100% pure-Rust MAG pipeline end-to-end.
pub fn run_mag_pipeline(cfg: &MagRunConfig) -> Result<(), String> {
    let t_total = Instant::now();
    fs::create_dir_all(&cfg.outdir)
        .map_err(|e| format!("failed to create {}: {}", cfg.outdir.display(), e))?;
    let logs_dir = cfg.outdir.join("logs");
    fs::create_dir_all(&logs_dir)
        .map_err(|e| format!("failed to create {}: {}", logs_dir.display(), e))?;

    let bins = discover_binaries(&cfg.root);
    let eukscreen_bin = require_bin(&bins, "eukscreen-rs")?;
    let orfcall_bin = require_bin(&bins, "orfcall-rs")?;
    let hmmscan_bin = require_bin(&bins, "hmmscan-rs")?;
    let metabat_bin = require_bin(&bins, "metabat-rs")?;
    let semibin_bin = require_bin(&bins, "semibin-rs")?;
    let comebin_bin = require_bin(&bins, "comebin-rs")?;
    let maxbin_bin = if cfg.fast4 {
        Some(require_bin(&bins, "maxbin-rs")?)
    } else {
        None
    };
    let vamb_bin = if cfg.fast4 {
        None
    } else {
        bins.get("vamb-rs").cloned()
    };
    let peel_bin = require_bin(&bins, "nclb-peel-rs")?;
    let binette_bin = require_bin(&bins, "binette-rs")?;
    let magscot_bin = require_bin(&bins, "magscot-rs")?;
    let checkm_bin = require_bin(&bins, "checkm-rs")?;
    let rrna_bin = require_bin(&bins, "rrna-sort-rs")?;
    let mge_bin = require_bin(&bins, "mge-scan-rs")?;
    let bgc_bin = require_bin(&bins, "bgc-defense-rs")?;
    let viz_bin = require_bin(&bins, "vizprep-rs")?;

    let mut stages: Vec<StageRecord> = Vec::new();
    let t_str = cfg.threads.to_string();
    let seed_str = cfg.seed.to_string();

    // Stage 0 (optional): Compute depths.txt from BAMs via covdepth-rs if --depths omitted.
    let depths_path = if let Some(ref d) = cfg.depths {
        d.clone()
    } else if !cfg.bams.is_empty() {
        let covdepth_bin = require_bin(&bins, "covdepth-rs")?;
        let d_out = cfg.outdir.join("00_depths/depths.txt");
        if let Some(p) = d_out.parent() {
            fs::create_dir_all(p).map_err(|e| e.to_string())?;
        }
        let mut args = vec![
            "-o".to_string(),
            d_out.display().to_string(),
            "--threads".to_string(),
            t_str.clone(),
        ];
        for bam in &cfg.bams {
            args.push(bam.display().to_string());
        }
        let rec = run_stage(
            "00_covdepth",
            "covdepth-rs",
            &covdepth_bin,
            &args,
            &logs_dir.join("00_covdepth.log"),
        )?;
        record_stage_or_fail(&mut stages, rec, true)?;
        d_out
    } else {
        return Err("either --depths <depths.txt> or --bams <bam...> must be provided".to_string());
    };

    // Stage 1: Eukaryotic & organelle contig triage (eukscreen-rs).
    let s1_dir = cfg.outdir.join("01_eukscreen");
    let s1_split = s1_dir.join("split");
    fs::create_dir_all(&s1_dir).map_err(|e| e.to_string())?;
    let tiara_tsv = s1_dir.join("tiara_out.tsv");
    let s1_args = vec![
        "-i".to_string(),
        cfg.fasta.display().to_string(),
        "--depths".to_string(),
        depths_path.display().to_string(),
        "-o".to_string(),
        tiara_tsv.display().to_string(),
        "--split-fasta".to_string(),
        s1_split.display().to_string(),
        "--euk-threshold".to_string(),
        format!("{:.3}", cfg.euk_threshold),
        "-t".to_string(),
        t_str.clone(),
    ];
    let rec = run_stage(
        "01_eukscreen",
        "eukscreen-rs",
        &eukscreen_bin,
        &s1_args,
        &logs_dir.join("01_eukscreen.log"),
    )?;
    record_stage_or_fail(&mut stages, rec, true)?;

    // Select downstream prokaryotic assembly (either eukscreen-filtered prok.fa or full assembly).
    let active_fasta = if cfg.filter_euk && s1_split.join("prok.fa").is_file() {
        s1_split.join("prok.fa")
    } else {
        cfg.fasta.clone()
    };

    // Stage 2: Prokaryotic gene calling on >=1kb contigs (orfcall-rs).
    let s2_dir = cfg.outdir.join("02_orfcall");
    fs::create_dir_all(&s2_dir).map_err(|e| e.to_string())?;
    let contigs_1kb = s2_dir.join("contigs_1kb.fa");
    let t_filt = Instant::now();
    let (kept_n, kept_bp, tot_n, _tot_bp) =
        filter_fasta_min_len(&active_fasta, &contigs_1kb, cfg.min_contig_len)?;
    let orf_input = if kept_n == tot_n {
        let _ = fs::remove_file(&contigs_1kb);
        active_fasta.clone()
    } else {
        let rec = in_process_stage(
            "02a_filter_1kb",
            "danaseq-rs",
            t_filt.elapsed().as_secs_f64(),
            Some(format!(
                "kept {}/{} contigs ({} bp) >= {} bp",
                kept_n, tot_n, kept_bp, cfg.min_contig_len
            )),
        );
        record_stage_or_fail(&mut stages, rec, true)?;
        contigs_1kb
    };

    let proteins_faa = s2_dir.join("proteins.faa");
    let genes_gff = s2_dir.join("genes.gff3");
    let mut s2_args = vec![
        "-i".to_string(),
        orf_input.display().to_string(),
        "-a".to_string(),
        proteins_faa.display().to_string(),
        "-o".to_string(),
        genes_gff.display().to_string(),
        "-t".to_string(),
        t_str.clone(),
    ];
    if cfg.auto_code {
        s2_args.push("--auto-code".to_string());
    }
    let rec = run_stage(
        "02_orfcall",
        "orfcall-rs",
        &orfcall_bin,
        &s2_args,
        &logs_dir.join("02_orfcall.log"),
    )?;
    record_stage_or_fail(&mut stages, rec, true)?;

    // Stage 3: CheckM1 207-marker Profile HMM search (hmmscan-rs) + markers.json export.
    let s3_dir = cfg.outdir.join("03_hmmscan");
    fs::create_dir_all(&s3_dir).map_err(|e| e.to_string())?;
    let marker_sets_path = s3_dir.join("marker_sets.json");
    write_embedded_marker_sets(&marker_sets_path)?;

    let markers_tbl = s3_dir.join("markers.tbl");
    let markers_json = s3_dir.join("markers.json");
    let hmm_db_used: Option<PathBuf>;

    if let Some(ref pre_markers) = cfg.precomputed_markers {
        hmm_db_used = None;
        fs::copy(pre_markers, &markers_json).map_err(|e| {
            format!(
                "failed to copy precomputed markers {}: {}",
                pre_markers.display(),
                e
            )
        })?;
    } else {
        let hmm_db = resolve_hmm_db(cfg.hmm_db.as_deref())?;
        let hmm_stats_json = s3_dir.join("hmmscan_stats.json");
        let s3_args = vec![
            "search".to_string(),
            hmm_db.display().to_string(),
            proteins_faa.display().to_string(),
            "--cut_tc".to_string(),
            "--tblout".to_string(),
            markers_tbl.display().to_string(),
            "--json".to_string(),
            hmm_stats_json.display().to_string(),
            "--threads".to_string(),
            t_str.clone(),
        ];
        let rec = run_stage(
            "03_hmmscan",
            "hmmscan-rs",
            &hmmscan_bin,
            &s3_args,
            &logs_dir.join("03_hmmscan.log"),
        )?;
        record_stage_or_fail(&mut stages, rec, true)?;
        hmm_db_used = Some(hmm_db);

        let t_conv = Instant::now();
        let conv_stats = tblout_to_markers_json(&markers_tbl, &markers_json, 1e-5)?;
        let rec = in_process_stage(
            "03b_markers_json",
            "danaseq-rs",
            t_conv.elapsed().as_secs_f64(),
            Some(format!(
                "rows={} proteins={} contigs={} marker_entries={}",
                conv_stats.total_rows,
                conv_stats.matched_proteins,
                conv_stats.contigs_with_markers,
                conv_stats.total_marker_entries
            )),
        );
        record_stage_or_fail(&mut stages, rec, true)?;
    }

    // Stage 4: Pure-Rust multi-binner suite (`--fast4`: metabat + semibin + comebin + maxbin --markers;
    // default: metabat + semibin + comebin + vamb).
    let s4_dir = cfg.outdir.join("04_binners");
    fs::create_dir_all(&s4_dir).map_err(|e| e.to_string())?;

    let mut binner_outputs: Vec<(String, PathBuf)> = Vec::new();

    // 4a. metabat-rs
    let metabat_tsv = s4_dir.join("metabat_rs.tsv");
    let metabat_args = vec![
        "-i".to_string(),
        orf_input.display().to_string(),
        "-a".to_string(),
        depths_path.display().to_string(),
        "-o".to_string(),
        metabat_tsv.display().to_string(),
        "-t".to_string(),
        t_str.clone(),
        "--seed".to_string(),
        seed_str.clone(),
    ];
    let rec = run_stage(
        "04a_metabat_rs",
        "metabat-rs",
        &metabat_bin,
        &metabat_args,
        &logs_dir.join("04a_metabat_rs.log"),
    )?;
    record_stage_or_fail(&mut stages, rec, true)?;
    if count_binned_contigs(&metabat_tsv) > 0 {
        binner_outputs.push(("metabat_rs".to_string(), metabat_tsv));
    }

    // 4b. semibin-rs v0.2
    let semibin_tsv = s4_dir.join("semibin_rs.tsv");
    let semibin_args = vec![
        "--fasta".to_string(),
        orf_input.display().to_string(),
        "--depths".to_string(),
        depths_path.display().to_string(),
        "--markers".to_string(),
        markers_json.display().to_string(),
        "--out".to_string(),
        semibin_tsv.display().to_string(),
        "--threads".to_string(),
        t_str.clone(),
        "--seed".to_string(),
        seed_str.clone(),
    ];
    let rec = run_stage(
        "04b_semibin_rs",
        "semibin-rs",
        &semibin_bin,
        &semibin_args,
        &logs_dir.join("04b_semibin_rs.log"),
    )?;
    record_stage_or_fail(&mut stages, rec, true)?;
    if count_binned_contigs(&semibin_tsv) > 0 {
        binner_outputs.push(("semibin_rs".to_string(), semibin_tsv));
    }

    // 4c. comebin-rs
    let comebin_tsv = s4_dir.join("comebin_rs.tsv");
    let comebin_args = vec![
        "--fasta".to_string(),
        orf_input.display().to_string(),
        "--depths".to_string(),
        depths_path.display().to_string(),
        "--markers".to_string(),
        markers_json.display().to_string(),
        "-o".to_string(),
        comebin_tsv.display().to_string(),
        "--threads".to_string(),
        t_str.clone(),
        "--seed".to_string(),
        seed_str.clone(),
    ];
    let rec = run_stage(
        "04c_comebin_rs",
        "comebin-rs",
        &comebin_bin,
        &comebin_args,
        &logs_dir.join("04c_comebin_rs.log"),
    )?;
    record_stage_or_fail(&mut stages, rec, true)?;
    if count_binned_contigs(&comebin_tsv) > 0 {
        binner_outputs.push(("comebin_rs".to_string(), comebin_tsv));
    }

    // 4d. Fourth binner: marker-guided maxbin-rs (`--fast4`) or vamb-rs (default when compiled).
    if let Some(ref maxbin_path) = maxbin_bin {
        let maxbin_tsv = s4_dir.join("maxbin_rs.tsv");
        let maxbin_args = vec![
            "--fasta".to_string(),
            orf_input.display().to_string(),
            "--depths".to_string(),
            depths_path.display().to_string(),
            "--markers".to_string(),
            markers_json.display().to_string(),
            "-o".to_string(),
            maxbin_tsv.display().to_string(),
            "--threads".to_string(),
            t_str.clone(),
            "--seed".to_string(),
            seed_str.clone(),
        ];
        let rec = run_stage(
            "04d_maxbin_rs",
            "maxbin-rs",
            maxbin_path,
            &maxbin_args,
            &logs_dir.join("04d_maxbin_rs.log"),
        )?;
        record_stage_or_fail(&mut stages, rec, true)?;
        if count_binned_contigs(&maxbin_tsv) > 0 {
            binner_outputs.push(("maxbin_rs".to_string(), maxbin_tsv));
        }
    } else if let Some(ref vamb_path) = vamb_bin {
        let vamb_tsv = s4_dir.join("vamb_rs.tsv");
        let vamb_args = vec![
            "--fasta".to_string(),
            orf_input.display().to_string(),
            "--depths".to_string(),
            depths_path.display().to_string(),
            "--markers".to_string(),
            markers_json.display().to_string(),
            "-o".to_string(),
            vamb_tsv.display().to_string(),
            "--threads".to_string(),
            t_str.clone(),
            "--seed".to_string(),
            seed_str.clone(),
        ];
        let rec = run_stage(
            "04d_vamb_rs",
            "vamb-rs",
            vamb_path,
            &vamb_args,
            &logs_dir.join("04d_vamb_rs.log"),
        )?;
        record_stage_or_fail(&mut stages, rec, true)?;
        if count_binned_contigs(&vamb_tsv) > 0 {
            binner_outputs.push(("vamb_rs".to_string(), vamb_tsv));
        }
    }

    if binner_outputs.is_empty() {
        return Err("all pure-Rust binners produced zero binned contigs".to_string());
    }
    let active_binner_names: Vec<String> = binner_outputs.iter().map(|(n, _)| n.clone()).collect();

    // Stage 5: Pre-ensemble chimera peeling (nclb-peel-rs --mode full) on each binner.
    let s5_dir = cfg.outdir.join("05_peel");
    fs::create_dir_all(&s5_dir).map_err(|e| e.to_string())?;
    let mut peeled_outputs: Vec<(String, PathBuf)> = Vec::new();

    for (bname, btsv) in &binner_outputs {
        let peeled_tsv = s5_dir.join(format!("{}_peeled.tsv", bname));
        let peel_report = s5_dir.join(format!("{}_report.json", bname));
        let peel_args = vec![
            "--fasta".to_string(),
            orf_input.display().to_string(),
            "--depths".to_string(),
            depths_path.display().to_string(),
            "--markers".to_string(),
            markers_json.display().to_string(),
            "--marker-sets".to_string(),
            marker_sets_path.display().to_string(),
            "--bins".to_string(),
            btsv.display().to_string(),
            "--mode".to_string(),
            "full".to_string(),
            "--threads".to_string(),
            t_str.clone(),
            "--seed".to_string(),
            seed_str.clone(),
            "-o".to_string(),
            peeled_tsv.display().to_string(),
            "--report".to_string(),
            peel_report.display().to_string(),
        ];
        let stage_name = format!("05_peel_{}", bname);
        let rec = run_stage(
            &stage_name,
            "nclb-peel-rs",
            &peel_bin,
            &peel_args,
            &logs_dir.join(format!("{}.log", stage_name)),
        )?;
        record_stage_or_fail(&mut stages, rec, true)?;
        if count_binned_contigs(&peeled_tsv) > 0 {
            peeled_outputs.push((bname.clone(), peeled_tsv));
        }
    }

    if peeled_outputs.is_empty() {
        peeled_outputs = binner_outputs.clone();
    }

    // Stage 6: Consensus synthesis (binette-rs AND magscot-rs).
    let s6_dir = cfg.outdir.join("06_consensus");
    fs::create_dir_all(&s6_dir).map_err(|e| e.to_string())?;

    // 6a. binette-rs
    let binette_tsv = s6_dir.join("binette_rs.tsv");
    let binette_summary = s6_dir.join("binette_rs_summary.tsv");
    let mut binette_args = vec![
        "--contigs-meta".to_string(),
        orf_input.display().to_string(),
        "--markers".to_string(),
        markers_json.display().to_string(),
        "--marker-sets".to_string(),
        marker_sets_path.display().to_string(),
        "--binners".to_string(),
    ];
    for (_name, path) in &peeled_outputs {
        binette_args.push(path.display().to_string());
    }
    binette_args.push("--out".to_string());
    binette_args.push(binette_tsv.display().to_string());
    binette_args.push("--summary-tsv".to_string());
    binette_args.push(binette_summary.display().to_string());

    let rec = run_stage(
        "06a_binette_rs",
        "binette-rs",
        &binette_bin,
        &binette_args,
        &logs_dir.join("06a_binette_rs.log"),
    )?;
    record_stage_or_fail(&mut stages, rec, true)?;

    // 6b. magscot-rs consensus
    let magscot_tsv = s6_dir.join("magscot_rs.tsv");
    let magscot_summary = s6_dir.join("magscot_rs_summary.tsv");
    let bins_spec: String = peeled_outputs
        .iter()
        .map(|(n, p)| format!("{}={}", n, p.display()))
        .collect::<Vec<_>>()
        .join(",");
    let magscot_args = vec![
        "consensus".to_string(),
        "--bins".to_string(),
        bins_spec,
        "--markers".to_string(),
        markers_json.display().to_string(),
        "--marker-sets".to_string(),
        marker_sets_path.display().to_string(),
        "--fasta".to_string(),
        orf_input.display().to_string(),
        "-o".to_string(),
        magscot_tsv.display().to_string(),
        "--summary".to_string(),
        magscot_summary.display().to_string(),
        "--refine".to_string(),
        "--threads".to_string(),
        t_str.clone(),
    ];
    let rec = run_stage(
        "06b_magscot_rs",
        "magscot-rs",
        &magscot_bin,
        &magscot_args,
        &logs_dir.join("06b_magscot_rs.log"),
    )?;
    record_stage_or_fail(&mut stages, rec, true)?;

    // 6c. Extract per-bin FASTA files for binette_rs and magscot_rs.
    let t_ext = Instant::now();
    let binette_bins_dir = s6_dir.join("binette_rs_bins");
    let magscot_bins_dir = s6_dir.join("magscot_rs_bins");
    let (n_bin_b, n_ctg_b, bp_b) =
        extract_bins_fasta(&cfg.fasta, &binette_tsv, &binette_bins_dir)?;
    let (n_bin_m, n_ctg_m, bp_m) =
        extract_bins_fasta(&cfg.fasta, &magscot_tsv, &magscot_bins_dir)?;
    let rec = in_process_stage(
        "06c_extract_bins",
        "danaseq-rs",
        t_ext.elapsed().as_secs_f64(),
        Some(format!(
            "binette_rs: {} bins ({} contigs, {} bp); magscot_rs: {} bins ({} contigs, {} bp)",
            n_bin_b, n_ctg_b, bp_b, n_bin_m, n_ctg_m, bp_m
        )),
    );
    record_stage_or_fail(&mut stages, rec, true)?;

    // Stage 7: Fast QC + MIMAG rRNA/tRNA (checkm-rs --mimag + rrna-sort-rs scan).
    let s7_dir = cfg.outdir.join("07_qc");
    fs::create_dir_all(&s7_dir).map_err(|e| e.to_string())?;
    let checkm_out_dir = s7_dir.join("checkm_rs");
    let checkm_report = checkm_out_dir.join("quality_report.tsv");
    let mimag_gff = s7_dir.join("mimag_rna.gff3");

    if n_bin_b > 0 {
        let s7a_args = vec![
            "--bins-dir".to_string(),
            binette_bins_dir.display().to_string(),
            "--markers".to_string(),
            markers_json.display().to_string(),
            "--marker-sets".to_string(),
            marker_sets_path.display().to_string(),
            "--mimag".to_string(),
            "--rna-gff".to_string(),
            mimag_gff.display().to_string(),
            "--out-dir".to_string(),
            checkm_out_dir.display().to_string(),
            "--threads".to_string(),
            t_str.clone(),
        ];
        let rec = run_stage(
            "07a_checkm_rs",
            "checkm-rs",
            &checkm_bin,
            &s7a_args,
            &logs_dir.join("07a_checkm_rs.log"),
        )?;
        record_stage_or_fail(&mut stages, rec, true)?;

        let s7b_args = vec![
            "scan".to_string(),
            binette_bins_dir.display().to_string(),
            "--gff".to_string(),
            s7_dir.join("rrna_scan.gff3").display().to_string(),
            "--summary-json".to_string(),
            s7_dir.join("rrna_summary.json").display().to_string(),
            "--genes-tsv".to_string(),
            s7_dir.join("rrna_genes.tsv").display().to_string(),
            "--contigs-tsv".to_string(),
            s7_dir.join("rrna_contigs.tsv").display().to_string(),
            "-t".to_string(),
            t_str.clone(),
        ];
        let rec = run_stage(
            "07b_rrna_sort_rs",
            "rrna-sort-rs",
            &rrna_bin,
            &s7b_args,
            &logs_dir.join("07b_rrna_sort_rs.log"),
        )?;
        record_stage_or_fail(&mut stages, rec, true)?;
    }

    // Stage 8: MGE + BGC/Defense + Viz JSON (mge-scan-rs, bgc-defense-rs, vizprep-rs).
    let s8_dir = cfg.outdir.join("08_downstream");
    fs::create_dir_all(&s8_dir).map_err(|e| e.to_string())?;

    // 8a. mge-scan-rs classify
    let mge_args = vec![
        "classify".to_string(),
        "-i".to_string(),
        orf_input.display().to_string(),
        "--gff".to_string(),
        genes_gff.display().to_string(),
        "--depths".to_string(),
        depths_path.display().to_string(),
        "-o".to_string(),
        s8_dir.join("mge_classify.tsv").display().to_string(),
        "--provirus-out".to_string(),
        s8_dir.join("mge_provirus.tsv").display().to_string(),
        "-t".to_string(),
        t_str.clone(),
    ];
    let rec = run_stage(
        "08a_mge_scan_rs",
        "mge-scan-rs",
        &mge_bin,
        &mge_args,
        &logs_dir.join("08a_mge_scan_rs.log"),
    )?;
    record_stage_or_fail(&mut stages, rec, true)?;

    // 8b. bgc-defense-rs
    let mut bgc_args = vec![
        "--gff".to_string(),
        genes_gff.display().to_string(),
        "--bins".to_string(),
        binette_tsv.display().to_string(),
        "--outdir".to_string(),
        s8_dir.join("bgc_defense").display().to_string(),
        "--threads".to_string(),
        t_str.clone(),
    ];
    if markers_tbl.is_file() {
        bgc_args.push("--hmm".to_string());
        bgc_args.push(markers_tbl.display().to_string());
    }
    let rec = run_stage(
        "08b_bgc_defense_rs",
        "bgc-defense-rs",
        &bgc_bin,
        &bgc_args,
        &logs_dir.join("08b_bgc_defense_rs.log"),
    )?;
    record_stage_or_fail(&mut stages, rec, true)?;

    // 8c. vizprep-rs mag-viz
    let viz_out_dir = s8_dir.join("viz");
    let mut viz_args = vec![
        "mag-viz".to_string(),
        "--results".to_string(),
        cfg.outdir.display().to_string(),
        "--output".to_string(),
        viz_out_dir.display().to_string(),
        "--fasta".to_string(),
        cfg.fasta.display().to_string(),
        "--depths".to_string(),
        depths_path.display().to_string(),
        "--bins".to_string(),
        format!("binette_rs={}", binette_tsv.display()),
        "--bins".to_string(),
        format!("magscot_rs={}", magscot_tsv.display()),
        "--primary-binner".to_string(),
        "binette_rs".to_string(),
        "-t".to_string(),
        t_str.clone(),
    ];
    if checkm_report.is_file() {
        viz_args.push("--checkm2".to_string());
        viz_args.push(checkm_report.display().to_string());
    }
    let rec = run_stage(
        "08c_vizprep_rs",
        "vizprep-rs",
        &viz_bin,
        &viz_args,
        &logs_dir.join("08c_vizprep_rs.log"),
    )?;
    record_stage_or_fail(&mut stages, rec, true)?;

    // Compute unbinned star-metrics over the original >=1kb assembly + depths.txt.
    let binette_stars =
        compute_star_metrics(&cfg.fasta, Some(&depths_path), &binette_tsv, cfg.min_contig_len as u64)
            .ok();
    let magscot_stars =
        compute_star_metrics(&cfg.fasta, Some(&depths_path), &magscot_tsv, cfg.min_contig_len as u64)
            .ok();

    let total_wall_sec = t_total.elapsed().as_secs_f64();
    let trace_path = cfg.outdir.join("pipeline_trace.json");
    write_trace_json(
        &trace_path,
        cfg,
        &depths_path,
        hmm_db_used.as_deref(),
        total_wall_sec,
        &stages,
        binette_stars.as_ref(),
        magscot_stars.as_ref(),
        &active_binner_names,
    )?;

    let peak_rss_mb = stages
        .iter()
        .map(|s| s.peak_rss_mb)
        .fold(0.0f64, f64::max);
    eprintln!(
        "[danaseq-rs] DONE in {:.2}s wall | peak stage RSS {:.1} MiB | trace: {}",
        total_wall_sec,
        peak_rss_mb,
        trace_path.display()
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn trace_records_auto_code_only_when_requested() {
        let root = std::env::temp_dir().join(format!("danaseq-trace-{}", std::process::id()));
        let _ = fs::remove_dir_all(&root);
        fs::create_dir_all(&root).unwrap();
        let path = root.join("trace.json");
        let mut cfg = MagRunConfig {
            fasta: "input.fa".into(),
            depths: None,
            bams: vec![],
            outdir: root.clone(),
            threads: 1,
            root: root.clone(),
            hmm_db: None,
            precomputed_markers: None,
            min_contig_len: 1,
            auto_code: false,
            filter_euk: false,
            euk_threshold: 0.5,
            fast4: false,
            seed: 42,
        };
        let trace = |cfg: &MagRunConfig| {
            write_trace_json(&path, cfg, Path::new("depths.tsv"), None, 0.0, &[], None, None, &[])
                .unwrap();
            fs::read_to_string(&path).unwrap()
        };
        let default = trace(&cfg);
        assert!(!default.contains("auto_code"));
        cfg.auto_code = true;
        let auto = trace(&cfg);
        let field = "  \"auto_code\": true,\n";
        assert!(auto.contains(field));
        assert_eq!(auto.replacen(field, "", 1), default);
        let _ = fs::remove_dir_all(&root);
    }
}
