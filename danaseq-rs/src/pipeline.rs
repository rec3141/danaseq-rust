//! End-to-end 100% pure-Rust MAG pipeline driver (`danaseq-rs mag-run`).

use crate::doctor::discover_binaries;
use crate::fasta::{
    compute_star_metrics, extract_bins_fasta_protected, filter_fasta_min_len, read_contig2bin,
    StarMetrics,
};
use crate::json::{escape_str, format_opt_str, format_str_array};
use crate::markers::{tblout_to_markers_json, write_embedded_marker_sets};
use crate::process::{run_stage, InProcessTimer, StageRecord};
use std::collections::BTreeMap;
use std::fs;
use std::os::unix::fs::MetadataExt;
use std::path::{Component, Path, PathBuf};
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

fn normalize_lexical(path: &Path) -> PathBuf {
    let mut out = PathBuf::new();
    for comp in path.components() {
        match comp {
            Component::CurDir => {}
            Component::ParentDir => {
                if !out.pop() {
                    out.push(comp.as_os_str());
                }
            }
            other => out.push(other.as_os_str()),
        }
    }
    out
}

/// Resolves `path` by canonicalizing its deepest existing ancestor and appending remaining
/// lexical components, following symlinks on all existing components including the leaf.
fn resolve_path_follow(path: &Path) -> PathBuf {
    let abs = if path.is_absolute() {
        path.to_path_buf()
    } else if let Ok(cwd) = std::env::current_dir() {
        cwd.join(path)
    } else {
        path.to_path_buf()
    };
    if let Ok(canon) = fs::canonicalize(&abs) {
        return canon;
    }
    let norm = normalize_lexical(&abs);
    let mut cur = norm.as_path();
    let mut tail = Vec::new();
    while !cur.exists() {
        if let Some(name) = cur.file_name() {
            tail.push(name.to_os_string());
        }
        match cur.parent() {
            Some(parent) if parent != cur => cur = parent,
            _ => break,
        }
    }
    let mut base = fs::canonicalize(cur).unwrap_or_else(|_| cur.to_path_buf());
    for seg in tail.into_iter().rev() {
        base.push(seg);
    }
    normalize_lexical(&base)
}

/// Resolves the directory entry location of `path` by canonicalizing its parent directory
/// without following a symlink at the leaf component.
fn canonical_entry_path(path: &Path) -> PathBuf {
    let abs = if path.is_absolute() {
        path.to_path_buf()
    } else if let Ok(cwd) = std::env::current_dir() {
        cwd.join(path)
    } else {
        path.to_path_buf()
    };
    match (abs.parent(), abs.file_name()) {
        (Some(parent), Some(name)) => resolve_path_follow(parent).join(name),
        _ => resolve_path_follow(&abs),
    }
}

fn file_dev_ino(path: &Path) -> Option<(u64, u64)> {
    fs::metadata(path).ok().map(|m| (m.dev(), m.ino()))
}

fn lstat_dev_ino(path: &Path) -> Option<(u64, u64)> {
    fs::symlink_metadata(path).ok().map(|m| (m.dev(), m.ino()))
}

fn paths_refer_to_same_file(a: &Path, b: &Path) -> bool {
    let a_entry = canonical_entry_path(a);
    let a_canon = resolve_path_follow(a);
    let b_entry = canonical_entry_path(b);
    let b_canon = resolve_path_follow(b);
    if a_entry == b_entry || a_entry == b_canon || a_canon == b_canon || a_canon == b_entry {
        return true;
    }
    let a_meta = file_dev_ino(a);
    let b_meta = file_dev_ino(b);
    if a_meta.is_some() && a_meta == b_meta {
        return true;
    }
    let a_lmeta = lstat_dev_ino(a);
    let b_lmeta = lstat_dev_ino(b);
    if a_lmeta.is_some() && (a_lmeta == b_lmeta || a_lmeta == b_meta) {
        return true;
    }
    if b_lmeta.is_some() && b_lmeta == a_meta {
        return true;
    }
    false
}

struct ProtectedInputEntry {
    label: &'static str,
    raw: PathBuf,
    entry: PathBuf,
    canonical: PathBuf,
    target_id: Option<(u64, u64)>,
    link_id: Option<(u64, u64)>,
}

struct ProtectedInputs {
    entries: Vec<ProtectedInputEntry>,
}

impl ProtectedInputs {
    fn from_config(cfg: &MagRunConfig) -> Self {
        let mut entries = Vec::new();
        let mut push = |label: &'static str, p: &Path| {
            entries.push(ProtectedInputEntry {
                label,
                raw: p.to_path_buf(),
                entry: canonical_entry_path(p),
                canonical: resolve_path_follow(p),
                target_id: file_dev_ino(p),
                link_id: lstat_dev_ino(p),
            });
        };
        push("--fasta", &cfg.fasta);
        if let Some(ref d) = cfg.depths {
            push("--depths", d);
        }
        for bam in &cfg.bams {
            push("--bams", bam);
        }
        if let Some(ref h) = cfg.hmm_db {
            push("--hmm-db", h);
        } else if cfg.precomputed_markers.is_none() {
            if let Ok(env_p) = std::env::var("DANASEQ_HMM_DB") {
                let p = PathBuf::from(env_p);
                if p.exists() {
                    push("DANASEQ_HMM_DB", &p);
                }
            }
        }
        if let Some(ref m) = cfg.precomputed_markers {
            push("--markers", m);
        }
        Self { entries }
    }

    fn raw_paths(&self) -> Vec<&Path> {
        self.entries.iter().map(|e| e.raw.as_path()).collect()
    }

    fn collides_with(&self, candidate: &Path, skip_markers: bool) -> Option<(&'static str, &Path)> {
        let cand_entry = canonical_entry_path(candidate);
        let cand_canon = resolve_path_follow(candidate);
        let cand_target_id = file_dev_ino(candidate);
        let cand_link_id = lstat_dev_ino(candidate);
        for inp in &self.entries {
            if skip_markers && inp.label == "--markers" {
                continue;
            }
            if cand_entry == inp.entry
                || cand_entry == inp.canonical
                || cand_canon == inp.canonical
                || cand_canon == inp.entry
            {
                return Some((inp.label, inp.raw.as_path()));
            }
            if cand_target_id.is_some()
                && (cand_target_id == inp.target_id || cand_target_id == inp.link_id)
            {
                return Some((inp.label, inp.raw.as_path()));
            }
            if cand_link_id.is_some()
                && (cand_link_id == inp.link_id || cand_link_id == inp.target_id)
            {
                return Some((inp.label, inp.raw.as_path()));
            }
        }
        None
    }
}

/// Ensures `dir` exists and removes only the listed stage-owned files after verifying
/// none of them overlap a declared input. Unrelated user files and sentinels are preserved.
fn prepare_stage_files(
    dir: &Path,
    owned_files: &[&Path],
    protected: &ProtectedInputs,
) -> Result<(), String> {
    if let Some((label, inp)) = protected.collides_with(dir, false) {
        return Err(format!(
            "declared input {} ({}) overlaps stage directory {}",
            label,
            inp.display(),
            dir.display()
        ));
    }
    for p in owned_files {
        if let Some((label, inp)) = protected.collides_with(p, false) {
            return Err(format!(
                "declared input {} ({}) overlaps pipeline output path {}",
                label,
                inp.display(),
                p.display()
            ));
        }
    }
    fs::create_dir_all(dir)
        .map_err(|e| format!("failed to create {}: {}", dir.display(), e))?;
    for p in owned_files {
        if fs::symlink_metadata(p).is_ok() {
            fs::remove_file(p)
                .map_err(|e| format!("failed to remove stale output {}: {}", p.display(), e))?;
        }
    }
    Ok(())
}

const BINNER_NAMES: [&str; 5] = [
    "metabat_rs",
    "semibin_rs",
    "comebin_rs",
    "maxbin_rs",
    "vamb_rs",
];

const BGC_OUTPUT_NAMES: [&str; 9] = [
    "defense_systems.tsv",
    "defense_genes.tsv",
    "macsy_systems.tsv",
    "macsy_summary.tsv",
    "bgc_regions.tsv",
    "bgc_regions.gff3",
    "bgc_regions.gbk",
    "mag_systems_detail.tsv",
    "mag_summary.tsv",
];

const VIZ_OUTPUT_NAMES: [&str; 5] = [
    "summary.json",
    "bins.json",
    "contigs.json",
    "taxonomy.json",
    "star_metrics.json",
];

const STAGE_LOG_NAMES: [&str; 21] = [
    "00_covdepth.log",
    "01_eukscreen.log",
    "02_orfcall.log",
    "03_hmmscan.log",
    "04a_metabat_rs.log",
    "04b_semibin_rs.log",
    "04c_comebin_rs.log",
    "04d_maxbin_rs.log",
    "04d_vamb_rs.log",
    "05_peel_metabat_rs.log",
    "05_peel_semibin_rs.log",
    "05_peel_comebin_rs.log",
    "05_peel_maxbin_rs.log",
    "05_peel_vamb_rs.log",
    "06a_binette_rs.log",
    "06b_magscot_rs.log",
    "07a_checkm_rs.log",
    "07b_rrna_sort_rs.log",
    "08a_mge_scan_rs.log",
    "08b_bgc_defense_rs.log",
    "08c_vizprep_rs.log",
];

/// Single source of truth for all stage directories, logs, and owned output files.
/// Shared by preflight input-collision validation and stage execution.
struct PlannedOutputs {
    trace_path: PathBuf,
    logs_dir: PathBuf,
    log_files: Vec<PathBuf>,
    s0_dir: PathBuf,
    depths_out: Option<PathBuf>,
    s1_dir: PathBuf,
    s1_split: PathBuf,
    tiara_tsv: PathBuf,
    prok_fa: PathBuf,
    euk_org_fa: PathBuf,
    s2_dir: PathBuf,
    contigs_1kb: PathBuf,
    proteins_faa: PathBuf,
    genes_gff: PathBuf,
    s3_dir: PathBuf,
    marker_sets_path: PathBuf,
    markers_tbl: PathBuf,
    markers_json: PathBuf,
    hmm_stats_json: PathBuf,
    s4_dir: PathBuf,
    metabat_tsv: PathBuf,
    semibin_tsv: PathBuf,
    comebin_tsv: PathBuf,
    maxbin_tsv: PathBuf,
    vamb_tsv: PathBuf,
    s5_dir: PathBuf,
    s5_files: Vec<PathBuf>,
    s6_dir: PathBuf,
    binette_tsv: PathBuf,
    binette_summary: PathBuf,
    magscot_tsv: PathBuf,
    magscot_summary: PathBuf,
    binette_bins_dir: PathBuf,
    magscot_bins_dir: PathBuf,
    s7_dir: PathBuf,
    checkm_out_dir: PathBuf,
    checkm_report: PathBuf,
    checkm_mimag: PathBuf,
    mimag_gff: PathBuf,
    rrna_scan_gff: PathBuf,
    rrna_summary_json: PathBuf,
    rrna_genes_tsv: PathBuf,
    rrna_contigs_tsv: PathBuf,
    s8_dir: PathBuf,
    mge_classify: PathBuf,
    mge_provirus: PathBuf,
    bgc_dir: PathBuf,
    bgc_files: Vec<PathBuf>,
    viz_dir: PathBuf,
    viz_files: Vec<PathBuf>,
}

impl PlannedOutputs {
    fn from_config(cfg: &MagRunConfig) -> Self {
        let trace_path = cfg.outdir.join("pipeline_trace.json");
        let logs_dir = cfg.outdir.join("logs");
        let log_files = STAGE_LOG_NAMES.iter().map(|f| logs_dir.join(f)).collect();

        let s0_dir = cfg.outdir.join("00_depths");
        let depths_out = if cfg.depths.is_none() && !cfg.bams.is_empty() {
            Some(s0_dir.join("depths.txt"))
        } else {
            None
        };

        let s1_dir = cfg.outdir.join("01_eukscreen");
        let s1_split = s1_dir.join("split");
        let tiara_tsv = s1_dir.join("tiara_out.tsv");
        let prok_fa = s1_split.join("prok.fa");
        let euk_org_fa = s1_split.join("euk_org.fa");

        let s2_dir = cfg.outdir.join("02_orfcall");
        let contigs_1kb = s2_dir.join("contigs_1kb.fa");
        let proteins_faa = s2_dir.join("proteins.faa");
        let genes_gff = s2_dir.join("genes.gff3");

        let s3_dir = cfg.outdir.join("03_hmmscan");
        let marker_sets_path = s3_dir.join("marker_sets.json");
        let markers_tbl = s3_dir.join("markers.tbl");
        let markers_json = s3_dir.join("markers.json");
        let hmm_stats_json = s3_dir.join("hmmscan_stats.json");

        let s4_dir = cfg.outdir.join("04_binners");
        let metabat_tsv = s4_dir.join("metabat_rs.tsv");
        let semibin_tsv = s4_dir.join("semibin_rs.tsv");
        let comebin_tsv = s4_dir.join("comebin_rs.tsv");
        let maxbin_tsv = s4_dir.join("maxbin_rs.tsv");
        let vamb_tsv = s4_dir.join("vamb_rs.tsv");

        let s5_dir = cfg.outdir.join("05_peel");
        let s5_files = BINNER_NAMES
            .iter()
            .flat_map(|b| {
                [
                    s5_dir.join(format!("{}_peeled.tsv", b)),
                    s5_dir.join(format!("{}_report.json", b)),
                ]
            })
            .collect();

        let s6_dir = cfg.outdir.join("06_consensus");
        let binette_tsv = s6_dir.join("binette_rs.tsv");
        let binette_summary = s6_dir.join("binette_rs_summary.tsv");
        let magscot_tsv = s6_dir.join("magscot_rs.tsv");
        let magscot_summary = s6_dir.join("magscot_rs_summary.tsv");
        let binette_bins_dir = s6_dir.join("binette_rs_bins");
        let magscot_bins_dir = s6_dir.join("magscot_rs_bins");

        let s7_dir = cfg.outdir.join("07_qc");
        let checkm_out_dir = s7_dir.join("checkm_rs");
        let checkm_report = checkm_out_dir.join("quality_report.tsv");
        let checkm_mimag = checkm_out_dir.join("mimag_report.tsv");
        let mimag_gff = s7_dir.join("mimag_rna.gff3");
        let rrna_scan_gff = s7_dir.join("rrna_scan.gff3");
        let rrna_summary_json = s7_dir.join("rrna_summary.json");
        let rrna_genes_tsv = s7_dir.join("rrna_genes.tsv");
        let rrna_contigs_tsv = s7_dir.join("rrna_contigs.tsv");

        let s8_dir = cfg.outdir.join("08_downstream");
        let mge_classify = s8_dir.join("mge_classify.tsv");
        let mge_provirus = s8_dir.join("mge_provirus.tsv");
        let bgc_dir = s8_dir.join("bgc_defense");
        let bgc_files = BGC_OUTPUT_NAMES.iter().map(|f| bgc_dir.join(f)).collect();
        let viz_dir = s8_dir.join("viz");
        let viz_files = VIZ_OUTPUT_NAMES.iter().map(|f| viz_dir.join(f)).collect();

        Self {
            trace_path,
            logs_dir,
            log_files,
            s0_dir,
            depths_out,
            s1_dir,
            s1_split,
            tiara_tsv,
            prok_fa,
            euk_org_fa,
            s2_dir,
            contigs_1kb,
            proteins_faa,
            genes_gff,
            s3_dir,
            marker_sets_path,
            markers_tbl,
            markers_json,
            hmm_stats_json,
            s4_dir,
            metabat_tsv,
            semibin_tsv,
            comebin_tsv,
            maxbin_tsv,
            vamb_tsv,
            s5_dir,
            s5_files,
            s6_dir,
            binette_tsv,
            binette_summary,
            magscot_tsv,
            magscot_summary,
            binette_bins_dir,
            magscot_bins_dir,
            s7_dir,
            checkm_out_dir,
            checkm_report,
            checkm_mimag,
            mimag_gff,
            rrna_scan_gff,
            rrna_summary_json,
            rrna_genes_tsv,
            rrna_contigs_tsv,
            s8_dir,
            mge_classify,
            mge_provirus,
            bgc_dir,
            bgc_files,
            viz_dir,
            viz_files,
        }
    }

    fn all_stage_dirs(&self) -> Vec<&Path> {
        let mut dirs = vec![
            self.logs_dir.as_path(),
            self.s1_dir.as_path(),
            self.s1_split.as_path(),
            self.s2_dir.as_path(),
            self.s3_dir.as_path(),
            self.s4_dir.as_path(),
            self.s5_dir.as_path(),
            self.s6_dir.as_path(),
            self.binette_bins_dir.as_path(),
            self.magscot_bins_dir.as_path(),
            self.s7_dir.as_path(),
            self.checkm_out_dir.as_path(),
            self.s8_dir.as_path(),
            self.bgc_dir.as_path(),
            self.viz_dir.as_path(),
        ];
        if self.depths_out.is_some() {
            dirs.push(self.s0_dir.as_path());
        }
        dirs
    }

    fn all_non_marker_files(&self) -> Vec<&Path> {
        let mut out: Vec<&Path> = self.log_files.iter().map(PathBuf::as_path).collect();
        if let Some(ref d) = self.depths_out {
            out.push(d.as_path());
        }
        out.extend([
            self.tiara_tsv.as_path(),
            self.prok_fa.as_path(),
            self.euk_org_fa.as_path(),
            self.contigs_1kb.as_path(),
            self.proteins_faa.as_path(),
            self.genes_gff.as_path(),
            self.marker_sets_path.as_path(),
            self.markers_tbl.as_path(),
            self.hmm_stats_json.as_path(),
            self.metabat_tsv.as_path(),
            self.semibin_tsv.as_path(),
            self.comebin_tsv.as_path(),
            self.maxbin_tsv.as_path(),
            self.vamb_tsv.as_path(),
            self.binette_tsv.as_path(),
            self.binette_summary.as_path(),
            self.magscot_tsv.as_path(),
            self.magscot_summary.as_path(),
            self.checkm_report.as_path(),
            self.checkm_mimag.as_path(),
            self.mimag_gff.as_path(),
            self.rrna_scan_gff.as_path(),
            self.rrna_summary_json.as_path(),
            self.rrna_genes_tsv.as_path(),
            self.rrna_contigs_tsv.as_path(),
            self.mge_classify.as_path(),
            self.mge_provirus.as_path(),
        ]);
        out.extend(self.s5_files.iter().map(PathBuf::as_path));
        out.extend(self.bgc_files.iter().map(PathBuf::as_path));
        out.extend(self.viz_files.iter().map(PathBuf::as_path));
        out
    }
}

/// Validates every planned stage directory, log file, and stage-owned output path
/// (including visualization outputs written by `vizprep-rs`) against declared inputs
/// before any file is removed or written.
fn validate_all_owned_outputs(
    cfg: &MagRunConfig,
    plan: &PlannedOutputs,
    protected: &ProtectedInputs,
) -> Result<(), String> {
    for dir in plan.all_stage_dirs() {
        if let Some((label, inp)) = protected.collides_with(dir, false) {
            return Err(format!(
                "declared input {} ({}) overlaps pipeline output directory {}",
                label,
                inp.display(),
                dir.display()
            ));
        }
    }

    let markers_in_place = cfg
        .precomputed_markers
        .as_deref()
        .map(|p| paths_refer_to_same_file(p, &plan.markers_json))
        .unwrap_or(false);
    if let Some((label, inp)) = protected.collides_with(&plan.markers_json, markers_in_place) {
        return Err(format!(
            "declared input {} ({}) overlaps pipeline output path {}",
            label,
            inp.display(),
            plan.markers_json.display()
        ));
    }

    for p in plan.all_non_marker_files() {
        if let Some((label, inp)) = protected.collides_with(p, false) {
            return Err(format!(
                "declared input {} ({}) overlaps pipeline output path {}",
                label,
                inp.display(),
                p.display()
            ));
        }
    }
    Ok(())
}

/// Formats a `<name>=<path>` bin specification and validates delimiter constraints
/// for the target CLI parser.
fn format_bin_spec(name: &str, path: &Path, allow_comma_in_path: bool) -> Result<String, String> {
    let clean_name = name.trim();
    if clean_name.is_empty() || clean_name.contains('=') || clean_name.contains(',') {
        return Err(format!("invalid binner label for --bins spec: '{}'", name));
    }
    let path_str = path.display().to_string();
    if !allow_comma_in_path && path_str.contains(',') {
        return Err(format!(
            "bin path for '{}' contains ',', which magscot-rs --bins splits on: {}",
            clean_name, path_str
        ));
    }
    Ok(format!("{}={}", clean_name, path_str))
}

fn count_binned_contigs(stage: &str, tsv: &Path) -> Result<usize, String> {
    read_contig2bin(tsv)
        .map(|m| m.len())
        .map_err(|e| format!("stage '{}' failed to read output {}: {}", stage, tsv.display(), e))
}

fn validate_stage_contig2bin(
    state: &mut TraceState,
    stage: &str,
    tsv: &Path,
) -> Result<usize, String> {
    match count_binned_contigs(stage, tsv) {
        Ok(n) => Ok(n),
        Err(err) => {
            if let Some(rec) = state.stages.iter_mut().rev().find(|s| s.name == stage) {
                rec.status = "failed".to_string();
                rec.note = Some(err.clone());
            }
            state.failed_stage = Some(stage.to_string());
            Err(err)
        }
    }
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

#[derive(Default)]
struct TraceState {
    stages: Vec<StageRecord>,
    failed_stage: Option<String>,
    depths_used: Option<PathBuf>,
    hmm_db_used: Option<PathBuf>,
    active_binner_names: Vec<String>,
    binette_stars: Option<StarMetrics>,
    magscot_stars: Option<StarMetrics>,
}

#[allow(clippy::too_many_arguments)]
fn write_trace_json(
    trace_path: &Path,
    cfg: &MagRunConfig,
    status: &str,
    failed_stage: Option<&str>,
    error: Option<&str>,
    depths_used: Option<&Path>,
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
    out.push_str(&format!("  \"status\": {},\n", escape_str(status)));
    out.push_str(&format!(
        "  \"failed_stage\": {},\n",
        format_opt_str(failed_stage)
    ));
    out.push_str(&format!("  \"error\": {},\n", format_opt_str(error)));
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
    let depths_str = depths_used.map(|p| p.display().to_string());
    out.push_str(&format!(
        "  \"depths\": {},\n",
        format_opt_str(depths_str.as_deref())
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
/// Validates that declared inputs do not collide with pipeline-owned outputs, removes any
/// stale `pipeline_trace.json` before setting up logs or running stages, cleans only
/// stage-owned artifacts before each stage, and writes `pipeline_trace.json` on both
/// success (`"status": "ok"`) and failure (`"status": "failed"`).
pub fn run_mag_pipeline(cfg: &MagRunConfig) -> Result<(), String> {
    let t_total = Instant::now();
    fs::create_dir_all(&cfg.outdir)
        .map_err(|e| format!("failed to create {}: {}", cfg.outdir.display(), e))?;

    let protected = ProtectedInputs::from_config(cfg);
    let plan = PlannedOutputs::from_config(cfg);
    let trace_path = &plan.trace_path;
    if let Some((label, inp)) = protected.collides_with(trace_path, false) {
        return Err(format!(
            "declared input {} ({}) overlaps pipeline trace output {}",
            label,
            inp.display(),
            trace_path.display()
        ));
    }
    if trace_path.exists() || trace_path.symlink_metadata().is_ok() {
        fs::remove_file(trace_path)
            .map_err(|e| format!("failed to remove stale {}: {}", trace_path.display(), e))?;
    }

    let mut state = TraceState {
        depths_used: cfg.depths.clone(),
        ..TraceState::default()
    };

    let run_res = (|| -> Result<(), String> {
        state.failed_stage = Some("setup".to_string());
        validate_all_owned_outputs(cfg, &plan, &protected)?;
        fs::create_dir_all(&plan.logs_dir)
            .map_err(|e| format!("failed to create {}: {}", plan.logs_dir.display(), e))?;
        state.failed_stage = None;
        run_mag_pipeline_stages(cfg, &plan, &protected, &mut state)
    })();
    let total_wall_sec = t_total.elapsed().as_secs_f64();

    match run_res {
        Ok(()) => {
            write_trace_json(
                &trace_path,
                cfg,
                "ok",
                None,
                None,
                state.depths_used.as_deref(),
                state.hmm_db_used.as_deref(),
                total_wall_sec,
                &state.stages,
                state.binette_stars.as_ref(),
                state.magscot_stars.as_ref(),
                &state.active_binner_names,
            )?;

            let peak_rss_mb = state
                .stages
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
        Err(err) => {
            let failed_stage = state.failed_stage.as_deref().or_else(|| {
                state
                    .stages
                    .iter()
                    .rev()
                    .find(|s| s.exit_code != 0 || s.status == "failed")
                    .map(|s| s.name.as_str())
            });
            if let Err(trace_err) = write_trace_json(
                &trace_path,
                cfg,
                "failed",
                failed_stage,
                Some(&err),
                state.depths_used.as_deref(),
                state.hmm_db_used.as_deref(),
                total_wall_sec,
                &state.stages,
                state.binette_stars.as_ref(),
                state.magscot_stars.as_ref(),
                &state.active_binner_names,
            ) {
                eprintln!("[danaseq-rs] warning: {}", trace_err);
            }
            Err(err)
        }
    }
}

fn run_mag_pipeline_stages(
    cfg: &MagRunConfig,
    plan: &PlannedOutputs,
    protected: &ProtectedInputs,
    state: &mut TraceState,
) -> Result<(), String> {
    let logs_dir = &plan.logs_dir;
    state.failed_stage = Some("preflight".to_string());
    let bins = discover_binaries(&cfg.root);
    let eukscreen_bin = require_bin(&bins, "eukscreen-rs")?;
    let orfcall_bin = require_bin(&bins, "orfcall-rs")?;
    let hmmscan_bin = if cfg.precomputed_markers.is_some() {
        None
    } else {
        Some(require_bin(&bins, "hmmscan-rs")?)
    };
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
    state.failed_stage = None;

    let t_str = cfg.threads.to_string();
    let seed_str = cfg.seed.to_string();

    // Stage 0 (optional): Compute depths.txt from BAMs via covdepth-rs if --depths omitted.
    let depths_path = if let Some(ref d) = cfg.depths {
        d.clone()
    } else if !cfg.bams.is_empty() {
        state.failed_stage = Some("00_covdepth".to_string());
        let covdepth_bin = require_bin(&bins, "covdepth-rs")?;
        let d_out = plan
            .depths_out
            .clone()
            .expect("depths_out planned when BAMs provided without --depths");
        prepare_stage_files(&plan.s0_dir, &[&d_out], protected)?;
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
        record_stage_or_fail(&mut state.stages, rec, true)?;
        state.failed_stage = None;
        state.depths_used = Some(d_out.clone());
        d_out
    } else {
        state.failed_stage = Some("00_covdepth".to_string());
        return Err("either --depths <depths.txt> or --bams <bam...> must be provided".to_string());
    };

    // Stage 1: Eukaryotic & organelle contig triage (eukscreen-rs).
    state.failed_stage = Some("01_eukscreen".to_string());
    let s1_dir = &plan.s1_dir;
    let s1_split = &plan.s1_split;
    let tiara_tsv = &plan.tiara_tsv;
    let prok_fa = &plan.prok_fa;
    let euk_org_fa = &plan.euk_org_fa;
    prepare_stage_files(s1_dir, &[tiara_tsv, prok_fa, euk_org_fa], protected)?;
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
    record_stage_or_fail(&mut state.stages, rec, true)?;
    state.failed_stage = None;

    // Select downstream prokaryotic assembly only when this run's Stage 1 produced prok.fa.
    let eukscreen_produced_prok = prok_fa.is_file();
    let active_fasta = if cfg.filter_euk && eukscreen_produced_prok {
        prok_fa.clone()
    } else {
        cfg.fasta.clone()
    };

    // Stage 2: Prokaryotic gene calling on >=1kb contigs (orfcall-rs).
    state.failed_stage = Some("02a_filter_1kb".to_string());
    let s2_dir = &plan.s2_dir;
    let contigs_1kb = &plan.contigs_1kb;
    let proteins_faa = &plan.proteins_faa;
    let genes_gff = &plan.genes_gff;
    prepare_stage_files(s2_dir, &[contigs_1kb, proteins_faa, genes_gff], protected)?;
    let t_filt = InProcessTimer::start();
    let (kept_n, kept_bp, tot_n, _tot_bp) =
        filter_fasta_min_len(&active_fasta, contigs_1kb, cfg.min_contig_len)?;
    let orf_input = if kept_n == tot_n {
        let _ = fs::remove_file(contigs_1kb);
        active_fasta.clone()
    } else {
        let rec = t_filt.finish(
            "02a_filter_1kb",
            "danaseq-rs",
            Some(format!(
                "kept {}/{} contigs ({} bp) >= {} bp",
                kept_n, tot_n, kept_bp, cfg.min_contig_len
            )),
        );
        record_stage_or_fail(&mut state.stages, rec, true)?;
        contigs_1kb.clone()
    };
    state.failed_stage = None;

    state.failed_stage = Some("02_orfcall".to_string());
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
    record_stage_or_fail(&mut state.stages, rec, true)?;
    state.failed_stage = None;

    // Stage 3: CheckM1 207-marker Profile HMM search (hmmscan-rs) + markers.json export.
    state.failed_stage = Some("03_hmmscan".to_string());
    let s3_dir = &plan.s3_dir;
    let marker_sets_path = &plan.marker_sets_path;
    let markers_tbl = &plan.markers_tbl;
    let markers_json = &plan.markers_json;
    let hmm_stats_json = &plan.hmm_stats_json;
    let markers_in_place = cfg
        .precomputed_markers
        .as_deref()
        .map(|p| paths_refer_to_same_file(p, markers_json))
        .unwrap_or(false);

    if markers_in_place {
        prepare_stage_files(
            s3_dir,
            &[marker_sets_path, markers_tbl, hmm_stats_json],
            protected,
        )?;
    } else {
        prepare_stage_files(
            s3_dir,
            &[marker_sets_path, markers_tbl, markers_json, hmm_stats_json],
            protected,
        )?;
    }
    write_embedded_marker_sets(marker_sets_path)?;

    let hmmscan_produced_tbl: bool;

    if let Some(ref pre_markers) = cfg.precomputed_markers {
        state.hmm_db_used = None;
        hmmscan_produced_tbl = false;
        let bytes = fs::read(pre_markers).map_err(|e| {
            format!(
                "failed to read precomputed markers {}: {}",
                pre_markers.display(),
                e
            )
        })?;
        if !markers_in_place {
            fs::write(&markers_json, bytes).map_err(|e| {
                format!(
                    "failed to write precomputed markers to {}: {}",
                    markers_json.display(),
                    e
                )
            })?;
        }
        state.failed_stage = None;
    } else {
        let hmm_db = resolve_hmm_db(cfg.hmm_db.as_deref())?;
        let hmmscan_bin = hmmscan_bin
            .as_deref()
            .ok_or_else(|| "required pure-Rust binary 'hmmscan-rs' not found".to_string())?;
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
            hmmscan_bin,
            &s3_args,
            &logs_dir.join("03_hmmscan.log"),
        )?;
        record_stage_or_fail(&mut state.stages, rec, true)?;
        state.hmm_db_used = Some(hmm_db);
        hmmscan_produced_tbl = markers_tbl.is_file();
        state.failed_stage = None;

        state.failed_stage = Some("03b_markers_json".to_string());
        let t_conv = InProcessTimer::start();
        let conv_stats = tblout_to_markers_json(&markers_tbl, &markers_json, 1e-5)?;
        let rec = t_conv.finish(
            "03b_markers_json",
            "danaseq-rs",
            Some(format!(
                "rows={} proteins={} contigs={} marker_entries={}",
                conv_stats.total_rows,
                conv_stats.matched_proteins,
                conv_stats.contigs_with_markers,
                conv_stats.total_marker_entries
            )),
        );
        record_stage_or_fail(&mut state.stages, rec, true)?;
        state.failed_stage = None;
    }

    // Stage 4: Pure-Rust multi-binner suite (`--fast4`: metabat + semibin + comebin + maxbin --markers;
    // default: metabat + semibin + comebin + vamb).
    state.failed_stage = Some("04_binners".to_string());
    let metabat_tsv = plan.metabat_tsv.clone();
    let semibin_tsv = plan.semibin_tsv.clone();
    let comebin_tsv = plan.comebin_tsv.clone();
    let maxbin_tsv = plan.maxbin_tsv.clone();
    let vamb_tsv = plan.vamb_tsv.clone();
    prepare_stage_files(
        &plan.s4_dir,
        &[&metabat_tsv, &semibin_tsv, &comebin_tsv, &maxbin_tsv, &vamb_tsv],
        protected,
    )?;

    let mut binner_outputs: Vec<(String, PathBuf)> = Vec::new();

    // 4a. metabat-rs
    state.failed_stage = Some("04a_metabat_rs".to_string());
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
    record_stage_or_fail(&mut state.stages, rec, true)?;
    if validate_stage_contig2bin(state, "04a_metabat_rs", &metabat_tsv)? > 0 {
        binner_outputs.push(("metabat_rs".to_string(), metabat_tsv));
    }
    state.failed_stage = None;

    // 4b. semibin-rs v0.2
    state.failed_stage = Some("04b_semibin_rs".to_string());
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
    record_stage_or_fail(&mut state.stages, rec, true)?;
    if validate_stage_contig2bin(state, "04b_semibin_rs", &semibin_tsv)? > 0 {
        binner_outputs.push(("semibin_rs".to_string(), semibin_tsv));
    }
    state.failed_stage = None;

    // 4c. comebin-rs
    state.failed_stage = Some("04c_comebin_rs".to_string());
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
    record_stage_or_fail(&mut state.stages, rec, true)?;
    if validate_stage_contig2bin(state, "04c_comebin_rs", &comebin_tsv)? > 0 {
        binner_outputs.push(("comebin_rs".to_string(), comebin_tsv));
    }
    state.failed_stage = None;

    // 4d. Fourth binner: marker-guided maxbin-rs (`--fast4`) or vamb-rs (default when compiled).
    if let Some(ref maxbin_path) = maxbin_bin {
        state.failed_stage = Some("04d_maxbin_rs".to_string());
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
        record_stage_or_fail(&mut state.stages, rec, true)?;
        if validate_stage_contig2bin(state, "04d_maxbin_rs", &maxbin_tsv)? > 0 {
            binner_outputs.push(("maxbin_rs".to_string(), maxbin_tsv));
        }
        state.failed_stage = None;
    } else if let Some(ref vamb_path) = vamb_bin {
        state.failed_stage = Some("04d_vamb_rs".to_string());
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
        record_stage_or_fail(&mut state.stages, rec, true)?;
        if validate_stage_contig2bin(state, "04d_vamb_rs", &vamb_tsv)? > 0 {
            binner_outputs.push(("vamb_rs".to_string(), vamb_tsv));
        }
        state.failed_stage = None;
    }

    if binner_outputs.is_empty() {
        state.failed_stage = Some("04_binners".to_string());
        return Err("all pure-Rust binners produced zero binned contigs".to_string());
    }
    state.active_binner_names = binner_outputs.iter().map(|(n, _)| n.clone()).collect();

    // Stage 5: Pre-ensemble chimera peeling (nclb-peel-rs --mode full) on each binner.
    state.failed_stage = Some("05_peel".to_string());
    let s5_dir = &plan.s5_dir;
    let s5_owned_refs: Vec<&Path> = plan.s5_files.iter().map(PathBuf::as_path).collect();
    prepare_stage_files(s5_dir, &s5_owned_refs, protected)?;
    state.failed_stage = None;
    let mut peeled_outputs: Vec<(String, PathBuf)> = Vec::new();

    for (bname, btsv) in &binner_outputs {
        let stage_name = format!("05_peel_{}", bname);
        state.failed_stage = Some(stage_name.clone());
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
        let rec = run_stage(
            &stage_name,
            "nclb-peel-rs",
            &peel_bin,
            &peel_args,
            &logs_dir.join(format!("{}.log", stage_name)),
        )?;
        record_stage_or_fail(&mut state.stages, rec, true)?;
        if validate_stage_contig2bin(state, &stage_name, &peeled_tsv)? > 0 {
            peeled_outputs.push((bname.clone(), peeled_tsv));
        } else {
            eprintln!(
                "[danaseq-rs] stage=05_peel_{} produced 0 binned contigs; dropping '{}' from consensus",
                bname, bname
            );
        }
        state.failed_stage = None;
    }

    if peeled_outputs.is_empty() {
        eprintln!(
            "[danaseq-rs] stage=05_peel produced 0 binned contigs across all binners; falling back to unpeeled binner outputs"
        );
        peeled_outputs = binner_outputs.clone();
    }
    state.active_binner_names = peeled_outputs.iter().map(|(n, _)| n.clone()).collect();

    // Stage 6: Consensus synthesis (binette-rs AND magscot-rs).
    state.failed_stage = Some("06_consensus".to_string());
    let binette_tsv = &plan.binette_tsv;
    let binette_summary = &plan.binette_summary;
    let magscot_tsv = &plan.magscot_tsv;
    let magscot_summary = &plan.magscot_summary;
    prepare_stage_files(
        &plan.s6_dir,
        &[binette_tsv, binette_summary, magscot_tsv, magscot_summary],
        protected,
    )?;

    // 6a. binette-rs
    state.failed_stage = Some("06a_binette_rs".to_string());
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
    record_stage_or_fail(&mut state.stages, rec, true)?;
    state.failed_stage = None;

    // 6b. magscot-rs consensus (pass one --bins <name>=<path> flag per binner).
    state.failed_stage = Some("06b_magscot_rs".to_string());
    let markers_str = markers_json.display().to_string();
    if markers_str.contains(',') {
        return Err(format!(
            "markers path contains ',', which magscot-rs --markers splits on: {}",
            markers_str
        ));
    }
    let mut magscot_args = vec!["consensus".to_string()];
    for (n, p) in &peeled_outputs {
        magscot_args.push("--bins".to_string());
        magscot_args.push(format_bin_spec(n, p, false)?);
    }
    magscot_args.extend([
        "--markers".to_string(),
        markers_str,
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
    ]);
    let rec = run_stage(
        "06b_magscot_rs",
        "magscot-rs",
        &magscot_bin,
        &magscot_args,
        &logs_dir.join("06b_magscot_rs.log"),
    )?;
    record_stage_or_fail(&mut state.stages, rec, true)?;
    state.failed_stage = None;

    // 6c. Extract per-bin FASTA files for binette_rs and magscot_rs.
    state.failed_stage = Some("06c_extract_bins".to_string());
    let t_ext = InProcessTimer::start();
    let binette_bins_dir = &plan.binette_bins_dir;
    let magscot_bins_dir = &plan.magscot_bins_dir;
    let prot_paths = protected.raw_paths();
    let (n_bin_b, n_ctg_b, bp_b) =
        extract_bins_fasta_protected(&cfg.fasta, binette_tsv, binette_bins_dir, &prot_paths)?;
    let (n_bin_m, n_ctg_m, bp_m) =
        extract_bins_fasta_protected(&cfg.fasta, magscot_tsv, magscot_bins_dir, &prot_paths)?;
    let rec = t_ext.finish(
        "06c_extract_bins",
        "danaseq-rs",
        Some(format!(
            "binette_rs: {} bins ({} contigs, {} bp); magscot_rs: {} bins ({} contigs, {} bp)",
            n_bin_b, n_ctg_b, bp_b, n_bin_m, n_ctg_m, bp_m
        )),
    );
    record_stage_or_fail(&mut state.stages, rec, true)?;
    state.failed_stage = None;

    // Stage 7: Fast QC + MIMAG rRNA/tRNA (checkm-rs --mimag + rrna-sort-rs scan).
    state.failed_stage = Some("07_qc".to_string());
    let checkm_out_dir = &plan.checkm_out_dir;
    let checkm_report = &plan.checkm_report;
    let checkm_mimag = &plan.checkm_mimag;
    let mimag_gff = &plan.mimag_gff;
    let rrna_scan_gff = &plan.rrna_scan_gff;
    let rrna_summary_json = &plan.rrna_summary_json;
    let rrna_genes_tsv = &plan.rrna_genes_tsv;
    let rrna_contigs_tsv = &plan.rrna_contigs_tsv;
    prepare_stage_files(
        &plan.s7_dir,
        &[
            checkm_report,
            checkm_mimag,
            mimag_gff,
            rrna_scan_gff,
            rrna_summary_json,
            rrna_genes_tsv,
            rrna_contigs_tsv,
        ],
        protected,
    )?;
    state.failed_stage = None;
    let mut checkm_produced_report = false;

    if n_bin_b > 0 {
        state.failed_stage = Some("07a_checkm_rs".to_string());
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
        record_stage_or_fail(&mut state.stages, rec, true)?;
        checkm_produced_report = checkm_report.is_file();
        state.failed_stage = None;

        state.failed_stage = Some("07b_rrna_sort_rs".to_string());
        let s7b_args = vec![
            "scan".to_string(),
            binette_bins_dir.display().to_string(),
            "--gff".to_string(),
            rrna_scan_gff.display().to_string(),
            "--summary-json".to_string(),
            rrna_summary_json.display().to_string(),
            "--genes-tsv".to_string(),
            rrna_genes_tsv.display().to_string(),
            "--contigs-tsv".to_string(),
            rrna_contigs_tsv.display().to_string(),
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
        record_stage_or_fail(&mut state.stages, rec, true)?;
        state.failed_stage = None;
    }

    // Stage 8: MGE + BGC/Defense + Viz JSON (mge-scan-rs, bgc-defense-rs, vizprep-rs).
    state.failed_stage = Some("08_downstream".to_string());
    let mge_classify = &plan.mge_classify;
    let mge_provirus = &plan.mge_provirus;
    let bgc_dir = &plan.bgc_dir;
    let viz_out_dir = &plan.viz_dir;
    let mut s8_owned_refs: Vec<&Path> = vec![mge_classify, mge_provirus];
    s8_owned_refs.extend(plan.bgc_files.iter().map(PathBuf::as_path));
    s8_owned_refs.extend(plan.viz_files.iter().map(PathBuf::as_path));
    prepare_stage_files(&plan.s8_dir, &s8_owned_refs, protected)?;
    let viz_refs: Vec<&Path> = plan.viz_files.iter().map(PathBuf::as_path).collect();
    prepare_stage_files(viz_out_dir, &viz_refs, protected)?;
    state.failed_stage = None;

    // 8a. mge-scan-rs classify
    state.failed_stage = Some("08a_mge_scan_rs".to_string());
    let mge_args = vec![
        "classify".to_string(),
        "-i".to_string(),
        orf_input.display().to_string(),
        "--gff".to_string(),
        genes_gff.display().to_string(),
        "--depths".to_string(),
        depths_path.display().to_string(),
        "-o".to_string(),
        mge_classify.display().to_string(),
        "--provirus-out".to_string(),
        mge_provirus.display().to_string(),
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
    record_stage_or_fail(&mut state.stages, rec, true)?;
    state.failed_stage = None;

    // 8b. bgc-defense-rs
    state.failed_stage = Some("08b_bgc_defense_rs".to_string());
    let mut bgc_args = vec![
        "--gff".to_string(),
        genes_gff.display().to_string(),
        "--bins".to_string(),
        binette_tsv.display().to_string(),
        "--outdir".to_string(),
        bgc_dir.display().to_string(),
        "--threads".to_string(),
        t_str.clone(),
    ];
    if hmmscan_produced_tbl {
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
    record_stage_or_fail(&mut state.stages, rec, true)?;
    state.failed_stage = None;

    // 8c. vizprep-rs mag-viz
    state.failed_stage = Some("08c_vizprep_rs".to_string());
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
        format_bin_spec("binette_rs", binette_tsv, true)?,
        "--bins".to_string(),
        format_bin_spec("magscot_rs", magscot_tsv, true)?,
        "--primary-binner".to_string(),
        "binette_rs".to_string(),
        "-t".to_string(),
        t_str.clone(),
    ];
    if checkm_produced_report {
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
    record_stage_or_fail(&mut state.stages, rec, true)?;
    state.failed_stage = None;

    // Compute unbinned star-metrics over the original >=1kb assembly + depths.txt.
    state.binette_stars =
        compute_star_metrics(&cfg.fasta, Some(&depths_path), binette_tsv, cfg.min_contig_len as u64)
            .ok();
    state.magscot_stars =
        compute_star_metrics(&cfg.fasta, Some(&depths_path), magscot_tsv, cfg.min_contig_len as u64)
            .ok();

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
            write_trace_json(
                &path,
                cfg,
                "ok",
                None,
                None,
                Some(Path::new("depths.tsv")),
                None,
                0.0,
                &[],
                None,
                None,
                &[],
            )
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

    #[test]
    fn format_bin_spec_validates_labels_and_commas() {
        // Paths containing '=' are valid because consumers split on the first '='.
        assert_eq!(
            format_bin_spec("metabat_rs", Path::new("/tmp/run=1/metabat.tsv"), false).unwrap(),
            "metabat_rs=/tmp/run=1/metabat.tsv"
        );
        // Paths containing ',' are rejected for comma-splitting consumers (magscot-rs)
        // and allowed for repeated-flag consumers (vizprep-rs).
        let err = format_bin_spec("metabat_rs", Path::new("/tmp/run,1/metabat.tsv"), false)
            .unwrap_err();
        assert!(err.contains("','"), "{err}");
        assert_eq!(
            format_bin_spec("binette_rs", Path::new("/tmp/run,1/binette.tsv"), true).unwrap(),
            "binette_rs=/tmp/run,1/binette.tsv"
        );
        // Invalid labels with '=' or ',' or empty are rejected.
        assert!(format_bin_spec("", Path::new("a.tsv"), true).is_err());
        assert!(format_bin_spec("bad=name", Path::new("a.tsv"), true).is_err());
        assert!(format_bin_spec("bad,name", Path::new("a.tsv"), true).is_err());
    }

    #[test]
    fn preflight_rejects_viz_output_direct_hardlink_and_symlink_collisions() {
        let root = std::env::temp_dir().join(format!("danaseq-viz-preflight-{}", std::process::id()));
        let _ = fs::remove_dir_all(&root);
        let outdir = root.join("out");
        let viz_dir = outdir.join("08_downstream/viz");
        let hmm_dir = outdir.join("03_hmmscan");
        fs::create_dir_all(&viz_dir).unwrap();
        fs::create_dir_all(&hmm_dir).unwrap();

        let fasta = root.join("input.fa");
        let depths = root.join("depths.tsv");
        fs::write(&fasta, ">c1\nACGTACGT\n").unwrap();
        fs::write(&depths, "contigName\tcontigLen\ttotalAvgDepth\n").unwrap();

        let make_cfg = |markers: PathBuf| MagRunConfig {
            fasta: fasta.clone(),
            depths: Some(depths.clone()),
            bams: vec![],
            outdir: outdir.clone(),
            threads: 1,
            root: root.clone(),
            hmm_db: None,
            precomputed_markers: Some(markers),
            min_contig_len: 1,
            auto_code: false,
            filter_euk: false,
            euk_threshold: 0.5,
            fast4: false,
            seed: 42,
        };

        // Non-owned file in 03_hmmscan passes preflight.
        let explicit = hmm_dir.join("explicit.json");
        fs::write(&explicit, b"{}\n").unwrap();
        let cfg_ok = make_cfg(explicit.clone());
        let plan_ok = PlannedOutputs::from_config(&cfg_ok);
        let prot_ok = ProtectedInputs::from_config(&cfg_ok);
        assert!(validate_all_owned_outputs(&cfg_ok, &plan_ok, &prot_ok).is_ok());

        // Every vizprep-rs output file is rejected directly, via hardlink, and via symlink.
        for name in VIZ_OUTPUT_NAMES {
            let dst = viz_dir.join(name);
            fs::write(&dst, b"{}\n").unwrap();
            let cfg_direct = make_cfg(dst.clone());
            let err = validate_all_owned_outputs(
                &cfg_direct,
                &PlannedOutputs::from_config(&cfg_direct),
                &ProtectedInputs::from_config(&cfg_direct),
            )
            .unwrap_err();
            assert!(err.contains(name), "expected {name} in error: {err}");
            assert_eq!(fs::read(&dst).unwrap(), b"{}\n");
            fs::remove_file(&dst).unwrap();

            // Hardlink alias outside outdir.
            let ext_hard = root.join(format!("hard_{name}"));
            fs::write(&ext_hard, b"{}\n").unwrap();
            fs::hard_link(&ext_hard, &dst).unwrap();
            let cfg_hard = make_cfg(ext_hard.clone());
            let err_h = validate_all_owned_outputs(
                &cfg_hard,
                &PlannedOutputs::from_config(&cfg_hard),
                &ProtectedInputs::from_config(&cfg_hard),
            )
            .unwrap_err();
            assert!(err_h.contains(name), "expected {name} in hardlink error: {err_h}");
            assert_eq!(fs::read(&ext_hard).unwrap(), b"{}\n");
            fs::remove_file(&dst).unwrap();

            // Symlink alias from viz destination to external input.
            let ext_sym = root.join(format!("sym_{name}"));
            fs::write(&ext_sym, b"{}\n").unwrap();
            std::os::unix::fs::symlink(&ext_sym, &dst).unwrap();
            let cfg_sym = make_cfg(ext_sym.clone());
            let err_s = validate_all_owned_outputs(
                &cfg_sym,
                &PlannedOutputs::from_config(&cfg_sym),
                &ProtectedInputs::from_config(&cfg_sym),
            )
            .unwrap_err();
            assert!(err_s.contains(name), "expected {name} in symlink error: {err_s}");
            assert_eq!(fs::read(&ext_sym).unwrap(), b"{}\n");
            fs::remove_file(&dst).unwrap();
        }

        let _ = fs::remove_dir_all(&root);
    }
}
