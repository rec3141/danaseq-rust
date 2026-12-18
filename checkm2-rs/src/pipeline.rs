//! End-to-end CheckM2 prediction pipeline: bin discovery, parallel gene calling
//! (`orfcall-rs` or `prodigal`), protein alignment (`diamond` or `protalign-rs`),
//! pure-Rust feature extraction, LightGBM + Keras CNN inference, and eukaryote guard.

use std::collections::HashMap;
use std::fs::{self, File, OpenOptions};
use std::io::{BufRead, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering};
use std::sync::Mutex;

use crate::features::{
    compute_coding_density_from_gff, compute_genome_stats, compute_protein_metadata,
    parse_diamond_results, GenomeStats, KeggSchema, ProteinMetadata, DIAMOND_HEADER_SEPARATOR,
};
use crate::json::parse_json;
use crate::lgbm::LgbmModel;
use crate::specific::{cosine_decider, divergence_note, MinMaxScaler, SparseRefMatrix, SpecificCnn};
use crate::zlib::open_maybe_gz;

const DIAMOND_QUERY_COVER: &str = "80";
const DIAMOND_SUBJECT_COVER: &str = "80";
const DIAMOND_PERCENT_ID: &str = "30";
const DIAMOND_EVALUE: &str = "1e-05";
const DIAMOND_CHUNK_SIZE: usize = 250;

static NEXT_TEMP_ID: AtomicU64 = AtomicU64::new(0);

fn next_temp_tag() -> String {
    let seq = NEXT_TEMP_ID.fetch_add(1, Ordering::Relaxed);
    format!("p{}_n{}", std::process::id(), seq)
}

struct TempFileGuard {
    paths: Vec<PathBuf>,
}

impl TempFileGuard {
    fn new() -> Self {
        Self { paths: Vec::new() }
    }

    fn track(&mut self, path: PathBuf) {
        self.paths.push(path);
    }

    fn untrack(&mut self, path: &Path) {
        self.paths.retain(|p| p != path);
    }
}

impl Drop for TempFileGuard {
    fn drop(&mut self) {
        for p in &self.paths {
            let _ = fs::remove_file(p);
        }
    }
}

/// Tracks directories and files newly created by the current invocation so intermediate
/// cleanup removes only artifacts owned by this run and never deletes user-supplied or
/// pre-existing paths.
#[derive(Default)]
struct OwnedArtifacts {
    files: Vec<PathBuf>,
    dirs: Vec<PathBuf>,
}

impl OwnedArtifacts {
    fn ensure_dir(&mut self, dir: &Path, allow_ownership: bool) -> Result<(), String> {
        match fs::create_dir(dir) {
            Ok(()) => {
                if allow_ownership {
                    self.dirs.push(dir.to_path_buf());
                }
                Ok(())
            }
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => {
                if dir.is_dir() {
                    Ok(())
                } else {
                    Err(format!("'{}' exists and is not a directory", dir.display()))
                }
            }
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => {
                fs::create_dir_all(dir)
                    .map_err(|err| format!("Failed to create '{}': {}", dir.display(), err))?;
                if allow_ownership {
                    self.dirs.push(dir.to_path_buf());
                }
                Ok(())
            }
            Err(e) => Err(format!("Failed to create '{}': {}", dir.display(), e)),
        }
    }

    fn track_file(&mut self, path: PathBuf) {
        self.files.push(path);
    }

    fn cleanup(&self) {
        for path in &self.files {
            let _ = fs::remove_file(path);
        }
        // Remove owned directories only when empty to avoid deleting unrelated files.
        for dir in self.dirs.iter().rev() {
            let _ = fs::remove_dir(dir);
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ModelMode {
    Auto,
    General,
    Specific,
    AllModels,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum GeneCaller {
    Auto,
    OrfcallRs,
    Prodigal,
}

impl GeneCaller {
    pub fn as_str(self) -> &'static str {
        match self {
            GeneCaller::Auto => "auto",
            GeneCaller::OrfcallRs => "orfcall-rs",
            GeneCaller::Prodigal => "prodigal",
        }
    }
}

#[derive(Clone, Debug)]
pub struct PredictConfig {
    pub inputs: Vec<PathBuf>,
    pub output_dir: PathBuf,
    pub extension: String,
    pub genes_supplied: bool,
    pub diamond_results: Option<PathBuf>,
    pub protein_dir: Option<PathBuf>,
    pub models_dir: Option<PathBuf>,
    pub data_dir: Option<PathBuf>,
    pub database_path: Option<PathBuf>,
    pub threads: usize,
    pub mode: ModelMode,
    pub gene_caller: GeneCaller,
    pub ttable: Option<u8>,
    pub lowmem: bool,
    pub force: bool,
    pub resume: bool,
    pub stdout: bool,
    pub remove_intermediates: bool,
    pub dbg_cos: bool,
    pub euk_guard: bool,
    pub quiet: bool,
}

#[derive(Clone, Debug)]
pub struct BinInput {
    pub name: String,
    pub path: PathBuf,
}

#[derive(Clone, Debug)]
pub struct BinCallResult {
    pub name: String,
    pub faa_path: PathBuf,
    pub ttable: u8,
    pub coding_density: f64,
    pub genome_stats: GenomeStats,
    pub protein_meta: ProteinMetadata,
}

#[derive(Clone, Debug)]
pub struct PredictionRow {
    pub name: String,
    pub completeness: f64,
    pub completeness_general: f64,
    pub completeness_specific: f64,
    pub contamination: f64,
    pub model_used: String,
    pub cosine_similarity: f64,
    pub ttable: Option<u8>,
    pub coding_density: Option<f64>,
    pub contig_n50: Option<u64>,
    pub avg_gene_len: Option<f64>,
    pub genome_size: Option<u64>,
    pub gc_content: Option<f64>,
    pub total_cds: Option<u64>,
    pub total_contigs: Option<u64>,
    pub max_contig_len: Option<u64>,
    pub additional_notes: String,
}

#[derive(Clone, Debug)]
pub struct ResolvedAssets {
    pub models_dir: PathBuf,
    pub data_dir: PathBuf,
}

/// Resolves CheckM2 models and data directories from CLI overrides, environment variables,
/// or standard system installation locations.
pub fn resolve_assets(
    models_override: Option<&Path>,
    data_override: Option<&Path>,
) -> Result<ResolvedAssets, String> {
    let mut model_candidates: Vec<PathBuf> = Vec::new();
    if let Some(p) = models_override {
        model_candidates.push(p.to_path_buf());
    }
    if let Ok(env_p) = std::env::var("CHECKM2_MODELS_DIR") {
        if !env_p.is_empty() {
            model_candidates.push(PathBuf::from(env_p));
        }
    }
    if let Ok(conda_prefix) = std::env::var("CONDA_PREFIX") {
        if !conda_prefix.is_empty() {
            let cp = PathBuf::from(conda_prefix);
            model_candidates.push(cp.join("models"));
            if let Ok(lib_entries) = fs::read_dir(cp.join("lib")) {
                for ent in lib_entries.flatten() {
                    let p = ent.path().join("site-packages/checkm2/models");
                    if p.is_dir() {
                        model_candidates.push(p);
                    }
                }
            }
        }
    }

    let models_dir = model_candidates
        .into_iter()
        .find(|d| d.join("general_model_COMP.gbm").is_file() && d.join("model_CONT.gbm").is_file())
        .ok_or_else(|| {
            "Could not locate CheckM2 model files (general_model_COMP.gbm, model_CONT.gbm). Pass --models-dir <dir> or set CHECKM2_MODELS_DIR.".to_string()
        })?;

    let mut data_candidates: Vec<PathBuf> = Vec::new();
    if let Some(p) = data_override {
        data_candidates.push(p.to_path_buf());
    }
    if let Ok(env_p) = std::env::var("CHECKM2_DATA_DIR") {
        if !env_p.is_empty() {
            data_candidates.push(PathBuf::from(env_p));
        }
    }
    if let Some(parent) = models_dir.parent() {
        data_candidates.push(parent.join("data"));
    }
    data_candidates.push(models_dir.clone());
    if let Ok(conda_prefix) = std::env::var("CONDA_PREFIX") {
        if !conda_prefix.is_empty() {
            let cp = PathBuf::from(conda_prefix);
            if let Ok(lib_entries) = fs::read_dir(cp.join("lib")) {
                for ent in lib_entries.flatten() {
                    let p = ent.path().join("site-packages/checkm2/data");
                    if p.is_dir() {
                        data_candidates.push(p);
                    }
                }
            }
        }
    }

    let data_dir = data_candidates
        .into_iter()
        .find(|d| {
            d.join("feature_ordering.json").is_file()
                && d.join("kegg_path_category_mapping.json").is_file()
                && d.join("module_definitions.json").is_file()
        })
        .ok_or_else(|| {
            "Could not locate CheckM2 data JSONs (feature_ordering.json, etc.). Pass --data-dir <dir>.".to_string()
        })?;

    Ok(ResolvedAssets {
        models_dir,
        data_dir,
    })
}

pub fn resolve_database_path(override_path: Option<&Path>, models_dir: &Path) -> Result<PathBuf, String> {
    if let Some(p) = override_path {
        if p.is_dir() {
            if let Ok(entries) = fs::read_dir(p) {
                for entry in entries.flatten() {
                    let ep = entry.path();
                    if ep
                        .extension()
                        .and_then(|e| e.to_str())
                        .map(|e| e == "dmnd" || e == "pdbidx")
                        .unwrap_or(false)
                    {
                        return Ok(ep);
                    }
                }
            }
            return Err(format!("No .dmnd or .pdbidx database found in '{}'", p.display()));
        }
        if p.is_file() {
            return Ok(p.to_path_buf());
        }
        return Err(format!("Database path '{}' does not exist", p.display()));
    }

    if let Ok(env_db) = std::env::var("CHECKM2DB") {
        let p = PathBuf::from(env_db);
        if p.is_file() {
            return Ok(p);
        }
    }

    if let Some(parent) = models_dir.parent() {
        let dp_json = parent.join("version").join("diamond_path.json");
        if let Ok(text) = fs::read_to_string(&dp_json) {
            if let Ok(val) = parse_json(&text) {
                if let Some(db_str) = val.get("DBPATH").and_then(|v| v.as_str()) {
                    let p = PathBuf::from(db_str);
                    if p.is_file() {
                        return Ok(p);
                    }
                }
            }
        }
    }

    Err("Could not locate CheckM2 DIAMOND database. Pass --database_path <file.dmnd> or set CHECKM2DB.".to_string())
}

/// Discovers input bins from either a directory or explicit file list.
pub fn discover_bins(inputs: &[PathBuf], extension: &str) -> Result<Vec<BinInput>, String> {
    let ext_dot = if extension.starts_with('.') {
        extension.to_string()
    } else {
        format!(".{}", extension)
    };
    let ext_gz = format!("{}.gz", ext_dot);

    let mut bins = Vec::new();
    if inputs.len() == 1 && inputs[0].is_dir() {
        let dir = &inputs[0];
        let entries = fs::read_dir(dir)
            .map_err(|e| format!("Failed to read input directory '{}': {}", dir.display(), e))?;
        for entry in entries.flatten() {
            let path = entry.path();
            if !path.is_file() {
                continue;
            }
            let fname = match path.file_name().and_then(|n| n.to_str()) {
                Some(s) => s,
                None => continue,
            };
            if !(fname.ends_with(&ext_dot) || fname.ends_with(&ext_gz)) {
                continue;
            }
            if fs::metadata(&path).map(|m| m.len() == 0).unwrap_or(true) {
                continue;
            }
            let name = strip_bin_name(fname);
            bins.push(BinInput { name, path });
        }
    } else {
        for p in inputs {
            if p.is_dir() {
                continue;
            }
            if !p.is_file() {
                return Err(format!("Input file '{}' does not exist", p.display()));
            }
            if fs::metadata(p).map(|m| m.len() == 0).unwrap_or(true) {
                continue;
            }
            let fname = p
                .file_name()
                .and_then(|n| n.to_str())
                .ok_or_else(|| format!("Invalid filename '{}'", p.display()))?;
            let name = strip_bin_name(fname);
            bins.push(BinInput {
                name,
                path: p.clone(),
            });
        }
    }

    if bins.is_empty() {
        return Err(format!(
            "No non-empty input bins found (extension '{}'). Check -i and -x.",
            ext_dot
        ));
    }

    bins.sort_by(|a, b| a.name.cmp(&b.name).then_with(|| a.path.cmp(&b.path)));
    for pair in bins.windows(2) {
        if pair[0].name == pair[1].name {
            return Err(format!(
                "Duplicate input bin ID '{}': '{}' collides with '{}'",
                pair[0].name,
                pair[0].path.display(),
                pair[1].path.display()
            ));
        }
    }
    Ok(bins)
}

/// Collects protein files from `protein_dir` for `--resume`, rejecting duplicate bin IDs.
fn collect_resume_protein_files(protein_dir: &Path) -> Result<Vec<(String, PathBuf)>, String> {
    let entries = fs::read_dir(protein_dir)
        .map_err(|e| format!("Failed to read '{}': {}", protein_dir.display(), e))?;
    let mut faa_entries = Vec::new();
    for entry in entries {
        let entry = entry.map_err(|e| format!("Failed to read entry in '{}': {}", protein_dir.display(), e))?;
        let p = entry.path();
        if p.is_file() {
            if let Some(fname) = p.file_name().and_then(|s| s.to_str()) {
                let name = strip_bin_name(fname);
                faa_entries.push((name, p));
            }
        }
    }
    faa_entries.sort_by(|a, b| a.0.cmp(&b.0).then_with(|| a.1.cmp(&b.1)));
    for pair in faa_entries.windows(2) {
        if pair[0].0 == pair[1].0 {
            return Err(format!(
                "Duplicate protein file ID '{}' in '{}': '{}' collides with '{}'",
                pair[0].0,
                protein_dir.display(),
                pair[0].1.display(),
                pair[1].1.display()
            ));
        }
    }
    if faa_entries.is_empty() {
        return Err(format!("No protein files found in '{}'", protein_dir.display()));
    }
    Ok(faa_entries)
}

/// Strips `.gz` and the FASTA/FAA extension to recover CheckM2's bin basename.
pub fn strip_bin_name(filename: &str) -> String {
    let base = filename.strip_suffix(".gz").unwrap_or(filename);
    match base.rfind('.') {
        Some(idx) if idx > 0 => base[..idx].to_string(),
        _ => base.to_string(),
    }
}

fn find_executable(name: &str, extra_dirs: &[&str]) -> Option<PathBuf> {
    if let Ok(exe) = std::env::current_exe() {
        if let Some(dir) = exe.parent() {
            let cand = dir.join(name);
            if cand.is_file() {
                return Some(cand);
            }
        }
    }
    if let Ok(bin_dir) = std::env::var("DANASEQ_BIN_DIR") {
        if !bin_dir.is_empty() {
            let cand = Path::new(&bin_dir).join(name);
            if cand.is_file() {
                return Some(cand);
            }
        }
    }
    for dir in extra_dirs {
        let cand = Path::new(dir).join(name);
        if cand.is_file() {
            return Some(cand);
        }
    }
    if let Ok(path_var) = std::env::var("PATH") {
        for dir in std::env::split_paths(&path_var) {
            let cand = dir.join(name);
            if cand.is_file() {
                return Some(cand);
            }
        }
    }
    None
}

/// Resolves the ORF caller binary using a custom executable lookup function.
///
/// In `GeneCaller::Auto` mode, prefers `prodigal` for CheckM2 1.1.0 feature parity
/// and falls back to `orfcall-rs` when `prodigal` is not available.
pub fn resolve_gene_caller_with<F>(
    pref: GeneCaller,
    find: F,
) -> Result<(GeneCaller, PathBuf), String>
where
    F: Fn(&str, &[&str]) -> Option<PathBuf>,
{
    let extra_rust: [&str; 0] = [];
    let extra_std = ["/usr/local/bin", "/usr/bin"];
    match pref {
        GeneCaller::OrfcallRs => {
            let bin = find("orfcall-rs", &extra_rust)
                .ok_or_else(|| "Requested --gene-caller orfcall-rs but binary not found".to_string())?;
            Ok((GeneCaller::OrfcallRs, bin))
        }
        GeneCaller::Prodigal => {
            let bin = find("prodigal", &extra_std)
                .ok_or_else(|| "Requested --gene-caller prodigal but binary not found".to_string())?;
            Ok((GeneCaller::Prodigal, bin))
        }
        GeneCaller::Auto => {
            if let Some(bin) = find("prodigal", &extra_std) {
                Ok((GeneCaller::Prodigal, bin))
            } else if let Some(bin) = find("orfcall-rs", &extra_rust) {
                Ok((GeneCaller::OrfcallRs, bin))
            } else {
                Err("Neither prodigal nor orfcall-rs found in PATH".to_string())
            }
        }
    }
}

fn resolve_gene_caller(pref: GeneCaller) -> Result<(GeneCaller, PathBuf), String> {
    resolve_gene_caller_with(pref, find_executable)
}

fn run_single_bin_gene_call(
    bin: &BinInput,
    protein_dir: &Path,
    caller: GeneCaller,
    caller_bin: &Path,
    forced_ttable: Option<u8>,
) -> Result<BinCallResult, String> {
    let genome_stats = compute_genome_stats(&bin.path)?;
    let tables: Vec<u8> = match forced_ttable {
        Some(t) => vec![t],
        None => vec![11, 4],
    };

    let mut temp_guard = TempFileGuard::new();

    // Prodigal cannot read .gz directly, so decompress into a fresh temporary FASTA when needed.
    let input_for_caller = if caller == GeneCaller::Prodigal
        && bin
            .path
            .extension()
            .and_then(|e| e.to_str())
            .map(|e| e.eq_ignore_ascii_case("gz"))
            .unwrap_or(false)
    {
        let tmp_fa = protein_dir.join(format!(".tmp_{}.{}.fna", bin.name, next_temp_tag()));
        temp_guard.track(tmp_fa.clone());
        let mut reader = open_maybe_gz(&bin.path)
            .map_err(|e| format!("Failed to decompress '{}': {}", bin.path.display(), e))?;
        let mut out = BufWriter::new(
            OpenOptions::new()
                .write(true)
                .create_new(true)
                .open(&tmp_fa)
                .map_err(|e| format!("Failed to create '{}': {}", tmp_fa.display(), e))?,
        );
        std::io::copy(&mut reader, &mut out)
            .map_err(|e| format!("Failed copying decompressed FASTA: {}", e))?;
        out.flush().map_err(|e| e.to_string())?;
        tmp_fa
    } else {
        bin.path.clone()
    };

    let mut winner_by_table: HashMap<u8, (PathBuf, f64)> = HashMap::new();
    for &tt in &tables {
        let make_attempt_paths = |label: &str| -> (PathBuf, PathBuf) {
            let tag = next_temp_tag();
            (
                protein_dir.join(format!(".{}.tt{}.{}.{}.faa.tmp", bin.name, tt, label, tag)),
                protein_dir.join(format!(".{}.tt{}.{}.{}.gff.tmp", bin.name, tt, label, tag)),
            )
        };

        let (winner_faa_t, winner_gff_t) = match caller {
            GeneCaller::OrfcallRs => {
                let (faa_t, gff_t) = make_attempt_paths("orfcall");
                temp_guard.track(faa_t.clone());
                temp_guard.track(gff_t.clone());
                let status = Command::new(caller_bin)
                    .arg("-i")
                    .arg(&input_for_caller)
                    .arg("-a")
                    .arg(&faa_t)
                    .arg("-o")
                    .arg(&gff_t)
                    .arg("-g")
                    .arg(tt.to_string())
                    .arg("-t")
                    .arg("1")
                    .arg("-q")
                    .stdout(Stdio::null())
                    .stderr(Stdio::null())
                    .status()
                    .map_err(|e| format!("Failed to launch orfcall-rs: {}", e))?;
                if !status.success() {
                    return Err(format!(
                        "orfcall-rs failed on '{}' (table {}) with status {}",
                        bin.name, tt, status
                    ));
                }
                if !faa_t.is_file() {
                    return Err(format!(
                        "orfcall-rs exited successfully on '{}' (table {}) without creating '{}'",
                        bin.name,
                        tt,
                        faa_t.display()
                    ));
                }
                (faa_t, gff_t)
            }
            GeneCaller::Prodigal | GeneCaller::Auto => {
                let proc_mode = if genome_stats.genome_size < 100_000 {
                    "meta"
                } else {
                    "single"
                };
                let run_prod = |mode: &str, faa_path: &Path, gff_path: &Path| -> Result<(), String> {
                    let gff_file = OpenOptions::new()
                        .write(true)
                        .create_new(true)
                        .open(gff_path)
                        .map_err(|e| format!("Failed to create '{}': {}", gff_path.display(), e))?;
                    let status = Command::new(caller_bin)
                        .arg("-p")
                        .arg(mode)
                        .arg("-q")
                        .arg("-m")
                        .arg("-f")
                        .arg("gff")
                        .arg("-g")
                        .arg(tt.to_string())
                        .arg("-a")
                        .arg(faa_path)
                        .arg("-i")
                        .arg(&input_for_caller)
                        .stdout(Stdio::from(gff_file))
                        .stderr(Stdio::null())
                        .status()
                        .map_err(|e| format!("Failed to launch prodigal: {}", e))?;
                    if !status.success() {
                        return Err(format!(
                            "prodigal (-p {}) failed on '{}' (table {}) with status {}",
                            mode, bin.name, tt, status
                        ));
                    }
                    if !faa_path.is_file() {
                        return Err(format!(
                            "prodigal (-p {}) exited successfully on '{}' (table {}) without creating '{}'",
                            mode,
                            bin.name,
                            tt,
                            faa_path.display()
                        ));
                    }
                    Ok(())
                };

                if proc_mode == "meta" {
                    let (faa_m, gff_m) = make_attempt_paths("meta");
                    temp_guard.track(faa_m.clone());
                    temp_guard.track(gff_m.clone());
                    run_prod("meta", &faa_m, &gff_m)?;
                    (faa_m, gff_m)
                } else {
                    let (faa_s, gff_s) = make_attempt_paths("single");
                    temp_guard.track(faa_s.clone());
                    temp_guard.track(gff_s.clone());
                    let single_res = run_prod("single", &faa_s, &gff_s);
                    let single_has_orfs = single_res.is_ok()
                        && fs::metadata(&faa_s).map(|m| m.len() > 0).unwrap_or(false);
                    if single_has_orfs {
                        (faa_s, gff_s)
                    } else {
                        let _ = fs::remove_file(&faa_s);
                        let _ = fs::remove_file(&gff_s);
                        temp_guard.untrack(&faa_s);
                        temp_guard.untrack(&gff_s);
                        let (faa_m, gff_m) = make_attempt_paths("meta");
                        temp_guard.track(faa_m.clone());
                        temp_guard.track(gff_m.clone());
                        run_prod("meta", &faa_m, &gff_m)?;
                        (faa_m, gff_m)
                    }
                }
            }
        };

        let cd = if winner_gff_t.is_file() {
            compute_coding_density_from_gff(&winner_gff_t, genome_stats.genome_size)?
        } else {
            0.0
        };
        let _ = fs::remove_file(&winner_gff_t);
        temp_guard.untrack(&winner_gff_t);
        winner_by_table.insert(tt, (winner_faa_t, cd));
    }

    // Exact CheckM2 translation-table selection rule (`prodigal.py:143-148`).
    let best_tt = if let Some(t) = forced_ttable {
        t
    } else {
        let cd11 = winner_by_table.get(&11).map(|(_, cd)| *cd).unwrap_or(0.0);
        let cd4 = winner_by_table.get(&4).map(|(_, cd)| *cd).unwrap_or(0.0);
        if (cd4 - cd11 > 0.05) && cd4 > 0.7 {
            4
        } else {
            11
        }
    };

    let (winner_faa, coding_density) = winner_by_table.remove(&best_tt).ok_or_else(|| {
        format!(
            "No successful gene-calling output produced for '{}' (table {})",
            bin.name, best_tt
        )
    })?;
    let final_faa = protein_dir.join(format!("{}.faa", bin.name));
    fs::rename(&winner_faa, &final_faa).map_err(|e| {
        format!(
            "Failed to finalize '{}' -> '{}': {}",
            winner_faa.display(),
            final_faa.display(),
            e
        )
    })?;
    temp_guard.untrack(&winner_faa);
    drop(temp_guard);

    let protein_meta = compute_protein_metadata(&final_faa)?;

    Ok(BinCallResult {
        name: bin.name.clone(),
        faa_path: final_faa,
        ttable: best_tt,
        coding_density,
        genome_stats,
        protein_meta,
    })
}

/// Returns an informational notice when a `.pdbidx` database routes alignment to `protalign-rs`.
pub fn pdbidx_notice(db_path: &Path) -> Option<String> {
    let is_pdbidx = db_path
        .extension()
        .and_then(|e| e.to_str())
        .map(|e| e.eq_ignore_ascii_case("pdbidx"))
        .unwrap_or(false);
    if is_pdbidx {
        Some(format!(
            "[checkm2-rs] Notice: using protalign-rs (.pdbidx) approximate DIAMOND alternative ({}); KO counts may deviate slightly from CheckM2+DIAMOND.",
            db_path.display()
        ))
    } else {
        None
    }
}

fn run_diamond_alignment(
    faa_entries: &[(String, PathBuf)],
    diamond_dir: &Path,
    db_path: &Path,
    threads: usize,
    lowmem: bool,
    quiet: bool,
    owned: &mut OwnedArtifacts,
) -> Result<Vec<PathBuf>, String> {
    owned.ensure_dir(diamond_dir, true)?;

    let pdbidx_msg = pdbidx_notice(db_path);
    let is_pdbidx = pdbidx_msg.is_some();
    if let Some(msg) = pdbidx_msg {
        if !quiet {
            eprintln!("{}", msg);
        }
    }

    let aligner_bin = if is_pdbidx {
        find_executable("protalign-rs", &[])
            .ok_or_else(|| "Database is .pdbidx but protalign-rs was not found in PATH".to_string())?
    } else {
        find_executable("diamond", &["/usr/local/bin", "/usr/bin"])
            .ok_or_else(|| "DIAMOND binary not found in PATH".to_string())?
    };

    let mut out_files = Vec::new();
    let chunks: Vec<&[(String, PathBuf)]> = faa_entries.chunks(DIAMOND_CHUNK_SIZE).collect();

    for (ci, chunk) in chunks.iter().enumerate() {
        let out_tsv = if chunks.len() == 1 {
            diamond_dir.join("DIAMOND_RESULTS.tsv")
        } else {
            diamond_dir.join(format!("DIAMOND_RESULTS_{}.tsv", ci))
        };
        let tag = next_temp_tag();
        let tmp_tsv = diamond_dir.join(format!(".DIAMOND_RESULTS_{}.{}.tsv.tmp", ci, tag));
        let query_faa = diamond_dir.join(format!(".query_chunk_{}.{}.faa", ci, tag));
        let mut temp_guard = TempFileGuard::new();
        temp_guard.track(tmp_tsv.clone());
        temp_guard.track(query_faa.clone());

        write_concatenated_faa(chunk, &query_faa)?;

        let output = if is_pdbidx {
            Command::new(&aligner_bin)
                .arg("blastp")
                .arg("--db")
                .arg(db_path)
                .arg("--query")
                .arg(&query_faa)
                .arg("-o")
                .arg(&tmp_tsv)
                .arg("-k")
                .arg("1")
                .arg("--query-cover")
                .arg(DIAMOND_QUERY_COVER)
                .arg("--subject-cover")
                .arg(DIAMOND_SUBJECT_COVER)
                .arg("--id")
                .arg(DIAMOND_PERCENT_ID)
                .arg("-e")
                .arg(DIAMOND_EVALUE)
                .arg("-t")
                .arg(threads.max(1).to_string())
                .stdout(Stdio::null())
                .stderr(Stdio::piped())
                .output()
                .map_err(|e| format!("Failed to run protalign-rs: {}", e))?
        } else {
            let block_size = if lowmem { "0.5" } else { "2.0" };
            let tmp_dir = diamond_dir.join(format!(".tmp_diamond_{}", tag));
            fs::create_dir(&tmp_dir)
                .map_err(|e| format!("Failed to create '{}': {}", tmp_dir.display(), e))?;
            let st = Command::new(&aligner_bin)
                .arg("blastp")
                .arg("--outfmt")
                .arg("6")
                .arg("--max-target-seqs")
                .arg("1")
                .arg("--query")
                .arg(&query_faa)
                .arg("-o")
                .arg(&tmp_tsv)
                .arg("--threads")
                .arg(threads.max(1).to_string())
                .arg("--db")
                .arg(db_path)
                .arg("--query-cover")
                .arg(DIAMOND_QUERY_COVER)
                .arg("--subject-cover")
                .arg(DIAMOND_SUBJECT_COVER)
                .arg("--id")
                .arg(DIAMOND_PERCENT_ID)
                .arg("--evalue")
                .arg(DIAMOND_EVALUE)
                .arg("--block-size")
                .arg(block_size)
                .arg("--tmpdir")
                .arg(&tmp_dir)
                .arg("--quiet")
                .stdout(Stdio::null())
                .stderr(Stdio::piped())
                .output()
                .map_err(|e| format!("Failed to run diamond blastp: {}", e))?;
            let _ = fs::remove_dir_all(&tmp_dir);
            st
        };

        if !output.status.success() {
            let err = String::from_utf8_lossy(&output.stderr);
            let tail: Vec<&str> = err.trim().lines().rev().take(5).collect();
            let tail: Vec<&str> = tail.into_iter().rev().collect();
            return Err(format!(
                "Protein aligner failed with {}: {}",
                output.status,
                tail.join(" | ")
            ));
        }
        fs::rename(&tmp_tsv, &out_tsv).map_err(|e| {
            format!(
                "Failed to finalize '{}' -> '{}': {}",
                tmp_tsv.display(),
                out_tsv.display(),
                e
            )
        })?;
        temp_guard.untrack(&tmp_tsv);
        owned.track_file(out_tsv.clone());
        out_files.push(out_tsv);
    }

    Ok(out_files)
}

fn write_concatenated_faa(entries: &[(String, PathBuf)], dest: &Path) -> Result<(), String> {
    let mut writer = BufWriter::with_capacity(
        256 * 1024,
        File::create(dest).map_err(|e| format!("Failed to create '{}': {}", dest.display(), e))?,
    );
    for (bin_name, faa_path) in entries {
        let mut reader = open_maybe_gz(faa_path)
            .map_err(|e| format!("Failed to open '{}': {}", faa_path.display(), e))?;
        let mut line = String::new();
        let mut cur_seq = String::new();
        let mut cur_id: Option<String> = None;

        loop {
            line.clear();
            let n = reader
                .read_line(&mut line)
                .map_err(|e| format!("Error reading '{}': {}", faa_path.display(), e))?;
            if n == 0 {
                break;
            }
            let trimmed = line.trim_end_matches(|c| c == '\n' || c == '\r');
            if trimmed.is_empty() {
                continue;
            }
            if let Some(hdr) = trimmed.strip_prefix('>') {
                if let Some(id) = cur_id.take() {
                    writeln!(writer, ">{}{}{}", bin_name, DIAMOND_HEADER_SEPARATOR, id)
                        .map_err(|e| e.to_string())?;
                    writeln!(writer, "{}", cur_seq).map_err(|e| e.to_string())?;
                }
                cur_id = Some(hdr.split(' ').next().unwrap_or("").to_string());
                cur_seq.clear();
            } else if cur_id.is_some() {
                cur_seq.push_str(trimmed);
            }
        }
        if let Some(id) = cur_id.take() {
            writeln!(writer, ">{}{}{}", bin_name, DIAMOND_HEADER_SEPARATOR, id)
                .map_err(|e| e.to_string())?;
            writeln!(writer, "{}", cur_seq).map_err(|e| e.to_string())?;
        }
    }
    writer.flush().map_err(|e| e.to_string())?;
    Ok(())
}

/// Evaluates whether a bin exhibits eukaryotic genomic/proteomic signatures
/// (for `--euk-guard`, disabled by default for strict CheckM2 compatibility).
///
/// Uses signals available directly from CheckM2's own feature vector and assembly stats:
/// 1. Presence of eukaryotic-specific KEGG pathways (Spliceosome, Ribosome biogenesis in
///    eukaryotes, Cell cycle - yeast, Meiosis - yeast, mRNA surveillance, Ubiquitin-mediated
///    proteolysis) with multiple distinct KOs.
/// 2. Large bin size with depressed prokaryotic coding density and/or low prokaryotic
///    UniRef100-KO annotation rate per CDS (typical of fungal/protist bins processed with a
///    prokaryotic ORF caller).
pub fn evaluate_euk_guard(
    schema: &KeggSchema,
    feature_vec: &[f64],
    total_ko_hits: u64,
    cds_count: u64,
    coding_density: Option<f64>,
    genome_size: Option<u64>,
) -> Option<String> {
    const EUK_PATHWAY_PREFIXES: &[&str] = &[
        "03040 ", // Spliceosome [PATH:ko03040]
        "03041 ", // Spliceosome [BR:ko03041]
        "03008 ", // Ribosome biogenesis in eukaryotes
        "03015 ", // mRNA surveillance pathway
        "04111 ", // Cell cycle - yeast
        "04113 ", // Meiosis - yeast
        "04120 ", // Ubiquitin mediated proteolysis
        "04138 ", // Autophagy - yeast
        "04139 ", // Mitophagy - yeast
        "04011 ", // MAPK signaling pathway - yeast
        "04144 ", // Endocytosis
    ];

    let pw_base = schema.metadata_len + schema.ko_count;
    let mut euk_pw_sum = 0.0f64;
    let mut euk_pw_hits = 0usize;
    let mut euk_ko_present = 0usize;

    for (pi, name) in schema.pathway_names.iter().enumerate() {
        if EUK_PATHWAY_PREFIXES.iter().any(|p| name.starts_with(p)) {
            let frac = feature_vec.get(pw_base + pi).copied().unwrap_or(0.0);
            if frac > 0.0 {
                euk_pw_sum += frac;
                let n_present = (frac * schema.pathways[pi].denominator).round() as usize;
                euk_ko_present += n_present;
                if frac >= 0.05 {
                    euk_pw_hits += 1;
                }
            }
        }
    }

    let ko_hit_rate = if cds_count > 0 {
        (total_ko_hits as f64) / (cds_count as f64)
    } else {
        0.0
    };
    let cd = coding_density.unwrap_or(1.0);
    let gsize = genome_size.unwrap_or(0);

    // Trigger 1: Strong eukaryotic pathway signal (e.g. fungi/protists hitting spliceosome,
    // eukaryotic ribosome biogenesis, yeast cell cycle/meiosis, mRNA surveillance).
    let strong_euk_pathways = euk_ko_present >= 15 && euk_pw_hits >= 3;
    // Trigger 2: Moderate eukaryotic pathway signal coupled with low prokaryotic coding density
    // or low prokaryotic KO hit rate.
    let moderate_euk_with_structure =
        euk_ko_present >= 8 && (cd < 0.78 || (gsize >= 4_000_000 && ko_hit_rate < 0.35));
    // Trigger 3: Classic eukaryotic assembly/ORF signature even when UniRef100-KO prokaryotic DB
    // lacks eukaryotic orthologs: large genome (>4 Mb) with low prokaryotic coding density (<0.74)
    // and depressed prokaryotic KO annotation rate (<0.20).
    let structural_euk = gsize >= 4_000_000 && cd < 0.74 && ko_hit_rate < 0.20;

    if strong_euk_pathways || moderate_euk_with_structure || structural_euk {
        let mut reasons = Vec::new();
        if euk_ko_present >= 8 {
            reasons.push(format!(
                "euk_pathways={} (euk_KOs={}, sum={:.2})",
                euk_pw_hits, euk_ko_present, euk_pw_sum
            ));
        }
        if coding_density.is_some() && cd < 0.78 {
            reasons.push(format!("low_prok_coding_density={:.3}", cd));
        }
        if gsize >= 4_000_000 {
            reasons.push(format!("size={:.2}Mb", (gsize as f64) / 1_000_000.0));
        }
        if ko_hit_rate < 0.35 {
            reasons.push(format!("prok_ko_rate={:.2}", ko_hit_rate));
        }
        Some(format!(
            "EUK_GUARD: likely eukaryotic bin ({}) - prokaryotic completeness/contamination unreliable",
            reasons.join(", ")
        ))
    } else {
        None
    }
}

/// Runs the complete `checkm2-rs predict` workflow and writes `quality_report.tsv`.
pub fn run_predict(cfg: &PredictConfig) -> Result<Vec<PredictionRow>, String> {
    let assets = resolve_assets(cfg.models_dir.as_deref(), cfg.data_dir.as_deref())?;
    let threads = cfg.threads.max(1);

    // Prepare output directory.
    if !cfg.resume {
        if cfg.output_dir.exists() {
            let is_non_empty = fs::read_dir(&cfg.output_dir)
                .map(|mut it| it.next().is_some())
                .unwrap_or(false);
            if is_non_empty && !cfg.force {
                return Err(format!(
                    "Output directory '{}' is not empty (use --force to overwrite)",
                    cfg.output_dir.display()
                ));
            }
        }
        fs::create_dir_all(&cfg.output_dir)
            .map_err(|e| format!("Failed to create '{}': {}", cfg.output_dir.display(), e))?;
    } else if !cfg.output_dir.is_dir() {
        return Err(format!(
            "Output directory '{}' does not exist for --resume",
            cfg.output_dir.display()
        ));
    }

    let user_supplied_protein_dir = cfg.protein_dir.is_some();
    let protein_dir = cfg
        .protein_dir
        .clone()
        .unwrap_or_else(|| cfg.output_dir.join("protein_files"));
    let diamond_dir = cfg.output_dir.join("diamond_output");
    let mut owned_artifacts = OwnedArtifacts::default();

    // 1. Load KEGG feature schema and LightGBM models.
    let schema = KeggSchema::load(&assets.data_dir)?;
    let general_comp_model = LgbmModel::from_file(&assets.models_dir.join("general_model_COMP.gbm"))?;
    let cont_model = LgbmModel::from_file(&assets.models_dir.join("model_CONT.gbm"))?;

    let need_specific = matches!(
        cfg.mode,
        ModelMode::Auto | ModelMode::Specific | ModelMode::AllModels
    );
    let (scaler, specific_cnn, ref_matrix) = if need_specific {
        let sc = MinMaxScaler::from_pickle_file(&assets.models_dir.join("scaler.sav"))?;
        let cnn = SpecificCnn::from_keras_file(&assets.models_dir.join("specific_model_COMP.keras"))?;
        let ref_m = if matches!(cfg.mode, ModelMode::Auto | ModelMode::AllModels) || cfg.dbg_cos {
            Some(SparseRefMatrix::from_npz_file(
                &assets.data_dir.join("min_ref_rsdata_v1.npz"),
                schema.specific_len,
            )?)
        } else {
            None
        };
        (Some(sc), Some(cnn), ref_m)
    } else {
        (None, None, None)
    };

    // 2. Gather per-bin protein metadata and (when nucleotide genomes are supplied) assembly stats.
    let mut bin_names: Vec<String> = Vec::new();
    let mut faa_entries: Vec<(String, PathBuf)> = Vec::new();
    let mut meta_by_bin: HashMap<String, ProteinMetadata> = HashMap::new();
    let mut call_stats_by_bin: HashMap<String, BinCallResult> = HashMap::new();
    let mut has_genome_cols = false;

    if cfg.resume {
        faa_entries = collect_resume_protein_files(&protein_dir)?;
        for (name, p) in &faa_entries {
            meta_by_bin.insert(name.clone(), compute_protein_metadata(p)?);
            bin_names.push(name.clone());
        }
    } else if cfg.genes_supplied {
        let bins = discover_bins(&cfg.inputs, &cfg.extension)?;
        for b in &bins {
            faa_entries.push((b.name.clone(), b.path.clone()));
            meta_by_bin.insert(b.name.clone(), compute_protein_metadata(&b.path)?);
            bin_names.push(b.name.clone());
        }
    } else if cfg.diamond_results.is_some() && cfg.protein_dir.is_some() {
        // Precomputed protein files + DIAMOND TSV + nucleotide bins for full 14-column output.
        let bins = discover_bins(&cfg.inputs, &cfg.extension)?;
        has_genome_cols = true;
        for b in &bins {
            let faa_path = protein_dir.join(format!("{}.faa", b.name));
            if !faa_path.is_file() {
                return Err(format!(
                    "Expected protein file '{}' for bin '{}'",
                    faa_path.display(),
                    b.name
                ));
            }
            let genome_stats = compute_genome_stats(&b.path)?;
            let protein_meta = compute_protein_metadata(&faa_path)?;
            let approx_cd = if genome_stats.genome_size > 0 {
                ((protein_meta.aa_length * 3) as f64 / genome_stats.genome_size as f64).min(1.0)
            } else {
                0.0
            };
            call_stats_by_bin.insert(
                b.name.clone(),
                BinCallResult {
                    name: b.name.clone(),
                    faa_path: faa_path.clone(),
                    ttable: cfg.ttable.unwrap_or(11),
                    coding_density: approx_cd,
                    genome_stats,
                    protein_meta: protein_meta.clone(),
                },
            );
            faa_entries.push((b.name.clone(), faa_path));
            meta_by_bin.insert(b.name.clone(), protein_meta);
            bin_names.push(b.name.clone());
        }
    } else {
        // Full nucleotide bin workflow: call genes in parallel across `threads`.
        let bins = discover_bins(&cfg.inputs, &cfg.extension)?;
        owned_artifacts.ensure_dir(&protein_dir, !user_supplied_protein_dir)?;
        let (caller, caller_bin) = resolve_gene_caller(cfg.gene_caller)?;
        if !cfg.quiet {
            eprintln!(
                "[checkm2-rs] Using gene caller: {} ({})",
                caller.as_str(),
                caller_bin.display()
            );
        }
        has_genome_cols = true;

        let next_idx = AtomicUsize::new(0);
        let results_mutex: Mutex<Vec<Result<BinCallResult, String>>> = Mutex::new(Vec::new());
        let n_workers = threads.min(bins.len()).max(1);

        std::thread::scope(|s| {
            for _ in 0..n_workers {
                let next_idx = &next_idx;
                let results_mutex = &results_mutex;
                let bins = &bins;
                let protein_dir = &protein_dir;
                let caller_bin = &caller_bin;
                s.spawn(move || loop {
                    let idx = next_idx.fetch_add(1, Ordering::Relaxed);
                    if idx >= bins.len() {
                        break;
                    }
                    let res = run_single_bin_gene_call(
                        &bins[idx],
                        protein_dir,
                        caller,
                        caller_bin,
                        cfg.ttable,
                    );
                    results_mutex.lock().unwrap().push(res);
                });
            }
        });

        let mut called = Vec::with_capacity(bins.len());
        for res in results_mutex.into_inner().unwrap() {
            called.push(res?);
        }
        called.sort_by(|a, b| a.name.cmp(&b.name));
        for c in called {
            if !user_supplied_protein_dir {
                owned_artifacts.track_file(c.faa_path.clone());
            }
            bin_names.push(c.name.clone());
            faa_entries.push((c.name.clone(), c.faa_path.clone()));
            meta_by_bin.insert(c.name.clone(), c.protein_meta.clone());
            call_stats_by_bin.insert(c.name.clone(), c);
        }
    }

    // 3. Obtain DIAMOND KO annotation files.
    let diamond_files: Vec<PathBuf> = if let Some(ref precomp) = cfg.diamond_results {
        if !precomp.is_file() {
            return Err(format!(
                "Precomputed DIAMOND results file '{}' does not exist",
                precomp.display()
            ));
        }
        vec![precomp.clone()]
    } else if cfg.resume {
        let mut found = Vec::new();
        let entries = fs::read_dir(&diamond_dir)
            .map_err(|e| format!("Failed to read '{}': {}", diamond_dir.display(), e))?;
        for entry in entries.flatten() {
            let p = entry.path();
            if p.is_file() {
                if let Some(fname) = p.file_name().and_then(|s| s.to_str()) {
                    if fname.starts_with("DIAMOND_RESULTS") {
                        found.push(p);
                    }
                }
            }
        }
        found.sort();
        if found.is_empty() {
            return Err(format!(
                "No DIAMOND_RESULTS* files found in '{}' for --resume",
                diamond_dir.display()
            ));
        }
        found
    } else {
        let db_path = resolve_database_path(cfg.database_path.as_deref(), &assets.models_dir)?;
        run_diamond_alignment(
            &faa_entries,
            &diamond_dir,
            &db_path,
            threads,
            cfg.lowmem,
            cfg.quiet,
            &mut owned_artifacts,
        )?
    };

    let diamond_refs: Vec<&Path> = diamond_files.iter().map(|p| p.as_path()).collect();
    let single_fallback = if bin_names.len() == 1 {
        Some(bin_names[0].as_str())
    } else {
        None
    };
    let annot = parse_diamond_results(&diamond_refs, &schema, single_fallback)?;

    // 4. Construct exact 21,241-column feature vectors in sorted bin order.
    let empty_ko_map: HashMap<usize, u32> = HashMap::new();
    let feature_rows: Vec<Vec<f64>> = bin_names
        .iter()
        .map(|name| {
            let meta = &meta_by_bin[name];
            let kos = annot.ko_counts_by_genome.get(name).unwrap_or(&empty_ko_map);
            schema.build_feature_vector(meta, kos)
        })
        .collect();

    // 5. Run pure-Rust LightGBM General Completeness & Contamination models.
    let mut general_comps = general_comp_model.predict_batch(&feature_rows, threads);
    let mut conts = cont_model.predict_batch(&feature_rows, threads);
    for v in &mut general_comps {
        *v = v.clamp(0.0, 100.0);
    }
    for v in &mut conts {
        if *v < 0.0 {
            *v = 0.0;
        }
    }

    // 6. Run pure-Rust MinMaxScaler + Specific 1D CNN + Sparse Cosine Router when requested.
    let (specific_comps, csm_vals) = if need_specific {
        let sc = scaler.as_ref().unwrap();
        let cnn = specific_cnn.as_ref().unwrap();
        let scaled_rows: Vec<Vec<f64>> = feature_rows.iter().map(|r| sc.transform(r)).collect();
        let specs = cnn.predict_batch(&scaled_rows, threads);
        let csms = if let Some(ref rm) = ref_matrix {
            rm.max_cosine_batch(&scaled_rows, threads)
        } else {
            vec![0.0; feature_rows.len()]
        };
        (specs, csms)
    } else {
        (vec![0.0; feature_rows.len()], vec![0.0; feature_rows.len()])
    };

    // 7. Combine predictions, apply cosine router & optional eukaryote guard.
    let mut rows = Vec::with_capacity(bin_names.len());
    for i in 0..bin_names.len() {
        let name = &bin_names[i];
        let gen_c = general_comps[i];
        let spec_c = specific_comps[i];
        let cont = conts[i];
        let cos = csm_vals[i];
        let aa_len = feature_rows[i][20];

        let (final_comp, model_used) = match cfg.mode {
            ModelMode::General => (gen_c, "Gradient Boost (General Model)"),
            ModelMode::Specific => (spec_c, "Neural Network (Specific Model)"),
            ModelMode::Auto | ModelMode::AllModels => cosine_decider(gen_c, spec_c, cos, aa_len),
        };

        let mut note = if need_specific {
            divergence_note(gen_c, spec_c)
        } else {
            "None".to_string()
        };

        let call_info = call_stats_by_bin.get(name);
        if cfg.euk_guard {
            let total_hits = annot.total_hits_by_genome.get(name).copied().unwrap_or(0);
            let cds = meta_by_bin[name].cds_count;
            let cd = call_info.map(|c| c.coding_density);
            let gsize = call_info.map(|c| c.genome_stats.genome_size);
            if let Some(euk_msg) =
                evaluate_euk_guard(&schema, &feature_rows[i], total_hits, cds, cd, gsize)
            {
                if note == "None" {
                    note = euk_msg;
                } else {
                    note = format!("{}; {}", note, euk_msg);
                }
            }
        }

        rows.push(PredictionRow {
            name: name.clone(),
            completeness: final_comp,
            completeness_general: gen_c,
            completeness_specific: spec_c,
            contamination: cont,
            model_used: model_used.to_string(),
            cosine_similarity: cos,
            ttable: if has_genome_cols {
                call_info.map(|c| c.ttable)
            } else {
                None
            },
            coding_density: if has_genome_cols {
                call_info.map(|c| c.coding_density)
            } else {
                None
            },
            contig_n50: if has_genome_cols {
                call_info.map(|c| c.genome_stats.contig_n50)
            } else {
                None
            },
            avg_gene_len: if has_genome_cols {
                call_info.map(|c| c.protein_meta.avg_gene_len)
            } else {
                None
            },
            genome_size: if has_genome_cols {
                call_info.map(|c| c.genome_stats.genome_size)
            } else {
                None
            },
            gc_content: if has_genome_cols {
                call_info.map(|c| c.genome_stats.gc_content)
            } else {
                None
            },
            total_cds: if has_genome_cols {
                call_info.map(|c| c.protein_meta.cds_count)
            } else {
                None
            },
            total_contigs: if has_genome_cols {
                call_info.map(|c| c.genome_stats.total_contigs)
            } else {
                None
            },
            max_contig_len: if has_genome_cols {
                call_info.map(|c| c.genome_stats.max_contig_length)
            } else {
                None
            },
            additional_notes: note,
        });
    }

    // 8. Write exact CheckM2 1.1.0 quality_report.tsv.
    let report_path = cfg.output_dir.join("quality_report.tsv");
    let tsv_content = format_quality_report(&rows, cfg.mode, has_genome_cols, cfg.dbg_cos);
    fs::write(&report_path, &tsv_content)
        .map_err(|e| format!("Failed to write '{}': {}", report_path.display(), e))?;

    if !cfg.quiet {
        eprintln!(
            "[checkm2-rs] Scored {} bins -> {}",
            rows.len(),
            report_path.display()
        );
    }

    if cfg.stdout {
        print!("{}", tsv_content);
    }

    if cfg.remove_intermediates {
        owned_artifacts.cleanup();
    }

    Ok(rows)
}

pub fn round_dp(val: f64, dp: i32) -> f64 {
    let factor = 10f64.powi(dp);
    let r = (val * factor).round() / factor;
    if r == 0.0 {
        0.0
    } else {
        r
    }
}

/// Formats `quality_report.tsv` matching CheckM2 1.1.0 column names and rounding.
pub fn format_quality_report(
    rows: &[PredictionRow],
    mode: ModelMode,
    include_genome_cols: bool,
    dbg_cos: bool,
) -> String {
    let mut out = String::new();
    let mut header: Vec<&str> = vec!["Name"];
    match mode {
        ModelMode::Auto => {
            header.push("Completeness");
            header.push("Contamination");
            header.push("Completeness_Model_Used");
        }
        ModelMode::General => {
            header.push("Completeness_General");
            header.push("Contamination");
        }
        ModelMode::Specific => {
            header.push("Completeness_Specific");
            header.push("Contamination");
        }
        ModelMode::AllModels => {
            header.push("Completeness_General");
            header.push("Contamination");
            header.push("Completeness_Specific");
            header.push("Completeness_Model_Used");
        }
    }
    if include_genome_cols {
        header.extend_from_slice(&[
            "Translation_Table_Used",
            "Coding_Density",
            "Contig_N50",
            "Average_Gene_Length",
            "Genome_Size",
            "GC_Content",
            "Total_Coding_Sequences",
            "Total_Contigs",
            "Max_Contig_Length",
        ]);
    }
    if dbg_cos {
        header.push("Cosine_Similarity");
    }
    header.push("Additional_Notes");
    out.push_str(&header.join("\t"));
    out.push('\n');

    for r in rows {
        let mut cols: Vec<String> = vec![r.name.clone()];
        match mode {
            ModelMode::Auto => {
                cols.push(format!("{}", round_dp(r.completeness, 2)));
                cols.push(format!("{}", round_dp(r.contamination, 2)));
                cols.push(r.model_used.clone());
            }
            ModelMode::General => {
                cols.push(format!("{}", round_dp(r.completeness_general, 2)));
                cols.push(format!("{}", round_dp(r.contamination, 2)));
            }
            ModelMode::Specific => {
                cols.push(format!("{}", round_dp(r.completeness_specific, 2)));
                cols.push(format!("{}", round_dp(r.contamination, 2)));
            }
            ModelMode::AllModels => {
                cols.push(format!("{}", round_dp(r.completeness_general, 2)));
                cols.push(format!("{}", round_dp(r.contamination, 2)));
                cols.push(format!("{}", round_dp(r.completeness_specific, 2)));
                cols.push(r.model_used.clone());
            }
        }
        if include_genome_cols {
            cols.push(format!("{}", r.ttable.unwrap_or(11)));
            cols.push(format!("{}", round_dp(r.coding_density.unwrap_or(0.0), 3)));
            cols.push(format!("{}", r.contig_n50.unwrap_or(0)));
            cols.push(format!("{}", r.avg_gene_len.unwrap_or(0.0)));
            cols.push(format!("{}", r.genome_size.unwrap_or(0)));
            cols.push(format!("{}", round_dp(r.gc_content.unwrap_or(0.0), 2)));
            cols.push(format!("{}", r.total_cds.unwrap_or(0)));
            cols.push(format!("{}", r.total_contigs.unwrap_or(0)));
            cols.push(format!("{}", r.max_contig_len.unwrap_or(0)));
        }
        if dbg_cos {
            cols.push(format!("{}", round_dp(r.cosine_similarity, 2)));
        }
        cols.push(r.additional_notes.clone());
        out.push_str(&cols.join("\t"));
        out.push('\n');
    }

    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::os::unix::fs::PermissionsExt;

    fn write_executable_script(path: &Path, body: &str) {
        {
            let mut f = File::create(path).unwrap();
            f.write_all(body.as_bytes()).unwrap();
            f.sync_all().unwrap();
        }
        let mut perms = fs::metadata(path).unwrap().permissions();
        perms.set_mode(0o755);
        fs::set_permissions(path, perms).unwrap();
    }

    fn setup_minimal_general_assets(root: &Path) -> (PathBuf, PathBuf) {
        let models_dir = root.join("models");
        let data_dir = root.join("data");
        fs::create_dir_all(&models_dir).unwrap();
        fs::create_dir_all(&data_dir).unwrap();

        let tiny_lgbm = "\
tree
version=v3
num_class=1
num_tree_per_iteration=1
label_index=0
max_feature_idx=22
objective=regression

Tree=0
num_leaves=2
num_cat=0
split_feature=0
threshold=0.5
decision_type=2
left_child=-1
right_child=-2
leaf_value=80.0 95.0
shrinkage=1

end of trees
";
        fs::write(models_dir.join("general_model_COMP.gbm"), tiny_lgbm).unwrap();
        fs::write(models_dir.join("model_CONT.gbm"), tiny_lgbm).unwrap();

        let fo = r#"{"Metadata":["A","C","D","E","F","G","H","I","K","L","M","N","P","Q","R","S","T","V","W","Y","AALength","CDS"],"KO_Genes":["K00001"],"KO_Pathways":[],"KO_Modules":[],"KO_Categories":[]}"#;
        let pcm = r#"{"Kegg_ID":{},"KO_Pathways":{},"KO_Categories":{}}"#;
        let md = r#"{}"#;
        fs::write(data_dir.join("feature_ordering.json"), fo).unwrap();
        fs::write(data_dir.join("kegg_path_category_mapping.json"), pcm).unwrap();
        fs::write(data_dir.join("module_definitions.json"), md).unwrap();

        (models_dir, data_dir)
    }

    #[test]
    fn test_cleanup_preserves_precomputed_protein_dir_for_nested_equal_and_parent_paths() {
        let root = std::env::temp_dir().join(format!(
            "checkm2_rs_cleanup_protect_{}",
            std::process::id()
        ));
        let _ = fs::remove_dir_all(&root);
        fs::create_dir_all(&root).unwrap();

        let (models_dir, data_dir) = setup_minimal_general_assets(&root);
        let bins_dir = root.join("bins");
        fs::create_dir_all(&bins_dir).unwrap();
        fs::write(bins_dir.join("mag1.fna"), ">c1\nATGCATGCGCGC\n").unwrap();

        let diamond_tsv = root.join("DIAMOND_RESULTS.tsv");
        fs::write(
            &diamond_tsv,
            "mag1Ωc1_1\tUniRef100_A~K00001\t80.0\t100\t10\t0\t1\t100\t1\t100\t1e-50\t200\n",
        )
        .unwrap();

        // Test all three path geometries: nested inside out, equal to out, and parent-component escaping out.
        let cases: [(&str, Box<dyn Fn(&Path) -> (PathBuf, PathBuf)>); 3] = [
            (
                "nested",
                Box::new(|case_root: &Path| {
                    let out = case_root.join("out");
                    let pdir = out.join("precomp_proteins");
                    (out, pdir)
                }),
            ),
            (
                "equal",
                Box::new(|case_root: &Path| {
                    let out = case_root.join("out");
                    (out.clone(), out)
                }),
            ),
            (
                "parent_component",
                Box::new(|case_root: &Path| {
                    let out = case_root.join("out");
                    let pdir = out.join("..").join("precomp_proteins");
                    (out, pdir)
                }),
            ),
        ];

        for (label, make_paths) in cases {
            let case_root = root.join(label);
            let (out_dir, protein_dir) = make_paths(&case_root);
            fs::create_dir_all(&out_dir).unwrap();
            fs::create_dir_all(&protein_dir).unwrap();

            let precomp_faa = protein_dir.join("mag1.faa");
            let sentinel = protein_dir.join("unrelated_sentinel.txt");
            fs::write(&precomp_faa, ">c1_1\nMAAAA*\n").unwrap();
            fs::write(&sentinel, "do not delete").unwrap();

            let cfg = PredictConfig {
                inputs: vec![bins_dir.clone()],
                output_dir: out_dir.clone(),
                extension: ".fna".to_string(),
                genes_supplied: false,
                diamond_results: Some(diamond_tsv.clone()),
                protein_dir: Some(protein_dir.clone()),
                models_dir: Some(models_dir.clone()),
                data_dir: Some(data_dir.clone()),
                database_path: None,
                threads: 1,
                mode: ModelMode::General,
                gene_caller: GeneCaller::Auto,
                ttable: Some(11),
                lowmem: false,
                force: true,
                resume: false,
                stdout: false,
                remove_intermediates: true,
                dbg_cos: false,
                euk_guard: false,
                quiet: true,
            };

            let rows = run_predict(&cfg).unwrap_or_else(|e| panic!("{label} failed: {e}"));
            assert_eq!(rows.len(), 1, "{label}: expected 1 predicted bin");
            assert!(
                precomp_faa.is_file(),
                "{label}: precomputed protein input must survive --remove_intermediates"
            );
            assert_eq!(
                fs::read_to_string(&sentinel).unwrap(),
                "do not delete",
                "{label}: unrelated sentinel must survive --remove_intermediates"
            );
            let report = out_dir.join("quality_report.tsv");
            assert!(
                report.is_file(),
                "{label}: final quality_report.tsv must survive --remove_intermediates"
            );
            assert!(
                fs::read_to_string(&report).unwrap().contains("mag1"),
                "{label}: quality_report.tsv must contain bin row"
            );
        }

        let _ = fs::remove_dir_all(&root);
    }

    #[test]
    fn test_owned_artifacts_cleans_only_newly_created_items() {
        let root = std::env::temp_dir().join(format!(
            "checkm2_rs_owned_artifacts_{}",
            std::process::id()
        ));
        let _ = fs::remove_dir_all(&root);
        fs::create_dir_all(&root).unwrap();

        // 1. Fresh owned directory + tracked file are both removed on cleanup.
        let fresh_dir = root.join("protein_files");
        let mut owned = OwnedArtifacts::default();
        owned.ensure_dir(&fresh_dir, true).unwrap();
        let created_file = fresh_dir.join("bin1.faa");
        fs::write(&created_file, ">p1\nMAAA\n").unwrap();
        owned.track_file(created_file.clone());
        owned.cleanup();
        assert!(!created_file.exists());
        assert!(!fresh_dir.exists());

        // 2. Pre-existing directory with a sentinel file keeps the directory and sentinel.
        let existing_dir = root.join("existing_protein_files");
        fs::create_dir_all(&existing_dir).unwrap();
        let sentinel = existing_dir.join("sentinel.txt");
        fs::write(&sentinel, "keep").unwrap();
        let mut owned2 = OwnedArtifacts::default();
        owned2.ensure_dir(&existing_dir, true).unwrap();
        let new_file = existing_dir.join("bin2.faa");
        fs::write(&new_file, ">p2\nMAAA\n").unwrap();
        owned2.track_file(new_file.clone());
        owned2.cleanup();
        assert!(!new_file.exists());
        assert!(existing_dir.is_dir());
        assert_eq!(fs::read_to_string(&sentinel).unwrap(), "keep");

        // 3. User-supplied directory (allow_ownership=false) is never removed even when newly created.
        let user_dir = root.join("user_dir");
        let mut owned3 = OwnedArtifacts::default();
        owned3.ensure_dir(&user_dir, false).unwrap();
        owned3.cleanup();
        assert!(user_dir.is_dir());

        let _ = fs::remove_dir_all(&root);
    }

    #[test]
    fn test_failing_gene_caller_rejects_stale_and_partial_outputs() {
        let root = std::env::temp_dir().join(format!(
            "checkm2_rs_failing_caller_{}",
            std::process::id()
        ));
        let _ = fs::remove_dir_all(&root);
        fs::create_dir_all(&root).unwrap();

        let small_fna = root.join("stub.fna");
        fs::write(&small_fna, ">c1\nATGCATGCATGCATGC\n").unwrap();

        // 1. Nonzero exit with preexisting stale stub.faa.11 must return Err and publish no stub.faa.
        let pdir_stale = root.join("pdir_stale");
        fs::create_dir_all(&pdir_stale).unwrap();
        let stale_file = pdir_stale.join("stub.faa.11");
        fs::write(&stale_file, ">stale\nMLLLL*\n").unwrap();

        let fail_script = root.join("fail_only.sh");
        write_executable_script(&fail_script, "#!/bin/sh\nexit 1\n");

        let bin_small = BinInput {
            name: "stub".to_string(),
            path: small_fna.clone(),
        };
        let err_stale = run_single_bin_gene_call(
            &bin_small,
            &pdir_stale,
            GeneCaller::Prodigal,
            &fail_script,
            Some(11),
        )
        .unwrap_err();
        assert!(err_stale.contains("prodigal"), "unexpected error: {err_stale}");
        assert!(
            !pdir_stale.join("stub.faa").exists(),
            "failing child must not publish stub.faa from stale output"
        );
        assert_eq!(
            fs::read_to_string(&stale_file).unwrap(),
            ">stale\nMLLLL*\n",
            "preexisting file should not be renamed or promoted"
        );

        // 2. Nonzero exit after writing partial output (meta mode) must return Err and leave no output/temps.
        let partial_fail_script = root.join("partial_fail.sh");
        write_executable_script(
            &partial_fail_script,
            "#!/bin/sh\nfaa=\"\"\nwhile [ $# -gt 0 ]; do\n  if [ \"$1\" = \"-a\" ]; then\n    faa=\"$2\"\n    shift 2\n  else\n    shift 1\n  fi\ndone\nprintf '>partial\\nMAAA*\\n' > \"$faa\"\nprintf 'c1\\tprod\\tCDS\\t1\\t12\\t.\\t+\\t0\\tID=1\\n'\nexit 1\n",
        );

        let pdir_partial = root.join("pdir_partial");
        fs::create_dir_all(&pdir_partial).unwrap();
        assert!(run_single_bin_gene_call(
            &bin_small,
            &pdir_partial,
            GeneCaller::Prodigal,
            &partial_fail_script,
            Some(11),
        )
        .is_err());
        assert!(!pdir_partial.join("stub.faa").exists());
        assert_eq!(
            fs::read_dir(&pdir_partial).unwrap().count(),
            0,
            "failed partial attempt must not leave temporary files behind"
        );

        // 3. Large input (>=100kb) where both single and meta fail after partial writes must return Err.
        let large_fna = root.join("large.fna");
        let mut seq = String::from(">c1\n");
        seq.push_str(&"ATGC".repeat(26_000));
        seq.push('\n');
        fs::write(&large_fna, &seq).unwrap();
        let bin_large = BinInput {
            name: "large".to_string(),
            path: large_fna.clone(),
        };

        let pdir_large_fail = root.join("pdir_large_fail");
        fs::create_dir_all(&pdir_large_fail).unwrap();
        assert!(run_single_bin_gene_call(
            &bin_large,
            &pdir_large_fail,
            GeneCaller::Prodigal,
            &partial_fail_script,
            Some(11),
        )
        .is_err());
        assert!(!pdir_large_fail.join("large.faa").exists());
        assert_eq!(fs::read_dir(&pdir_large_fail).unwrap().count(), 0);

        // 4. Large input where single fails after partial write and meta succeeds publishes only meta output.
        let fallback_ok_script = root.join("fallback_ok.sh");
        write_executable_script(
            &fallback_ok_script,
            "#!/bin/sh\nmode=\"\"\nfaa=\"\"\nwhile [ $# -gt 0 ]; do\n  if [ \"$1\" = \"-p\" ]; then\n    mode=\"$2\"\n    shift 2\n  elif [ \"$1\" = \"-a\" ]; then\n    faa=\"$2\"\n    shift 2\n  else\n    shift 1\n  fi\ndone\nif [ \"$mode\" = \"single\" ]; then\n  printf '>bad_single\\nMMMM*\\n' > \"$faa\"\n  exit 1\nfi\nprintf '>good_meta\\nMAAAA*\\n' > \"$faa\"\nprintf 'c1\\tprod\\tCDS\\t1\\t18\\t.\\t+\\t0\\tID=1\\n'\nexit 0\n",
        );

        let pdir_fallback = root.join("pdir_fallback");
        fs::create_dir_all(&pdir_fallback).unwrap();
        let res = run_single_bin_gene_call(
            &bin_large,
            &pdir_fallback,
            GeneCaller::Prodigal,
            &fallback_ok_script,
            Some(11),
        )
        .unwrap();
        assert_eq!(res.faa_path, pdir_fallback.join("large.faa"));
        let published = fs::read_to_string(&res.faa_path).unwrap();
        assert!(published.contains(">good_meta"));
        assert!(!published.contains(">bad_single"));

        // 5. orfcall-rs nonzero exit after partial write returns Err and publishes no output.
        let pdir_orf = root.join("pdir_orf");
        fs::create_dir_all(&pdir_orf).unwrap();
        assert!(run_single_bin_gene_call(
            &bin_small,
            &pdir_orf,
            GeneCaller::OrfcallRs,
            &partial_fail_script,
            Some(11),
        )
        .is_err());
        assert!(!pdir_orf.join("stub.faa").exists());
        assert_eq!(fs::read_dir(&pdir_orf).unwrap().count(), 0);

        let _ = fs::remove_dir_all(&root);
    }

    #[test]
    fn test_discover_bins_and_resume_reject_duplicate_ids() {
        let root = std::env::temp_dir().join(format!(
            "checkm2_rs_dup_ids_{}",
            std::process::id()
        ));
        let _ = fs::remove_dir_all(&root);

        // 1. Paired compressed and plain inputs in one directory.
        let paired_dir = root.join("paired");
        fs::create_dir_all(&paired_dir).unwrap();
        let plain = paired_dir.join("sample.fna");
        let gz = paired_dir.join("sample.fna.gz");
        fs::write(&plain, ">c1\nACGT\n").unwrap();
        fs::write(&gz, b"dummy").unwrap();

        let err_dir = discover_bins(&[paired_dir.clone()], ".fna").unwrap_err();
        assert!(err_dir.contains("sample"));
        assert!(err_dir.contains(&plain.display().to_string()));
        assert!(err_dir.contains(&gz.display().to_string()));

        // 2. Explicit file list with matching basenames across directories.
        let dir_a = root.join("dir_a");
        let dir_b = root.join("dir_b");
        fs::create_dir_all(&dir_a).unwrap();
        fs::create_dir_all(&dir_b).unwrap();
        let fa = dir_a.join("binX.fna");
        let fb = dir_b.join("binX.fna");
        fs::write(&fa, ">c1\nACGT\n").unwrap();
        fs::write(&fb, ">c2\nTGCA\n").unwrap();

        let err_list = discover_bins(&[fa.clone(), fb.clone()], ".fna").unwrap_err();
        assert!(err_list.contains("binX"));
        assert!(err_list.contains(&fa.display().to_string()));
        assert!(err_list.contains(&fb.display().to_string()));

        // 3. Duplicate auxiliary protein stems in --resume protein_files directory.
        let pdir = root.join("resume_proteins");
        fs::create_dir_all(&pdir).unwrap();
        let paa = pdir.join("binR.faa");
        let paa_gz = pdir.join("binR.faa.gz");
        fs::write(&paa, ">p1\nMAAA\n").unwrap();
        fs::write(&paa_gz, b"dummy").unwrap();

        let err_res = collect_resume_protein_files(&pdir).unwrap_err();
        assert!(err_res.contains("binR"));
        assert!(err_res.contains(&paa.display().to_string()));
        assert!(err_res.contains(&paa_gz.display().to_string()));

        let _ = fs::remove_dir_all(&root);
    }
}
