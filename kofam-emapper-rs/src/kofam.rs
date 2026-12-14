//! KofamScan (`exec_annotation`) drop-in replacement.
//!
//! Supports two execution modes:
//! 1. Score-gating mode (`--tblout` or `--domtblout` + `--ko-list`): parses HMMER3
//!    tabular outputs and applies KofamScan's adaptive full/domain bitscore thresholds.
//! 2. Native Plan-7 HMM mode (`--faa` + `--profiles` + `--ko-list`): runs the built-in
//!    pure-Rust Plan-7 MSV/Viterbi/Forward/Null2 scorer (or delegates via `--hmmscan-bin`)
//!    directly on `.hmm` profiles and gates hits against `ko_list` in one pass.

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::Instant;

use crate::dp::{
    bias_filter_bits, evaluate_hit_full, exp_pvalue, forward_score_fast, gumbel_inv_pvalue,
    msv_score, viterbi_score, DpWorkspace, MsvOutcome,
};
use crate::fasta::ProteinDb;
use crate::hmm::{parse_hmm_file, Profile};
use crate::zlib::open_maybe_gzip;

/// Threshold evaluation type recorded in KOfam's `ko_list`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ScoreType {
    Full,
    Domain,
    None,
}

/// One parsed row of KOfam's `ko_list` file.
#[derive(Debug, Clone)]
pub struct KoEntry {
    pub knum: String,
    pub threshold: Option<f64>,
    pub score_type: ScoreType,
    pub profile_type: String,
    pub f_measure: Option<f64>,
    pub nseq: Option<u32>,
    pub nseq_used: Option<u32>,
    pub alen: Option<u32>,
    pub mlen: Option<u32>,
    pub eff_nseq: Option<f64>,
    pub re_pos: Option<f64>,
    pub definition: String,
}

/// Output format matching KofamScan `exec_annotation -f <format>`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum KofamFormat {
    DetailTsv,
    Detail,
    Mapper,
    MapperOneLine,
}

impl KofamFormat {
    pub fn parse(s: &str) -> Result<Self, String> {
        match s {
            "detail-tsv" => Ok(Self::DetailTsv),
            "detail" => Ok(Self::Detail),
            "mapper" => Ok(Self::Mapper),
            "mapper-one-line" => Ok(Self::MapperOneLine),
            other => Err(format!(
                "unknown --format '{}' (expected detail-tsv, detail, mapper, or mapper-one-line)",
                other
            )),
        }
    }
}

/// Configuration for the `kofam` subcommand.
#[derive(Debug, Clone)]
pub struct KofamConfig {
    pub ko_list: PathBuf,
    pub tblout: Option<PathBuf>,
    pub domtblout: Option<PathBuf>,
    pub faa: Option<PathBuf>,
    pub profiles: Option<PathBuf>,
    pub hmmscan_bin: Option<PathBuf>,
    pub output: Option<PathBuf>,
    pub json_out: Option<PathBuf>,
    pub format: KofamFormat,
    pub threshold_scale: f64,
    pub max_evalue: f64,
    pub significant_only: bool,
    pub report_unannotated: bool,
    pub threads: usize,
    pub f1: f64,
    pub f2: f64,
    pub f3: f64,
    pub max_mode: bool,
    pub use_bias: bool,
    pub ko_filter: Option<BTreeSet<String>>,
    pub max_profiles: Option<usize>,
}

impl Default for KofamConfig {
    fn default() -> Self {
        Self {
            ko_list: PathBuf::new(),
            tblout: None,
            domtblout: None,
            faa: None,
            profiles: None,
            hmmscan_bin: None,
            output: None,
            json_out: None,
            format: KofamFormat::DetailTsv,
            threshold_scale: 1.0,
            max_evalue: 0.01,
            significant_only: false,
            report_unannotated: false,
            threads: 2,
            f1: 0.02,
            f2: 0.001,
            f3: 1e-5,
            max_mode: false,
            use_bias: true,
            ko_filter: None,
            max_profiles: None,
        }
    }
}

/// Raw HMM hit prior to `ko_list` adaptive threshold evaluation.
#[derive(Debug, Clone)]
pub struct RawHmmHit {
    pub gene: String,
    pub ko: String,
    pub full_evalue: f64,
    pub full_score: f64,
    pub dom_evalue: f64,
    pub dom_score: f64,
}

/// Evaluated KofamScan hit ready for formatted output.
#[derive(Debug, Clone)]
pub struct KofamHit {
    pub significant: bool,
    pub gene: String,
    pub ko: String,
    pub threshold: Option<f64>,
    pub score: f64,
    pub evalue: f64,
    pub score_type: ScoreType,
    pub definition: String,
}

/// Summary telemetry for a `kofam` execution.
#[derive(Debug, Clone, Default)]
pub struct KofamStats {
    pub mode: String,
    pub ko_list_entries: usize,
    pub profiles_searched: usize,
    pub proteins_searched: usize,
    pub raw_hits: usize,
    pub reported_hits: usize,
    pub significant_hits: usize,
    pub annotated_genes: usize,
    pub unique_significant_kos: usize,
    pub elapsed_sec: f64,
}

/// Parses a KOfam `ko_list` TSV file (plain or gzip-compressed).
pub fn parse_ko_list(path: &Path) -> io::Result<HashMap<String, KoEntry>> {
    let reader = open_maybe_gzip(path)?;
    let br = BufReader::with_capacity(256 * 1024, reader);
    let mut map = HashMap::with_capacity(32_000);

    for (line_idx, line_res) in br.lines().enumerate() {
        let line = line_res?;
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        if line_idx == 0 && trimmed.starts_with("knum\t") {
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        if cols.len() < 3 {
            continue;
        }
        let knum = cols[0].trim().to_string();
        if knum.is_empty() || knum == "knum" {
            continue;
        }
        let threshold = parse_opt_f64(cols.get(1).copied().unwrap_or("-"));
        let score_type = match cols.get(2).map(|s| s.trim()).unwrap_or("-") {
            "full" => ScoreType::Full,
            "domain" => ScoreType::Domain,
            _ => ScoreType::None,
        };
        let profile_type = cols.get(3).map(|s| s.trim()).unwrap_or("-").to_string();
        let f_measure = parse_opt_f64(cols.get(4).copied().unwrap_or("-"));
        let nseq = parse_opt_u32(cols.get(5).copied().unwrap_or("-"));
        let nseq_used = parse_opt_u32(cols.get(6).copied().unwrap_or("-"));
        let alen = parse_opt_u32(cols.get(7).copied().unwrap_or("-"));
        let mlen = parse_opt_u32(cols.get(8).copied().unwrap_or("-"));
        let eff_nseq = parse_opt_f64(cols.get(9).copied().unwrap_or("-"));
        let re_pos = parse_opt_f64(cols.get(10).copied().unwrap_or("-"));
        let definition = cols
            .get(11)
            .map(|s| s.trim().to_string())
            .unwrap_or_default();

        map.insert(
            knum.clone(),
            KoEntry {
                knum,
                threshold,
                score_type,
                profile_type,
                f_measure,
                nseq,
                nseq_used,
                alen,
                mlen,
                eff_nseq,
                re_pos,
                definition,
            },
        );
    }
    Ok(map)
}

#[inline]
fn parse_opt_f64(s: &str) -> Option<f64> {
    let t = s.trim();
    if t.is_empty() || t == "-" {
        None
    } else {
        t.parse::<f64>().ok()
    }
}

#[inline]
fn parse_opt_u32(s: &str) -> Option<u32> {
    let t = s.trim();
    if t.is_empty() || t == "-" {
        None
    } else {
        t.parse::<u32>().ok()
    }
}

#[inline]
fn looks_like_ko(s: &str) -> bool {
    let b = s.as_bytes();
    b.len() == 6 && b[0] == b'K' && b[1..].iter().all(|c| c.is_ascii_digit())
}

#[inline]
fn normalize_ko_name(s: &str) -> &str {
    s.strip_suffix(".hmm").unwrap_or(s)
}

/// Parses an HMMER3 `--tblout` file (both `hmmsearch` and `hmmscan` column orders).
pub fn parse_tblout(
    path: &Path,
    ko_list: &HashMap<String, KoEntry>,
) -> io::Result<Vec<RawHmmHit>> {
    let reader = open_maybe_gzip(path)?;
    let br = BufReader::with_capacity(256 * 1024, reader);
    let mut hits = Vec::new();

    for line_res in br.lines() {
        let line = line_res?;
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = trimmed.split_whitespace().collect();
        if cols.len() < 9 {
            continue;
        }
        let c0 = normalize_ko_name(cols[0]);
        let c2 = normalize_ko_name(cols[2]);

        let (gene, ko) = if ko_list.contains_key(c2) || looks_like_ko(c2) {
            (cols[0].to_string(), c2.to_string())
        } else if ko_list.contains_key(c0) || looks_like_ko(c0) {
            (cols[2].to_string(), c0.to_string())
        } else {
            // Default hmmsearch convention: col 0 is target protein, col 2 is query HMM.
            (cols[0].to_string(), c2.to_string())
        };

        let full_evalue = match cols[4].parse::<f64>() {
            Ok(v) => v,
            Err(_) => continue,
        };
        let full_score = match cols[5].parse::<f64>() {
            Ok(v) => v,
            Err(_) => continue,
        };
        let dom_evalue = cols[7].parse::<f64>().unwrap_or(full_evalue);
        let dom_score = cols[8].parse::<f64>().unwrap_or(full_score);

        hits.push(RawHmmHit {
            gene,
            ko,
            full_evalue,
            full_score,
            dom_evalue,
            dom_score,
        });
    }
    Ok(hits)
}

/// Parses an HMMER3 `--domtblout` file and aggregates best single-domain score per `(gene, KO)`.
pub fn parse_domtblout(
    path: &Path,
    ko_list: &HashMap<String, KoEntry>,
) -> io::Result<Vec<RawHmmHit>> {
    let reader = open_maybe_gzip(path)?;
    let br = BufReader::with_capacity(256 * 1024, reader);
    let mut best: HashMap<(String, String), RawHmmHit> = HashMap::new();

    for line_res in br.lines() {
        let line = line_res?;
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = trimmed.split_whitespace().collect();
        if cols.len() < 15 {
            continue;
        }
        let c0 = normalize_ko_name(cols[0]);
        let c3 = normalize_ko_name(cols[3]);

        let (gene, ko) = if ko_list.contains_key(c3) || looks_like_ko(c3) {
            (cols[0].to_string(), c3.to_string())
        } else if ko_list.contains_key(c0) || looks_like_ko(c0) {
            (cols[3].to_string(), c0.to_string())
        } else {
            (cols[0].to_string(), c3.to_string())
        };

        let full_evalue = match cols[6].parse::<f64>() {
            Ok(v) => v,
            Err(_) => continue,
        };
        let full_score = match cols[7].parse::<f64>() {
            Ok(v) => v,
            Err(_) => continue,
        };
        let dom_evalue = cols[12]
            .parse::<f64>()
            .or_else(|_| cols[11].parse::<f64>())
            .unwrap_or(full_evalue);
        let dom_score = match cols[13].parse::<f64>() {
            Ok(v) => v,
            Err(_) => continue,
        };

        let key = (gene.clone(), ko.clone());
        match best.get_mut(&key) {
            Some(existing) => {
                if full_score > existing.full_score {
                    existing.full_score = full_score;
                    existing.full_evalue = full_evalue;
                }
                if dom_score > existing.dom_score
                    || (dom_score == existing.dom_score && dom_evalue < existing.dom_evalue)
                {
                    existing.dom_score = dom_score;
                    existing.dom_evalue = dom_evalue;
                }
            }
            None => {
                best.insert(
                    key,
                    RawHmmHit {
                        gene,
                        ko,
                        full_evalue,
                        full_score,
                        dom_evalue,
                        dom_score,
                    },
                );
            }
        }
    }

    let mut out: Vec<RawHmmHit> = best.into_values().collect();
    out.sort_by(|a, b| a.gene.cmp(&b.gene).then_with(|| a.ko.cmp(&b.ko)));
    Ok(out)
}

/// Applies KofamScan adaptive threshold rules to raw HMM hits.
pub fn gate_hits(
    raw_hits: &[RawHmmHit],
    ko_list: &HashMap<String, KoEntry>,
    threshold_scale: f64,
    max_evalue: f64,
    significant_only: bool,
) -> Vec<KofamHit> {
    // Deduplicate identical (gene, ko) pairs by keeping the strongest score.
    let mut best_pair: HashMap<(&str, &str), KofamHit> = HashMap::with_capacity(raw_hits.len());

    for raw in raw_hits {
        let entry = ko_list.get(raw.ko.as_str());
        let (score_type, raw_thresh, def) = match entry {
            Some(e) => (e.score_type, e.threshold, e.definition.as_str()),
            None => (ScoreType::None, None, ""),
        };

        let (score, evalue) = match score_type {
            ScoreType::Domain => (raw.dom_score, raw.dom_evalue),
            ScoreType::Full | ScoreType::None => (raw.full_score, raw.full_evalue),
        };

        let scaled_thresh = raw_thresh.map(|t| t * threshold_scale);
        let significant = match scaled_thresh {
            Some(t) if score_type != ScoreType::None => score >= t,
            _ => false,
        };

        if significant_only && !significant {
            continue;
        }
        if !significant && evalue > max_evalue {
            continue;
        }

        let candidate = KofamHit {
            significant,
            gene: raw.gene.clone(),
            ko: raw.ko.clone(),
            threshold: scaled_thresh,
            score,
            evalue,
            score_type,
            definition: def.to_string(),
        };

        let key = (raw.gene.as_str(), raw.ko.as_str());
        match best_pair.get_mut(&key) {
            Some(cur) => {
                if (candidate.significant && !cur.significant)
                    || (candidate.significant == cur.significant && candidate.score > cur.score)
                {
                    *cur = candidate;
                }
            }
            None => {
                best_pair.insert(key, candidate);
            }
        }
    }

    let mut out: Vec<KofamHit> = best_pair.into_values().collect();
    out.sort_by(|a, b| {
        a.gene
            .cmp(&b.gene)
            .then_with(|| b.significant.cmp(&a.significant))
            .then_with(|| {
                let ra = score_ratio(a);
                let rb = score_ratio(b);
                rb.total_cmp(&ra)
            })
            .then_with(|| b.score.total_cmp(&a.score))
            .then_with(|| a.evalue.total_cmp(&b.evalue))
            .then_with(|| a.ko.cmp(&b.ko))
    });
    out
}

#[inline]
fn score_ratio(hit: &KofamHit) -> f64 {
    match hit.threshold {
        Some(t) if t > 0.0 => hit.score / t,
        _ => 0.0,
    }
}

/// Resolves `--profiles` (single `.hmm`, `.hal` list, or directory of `.hmm` files) into paths.
pub fn resolve_profile_paths(
    profiles_path: &Path,
    ko_filter: Option<&BTreeSet<String>>,
    max_profiles: Option<usize>,
) -> io::Result<Vec<PathBuf>> {
    let mut paths = Vec::new();
    if profiles_path.is_dir() {
        for entry in fs::read_dir(profiles_path)? {
            let entry = entry?;
            let p = entry.path();
            if p.is_file() {
                let name = p.file_name().and_then(|n| n.to_str()).unwrap_or("");
                if name.ends_with(".hmm") || name.ends_with(".hmm.gz") {
                    if let Some(filt) = ko_filter {
                        let stem = name
                            .strip_suffix(".hmm.gz")
                            .or_else(|| name.strip_suffix(".hmm"))
                            .unwrap_or(name);
                        if !filt.contains(stem) {
                            continue;
                        }
                    }
                    paths.push(p);
                }
            }
        }
        paths.sort();
    } else if profiles_path
        .extension()
        .and_then(|e| e.to_str())
        .map(|e| e.eq_ignore_ascii_case("hal"))
        .unwrap_or(false)
    {
        let base_dir = profiles_path.parent().unwrap_or_else(|| Path::new("."));
        let reader = open_maybe_gzip(profiles_path)?;
        let br = BufReader::new(reader);
        for line_res in br.lines() {
            let line = line_res?;
            let trimmed = line.trim();
            if trimmed.is_empty() || trimmed.starts_with('#') {
                continue;
            }
            if let Some(filt) = ko_filter {
                let stem = Path::new(trimmed)
                    .file_name()
                    .and_then(|n| n.to_str())
                    .unwrap_or(trimmed);
                let stem = stem
                    .strip_suffix(".hmm.gz")
                    .or_else(|| stem.strip_suffix(".hmm"))
                    .unwrap_or(stem);
                if !filt.contains(stem) {
                    continue;
                }
            }
            let p = Path::new(trimmed);
            if p.is_absolute() {
                paths.push(p.to_path_buf());
            } else {
                paths.push(base_dir.join(p));
            }
        }
    } else {
        paths.push(profiles_path.to_path_buf());
    }

    if let Some(limit) = max_profiles {
        paths.truncate(limit);
    }
    Ok(paths)
}

/// Runs the built-in pure-Rust Plan-7 HMM search across `profiles` and `db`.
pub fn run_native_hmm_search(
    profiles: &[Profile],
    db: &ProteinDb,
    ko_list: &HashMap<String, KoEntry>,
    cfg: &KofamConfig,
) -> Vec<RawHmmHit> {
    if profiles.is_empty() || db.is_empty() {
        return Vec::new();
    }

    let n_models = profiles.len();
    let n_seqs = db.len();
    let max_m = profiles.iter().map(|p| p.length).max().unwrap_or(1);
    let n_threads = cfg.threads.max(1).min(n_models.max(1));
    let only_sig = cfg.significant_only
        || matches!(cfg.format, KofamFormat::Mapper | KofamFormat::MapperOneLine);

    // Longest-model-first LPT scheduling keeps worker threads balanced and profiles hot in cache.
    let mut order: Vec<usize> = (0..n_models).collect();
    order.sort_by(|&a, &b| profiles[b].length.cmp(&profiles[a].length).then_with(|| a.cmp(&b)));
    let next_pos = AtomicUsize::new(0);

    let per_thread_hits: Vec<Vec<(usize, usize, RawHmmHit)>> = std::thread::scope(|scope| {
        let mut handles = Vec::with_capacity(n_threads);
        for _ in 0..n_threads {
            let next_ref = &next_pos;
            let order_ref = &order;
            handles.push(scope.spawn(move || {
                let mut ws = DpWorkspace::new(max_m);
                let mut local_hits = Vec::new();

                loop {
                    let pos = next_ref.fetch_add(1, Ordering::Relaxed);
                    if pos >= order_ref.len() {
                        break;
                    }
                    let m_idx = order_ref[pos];
                    let prof = &profiles[m_idx];
                    let msv_thresh = gumbel_inv_pvalue(cfg.f1, prof.stats_msv) as f32;
                    let vit_thresh = gumbel_inv_pvalue(cfg.f2, prof.stats_vit);
                    let ko_name = normalize_ko_name(&prof.name).to_string();

                    let sig_floor: Option<f64> = if only_sig {
                        ko_list.get(ko_name.as_str()).and_then(|e| {
                            if e.score_type != ScoreType::None {
                                e.threshold.map(|t| t * cfg.threshold_scale)
                            } else {
                                Some(f64::INFINITY)
                            }
                        })
                    } else {
                        None
                    };
                    if let Some(floor) = sig_floor {
                        if !floor.is_finite() {
                            continue;
                        }
                    }

                    for s_idx in 0..n_seqs {
                        let seq = db.seq(s_idx);
                        if !cfg.max_mode {
                            let msv = msv_score(prof, seq, &mut ws, msv_thresh);
                            let msv_bits_opt = match msv {
                                MsvOutcome::Score(msv_bits) => {
                                    if msv_bits < msv_thresh {
                                        continue;
                                    }
                                    Some(msv_bits as f64)
                                }
                                MsvOutcome::Overflow => None,
                            };

                            let bias_est = if cfg.use_bias {
                                let b = bias_filter_bits(prof, seq);
                                if let Some(mb) = msv_bits_opt {
                                    if (mb - b) < (msv_thresh as f64) {
                                        continue;
                                    }
                                }
                                b
                            } else {
                                0.0
                            };

                            let vit_bits = viterbi_score(prof, seq, &mut ws);
                            if (vit_bits - bias_est) < vit_thresh {
                                continue;
                            }

                            let fwd_bits = forward_score_fast(prof, seq, &mut ws);
                            if !fwd_bits.is_finite() {
                                continue;
                            }
                            if let Some(floor) = sig_floor {
                                // Raw Forward score upper-bounds both full-sequence and domain scores.
                                if fwd_bits + 0.15 < floor {
                                    continue;
                                }
                            } else {
                                let fwd_p = exp_pvalue(fwd_bits + 0.15, prof.stats_fwd);
                                if (n_seqs as f64) * fwd_p > cfg.max_evalue {
                                    continue;
                                }
                            }
                        }

                        let eval =
                            evaluate_hit_full(prof, seq, n_seqs, cfg.use_bias, None, &mut ws);
                        let keep = if let Some(floor) = sig_floor {
                            eval.seq_score >= floor || eval.dom_score >= floor
                        } else {
                            eval.seq_evalue <= cfg.max_evalue || eval.dom_evalue <= cfg.max_evalue
                        };
                        if keep {
                            local_hits.push((
                                m_idx,
                                s_idx,
                                RawHmmHit {
                                    gene: db.id(s_idx).to_string(),
                                    ko: ko_name.clone(),
                                    full_evalue: eval.seq_evalue,
                                    full_score: eval.seq_score,
                                    dom_evalue: eval.dom_evalue,
                                    dom_score: eval.dom_score,
                                },
                            ));
                        }
                    }
                }
                local_hits
            }));
        }

        let mut all = Vec::with_capacity(n_threads);
        for h in handles {
            all.push(h.join().expect("kofam worker thread panicked"));
        }
        all
    });

    let mut combined: Vec<(usize, usize, RawHmmHit)> =
        per_thread_hits.into_iter().flatten().collect();
    combined.sort_by(|a, b| a.0.cmp(&b.0).then_with(|| a.1.cmp(&b.1)));
    combined.into_iter().map(|(_, _, h)| h).collect()
}

/// Loads all Plan-7 profiles from resolved profile paths, applying optional `ko_filter`.
fn load_profiles(
    paths: &[PathBuf],
    ko_filter: Option<&BTreeSet<String>>,
    max_profiles: Option<usize>,
) -> io::Result<Vec<Profile>> {
    let mut profiles = Vec::new();
    for p in paths {
        let models = parse_hmm_file(p)?;
        for m in models {
            let ko = normalize_ko_name(&m.name);
            if let Some(filt) = ko_filter {
                if !filt.contains(ko) {
                    continue;
                }
            }
            let idx = profiles.len();
            profiles.push(Profile::from_model(&m, idx));
            if let Some(limit) = max_profiles {
                if profiles.len() >= limit {
                    return Ok(profiles);
                }
            }
        }
    }
    Ok(profiles)
}

/// Delegates HMM search to an external `hmmsearch` / `hmmscan-rs` binary and parses its `--tblout`.
fn run_external_hmmscan(
    bin: &Path,
    profile_path: &Path,
    faa_path: &Path,
    ko_list: &HashMap<String, KoEntry>,
    cfg: &KofamConfig,
) -> io::Result<Vec<RawHmmHit>> {
    let tmp_path = std::env::temp_dir().join(format!(
        "kofam_emapper_rs_{}_{}.tbl",
        std::process::id(),
        Instant::now().elapsed().as_nanos()
    ));

    let bin_name = bin
        .file_name()
        .and_then(|n| n.to_str())
        .unwrap_or("hmmsearch");
    let mut cmd = Command::new(bin);
    if bin_name.contains("hmmscan-rs") {
        cmd.arg("search")
            .arg(profile_path)
            .arg(faa_path)
            .arg("--tblout")
            .arg(&tmp_path)
            .arg("--threads")
            .arg(cfg.threads.to_string())
            .arg("-E")
            .arg(cfg.max_evalue.max(1.0).to_string());
    } else {
        cmd.arg("--noali")
            .arg("--notextw")
            .arg("--cpu")
            .arg(cfg.threads.to_string())
            .arg("-E")
            .arg(cfg.max_evalue.max(1.0).to_string())
            .arg("--tblout")
            .arg(&tmp_path)
            .arg(profile_path)
            .arg(faa_path);
    }

    let status = cmd.status()?;
    if !status.success() {
        let _ = fs::remove_file(&tmp_path);
        return Err(io::Error::new(
            io::ErrorKind::Other,
            format!("external HMM binary '{}' exited with {}", bin.display(), status),
        ));
    }
    let hits = parse_tblout(&tmp_path, ko_list);
    let _ = fs::remove_file(&tmp_path);
    hits
}

/// Formats an E-value compactly matching KofamScan style (`1.2e-45`, `0.0031`).
fn format_evalue_clean(e: f64) -> String {
    if e == 0.0 {
        return "0".to_string();
    }
    if e < 1e-3 || e >= 1e4 {
        format!("{:.1e}", e)
    } else if e < 0.01 {
        format!("{:.4}", e)
    } else if e < 0.1 {
        format!("{:.3}", e)
    } else {
        format!("{:.2}", e)
    }
}

/// Writes gated KofamScan hits in the selected format.
pub fn write_kofam_output<W: Write>(
    writer: &mut W,
    hits: &[KofamHit],
    all_genes: Option<&[String]>,
    format: KofamFormat,
    report_unannotated: bool,
) -> io::Result<()> {
    let mut w = BufWriter::with_capacity(256 * 1024, writer);
    match format {
        KofamFormat::DetailTsv => {
            writeln!(w, "#\tgene name\tKO\tthrshld\tscore\tE-value\tKO definition")?;
            writeln!(
                w,
                "#\t---------\t------\t-------\t------\t---------\t-------------"
            )?;
            for h in hits {
                let mark = if h.significant { "*" } else { "" };
                let thr = match h.threshold {
                    Some(t) => format!("{:.2}", t),
                    None => "-".to_string(),
                };
                writeln!(
                    w,
                    "{}\t{}\t{}\t{}\t{:.1}\t{}\t{}",
                    mark,
                    h.gene,
                    h.ko,
                    thr,
                    h.score,
                    format_evalue_clean(h.evalue),
                    h.definition
                )?;
            }
        }
        KofamFormat::Detail => {
            writeln!(
                w,
                "# gene name               KO     thrshld  score   E-value KO definition"
            )?;
            writeln!(
                w,
                "# ----------------------- ------ ------- ------ --------- ---------------------"
            )?;
            for h in hits {
                let mark = if h.significant { "*" } else { " " };
                let thr = match h.threshold {
                    Some(t) => format!("{:7.2}", t),
                    None => "      -".to_string(),
                };
                writeln!(
                    w,
                    "{} {:<23} {:<6} {} {:6.1} {:>9} {}",
                    mark,
                    h.gene,
                    h.ko,
                    thr,
                    h.score,
                    format_evalue_clean(h.evalue),
                    h.definition
                )?;
            }
        }
        KofamFormat::Mapper => {
            let mut by_gene: BTreeMap<&str, Vec<&str>> = BTreeMap::new();
            for h in hits {
                if h.significant {
                    by_gene.entry(h.gene.as_str()).or_default().push(h.ko.as_str());
                }
            }
            if report_unannotated {
                if let Some(genes) = all_genes {
                    for g in genes {
                        if let Some(kos) = by_gene.get(g.as_str()) {
                            for ko in kos {
                                writeln!(w, "{}\t{}", g, ko)?;
                            }
                        } else {
                            writeln!(w, "{}\t", g)?;
                        }
                    }
                    w.flush()?;
                    return Ok(());
                }
            }
            for (g, kos) in by_gene {
                for ko in kos {
                    writeln!(w, "{}\t{}", g, ko)?;
                }
            }
        }
        KofamFormat::MapperOneLine => {
            let mut by_gene: BTreeMap<&str, Vec<&str>> = BTreeMap::new();
            for h in hits {
                if h.significant {
                    by_gene.entry(h.gene.as_str()).or_default().push(h.ko.as_str());
                }
            }
            if report_unannotated {
                if let Some(genes) = all_genes {
                    for g in genes {
                        if let Some(kos) = by_gene.get(g.as_str()) {
                            write!(w, "{}", g)?;
                            for ko in kos {
                                write!(w, "\t{}", ko)?;
                            }
                            writeln!(w)?;
                        } else {
                            writeln!(w, "{}", g)?;
                        }
                    }
                    w.flush()?;
                    return Ok(());
                }
            }
            for (g, kos) in by_gene {
                write!(w, "{}", g)?;
                for ko in kos {
                    write!(w, "\t{}", ko)?;
                }
                writeln!(w)?;
            }
        }
    }
    w.flush()
}

/// Writes `kofam` run telemetry as JSON.
pub fn write_kofam_json(path: &Path, stats: &KofamStats) -> io::Result<()> {
    let mut f = BufWriter::new(File::create(path)?);
    writeln!(
        f,
        "{{\n  \"subcommand\": \"kofam\",\n  \"mode\": \"{}\",\n  \"ko_list_entries\": {},\n  \"profiles_searched\": {},\n  \"proteins_searched\": {},\n  \"raw_hits\": {},\n  \"reported_hits\": {},\n  \"significant_hits\": {},\n  \"annotated_genes\": {},\n  \"unique_significant_kos\": {},\n  \"elapsed_sec\": {:.6}\n}}",
        stats.mode,
        stats.ko_list_entries,
        stats.profiles_searched,
        stats.proteins_searched,
        stats.raw_hits,
        stats.reported_hits,
        stats.significant_hits,
        stats.annotated_genes,
        stats.unique_significant_kos,
        stats.elapsed_sec
    )?;
    f.flush()
}

/// Executes the `kofam` subcommand end-to-end.
pub fn execute_kofam(cfg: &KofamConfig) -> Result<KofamStats, String> {
    let t0 = Instant::now();
    if cfg.ko_list.as_os_str().is_empty() {
        return Err("missing required --ko-list <ko_list>".to_string());
    }
    let ko_list = parse_ko_list(&cfg.ko_list)
        .map_err(|e| format!("failed reading ko_list '{}': {}", cfg.ko_list.display(), e))?;

    let mut stats = KofamStats {
        ko_list_entries: ko_list.len(),
        ..Default::default()
    };

    let mut all_genes: Option<Vec<String>> = None;
    let raw_hits = if let Some(ref tbl) = cfg.tblout {
        stats.mode = "tblout_gating".to_string();
        parse_tblout(tbl, &ko_list)
            .map_err(|e| format!("failed reading tblout '{}': {}", tbl.display(), e))?
    } else if let Some(ref dom) = cfg.domtblout {
        stats.mode = "domtblout_gating".to_string();
        parse_domtblout(dom, &ko_list)
            .map_err(|e| format!("failed reading domtblout '{}': {}", dom.display(), e))?
    } else if let (Some(ref faa), Some(ref prof_path)) = (&cfg.faa, &cfg.profiles) {
        if let Some(ref bin) = cfg.hmmscan_bin {
            stats.mode = "external_hmmscan_gating".to_string();
            run_external_hmmscan(bin, prof_path, faa, &ko_list, cfg)
                .map_err(|e| format!("external hmmscan failed: {}", e))?
        } else {
            stats.mode = "native_plan7_hmm".to_string();
            let db = ProteinDb::from_path(faa)
                .map_err(|e| format!("failed reading proteins '{}': {}", faa.display(), e))?;
            stats.proteins_searched = db.len();
            let genes: Vec<String> = (0..db.len()).map(|i| db.id(i).to_string()).collect();
            all_genes = Some(genes);

            let profile_paths = resolve_profile_paths(
                prof_path,
                cfg.ko_filter.as_ref(),
                cfg.max_profiles,
            )
            .map_err(|e| format!("failed resolving profiles '{}': {}", prof_path.display(), e))?;
            let profiles = load_profiles(
                &profile_paths,
                cfg.ko_filter.as_ref(),
                cfg.max_profiles,
            )
            .map_err(|e| format!("failed parsing HMM profiles: {}", e))?;
            stats.profiles_searched = profiles.len();
            run_native_hmm_search(&profiles, &db, &ko_list, cfg)
        }
    } else {
        return Err(
            "kofam requires either --tblout/--domtblout OR both --faa and --profiles".to_string(),
        );
    };

    stats.raw_hits = raw_hits.len();
    let gated = gate_hits(
        &raw_hits,
        &ko_list,
        cfg.threshold_scale,
        cfg.max_evalue,
        cfg.significant_only,
    );

    let mut sig_genes = BTreeSet::new();
    let mut sig_kos = BTreeSet::new();
    let mut sig_count = 0usize;
    for h in &gated {
        if h.significant {
            sig_count += 1;
            sig_genes.insert(h.gene.as_str());
            sig_kos.insert(h.ko.as_str());
        }
    }
    stats.reported_hits = gated.len();
    stats.significant_hits = sig_count;
    stats.annotated_genes = sig_genes.len();
    stats.unique_significant_kos = sig_kos.len();

    match &cfg.output {
        Some(path) if path.as_os_str() != "-" => {
            let mut f = File::create(path)
                .map_err(|e| format!("failed creating '{}': {}", path.display(), e))?;
            write_kofam_output(
                &mut f,
                &gated,
                all_genes.as_deref(),
                cfg.format,
                cfg.report_unannotated,
            )
            .map_err(|e| format!("failed writing output: {}", e))?;
        }
        _ => {
            let stdout = io::stdout();
            let mut lock = stdout.lock();
            write_kofam_output(
                &mut lock,
                &gated,
                all_genes.as_deref(),
                cfg.format,
                cfg.report_unannotated,
            )
            .map_err(|e| format!("failed writing stdout: {}", e))?;
        }
    }

    stats.elapsed_sec = t0.elapsed().as_secs_f64();
    if let Some(ref jp) = cfg.json_out {
        write_kofam_json(jp, &stats)
            .map_err(|e| format!("failed writing JSON '{}': {}", jp.display(), e))?;
    }
    Ok(stats)
}
