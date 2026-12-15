//! Parallel HMMER3 search coordinator, hit reporting, `--tblout` formatter, and JSON summary writer.

use std::io::{self, BufWriter, Write};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::Instant;

use crate::dp::{
    bias_filter_bits, evaluate_hit_full, exp_pvalue, forward_score_fast, gumbel_inv_pvalue,
    msv_score, viterbi_score, DpWorkspace, HitEval, MsvOutcome,
};
use crate::fasta::ProteinDb;
use crate::hmm::Profile;

/// Hit reporting cutoff mode.
#[derive(Debug, Clone, Copy)]
pub enum CutoffMode {
    Evalue(f64),
    Score(f64),
    CutGa,
    CutTc,
    CutNc,
}

/// Search configuration matching `hmmsearch` acceleration & reporting flags.
#[derive(Debug, Clone)]
pub struct SearchConfig {
    pub cutoff: CutoffMode,
    pub dom_score_thresh: Option<f64>,
    pub f1: f64,
    pub f2: f64,
    pub f3: f64,
    pub max_mode: bool,
    pub use_bias: bool,
    pub threads: usize,
}

impl Default for SearchConfig {
    fn default() -> Self {
        Self {
            cutoff: CutoffMode::Evalue(10.0),
            dom_score_thresh: None,
            f1: 0.02,
            f2: 0.001,
            f3: 1e-5,
            max_mode: false,
            use_bias: true,
            threads: 2,
        }
    }
}

/// One reported target-query hit ready for `--tblout` output.
#[derive(Debug, Clone)]
pub struct SearchHit {
    pub model_idx: usize,
    pub target_idx: usize,
    pub eval: HitEval,
}

/// Aggregate pipeline telemetry across all models and target sequences.
#[derive(Debug, Clone, Default)]
pub struct SearchStats {
    pub num_models: usize,
    pub num_proteins: usize,
    pub total_residues: usize,
    pub total_pairs: u64,
    pub passed_msv: u64,
    pub passed_bias: u64,
    pub passed_vit: u64,
    pub passed_fwd: u64,
    pub reported_hits: usize,
    pub elapsed_sec: f64,
}

/// Complete search output (hits grouped deterministically by model order, descending bitscore).
#[derive(Debug, Clone)]
pub struct SearchResult {
    pub hits: Vec<SearchHit>,
    pub stats: SearchStats,
}

/// Validates search thresholds and verifies every profile defines finite requested GA/TC/NC cutoffs.
pub fn validate_cutoffs(profiles: &[Profile], cfg: &SearchConfig) -> Result<(), String> {
    for (name, v) in [("--F1", cfg.f1), ("--F2", cfg.f2), ("--F3", cfg.f3)] {
        if !v.is_finite() || !(0.0..=1.0).contains(&v) {
            return Err(format!(
                "{} must be a finite probability in [0, 1], got {}",
                name, v
            ));
        }
    }
    if let Some(d) = cfg.dom_score_thresh {
        if !d.is_finite() {
            return Err(format!("--domT must be finite, got {}", d));
        }
    }
    match cfg.cutoff {
        CutoffMode::Evalue(e) => {
            if !e.is_finite() || e < 0.0 {
                return Err(format!("-E must be a finite value >= 0, got {}", e));
            }
            return Ok(());
        }
        CutoffMode::Score(t) => {
            if !t.is_finite() {
                return Err(format!("-T must be finite, got {}", t));
            }
            return Ok(());
        }
        CutoffMode::CutGa | CutoffMode::CutTc | CutoffMode::CutNc => {}
    }

    let (label, bad): (&str, Option<(&str, &str)>) = match cfg.cutoff {
        CutoffMode::CutGa => (
            "GA",
            profiles.iter().find_map(|p| match p.ga {
                None => Some((p.name.as_str(), "unavailable")),
                Some(c) if !c.seq.is_finite() || !c.dom.is_finite() => {
                    Some((p.name.as_str(), "non-finite"))
                }
                _ => None,
            }),
        ),
        CutoffMode::CutTc => (
            "TC",
            profiles.iter().find_map(|p| match p.tc {
                None => Some((p.name.as_str(), "unavailable")),
                Some(c) if !c.seq.is_finite() || !c.dom.is_finite() => {
                    Some((p.name.as_str(), "non-finite"))
                }
                _ => None,
            }),
        ),
        CutoffMode::CutNc => (
            "NC",
            profiles.iter().find_map(|p| match p.nc {
                None => Some((p.name.as_str(), "unavailable")),
                Some(c) if !c.seq.is_finite() || !c.dom.is_finite() => {
                    Some((p.name.as_str(), "non-finite"))
                }
                _ => None,
            }),
        ),
        CutoffMode::Evalue(_) | CutoffMode::Score(_) => unreachable!(),
    };
    if let Some((name, reason)) = bad {
        return Err(format!("{} bit thresholds {} on model {}", label, reason, name));
    }
    Ok(())
}

/// Resolves per-model `(seq_score_thresh, dom_score_thresh, max_evalue)` from `SearchConfig`.
fn resolve_cutoffs(
    prof: &Profile,
    cfg: &SearchConfig,
) -> Result<(Option<f64>, Option<f64>, Option<f64>), String> {
    match cfg.cutoff {
        CutoffMode::Evalue(e) => Ok((None, cfg.dom_score_thresh, Some(e))),
        CutoffMode::Score(t) => Ok((Some(t), cfg.dom_score_thresh, None)),
        CutoffMode::CutGa => match prof.ga {
            Some(c) => Ok((Some(c.seq), Some(cfg.dom_score_thresh.unwrap_or(c.dom)), None)),
            None => Err(format!("GA bit thresholds unavailable on model {}", prof.name)),
        },
        CutoffMode::CutTc => match prof.tc {
            Some(c) => Ok((Some(c.seq), Some(cfg.dom_score_thresh.unwrap_or(c.dom)), None)),
            None => Err(format!("TC bit thresholds unavailable on model {}", prof.name)),
        },
        CutoffMode::CutNc => match prof.nc {
            Some(c) => Ok((Some(c.seq), Some(cfg.dom_score_thresh.unwrap_or(c.dom)), None)),
            None => Err(format!("NC bit thresholds unavailable on model {}", prof.name)),
        },
    }
}

/// Evaluates a single `(Profile, target_idx)` pair through the 3-stage HMMER3 pipeline.
#[inline]
fn eval_pair(
    prof: &Profile,
    db: &ProteinDb,
    target_idx: usize,
    cfg: &SearchConfig,
    msv_thresh_bits: f32,
    vit_thresh_bits: f64,
    seq_cut: Option<f64>,
    dom_cut: Option<f64>,
    max_evalue: Option<f64>,
    ws: &mut DpWorkspace,
    local_stats: &mut [u64; 4], // [msv, bias, vit, fwd]
) -> Option<SearchHit> {
    let seq = db.seq(target_idx);
    let n_seqs = db.len();

    let mut bias_est = 0.0_f64;
    if !cfg.max_mode {
        // Stage 1: MSV prefilter.
        let msv_res = msv_score(prof, seq, ws, msv_thresh_bits);
        let msv_bits_opt = match msv_res {
            MsvOutcome::Overflow => None,
            MsvOutcome::Score(bits) => {
                if bits < msv_thresh_bits {
                    return None;
                }
                Some(bits as f64)
            }
        };
        local_stats[0] += 1;

        // Stage 1.5: Fast composition bias screen.
        if cfg.use_bias {
            bias_est = bias_filter_bits(prof, seq);
            if let Some(msv_b) = msv_bits_opt {
                if (msv_b - bias_est) < (msv_thresh_bits as f64) {
                    return None;
                }
            }
        }
        local_stats[1] += 1;

        // Stage 2: Plan-7 Local Viterbi (applying composition bias estimate, matching HMMER3).
        let vit_bits = viterbi_score(prof, seq, ws);
        if (vit_bits - bias_est) < vit_thresh_bits {
            return None;
        }
        local_stats[2] += 1;
    } else {
        local_stats[0] += 1;
        local_stats[1] += 1;
        local_stats[2] += 1;
    }

    // Stage 3a: Row-only Forward pre-check before full Backward + Null2.
    let raw_fwd_bits = forward_score_fast(prof, seq, ws);
    if !raw_fwd_bits.is_finite() {
        return None;
    }
    if !cfg.max_mode {
        let fwd_p = exp_pvalue(raw_fwd_bits - bias_est, prof.stats_fwd);
        if fwd_p > cfg.f3 {
            return None;
        }
    }
    if let Some(sc_min) = seq_cut {
        // Null2 bias is non-negative, so `raw_fwd_bits` is an upper bound on final score.
        if raw_fwd_bits + 0.15 < sc_min {
            return None;
        }
    } else if let Some(max_e) = max_evalue {
        let p_raw = exp_pvalue(raw_fwd_bits + 0.15, prof.stats_fwd);
        if (n_seqs as f64) * p_raw > max_e {
            return None;
        }
    }
    local_stats[3] += 1;

    // Stage 3b: Full Forward + Backward + Null2 bias + domain envelopes.
    let eval = evaluate_hit_full(prof, seq, n_seqs, cfg.use_bias, dom_cut, ws);

    let accepted = if let Some(sc_min) = seq_cut {
        eval.seq_score >= sc_min
    } else if let Some(max_e) = max_evalue {
        eval.seq_evalue <= max_e
    } else {
        true
    };

    if accepted {
        Some(SearchHit {
            model_idx: prof.index,
            target_idx,
            eval,
        })
    } else {
        None
    }
}

/// Validates cutoffs and runs the parallel HMMER3 search across all `profiles` and target proteins.
pub fn try_run_search(
    profiles: &[Profile],
    db: &ProteinDb,
    cfg: &SearchConfig,
) -> Result<SearchResult, String> {
    validate_cutoffs(profiles, cfg)?;
    Ok(run_search(profiles, db, cfg))
}

/// Runs the parallel HMMER3 search across all `profiles` and target proteins in `db`.
///
/// Call `validate_cutoffs` (or `try_run_search`) first to handle missing GA/TC/NC thresholds as an error.
pub fn run_search(profiles: &[Profile], db: &ProteinDb, cfg: &SearchConfig) -> SearchResult {
    validate_cutoffs(profiles, cfg).unwrap_or_else(|e| panic!("{}", e));
    let t0 = Instant::now();
    let n_models = profiles.len();
    let n_proteins = db.len();
    let n_threads = cfg.threads.max(1);
    let max_m = profiles.iter().map(|p| p.length).max().unwrap_or(1);

    if n_models == 0 || n_proteins == 0 {
        return SearchResult {
            hits: Vec::new(),
            stats: SearchStats {
                num_models: n_models,
                num_proteins: n_proteins,
                total_residues: db.total_residues(),
                elapsed_sec: t0.elapsed().as_secs_f64(),
                ..Default::default()
            },
        };
    }

    let mut per_model_hits: Vec<Vec<SearchHit>> = (0..n_models).map(|_| Vec::new()).collect();
    let mut agg_stats = [0u64; 4];

    if n_models >= n_threads * 2 && n_threads > 1 {
        // Longest-model-first LPT scheduling keeps each HMM's striped profile hot in L1 cache.
        let mut order: Vec<usize> = (0..n_models).collect();
        order.sort_by(|&a, &b| profiles[b].length.cmp(&profiles[a].length).then_with(|| a.cmp(&b)));

        let next_pos = AtomicUsize::new(0);
        let thread_outputs: Vec<(Vec<(usize, Vec<SearchHit>)>, [u64; 4])> = std::thread::scope(|s| {
            let mut handles = Vec::with_capacity(n_threads);
            for _ in 0..n_threads {
                let order_ref = &order;
                let next_ref = &next_pos;
                handles.push(s.spawn(move || {
                    let mut ws = DpWorkspace::new(max_m);
                    let mut out = Vec::new();
                    let mut st = [0u64; 4];
                    loop {
                        let pos = next_ref.fetch_add(1, Ordering::Relaxed);
                        if pos >= order_ref.len() {
                            break;
                        }
                        let m_idx = order_ref[pos];
                        let prof = &profiles[m_idx];
                        let msv_t = gumbel_inv_pvalue(cfg.f1, prof.stats_msv) as f32;
                        let vit_t = gumbel_inv_pvalue(cfg.f2, prof.stats_vit);
                        let (seq_cut, dom_cut, max_e) = resolve_cutoffs(prof, cfg).unwrap();

                        let mut model_hits = Vec::new();
                        for t_idx in 0..n_proteins {
                            if let Some(hit) = eval_pair(
                                prof, db, t_idx, cfg, msv_t, vit_t, seq_cut, dom_cut, max_e,
                                &mut ws, &mut st,
                            ) {
                                model_hits.push(hit);
                            }
                        }
                        out.push((m_idx, model_hits));
                    }
                    (out, st)
                }));
            }
            handles.into_iter().map(|h| h.join().unwrap()).collect()
        });

        for (pairs, st) in thread_outputs {
            for k in 0..4 {
                agg_stats[k] += st[k];
            }
            for (m_idx, hits) in pairs {
                per_model_hits[m_idx] = hits;
            }
        }
    } else if n_threads > 1 {
        // Few models: shard proteins into cache-friendly chunks across threads.
        let chunk_size = 512usize;
        let n_chunks = (n_proteins + chunk_size - 1) / chunk_size;

        for (m_idx, prof) in profiles.iter().enumerate() {
            let msv_t = gumbel_inv_pvalue(cfg.f1, prof.stats_msv) as f32;
            let vit_t = gumbel_inv_pvalue(cfg.f2, prof.stats_vit);
            let (seq_cut, dom_cut, max_e) = resolve_cutoffs(prof, cfg).unwrap();
            let next_chunk = AtomicUsize::new(0);

            let thread_outputs: Vec<(Vec<SearchHit>, [u64; 4])> = std::thread::scope(|s| {
                let mut handles = Vec::with_capacity(n_threads);
                for _ in 0..n_threads {
                    let next_ref = &next_chunk;
                    handles.push(s.spawn(move || {
                        let mut ws = DpWorkspace::new(prof.length);
                        let mut local_hits = Vec::new();
                        let mut st = [0u64; 4];
                        loop {
                            let c = next_ref.fetch_add(1, Ordering::Relaxed);
                            if c >= n_chunks {
                                break;
                            }
                            let start = c * chunk_size;
                            let end = (start + chunk_size).min(n_proteins);
                            for t_idx in start..end {
                                if let Some(hit) = eval_pair(
                                    prof, db, t_idx, cfg, msv_t, vit_t, seq_cut, dom_cut, max_e,
                                    &mut ws, &mut st,
                                ) {
                                    local_hits.push(hit);
                                }
                            }
                        }
                        (local_hits, st)
                    }));
                }
                handles.into_iter().map(|h| h.join().unwrap()).collect()
            });

            for (mut hits, st) in thread_outputs {
                for k in 0..4 {
                    agg_stats[k] += st[k];
                }
                per_model_hits[m_idx].append(&mut hits);
            }
        }
    } else {
        // Single-threaded execution.
        let mut ws = DpWorkspace::new(max_m);
        for (m_idx, prof) in profiles.iter().enumerate() {
            let msv_t = gumbel_inv_pvalue(cfg.f1, prof.stats_msv) as f32;
            let vit_t = gumbel_inv_pvalue(cfg.f2, prof.stats_vit);
            let (seq_cut, dom_cut, max_e) = resolve_cutoffs(prof, cfg).unwrap();
            for t_idx in 0..n_proteins {
                if let Some(hit) = eval_pair(
                    prof, db, t_idx, cfg, msv_t, vit_t, seq_cut, dom_cut, max_e,
                    &mut ws, &mut agg_stats,
                ) {
                    per_model_hits[m_idx].push(hit);
                }
            }
        }
    }

    // Deterministic ordering: model order in `.hmm`, then descending score, then target index.
    let mut all_hits = Vec::new();
    for mut model_hits in per_model_hits {
        model_hits.sort_by(|a, b| {
            b.eval
                .seq_score
                .total_cmp(&a.eval.seq_score)
                .then_with(|| a.target_idx.cmp(&b.target_idx))
        });
        all_hits.append(&mut model_hits);
    }

    let elapsed_sec = t0.elapsed().as_secs_f64();
    let stats = SearchStats {
        num_models: n_models,
        num_proteins: n_proteins,
        total_residues: db.total_residues(),
        total_pairs: (n_models as u64) * (n_proteins as u64),
        passed_msv: agg_stats[0],
        passed_bias: agg_stats[1],
        passed_vit: agg_stats[2],
        passed_fwd: agg_stats[3],
        reported_hits: all_hits.len(),
        elapsed_sec,
    };

    SearchResult {
        hits: all_hits,
        stats,
    }
}

/// Formats an E-value matching C `printf("%.2g")` / HMMER3 `%9.2g` (e.g., `5.3e-35`, `0.0012`, `0`).
pub fn format_evalue(val: f64) -> String {
    if val.is_nan() {
        return "nan".to_string();
    }
    if !val.is_finite() {
        return if val.is_sign_negative() { "-inf" } else { "inf" }.to_string();
    }
    if val == 0.0 {
        return "0".to_string();
    }
    let sign = if val < 0.0 { "-" } else { "" };
    let abs = val.abs();
    let sci = format!("{:.1e}", abs);
    let Some((mant, exp_str)) = sci.split_once('e') else {
        return format!("{}{}", sign, sci);
    };
    let exp: i32 = exp_str.parse().unwrap_or(0);
    let bytes = mant.as_bytes();
    // `format!("{:.1e}", abs)` yields `"d0.d1"` for every finite positive f64.
    if bytes.len() == 3 && bytes[1] == b'.' {
        let d0 = bytes[0] as char;
        let d1 = bytes[2] as char;
        if (-4..2).contains(&exp) {
            return match exp {
                1 => format!("{}{}{}", sign, d0, d1),
                0 => {
                    if d1 == '0' {
                        format!("{}{}", sign, d0)
                    } else {
                        format!("{}{}.{}", sign, d0, d1)
                    }
                }
                _ => {
                    let zeros = "0".repeat((-exp - 1) as usize);
                    if d1 == '0' {
                        format!("{}0.{}{}", sign, zeros, d0)
                    } else {
                        format!("{}0.{}{}{}", sign, zeros, d0, d1)
                    }
                }
            };
        }
        let mant_clean = if d1 == '0' {
            d0.to_string()
        } else {
            format!("{}.{}", d0, d1)
        };
        return if exp < 0 {
            format!("{}{}e-{:02}", sign, mant_clean, -exp)
        } else {
            format!("{}{}e+{:02}", sign, mant_clean, exp)
        };
    }
    format!("{}{}", sign, sci)
}

/// Writes exact HMMER3 19-column `--tblout` format compatible with `danaSeq`, `magscot-rs`, `binette-rs`, and `nclb-peel-rs`.
pub fn write_tblout<W: Write>(
    writer: W,
    profiles: &[Profile],
    db: &ProteinDb,
    hits: &[SearchHit],
    query_file: &str,
    target_file: &str,
) -> io::Result<()> {
    let mut w = BufWriter::with_capacity(128 * 1024, writer);

    writeln!(
        w,
        "#                                                               --- full sequence ---- --- best 1 domain ---- --- domain number estimation ----"
    )?;
    writeln!(
        w,
        "# target name        accession  query name           accession    E-value  score  bias   E-value  score  bias   exp reg clu  ov env dom rep inc description of target"
    )?;
    writeln!(
        w,
        "#------------------- ---------- -------------------- ---------- --------- ------ ----- --------- ------ -----   --- --- --- --- --- --- --- --- ---------------------"
    )?;

    for hit in hits {
        let prof = &profiles[hit.model_idx];
        let e = &hit.eval;
        let prot_id = db.id(hit.target_idx);
        let prot_desc = db.desc(hit.target_idx);
        let desc = if prot_desc.is_empty() { "-" } else { prot_desc };
        let qacc = if prof.acc.is_empty() { "-" } else { prof.acc.as_str() };

        writeln!(
            w,
            "{:<20} {:<10} {:<20} {:<10} {:>9} {:>6.1} {:>5.1} {:>9} {:>6.1} {:>5.1} {:>5.1} {:>3} {:>3} {:>3} {:>3} {:>3} {:>3} {:>3} {}",
            prot_id,
            "-",
            prof.name,
            qacc,
            format_evalue(e.seq_evalue),
            e.seq_score,
            e.seq_bias,
            format_evalue(e.dom_evalue),
            e.dom_score,
            e.dom_bias,
            e.exp_dom,
            e.reg,
            e.clu,
            e.ov,
            e.env,
            e.dom,
            e.rep,
            e.inc,
            desc
        )?;
    }

    writeln!(w, "#")?;
    writeln!(w, "# Program:         hmmscan-rs")?;
    writeln!(w, "# Version:         {}", env!("CARGO_PKG_VERSION"))?;
    writeln!(w, "# Pipeline mode:   SEARCH")?;
    writeln!(w, "# Query file:      {}", query_file)?;
    writeln!(w, "# Target file:     {}", target_file)?;
    writeln!(w, "# [ok]")?;
    w.flush()
}

/// Escapes a string as an RFC 8259 JSON string literal (including surrounding quotes).
fn json_escape_string(s: &str) -> String {
    let mut out = String::with_capacity(s.len() + 2);
    out.push('"');
    for ch in s.chars() {
        match ch {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\u{08}' => out.push_str("\\b"),
            '\u{0c}' => out.push_str("\\f"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if (c as u32) < 0x20 => {
                use std::fmt::Write as _;
                let _ = write!(out, "\\u{:04x}", c as u32);
            }
            c => out.push(c),
        }
    }
    out.push('"');
    out
}

/// Writes a structured JSON summary of the search run.
pub fn write_summary_json<W: Write>(
    mut w: W,
    stats: &SearchStats,
    cfg: &SearchConfig,
    query_file: &str,
    target_file: &str,
) -> io::Result<()> {
    for (name, v) in [
        ("f1", cfg.f1),
        ("f2", cfg.f2),
        ("f3", cfg.f3),
        ("elapsed_sec", stats.elapsed_sec),
    ] {
        if !v.is_finite() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("non-finite float '{}' in summary JSON: {}", name, v),
            ));
        }
    }
    let cut_str = match cfg.cutoff {
        CutoffMode::Evalue(e) => {
            if !e.is_finite() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("non-finite evalue cutoff in summary JSON: {}", e),
                ));
            }
            format!("evalue:{}", e)
        }
        CutoffMode::Score(t) => {
            if !t.is_finite() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("non-finite score cutoff in summary JSON: {}", t),
                ));
            }
            format!("score:{}", t)
        }
        CutoffMode::CutGa => "cut_ga".to_string(),
        CutoffMode::CutTc => "cut_tc".to_string(),
        CutoffMode::CutNc => "cut_nc".to_string(),
    };
    let msv_frac = if stats.total_pairs > 0 {
        (stats.passed_msv as f64) / (stats.total_pairs as f64)
    } else {
        0.0
    };
    let vit_frac = if stats.total_pairs > 0 {
        (stats.passed_vit as f64) / (stats.total_pairs as f64)
    } else {
        0.0
    };
    let fwd_frac = if stats.total_pairs > 0 {
        (stats.passed_fwd as f64) / (stats.total_pairs as f64)
    } else {
        0.0
    };

    writeln!(w, "{{")?;
    writeln!(w, "  \"tool\": \"hmmscan-rs\",")?;
    writeln!(w, "  \"version\": {},", json_escape_string(env!("CARGO_PKG_VERSION")))?;
    writeln!(w, "  \"query_file\": {},", json_escape_string(query_file))?;
    writeln!(w, "  \"target_file\": {},", json_escape_string(target_file))?;
    writeln!(w, "  \"cutoff_mode\": {},", json_escape_string(&cut_str))?;
    writeln!(w, "  \"threads\": {},", cfg.threads)?;
    writeln!(w, "  \"f1\": {},", cfg.f1)?;
    writeln!(w, "  \"f2\": {},", cfg.f2)?;
    writeln!(w, "  \"f3\": {},", cfg.f3)?;
    writeln!(w, "  \"use_bias\": {},", cfg.use_bias)?;
    writeln!(w, "  \"num_models\": {},", stats.num_models)?;
    writeln!(w, "  \"num_proteins\": {},", stats.num_proteins)?;
    writeln!(w, "  \"total_residues\": {},", stats.total_residues)?;
    writeln!(w, "  \"total_pairs\": {},", stats.total_pairs)?;
    writeln!(w, "  \"passed_msv\": {},", stats.passed_msv)?;
    writeln!(w, "  \"passed_msv_frac\": {:.6},", msv_frac)?;
    writeln!(w, "  \"passed_bias\": {},", stats.passed_bias)?;
    writeln!(w, "  \"passed_vit\": {},", stats.passed_vit)?;
    writeln!(w, "  \"passed_vit_frac\": {:.6},", vit_frac)?;
    writeln!(w, "  \"passed_fwd\": {},", stats.passed_fwd)?;
    writeln!(w, "  \"passed_fwd_frac\": {:.6},", fwd_frac)?;
    writeln!(w, "  \"reported_hits\": {},", stats.reported_hits)?;
    writeln!(w, "  \"elapsed_sec\": {:.4}", stats.elapsed_sec)?;
    writeln!(w, "}}")
}
