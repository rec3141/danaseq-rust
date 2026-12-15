//! HMMER3 ASCII `.hmm` parser, BUSCO cutoff table parser, HMMER3 `--tblout` parser,
//! and compact quantized Plan-7 profile representation for `.eukodb` storage and fast search.

use std::collections::HashMap;
use std::io::{self, BufRead, BufReader};
use std::path::Path;

use crate::fasta::{aa_to_idx, AA_CHARS, ALPH_SIZE};
use crate::zlib::open_maybe_gzip;

/// Canonical Swiss-Prot amino acid background frequencies matching HMMER3 `p7_bg_Create`.
pub const AA_BG: [f64; ALPH_SIZE] = [
    0.0787945, 0.0151600, 0.0535222, 0.0668298, 0.0397062, 0.0695071, 0.0229198, 0.0590092,
    0.0594422, 0.0963728, 0.0237718, 0.0414386, 0.0482904, 0.0395639, 0.0540978, 0.0683364,
    0.0540687, 0.0673417, 0.0114135, 0.0304133,
];

/// Quantization scale for log-odds and transition weights (`10.0` units per nat = `0.1` nat resolution).
pub const QUANT_SCALE: f32 = 10.0;

/// Quantizes a float log-odds or log-transition value (in nats) into `i8` (`-127..=127`).
#[inline]
pub fn quantize_nat(v: f32) -> i8 {
    if !v.is_finite() || v <= -12.7 {
        -127
    } else if v >= 12.7 {
        127
    } else {
        (v * QUANT_SCALE).round() as i8
    }
}

/// Compact quantized eukaryotic marker profile stored in `.eukodb` and used for fast HMM search.
#[derive(Debug, Clone)]
pub struct MarkerProfile {
    pub id: String,
    pub name: String,
    pub category: String,
    pub description: String,
    pub length: usize,
    pub score_cutoff: f32,
    pub length_mean: f32,
    pub length_sigma: f32,
    pub min_complete_frac: f32,
    pub max_prok_score: f32,
    pub evd_msv: (f32, f32),
    pub evd_vit: (f32, f32),
    pub evd_fwd: (f32, f32),
    /// Consensus sequence (`0..20`), length `M`.
    pub consensus: Vec<u8>,
    /// Match log-odds `ln(e_M[k][a] / bg[a])` quantized to `i8` (`M * 20`, node-major).
    pub em_lod_q: Vec<i8>,
    /// Core transitions quantized to `i8` (`M * 7`, node-major: mm, mi, md, im, ii, dm, dd).
    pub trans_q: Vec<i8>,
    /// Exact match log-odds `ln(e_M[k][a] / bg[a])` in nats (`M * 20`, node-major).
    pub em_lod_exact: Vec<f32>,
    /// Exact core log-transitions in nats (`M * 7`, node-major; `-1e30` for zero probability).
    pub trans_exact: Vec<f32>,
}

/// Raw parsed HMMER3 model before quantization.
#[derive(Debug, Clone)]
pub struct RawHmm {
    pub name: String,
    pub acc: String,
    pub desc: String,
    pub length: usize,
    pub ga: Option<(f32, f32)>,
    pub tc: Option<(f32, f32)>,
    pub nc: Option<(f32, f32)>,
    pub evd_msv: (f32, f32),
    pub evd_vit: (f32, f32),
    pub evd_fwd: (f32, f32),
    pub consensus: Vec<u8>,
    pub mat_emit: Vec<[f64; ALPH_SIZE]>,
    pub trans: Vec<[f64; 7]>,
}

impl RawHmm {
    /// Converts a parsed HMMER3 profile into a compact `MarkerProfile`.
    pub fn into_marker_profile(
        self,
        score_cutoff: f32,
        length_mean: f32,
        length_sigma: f32,
        category: String,
        max_prok_score: f32,
    ) -> MarkerProfile {
        let m = self.length;
        let mut em_lod_q = vec![0i8; m * ALPH_SIZE];
        let mut trans_q = vec![0i8; m * 7];
        let mut em_lod_exact = vec![0.0f32; m * ALPH_SIZE];
        let mut trans_exact = vec![-1.0e30_f32; m * 7];
        let mut cons = Vec::with_capacity(m);

        for k in 0..m {
            let mut best_a = 0u8;
            let mut best_lod = -1e9f64;
            for a in 0..ALPH_SIZE {
                let p = self.mat_emit[k][a].max(1e-30);
                let lod = (p / AA_BG[a]).ln();
                em_lod_q[k * ALPH_SIZE + a] = quantize_nat(lod as f32);
                em_lod_exact[k * ALPH_SIZE + a] = lod as f32;
                if lod > best_lod {
                    best_lod = lod;
                    best_a = a as u8;
                }
            }
            if k < self.consensus.len() && self.consensus[k] < ALPH_SIZE as u8 {
                cons.push(self.consensus[k]);
            } else {
                cons.push(best_a);
            }
            for t in 0..7 {
                let tp = self.trans[k][t];
                let ln_t_exact = if tp <= 0.0 { -1.0e30_f32 } else { tp.ln() as f32 };
                let ln_t_q = if tp <= 0.0 { -12.7f32 } else { ln_t_exact };
                trans_q[k * 7 + t] = quantize_nat(ln_t_q);
                trans_exact[k * 7 + t] = ln_t_exact;
            }
        }

        let id = if !self.acc.is_empty() && self.acc != "-" {
            self.acc
        } else {
            self.name.clone()
        };

        MarkerProfile {
            id,
            name: self.name,
            category,
            description: self.desc,
            length: m,
            score_cutoff,
            length_mean,
            length_sigma,
            min_complete_frac: 0.60,
            max_prok_score,
            evd_msv: self.evd_msv,
            evd_vit: self.evd_vit,
            evd_fwd: self.evd_fwd,
            consensus: cons,
            em_lod_q,
            trans_q,
            em_lod_exact,
            trans_exact,
        }
    }
}

/// Parses one or more HMMER3 ASCII profiles from a file (`.hmm` or `.hmm.gz`).
pub fn parse_hmm_file(path: &Path) -> io::Result<Vec<RawHmm>> {
    let reader = open_maybe_gzip(path)?;
    parse_hmm_reader(BufReader::new(reader))
}

/// Parses HMMER3 ASCII profiles from any `BufRead`.
pub fn parse_hmm_reader<R: BufRead>(mut reader: R) -> io::Result<Vec<RawHmm>> {
    let mut models = Vec::new();
    let mut line = String::new();

    loop {
        line.clear();
        let n = reader.read_line(&mut line)?;
        if n == 0 {
            break;
        }
        let trimmed = line.trim();
        if !trimmed.starts_with("HMMER3/") {
            continue;
        }

        let mut name = String::new();
        let mut acc = String::new();
        let mut desc = String::new();
        let mut length = 0usize;
        let mut ga = None;
        let mut tc = None;
        let mut nc = None;
        let mut evd_msv = (-10.0f32, 0.70f32);
        let mut evd_vit = (-11.0f32, 0.70f32);
        let mut evd_fwd = (-4.0f32, 0.70f32);
        let mut in_body = false;
        let mut skipped_compo = false;
        let mut mat_emit: Vec<[f64; ALPH_SIZE]> = Vec::new();
        let mut trans: Vec<[f64; 7]> = Vec::new();
        let mut consensus: Vec<u8> = Vec::new();

        loop {
            line.clear();
            let nr = reader.read_line(&mut line)?;
            if nr == 0 {
                break;
            }
            let t = line.trim();
            if t == "//" {
                break;
            }
            if !in_body {
                if let Some(v) = t.strip_prefix("NAME") {
                    name = v.trim().to_string();
                } else if let Some(v) = t.strip_prefix("ACC") {
                    acc = v.trim().to_string();
                } else if let Some(v) = t.strip_prefix("DESC") {
                    desc = v.trim().to_string();
                } else if let Some(v) = t.strip_prefix("LENG") {
                    length = v.trim().parse().unwrap_or(0);
                } else if let Some(v) = t.strip_prefix("GA") {
                    ga = parse_cutoff_pair(v);
                } else if let Some(v) = t.strip_prefix("TC") {
                    tc = parse_cutoff_pair(v);
                } else if let Some(v) = t.strip_prefix("NC") {
                    nc = parse_cutoff_pair(v);
                } else if let Some(v) = t.strip_prefix("STATS LOCAL") {
                    let parts: Vec<&str> = v.split_whitespace().collect();
                    if parts.len() >= 3 {
                        if let (Ok(p1), Ok(p2)) = (parts[1].parse::<f32>(), parts[2].parse::<f32>()) {
                            match parts[0] {
                                "MSV" => evd_msv = (p1, p2),
                                "VITERBI" => evd_vit = (p1, p2),
                                "FORWARD" => evd_fwd = (p1, p2),
                                _ => {}
                            }
                        }
                    }
                } else if t.starts_with("HMM ") || t.starts_with("HMM\t") {
                    in_body = true;
                    mat_emit.reserve(length);
                    trans.reserve(length);
                    consensus.reserve(length);
                    // Skip transition header line (`m->m m->i ...`)
                    line.clear();
                    let _ = reader.read_line(&mut line)?;
                }
            } else {
                if !skipped_compo {
                    // Node 0: optional COMPO line, insert 0 emissions, node 0 transitions
                    if t.starts_with("COMPO") {
                        // Skip insert 0 + trans 0 lines
                        line.clear();
                        let _ = reader.read_line(&mut line)?;
                        line.clear();
                        let _ = reader.read_line(&mut line)?;
                    } else {
                        // No COMPO line: current line is insert 0; skip trans 0
                        line.clear();
                        let _ = reader.read_line(&mut line)?;
                    }
                    skipped_compo = true;
                    continue;
                }

                // Match emission line for node k (1..=length)
                let parts: Vec<&str> = t.split_whitespace().collect();
                if parts.len() >= ALPH_SIZE + 1 && parts[0].parse::<usize>().is_ok() {
                    let mut em = [0.0f64; ALPH_SIZE];
                    for a in 0..ALPH_SIZE {
                        em[a] = parse_neglog_prob(parts[a + 1]);
                    }
                    mat_emit.push(em);
                    // Consensus character is typically column `ALPH_SIZE + 2` (after MAP column)
                    if parts.len() >= ALPH_SIZE + 3 && parts[ALPH_SIZE + 2].len() == 1 {
                        let ch = parts[ALPH_SIZE + 2].as_bytes()[0];
                        consensus.push(aa_to_idx(ch));
                    } else {
                        consensus.push(20);
                    }

                    // Next line: insert emissions (ignored in compact profile; default background)
                    line.clear();
                    let _ = reader.read_line(&mut line)?;

                    // Next line: 7 core transitions
                    line.clear();
                    let _ = reader.read_line(&mut line)?;
                    let tparts: Vec<&str> = line.split_whitespace().collect();
                    let mut tr = [0.0f64; 7];
                    for j in 0..7.min(tparts.len()) {
                        tr[j] = parse_neglog_prob(tparts[j]);
                    }
                    trans.push(tr);
                }
            }
        }

        if length > 0 && mat_emit.len() == length && trans.len() == length {
            models.push(RawHmm {
                name,
                acc,
                desc,
                length,
                ga,
                tc,
                nc,
                evd_msv,
                evd_vit,
                evd_fwd,
                consensus,
                mat_emit,
                trans,
            });
        }
    }

    Ok(models)
}

fn parse_cutoff_pair(s: &str) -> Option<(f32, f32)> {
    let cleaned = s.trim().trim_end_matches(';');
    let parts: Vec<&str> = cleaned.split_whitespace().collect();
    if parts.len() >= 2 {
        if let (Ok(a), Ok(b)) = (parts[0].parse::<f32>(), parts[1].parse::<f32>()) {
            return Some((a, b));
        }
    }
    None
}

#[inline]
fn parse_neglog_prob(tok: &str) -> f64 {
    if tok == "*" {
        0.0
    } else if let Ok(v) = tok.parse::<f64>() {
        (-v).exp()
    } else {
        0.0
    }
}

/// Parses BUSCO `scores_cutoff` (`<marker_id>\t<score>`).
pub fn parse_scores_cutoff(path: &Path) -> io::Result<HashMap<String, f32>> {
    let reader = BufReader::new(open_maybe_gzip(path)?);
    let mut map = HashMap::new();
    for line in reader.lines() {
        let line = line?;
        let t = line.trim();
        if t.is_empty() || t.starts_with('#') {
            continue;
        }
        let parts: Vec<&str> = t.split_whitespace().collect();
        if parts.len() >= 2 {
            if let Ok(sc) = parts[1].parse::<f32>() {
                map.insert(parts[0].to_string(), sc);
            }
        }
    }
    Ok(map)
}

/// Parses BUSCO `lengths_cutoff` (`<marker_id>\t0\t<sigma>\t<mean>`).
pub fn parse_lengths_cutoff(path: &Path) -> io::Result<HashMap<String, (f32, f32)>> {
    let reader = BufReader::new(open_maybe_gzip(path)?);
    let mut map = HashMap::new();
    for line in reader.lines() {
        let line = line?;
        let t = line.trim();
        if t.is_empty() || t.starts_with('#') {
            continue;
        }
        let parts: Vec<&str> = t.split_whitespace().collect();
        if parts.len() >= 4 {
            if let (Ok(sigma), Ok(mean)) = (parts[2].parse::<f32>(), parts[3].parse::<f32>()) {
                map.insert(parts[0].to_string(), (mean, sigma));
            }
        } else if parts.len() >= 3 {
            if let (Ok(mean), Ok(sigma)) = (parts[1].parse::<f32>(), parts[2].parse::<f32>()) {
                map.insert(parts[0].to_string(), (mean, sigma));
            }
        }
    }
    Ok(map)
}

/// Parses KOfam `ko_list` or metadata TSV (`<id>\t<cutoff>\t...`).
pub fn parse_ko_list(path: &Path) -> io::Result<HashMap<String, (f32, String)>> {
    let reader = BufReader::new(open_maybe_gzip(path)?);
    let mut map = HashMap::new();
    for (idx, line) in reader.lines().enumerate() {
        let line = line?;
        if idx == 0 && line.starts_with("knum") {
            continue;
        }
        let p: Vec<&str> = line.split('\t').collect();
        if p.len() >= 12 {
            if let Ok(th) = p[1].parse::<f32>() {
                map.insert(p[0].to_string(), (th, p[11].trim().to_string()));
            }
        } else if p.len() >= 6 {
            if let Ok(th) = p[1].parse::<f32>() {
                map.insert(p[0].to_string(), (th, p[5].trim().to_string()));
            }
        }
    }
    Ok(map)
}

/// A parsed HMMER3 `--tblout` or `--domtblout` hit record.
#[derive(Debug, Clone)]
pub struct TbloutHit {
    pub target_name: String,
    pub query_name: String,
    pub evalue: f64,
    pub score: f32,
    pub hmm_from: Option<usize>,
    pub hmm_to: Option<usize>,
    pub ali_from: Option<usize>,
    pub ali_to: Option<usize>,
}

/// Parses an external `hmmsearch --tblout` or `--domtblout` hit table (auto-detecting format).
pub fn parse_hmmer_tblout(path: &Path) -> io::Result<Vec<TbloutHit>> {
    let reader = BufReader::new(open_maybe_gzip(path)?);
    parse_hmmer_tblout_reader(reader)
}

/// Parses an external `hmmsearch --domtblout` domain hit table.
pub fn parse_hmmer_domtblout(path: &Path) -> io::Result<Vec<TbloutHit>> {
    let reader = BufReader::new(open_maybe_gzip(path)?);
    parse_hmmer_domtblout_reader(reader)
}

/// Parses HMMER3 `--tblout` or `--domtblout` lines from any `BufRead`.
pub fn parse_hmmer_tblout_reader<R: BufRead>(reader: R) -> io::Result<Vec<TbloutHit>> {
    let mut hits = Vec::new();
    let mut detected_dom: Option<bool> = None;
    for (idx, line) in reader.lines().enumerate() {
        let line_no = idx + 1;
        let line = line?;
        let t = line.trim();
        if t.is_empty() {
            continue;
        }
        if t.starts_with('#') {
            if t.contains("hmm coord") || (t.contains("tlen") && t.contains("qlen")) {
                detected_dom = Some(true);
            }
            continue;
        }
        let p: Vec<&str> = t.split_whitespace().collect();
        let is_dom = match detected_dom {
            Some(v) => v,
            None => {
                let looks_dom = looks_like_domtblout_row(&p);
                detected_dom = Some(looks_dom);
                looks_dom
            }
        };
        if is_dom {
            hits.push(parse_domtblout_cols(&p, line_no)?);
        } else {
            hits.push(parse_tblout_cols(&p, line_no)?);
        }
    }
    Ok(hits)
}

/// Parses HMMER3 `--domtblout` lines from any `BufRead`.
pub fn parse_hmmer_domtblout_reader<R: BufRead>(reader: R) -> io::Result<Vec<TbloutHit>> {
    let mut hits = Vec::new();
    for (idx, line) in reader.lines().enumerate() {
        let line_no = idx + 1;
        let line = line?;
        let t = line.trim();
        if t.is_empty() || t.starts_with('#') {
            continue;
        }
        let p: Vec<&str> = t.split_whitespace().collect();
        hits.push(parse_domtblout_cols(&p, line_no)?);
    }
    Ok(hits)
}

fn looks_like_domtblout_row(p: &[&str]) -> bool {
    p.len() >= 21
        && p[2].parse::<usize>().is_ok()
        && p[5].parse::<usize>().is_ok()
        && p[9].parse::<usize>().is_ok()
        && p[10].parse::<usize>().is_ok()
}

fn invalid_table_row(line_no: usize, msg: impl std::fmt::Display) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, format!("line {}: {}", line_no, msg))
}

fn parse_finite_f64_nonneg(tok: &str, field: &str, line_no: usize) -> io::Result<f64> {
    let v = tok
        .parse::<f64>()
        .map_err(|_| invalid_table_row(line_no, format!("invalid {} '{}'", field, tok)))?;
    if !v.is_finite() || v < 0.0 {
        return Err(invalid_table_row(
            line_no,
            format!("{} must be finite and >= 0 (got '{}')", field, tok),
        ));
    }
    Ok(v)
}

fn parse_finite_f32(tok: &str, field: &str, line_no: usize) -> io::Result<f32> {
    let v = tok
        .parse::<f32>()
        .map_err(|_| invalid_table_row(line_no, format!("invalid {} '{}'", field, tok)))?;
    if !v.is_finite() {
        return Err(invalid_table_row(
            line_no,
            format!("{} must be finite (got '{}')", field, tok),
        ));
    }
    Ok(v)
}

fn parse_usize_pos(tok: &str, field: &str, line_no: usize) -> io::Result<usize> {
    let v = tok
        .parse::<usize>()
        .map_err(|_| invalid_table_row(line_no, format!("invalid {} '{}'", field, tok)))?;
    if v == 0 {
        return Err(invalid_table_row(
            line_no,
            format!("{} must be >= 1 (got 0)", field),
        ));
    }
    Ok(v)
}

fn parse_tblout_cols(p: &[&str], line_no: usize) -> io::Result<TbloutHit> {
    if p.len() < 6 {
        return Err(invalid_table_row(
            line_no,
            format!(
                "expected at least 6 columns for HMMER3 tblout row, found {}",
                p.len()
            ),
        ));
    }
    let eval = parse_finite_f64_nonneg(p[4], "E-value", line_no)?;
    let score = parse_finite_f32(p[5], "score", line_no)?;
    if p.len() >= 7 {
        let _bias = parse_finite_f32(p[6], "bias", line_no)?;
    }
    if p.len() >= 10 {
        let _best_eval = parse_finite_f64_nonneg(p[7], "best-domain E-value", line_no)?;
        let _best_score = parse_finite_f32(p[8], "best-domain score", line_no)?;
        let _best_bias = parse_finite_f32(p[9], "best-domain bias", line_no)?;
    }
    Ok(TbloutHit {
        target_name: p[0].to_string(),
        query_name: p[2].to_string(),
        evalue: eval,
        score,
        hmm_from: None,
        hmm_to: None,
        ali_from: None,
        ali_to: None,
    })
}

fn parse_domtblout_cols(p: &[&str], line_no: usize) -> io::Result<TbloutHit> {
    if p.len() < 21 {
        return Err(invalid_table_row(
            line_no,
            format!(
                "expected at least 21 columns for HMMER3 domtblout row, found {}",
                p.len()
            ),
        ));
    }
    // HMMER3 domtblout columns:
    // 0:target 1:tacc 2:tlen 3:query 4:qacc 5:qlen 6:full_eval 7:full_score 8:full_bias
    // 9:# 10:of 11:c-Evalue 12:i-Evalue 13:dom_score 14:dom_bias
    // 15:hmm_from 16:hmm_to 17:ali_from 18:ali_to 19:env_from 20:env_to [21:acc]
    let tlen = parse_usize_pos(p[2], "tlen", line_no)?;
    let qlen = parse_usize_pos(p[5], "qlen", line_no)?;
    let eval = parse_finite_f64_nonneg(p[6], "full E-value", line_no)?;
    let score = parse_finite_f32(p[7], "full score", line_no)?;
    let _bias = parse_finite_f32(p[8], "full bias", line_no)?;
    let dom_num = parse_usize_pos(p[9], "domain index", line_no)?;
    let dom_of = parse_usize_pos(p[10], "domain count", line_no)?;
    if dom_num > dom_of {
        return Err(invalid_table_row(
            line_no,
            format!("domain index {} exceeds domain count {}", dom_num, dom_of),
        ));
    }
    let _c_eval = parse_finite_f64_nonneg(p[11], "c-Evalue", line_no)?;
    let _i_eval = parse_finite_f64_nonneg(p[12], "i-Evalue", line_no)?;
    let _dom_score = parse_finite_f32(p[13], "domain score", line_no)?;
    let _dom_bias = parse_finite_f32(p[14], "domain bias", line_no)?;
    let hmm_from = parse_usize_pos(p[15], "hmm_from", line_no)?;
    let hmm_to = parse_usize_pos(p[16], "hmm_to", line_no)?;
    let ali_from = parse_usize_pos(p[17], "ali_from", line_no)?;
    let ali_to = parse_usize_pos(p[18], "ali_to", line_no)?;
    let env_from = parse_usize_pos(p[19], "env_from", line_no)?;
    let env_to = parse_usize_pos(p[20], "env_to", line_no)?;

    if hmm_to < hmm_from || hmm_to > qlen {
        return Err(invalid_table_row(
            line_no,
            format!(
                "hmm coordinates {}..{} out of declared qlen bounds 1..={}",
                hmm_from, hmm_to, qlen
            ),
        ));
    }
    if ali_to < ali_from || ali_to > tlen {
        return Err(invalid_table_row(
            line_no,
            format!(
                "ali coordinates {}..{} out of declared tlen bounds 1..={}",
                ali_from, ali_to, tlen
            ),
        ));
    }
    if env_to < env_from || env_to > tlen {
        return Err(invalid_table_row(
            line_no,
            format!(
                "env coordinates {}..{} out of declared tlen bounds 1..={}",
                env_from, env_to, tlen
            ),
        ));
    }
    if p.len() >= 22 && p[21] != "-" {
        let acc = parse_finite_f32(p[21], "accuracy", line_no)?;
        if !(0.0..=1.0).contains(&acc) {
            return Err(invalid_table_row(
                line_no,
                format!("accuracy must be in [0, 1] (got '{}')", p[21]),
            ));
        }
    }

    Ok(TbloutHit {
        target_name: p[0].to_string(),
        query_name: p[3].to_string(),
        evalue: eval,
        score,
        hmm_from: Some(hmm_from),
        hmm_to: Some(hmm_to),
        ali_from: Some(ali_from),
        ali_to: Some(ali_to),
    })
}

/// Infers a clean eukaryotic functional category label from a marker description.
pub fn infer_category(desc: &str) -> String {
    let d = desc.to_ascii_lowercase();
    if d.contains("rna polymerase") {
        "RNA_Polymerase".to_string()
    } else if d.contains("splicing") || d.contains("pre-mrna") || d.contains("prp8") || d.contains("u5 ") {
        "Spliceosome".to_string()
    } else if d.contains("proteasome") {
        "Proteasome".to_string()
    } else if d.contains("t-complex") || d.contains("chaperonin") {
        "Chaperonin_CCT".to_string()
    } else if d.contains("mcm") || d.contains("dna polymerase") || d.contains("topoisomerase") || d.contains("pcna") {
        "DNA_Replication".to_string()
    } else if d.contains("translation") || d.contains("release factor") {
        "Translation_eIF".to_string()
    } else if d.contains("ribosomal protein") {
        "Euk_Ribosome".to_string()
    } else if d.contains("tfiid") || d.contains("tfiih") {
        "Transcription_TFII".to_string()
    } else if d.contains("nucleoporin") || d.contains("importin") || d.contains("exportin") || d.contains("protein ran") {
        "Nuclear_Transport".to_string()
    } else if d.contains("coatomer") || d.contains("clathrin") || d.contains("sec23") || d.contains("sec31") || d.contains("v-type") {
        "Vesicle_Trafficking".to_string()
    } else if d.contains("actin") || d.contains("tubulin") {
        "Cytoskeleton".to_string()
    } else if d.contains("histone") || d.contains("chromatin") || d.contains("ubiquitin") {
        "Chromatin_Ubiquitin".to_string()
    } else {
        "Euk_Core".to_string()
    }
}

/// Builds a consensus ASCII string from a `MarkerProfile`.
pub fn consensus_ascii(consensus: &[u8]) -> Vec<u8> {
    consensus
        .iter()
        .map(|&idx| {
            if (idx as usize) < ALPH_SIZE {
                AA_CHARS[idx as usize]
            } else {
                b'X'
            }
        })
        .collect()
}

/// BLOSUM62 substitution matrix indexed by `AA_CHARS` (`A C D E F G H I K L M N P Q R S T V W Y`).
pub const BLOSUM62: [[i8; ALPH_SIZE]; ALPH_SIZE] = [
    [ 4,  0, -2, -1, -2,  0, -2, -1, -1, -1, -1, -2, -1, -1, -1,  1,  0,  0, -3, -2], // A
    [ 0,  9, -3, -4, -2, -3, -3, -1, -3, -1, -1, -3, -3, -3, -3, -1, -1, -1, -2, -2], // C
    [-2, -3,  6,  2, -3, -1, -1, -3, -1, -4, -3,  1, -1,  0, -2,  0, -1, -3, -4, -3], // D
    [-1, -4,  2,  5, -3, -2,  0, -3,  1, -3, -2,  0, -1,  2,  0,  0, -1, -2, -3, -2], // E
    [-2, -2, -3, -3,  6, -3, -1,  0, -3,  0,  0, -3, -4, -3, -3, -2, -2, -1,  1,  3], // F
    [ 0, -3, -1, -2, -3,  6, -2, -4, -2, -4, -3,  0, -2, -2, -2,  0, -2, -3, -2, -3], // G
    [-2, -3, -1,  0, -1, -2,  8, -3, -1, -3, -2,  1, -2,  0,  0, -1, -2, -3, -2,  2], // H
    [-1, -1, -3, -3,  0, -4, -3,  4, -3,  2,  1, -3, -3, -3, -3, -2, -1,  3, -3, -1], // I
    [-1, -3, -1,  1, -3, -2, -1, -3,  5, -2, -1,  0, -1,  1,  2,  0, -1, -2, -3, -2], // K
    [-1, -1, -4, -3,  0, -4, -3,  2, -2,  4,  2, -3, -3, -2, -2, -2, -1,  1, -2, -1], // L
    [-1, -1, -3, -2,  0, -3, -2,  1, -1,  2,  5, -2, -2,  0, -1, -1, -1,  1, -1, -1], // M
    [-2, -3,  1,  0, -3,  0,  1, -3,  0, -3, -2,  6, -2,  0,  0,  1,  0, -3, -4, -2], // N
    [-1, -3, -1, -1, -4, -2, -2, -3, -1, -3, -2, -2,  7, -1, -2, -1, -1, -2, -4, -3], // P
    [-1, -3,  0,  2, -3, -2,  0, -3,  1, -2,  0,  0, -1,  5,  1,  0, -1, -2, -2, -1], // Q
    [-1, -3, -2,  0, -3, -2,  0, -3,  2, -2, -1,  0, -2,  1,  5, -1, -1, -3, -3, -2], // R
    [ 1, -1,  0,  0, -2,  0, -1, -2,  0, -2, -1,  1, -1,  0, -1,  4,  1, -2, -3, -2], // S
    [ 0, -1, -1, -1, -2, -2, -2, -1, -1, -1, -1,  0, -1, -1, -1,  1,  5,  0, -2, -2], // T
    [ 0, -1, -3, -2, -1, -3, -3,  3, -2,  1,  1, -3, -2, -2, -3, -2,  0,  4, -3, -1], // V
    [-3, -2, -4, -3,  1, -2, -2, -3, -3, -2, -1, -4, -4, -2, -3, -3, -2, -3, 11,  2], // W
    [-2, -2, -3, -2,  3, -3,  2, -1, -2, -1, -1, -2, -3, -1, -2, -2, -2, -1,  2,  7], // Y
];

/// Builds a `MarkerProfile` from a set of aligned or unaligned ortholog protein sequences
/// (used by `build-odb --proteomes`).
pub fn build_profile_from_orthologs(
    id: String,
    name: String,
    description: String,
    seqs: &[Vec<u8>],
    score_cutoff_override: Option<f32>,
) -> MarkerProfile {
    assert!(!seqs.is_empty());
    // Pick median-length sequence as alignment template
    let mut order: Vec<usize> = (0..seqs.len()).collect();
    order.sort_by_key(|&i| seqs[i].len());
    let rep_idx = order[order.len() / 2];
    let rep = &seqs[rep_idx];
    let m = rep.len().max(1);

    // Position-specific residue counts anchored on template via fast diagonal/offset projection
    let mut counts = vec![[0.0f64; ALPH_SIZE]; m];
    for s in seqs {
        if s.len() == m {
            for (k, &a) in s.iter().enumerate() {
                if (a as usize) < ALPH_SIZE {
                    counts[k][a as usize] += 1.0;
                }
            }
        } else {
            let scale = (s.len() as f64) / (m as f64);
            for k in 0..m {
                let j = ((k as f64) * scale).floor() as usize;
                let a = s[j.min(s.len() - 1)];
                if (a as usize) < ALPH_SIZE {
                    counts[k][a as usize] += 1.0;
                }
            }
        }
    }

    // Smooth with BLOSUM62-informed pseudocounts (`lambda_b62 = ln(2)/2 = 0.34657 nats/half-bit`)
    const LN2_HALF: f64 = 0.34657359;
    let mut em_lod_q = vec![0i8; m * ALPH_SIZE];
    let mut trans_q = vec![0i8; m * 7];
    let mut em_lod_exact = vec![0.0f32; m * ALPH_SIZE];
    let mut trans_exact = vec![-1.0e30_f32; m * 7];
    let mut consensus = Vec::with_capacity(m);

    // Default Plan-7 transitions for conserved single-copy orthologs
    let default_tr_f = [
        -0.025f32, // m->m (~0.975)
        -4.4f32,   // m->i (~0.012)
        -4.4f32,   // m->d (~0.012)
        -0.7f32,   // i->m (~0.50)
        -0.7f32,   // i->i (~0.50)
        -0.7f32,   // d->m (~0.50)
        -0.7f32,   // d->d (~0.50)
    ];
    let default_tr = [
        quantize_nat(default_tr_f[0]),
        quantize_nat(default_tr_f[1]),
        quantize_nat(default_tr_f[2]),
        quantize_nat(default_tr_f[3]),
        quantize_nat(default_tr_f[4]),
        quantize_nat(default_tr_f[5]),
        quantize_nat(default_tr_f[6]),
    ];

    let mut self_bits = 0.0f64;
    for k in 0..m {
        let total: f64 = counts[k].iter().sum();
        let mut best_a = 0u8;
        let mut best_lod = -1e9f64;
        for a in 0..ALPH_SIZE {
            // Blend empirical count with BLOSUM62 substitution expectation
            let mut b62_prob = 0.0f64;
            for b in 0..ALPH_SIZE {
                if counts[k][b] > 0.0 {
                    let mult = (BLOSUM62[b][a] as f64 * LN2_HALF).exp();
                    b62_prob += counts[k][b] * AA_BG[a] * mult;
                }
            }
            let pseudo_w = 4.0f64;
            let p_est = if total > 0.0 {
                (counts[k][a] + pseudo_w * (b62_prob / total)) / (total + pseudo_w)
            } else {
                AA_BG[a]
            };
            let lod = (p_est.max(1e-6) / AA_BG[a]).ln();
            em_lod_q[k * ALPH_SIZE + a] = quantize_nat(lod as f32);
            em_lod_exact[k * ALPH_SIZE + a] = lod as f32;
            if lod > best_lod {
                best_lod = lod;
                best_a = a as u8;
            }
        }
        consensus.push(best_a);
        self_bits += best_lod / std::f64::consts::LN_2;
        trans_q[k * 7..(k + 1) * 7].copy_from_slice(&default_tr);
        trans_exact[k * 7..(k + 1) * 7].copy_from_slice(&default_tr_f);
    }

    let mean_len = seqs.iter().map(|s| s.len() as f32).sum::<f32>() / (seqs.len() as f32);
    let var = seqs
        .iter()
        .map(|s| {
            let d = s.len() as f32 - mean_len;
            d * d
        })
        .sum::<f32>()
        / (seqs.len() as f32);
    let sigma = var.sqrt().max(mean_len * 0.15).max(15.0);
    let score_cutoff = score_cutoff_override.unwrap_or_else(|| ((self_bits as f32) * 0.30).max(50.0));

    MarkerProfile {
        id,
        name,
        category: infer_category(&description),
        description,
        length: m,
        score_cutoff,
        length_mean: mean_len,
        length_sigma: sigma,
        min_complete_frac: 0.60,
        max_prok_score: 0.0,
        evd_msv: (-10.0, 0.70),
        evd_vit: (-11.0, 0.70),
        evd_fwd: (-4.0, 0.70),
        consensus,
        em_lod_q,
        trans_q,
        em_lod_exact,
        trans_exact,
    }
}
