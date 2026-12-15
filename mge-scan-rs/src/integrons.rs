//! Integron `attC` recombination site palindrome scanner and `intI` cassette-array
//! clustering (`INTEGRONFINDER` essence).
//!
//! Scans both strands for canonical `attC` stem-loop inverted repeats (`55–140 bp`)
//! with conserved `R''` (`RYYYAAC`) / `L''` / `L'` / `R'` (`GTTRRRY`) pairing boxes,
//! links nearby `intI` integrases, and clusters arrays within `<= 4 kb` into
//! `complete`, `CALIN`, and `In0` integrons.

use std::collections::HashMap;
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

use crate::fasta::{base_to_idx, comp_base, revcomp, validate_io_paths, Contig, FastaStream};
use crate::features::{classify_gene_hallmark, is_complex_repeat, GeneHallmarkClass};
use crate::gff::{load_annotations, GeneRecord};

#[derive(Debug, Clone)]
pub struct IntegronConfig {
    pub input: PathBuf,
    pub output: PathBuf,
    pub summary_out: Option<PathBuf>,
    pub attc_out: Option<PathBuf>,
    pub gff: Option<PathBuf>,
    pub tsv: Option<PathBuf>,
    pub max_dist: usize,
    pub calin_threshold: usize,
    pub max_evalue: f64,
    pub min_len: usize,
    pub threads: usize,
}

#[derive(Debug, Clone)]
pub struct AttCHit {
    /// 1-based inclusive start coordinate on forward strand.
    pub start: usize,
    /// 1-based inclusive end coordinate on forward strand.
    pub end: usize,
    /// `+1` or `-1` strand of the `R''...R'` motif.
    pub strand: i8,
    pub r_matches: usize,
    pub l_matches: usize,
    pub inner_pair_frac: f64,
    pub score: f64,
    pub evalue: f64,
}

#[derive(Debug, Clone)]
pub struct IntegraseHit {
    pub id: String,
    pub start: usize,
    pub end: usize,
    pub strand: i8,
    pub specific_inti: bool,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum IntegronType {
    Complete,
    Calin,
    In0,
}

impl IntegronType {
    pub fn as_str(&self) -> &'static str {
        match self {
            IntegronType::Complete => "complete",
            IntegronType::Calin => "CALIN",
            IntegronType::In0 => "In0",
        }
    }
}

#[derive(Debug, Clone)]
pub struct IntegronElement {
    pub element_name: String,
    pub pos_beg: usize,
    pub pos_end: usize,
    pub strand: i8,
    pub evalue: Option<f64>,
    pub type_elt: &'static str,
    pub annotation: String,
    pub model: &'static str,
    pub distance_2attc: Option<usize>,
}

#[derive(Debug, Clone)]
pub struct IntegronArray {
    pub integron_type: IntegronType,
    pub elements: Vec<IntegronElement>,
}

#[derive(Debug, Clone)]
pub struct ContigIntegronResult {
    pub contig_id: String,
    pub contig_len: usize,
    pub attc_hits: Vec<AttCHit>,
    pub arrays: Vec<IntegronArray>,
    pub n_calin: usize,
    pub n_complete: usize,
    pub n_in0: usize,
}

/// Scans both strands of `seq` for canonical `attC` palindromic structures (`55–140 bp`).
pub fn scan_attc_sites(seq: &[u8], max_evalue: f64) -> Vec<AttCHit> {
    let n = seq.len();
    if n < 55 {
        return Vec::new();
    }
    let mut hits = Vec::new();
    scan_attc_strand(seq, 1, n, max_evalue, &mut hits);
    let rc = revcomp(seq);
    scan_attc_strand(&rc, -1, n, max_evalue, &mut hits);

    deduplicate_attc(hits)
}

#[inline]
fn is_purine(b: u8) -> bool {
    b == b'A' || b == b'G'
}

#[inline]
fn is_pyrimidine(b: u8) -> bool {
    b == b'C' || b == b'T'
}

#[inline]
fn is_wc_pair(a: u8, b: u8) -> bool {
    base_to_idx(a) < 4 && comp_base(a) == b
}

fn scan_attc_strand(
    seq: &[u8],
    strand: i8,
    contig_len: usize,
    max_evalue: f64,
    out: &mut Vec<AttCHit>,
) {
    let n = seq.len();
    if n < 55 {
        return;
    }

    // Collect `GTT` anchor positions (start of R' box) so downstream lookup is fast.
    let mut gtt_positions: Vec<usize> = Vec::new();
    for j in 48..n.saturating_sub(6) {
        if seq[j] == b'G' && seq[j + 1] == b'T' && seq[j + 2] == b'T' {
            gtt_positions.push(j);
        }
    }
    if gtt_positions.is_empty() {
        return;
    }

    let mut gtt_cursor = 0usize;
    // Scan for `AAC` at positions `i+4..i+7` (R'' box is `seq[i..i+7]`, consensus RYYYAAC).
    for i in 0..=n - 55 {
        if seq[i + 4] != b'A' || seq[i + 5] != b'A' || seq[i + 6] != b'C' {
            continue;
        }
        // Check R'' consensus prefix `RYYY` (require >= 3/4 IUPAC matches).
        let rpp_iupac = usize::from(is_purine(seq[i]))
            + usize::from(is_pyrimidine(seq[i + 1]))
            + usize::from(is_pyrimidine(seq[i + 2]))
            + usize::from(is_pyrimidine(seq[i + 3]));
        if rpp_iupac < 3 {
            continue;
        }

        let min_j = i + 55 - 7;
        let max_j = (i + 140 - 7).min(n - 7);
        while gtt_cursor < gtt_positions.len() && gtt_positions[gtt_cursor] < min_j {
            gtt_cursor += 1;
        }

        let mut k = gtt_cursor;
        while k < gtt_positions.len() && gtt_positions[k] <= max_j {
            let j = gtt_positions[k];
            k += 1;

            // R' consensus `GTTRRRY` at `seq[j..j+7]`.
            let rp_iupac = usize::from(is_purine(seq[j + 3]))
                + usize::from(is_purine(seq[j + 4]))
                + usize::from(is_purine(seq[j + 5]))
                + usize::from(is_pyrimidine(seq[j + 6]));
            if rp_iupac < 3 {
                continue;
            }

            // R-stem pairing: R''[0..7] vs revcomp(R'[0..7]).
            let mut r_matches = 0usize;
            for t in 0..7 {
                if is_wc_pair(seq[i + t], seq[j + 6 - t]) {
                    r_matches += 1;
                }
            }
            if r_matches < 6 && !(r_matches == 5 && rpp_iupac == 4 && rp_iupac == 4) {
                continue;
            }

            // L-stem pairing: search L'' (offset 2..=8 after R'') vs L' (offset 2..=8 before R').
            let rpp_end = i + 7;
            let mut best_l = 0usize;
            let mut best_lpp_end = rpp_end + 10;
            let mut best_lp_start = j.saturating_sub(10);
            let mut best_ehb_bonus = 0.0f64;

            for d1 in 2..=8usize {
                let lpp_s = rpp_end + d1;
                let lpp_e = lpp_s + 7;
                for d2 in 2..=8usize {
                    if d1.abs_diff(d2) > 3 {
                        continue;
                    }
                    if j < d2 + 7 {
                        continue;
                    }
                    let lp_s = j - d2 - 7;
                    if lp_s < lpp_e + 10 {
                        continue;
                    }
                    let mut lm = 0usize;
                    for t in 0..7 {
                        if is_wc_pair(seq[lpp_s + t], seq[lp_s + 6 - t]) {
                            lm += 1;
                        }
                    }
                    // Asymmetric spacer (characteristic extrahelical base bulge) gives slight tie-break bonus.
                    let ehb = if d1 != d2 && (seq[lpp_e] == b'G' || seq[lp_s - 1] == b'C') {
                        0.35
                    } else {
                        0.0
                    };
                    if lm > best_l || (lm == best_l && ehb > best_ehb_bonus) {
                        best_l = lm;
                        best_lpp_end = lpp_e;
                        best_lp_start = lp_s;
                        best_ehb_bonus = ehb;
                    }
                }
            }
            if best_l < 5 {
                continue;
            }

            // Inner stem-loop (VTS) palindrome pairing between L'' and L'.
            let inner = &seq[best_lpp_end..best_lp_start];
            let (inner_frac, stacked_frac, n_pairs) = score_inner_hairpin(inner);
            if n_pairs < 6 {
                continue;
            }
            let min_inner = if r_matches == 7 && best_l >= 6 {
                0.56
            } else {
                0.62
            };
            if inner_frac < min_inner || stacked_frac < 0.30 {
                continue;
            }

            let full_slice = &seq[i..j + 7];
            if !is_complex_repeat(full_slice) {
                continue;
            }

            // Combined structural log-odds score and approximate E-value.
            let total_paired = (r_matches + best_l) as f64 + (n_pairs as f64 * inner_frac);
            let score = (r_matches as f64 * 2.4)
                + (best_l as f64 * 2.0)
                + (inner_frac * 18.0)
                + (stacked_frac * 10.0)
                + best_ehb_bonus
                + ((rpp_iupac + rp_iupac) as f64 * 0.6);

            // Random probability of AAC + GTT + IUPAC + R/L stems + inner hairpin stacking.
            let log10_p = -(0.55 * total_paired + 2.2 * (inner_frac - 0.25) * (n_pairs as f64).min(24.0) * 0.35);
            let evalue = (contig_len as f64).max(1000.0) * 10.0f64.powf(log10_p);
            if evalue > max_evalue || score < 38.5 {
                continue;
            }

            let (fwd_start, fwd_end) = if strand == 1 {
                (i + 1, j + 7)
            } else {
                (contig_len - (j + 7) + 1, contig_len - i)
            };

            out.push(AttCHit {
                start: fwd_start,
                end: fwd_end,
                strand,
                r_matches,
                l_matches: best_l,
                inner_pair_frac: inner_frac,
                score,
                evalue,
            });
        }
    }
}

/// Evaluates inner VTS hairpin folding by testing apical loop sizes (`3..=11 bp`) and slight center shifts.
/// Returns `(best_pair_frac, stacked_pair_frac, stem_arm_len)`.
fn score_inner_hairpin(inner: &[u8]) -> (f64, f64, usize) {
    let m = inner.len();
    if m < 10 {
        return (0.0, 0.0, 0);
    }
    let mut best_frac = 0.0f64;
    let mut best_stacked = 0.0f64;
    let mut best_arm = 0usize;

    let max_loop = 11usize.min(m.saturating_sub(8));
    for loop_len in 3..=max_loop {
        let mid_center = (m - loop_len) / 2;
        for shift in -3isize..=3isize {
            let left_len_i = mid_center as isize + shift;
            if left_len_i < 4 {
                continue;
            }
            let left_len = left_len_i as usize;
            let right_start = left_len + loop_len;
            if right_start >= m {
                continue;
            }
            let right_len = m - right_start;
            let arm = left_len.min(right_len);
            if arm < 5 {
                continue;
            }
            let mut pairs = 0usize;
            let mut stacked = 0usize;
            let mut prev_paired = false;
            for d in 0..arm {
                let lb = inner[left_len - 1 - d];
                let rb = inner[right_start + d];
                let paired = is_wc_pair(lb, rb);
                if paired {
                    pairs += 1;
                    if prev_paired {
                        stacked += 1;
                    }
                }
                prev_paired = paired;
            }
            let frac = pairs as f64 / arm as f64;
            let s_frac = if arm > 1 {
                stacked as f64 / (arm - 1) as f64
            } else {
                0.0
            };
            if frac + 0.3 * s_frac > best_frac + 0.3 * best_stacked {
                best_frac = frac;
                best_stacked = s_frac;
                best_arm = arm;
            }
        }
    }

    (best_frac, best_stacked, best_arm)
}

fn deduplicate_attc(mut hits: Vec<AttCHit>) -> Vec<AttCHit> {
    if hits.len() <= 1 {
        return hits;
    }
    // Sort by descending score so highest-confidence motif wins each overlapping locus.
    hits.sort_by(|a, b| {
        b.score
            .partial_cmp(&a.score)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then_with(|| a.start.cmp(&b.start))
    });
    let mut kept: Vec<AttCHit> = Vec::new();
    for h in hits {
        let overlaps = kept
            .iter()
            .any(|k| h.start <= k.end && h.end >= k.start);
        if !overlaps {
            kept.push(h);
        }
    }
    kept.sort_by_key(|h| (h.start, h.end));
    kept
}

/// Identifies `intI` integron integrases and candidate nearby integrases from annotations.
fn find_integrases(genes: Option<&[GeneRecord]>) -> Vec<IntegraseHit> {
    let mut out = Vec::new();
    if let Some(glist) = genes {
        for g in glist {
            if !g.is_cds() {
                continue;
            }
            match classify_gene_hallmark(g) {
                GeneHallmarkClass::IntegronIntegrase => {
                    out.push(IntegraseHit {
                        id: if g.id.is_empty() {
                            format!("intI_{}", g.start)
                        } else {
                            g.id.clone()
                        },
                        start: g.start,
                        end: g.end,
                        strand: g.strand,
                        specific_inti: true,
                    });
                }
                _ => {
                    let prod = g.product.to_ascii_lowercase();
                    if prod.contains("integrase") || prod.contains("tyrosine recombinase") {
                        out.push(IntegraseHit {
                            id: if g.id.is_empty() {
                                format!("int_{}", g.start)
                            } else {
                                g.id.clone()
                            },
                            start: g.start,
                            end: g.end,
                            strand: g.strand,
                            specific_inti: false,
                        });
                    }
                }
            }
        }
    }
    out.sort_by_key(|h| h.start);
    out
}

/// Analyzes one contig for `attC` sites, nearby `intI` integrases, and clustered arrays (`<= max_dist`).
pub fn detect_integrons_on_contig(
    contig_id: &str,
    seq: &[u8],
    genes: Option<&[GeneRecord]>,
    max_dist: usize,
    calin_threshold: usize,
    max_evalue: f64,
) -> ContigIntegronResult {
    let attc_hits = scan_attc_sites(seq, max_evalue);
    let integrases = find_integrases(genes);

    // Group attC sites into clusters where consecutive sites are <= `max_dist` bp apart.
    let mut clusters: Vec<Vec<&AttCHit>> = Vec::new();
    for h in &attc_hits {
        if let Some(last_cluster) = clusters.last_mut() {
            let prev = last_cluster.last().unwrap();
            let dist = h.start.saturating_sub(prev.end);
            if dist <= max_dist {
                last_cluster.push(h);
                continue;
            }
        }
        clusters.push(vec![h]);
    }

    let mut used_integrase = vec![false; integrases.len()];
    let mut arrays = Vec::new();
    let mut n_calin = 0usize;
    let mut n_complete = 0usize;
    let mut n_in0 = 0usize;

    for cluster in clusters {
        let c_start = cluster.first().unwrap().start;
        let c_end = cluster.last().unwrap().end;

        // Check for any integrase within `max_dist` of this attC cluster.
        let mut linked_ints: Vec<&IntegraseHit> = Vec::new();
        for (idx, int_hit) in integrases.iter().enumerate() {
            let dist = if int_hit.end < c_start {
                c_start - int_hit.end
            } else if int_hit.start > c_end {
                int_hit.start - c_end
            } else {
                0
            };
            if dist <= max_dist && (int_hit.specific_inti || cluster.len() >= 1) {
                linked_ints.push(int_hit);
                used_integrase[idx] = true;
            }
        }

        let is_complete = !linked_ints.is_empty();
        if !is_complete && cluster.len() < calin_threshold {
            continue;
        }

        let mut elements: Vec<IntegronElement> = Vec::new();
        for int_hit in linked_ints {
            elements.push(IntegronElement {
                element_name: int_hit.id.clone(),
                pos_beg: int_hit.start,
                pos_end: int_hit.end,
                strand: int_hit.strand,
                evalue: Some(0.0),
                type_elt: "protein",
                annotation: "intI".to_string(),
                model: if int_hit.specific_inti {
                    "intI_annot"
                } else {
                    "integrase_proximal"
                },
                distance_2attc: None,
            });
        }

        for (ci, h) in cluster.iter().enumerate() {
            let dist_prev = if ci == 0 {
                None
            } else {
                Some(h.start.saturating_sub(cluster[ci - 1].end))
            };
            elements.push(IntegronElement {
                element_name: format!("attC_{}", ci + 1),
                pos_beg: h.start,
                pos_end: h.end,
                strand: h.strand,
                evalue: Some(h.evalue),
                type_elt: "attC",
                annotation: "attC".to_string(),
                model: "attc_4_palindrome",
                distance_2attc: dist_prev,
            });
        }
        elements.sort_by_key(|e| e.pos_beg);

        let itype = if is_complete {
            n_complete += 1;
            IntegronType::Complete
        } else {
            n_calin += 1;
            IntegronType::Calin
        };
        arrays.push(IntegronArray {
            integron_type: itype,
            elements,
        });
    }

    // Emit standalone specific `intI` integrases as `In0`.
    for (idx, int_hit) in integrases.iter().enumerate() {
        if !used_integrase[idx] && int_hit.specific_inti {
            n_in0 += 1;
            arrays.push(IntegronArray {
                integron_type: IntegronType::In0,
                elements: vec![IntegronElement {
                    element_name: int_hit.id.clone(),
                    pos_beg: int_hit.start,
                    pos_end: int_hit.end,
                    strand: int_hit.strand,
                    evalue: Some(0.0),
                    type_elt: "protein",
                    annotation: "intI".to_string(),
                    model: "intI_annot",
                    distance_2attc: None,
                }],
            });
        }
    }

    ContigIntegronResult {
        contig_id: contig_id.to_string(),
        contig_len: seq.len(),
        attc_hits,
        arrays,
        n_calin,
        n_complete,
        n_in0,
    }
}

/// Runs the `integrons` subcommand and writes IntegronFinder-compatible `integrons.tsv` and `summary.tsv`.
pub fn run_integrons(cfg: &IntegronConfig) -> Result<(), String> {
    let mut inputs: Vec<&Path> = vec![cfg.input.as_path()];
    if let Some(p) = cfg.gff.as_deref() {
        inputs.push(p);
    }
    if let Some(p) = cfg.tsv.as_deref() {
        inputs.push(p);
    }
    let mut outputs: Vec<&Path> = vec![cfg.output.as_path()];
    if let Some(p) = cfg.summary_out.as_deref() {
        outputs.push(p);
    }
    if let Some(p) = cfg.attc_out.as_deref() {
        outputs.push(p);
    }
    validate_io_paths(&inputs, &outputs)?;

    let annotations = load_annotations(cfg.gff.as_deref(), cfg.tsv.as_deref())?;
    let mut stream = FastaStream::open(&cfg.input, cfg.min_len)?;

    if let Some(parent) = cfg.output.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent)
                .map_err(|e| format!("failed to create output directory: {}", e))?;
        }
    }
    let mut int_out = BufWriter::with_capacity(
        256 * 1024,
        File::create(&cfg.output)
            .map_err(|e| format!("failed to create {}: {}", cfg.output.display(), e))?,
    );
    writeln!(
        int_out,
        "ID_integron\tID_replicon\telement\tpos_beg\tpos_end\tstrand\tevalue\ttype_elt\tannotation\tmodel\ttype\tdefault\tdistance_2attC\tconsidered_topology"
    )
    .map_err(|e| format!("write error: {}", e))?;

    let mut sum_out = match &cfg.summary_out {
        Some(p) => {
            if let Some(par) = p.parent() {
                if !par.as_os_str().is_empty() {
                    let _ = fs::create_dir_all(par);
                }
            }
            let mut w = BufWriter::with_capacity(
                256 * 1024,
                File::create(p).map_err(|e| format!("create {}: {}", p.display(), e))?,
            );
            writeln!(w, "ID_replicon\tCALIN\tcomplete\tIn0\ttopology\tsize")
                .map_err(|e| format!("write error: {}", e))?;
            Some(w)
        }
        None => None,
    };

    let mut attc_out = match &cfg.attc_out {
        Some(p) => {
            if let Some(par) = p.parent() {
                if !par.as_os_str().is_empty() {
                    let _ = fs::create_dir_all(par);
                }
            }
            let mut w = BufWriter::with_capacity(
                256 * 1024,
                File::create(p).map_err(|e| format!("create {}: {}", p.display(), e))?,
            );
            writeln!(
                w,
                "contig\tstart\tend\tlength\tstrand\tr_matches\tl_matches\tinner_pair_frac\tscore\tevalue"
            )
            .map_err(|e| format!("write error: {}", e))?;
            Some(w)
        }
        None => None,
    };

    let n_threads = cfg.threads.max(1);
    let ann_ref = annotations.as_ref();

    let mut integron_counter = 0usize;
    let mut total_attc = 0usize;
    let mut total_calin = 0usize;
    let mut total_complete = 0usize;
    let mut total_in0 = 0usize;

    loop {
        let batch = stream.next_batch(256, 16 * 1024 * 1024)?;
        if batch.is_empty() {
            break;
        }
        let batch_res = process_integrons_batch(&batch, ann_ref, cfg, n_threads);

        for res in batch_res {
            total_attc += res.attc_hits.len();
            total_calin += res.n_calin;
            total_complete += res.n_complete;
            total_in0 += res.n_in0;

            if let Some(w) = sum_out.as_mut() {
                writeln!(
                    w,
                    "{}\t{}\t{}\t{}\tlin\t{}",
                    res.contig_id, res.n_calin, res.n_complete, res.n_in0, res.contig_len
                )
                .map_err(|e| format!("write error: {}", e))?;
            }

            if let Some(w) = attc_out.as_mut() {
                for h in &res.attc_hits {
                    writeln!(
                        w,
                        "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.3}\t{:.2}\t{:.3e}",
                        res.contig_id,
                        h.start,
                        h.end,
                        h.end - h.start + 1,
                        h.strand,
                        h.r_matches,
                        h.l_matches,
                        h.inner_pair_frac,
                        h.score,
                        h.evalue
                    )
                    .map_err(|e| format!("write error: {}", e))?;
                }
            }

            for arr in res.arrays {
                integron_counter += 1;
                let id_int = format!("integron_{:02}", integron_counter);
                for el in arr.elements {
                    let ev_str = match el.evalue {
                        Some(v) => format!("{:.3e}", v),
                        None => "NA".to_string(),
                    };
                    let dist_str = match el.distance_2attc {
                        Some(d) => d.to_string(),
                        None => "NA".to_string(),
                    };
                    writeln!(
                        int_out,
                        "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\tYes\t{}\tlin",
                        id_int,
                        res.contig_id,
                        el.element_name,
                        el.pos_beg,
                        el.pos_end,
                        el.strand,
                        ev_str,
                        el.type_elt,
                        el.annotation,
                        el.model,
                        arr.integron_type.as_str(),
                        dist_str
                    )
                    .map_err(|e| format!("write error: {}", e))?;
                }
            }
        }
    }

    int_out.flush().map_err(|e| format!("flush error: {}", e))?;
    if let Some(mut w) = sum_out {
        w.flush().map_err(|e| format!("flush error: {}", e))?;
    }
    if let Some(mut w) = attc_out {
        w.flush().map_err(|e| format!("flush error: {}", e))?;
    }

    eprintln!(
        "[mge-scan-rs integrons] contigs_seen={} scanned={} attC_hits={} complete={} CALIN={} In0={}",
        stream.total_seen, stream.total_kept, total_attc, total_complete, total_calin, total_in0
    );
    Ok(())
}

fn process_integrons_batch(
    batch: &[Contig],
    ann: Option<&HashMap<String, Vec<GeneRecord>>>,
    cfg: &IntegronConfig,
    n_threads: usize,
) -> Vec<ContigIntegronResult> {
    if n_threads <= 1 || batch.len() < 4 {
        return batch
            .iter()
            .map(|c| {
                let g = ann.and_then(|m| m.get(&c.id)).map(|v| v.as_slice());
                detect_integrons_on_contig(
                    &c.id,
                    &c.seq,
                    g,
                    cfg.max_dist,
                    cfg.calin_threshold,
                    cfg.max_evalue,
                )
            })
            .collect();
    }

    let chunk_size = (batch.len() + n_threads - 1) / n_threads;
    let mut out = vec![Vec::new(); (batch.len() + chunk_size - 1) / chunk_size];
    std::thread::scope(|s| {
        for (chunk, slot) in batch.chunks(chunk_size).zip(out.iter_mut()) {
            s.spawn(move || {
                *slot = chunk
                    .iter()
                    .map(|c| {
                        let g = ann.and_then(|m| m.get(&c.id)).map(|v| v.as_slice());
                        detect_integrons_on_contig(
                            &c.id,
                            &c.seq,
                            g,
                            cfg.max_dist,
                            cfg.calin_threshold,
                            cfg.max_evalue,
                        )
                    })
                    .collect();
            });
        }
    });
    out.into_iter().flatten().collect()
}
