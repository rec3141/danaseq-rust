//! CheckV-style viral genome quality, completeness estimation, and provirus host-contamination
//! boundary trimming backed by real CheckV viral/microbial HMM profiles and genome-length models.

use std::collections::{HashMap, HashSet};
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

use crate::fasta::{
    base_to_idx, load_circular_ids, load_proteins_faa, validate_io_paths, write_fasta_record,
    Contig, FastaStream, ProteinRecord,
};
use crate::features::{detect_terminal_repeats, Topology};
use crate::marker_db::{MarkerDb, SearchWorkspace};
use crate::orf::{call_orfs_auto, translate_gene};

#[derive(Debug, Clone)]
pub struct CheckvConfig {
    pub input: PathBuf,
    pub output: PathBuf,
    pub checkv_db: PathBuf,
    pub faa: Option<PathBuf>,
    pub circular_ids: Option<PathBuf>,
    pub provirus_fasta: Option<PathBuf>,
    pub contamination_out: Option<PathBuf>,
    pub out_dir: Option<PathBuf>,
    pub min_len: usize,
    pub min_bitscore: f64,
    pub max_evalue: f64,
    pub threads: usize,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CheckvQuality {
    Complete,
    HighQuality,
    MediumQuality,
    LowQuality,
    NotDetermined,
}

impl CheckvQuality {
    pub fn as_str(&self) -> &'static str {
        match self {
            CheckvQuality::Complete => "Complete",
            CheckvQuality::HighQuality => "High-quality",
            CheckvQuality::MediumQuality => "Medium-quality",
            CheckvQuality::LowQuality => "Low-quality",
            CheckvQuality::NotDetermined => "Not-determined",
        }
    }

    pub fn miuvig_str(&self) -> &'static str {
        match self {
            CheckvQuality::Complete | CheckvQuality::HighQuality => "High-quality",
            CheckvQuality::MediumQuality | CheckvQuality::LowQuality => "Genome-fragment",
            CheckvQuality::NotDetermined => "Not-determined",
        }
    }
}

#[derive(Debug, Clone)]
pub struct CheckvResult {
    pub contig_id: String,
    pub contig_length: usize,
    pub provirus: bool,
    pub provirus_start: usize,
    pub provirus_end: usize,
    pub proviral_length: usize,
    pub gene_count: usize,
    pub viral_genes: usize,
    pub host_genes: usize,
    #[allow(dead_code)]
    pub viral_genes_in_core: usize,
    #[allow(dead_code)]
    pub host_genes_in_core: usize,
    pub checkv_quality: CheckvQuality,
    pub completeness: Option<f64>,
    pub completeness_method: String,
    pub contamination: f64,
    pub kmer_freq: f64,
    pub topology: String,
    pub repeat_len: usize,
    pub expected_length: Option<f64>,
    pub genetic_code: u8,
    pub warnings: String,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum GeneCat {
    Viral,
    Host,
    Unannotated,
}

#[derive(Debug, Clone)]
struct AnnotatedCds {
    start: usize,
    end: usize,
    cat: GeneCat,
    marker_idx: usize,
    bitscore: f64,
    exp_len_mean: f64,
    exp_len_cv: f64,
    exp_len_n: u32,
}

/// Computes canonical 21-mer multiplicity ratio (`total_21mers / unique_21mers`) to flag
/// tandemly duplicated contigs (`kmer_freq > 1.5`).
pub fn calc_kmer_freq(seq: &[u8]) -> f64 {
    const K: usize = 21;
    const MASK: u64 = (1u64 << (2 * K)) - 1;
    if seq.len() < K {
        return 1.0;
    }
    let mut fwd = 0u64;
    let mut rev = 0u64;
    let mut valid = 0usize;
    let mut total = 0usize;
    let mut seen: HashSet<u64> = HashSet::with_capacity(seq.len().min(200_000));
    let shift = 2 * (K - 1);

    for &b in seq {
        let idx = base_to_idx(b);
        if idx < 4 {
            fwd = ((fwd << 2) | (idx as u64)) & MASK;
            rev = (rev >> 2) | (((3 - idx) as u64) << shift);
            valid += 1;
            if valid >= K {
                total += 1;
                seen.insert(fwd.min(rev));
            }
        } else {
            valid = 0;
        }
    }
    if seen.is_empty() {
        1.0
    } else {
        total as f64 / seen.len() as f64
    }
}

/// Evaluates one contig with CheckV viral/microbial HMM profiles, genome-length models,
/// terminal-repeat closure, and provirus host-flank trimming.
pub fn evaluate_checkv_contig(
    contig: &Contig,
    db: &MarkerDb,
    faa_proteins: Option<&[ProteinRecord]>,
    is_circular_hint: bool,
    min_bitscore: f64,
    max_evalue: f64,
    ws: &mut SearchWorkspace,
) -> CheckvResult {
    let n = contig.seq.len();
    let (raw_topo, repeat_len) = detect_terminal_repeats(&contig.seq);
    let topology_str = match raw_topo {
        Topology::Dtr => "DTR",
        Topology::Itr => "ITR",
        Topology::NoTerminalRepeats => {
            if is_circular_hint {
                "Circular"
            } else {
                "Linear"
            }
        }
    };
    let is_closed = raw_topo == Topology::Dtr || raw_topo == Topology::Itr || is_circular_hint;
    let kmer_freq = calc_kmer_freq(&contig.seq);

    // Call ORFs (with recoded phage detection) or reuse --faa coordinates.
    let mut missing_faa_coords = false;
    let (cds_list, genetic_code): (Vec<AnnotatedCds>, u8) = if let Some(prots) = faa_proteins {
        missing_faa_coords = prots.iter().any(|p| p.start == 0 || p.end == 0);
        let mut out = Vec::with_capacity(prots.len());
        for (idx, p) in prots.iter().enumerate() {
            let s = if p.start > 0 {
                p.start
            } else {
                (idx * 600 + 1).min(n.max(1))
            };
            let e = if p.end > 0 {
                p.end
            } else {
                s.saturating_add(p.seq.len() * 3).min(n).max(s)
            };
            out.push(score_cds_against_checkv(
                &p.seq,
                s,
                e,
                db,
                min_bitscore,
                max_evalue,
                ws,
            ));
        }
        (out, 11)
    } else {
        let (orfs, gcode) = call_orfs_auto(&contig.seq);
        let mut out = Vec::with_capacity(orfs.len());
        for o in &orfs {
            let aa = translate_gene(&contig.seq, o.start, o.end, o.strand, gcode);
            out.push(score_cds_against_checkv(
                &aa,
                o.start,
                o.end,
                db,
                min_bitscore,
                max_evalue,
                ws,
            ));
        }
        (out, gcode)
    };

    let gene_count = cds_list.len();
    let viral_genes = cds_list.iter().filter(|c| c.cat == GeneCat::Viral).count();
    let host_genes = cds_list.iter().filter(|c| c.cat == GeneCat::Host).count();

    // Provirus host-flank boundary trimming requires real genomic coordinates.
    let (provirus, provirus_start, provirus_end, core_lo, core_hi) = if missing_faa_coords {
        (false, 1, n, 0, cds_list.len().saturating_sub(1))
    } else {
        trim_provirus_boundaries(&cds_list, n, viral_genes, host_genes, is_closed)
    };

    let proviral_length = if provirus {
        provirus_end.saturating_sub(provirus_start) + 1
    } else {
        n
    };
    let contamination = if provirus {
        (100.0 * n.saturating_sub(proviral_length) as f64 / n.max(1) as f64).clamp(0.0, 100.0)
    } else if viral_genes == 0 && host_genes >= 2 {
        100.0
    } else {
        0.0
    };

    let core_slice = if !cds_list.is_empty() && core_lo <= core_hi && core_hi < cds_list.len() {
        &cds_list[core_lo..=core_hi]
    } else {
        &cds_list[..]
    };
    let viral_genes_in_core = core_slice.iter().filter(|c| c.cat == GeneCat::Viral).count();
    let host_genes_in_core = core_slice.iter().filter(|c| c.cat == GeneCat::Host).count();

    // Estimate expected viral genome length from CheckV genome_lengths.tsv models.
    let (expected_length, hmm_comp, hmm_method) =
        estimate_hmm_completeness(core_slice, proviral_length);

    let mut warnings_vec: Vec<&str> = Vec::new();
    if missing_faa_coords {
        warnings_vec.push("missing --faa protein coordinates; provirus boundary trimming skipped");
    }
    if kmer_freq > 1.5 {
        warnings_vec.push("high kmer_freq may indicate large duplication");
    }
    if viral_genes == 0 {
        warnings_vec.push("no viral genes detected");
    }
    if host_genes > viral_genes && !provirus && host_genes >= 2 {
        warnings_vec.push("contig >50% host genes");
    }

    // Assign completeness and CheckV / MIUViG quality tier.
    // Closed viral genomes (DTR/ITR/circular) are graded against estimated completeness so short
    // repeat-flanked fragments are not inflated to Complete (100%, high-confidence).
    let closed_viral_ok = is_closed
        && !provirus
        && viral_genes >= 1
        && (host_genes == 0
            || viral_genes >= host_genes * 2
            || (viral_genes >= 15 && viral_genes > host_genes))
        && kmer_freq <= 1.5;

    let topo_label = match raw_topo {
        Topology::Dtr => "DTR",
        Topology::Itr => "ITR",
        Topology::NoTerminalRepeats => "Circular",
    };

    let (completeness, completeness_method, checkv_quality) = if closed_viral_ok {
        match hmm_comp {
            Some(comp) if comp >= 80.0 => (
                Some(100.0),
                format!("{} (high-confidence)", topo_label),
                CheckvQuality::Complete,
            ),
            Some(comp) if comp >= 50.0 => (
                Some(100.0),
                format!("{} (medium-confidence)", topo_label),
                CheckvQuality::Complete,
            ),
            Some(comp) => {
                warnings_vec.push(
                    "low-confidence terminal repeat: contig much shorter than expected genome length",
                );
                (Some(comp), hmm_method, CheckvQuality::LowQuality)
            }
            None if n >= 2000 && viral_genes >= 2 => (
                Some(100.0),
                format!("{} (medium-confidence)", topo_label),
                CheckvQuality::Complete,
            ),
            None => {
                warnings_vec.push(
                    "low-confidence terminal repeat: insufficient viral completeness evidence",
                );
                (None, "NA".to_string(), CheckvQuality::NotDetermined)
            }
        }
    } else if viral_genes == 0 && host_genes > 0 {
        (None, "NA".to_string(), CheckvQuality::NotDetermined)
    } else if let Some(comp) = hmm_comp {
        let q = if comp >= 90.0 {
            CheckvQuality::HighQuality
        } else if comp >= 50.0 {
            CheckvQuality::MediumQuality
        } else {
            CheckvQuality::LowQuality
        };
        (Some(comp), hmm_method, q)
    } else {
        (None, "NA".to_string(), CheckvQuality::NotDetermined)
    };

    CheckvResult {
        contig_id: contig.id.clone(),
        contig_length: n,
        provirus,
        provirus_start,
        provirus_end,
        proviral_length,
        gene_count,
        viral_genes,
        host_genes,
        viral_genes_in_core,
        host_genes_in_core,
        checkv_quality,
        completeness,
        completeness_method,
        contamination,
        kmer_freq,
        topology: topology_str.to_string(),
        repeat_len,
        expected_length,
        genetic_code,
        warnings: warnings_vec.join("; "),
    }
}

fn score_cds_against_checkv(
    aa: &[u8],
    start: usize,
    end: usize,
    db: &MarkerDb,
    min_bitscore: f64,
    max_evalue: f64,
    ws: &mut SearchWorkspace,
) -> AnnotatedCds {
    if aa.len() >= 18 {
        if let Some(hit) = db.search_protein(aa, min_bitscore, max_evalue, ws) {
            let m = &db.metas[hit.marker_idx];
            let cat = if m.is_checkv_viral() || m.is_virus_hallmark() || m.spm_v > m.spm_c {
                GeneCat::Viral
            } else if m.is_checkv_microbial() || m.is_uscg() || m.spm_c > m.spm_v {
                GeneCat::Host
            } else {
                GeneCat::Unannotated
            };
            return AnnotatedCds {
                start,
                end,
                cat,
                marker_idx: hit.marker_idx,
                bitscore: hit.bitscore,
                exp_len_mean: m.expected_len_mean as f64,
                exp_len_cv: m.expected_len_cv as f64,
                exp_len_n: m.expected_len_n,
            };
        }
    }
    AnnotatedCds {
        start,
        end,
        cat: GeneCat::Unannotated,
        marker_idx: usize::MAX,
        bitscore: 0.0,
        exp_len_mean: 0.0,
        exp_len_cv: 0.0,
        exp_len_n: 0,
    }
}

/// Identifies host flanks around an integrated provirus core via maximum-scoring viral interval
/// optimization over per-gene viral/host HMM emissions, snapping trimmed boundaries to gene coordinates.
fn trim_provirus_boundaries(
    cds: &[AnnotatedCds],
    contig_len: usize,
    viral_genes: usize,
    host_genes: usize,
    is_closed: bool,
) -> (bool, usize, usize, usize, usize) {
    let m = cds.len();
    if m < 4 || viral_genes == 0 || host_genes == 0 {
        return (false, 1, contig_len, 0, m.saturating_sub(1));
    }
    // Closed circular/DTR/ITR viral genomes dominated by viral genes carry scattered phage AMGs
    // rather than bacterial chromosomal flanks.
    if is_closed && viral_genes >= 5 && viral_genes > host_genes {
        return (false, 1, contig_len, 0, m - 1);
    }

    // Per-gene viral-vs-host score: viral HMMs pull positive, host HMMs pull strongly negative,
    // unannotated genes are neutral (0.0) so internal phage hypotheticals stay inside the viral
    // core while host-adjacent boundaries snap tightly to the outermost viral genes.
    let scores: Vec<f64> = cds
        .iter()
        .map(|c| match c.cat {
            GeneCat::Viral => 1.5 + 0.5 * (c.bitscore / 100.0).min(1.0),
            GeneCat::Host => -(1.8 + 0.5 * (c.bitscore / 100.0).min(1.0)),
            GeneCat::Unannotated => 0.0,
        })
        .collect();

    // Kadane maximum-scoring contiguous viral interval [best_l..=best_r].
    let mut best_sum = f64::NEG_INFINITY;
    let mut best_l = 0usize;
    let mut best_r = 0usize;
    let mut cur_sum = 0.0f64;
    let mut cur_l = 0usize;

    for i in 0..m {
        if cur_sum <= 0.0 {
            cur_sum = scores[i];
            cur_l = i;
        } else {
            cur_sum += scores[i];
        }
        if cur_sum > best_sum {
            best_sum = cur_sum;
            best_l = cur_l;
            best_r = i;
        }
    }

    if best_sum <= 0.0 {
        return (false, 1, contig_len, 0, m - 1);
    }

    // Count host genes outside the viral core on left and right flanks.
    let left_host_genes = cds[..best_l]
        .iter()
        .filter(|c| c.cat == GeneCat::Host)
        .count();
    let right_host_genes = cds[best_r + 1..]
        .iter()
        .filter(|c| c.cat == GeneCat::Host)
        .count();
    let core_viral = cds[best_l..=best_r]
        .iter()
        .filter(|c| c.cat == GeneCat::Viral)
        .count();

    // Require >= 2 flanking host genes on a trimmed side so a single phage AMG hit
    // does not falsely trim a free phage contig as a provirus.
    let trim_left = left_host_genes >= 2;
    let trim_right = right_host_genes >= 2;
    if core_viral == 0 || (!trim_left && !trim_right) {
        return (false, 1, contig_len, 0, m - 1);
    }

    // Only trim a side that actually contains a host flank.
    let p_start = if trim_left {
        cds[best_l].start.max(1)
    } else {
        1
    };
    let p_end = if trim_right {
        cds[best_r].end.min(contig_len)
    } else {
        contig_len
    };
    let core_lo_out = if trim_left { best_l } else { 0 };
    let core_hi_out = if trim_right { best_r } else { m - 1 };
    let p_len = p_end.saturating_sub(p_start) + 1;
    let trimmed_bp = contig_len.saturating_sub(p_len);

    // Require meaningful host flank removal (>= 1000 bp or >= 2 flanking host genes) and a viable viral core.
    let min_trim_bp = 1000usize.min(contig_len / 10);
    if p_len >= 1200 && trimmed_bp >= min_trim_bp {
        (true, p_start, p_end, core_lo_out, core_hi_out)
    } else {
        (false, 1, contig_len, 0, m - 1)
    }
}

/// Estimates expected viral genome length and completeness (%) from CheckV's `genome_lengths.tsv`
/// models using CheckV's `1/CV` (capped at 50) weighted completeness over deduplicated viral HMMs
/// with `genomes >= 10` (falling back to `>= 3` when no well-sampled HMM hits) and log-normal
/// skewness correction (`median = mean / sqrt(1 + cv^2)`).
fn estimate_hmm_completeness(
    core_cds: &[AnnotatedCds],
    viral_len_bp: usize,
) -> (Option<f64>, Option<f64>, String) {
    let collect = |min_n: u32| -> Vec<(f64, f64, f64, f64)> {
        let mut seen: HashSet<usize> = HashSet::new();
        let mut out = Vec::new();
        for c in core_cds {
            if c.cat == GeneCat::Viral && c.exp_len_mean > 500.0 && c.exp_len_n >= min_n {
                if c.marker_idx != usize::MAX && !seen.insert(c.marker_idx) {
                    continue;
                }
                let cv = c.exp_len_cv.clamp(0.02, 1.5);
                // Log-normal median de-skewing: right-skewed reference means inflate expected length.
                let eff_len = c.exp_len_mean / (1.0 + cv * cv).sqrt();
                let comp_i = (100.0 * viral_len_bp as f64 / eff_len).clamp(0.0, 100.0);
                let w = (1.0 / cv).min(50.0);
                out.push((eff_len, comp_i, w, cv));
            }
        }
        out
    };

    let mut obs = collect(10);
    if obs.is_empty() {
        obs = collect(3);
    }
    if obs.is_empty() {
        return (None, None, "NA".to_string());
    }

    let total_w: f64 = obs.iter().map(|x| x.2).sum();
    let comp = (obs.iter().map(|x| x.1 * x.2).sum::<f64>() / total_w.max(1e-9)).clamp(0.0, 100.0);
    // Representative expected length consistent with the weighted completeness estimate.
    obs.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
    let est_len = if comp > 0.0 && comp < 100.0 {
        (100.0 * viral_len_bp as f64) / comp
    } else {
        let half_w = total_w * 0.5;
        let mut acc = 0.0;
        let mut med = obs[0].0;
        for &(len, _, w, _) in &obs {
            acc += w;
            if acc >= half_w {
                med = len;
                break;
            }
        }
        med
    };

    let mean_cv = obs.iter().map(|x| x.3 * x.2).sum::<f64>() / total_w.max(1e-9);
    let method = if obs.len() >= 3 && mean_cv <= 0.25 {
        "HMM-based (high-confidence)"
    } else if obs.len() >= 2 || mean_cv <= 0.35 {
        "HMM-based (medium-confidence)"
    } else {
        "HMM-based (low-confidence)"
    };
    (Some(est_len), Some(comp), method.to_string())
}

/// Runs the `checkv` subcommand with streaming batches across `cfg.threads` worker threads.
pub fn run_checkv(cfg: &CheckvConfig) -> Result<(), String> {
    let mut quality_path = cfg.output.clone();
    let mut contam_path = cfg.contamination_out.clone();
    let mut provirus_fa_path = cfg.provirus_fasta.clone();
    let mut viruses_fa_path: Option<PathBuf> = None;

    if let Some(dir) = &cfg.out_dir {
        if quality_path.as_os_str().is_empty() {
            quality_path = dir.join("quality_summary.tsv");
        }
        if contam_path.is_none() {
            contam_path = Some(dir.join("contamination.tsv"));
        }
        if provirus_fa_path.is_none() {
            provirus_fa_path = Some(dir.join("proviruses.fna"));
        }
        viruses_fa_path = Some(dir.join("viruses.fna"));
    }

    let mut inputs: Vec<&Path> = vec![cfg.input.as_path(), cfg.checkv_db.as_path()];
    if let Some(p) = cfg.faa.as_deref() {
        inputs.push(p);
    }
    if let Some(p) = cfg.circular_ids.as_deref() {
        inputs.push(p);
    }
    let mut outputs: Vec<&Path> = vec![quality_path.as_path()];
    if let Some(p) = contam_path.as_deref() {
        outputs.push(p);
    }
    if let Some(p) = provirus_fa_path.as_deref() {
        outputs.push(p);
    }
    if let Some(p) = viruses_fa_path.as_deref() {
        outputs.push(p);
    }
    validate_io_paths(&inputs, &outputs)?;

    let n_threads = cfg.threads.max(1);
    let t0 = std::time::Instant::now();
    let db = MarkerDb::load_or_build_checkv(&cfg.checkv_db, n_threads)?;
    eprintln!(
        "[mge-scan-rs checkv] loaded CheckV DB ({} HMM profiles, {} cols) in {:.2}s",
        db.len(),
        db.total_residues,
        t0.elapsed().as_secs_f64()
    );

    let faa_map = match &cfg.faa {
        Some(p) => {
            let map = load_proteins_faa(p)?;
            let missing_cnt: usize = map
                .values()
                .flat_map(|v| v.iter())
                .filter(|r| r.start == 0 || r.end == 0)
                .count();
            if missing_cnt > 0 {
                eprintln!(
                    "[mge-scan-rs checkv] warning: {} protein(s) in --faa lack coordinate headers; provirus boundary trimming disabled for affected contigs",
                    missing_cnt
                );
            }
            Some(map)
        }
        None => None,
    };
    let circular_ids = match &cfg.circular_ids {
        Some(p) => Some(load_circular_ids(p)?),
        None => None,
    };
    let mut stream = FastaStream::open(&cfg.input, cfg.min_len)?;

    if let Some(dir) = &cfg.out_dir {
        fs::create_dir_all(dir)
            .map_err(|e| format!("failed to create out-dir {}: {}", dir.display(), e))?;
    }

    if let Some(parent) = quality_path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).map_err(|e| e.to_string())?;
        }
    }
    let mut q_out = BufWriter::with_capacity(
        256 * 1024,
        File::create(&quality_path)
            .map_err(|e| format!("create {}: {}", quality_path.display(), e))?,
    );
    writeln!(
        q_out,
        "contig_id\tcontig_length\tprovirus\tproviral_length\tgene_count\tviral_genes\thost_genes\tcheckv_quality\tmiuvig_quality\tcompleteness\tcompleteness_method\tcontamination\tkmer_freq\ttopology\trepeat_len\texpected_length\tprovirus_coords\tgenetic_code\twarnings"
    )
    .map_err(|e| e.to_string())?;

    let mut contam_out = match &contam_path {
        Some(p) => {
            if let Some(par) = p.parent() {
                if !par.as_os_str().is_empty() {
                    let _ = fs::create_dir_all(par);
                }
            }
            let mut w = BufWriter::new(
                File::create(p).map_err(|e| format!("create {}: {}", p.display(), e))?,
            );
            writeln!(
                w,
                "contig_id\tcontig_length\ttotal_genes\tviral_genes\thost_genes\tprovirus\tproviral_length\thost_length\tregion_coords_bp\tcontamination"
            )
            .map_err(|e| e.to_string())?;
            Some(w)
        }
        None => None,
    };

    let mut prov_fa = match &provirus_fa_path {
        Some(p) => {
            if let Some(par) = p.parent() {
                if !par.as_os_str().is_empty() {
                    let _ = fs::create_dir_all(par);
                }
            }
            Some(BufWriter::new(
                File::create(p).map_err(|e| format!("create {}: {}", p.display(), e))?,
            ))
        }
        None => None,
    };

    let mut vir_fa = match &viruses_fa_path {
        Some(p) => Some(BufWriter::new(
            File::create(p).map_err(|e| format!("create {}: {}", p.display(), e))?,
        )),
        None => None,
    };

    let mut n_complete = 0usize;
    let mut n_high = 0usize;
    let mut n_med = 0usize;
    let mut n_low = 0usize;
    let mut n_nd = 0usize;
    let mut n_prov = 0usize;

    let faa_ref = faa_map.as_ref();
    let circ_ref = circular_ids.as_ref();

    loop {
        let batch = stream.next_batch(256, 16 * 1024 * 1024)?;
        if batch.is_empty() {
            break;
        }
        let results = process_checkv_batch(
            &batch,
            &db,
            faa_ref,
            circ_ref,
            cfg.min_bitscore,
            cfg.max_evalue,
            n_threads,
        );

        for (contig, res) in batch.iter().zip(results.into_iter()) {
            match res.checkv_quality {
                CheckvQuality::Complete => n_complete += 1,
                CheckvQuality::HighQuality => n_high += 1,
                CheckvQuality::MediumQuality => n_med += 1,
                CheckvQuality::LowQuality => n_low += 1,
                CheckvQuality::NotDetermined => n_nd += 1,
            }
            if res.provirus {
                n_prov += 1;
            }
            let comp_str = match res.completeness {
                Some(v) => format!("{:.2}", v),
                None => "NA".to_string(),
            };
            let exp_str = match res.expected_length {
                Some(v) => format!("{:.0}", v),
                None => "NA".to_string(),
            };
            let coords_str = if res.provirus {
                format!("{}-{}", res.provirus_start, res.provirus_end)
            } else {
                "NA".to_string()
            };

            writeln!(
                q_out,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.2}\t{:.2}\t{}\t{}\t{}\t{}\t{}\t{}",
                res.contig_id,
                res.contig_length,
                if res.provirus { "Yes" } else { "No" },
                res.proviral_length,
                res.gene_count,
                res.viral_genes,
                res.host_genes,
                res.checkv_quality.as_str(),
                res.checkv_quality.miuvig_str(),
                comp_str,
                res.completeness_method,
                res.contamination,
                res.kmer_freq,
                res.topology,
                res.repeat_len,
                exp_str,
                coords_str,
                res.genetic_code,
                res.warnings
            )
            .map_err(|e| e.to_string())?;

            if let Some(w) = contam_out.as_mut() {
                writeln!(
                    w,
                    "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.2}",
                    res.contig_id,
                    res.contig_length,
                    res.gene_count,
                    res.viral_genes,
                    res.host_genes,
                    if res.provirus { "Yes" } else { "No" },
                    res.proviral_length,
                    res.contig_length.saturating_sub(res.proviral_length),
                    coords_str,
                    res.contamination
                )
                .map_err(|e| e.to_string())?;
            }

            if res.provirus {
                if let Some(w) = prov_fa.as_mut() {
                    let s = res.provirus_start.saturating_sub(1).min(contig.seq.len());
                    let e = res.provirus_end.min(contig.seq.len());
                    if e > s {
                        let hdr = format!(
                            "{}_1 {}-{}/{}",
                            res.contig_id, res.provirus_start, res.provirus_end, res.contig_length
                        );
                        write_fasta_record(w, &hdr, &contig.seq[s..e])
                            .map_err(|err| err.to_string())?;
                    }
                }
            } else if res.viral_genes >= 1 {
                if let Some(w) = vir_fa.as_mut() {
                    write_fasta_record(w, &res.contig_id, &contig.seq)
                        .map_err(|err| err.to_string())?;
                }
            }
        }
    }

    q_out.flush().map_err(|e| e.to_string())?;
    if let Some(mut w) = contam_out {
        w.flush().map_err(|e| e.to_string())?;
    }
    if let Some(mut w) = prov_fa {
        w.flush().map_err(|e| e.to_string())?;
    }
    if let Some(mut w) = vir_fa {
        w.flush().map_err(|e| e.to_string())?;
    }

    eprintln!(
        "[mge-scan-rs checkv] contigs={} Complete={} High={} Medium={} Low={} Not-determined={} proviruses_trimmed={}",
        stream.total_kept, n_complete, n_high, n_med, n_low, n_nd, n_prov
    );
    Ok(())
}

fn process_checkv_batch(
    batch: &[Contig],
    db: &MarkerDb,
    faa: Option<&HashMap<String, Vec<ProteinRecord>>>,
    circular_ids: Option<&HashSet<String>>,
    min_bitscore: f64,
    max_evalue: f64,
    n_threads: usize,
) -> Vec<CheckvResult> {
    let n_markers = db.len();
    if n_threads <= 1 || batch.len() < 4 {
        let mut ws = SearchWorkspace::new(n_markers);
        return batch
            .iter()
            .map(|c| {
                let prots = faa.and_then(|m| m.get(&c.id)).map(|v| v.as_slice());
                let is_circ = circular_ids.map(|s| s.contains(&c.id)).unwrap_or(false);
                evaluate_checkv_contig(c, db, prots, is_circ, min_bitscore, max_evalue, &mut ws)
            })
            .collect();
    }

    let chunk_size = (batch.len() + n_threads - 1) / n_threads;
    let mut out: Vec<Vec<CheckvResult>> =
        vec![Vec::new(); (batch.len() + chunk_size - 1) / chunk_size];

    std::thread::scope(|s| {
        for (chunk, slot) in batch.chunks(chunk_size).zip(out.iter_mut()) {
            s.spawn(move || {
                let mut ws = SearchWorkspace::new(n_markers);
                *slot = chunk
                    .iter()
                    .map(|c| {
                        let prots = faa.and_then(|m| m.get(&c.id)).map(|v| v.as_slice());
                        let is_circ = circular_ids.map(|s| s.contains(&c.id)).unwrap_or(false);
                        evaluate_checkv_contig(
                            c,
                            db,
                            prots,
                            is_circ,
                            min_bitscore,
                            max_evalue,
                            &mut ws,
                        )
                    })
                    .collect();
            });
        }
    });

    out.into_iter().flatten().collect()
}
