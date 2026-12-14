use std::collections::{BTreeMap, HashMap};
use std::fs::{self, File};
use std::io::{self, BufWriter, Write};
use std::path::Path;
use std::sync::{Arc, Mutex};
use std::thread;

use crate::bam::{
    AlignHeader, AlignRecord, AlignSource, BaiIndex, BamReader, ReadRecordStatus, CIGAR_D,
    CIGAR_EQ, CIGAR_H, CIGAR_I, CIGAR_M, CIGAR_N, CIGAR_P, CIGAR_S, CIGAR_X,
};
use crate::fasta::FastaContig;

/// Configuration parameters for SNV calling and strain-heterogeneity profiling.
#[derive(Clone, Debug)]
pub struct ProfileConfig {
    pub min_depth: usize,
    pub min_minor_count: usize,
    pub min_vaf: f64,
    pub min_baseq: u8,
    pub min_mapq: u8,
    pub min_poly_snv_kb: f64,
    pub threads: usize,
    pub only_binned: bool,
}

impl Default for ProfileConfig {
    fn default() -> Self {
        Self {
            min_depth: 10,
            min_minor_count: 3,
            min_vaf: 0.05,
            min_baseq: 20,
            min_mapq: 10,
            min_poly_snv_kb: 2.5,
            threads: 2,
            only_binned: false,
        }
    }
}

/// Strain heterogeneity classification for a contig or MAG bin.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum StrainCall {
    Clonal,
    TwoStrain,
    MultiStrain,
}

impl StrainCall {
    pub fn as_str(&self) -> &'static str {
        match self {
            StrainCall::Clonal => "clonal",
            StrainCall::TwoStrain => "2_strain",
            StrainCall::MultiStrain => "multi_strain",
        }
    }
}

/// Single biallelic SNV record (0-based `pos` internally, written 1-based in TSV).
#[derive(Clone, Debug)]
pub struct SnvRecord {
    pub contig: String,
    pub ref_id: usize,
    /// 0-based reference position.
    pub pos: usize,
    pub ref_base: u8,
    pub major_base: u8,
    pub minor_base: u8,
    pub depth: u32,
    pub minor_count: u32,
    pub vaf: f64,
    pub pi: f64,
}

/// Per-contig SNV and strain heterogeneity summary.
#[derive(Clone, Debug)]
pub struct ContigProfile {
    pub contig: String,
    pub bin: String,
    pub length: usize,
    pub covered_bp: u64,
    pub mean_depth: f64,
    pub depth_sum: u64,
    pub pi_sum: f64,
    pub pi: f64,
    pub snv_count: u64,
    pub multiallelic_snv_count: u64,
    pub snv_per_kb: f64,
    pub vaf_hist: [u64; 10],
    pub vaf_sum: f64,
    pub vaf_sq_sum: f64,
    pub inv_depth_sum: f64,
    pub mean_vaf: f64,
    pub vaf_std: f64,
    pub dominant_vaf_mode: f64,
    pub n_vaf_modes: usize,
    pub vaf_overdispersion: f64,
    pub strain_call: StrainCall,
}

/// Aggregated per-bin strain heterogeneity summary.
#[derive(Clone, Debug)]
pub struct BinProfile {
    pub bin: String,
    pub n_contigs: usize,
    pub total_bp: u64,
    pub covered_bp: u64,
    pub breadth: f64,
    pub mean_depth: f64,
    pub pi: f64,
    pub snv_count: u64,
    pub multiallelic_snv_count: u64,
    pub snv_per_kb: f64,
    pub vaf_hist: [u64; 10],
    pub mean_vaf: f64,
    pub vaf_std: f64,
    pub dominant_vaf_mode: f64,
    pub n_vaf_modes: usize,
    pub vaf_overdispersion: f64,
    pub strain_call: StrainCall,
}

/// Complete profiling result across contigs, bins, and SNV sites.
#[derive(Clone, Debug)]
pub struct ProfileResult {
    pub contigs: Vec<ContigProfile>,
    pub bins: Vec<BinProfile>,
    pub snvs: Vec<SnvRecord>,
    pub reads_processed: u64,
}

/// Converts an ASCII DNA base into an index `0..4` (`A=0, C=1, G=2, T=3`).
#[inline]
pub fn base_to_idx(b: u8) -> Option<usize> {
    match b {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' => Some(3),
        _ => None,
    }
}

/// Converts an index `0..4` back into an uppercase ASCII DNA base.
#[inline]
pub fn idx_to_base(idx: usize) -> u8 {
    const BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];
    BASES[idx & 3]
}

/// Maps a minor allele frequency in `[0.05, 0.50]` into one of 10 uniform bins `0..10`.
#[inline]
pub fn vaf_to_bin(vaf: f64) -> usize {
    if vaf <= 0.05 {
        return 0;
    }
    if vaf >= 0.50 {
        return 9;
    }
    let idx = ((vaf - 0.05) / 0.045).floor() as isize;
    idx.clamp(0, 9) as usize
}

/// Returns the midpoint VAF for histogram bin `b` (`0..10`).
#[inline]
pub fn bin_midpoint(b: usize) -> f64 {
    0.05 + (b as f64 + 0.5) * 0.045
}

/// Accumulates base counts `[A, C, G, T]` for one alignment onto `counts` (length = contig length).
pub fn accumulate_record(
    rec: &AlignRecord,
    ref_seq: &[u8],
    min_baseq: u8,
    counts: &mut [[u32; 4]],
) {
    let ref_len = counts.len().min(ref_seq.len());
    let seq_len = rec.seq.len();
    let check_qual = rec.has_qual && rec.qual.len() == seq_len;

    let mut rpos = rec.pos;
    let mut qpos = 0usize;

    for &raw in &rec.cigar {
        let op = (raw & 0xF) as u8;
        let len = (raw >> 4) as usize;
        match op {
            CIGAR_M | CIGAR_EQ | CIGAR_X => {
                let avail_r = ref_len.saturating_sub(rpos);
                let avail_q = seq_len.saturating_sub(qpos);
                let step = len.min(avail_r).min(avail_q);
                for k in 0..step {
                    if check_qual && rec.qual[qpos + k] < min_baseq {
                        continue;
                    }
                    let mut b = rec.seq[qpos + k];
                    if b == b'=' {
                        b = ref_seq[rpos + k];
                    }
                    if let Some(bi) = base_to_idx(b) {
                        counts[rpos + k][bi] = counts[rpos + k][bi].saturating_add(1);
                    }
                }
                rpos += len;
                qpos += len;
            }
            CIGAR_I | CIGAR_S => {
                qpos += len;
            }
            CIGAR_D | CIGAR_N => {
                rpos += len;
            }
            CIGAR_H | CIGAR_P => {}
            _ => {}
        }
    }
}

/// Counts prominent local modes in the 10-bin VAF histogram (`[0.05..0.50]`).
pub fn analyze_vaf_modes(hist: &[u64; 10]) -> (usize, f64) {
    let total: u64 = hist.iter().sum();
    if total == 0 {
        return (0, 0.0);
    }

    let mut best_bin = 0usize;
    let mut best_cnt = 0u64;
    for (i, &c) in hist.iter().enumerate() {
        if c > best_cnt {
            best_cnt = c;
            best_bin = i;
        }
    }
    let dominant_mode = bin_midpoint(best_bin);

    let min_peak = ((total as f64 * 0.05).ceil() as u64).max(3);

    // Identify local maxima (collapsing equal-height plateaus to their center bin).
    let mut peaks: Vec<(usize, u64)> = Vec::new();
    let mut i = 0usize;
    while i < 10 {
        let mut j = i;
        while j + 1 < 10 && hist[j + 1] == hist[i] {
            j += 1;
        }
        let c = hist[i];
        let left_lower = i == 0 || hist[i - 1] < c;
        let right_lower = j == 9 || hist[j + 1] < c;
        if c >= min_peak && left_lower && right_lower {
            peaks.push(((i + j) / 2, c));
        }
        i = j + 1;
    }

    if peaks.len() <= 1 {
        return (peaks.len().max(1), dominant_mode);
    }

    // Retain peaks separated by a genuine valley (`<= 0.72 * min(p1, p2)`).
    let mut distinct: Vec<(usize, u64)> = vec![peaks[0]];
    for &(idx, cnt) in &peaks[1..] {
        let (prev_idx, prev_cnt) = *distinct.last().unwrap();
        let mut min_valley = u64::MAX;
        for &v in &hist[(prev_idx + 1)..idx] {
            if v < min_valley {
                min_valley = v;
            }
        }
        let smaller = cnt.min(prev_cnt) as f64;
        if (min_valley as f64) <= 0.72 * smaller {
            distinct.push((idx, cnt));
        } else if cnt > prev_cnt {
            *distinct.last_mut().unwrap() = (idx, cnt);
        }
    }

    (distinct.len(), dominant_mode)
}

/// Classifies strain heterogeneity from sufficient VAF statistics and SNV density.
pub fn classify_strain(
    covered_bp: u64,
    snv_count: u64,
    multiallelic_snv_count: u64,
    vaf_hist: &[u64; 10],
    vaf_sum: f64,
    vaf_sq_sum: f64,
    inv_depth_sum: f64,
    min_poly_snv_kb: f64,
    min_poly_snvs: u64,
) -> (f64, f64, f64, usize, f64, StrainCall) {
    let snv_per_kb = if covered_bp > 0 {
        (snv_count as f64) * 1000.0 / (covered_bp as f64)
    } else {
        0.0
    };
    let (mean_vaf, vaf_std, overdisp) = if snv_count > 0 {
        let n = snv_count as f64;
        let mv = vaf_sum / n;
        let obs_var = (vaf_sq_sum / n - mv * mv).max(0.0);
        let exp_var = (mv * (1.0 - mv) * (inv_depth_sum / n)).max(1e-6);
        (mv, obs_var.sqrt(), obs_var / exp_var)
    } else {
        (0.0, 0.0, 0.0)
    };
    let (n_modes, dom_mode) = analyze_vaf_modes(vaf_hist);
    let hist_total: u64 = vaf_hist.iter().sum();

    // Detect steeply decaying low-VAF sequencing-error tails (typical of noisy long-read platforms)
    // where >55% of variants pile into the 0.05-0.095 floor with no interior strain mode.
    let is_error_tail = n_modes == 1
        && dom_mode < 0.095
        && hist_total > 0
        && (vaf_hist[0] as f64 / hist_total as f64) >= 0.55
        && vaf_hist[0] > vaf_hist[1].saturating_mul(2)
        && vaf_hist[1] > vaf_hist[2]
        && vaf_hist[2] > vaf_hist[3];

    let call = if covered_bp == 0
        || snv_count < min_poly_snvs
        || snv_per_kb < min_poly_snv_kb
        || is_error_tail
    {
        StrainCall::Clonal
    } else {
        let total_var = snv_count + multiallelic_snv_count;
        let multi_frac = if total_var > 0 {
            multiallelic_snv_count as f64 / total_var as f64
        } else {
            0.0
        };
        if n_modes >= 2
            || (overdisp >= 2.8 && vaf_std >= 0.065)
            || (multiallelic_snv_count >= 5 && multi_frac >= 0.03)
        {
            StrainCall::MultiStrain
        } else {
            StrainCall::TwoStrain
        }
    };

    (mean_vaf, vaf_std, dom_mode, n_modes, overdisp, call)
}

/// Evaluates a contig's pileup buffer to emit its `ContigProfile` and biallelic `SnvRecord`s.
pub fn finalize_contig_pileup(
    contig_name: &str,
    ref_id: usize,
    bin_name: &str,
    ref_seq: &[u8],
    counts: &[[u32; 4]],
    cfg: &ProfileConfig,
    collect_snvs: bool,
) -> (ContigProfile, Vec<SnvRecord>) {
    let length = ref_seq.len();
    let mut covered_bp = 0u64;
    let mut depth_sum = 0u64;
    let mut pi_sum = 0.0f64;
    let mut snv_count = 0u64;
    let mut multiallelic_snv_count = 0u64;
    let mut vaf_hist = [0u64; 10];
    let mut vaf_sum = 0.0f64;
    let mut vaf_sq_sum = 0.0f64;
    let mut inv_depth_sum = 0.0f64;
    let mut snvs = Vec::new();

    for (pos, c) in counts.iter().enumerate().take(length) {
        let d = (c[0] as u64) + (c[1] as u64) + (c[2] as u64) + (c[3] as u64);
        depth_sum += d;
        if (d as usize) < cfg.min_depth {
            continue;
        }
        covered_bp += 1;

        let df = d as f64;
        let p0 = c[0] as f64 / df;
        let p1 = c[1] as f64 / df;
        let p2 = c[2] as f64 / df;
        let p3 = c[3] as f64 / df;
        let pi = (1.0 - (p0 * p0 + p1 * p1 + p2 * p2 + p3 * p3)).max(0.0);
        pi_sum += pi;

        // Sort top 3 alleles without allocating.
        let mut ranked = [(c[0], 0usize), (c[1], 1), (c[2], 2), (c[3], 3)];
        ranked.sort_unstable_by(|a, b| b.0.cmp(&a.0).then_with(|| a.1.cmp(&b.1)));

        let minor_cnt = ranked[1].0 as usize;
        if minor_cnt >= cfg.min_minor_count {
            let vaf = minor_cnt as f64 / df;
            if vaf >= cfg.min_vaf {
                let third_cnt = ranked[2].0 as usize;
                let third_vaf = third_cnt as f64 / df;
                if third_cnt >= cfg.min_minor_count && third_vaf >= cfg.min_vaf {
                    multiallelic_snv_count += 1;
                } else {
                    snv_count += 1;
                    vaf_hist[vaf_to_bin(vaf)] += 1;
                    vaf_sum += vaf;
                    vaf_sq_sum += vaf * vaf;
                    inv_depth_sum += 1.0 / df;
                    if collect_snvs {
                        snvs.push(SnvRecord {
                            contig: contig_name.to_string(),
                            ref_id,
                            pos,
                            ref_base: ref_seq[pos],
                            major_base: idx_to_base(ranked[0].1),
                            minor_base: idx_to_base(ranked[1].1),
                            depth: d as u32,
                            minor_count: ranked[1].0,
                            vaf,
                            pi,
                        });
                    }
                }
            }
        }
    }

    let mean_depth = if length > 0 {
        depth_sum as f64 / length as f64
    } else {
        0.0
    };
    let pi = if covered_bp > 0 {
        pi_sum / covered_bp as f64
    } else {
        0.0
    };
    let snv_per_kb = if covered_bp > 0 {
        snv_count as f64 * 1000.0 / covered_bp as f64
    } else {
        0.0
    };
    let (mean_vaf, vaf_std, dominant_vaf_mode, n_vaf_modes, vaf_overdispersion, strain_call) =
        classify_strain(
            covered_bp,
            snv_count,
            multiallelic_snv_count,
            &vaf_hist,
            vaf_sum,
            vaf_sq_sum,
            inv_depth_sum,
            cfg.min_poly_snv_kb,
            5,
        );

    let profile = ContigProfile {
        contig: contig_name.to_string(),
        bin: bin_name.to_string(),
        length,
        covered_bp,
        mean_depth,
        depth_sum,
        pi_sum,
        pi,
        snv_count,
        multiallelic_snv_count,
        snv_per_kb,
        vaf_hist,
        vaf_sum,
        vaf_sq_sum,
        inv_depth_sum,
        mean_vaf,
        vaf_std,
        dominant_vaf_mode,
        n_vaf_modes,
        vaf_overdispersion,
        strain_call,
    };

    (profile, snvs)
}

/// Aggregates contig profiles into per-bin strain profiles.
pub fn aggregate_bins(contigs: &[ContigProfile], cfg: &ProfileConfig) -> Vec<BinProfile> {
    struct Acc {
        n_contigs: usize,
        total_bp: u64,
        covered_bp: u64,
        depth_sum: u64,
        pi_sum: f64,
        snv_count: u64,
        multiallelic_snv_count: u64,
        vaf_hist: [u64; 10],
        vaf_sum: f64,
        vaf_sq_sum: f64,
        inv_depth_sum: f64,
    }

    let mut groups: BTreeMap<String, Acc> = BTreeMap::new();
    for c in contigs {
        if c.bin.is_empty() || c.bin == "unbinned" {
            continue;
        }
        let e = groups.entry(c.bin.clone()).or_insert_with(|| Acc {
            n_contigs: 0,
            total_bp: 0,
            covered_bp: 0,
            depth_sum: 0,
            pi_sum: 0.0,
            snv_count: 0,
            multiallelic_snv_count: 0,
            vaf_hist: [0; 10],
            vaf_sum: 0.0,
            vaf_sq_sum: 0.0,
            inv_depth_sum: 0.0,
        });
        e.n_contigs += 1;
        e.total_bp += c.length as u64;
        e.covered_bp += c.covered_bp;
        e.depth_sum += c.depth_sum;
        e.pi_sum += c.pi_sum;
        e.snv_count += c.snv_count;
        e.multiallelic_snv_count += c.multiallelic_snv_count;
        for b in 0..10 {
            e.vaf_hist[b] += c.vaf_hist[b];
        }
        e.vaf_sum += c.vaf_sum;
        e.vaf_sq_sum += c.vaf_sq_sum;
        e.inv_depth_sum += c.inv_depth_sum;
    }

    let mut bins = Vec::with_capacity(groups.len());
    for (bin, a) in groups {
        let breadth = if a.total_bp > 0 {
            a.covered_bp as f64 / a.total_bp as f64
        } else {
            0.0
        };
        let mean_depth = if a.total_bp > 0 {
            a.depth_sum as f64 / a.total_bp as f64
        } else {
            0.0
        };
        let pi = if a.covered_bp > 0 {
            a.pi_sum / a.covered_bp as f64
        } else {
            0.0
        };
        let snv_per_kb = if a.covered_bp > 0 {
            a.snv_count as f64 * 1000.0 / a.covered_bp as f64
        } else {
            0.0
        };
        let (mean_vaf, vaf_std, dominant_vaf_mode, n_vaf_modes, vaf_overdispersion, strain_call) =
            classify_strain(
                a.covered_bp,
                a.snv_count,
                a.multiallelic_snv_count,
                &a.vaf_hist,
                a.vaf_sum,
                a.vaf_sq_sum,
                a.inv_depth_sum,
                cfg.min_poly_snv_kb,
                10,
            );
        bins.push(BinProfile {
            bin,
            n_contigs: a.n_contigs,
            total_bp: a.total_bp,
            covered_bp: a.covered_bp,
            breadth,
            mean_depth,
            pi,
            snv_count: a.snv_count,
            multiallelic_snv_count: a.multiallelic_snv_count,
            snv_per_kb,
            vaf_hist: a.vaf_hist,
            mean_vaf,
            vaf_std,
            dominant_vaf_mode,
            n_vaf_modes,
            vaf_overdispersion,
            strain_call,
        });
    }

    bins
}

/// Runs full SNV and strain-heterogeneity profiling from a BAM/SAM alignment file and FASTA assembly.
pub fn run_profile(
    bam_path: &Path,
    fasta_contigs: &[FastaContig],
    bins_map: &HashMap<String, String>,
    cfg: &ProfileConfig,
) -> io::Result<ProfileResult> {
    let mut source = AlignSource::open(bam_path, cfg.threads)?;
    let header = source.header().clone();
    let n_refs = header.refs.len();

    // Map BAM ref_id -> index into fasta_contigs.
    let mut ref_to_fasta: Vec<Option<usize>> = vec![None; n_refs];
    let mut target_mask = vec![false; n_refs];
    let mut target_ref_ids: Vec<usize> = Vec::new();
    let mut unmapped_fasta_indices: Vec<usize> = Vec::new();

    for (fi, fc) in fasta_contigs.iter().enumerate() {
        if cfg.only_binned && !bins_map.is_empty() && !bins_map.contains_key(&fc.name) {
            continue;
        }
        if let Some(&rid) = header.name_to_id.get(&fc.name) {
            ref_to_fasta[rid] = Some(fi);
            target_mask[rid] = true;
            target_ref_ids.push(rid);
        } else {
            unmapped_fasta_indices.push(fi);
        }
    }
    target_ref_ids.sort_unstable();

    // Use BAI random-access when `.bai` exists and either targeting a subset or running multi-threaded.
    let bai_opt = if source.is_bam() {
        BaiIndex::load_for_bam(bam_path)
    } else {
        None
    };

    let use_bai = bai_opt.as_ref().is_some_and(|bai| {
        header.coordinate_sorted
            && bai.ref_min_voffset.len() == n_refs
            && (target_ref_ids.len() * 2 < n_refs || (cfg.threads > 1 && target_ref_ids.len() >= 2))
    });

    let (mut contig_profiles, mut all_snvs, reads_processed) = if use_bai {
        drop(source);
        profile_with_bai(
            bam_path,
            &header,
            bai_opt.as_ref().unwrap(),
            fasta_contigs,
            &ref_to_fasta,
            &target_ref_ids,
            bins_map,
            cfg,
        )?
    } else {
        profile_streaming(
            &mut source,
            fasta_contigs,
            &ref_to_fasta,
            &target_mask,
            &target_ref_ids,
            bins_map,
            cfg,
        )?
    };

    // Add zero-coverage profiles for FASTA contigs absent from the BAM header.
    for fi in unmapped_fasta_indices {
        let fc = &fasta_contigs[fi];
        let bin = bins_map
            .get(&fc.name)
            .cloned()
            .unwrap_or_else(|| "unbinned".to_string());
        let empty: Vec<[u32; 4]> = Vec::new();
        let (prof, _) = finalize_contig_pileup(&fc.name, usize::MAX, &bin, &fc.seq, &empty, cfg, false);
        contig_profiles.push(prof);
    }

    // Sort outputs deterministically by FASTA order.
    let fasta_order: HashMap<&str, usize> = fasta_contigs
        .iter()
        .enumerate()
        .map(|(i, c)| (c.name.as_str(), i))
        .collect();
    contig_profiles.sort_by_key(|p| {
        fasta_order
            .get(p.contig.as_str())
            .copied()
            .unwrap_or(usize::MAX)
    });
    all_snvs.sort_by(|a, b| {
        let oa = fasta_order
            .get(a.contig.as_str())
            .copied()
            .unwrap_or(usize::MAX);
        let ob = fasta_order
            .get(b.contig.as_str())
            .copied()
            .unwrap_or(usize::MAX);
        oa.cmp(&ob).then_with(|| a.pos.cmp(&b.pos))
    });

    let bins = aggregate_bins(&contig_profiles, cfg);

    Ok(ProfileResult {
        contigs: contig_profiles,
        bins,
        snvs: all_snvs,
        reads_processed,
    })
}

fn profile_with_bai(
    bam_path: &Path,
    header: &AlignHeader,
    bai: &BaiIndex,
    fasta_contigs: &[FastaContig],
    ref_to_fasta: &[Option<usize>],
    target_ref_ids: &[usize],
    bins_map: &HashMap<String, String>,
    cfg: &ProfileConfig,
) -> io::Result<(Vec<ContigProfile>, Vec<SnvRecord>, u64)> {
    let n_workers = cfg.threads.max(1).min(target_ref_ids.len().max(1));
    let queue = Arc::new(Mutex::new(target_ref_ids.to_vec()));
    let results: Arc<Mutex<Vec<(ContigProfile, Vec<SnvRecord>, u64)>>> =
        Arc::new(Mutex::new(Vec::with_capacity(target_ref_ids.len())));
    let first_err: Arc<Mutex<Option<io::Error>>> = Arc::new(Mutex::new(None));

    thread::scope(|scope| {
        for _ in 0..n_workers {
            let queue = Arc::clone(&queue);
            let results = Arc::clone(&results);
            let first_err = Arc::clone(&first_err);
            scope.spawn(move || {
                let mut rec = AlignRecord::default();
                let mut mask = vec![false; header.refs.len()];
                let mut counts: Vec<[u32; 4]> = Vec::new();

                loop {
                    let rid = {
                        let mut q = queue.lock().unwrap();
                        match q.pop() {
                            Some(id) => id,
                            None => break,
                        }
                    };
                    if first_err.lock().unwrap().is_some() {
                        break;
                    }
                    let fi = match ref_to_fasta[rid] {
                        Some(idx) => idx,
                        None => continue,
                    };
                    let fc = &fasta_contigs[fi];
                    let bin = bins_map
                        .get(&fc.name)
                        .map(|s| s.as_str())
                        .unwrap_or("unbinned");

                    let mut local_reads = 0u64;
                    if let Some(voff) = bai.ref_min_voffset[rid] {
                        counts.clear();
                        counts.resize(fc.seq.len(), [0u32; 4]);
                        mask[rid] = true;
                        let reader_res = BamReader::open_at_voffset(bam_path, header.clone(), voff);
                        let mut reader = match reader_res {
                            Ok(r) => r,
                            Err(e) => {
                                *first_err.lock().unwrap() = Some(e);
                                mask[rid] = false;
                                break;
                            }
                        };
                        let mut seen_target = false;
                        loop {
                            match reader.read_next(cfg.min_mapq, &mask, &mut rec) {
                                Ok(ReadRecordStatus::Record) => {
                                    seen_target = true;
                                    local_reads += 1;
                                    accumulate_record(&rec, &fc.seq, cfg.min_baseq, &mut counts);
                                }
                                Ok(ReadRecordStatus::Filtered { ref_id }) => {
                                    if ref_id < 0 || (ref_id as usize) > rid {
                                        break;
                                    }
                                    if seen_target && (ref_id as usize) != rid {
                                        break;
                                    }
                                }
                                Ok(ReadRecordStatus::Eof) => break,
                                Err(e) => {
                                    *first_err.lock().unwrap() = Some(e);
                                    break;
                                }
                            }
                        }
                        mask[rid] = false;
                        let (prof, snvs) =
                            finalize_contig_pileup(&fc.name, rid, bin, &fc.seq, &counts, cfg, true);
                        results.lock().unwrap().push((prof, snvs, local_reads));
                    } else {
                        let empty: Vec<[u32; 4]> = Vec::new();
                        let (prof, snvs) =
                            finalize_contig_pileup(&fc.name, rid, bin, &fc.seq, &empty, cfg, false);
                        results.lock().unwrap().push((prof, snvs, 0));
                    }
                }
            });
        }
    });

    if let Some(e) = first_err.lock().unwrap().take() {
        return Err(e);
    }

    let mut out_profiles = Vec::with_capacity(target_ref_ids.len());
    let mut out_snvs = Vec::new();
    let mut total_reads = 0u64;
    for (p, mut s, r) in Arc::try_unwrap(results).unwrap().into_inner().unwrap() {
        out_profiles.push(p);
        out_snvs.append(&mut s);
        total_reads += r;
    }

    Ok((out_profiles, out_snvs, total_reads))
}

fn profile_streaming(
    source: &mut AlignSource,
    fasta_contigs: &[FastaContig],
    ref_to_fasta: &[Option<usize>],
    target_mask: &[bool],
    target_ref_ids: &[usize],
    bins_map: &HashMap<String, String>,
    cfg: &ProfileConfig,
) -> io::Result<(Vec<ContigProfile>, Vec<SnvRecord>, u64)> {
    let coord_sorted = source.header().coordinate_sorted;
    let mut rec = AlignRecord::default();
    let mut reads_processed = 0u64;

    if coord_sorted {
        let mut profiles = Vec::with_capacity(target_ref_ids.len());
        let mut all_snvs = Vec::new();
        let mut seen_refs = vec![false; target_mask.len()];
        let mut active_rid: Option<usize> = None;
        let mut counts: Vec<[u32; 4]> = Vec::new();

        loop {
            match source.read_next(cfg.min_mapq, target_mask, &mut rec)? {
                ReadRecordStatus::Record => {
                    reads_processed += 1;
                    let rid = rec.ref_id;
                    if active_rid != Some(rid) {
                        if let Some(prev_rid) = active_rid {
                            if let Some(fi) = ref_to_fasta[prev_rid] {
                                let fc = &fasta_contigs[fi];
                                let bin = bins_map
                                    .get(&fc.name)
                                    .map(|s| s.as_str())
                                    .unwrap_or("unbinned");
                                let (p, mut s) = finalize_contig_pileup(
                                    &fc.name, prev_rid, bin, &fc.seq, &counts, cfg, true,
                                );
                                profiles.push(p);
                                all_snvs.append(&mut s);
                            }
                        }
                        if let Some(fi) = ref_to_fasta[rid] {
                            counts.clear();
                            counts.resize(fasta_contigs[fi].seq.len(), [0u32; 4]);
                            active_rid = Some(rid);
                            seen_refs[rid] = true;
                        }
                    }
                    if let Some(fi) = ref_to_fasta[rid] {
                        accumulate_record(&rec, &fasta_contigs[fi].seq, cfg.min_baseq, &mut counts);
                    }
                }
                ReadRecordStatus::Filtered { .. } => {}
                ReadRecordStatus::Eof => break,
            }
        }

        if let Some(prev_rid) = active_rid {
            if let Some(fi) = ref_to_fasta[prev_rid] {
                let fc = &fasta_contigs[fi];
                let bin = bins_map
                    .get(&fc.name)
                    .map(|s| s.as_str())
                    .unwrap_or("unbinned");
                let (p, mut s) =
                    finalize_contig_pileup(&fc.name, prev_rid, bin, &fc.seq, &counts, cfg, true);
                profiles.push(p);
                all_snvs.append(&mut s);
            }
        }

        // Emit zero-coverage target contigs with no alignments.
        let empty: Vec<[u32; 4]> = Vec::new();
        for &rid in target_ref_ids {
            if !seen_refs[rid] {
                if let Some(fi) = ref_to_fasta[rid] {
                    let fc = &fasta_contigs[fi];
                    let bin = bins_map
                        .get(&fc.name)
                        .map(|s| s.as_str())
                        .unwrap_or("unbinned");
                    let (p, _) =
                        finalize_contig_pileup(&fc.name, rid, bin, &fc.seq, &empty, cfg, false);
                    profiles.push(p);
                }
            }
        }

        Ok((profiles, all_snvs, reads_processed))
    } else {
        // Unsorted BAM/SAM: allocate pileups lazily per observed reference contig.
        let mut pileups: HashMap<usize, Vec<[u32; 4]>> = HashMap::new();
        loop {
            match source.read_next(cfg.min_mapq, target_mask, &mut rec)? {
                ReadRecordStatus::Record => {
                    reads_processed += 1;
                    let rid = rec.ref_id;
                    if let Some(fi) = ref_to_fasta[rid] {
                        let seq = &fasta_contigs[fi].seq;
                        let buf = pileups
                            .entry(rid)
                            .or_insert_with(|| vec![[0u32; 4]; seq.len()]);
                        accumulate_record(&rec, seq, cfg.min_baseq, buf);
                    }
                }
                ReadRecordStatus::Filtered { .. } => {}
                ReadRecordStatus::Eof => break,
            }
        }

        let mut profiles = Vec::with_capacity(target_ref_ids.len());
        let mut all_snvs = Vec::new();
        let empty: Vec<[u32; 4]> = Vec::new();
        for &rid in target_ref_ids {
            if let Some(fi) = ref_to_fasta[rid] {
                let fc = &fasta_contigs[fi];
                let bin = bins_map
                    .get(&fc.name)
                    .map(|s| s.as_str())
                    .unwrap_or("unbinned");
                if let Some(buf) = pileups.remove(&rid) {
                    let (p, mut s) =
                        finalize_contig_pileup(&fc.name, rid, bin, &fc.seq, &buf, cfg, true);
                    profiles.push(p);
                    all_snvs.append(&mut s);
                } else {
                    let (p, _) =
                        finalize_contig_pileup(&fc.name, rid, bin, &fc.seq, &empty, cfg, false);
                    profiles.push(p);
                }
            }
        }
        Ok((profiles, all_snvs, reads_processed))
    }
}

/// Formats a 10-bin VAF histogram as a comma-separated count string.
pub fn format_vaf_hist(hist: &[u64; 10]) -> String {
    format!(
        "{},{},{},{},{},{},{},{},{},{}",
        hist[0], hist[1], hist[2], hist[3], hist[4], hist[5], hist[6], hist[7], hist[8], hist[9]
    )
}

/// Writes `contig_snv_profile.tsv`, `bin_strain_profile.tsv`, and `snvs.tsv` to `outdir`.
pub fn write_profile_outputs(outdir: &Path, result: &ProfileResult) -> io::Result<()> {
    fs::create_dir_all(outdir)?;

    // 1. contig_snv_profile.tsv
    {
        let mut w = BufWriter::new(File::create(outdir.join("contig_snv_profile.tsv"))?);
        writeln!(
            w,
            "contig\tbin\tlength\tcovered_bp\tmean_depth\tpi\tsnv_count\tmultiallelic_snvs\tsnv_per_kb\tmean_vaf\tvaf_std\tdominant_vaf_mode\tn_vaf_modes\tvaf_overdispersion\tvaf_hist_10\tstrain_call"
        )?;
        for c in &result.contigs {
            writeln!(
                w,
                "{}\t{}\t{}\t{}\t{:.3}\t{:.6}\t{}\t{}\t{:.4}\t{:.4}\t{:.4}\t{:.4}\t{}\t{:.3}\t{}\t{}",
                c.contig,
                c.bin,
                c.length,
                c.covered_bp,
                c.mean_depth,
                c.pi,
                c.snv_count,
                c.multiallelic_snv_count,
                c.snv_per_kb,
                c.mean_vaf,
                c.vaf_std,
                c.dominant_vaf_mode,
                c.n_vaf_modes,
                c.vaf_overdispersion,
                format_vaf_hist(&c.vaf_hist),
                c.strain_call.as_str(),
            )?;
        }
    }

    // 2. bin_strain_profile.tsv
    {
        let mut w = BufWriter::new(File::create(outdir.join("bin_strain_profile.tsv"))?);
        writeln!(
            w,
            "bin\tn_contigs\ttotal_bp\tcovered_bp\tbreadth\tmean_depth\tpi\tsnv_count\tmultiallelic_snvs\tsnv_per_kb\tmean_vaf\tvaf_std\tdominant_vaf_mode\tn_vaf_modes\tvaf_overdispersion\tvaf_hist_10\tstrain_call"
        )?;
        for b in &result.bins {
            writeln!(
                w,
                "{}\t{}\t{}\t{}\t{:.4}\t{:.3}\t{:.6}\t{}\t{}\t{:.4}\t{:.4}\t{:.4}\t{:.4}\t{}\t{:.3}\t{}\t{}",
                b.bin,
                b.n_contigs,
                b.total_bp,
                b.covered_bp,
                b.breadth,
                b.mean_depth,
                b.pi,
                b.snv_count,
                b.multiallelic_snv_count,
                b.snv_per_kb,
                b.mean_vaf,
                b.vaf_std,
                b.dominant_vaf_mode,
                b.n_vaf_modes,
                b.vaf_overdispersion,
                format_vaf_hist(&b.vaf_hist),
                b.strain_call.as_str(),
            )?;
        }
    }

    // 3. snvs.tsv (exact required columns: contig pos ref major minor depth minor_count vaf pi)
    {
        let mut w = BufWriter::new(File::create(outdir.join("snvs.tsv"))?);
        writeln!(w, "contig\tpos\tref\tmajor\tminor\tdepth\tminor_count\tvaf\tpi")?;
        for s in &result.snvs {
            writeln!(
                w,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{:.6}",
                s.contig,
                s.pos + 1,
                s.ref_base as char,
                s.major_base as char,
                s.minor_base as char,
                s.depth,
                s.minor_count,
                s.vaf,
                s.pi,
            )?;
        }
    }

    Ok(())
}
