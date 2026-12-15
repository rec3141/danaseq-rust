use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};

use crate::annotation::{Annotation, Strand};
use crate::bam::{AlignReader, AlignRecord, CigarMode, DecodeOptions};

/// Strand-specificity mode matching `featureCounts -s`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StrandMode {
    /// `-s 0`: unstranded.
    Unstranded = 0,
    /// `-s 1`: stranded (forward; R1 sense, R2 antisense).
    Forward = 1,
    /// `-s 2`: reverse-stranded (R1 antisense, R2 sense).
    Reverse = 2,
}

impl StrandMode {
    pub fn from_u8(v: u8) -> Option<Self> {
        match v {
            0 => Some(StrandMode::Unstranded),
            1 => Some(StrandMode::Forward),
            2 => Some(StrandMode::Reverse),
            _ => None,
        }
    }

    /// Returns the required feature strand for a read alignment, or `None` when unstranded.
    #[inline]
    pub fn required_feature_strand(self, is_reverse: bool, is_read2: bool) -> Option<Strand> {
        match self {
            StrandMode::Unstranded => None,
            StrandMode::Forward => {
                // R1 matches read strand; R2 is opposite to read strand.
                let plus = if is_read2 { is_reverse } else { !is_reverse };
                Some(if plus { Strand::Plus } else { Strand::Minus })
            }
            StrandMode::Reverse => {
                // R1 is opposite to read strand; R2 matches read strand.
                let plus = if is_read2 { !is_reverse } else { is_reverse };
                Some(if plus { Strand::Plus } else { Strand::Minus })
            }
        }
    }
}

/// Configuration for feature quantification (`count` mode).
#[derive(Debug, Clone)]
pub struct CountConfig {
    pub paired: bool,
    pub strand_mode: StrandMode,
    pub min_overlap: u32,
    pub min_mapq: u8,
    pub count_multi_mapping: bool,
    pub allow_multi_overlap: bool,
    pub largest_overlap: bool,
    pub fraction: bool,
    pub primary_only: bool,
    pub require_both_ends: bool,
    pub ignore_chimeric: bool,
    pub min_aligned_frac: f64,
    pub tpm_norm_type: Option<String>,
    pub threads: usize,
}

impl Default for CountConfig {
    fn default() -> Self {
        Self {
            paired: false,
            strand_mode: StrandMode::Unstranded,
            min_overlap: 1,
            min_mapq: 0,
            count_multi_mapping: false,
            allow_multi_overlap: false,
            largest_overlap: false,
            fraction: false,
            primary_only: false,
            require_both_ends: false,
            ignore_chimeric: false,
            min_aligned_frac: 0.0,
            tpm_norm_type: None,
            threads: 2,
        }
    }
}

/// Assignment summary counts for one sample.
#[derive(Debug, Default, Clone)]
pub struct CountSummary {
    pub assigned: u64,
    pub unassigned_unmapped: u64,
    pub unassigned_multi_mapping: u64,
    pub unassigned_no_features: u64,
    pub unassigned_ambiguity: u64,
    pub unassigned_mapping_quality: u64,
    pub unassigned_singleton: u64,
    pub unassigned_chimera: u64,
    pub unassigned_clipped: u64,
}

/// Per-sample quantification results.
#[derive(Debug, Clone)]
pub struct SampleCounts {
    pub sample_name: String,
    pub counts: Vec<f64>,
    pub summary: CountSummary,
    pub contig_counts: Option<Vec<(String, u32, f64)>>,
}

/// Normalized expression matrices across all quantified samples.
#[derive(Debug, Clone)]
pub struct NormalizedMatrices {
    /// `tpm[sample_idx][gene_idx]`
    pub tpm: Vec<Vec<f64>>,
    /// `rpkm[sample_idx][gene_idx]`
    pub rpkm: Vec<Vec<f64>>,
    /// `cpm[sample_idx][gene_idx]`
    pub cpm: Vec<Vec<f64>>,
}

/// Computes TPM, RPKM/FPKM, and CPM matrices from raw gene counts and lengths.
pub fn compute_normalizations(
    ann: &Annotation,
    samples: &[SampleCounts],
    tpm_norm_type: Option<&str>,
) -> NormalizedMatrices {
    let n_genes = ann.genes.len();
    let n_samples = samples.len();
    let norm_mask: Option<Vec<bool>> = tpm_norm_type.map(|ftype| {
        ann.genes
            .iter()
            .map(|g| g.feature_type == ftype)
            .collect()
    });

    let mut tpm_all = Vec::with_capacity(n_samples);
    let mut rpkm_all = Vec::with_capacity(n_samples);
    let mut cpm_all = Vec::with_capacity(n_samples);

    for s in samples {
        let mut tpm = vec![0.0f64; n_genes];
        let mut rpkm = vec![0.0f64; n_genes];
        let mut cpm = vec![0.0f64; n_genes];

        let total_counts: f64 = s.counts.iter().sum();
        let mut rpk = vec![0.0f64; n_genes];
        let mut rpk_sum = 0.0f64;

        for i in 0..n_genes {
            let c = s.counts[i];
            let len_bp = ann.genes[i].length.max(1) as f64;
            let len_kb = len_bp / 1000.0;
            let r = c / len_kb;
            rpk[i] = r;
            let in_denom = match &norm_mask {
                Some(mask) => mask[i],
                None => true,
            };
            if in_denom {
                rpk_sum += r;
            }
        }

        if rpk_sum > 0.0 {
            let scale = 1e6 / rpk_sum;
            for i in 0..n_genes {
                tpm[i] = rpk[i] * scale;
            }
        }

        if total_counts > 0.0 {
            let cpm_scale = 1e6 / total_counts;
            let rpkm_scale = 1e9 / total_counts;
            for i in 0..n_genes {
                let c = s.counts[i];
                let len_bp = ann.genes[i].length.max(1) as f64;
                cpm[i] = c * cpm_scale;
                rpkm[i] = c * rpkm_scale / len_bp;
            }
        }

        tpm_all.push(tpm);
        rpkm_all.push(rpkm);
        cpm_all.push(cpm);
    }

    NormalizedMatrices {
        tpm: tpm_all,
        rpkm: rpkm_all,
        cpm: cpm_all,
    }
}

struct PendingMate {
    ref_id: i32,
    mapq: u8,
    nh: u32,
    required_strand: Option<Strand>,
    blocks: Vec<(u32, u32)>,
    clipped_fail: bool,
}

#[derive(Hash, PartialEq, Eq)]
struct SecondaryPairKey {
    qname: Box<[u8]>,
    a: (i32, i32),
    b: (i32, i32),
}

impl SecondaryPairKey {
    fn new(qname: &[u8], r1: i32, p1: i32, r2: i32, p2: i32) -> Self {
        let k1 = (r1, p1);
        let k2 = (r2, p2);
        let (a, b) = if k1 <= k2 { (k1, k2) } else { (k2, k1) };
        Self {
            qname: qname.to_vec().into_boxed_slice(),
            a,
            b,
        }
    }
}

/// Derives a clean sample label from an input BAM/SAM path.
pub fn sample_name_from_path(path: &Path) -> String {
    let fname = path
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("sample");
    for suffix in &[".sorted.bam", ".bam", ".sam.gz", ".sam"] {
        if let Some(stem) = fname.strip_suffix(suffix) {
            if !stem.is_empty() {
                return stem.to_string();
            }
        }
    }
    fname.to_string()
}

/// Quantifies one or more BAM/SAM files in parallel against `ann`.
pub fn count_bams(
    ann: &Annotation,
    bam_paths: &[PathBuf],
    sample_names: Option<&[String]>,
    cfg: &CountConfig,
    emit_contig_counts: bool,
) -> io::Result<Vec<SampleCounts>> {
    let n_bams = bam_paths.len();
    if n_bams == 0 {
        return Ok(Vec::new());
    }

    let names: Vec<String> = match sample_names {
        Some(custom) if custom.len() == n_bams => custom.to_vec(),
        _ => bam_paths.iter().map(|p| sample_name_from_path(p)).collect(),
    };

    let jobs = cfg.threads.max(1).min(n_bams);
    let bgzf_threads = (cfg.threads.max(1) / jobs).max(1);

    if jobs == 1 {
        let mut results = Vec::with_capacity(n_bams);
        for (i, path) in bam_paths.iter().enumerate() {
            results.push(count_single_bam(
                ann,
                path,
                &names[i],
                cfg,
                bgzf_threads,
                emit_contig_counts,
            )?);
        }
        return Ok(results);
    }

    let next_idx = AtomicUsize::new(0);
    let mut slots: Vec<Option<io::Result<SampleCounts>>> = (0..n_bams).map(|_| None).collect();

    std::thread::scope(|s| {
        let mut handles = Vec::with_capacity(jobs);
        for _ in 0..jobs {
            let next_ref = &next_idx;
            let names_ref = &names;
            handles.push(s.spawn(move || {
                let mut local = Vec::new();
                loop {
                    let idx = next_ref.fetch_add(1, Ordering::Relaxed);
                    if idx >= n_bams {
                        break;
                    }
                    let res = count_single_bam(
                        ann,
                        &bam_paths[idx],
                        &names_ref[idx],
                        cfg,
                        bgzf_threads,
                        emit_contig_counts,
                    );
                    local.push((idx, res));
                }
                local
            }));
        }
        for h in handles {
            let local = h.join().expect("worker thread panicked");
            for (idx, res) in local {
                slots[idx] = Some(res);
            }
        }
    });

    let mut results = Vec::with_capacity(n_bams);
    for slot in slots {
        results.push(slot.expect("missing sample result")?);
    }
    Ok(results)
}

/// Quantifies a single BAM or SAM file against `ann`.
pub fn count_single_bam(
    ann: &Annotation,
    bam_path: &Path,
    sample_name: &str,
    cfg: &CountConfig,
    bgzf_threads: usize,
    emit_contig_counts: bool,
) -> io::Result<SampleCounts> {
    let mut reader = AlignReader::open(bam_path, bgzf_threads)?;
    let bam_contigs = reader.header().contigs.clone();
    let n_bam_contigs = bam_contigs.len();

    // Map BAM ref_id -> Option<annotation contig_id>.
    let ref_to_ann: Vec<Option<usize>> = bam_contigs
        .iter()
        .map(|c| ann.contig_name_to_id.get(&c.name).copied())
        .collect();

    let mut counts = vec![0.0f64; ann.genes.len()];
    let mut contig_counts_vec = if emit_contig_counts {
        vec![0.0f64; n_bam_contigs]
    } else {
        Vec::new()
    };
    let mut summary = CountSummary::default();

    let decode_opts = DecodeOptions {
        need_qname: cfg.paired,
        need_nh: true,
        cigar_mode: CigarMode::SplitOnSkip,
    };

    let mut rec = AlignRecord::default();
    let mut pending_primary: HashMap<Box<[u8]>, PendingMate> = HashMap::new();
    let mut pending_secondary: HashMap<SecondaryPairKey, PendingMate> = HashMap::new();

    // Sweep-line state per active BAM contig for fast sorted queries.
    let mut cur_sweep_ref: i32 = -2;
    let mut sweep_cursor: usize = 0;
    let mut sweep_last_start: u32 = 0;

    let mut raw_hits: Vec<(u32, u32)> = Vec::with_capacity(16);
    let mut agg_hits: Vec<(u32, u32)> = Vec::with_capacity(8);
    let mut merged_blocks: Vec<(u32, u32)> = Vec::with_capacity(8);

    while reader.next_record(decode_opts, &mut rec)? {
        if rec.is_supplementary() {
            continue;
        }

        if rec.is_unmapped() {
            if !rec.is_secondary() {
                if cfg.paired && rec.is_paired() {
                    // Count an unmapped pair once (when both ends are unmapped, count R1 only).
                    if rec.is_mate_unmapped() && (rec.is_read1() || !rec.is_read2()) {
                        summary.unassigned_unmapped += 1;
                    }
                } else {
                    summary.unassigned_unmapped += 1;
                }
            }
            continue;
        }

        if rec.is_secondary() {
            if cfg.primary_only {
                continue;
            }
            if !cfg.count_multi_mapping {
                if !cfg.paired || !rec.is_paired() || rec.is_mate_unmapped() || rec.is_read1() {
                    summary.unassigned_multi_mapping += 1;
                }
                continue;
            }
        }

        let clipped_fail = cfg.min_aligned_frac > 0.0
            && rec.query_len > 0
            && (rec.soft_clipped as f64) > (1.0 - cfg.min_aligned_frac) * (rec.query_len as f64);

        let nh = rec.nh.unwrap_or(1);

        if !cfg.paired || !rec.is_paired() {
            // Single-end read assignment.
            if clipped_fail {
                summary.unassigned_clipped += 1;
                continue;
            }
            if !cfg.count_multi_mapping && nh > 1 {
                summary.unassigned_multi_mapping += 1;
                continue;
            }
            if rec.mapq < cfg.min_mapq {
                summary.unassigned_mapping_quality += 1;
                continue;
            }

            let weight = if cfg.count_multi_mapping && cfg.fraction {
                1.0 / (nh.max(1) as f64)
            } else {
                1.0
            };

            let rid = rec.ref_id;
            if emit_contig_counts && rid >= 0 && (rid as usize) < n_bam_contigs {
                contig_counts_vec[rid as usize] += weight;
            }

            if rid != cur_sweep_ref {
                cur_sweep_ref = rid;
                sweep_cursor = 0;
                sweep_last_start = 0;
            }

            let req_strand = cfg
                .strand_mode
                .required_feature_strand(rec.is_reverse(), false);

            raw_hits.clear();
            if rid >= 0 && (rid as usize) < ref_to_ann.len() {
                if let Some(ann_cid) = ref_to_ann[rid as usize] {
                    let cidx = &ann.contig_indices[ann_cid];
                    if !cidx.is_empty() {
                        for &(bs, be) in &rec.blocks {
                            cidx.query_overlaps_sweep(
                                &mut sweep_cursor,
                                &mut sweep_last_start,
                                bs,
                                be,
                                req_strand,
                                &mut raw_hits,
                            );
                        }
                    }
                }
            }

            assign_hits(
                &mut raw_hits,
                &mut agg_hits,
                weight,
                cfg,
                &mut counts,
                &mut summary,
            );
            continue;
        }

        // Paired-end mode.
        let req_strand = cfg
            .strand_mode
            .required_feature_strand(rec.is_reverse(), rec.is_read2());

        if rec.is_mate_unmapped() {
            if cfg.require_both_ends {
                summary.unassigned_singleton += 1;
                continue;
            }
            assign_singleton_mate(
                ann,
                &ref_to_ann,
                rec.ref_id,
                rec.mapq,
                nh,
                req_strand,
                &rec.blocks,
                clipped_fail,
                cfg,
                &mut counts,
                &mut summary,
                if emit_contig_counts {
                    Some(&mut contig_counts_vec)
                } else {
                    None
                },
                &mut raw_hits,
                &mut agg_hits,
            );
            continue;
        }

        let mate_opt = if !rec.is_secondary() {
            pending_primary.remove(rec.qname.as_slice())
        } else {
            let key = SecondaryPairKey::new(
                &rec.qname,
                rec.ref_id,
                rec.pos,
                rec.next_ref_id,
                rec.next_pos,
            );
            pending_secondary.remove(&key)
        };

        if let Some(mate) = mate_opt {
            assign_pair(
                ann,
                &ref_to_ann,
                &mate,
                rec.ref_id,
                rec.mapq,
                nh,
                req_strand,
                &rec.blocks,
                clipped_fail,
                cfg,
                &mut counts,
                &mut summary,
                if emit_contig_counts {
                    Some(&mut contig_counts_vec)
                } else {
                    None
                },
                &mut merged_blocks,
                &mut raw_hits,
                &mut agg_hits,
            );
        } else {
            let pm = PendingMate {
                ref_id: rec.ref_id,
                mapq: rec.mapq,
                nh,
                required_strand: req_strand,
                blocks: rec.blocks.clone(),
                clipped_fail,
            };
            if !rec.is_secondary() {
                pending_primary.insert(rec.qname.clone().into_boxed_slice(), pm);
            } else {
                let key = SecondaryPairKey::new(
                    &rec.qname,
                    rec.ref_id,
                    rec.pos,
                    rec.next_ref_id,
                    rec.next_pos,
                );
                pending_secondary.insert(key, pm);
            }
        }
    }

    // Flush any remaining unpaired mates at EOF.
    for (_, mate) in pending_primary.into_iter().chain(
        pending_secondary
            .into_iter()
            .map(|(k, v)| (k.qname, v)),
    ) {
        if cfg.require_both_ends {
            summary.unassigned_singleton += 1;
            continue;
        }
        assign_singleton_mate(
            ann,
            &ref_to_ann,
            mate.ref_id,
            mate.mapq,
            mate.nh,
            mate.required_strand,
            &mate.blocks,
            mate.clipped_fail,
            cfg,
            &mut counts,
            &mut summary,
            if emit_contig_counts {
                Some(&mut contig_counts_vec)
            } else {
                None
            },
            &mut raw_hits,
            &mut agg_hits,
        );
    }

    let contig_counts = if emit_contig_counts {
        Some(
            bam_contigs
                .into_iter()
                .zip(contig_counts_vec)
                .map(|(c, cnt)| (c.name, c.len, cnt))
                .collect(),
        )
    } else {
        None
    };

    Ok(SampleCounts {
        sample_name: sample_name.to_string(),
        counts,
        summary,
        contig_counts,
    })
}

#[allow(clippy::too_many_arguments)]
fn assign_singleton_mate(
    ann: &Annotation,
    ref_to_ann: &[Option<usize>],
    ref_id: i32,
    mapq: u8,
    nh: u32,
    req_strand: Option<Strand>,
    blocks: &[(u32, u32)],
    clipped_fail: bool,
    cfg: &CountConfig,
    counts: &mut [f64],
    summary: &mut CountSummary,
    contig_counts: Option<&mut [f64]>,
    raw_hits: &mut Vec<(u32, u32)>,
    agg_hits: &mut Vec<(u32, u32)>,
) {
    if clipped_fail {
        summary.unassigned_clipped += 1;
        return;
    }
    if !cfg.count_multi_mapping && nh > 1 {
        summary.unassigned_multi_mapping += 1;
        return;
    }
    if mapq < cfg.min_mapq {
        summary.unassigned_mapping_quality += 1;
        return;
    }

    let weight = if cfg.count_multi_mapping && cfg.fraction {
        1.0 / (nh.max(1) as f64)
    } else {
        1.0
    };

    if let Some(cc) = contig_counts {
        if ref_id >= 0 && (ref_id as usize) < cc.len() {
            cc[ref_id as usize] += weight;
        }
    }

    raw_hits.clear();
    if ref_id >= 0 && (ref_id as usize) < ref_to_ann.len() {
        if let Some(ann_cid) = ref_to_ann[ref_id as usize] {
            let cidx = &ann.contig_indices[ann_cid];
            if !cidx.is_empty() {
                for &(bs, be) in blocks {
                    cidx.query_overlaps(bs, be, req_strand, raw_hits);
                }
            }
        }
    }

    assign_hits(raw_hits, agg_hits, weight, cfg, counts, summary);
}

#[allow(clippy::too_many_arguments)]
fn assign_pair(
    ann: &Annotation,
    ref_to_ann: &[Option<usize>],
    m1: &PendingMate,
    r2_ref: i32,
    r2_mapq: u8,
    r2_nh: u32,
    r2_strand: Option<Strand>,
    r2_blocks: &[(u32, u32)],
    r2_clipped_fail: bool,
    cfg: &CountConfig,
    counts: &mut [f64],
    summary: &mut CountSummary,
    contig_counts: Option<&mut [f64]>,
    merged_blocks: &mut Vec<(u32, u32)>,
    raw_hits: &mut Vec<(u32, u32)>,
    agg_hits: &mut Vec<(u32, u32)>,
) {
    if m1.clipped_fail && r2_clipped_fail {
        summary.unassigned_clipped += 1;
        return;
    }
    let pair_nh = m1.nh.max(r2_nh);
    if !cfg.count_multi_mapping && pair_nh > 1 {
        summary.unassigned_multi_mapping += 1;
        return;
    }
    let mapq_ok = if cfg.require_both_ends {
        m1.mapq >= cfg.min_mapq && r2_mapq >= cfg.min_mapq
    } else {
        m1.mapq.max(r2_mapq) >= cfg.min_mapq
    };
    if !mapq_ok {
        summary.unassigned_mapping_quality += 1;
        return;
    }

    if cfg.ignore_chimeric && m1.ref_id != r2_ref {
        summary.unassigned_chimera += 1;
        return;
    }

    let weight = if cfg.count_multi_mapping && cfg.fraction {
        1.0 / (pair_nh.max(1) as f64)
    } else {
        1.0
    };

    if let Some(cc) = contig_counts {
        if m1.ref_id == r2_ref {
            if m1.ref_id >= 0 && (m1.ref_id as usize) < cc.len() {
                cc[m1.ref_id as usize] += weight;
            }
        } else {
            if m1.ref_id >= 0 && (m1.ref_id as usize) < cc.len() {
                cc[m1.ref_id as usize] += weight * 0.5;
            }
            if r2_ref >= 0 && (r2_ref as usize) < cc.len() {
                cc[r2_ref as usize] += weight * 0.5;
            }
        }
    }

    raw_hits.clear();

    // When both mates map to the same contig and expect the same strand, merge their
    // overlapping blocks so shared bases are not double-counted in overlap length.
    if m1.ref_id == r2_ref && m1.required_strand == r2_strand {
        if m1.ref_id >= 0 && (m1.ref_id as usize) < ref_to_ann.len() {
            if let Some(ann_cid) = ref_to_ann[m1.ref_id as usize] {
                let cidx = &ann.contig_indices[ann_cid];
                if !cidx.is_empty() {
                    merged_blocks.clear();
                    if !m1.clipped_fail {
                        merged_blocks.extend_from_slice(&m1.blocks);
                    }
                    if !r2_clipped_fail {
                        merged_blocks.extend_from_slice(r2_blocks);
                    }
                    coalesce_blocks(merged_blocks);
                    for &(bs, be) in merged_blocks.iter() {
                        cidx.query_overlaps(bs, be, m1.required_strand, raw_hits);
                    }
                }
            }
        }
    } else {
        if !m1.clipped_fail && m1.ref_id >= 0 && (m1.ref_id as usize) < ref_to_ann.len() {
            if let Some(ann_cid) = ref_to_ann[m1.ref_id as usize] {
                let cidx = &ann.contig_indices[ann_cid];
                if !cidx.is_empty() {
                    for &(bs, be) in &m1.blocks {
                        cidx.query_overlaps(bs, be, m1.required_strand, raw_hits);
                    }
                }
            }
        }
        if !r2_clipped_fail && r2_ref >= 0 && (r2_ref as usize) < ref_to_ann.len() {
            if let Some(ann_cid) = ref_to_ann[r2_ref as usize] {
                let cidx = &ann.contig_indices[ann_cid];
                if !cidx.is_empty() {
                    for &(bs, be) in r2_blocks {
                        cidx.query_overlaps(bs, be, r2_strand, raw_hits);
                    }
                }
            }
        }
    }

    assign_pair_hits(
        ann,
        ref_to_ann,
        m1,
        r2_ref,
        r2_strand,
        r2_blocks,
        r2_clipped_fail,
        raw_hits,
        agg_hits,
        weight,
        cfg,
        counts,
        summary,
    );
}

#[inline]
fn mate_overlaps_gene(
    ann: &Annotation,
    ref_to_ann: &[Option<usize>],
    ref_id: i32,
    req_strand: Option<Strand>,
    blocks: &[(u32, u32)],
    gene_idx: u32,
) -> bool {
    if ref_id < 0 || (ref_id as usize) >= ref_to_ann.len() {
        return false;
    }
    let Some(ann_cid) = ref_to_ann[ref_id as usize] else {
        return false;
    };
    let gene = &ann.genes[gene_idx as usize];
    if let Some(req) = req_strand {
        if gene.strand != req {
            return false;
        }
    }
    let ivs = gene.intervals_on(ann_cid);
    for &(bs, be) in blocks {
        for &(is, ie) in ivs {
            if bs < ie && is < be {
                return true;
            }
        }
    }
    false
}

/// Aggregates raw paired-end fragment hits by `gene_idx` and applies `featureCounts` rules.
///
/// When multiple candidate genes overlap a paired-end fragment in default strict mode
/// (`!largest_overlap && !allow_multi_overlap`), resolves ties by counting how many mates (1 or 2)
/// overlap each candidate gene and assigning to the unique gene with the maximum mate votes.
#[allow(clippy::too_many_arguments)]
#[inline]
fn assign_pair_hits(
    ann: &Annotation,
    ref_to_ann: &[Option<usize>],
    m1: &PendingMate,
    r2_ref: i32,
    r2_strand: Option<Strand>,
    r2_blocks: &[(u32, u32)],
    r2_clipped_fail: bool,
    raw_hits: &mut Vec<(u32, u32)>,
    agg_hits: &mut Vec<(u32, u32)>,
    weight: f64,
    cfg: &CountConfig,
    counts: &mut [f64],
    summary: &mut CountSummary,
) {
    if raw_hits.is_empty() {
        summary.unassigned_no_features += 1;
        return;
    }

    aggregate_raw_hits(raw_hits, agg_hits, cfg.min_overlap);

    match agg_hits.len() {
        0 => {
            summary.unassigned_no_features += 1;
        }
        1 => {
            counts[agg_hits[0].0 as usize] += weight;
            summary.assigned += 1;
        }
        _ => {
            if cfg.largest_overlap || cfg.allow_multi_overlap {
                resolve_multi_hits(agg_hits, weight, cfg, counts, summary);
            } else {
                let mut max_votes = 0u8;
                let mut n_max = 0usize;
                let mut winner = 0u32;
                for &(gid, _) in agg_hits.iter() {
                    let v1 = u8::from(
                        !m1.clipped_fail
                            && mate_overlaps_gene(
                                ann,
                                ref_to_ann,
                                m1.ref_id,
                                m1.required_strand,
                                &m1.blocks,
                                gid,
                            ),
                    );
                    let v2 = u8::from(
                        !r2_clipped_fail
                            && mate_overlaps_gene(
                                ann,
                                ref_to_ann,
                                r2_ref,
                                r2_strand,
                                r2_blocks,
                                gid,
                            ),
                    );
                    let votes = v1 + v2;
                    if votes > max_votes {
                        max_votes = votes;
                        n_max = 1;
                        winner = gid;
                    } else if votes == max_votes {
                        n_max += 1;
                    }
                }
                if n_max == 1 && max_votes > 0 {
                    counts[winner as usize] += weight;
                    summary.assigned += 1;
                } else {
                    summary.unassigned_ambiguity += 1;
                }
            }
        }
    }
}

#[inline]
fn coalesce_blocks(blocks: &mut Vec<(u32, u32)>) {
    if blocks.len() <= 1 {
        return;
    }
    blocks.sort_unstable_by(|a, b| a.0.cmp(&b.0).then_with(|| a.1.cmp(&b.1)));
    let mut w = 0usize;
    for i in 1..blocks.len() {
        if blocks[i].0 <= blocks[w].1 {
            if blocks[i].1 > blocks[w].1 {
                blocks[w].1 = blocks[i].1;
            }
        } else {
            w += 1;
            blocks[w] = blocks[i];
        }
    }
    blocks.truncate(w + 1);
}

#[inline]
fn aggregate_raw_hits(
    raw_hits: &mut Vec<(u32, u32)>,
    agg_hits: &mut Vec<(u32, u32)>,
    min_overlap: u32,
) {
    agg_hits.clear();
    if raw_hits.len() == 1 {
        let (gid, ov) = raw_hits[0];
        if ov >= min_overlap {
            agg_hits.push((gid, ov));
        }
    } else {
        raw_hits.sort_unstable_by_key(|&(gid, _)| gid);
        let mut cur_gid = raw_hits[0].0;
        let mut cur_ov = raw_hits[0].1;
        for &(gid, ov) in &raw_hits[1..] {
            if gid == cur_gid {
                cur_ov = cur_ov.saturating_add(ov);
            } else {
                if cur_ov >= min_overlap {
                    agg_hits.push((cur_gid, cur_ov));
                }
                cur_gid = gid;
                cur_ov = ov;
            }
        }
        if cur_ov >= min_overlap {
            agg_hits.push((cur_gid, cur_ov));
        }
    }
}

#[inline]
fn resolve_multi_hits(
    agg_hits: &[(u32, u32)],
    weight: f64,
    cfg: &CountConfig,
    counts: &mut [f64],
    summary: &mut CountSummary,
) {
    if cfg.largest_overlap {
        let max_ov = agg_hits.iter().map(|&(_, ov)| ov).max().unwrap_or(0);
        let n_max = agg_hits.iter().filter(|&&(_, ov)| ov == max_ov).count();
        if n_max == 1 {
            let winner = agg_hits
                .iter()
                .find(|&&(_, ov)| ov == max_ov)
                .unwrap()
                .0;
            counts[winner as usize] += weight;
            summary.assigned += 1;
        } else if cfg.allow_multi_overlap {
            let per_gene = if cfg.fraction {
                weight / (n_max as f64)
            } else {
                weight
            };
            for &(gid, ov) in agg_hits.iter() {
                if ov == max_ov {
                    counts[gid as usize] += per_gene;
                }
            }
            summary.assigned += 1;
        } else {
            summary.unassigned_ambiguity += 1;
        }
    } else if cfg.allow_multi_overlap {
        let k = agg_hits.len() as f64;
        let per_gene = if cfg.fraction { weight / k } else { weight };
        for &(gid, _) in agg_hits.iter() {
            counts[gid as usize] += per_gene;
        }
        summary.assigned += 1;
    } else {
        summary.unassigned_ambiguity += 1;
    }
}

/// Aggregates raw per-interval hits by `gene_idx`, filters by `min_overlap`, and applies assignment rules.
#[inline]
fn assign_hits(
    raw_hits: &mut Vec<(u32, u32)>,
    agg_hits: &mut Vec<(u32, u32)>,
    weight: f64,
    cfg: &CountConfig,
    counts: &mut [f64],
    summary: &mut CountSummary,
) {
    if raw_hits.is_empty() {
        summary.unassigned_no_features += 1;
        return;
    }

    aggregate_raw_hits(raw_hits, agg_hits, cfg.min_overlap);

    match agg_hits.len() {
        0 => {
            summary.unassigned_no_features += 1;
        }
        1 => {
            counts[agg_hits[0].0 as usize] += weight;
            summary.assigned += 1;
        }
        _ => {
            resolve_multi_hits(agg_hits, weight, cfg, counts, summary);
        }
    }
}

/// Formats a count value as an integer when fractional counting is inactive or the value is integral.
#[inline]
fn write_count_val<W: Write>(w: &mut W, val: f64, fractional: bool) -> io::Result<()> {
    if !fractional || (val - val.round()).abs() < 1e-9 {
        write!(w, "{}", val.round() as u64)
    } else {
        write!(w, "{:.4}", val)
    }
}

/// Writes the featureCounts matrix, `.summary`, `.tpm.tsv`, `.rpkm.tsv`, and `.cpm.tsv` files.
pub fn write_count_outputs(
    out_path: &Path,
    ann: &Annotation,
    samples: &[SampleCounts],
    norms: &NormalizedMatrices,
    fractional: bool,
    contig_counts_path: Option<&Path>,
) -> io::Result<()> {
    // 1. Primary featureCounts matrix: Geneid Chr Start End Strand Length <sample1>...
    {
        let mut w = BufWriter::with_capacity(262144, File::create(out_path)?);
        write!(w, "Geneid\tChr\tStart\tEnd\tStrand\tLength")?;
        for s in samples {
            write!(w, "\t{}", s.sample_name)?;
        }
        writeln!(w)?;
        for (i, g) in ann.genes.iter().enumerate() {
            if g.segments.len() <= 1 {
                write!(
                    w,
                    "{}\t{}\t{}\t{}\t{}\t{}",
                    g.id,
                    g.contig,
                    g.start,
                    g.end,
                    g.strand.as_char(),
                    g.length
                )?;
            } else {
                write!(w, "{}\t", g.id)?;
                for (si, seg) in g.segments.iter().enumerate() {
                    if si > 0 {
                        write!(w, ";")?;
                    }
                    write!(w, "{}", seg.0)?;
                }
                write!(w, "\t")?;
                for (si, seg) in g.segments.iter().enumerate() {
                    if si > 0 {
                        write!(w, ";")?;
                    }
                    write!(w, "{}", seg.1)?;
                }
                write!(w, "\t")?;
                for (si, seg) in g.segments.iter().enumerate() {
                    if si > 0 {
                        write!(w, ";")?;
                    }
                    write!(w, "{}", seg.2)?;
                }
                write!(w, "\t")?;
                for (si, seg) in g.segments.iter().enumerate() {
                    if si > 0 {
                        write!(w, ";")?;
                    }
                    write!(w, "{}", seg.3.as_char())?;
                }
                write!(w, "\t{}", g.length)?;
            }
            for s in samples {
                write!(w, "\t")?;
                write_count_val(&mut w, s.counts[i], fractional)?;
            }
            writeln!(w)?;
        }
        w.flush()?;
    }

    // 2. Summary file: <out>.summary
    let summary_path = append_suffix(out_path, ".summary");
    {
        let mut w = BufWriter::new(File::create(&summary_path)?);
        write!(w, "Status")?;
        for s in samples {
            write!(w, "\t{}", s.sample_name)?;
        }
        writeln!(w)?;

        let rows: [(&str, fn(&CountSummary) -> u64); 9] = [
            ("Assigned", |s| s.assigned),
            ("Unassigned_Unmapped", |s| s.unassigned_unmapped),
            ("Unassigned_MultiMapping", |s| s.unassigned_multi_mapping),
            ("Unassigned_NoFeatures", |s| s.unassigned_no_features),
            ("Unassigned_Ambiguity", |s| s.unassigned_ambiguity),
            ("Unassigned_MappingQuality", |s| s.unassigned_mapping_quality),
            ("Unassigned_Singleton", |s| s.unassigned_singleton),
            ("Unassigned_Chimera", |s| s.unassigned_chimera),
            ("Unassigned_Clipped", |s| s.unassigned_clipped),
        ];

        for (label, getter) in rows {
            // Always emit the 5 core summary rows + Unassigned_Unmapped; emit optional rows if non-zero.
            let any_nonzero = samples.iter().any(|s| getter(&s.summary) > 0);
            let is_core = matches!(
                label,
                "Assigned"
                    | "Unassigned_Unmapped"
                    | "Unassigned_MultiMapping"
                    | "Unassigned_NoFeatures"
                    | "Unassigned_Ambiguity"
                    | "Unassigned_MappingQuality"
            );
            if !is_core && !any_nonzero {
                continue;
            }
            write!(w, "{}", label)?;
            for s in samples {
                write!(w, "\t{}", getter(&s.summary))?;
            }
            writeln!(w)?;
        }
        w.flush()?;
    }

    // 3. Normalized matrices: .tpm.tsv, .rpkm.tsv, .cpm.tsv
    write_norm_matrix(&derive_matrix_path(out_path, "tpm.tsv"), ann, samples, &norms.tpm)?;
    write_norm_matrix(&derive_matrix_path(out_path, "rpkm.tsv"), ann, samples, &norms.rpkm)?;
    write_norm_matrix(&derive_matrix_path(out_path, "cpm.tsv"), ann, samples, &norms.cpm)?;

    // 4. Optional contig counts matrix.
    if let Some(cpath) = contig_counts_path {
        if let Some(first_cc) = samples.first().and_then(|s| s.contig_counts.as_ref()) {
            let mut w = BufWriter::with_capacity(262144, File::create(cpath)?);
            write!(w, "Geneid\tChr\tStart\tEnd\tStrand\tLength")?;
            for s in samples {
                write!(w, "\t{}", s.sample_name)?;
            }
            writeln!(w)?;
            for (ci, (cname, clen, _)) in first_cc.iter().enumerate() {
                write!(w, "{}\t{}\t1\t{}\t+\t{}", cname, cname, clen, clen)?;
                for s in samples {
                    let v = s
                        .contig_counts
                        .as_ref()
                        .and_then(|cc| cc.get(ci))
                        .map(|x| x.2)
                        .unwrap_or(0.0);
                    write!(w, "\t")?;
                    write_count_val(&mut w, v, fractional)?;
                }
                writeln!(w)?;
            }
            w.flush()?;
        }
    }

    Ok(())
}

fn write_norm_matrix(
    path: &Path,
    ann: &Annotation,
    samples: &[SampleCounts],
    mat: &[Vec<f64>],
) -> io::Result<()> {
    let mut w = BufWriter::with_capacity(262144, File::create(path)?);
    write!(w, "Geneid")?;
    for s in samples {
        write!(w, "\t{}", s.sample_name)?;
    }
    writeln!(w)?;
    for (i, g) in ann.genes.iter().enumerate() {
        write!(w, "{}", g.id)?;
        for col in mat {
            write!(w, "\t{:.6}", col[i])?;
        }
        writeln!(w)?;
    }
    w.flush()
}

fn append_suffix(path: &Path, suffix: &str) -> PathBuf {
    let mut s = path.as_os_str().to_os_string();
    s.push(suffix);
    PathBuf::from(s)
}

fn derive_matrix_path(out_path: &Path, ext: &str) -> PathBuf {
    let s = out_path.to_string_lossy();
    let stem = s
        .strip_suffix(".tsv")
        .or_else(|| s.strip_suffix(".txt"))
        .unwrap_or(&s);
    PathBuf::from(format!("{}.{}", stem, ext))
}
