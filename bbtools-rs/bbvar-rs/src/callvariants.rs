//! `callvariants` (`callvariants.sh`): reference-guided SNP and small-indel variant caller
//! reading BAM/SAM directly and emitting BBTools `.var` TSV and standard VCF 4.2.

use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::Path;
use std::time::Instant;

use crate::bam_sam::{
    AlignmentReader, AlignmentRecord, CigarOp, FastaRef, FLAG_DUP, FLAG_PAIRED, FLAG_PROPER_PAIR,
    FLAG_QCFAIL, FLAG_READ2, FLAG_REVERSE, FLAG_SECONDARY, FLAG_SUPPLEMENTARY, FLAG_UNMAP,
};
use crate::cli::{filter_null_path, is_stdout_spec, ParsedArgs};

/// Configuration for `callvariants`.
#[derive(Debug, Clone)]
pub struct CallVariantsConfig {
    pub in_paths: Vec<String>,
    pub ref_path: String,
    pub out_var: Option<String>,
    pub out_vcf: Option<String>,
    pub sample_name: String,
    pub minreads: u32,
    pub minquality: f64,
    pub minqualitymax: u8,
    pub minscore: f64,
    pub minmapq: u8,
    pub minedist: f64,
    pub minedistmax: u32,
    pub border: usize,
    pub minallelefraction: f64,
    pub minstrandratio: f64,
    pub rarity: f64,
    pub ploidy: u32,
    pub callsnps: bool,
    pub calldel: bool,
    pub callins: bool,
    pub passonly: bool,
    pub clearfilters: bool,
    pub minbaseq: u8,
    pub threads: usize,
    pub quiet: bool,
}

impl CallVariantsConfig {
    pub fn from_args(args: &ParsedArgs) -> Result<Self, String> {
        let in_raw = args
            .get(&["in", "in1"])
            .map(str::to_string)
            .or_else(|| args.positionals.first().cloned())
            .ok_or_else(|| "callvariants requires in=<bam|sam|sam.gz>".to_string())?;
        let in_paths: Vec<String> = in_raw
            .split(',')
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(str::to_string)
            .collect();
        if in_paths.is_empty() {
            return Err("callvariants requires at least one input path".to_string());
        }
        let ref_path = args
            .get(&["ref"])
            .map(str::to_string)
            .ok_or_else(|| "callvariants requires ref=<fasta[.gz]>".to_string())?;
        let out_var = filter_null_path(args.get(&["out", "outvar"]).map(str::to_string));
        let out_vcf = filter_null_path(args.get(&["vcf", "outvcf"]).map(str::to_string));
        let default_sample = Path::new(&in_paths[0])
            .file_stem()
            .and_then(|s| s.to_str())
            .unwrap_or("sample")
            .to_string();
        let sample_name = args
            .get(&["sample", "samplename"])
            .map(str::to_string)
            .unwrap_or(default_sample);

        let clearfilters = args.get_bool(&["clearfilters"], false)?;
        let minreads = args.get_u32(
            &["minreads", "minad", "minallelecount"],
            if clearfilters { 1 } else { 2 },
        )?;
        let minquality = args.get_f64(
            &["minquality", "minqual", "minavgquality"],
            if clearfilters { 0.0 } else { 12.0 },
        )?;
        let minqualitymax = args
            .get_usize(
                &["minqualitymax", "minqualmax", "minmaxquality"],
                if clearfilters { 0 } else { 15 },
            )?
            .min(93) as u8;
        let minscore = args.get_f64(&["minscore"], if clearfilters { 0.0 } else { 20.0 })?;
        let minmapq = args
            .get_usize(
                &["minmapq", "minreadmapq", "minavgmapq"],
                if clearfilters { 0 } else { 10 },
            )?
            .min(255) as u8;
        let minedist = args.get_f64(
            &["minedist", "minavgedist"],
            if clearfilters { 0.0 } else { 10.0 },
        )?;
        let minedistmax = args.get_u32(
            &["minedistmax", "minmaxedist"],
            if clearfilters { 0 } else { 20 },
        )?;
        let border = args.get_usize(&["border"], if clearfilters { 0 } else { 5 })?;
        let minallelefraction = args.get_f64(
            &["minallelefraction", "minaf", "maf"],
            if clearfilters { 0.0 } else { 0.10 },
        )?;
        let minstrandratio = args.get_f64(
            &["minstrandratio", "msr"],
            if clearfilters { 0.0 } else { 0.10 },
        )?;
        let rarity = args.get_f64(&["rarity"], 1.0)?;
        let ploidy = args.get_u32(&["ploidy"], 1)?.max(1);
        let callsnps = args.get_bool(&["callsnps", "callsub"], true)?;
        let calldel = args.get_bool(&["calldel"], true)?;
        let callins = args.get_bool(&["callins"], true)?;
        let passonly = args.get_bool(&["passonly"], false)?;
        let minbaseq = args.get_usize(&["minbaseq"], 5)?.min(93) as u8;
        let threads = args.threads()?;
        let quiet = args.get_bool(&["quiet", "q"], false)?;

        Ok(Self {
            in_paths,
            ref_path,
            out_var,
            out_vcf,
            sample_name,
            minreads,
            minquality,
            minqualitymax,
            minscore,
            minmapq,
            minedist,
            minedistmax,
            border,
            minallelefraction,
            minstrandratio,
            rarity,
            ploidy,
            callsnps,
            calldel,
            callins,
            passonly,
            clearfilters,
            minbaseq,
            threads,
            quiet,
        })
    }
}

/// Variant allele key within a contig (0-based reference coordinates).
#[derive(Debug, Clone, PartialEq, Eq, Hash, PartialOrd, Ord)]
enum VarKey {
    /// Single-nucleotide substitution at 0-based `pos` to uppercase `alt` (`A/C/G/T`).
    Sub { pos: u32, alt: u8 },
    /// Deletion of `len` bases starting at 0-based `pos`.
    Del { pos: u32, len: u32 },
    /// Insertion of `seq` immediately before 0-based `pos` (anchored at `pos - 1` in VCF).
    Ins { pos: u32, seq: Vec<u8> },
}

/// Accumulated read evidence for one candidate variant allele.
#[derive(Debug, Default, Clone)]
struct VarAcc {
    r1p: u32,
    r1m: u32,
    r2p: u32,
    r2m: u32,
    paired: u32,
    len_sum: u64,
    mq_sum: u64,
    mq_max: u8,
    bq_sum: u64,
    bq_max: u8,
    edist_sum: u64,
    edist_max: u32,
    id_sum: u64,
    id_max: u32,
}

impl VarAcc {
    #[inline]
    fn add_obs(&mut self, flag: u16, mapq: u8, baseq: u8, edist: u32, read_len: u32, id_permille: u32) {
        let rev = (flag & FLAG_REVERSE) != 0;
        let r2 = (flag & FLAG_READ2) != 0;
        match (r2, rev) {
            (false, false) => self.r1p += 1,
            (false, true) => self.r1m += 1,
            (true, false) => self.r2p += 1,
            (true, true) => self.r2m += 1,
        }
        if (flag & FLAG_PROPER_PAIR) != 0 {
            self.paired += 1;
        }
        self.len_sum += read_len as u64;
        self.mq_sum += mapq as u64;
        if mapq > self.mq_max {
            self.mq_max = mapq;
        }
        self.bq_sum += baseq as u64;
        if baseq > self.bq_max {
            self.bq_max = baseq;
        }
        self.edist_sum += edist as u64;
        if edist > self.edist_max {
            self.edist_max = edist;
        }
        self.id_sum += id_permille as u64;
        if id_permille > self.id_max {
            self.id_max = id_permille;
        }
    }

    #[inline]
    fn plus(&self) -> u32 {
        self.r1p + self.r2p
    }

    #[inline]
    fn minus(&self) -> u32 {
        self.r1m + self.r2m
    }

    #[inline]
    fn total(&self) -> u32 {
        self.r1p + self.r1m + self.r2p + self.r2m
    }
}

/// Finalized variant call ready for `.var` and VCF 4.2 emission.
#[derive(Debug, Clone)]
pub struct CalledVariant {
    pub ref_idx: usize,
    pub chrom: String,
    pub start0: u32,
    pub stop0: u32,
    pub vcf_pos1: u32,
    pub var_type: &'static str,
    pub var_call: String,
    pub vcf_ref: String,
    pub vcf_alt: String,
    pub r1p: u32,
    pub r1m: u32,
    pub r2p: u32,
    pub r2m: u32,
    pub paired: u32,
    pub ad: u32,
    pub dp: u32,
    pub ref_plus: u32,
    pub ref_minus: u32,
    pub af: f64,
    pub sb: f64,
    pub mq: f64,
    pub mq_max: u8,
    pub bq: f64,
    pub bq_max: u8,
    pub edist_avg: f64,
    pub edist_max: u32,
    pub id_avg: f64,
    pub id_max: u32,
    pub len_sum: u64,
    pub qual: f64,
    pub gt: String,
    pub filter: String,
    pub contig_end_dist: u32,
}

/// Per-contig pileup state (coverage difference arrays + candidate allele table).
struct ContigPileup {
    cov_plus_diff: Vec<i32>,
    cov_minus_diff: Vec<i32>,
    vars: HashMap<VarKey, VarAcc>,
}

impl ContigPileup {
    fn new(ref_len: usize) -> Self {
        Self {
            cov_plus_diff: vec![0i32; ref_len + 1],
            cov_minus_diff: vec![0i32; ref_len + 1],
            vars: HashMap::new(),
        }
    }
}

#[derive(Default)]
struct GlobalReadStats {
    reads: u64,
    paired_reads: u64,
    proper_paired_reads: u64,
    read_len_sum: u64,
    mapq_sum: u64,
}

/// Left-normalizes a deletion `(pos, len)` against `ref_seq` so homologous deletions aggregate identically.
#[inline]
fn left_normalize_del(ref_seq: &[u8], mut pos: usize, del_len: usize) -> usize {
    if del_len == 0 || pos == 0 || pos + del_len > ref_seq.len() {
        return pos;
    }
    while pos > 1 && ref_seq[pos - 1] == ref_seq[pos + del_len - 1] {
        pos -= 1;
    }
    pos
}

/// Left-normalizes an insertion `(pos, ins_seq)` against `ref_seq` so homologous insertions aggregate identically.
#[inline]
fn left_normalize_ins(ref_seq: &[u8], mut pos: usize, ins: &mut [u8]) -> usize {
    if ins.is_empty() || pos == 0 || pos > ref_seq.len() {
        return pos;
    }
    while pos > 1 && ref_seq[pos - 1] == ins[ins.len() - 1] {
        ins.rotate_right(1);
        pos -= 1;
    }
    pos
}

#[inline(always)]
fn is_acgt(b: u8) -> bool {
    matches!(b, b'A' | b'C' | b'G' | b'T')
}

/// Accumulates one alignment record into a contig's coverage difference arrays and variant map.
fn accumulate_record(
    rec: &AlignmentRecord,
    ref_seq: &[u8],
    pileup: &mut ContigPileup,
    cfg: &CallVariantsConfig,
) {
    if rec.pos < 0 || ref_seq.is_empty() {
        return;
    }
    let ref_len = ref_seq.len();
    let is_rev = (rec.flag & FLAG_REVERSE) != 0;
    let diff = if is_rev {
        &mut pileup.cov_minus_diff
    } else {
        &mut pileup.cov_plus_diff
    };

    let qlen = rec.seq.len();
    let mut rpos = rec.pos as usize;
    let mut qpos = 0usize;

    // Compute aligned query length, aligned reference span, and read identity in permille.
    let ref_start = rpos;
    let mut aligned_span = 0u32;
    let mut aln_q_len = 0usize;
    let mut ref_span = 0usize;
    for &(op, l) in &rec.cigar {
        match op {
            CigarOp::Match | CigarOp::Equal | CigarOp::Diff => {
                aligned_span += l;
                aln_q_len += l as usize;
                ref_span += l as usize;
            }
            CigarOp::Ins => {
                aligned_span += l;
                aln_q_len += l as usize;
            }
            CigarOp::Del => {
                aligned_span += l;
                ref_span += l as usize;
            }
            CigarOp::RefSkip => {
                ref_span += l as usize;
            }
            CigarOp::SoftClip | CigarOp::HardClip | CigarOp::Pad => {}
        }
    }
    let ref_end = ref_start.saturating_add(ref_span);

    // Apply BBTools border trimming on both aligned read ends unless adjacent to a contig end.
    let skip_trim_range = 10usize.max(cfg.border + 5);
    let left_trim = if cfg.border > 0 && ref_start < skip_trim_range {
        0
    } else {
        cfg.border
    };
    let right_trim = if cfg.border > 0 && ref_end > ref_len.saturating_sub(skip_trim_range) {
        0
    } else {
        cfg.border
    };
    if aln_q_len <= left_trim + right_trim {
        return;
    }
    let trim_q_start = left_trim;
    let trim_q_end = aln_q_len - right_trim;

    let id_permille = if let Some(nm) = rec.nm {
        if aligned_span > 0 {
            1000u32.saturating_sub((nm.min(aligned_span) * 1000) / aligned_span)
        } else {
            1000
        }
    } else {
        990
    };

    let mut seg_start: Option<usize> = None;
    let mut seg_end: usize = rpos;
    let mut aln_q_idx = 0usize;

    for &(op, op_len) in &rec.cigar {
        let len = op_len as usize;
        match op {
            CigarOp::Match | CigarOp::Equal | CigarOp::Diff => {
                let lo = trim_q_start.saturating_sub(aln_q_idx).min(len);
                let hi = trim_q_end.saturating_sub(aln_q_idx).min(len);
                if lo < hi {
                    let span_start = rpos + lo;
                    let span_end = rpos + hi;
                    if seg_start.is_none() {
                        seg_start = Some(span_start);
                    }
                    seg_end = span_end;
                    if cfg.callsnps && op != CigarOp::Equal {
                        let max_i = hi
                            .min(ref_len.saturating_sub(rpos))
                            .min(qlen.saturating_sub(qpos));
                        for i in lo..max_i {
                            let rb = ref_seq[rpos + i];
                            let qb = rec.seq[qpos + i];
                            if rb != qb && is_acgt(rb) && is_acgt(qb) {
                                let bq = rec.qual.get(qpos + i).copied().unwrap_or(30);
                                if bq < cfg.minbaseq {
                                    continue;
                                }
                                let qp = qpos + i;
                                let edist = qp.min(qlen.saturating_sub(1 + qp)) as u32;
                                let key = VarKey::Sub {
                                    pos: (rpos + i) as u32,
                                    alt: qb,
                                };
                                pileup.vars.entry(key).or_default().add_obs(
                                    rec.flag,
                                    rec.mapq,
                                    bq,
                                    edist,
                                    qlen as u32,
                                    id_permille,
                                );
                            }
                        }
                    }
                }
                rpos = rpos.saturating_add(len);
                qpos = qpos.saturating_add(len);
                aln_q_idx = aln_q_idx.saturating_add(len);
            }
            CigarOp::Del => {
                let inside = aln_q_idx > trim_q_start && aln_q_idx < trim_q_end;
                if inside {
                    if seg_start.is_none() {
                        seg_start = Some(rpos);
                    }
                    seg_end = rpos.saturating_add(len);
                    if cfg.calldel && len > 0 && rpos > 0 && rpos + len <= ref_len {
                        let norm_pos = left_normalize_del(ref_seq, rpos, len);
                        let bq_l = qpos.checked_sub(1).and_then(|i| rec.qual.get(i).copied());
                        let bq_r = rec.qual.get(qpos).copied();
                        let bq = match (bq_l, bq_r) {
                            (Some(a), Some(b)) => ((a as u16 + b as u16) / 2) as u8,
                            (Some(a), None) | (None, Some(a)) => a,
                            (None, None) => 30,
                        };
                        let edist = qpos.min(qlen.saturating_sub(qpos)) as u32;
                        let key = VarKey::Del {
                            pos: norm_pos as u32,
                            len: len as u32,
                        };
                        pileup.vars.entry(key).or_default().add_obs(
                            rec.flag,
                            rec.mapq,
                            bq,
                            edist,
                            qlen as u32,
                            id_permille,
                        );
                    }
                }
                rpos = rpos.saturating_add(len);
            }
            CigarOp::Ins => {
                let inside = aln_q_idx >= trim_q_start && aln_q_idx.saturating_add(len) <= trim_q_end;
                if inside && cfg.callins && len > 0 && rpos > 0 && rpos <= ref_len && qpos + len <= qlen {
                    let ins_slice = &rec.seq[qpos..qpos + len];
                    if ins_slice.iter().all(|&b| is_acgt(b)) {
                        let mut ins_vec = ins_slice.to_vec();
                        let norm_pos = left_normalize_ins(ref_seq, rpos, &mut ins_vec);
                        let bq_sum: u32 = rec.qual[qpos..qpos + len]
                            .iter()
                            .map(|&q| q as u32)
                            .sum();
                        let bq = (bq_sum / len as u32) as u8;
                        let edist = qpos.min(qlen.saturating_sub(qpos + len)) as u32;
                        let key = VarKey::Ins {
                            pos: norm_pos as u32,
                            seq: ins_vec,
                        };
                        pileup.vars.entry(key).or_default().add_obs(
                            rec.flag,
                            rec.mapq,
                            bq,
                            edist,
                            qlen as u32,
                            id_permille,
                        );
                    }
                }
                qpos = qpos.saturating_add(len);
                aln_q_idx = aln_q_idx.saturating_add(len);
            }
            CigarOp::RefSkip => {
                if let Some(s) = seg_start.take() {
                    add_cov_span(diff, ref_len, s, seg_end);
                }
                rpos = rpos.saturating_add(len);
            }
            CigarOp::SoftClip => {
                qpos = qpos.saturating_add(len);
            }
            CigarOp::HardClip | CigarOp::Pad => {}
        }
    }
    if let Some(s) = seg_start {
        add_cov_span(diff, ref_len, s, seg_end);
    }
}

#[inline(always)]
fn add_cov_span(diff: &mut [i32], ref_len: usize, start: usize, end: usize) {
    if start >= ref_len || end <= start {
        return;
    }
    let e = end.min(ref_len);
    diff[start] += 1;
    diff[e] -= 1;
}

/// Computes prefix-sum depth arrays and scores/filters all candidate variants for one contig.
fn call_contig_variants(
    ref_idx: usize,
    chrom: &str,
    ref_seq: &[u8],
    pileup: &ContigPileup,
    cfg: &CallVariantsConfig,
) -> Vec<CalledVariant> {
    if pileup.vars.is_empty() || ref_seq.is_empty() {
        return Vec::new();
    }
    let ref_len = ref_seq.len();

    // Prefix sum coverage arrays for plus and minus strands.
    let mut cov_p = vec![0u32; ref_len];
    let mut cov_m = vec![0u32; ref_len];
    let mut cp = 0i64;
    let mut cm = 0i64;
    for i in 0..ref_len {
        cp += pileup.cov_plus_diff[i] as i64;
        cm += pileup.cov_minus_diff[i] as i64;
        cov_p[i] = if cp > 0 { cp as u32 } else { 0 };
        cov_m[i] = if cm > 0 { cm as u32 } else { 0 };
    }

    let mut items: Vec<(&VarKey, &VarAcc)> = pileup
        .vars
        .iter()
        .filter(|(_, acc)| acc.total() >= cfg.minreads)
        .collect();
    items.sort_by(|(ka, _), (kb, _)| ka.cmp(kb));

    let mut out = Vec::with_capacity(items.len());
    for (key, acc) in items {
        let ad = acc.total();
        let alt_p = acc.plus();
        let alt_m = acc.minus();

        let (start0, stop0, vcf_pos1, var_type, var_call, vcf_ref, vcf_alt, dp_p_raw, dp_m_raw) =
            match key {
                VarKey::Sub { pos, alt } => {
                    let p = *pos as usize;
                    if p >= ref_len {
                        continue;
                    }
                    let rb = ref_seq[p];
                    (
                        *pos,
                        *pos + 1,
                        *pos + 1,
                        "SUB",
                        String::from(*alt as char),
                        String::from(rb as char),
                        String::from(*alt as char),
                        cov_p[p],
                        cov_m[p],
                    )
                }
                VarKey::Del { pos, len } => {
                    let p = *pos as usize;
                    let l = *len as usize;
                    if p == 0 || p + l > ref_len {
                        continue;
                    }
                    let anchor = ref_seq[p - 1];
                    let vref = String::from_utf8_lossy(&ref_seq[p - 1..p + l]).into_owned();
                    let valt = String::from(anchor as char);
                    // Depth at deleted position (includes spanning deletion reads).
                    let dp_p = cov_p[p].max(cov_p[p - 1]);
                    let dp_m = cov_m[p].max(cov_m[p - 1]);
                    (
                        *pos,
                        *pos + *len,
                        *pos, // 1-based anchor position = (p - 1) + 1 = p
                        "DEL",
                        String::new(),
                        vref,
                        valt,
                        dp_p,
                        dp_m,
                    )
                }
                VarKey::Ins { pos, seq } => {
                    let p = *pos as usize;
                    if p == 0 || p > ref_len {
                        continue;
                    }
                    let anchor = ref_seq[p - 1];
                    let vref = String::from(anchor as char);
                    let mut valt_bytes = Vec::with_capacity(1 + seq.len());
                    valt_bytes.push(anchor);
                    valt_bytes.extend_from_slice(seq);
                    let valt = String::from_utf8_lossy(&valt_bytes).into_owned();
                    let vcall = String::from_utf8_lossy(seq).into_owned();
                    let dp_p = if p < ref_len {
                        cov_p[p - 1].max(cov_p[p])
                    } else {
                        cov_p[p - 1]
                    };
                    let dp_m = if p < ref_len {
                        cov_m[p - 1].max(cov_m[p])
                    } else {
                        cov_m[p - 1]
                    };
                    (
                        *pos,
                        *pos,
                        *pos, // 1-based anchor position = (p - 1) + 1 = p
                        "INS",
                        vcall,
                        vref,
                        valt,
                        dp_p,
                        dp_m,
                    )
                }
            };

        let dp_p = dp_p_raw.max(alt_p);
        let dp_m = dp_m_raw.max(alt_m);
        let dp = (dp_p + dp_m).max(ad);
        let ref_plus = dp_p.saturating_sub(alt_p);
        let ref_minus = dp_m.saturating_sub(alt_m);
        let af = if dp > 0 { ad as f64 / dp as f64 } else { 0.0 };

        // BBTools strand ratio: 2 * min(plus, minus) / (plus + minus), in [0, 1].
        let sb = if ad > 0 {
            2.0 * (alt_p.min(alt_m) as f64) / (ad as f64)
        } else {
            0.0
        };

        let mq = acc.mq_sum as f64 / ad as f64;
        let bq = acc.bq_sum as f64 / ad as f64;
        let edist_avg = acc.edist_sum as f64 / ad as f64;
        let id_avg = acc.id_sum as f64 / ad as f64;

        let qual = compute_phred_qual(
            ad,
            dp,
            af,
            bq,
            mq,
            sb,
            edist_avg,
            cfg.rarity,
            cfg.ploidy,
        );

        let mut fail_reasons: Vec<&'static str> = Vec::new();
        if !cfg.clearfilters {
            if bq < cfg.minquality || acc.bq_max < cfg.minqualitymax || qual < cfg.minscore {
                fail_reasons.push("LowQual");
            }
            if edist_avg < cfg.minedist || acc.edist_max < cfg.minedistmax {
                fail_reasons.push("LowEdist");
            }
            if af < cfg.minallelefraction {
                fail_reasons.push("LowAF");
            }
            // Strand bias check: require both strands covered at the locus and skewed alt strand balance.
            if cfg.minstrandratio > 0.0
                && sb < cfg.minstrandratio
                && dp_p > 0
                && dp_m > 0
                && (binomial_strand_pvalue(alt_p, alt_m) < 0.05
                    || (alt_p.min(alt_m) == 0 && ad >= 3 && dp_p >= 2 && dp_m >= 2))
            {
                fail_reasons.push("StrandBias");
            }
        }

        let filter = if fail_reasons.is_empty() {
            "PASS".to_string()
        } else {
            fail_reasons.join(";")
        };

        if cfg.passonly && filter != "PASS" {
            continue;
        }

        let gt = if cfg.ploidy == 1 {
            if af >= 0.5 || filter == "PASS" {
                "1".to_string()
            } else {
                "0".to_string()
            }
        } else if af >= 0.75 {
            "1/1".to_string()
        } else if af >= 0.20 {
            "0/1".to_string()
        } else {
            "0/0".to_string()
        };

        let end_dist = (start0 as usize).min(ref_len.saturating_sub(stop0 as usize)) as u32;

        out.push(CalledVariant {
            ref_idx,
            chrom: chrom.to_string(),
            start0,
            stop0,
            vcf_pos1,
            var_type,
            var_call,
            vcf_ref,
            vcf_alt,
            r1p: acc.r1p,
            r1m: acc.r1m,
            r2p: acc.r2p,
            r2m: acc.r2m,
            paired: acc.paired,
            ad,
            dp,
            ref_plus,
            ref_minus,
            af,
            sb,
            mq,
            mq_max: acc.mq_max,
            bq,
            bq_max: acc.bq_max,
            edist_avg,
            edist_max: acc.edist_max,
            id_avg,
            id_max: acc.id_max,
            len_sum: acc.len_sum,
            qual,
            gt,
            filter,
            contig_end_dist: end_dist,
        });
    }

    out
}

/// Computes BBTools-calibrated composite Phred score in `[0, ~67.5]`.
/// Combines coverage/AF, base quality, mapping quality, strand balance, end distance,
/// and rarity via geometric mean mapped through `2.5 * (-10 * log10(1 - 0.998 * score))`.
#[allow(clippy::too_many_arguments)]
fn compute_phred_qual(
    ad: u32,
    dp: u32,
    af: f64,
    bq: f64,
    mq: f64,
    sb: f64,
    edist_avg: f64,
    rarity: f64,
    ploidy: u32,
) -> f64 {
    if ad == 0 || dp == 0 {
        return 0.0;
    }
    let err = 10.0f64.powf(-bq.clamp(2.0, 45.0) / 10.0).clamp(1e-4, 0.25);
    let err_alt = err / 3.0;
    let p_alt = af.clamp(err_alt * 1.01, 1.0 - 1e-6);
    let k = ad as f64;
    let r = dp.saturating_sub(ad) as f64;

    // Normalized likelihood support in (0, 1) that saturates smoothly with depth and AF.
    let llr = (k * (p_alt / err_alt).ln() + r * ((1.0 - p_alt) / (1.0 - err_alt)).ln()).max(0.0);
    let cov_score = (1.0 - (-llr / 12.0).exp()).clamp(1e-4, 0.999);
    let expected_copy_af = 1.0 / (ploidy.max(1) as f64);
    let af_target = expected_copy_af.min(rarity.clamp(1e-4, 1.0));
    let rarity_score = if af < af_target {
        (0.5 + 0.5 * (af / af_target)).clamp(0.2, 1.0)
    } else {
        1.0
    };
    let bq_score = (1.0 - 10.0f64.powf(-bq.clamp(2.0, 45.0) / 10.0)).clamp(0.1, 0.9999);
    let mq_score = (1.0 - 10.0f64.powf(-mq.clamp(1.0, 60.0) / 10.0)).clamp(0.1, 0.9999);
    let sb_score = if sb <= 0.0 {
        0.5
    } else {
        (0.65 + 0.35 * sb.sqrt()).clamp(0.5, 1.0)
    };
    let edist_score = (edist_avg / (edist_avg + 3.0)).clamp(0.1, 0.995);

    let composite = (cov_score * rarity_score * bq_score * mq_score * sb_score * edist_score)
        .powf(0.25)
        .clamp(0.0, 1.0);
    let scaled = composite * 0.998;
    (2.5 * (-10.0 * (1.0 - scaled).log10())).max(0.0)
}

/// Computes the two-sided exact binomial p-value for `(plus, minus)` under symmetric `p = 0.5`.
fn binomial_strand_pvalue(plus: u32, minus: u32) -> f64 {
    let n = plus + minus;
    if n == 0 {
        return 1.0;
    }
    let k = plus.min(minus);
    if n > 200 {
        // Normal approximation for very deep loci.
        let z = ((plus as f64 - minus as f64).abs() - 1.0).max(0.0) / (n as f64).sqrt();
        return (-0.5 * z * z).exp().min(1.0);
    }
    let mut sum_prob = 0.0f64;
    let mut log_comb = 0.0f64;
    let log_half_n = -(n as f64) * std::f64::consts::LN_2;
    for i in 0..=k {
        if i > 0 {
            log_comb += ((n - i + 1) as f64).ln() - (i as f64).ln();
        }
        sum_prob += (log_comb + log_half_n).exp();
    }
    (2.0 * sum_prob).min(1.0)
}

/// Executes the `callvariants` subcommand.
pub fn run_callvariants(args: &ParsedArgs) -> Result<(), String> {
    if args.kv.contains_key("help") {
        print_help();
        return Ok(());
    }
    let cfg = CallVariantsConfig::from_args(args)?;
    let t0 = Instant::now();

    let fasta = FastaRef::load(Path::new(&cfg.ref_path))
        .map_err(|e| format!("failed to load reference '{}': {e}", cfg.ref_path))?;
    let n_ref = fasta.contigs.len();

    let mut pileups: Vec<Option<ContigPileup>> = (0..n_ref).map(|_| None).collect();
    let mut gstats = GlobalReadStats::default();

    for in_path in &cfg.in_paths {
        let mut reader = AlignmentReader::open(Path::new(in_path), cfg.threads)
            .map_err(|e| format!("failed to open alignment '{}': {e}", in_path))?;
        let header = reader.header().clone();
        let tid_to_ref: Vec<Option<usize>> = header
            .contigs
            .iter()
            .map(|c| fasta.name_to_idx.get(&c.name).copied())
            .collect();

        let mut rec = AlignmentRecord::default();
        while reader
            .next_record(&mut rec, true)
            .map_err(|e| format!("error reading alignment '{}': {e}", in_path))?
        {
            if (rec.flag
                & (FLAG_UNMAP | FLAG_SECONDARY | FLAG_QCFAIL | FLAG_DUP | FLAG_SUPPLEMENTARY))
                != 0
            {
                continue;
            }
            if rec.tid < 0 || rec.mapq < cfg.minmapq {
                continue;
            }
            let Some(&Some(ref_idx)) = tid_to_ref.get(rec.tid as usize) else {
                continue;
            };

            gstats.reads += 1;
            if (rec.flag & FLAG_PAIRED) != 0 {
                gstats.paired_reads += 1;
            }
            if (rec.flag & FLAG_PROPER_PAIR) != 0 {
                gstats.proper_paired_reads += 1;
            }
            gstats.read_len_sum += rec.seq_len as u64;
            gstats.mapq_sum += rec.mapq as u64;

            let ref_seq = &fasta.contigs[ref_idx].seq;
            let p = pileups[ref_idx].get_or_insert_with(|| ContigPileup::new(ref_seq.len()));
            accumulate_record(&rec, ref_seq, p, &cfg);
        }
    }

    // Score and filter candidate variants across contigs in parallel (deterministic order).
    let active_tids: Vec<usize> = (0..n_ref).filter(|&i| pileups[i].is_some()).collect();
    let mut all_variants: Vec<CalledVariant> = if cfg.threads <= 1 || active_tids.len() < 4 {
        let mut out = Vec::new();
        for &ref_idx in &active_tids {
            let p = pileups[ref_idx].as_ref().unwrap();
            let c = &fasta.contigs[ref_idx];
            out.extend(call_contig_variants(ref_idx, &c.name, &c.seq, p, &cfg));
        }
        out
    } else {
        let n_workers = cfg.threads.min(active_tids.len());
        let chunk_size = (active_tids.len() + n_workers - 1) / n_workers;
        let pileups_ref = &pileups;
        let fasta_ref = &fasta;
        let cfg_ref = &cfg;
        let mut chunks_out: Vec<Vec<CalledVariant>> = Vec::with_capacity(n_workers);
        std::thread::scope(|s| {
            let mut handles = Vec::new();
            for chunk in active_tids.chunks(chunk_size) {
                handles.push(s.spawn(move || {
                    let mut local = Vec::new();
                    for &ref_idx in chunk {
                        let p = pileups_ref[ref_idx].as_ref().unwrap();
                        let c = &fasta_ref.contigs[ref_idx];
                        local.extend(call_contig_variants(ref_idx, &c.name, &c.seq, p, cfg_ref));
                    }
                    local
                }));
            }
            for h in handles {
                chunks_out.push(h.join().unwrap());
            }
        });
        let mut merged = Vec::new();
        for ch in chunks_out {
            merged.extend(ch);
        }
        merged
    };

    all_variants.sort_by(|a, b| {
        a.ref_idx
            .cmp(&b.ref_idx)
            .then_with(|| a.vcf_pos1.cmp(&b.vcf_pos1))
            .then_with(|| a.var_type.cmp(b.var_type))
            .then_with(|| a.vcf_alt.cmp(&b.vcf_alt))
    });

    if let Some(ref var_path) = cfg.out_var {
        write_var_file(var_path, &all_variants, &gstats, &cfg)
            .map_err(|e| format!("failed to write var output '{var_path}': {e}"))?;
    }
    if let Some(ref vcf_path) = cfg.out_vcf {
        write_vcf_file(vcf_path, &all_variants, &fasta, &gstats, &cfg)
            .map_err(|e| format!("failed to write VCF output '{vcf_path}': {e}"))?;
    }
    if cfg.out_var.is_none() && cfg.out_vcf.is_none() {
        write_vcf_file("stdout", &all_variants, &fasta, &gstats, &cfg)
            .map_err(|e| format!("failed to write VCF to stdout: {e}"))?;
    }

    if !cfg.quiet {
        let pass_cnt = all_variants.iter().filter(|v| v.filter == "PASS").count();
        let snps = all_variants
            .iter()
            .filter(|v| v.filter == "PASS" && v.var_type == "SUB")
            .count();
        let ins = all_variants
            .iter()
            .filter(|v| v.filter == "PASS" && v.var_type == "INS")
            .count();
        let dels = all_variants
            .iter()
            .filter(|v| v.filter == "PASS" && v.var_type == "DEL")
            .count();
        eprintln!(
            "[bbvar-rs:callvariants] reads={} total_candidates={} pass={} (snps={} ins={} del={}) | {:.3}s",
            gstats.reads,
            all_variants.len(),
            pass_cnt,
            snps,
            ins,
            dels,
            t0.elapsed().as_secs_f64()
        );
    }

    Ok(())
}

fn open_out(path: &str) -> io::Result<BufWriter<Box<dyn Write>>> {
    let w: Box<dyn Write> = if is_stdout_spec(path) {
        Box::new(io::stdout())
    } else {
        Box::new(File::create(path)?)
    };
    Ok(BufWriter::with_capacity(256 * 1024, w))
}

fn write_var_file(
    path: &str,
    vars: &[CalledVariant],
    gstats: &GlobalReadStats,
    cfg: &CallVariantsConfig,
) -> io::Result<()> {
    let mut w = open_out(path)?;
    let read_len_avg = if gstats.reads > 0 {
        gstats.read_len_sum as f64 / gstats.reads as f64
    } else {
        0.0
    };
    let proper_rate = if gstats.paired_reads > 0 {
        gstats.proper_paired_reads as f64 / gstats.paired_reads as f64
    } else {
        0.0
    };
    let mapq_avg = if gstats.reads > 0 {
        gstats.mapq_sum as f64 / gstats.reads as f64
    } else {
        0.0
    };

    writeln!(w, "#fileformat\tVar_1.3")?;
    writeln!(w, "#BBVarVersion\t{}", env!("CARGO_PKG_VERSION"))?;
    writeln!(w, "#ploidy\t{}", cfg.ploidy)?;
    writeln!(w, "#rarity\t{:.5}", cfg.rarity)?;
    writeln!(w, "#minAlleleFraction\t{:.4}", cfg.minallelefraction)?;
    writeln!(w, "#reads\t{}", gstats.reads)?;
    writeln!(w, "#pairedReads\t{}", gstats.paired_reads)?;
    writeln!(w, "#properlyPairedReads\t{}", gstats.proper_paired_reads)?;
    writeln!(w, "#readLengthAvg\t{read_len_avg:.2}")?;
    writeln!(w, "#properPairRate\t{proper_rate:.4}")?;
    writeln!(w, "#mapqAvg\t{mapq_avg:.2}")?;
    writeln!(w, "#reference\t{}", cfg.ref_path)?;
    writeln!(
        w,
        "#scaf\tchrom\tstart\tstop\ttype\tcall\tr1p\tr1m\tr2p\tr2m\tpaired\tlengthSum\tmapqAvg\tmapqMax\tbaseqAvg\tbaseqMax\tedistAvg\tedistMax\tidAvg\tidMax\tcov\tcontigEndDist\tphredScore\treadCount\talleleFraction\tstrandRatio\tfilter"
    )?;

    for v in vars {
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.2}\t{}\t{:.2}\t{}\t{:.2}\t{}\t{:.1}\t{}\t{}\t{}\t{:.2}\t{}\t{:.4}\t{:.4}\t{}",
            v.ref_idx,
            v.chrom,
            v.start0,
            v.stop0,
            v.var_type,
            v.var_call,
            v.r1p,
            v.r1m,
            v.r2p,
            v.r2m,
            v.paired,
            v.len_sum,
            v.mq,
            v.mq_max,
            v.bq,
            v.bq_max,
            v.edist_avg,
            v.edist_max,
            v.id_avg,
            v.id_max,
            v.dp,
            v.contig_end_dist,
            v.qual,
            v.ad,
            v.af,
            v.sb,
            v.filter
        )?;
    }
    w.flush()
}

fn write_vcf_file(
    path: &str,
    vars: &[CalledVariant],
    fasta: &FastaRef,
    gstats: &GlobalReadStats,
    cfg: &CallVariantsConfig,
) -> io::Result<()> {
    let mut w = open_out(path)?;
    writeln!(w, "##fileformat=VCFv4.2")?;
    writeln!(w, "##source=bbvar-rs-{}", env!("CARGO_PKG_VERSION"))?;
    writeln!(w, "##reference={}", cfg.ref_path)?;
    writeln!(w, "##ploidy={}", cfg.ploidy)?;
    writeln!(w, "##rarity={:.5}", cfg.rarity)?;
    writeln!(w, "##minallelefraction={:.5}", cfg.minallelefraction)?;
    writeln!(w, "##reads={}", gstats.reads)?;
    for c in &fasta.contigs {
        writeln!(w, "##contig=<ID={},length={}>", c.name, c.seq.len())?;
    }
    writeln!(w, "##FILTER=<ID=PASS,Description=\"All filters passed\">")?;
    writeln!(
        w,
        "##FILTER=<ID=LowQual,Description=\"Phred quality, average base quality, or max base quality below threshold\">"
    )?;
    writeln!(
        w,
        "##FILTER=<ID=LowEdist,Description=\"Average or max distance from read ends below threshold\">"
    )?;
    writeln!(
        w,
        "##FILTER=<ID=StrandBias,Description=\"Strand ratio below minstrandratio\">"
    )?;
    writeln!(
        w,
        "##FILTER=<ID=LowAF,Description=\"Allele fraction below minallelefraction\">"
    )?;
    writeln!(w, "##INFO=<ID=TYP,Number=1,Type=String,Description=\"Variant type (SUB, INS, DEL)\">")?;
    writeln!(w, "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Total depth\">")?;
    writeln!(w, "##INFO=<ID=AD,Number=1,Type=Integer,Description=\"Alternate allele depth\">")?;
    writeln!(w, "##INFO=<ID=AF,Number=1,Type=Float,Description=\"Alternate allele fraction\">")?;
    writeln!(w, "##INFO=<ID=SB,Number=1,Type=Float,Description=\"Strand balance ratio (0-1)\">")?;
    writeln!(w, "##INFO=<ID=MQ,Number=1,Type=Float,Description=\"Mean mapping quality\">")?;
    writeln!(w, "##INFO=<ID=BQ,Number=1,Type=Float,Description=\"Mean base quality\">")?;
    writeln!(
        w,
        "##INFO=<ID=DP4,Number=4,Type=Integer,Description=\"Ref+, Ref-, Alt+, Alt-\">"
    )?;
    writeln!(w, "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">")?;
    writeln!(w, "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Total read depth\">")?;
    writeln!(
        w,
        "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths for ref and alt alleles\">"
    )?;
    writeln!(w, "##FORMAT=<ID=AF,Number=1,Type=Float,Description=\"Alternate allele fraction\">")?;
    writeln!(w, "##FORMAT=<ID=SB,Number=1,Type=Float,Description=\"Strand balance ratio\">")?;
    writeln!(w, "##FORMAT=<ID=MQ,Number=1,Type=Float,Description=\"Mean mapping quality\">")?;
    writeln!(w, "##FORMAT=<ID=BQ,Number=1,Type=Float,Description=\"Mean base quality\">")?;
    writeln!(
        w,
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{}",
        cfg.sample_name
    )?;

    for v in vars {
        let alt_p = v.r1p + v.r2p;
        let alt_m = v.r1m + v.r2m;
        let ref_dp = v.dp.saturating_sub(v.ad);
        writeln!(
            w,
            "{}\t{}\t.\t{}\t{}\t{:.2}\t{}\tTYP={};DP={};AD={};AF={:.4};SB={:.4};MQ={:.2};BQ={:.2};DP4={},{},{},{}\tGT:DP:AD:AF:SB:MQ:BQ\t{}:{}:{},{}:{:.4}:{:.4}:{:.2}:{:.2}",
            v.chrom,
            v.vcf_pos1,
            v.vcf_ref,
            v.vcf_alt,
            v.qual,
            v.filter,
            v.var_type,
            v.dp,
            v.ad,
            v.af,
            v.sb,
            v.mq,
            v.bq,
            v.ref_plus,
            v.ref_minus,
            alt_p,
            alt_m,
            v.gt,
            v.dp,
            ref_dp,
            v.ad,
            v.af,
            v.sb,
            v.mq,
            v.bq
        )?;
    }
    w.flush()
}

fn print_help() {
    eprintln!(
        "bbvar-rs callvariants (callvariants.sh) - Pure-Rust reference-guided SNP & indel caller\n\
         Usage: callvariants in=<bam|sam> ref=<fa[.gz]> [out=<variants.var>] [vcf=<out.vcf>]\n\
         Options: border=5 minreads=2 minquality=12 minqualitymax=15 minscore=20 minedist=10 minedistmax=20 minmapq=10 minallelefraction=0.10 minstrandratio=0.10 rarity=1.0 ploidy=1 callsnps=t calldel=t callins=t threads=<N>"
    );
}
