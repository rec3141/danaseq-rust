//! `stats` subcommand: exact `bcftools stats` metrics (`SN`, `TSTV`, `ST`, `IDD`, `QUAL`, `DP`, `PSC`)
//! with optional `--json` output and chunked multi-threaded accumulation.

use std::collections::{BTreeMap, HashSet};
use std::fs::File;
use std::io::{self, BufRead, BufWriter, Write};
use std::sync::mpsc;
use std::thread;

use crate::expr::FilterExpr;
use crate::vcf::{
    classify_allele, extract_snp_bases, info_get_str, is_transition, parse_gt_alleles,
    resolve_sample_indices, sample_sub, sub12_index, Region, VariantType, VcfHeader, VcfRecordRef,
    SUB12_LABELS,
};
use crate::zlib::open_input;

const DP_MAX_BIN: u32 = 500;
const CHUNK_BYTES: usize = 2 * 1024 * 1024;

#[derive(Clone, Debug, Default)]
pub struct PscEntry {
    pub n_ref_hom: u64,
    pub n_non_ref_hom: u64,
    pub n_hets: u64,
    pub n_transitions: u64,
    pub n_transversions: u64,
    pub n_indels: u64,
    pub dp_sum: u64,
    pub dp_count: u64,
    pub n_singletons: u64,
    pub n_hap_ref: u64,
    pub n_hap_alt: u64,
    pub n_missing: u64,
}

impl PscEntry {
    fn merge(&mut self, o: &Self) {
        self.n_ref_hom += o.n_ref_hom;
        self.n_non_ref_hom += o.n_non_ref_hom;
        self.n_hets += o.n_hets;
        self.n_transitions += o.n_transitions;
        self.n_transversions += o.n_transversions;
        self.n_indels += o.n_indels;
        self.dp_sum += o.dp_sum;
        self.dp_count += o.dp_count;
        self.n_singletons += o.n_singletons;
        self.n_hap_ref += o.n_hap_ref;
        self.n_hap_alt += o.n_hap_alt;
        self.n_missing += o.n_missing;
    }

    pub fn avg_depth(&self) -> f64 {
        if self.dp_count == 0 {
            0.0
        } else {
            self.dp_sum as f64 / self.dp_count as f64
        }
    }
}

#[derive(Clone, Debug, Default)]
pub struct QualBin {
    pub n_snps: u64,
    pub n_ts_1st: u64,
    pub n_tv_1st: u64,
    pub n_indels: u64,
}

#[derive(Clone, Debug, Default)]
pub struct IddBin {
    pub n_sites: u64,
    pub n_genotypes: u64,
    pub vaf_sum: f64,
    pub vaf_count: u64,
}

#[derive(Clone, Debug, Default)]
pub struct AfBin {
    pub n_snps: u64,
    pub n_ts: u64,
    pub n_tv: u64,
    pub n_indels: u64,
}

impl AfBin {
    fn merge(&mut self, o: &Self) {
        self.n_snps += o.n_snps;
        self.n_ts += o.n_ts;
        self.n_tv += o.n_tv;
        self.n_indels += o.n_indels;
    }

    fn is_empty(&self) -> bool {
        self.n_snps == 0 && self.n_indels == 0
    }
}

#[derive(Clone, Debug, Default)]
pub struct StatsAccum {
    pub n_records: u64,
    pub n_no_alts: u64,
    pub n_snps: u64,
    pub n_mnps: u64,
    pub n_indels: u64,
    pub n_others: u64,
    pub n_multiallelic: u64,
    pub n_multiallelic_snps: u64,
    pub ts: u64,
    pub tv: u64,
    pub ts_1st: u64,
    pub tv_1st: u64,
    pub sub12: [u64; 12],
    pub sis: AfBin,
    pub af: BTreeMap<usize, AfBin>,
    pub idd: BTreeMap<i64, IddBin>,
    /// QUAL bins keyed by `Option<i64>` (`None` = missing `.`, `Some(q10)` = `round(qual * 10)`).
    pub qual: BTreeMap<Option<i64>, QualBin>,
    pub dp_gt: BTreeMap<u32, u64>,
    pub dp_site: BTreeMap<u32, u64>,
    pub dp_gt_over: u64,
    pub dp_site_over: u64,
    pub psc: Vec<PscEntry>,
}

impl StatsAccum {
    fn new(n_samples: usize) -> Self {
        Self {
            psc: vec![PscEntry::default(); n_samples],
            ..Default::default()
        }
    }

    fn merge(&mut self, o: &Self) {
        self.n_records += o.n_records;
        self.n_no_alts += o.n_no_alts;
        self.n_snps += o.n_snps;
        self.n_mnps += o.n_mnps;
        self.n_indels += o.n_indels;
        self.n_others += o.n_others;
        self.n_multiallelic += o.n_multiallelic;
        self.n_multiallelic_snps += o.n_multiallelic_snps;
        self.ts += o.ts;
        self.tv += o.tv;
        self.ts_1st += o.ts_1st;
        self.tv_1st += o.tv_1st;
        for i in 0..12 {
            self.sub12[i] += o.sub12[i];
        }
        self.sis.merge(&o.sis);
        for (&k, v) in &o.af {
            self.af.entry(k).or_default().merge(v);
        }
        for (&k, v) in &o.idd {
            let e = self.idd.entry(k).or_default();
            e.n_sites += v.n_sites;
            e.n_genotypes += v.n_genotypes;
            e.vaf_sum += v.vaf_sum;
            e.vaf_count += v.vaf_count;
        }
        for (&k, v) in &o.qual {
            let e = self.qual.entry(k).or_default();
            e.n_snps += v.n_snps;
            e.n_ts_1st += v.n_ts_1st;
            e.n_tv_1st += v.n_tv_1st;
            e.n_indels += v.n_indels;
        }
        for (&k, &v) in &o.dp_gt {
            *self.dp_gt.entry(k).or_insert(0) += v;
        }
        for (&k, &v) in &o.dp_site {
            *self.dp_site.entry(k).or_insert(0) += v;
        }
        self.dp_gt_over += o.dp_gt_over;
        self.dp_site_over += o.dp_site_over;
        for (a, b) in self.psc.iter_mut().zip(&o.psc) {
            a.merge(b);
        }
    }

    fn record_site(
        &mut self,
        rec: &VcfRecordRef<'_>,
        sample_indices: &[usize],
        all_samples_selected: bool,
    ) {
        self.n_records += 1;

        // Classify ALT alleles.
        let r = rec.ref_allele.as_bytes();
        let mut alt_types: Vec<VariantType> = Vec::with_capacity(4);
        let mut alt_snp_ts: Vec<Option<bool>> = Vec::with_capacity(4);
        let mut alt_indel_len: Vec<Option<i64>> = Vec::with_capacity(4);

        let mut has_snp = false;
        let mut has_pure_snp = false;
        let mut has_mnp = false;
        let mut has_indel = false;
        let mut has_other = false;
        let mut n_snp_alleles = 0usize;
        let mut first_alt_ts = false;
        let mut first_alt_tv = false;

        if rec.alt_raw == "." || rec.alt_raw.is_empty() {
            self.n_no_alts += 1;
        } else {
            for (ai, alt_s) in rec.alt_raw.split(',').enumerate() {
                let ab = alt_s.as_bytes();
                let vt = classify_allele(r, ab);
                alt_types.push(vt);
                match vt {
                    VariantType::Snp => {
                        has_snp = true;
                        n_snp_alleles += 1;
                        if let Some((rb, altb)) = extract_snp_bases(r, ab) {
                            let ts = is_transition(rb, altb);
                            alt_snp_ts.push(Some(ts));
                            // Match bcftools stats: TSTV and ST count unpadded single-base SNPs.
                            if r.len() == 1 && ab.len() == 1 {
                                has_pure_snp = true;
                                if ts {
                                    self.ts += 1;
                                    if ai == 0 {
                                        self.ts_1st += 1;
                                        first_alt_ts = true;
                                    }
                                } else {
                                    self.tv += 1;
                                    if ai == 0 {
                                        self.tv_1st += 1;
                                        first_alt_tv = true;
                                    }
                                }
                                if let Some(sidx) = sub12_index(rb, altb) {
                                    self.sub12[sidx] += 1;
                                }
                            }
                        } else {
                            alt_snp_ts.push(None);
                        }
                        alt_indel_len.push(None);
                    }
                    VariantType::Mnp => {
                        has_mnp = true;
                        alt_snp_ts.push(None);
                        alt_indel_len.push(None);
                    }
                    VariantType::Indel => {
                        has_indel = true;
                        let ilen = ab.len() as i64 - r.len() as i64;
                        self.idd.entry(ilen).or_default().n_sites += 1;
                        alt_snp_ts.push(None);
                        alt_indel_len.push(Some(ilen));
                    }
                    VariantType::Other => {
                        has_other = true;
                        alt_snp_ts.push(None);
                        alt_indel_len.push(None);
                    }
                    VariantType::Ref => {
                        alt_snp_ts.push(None);
                        alt_indel_len.push(None);
                    }
                }
            }
            if alt_types.len() > 1 {
                self.n_multiallelic += 1;
            }
            if n_snp_alleles > 1 {
                self.n_multiallelic_snps += 1;
            }
            if has_snp {
                self.n_snps += 1;
            }
            if has_mnp {
                self.n_mnps += 1;
            }
            if has_indel {
                self.n_indels += 1;
            }
            if has_other {
                self.n_others += 1;
            }
        }

        // QUAL histogram (bcftools 0.1-resolution buckets capped at 999.0, plus missing `.`).
        if has_pure_snp || has_indel {
            let qkey = match rec.qual {
                Some(q) if q.is_finite() && q >= 0.0 => {
                    Some(((q * 10.0).round() as i64).clamp(0, 9990))
                }
                _ => None,
            };
            let qb = self.qual.entry(qkey).or_default();
            if has_pure_snp {
                qb.n_snps += 1;
                if first_alt_ts {
                    qb.n_ts_1st += 1;
                }
                if first_alt_tv {
                    qb.n_tv_1st += 1;
                }
            }
            if has_indel {
                qb.n_indels += 1;
            }
        }

        // Site DP from INFO/DP.
        if let Some(dp_s) = info_get_str(rec.info, "DP") {
            if let Ok(dp) = dp_s.parse::<u32>() {
                if dp > DP_MAX_BIN {
                    self.dp_site_over += 1;
                } else {
                    *self.dp_site.entry(dp).or_insert(0) += 1;
                }
            }
        }

        // Per-sample PSC, SiS, AF, IDD genotypes/VAF & FMT/DP.
        if sample_indices.is_empty() || rec.samples_raw.is_none() {
            return;
        }
        let gt_idx = rec.format_idx("GT");
        let dp_idx = rec.format_idx("DP");
        let ad_idx = rec.format_idx("AD");
        if gt_idx.is_none() && dp_idx.is_none() && ad_idx.is_none() {
            return;
        }

        // Collect selected sample strings.
        let selected_samples: Vec<&str> = if all_samples_selected {
            rec.samples_iter().collect()
        } else {
            let all: Vec<&str> = rec.samples_iter().collect();
            sample_indices
                .iter()
                .map(|&si| all.get(si).copied().unwrap_or("."))
                .collect()
        };

        // First pass to compute per-allele AC and AN across selected samples for SiS / AF / singletons.
        let n_alleles_total = 1 + alt_types.len();
        let mut ac = vec![0u64; n_alleles_total];
        let mut an = 0u64;
        let mut parsed_gts: Vec<Vec<Option<usize>>> = Vec::with_capacity(selected_samples.len());
        if let Some(gi) = gt_idx {
            for &s in &selected_samples {
                let gt_s = sample_sub(s, gi).unwrap_or(".");
                let alleles = parse_gt_alleles(gt_s);
                for a in alleles.iter().flatten() {
                    if *a < ac.len() {
                        ac[*a] += 1;
                        an += 1;
                    }
                }
                parsed_gts.push(alleles);
            }
        }

        // Accumulate SiS and AF site-level bins using the primary SNP or indel ALT allele count.
        if an > 0 && !alt_types.is_empty() {
            let site_ac = if has_pure_snp {
                ac.get(1).copied().unwrap_or(0)
            } else if has_indel {
                alt_types
                    .iter()
                    .position(|&vt| vt == VariantType::Indel)
                    .and_then(|idx| ac.get(idx + 1).copied())
                    .unwrap_or(0)
            } else {
                0
            };
            if site_ac > 0 {
                let af = site_ac as f64 / an as f64;
                let af_bin = if site_ac == 1 {
                    0usize
                } else {
                    ((af * 100.0).floor() as usize).saturating_sub(1).min(99)
                };
                let target_af = self.af.entry(af_bin).or_default();
                if has_pure_snp {
                    target_af.n_snps += 1;
                    if first_alt_ts {
                        target_af.n_ts += 1;
                    } else if first_alt_tv {
                        target_af.n_tv += 1;
                    }
                } else if has_indel {
                    target_af.n_indels += 1;
                }
                if site_ac == 1 {
                    if has_pure_snp {
                        self.sis.n_snps += 1;
                        if first_alt_ts {
                            self.sis.n_ts += 1;
                        } else if first_alt_tv {
                            self.sis.n_tv += 1;
                        }
                    } else if has_indel {
                        self.sis.n_indels += 1;
                    }
                }
            }
        }

        for (out_i, &s) in selected_samples.iter().enumerate() {
            if out_i >= self.psc.len() {
                break;
            }

            // Parse optional FORMAT/AD vector once per sample (used for IDD VAF and DP fallback).
            let ad_vals: Option<Vec<u64>> = ad_idx.and_then(|ai| {
                let ad_s = sample_sub(s, ai)?;
                if ad_s == "." || ad_s.is_empty() {
                    return None;
                }
                let mut vals = Vec::new();
                for tok in ad_s.split(',') {
                    vals.push(tok.parse::<u64>().unwrap_or(0));
                }
                if vals.is_empty() { None } else { Some(vals) }
            });

            // Genotype depth: FORMAT/DP, falling back to sum(FORMAT/AD) when DP is absent.
            let sample_dp: Option<u32> = dp_idx
                .and_then(|di| sample_sub(s, di))
                .and_then(|dp_s| dp_s.parse::<u32>().ok())
                .or_else(|| {
                    ad_vals.as_ref().and_then(|vs| {
                        let sum: u64 = vs.iter().sum();
                        if sum > 0 { Some(sum.min(u32::MAX as u64) as u32) } else { None }
                    })
                });
            if let Some(dp) = sample_dp {
                if dp > DP_MAX_BIN {
                    self.dp_gt_over += 1;
                } else {
                    *self.dp_gt.entry(dp).or_insert(0) += 1;
                }
                self.psc[out_i].dp_sum += dp as u64;
                self.psc[out_i].dp_count += 1;
            }

            if let Some(alleles) = parsed_gts.get(out_i) {
                let psc = &mut self.psc[out_i];
                if alleles.is_empty() || alleles.iter().all(|a| a.is_none()) {
                    psc.n_missing += 1;
                    continue;
                }
                if alleles.len() == 1 {
                    match alleles[0] {
                        Some(0) => psc.n_hap_ref += 1,
                        Some(a) => {
                            psc.n_hap_alt += 1;
                            if a > 0 && a <= alt_types.len() {
                                if alt_types[a - 1] == VariantType::Indel {
                                    psc.n_indels += 1;
                                    if let Some(ilen) = alt_indel_len[a - 1] {
                                        let ib = self.idd.entry(ilen).or_default();
                                        if let Some(ad) = &ad_vals {
                                            let tot: u64 = ad.iter().sum();
                                            if tot > 0 {
                                                ib.n_genotypes += 1;
                                                ib.vaf_sum +=
                                                    ad.get(a).copied().unwrap_or(0) as f64 / tot as f64;
                                                ib.vaf_count += 1;
                                            }
                                        } else {
                                            ib.n_genotypes += 1;
                                        }
                                    }
                                }
                                if let Some(ts) = alt_snp_ts[a - 1] {
                                    if ts {
                                        psc.n_transitions += 1;
                                    } else {
                                        psc.n_transversions += 1;
                                    }
                                }
                                if ac.get(a).copied() == Some(1) {
                                    psc.n_singletons += 1;
                                }
                            }
                        }
                        None => psc.n_missing += 1,
                    }
                    continue;
                }

                // Diploid / polyploid classification matching bcftools stats PSC.
                let called: Vec<usize> = alleles.iter().filter_map(|&a| a).collect();
                if called.is_empty() {
                    psc.n_missing += 1;
                    continue;
                }
                let all_ref = called.iter().all(|&a| a == 0);
                if all_ref {
                    psc.n_ref_hom += 1;
                    continue;
                }
                let mut carries_indel = false;
                let mut carries_snp = false;
                let mut seen_alt_bits: u64 = 0;
                let mut has_singleton = false;
                for &a in &called {
                    if a > 0 && a <= alt_types.len() {
                        let bit = if a < 64 { 1u64 << a } else { 0 };
                        let first_time = bit == 0 || (seen_alt_bits & bit) == 0;
                        seen_alt_bits |= bit;
                        if first_time {
                            match alt_types[a - 1] {
                                VariantType::Indel => {
                                    carries_indel = true;
                                    if let Some(ilen) = alt_indel_len[a - 1] {
                                        let ib = self.idd.entry(ilen).or_default();
                                        if let Some(ad) = &ad_vals {
                                            let tot: u64 = ad.iter().sum();
                                            if tot > 0 {
                                                ib.n_genotypes += 1;
                                                ib.vaf_sum +=
                                                    ad.get(a).copied().unwrap_or(0) as f64 / tot as f64;
                                                ib.vaf_count += 1;
                                            }
                                        } else {
                                            ib.n_genotypes += 1;
                                        }
                                    }
                                }
                                VariantType::Snp => {
                                    carries_snp = true;
                                }
                                _ => {}
                            }
                            if let Some(ts) = alt_snp_ts[a - 1] {
                                if ts {
                                    psc.n_transitions += 1;
                                } else {
                                    psc.n_transversions += 1;
                                }
                            }
                            if ac.get(a).copied() == Some(1) {
                                has_singleton = true;
                            }
                        }
                    }
                }
                if has_singleton {
                    psc.n_singletons += 1;
                }
                if carries_indel {
                    psc.n_indels += 1;
                } else if carries_snp {
                    let first_a = called[0];
                    if called.iter().all(|&a| a == first_a) {
                        psc.n_non_ref_hom += 1;
                    } else {
                        psc.n_hets += 1;
                    }
                }
            }
        }
    }
}

struct StatsOpts {
    input: String,
    output: Option<String>,
    json_out: Option<String>,
    json_only: bool,
    samples_spec: Option<String>,
    apply_filters: Option<HashSet<String>>,
    regions: Option<Vec<Region>>,
    include_expr: Option<FilterExpr>,
    exclude_expr: Option<FilterExpr>,
    threads: usize,
}

impl Default for StatsOpts {
    fn default() -> Self {
        Self {
            input: "-".to_string(),
            output: None,
            json_out: None,
            json_only: false,
            samples_spec: None,
            apply_filters: None,
            regions: None,
            include_expr: None,
            exclude_expr: None,
            threads: 1,
        }
    }
}

fn next_arg(args: &[String], idx: usize, flag: &str) -> io::Result<String> {
    args.get(idx).cloned().ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("missing argument for {flag}"),
        )
    })
}

fn parse_args(args: &[String]) -> io::Result<StatsOpts> {
    let mut opts = StatsOpts::default();
    let mut positional = Vec::new();
    let mut i = 0usize;
    while i < args.len() {
        let a = args[i].as_str();
        match a {
            "-o" | "--output" => {
                i += 1;
                opts.output = Some(next_arg(args, i, a)?);
            }
            "--json" => {
                // Accept optional JSON path when next token ends with `.json` and is not an existing VCF.
                if let Some(nxt) = args.get(i + 1) {
                    if !nxt.starts_with('-') && nxt.ends_with(".json") {
                        opts.json_out = Some(nxt.clone());
                        i += 1;
                    } else {
                        opts.json_only = true;
                    }
                } else {
                    opts.json_only = true;
                }
            }
            "--json-out" => {
                i += 1;
                opts.json_out = Some(next_arg(args, i, a)?);
            }
            "-s" | "--samples" => {
                i += 1;
                opts.samples_spec = Some(next_arg(args, i, a)?);
            }
            "-f" | "--apply-filters" => {
                i += 1;
                let spec = next_arg(args, i, a)?;
                opts.apply_filters = Some(
                    spec.split(',')
                        .map(|s| s.trim().to_string())
                        .filter(|s| !s.is_empty())
                        .collect(),
                );
            }
            "-r" | "--regions" => {
                i += 1;
                opts.regions = Some(Region::parse_list(&next_arg(args, i, a)?)?);
            }
            "-i" | "--include" => {
                i += 1;
                opts.include_expr = Some(FilterExpr::parse(&next_arg(args, i, a)?)?);
            }
            "-e" | "--exclude" => {
                i += 1;
                opts.exclude_expr = Some(FilterExpr::parse(&next_arg(args, i, a)?)?);
            }
            "--threads" | "-@" => {
                i += 1;
                opts.threads = next_arg(args, i, a)?.parse::<usize>().map_err(|_| {
                    io::Error::new(io::ErrorKind::InvalidInput, "invalid --threads value")
                })?;
            }
            "-F" | "--fasta-ref" | "-d" | "--depth" | "-c" | "--collapse" => {
                // Accepted for bcftools CLI compatibility.
                i += 1;
                let _ = next_arg(args, i, a)?;
            }
            "-v" | "--verbose" => {}
            s if s.starts_with('-') && s != "-" => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("unknown stats option '{s}'"),
                ));
            }
            _ => positional.push(a.to_string()),
        }
        i += 1;
    }
    if let Some(p) = positional.first() {
        opts.input = p.clone();
    }
    Ok(opts)
}

#[derive(Clone)]
struct RecordFilter {
    apply_filters: Option<HashSet<String>>,
    regions: Option<Vec<Region>>,
    include_expr: Option<FilterExpr>,
    exclude_expr: Option<FilterExpr>,
}

impl RecordFilter {
    #[inline]
    fn passes(&self, rec: &VcfRecordRef<'_>) -> bool {
        if let Some(regs) = &self.regions {
            let end = rec.end_pos();
            if !regs.iter().any(|r| r.overlaps(rec.chrom, rec.pos, end)) {
                return false;
            }
        }
        if let Some(allowed) = &self.apply_filters {
            if !rec.filter.split(';').any(|tok| allowed.contains(tok)) {
                return false;
            }
        }
        if let Some(expr) = &self.include_expr {
            if !expr.eval(rec) {
                return false;
            }
        }
        if let Some(expr) = &self.exclude_expr {
            if expr.eval(rec) {
                return false;
            }
        }
        true
    }
}

fn process_chunk(
    chunk: &[u8],
    filter: &RecordFilter,
    sample_indices: &[usize],
    all_samples: bool,
    acc: &mut StatsAccum,
) -> io::Result<()> {
    let text = std::str::from_utf8(chunk)
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, format!("UTF-8 error: {e}")))?;
    for raw in text.split('\n') {
        let line = raw.trim_end_matches('\r');
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let rec = VcfRecordRef::parse(line)?;
        if filter.passes(&rec) {
            acc.record_site(&rec, sample_indices, all_samples);
        }
    }
    Ok(())
}

fn write_tsv<W: Write + ?Sized>(
    w: &mut W,
    input_name: &str,
    sample_names: &[String],
    acc: &StatsAccum,
) -> io::Result<()> {
    writeln!(w, "# This file was produced by bcftools-rs stats.")?;
    writeln!(w, "# ID\t[2]id\t[3]tab-separated file names")?;
    writeln!(w, "ID\t0\t{input_name}")?;

    writeln!(w, "# SN, Summary numbers:")?;
    writeln!(w, "# SN\t[2]id\t[3]key\t[4]value")?;
    writeln!(w, "SN\t0\tnumber of samples:\t{}", sample_names.len())?;
    writeln!(w, "SN\t0\tnumber of records:\t{}", acc.n_records)?;
    writeln!(w, "SN\t0\tnumber of no-ALTs:\t{}", acc.n_no_alts)?;
    writeln!(w, "SN\t0\tnumber of SNPs:\t{}", acc.n_snps)?;
    writeln!(w, "SN\t0\tnumber of MNPs:\t{}", acc.n_mnps)?;
    writeln!(w, "SN\t0\tnumber of indels:\t{}", acc.n_indels)?;
    writeln!(w, "SN\t0\tnumber of others:\t{}", acc.n_others)?;
    writeln!(w, "SN\t0\tnumber of multiallelic sites:\t{}", acc.n_multiallelic)?;
    writeln!(
        w,
        "SN\t0\tnumber of multiallelic SNP sites:\t{}",
        acc.n_multiallelic_snps
    )?;

    let titv = if acc.tv > 0 {
        acc.ts as f64 / acc.tv as f64
    } else {
        0.0
    };
    let titv_1st = if acc.tv_1st > 0 {
        acc.ts_1st as f64 / acc.tv_1st as f64
    } else {
        0.0
    };
    writeln!(w, "# TSTV, transitions/transversions:")?;
    writeln!(
        w,
        "# TSTV\t[2]id\t[3]ts\t[4]tv\t[5]ts/tv\t[6]ts (1st ALT)\t[7]tv (1st ALT)\t[8]ts/tv (1st ALT)"
    )?;
    writeln!(
        w,
        "TSTV\t0\t{}\t{}\t{:.2}\t{}\t{}\t{:.2}",
        acc.ts, acc.tv, titv, acc.ts_1st, acc.tv_1st, titv_1st
    )?;

    if !sample_names.is_empty() {
        writeln!(w, "# SiS, Singleton stats:")?;
        writeln!(
            w,
            "# SiS\t[2]id\t[3]allele count\t[4]number of SNPs\t[5]number of transitions\t[6]number of transversions\t[7]number of indels\t[8]repeat-consistent\t[9]repeat-inconsistent\t[10]not applicable"
        )?;
        if !acc.sis.is_empty() {
            writeln!(
                w,
                "SiS\t0\t1\t{}\t{}\t{}\t{}\t0\t0\t{}",
                acc.sis.n_snps, acc.sis.n_ts, acc.sis.n_tv, acc.sis.n_indels, acc.sis.n_indels
            )?;
        }

        writeln!(w, "# AF, Stats by non-reference allele frequency:")?;
        writeln!(
            w,
            "# AF\t[2]id\t[3]allele frequency\t[4]number of SNPs\t[5]number of transitions\t[6]number of transversions\t[7]number of indels\t[8]repeat-consistent\t[9]repeat-inconsistent\t[10]not applicable"
        )?;
        for (&bin, ab) in &acc.af {
            if !ab.is_empty() {
                writeln!(
                    w,
                    "AF\t0\t{:.6}\t{}\t{}\t{}\t{}\t0\t0\t{}",
                    bin as f64 / 100.0,
                    ab.n_snps,
                    ab.n_ts,
                    ab.n_tv,
                    ab.n_indels,
                    ab.n_indels
                )?;
            }
        }
    }

    writeln!(w, "# QUAL, Quality distribution:")?;
    writeln!(
        w,
        "# QUAL\t[2]id\t[3]Quality\t[4]number of SNPs\t[5]number of transitions (1st ALT)\t[6]number of transversions (1st ALT)\t[7]number of indels"
    )?;
    for (&qkey, qb) in &acc.qual {
        match qkey {
            None => writeln!(
                w,
                "QUAL\t0\t.\t{}\t{}\t{}\t{}",
                qb.n_snps, qb.n_ts_1st, qb.n_tv_1st, qb.n_indels
            )?,
            Some(q10) => writeln!(
                w,
                "QUAL\t0\t{}.{}\t{}\t{}\t{}\t{}",
                q10 / 10,
                q10 % 10,
                qb.n_snps,
                qb.n_ts_1st,
                qb.n_tv_1st,
                qb.n_indels
            )?,
        }
    }

    writeln!(w, "# IDD, InDel distribution:")?;
    writeln!(
        w,
        "# IDD\t[2]id\t[3]length (deletions negative)\t[4]number of sites\t[5]number of genotypes\t[6]mean VAF"
    )?;
    for (&len, ib) in &acc.idd {
        if ib.vaf_count > 0 {
            let mean_vaf = ib.vaf_sum / ib.vaf_count as f64;
            writeln!(
                w,
                "IDD\t0\t{len}\t{}\t{}\t{mean_vaf:.2}",
                ib.n_sites, ib.n_genotypes
            )?;
        } else {
            writeln!(w, "IDD\t0\t{len}\t{}\t{}\t.", ib.n_sites, ib.n_genotypes)?;
        }
    }

    writeln!(w, "# ST, Substitution types:")?;
    writeln!(w, "# ST\t[2]id\t[3]type\t[4]count")?;
    for i in 0..12 {
        writeln!(w, "ST\t0\t{}\t{}", SUB12_LABELS[i], acc.sub12[i])?;
    }

    let total_gt_dp: u64 = acc.dp_gt.values().sum::<u64>() + acc.dp_gt_over;
    let total_site_dp: u64 = acc.dp_site.values().sum::<u64>() + acc.dp_site_over;
    let mut dp_keys: BTreeMap<u32, (u64, u64)> = BTreeMap::new();
    for (&k, &v) in &acc.dp_gt {
        dp_keys.entry(k).or_insert((0, 0)).0 = v;
    }
    for (&k, &v) in &acc.dp_site {
        dp_keys.entry(k).or_insert((0, 0)).1 = v;
    }
    writeln!(w, "# DP, Depth distribution:")?;
    writeln!(
        w,
        "# DP\t[2]id\t[3]bin\t[4]number of genotypes\t[5]fraction of genotypes (%)\t[6]number of sites\t[7]fraction of sites (%)"
    )?;
    for (bin, (ng, ns)) in dp_keys {
        let fg = if total_gt_dp > 0 {
            100.0 * ng as f64 / total_gt_dp as f64
        } else {
            0.0
        };
        let fs = if total_site_dp > 0 {
            100.0 * ns as f64 / total_site_dp as f64
        } else {
            0.0
        };
        writeln!(w, "DP\t0\t{bin}\t{ng}\t{fg:.6}\t{ns}\t{fs:.6}")?;
    }
    if acc.dp_gt_over > 0 || acc.dp_site_over > 0 {
        let fg = if total_gt_dp > 0 {
            100.0 * acc.dp_gt_over as f64 / total_gt_dp as f64
        } else {
            0.0
        };
        let fs = if total_site_dp > 0 {
            100.0 * acc.dp_site_over as f64 / total_site_dp as f64
        } else {
            0.0
        };
        writeln!(
            w,
            "DP\t0\t>{DP_MAX_BIN}\t{}\t{fg:.6}\t{}\t{fs:.6}",
            acc.dp_gt_over, acc.dp_site_over
        )?;
    }

    if !sample_names.is_empty() {
        writeln!(w, "# PSC, Per-sample counts:")?;
        writeln!(
            w,
            "# PSC\t[2]id\t[3]sample\t[4]nRefHom\t[5]nNonRefHom\t[6]nHets\t[7]nTransitions\t[8]nTransversions\t[9]nIndels\t[10]average depth\t[11]nSingletons\t[12]nHapRef\t[13]nHapAlt\t[14]nMissing"
        )?;
        for (name, p) in sample_names.iter().zip(&acc.psc) {
            writeln!(
                w,
                "PSC\t0\t{name}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.1}\t{}\t{}\t{}\t{}",
                p.n_ref_hom,
                p.n_non_ref_hom,
                p.n_hets,
                p.n_transitions,
                p.n_transversions,
                p.n_indels,
                p.avg_depth(),
                p.n_singletons,
                p.n_hap_ref,
                p.n_hap_alt,
                p.n_missing
            )?;
        }
    }
    Ok(())
}

fn json_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for c in s.chars() {
        match c {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\t' => out.push_str("\\t"),
            other => out.push(other),
        }
    }
    out
}

fn write_json<W: Write + ?Sized>(
    w: &mut W,
    input_name: &str,
    sample_names: &[String],
    acc: &StatsAccum,
) -> io::Result<()> {
    let titv = if acc.tv > 0 {
        acc.ts as f64 / acc.tv as f64
    } else {
        0.0
    };
    let titv_1st = if acc.tv_1st > 0 {
        acc.ts_1st as f64 / acc.tv_1st as f64
    } else {
        0.0
    };
    writeln!(w, "{{")?;
    writeln!(w, "  \"input\": \"{}\",", json_escape(input_name))?;
    writeln!(w, "  \"summary\": {{")?;
    writeln!(w, "    \"samples\": {},", sample_names.len())?;
    writeln!(w, "    \"records\": {},", acc.n_records)?;
    writeln!(w, "    \"no_alts\": {},", acc.n_no_alts)?;
    writeln!(w, "    \"snps\": {},", acc.n_snps)?;
    writeln!(w, "    \"mnps\": {},", acc.n_mnps)?;
    writeln!(w, "    \"indels\": {},", acc.n_indels)?;
    writeln!(w, "    \"others\": {},", acc.n_others)?;
    writeln!(w, "    \"multiallelic_sites\": {},", acc.n_multiallelic)?;
    writeln!(w, "    \"multiallelic_snp_sites\": {}", acc.n_multiallelic_snps)?;
    writeln!(w, "  }},")?;
    writeln!(w, "  \"tstv\": {{")?;
    writeln!(w, "    \"ts\": {},", acc.ts)?;
    writeln!(w, "    \"tv\": {},", acc.tv)?;
    writeln!(w, "    \"ts_tv_ratio\": {:.6},", titv)?;
    writeln!(w, "    \"ts_1st_alt\": {},", acc.ts_1st)?;
    writeln!(w, "    \"tv_1st_alt\": {},", acc.tv_1st)?;
    writeln!(w, "    \"ts_tv_ratio_1st_alt\": {:.6}", titv_1st)?;
    writeln!(w, "  }},")?;

    writeln!(w, "  \"substitutions\": {{")?;
    for i in 0..12 {
        let comma = if i + 1 < 12 { "," } else { "" };
        writeln!(w, "    \"{}\": {}{comma}", SUB12_LABELS[i], acc.sub12[i])?;
    }
    writeln!(w, "  }},")?;

    writeln!(w, "  \"indel_lengths\": {{")?;
    let idd_len = acc.idd.len();
    for (idx, (&len, ib)) in acc.idd.iter().enumerate() {
        let comma = if idx + 1 < idd_len { "," } else { "" };
        writeln!(
            w,
            "    \"{len}\": {{\"sites\": {}, \"genotypes\": {}}}{comma}",
            ib.n_sites, ib.n_genotypes
        )?;
    }
    writeln!(w, "  }},")?;

    writeln!(w, "  \"per_sample\": [")?;
    for (idx, (name, p)) in sample_names.iter().zip(&acc.psc).enumerate() {
        let comma = if idx + 1 < sample_names.len() { "," } else { "" };
        writeln!(
            w,
            "    {{\"sample\": \"{}\", \"nRefHom\": {}, \"nNonRefHom\": {}, \"nHets\": {}, \"nTransitions\": {}, \"nTransversions\": {}, \"nIndels\": {}, \"average_depth\": {:.3}, \"nSingletons\": {}, \"nHapRef\": {}, \"nHapAlt\": {}, \"nMissing\": {}}}{comma}",
            json_escape(name),
            p.n_ref_hom,
            p.n_non_ref_hom,
            p.n_hets,
            p.n_transitions,
            p.n_transversions,
            p.n_indels,
            p.avg_depth(),
            p.n_singletons,
            p.n_hap_ref,
            p.n_hap_alt,
            p.n_missing
        )?;
    }
    writeln!(w, "  ]")?;
    writeln!(w, "}}")?;
    Ok(())
}

/// Runs `bcftools-rs stats`.
pub fn run(args: &[String]) -> io::Result<()> {
    let opts = parse_args(args)?;
    let mut reader = open_input(&opts.input, opts.threads)?;
    let (header, first_line) = VcfHeader::read_from(&mut reader)?;

    let (sample_indices, all_samples) = match &opts.samples_spec {
        Some(spec) => {
            let idxs = resolve_sample_indices(&header.samples, spec)?;
            let all = idxs.len() == header.samples.len()
                && idxs.iter().enumerate().all(|(i, &v)| i == v);
            (idxs, all)
        }
        None => ((0..header.samples.len()).collect(), true),
    };
    let sample_names: Vec<String> = sample_indices
        .iter()
        .map(|&i| header.samples[i].clone())
        .collect();

    let filter = RecordFilter {
        apply_filters: opts.apply_filters,
        regions: opts.regions,
        include_expr: opts.include_expr,
        exclude_expr: opts.exclude_expr,
    };

    let mut total_acc = StatsAccum::new(sample_names.len());
    if let Some(fl) = first_line {
        process_chunk(fl.as_bytes(), &filter, &sample_indices, all_samples, &mut total_acc)?;
    }

    if opts.threads <= 1 {
        let mut line = String::new();
        loop {
            line.clear();
            let n = reader.read_line(&mut line)?;
            if n == 0 {
                break;
            }
            let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
            if trimmed.is_empty() || trimmed.starts_with('#') {
                continue;
            }
            let rec = VcfRecordRef::parse(trimmed)?;
            if filter.passes(&rec) {
                total_acc.record_site(&rec, &sample_indices, all_samples);
            }
        }
    } else {
        let n_workers = opts.threads;
        let mut worker_txs = Vec::with_capacity(n_workers);
        let mut handles = Vec::with_capacity(n_workers);
        for _ in 0..n_workers {
            let (tx, rx) = mpsc::sync_channel::<Vec<u8>>(4);
            worker_txs.push(tx);
            let flt = filter.clone();
            let sidx = sample_indices.clone();
            let n_samp = sample_names.len();
            handles.push(thread::spawn(move || -> io::Result<StatsAccum> {
                let mut acc = StatsAccum::new(n_samp);
                while let Ok(chunk) = rx.recv() {
                    process_chunk(&chunk, &flt, &sidx, all_samples, &mut acc)?;
                }
                Ok(acc)
            }));
        }

        // Stream newline-aligned chunks into worker channels to bound peak RSS.
        let mut buf = Vec::with_capacity(CHUNK_BYTES + 4096);
        let mut chunk_idx = 0usize;
        let mut line = Vec::with_capacity(1024);
        loop {
            line.clear();
            let n = reader.read_until(b'\n', &mut line)?;
            if n == 0 {
                break;
            }
            buf.extend_from_slice(&line);
            if buf.len() >= CHUNK_BYTES {
                let send_buf = std::mem::replace(&mut buf, Vec::with_capacity(CHUNK_BYTES + 4096));
                let _ = worker_txs[chunk_idx % n_workers].send(send_buf);
                chunk_idx += 1;
            }
        }
        if !buf.is_empty() {
            let _ = worker_txs[chunk_idx % n_workers].send(buf);
        }
        drop(worker_txs);

        for h in handles {
            let part = h
                .join()
                .map_err(|_| io::Error::other("stats worker panicked"))??;
            total_acc.merge(&part);
        }
    }

    if let Some(jpath) = &opts.json_out {
        let mut jf = BufWriter::new(File::create(jpath)?);
        write_json(&mut jf, &opts.input, &sample_names, &total_acc)?;
        jf.flush()?;
    }

    let mut out: Box<dyn Write> = match opts.output.as_deref() {
        Some(p) if p != "-" => Box::new(BufWriter::new(File::create(p)?)),
        _ => Box::new(BufWriter::new(io::stdout())),
    };
    if opts.json_only {
        write_json(&mut *out, &opts.input, &sample_names, &total_acc)?;
    } else {
        write_tsv(&mut *out, &opts.input, &sample_names, &total_acc)?;
    }
    out.flush()?;
    Ok(())
}
