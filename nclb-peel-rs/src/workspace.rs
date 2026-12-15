use std::collections::{BTreeMap, HashMap, HashSet};

use crate::features::{derive_tnf_norm_and_clr, TNF_DIM};
use crate::io::{ContigDomain, LoadedFeatures, Taxon};
use crate::linalg::{compute_n50, unweighted_quantile, weighted_quantile};
use crate::markers::{CheckmScore, ContigMarkers, MarkerModel, MarkerScratch};

/// Observable quality and coherence metrics for a contig subset, matching NCLB `BinMetrics`.
#[derive(Debug, Clone)]
#[allow(dead_code)]
pub struct BinMetrics {
    pub n_contigs: usize,
    pub total_bp: u64,
    pub n50: u32,
    pub max_contig_bp: u32,
    pub marker_domain_idx: usize,
    pub completeness: f64,
    pub contamination: f64,
    pub q5_score: f64,
    pub n_unique_markers: usize,
    pub n_total_marker_hits: usize,
    pub n_duplicated_markers: usize,
    pub gc_mean: f64,
    pub gc_std: f64,
    pub tnf_cos_mean: f64,
    pub tnf_clr_dist_mean: f64,
    pub depth_log2_mad: f64,
    pub total_depth_mean: f64,
    pub cov_corr_mean: Option<f64>,
    pub classified_bp_frac: f64,
    pub dom_domain: String,
    pub dom_phylum: String,
    pub dom_family: String,
    pub dom_genus: String,
    pub phylum_purity: f64,
    pub family_purity: f64,
    pub genus_purity: f64,
    pub euk_host_bp: u64,
    pub euk_host_frac: f64,
    pub host_bp: u64,
    pub host_frac: f64,
    pub is_host_bin: bool,
    pub is_euk_bin: bool,
    pub outlier_tail_n: usize,
    pub outlier_tail_bp: u64,
    pub outlier_tail_frac: f64,
}

/// Length-weighted centroid and robust dispersion statistics for a bin.
#[derive(Debug, Clone)]
#[allow(dead_code)]
pub struct BinDispersion {
    pub c_clr: [f64; TNF_DIM],
    pub clr_med: f64,
    pub clr_mad: f64,
    pub clr_dists: Vec<f64>,
    pub c_norm: [f64; TNF_DIM],
    pub gc_med: f64,
    pub gc_mad: f64,
    pub log2_depth_med: f64,
    pub log2_depth_mad: f64,
    pub log2_depths: Vec<f64>,
    pub prof: Vec<f64>,
    pub prof_std: f64,
    pub prof_norm: f64,
    pub rms_med: f64,
    pub rms_mad: f64,
    pub tot_l2_med: f64,
}

/// Vectorized contig feature store and mutable bin assignment workspace.
#[allow(dead_code)]
pub struct Workspace {
    pub names: Vec<String>,
    pub name_to_id: HashMap<String, u32>,
    pub lengths: Vec<u32>,
    pub gc: Vec<f32>,
    pub tnf_norm: Vec<f32>,
    pub tnf_clr: Vec<f32>,
    pub depths: Vec<f32>,
    pub log_depths: Vec<f32>,
    pub mean_depth: Vec<f32>,
    pub total_depth: Vec<f32>,
    pub total_depth_l2: Vec<f64>,
    pub n_samples: usize,
    pub markers: ContigMarkers,
    pub marker_model: MarkerModel,
    pub taxonomy: Vec<Option<Taxon>>,
    pub bin_to_contigs: BTreeMap<String, Vec<u32>>,
    pub contig_to_bin: Vec<Option<String>>,
    pub passthrough: Vec<(String, String)>,
    pub passthrough_only_bins: HashSet<String>,
}

/// Computes multi-sample log2-depth profile similarity of a single contig/bin vector `v` against `ref_prof`.
/// Returns `(rms, pcos, pr, active_lower_diff)`.
#[inline]
pub fn profile_similarity_one(
    v: &[f64],
    ref_prof: &[f64],
    ref_prof_std: f64,
    ref_prof_norm: f64,
) -> (f64, f64, f64, f64) {
    let n_s = ref_prof.len();
    let mut sum_sq = 0.0f64;
    let mut dot = 0.0f64;
    let mut v_norm2 = 0.0f64;
    let mut v_sum = 0.0f64;
    for s in 0..n_s {
        let vi = v[s];
        let ri = ref_prof[s];
        let d = vi - ri;
        sum_sq += d * d;
        dot += vi * ri;
        v_norm2 += vi * vi;
        v_sum += vi;
    }
    let rms = (sum_sq / (n_s.max(1) as f64)).sqrt();
    let denom = (v_norm2.sqrt() * ref_prof_norm.max(1e-6)).max(1e-6);
    let pcos = dot / denom;

    let pr = if n_s > 1 && ref_prof_std > 0.05 {
        let v_mean = v_sum / (n_s as f64);
        let mut v_var = 0.0f64;
        for s in 0..n_s {
            let dv = v[s] - v_mean;
            v_var += dv * dv;
        }
        let v_std = (v_var / (n_s as f64)).sqrt();
        if v_std > 0.05 {
            let r_mean: f64 = ref_prof.iter().sum::<f64>() / (n_s as f64);
            let mut cov = 0.0f64;
            for s in 0..n_s {
                cov += ((v[s] - v_mean) / v_std) * ((ref_prof[s] - r_mean) / ref_prof_std);
            }
            cov / (n_s as f64)
        } else {
            0.0
        }
    } else {
        pcos
    };

    let mut active_diffs = Vec::with_capacity(n_s);
    let mut min_all = f64::INFINITY;
    for s in 0..n_s {
        let d = v[s] - ref_prof[s];
        if d < min_all {
            min_all = d;
        }
        if ref_prof[s] >= 0.5 {
            active_diffs.push(d);
        }
    }
    let active_lower_diff = if active_diffs.is_empty() {
        min_all
    } else if active_diffs.len() >= 5 {
        unweighted_quantile(&active_diffs, 0.10)
    } else {
        active_diffs
            .iter()
            .copied()
            .fold(f64::INFINITY, f64::min)
    };

    (rms, pcos, pr, active_lower_diff)
}

impl Workspace {
    pub fn new(
        loaded: LoadedFeatures,
        markers: ContigMarkers,
        marker_model: MarkerModel,
        taxonomy: Vec<Option<Taxon>>,
        initial_bins: Vec<(String, String)>,
        threads: usize,
    ) -> Self {
        let n = loaded.names.len();
        let n_samples = loaded.n_samples.max(1);
        let (tnf_norm, tnf_clr) = derive_tnf_norm_and_clr(&loaded.tnf, n, threads);

        let mut log_depths = vec![0.0f32; n * n_samples];
        let mut mean_depth = vec![0.0f32; n];
        let mut total_depth = vec![0.0f32; n];
        let mut total_depth_l2 = vec![0.0f64; n];

        for i in 0..n {
            let base = i * n_samples;
            let mut sum = 0.0f64;
            for s in 0..n_samples {
                let d = loaded.depths[base + s];
                let d_clip = d.max(0.0);
                log_depths[base + s] = (d_clip + 1.0).log2();
                sum += d as f64;
            }
            mean_depth[i] = (sum / (n_samples as f64)) as f32;
            total_depth[i] = sum as f32;
            total_depth_l2[i] = (sum.max(0.0) + 1.0).log2();
        }

        let mut bin_sets: BTreeMap<String, Vec<u32>> = BTreeMap::new();
        let mut contig_to_bin: Vec<Option<String>> = vec![None; n];
        let mut passthrough: Vec<(String, String)> = Vec::new();

        for (cid, bid) in initial_bins {
            if let Some(&idx) = loaded.name_to_id.get(&cid) {
                if !bid.is_empty() {
                    bin_sets.entry(bid.clone()).or_default().push(idx);
                    contig_to_bin[idx as usize] = Some(bid);
                }
            } else if !bid.is_empty() {
                passthrough.push((cid, bid));
            }
        }
        for members in bin_sets.values_mut() {
            members.sort_unstable();
            members.dedup();
        }
        let passthrough_only_bins: HashSet<String> = passthrough
            .iter()
            .map(|(_, bid)| bid)
            .filter(|bid| !bin_sets.contains_key(*bid))
            .cloned()
            .collect();

        Self {
            names: loaded.names,
            name_to_id: loaded.name_to_id,
            lengths: loaded.lengths,
            gc: loaded.gc,
            tnf_norm,
            tnf_clr,
            depths: loaded.depths,
            log_depths,
            mean_depth,
            total_depth,
            total_depth_l2,
            n_samples,
            markers,
            marker_model,
            taxonomy,
            bin_to_contigs: bin_sets,
            contig_to_bin,
            passthrough,
            passthrough_only_bins,
        }
    }

    #[inline]
    pub fn n_contigs(&self) -> usize {
        self.names.len()
    }

    #[inline]
    pub fn tnf_norm_row(&self, cid: u32) -> &[f32] {
        let base = (cid as usize) * TNF_DIM;
        &self.tnf_norm[base..base + TNF_DIM]
    }

    #[inline]
    pub fn tnf_clr_row(&self, cid: u32) -> &[f32] {
        let base = (cid as usize) * TNF_DIM;
        &self.tnf_clr[base..base + TNF_DIM]
    }

    #[inline]
    pub fn depths_row(&self, cid: u32) -> &[f32] {
        let base = (cid as usize) * self.n_samples;
        &self.depths[base..base + self.n_samples]
    }

    #[inline]
    pub fn log_depths_row(&self, cid: u32) -> &[f32] {
        let base = (cid as usize) * self.n_samples;
        &self.log_depths[base..base + self.n_samples]
    }

    #[inline]
    pub fn contig_domain(&self, cid: u32) -> ContigDomain {
        self.taxonomy[cid as usize]
            .as_ref()
            .map_or(ContigDomain::Unknown, |t| t.kind)
    }

    pub fn score_markers(&self, indices: &[u32], scratch: &mut MarkerScratch) -> CheckmScore {
        self.marker_model
            .score_contigs(indices, &self.markers, scratch)
    }

    /// Computes length-weighted `tnf_cos_mean` and multi-sample `cov_corr_mean` without full metric overhead.
    pub fn compute_coherence_fast(&self, indices: &[u32]) -> (f64, Option<f64>) {
        let n = indices.len();
        if n == 0 {
            return (0.0, None);
        }
        let mut total_w = 0.0f64;
        let mut c_norm = [0.0f64; TNF_DIM];
        for &cid in indices {
            let w = self.lengths[cid as usize] as f64;
            total_w += w;
            let row = self.tnf_norm_row(cid);
            for j in 0..TNF_DIM {
                c_norm[j] += w * (row[j] as f64);
            }
        }
        let inv_w = 1.0 / total_w.max(1.0);
        let mut cn2 = 0.0f64;
        for j in 0..TNF_DIM {
            c_norm[j] *= inv_w;
            cn2 += c_norm[j] * c_norm[j];
        }
        let cn = cn2.sqrt();
        if cn > 0.0 {
            for j in 0..TNF_DIM {
                c_norm[j] /= cn;
            }
        }
        let mut tnf_cos_mean = 0.0f64;
        for &cid in indices {
            let w_n = (self.lengths[cid as usize] as f64) * inv_w;
            let row = self.tnf_norm_row(cid);
            let mut dot = 0.0f64;
            for j in 0..TNF_DIM {
                dot += (row[j] as f64) * c_norm[j];
            }
            tnf_cos_mean += w_n * dot;
        }

        let cov_corr_mean = if self.n_samples > 1 && n >= 2 {
            let ns = self.n_samples;
            let mut c_d = vec![0.0f64; ns];
            for &cid in indices {
                let w = self.lengths[cid as usize] as f64;
                let dr = self.depths_row(cid);
                for s in 0..ns {
                    c_d[s] += w * (dr[s] as f64);
                }
            }
            for s in 0..ns {
                c_d[s] *= inv_w;
            }
            let c_mean: f64 = c_d.iter().sum::<f64>() / (ns as f64);
            let c_std = (c_d.iter().map(|&x| (x - c_mean).powi(2)).sum::<f64>() / (ns as f64)).sqrt();
            if c_std > 0.0 {
                let c_z: Vec<f64> = c_d.iter().map(|&x| (x - c_mean) / c_std).collect();
                let mut w_sum_valid = 0.0f64;
                let mut corr_acc = 0.0f64;
                for &cid in indices {
                    let dr = self.depths_row(cid);
                    let mut m = 0.0f64;
                    for s in 0..ns {
                        m += dr[s] as f64;
                    }
                    m /= ns as f64;
                    let mut var = 0.0f64;
                    for s in 0..ns {
                        let dv = (dr[s] as f64) - m;
                        var += dv * dv;
                    }
                    let sd = (var / (ns as f64)).sqrt();
                    if sd > 0.0 {
                        let mut corr = 0.0f64;
                        for s in 0..ns {
                            corr += (((dr[s] as f64) - m) / sd) * c_z[s];
                        }
                        corr /= ns as f64;
                        let w = self.lengths[cid as usize] as f64;
                        corr_acc += w * corr;
                        w_sum_valid += w;
                    }
                }
                if w_sum_valid > 0.0 {
                    Some(corr_acc / w_sum_valid)
                } else {
                    None
                }
            } else {
                None
            }
        } else {
            None
        };

        (tnf_cos_mean, cov_corr_mean)
    }

    /// Computes full observable metrics matching NCLB `MetagenomeWorkspace.compute_metrics`.
    pub fn compute_metrics(&self, indices: &[u32], scratch: &mut MarkerScratch) -> BinMetrics {
        let n = indices.len();
        if n == 0 {
            return BinMetrics {
                n_contigs: 0,
                total_bp: 0,
                n50: 0,
                max_contig_bp: 0,
                marker_domain_idx: self.marker_model.bacteria_idx.unwrap_or(0),
                completeness: 0.0,
                contamination: 0.0,
                q5_score: 0.0,
                n_unique_markers: 0,
                n_total_marker_hits: 0,
                n_duplicated_markers: 0,
                gc_mean: 0.0,
                gc_std: 0.0,
                tnf_cos_mean: 0.0,
                tnf_clr_dist_mean: 0.0,
                depth_log2_mad: 0.0,
                total_depth_mean: 0.0,
                cov_corr_mean: None,
                classified_bp_frac: 0.0,
                dom_domain: String::new(),
                dom_phylum: String::new(),
                dom_family: String::new(),
                dom_genus: String::new(),
                phylum_purity: 0.0,
                family_purity: 0.0,
                genus_purity: 0.0,
                euk_host_bp: 0,
                euk_host_frac: 0.0,
                host_bp: 0,
                host_frac: 0.0,
                is_host_bin: false,
                is_euk_bin: false,
                outlier_tail_n: 0,
                outlier_tail_bp: 0,
                outlier_tail_frac: 0.0,
            };
        }

        let mut lens_u32 = Vec::with_capacity(n);
        let mut w = Vec::with_capacity(n);
        let mut total_bp = 0u64;
        let mut max_bp = 0u32;
        for &cid in indices {
            let l = self.lengths[cid as usize];
            lens_u32.push(l);
            w.push(l as f64);
            total_bp += l as u64;
            if l > max_bp {
                max_bp = l;
            }
        }
        let inv_bp = 1.0 / (total_bp.max(1) as f64);
        let n50 = compute_n50(&lens_u32);
        let ms = self.score_markers(indices, scratch);

        // GC (length-weighted).
        let mut gcs = Vec::with_capacity(n);
        let mut gc_mean = 0.0f64;
        for (k, &cid) in indices.iter().enumerate() {
            let g = self.gc[cid as usize] as f64;
            gcs.push(g);
            gc_mean += (w[k] * inv_bp) * g;
        }
        let mut gc_var = 0.0f64;
        for k in 0..n {
            let d = gcs[k] - gc_mean;
            gc_var += (w[k] * inv_bp) * d * d;
        }
        let gc_std = gc_var.sqrt();

        // TNF centroids (L2-norm and CLR).
        let mut c_norm = [0.0f64; TNF_DIM];
        let mut c_clr = [0.0f64; TNF_DIM];
        for (k, &cid) in indices.iter().enumerate() {
            let wk = w[k] * inv_bp;
            let rn = self.tnf_norm_row(cid);
            let rc = self.tnf_clr_row(cid);
            for j in 0..TNF_DIM {
                c_norm[j] += wk * (rn[j] as f64);
                c_clr[j] += wk * (rc[j] as f64);
            }
        }
        let cn: f64 = c_norm.iter().map(|x| x * x).sum::<f64>().sqrt();
        if cn > 0.0 {
            for j in 0..TNF_DIM {
                c_norm[j] /= cn;
            }
        }

        let mut cos_sims = Vec::with_capacity(n);
        let mut clr_dists = Vec::with_capacity(n);
        let mut tnf_cos_mean = 0.0f64;
        let mut tnf_clr_dist_mean = 0.0f64;
        for (k, &cid) in indices.iter().enumerate() {
            let wn = w[k] * inv_bp;
            let rn = self.tnf_norm_row(cid);
            let rc = self.tnf_clr_row(cid);
            let mut dot = 0.0f64;
            let mut d2 = 0.0f64;
            for j in 0..TNF_DIM {
                dot += (rn[j] as f64) * c_norm[j];
                let diff = (rc[j] as f64) - c_clr[j];
                d2 += diff * diff;
            }
            let dist = d2.sqrt();
            cos_sims.push(dot);
            clr_dists.push(dist);
            tnf_cos_mean += wn * dot;
            tnf_clr_dist_mean += wn * dist;
        }

        // Depth stats.
        let mut log2_d = Vec::with_capacity(n);
        let mut total_depth_mean = 0.0f64;
        for (k, &cid) in indices.iter().enumerate() {
            let dm = (self.mean_depth[cid as usize] as f64).max(0.0);
            log2_d.push((dm + 1.0).log2());
            total_depth_mean += (w[k] * inv_bp) * (self.total_depth[cid as usize] as f64);
        }
        let log2_med = weighted_quantile(&log2_d, &w, 0.5);
        let log2_abs: Vec<f64> = log2_d.iter().map(|&v| (v - log2_med).abs()).collect();
        let depth_log2_mad = weighted_quantile(&log2_abs, &w, 0.5);

        let cov_corr_mean = if self.n_samples > 1 && n >= 2 {
            self.compute_coherence_fast(indices).1
        } else {
            None
        };

        // Taxonomy & host/euk summary.
        let mut rank_bp: [HashMap<&str, u64>; 7] = Default::default();
        let mut classified_bp = 0u64;
        let mut euk_host_bp = 0u64;
        let mut host_bp = 0u64;
        for (k, &cid) in indices.iter().enumerate() {
            let len_u64 = lens_u32[k] as u64;
            if let Some(ref tax) = self.taxonomy[cid as usize] {
                match tax.kind {
                    ContigDomain::Host => {
                        host_bp += len_u64;
                        euk_host_bp += len_u64;
                    }
                    ContigDomain::Eukaryote => {
                        euk_host_bp += len_u64;
                    }
                    _ => {}
                }
                let mut has_any = false;
                for r_i in 0..7 {
                    let val = tax.ranks[r_i].as_str();
                    if !val.is_empty() {
                        *rank_bp[r_i].entry(val).or_insert(0) += len_u64;
                        has_any = true;
                    }
                }
                if has_any {
                    classified_bp += len_u64;
                }
            }
        }
        let classified_bp_frac = (classified_bp as f64) * inv_bp;
        let euk_host_frac = (euk_host_bp as f64) * inv_bp;
        let host_frac = (host_bp as f64) * inv_bp;

        let top_rank = |map: &HashMap<&str, u64>| -> (String, f64) {
            let tot: u64 = map.values().sum();
            if tot == 0 {
                return (String::new(), 0.0);
            }
            let (best_k, best_v) = map
                .iter()
                .max_by(|(k1, v1), (k2, v2)| v1.cmp(v2).then_with(|| k2.cmp(k1)))
                .unwrap();
            ((*best_k).to_owned(), (*best_v as f64) / (tot as f64))
        };

        let (dom_domain, _) = top_rank(&rank_bp[0]);
        let (dom_phylum, phylum_purity) = top_rank(&rank_bp[1]);
        let (dom_family, family_purity) = top_rank(&rank_bp[4]);
        let (dom_genus, genus_purity) = top_rank(&rank_bp[5]);

        let is_host_bin = host_frac >= 0.50 && ms.completeness < 5.0 && ms.n_unique <= 2;
        let is_euk_bin = !is_host_bin && (dom_domain == "Eukaryota" || euk_host_frac >= 0.50);

        // Stealth outlier tail summary (matching workspace.py:863-960).
        let mut outlier_tail_n = 0usize;
        let mut outlier_tail_bp = 0u64;
        if n >= 5 {
            let clr_med = weighted_quantile(&clr_dists, &w, 0.5);
            let clr_abs: Vec<f64> = clr_dists.iter().map(|&v| (v - clr_med).abs()).collect();
            let clr_mad = (weighted_quantile(&clr_abs, &w, 0.5) * 1.4826).max(0.45);
            let gc_med = weighted_quantile(&gcs, &w, 0.5);
            let clr_thresh = (clr_med + 3.2 * clr_mad).max(6.2);

            let (ref_prof, ref_std, ref_norm) = if self.n_samples > 1 {
                let ns = self.n_samples;
                let mut rp = vec![0.0f64; ns];
                for (k, &cid) in indices.iter().enumerate() {
                    let wn = w[k] * inv_bp;
                    let ld = self.log_depths_row(cid);
                    for s in 0..ns {
                        rp[s] += wn * (ld[s] as f64);
                    }
                }
                let mean = rp.iter().sum::<f64>() / (ns as f64);
                let std = (rp.iter().map(|&x| (x - mean).powi(2)).sum::<f64>() / (ns as f64)).sqrt();
                let norm = rp.iter().map(|&x| x * x).sum::<f64>().sqrt();
                (Some(rp), std, norm)
            } else {
                (None, 0.0, 0.0)
            };

            let mut vbuf = vec![0.0f64; self.n_samples];
            for pos_i in 0..n {
                let cid = indices[pos_i];
                let c_dist = clr_dists[pos_i];
                let c_cos = cos_sims[pos_i];
                let d_dev = (log2_d[pos_i] - log2_med).abs();
                let g_dev = (gcs[pos_i] - gc_med).abs();
                let tax_i = self.taxonomy[cid as usize].as_ref();

                if let Some(ref rp) = ref_prof {
                    let ld = self.log_depths_row(cid);
                    for s in 0..self.n_samples {
                        vbuf[s] = ld[s] as f64;
                    }
                    let (rms_i, _, pr_i, _) = profile_similarity_one(&vbuf, rp, ref_std, ref_norm);
                    if pr_i >= 0.95 && rms_i <= 0.35 {
                        let cross_phy = tax_i.map_or(false, |t| {
                            classified_bp_frac >= 0.25
                                && !dom_phylum.is_empty()
                                && phylum_purity >= 0.70
                                && !t.ranks[1].is_empty()
                                && t.ranks[1] != dom_phylum
                                && g_dev >= 0.08
                        });
                        if !cross_phy {
                            continue;
                        }
                    }
                }

                let strong_comp =
                    c_dist >= clr_thresh && (c_cos < 0.92 || g_dev >= 0.04 || d_dev >= 0.7);
                let strong_depth_gc =
                    d_dev >= 1.3 && (g_dev >= 0.03 || c_dist >= clr_med + 2.2 * clr_mad);
                let strong_gc = g_dev >= 0.075 && c_dist >= clr_med + 2.0 * clr_mad;
                let mut tax_corr = false;
                if let Some(t) = tax_i {
                    if classified_bp_frac >= 0.25 {
                        if !dom_phylum.is_empty()
                            && phylum_purity >= 0.70
                            && !t.ranks[1].is_empty()
                            && t.ranks[1] != dom_phylum
                        {
                            if g_dev >= 0.025 || d_dev >= 0.5 || c_dist >= clr_med + 1.8 * clr_mad {
                                tax_corr = true;
                            }
                        } else if !dom_family.is_empty()
                            && family_purity >= 0.65
                            && !t.ranks[4].is_empty()
                            && t.ranks[4] != dom_family
                        {
                            if g_dev >= 0.035 || d_dev >= 0.65 || c_dist >= clr_med + 2.2 * clr_mad {
                                tax_corr = true;
                            }
                        }
                    }
                }
                if strong_comp || strong_depth_gc || strong_gc || tax_corr {
                    outlier_tail_n += 1;
                    outlier_tail_bp += lens_u32[pos_i] as u64;
                }
            }
        }
        let outlier_tail_frac = (outlier_tail_bp as f64) * inv_bp;

        BinMetrics {
            n_contigs: n,
            total_bp,
            n50,
            max_contig_bp: max_bp,
            marker_domain_idx: ms.domain_idx,
            completeness: ms.completeness,
            contamination: ms.contamination,
            q5_score: ms.q5,
            n_unique_markers: ms.n_unique,
            n_total_marker_hits: ms.n_total,
            n_duplicated_markers: ms.n_duplicated,
            gc_mean,
            gc_std,
            tnf_cos_mean,
            tnf_clr_dist_mean,
            depth_log2_mad,
            total_depth_mean,
            cov_corr_mean,
            classified_bp_frac,
            dom_domain,
            dom_phylum,
            dom_family,
            dom_genus,
            phylum_purity,
            family_purity,
            genus_purity,
            euk_host_bp,
            euk_host_frac,
            host_bp,
            host_frac,
            is_host_bin,
            is_euk_bin,
            outlier_tail_n,
            outlier_tail_bp,
            outlier_tail_frac,
        }
    }

    /// Computes length-weighted centroid and dispersion matching `workspace.py:bin_centroid_and_dispersion`.
    pub fn bin_centroid_and_dispersion(&self, indices: &[u32]) -> BinDispersion {
        let n = indices.len();
        let ns = self.n_samples;
        let mut lens = Vec::with_capacity(n);
        let mut sum_l = 0.0f64;
        for &cid in indices {
            let l = self.lengths[cid as usize] as f64;
            lens.push(l);
            sum_l += l;
        }
        let inv_l = 1.0 / sum_l.max(1.0);

        let mut c_clr = [0.0f64; TNF_DIM];
        let mut c_norm = [0.0f64; TNF_DIM];
        let mut prof = vec![0.0f64; ns];

        for (k, &cid) in indices.iter().enumerate() {
            let wk = lens[k] * inv_l;
            let rc = self.tnf_clr_row(cid);
            let rn = self.tnf_norm_row(cid);
            for j in 0..TNF_DIM {
                c_clr[j] += wk * (rc[j] as f64);
                c_norm[j] += wk * (rn[j] as f64);
            }
            let ld = self.log_depths_row(cid);
            for s in 0..ns {
                prof[s] += wk * (ld[s] as f64);
            }
        }
        let cn: f64 = c_norm.iter().map(|x| x * x).sum::<f64>().sqrt();
        if cn > 0.0 {
            for j in 0..TNF_DIM {
                c_norm[j] /= cn;
            }
        }

        let mut clr_dists = Vec::with_capacity(n);
        let mut gcs = Vec::with_capacity(n);
        let mut log2_depths = Vec::with_capacity(n);
        let mut rms_per_ctg = Vec::with_capacity(n);
        let mut tot_l2 = Vec::with_capacity(n);

        for &cid in indices {
            let rc = self.tnf_clr_row(cid);
            let mut d2 = 0.0f64;
            for j in 0..TNF_DIM {
                let d = (rc[j] as f64) - c_clr[j];
                d2 += d * d;
            }
            clr_dists.push(d2.sqrt());
            gcs.push(self.gc[cid as usize] as f64);
            let dm = (self.mean_depth[cid as usize] as f64).max(0.0);
            log2_depths.push((dm + 1.0).log2());

            let ld = self.log_depths_row(cid);
            let mut rsq = 0.0f64;
            for s in 0..ns {
                let d = (ld[s] as f64) - prof[s];
                rsq += d * d;
            }
            rms_per_ctg.push((rsq / (ns as f64)).sqrt());
            tot_l2.push(self.total_depth_l2[cid as usize]);
        }

        let clr_med = weighted_quantile(&clr_dists, &lens, 0.5);
        let clr_abs: Vec<f64> = clr_dists.iter().map(|&v| (v - clr_med).abs()).collect();
        let clr_mad = (weighted_quantile(&clr_abs, &lens, 0.5) * 1.4826).max(0.35);

        let gc_med = weighted_quantile(&gcs, &lens, 0.5);
        let gc_abs: Vec<f64> = gcs.iter().map(|&v| (v - gc_med).abs()).collect();
        let gc_mad = (weighted_quantile(&gc_abs, &lens, 0.5) * 1.4826).max(0.012);

        let log2_depth_med = weighted_quantile(&log2_depths, &lens, 0.5);
        let d_abs: Vec<f64> = log2_depths.iter().map(|&v| (v - log2_depth_med).abs()).collect();
        let log2_depth_mad = (weighted_quantile(&d_abs, &lens, 0.5) * 1.4826).max(0.25);

        let rms_med = weighted_quantile(&rms_per_ctg, &lens, 0.5);
        let r_abs: Vec<f64> = rms_per_ctg.iter().map(|&v| (v - rms_med).abs()).collect();
        let rms_mad = (weighted_quantile(&r_abs, &lens, 0.5) * 1.4826).max(0.12);

        let tot_l2_med = weighted_quantile(&tot_l2, &lens, 0.5);

        let p_mean = prof.iter().sum::<f64>() / (ns as f64);
        let prof_std = (prof.iter().map(|&x| (x - p_mean).powi(2)).sum::<f64>() / (ns as f64)).sqrt();
        let prof_norm = prof.iter().map(|&x| x * x).sum::<f64>().sqrt();

        BinDispersion {
            c_clr,
            clr_med,
            clr_mad,
            clr_dists,
            c_norm,
            gc_med,
            gc_mad,
            log2_depth_med,
            log2_depth_mad,
            log2_depths,
            prof,
            prof_std,
            prof_norm,
            rms_med,
            rms_mad,
            tot_l2_med,
        }
    }

    #[allow(dead_code)]
    pub fn bin_metrics(&self, bin_id: &str, scratch: &mut MarkerScratch) -> BinMetrics {
        match self.bin_to_contigs.get(bin_id) {
            Some(v) => self.compute_metrics(v, scratch),
            None => self.compute_metrics(&[], scratch),
        }
    }

    /// Splits `bin_id` into disjoint `groups`, strictly preserving any unassigned contigs
    /// as a `"remainder"` daughter when `drop_unassigned == false`.
    /// Returns `(daughter_bin_id, label)` pairs sorted by descending bp.
    pub fn apply_split(
        &mut self,
        bin_id: &str,
        groups: Vec<(String, Vec<u32>)>,
        drop_unassigned: bool,
    ) -> Result<Vec<(String, String)>, String> {
        let cur = self
            .bin_to_contigs
            .remove(bin_id)
            .ok_or_else(|| format!("Unknown bin for split: {}", bin_id))?;
        let cur_set: HashSet<u32> = cur.iter().copied().collect();
        let mut claimed: HashSet<u32> = HashSet::with_capacity(cur.len());
        let mut clean_groups: Vec<(String, Vec<u32>, u64)> = Vec::new();

        for (glabel, idxs) in groups {
            let mut gvec: Vec<u32> = idxs
                .into_iter()
                .filter(|c| cur_set.contains(c) && claimed.insert(*c))
                .collect();
            if !gvec.is_empty() {
                gvec.sort_unstable();
                let bp: u64 = gvec.iter().map(|&c| self.lengths[c as usize] as u64).sum();
                clean_groups.push((glabel, gvec, bp));
            }
        }
        if clean_groups.is_empty() {
            // Restore original bin on degenerate split.
            self.bin_to_contigs.insert(bin_id.to_owned(), cur);
            return Err("Split produced zero non-empty groups".to_string());
        }

        if !drop_unassigned {
            let mut rem: Vec<u32> = cur
                .iter()
                .copied()
                .filter(|c| !claimed.contains(c))
                .collect();
            if !rem.is_empty() {
                rem.sort_unstable();
                let bp: u64 = rem.iter().map(|&c| self.lengths[c as usize] as u64).sum();
                clean_groups.push(("remainder".to_owned(), rem, bp));
            }
        }

        for &c in &cur {
            if self.contig_to_bin[c as usize].as_deref() == Some(bin_id) {
                self.contig_to_bin[c as usize] = None;
            }
        }
        // Drop pass-through contigs bound to the dissolved parent bin ID.
        self.passthrough.retain(|(_, bid)| bid != bin_id);

        // Largest daughter gets __s1, matching workspace.py:1269.
        clean_groups.sort_by(|a, b| b.2.cmp(&a.2).then_with(|| a.0.cmp(&b.0)));

        let mut daughters = Vec::with_capacity(clean_groups.len());
        for (i, (glabel, gvec, _)) in clean_groups.into_iter().enumerate() {
            let mut new_id = format!("{}__s{}", bin_id, i + 1);
            while self.bin_to_contigs.contains_key(&new_id)
                || self.passthrough_only_bins.contains(&new_id)
            {
                new_id.push('x');
            }
            for &c in &gvec {
                self.contig_to_bin[c as usize] = Some(new_id.clone());
            }
            self.bin_to_contigs.insert(new_id.clone(), gvec);
            daughters.push((new_id, glabel));
        }
        Ok(daughters)
    }

    /// Removes `to_remove` contigs from `bin_id` (returning them to unbinned state).
    pub fn apply_remove(&mut self, bin_id: &str, to_remove: &HashSet<u32>) -> (usize, u64) {
        let cur = match self.bin_to_contigs.get_mut(bin_id) {
            Some(v) => v,
            None => return (0, 0),
        };
        let mut n_rem = 0usize;
        let mut bp_rem = 0u64;
        cur.retain(|c| {
            if to_remove.contains(c) {
                n_rem += 1;
                bp_rem += self.lengths[*c as usize] as u64;
                false
            } else {
                true
            }
        });
        for &c in to_remove {
            if self.contig_to_bin[c as usize].as_deref() == Some(bin_id) {
                self.contig_to_bin[c as usize] = None;
            }
        }
        if cur.is_empty() {
            self.bin_to_contigs.remove(bin_id);
            self.passthrough.retain(|(_, bid)| bid != bin_id);
        }
        (n_rem, bp_rem)
    }

    /// Merges two bins into the larger bin's ID and returns `(target_id, absorbed_id)`.
    pub fn apply_merge(&mut self, bin_a: &str, bin_b: &str) -> Option<(String, String)> {
        if bin_a == bin_b
            || !self.bin_to_contigs.contains_key(bin_a)
            || !self.bin_to_contigs.contains_key(bin_b)
        {
            return None;
        }
        let bp_a: u64 = self.bin_to_contigs[bin_a]
            .iter()
            .map(|&c| self.lengths[c as usize] as u64)
            .sum();
        let bp_b: u64 = self.bin_to_contigs[bin_b]
            .iter()
            .map(|&c| self.lengths[c as usize] as u64)
            .sum();
        let (target, src) = if bp_a >= bp_b {
            (bin_a.to_owned(), bin_b.to_owned())
        } else {
            (bin_b.to_owned(), bin_a.to_owned())
        };
        let moved = self.bin_to_contigs.remove(&src)?;
        let tgt_vec = self.bin_to_contigs.get_mut(&target)?;
        for &c in &moved {
            self.contig_to_bin[c as usize] = Some(target.clone());
        }
        tgt_vec.extend_from_slice(&moved);
        tgt_vec.sort_unstable();
        tgt_vec.dedup();
        for (_, bid) in &mut self.passthrough {
            if *bid == src {
                *bid = target.clone();
            }
        }
        Some((target, src))
    }

    /// Recruits unbinned contigs into `bin_id`. Returns `(n_recruited, bp_recruited)`.
    pub fn apply_recruit(&mut self, bin_id: &str, contigs: &[u32]) -> (usize, u64) {
        if !self.bin_to_contigs.contains_key(bin_id) {
            return (0, 0);
        }
        let mut added = Vec::new();
        let mut bp = 0u64;
        for &c in contigs {
            if self.contig_to_bin[c as usize].is_none() {
                self.contig_to_bin[c as usize] = Some(bin_id.to_owned());
                added.push(c);
                bp += self.lengths[c as usize] as u64;
            }
        }
        let n_added = added.len();
        if n_added > 0 {
            let v = self.bin_to_contigs.get_mut(bin_id).unwrap();
            v.extend_from_slice(&added);
            v.sort_unstable();
            v.dedup();
        }
        (n_added, bp)
    }

    /// Creates a new bin from unbinned contigs. Returns `(actual_bin_id, n_contigs, bp)`.
    pub fn apply_create_bin(&mut self, desired_id: &str, contigs: &[u32]) -> Option<(String, usize, u64)> {
        let mut eligible: Vec<u32> = contigs
            .iter()
            .copied()
            .filter(|&c| self.contig_to_bin[c as usize].is_none())
            .collect();
        if eligible.is_empty() {
            return None;
        }
        eligible.sort_unstable();
        eligible.dedup();
        let mut bid = desired_id.to_owned();
        while self.bin_to_contigs.contains_key(&bid) || self.passthrough_only_bins.contains(&bid) {
            bid.push_str("_n");
        }
        let mut bp = 0u64;
        for &c in &eligible {
            self.contig_to_bin[c as usize] = Some(bid.clone());
            bp += self.lengths[c as usize] as u64;
        }
        let n = eligible.len();
        self.bin_to_contigs.insert(bid.clone(), eligible);
        Some((bid, n, bp))
    }

    /// Moves `contigs` from `from_bin` to `to_bin`. Returns `(n_moved, bp_moved)`.
    pub fn apply_move(&mut self, from_bin: &str, to_bin: &str, contigs: &HashSet<u32>) -> (usize, u64) {
        if from_bin == to_bin
            || !self.bin_to_contigs.contains_key(from_bin)
            || !self.bin_to_contigs.contains_key(to_bin)
        {
            return (0, 0);
        }
        let mut moved = Vec::new();
        let mut bp = 0u64;
        if let Some(src) = self.bin_to_contigs.get_mut(from_bin) {
            src.retain(|c| {
                if contigs.contains(c) {
                    moved.push(*c);
                    bp += self.lengths[*c as usize] as u64;
                    false
                } else {
                    true
                }
            });
            if src.is_empty() {
                self.bin_to_contigs.remove(from_bin);
                self.passthrough.retain(|(_, bid)| bid != from_bin);
            }
        }
        let n_moved = moved.len();
        if n_moved > 0 {
            for &c in &moved {
                self.contig_to_bin[c as usize] = Some(to_bin.to_owned());
            }
            let dst = self.bin_to_contigs.get_mut(to_bin).unwrap();
            dst.extend_from_slice(&moved);
            dst.sort_unstable();
            dst.dedup();
        }
        (n_moved, bp)
    }

    /// Exports sorted `(contig_name, bin_id)` rows including passthrough contigs
    /// whose bin ID either still exists in the active workspace or is an untouched
    /// passthrough-only bin.
    pub fn export_rows(&self) -> Vec<(String, String)> {
        let mut rows: Vec<(String, String)> = Vec::with_capacity(self.n_contigs() + self.passthrough.len());
        for (cid, bid) in &self.passthrough {
            if self.bin_to_contigs.contains_key(bid) || self.passthrough_only_bins.contains(bid) {
                rows.push((cid.clone(), bid.clone()));
            }
        }
        for (i, opt_b) in self.contig_to_bin.iter().enumerate() {
            if let Some(ref bid) = opt_b {
                rows.push((self.names[i].clone(), bid.clone()));
            }
        }
        rows.sort_unstable_by(|a, b| a.0.cmp(&b.0));
        rows
    }
}
