use std::collections::{BTreeMap, HashMap, HashSet};

use crate::features::TNF_DIM;
use crate::io::{ContigDomain, Taxon};
use crate::linalg::isotonic_regression_increasing;
use crate::markers::MarkerScratch;
use crate::workspace::{profile_similarity_one, BinDispersion, BinMetrics, Workspace};

#[derive(Debug, Clone, Default)]
pub struct HostCleanSummary {
    pub host_bins_dropped: usize,
    pub bins_cleaned: usize,
    pub contigs_removed: usize,
    pub bp_removed: u64,
}

#[derive(Debug, Clone)]
pub struct MegaRescueRecord {
    pub bin_id: String,
    pub contig: String,
    pub bp: u64,
    pub obs_compl: f64,
    pub obs_contam: f64,
}

#[derive(Debug, Clone, Default)]
pub struct DepthRescueSummary {
    pub d_hq50: Option<f64>,
    pub n_flagged: usize,
    pub n_flagged_clean: usize,
    pub n_merges: usize,
    pub n_recruits: usize,
    pub n_recruited_contigs: usize,
    pub bp_recruited: u64,
    pub n_moves: usize,
    pub n_moved_contigs: usize,
    pub bp_moved: u64,
}

struct BinProfile {
    bp: u64,
    metrics: BinMetrics,
    stats: BinDispersion,
    domain_idx: usize,
    dom_markers: Vec<bool>,
}

fn build_bin_profile(ws: &Workspace, arr: &[u32], scratch: &mut MarkerScratch) -> BinProfile {
    let bp: u64 = arr.iter().map(|&c| ws.lengths[c as usize] as u64).sum();
    let stats = ws.bin_centroid_and_dispersion(arr);
    let metrics = ws.compute_metrics(arr, scratch);
    let domain_idx = metrics.marker_domain_idx;
    let dom_markers = ws
        .marker_model
        .domain_marker_mask(arr, &ws.markers, domain_idx);
    BinProfile {
        bp,
        metrics,
        stats,
        domain_idx,
        dom_markers,
    }
}

fn tax_conflict_contig(tax: Option<&Taxon>, bp_info: &BinProfile) -> bool {
    let t = match tax {
        Some(t) => t,
        None => return false,
    };
    if matches!(t.kind, ContigDomain::Host | ContigDomain::Eukaryote) {
        return true;
    }
    let m = &bp_info.metrics;
    if m.classified_bp_frac < 0.25 {
        return false;
    }
    if !m.dom_phylum.is_empty()
        && m.phylum_purity >= 0.70
        && !t.ranks[1].is_empty()
        && t.ranks[1] != m.dom_phylum
    {
        return true;
    }
    if !m.dom_family.is_empty()
        && m.family_purity >= 0.70
        && !t.ranks[4].is_empty()
        && t.ranks[4] != m.dom_family
    {
        return true;
    }
    if !m.dom_genus.is_empty()
        && m.genus_purity >= 0.80
        && !t.ranks[5].is_empty()
        && t.ranks[5] != m.dom_genus
    {
        return true;
    }
    false
}

fn tax_conflict_bins(pa: &BinProfile, pb: &BinProfile) -> bool {
    let ma = &pa.metrics;
    let mb = &pb.metrics;
    if ma.classified_bp_frac < 0.25 || mb.classified_bp_frac < 0.25 {
        return false;
    }
    if !ma.dom_phylum.is_empty()
        && !mb.dom_phylum.is_empty()
        && ma.phylum_purity >= 0.70
        && mb.phylum_purity >= 0.70
        && ma.dom_phylum != mb.dom_phylum
    {
        return true;
    }
    if !ma.dom_family.is_empty()
        && !mb.dom_family.is_empty()
        && ma.family_purity >= 0.70
        && mb.family_purity >= 0.70
        && ma.dom_family != mb.dom_family
    {
        return true;
    }
    if !ma.dom_genus.is_empty()
        && !mb.dom_genus.is_empty()
        && ma.genus_purity >= 0.80
        && mb.genus_purity >= 0.80
        && ma.dom_genus != mb.dom_genus
    {
        return true;
    }
    false
}

fn coherence_ok(m_before: &BinMetrics, m_after: &BinMetrics) -> bool {
    if m_after.contamination > m_before.contamination + 0.05 || m_after.contamination > 5.0 {
        return false;
    }
    if m_after.gc_std > (m_before.gc_std + 0.008).max(0.032) {
        return false;
    }
    if m_after.tnf_clr_dist_mean > (m_before.tnf_clr_dist_mean + 0.45).max(2.2) {
        return false;
    }
    if m_after.outlier_tail_frac > m_before.outlier_tail_frac + 0.015 {
        return false;
    }
    if m_before.classified_bp_frac >= 0.25 {
        let fam_before = if m_before.dom_family.is_empty() {
            1.0
        } else {
            m_before.family_purity
        };
        let fam_after = if m_after.dom_family.is_empty() {
            1.0
        } else {
            m_after.family_purity
        };
        if fam_after < fam_before - 0.02 {
            return false;
        }
    }
    true
}

/// Removes pure host bins and corroborated marker-free host/eukaryote contaminants from
/// prokaryotic bins (`v4_rescue.py:clean_host_and_euk`).
pub fn clean_host_and_euk(ws: &mut Workspace) -> HostCleanSummary {
    let mut out = HostCleanSummary::default();
    if !ws.taxonomy.iter().any(|t| t.is_some()) {
        return out;
    }
    let mut scratch = MarkerScratch::new(ws.marker_model.num_markers);
    let bin_ids: Vec<String> = ws.bin_to_contigs.keys().cloned().collect();

    for bid in bin_ids {
        let members = match ws.bin_to_contigs.get(&bid) {
            Some(v) if !v.is_empty() => v.clone(),
            _ => continue,
        };
        let m = ws.compute_metrics(&members, &mut scratch);
        if m.euk_host_bp == 0 && m.host_bp == 0 {
            continue;
        }
        if m.is_host_bin {
            let all_set: HashSet<u32> = members.iter().copied().collect();
            let (nr, br) = ws.apply_remove(&bid, &all_set);
            out.host_bins_dropped += 1;
            out.contigs_removed += nr;
            out.bp_removed += br;
            continue;
        }
        if m.is_euk_bin || m.dom_domain == "Eukaryota" || m.euk_host_frac >= 0.50 {
            continue;
        }
        let is_prok = matches!(m.dom_domain.as_str(), "Bacteria" | "Archaea") || m.completeness >= 20.0;
        if !is_prok || m.euk_host_frac < 0.05 || m.euk_host_bp < 50_000 {
            continue;
        }

        let core_idxs: Vec<u32> = members
            .iter()
            .copied()
            .filter(|&c| {
                !matches!(ws.contig_domain(c), ContigDomain::Host | ContigDomain::Eukaryote)
                    || ws.markers.has_any(c)
            })
            .collect();
        let ref_arr = if core_idxs.len() >= 2 {
            &core_idxs
        } else {
            &members
        };
        let ref_stats = ws.bin_centroid_and_dispersion(ref_arr);

        let mut to_rem = HashSet::new();
        let mut vbuf = vec![0.0f64; ws.n_samples];
        for &cid in &members {
            if !matches!(ws.contig_domain(cid), ContigDomain::Host | ContigDomain::Eukaryote) {
                continue;
            }
            if ws.markers.has_any(cid) {
                continue;
            }
            let rn = ws.tnf_norm_row(cid);
            let rc = ws.tnf_clr_row(cid);
            let mut cos_v = 0.0f64;
            let mut d2 = 0.0f64;
            for j in 0..TNF_DIM {
                cos_v += (rn[j] as f64) * ref_stats.c_norm[j];
                let d = (rc[j] as f64) - ref_stats.c_clr[j];
                d2 += d * d;
            }
            let tz = (d2.sqrt() - ref_stats.clr_med) / ref_stats.clr_mad;
            let gd = ((ws.gc[cid as usize] as f64) - ref_stats.gc_med).abs();
            let td = (ws.total_depth_l2[cid as usize] - ref_stats.tot_l2_med).abs();
            let mut multi_div = false;
            if ws.n_samples > 1 {
                let ld = ws.log_depths_row(cid);
                for s in 0..ws.n_samples {
                    vbuf[s] = ld[s] as f64;
                }
                let (rms, _, pr, _) = profile_similarity_one(
                    &vbuf,
                    &ref_stats.prof,
                    ref_stats.prof_std,
                    ref_stats.prof_norm,
                );
                let rms_cap = (ref_stats.rms_med + 3.5 * ref_stats.rms_mad).max(1.0);
                if pr < 0.65 || rms > rms_cap {
                    multi_div = true;
                }
            }
            if tz >= 2.5 || cos_v < 0.90 || gd >= 0.05 || td >= 1.0 || multi_div {
                to_rem.insert(cid);
            }
        }

        if !to_rem.is_empty() {
            let (nr, br) = ws.apply_remove(&bid, &to_rem);
            out.bins_cleaned += 1;
            out.contigs_removed += nr;
            out.bp_removed += br;
        }
    }

    out
}

/// Adopts unbinned single contigs >= 400 kb that already represent near-complete prokaryotic genomes
/// (`v4_rescue.py:rescue_mega_contigs`).
pub fn rescue_mega_contigs(
    ws: &mut Workspace,
    min_len: u32,
    min_compl: f64,
    max_contam: f64,
) -> Vec<MegaRescueRecord> {
    let mut scratch = MarkerScratch::new(ws.marker_model.num_markers);
    let mut cands: Vec<u32> = (0..ws.n_contigs() as u32)
        .filter(|&c| ws.contig_to_bin[c as usize].is_none() && ws.lengths[c as usize] >= min_len)
        .collect();
    cands.sort_unstable_by(|&a, &b| {
        ws.lengths[b as usize]
            .cmp(&ws.lengths[a as usize])
            .then_with(|| a.cmp(&b))
    });

    let mut rescued = Vec::new();
    for cid in cands {
        if ws.contig_to_bin[cid as usize].is_some() {
            continue;
        }
        if matches!(ws.contig_domain(cid), ContigDomain::Host | ContigDomain::Eukaryote) {
            continue;
        }
        let ms = ws.score_markers(&[cid], &mut scratch);
        let req_compl = if ws.lengths[cid as usize] >= 1_000_000 {
            40.0
        } else {
            min_compl
        };
        if ms.completeness >= req_compl && ms.contamination <= max_contam {
            let cname = ws.names[cid as usize].clone();
            let desired = format!("mega_rescue_{}", cname);
            if let Some((bid, n_c, bp)) = ws.apply_create_bin(&desired, &[cid]) {
                if n_c > 0 {
                    rescued.push(MegaRescueRecord {
                        bin_id: bid,
                        contig: cname,
                        bp,
                        obs_compl: ms.completeness,
                        obs_contam: ms.contamination,
                    });
                }
            }
        }
    }
    rescued
}

struct CurveBinInfo {
    bp: u64,
    total_depth: f64,
    completeness: f64,
    contamination: f64,
    obs_mq: bool,
    obs_mq_clean: bool,
}

fn compute_depth_quality_curve(
    ws: &Workspace,
    min_bin_bp: u64,
    scratch: &mut MarkerScratch,
) -> (f64, Vec<String>, Vec<String>, BTreeMap<String, CurveBinInfo>) {
    let mut bin_info: BTreeMap<String, CurveBinInfo> = BTreeMap::new();
    let mut fit_pairs: Vec<(f64, f64)> = Vec::new();

    for (bid, members) in &ws.bin_to_contigs {
        if members.is_empty() {
            continue;
        }
        let mut bp = 0u64;
        let mut euk_bp = 0u64;
        let mut depth_num = 0.0f64;
        for &c in members {
            let l = ws.lengths[c as usize] as u64;
            bp += l;
            if matches!(ws.contig_domain(c), ContigDomain::Host | ContigDomain::Eukaryote) {
                euk_bp += l;
            }
            depth_num += (l as f64) * (ws.total_depth[c as usize] as f64);
        }
        if bp < min_bin_bp || (euk_bp as f64) / (bp.max(1) as f64) >= 0.50 {
            continue;
        }
        let ms = ws.score_markers(members, scratch);
        let depth = depth_num / (bp.max(1) as f64);
        let obs_hq = ms.completeness >= 90.0 && ms.contamination <= 5.0;
        let obs_mq = ms.completeness >= 50.0 && ms.completeness < 90.0 && ms.contamination <= 10.0;
        let obs_mq_clean =
            ms.completeness >= 50.0 && ms.completeness < 90.0 && ms.contamination <= 5.0;

        bin_info.insert(
            bid.clone(),
            CurveBinInfo {
                bp,
                total_depth: depth,
                completeness: ms.completeness,
                contamination: ms.contamination,
                obs_mq,
                obs_mq_clean,
            },
        );
        if ms.completeness >= 50.0 && ms.contamination <= 10.0 {
            fit_pairs.push((depth, if obs_hq { 1.0 } else { 0.0 }));
        }
    }

    let mut d_hq50 = f64::INFINITY;
    if !fit_pairs.is_empty() && fit_pairs.iter().any(|&(_, y)| y > 0.0) {
        fit_pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
        let xs: Vec<f64> = fit_pairs.iter().map(|&(d, _)| d.max(1e-3).log10()).collect();
        let ys: Vec<f64> = fit_pairs.iter().map(|&(_, y)| y).collect();
        let yhat = isotonic_regression_increasing(&xs, &ys, 0.0, 1.0);
        for (i, &yh) in yhat.iter().enumerate() {
            if yh >= 0.50 {
                d_hq50 = fit_pairs[i].0;
                break;
            }
        }
    }

    let mut flagged_mq: Vec<String> = bin_info
        .iter()
        .filter(|(_, inf)| inf.obs_mq && inf.total_depth >= d_hq50)
        .map(|(b, _)| b.clone())
        .collect();
    flagged_mq.sort_by(|a, b| {
        bin_info[b]
            .completeness
            .total_cmp(&bin_info[a].completeness)
            .then_with(|| a.cmp(b))
    });
    let flagged_mq_clean: Vec<String> = flagged_mq
        .iter()
        .filter(|b| bin_info[*b].obs_mq_clean)
        .cloned()
        .collect();

    (d_hq50, flagged_mq, flagged_mq_clean, bin_info)
}

#[inline]
fn dot136_f64(a: &[f64; TNF_DIM], b: &[f64; TNF_DIM]) -> f64 {
    let mut s = 0.0f64;
    for j in 0..TNF_DIM {
        s += a[j] * b[j];
    }
    s
}

#[inline]
fn dot136_f32_f64(a: &[f32], b: &[f64; TNF_DIM]) -> f64 {
    let mut s = 0.0f64;
    for j in 0..TNF_DIM {
        s += (a[j] as f64) * b[j];
    }
    s
}

/// Rescues observable clean MQ bins via fragment-bin merges, unbinned orphan contig recruitment
/// (multi-sample profile, strain-core, H13 ribosomal-operon islands, single-sample marker-guided),
/// and donor-safe cross-bin moves (`v4_rescue.py:rescue_high_depth_mq`).
pub fn rescue_high_depth_mq(
    ws: &mut Workspace,
    min_bin_bp: u64,
    include_below_d50: bool,
) -> DepthRescueSummary {
    let mut scratch = MarkerScratch::new(ws.marker_model.num_markers);
    let (d_hq50, flagged_ids, flagged_clean_ids, bin_info) =
        compute_depth_quality_curve(ws, min_bin_bp, &mut scratch);

    let mut target_clean_ids = flagged_clean_ids.clone();
    if include_below_d50 {
        let flagged_set: HashSet<&str> = flagged_clean_ids.iter().map(|s| s.as_str()).collect();
        let mut extra_clean: Vec<String> = bin_info
            .iter()
            .filter(|(bid, inf)| {
                !flagged_set.contains(bid.as_str())
                    && (inf.obs_mq_clean
                        || (inf.completeness >= 30.0
                            && inf.completeness < 50.0
                            && inf.contamination <= 5.0
                            && inf.bp >= 400_000))
            })
            .map(|(bid, _)| bid.clone())
            .collect();
        extra_clean.sort_by(|a, b| {
            let ia = &bin_info[a];
            let ib = &bin_info[b];
            (if ia.obs_mq_clean { 0u8 } else { 1u8 })
                .cmp(&(if ib.obs_mq_clean { 0u8 } else { 1u8 }))
                .then_with(|| ib.total_depth.total_cmp(&ia.total_depth))
                .then_with(|| ib.completeness.total_cmp(&ia.completeness))
                .then_with(|| a.cmp(b))
        });
        target_clean_ids.extend(extra_clean);
    }

    let mut summary = DepthRescueSummary {
        d_hq50: if d_hq50.is_finite() { Some(d_hq50) } else { None },
        n_flagged: flagged_ids.len(),
        n_flagged_clean: flagged_clean_ids.len(),
        ..Default::default()
    };

    let n_samples = ws.n_samples;

    let build_profiles = |ws: &Workspace, min_bp_prof: u64, scratch: &mut MarkerScratch| -> BTreeMap<String, BinProfile> {
        let mut profs = BTreeMap::new();
        for (bid, members) in &ws.bin_to_contigs {
            if members.is_empty() {
                continue;
            }
            let bp: u64 = members.iter().map(|&c| ws.lengths[c as usize] as u64).sum();
            if bp < min_bp_prof {
                continue;
            }
            profs.insert(bid.clone(), build_bin_profile(ws, members, scratch));
        }
        profs
    };

    // ------------------------------------------------------------------
    // Step 1: Fragment-bin merges
    // ------------------------------------------------------------------
    let mut profs = build_profiles(ws, 20_000, &mut scratch);
    let big_bids: Vec<String> = profs
        .iter()
        .filter(|(_, p)| p.bp >= 150_000)
        .map(|(b, _)| b.clone())
        .collect();

    for orig_bid in &target_clean_ids {
        let mut bid = orig_bid.clone();
        if !ws.bin_to_contigs.contains_key(&bid) || !profs.contains_key(&bid) {
            continue;
        }
        let mut merged_any = true;
        while merged_any && ws.bin_to_contigs.contains_key(&bid) {
            merged_any = false;
            let pa = build_bin_profile(ws, &ws.bin_to_contigs[&bid], &mut scratch);
            if pa.metrics.completeness >= 94.0 || pa.metrics.contamination > 5.0 {
                profs.insert(bid.clone(), pa);
                break;
            }
            let members_a = ws.bin_to_contigs[&bid].clone();
            let mut best_cand: Option<(f64, String)> = None;

            for (other_id, pb) in &profs {
                if other_id == &bid || !ws.bin_to_contigs.contains_key(other_id) {
                    continue;
                }
                if (pb.metrics.completeness >= 90.0 && pb.metrics.contamination <= 5.0)
                    || pb.metrics.contamination > 5.0
                {
                    continue;
                }
                if tax_conflict_bins(&pa, pb) {
                    continue;
                }

                let gc_diff = (pa.metrics.gc_mean - pb.metrics.gc_mean).abs();
                let tot_d_diff = (pa.stats.tot_l2_med - pb.stats.tot_l2_med).abs();
                if n_samples > 1 {
                    if gc_diff > 0.030 {
                        continue;
                    }
                } else if gc_diff > 0.022 || tot_d_diff > 0.30 {
                    continue;
                }

                let tnf_cos = dot136_f64(&pa.stats.c_norm, &pb.stats.c_norm);
                if (n_samples > 1 && tnf_cos < 0.960) || (n_samples == 1 && tnf_cos < 0.982) {
                    continue;
                }

                let mut clr_d2 = 0.0f64;
                for j in 0..TNF_DIM {
                    let d = pa.stats.c_clr[j] - pb.stats.c_clr[j];
                    clr_d2 += d * d;
                }
                let clr_dist = clr_d2.sqrt();
                if (n_samples > 1 && clr_dist > 3.6) || (n_samples == 1 && clr_dist > 2.8) {
                    continue;
                }

                let (rms, _, pr, act_lo) = profile_similarity_one(
                    &pb.stats.prof,
                    &pa.stats.prof,
                    pa.stats.prof_std,
                    pa.stats.prof_norm,
                );

                // Quick mode feasibility check before computing union metrics.
                let signed_tot_diff = pb.stats.tot_l2_med - pa.stats.tot_l2_med;
                let same_tax = (!pa.metrics.dom_genus.is_empty()
                    && pa.metrics.dom_genus == pb.metrics.dom_genus)
                    || (!pa.metrics.dom_family.is_empty()
                        && pa.metrics.dom_family == pb.metrics.dom_family);
                let tax_unconflicted =
                    same_tax || pa.metrics.dom_family.is_empty() || pb.metrics.dom_family.is_empty();

                let rms_cap = (pa.stats.rms_med + 2.2 * pa.stats.rms_mad).max(0.50);
                let can_profile_marker = n_samples > 1
                    && tnf_cos >= 0.960
                    && clr_dist <= 3.6
                    && gc_diff <= 0.030
                    && pr >= 0.90
                    && rms <= rms_cap
                    && tot_d_diff <= 0.55;
                let can_strain_core = n_samples > 1
                    && tnf_cos >= 0.992
                    && clr_dist <= 1.8
                    && gc_diff <= 0.018
                    && act_lo >= -0.45
                    && signed_tot_diff >= -0.45
                    && signed_tot_diff <= 1.60
                    && tax_unconflicted;
                let can_tight_mf = n_samples > 1
                    && pb.bp >= 30_000
                    && pb.bp <= 800_000
                    && tnf_cos >= 0.985
                    && clr_dist <= 2.2
                    && gc_diff <= 0.015
                    && pr >= 0.95
                    && rms <= 0.30
                    && tot_d_diff <= 0.30
                    && same_tax;
                let can_single = n_samples == 1
                    && tnf_cos >= 0.982
                    && clr_dist <= 2.8
                    && gc_diff <= 0.022
                    && tot_d_diff <= 0.30;
                if !(can_profile_marker || can_strain_core || can_tight_mf || can_single) {
                    continue;
                }

                let members_b = &ws.bin_to_contigs[other_id];
                let mut shared_dom = false;
                for &c in members_b {
                    for &mid in ws.markers.slice(c) {
                        if pa.dom_markers[mid as usize] {
                            shared_dom = true;
                            break;
                        }
                    }
                    if shared_dom {
                        break;
                    }
                }
                if shared_dom {
                    continue;
                }

                let mut union = Vec::with_capacity(members_a.len() + members_b.len());
                union.extend_from_slice(&members_a);
                union.extend_from_slice(members_b);
                let m_u = ws.compute_metrics(&union, &mut scratch);
                let compl_gain = m_u.completeness - pa.metrics.completeness;
                if !coherence_ok(&pa.metrics, &m_u) {
                    continue;
                }

                let mode: Option<&str> = if n_samples > 1 {
                    if compl_gain >= 1.5 && can_profile_marker {
                        Some("profile_marker")
                    } else if compl_gain >= 1.5 && can_strain_core {
                        Some("strain_core")
                    } else if compl_gain < 1.5 && can_tight_mf {
                        Some("profile_tight_mf")
                    } else {
                        None
                    }
                } else if compl_gain >= 2.0 && can_single {
                    Some("single_sample_marker")
                } else {
                    None
                };

                let mode = match mode {
                    Some(m) => m,
                    None => continue,
                };

                // Nearest-bin exclusivity among active >= 150 kb bins.
                let is_strain = mode == "strain_core";
                let my_d = (1.0 - tnf_cos) * 15.0
                    + (if is_strain { 0.0 } else { rms * 2.0 })
                    + gc_diff * 8.0;
                let mut closer_exists = false;
                for ob in &big_bids {
                    if ob == &bid || ob == other_id || !ws.bin_to_contigs.contains_key(ob) {
                        continue;
                    }
                    let po = match profs.get(ob) {
                        Some(p) => p,
                        None => continue,
                    };
                    if is_strain {
                        if po.metrics.completeness >= 90.0 || po.metrics.completeness < 40.0 {
                            continue;
                        }
                        let mut o_shared = false;
                        for &c in members_b {
                            for &mid in ws.markers.slice(c) {
                                if po.dom_markers[mid as usize] {
                                    o_shared = true;
                                    break;
                                }
                            }
                            if o_shared {
                                break;
                            }
                        }
                        if o_shared {
                            continue;
                        }
                        let (_, _, _, o_act_lo) = profile_similarity_one(
                            &pb.stats.prof,
                            &po.stats.prof,
                            po.stats.prof_std,
                            po.stats.prof_norm,
                        );
                        if o_act_lo < -0.45 {
                            continue;
                        }
                    }
                    let ocos = dot136_f64(&po.stats.c_norm, &pb.stats.c_norm);
                    let mut orms2 = 0.0f64;
                    for s in 0..n_samples {
                        let d = po.stats.prof[s] - pb.stats.prof[s];
                        orms2 += d * d;
                    }
                    let orms = (orms2 / (n_samples as f64)).sqrt();
                    let ogc = (po.metrics.gc_mean - pb.metrics.gc_mean).abs();
                    let od = (1.0 - ocos) * 15.0
                        + (if is_strain { 0.0 } else { orms * 2.0 })
                        + ogc * 8.0;
                    if od < my_d * 1.05 {
                        closer_exists = true;
                        break;
                    }
                }
                if closer_exists {
                    continue;
                }

                let score = (compl_gain * 2.0)
                    + tnf_cos * 2.5
                    + (if is_strain { 1.5 } else { pr * 2.0 })
                    - 0.1 * clr_dist;
                if best_cand.as_ref().map_or(true, |b| score > b.0) {
                    best_cand = Some((score, other_id.clone()));
                }
            }

            profs.insert(bid.clone(), pa);
            if let Some((_, other_id)) = best_cand {
                if let Some((target, absorbed)) = ws.apply_merge(&bid, &other_id) {
                    profs.remove(&absorbed);
                    profs.remove(&bid);
                    bid = target.clone();
                    let updated = build_bin_profile(ws, &ws.bin_to_contigs[&bid], &mut scratch);
                    profs.insert(bid.clone(), updated);
                    summary.n_merges += 1;
                    merged_any = true;
                }
            }
        }
    }

    // ------------------------------------------------------------------
    // Reference matrices for all active bins >= 150 kb
    // ------------------------------------------------------------------
    let ref_profs = build_profiles(ws, 150_000, &mut scratch);
    let ref_bids: Vec<String> = ref_profs.keys().cloned().collect();
    let n_ref = ref_bids.len();
    let mut bid_to_refpos: HashMap<String, usize> = HashMap::with_capacity(n_ref * 2);
    let mut ref_c_norm: Vec<[f64; TNF_DIM]> = Vec::with_capacity(n_ref);
    let mut ref_prof: Vec<Vec<f64>> = Vec::with_capacity(n_ref);
    let mut ref_gc: Vec<f64> = Vec::with_capacity(n_ref);
    let mut ref_compl: Vec<f64> = Vec::with_capacity(n_ref);
    for (i, b) in ref_bids.iter().enumerate() {
        let p = &ref_profs[b];
        bid_to_refpos.insert(b.clone(), i);
        ref_c_norm.push(p.stats.c_norm);
        ref_prof.push(p.stats.prof.clone());
        ref_gc.push(p.metrics.gc_mean);
        ref_compl.push(p.metrics.completeness);
    }

    // ------------------------------------------------------------------
    // Step 2: Unbinned orphan contig recruitment
    // ------------------------------------------------------------------
    // Pre-collect unbinned contigs once; for single-sample mode, only marker-bearing
    // contigs can pass the rule, giving an exact 100x prefilter.
    let mut unbinned: Vec<u32> = (0..ws.n_contigs() as u32)
        .filter(|&c| {
            ws.contig_to_bin[c as usize].is_none()
                && (n_samples > 1 || ws.markers.has_any(c))
        })
        .collect();

    let mut vbuf = vec![0.0f64; n_samples];
    for bid in &target_clean_ids {
        if !ws.bin_to_contigs.contains_key(bid) || unbinned.is_empty() {
            continue;
        }
        let pa = build_bin_profile(ws, &ws.bin_to_contigs[bid], &mut scratch);
        if pa.metrics.completeness >= 94.0 || pa.metrics.contamination > 5.0 {
            continue;
        }

        let gc_cap = (2.3 * pa.stats.gc_mad).max(0.028);
        let rms_cap = (pa.stats.rms_med + 2.0 * pa.stats.rms_mad).max(0.45);
        let my_ref_pos = bid_to_refpos.get(bid).copied();

        // Scalar pre-filter before 136-dim TNF dot product (mathematically exact).
        let mut cands: Vec<(f64, u32, f64, f64, f64, f64, f64, f64, f64)> = Vec::new();
        for &cid in &unbinned {
            if ws.contig_to_bin[cid as usize].is_some() {
                continue;
            }
            let gd = ((ws.gc[cid as usize] as f64) - pa.stats.gc_med).abs();
            let td = (ws.total_depth_l2[cid as usize] - pa.stats.tot_l2_med).abs();
            let cond_a = gd <= gc_cap && td <= 1.15;
            let cond_h13 = n_samples >= 3 && td <= 0.30;
            if !cond_a && !cond_h13 {
                continue;
            }
            let cs = dot136_f32_f64(ws.tnf_norm_row(cid), &pa.stats.c_norm);
            let pass_pre = (cond_a && cs >= 0.950) || (cond_h13 && cs >= 0.88);
            if !pass_pre {
                continue;
            }

            let rc = ws.tnf_clr_row(cid);
            let mut d2 = 0.0f64;
            for j in 0..TNF_DIM {
                let d = (rc[j] as f64) - pa.stats.c_clr[j];
                d2 += d * d;
            }
            let tz = (d2.sqrt() - pa.stats.clr_med) / pa.stats.clr_mad;
            let ld = ws.log_depths_row(cid);
            for s in 0..n_samples {
                vbuf[s] = ld[s] as f64;
            }
            let (rms, _, pr, act_lo) =
                profile_similarity_one(&vbuf, &pa.stats.prof, pa.stats.prof_std, pa.stats.prof_norm);
            let sort_key = rms + 0.25 * tz.max(0.0);
            cands.push((sort_key, cid, cs, tz, gd, td, rms, pr, act_lo));
        }

        if cands.is_empty() {
            continue;
        }
        cands.sort_by(|a, b| a.0.total_cmp(&b.0).then_with(|| a.1.cmp(&b.1)));

        let mut cur_markers = pa.dom_markers.clone();
        let mut selected: Vec<u32> = Vec::new();

        for (_, cid, cs, tz, gd, td, rms, pr, act_lo) in cands {
            if tax_conflict_contig(ws.taxonomy[cid as usize].as_ref(), &pa) {
                continue;
            }
            let mut dup_conflict = false;
            let mut has_new_m = false;
            let ms_slice = ws.markers.slice(cid);
            for &mid in ms_slice {
                if ws.marker_model.marker_in_domain(pa.domain_idx, mid) {
                    if cur_markers[mid as usize] {
                        dup_conflict = true;
                        break;
                    }
                    has_new_m = true;
                }
            }
            if dup_conflict {
                continue;
            }

            let ln = ws.lengths[cid as usize];
            let mut ok = false;
            let mut use_strain_excl = false;
            let mut use_depth_excl = false;

            if n_samples > 1 {
                let cs_req = if ln < 2000 { 0.965 } else { 0.955 };
                if tz <= 1.6 && pr >= 0.90 && rms <= rms_cap && td <= 0.50 && cs >= cs_req {
                    ok = true;
                } else if cs >= 0.992
                    && tz <= 1.2
                    && gd <= 0.016
                    && act_lo >= -0.40
                    && td <= 1.05
                    && (has_new_m || ln >= 5000)
                {
                    ok = true;
                    use_strain_excl = true;
                } else if has_new_m
                    && n_samples >= 3
                    && pr >= 0.985
                    && rms <= 0.20
                    && td <= 0.25
                    && act_lo >= -0.35
                    && cs >= 0.88
                {
                    // Codon-biased ribosomal-protein marker island with identical multi-sample depth profile (H13).
                    ok = true;
                    use_depth_excl = true;
                }
            } else if has_new_m && tz <= 1.35 && cs >= 0.960 && td <= 0.45 && gd <= 0.025 {
                ok = true;
            }

            if !ok {
                continue;
            }

            // Nearest-bin exclusivity guard.
            if let Some(my_pos) = my_ref_pos {
                if n_ref > 1 {
                    let ld = ws.log_depths_row(cid);
                    let rn = ws.tnf_norm_row(cid);
                    let gc_c = ws.gc[cid as usize] as f64;

                    let rejected = if use_depth_excl {
                        let mut my_r = 0.0f64;
                        let mut min_other = f64::INFINITY;
                        for rp_i in 0..n_ref {
                            let mut rsq = 0.0f64;
                            for s in 0..n_samples {
                                let d = ref_prof[rp_i][s] - (ld[s] as f64);
                                rsq += d * d;
                            }
                            let r = (rsq / (n_samples as f64)).sqrt();
                            if rp_i == my_pos {
                                my_r = r;
                            } else if r < min_other {
                                min_other = r;
                            }
                        }
                        my_r > min_other * 0.65
                    } else if use_strain_excl {
                        let mut my_d = 0.0f64;
                        let mut min_other = f64::INFINITY;
                        for rp_i in 0..n_ref {
                            let ocos = dot136_f32_f64(rn, &ref_c_norm[rp_i]);
                            let ogc = (ref_gc[rp_i] - gc_c).abs();
                            let d = (1.0 - ocos) * 15.0 + ogc * 8.0;
                            if rp_i == my_pos {
                                my_d = d;
                            } else if !(has_new_m && ref_compl[rp_i] >= 90.0) && d < min_other {
                                min_other = d;
                            }
                        }
                        my_d > min_other * 0.85
                    } else {
                        let rms_w = if n_samples > 1 { 2.0 } else { 1.0 };
                        let mut my_d = 0.0f64;
                        let mut min_other = f64::INFINITY;
                        for rp_i in 0..n_ref {
                            let ocos = dot136_f32_f64(rn, &ref_c_norm[rp_i]);
                            let ogc = (ref_gc[rp_i] - gc_c).abs();
                            let mut rsq = 0.0f64;
                            for s in 0..n_samples {
                                let diff = ref_prof[rp_i][s] - (ld[s] as f64);
                                rsq += diff * diff;
                            }
                            let orms = (rsq / (n_samples as f64)).sqrt();
                            let d = (1.0 - ocos) * 15.0 + orms * rms_w + ogc * 8.0;
                            if rp_i == my_pos {
                                my_d = d;
                            } else if d < min_other {
                                min_other = d;
                            }
                        }
                        my_d > min_other * 0.85
                    };

                    if rejected {
                        continue;
                    }
                }
            }

            selected.push(cid);
            for &mid in ms_slice {
                if ws.marker_model.marker_in_domain(pa.domain_idx, mid) {
                    cur_markers[mid as usize] = true;
                }
            }
        }

        if !selected.is_empty() {
            let mut union = ws.bin_to_contigs[bid].clone();
            union.extend_from_slice(&selected);
            let m_after = ws.compute_metrics(&union, &mut scratch);
            if coherence_ok(&pa.metrics, &m_after) {
                let (nr, br) = ws.apply_recruit(bid, &selected);
                if nr > 0 {
                    summary.n_recruits += 1;
                    summary.n_recruited_contigs += nr;
                    summary.bp_recruited += br;
                }
            }
        }
    }
    unbinned.clear();

    // ------------------------------------------------------------------
    // Step 3: Donor-safe cross-bin contig recovery (multi-sample only)
    // ------------------------------------------------------------------
    if n_samples > 1 {
        let mut all_profs = build_profiles(ws, 1, &mut scratch);
        for bid in &target_clean_ids {
            if !ws.bin_to_contigs.contains_key(bid) {
                continue;
            }
            let mut pa = build_bin_profile(ws, &ws.bin_to_contigs[bid], &mut scratch);
            if pa.metrics.completeness >= 94.0 || pa.metrics.contamination > 5.0 {
                continue;
            }
            let mut cur_markers = pa.dom_markers.clone();
            let rms_cap = (pa.stats.rms_med + 1.8 * pa.stats.rms_mad).max(0.25).min(0.42);
            let my_ref_pos = bid_to_refpos.get(bid).copied();

            let mut by_donor: BTreeMap<String, Vec<u32>> = BTreeMap::new();
            for (dbid, didxs) in &ws.bin_to_contigs {
                if dbid == bid || didxs.is_empty() {
                    continue;
                }
                let dp = match all_profs.get(dbid) {
                    Some(p) => p,
                    None => continue,
                };
                // Hard donor protection: never touch clean obs-HQ donors.
                if dp.metrics.completeness >= 90.0 && dp.metrics.contamination <= 5.0 {
                    continue;
                }
                if !(dp.metrics.contamination > 5.0
                    || dp.metrics.completeness < 50.0
                    || dp.bp < 150_000)
                {
                    continue;
                }

                for &cid in didxs {
                    let gd = ((ws.gc[cid as usize] as f64) - pa.stats.gc_med).abs();
                    if gd > 0.028 {
                        continue;
                    }
                    let td = (ws.total_depth_l2[cid as usize] - pa.stats.tot_l2_med).abs();
                    if td > 0.60 {
                        continue;
                    }
                    let rn = ws.tnf_norm_row(cid);
                    let cos_a = dot136_f32_f64(rn, &pa.stats.c_norm);
                    if cos_a < 0.960 {
                        continue;
                    }

                    let rc = ws.tnf_clr_row(cid);
                    let mut d2 = 0.0f64;
                    for j in 0..TNF_DIM {
                        let d = (rc[j] as f64) - pa.stats.c_clr[j];
                        d2 += d * d;
                    }
                    let tz_a = (d2.sqrt() - pa.stats.clr_med) / pa.stats.clr_mad;
                    if tz_a > 1.5 {
                        continue;
                    }

                    let ld = ws.log_depths_row(cid);
                    for s in 0..n_samples {
                        vbuf[s] = ld[s] as f64;
                    }
                    let (rms_a, _, pr_a, _) = profile_similarity_one(
                        &vbuf,
                        &pa.stats.prof,
                        pa.stats.prof_std,
                        pa.stats.prof_norm,
                    );
                    if pr_a < 0.93 || rms_a > rms_cap {
                        continue;
                    }
                    if tax_conflict_contig(ws.taxonomy[cid as usize].as_ref(), &pa) {
                        continue;
                    }

                    let ms_slice = ws.markers.slice(cid);
                    let mut dup_conflict = false;
                    for &mid in ms_slice {
                        if ws.marker_model.marker_in_domain(pa.domain_idx, mid)
                            && cur_markers[mid as usize]
                        {
                            dup_conflict = true;
                            break;
                        }
                    }
                    if dup_conflict {
                        continue;
                    }

                    let (rms_d, _, pr_d, _) = profile_similarity_one(
                        &vbuf,
                        &dp.stats.prof,
                        dp.stats.prof_std,
                        dp.stats.prof_norm,
                    );
                    let cos_d = dot136_f32_f64(rn, &dp.stats.c_norm);
                    if dp.bp >= 150_000 {
                        let dist_a = (1.0 - cos_a) * 15.0 + rms_a * 2.0;
                        let dist_d = (1.0 - cos_d) * 15.0 + rms_d * 2.0;
                        let megachimera_fit = dp.metrics.contamination >= 25.0
                            && cos_a >= 0.985
                            && pr_a >= 0.94
                            && rms_a <= 0.35
                            && dist_a < 0.85 * dist_d;
                        let clear_better =
                            dist_a < 0.65 * dist_d && (pr_d < 0.85 || rms_d > 0.70 || cos_d < 0.95);
                        if !megachimera_fit && !clear_better {
                            continue;
                        }
                    }

                    // Nearest-bin exclusivity excluding donor.
                    if let Some(my_pos) = my_ref_pos {
                        if n_ref > 1 {
                            let donor_pos = bid_to_refpos.get(dbid).copied();
                            let gc_c = ws.gc[cid as usize] as f64;
                            let mut my_d = 0.0f64;
                            let mut min_other = f64::INFINITY;
                            for rp_i in 0..n_ref {
                                if donor_pos == Some(rp_i) {
                                    continue;
                                }
                                let ocos = dot136_f32_f64(rn, &ref_c_norm[rp_i]);
                                let ogc = (ref_gc[rp_i] - gc_c).abs();
                                let mut rsq = 0.0f64;
                                for s in 0..n_samples {
                                    let diff = ref_prof[rp_i][s] - (ld[s] as f64);
                                    rsq += diff * diff;
                                }
                                let orms = (rsq / (n_samples as f64)).sqrt();
                                let d = (1.0 - ocos) * 15.0 + orms * 2.0 + ogc * 8.0;
                                if rp_i == my_pos {
                                    my_d = d;
                                } else if d < min_other {
                                    min_other = d;
                                }
                            }
                            if my_d > min_other * 0.85 {
                                continue;
                            }
                        }
                    }

                    by_donor.entry(dbid.clone()).or_default().push(cid);
                    for &mid in ms_slice {
                        if ws.marker_model.marker_in_domain(pa.domain_idx, mid) {
                            cur_markers[mid as usize] = true;
                        }
                    }
                }
            }

            for (dbid, mv_idxs) in by_donor {
                if !ws.bin_to_contigs.contains_key(&dbid) || !ws.bin_to_contigs.contains_key(bid) {
                    continue;
                }
                let mv_set: HashSet<u32> = mv_idxs.into_iter().collect();
                let mut union = ws.bin_to_contigs[bid].clone();
                for &c in &mv_set {
                    if ws.contig_to_bin[c as usize].as_deref() == Some(dbid.as_str()) {
                        union.push(c);
                    }
                }
                if union.len() == ws.bin_to_contigs[bid].len() {
                    continue;
                }
                let m_after = ws.compute_metrics(&union, &mut scratch);
                if coherence_ok(&pa.metrics, &m_after) {
                    let (nm, bm) = ws.apply_move(&dbid, bid, &mv_set);
                    if nm > 0 {
                        summary.n_moves += 1;
                        summary.n_moved_contigs += nm;
                        summary.bp_moved += bm;
                        pa = build_bin_profile(ws, &ws.bin_to_contigs[bid], &mut scratch);
                        if let Some(d_mem) = ws.bin_to_contigs.get(&dbid) {
                            all_profs.insert(dbid.clone(), build_bin_profile(ws, d_mem, &mut scratch));
                        } else {
                            all_profs.remove(&dbid);
                        }
                    }
                }
            }
        }
    }

    summary
}
