use std::collections::HashSet;

use crate::features::TNF_DIM;
use crate::io::ContigDomain;
use crate::markers::MarkerScratch;
use crate::workspace::{profile_similarity_one, Workspace};

#[derive(Debug, Clone)]
pub struct StealthOp {
    pub bin_id: String,
    pub n_removed: usize,
    pub bp_removed: u64,
    pub contigs_removed: Vec<String>,
    pub compl_before: f64,
    pub contam_before: f64,
    pub compl_after: f64,
    pub contam_after: f64,
    pub tail_frac: f64,
    pub trigger: &'static str,
}

#[derive(Debug, Clone, Default)]
pub struct StealthSummary {
    pub bins_cleaned: usize,
    pub total_contigs_removed: usize,
    pub total_bp_removed: u64,
    pub ops: Vec<StealthOp>,
}

/// Identifies `outliers:stealth_tail` contigs inside `members` matching `tools.py:find_outlier_contigs`.
pub fn detect_stealth_tail_contigs(
    ws: &Workspace,
    members: &[u32],
    scratch: &mut MarkerScratch,
) -> Vec<u32> {
    let n = members.len();
    if n < 5 {
        return Vec::new();
    }
    let m_cur = ws.compute_metrics(members, scratch);
    let stats = ws.bin_centroid_and_dispersion(members);
    let clr_thresh = (stats.clr_med + 3.2 * stats.clr_mad).max(6.2);

    let mut out = Vec::new();
    let mut vbuf = vec![0.0f64; ws.n_samples];

    for pos_i in 0..n {
        let cid = members[pos_i];
        let c_dist = stats.clr_dists[pos_i];
        let rn = ws.tnf_norm_row(cid);
        let mut c_cos = 0.0f64;
        for j in 0..TNF_DIM {
            c_cos += (rn[j] as f64) * stats.c_norm[j];
        }
        let d_dev = (stats.log2_depths[pos_i] - stats.log2_depth_med).abs();
        let g_dev = ((ws.gc[cid as usize] as f64) - stats.gc_med).abs();
        let tax_i = ws.taxonomy[cid as usize].as_ref();

        // Multi-sample co-abundant contigs belong to the same host organism (genomic islands / rRNA operons).
        if ws.n_samples > 1 {
            let ld = ws.log_depths_row(cid);
            for s in 0..ws.n_samples {
                vbuf[s] = ld[s] as f64;
            }
            let (rms_i, _, pr_i, _) =
                profile_similarity_one(&vbuf, &stats.prof, stats.prof_std, stats.prof_norm);
            if pr_i >= 0.95 && rms_i <= 0.35 {
                let cross_phy_high_gc = tax_i.map_or(false, |t| {
                    m_cur.classified_bp_frac >= 0.25
                        && !m_cur.dom_phylum.is_empty()
                        && m_cur.phylum_purity >= 0.70
                        && !t.ranks[1].is_empty()
                        && t.ranks[1] != m_cur.dom_phylum
                        && g_dev >= 0.08
                });
                if !cross_phy_high_gc {
                    continue;
                }
            }
        }

        let strong_comp =
            c_dist >= clr_thresh && (c_cos < 0.92 || g_dev >= 0.04 || d_dev >= 0.7);
        let strong_depth_gc =
            d_dev >= 1.3 && (g_dev >= 0.03 || c_dist >= stats.clr_med + 2.2 * stats.clr_mad);
        let strong_gc = g_dev >= 0.075 && c_dist >= stats.clr_med + 2.0 * stats.clr_mad;

        let mut tax_corr = false;
        if let Some(t) = tax_i {
            if m_cur.classified_bp_frac >= 0.25 {
                if !m_cur.dom_phylum.is_empty()
                    && m_cur.phylum_purity >= 0.70
                    && !t.ranks[1].is_empty()
                    && t.ranks[1] != m_cur.dom_phylum
                {
                    if g_dev >= 0.025
                        || d_dev >= 0.5
                        || c_dist >= stats.clr_med + 1.8 * stats.clr_mad
                    {
                        tax_corr = true;
                    }
                } else if !m_cur.dom_family.is_empty()
                    && m_cur.family_purity >= 0.65
                    && !t.ranks[4].is_empty()
                    && t.ranks[4] != m_cur.dom_family
                {
                    if g_dev >= 0.035
                        || d_dev >= 0.65
                        || c_dist >= stats.clr_med + 2.2 * stats.clr_mad
                    {
                        tax_corr = true;
                    }
                }
            }
        }

        if strong_comp || strong_depth_gc || strong_gc || tax_corr {
            out.push(cid);
        }
    }

    out
}

/// Deterministically purifies `outliers:stealth_tail` contigs under strict marker-quality,
/// backbone-masking, and prokaryotic genome-drop guardrails.
pub fn purify_stealth_tail(ws: &mut Workspace, min_bin_bp: u64) -> StealthSummary {
    let mut summary = StealthSummary::default();
    let mut scratch = MarkerScratch::new(ws.marker_model.num_markers);

    let bin_ids: Vec<String> = ws.bin_to_contigs.keys().cloned().collect();
    for bid in bin_ids {
        let members = match ws.bin_to_contigs.get(&bid) {
            Some(v) if v.len() >= 5 => v.clone(),
            _ => continue,
        };
        let total_bp: u64 = members.iter().map(|&c| ws.lengths[c as usize] as u64).sum();
        if total_bp < min_bin_bp {
            continue;
        }

        let m_before = ws.compute_metrics(&members, &mut scratch);
        if m_before.is_euk_bin || m_before.is_host_bin || m_before.euk_host_frac >= 0.50 {
            continue;
        }
        // Leave non-chromosomal plasmid/viral bins with zero marker contamination untouched.
        if m_before.completeness < 5.0 && m_before.contamination == 0.0 {
            continue;
        }

        let stealth = detect_stealth_tail_contigs(ws, &members, &mut scratch);
        if stealth.is_empty() || stealth.len() >= members.len() {
            continue;
        }

        let drop_bp: u64 = stealth.iter().map(|&c| ws.lengths[c as usize] as u64).sum();
        let tail_frac = (drop_bp as f64) / (total_bp.max(1) as f64);

        // Guardrail: never drop a genome-scale prokaryotic subset (>=500 kb, C>=35%, non-euk).
        if drop_bp >= 500_000 {
            let m_drop = ws.score_markers(&stealth, &mut scratch);
            let drop_euk_bp: u64 = stealth
                .iter()
                .filter(|&&c| matches!(ws.contig_domain(c), ContigDomain::Host | ContigDomain::Eukaryote))
                .map(|&c| ws.lengths[c as usize] as u64)
                .sum();
            if m_drop.completeness >= 35.0 && (drop_euk_bp as f64) / (drop_bp as f64) < 0.50 {
                continue;
            }
        }

        let stealth_set: HashSet<u32> = stealth.iter().copied().collect();
        let rem: Vec<u32> = members
            .iter()
            .copied()
            .filter(|c| !stealth_set.contains(c))
            .collect();
        let rem_bp: u64 = rem.iter().map(|&c| ws.lengths[c as usize] as u64).sum();
        if rem_bp < min_bin_bp {
            continue;
        }

        let m_after = ws.compute_metrics(&rem, &mut scratch);
        if m_after.completeness < m_before.completeness - 0.5 {
            continue;
        }

        let contam_cleanup = m_before.contamination >= 5.0
            && (m_before.contamination - m_after.contamination) >= 1.0
            && m_after.q5_score > m_before.q5_score + 3.0;

        let clean_coabund_protected = m_before.contamination < 4.5
            && m_before.cov_corr_mean.map_or(false, |cc| cc >= 0.95);
        // Backbone masking requires a dominant chromosome contig (>=1 Mb and >=50% of bin bp)
        // hiding a substantial multi-contig foreign tail (>=20 contigs and >=5% of bin bp).
        let has_backbone = m_before.max_contig_bp >= 1_000_000
            && (m_before.max_contig_bp as f64) / (total_bp.max(1) as f64) >= 0.50;
        let backbone_tail = has_backbone
            && stealth.len() >= 20
            && tail_frac >= 0.05
            && !clean_coabund_protected
            && m_after.contamination <= m_before.contamination + 0.05
            && m_after.completeness >= 50.0;

        if !contam_cleanup && !backbone_tail {
            continue;
        }

        let trigger = if contam_cleanup {
            "marker_contam_cleanup"
        } else {
            "backbone_stealth_tail"
        };

        let mut contigs_removed: Vec<String> = stealth
            .iter()
            .map(|&c| ws.names[c as usize].clone())
            .collect();
        contigs_removed.sort();

        let (n_removed, bp_removed) = ws.apply_remove(&bid, &stealth_set);
        if n_removed > 0 {
            summary.bins_cleaned += 1;
            summary.total_contigs_removed += n_removed;
            summary.total_bp_removed += bp_removed;
            summary.ops.push(StealthOp {
                bin_id: bid,
                n_removed,
                bp_removed,
                contigs_removed,
                compl_before: m_before.completeness,
                contam_before: m_before.contamination,
                compl_after: m_after.completeness,
                contam_after: m_after.contamination,
                tail_frac,
                trigger,
            });
        }
    }

    summary
}
