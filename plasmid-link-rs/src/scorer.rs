//! Calibrated multi-evidence MGE-to-host-MAG scorer, `mge_host_links.tsv` emitter,
//! and pre-binning MGE extraction evaluator.

use std::collections::HashMap;
use std::io::{self, Write};

use crate::bam_gfa::{GraphLinkEvidence, PairedEndEvidence};
use crate::coabund_tnf::{score_mge_against_hosts, CoabundTnfMetrics, HostMagProfile, MgeProfile};
use crate::crispr::CrisprLinkEvidence;
use crate::fasta::Contig;
use crate::inputs::MgeMeta;
use crate::kmer_anchor::KmerAnchorEvidence;

/// Confidence tier for a predicted MGE-to-host-MAG link.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LinkConfidence {
    High,
    Medium,
    Low,
}

impl LinkConfidence {
    pub fn as_str(&self) -> &'static str {
        match self {
            LinkConfidence::High => "high",
            LinkConfidence::Medium => "medium",
            LinkConfidence::Low => "low",
        }
    }
}

/// A scored MGE-to-host-MAG candidate link carrying all per-channel observables.
#[derive(Clone, Debug)]
pub struct MgeHostLink {
    pub mge_idx: usize,
    pub mge_id: String,
    pub mge_len: usize,
    pub mge_type: String,
    pub mge_topology: String,
    pub host_mag_idx: usize,
    pub host_mag: String,
    pub mge_in_mag: String,
    pub score: f64,
    pub confidence: LinkConfidence,
    pub evidence_channels: Vec<&'static str>,
    pub s_crispr: f64,
    pub s_kmer: f64,
    pub s_graph: f64,
    pub s_pe: f64,
    pub s_coabund: f64,
    pub s_tnf: f64,
    pub crispr_spacers: usize,
    pub crispr_min_mm: Option<usize>,
    pub trna_kmer_bp: usize,
    pub is_trna_anchor: bool,
    pub graph_hops: u8,
    pub graph_edges: usize,
    pub pe_bridges: usize,
    pub coabund_r: f64,
    pub coabund_cos: f64,
    pub n_both_present: usize,
    pub copy_ratio: f64,
    pub frac_ge_08: f64,
    pub tnf_cos: f64,
    pub tnf_z: f64,
    pub markov5_z: f64,
}

/// Configuration for multi-evidence scoring and output filtering.
#[derive(Clone, Copy, Debug)]
pub struct ScoringConfig {
    pub min_score: f64,
    pub top_k: usize,
    pub min_pe_bridges: usize,
    pub min_copy_ratio: f64,
}

impl Default for ScoringConfig {
    fn default() -> Self {
        Self {
            min_score: 0.30,
            top_k: 1,
            min_pe_bridges: 2,
            min_copy_ratio: 0.80,
        }
    }
}

/// Computes per-channel calibrated scores and noisy-OR combined probability for one `(mge, host_mag)` pair.
#[allow(clippy::too_many_arguments)]
pub fn score_pair(
    mge_len: usize,
    n_hosts: usize,
    n_samples: usize,
    crispr: Option<&CrisprLinkEvidence>,
    kmer: Option<&KmerAnchorEvidence>,
    graph: Option<&GraphLinkEvidence>,
    pe: Option<&PairedEndEvidence>,
    ct: &CoabundTnfMetrics,
    cfg: &ScoringConfig,
) -> (f64, Vec<&'static str>, [f64; 6]) {
    let mut channels: Vec<&'static str> = Vec::with_capacity(6);

    // 1. CRISPR spacer-to-protospacer channel.
    let s_crispr = if let Some(c) = crispr {
        if c.n_spacers > 0 {
            let base = match c.min_mm {
                0 => 0.92 + if c.n_spacers >= 2 { 0.06 } else { 0.0 },
                1 => 0.83 + if c.n_spacers >= 2 { 0.09 } else { 0.0 },
                2 => 0.58 + if c.n_spacers >= 2 { 0.16 } else { 0.0 },
                _ => 0.0,
            };
            if base > 0.0 {
                channels.push("crispr");
            }
            base
        } else {
            0.0
        }
    } else {
        0.0
    };

    // 2. tRNA / exact k-mer anchor channel.
    // In multi-sample datasets, discount non-tRNA k-mer sharing with a host MAG that is absent
    // in the samples carrying the MGE (typical of cross-strain homologous mobile elements).
    let s_kmer = if let Some(k) = kmer {
        let mut sc = k.anchor_score;
        if !k.is_trna_anchor && n_samples >= 3 && ct.n_mge_present >= 1 && ct.coabund_cos.is_finite()
        {
            if ct.mge_mass_in_host < 0.25 || ct.coabund_cos < 0.15 {
                sc *= 0.42;
            } else if ct.mge_mass_in_host < 0.50 || ct.coabund_cos < 0.40 {
                sc *= 0.72;
            }
        }
        if sc >= 0.30 {
            channels.push("trna_kmer");
            sc
        } else {
            0.0
        }
    } else {
        0.0
    };

    // 3. GFA assembly-graph channel.
    let s_graph = if let Some(g) = graph {
        if g.hops == 1 && g.purity >= 0.25 {
            channels.push("graph");
            if g.purity >= 0.50 {
                let extra = ((g.direct_edges.saturating_sub(1)).min(3) as f64 / 3.0) * 0.14;
                (0.72 + extra * g.purity).min(0.88)
            } else {
                0.48 * g.purity
            }
        } else if g.hops == 2 && g.purity >= 0.30 {
            channels.push("graph");
            let extra = ((g.two_hop_paths.saturating_sub(1)).min(3) as f64 / 3.0) * 0.10;
            (0.50 * g.purity + extra * g.purity).min(0.64)
        } else {
            0.0
        }
    } else {
        0.0
    };

    // 4. Paired-end BAM cross-contig bridge channel.
    let s_pe = if let Some(p) = pe {
        if p.bridges >= cfg.min_pe_bridges && p.purity >= 0.30 {
            channels.push("paired_end");
            if p.bridges >= 5 && p.purity >= 0.70 {
                0.88
            } else if p.purity >= 0.50 {
                let ramp = ((p.bridges.saturating_sub(cfg.min_pe_bridges)).min(6) as f64) / 6.0;
                (0.68 + 0.16 * ramp * p.purity).min(0.86)
            } else {
                (0.50 * p.purity).min(0.55)
            }
        } else if p.bridges == 1 && p.purity >= 0.999 && cfg.min_pe_bridges <= 2 {
            channels.push("paired_end");
            0.35
        } else {
            0.0
        }
    } else {
        0.0
    };

    // 5. Multi-sample copy-number-invariant co-abundance channel (enforcing MGE >= 0.8 * host).
    let s_coabund = if n_samples >= 2
        && ct.coabund_r.is_finite()
        && ct.coabund_cos.is_finite()
        && ct.median_copy_ratio.is_finite()
        && ct.median_copy_ratio >= cfg.min_copy_ratio
        && ct.median_copy_ratio <= 500.0
        && ct.frac_ge_08 >= 0.60
        && ct.mge_mass_in_host >= 0.50
    {
        let r = ct.coabund_r.max(0.0);
        let cos = ct.coabund_cos.max(0.0);
        let sim = 0.60 * r + 0.40 * cos;
        let mass_scale = (0.70 + 0.30 * ct.mge_mass_in_host).min(1.0);
        // Mild penalty for implausibly huge copy-number discrepancies (> 50x).
        let copy_scale = if ct.median_copy_ratio > 50.0 {
            0.85
        } else {
            1.0
        };

        if ct.n_both_present >= 3 && (r >= 0.72 || cos >= 0.80) && sim >= 0.72 {
            let norm = ((sim - 0.72) / 0.28).clamp(0.0, 1.0);
            let mut sc = 0.48 + 0.34 * norm;
            if ct.n_both_present >= 4 && r >= 0.92 && ct.coabund_r_margin >= 0.03 {
                sc += 0.08;
            } else if ct.coabund_r_margin >= 0.03 {
                sc += 0.05;
            }
            sc *= mass_scale * copy_scale;
            if sc >= 0.30 {
                channels.push("coabund");
                sc.min(0.89)
            } else {
                0.0
            }
        } else if ct.n_both_present == 2 && r >= 0.82 && cos >= 0.85 {
            let norm = ((sim - 0.82) / 0.18).clamp(0.0, 1.0);
            let mut sc = (0.46 + 0.26 * norm) * mass_scale * copy_scale;
            if ct.coabund_r_margin >= 0.03 {
                sc += 0.06;
            }
            if sc >= 0.30 {
                channels.push("coabund");
                sc.min(0.76)
            } else {
                0.0
            }
        } else if ct.n_both_present == 1
            && ct.n_mge_present == 1
            && ct.n_host_present <= 2
            && cos >= 0.88
            && ct.mge_mass_in_host >= 0.85
        {
            channels.push("coabund");
            (0.38 * copy_scale).min(0.40)
        } else {
            0.0
        }
    } else {
        0.0
    };

    // 6. Tetranucleotide CLR-TNF + 5-mer Markov host amelioration channel.
    let s_tnf = {
        let len_factor = ((mge_len as f64 - 1500.0) / 8500.0).clamp(0.65, 1.0);
        let mut sc = 0.0;
        if n_hosts >= 15 {
            let strong_z = ct.tnf_z >= 2.0 || ct.markov5_z >= 2.2;
            let mod_z = ct.tnf_z >= 1.5 || ct.markov5_z >= 1.7;
            if (ct.tnf_cos >= 0.68 && strong_z) || (ct.tnf_cos >= 0.78 && mod_z) {
                let cos_term = ((ct.tnf_cos - 0.62) / 0.34).clamp(0.0, 1.0);
                let z_max = ct.tnf_z.max(ct.markov5_z);
                let z_term = ((z_max - 1.5) / 2.5).clamp(0.0, 1.0);
                sc = (0.28 + 0.18 * cos_term + 0.16 * z_term) * len_factor;
                if ct.markov5_margin >= 0.015 && ct.tnf_margin >= 0.02 {
                    sc += 0.05;
                }
            }
        } else if n_hosts >= 2 {
            // For small MAG sets (e.g., 5 MAGs), z-scores are bounded by sqrt(N - 1);
            // use absolute CLR-TNF similarity plus top-rank margin.
            let has_margin = ct.tnf_margin >= 0.04 || ct.markov5_margin >= 0.02;
            if (ct.tnf_cos >= 0.72 && has_margin) || (ct.tnf_cos >= 0.82 && ct.tnf_margin >= 0.0) {
                let cos_term = ((ct.tnf_cos - 0.65) / 0.30).clamp(0.0, 1.0);
                let mar_term = (ct.tnf_margin.max(0.0) / 0.15).clamp(0.0, 1.0);
                sc = (0.30 + 0.18 * cos_term + 0.12 * mar_term) * len_factor;
            }
        } else if n_hosts == 1 && ct.tnf_cos >= 0.78 {
            sc = (0.32 + 0.16 * ((ct.tnf_cos - 0.78) / 0.20).clamp(0.0, 1.0)) * len_factor;
        }

        // Single-sample depth plausibility adjustment when multi-sample co-abundance is unavailable.
        if sc > 0.0 && n_samples == 1 && ct.median_copy_ratio.is_finite() {
            if ct.median_copy_ratio < 0.50 {
                sc *= 0.75;
            } else if ct.median_copy_ratio >= cfg.min_copy_ratio && ct.median_copy_ratio <= 25.0 {
                sc += 0.04;
            }
        } else if sc > 0.0
            && s_crispr == 0.0
            && n_samples >= 3
            && ct.n_mge_present >= 1
            && ct.coabund_cos.is_finite()
            && (ct.mge_mass_in_host < 0.25 || ct.coabund_cos < 0.15)
        {
            // Discount composition-only matches to MAGs absent in the MGE's samples.
            sc *= 0.50;
        }

        if sc >= 0.28 {
            channels.push("tnf");
            sc.min(0.62)
        } else {
            0.0
        }
    };

    let combined = 1.0
        - (1.0 - s_crispr)
            * (1.0 - s_kmer)
            * (1.0 - s_graph)
            * (1.0 - s_pe)
            * (1.0 - s_coabund)
            * (1.0 - s_tnf);

    (
        combined.clamp(0.0, 1.0),
        channels,
        [s_crispr, s_kmer, s_graph, s_pe, s_coabund, s_tnf],
    )
}

/// Classifies a combined score into `high | medium | low`.
pub fn classify_confidence(score: f64) -> Option<LinkConfidence> {
    if score >= 0.80 {
        Some(LinkConfidence::High)
    } else if score >= 0.55 {
        Some(LinkConfidence::Medium)
    } else if score >= 0.30 {
        Some(LinkConfidence::Low)
    } else {
        None
    }
}

/// Evaluates all candidate MGEs against all host MAGs across all evidence channels in parallel
/// and returns the top-K links per MGE meeting `cfg.min_score`.
#[allow(clippy::too_many_arguments)]
pub fn link_all_mges(
    mges: &[&Contig],
    mge_metas: &[MgeMeta],
    mge_profiles: &[MgeProfile],
    hosts: &[HostMagProfile],
    contig_to_mag: &HashMap<String, usize>,
    crispr_map: &HashMap<(usize, usize), CrisprLinkEvidence>,
    kmer_map: &HashMap<(usize, usize), KmerAnchorEvidence>,
    graph_map: &HashMap<(usize, usize), GraphLinkEvidence>,
    pe_map: &HashMap<(usize, usize), PairedEndEvidence>,
    n_samples: usize,
    cfg: &ScoringConfig,
    threads: usize,
) -> Vec<MgeHostLink> {
    if mges.is_empty() || hosts.is_empty() {
        return Vec::new();
    }

    let n_hosts = hosts.len();
    let n_threads = threads.max(1);
    let chunk_size = (mges.len() + n_threads - 1) / n_threads;
    let mut parts: Vec<Vec<MgeHostLink>> = vec![Vec::new(); n_threads];

    std::thread::scope(|s| {
        for (ci, (chunk, slot)) in mge_profiles
            .chunks(chunk_size.max(1))
            .zip(parts.iter_mut())
            .enumerate()
        {
            let base = ci * chunk_size.max(1);
            s.spawn(move || {
                let mut local_links = Vec::new();
                for (li, mprof) in chunk.iter().enumerate() {
                    let mge_idx = base + li;
                    let mge_contig = mges[mge_idx];
                    let meta = &mge_metas[mge_idx];
                    let ct_vec = score_mge_against_hosts(mprof, hosts);

                    let in_mag_name = contig_to_mag
                        .get(&mge_contig.id)
                        .map(|&mi| hosts[mi].mag_name.clone())
                        .unwrap_or_else(|| "unbinned".to_string());

                    let mut candidates: Vec<MgeHostLink> = Vec::new();
                    for h_idx in 0..n_hosts {
                        let key = (mge_idx, h_idx);
                        let c_ev = crispr_map.get(&key);
                        let k_ev = kmer_map.get(&key);
                        let g_ev = graph_map.get(&key);
                        let p_ev = pe_map.get(&key);
                        let ct = &ct_vec[h_idx];

                        let (score, channels, ch_scores) = score_pair(
                            mge_contig.len(),
                            n_hosts,
                            n_samples,
                            c_ev,
                            k_ev,
                            g_ev,
                            p_ev,
                            ct,
                            cfg,
                        );
                        if score < cfg.min_score || channels.is_empty() {
                            continue;
                        }
                        let Some(conf) = classify_confidence(score) else {
                            continue;
                        };
                        candidates.push(MgeHostLink {
                            mge_idx,
                            mge_id: mge_contig.id.clone(),
                            mge_len: mge_contig.len(),
                            mge_type: meta.mge_type.clone(),
                            mge_topology: meta.topology.clone(),
                            host_mag_idx: h_idx,
                            host_mag: hosts[h_idx].mag_name.clone(),
                            mge_in_mag: in_mag_name.clone(),
                            score,
                            confidence: conf,
                            evidence_channels: channels,
                            s_crispr: ch_scores[0],
                            s_kmer: ch_scores[1],
                            s_graph: ch_scores[2],
                            s_pe: ch_scores[3],
                            s_coabund: ch_scores[4],
                            s_tnf: ch_scores[5],
                            crispr_spacers: c_ev.map_or(0, |e| e.n_spacers),
                            crispr_min_mm: c_ev.map(|e| e.min_mm),
                            trna_kmer_bp: k_ev.map_or(0, |e| e.max_anchor_bp),
                            is_trna_anchor: k_ev.map_or(false, |e| e.is_trna_anchor),
                            graph_hops: g_ev.map_or(0, |e| e.hops),
                            graph_edges: g_ev.map_or(0, |e| e.direct_edges + e.two_hop_paths),
                            pe_bridges: p_ev.map_or(0, |e| e.bridges),
                            coabund_r: ct.coabund_r,
                            coabund_cos: ct.coabund_cos,
                            n_both_present: ct.n_both_present,
                            copy_ratio: ct.median_copy_ratio,
                            frac_ge_08: ct.frac_ge_08,
                            tnf_cos: ct.tnf_cos,
                            tnf_z: ct.tnf_z,
                            markov5_z: ct.markov5_z,
                        });
                    }

                    candidates.sort_by(|a, b| {
                        b.score
                            .partial_cmp(&a.score)
                            .unwrap_or(std::cmp::Ordering::Equal)
                            .then_with(|| {
                                b.tnf_cos
                                    .partial_cmp(&a.tnf_cos)
                                    .unwrap_or(std::cmp::Ordering::Equal)
                            })
                    });
                    candidates.truncate(cfg.top_k);
                    local_links.extend(candidates);
                }
                *slot = local_links;
            });
        }
    });

    let mut out = Vec::new();
    for p in parts {
        out.extend(p);
    }
    out.sort_by(|a, b| {
        b.score
            .partial_cmp(&a.score)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then_with(|| a.mge_id.cmp(&b.mge_id))
    });
    out
}

/// Writes `mge_host_links.tsv`.
pub fn write_links_tsv<W: Write>(w: &mut W, links: &[MgeHostLink]) -> io::Result<()> {
    writeln!(
        w,
        "mge_id\tmge_len\tmge_type\tmge_topology\thost_mag\tmge_in_mag\tlink_confidence\tscore\tevidence_channels\tcrispr_spacers\tcrispr_min_mm\ttrna_kmer_bp\tis_trna_anchor\tgraph_hops\tgraph_edges\tpe_bridges\tcoabund_r\tcoabund_cos\tn_both_present\tcopy_ratio\tfrac_ge_08\ttnf_cos\ttnf_z\tmarkov5_z"
    )?;
    for l in links {
        let ch = l.evidence_channels.join(",");
        let mm_s = l
            .crispr_min_mm
            .map(|v| v.to_string())
            .unwrap_or_else(|| "NA".to_string());
        let r_s = fmt_opt_f64(l.coabund_r, 4);
        let cos_s = fmt_opt_f64(l.coabund_cos, 4);
        let cr_s = fmt_opt_f64(l.copy_ratio, 3);
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.3}\t{:.4}\t{:.3}\t{:.3}",
            l.mge_id,
            l.mge_len,
            l.mge_type,
            l.mge_topology,
            l.host_mag,
            l.mge_in_mag,
            l.confidence.as_str(),
            l.score,
            ch,
            l.crispr_spacers,
            mm_s,
            l.trna_kmer_bp,
            l.is_trna_anchor,
            l.graph_hops,
            l.graph_edges,
            l.pe_bridges,
            r_s,
            cos_s,
            l.n_both_present,
            cr_s,
            l.frac_ge_08,
            l.tnf_cos,
            l.tnf_z,
            l.markov5_z,
        )?;
    }
    w.flush()?;
    Ok(())
}

/// Summary metrics for evaluating pre-binning MGE extraction ("pulling out plasmids before binning").
#[derive(Clone, Debug, Default)]
pub struct PrebinningSummary {
    pub total_mges: usize,
    pub total_mge_bp: usize,
    pub mges_currently_binned: usize,
    pub mges_currently_unbinned: usize,
    pub binned_high_copy_ge2x: usize,
    pub binned_discordant_host: usize,
    pub unbinned_relinked_high: usize,
    pub unbinned_relinked_medium: usize,
    pub unbinned_relinked_low: usize,
    pub total_linked_high: usize,
    pub total_linked_medium: usize,
    pub total_linked_low: usize,
}

/// Evaluates pre-binning MGE extraction status and writes a per-MAG summary TSV.
pub fn evaluate_prebinning<W: Write>(
    w: Option<&mut W>,
    mges: &[&Contig],
    mge_profiles: &[MgeProfile],
    hosts: &[HostMagProfile],
    contig_to_mag: &HashMap<String, usize>,
    links: &[MgeHostLink],
) -> io::Result<PrebinningSummary> {
    // Keep top-1 link per MGE.
    let mut best_link: HashMap<usize, &MgeHostLink> = HashMap::new();
    for l in links {
        best_link
            .entry(l.mge_idx)
            .and_modify(|cur| {
                if l.score > cur.score {
                    *cur = l;
                }
            })
            .or_insert(l);
    }

    let mut summary = PrebinningSummary {
        total_mges: mges.len(),
        total_mge_bp: mges.iter().map(|c| c.len()).sum(),
        ..Default::default()
    };

    let n_hosts = hosts.len();
    let mut mag_binned_mges = vec![0usize; n_hosts];
    let mut mag_binned_mge_bp = vec![0usize; n_hosts];
    let mut mag_binned_high_copy = vec![0usize; n_hosts];
    let mut mag_relinked_high = vec![0usize; n_hosts];
    let mut mag_relinked_med = vec![0usize; n_hosts];
    let mut mag_relinked_low = vec![0usize; n_hosts];
    let mut mag_relinked_bp = vec![0usize; n_hosts];

    for (mi, c) in mges.iter().enumerate() {
        let cur_mag = contig_to_mag.get(&c.id).copied();
        let top = best_link.get(&mi).copied();

        if let Some(l) = top {
            match l.confidence {
                LinkConfidence::High => summary.total_linked_high += 1,
                LinkConfidence::Medium => summary.total_linked_medium += 1,
                LinkConfidence::Low => summary.total_linked_low += 1,
            }
        }

        if let Some(bin_idx) = cur_mag {
            summary.mges_currently_binned += 1;
            mag_binned_mges[bin_idx] += 1;
            mag_binned_mge_bp[bin_idx] += c.len();

            // Check whether this binned MGE sits at >= 2x host MAG coverage.
            let m_cov = mge_profiles[mi].mean_total_depth;
            let h_cov = hosts[bin_idx].mean_total_depth;
            if h_cov > 0.1 && m_cov >= 2.0 * h_cov {
                summary.binned_high_copy_ge2x += 1;
                mag_binned_high_copy[bin_idx] += 1;
            }
            if let Some(l) = top {
                if l.host_mag_idx != bin_idx && l.confidence != LinkConfidence::Low {
                    summary.binned_discordant_host += 1;
                }
            }
        } else {
            summary.mges_currently_unbinned += 1;
            if let Some(l) = top {
                match l.confidence {
                    LinkConfidence::High => {
                        summary.unbinned_relinked_high += 1;
                        mag_relinked_high[l.host_mag_idx] += 1;
                    }
                    LinkConfidence::Medium => {
                        summary.unbinned_relinked_medium += 1;
                        mag_relinked_med[l.host_mag_idx] += 1;
                    }
                    LinkConfidence::Low => {
                        summary.unbinned_relinked_low += 1;
                        mag_relinked_low[l.host_mag_idx] += 1;
                    }
                }
                mag_relinked_bp[l.host_mag_idx] += c.len();
            }
        }
    }

    if let Some(writer) = w {
        writeln!(
            writer,
            "host_mag\tmag_contigs\tmag_bp\tmag_mean_depth\tbinned_mges\tbinned_mge_bp\tbinned_mges_ge2x_copy\tunbinned_relinked_high\tunbinned_relinked_medium\tunbinned_relinked_low\tunbinned_relinked_bp"
        )?;
        for (i, h) in hosts.iter().enumerate() {
            writeln!(
                writer,
                "{}\t{}\t{}\t{:.3}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                h.mag_name,
                h.n_contigs,
                h.total_bp,
                h.mean_total_depth,
                mag_binned_mges[i],
                mag_binned_mge_bp[i],
                mag_binned_high_copy[i],
                mag_relinked_high[i],
                mag_relinked_med[i],
                mag_relinked_low[i],
                mag_relinked_bp[i],
            )?;
        }
        writer.flush()?;
    }

    Ok(summary)
}

fn fmt_opt_f64(v: f64, prec: usize) -> String {
    if v.is_finite() {
        format!("{:.*}", prec, v)
    } else {
        "NA".to_string()
    }
}
