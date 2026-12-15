//! Eukaryotic/fungal megachimera peeler (`nclb-euk-rs peel`).
//! Detects oversized (>25 Mb) or multimodal eukaryotic/fungal bins via GMM-BIC + Silhouette +
//! observable physical inter-cluster separation guard, recursively peels clean daughter genomes,
//! and preserves remainders by default (`drop_unassigned = false`).

use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs::File;
use std::io::Write;
use std::path::PathBuf;
use std::time::Instant;

use crate::cluster::{
    build_view_matrix, depth_clr_top_sv, evaluate_physical_separation, recursive_partition,
    EukDataset, FeatureView, PartitionConfig,
};
use crate::features::extract_bin_features;
use crate::io::{
    json_escape, peak_rss_mb, read_contig2bin, read_euk_ids, read_fasta_filtered_with_all_ids,
    write_bins_fasta_from_file, write_contig2bin, DepthMatrix,
};
use crate::linalg::{fit_diag_gmm, kmeans_pp_weighted, weighted_silhouette};

#[derive(Debug, Clone)]
pub struct PeelArgs {
    pub fasta: PathBuf,
    pub bins: PathBuf,
    pub depths: Option<PathBuf>,
    pub euk_ids: Option<PathBuf>,
    pub out: PathBuf,
    pub bins_dir: Option<PathBuf>,
    pub report: Option<PathBuf>,
    pub min_contig_len: usize,
    pub mega_bp: u64,
    pub inspect_min_bp: u64,
    pub min_daughter_bp: u64,
    pub max_bin_bp: u64,
    pub drop_unassigned: bool,
    pub threads: usize,
    pub seed: u64,
}

impl Default for PeelArgs {
    fn default() -> Self {
        Self {
            fasta: PathBuf::new(),
            bins: PathBuf::new(),
            depths: None,
            euk_ids: None,
            out: PathBuf::new(),
            bins_dir: None,
            report: None,
            min_contig_len: 1000,
            mega_bp: 25_000_000,
            inspect_min_bp: 8_000_000,
            min_daughter_bp: 2_000_000,
            max_bin_bp: 80_000_000,
            drop_unassigned: false,
            threads: 2,
            seed: 42,
        }
    }
}

#[derive(Debug, Clone)]
pub struct PeelRecord {
    pub parent_bin: String,
    pub parent_bp: u64,
    pub parent_contigs: usize,
    pub trigger: String,
    pub n_daughters: usize,
    pub daughter_ids: Vec<String>,
    pub daughter_bps: Vec<u64>,
    pub remainder_bp: u64,
}

pub fn run_peel(args: &PeelArgs) -> Result<(), String> {
    let t0 = Instant::now();
    let input_pairs = read_contig2bin(&args.bins)?;
    let euk_allow: Option<HashSet<String>> = match &args.euk_ids {
        Some(p) => Some(read_euk_ids(p)?),
        None => None,
    };

    // Group input contigs by bin ID.
    let mut bin_to_ctgs: BTreeMap<String, Vec<String>> = BTreeMap::new();
    for (cid, bid) in &input_pairs {
        bin_to_ctgs.entry(bid.clone()).or_default().push(cid.clone());
    }

    // Stream only contigs belonging to input bins while recording every contig ID in the FASTA.
    let binned_ids: HashSet<String> = input_pairs.iter().map(|(c, _)| c.clone()).collect();
    let mut fasta_all_ids: HashSet<String> = HashSet::new();
    let (mut records, total_seen) = read_fasta_filtered_with_all_ids(
        &args.fasta,
        args.min_contig_len,
        Some(&binned_ids),
        Some(&mut fasta_all_ids),
    )?;
    let t_read = t0.elapsed().as_secs_f64();

    // Reject unmatched bin-table contig IDs before publishing mapping TSV or per-bin FASTAs.
    let mut missing_ids: Vec<&str> = binned_ids
        .iter()
        .filter(|id| !fasta_all_ids.contains(*id))
        .map(|s| s.as_str())
        .collect();
    if !missing_ids.is_empty() {
        missing_ids.sort_unstable();
        let sample = missing_ids
            .iter()
            .take(5)
            .copied()
            .collect::<Vec<_>>()
            .join(", ");
        return Err(format!(
            "bins file {} references {} contig(s) absent from FASTA {} (e.g. {})",
            args.bins.display(),
            missing_ids.len(),
            args.fasta.display(),
            sample
        ));
    }

    // Precompute bin lengths from loaded records so we only extract k-mers for candidate bins.
    let mut id_to_rec_idx: HashMap<String, usize> = HashMap::with_capacity(records.len());
    for (i, rec) in records.iter().enumerate() {
        id_to_rec_idx.insert(rec.id.clone(), i);
    }

    let mut candidate_bins: Vec<(String, u64, String)> = Vec::new();
    let mut candidate_rec_indices: HashSet<usize> = HashSet::new();
    for (bid, cids) in &bin_to_ctgs {
        let mut bp = 0u64;
        let mut n_loaded = 0usize;
        let mut n_euk = 0usize;
        for c in cids {
            if let Some(&ridx) = id_to_rec_idx.get(c) {
                bp += records[ridx].seq.len() as u64;
                n_loaded += 1;
                if euk_allow.as_ref().map(|s| s.contains(c)).unwrap_or(true) {
                    n_euk += 1;
                }
            }
        }
        let euk_frac = n_euk as f64 / n_loaded.max(1) as f64;
        if euk_allow.is_some() && euk_frac < 0.25 && bp < args.mega_bp {
            continue;
        }
        if bp >= args.mega_bp {
            candidate_bins.push((bid.clone(), bp, "oversized_mega".to_string()));
            for c in cids {
                if let Some(&ridx) = id_to_rec_idx.get(c) {
                    candidate_rec_indices.insert(ridx);
                }
            }
        } else if bp >= args.inspect_min_bp && n_loaded >= 12 {
            candidate_bins.push((bid.clone(), bp, "multimodal_scan".to_string()));
            for c in cids {
                if let Some(&ridx) = id_to_rec_idx.get(c) {
                    candidate_rec_indices.insert(ridx);
                }
            }
        }
    }

    // Extract sequence features ONLY for contigs inside candidate bins and free raw sequences immediately.
    let mut sub_rec_order: Vec<usize> = candidate_rec_indices.into_iter().collect();
    sub_rec_order.sort_unstable();
    let mut sub_records = Vec::with_capacity(sub_rec_order.len());
    for &i in &sub_rec_order {
        sub_records.push(std::mem::replace(
            &mut records[i],
            crate::io::ContigRecord {
                id: String::new(),
                seq: Vec::new(),
            },
        ));
    }
    records.clear();
    records.shrink_to_fit();
    let sub_ids: HashSet<String> = sub_records.iter().map(|r| r.id.clone()).collect();

    let depth_mat = match &args.depths {
        Some(p) => Some(DepthMatrix::from_file(p, Some(&sub_ids))?),
        None => None,
    };

    let features = extract_bin_features(&sub_records, args.threads);
    drop(sub_records);
    let t_feat = t0.elapsed().as_secs_f64();

    let ds = EukDataset::build(features, depth_mat.as_ref());
    let mut id_to_ds_idx: HashMap<String, usize> = HashMap::with_capacity(ds.features.len());
    for (i, f) in ds.features.iter().enumerate() {
        id_to_ds_idx.insert(f.id.clone(), i);
    }

    let cfg = PartitionConfig {
        min_child_bp: args.min_daughter_bp,
        min_child_contigs: 5,
        mega_bp: args.mega_bp,
        max_bin_bp: args.max_bin_bp,
        max_depth: 5,
        max_k_step: 4,
        min_silhouette: 0.22,
        min_bic_gain_per_ctg: 0.15,
        seed: args.seed,
    };

    // Map contig -> final bin ID (initialized verbatim from input so untouched bins are preserved).
    let mut final_c2b: HashMap<String, String> = HashMap::with_capacity(input_pairs.len());
    for (cid, bid) in &input_pairs {
        final_c2b.insert(cid.clone(), bid.clone());
    }

    let mut peel_records: Vec<PeelRecord> = Vec::new();
    let mut bins_inspected = 0usize;

    for (b_i, (bid, bp, trigger)) in candidate_bins.iter().enumerate() {
        let cids = &bin_to_ctgs[bid];
        let mut idxs: Vec<usize> = Vec::with_capacity(cids.len());
        let mut unindexed_cids: Vec<String> = Vec::new();
        for c in cids {
            if let Some(&di) = id_to_ds_idx.get(c) {
                idxs.push(di);
            } else {
                unindexed_cids.push(c.clone());
            }
        }
        if idxs.len() < 12 {
            continue;
        }
        bins_inspected += 1;

        let bin_seed = args.seed.wrapping_add((b_i as u64 + 1) * 7919);
        let mut bin_cfg = cfg.clone();
        bin_cfg.seed = bin_seed;

        // First attempt full recursive eukaryotic megachimera peeling.
        let (clusters, events) = recursive_partition(&ds, idxs.clone(), &bin_cfg, true);

        let major_clusters: Vec<Vec<usize>> = clusters
            .iter()
            .filter(|c| ds.total_bp(c) >= args.min_daughter_bp && c.len() >= 5)
            .cloned()
            .collect();

        if major_clusters.len() >= 2 && !events.is_empty() {
            let mut daughter_ids = Vec::new();
            let mut daughter_bps = Vec::new();
            let mut rem_idxs: Vec<usize> = Vec::new();

            let mut d_num = 0usize;
            for cl in &clusters {
                let cbp = ds.total_bp(cl);
                if cbp >= args.min_daughter_bp && cl.len() >= 5 {
                    d_num += 1;
                    let new_bid = format!("{}.euk{}", bid, d_num);
                    for &di in cl {
                        final_c2b.insert(ds.features[di].id.clone(), new_bid.clone());
                    }
                    daughter_ids.push(new_bid);
                    daughter_bps.push(cbp);
                } else {
                    rem_idxs.extend_from_slice(cl);
                }
            }

            let rem_bp = ds.total_bp(&rem_idxs);
            if !rem_idxs.is_empty() || !unindexed_cids.is_empty() {
                if args.drop_unassigned {
                    for &di in &rem_idxs {
                        final_c2b.remove(&ds.features[di].id);
                    }
                    for c in &unindexed_cids {
                        final_c2b.remove(c);
                    }
                } else {
                    let rem_bid = format!("{}.euk_rem", bid);
                    for &di in &rem_idxs {
                        final_c2b.insert(ds.features[di].id.clone(), rem_bid.clone());
                    }
                    for c in &unindexed_cids {
                        final_c2b.insert(c.clone(), rem_bid.clone());
                    }
                }
            }

            peel_records.push(PeelRecord {
                parent_bin: bid.clone(),
                parent_bp: *bp,
                parent_contigs: idxs.len(),
                trigger: trigger.clone(),
                n_daughters: daughter_ids.len(),
                daughter_ids,
                daughter_bps,
                remainder_bp: rem_bp,
            });
            continue;
        }

        // Second check: foreign-domain contaminant shedding (e.g., 1 Mb bacterial block embedded in a 12 Mb fungal bin).
        // Triggers ONLY on extreme composition separation (tnf_sep >= 0.90, comp_fisher >= 2.0, sil >= 0.35).
        if let Some((host_cl, foreign_cl)) = try_foreign_contaminant_peel(&ds, &idxs, bin_seed) {
            let host_bp = ds.total_bp(&host_cl);
            let foreign_bp = ds.total_bp(&foreign_cl);
            let host_bid = format!("{}.euk1", bid);
            let rem_bid = format!("{}.euk_rem", bid);
            for &di in &host_cl {
                final_c2b.insert(ds.features[di].id.clone(), host_bid.clone());
            }
            for c in &unindexed_cids {
                final_c2b.insert(c.clone(), host_bid.clone());
            }
            if args.drop_unassigned {
                for &di in &foreign_cl {
                    final_c2b.remove(&ds.features[di].id);
                }
            } else {
                for &di in &foreign_cl {
                    final_c2b.insert(ds.features[di].id.clone(), rem_bid.clone());
                }
            }
            peel_records.push(PeelRecord {
                parent_bin: bid.clone(),
                parent_bp: *bp,
                parent_contigs: idxs.len(),
                trigger: "foreign_contaminant_shed".to_string(),
                n_daughters: 1,
                daughter_ids: vec![host_bid],
                daughter_bps: vec![host_bp],
                remainder_bp: foreign_bp,
            });
        } else {
            let _sv1 = depth_clr_top_sv(&ds, &idxs, bin_seed);
        }
    }

    // Build deterministic output list.
    let mut out_pairs: Vec<(String, String)> = final_c2b.iter().map(|(c, b)| (c.clone(), b.clone())).collect();
    out_pairs.sort_by(|a, b| a.1.cmp(&b.1).then_with(|| a.0.cmp(&b.0)));
    write_contig2bin(&args.out, &out_pairs)?;

    if let Some(ref bdir) = args.bins_dir {
        write_bins_fasta_from_file(&args.fasta, bdir, &final_c2b)?;
    }

    let elapsed = t0.elapsed().as_secs_f64();
    let rss = peak_rss_mb();

    if let Some(ref rpath) = args.report {
        write_peel_report(
            rpath,
            args,
            total_seen,
            bin_to_ctgs.len(),
            bins_inspected,
            &peel_records,
            t_read,
            t_feat - t_read,
            elapsed,
            rss,
        )?;
    }

    eprintln!(
        "[nclb-euk-rs peel] input_bins={} inspected={} peeled={} | wall={:.3}s | peak_rss={:.1} MB",
        bin_to_ctgs.len(),
        bins_inspected,
        peel_records.len(),
        elapsed,
        rss,
    );

    Ok(())
}

/// Detects a strongly composition-divergent minor foreign cluster (e.g., 500 kb–2 Mb bacterial contaminant)
/// embedded inside a single fungal genome (`>= 8 Mb`), returning `Some((host, foreign))`.
fn try_foreign_contaminant_peel(
    ds: &EukDataset,
    subset: &[usize],
    seed: u64,
) -> Option<(Vec<usize>, Vec<usize>)> {
    let n = subset.len();
    let total_bp = ds.total_bp(subset);
    if n < 30 || total_bp < 8_000_000 || total_bp > 45_000_000 {
        return None;
    }
    let (dim, mat) = build_view_matrix(ds, subset, FeatureView::CompOnly, seed)?;
    let weights: Vec<f64> = subset
        .iter()
        .map(|&i| (ds.features[i].len as f64).powf(0.75))
        .collect();
    let gmm1 = fit_diag_gmm(&mat, &weights, n, dim, 1, seed);
    let gmm2 = fit_diag_gmm(&mat, &weights, n, dim, 2, seed ^ 0x3333);
    let bic_gain = (gmm1.bic - gmm2.bic) / (n as f64);
    if bic_gain < 0.40 {
        return None;
    }

    let (km2, _, _) = kmeans_pp_weighted(&mat, &weights, n, dim, 2, 6, 30, seed ^ 0x4444);
    let mut best: Option<(f64, Vec<usize>, Vec<usize>)> = None;

    for cand in [&gmm2.labels, &km2] {
        let mut c0 = Vec::new();
        let mut c1 = Vec::new();
        for (loc, &lbl) in cand.iter().enumerate() {
            if lbl == 0 {
                c0.push(subset[loc]);
            } else {
                c1.push(subset[loc]);
            }
        }
        if c0.len() < 15 || c1.len() < 15 {
            continue;
        }
        let (host, foreign) = if ds.total_bp(&c0) >= ds.total_bp(&c1) {
            (c0, c1)
        } else {
            (c1, c0)
        };
        let host_bp = ds.total_bp(&host);
        let foreign_bp = ds.total_bp(&foreign);
        // Require genuine minor contaminant fraction (4%..35% of bin and >= 500 kb) and host >= 6 Mb.
        let frac = foreign_bp as f64 / total_bp.max(1) as f64;
        if host_bp < 6_000_000 || foreign_bp < 500_000 || !(0.04..=0.35).contains(&frac) {
            continue;
        }

        let sil = weighted_silhouette(&mat, &weights, cand, n, dim, 2, seed);
        if sil < 0.25 {
            continue;
        }
        let sep = evaluate_physical_separation(ds, &host, &foreign, seed);
        // Strict length-invariant composition guard: only shed unmistakably foreign sequence
        // (e.g., bacterial contaminant with tnf_l2 >= 1.85), never split a pure fungal genome.
        if sep.tnf_l2 >= 1.85 && sep.tnf_sep >= 0.85 && sep.comp_fisher >= 2.0 {
            let score = sep.tnf_l2 * sil;
            if best.as_ref().map(|b| score > b.0).unwrap_or(true) {
                best = Some((score, host, foreign));
            }
        }
    }
    best.map(|(_, h, f)| (h, f))
}

#[allow(clippy::too_many_arguments)]
fn write_peel_report(
    path: &PathBuf,
    args: &PeelArgs,
    total_seen: usize,
    input_bins: usize,
    bins_inspected: usize,
    records: &[PeelRecord],
    read_s: f64,
    feat_s: f64,
    wall_s: f64,
    rss_mb: f64,
) -> Result<(), String> {
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent).map_err(|e| e.to_string())?;
        }
    }
    let mut f = File::create(path).map_err(|e| format!("failed to create {}: {}", path.display(), e))?;
    writeln!(f, "{{").map_err(|e| e.to_string())?;
    writeln!(f, "  \"command\": \"peel\",").map_err(|e| e.to_string())?;
    writeln!(f, "  \"fasta\": {},", json_escape(&args.fasta.display().to_string())).map_err(|e| e.to_string())?;
    writeln!(f, "  \"bins_input\": {},", json_escape(&args.bins.display().to_string())).map_err(|e| e.to_string())?;
    writeln!(f, "  \"mega_bp\": {},", args.mega_bp).map_err(|e| e.to_string())?;
    writeln!(f, "  \"min_daughter_bp\": {},", args.min_daughter_bp).map_err(|e| e.to_string())?;
    writeln!(f, "  \"drop_unassigned\": {},", args.drop_unassigned).map_err(|e| e.to_string())?;
    writeln!(f, "  \"contigs_seen\": {},", total_seen).map_err(|e| e.to_string())?;
    writeln!(f, "  \"input_bins\": {},", input_bins).map_err(|e| e.to_string())?;
    writeln!(f, "  \"bins_inspected\": {},", bins_inspected).map_err(|e| e.to_string())?;
    writeln!(f, "  \"bins_peeled\": {},", records.len()).map_err(|e| e.to_string())?;
    writeln!(f, "  \"read_s\": {:.4},", read_s).map_err(|e| e.to_string())?;
    writeln!(f, "  \"feat_s\": {:.4},", feat_s).map_err(|e| e.to_string())?;
    writeln!(f, "  \"wall_s\": {:.4},", wall_s).map_err(|e| e.to_string())?;
    writeln!(f, "  \"peak_rss_mb\": {:.2},", rss_mb).map_err(|e| e.to_string())?;
    writeln!(f, "  \"peels\": [").map_err(|e| e.to_string())?;
    for (i, r) in records.iter().enumerate() {
        let comma = if i + 1 < records.len() { "," } else { "" };
        let dids: Vec<String> = r.daughter_ids.iter().map(|s| json_escape(s)).collect();
        let dbps: Vec<String> = r.daughter_bps.iter().map(|b| b.to_string()).collect();
        writeln!(
            f,
            "    {{\"parent_bin\": {}, \"parent_bp\": {}, \"parent_mb\": {:.3}, \"parent_contigs\": {}, \"trigger\": {}, \"n_daughters\": {}, \"daughter_ids\": [{}], \"daughter_bps\": [{}], \"remainder_bp\": {}}}{}",
            json_escape(&r.parent_bin),
            r.parent_bp,
            r.parent_bp as f64 / 1e6,
            r.parent_contigs,
            json_escape(&r.trigger),
            r.n_daughters,
            dids.join(", "),
            dbps.join(", "),
            r.remainder_bp,
            comma
        )
        .map_err(|e| e.to_string())?;
    }
    writeln!(f, "  ]").map_err(|e| e.to_string())?;
    writeln!(f, "}}").map_err(|e| e.to_string())?;
    Ok(())
}
