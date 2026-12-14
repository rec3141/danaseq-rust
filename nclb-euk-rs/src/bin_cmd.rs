//! Standalone eukaryotic/fungal MAG binner (`nclb-euk-rs bin`).

use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::Write;
use std::path::PathBuf;
use std::time::Instant;

use crate::cluster::{recursive_partition, EukDataset, PartitionConfig};
use crate::features::extract_bin_features;
use crate::io::{
    json_escape, peak_rss_mb, read_euk_ids, read_fasta_filtered, write_bins_fasta,
    write_contig2bin, DepthMatrix,
};

#[derive(Debug, Clone)]
pub struct BinArgs {
    pub fasta: PathBuf,
    pub depths: Option<PathBuf>,
    pub euk_ids: Option<PathBuf>,
    pub out: PathBuf,
    pub bins_dir: Option<PathBuf>,
    pub report: Option<PathBuf>,
    pub min_contig_len: usize,
    pub min_bin_bp: u64,
    pub max_bin_bp: u64,
    pub keep_small: bool,
    pub bin_prefix: String,
    pub threads: usize,
    pub seed: u64,
}

impl Default for BinArgs {
    fn default() -> Self {
        Self {
            fasta: PathBuf::new(),
            depths: None,
            euk_ids: None,
            out: PathBuf::new(),
            bins_dir: None,
            report: None,
            min_contig_len: 2500,
            min_bin_bp: 2_000_000,
            max_bin_bp: 80_000_000,
            keep_small: false,
            bin_prefix: "euk_bin".to_string(),
            threads: 2,
            seed: 42,
        }
    }
}

/// Summary metrics for one output eukaryotic bin.
#[derive(Debug, Clone)]
pub struct EukBinSummary {
    pub bin_id: String,
    pub n_contigs: usize,
    pub total_bp: u64,
    pub n50: u32,
    pub mean_gc: f64,
    pub mean_cpg_oe: f64,
    pub mean_coding_density: f64,
    pub mean_intron_proxy: f64,
    pub mean_depth: f64,
    pub oversized_flag: bool,
}

pub fn run_bin(args: &BinArgs) -> Result<(), String> {
    let t0 = Instant::now();
    let euk_allow: Option<HashSet<String>> = match &args.euk_ids {
        Some(p) => Some(read_euk_ids(p)?),
        None => None,
    };

    let (records, total_seen) =
        read_fasta_filtered(&args.fasta, args.min_contig_len, euk_allow.as_ref())?;
    let t_read = t0.elapsed().as_secs_f64();

    let kept_ids: HashSet<String> = records.iter().map(|r| r.id.clone()).collect();
    let depth_mat = match &args.depths {
        Some(p) => Some(DepthMatrix::from_file(p, Some(&kept_ids))?),
        None => None,
    };

    let features = extract_bin_features(&records, args.threads);
    let t_feat = t0.elapsed().as_secs_f64();

    let ds = EukDataset::build(features, depth_mat.as_ref());
    let all_idx: Vec<usize> = (0..ds.features.len()).collect();
    let total_input_bp = ds.total_bp(&all_idx);

    let cfg = PartitionConfig {
        min_child_bp: args.min_bin_bp.min(total_input_bp / 2).max(250_000),
        min_child_contigs: 5,
        mega_bp: 25_000_000,
        max_bin_bp: args.max_bin_bp,
        max_depth: 6,
        max_k_step: 4,
        min_silhouette: 0.22,
        min_bic_gain_per_ctg: 0.15,
        seed: args.seed,
    };

    let (clusters, split_events) = if all_idx.is_empty() {
        (Vec::new(), Vec::new())
    } else {
        recursive_partition(&ds, all_idx, &cfg, true)
    };

    let mut out_pairs: Vec<(String, String)> = Vec::new();
    let mut c2b_map: HashMap<String, String> = HashMap::new();
    let mut summaries: Vec<EukBinSummary> = Vec::new();
    let mut small_clusters = 0usize;
    let mut small_bp = 0u64;
    let mut bin_counter = 0usize;

    for cl in &clusters {
        let bp = ds.total_bp(cl);
        if bp < args.min_bin_bp && !args.keep_small {
            small_clusters += 1;
            small_bp += bp;
            continue;
        }
        bin_counter += 1;
        let bid = format!("{}_{:03}", args.bin_prefix, bin_counter);
        let mut ctg_ids: Vec<String> = cl.iter().map(|&i| ds.features[i].id.clone()).collect();
        ctg_ids.sort();
        for cid in ctg_ids {
            out_pairs.push((cid.clone(), bid.clone()));
            c2b_map.insert(cid, bid.clone());
        }
        summaries.push(summarize_cluster(&ds, cl, &bid, args.max_bin_bp));
    }

    write_contig2bin(&args.out, &out_pairs)?;

    if let Some(ref bdir) = args.bins_dir {
        write_bins_fasta(bdir, &records, &c2b_map)?;
    }

    let elapsed = t0.elapsed().as_secs_f64();
    let rss = peak_rss_mb();

    if let Some(ref rpath) = args.report {
        write_bin_report(
            rpath,
            args,
            total_seen,
            records.len(),
            total_input_bp,
            &summaries,
            small_clusters,
            small_bp,
            split_events.len(),
            t_read,
            t_feat - t_read,
            elapsed,
            rss,
        )?;
    }

    eprintln!(
        "[nclb-euk-rs bin] contigs={}/{} ({:.2} Mb) -> {} bins ({:.2} Mb binned, {} small clusters {:.2} Mb omitted) | splits={} | wall={:.3}s | peak_rss={:.1} MB",
        records.len(),
        total_seen,
        total_input_bp as f64 / 1e6,
        summaries.len(),
        summaries.iter().map(|s| s.total_bp).sum::<u64>() as f64 / 1e6,
        small_clusters,
        small_bp as f64 / 1e6,
        split_events.len(),
        elapsed,
        rss,
    );

    Ok(())
}

pub fn summarize_cluster(
    ds: &EukDataset,
    cl: &[usize],
    bid: &str,
    max_bin_bp: u64,
) -> EukBinSummary {
    let mut lens: Vec<u32> = cl.iter().map(|&i| ds.features[i].len).collect();
    lens.sort_unstable_by(|a, b| b.cmp(a));
    let total_bp: u64 = lens.iter().map(|&l| l as u64).sum();
    let half = (total_bp + 1) / 2;
    let mut acc = 0u64;
    let mut n50 = 0u32;
    for &l in &lens {
        acc += l as u64;
        if acc >= half {
            n50 = l;
            break;
        }
    }

    let w_sum = total_bp.max(1) as f64;
    let mut gc = 0.0;
    let mut cpg = 0.0;
    let mut cd = 0.0;
    let mut intr = 0.0;
    let mut dep = 0.0;
    for &i in cl {
        let f = &ds.features[i];
        let w = f.len as f64;
        gc += w * f.gc as f64;
        cpg += w * f.cpg_oe as f64;
        cd += w * f.coding_density as f64;
        intr += w * f.intron_proxy as f64;
        dep += w * ds.total_depth[i] as f64;
    }

    EukBinSummary {
        bin_id: bid.to_string(),
        n_contigs: cl.len(),
        total_bp,
        n50,
        mean_gc: gc / w_sum,
        mean_cpg_oe: cpg / w_sum,
        mean_coding_density: cd / w_sum,
        mean_intron_proxy: intr / w_sum,
        mean_depth: dep / w_sum,
        oversized_flag: total_bp > max_bin_bp,
    }
}

#[allow(clippy::too_many_arguments)]
fn write_bin_report(
    path: &PathBuf,
    args: &BinArgs,
    total_seen: usize,
    contigs_loaded: usize,
    total_input_bp: u64,
    summaries: &[EukBinSummary],
    small_clusters: usize,
    small_bp: u64,
    n_splits: usize,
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
    writeln!(f, "  \"command\": \"bin\",").map_err(|e| e.to_string())?;
    writeln!(f, "  \"fasta\": {},", json_escape(&args.fasta.display().to_string())).map_err(|e| e.to_string())?;
    writeln!(f, "  \"min_contig_len\": {},", args.min_contig_len).map_err(|e| e.to_string())?;
    writeln!(f, "  \"min_bin_bp\": {},", args.min_bin_bp).map_err(|e| e.to_string())?;
    writeln!(f, "  \"max_bin_bp\": {},", args.max_bin_bp).map_err(|e| e.to_string())?;
    writeln!(f, "  \"contigs_seen\": {},", total_seen).map_err(|e| e.to_string())?;
    writeln!(f, "  \"contigs_binned_input\": {},", contigs_loaded).map_err(|e| e.to_string())?;
    writeln!(f, "  \"input_bp\": {},", total_input_bp).map_err(|e| e.to_string())?;
    writeln!(f, "  \"n_bins\": {},", summaries.len()).map_err(|e| e.to_string())?;
    writeln!(f, "  \"n_splits\": {},", n_splits).map_err(|e| e.to_string())?;
    writeln!(f, "  \"small_clusters_omitted\": {},", small_clusters).map_err(|e| e.to_string())?;
    writeln!(f, "  \"small_bp_omitted\": {},", small_bp).map_err(|e| e.to_string())?;
    writeln!(f, "  \"read_s\": {:.4},", read_s).map_err(|e| e.to_string())?;
    writeln!(f, "  \"feat_s\": {:.4},", feat_s).map_err(|e| e.to_string())?;
    writeln!(f, "  \"wall_s\": {:.4},", wall_s).map_err(|e| e.to_string())?;
    writeln!(f, "  \"peak_rss_mb\": {:.2},", rss_mb).map_err(|e| e.to_string())?;
    writeln!(f, "  \"bins\": [").map_err(|e| e.to_string())?;
    for (i, s) in summaries.iter().enumerate() {
        let comma = if i + 1 < summaries.len() { "," } else { "" };
        writeln!(
            f,
            "    {{\"bin_id\": {}, \"n_contigs\": {}, \"total_bp\": {}, \"size_mb\": {:.3}, \"n50\": {}, \"gc\": {:.4}, \"cpg_oe\": {:.4}, \"coding_density\": {:.4}, \"intron_proxy\": {:.4}, \"mean_depth\": {:.3}, \"oversized\": {}}}{}",
            json_escape(&s.bin_id),
            s.n_contigs,
            s.total_bp,
            s.total_bp as f64 / 1e6,
            s.n50,
            s.mean_gc,
            s.mean_cpg_oe,
            s.mean_coding_density,
            s.mean_intron_proxy,
            s.mean_depth,
            s.oversized_flag,
            comma
        )
        .map_err(|e| e.to_string())?;
    }
    writeln!(f, "  ]").map_err(|e| e.to_string())?;
    writeln!(f, "}}").map_err(|e| e.to_string())?;
    Ok(())
}
