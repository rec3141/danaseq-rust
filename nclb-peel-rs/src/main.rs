mod features;
mod io;
mod json;
mod linalg;
mod markers;
mod peel;
mod rescue;
mod stealth;
mod workspace;

use std::collections::{HashMap, HashSet};
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

use io::{
    load_binning_tsv, load_contig_markers, load_fasta_and_depths, load_features_file,
    load_marker_sets, load_taxonomy, write_binning_tsv, write_bins_fasta_dir,
};
use json::json_str;
use peel::{peel_contaminated_bins, PeelSummary};
use rescue::{
    clean_host_and_euk, rescue_high_depth_mq, rescue_mega_contigs, DepthRescueSummary,
    HostCleanSummary, MegaRescueRecord,
};
use stealth::{purify_stealth_tail, StealthSummary};
use workspace::Workspace;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum RunMode {
    Peel,
    Full,
}

impl RunMode {
    fn as_str(&self) -> &'static str {
        match self {
            Self::Peel => "peel",
            Self::Full => "full",
        }
    }
}

struct CliArgs {
    fasta: Option<PathBuf>,
    depths: Option<PathBuf>,
    features: Option<PathBuf>,
    markers: PathBuf,
    marker_sets: Option<PathBuf>,
    taxonomy: Option<PathBuf>,
    bins: PathBuf,
    output: PathBuf,
    bins_dir: Option<PathBuf>,
    report: Option<PathBuf>,
    mode: RunMode,
    threads: usize,
    seed: u64,
    min_len: u32,
    min_bin_bp: u64,
    min_contam: f64,
    max_rounds: usize,
    tblout_evalue: f64,
    enable_unseeded: bool,
    enable_stealth: bool,
}

fn print_usage() {
    eprintln!(
        "nclb-peel-rs — Pure-Rust NCLB v4.6 deterministic chimera peeling, stealth-tail purification, and orphan contig rescue

USAGE:
  nclb-peel-rs (--fasta <contigs.fa> [--depths <depths.txt>] | --features <features.bin|tsv>)
               --markers <markers.json|tblout> --bins <input_bins.tsv> -o <output_bins.tsv>
               [OPTIONS]

OPTIONS:
  --fasta <FILE>         Assembly contigs FASTA
  --depths <FILE>        JGI/MetaBAT2 depths.txt or plain contig-by-sample TSV
  --features <FILE>      Precomputed NCLBF1 binary or TSV feature table (alternative to --fasta/--depths)
  --markers <FILE>       Per-contig CheckM1 markers (NCLB markers.json, HMMER --tblout, or TSV)
  --marker-sets <FILE>   CheckM1 collocated marker sets JSON (defaults to embedded Bacteria+Archaea sets)
  --taxonomy <FILE>      Optional contig taxonomy TSV (9-col NCLB or 2-col ';'-delimited)
  --bins <FILE>          Input contig-to-bin TSV / CAMI .binning
  -o, --output <FILE>    Output refined contig-to-bin TSV (preserves all remaining bins)
  --bins-dir <DIR>       Optional directory for per-bin FASTAs >= --min-bin-bp only (requires --fasta)
  --report <FILE>        Optional JSON report output path
  --mode <peel|full>     peel = chimera peeling + stealth-tail; full = + host/euk clean, mega-rescue, MQ rescue [default: full]
  --threads <N>          Worker threads [default: 4]
  --seed <N>             RNG seed for KMeans++ fallback [default: 42]
  --min-len <BP>         Minimum contig length indexed [default: 1000]
  --min-bin-bp <BP>      Minimum daughter size and --bins-dir FASTA cutoff in bp [default: 200000]
  --min-contam <PCT>     Minimum contamination (%) to trigger peeling [default: 15.0]
  --max-rounds <N>       Maximum recursive peeling rounds [default: 6]
  --tblout-evalue <F>    Max E-value when parsing HMMER --tblout [default: 1e-5]
  --no-unseeded          Disable KMeans++ fallback (anchor Voronoi EM + mega only)
  --no-stealth           Disable stealth-tail outlier purification
  -h, --help             Print this help message

PEELING THRESHOLDS & OUTPUT SEMANTICS:
  - Peeling targets parent bins with total_bp >= max(--min-bin-bp, 400000) and contamination >= --min-contam.
  - Accepted daughters require total_bp >= --min-bin-bp, CheckM1 completeness >= 50.0%, contamination <= 5.0%,
    mean TNF cosine >= 0.93, and (when multi-sample) mean coverage correlation >= 0.80.
  - `-o/--output` writes all remaining active bins; `--bins-dir` writes only bins >= --min-bin-bp.
  - Pass-through contigs (< --min-len or unindexed) follow merged bins and are dropped if their bin is split or removed."
    );
}

fn parse_args() -> Result<CliArgs, String> {
    let args: Vec<String> = std::env::args().collect();
    if args.len() <= 1 {
        print_usage();
        std::process::exit(1);
    }

    let mut fasta = None;
    let mut depths = None;
    let mut features = None;
    let mut markers = None;
    let mut marker_sets = None;
    let mut taxonomy = None;
    let mut bins = None;
    let mut output = None;
    let mut bins_dir = None;
    let mut report = None;
    let mut mode = RunMode::Full;
    let mut threads = 4usize;
    let mut seed = 42u64;
    let mut min_len = 1000u32;
    let mut min_bin_bp = 200_000u64;
    let mut min_contam = 15.0f64;
    let mut max_rounds = 6usize;
    let mut tblout_evalue = 1e-5f64;
    let mut enable_unseeded = true;
    let mut enable_stealth = true;

    let mut i = 1;
    while i < args.len() {
        let flag = args[i].as_str();
        let next_val = |i: &mut usize, name: &str| -> Result<String, String> {
            *i += 1;
            if *i >= args.len() {
                return Err(format!("Missing value for {}", name));
            }
            Ok(args[*i].clone())
        };
        match flag {
            "-h" | "--help" => {
                print_usage();
                std::process::exit(0);
            }
            "--fasta" => fasta = Some(PathBuf::from(next_val(&mut i, "--fasta")?)),
            "--depths" => depths = Some(PathBuf::from(next_val(&mut i, "--depths")?)),
            "--features" => features = Some(PathBuf::from(next_val(&mut i, "--features")?)),
            "--markers" => markers = Some(PathBuf::from(next_val(&mut i, "--markers")?)),
            "--marker-sets" => marker_sets = Some(PathBuf::from(next_val(&mut i, "--marker-sets")?)),
            "--taxonomy" => taxonomy = Some(PathBuf::from(next_val(&mut i, "--taxonomy")?)),
            "--bins" => bins = Some(PathBuf::from(next_val(&mut i, "--bins")?)),
            "-o" | "--output" => output = Some(PathBuf::from(next_val(&mut i, "-o")?)),
            "--bins-dir" => bins_dir = Some(PathBuf::from(next_val(&mut i, "--bins-dir")?)),
            "--report" => report = Some(PathBuf::from(next_val(&mut i, "--report")?)),
            "--mode" => {
                let v = next_val(&mut i, "--mode")?;
                mode = match v.as_str() {
                    "peel" => RunMode::Peel,
                    "full" => RunMode::Full,
                    _ => return Err(format!("Invalid --mode '{}': expected peel or full", v)),
                };
            }
            "--threads" => {
                threads = next_val(&mut i, "--threads")?
                    .parse()
                    .map_err(|_| "Invalid --threads integer".to_string())?;
            }
            "--seed" => {
                seed = next_val(&mut i, "--seed")?
                    .parse()
                    .map_err(|_| "Invalid --seed integer".to_string())?;
            }
            "--min-len" => {
                min_len = next_val(&mut i, "--min-len")?
                    .parse()
                    .map_err(|_| "Invalid --min-len integer".to_string())?;
            }
            "--min-bin-bp" => {
                min_bin_bp = next_val(&mut i, "--min-bin-bp")?
                    .parse()
                    .map_err(|_| "Invalid --min-bin-bp integer".to_string())?;
            }
            "--min-contam" => {
                min_contam = next_val(&mut i, "--min-contam")?
                    .parse()
                    .map_err(|_| "Invalid --min-contam float".to_string())?;
            }
            "--max-rounds" => {
                max_rounds = next_val(&mut i, "--max-rounds")?
                    .parse()
                    .map_err(|_| "Invalid --max-rounds integer".to_string())?;
            }
            "--tblout-evalue" => {
                tblout_evalue = next_val(&mut i, "--tblout-evalue")?
                    .parse()
                    .map_err(|_| "Invalid --tblout-evalue float".to_string())?;
            }
            "--no-unseeded" => enable_unseeded = false,
            "--no-stealth" => enable_stealth = false,
            other => return Err(format!("Unknown argument: {}", other)),
        }
        i += 1;
    }

    if fasta.is_none() && features.is_none() {
        return Err("Either --fasta or --features is required".to_string());
    }
    let markers = markers.ok_or_else(|| "--markers is required".to_string())?;
    let bins = bins.ok_or_else(|| "--bins is required".to_string())?;
    let output = output.ok_or_else(|| "-o / --output is required".to_string())?;

    Ok(CliArgs {
        fasta,
        depths,
        features,
        markers,
        marker_sets,
        taxonomy,
        bins,
        output,
        bins_dir,
        report,
        mode,
        threads: threads.max(1),
        seed,
        min_len,
        min_bin_bp,
        min_contam,
        max_rounds,
        tblout_evalue,
        enable_unseeded,
        enable_stealth,
    })
}

fn format_report_json(
    args: &CliArgs,
    n_contigs: usize,
    n_samples: usize,
    n_bins_before: usize,
    n_bins_after: usize,
    host: &HostCleanSummary,
    mega: &[MegaRescueRecord],
    peel: &PeelSummary,
    stealth: &StealthSummary,
    depth_rescue: &DepthRescueSummary,
    load_s: f64,
    polish_s: f64,
    total_s: f64,
) -> String {
    let mut s = String::with_capacity(4096);
    s.push_str("{\n");
    s.push_str(&format!("  \"mode\": {},\n", json_str(args.mode.as_str())));
    s.push_str(&format!("  \"threads\": {},\n", args.threads));
    s.push_str(&format!("  \"seed\": {},\n", args.seed));
    s.push_str(&format!("  \"n_contigs\": {},\n", n_contigs));
    s.push_str(&format!("  \"n_samples\": {},\n", n_samples));
    s.push_str(&format!("  \"n_bins_before\": {},\n", n_bins_before));
    s.push_str(&format!("  \"n_bins_after\": {},\n", n_bins_after));
    s.push_str(&format!(
        "  \"timing_s\": {{ \"load\": {:.4}, \"polish\": {:.4}, \"total\": {:.4} }},\n",
        load_s, polish_s, total_s
    ));
    s.push_str(&format!(
        "  \"host_euk_clean\": {{ \"host_bins_dropped\": {}, \"bins_cleaned\": {}, \"contigs_removed\": {}, \"bp_removed\": {} }},\n",
        host.host_bins_dropped, host.bins_cleaned, host.contigs_removed, host.bp_removed
    ));
    s.push_str(&format!("  \"mega_contig_rescue\": {{ \"n_rescued\": {}, \"bins\": [", mega.len()));
    for (i, r) in mega.iter().enumerate() {
        if i > 0 {
            s.push_str(", ");
        }
        s.push_str(&format!(
            "{{\"bin_id\": {}, \"contig\": {}, \"bp\": {}, \"obs_compl\": {:.2}, \"obs_contam\": {:.2}}}",
            json_str(&r.bin_id),
            json_str(&r.contig),
            r.bp,
            r.obs_compl,
            r.obs_contam
        ));
    }
    s.push_str("] },\n");

    s.push_str("  \"chimera_peel\": {\n");
    s.push_str(&format!("    \"rounds_run\": {},\n", peel.rounds_run));
    s.push_str(&format!("    \"n_splits\": {},\n", peel.n_splits));
    s.push_str(&format!("    \"n_anchor_splits\": {},\n", peel.n_anchor_splits));
    s.push_str(&format!("    \"n_unseeded_splits\": {},\n", peel.n_unseeded_splits));
    s.push_str(&format!("    \"n_mega_splits\": {},\n", peel.n_mega_splits));
    s.push_str("    \"peeled_bin_ids\": [");
    for (i, b) in peel.peeled_bin_ids.iter().enumerate() {
        if i > 0 {
            s.push_str(", ");
        }
        s.push_str(&json_str(b));
    }
    s.push_str("],\n");
    s.push_str("    \"splits\": [");
    for (i, sp) in peel.splits.iter().enumerate() {
        if i > 0 {
            s.push_str(", ");
        }
        s.push_str(&format!(
            "{{\"round\": {}, \"parent_bin\": {}, \"source\": {}, \"mode\": {}, \"tag\": {}, \"peeled_bins\": [",
            sp.round,
            json_str(&sp.parent_bin),
            json_str(&sp.source),
            json_str(&sp.mode),
            json_str(&sp.tag)
        ));
        for (j, pb) in sp.peeled_bins.iter().enumerate() {
            if j > 0 {
                s.push_str(", ");
            }
            s.push_str(&json_str(pb));
        }
        s.push_str("]}");
    }
    s.push_str("]\n  },\n");

    s.push_str("  \"stealth_tail\": {\n");
    s.push_str(&format!("    \"bins_cleaned\": {},\n", stealth.bins_cleaned));
    s.push_str(&format!(
        "    \"total_contigs_removed\": {},\n",
        stealth.total_contigs_removed
    ));
    s.push_str(&format!("    \"total_bp_removed\": {},\n", stealth.total_bp_removed));
    s.push_str("    \"ops\": [");
    for (i, op) in stealth.ops.iter().enumerate() {
        if i > 0 {
            s.push_str(", ");
        }
        s.push_str(&format!(
            "{{\"bin_id\": {}, \"n_removed\": {}, \"bp_removed\": {}, \"compl_before\": {:.2}, \"contam_before\": {:.2}, \"compl_after\": {:.2}, \"contam_after\": {:.2}, \"tail_frac\": {:.4}, \"trigger\": {}, \"contigs_removed\": [",
            json_str(&op.bin_id),
            op.n_removed,
            op.bp_removed,
            op.compl_before,
            op.contam_before,
            op.compl_after,
            op.contam_after,
            op.tail_frac,
            json_str(op.trigger)
        ));
        for (j, c) in op.contigs_removed.iter().enumerate() {
            if j > 0 {
                s.push_str(", ");
            }
            s.push_str(&json_str(c));
        }
        s.push_str("]}");
    }
    s.push_str("]\n  },\n");

    let d_hq50_str = match depth_rescue.d_hq50 {
        Some(v) => format!("{:.3}", v),
        None => "null".to_string(),
    };
    s.push_str(&format!(
        "  \"depth_mq_rescue\": {{ \"d_hq50\": {}, \"n_flagged\": {}, \"n_flagged_clean\": {}, \"merges\": {}, \"recruits\": {}, \"recruited_contigs\": {}, \"bp_recruited\": {}, \"moves\": {}, \"moved_contigs\": {}, \"bp_moved\": {} }}\n",
        d_hq50_str,
        depth_rescue.n_flagged,
        depth_rescue.n_flagged_clean,
        depth_rescue.n_merges,
        depth_rescue.n_recruits,
        depth_rescue.n_recruited_contigs,
        depth_rescue.bp_recruited,
        depth_rescue.n_moves,
        depth_rescue.n_moved_contigs,
        depth_rescue.bp_moved
    ));
    s.push_str("}\n");
    s
}

fn run() -> Result<(), String> {
    let args = parse_args()?;
    let t_start = Instant::now();

    let loaded = if let Some(ref feat_path) = args.features {
        load_features_file(feat_path, args.min_len)?
    } else {
        load_fasta_and_depths(
            args.fasta.as_ref().unwrap(),
            args.depths.as_deref(),
            args.min_len,
            args.threads,
        )?
    };
    let n_contigs = loaded.names.len();
    let n_samples = loaded.n_samples;

    let marker_model = load_marker_sets(args.marker_sets.as_deref(), &args.markers)?;
    let contig_markers = load_contig_markers(
        &args.markers,
        &loaded.name_to_id,
        n_contigs,
        &marker_model,
        args.tblout_evalue,
    )?;
    let taxonomy = if let Some(ref tax_path) = args.taxonomy {
        load_taxonomy(tax_path, &loaded.name_to_id, n_contigs)?
    } else {
        vec![None; n_contigs]
    };
    let initial_bins = load_binning_tsv(&args.bins)?;
    let mut ws = Workspace::new(
        loaded,
        contig_markers,
        marker_model,
        taxonomy,
        initial_bins,
        args.threads,
    );
    let n_bins_before = ws.bin_to_contigs.len();
    let load_s = t_start.elapsed().as_secs_f64();

    let t_polish = Instant::now();
    let mut host_summary = HostCleanSummary::default();
    let mut mega_rescued: Vec<MegaRescueRecord> = Vec::new();
    let mut depth_summary = DepthRescueSummary::default();

    if args.mode == RunMode::Full {
        host_summary = clean_host_and_euk(&mut ws);
        mega_rescued = rescue_mega_contigs(&mut ws, 400_000, 45.0, 8.0);
    }

    let peel_summary = peel_contaminated_bins(
        &mut ws,
        args.min_bin_bp,
        args.min_contam,
        args.max_rounds,
        args.enable_unseeded,
        args.threads,
        args.seed,
    );

    let stealth_summary = if args.enable_stealth {
        purify_stealth_tail(&mut ws, args.min_bin_bp)
    } else {
        StealthSummary::default()
    };

    if args.mode == RunMode::Full {
        depth_summary = rescue_high_depth_mq(&mut ws, args.min_bin_bp, true);
    }
    let polish_s = t_polish.elapsed().as_secs_f64();

    let n_bins_after = ws.bin_to_contigs.len();
    let out_rows = ws.export_rows();
    write_binning_tsv(&args.output, &out_rows)?;

    if let Some(ref bins_dir) = args.bins_dir {
        if let Some(ref fasta_path) = args.fasta {
            let allowed: HashSet<String> = ws
                .bin_to_contigs
                .iter()
                .filter(|(_, members)| {
                    let bp: u64 = members.iter().map(|&c| ws.lengths[c as usize] as u64).sum();
                    bp >= args.min_bin_bp
                })
                .map(|(bid, _)| bid.clone())
                .collect();
            let c2b_map: HashMap<String, String> = out_rows.into_iter().collect();
            let n_written = write_bins_fasta_dir(fasta_path, bins_dir, &c2b_map, &allowed)?;
            eprintln!(
                "[nclb-peel-rs] Wrote {} bin FASTAs (>= {} bp) to {}",
                n_written,
                args.min_bin_bp,
                bins_dir.display()
            );
        } else {
            return Err("--bins-dir requires --fasta".to_string());
        }
    }

    let total_s = t_start.elapsed().as_secs_f64();

    if let Some(ref rep_path) = args.report {
        if let Some(parent) = rep_path.parent() {
            if !parent.as_os_str().is_empty() {
                fs::create_dir_all(parent)
                    .map_err(|e| format!("Failed to create report dir: {}", e))?;
            }
        }
        let report_json = format_report_json(
            &args,
            n_contigs,
            n_samples,
            n_bins_before,
            n_bins_after,
            &host_summary,
            &mega_rescued,
            &peel_summary,
            &stealth_summary,
            &depth_summary,
            load_s,
            polish_s,
            total_s,
        );
        fs::write(rep_path, report_json)
            .map_err(|e| format!("Failed to write report {}: {}", rep_path.display(), e))?;
    }

    eprintln!(
        "[nclb-peel-rs] mode={} contigs={} samples={} bins={}->{} | peel: {} splits (anc={} uns={} mega={}) rounds={} | stealth: {} bins ({} ctgs, {} bp) | rescue: mega={} merges={} recruits={} moves={} | load={:.2}s polish={:.2}s total={:.2}s",
        args.mode.as_str(),
        n_contigs,
        n_samples,
        n_bins_before,
        n_bins_after,
        peel_summary.n_splits,
        peel_summary.n_anchor_splits,
        peel_summary.n_unseeded_splits,
        peel_summary.n_mega_splits,
        peel_summary.rounds_run,
        stealth_summary.bins_cleaned,
        stealth_summary.total_contigs_removed,
        stealth_summary.total_bp_removed,
        mega_rescued.len(),
        depth_summary.n_merges,
        depth_summary.n_recruits,
        depth_summary.n_moves,
        load_s,
        polish_s,
        total_s
    );

    Ok(())
}

fn main() {
    if let Err(e) = run() {
        eprintln!("Error: {}", e);
        std::process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::features::TNF_DIM;
    use crate::io::LoadedFeatures;
    use crate::json::parse_marker_sets_json;
    use crate::markers::{ContigMarkers, MarkerModel, MarkerScratch};

    fn make_marker_model_10() -> MarkerModel {
        let mut sets = std::collections::BTreeMap::new();
        sets.insert(
            "Bacteria".to_string(),
            (0..10).map(|i| vec![format!("B{:02}", i)]).collect(),
        );
        MarkerModel::from_marker_sets(&sets)
    }

    fn make_tnf_pattern(seed: u64, boost_start: usize, boost_end: usize) -> [f32; TNF_DIM] {
        let mut rng = linalg::Rng::from_seed(seed);
        let mut v = [0.0f32; TNF_DIM];
        let mut s = 0.0f32;
        for j in 0..TNF_DIM {
            let mut x = 0.5f32 + (rng.next_f64() as f32);
            if j >= boost_start && j < boost_end {
                x *= 3.5;
            }
            v[j] = x;
            s += x;
        }
        for x in &mut v {
            *x /= s;
        }
        v
    }

    #[test]
    fn test_peel_3strain_megachimera_and_homogeneous_guard() {
        let model = make_marker_model_10();
        let tnf_a = make_tnf_pattern(101, 0, 45);
        let tnf_b = make_tnf_pattern(102, 45, 90);
        let tnf_c = make_tnf_pattern(103, 90, 136);
        let tnf_clean = make_tnf_pattern(104, 20, 80);

        let profiles = [
            (tnf_a, 0.40f32, [40.0f32, 35.0, 1.0, 1.0, 1.0, 1.0]),
            (tnf_b, 0.52f32, [1.0f32, 1.0, 45.0, 38.0, 1.0, 1.0]),
            (tnf_c, 0.63f32, [1.0f32, 1.0, 1.0, 1.0, 50.0, 42.0]),
        ];

        let mut names = Vec::new();
        let mut name_to_id = HashMap::new();
        let mut lengths = Vec::new();
        let mut gc = Vec::new();
        let mut tnf = Vec::new();
        let mut depths = Vec::new();
        let mut per_contig_m: Vec<Vec<u16>> = Vec::new();
        let mut init_bins = Vec::new();

        let mut add_ctg = |nm: String,
                           len: u32,
                           g: f32,
                           tv: &[f32; TNF_DIM],
                           dp: &[f32; 6],
                           mk: u16,
                           bid: &str| {
            let id = names.len() as u32;
            name_to_id.insert(nm.clone(), id);
            names.push(nm.clone());
            lengths.push(len);
            gc.push(g);
            tnf.extend_from_slice(tv);
            depths.extend_from_slice(dp);
            per_contig_m.push(vec![mk]);
            init_bins.push((nm, bid.to_string()));
        };

        // 3-strain megachimera (30 contigs, 100% C, 200% X).
        for (si, (tv, g0, dp)) in profiles.iter().enumerate() {
            for ci in 0..10 {
                add_ctg(
                    format!("chi_s{}_c{}", si, ci),
                    250_000,
                    *g0,
                    tv,
                    dp,
                    ci as u16,
                    "megachimera",
                );
            }
        }
        // Clean HQ bin (must remain untouched).
        for ci in 0..10 {
            add_ctg(
                format!("clean_c{}", ci),
                220_000,
                0.47,
                &tnf_clean,
                &[10.0, 15.0, 20.0, 12.0, 8.0, 14.0],
                ci as u16,
                "bin_clean",
            );
        }
        // Homogeneous cloud with duplicated markers but zero physical divergence (must NOT split).
        for ci in 0..20 {
            add_ctg(
                format!("hom_c{}", ci),
                200_000,
                0.45,
                &tnf_clean,
                &[18.0, 16.0, 17.0, 15.0, 19.0, 14.0],
                (ci % 10) as u16,
                "bin_homogeneous",
            );
        }

        let n = names.len();
        let cm = ContigMarkers::from_per_contig(n, per_contig_m);
        let loaded = LoadedFeatures {
            names,
            name_to_id,
            lengths,
            gc,
            tnf,
            depths,
            n_samples: 6,
        };
        let mut ws = Workspace::new(loaded, cm, model, vec![None; n], init_bins, 2);

        let res = peel_contaminated_bins(&mut ws, 200_000, 15.0, 6, true, 2, 42);
        assert!(res.n_splits >= 1);

        let mut scratch = MarkerScratch::new(ws.marker_model.num_markers);
        let daughters: Vec<String> = ws
            .bin_to_contigs
            .keys()
            .filter(|b| b.starts_with("megachimera__s"))
            .cloned()
            .collect();
        assert_eq!(daughters.len(), 3);
        let total_preserved: usize = daughters.iter().map(|b| ws.bin_to_contigs[b].len()).sum();
        assert_eq!(total_preserved, 30);
        for d in &daughters {
            let m = ws.bin_metrics(d, &mut scratch);
            assert!((m.completeness - 100.0).abs() < 1e-6);
            assert!(m.contamination < 1e-6);
        }

        assert!(ws.bin_to_contigs.contains_key("bin_clean"));
        assert_eq!(ws.bin_to_contigs["bin_clean"].len(), 10);
        assert!(ws.bin_to_contigs.contains_key("bin_homogeneous"));
        assert_eq!(ws.bin_to_contigs["bin_homogeneous"].len(), 20);
    }

    #[test]
    fn test_stealth_tail_removes_foreign_outlier_contig() {
        let model = make_marker_model_10();
        let tnf_host = make_tnf_pattern(201, 0, 68);
        let tnf_foreign = make_tnf_pattern(202, 68, 136);

        let mut names = Vec::new();
        let mut name_to_id = HashMap::new();
        let mut lengths = Vec::new();
        let mut gc = Vec::new();
        let mut tnf = Vec::new();
        let mut depths = Vec::new();
        let mut per_contig_m: Vec<Vec<u16>> = Vec::new();
        let mut init_bins = Vec::new();

        for i in 0..10 {
            let nm = format!("host_{}", i);
            name_to_id.insert(nm.clone(), i as u32);
            names.push(nm.clone());
            lengths.push(130_000);
            gc.push(0.517);
            tnf.extend_from_slice(&tnf_host);
            depths.push(15.3);
            per_contig_m.push(vec![i as u16]);
            init_bins.push((nm, "binette_001".to_string()));
        }
        // Single 33 kb foreign stealth contig with divergent TNF, GC, and depth + duplicated marker B00.
        let fnm = "NODE_6_foreign".to_string();
        name_to_id.insert(fnm.clone(), 10);
        names.push(fnm.clone());
        lengths.push(33_028);
        gc.push(0.38);
        tnf.extend_from_slice(&tnf_foreign);
        depths.push(50.0);
        per_contig_m.push(vec![0u16]);
        init_bins.push((fnm, "binette_001".to_string()));

        let n = names.len();
        let cm = ContigMarkers::from_per_contig(n, per_contig_m);
        let loaded = LoadedFeatures {
            names,
            name_to_id,
            lengths,
            gc,
            tnf,
            depths,
            n_samples: 1,
        };
        let mut ws = Workspace::new(loaded, cm, model, vec![None; n], init_bins, 1);

        let st = purify_stealth_tail(&mut ws, 200_000);
        assert_eq!(st.bins_cleaned, 1);
        assert_eq!(st.total_contigs_removed, 1);
        assert_eq!(st.ops[0].contigs_removed, vec!["NODE_6_foreign"]);
        let mut scratch = MarkerScratch::new(ws.marker_model.num_markers);
        let m = ws.bin_metrics("binette_001", &mut scratch);
        assert!((m.completeness - 100.0).abs() < 1e-6);
        assert!(m.contamination < 1e-6);
    }

    #[test]
    fn test_orphan_contig_recruitment_single_and_multisample() {
        let model = make_marker_model_10();
        let tnf_a = make_tnf_pattern(301, 0, 68);
        let tnf_b = make_tnf_pattern(302, 68, 136);
        let prof_a = [30.0f32, 20.0, 0.0, 15.0, 40.0, 5.0, 0.0, 25.0];
        let prof_b = [0.0f32, 2.0, 50.0, 1.0, 0.0, 35.0, 40.0, 0.0];

        let mut names = Vec::new();
        let mut name_to_id = HashMap::new();
        let mut lengths = Vec::new();
        let mut gc = Vec::new();
        let mut tnf = Vec::new();
        let mut depths = Vec::new();
        let mut per_contig_m: Vec<Vec<u16>> = Vec::new();
        let mut init_bins = Vec::new();

        for i in 0..8 {
            let nm = format!("a_{}", i);
            let id = names.len() as u32;
            name_to_id.insert(nm.clone(), id);
            names.push(nm.clone());
            lengths.push(300_000);
            gc.push(0.42);
            tnf.extend_from_slice(&tnf_a);
            depths.extend_from_slice(&prof_a);
            per_contig_m.push(vec![i as u16]);
            init_bins.push((nm, "bin_a".to_string()));
        }
        for i in 0..6 {
            let nm = format!("b_{}", i);
            let id = names.len() as u32;
            name_to_id.insert(nm.clone(), id);
            names.push(nm.clone());
            lengths.push(300_000);
            gc.push(0.52);
            tnf.extend_from_slice(&tnf_b);
            depths.extend_from_slice(&prof_b);
            per_contig_m.push(vec![i as u16]);
            init_bins.push((nm, "bin_b".to_string()));
        }
        // Unbinned ribosomal-operon marker island matching bin_a's multi-sample depth profile.
        let mut shifted = [0.0f32; TNF_DIM];
        let mut s = 0.0f32;
        for j in 0..TNF_DIM {
            shifted[j] = 0.65 * tnf_a[j] + 0.35 * tnf_b[j];
            s += shifted[j];
        }
        for x in &mut shifted {
            *x /= s;
        }
        let r_id = names.len() as u32;
        name_to_id.insert("ribo_island".to_string(), r_id);
        names.push("ribo_island".to_string());
        lengths.push(25_000);
        gc.push(0.48);
        tnf.extend_from_slice(&shifted);
        depths.extend_from_slice(&prof_a);
        per_contig_m.push(vec![8, 9]);

        // Unbinned marker-free shifted contig must NOT be rescued by H13.
        let nf_id = names.len() as u32;
        name_to_id.insert("shifted_nomk".to_string(), nf_id);
        names.push("shifted_nomk".to_string());
        lengths.push(25_000);
        gc.push(0.48);
        tnf.extend_from_slice(&shifted);
        depths.extend_from_slice(&prof_a);
        per_contig_m.push(vec![]);

        let n = names.len();
        let cm = ContigMarkers::from_per_contig(n, per_contig_m);
        let loaded = LoadedFeatures {
            names,
            name_to_id,
            lengths,
            gc,
            tnf,
            depths,
            n_samples: 8,
        };
        let mut ws = Workspace::new(loaded, cm, model, vec![None; n], init_bins, 1);

        let res = rescue_high_depth_mq(&mut ws, 200_000, true);
        assert_eq!(res.n_recruits, 1);
        assert_eq!(ws.contig_to_bin[r_id as usize].as_deref(), Some("bin_a"));
        assert!(ws.contig_to_bin[nf_id as usize].is_none());
        let mut scratch = MarkerScratch::new(ws.marker_model.num_markers);
        let m = ws.bin_metrics("bin_a", &mut scratch);
        assert!((m.completeness - 100.0).abs() < 1e-6);
        assert!(m.contamination < 1e-6);
    }

    #[test]
    fn test_default_marker_sets_parse_ok() {
        let sets = parse_marker_sets_json(markers::DEFAULT_MARKER_SETS_JSON.as_bytes()).unwrap();
        let model = MarkerModel::from_marker_sets(&sets);
        assert_eq!(model.num_markers, 207);
    }

    #[test]
    fn test_hmmer_tblout_and_jgi_depths_parsing() {
        let tmp = std::env::temp_dir().join("nclb_peel_rs_unit_test_io");
        let _ = fs::create_dir_all(&tmp);
        let tbl_path = tmp.join("test.tbl");
        let depths_path = tmp.join("test_depths.txt");

        // Protein contig_1_10 hits PF00181 (score 125) and PF00832 (score 50) -> best hit PF00181 wins.
        // Protein contig_2__g3 hits TIGR00967 with E-value 1e-20 -> kept.
        // Protein contig_2__g4 has weak E-value 0.5 -> filtered out.
        fs::write(
            &tbl_path,
            "# header\n\
             contig_1_10 - Ribosomal_L2 PF00181.18 2.8e-36 125.1 0.8 2.2e-35 122.2 1.1 1 1 0 0 1 1 1 1 desc\n\
             contig_1_10 - Ribosomal_L39 PF00832.15 1.0e-10 50.0 0.2 1.0e-10 49.0 0.2 1 1 0 0 1 1 1 1 desc\n\
             contig_2__g3 - TIGR00967 - 1.0e-20 88.4 0.1 1.0e-20 88.0 0.1 1 1 0 0 1 1 1 1 desc\n\
             contig_2__g4 - Ribosomal_L2 PF00181.18 0.5 12.0 0.1 0.5 11.0 0.1 1 1 0 0 1 1 1 1 desc\n",
        )
        .unwrap();

        fs::write(
            &depths_path,
            "contigName\tcontigLen\ttotalAvgDepth\ts1.bam\ts1.bam-var\ts2.bam\ts2.bam-var\n\
             contig_1\t50000\t30.0\t10.0\t1.0\t20.0\t2.0\n\
             contig_2\t40000\t15.0\t5.0\t0.5\t10.0\t1.0\n",
        )
        .unwrap();

        let sets = parse_marker_sets_json(markers::DEFAULT_MARKER_SETS_JSON.as_bytes()).unwrap();
        let model = MarkerModel::from_marker_sets(&sets);
        let mut name_to_id = HashMap::new();
        name_to_id.insert("contig_1".to_string(), 0);
        name_to_id.insert("contig_2".to_string(), 1);

        let cm = load_contig_markers(&tbl_path, &name_to_id, 2, &model, 1e-5).unwrap();
        assert_eq!(cm.slice(0), &[model.marker_to_id["PF00181"]]);
        assert_eq!(cm.slice(1), &[model.marker_to_id["TIGR00967"]]);

        let (depths, n_samples) = io::load_depths_file(&depths_path, &name_to_id, 2).unwrap();
        assert_eq!(n_samples, 2);
        assert_eq!(depths, vec![10.0, 20.0, 5.0, 10.0]);
        let _ = fs::remove_dir_all(&tmp);
    }

    #[test]
    fn test_single_mega_contig_peel_preserves_remainder() {
        let model = make_marker_model_10();
        let tnf_a = make_tnf_pattern(401, 0, 68);
        let mut names = Vec::new();
        let mut name_to_id = HashMap::new();
        let mut lengths = Vec::new();
        let mut gc = Vec::new();
        let mut tnf = Vec::new();
        let mut depths = Vec::new();
        let mut per_contig_m: Vec<Vec<u16>> = Vec::new();
        let mut init_bins = Vec::new();

        // 2-contig chimeric bin (below len>=4 threshold for Voronoi/KMeans): triggers single-mega peel!
        name_to_id.insert("mega_1".to_string(), 0);
        names.push("mega_1".to_string());
        lengths.push(1_200_000);
        gc.push(0.50);
        tnf.extend_from_slice(&tnf_a);
        depths.push(25.0);
        per_contig_m.push((0..9).collect());
        init_bins.push(("mega_1".to_string(), "chim2".to_string()));

        name_to_id.insert("partner_2".to_string(), 1);
        names.push("partner_2".to_string());
        lengths.push(300_000);
        gc.push(0.50);
        tnf.extend_from_slice(&tnf_a);
        depths.push(25.0);
        per_contig_m.push(vec![0, 1, 2]);
        init_bins.push(("partner_2".to_string(), "chim2".to_string()));

        let cm = ContigMarkers::from_per_contig(2, per_contig_m);
        let loaded = LoadedFeatures {
            names,
            name_to_id,
            lengths,
            gc,
            tnf,
            depths,
            n_samples: 1,
        };
        let mut ws = Workspace::new(loaded, cm, model, vec![None; 2], init_bins, 1);
        let res = peel_contaminated_bins(&mut ws, 200_000, 15.0, 4, true, 1, 42);
        assert_eq!(res.n_splits, 1);
        assert_eq!(res.n_mega_splits, 1);
        // Both mega_1 and partner_2 preserved (drop_unassigned=false).
        assert_eq!(ws.bin_to_contigs.len(), 2);
        let total_ctgs: usize = ws.bin_to_contigs.values().map(|v| v.len()).sum();
        assert_eq!(total_ctgs, 2);
    }

    #[test]
    fn test_stealth_tail_blocks_clean_fragmented_bin_and_genome_drop() {
        let model = make_marker_model_10();
        let tnf_host = make_tnf_pattern(501, 0, 68);
        let tnf_island = make_tnf_pattern(502, 68, 136);

        let mut names = Vec::new();
        let mut name_to_id = HashMap::new();
        let mut lengths = Vec::new();
        let mut gc = Vec::new();
        let mut tnf = Vec::new();
        let mut depths = Vec::new();
        let mut per_contig_m: Vec<Vec<u16>> = Vec::new();
        let mut init_bins = Vec::new();

        // Clean fragmented bin (max contig 200 kb, X=0%) with 2 shifted genomic islands -> must NOT trim!
        for i in 0..10 {
            let nm = format!("f_{}", i);
            name_to_id.insert(nm.clone(), i as u32);
            names.push(nm.clone());
            lengths.push(200_000);
            gc.push(0.45);
            tnf.extend_from_slice(&tnf_host);
            depths.push(20.0);
            per_contig_m.push(vec![i as u16]);
            init_bins.push((nm, "clean_frag".to_string()));
        }
        for i in 0..2 {
            let id = (10 + i) as u32;
            let nm = format!("isl_{}", i);
            name_to_id.insert(nm.clone(), id);
            names.push(nm.clone());
            lengths.push(60_000);
            gc.push(0.56);
            tnf.extend_from_slice(&tnf_island);
            depths.push(20.0);
            per_contig_m.push(vec![]);
            init_bins.push((nm, "clean_frag".to_string()));
        }

        let n = names.len();
        let cm = ContigMarkers::from_per_contig(n, per_contig_m);
        let loaded = LoadedFeatures {
            names,
            name_to_id,
            lengths,
            gc,
            tnf,
            depths,
            n_samples: 1,
        };
        let mut ws = Workspace::new(loaded, cm, model, vec![None; n], init_bins, 1);
        let st = purify_stealth_tail(&mut ws, 200_000);
        assert_eq!(st.bins_cleaned, 0);
        assert_eq!(ws.bin_to_contigs["clean_frag"].len(), 12);
    }

    #[test]
    fn test_passthrough_contigs_never_retain_renamed_or_removed_bin_ids() {
        let model = make_marker_model_10();
        let tnf_a = make_tnf_pattern(601, 0, 68);

        let mut names = Vec::new();
        let mut name_to_id = HashMap::new();
        let mut lengths = Vec::new();
        let mut gc = Vec::new();
        let mut tnf = Vec::new();
        let mut depths = Vec::new();
        let mut per_contig_m: Vec<Vec<u16>> = Vec::new();
        let mut init_bins = Vec::new();

        // Bin 0 ("chim2"): 2 indexed contigs that trigger single-mega peel -> chim2__s1 / chim2__s2.
        name_to_id.insert("mega_1".to_string(), 0);
        names.push("mega_1".to_string());
        lengths.push(1_200_000);
        gc.push(0.50);
        tnf.extend_from_slice(&tnf_a);
        depths.push(25.0);
        per_contig_m.push((0..9).collect());
        init_bins.push(("mega_1".to_string(), "chim2".to_string()));

        name_to_id.insert("partner_2".to_string(), 1);
        names.push("partner_2".to_string());
        lengths.push(300_000);
        gc.push(0.50);
        tnf.extend_from_slice(&tnf_a);
        depths.push(25.0);
        per_contig_m.push(vec![0, 1, 2]);
        init_bins.push(("partner_2".to_string(), "chim2".to_string()));

        // Bin 1 ("bin_large") and Bin 2 ("bin_small"): merged via apply_merge.
        name_to_id.insert("lg_1".to_string(), 2);
        names.push("lg_1".to_string());
        lengths.push(500_000);
        gc.push(0.45);
        tnf.extend_from_slice(&tnf_a);
        depths.push(15.0);
        per_contig_m.push(vec![3, 4]);
        init_bins.push(("lg_1".to_string(), "bin_large".to_string()));

        name_to_id.insert("sm_1".to_string(), 3);
        names.push("sm_1".to_string());
        lengths.push(200_000);
        gc.push(0.45);
        tnf.extend_from_slice(&tnf_a);
        depths.push(15.0);
        per_contig_m.push(vec![5]);
        init_bins.push(("sm_1".to_string(), "bin_small".to_string()));

        // Bin 3 ("bin_removed"): emptied via apply_remove.
        name_to_id.insert("rm_1".to_string(), 4);
        names.push("rm_1".to_string());
        lengths.push(150_000);
        gc.push(0.52);
        tnf.extend_from_slice(&tnf_a);
        depths.push(10.0);
        per_contig_m.push(vec![]);
        init_bins.push(("rm_1".to_string(), "bin_removed".to_string()));

        // Bin 4 ("bin_untouched"): untouched live bin.
        name_to_id.insert("ok_1".to_string(), 5);
        names.push("ok_1".to_string());
        lengths.push(400_000);
        gc.push(0.55);
        tnf.extend_from_slice(&tnf_a);
        depths.push(20.0);
        per_contig_m.push(vec![6, 7]);
        init_bins.push(("ok_1".to_string(), "bin_untouched".to_string()));

        // Unindexed pass-through contigs (< --min-len or absent from FASTA) in each bin.
        init_bins.push(("short_split".to_string(), "chim2".to_string()));
        init_bins.push(("short_merged".to_string(), "bin_small".to_string()));
        init_bins.push(("short_removed".to_string(), "bin_removed".to_string()));
        init_bins.push(("short_untouched".to_string(), "bin_untouched".to_string()));

        let n = names.len();
        let cm = ContigMarkers::from_per_contig(n, per_contig_m);
        let loaded = LoadedFeatures {
            names,
            name_to_id,
            lengths,
            gc,
            tnf,
            depths,
            n_samples: 1,
        };
        let mut ws = Workspace::new(loaded, cm, model, vec![None; n], init_bins, 1);

        // 1. Peel splits "chim2" into "chim2__s1" and "chim2__s2".
        let res = peel_contaminated_bins(&mut ws, 200_000, 15.0, 4, true, 1, 42);
        assert_eq!(res.n_splits, 1);

        // 2. Merge "bin_small" into "bin_large".
        let merged = ws.apply_merge("bin_large", "bin_small");
        assert_eq!(merged, Some(("bin_large".to_string(), "bin_small".to_string())));

        // 3. Remove sole indexed contig from "bin_removed".
        let mut rm_set = HashSet::new();
        rm_set.insert(4u32);
        ws.apply_remove("bin_removed", &rm_set);

        let rows: HashMap<String, String> = ws.export_rows().into_iter().collect();
        // Split and removed pass-through contigs must not appear under stale/phantom bin IDs.
        assert!(!rows.contains_key("short_split"), "phantom split passthrough retained: {:?}", rows);
        assert!(!rows.contains_key("short_removed"), "phantom removed passthrough retained: {:?}", rows);
        assert!(rows.values().all(|b| b != "chim2" && b != "bin_small" && b != "bin_removed"));
        // Merged pass-through contig must follow the target bin ID.
        assert_eq!(rows.get("short_merged").map(String::as_str), Some("bin_large"));
        // Untouched pass-through contig must remain in its active bin.
        assert_eq!(rows.get("short_untouched").map(String::as_str), Some("bin_untouched"));
    }

    #[test]
    fn test_noop_export_preserves_mixed_and_passthrough_only_bins() {
        let model = make_marker_model_10();
        let tnf_a = make_tnf_pattern(701, 0, 68);

        let mut names = Vec::new();
        let mut name_to_id = HashMap::new();
        name_to_id.insert("long".to_string(), 0);
        names.push("long".to_string());

        let loaded = LoadedFeatures {
            names,
            name_to_id,
            lengths: vec![13],
            gc: vec![0.50],
            tnf: tnf_a.to_vec(),
            depths: vec![10.0],
            n_samples: 1,
        };
        let cm = ContigMarkers::from_per_contig(1, vec![vec![]]);
        let init_bins = vec![
            ("long".to_string(), "A".to_string()),
            ("short1".to_string(), "A".to_string()),
            ("short2".to_string(), "B".to_string()),
            ("short3".to_string(), "B".to_string()),
        ];

        let mut ws = Workspace::new(loaded, cm, model, vec![None], init_bins, 1);
        let res = peel_contaminated_bins(&mut ws, 200_000, 15.0, 4, true, 1, 42);
        assert_eq!(res.n_splits, 0);

        let rows: HashMap<String, String> = ws.export_rows().into_iter().collect();
        assert_eq!(rows.len(), 4, "expected lossless no-op export: {:?}", rows);
        assert_eq!(rows.get("long").map(String::as_str), Some("A"));
        assert_eq!(rows.get("short1").map(String::as_str), Some("A"));
        assert_eq!(rows.get("short2").map(String::as_str), Some("B"));
        assert_eq!(rows.get("short3").map(String::as_str), Some("B"));
    }
}
