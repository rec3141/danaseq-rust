mod engine;
mod io;
mod json;
mod markers;

use std::env;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::PathBuf;
use std::process;
use std::time::Instant;

use engine::{run_binette, BinetteConfig};
use io::{
    load_binner_tsv, load_contig_markers, load_contigs_meta, load_marker_sets, write_contig2bin_tsv,
};

struct CliArgs {
    contigs_meta: PathBuf,
    markers: PathBuf,
    marker_sets: PathBuf,
    binners: Vec<PathBuf>,
    out: PathBuf,
    summary_tsv: Option<PathBuf>,
    cfg: BinetteConfig,
}

fn print_usage() {
    eprintln!(
        "binette-rs {}: Fast pure-Rust Binette-inspired cross-binner set-operation bin synthesis + CheckM1 Q5 dereplication\n\
         \n\
         ALGORITHM NOTES:\n\
           Synthesizes cross-binner set-operation candidates (intersections, unions, differences,\n\
           consensus, and bridge sets) and selects non-overlapping bins via greedy CheckM1\n\
           Q5 = C - 5*X scoring (not CheckM2) with incremental contig subtraction and rescoring.\n\
         \n\
         USAGE:\n\
           binette-rs --contigs-meta <TSV|FASTA> --markers <JSON|TSV> --marker-sets <JSON> \\\n\
                      --binners <TSV1> <TSV2> [TSV3 ...] --out <OUT_TSV> [OPTIONS]\n\
         \n\
         OPTIONS:\n\
           --min-bp <U64>                 Minimum output bin bp (default: 200000)\n\
           --min-input-bp <U64>           Minimum input bin bp for synthesis (default: 50000)\n\
           --min-q5 <F64>                 Minimum CheckM1 Q5 = C - 5*X (default: 20.0; if passed\n\
                                          without --synth-min-q5, also sets the synthetic Q5 floor)\n\
           --synth-min-q5 <F64>           Minimum CheckM1 Q5 for synthesized bins (default: 50.0;\n\
                                          MQ precision guard; effective floor is max(--min-q5, value))\n\
           --synth-max-contam <F64>       Maximum CheckM1 contamination % for synthesized bins (default: 15.0)\n\
           --min-overlap-bp <U64>         Minimum shared bp for overlap edge (default: 50000)\n\
           --min-overlap-jaccard <F64>    Minimum bp Jaccard for overlap edge (default: 0.05)\n\
           --min-consensus-frac <F64>     Minimum binner fraction ceil(K*f) for consensus (default: 0.50)\n\
           --prefer-smaller-on-tie        Break Q5 + agreement + N50 ties toward smaller total bp\n\
           -t, --threads <USIZE>          Thread count (deterministic output; default: 1)\n\
           --summary-tsv <PATH>           Optional per-bin CheckM1 & provenance summary TSV\n\
           -V, --version                  Print version\n\
           -h, --help                     Print help",
        env!("CARGO_PKG_VERSION")
    );
}

fn parse_args() -> Result<CliArgs, String> {
    let args: Vec<String> = env::args().skip(1).collect();
    if args.is_empty() || args.iter().any(|a| a == "-h" || a == "--help") {
        print_usage();
        process::exit(0);
    }
    if args.iter().any(|a| a == "-V" || a == "--version") {
        println!("binette-rs {}", env!("CARGO_PKG_VERSION"));
        process::exit(0);
    }
    parse_args_from(&args)
}

fn parse_args_from(args: &[String]) -> Result<CliArgs, String> {
    let mut contigs_meta: Option<PathBuf> = None;
    let mut markers: Option<PathBuf> = None;
    let mut marker_sets: Option<PathBuf> = None;
    let mut binners: Vec<PathBuf> = Vec::new();
    let mut out: Option<PathBuf> = None;
    let mut summary_tsv: Option<PathBuf> = None;
    let mut cfg = BinetteConfig::default();
    let mut min_q5_set = false;
    let mut synth_min_q5_set = false;

    let mut i = 0;
    while i < args.len() {
        let flag = args[i].as_str();
        let next_val = |idx: &mut usize, name: &str| -> Result<String, String> {
            *idx += 1;
            if *idx >= args.len() {
                return Err(format!("Missing value for {}", name));
            }
            Ok(args[*idx].clone())
        };

        match flag {
            "--contigs-meta" => {
                contigs_meta = Some(PathBuf::from(next_val(&mut i, "--contigs-meta")?));
            }
            "--markers" => {
                markers = Some(PathBuf::from(next_val(&mut i, "--markers")?));
            }
            "--marker-sets" => {
                marker_sets = Some(PathBuf::from(next_val(&mut i, "--marker-sets")?));
            }
            "--out" | "-o" => {
                out = Some(PathBuf::from(next_val(&mut i, "--out")?));
            }
            "--summary-tsv" => {
                summary_tsv = Some(PathBuf::from(next_val(&mut i, "--summary-tsv")?));
            }
            "--binners" | "--binner" | "-b" => {
                let mut consumed = 0;
                while i + 1 < args.len() && !args[i + 1].starts_with('-') {
                    i += 1;
                    for part in args[i].split(',').filter(|s| !s.is_empty()) {
                        binners.push(PathBuf::from(part));
                        consumed += 1;
                    }
                }
                if consumed == 0 {
                    return Err("Expected at least one path after --binners".to_string());
                }
            }
            "--min-bp" => {
                let v = next_val(&mut i, "--min-bp")?;
                cfg.min_bp = v
                    .parse::<u64>()
                    .map_err(|e| format!("Invalid --min-bp '{}': {}", v, e))?;
            }
            "--min-input-bp" => {
                let v = next_val(&mut i, "--min-input-bp")?;
                cfg.min_input_bp = v
                    .parse::<u64>()
                    .map_err(|e| format!("Invalid --min-input-bp '{}': {}", v, e))?;
            }
            "--min-q5" => {
                let v = next_val(&mut i, "--min-q5")?;
                let q5 = v
                    .parse::<f64>()
                    .map_err(|e| format!("Invalid --min-q5 '{}': {}", v, e))?;
                if !q5.is_finite() {
                    return Err(format!("--min-q5 must be finite, got '{}'", v));
                }
                cfg.min_q5 = q5;
                min_q5_set = true;
            }
            "--synth-min-q5" => {
                let v = next_val(&mut i, "--synth-min-q5")?;
                let q5 = v
                    .parse::<f64>()
                    .map_err(|e| format!("Invalid --synth-min-q5 '{}': {}", v, e))?;
                if !q5.is_finite() {
                    return Err(format!("--synth-min-q5 must be finite, got '{}'", v));
                }
                cfg.synth_min_q5 = q5;
                synth_min_q5_set = true;
            }
            "--synth-max-contam" => {
                let v = next_val(&mut i, "--synth-max-contam")?;
                let max_x = v
                    .parse::<f64>()
                    .map_err(|e| format!("Invalid --synth-max-contam '{}': {}", v, e))?;
                if !max_x.is_finite() || max_x < 0.0 {
                    return Err(format!(
                        "--synth-max-contam must be finite and >= 0.0, got '{}'",
                        v
                    ));
                }
                cfg.synth_max_contam = max_x;
            }
            "--min-overlap-bp" => {
                let v = next_val(&mut i, "--min-overlap-bp")?;
                cfg.min_overlap_bp = v
                    .parse::<u64>()
                    .map_err(|e| format!("Invalid --min-overlap-bp '{}': {}", v, e))?;
            }
            "--min-overlap-jaccard" => {
                let v = next_val(&mut i, "--min-overlap-jaccard")?;
                let j = v
                    .parse::<f64>()
                    .map_err(|e| format!("Invalid --min-overlap-jaccard '{}': {}", v, e))?;
                if !j.is_finite() || !(0.0..=1.0).contains(&j) {
                    return Err(format!(
                        "--min-overlap-jaccard must be finite and in [0.0, 1.0], got '{}'",
                        v
                    ));
                }
                cfg.min_overlap_jaccard = j;
            }
            "--min-consensus-frac" => {
                let v = next_val(&mut i, "--min-consensus-frac")?;
                let frac = v
                    .parse::<f64>()
                    .map_err(|e| format!("Invalid --min-consensus-frac '{}': {}", v, e))?;
                if !frac.is_finite() || frac <= 0.0 || frac > 1.0 {
                    return Err(format!(
                        "--min-consensus-frac must be in (0.0, 1.0], got '{}'",
                        v
                    ));
                }
                cfg.min_consensus_frac = frac;
            }
            "--prefer-smaller-on-tie" => {
                cfg.prefer_smaller_on_q5_tie = true;
            }
            "--threads" | "-t" => {
                let v = next_val(&mut i, "--threads")?;
                let threads = v
                    .parse::<usize>()
                    .map_err(|e| format!("Invalid --threads '{}': {}", v, e))?;
                if threads == 0 {
                    return Err("--threads must be >= 1".to_string());
                }
                cfg.threads = threads;
            }
            other => {
                return Err(format!("Unknown argument: {}", other));
            }
        }
        i += 1;
    }

    if min_q5_set && !synth_min_q5_set {
        cfg.synth_min_q5 = cfg.min_q5;
    }

    let contigs_meta = contigs_meta.ok_or("Missing required argument --contigs-meta")?;
    let markers = markers.ok_or("Missing required argument --markers")?;
    let marker_sets = marker_sets.ok_or("Missing required argument --marker-sets")?;
    let out = out.ok_or("Missing required argument --out")?;
    if binners.len() < 2 {
        return Err(format!(
            "Need at least 2 binner TSVs for --binners (got {})",
            binners.len()
        ));
    }

    Ok(CliArgs {
        contigs_meta,
        markers,
        marker_sets,
        binners,
        out,
        summary_tsv,
        cfg,
    })
}

fn run() -> Result<(), String> {
    let t_total = Instant::now();
    let cli = parse_args()?;

    let t0 = Instant::now();
    let contigs = load_contigs_meta(&cli.contigs_meta)?;
    let t_contigs = t0.elapsed().as_secs_f64();

    let t0 = Instant::now();
    let model = load_marker_sets(&cli.marker_sets)?;
    let contig_markers = load_contig_markers(&cli.markers, &contigs, &model)?;
    let t_markers = t0.elapsed().as_secs_f64();

    let t0 = Instant::now();
    let mut input_bins = Vec::new();
    let mut total_raw_bins = 0usize;
    for (bidx, path) in cli.binners.iter().enumerate() {
        let (bins, n_raw) = load_binner_tsv(path, bidx as u16, &contigs, cli.cfg.min_input_bp)?;
        total_raw_bins += n_raw;
        input_bins.extend(bins);
    }
    let t_binners = t0.elapsed().as_secs_f64();

    let t0 = Instant::now();
    let (selected, stats) = run_binette(
        &contigs,
        &model,
        &contig_markers,
        &input_bins,
        cli.binners.len(),
        &cli.cfg,
    );
    let t_engine = t0.elapsed().as_secs_f64();

    let t0 = Instant::now();
    let mut assignments: Vec<(u32, String)> = Vec::new();
    for b in &selected {
        for &cid in &b.contigs {
            assignments.push((cid, b.bin_id.clone()));
        }
    }
    write_contig2bin_tsv(&cli.out, &assignments, &contigs)?;

    if let Some(ref sum_path) = cli.summary_tsv {
        if let Some(parent) = sum_path.parent() {
            if !parent.as_os_str().is_empty() {
                std::fs::create_dir_all(parent).map_err(|e| {
                    format!(
                        "Failed to create directory for {}: {}",
                        sum_path.display(),
                        e
                    )
                })?;
            }
        }
        let file = File::create(sum_path)
            .map_err(|e| format!("Failed to create {}: {}", sum_path.display(), e))?;
        let mut w = BufWriter::new(file);
        writeln!(
            w,
            "bin_id\torigin_kind\twas_subtracted\tn_contigs\ttotal_bp\tn50\tdomain\tcompleteness\tcontamination\tq5\tmaj_bp_frac\tmean_agree_frac"
        )
        .map_err(|e| format!("Write error: {}", e))?;
        for b in &selected {
            writeln!(
                w,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.2}\t{:.2}\t{:.2}\t{:.4}\t{:.4}",
                b.bin_id,
                b.origin_kind.as_str(),
                b.was_subtracted,
                b.contigs.len(),
                b.total_bp,
                b.n50,
                b.domain,
                b.completeness,
                b.contamination,
                b.q5,
                b.maj_bp_frac,
                b.mean_agree_frac
            )
            .map_err(|e| format!("Write error: {}", e))?;
        }
        w.flush().map_err(|e| format!("Flush error: {}", e))?;
    }
    let t_write = t0.elapsed().as_secs_f64();
    let t_all = t_total.elapsed().as_secs_f64();

    let mut kind_parts: Vec<String> = stats
        .selected_by_kind
        .iter()
        .map(|(k, v)| format!("{}={}", k, v))
        .collect();
    kind_parts.sort();

    eprintln!(
        "[binette-rs] contigs={} markers={} binners={} raw_bins={} loaded_bins={} overlap_pairs={}",
        contigs.names.len(),
        model.num_markers,
        cli.binners.len(),
        total_raw_bins,
        stats.n_input_bins_loaded,
        stats.n_overlap_pairs
    );
    eprintln!(
        "[binette-rs] candidates: generated={} deduped={} retained={} | selected={} (sub={}, {})",
        stats.n_candidates_generated,
        stats.n_candidates_deduped,
        stats.n_candidates_retained,
        stats.n_selected_bins,
        stats.n_selected_subtracted,
        kind_parts.join(", ")
    );
    eprintln!(
        "[binette-rs] timing_s: total={:.3} (contigs={:.3}, markers={:.3}, binners={:.3}, engine={:.3}, write={:.3})",
        t_all, t_contigs, t_markers, t_binners, t_engine, t_write
    );

    Ok(())
}

fn main() {
    if let Err(e) = run() {
        eprintln!("Error: {}", e);
        process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn base_args() -> Vec<String> {
        vec![
            "--contigs-meta".into(),
            "c.tsv".into(),
            "--markers".into(),
            "m.json".into(),
            "--marker-sets".into(),
            "ms.json".into(),
            "--binners".into(),
            "b1.tsv".into(),
            "b2.tsv".into(),
            "--out".into(),
            "out.tsv".into(),
        ]
    }

    #[test]
    fn test_cli_synth_defaults_and_overrides() {
        // Default keeps MQ synthetic guard (50.0 / 15.0) while input min_q5 is 20.0.
        let cli_def = parse_args_from(&base_args()).unwrap();
        assert!((cli_def.cfg.min_q5 - 20.0).abs() < 1e-9);
        assert!((cli_def.cfg.synth_min_q5 - 50.0).abs() < 1e-9);
        assert!((cli_def.cfg.synth_max_contam - 15.0).abs() < 1e-9);

        // Explicitly lowering --min-q5 without --synth-min-q5 lowers the synthetic floor cleanly.
        let mut args_low = base_args();
        args_low.extend(["--min-q5".into(), "10".into()]);
        let cli_low = parse_args_from(&args_low).unwrap();
        assert!((cli_low.cfg.min_q5 - 10.0).abs() < 1e-9);
        assert!((cli_low.cfg.synth_min_q5 - 10.0).abs() < 1e-9);
        assert!((cli_low.cfg.synth_max_contam - 15.0).abs() < 1e-9);

        // Explicit --synth-min-q5 and --synth-max-contam override independently.
        let mut args_exp = base_args();
        args_exp.extend([
            "--min-q5".into(),
            "10".into(),
            "--synth-min-q5".into(),
            "45".into(),
            "--synth-max-contam".into(),
            "20".into(),
        ]);
        let cli_exp = parse_args_from(&args_exp).unwrap();
        assert!((cli_exp.cfg.min_q5 - 10.0).abs() < 1e-9);
        assert!((cli_exp.cfg.synth_min_q5 - 45.0).abs() < 1e-9);
        assert!((cli_exp.cfg.synth_max_contam - 20.0).abs() < 1e-9);
    }
}
