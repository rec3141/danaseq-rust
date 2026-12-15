//! Command-line interface for `msa-rs`.

use std::env;
use std::fs::File;
use std::io::Write;
use std::path::PathBuf;
use std::process;

use msa_rs::concat::{run_concat, ConcatConfig};
use msa_rs::dp::BandConfig;
use msa_rs::io::{json_escape, read_fasta, write_aligned_fasta};
use msa_rs::scoring::Alphabet;
use msa_rs::{align_records, AlignConfig, AlignMode};

fn print_usage() {
    eprintln!(
        "msa-rs {} — Zero-dependency pure-Rust progressive & iterative multiple sequence aligner\n\
         \n\
         USAGE:\n\
           msa-rs --in <seqs.fa[.gz]> -o <aligned.fa[.gz]> [OPTIONS]\n\
           msa-rs align --in <seqs.fa[.gz]> -o <aligned.fa[.gz]> [OPTIONS]\n\
           msa-rs concat --markers-dir <dir> -o <supermatrix.faa[.gz]> [OPTIONS]\n\
         \n\
         ALIGNMENT OPTIONS:\n\
           --in, -i <path>           Input FASTA (.fa/.faa/.fna, optional .gz, or '-' for stdin)\n\
           -o, --out <path>          Output aligned FASTA (optional .gz, or '-' for stdout)\n\
           --alphabet <mode>         auto | dna | protein [default: auto]\n\
           --mode <mode>             progressive | iterative | hmm-concat [default: iterative]\n\
           --refine-iters <n>        Tree-dependent iterative refinement passes [default: 2]\n\
           --trim-gap <f>            Optional max gap fraction per column (e.g. 0.5)\n\
           --threads, -t <n>         Worker threads [default: 2]\n\
           --band-width <n>          Force fixed DP half-bandwidth (0 = full exact DP)\n\
           --gap-open <f>            Override gap-open penalty (negative)\n\
           --gap-extend <f>          Override gap-extend penalty (negative)\n\
           --wrap <n>                FASTA line wrap width (0 = single line) [default: 80]\n\
           --stats <json>            Write alignment statistics JSON\n\
         \n\
         CONCAT OPTIONS:\n\
           --markers-dir <dir>       Directory of per-marker FASTA files\n\
           --trim-gap <f>            Max gap fraction per marker column [default: 0.5]\n\
           --min-markers <n>         Minimum markers required per genome [default: 1]\n\
           --id-delim <str>          Optional delimiter separating genome ID from gene suffix\n\
           -h, --help                Show help message\n\
           -V, --version             Show version",
        env!("CARGO_PKG_VERSION")
    );
}

fn parse_alphabet(val: &str) -> Result<Option<Alphabet>, String> {
    match val.to_ascii_lowercase().as_str() {
        "auto" => Ok(None),
        "dna" | "rna" | "nucl" | "nt" => Ok(Some(Alphabet::Dna)),
        "protein" | "prot" | "aa" => Ok(Some(Alphabet::Protein)),
        other => Err(format!("invalid --alphabet '{}': expected auto|dna|protein", other)),
    }
}

fn parse_mode(val: &str) -> Result<AlignMode, String> {
    match val.to_ascii_lowercase().as_str() {
        "progressive" => Ok(AlignMode::Progressive),
        "iterative" => Ok(AlignMode::Iterative),
        "hmm-concat" | "hmm_concat" | "concat" => Ok(AlignMode::HmmConcat),
        other => Err(format!(
            "invalid --mode '{}': expected progressive|iterative|hmm-concat",
            other
        )),
    }
}

fn main() {
    if let Err(e) = run() {
        eprintln!("msa-rs error: {}", e);
        process::exit(1);
    }
}

fn run() -> Result<(), String> {
    let raw_args: Vec<String> = env::args().skip(1).collect();
    if raw_args.is_empty() {
        print_usage();
        return Err("no arguments supplied".into());
    }

    let mut is_concat_cmd = false;
    let mut start_idx = 0usize;
    match raw_args[0].as_str() {
        "-h" | "--help" => {
            print_usage();
            return Ok(());
        }
        "-V" | "--version" => {
            println!("msa-rs {}", env!("CARGO_PKG_VERSION"));
            return Ok(());
        }
        "align" => {
            start_idx = 1;
        }
        "concat" => {
            is_concat_cmd = true;
            start_idx = 1;
        }
        _ => {}
    }

    let mut input_path: Option<PathBuf> = None;
    let mut markers_dir: Option<PathBuf> = None;
    let mut out_path: Option<PathBuf> = None;
    let mut stats_path: Option<PathBuf> = None;
    let mut alphabet: Option<Alphabet> = None;
    let mut mode = AlignMode::Iterative;
    let mut refine_iters: usize = 2;
    let mut trim_gap: Option<f64> = None;
    let mut min_markers: usize = 1;
    let mut id_delim: Option<String> = None;
    let mut threads: usize = 2;
    let mut band_cfg = BandConfig::Auto;
    let mut gap_open: Option<f32> = None;
    let mut gap_extend: Option<f32> = None;
    let mut wrap: usize = 80;

    let mut i = start_idx;
    while i < raw_args.len() {
        let arg = raw_args[i].as_str();
        let next_val = |idx: &mut usize, flag: &str| -> Result<String, String> {
            *idx += 1;
            if *idx >= raw_args.len() {
                Err(format!("missing value for {}", flag))
            } else {
                Ok(raw_args[*idx].clone())
            }
        };

        match arg {
            "-h" | "--help" => {
                print_usage();
                return Ok(());
            }
            "-V" | "--version" => {
                println!("msa-rs {}", env!("CARGO_PKG_VERSION"));
                return Ok(());
            }
            "--in" | "-i" => {
                input_path = Some(PathBuf::from(next_val(&mut i, arg)?));
            }
            "--markers-dir" => {
                markers_dir = Some(PathBuf::from(next_val(&mut i, arg)?));
            }
            "-o" | "--out" => {
                out_path = Some(PathBuf::from(next_val(&mut i, arg)?));
            }
            "--stats" => {
                stats_path = Some(PathBuf::from(next_val(&mut i, arg)?));
            }
            "--alphabet" => {
                alphabet = parse_alphabet(&next_val(&mut i, arg)?)?;
            }
            "--mode" => {
                mode = parse_mode(&next_val(&mut i, arg)?)?;
            }
            "--refine-iters" => {
                refine_iters = next_val(&mut i, arg)?
                    .parse::<usize>()
                    .map_err(|_| "invalid --refine-iters integer".to_string())?;
            }
            "--trim-gap" => {
                let v = next_val(&mut i, arg)?
                    .parse::<f64>()
                    .map_err(|_| "invalid --trim-gap float".to_string())?;
                if !(0.0..=1.0).contains(&v) {
                    return Err("--trim-gap must be between 0.0 and 1.0".into());
                }
                trim_gap = Some(v);
            }
            "--min-markers" => {
                min_markers = next_val(&mut i, arg)?
                    .parse::<usize>()
                    .map_err(|_| "invalid --min-markers integer".to_string())?;
            }
            "--id-delim" => {
                id_delim = Some(next_val(&mut i, arg)?);
            }
            "--threads" | "-t" => {
                threads = next_val(&mut i, arg)?
                    .parse::<usize>()
                    .map_err(|_| "invalid --threads integer".to_string())?
                    .max(1);
            }
            "--band-width" => {
                let w = next_val(&mut i, arg)?
                    .parse::<usize>()
                    .map_err(|_| "invalid --band-width integer".to_string())?;
                band_cfg = if w == 0 {
                    BandConfig::Full
                } else {
                    BandConfig::Fixed(w)
                };
            }
            "--gap-open" => {
                gap_open = Some(
                    next_val(&mut i, arg)?
                        .parse::<f32>()
                        .map_err(|_| "invalid --gap-open float".to_string())?,
                );
            }
            "--gap-extend" => {
                gap_extend = Some(
                    next_val(&mut i, arg)?
                        .parse::<f32>()
                        .map_err(|_| "invalid --gap-extend float".to_string())?,
                );
            }
            "--wrap" => {
                wrap = next_val(&mut i, arg)?
                    .parse::<usize>()
                    .map_err(|_| "invalid --wrap integer".to_string())?;
            }
            other => {
                return Err(format!("unrecognized argument '{}'", other));
            }
        }
        i += 1;
    }

    if is_concat_cmd || (mode == AlignMode::HmmConcat && markers_dir.is_some()) {
        let dir = markers_dir.ok_or_else(|| "concat requires --markers-dir <dir>".to_string())?;
        let out = out_path.ok_or_else(|| "concat requires -o <supermatrix.fa>".to_string())?;
        let eff_trim = trim_gap.unwrap_or(0.5);

        let concat_cfg = ConcatConfig {
            align_cfg: AlignConfig {
                alphabet,
                mode: if mode == AlignMode::Progressive {
                    AlignMode::Progressive
                } else {
                    AlignMode::Iterative
                },
                refine_iters,
                trim_gap: Some(eff_trim),
                threads,
                band_cfg,
                gap_open,
                gap_extend,
            },
            trim_gap: eff_trim,
            min_markers,
            id_delim,
            exclude_path: Some(out.clone()),
        };

        let res = run_concat(&dir, &concat_cfg).map_err(|e| format!("concat failed: {}", e))?;
        write_aligned_fasta(&out, &res.genome_ids, &res.supermatrix_seqs, wrap)
            .map_err(|e| format!("failed to write {}: {}", out.display(), e))?;

        if let Some(sp) = stats_path {
            let mut json = String::new();
            json.push_str("{\n");
            json.push_str("  \"command\": \"concat\",\n");
            json.push_str(&format!("  \"markers_dir\": {},\n", json_escape(&dir.to_string_lossy())));
            json.push_str(&format!("  \"output\": {},\n", json_escape(&out.to_string_lossy())));
            json.push_str(&format!("  \"num_markers\": {},\n", res.markers.len()));
            json.push_str(&format!("  \"num_genomes\": {},\n", res.genome_ids.len()));
            json.push_str(&format!("  \"supermatrix_cols\": {},\n", res.total_cols));
            json.push_str(&format!("  \"trim_gap\": {:.4},\n", eff_trim));
            json.push_str(&format!("  \"missing_marker_cells\": {},\n", res.total_missing_cells));
            let total_cells = res.genome_ids.len() * res.total_cols;
            let missing_frac = if total_cells > 0 {
                res.total_missing_cells as f64 / total_cells as f64
            } else {
                0.0
            };
            json.push_str(&format!("  \"missing_marker_fraction\": {:.6},\n", missing_frac));
            json.push_str(&format!("  \"threads\": {},\n", threads));
            json.push_str(&format!("  \"elapsed_secs\": {:.6},\n", res.total_secs));
            json.push_str("  \"markers\": [\n");
            for (idx, m) in res.markers.iter().enumerate() {
                let comma = if idx + 1 < res.markers.len() { "," } else { "" };
                json.push_str(&format!(
                    "    {{\"name\": {}, \"num_genomes\": {}, \"raw_aligned_len\": {}, \"trimmed_len\": {}, \"sp_initial\": {:.3}, \"sp_final\": {:.3}, \"mean_conservation\": {:.6}, \"elapsed_secs\": {:.6}}}{}\n",
                    json_escape(&m.name),
                    m.num_genomes,
                    m.raw_aligned_len,
                    m.trimmed_len,
                    m.sp_initial,
                    m.sp_final,
                    m.mean_conservation,
                    m.elapsed_secs,
                    comma
                ));
            }
            json.push_str("  ]\n}\n");
            if let Some(parent) = sp.parent() {
                if !parent.as_os_str().is_empty() {
                    std::fs::create_dir_all(parent).ok();
                }
            }
            let mut f = File::create(&sp)
                .map_err(|e| format!("failed to create stats {}: {}", sp.display(), e))?;
            f.write_all(json.as_bytes())
                .map_err(|e| format!("failed to write stats {}: {}", sp.display(), e))?;
        }
        return Ok(());
    }

    let inp = input_path.ok_or_else(|| "missing required --in <seqs.fa[.gz]>".to_string())?;
    let out = out_path.ok_or_else(|| "missing required -o <aligned.fa[.gz]>".to_string())?;

    let records =
        read_fasta(&inp).map_err(|e| format!("failed to read {}: {}", inp.display(), e))?;
    if records.is_empty() {
        return Err(format!("input FASTA {} contains zero sequences", inp.display()));
    }

    let min_ungapped = records.iter().map(|r| r.seq.len()).min().unwrap_or(0);
    let max_ungapped = records.iter().map(|r| r.seq.len()).max().unwrap_or(0);
    let mean_ungapped =
        records.iter().map(|r| r.seq.len()).sum::<usize>() as f64 / records.len() as f64;

    let cfg = AlignConfig {
        alphabet,
        mode,
        refine_iters,
        trim_gap,
        threads,
        band_cfg,
        gap_open,
        gap_extend,
    };

    let res = align_records(&records, &cfg);
    write_aligned_fasta(&out, &res.headers, &res.aligned_ascii, wrap)
        .map_err(|e| format!("failed to write {}: {}", out.display(), e))?;

    if let Some(sp) = stats_path {
        let trim_str = match trim_gap {
            Some(v) => format!("{:.4}", v),
            None => "null".to_string(),
        };
        let json = format!(
            "{{\n\
             \x20 \"command\": \"align\",\n\
             \x20 \"input\": {},\n\
             \x20 \"output\": {},\n\
             \x20 \"alphabet\": {},\n\
             \x20 \"mode\": {},\n\
             \x20 \"guide_tree_method\": {},\n\
             \x20 \"threads\": {},\n\
             \x20 \"num_seqs\": {},\n\
             \x20 \"ungapped_len_min\": {},\n\
             \x20 \"ungapped_len_max\": {},\n\
             \x20 \"ungapped_len_mean\": {:.2},\n\
             \x20 \"aligned_len_pre_trim\": {},\n\
             \x20 \"aligned_len\": {},\n\
             \x20 \"trim_gap\": {},\n\
             \x20 \"refine_iters_requested\": {},\n\
             \x20 \"refine_iters_run\": {},\n\
             \x20 \"refine_splits_evaluated\": {},\n\
             \x20 \"refine_splits_accepted\": {},\n\
             \x20 \"sp_score_initial\": {:.4},\n\
             \x20 \"sp_score_final\": {:.4},\n\
             \x20 \"sp_score_post_trim\": {:.4},\n\
             \x20 \"mean_sp_per_pair\": {:.4},\n\
             \x20 \"mean_conservation\": {:.6},\n\
             \x20 \"mean_shannon_entropy\": {:.6},\n\
             \x20 \"gap_fraction\": {:.6},\n\
             \x20 \"mean_pairwise_identity\": {:.6},\n\
             \x20 \"tree_secs\": {:.6},\n\
             \x20 \"progressive_secs\": {:.6},\n\
             \x20 \"refine_secs\": {:.6},\n\
             \x20 \"total_secs\": {:.6}\n\
             }}\n",
            json_escape(&inp.to_string_lossy()),
            json_escape(&out.to_string_lossy()),
            json_escape(res.alphabet.as_str()),
            json_escape(res.mode.as_str()),
            json_escape(res.guide_tree_method.as_str()),
            threads,
            res.metrics.num_seqs,
            min_ungapped,
            max_ungapped,
            mean_ungapped,
            res.pre_trim_len,
            res.post_trim_len,
            trim_str,
            refine_iters,
            res.refine_stats.iterations_run,
            res.refine_stats.splits_evaluated,
            res.refine_stats.splits_accepted,
            res.refine_stats.initial_sp,
            res.refine_stats.final_sp,
            res.metrics.sp_score,
            res.metrics.mean_sp_per_pair,
            res.metrics.mean_conservation,
            res.metrics.mean_shannon_entropy,
            res.metrics.gap_fraction,
            res.metrics.mean_pairwise_identity,
            res.tree_secs,
            res.progressive_secs,
            res.refine_secs,
            res.total_secs,
        );
        if let Some(parent) = sp.parent() {
            if !parent.as_os_str().is_empty() {
                std::fs::create_dir_all(parent).ok();
            }
        }
        let mut f = File::create(&sp)
            .map_err(|e| format!("failed to create stats {}: {}", sp.display(), e))?;
        f.write_all(json.as_bytes())
            .map_err(|e| format!("failed to write stats {}: {}", sp.display(), e))?;
    }

    Ok(())
}
