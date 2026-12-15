//! CLI entry point for `hmmscan-rs`, a drop-in pure-Rust HMMER3 Plan-7 Profile HMM search engine.

use std::env;
use std::fs::File;
use std::io;
use std::path::PathBuf;
use std::process;

use hmmscan_rs::fasta::ProteinDb;
use hmmscan_rs::hmm::{parse_hmm_file, Profile};
use hmmscan_rs::search::{
    run_search, validate_cutoffs, write_summary_json, write_tblout, CutoffMode, SearchConfig,
};

fn print_usage() {
    eprintln!(
        "hmmscan-rs {} — pure-Rust HMMER3 Plan-7 Profile HMM search engine\n\n\
         USAGE:\n\
           hmmscan-rs search <models.hmm[.gz]> <proteins.faa[.gz]> [OPTIONS]\n\n\
         OPTIONS:\n\
           --tblout <file>    Write 19-column HMMER3 target hit table (default: stdout)\n\
           --cut_ga           Use model GA (gathering) bitscore thresholds\n\
           --cut_nc           Use model NC (noise) bitscore thresholds\n\
           --cut_tc           Use model TC (trusted) bitscore thresholds\n\
           -E, --evalue <f>   Report hits with E-value <= <f> (default: 10.0)\n\
           -T, --score <f>    Report hits with full-sequence bitscore >= <f>\n\
           --domT <f>         Single-domain inclusion bitscore threshold\n\
           --F1 <f>           Stage 1 MSV P-value threshold (default: 0.02)\n\
           --F2 <f>           Stage 2 Viterbi P-value threshold (default: 0.001)\n\
           --F3 <f>           Stage 3 Forward P-value threshold (default: 1e-5)\n\
           --max              Turn off MSV/Viterbi acceleration heuristics\n\
           --nobias           Disable Null2 composition bias correction\n\
           --threads, --cpu N Number of worker threads (default: 2)\n\
           --json <file>      Write run telemetry summary JSON\n\
           --noali, --notextw Accepted for hmmsearch CLI compatibility\n\
           -h, --help         Print this help message\n\
           -V, --version      Print version",
        env!("CARGO_PKG_VERSION")
    );
}

fn main() {
    if let Err(err) = run() {
        eprintln!("hmmscan-rs error: {}", err);
        process::exit(1);
    }
}

fn parse_finite_f64(raw: &str, flag: &str) -> Result<f64, Box<dyn std::error::Error>> {
    let v = raw
        .parse::<f64>()
        .map_err(|_| format!("invalid float for {}: '{}'", flag, raw))?;
    if !v.is_finite() {
        return Err(format!("{} requires a finite float, got '{}'", flag, raw).into());
    }
    Ok(v)
}

fn parse_prob_f64(raw: &str, flag: &str) -> Result<f64, Box<dyn std::error::Error>> {
    let v = parse_finite_f64(raw, flag)?;
    if !(0.0..=1.0).contains(&v) {
        return Err(format!("{} must be in [0, 1], got '{}'", flag, raw).into());
    }
    Ok(v)
}

fn set_cutoff_flag(
    cutoff_flag: &mut Option<&'static str>,
    target: &mut CutoffMode,
    flag: &'static str,
    mode: CutoffMode,
) -> Result<(), Box<dyn std::error::Error>> {
    if let Some(prev) = *cutoff_flag {
        return Err(format!(
            "conflicting cutoff options '{}' and '{}' (choose only one of --cut_ga, --cut_tc, --cut_nc, -E, -T)",
            prev, flag
        )
        .into());
    }
    *cutoff_flag = Some(flag);
    *target = mode;
    Ok(())
}

fn run() -> Result<(), Box<dyn std::error::Error>> {
    let raw_args: Vec<String> = env::args().skip(1).collect();
    if raw_args.is_empty() {
        print_usage();
        process::exit(2);
    }

    let mut idx = 0usize;
    if raw_args[0] == "-h" || raw_args[0] == "--help" {
        print_usage();
        return Ok(());
    }
    if raw_args[0] == "-V" || raw_args[0] == "--version" {
        println!("hmmscan-rs {}", env!("CARGO_PKG_VERSION"));
        return Ok(());
    }
    if raw_args[0] == "search" {
        idx = 1;
    }

    let mut cfg = SearchConfig::default();
    let mut cutoff_flag: Option<&'static str> = None;
    let mut tblout_path: Option<PathBuf> = None;
    let mut json_path: Option<PathBuf> = None;
    let mut positional: Vec<String> = Vec::new();

    while idx < raw_args.len() {
        let arg = raw_args[idx].as_str();
        match arg {
            "-h" | "--help" => {
                print_usage();
                return Ok(());
            }
            "-V" | "--version" => {
                println!("hmmscan-rs {}", env!("CARGO_PKG_VERSION"));
                return Ok(());
            }
            "--tblout" => {
                idx += 1;
                let v = raw_args.get(idx).ok_or("--tblout requires a file path")?;
                tblout_path = Some(PathBuf::from(v));
            }
            "--json" => {
                idx += 1;
                let v = raw_args.get(idx).ok_or("--json requires a file path")?;
                json_path = Some(PathBuf::from(v));
            }
            "--cut_ga" => set_cutoff_flag(&mut cutoff_flag, &mut cfg.cutoff, "--cut_ga", CutoffMode::CutGa)?,
            "--cut_tc" => set_cutoff_flag(&mut cutoff_flag, &mut cfg.cutoff, "--cut_tc", CutoffMode::CutTc)?,
            "--cut_nc" => set_cutoff_flag(&mut cutoff_flag, &mut cfg.cutoff, "--cut_nc", CutoffMode::CutNc)?,
            "-E" | "--evalue" => {
                idx += 1;
                let v = raw_args.get(idx).ok_or("-E requires a float value")?;
                let e = parse_finite_f64(v, "-E")?;
                if e < 0.0 {
                    return Err(format!("-E must be >= 0, got '{}'", v).into());
                }
                set_cutoff_flag(&mut cutoff_flag, &mut cfg.cutoff, "-E", CutoffMode::Evalue(e))?;
            }
            "-T" | "--score" => {
                idx += 1;
                let v = raw_args.get(idx).ok_or("-T requires a float value")?;
                let t = parse_finite_f64(v, "-T")?;
                set_cutoff_flag(&mut cutoff_flag, &mut cfg.cutoff, "-T", CutoffMode::Score(t))?;
            }
            "--domT" => {
                idx += 1;
                let v = raw_args.get(idx).ok_or("--domT requires a float value")?;
                cfg.dom_score_thresh = Some(parse_finite_f64(v, "--domT")?);
            }
            "--F1" => {
                idx += 1;
                let v = raw_args.get(idx).ok_or("--F1 requires a float value")?;
                cfg.f1 = parse_prob_f64(v, "--F1")?;
            }
            "--F2" => {
                idx += 1;
                let v = raw_args.get(idx).ok_or("--F2 requires a float value")?;
                cfg.f2 = parse_prob_f64(v, "--F2")?;
            }
            "--F3" => {
                idx += 1;
                let v = raw_args.get(idx).ok_or("--F3 requires a float value")?;
                cfg.f3 = parse_prob_f64(v, "--F3")?;
            }
            "--threads" | "--cpu" => {
                idx += 1;
                let v = raw_args.get(idx).ok_or("--threads requires an integer")?;
                cfg.threads = v.parse::<usize>()?.max(1);
            }
            "--max" => cfg.max_mode = true,
            "--nobias" => cfg.use_bias = false,
            "--noali" | "--notextw" => {}
            "-o" => {
                // Accept `-o /dev/null` for drop-in `hmmsearch` compatibility.
                idx += 1;
                let _ = raw_args.get(idx).ok_or("-o requires a path")?;
            }
            other if other.starts_with('-') => {
                return Err(format!("unknown option '{}'", other).into());
            }
            pos => positional.push(pos.to_string()),
        }
        idx += 1;
    }

    if positional.len() != 2 {
        print_usage();
        return Err("expected <models.hmm> and <proteins.faa[.gz]>".into());
    }

    let hmm_path = PathBuf::from(&positional[0]);
    let faa_path = PathBuf::from(&positional[1]);

    let profiles: Vec<Profile> = {
        let models = parse_hmm_file(&hmm_path)?;
        models
            .iter()
            .enumerate()
            .map(|(i, m)| Profile::from_model(m, i))
            .collect()
    };

    validate_cutoffs(&profiles, &cfg)?;
    let db = ProteinDb::from_path(&faa_path)?;
    let result = run_search(&profiles, &db, &cfg);

    if let Some(ref p) = tblout_path {
        let f = File::create(p)?;
        write_tblout(f, &profiles, &db, &result.hits, &positional[0], &positional[1])?;
    } else {
        let stdout = io::stdout();
        write_tblout(
            stdout.lock(),
            &profiles,
            &db,
            &result.hits,
            &positional[0],
            &positional[1],
        )?;
    }

    if let Some(ref jp) = json_path {
        let f = File::create(jp)?;
        write_summary_json(f, &result.stats, &cfg, &positional[0], &positional[1])?;
    }

    Ok(())
}
