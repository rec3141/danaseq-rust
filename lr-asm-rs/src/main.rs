//! CLI entry point for `lr-asm-rs`.

use std::env;
use std::fs;
use std::path::PathBuf;
use std::process;

use lr_asm_rs::{assemble, format_stats_json, AsmConfig};

fn print_usage() {
    eprintln!(
        "lr-asm-rs: Pure-Rust minimizer-space multi-k' de Bruijn graph long-read assembler\n\
         \n\
         USAGE:\n\
           lr-asm-rs --in <reads.fq[.gz]|fa[.gz]> -o <out_dir> [OPTIONS]\n\
         \n\
         OPTIONS:\n\
           --in <PATH>          Input FASTQ/FASTA reads (plain or .gz)\n\
           -o, --out-dir <DIR>  Output directory (contigs.fasta, assembly_graph.gfa)\n\
           --min-l <INT>        HPC minimizer l-mer length [default: 13]\n\
           --density <FLOAT>    Universal minimizer density [default: 0.005]\n\
           --k-list <CSV>       Comma-separated multi-k' schedule [default: 8,15,25]\n\
           --min-abund <INT>    Minimum k'-min-mer abundance floor [default: 2]\n\
           --min-contig <INT>   Minimum emitted contig length in bp [default: 2000]\n\
           --threads <INT>      Number of worker threads [default: 2]\n\
           --stats <PATH>       Write assembly statistics JSON to PATH\n\
           --no-heal            Disable Pass 1b minimizer drop-healing\n\
           -h, --help           Show this help message"
    );
}

fn parse_args() -> Result<(AsmConfig, Option<PathBuf>), String> {
    let mut cfg = AsmConfig::default();
    let mut stats_path: Option<PathBuf> = None;
    let mut args = env::args().skip(1);

    while let Some(arg) = args.next() {
        match arg.as_str() {
            "-h" | "--help" => {
                print_usage();
                process::exit(0);
            }
            "--in" | "-i" => {
                let val = args.next().ok_or("missing value for --in")?;
                cfg.input_path = PathBuf::from(val);
            }
            "-o" | "--out-dir" => {
                let val = args.next().ok_or("missing value for -o/--out-dir")?;
                cfg.out_dir = PathBuf::from(val);
            }
            "--min-l" => {
                let val = args.next().ok_or("missing value for --min-l")?;
                cfg.min_l = val.parse().map_err(|_| format!("invalid --min-l: {}", val))?;
            }
            "--density" => {
                let val = args.next().ok_or("missing value for --density")?;
                cfg.density = val.parse().map_err(|_| format!("invalid --density: {}", val))?;
            }
            "--k-list" => {
                let val = args.next().ok_or("missing value for --k-list")?;
                let ks: Result<Vec<usize>, _> = val.split(',').map(|s| s.trim().parse()).collect();
                cfg.k_list = ks.map_err(|_| format!("invalid --k-list: {}", val))?;
            }
            "--min-abund" => {
                let val = args.next().ok_or("missing value for --min-abund")?;
                cfg.min_abund = val
                    .parse()
                    .map_err(|_| format!("invalid --min-abund: {}", val))?;
            }
            "--min-contig" => {
                let val = args.next().ok_or("missing value for --min-contig")?;
                cfg.min_contig = val
                    .parse()
                    .map_err(|_| format!("invalid --min-contig: {}", val))?;
            }
            "--threads" | "-t" => {
                let val = args.next().ok_or("missing value for --threads")?;
                cfg.threads = val
                    .parse()
                    .map_err(|_| format!("invalid --threads: {}", val))?;
            }
            "--stats" => {
                let val = args.next().ok_or("missing value for --stats")?;
                stats_path = Some(PathBuf::from(val));
            }
            "--no-heal" => {
                cfg.enable_healing = false;
            }
            other => return Err(format!("unknown argument: {}", other)),
        }
    }

    if cfg.input_path.as_os_str().is_empty() {
        return Err("missing required argument: --in <reads>".to_string());
    }
    if cfg.min_l == 0 || cfg.min_l > 31 {
        return Err("--min-l must be in 1..=31".to_string());
    }
    if !(cfg.density > 0.0 && cfg.density <= 1.0) {
        return Err("--density must be in (0, 1]".to_string());
    }
    if cfg.k_list.is_empty() || cfg.k_list.iter().any(|&k| k < 2) {
        return Err("--k-list must contain integers >= 2".to_string());
    }
    if cfg.threads == 0 {
        cfg.threads = 1;
    }

    Ok((cfg, stats_path))
}

fn main() {
    let (cfg, stats_path) = match parse_args() {
        Ok(v) => v,
        Err(e) => {
            eprintln!("[lr-asm-rs] error: {}", e);
            print_usage();
            process::exit(2);
        }
    };

    let rep = match assemble(&cfg) {
        Ok(r) => r,
        Err(e) => {
            eprintln!("[lr-asm-rs] assembly failed: {}", e);
            process::exit(1);
        }
    };

    if let Some(sp) = stats_path {
        if let Some(parent) = sp.parent() {
            if !parent.as_os_str().is_empty() {
                let _ = fs::create_dir_all(parent);
            }
        }
        let json = format_stats_json(&cfg, &rep);
        if let Err(e) = fs::write(&sp, json) {
            eprintln!("[lr-asm-rs] failed to write stats JSON: {}", e);
            process::exit(1);
        }
    }

    eprintln!(
        "[lr-asm-rs] done in {:.2}s (pass1={:.2}s pass2={:.2}s pass3={:.2}s) | reads={} ({:.2} Mbp) | contigs={} total={} bp N50={} bp max={} bp circular={} gfa_links={}",
        rep.total_secs,
        rep.pass1_secs,
        rep.pass2_secs,
        rep.pass3_secs,
        rep.pass1.num_reads,
        (rep.pass1.total_bp as f64) / 1e6,
        rep.pass3.contigs.len(),
        rep.pass3.total_bp,
        rep.pass3.n50,
        rep.pass3.max_contig,
        rep.pass3.circular_contigs,
        rep.pass3.gfa_links
    );
}
