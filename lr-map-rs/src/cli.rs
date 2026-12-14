//! Presets (`map-ont`, `map-hifi`, `asm5`, `asm10`, `asm20`) and minimap2-compatible CLI parsing.

use std::path::PathBuf;

use crate::align::AlignParams;
use crate::chain::ChainParams;

/// Supported alignment presets matching Li (2018) minimap2 defaults.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Preset {
    MapOnt,
    MapHifi,
    Asm20,
    Asm10,
    Asm5,
}

impl Preset {
    pub fn parse(s: &str) -> Result<Self, String> {
        match s {
            "map-ont" => Ok(Self::MapOnt),
            "map-hifi" | "map-pb" => Ok(Self::MapHifi),
            "asm20" => Ok(Self::Asm20),
            "asm10" => Ok(Self::Asm10),
            "asm5" => Ok(Self::Asm5),
            _ => Err(format!(
                "unknown preset '{}' (expected map-ont, map-hifi, asm20, asm10, asm5)",
                s
            )),
        }
    }

    pub fn name(&self) -> &'static str {
        match self {
            Self::MapOnt => "map-ont",
            Self::MapHifi => "map-hifi",
            Self::Asm20 => "asm20",
            Self::Asm10 => "asm10",
            Self::Asm5 => "asm5",
        }
    }
}

/// Complete mapper configuration resolved from preset + CLI overrides.
#[derive(Clone, Debug)]
pub struct MapConfig {
    pub preset: Preset,
    pub k: usize,
    pub w: usize,
    pub max_occ_frac: f64,
    pub threads: usize,
    pub output_sam: bool,
    pub output_cigar: bool,
    pub chain: ChainParams,
    pub align: AlignParams,
    pub target: PathBuf,
    pub queries: Vec<PathBuf>,
    pub output: Option<PathBuf>,
    pub dump_index: Option<PathBuf>,
    pub index_only: bool,
    pub cmdline: String,
}

impl MapConfig {
    pub fn from_preset(preset: Preset) -> Self {
        match preset {
            Preset::MapOnt => Self {
                preset,
                k: 15,
                w: 10,
                max_occ_frac: 0.0002,
                threads: 1,
                output_sam: false,
                output_cigar: false,
                chain: ChainParams {
                    k: 15,
                    bw: 500,
                    max_dist_x: 5000,
                    max_dist_y: 5000,
                    min_cnt: 3,
                    min_score: 40,
                    lookback_h: 50,
                    max_iter: 500,
                    max_skip: 25,
                    mask_level: 0.5,
                    pri_ratio: 0.8,
                    best_n: 5,
                    emit_secondary: true,
                    chn_pen_gap: 1.0,
                    chn_pen_skip: 0.0,
                },
                align: AlignParams {
                    match_sc: 2,
                    mismatch_pen: 4,
                    gap_open: 4,
                    gap_ext: 2,
                    zdrop: 400,
                    max_band: 500,
                    max_ext_len: 512,
                },
                target: PathBuf::new(),
                queries: Vec::new(),
                output: None,
                dump_index: None,
                index_only: false,
                cmdline: String::new(),
            },
            Preset::MapHifi => Self {
                preset,
                k: 19,
                w: 19,
                max_occ_frac: 0.0002,
                threads: 1,
                output_sam: false,
                output_cigar: false,
                chain: ChainParams {
                    k: 19,
                    bw: 500,
                    max_dist_x: 5000,
                    max_dist_y: 5000,
                    min_cnt: 3,
                    min_score: 40,
                    lookback_h: 50,
                    max_iter: 500,
                    max_skip: 25,
                    mask_level: 0.5,
                    pri_ratio: 0.8,
                    best_n: 5,
                    emit_secondary: true,
                    chn_pen_gap: 1.0,
                    chn_pen_skip: 0.0,
                },
                align: AlignParams {
                    match_sc: 1,
                    mismatch_pen: 4,
                    gap_open: 6,
                    gap_ext: 2,
                    zdrop: 400,
                    max_band: 500,
                    max_ext_len: 512,
                },
                target: PathBuf::new(),
                queries: Vec::new(),
                output: None,
                dump_index: None,
                index_only: false,
                cmdline: String::new(),
            },
            Preset::Asm5 => Self {
                preset,
                k: 19,
                w: 19,
                max_occ_frac: 0.0002,
                threads: 1,
                output_sam: false,
                output_cigar: false,
                chain: ChainParams {
                    k: 19,
                    bw: 10000,
                    max_dist_x: 10000,
                    max_dist_y: 10000,
                    min_cnt: 3,
                    min_score: 40,
                    lookback_h: 50,
                    max_iter: 500,
                    max_skip: 25,
                    mask_level: 0.5,
                    pri_ratio: 0.8,
                    best_n: 5,
                    emit_secondary: true,
                    chn_pen_gap: 1.0,
                    chn_pen_skip: 0.0,
                },
                align: AlignParams {
                    match_sc: 1,
                    mismatch_pen: 19,
                    gap_open: 39,
                    gap_ext: 3,
                    zdrop: 200,
                    max_band: 500,
                    max_ext_len: 512,
                },
                target: PathBuf::new(),
                queries: Vec::new(),
                output: None,
                dump_index: None,
                index_only: false,
                cmdline: String::new(),
            },
            Preset::Asm10 => Self {
                preset,
                k: 19,
                w: 19,
                max_occ_frac: 0.0002,
                threads: 1,
                output_sam: false,
                output_cigar: false,
                chain: ChainParams {
                    k: 19,
                    bw: 10000,
                    max_dist_x: 10000,
                    max_dist_y: 10000,
                    min_cnt: 3,
                    min_score: 40,
                    lookback_h: 50,
                    max_iter: 500,
                    max_skip: 25,
                    mask_level: 0.5,
                    pri_ratio: 0.8,
                    best_n: 5,
                    emit_secondary: true,
                    chn_pen_gap: 1.0,
                    chn_pen_skip: 0.0,
                },
                align: AlignParams {
                    match_sc: 1,
                    mismatch_pen: 9,
                    gap_open: 16,
                    gap_ext: 2,
                    zdrop: 200,
                    max_band: 500,
                    max_ext_len: 512,
                },
                target: PathBuf::new(),
                queries: Vec::new(),
                output: None,
                dump_index: None,
                index_only: false,
                cmdline: String::new(),
            },
            Preset::Asm20 => Self {
                preset,
                k: 19,
                w: 19,
                max_occ_frac: 0.0002,
                threads: 1,
                output_sam: false,
                output_cigar: false,
                chain: ChainParams {
                    k: 19,
                    bw: 10000,
                    max_dist_x: 10000,
                    max_dist_y: 10000,
                    min_cnt: 3,
                    min_score: 40,
                    lookback_h: 50,
                    max_iter: 500,
                    max_skip: 25,
                    mask_level: 0.5,
                    pri_ratio: 0.8,
                    best_n: 5,
                    emit_secondary: true,
                    chn_pen_gap: 1.0,
                    chn_pen_skip: 0.0,
                },
                align: AlignParams {
                    match_sc: 1,
                    mismatch_pen: 4,
                    gap_open: 6,
                    gap_ext: 2,
                    zdrop: 200,
                    max_band: 500,
                    max_ext_len: 512,
                },
                target: PathBuf::new(),
                queries: Vec::new(),
                output: None,
                dump_index: None,
                index_only: false,
                cmdline: String::new(),
            },
        }
    }
}

pub fn print_usage() {
    eprintln!(
        "lr-map-rs {} — pure-Rust minimizer seed-and-chain long-read & contig mapper\n\
         \n\
         USAGE:\n\
           lr-map-rs [OPTIONS] <target.fa|target.lridx> <query.fq|fa[.gz]> [query2 ...]\n\
           lr-map-rs index [OPTIONS] -d <out.lridx> <target.fa[.gz]>\n\
         \n\
         OPTIONS:\n\
           -x <STR>            Preset: map-ont (default), map-hifi, asm5, asm10, asm20\n\
                                 map-ont : k=15 w=10 A=2 B=4  O=4  E=2 z=400\n\
                                 map-hifi: k=19 w=19 A=1 B=4  O=6  E=2 z=400\n\
                                 asm5    : k=19 w=19 A=1 B=19 O=39 E=3 z=200\n\
                                 asm10   : k=19 w=19 A=1 B=9  O=16 E=2 z=200\n\
                                 asm20   : k=19 w=19 A=1 B=4  O=6  E=2 z=200\n\
           -a                  Output SAM format (with CIGAR and @HD/@SQ/@PG headers)\n\
           -c, --cigar         Compute base-level CIGAR and NM/ms/AS/nn/de/rl tags in PAF output\n\
           -t, --threads <INT> Number of worker threads [1]\n\
           -d <FILE>           Save built minimizer index to .lridx file\n\
           -o <FILE>           Write alignments to FILE [stdout]\n\
           -k <INT>            Minimizer k-mer length [preset]\n\
           -w <INT>            Minimizer window size [preset]\n\
           -f <FLOAT>          Filter top fraction of frequent minimizers [0.0002]\n\
           -n <INT>            Min number of anchors per chain [3]\n\
           -m <INT>            Min chaining score [40]\n\
           -N <INT>            Max secondary alignments per primary [5]\n\
           -p <FLOAT>          Min secondary-to-primary score ratio [0.8]\n\
           --secondary=yes|no  Emit secondary alignments [yes]\n\
           --split-prefix <S>  Accepted for drop-in minimap2 CLI compatibility\n\
           -h, --help          Show this help message\n\
           -V, --version       Show version",
        env!("CARGO_PKG_VERSION")
    );
}

/// Parses command-line arguments (including `index` subcommand and combined `-ax` flags).
pub fn parse_args(args: &[String]) -> Result<Option<MapConfig>, String> {
    if args.len() <= 1 {
        print_usage();
        return Ok(None);
    }

    let cmdline = args.join(" ");
    let mut idx = 1usize;
    let mut index_subcmd = false;
    if args[idx] == "index" {
        index_subcmd = true;
        idx += 1;
    }

    // First pass: detect `-x` preset so overrides can be applied cleanly regardless of arg order.
    let mut preset = Preset::MapOnt;
    {
        let mut i = idx;
        while i < args.len() {
            let a = &args[i];
            if a == "-h" || a == "--help" {
                print_usage();
                return Ok(None);
            }
            if a == "-V" || a == "--version" {
                println!("lr-map-rs {}", env!("CARGO_PKG_VERSION"));
                return Ok(None);
            }
            if a == "-x" || a == "-ax" || a == "-cx" {
                if i + 1 >= args.len() {
                    return Err(format!("missing argument for {}", a));
                }
                preset = Preset::parse(&args[i + 1])?;
                i += 2;
                continue;
            }
            if let Some(val) = a.strip_prefix("-x") {
                if !val.is_empty() {
                    preset = Preset::parse(val)?;
                }
            } else if let Some(val) = a.strip_prefix("-ax") {
                if !val.is_empty() {
                    preset = Preset::parse(val)?;
                }
            }
            i += 1;
        }
    }

    let mut cfg = MapConfig::from_preset(preset);
    cfg.cmdline = cmdline;
    cfg.index_only = index_subcmd;

    let mut positionals: Vec<PathBuf> = Vec::new();
    let mut i = idx;
    while i < args.len() {
        let a = args[i].as_str();
        match a {
            "-x" => {
                i += 2; // handled in preset pass
            }
            "-ax" => {
                cfg.output_sam = true;
                cfg.output_cigar = true;
                i += 2;
            }
            "-cx" => {
                cfg.output_cigar = true;
                i += 2;
            }
            "-a" => {
                cfg.output_sam = true;
                cfg.output_cigar = true;
                i += 1;
            }
            "-c" | "--cigar" => {
                cfg.output_cigar = true;
                i += 1;
            }
            "-t" | "--threads" => {
                let v = next_val(args, &mut i, a)?;
                cfg.threads = v
                    .parse::<usize>()
                    .map_err(|_| format!("invalid thread count '{}'", v))?
                    .max(1);
            }
            "-d" => {
                let v = next_val(args, &mut i, a)?;
                cfg.dump_index = Some(PathBuf::from(v));
            }
            "-o" | "--output" => {
                let v = next_val(args, &mut i, a)?;
                cfg.output = Some(PathBuf::from(v));
            }
            "-k" => {
                let v = next_val(args, &mut i, a)?;
                let k = v
                    .parse::<usize>()
                    .map_err(|_| format!("invalid k '{}'", v))?;
                if !(4..=31).contains(&k) {
                    return Err(format!("k must be in 4..=31, got {}", k));
                }
                cfg.k = k;
                cfg.chain.k = k;
            }
            "-w" => {
                let v = next_val(args, &mut i, a)?;
                let w = v
                    .parse::<usize>()
                    .map_err(|_| format!("invalid w '{}'", v))?;
                if w == 0 {
                    return Err("w must be >= 1".to_string());
                }
                cfg.w = w;
            }
            "-f" => {
                let v = next_val(args, &mut i, a)?;
                cfg.max_occ_frac = v
                    .parse::<f64>()
                    .map_err(|_| format!("invalid -f '{}'", v))?;
            }
            "-n" | "--min-cnt" => {
                let v = next_val(args, &mut i, a)?;
                cfg.chain.min_cnt = v
                    .parse::<usize>()
                    .map_err(|_| format!("invalid -n '{}'", v))?;
            }
            "-m" | "-s" | "--min-chain-score" => {
                let v = next_val(args, &mut i, a)?;
                cfg.chain.min_score = v
                    .parse::<i32>()
                    .map_err(|_| format!("invalid chain score '{}'", v))?;
            }
            "-N" => {
                let v = next_val(args, &mut i, a)?;
                cfg.chain.best_n = v
                    .parse::<usize>()
                    .map_err(|_| format!("invalid -N '{}'", v))?;
            }
            "-p" => {
                let v = next_val(args, &mut i, a)?;
                cfg.chain.pri_ratio = v
                    .parse::<f64>()
                    .map_err(|_| format!("invalid -p '{}'", v))?;
            }
            "--split-prefix" => {
                let _ = next_val(args, &mut i, a)?;
            }
            "--secondary=no" => {
                cfg.chain.emit_secondary = false;
                i += 1;
            }
            "--secondary=yes" => {
                cfg.chain.emit_secondary = true;
                i += 1;
            }
            _ if a.starts_with("-x") => {
                i += 1;
            }
            _ if a.starts_with("-ax") => {
                cfg.output_sam = true;
                cfg.output_cigar = true;
                i += 1;
            }
            _ if a.starts_with("-t") && a.len() > 2 => {
                let v = &a[2..];
                cfg.threads = v
                    .parse::<usize>()
                    .map_err(|_| format!("invalid thread count '{}'", v))?
                    .max(1);
                i += 1;
            }
            _ if a.starts_with("--threads=") => {
                let v = &a["--threads=".len()..];
                cfg.threads = v
                    .parse::<usize>()
                    .map_err(|_| format!("invalid thread count '{}'", v))?
                    .max(1);
                i += 1;
            }
            _ if a.starts_with("--split-prefix=") => {
                i += 1;
            }
            _ if a.starts_with('-') && a != "-" => {
                return Err(format!("unrecognized option '{}'", a));
            }
            _ => {
                positionals.push(PathBuf::from(a));
                i += 1;
            }
        }
    }

    if positionals.is_empty() {
        return Err("missing target reference FASTA or .lridx".to_string());
    }
    cfg.target = positionals.remove(0);
    cfg.queries = positionals;

    if cfg.index_only && cfg.dump_index.is_none() {
        return Err("index subcommand requires -d <out.lridx>".to_string());
    }
    if !cfg.index_only && cfg.dump_index.is_none() && cfg.queries.is_empty() {
        return Err("missing query FASTQ/FASTA file (or pass -d <out.lridx> to build an index)".to_string());
    }

    Ok(Some(cfg))
}

fn next_val<'a>(args: &'a [String], i: &mut usize, flag: &str) -> Result<&'a str, String> {
    if *i + 1 >= args.len() {
        return Err(format!("missing argument for {}", flag));
    }
    let v = args[*i + 1].as_str();
    *i += 2;
    Ok(v)
}
