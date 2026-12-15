use std::env;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Mode {
    Norm,
    Correct,
    Assemble,
}

impl Mode {
    pub fn as_str(&self) -> &'static str {
        match self {
            Mode::Norm => "norm",
            Mode::Correct => "correct",
            Mode::Assemble => "assemble",
        }
    }
}

#[derive(Debug, Clone)]
pub struct Config {
    pub mode: Mode,
    pub in1: Vec<String>,
    pub in2: Vec<String>,
    pub out1: Option<String>,
    pub out2: Option<String>,
    pub hist: Option<String>,
    pub peaks: Option<String>,
    pub k: usize,
    pub target: u32,
    pub min_depth: u32,
    pub min_kmers: usize,
    pub percentile: f64,
    pub remove_dup_kmers: bool,
    pub use_lower_depth: bool,
    pub min_solid: u32,
    pub min_solid_explicit: bool,
    pub err_ratio: f64,
    pub min_contig: usize,
    pub tip_len: Option<usize>,
    pub max_bubble_len: Option<usize>,
    pub mem_mb: usize,
    pub threads: usize,
    pub seed: u64,
    pub ecc: bool,
    pub prefilter: bool,
    pub interleaved: Option<bool>,
    pub min_qual: u8,
    pub overwrite: bool,
    pub compress_level: u32,
    pub quiet: bool,
}

impl Default for Config {
    fn default() -> Self {
        Self {
            mode: Mode::Norm,
            in1: Vec::new(),
            in2: Vec::new(),
            out1: None,
            out2: None,
            hist: None,
            peaks: None,
            k: 31,
            target: 100,
            min_depth: 2,
            min_kmers: 15,
            percentile: 54.0,
            remove_dup_kmers: true,
            use_lower_depth: true,
            min_solid: 4,
            min_solid_explicit: false,
            err_ratio: 4.0,
            min_contig: 200,
            tip_len: None,
            max_bubble_len: None,
            mem_mb: 512,
            threads: 2,
            seed: 0x9E37_79B9_7F4A_7C15,
            ecc: false,
            prefilter: true,
            interleaved: None,
            min_qual: 0,
            overwrite: true,
            compress_level: 1,
            quiet: false,
        }
    }
}

pub fn print_usage() {
    eprintln!(
        "\
bbnorm-rs 0.1.0 - Pure-Rust k-mer coverage normalization, error correction, and unitig assembly

USAGE:
  bbnorm-rs [norm|correct|assemble] [OPTIONS | BBTools key=value flags]

MODES:
  norm        Digital k-mer coverage normalization (bbnorm.sh essence)
  correct     K-mer spectrum error correction (tadpole.sh mode=correct / bbnorm ecc=t)
  assemble    Exact solid-kmer de Bruijn unitig assembly (tadpole.sh mode=contig)

COMMON OPTIONS (both --flag val and BBTools key=value forms accepted):
  in=<file[,file...]>  / --in      Input FASTQ/FASTA (.gz supported; comma-separated list)
  in2=<file[,file...]> / --in2     Optional R2 mate input file(s)
  out=<file>           / --out     Output FASTQ (.gz supported) or FASTA (assemble)
  out2=<file>          / --out2    Optional R2 mate output file
  k=<int>              / -k        K-mer length (1..=127, default 31)
  mem=<mb>             / --mem-mb  Count-Min Sketch RAM ceiling in MB (default 512)
  t=<int>              / --threads Worker threads (default 2)
  seed=<u64>           / --seed    Deterministic PRNG seed
  interleaved=t|f      / --interleaved  Force interleaved paired-end or single-end mode
  minq=<u8>            / --min-qual     Minimum Phred quality for k-mer counting (default 0)
  compresslevel=<1-9>              Gzip compression level (default 1)
  ow=t|f                           Overwrite existing outputs (default t)

NORM OPTIONS:
  target=<u32>         / --target       Target k-mer coverage depth (default 100)
  min=<u32> / mindepth=<u32>            Drop read pairs below median depth (default 2)
  hist=<file>          / --hist         Write k-mer depth histogram TSV
  peaks=<file>         / --peaks        Write k-mer depth peaks summary
  ecc=t|f                               Also error-correct reads during normalization

CORRECT OPTIONS:
  mode=correct / ecc                    Select error correction mode
  minsolid=<u32>       / --min-solid    Minimum depth for solid k-mers (default 4)
  ratio=<f64>          / --err-ratio    Required solid/error depth ratio (default 4.0)

ASSEMBLE OPTIONS:
  mode=contig / mode=assemble           Select unitig assembly mode
  minsolid=<u32>       / --min-solid    Minimum exact k-mer count (default 2)
  mincontig=<usize>    / --min-contig   Minimum emitted contig length in bp (default 200)
  tiplen=<usize>                        Maximum dead-end tip length to clip
  bubblelen=<usize>                     Maximum simple bubble branch length to pop
  prefilter=t|f                         Use CMS prefilter before exact graph (default t)"
    );
}

fn parse_bool(val: &str) -> Result<bool, String> {
    match val.to_ascii_lowercase().as_str() {
        "t" | "true" | "1" | "yes" | "y" => Ok(true),
        "f" | "false" | "0" | "no" | "n" => Ok(false),
        _ => Err(format!("Invalid boolean value: '{val}'")),
    }
}

fn split_csv(val: &str) -> Vec<String> {
    val.split(',')
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(ToOwned::to_owned)
        .collect()
}

fn parse_mem_mb(val: &str) -> Result<usize, String> {
    let lower = val.trim().to_ascii_lowercase();
    if let Some(gb) = lower.strip_suffix('g') {
        let n: f64 = gb
            .parse()
            .map_err(|_| format!("Invalid memory size: '{val}'"))?;
        Ok((n * 1024.0).round().max(1.0) as usize)
    } else if let Some(mb) = lower.strip_suffix('m') {
        let n: f64 = mb
            .parse()
            .map_err(|_| format!("Invalid memory size: '{val}'"))?;
        Ok(n.round().max(1.0) as usize)
    } else {
        let n: usize = lower
            .parse()
            .map_err(|_| format!("Invalid memory size (MB): '{val}'"))?;
        Ok(n.max(1))
    }
}

pub fn parse_args() -> Result<Config, String> {
    let args: Vec<String> = env::args().skip(1).collect();
    parse_args_from(&args)
}

pub fn parse_args_from(args: &[String]) -> Result<Config, String> {
    if args.is_empty() {
        print_usage();
        return Err("No arguments provided".to_string());
    }

    let mut cfg = Config::default();
    let mut mode_explicit = false;
    let mut target_explicit = false;
    let mut min_depth_explicit = false;
    let mut i = 0;

    // Optional leading subcommand
    match args[0].as_str() {
        "norm" | "normalize" => {
            cfg.mode = Mode::Norm;
            mode_explicit = true;
            i = 1;
        }
        "correct" | "ecc" => {
            cfg.mode = Mode::Correct;
            cfg.ecc = true;
            mode_explicit = true;
            i = 1;
        }
        "assemble" | "contig" | "tadpole" => {
            cfg.mode = Mode::Assemble;
            mode_explicit = true;
            i = 1;
        }
        "-h" | "--help" | "help" => {
            print_usage();
            std::process::exit(0);
        }
        "-V" | "--version" => {
            println!("bbnorm-rs 0.1.0");
            std::process::exit(0);
        }
        _ => {}
    }

    while i < args.len() {
        let arg = &args[i];
        if arg == "-h" || arg == "--help" {
            print_usage();
            std::process::exit(0);
        }
        if arg == "-V" || arg == "--version" {
            println!("bbnorm-rs 0.1.0");
            std::process::exit(0);
        }

        // Ignore JVM memory flags from BBTools scripts, optionally honoring cap
        if let Some(xmx) = arg.strip_prefix("-Xmx") {
            if let Ok(mb) = parse_mem_mb(xmx) {
                cfg.mem_mb = mb;
            }
            i += 1;
            continue;
        }

        // Bare BBTools flags
        match arg.as_str() {
            "ecc" => {
                cfg.ecc = true;
                i += 1;
                continue;
            }
            "ordered" | "ow" => {
                cfg.overwrite = true;
                i += 1;
                continue;
            }
            "interleaved" | "int" => {
                cfg.interleaved = Some(true);
                i += 1;
                continue;
            }
            "prefilter" => {
                cfg.prefilter = true;
                i += 1;
                continue;
            }
            "-q" | "--quiet" | "quiet" => {
                cfg.quiet = true;
                i += 1;
                continue;
            }
            _ => {}
        }

        // Standard --flag value or -k value forms
        if arg.starts_with('-') && !arg.contains('=') {
            let next_val = |idx: &mut usize| -> Result<String, String> {
                *idx += 1;
                args.get(*idx)
                    .cloned()
                    .ok_or_else(|| format!("Missing value for option '{arg}'"))
            };
            match arg.as_str() {
                "-i" | "--in" | "--in1" => {
                    cfg.in1.extend(split_csv(&next_val(&mut i)?));
                }
                "--in2" => {
                    cfg.in2.extend(split_csv(&next_val(&mut i)?));
                }
                "-o" | "--out" | "--out1" => {
                    cfg.out1 = Some(next_val(&mut i)?);
                }
                "--out2" => {
                    cfg.out2 = Some(next_val(&mut i)?);
                }
                "--hist" => {
                    cfg.hist = Some(next_val(&mut i)?);
                }
                "--peaks" => {
                    cfg.peaks = Some(next_val(&mut i)?);
                }
                "-k" | "--kmer" => {
                    cfg.k = next_val(&mut i)?
                        .parse()
                        .map_err(|_| "Invalid k value".to_string())?;
                }
                "--target" => {
                    cfg.target = next_val(&mut i)?
                        .parse()
                        .map_err(|_| "Invalid target value".to_string())?;
                    target_explicit = true;
                }
                "--min" | "--min-depth" | "--mindepth" => {
                    cfg.min_depth = next_val(&mut i)?
                        .parse()
                        .map_err(|_| "Invalid min-depth value".to_string())?;
                    min_depth_explicit = true;
                }
                "--min-solid" | "--minsolid" => {
                    cfg.min_solid = next_val(&mut i)?
                        .parse()
                        .map_err(|_| "Invalid min-solid value".to_string())?;
                    cfg.min_solid_explicit = true;
                }
                "--err-ratio" | "--ratio" => {
                    cfg.err_ratio = next_val(&mut i)?
                        .parse()
                        .map_err(|_| "Invalid ratio value".to_string())?;
                }
                "--min-contig" | "--mincontig" | "--min-len" => {
                    cfg.min_contig = next_val(&mut i)?
                        .parse()
                        .map_err(|_| "Invalid min-contig value".to_string())?;
                }
                "--tip-len" | "--tiplen" => {
                    cfg.tip_len = Some(
                        next_val(&mut i)?
                            .parse()
                            .map_err(|_| "Invalid tip-len value".to_string())?,
                    );
                }
                "--bubble-len" | "--bubblelen" => {
                    cfg.max_bubble_len = Some(
                        next_val(&mut i)?
                            .parse()
                            .map_err(|_| "Invalid bubble-len value".to_string())?,
                    );
                }
                "--mem-mb" | "--mem" => {
                    cfg.mem_mb = parse_mem_mb(&next_val(&mut i)?)?;
                }
                "-t" | "--threads" => {
                    cfg.threads = next_val(&mut i)?
                        .parse()
                        .map_err(|_| "Invalid threads value".to_string())?;
                }
                "--seed" => {
                    cfg.seed = next_val(&mut i)?
                        .parse()
                        .map_err(|_| "Invalid seed value".to_string())?;
                }
                "--min-qual" | "--minq" => {
                    cfg.min_qual = next_val(&mut i)?
                        .parse()
                        .map_err(|_| "Invalid min-qual value".to_string())?;
                }
                "--interleaved" => {
                    cfg.interleaved = Some(true);
                }
                "--single-end" => {
                    cfg.interleaved = Some(false);
                }
                "--ecc" => {
                    cfg.ecc = true;
                }
                "--no-prefilter" => {
                    cfg.prefilter = false;
                }
                "--compress-level" => {
                    cfg.compress_level = next_val(&mut i)?
                        .parse()
                        .map_err(|_| "Invalid compress-level value".to_string())?;
                }
                _ => return Err(format!("Unknown option: '{arg}'")),
            }
            i += 1;
            continue;
        }

        // BBTools key=value or --key=value
        if let Some((raw_k, raw_v)) = arg.split_once('=') {
            let key = raw_k.trim_start_matches('-').to_ascii_lowercase();
            let val = raw_v;
            match key.as_str() {
                "mode" => {
                    match val.to_ascii_lowercase().as_str() {
                        "norm" | "normalize" => cfg.mode = Mode::Norm,
                        "correct" | "ecc" => {
                            cfg.mode = Mode::Correct;
                            cfg.ecc = true;
                        }
                        "contig" | "contigs" | "assemble" | "unitig" => cfg.mode = Mode::Assemble,
                        _ => return Err(format!("Unknown mode: '{val}'")),
                    }
                    mode_explicit = true;
                }
                "in" | "in1" => {
                    cfg.in1.extend(split_csv(val));
                }
                "in2" => {
                    cfg.in2.extend(split_csv(val));
                }
                "out" | "out1" => {
                    cfg.out1 = Some(val.to_string());
                }
                "out2" => {
                    cfg.out2 = Some(val.to_string());
                }
                "hist" | "khist" => {
                    cfg.hist = Some(val.to_string());
                }
                "peaks" => {
                    cfg.peaks = Some(val.to_string());
                }
                "k" | "kmer" => {
                    cfg.k = val.parse().map_err(|_| format!("Invalid k='{val}'"))?;
                }
                "target" => {
                    cfg.target = val
                        .parse()
                        .map_err(|_| format!("Invalid target='{val}'"))?;
                    target_explicit = true;
                }
                "min" | "mindepth" | "min-depth" => {
                    cfg.min_depth = val
                        .parse()
                        .map_err(|_| format!("Invalid mindepth='{val}'"))?;
                    min_depth_explicit = true;
                }
                "minkmers" | "minkmersovermindepth" | "mingoodkmersperread" | "mgkpr" => {
                    cfg.min_kmers = val
                        .parse::<usize>()
                        .map_err(|_| format!("Invalid minkmers='{val}'"))?
                        .max(1);
                }
                "dp" | "percentile" | "depthpercentile" => {
                    let mut p: f64 = val
                        .parse()
                        .map_err(|_| format!("Invalid percentile='{val}'"))?;
                    if p > 0.0 && p <= 1.0 {
                        p *= 100.0;
                    }
                    if !(0.0..=100.0).contains(&p) {
                        return Err(format!("percentile must be in 0..=100, got '{val}'"));
                    }
                    cfg.percentile = p;
                }
                "rdk" | "removeduplicatekmers" => {
                    cfg.remove_dup_kmers = parse_bool(val)?;
                }
                "uld" | "uselowerdepth" => {
                    cfg.use_lower_depth = parse_bool(val)?;
                }
                "minsolid" | "min-solid" | "mincount" | "mincountseed" => {
                    cfg.min_solid = val
                        .parse()
                        .map_err(|_| format!("Invalid minsolid='{val}'"))?;
                    cfg.min_solid_explicit = true;
                }
                "ratio" | "errratio" | "err-ratio" => {
                    cfg.err_ratio = val.parse().map_err(|_| format!("Invalid ratio='{val}'"))?;
                }
                "mincontig" | "min-contig" | "minlen" | "min-len" => {
                    cfg.min_contig = val
                        .parse()
                        .map_err(|_| format!("Invalid mincontig='{val}'"))?;
                }
                "tiplen" | "tip-len" => {
                    cfg.tip_len = Some(
                        val.parse()
                            .map_err(|_| format!("Invalid tiplen='{val}'"))?,
                    );
                }
                "bubblelen" | "bubble-len" => {
                    cfg.max_bubble_len = Some(
                        val.parse()
                            .map_err(|_| format!("Invalid bubblelen='{val}'"))?,
                    );
                }
                "mem" | "mem-mb" | "memmb" => {
                    cfg.mem_mb = parse_mem_mb(val)?;
                }
                "t" | "threads" => {
                    cfg.threads = val.parse().map_err(|_| format!("Invalid t='{val}'"))?;
                }
                "seed" => {
                    cfg.seed = val.parse().map_err(|_| format!("Invalid seed='{val}'"))?;
                }
                "ecc" => {
                    cfg.ecc = parse_bool(val)?;
                }
                "prefilter" => {
                    if let Ok(b) = parse_bool(val) {
                        cfg.prefilter = b;
                    } else if let Ok(n) = val.parse::<u32>() {
                        cfg.prefilter = n > 0;
                        if !cfg.min_solid_explicit && n >= 2 {
                            cfg.min_solid = n;
                        }
                    } else {
                        return Err(format!("Invalid prefilter='{val}'"));
                    }
                }
                "interleaved" | "int" => {
                    cfg.interleaved = Some(parse_bool(val)?);
                }
                "minq" | "min-qual" | "minqual" => {
                    cfg.min_qual = val.parse().map_err(|_| format!("Invalid minq='{val}'"))?;
                }
                "ow" | "overwrite" => {
                    cfg.overwrite = parse_bool(val)?;
                }
                "compresslevel" | "zl" => {
                    cfg.compress_level = val
                        .parse()
                        .map_err(|_| format!("Invalid compresslevel='{val}'"))?;
                }
                "quiet" => {
                    cfg.quiet = parse_bool(val)?;
                }
                // Accepted BBTools compatibility flags that are no-ops or always enabled
                "ordered" | "prepasses" | "passes" | "max" | "maxdepth" | "bits" | "hashes" => {}
                _ => return Err(format!("Unknown parameter: '{arg}'")),
            }
            i += 1;
            continue;
        }

        return Err(format!("Unexpected argument: '{arg}'"));
    }

    // Infer Correct mode if user wrote BBTools `tadpole.sh ecc in=... out=...` without `target=`
    if !mode_explicit && cfg.ecc && !target_explicit && !min_depth_explicit {
        cfg.mode = Mode::Correct;
    }

    // Default min_solid for Assemble is 2 unless overridden
    if cfg.mode == Mode::Assemble && !cfg.min_solid_explicit {
        cfg.min_solid = 2;
    }

    if cfg.k == 0 || cfg.k > 127 {
        return Err(format!("k must be in 1..=127, got {}", cfg.k));
    }
    if cfg.threads == 0 {
        cfg.threads = 1;
    }
    if cfg.in1.is_empty() {
        return Err("Missing required input: in=<file> (or --in <file>)".to_string());
    }
    if !cfg.in2.is_empty() && cfg.in2.len() != cfg.in1.len() {
        return Err(format!(
            "Mismatched in1 ({}) and in2 ({}) file counts",
            cfg.in1.len(),
            cfg.in2.len()
        ));
    }
    if cfg.out1.is_none() && cfg.hist.is_none() && cfg.peaks.is_none() {
        return Err("Missing required output: out=<file> (or --out <file>)".to_string());
    }
    if cfg.compress_level == 0 || cfg.compress_level > 9 {
        return Err(format!(
            "compresslevel must be 1..=9, got {}",
            cfg.compress_level
        ));
    }

    Ok(cfg)
}
