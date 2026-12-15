//! Command-line interface parser compatible with QUAST and metaQUAST flags.

use std::path::PathBuf;

use crate::seq::stem_label;

/// Parsed configuration for a `quast-rs` run.
#[derive(Clone, Debug)]
pub struct Config {
    pub assemblies: Vec<PathBuf>,
    pub labels: Vec<String>,
    pub references: Vec<PathBuf>,
    pub refs_dir: Option<PathBuf>,
    pub output_dir: PathBuf,
    pub min_contig: usize,
    pub threads: usize,
    pub min_alignment: usize,
    pub min_identity: f64,
    pub min_identity_explicit: bool,
    pub circular: bool,
    pub extensive_mis_size: usize,
    pub local_mis_size: usize,
    pub svg_path: Option<PathBuf>,
    pub k: usize,
    pub w: usize,
}

impl Config {
    /// Returns the runtime minimum identity threshold: explicit `--min-identity` always wins,
    /// otherwise metaQUAST multi-species mode defaults to `90.0` and single-reference mode uses
    /// `self.min_identity` (`95.0`).
    pub fn effective_min_identity(&self, is_metaquast: bool) -> f64 {
        if self.min_identity_explicit {
            self.min_identity
        } else if is_metaquast {
            90.0
        } else {
            self.min_identity
        }
    }
}

impl Default for Config {
    fn default() -> Self {
        Self {
            assemblies: Vec::new(),
            labels: Vec::new(),
            references: Vec::new(),
            refs_dir: None,
            output_dir: PathBuf::from("quast_results"),
            min_contig: 500,
            threads: 1,
            min_alignment: 65,
            min_identity: 95.0,
            min_identity_explicit: false,
            circular: true,
            extensive_mis_size: 1000,
            local_mis_size: 85,
            svg_path: None,
            k: 15,
            w: 8,
        }
    }
}

pub const VERSION: &str = env!("CARGO_PKG_VERSION");

pub fn usage() -> &'static str {
    "quast-rs - Zero-dependency pure-Rust QUAST & metaQUAST assembly evaluator\n\
     \n\
     USAGE:\n\
       quast-rs [OPTIONS] <asm1.fa[.gz]> [asm2.fa[.gz] ...]\n\
     \n\
     OPTIONS:\n\
       -r, --reference <FILE>          Reference FASTA[.gz] (repeatable or comma-separated)\n\
       -R, --refs-dir <DIR>            Directory of species reference FASTA[.gz] files (metaQUAST)\n\
       -o, --output-dir <DIR>          Output directory [default: quast_results]\n\
       -m, --min-contig <INT>          Minimum contig length [default: 500]\n\
       -l, --labels <A,B,...>          Comma-separated assembly labels\n\
       -t, --threads <INT>             Number of worker threads [default: 1]\n\
       --min-alignment <INT>           Minimum alignment length in bp [default: 65]\n\
       --min-identity <FLOAT>          Minimum alignment identity %% [default: 95.0; 90.0 in metaQUAST]\n\
       --eukaryote, --linear           Disable circular reference origin wraparound handling\n\
       --circular                      Enable circular reference origin wraparound [default]\n\
       --extensive-mis-size <INT>      Extensive misassembly gap/overlap threshold [default: 1000]\n\
       --local-mis-size <INT>          Local misassembly minimum gap/overlap [default: 85]\n\
       --svg <FILE>                    Output path for standalone inline SVG chart\n\
       -k <INT>                        Minimizer k-mer size (11..25) [default: 15]\n\
       -w <INT>                        Minimizer window size (1..25) [default: 8]\n\
       -h, --help                      Print this help message\n\
       -v, --version                   Print version\n"
}

/// Parses command-line arguments into a validated `Config`.
pub fn parse_args<I: IntoIterator<Item = String>>(iter: I) -> Result<Option<Config>, String> {
    let args: Vec<String> = iter.into_iter().collect();
    if args.len() <= 1 {
        return Err(usage().to_string());
    }

    let mut cfg = Config::default();
    let mut labels_opt: Option<Vec<String>> = None;
    let mut i = 1usize;

    while i < args.len() {
        let arg = &args[i];
        match arg.as_str() {
            "-h" | "--help" => {
                print!("{}", usage());
                return Ok(None);
            }
            "-v" | "--version" => {
                println!("quast-rs {}", VERSION);
                return Ok(None);
            }
            "-r" | "--reference" => {
                i += 1;
                let val = args.get(i).ok_or("missing value for -r/--reference")?;
                for part in val.split(',') {
                    let p = part.trim();
                    if !p.is_empty() {
                        cfg.references.push(PathBuf::from(p));
                    }
                }
            }
            "-R" | "--refs-dir" => {
                i += 1;
                let val = args.get(i).ok_or("missing value for -R/--refs-dir")?;
                cfg.refs_dir = Some(PathBuf::from(val));
            }
            "-o" | "--output-dir" => {
                i += 1;
                let val = args.get(i).ok_or("missing value for -o/--output-dir")?;
                cfg.output_dir = PathBuf::from(val);
            }
            "-m" | "--min-contig" => {
                i += 1;
                let val = args.get(i).ok_or("missing value for -m/--min-contig")?;
                cfg.min_contig = val
                    .parse::<usize>()
                    .map_err(|_| format!("invalid --min-contig value: {}", val))?;
            }
            "-l" | "--labels" => {
                i += 1;
                let val = args.get(i).ok_or("missing value for -l/--labels")?;
                let parsed: Vec<String> = val.split(',').map(|s| s.trim().to_string()).collect();
                labels_opt = Some(parsed);
            }
            "-t" | "--threads" => {
                i += 1;
                let val = args.get(i).ok_or("missing value for -t/--threads")?;
                cfg.threads = val
                    .parse::<usize>()
                    .map_err(|_| format!("invalid --threads value: {}", val))?
                    .max(1);
            }
            "--min-alignment" => {
                i += 1;
                let val = args.get(i).ok_or("missing value for --min-alignment")?;
                cfg.min_alignment = val
                    .parse::<usize>()
                    .map_err(|_| format!("invalid --min-alignment value: {}", val))?;
            }
            "--min-identity" => {
                i += 1;
                let val = args.get(i).ok_or("missing value for --min-identity")?;
                cfg.min_identity = val
                    .parse::<f64>()
                    .map_err(|_| format!("invalid --min-identity value: {}", val))?;
                cfg.min_identity_explicit = true;
            }
            "--eukaryote" | "-e" | "--linear" => {
                cfg.circular = false;
            }
            "--circular" => {
                cfg.circular = true;
            }
            "--extensive-mis-size" => {
                i += 1;
                let val = args
                    .get(i)
                    .ok_or("missing value for --extensive-mis-size")?;
                cfg.extensive_mis_size = val
                    .parse::<usize>()
                    .map_err(|_| format!("invalid --extensive-mis-size value: {}", val))?;
            }
            "--local-mis-size" => {
                i += 1;
                let val = args.get(i).ok_or("missing value for --local-mis-size")?;
                cfg.local_mis_size = val
                    .parse::<usize>()
                    .map_err(|_| format!("invalid --local-mis-size value: {}", val))?;
            }
            "--svg" => {
                i += 1;
                let val = args.get(i).ok_or("missing value for --svg")?;
                cfg.svg_path = Some(PathBuf::from(val));
            }
            "-k" => {
                i += 1;
                let val = args.get(i).ok_or("missing value for -k")?;
                cfg.k = val
                    .parse::<usize>()
                    .map_err(|_| format!("invalid -k value: {}", val))?;
                if !(11..=25).contains(&cfg.k) {
                    return Err(format!("-k must be in 11..=25, got {}", cfg.k));
                }
            }
            "-w" => {
                i += 1;
                let val = args.get(i).ok_or("missing value for -w")?;
                cfg.w = val
                    .parse::<usize>()
                    .map_err(|_| format!("invalid -w value: {}", val))?;
                if !(1..=25).contains(&cfg.w) {
                    return Err(format!("-w must be in 1..=25, got {}", cfg.w));
                }
            }
            s if s.starts_with("--") && s.contains('=') => {
                let (flag, val) = s.split_once('=').unwrap();
                match flag {
                    "--reference" => {
                        for part in val.split(',') {
                            let p = part.trim();
                            if !p.is_empty() {
                                cfg.references.push(PathBuf::from(p));
                            }
                        }
                    }
                    "--refs-dir" => cfg.refs_dir = Some(PathBuf::from(val)),
                    "--output-dir" => cfg.output_dir = PathBuf::from(val),
                    "--min-contig" => {
                        cfg.min_contig = val
                            .parse()
                            .map_err(|_| format!("invalid --min-contig value: {}", val))?;
                    }
                    "--labels" => {
                        labels_opt = Some(val.split(',').map(|x| x.trim().to_string()).collect());
                    }
                    "--threads" => {
                        cfg.threads = val
                            .parse::<usize>()
                            .map_err(|_| format!("invalid --threads value: {}", val))?
                            .max(1);
                    }
                    "--min-alignment" => {
                        cfg.min_alignment = val
                            .parse()
                            .map_err(|_| format!("invalid --min-alignment value: {}", val))?;
                    }
                    "--min-identity" => {
                        cfg.min_identity = val
                            .parse()
                            .map_err(|_| format!("invalid --min-identity value: {}", val))?;
                        cfg.min_identity_explicit = true;
                    }
                    "--extensive-mis-size" => {
                        cfg.extensive_mis_size = val
                            .parse()
                            .map_err(|_| format!("invalid --extensive-mis-size value: {}", val))?;
                    }
                    "--local-mis-size" => {
                        cfg.local_mis_size = val
                            .parse()
                            .map_err(|_| format!("invalid --local-mis-size value: {}", val))?;
                    }
                    "--svg" => cfg.svg_path = Some(PathBuf::from(val)),
                    _ => return Err(format!("unknown option: {}", flag)),
                }
            }
            s if s.starts_with('-') && s.len() > 1 => {
                return Err(format!("unknown option: {}", s));
            }
            _ => {
                cfg.assemblies.push(PathBuf::from(arg));
            }
        }
        i += 1;
    }

    if cfg.assemblies.is_empty() {
        return Err("at least one assembly FASTA file is required".to_string());
    }

    if let Some(labels) = labels_opt {
        if labels.len() != cfg.assemblies.len() {
            return Err(format!(
                "--labels count ({}) does not match assembly count ({})",
                labels.len(),
                cfg.assemblies.len()
            ));
        }
        cfg.labels = labels;
    } else {
        cfg.labels = assign_default_labels(&cfg.assemblies);
    }

    Ok(Some(cfg))
}

fn assign_default_labels(paths: &[PathBuf]) -> Vec<String> {
    let mut labels: Vec<String> = paths.iter().map(|p| stem_label(p)).collect();
    // Disambiguate duplicate file stems using parent directory names or numeric suffixes.
    let mut dup = false;
    for i in 0..labels.len() {
        for j in (i + 1)..labels.len() {
            if labels[i] == labels[j] {
                dup = true;
            }
        }
    }
    if dup {
        for (idx, p) in paths.iter().enumerate() {
            if let Some(parent) = p.parent().and_then(|d| d.file_name()).and_then(|s| s.to_str()) {
                if !parent.is_empty() {
                    labels[idx] = format!("{}_{}", parent, labels[idx]);
                }
            }
        }
    }
    // Guarantee uniqueness even when parent directories also collide.
    let mut seen: std::collections::HashMap<String, usize> = std::collections::HashMap::new();
    for lbl in &mut labels {
        let count = seen.entry(lbl.clone()).or_insert(0);
        *count += 1;
        if *count > 1 {
            lbl.push_str(&format!("_{}", count));
        }
    }
    labels
}
