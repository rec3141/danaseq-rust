//! BBTools-compatible `key=value` CLI argument parser and shared I/O options.

use std::collections::HashMap;

/// Parsed CLI key-value arguments and bare flags in BBTools syntax.
#[derive(Debug, Clone, Default)]
pub struct ParsedArgs {
    pub kv: HashMap<String, String>,
    pub positionals: Vec<String>,
}

impl ParsedArgs {
    /// Parse BBTools `key=value` tokens, bare flags (`tbo`, `tpe`, `ordered`),
    /// and standard `--threads N` / `-t N` flags while ignoring JVM flags (`-Xmx...`).
    pub fn parse(args: &[String]) -> Result<Self, String> {
        let mut parsed = ParsedArgs::default();
        let mut i = 0;
        while i < args.len() {
            let arg = &args[i];
            if arg.starts_with("-Xmx")
                || arg.starts_with("-Xms")
                || arg.starts_with("-XX:")
                || arg == "-eoom"
                || arg == "-da"
                || arg == "-ea"
            {
                i += 1;
                continue;
            }
            if arg == "--threads" || arg == "-t" {
                i += 1;
                let val = args
                    .get(i)
                    .ok_or_else(|| format!("missing value for {arg}"))?;
                parsed.kv.insert("t".to_string(), val.clone());
                i += 1;
                continue;
            }
            if let Some(val) = arg.strip_prefix("--threads=") {
                parsed.kv.insert("t".to_string(), val.to_string());
                i += 1;
                continue;
            }
            if arg == "-h" || arg == "--help" || arg == "help" {
                parsed.kv.insert("help".to_string(), "t".to_string());
                i += 1;
                continue;
            }
            if arg == "-V" || arg == "--version" || arg == "version" {
                parsed.kv.insert("version".to_string(), "t".to_string());
                i += 1;
                continue;
            }
            if let Some((k, v)) = arg.split_once('=') {
                let key = k.trim_start_matches('-').to_ascii_lowercase();
                parsed.kv.insert(key, v.to_string());
            } else {
                let lower = arg.trim_start_matches('-').to_ascii_lowercase();
                if is_known_bare_flag(&lower) {
                    parsed.kv.insert(lower, "t".to_string());
                } else {
                    parsed.positionals.push(arg.clone());
                }
            }
            i += 1;
        }
        Ok(parsed)
    }

    pub fn get(&self, keys: &[&str]) -> Option<&str> {
        for k in keys {
            if let Some(v) = self.kv.get(*k) {
                return Some(v.as_str());
            }
        }
        None
    }

    pub fn get_bool(&self, keys: &[&str], default: bool) -> Result<bool, String> {
        match self.get(keys) {
            None => Ok(default),
            Some(v) => parse_bool(v).ok_or_else(|| format!("invalid boolean '{v}' for {}", keys[0])),
        }
    }

    pub fn get_opt_bool(&self, keys: &[&str]) -> Result<Option<bool>, String> {
        match self.get(keys) {
            None => Ok(None),
            Some(v) => parse_bool(v)
                .map(Some)
                .ok_or_else(|| format!("invalid boolean '{v}' for {}", keys[0])),
        }
    }

    pub fn get_usize(&self, keys: &[&str], default: usize) -> Result<usize, String> {
        match self.get(keys) {
            None => Ok(default),
            Some(v) => parse_usize_suffix(v)
                .ok_or_else(|| format!("invalid integer '{v}' for {}", keys[0])),
        }
    }

    pub fn get_i64(&self, keys: &[&str], default: i64) -> Result<i64, String> {
        match self.get(keys) {
            None => Ok(default),
            Some(v) => v
                .parse::<i64>()
                .map_err(|_| format!("invalid integer '{v}' for {}", keys[0])),
        }
    }

    pub fn get_f64(&self, keys: &[&str], default: f64) -> Result<f64, String> {
        match self.get(keys) {
            None => Ok(default),
            Some(v) => v
                .parse::<f64>()
                .map_err(|_| format!("invalid float '{v}' for {}", keys[0])),
        }
    }

    pub fn threads(&self) -> Result<usize, String> {
        let default_t = std::thread::available_parallelism()
            .map(|n| n.get())
            .unwrap_or(2);
        let t = self.get_usize(&["t", "threads"], default_t)?;
        Ok(t.max(1))
    }

    pub fn zip_level(&self) -> Result<i32, String> {
        let zl = self.get_i64(&["zl", "ziplevel"], 4)?;
        Ok(zl.clamp(1, 9) as i32)
    }

    pub fn max_reads(&self) -> Result<Option<usize>, String> {
        match self.get(&["reads", "maxreads"]) {
            None => Ok(None),
            Some(v) => {
                let n = v
                    .parse::<i64>()
                    .map_err(|_| format!("invalid reads value '{v}'"))?;
                if n < 0 {
                    Ok(None)
                } else {
                    Ok(Some(n as usize))
                }
            }
        }
    }
}

fn is_known_bare_flag(flag: &str) -> bool {
    matches!(
        flag,
        "tbo"
            | "trimbyoverlap"
            | "tpe"
            | "trimpairsevenly"
            | "ordered"
            | "cardinality"
            | "loglog"
            | "interleaved"
            | "int"
            | "dedupe"
            | "optical"
            | "ecc"
            | "ecco"
            | "mix"
            | "strict"
            | "vstrict"
            | "xstrict"
            | "ustrict"
            | "loose"
            | "vloose"
            | "rem"
            | "reorder"
            | "ow"
            | "overwrite"
            | "rcomp"
            | "usejni"
            | "pigz"
            | "unpigz"
            | "ktrim"
            | "qtrim"
    )
}

pub fn parse_bool(s: &str) -> Option<bool> {
    match s.to_ascii_lowercase().as_str() {
        "t" | "true" | "1" | "yes" | "y" => Some(true),
        "f" | "false" | "0" | "no" | "n" => Some(false),
        _ => None,
    }
}

fn parse_usize_suffix(s: &str) -> Option<usize> {
    let s = s.trim();
    if let Ok(v) = s.parse::<usize>() {
        return Some(v);
    }
    let last = s.as_bytes().last()?;
    let mult = match last.to_ascii_lowercase() {
        b'k' => 1_000usize,
        b'm' => 1_000_000usize,
        b'g' => 1_000_000_000usize,
        _ => return None,
    };
    let num = s[..s.len() - 1].parse::<f64>().ok()?;
    if num < 0.0 {
        None
    } else {
        Some((num * mult as f64) as usize)
    }
}

/// Shared input/output path configuration across subcommands.
#[derive(Debug, Clone)]
pub struct IoConfig {
    pub in1: Option<String>,
    pub in2: Option<String>,
    pub out1: Option<String>,
    pub out2: Option<String>,
    pub outm1: Option<String>,
    pub outm2: Option<String>,
    pub interleaved: Option<bool>,
    pub zip_level: i32,
    pub max_reads: Option<usize>,
    /// Whether existing output files may be overwritten (`ow`/`overwrite`, default `true`).
    pub overwrite: bool,
    /// Input Phred quality offset (`None` = auto-detect 33 vs 64, `Some(n)` = fixed offset).
    pub qin: Option<u8>,
}

impl IoConfig {
    pub fn from_args(args: &ParsedArgs) -> Result<Self, String> {
        let in1 = args.get(&["in", "in1"]).map(str::to_string);
        let in2 = args.get(&["in2"]).map(str::to_string);
        let out_primary = args.get(&["out", "outu", "out1", "outu1"]).map(str::to_string);
        let out2 = args.get(&["out2", "outu2"]).map(str::to_string);
        let outm1 = args.get(&["outm", "outm1"]).map(str::to_string);
        let outm2 = args.get(&["outm2"]).map(str::to_string);
        let interleaved = args.get_opt_bool(&["interleaved", "int"])?;
        let zip_level = args.zip_level()?;
        let max_reads = args.max_reads()?;
        let overwrite = args.get_bool(&["ow", "overwrite"], true)?;
        let qin = match args.get(&["qin"]) {
            None => None,
            Some(v) if v.eq_ignore_ascii_case("auto") => None,
            Some(v) => {
                let n = parse_usize_suffix(v).ok_or_else(|| {
                    format!("invalid qin value '{v}' (expected auto, 33, or 64)")
                })?;
                if n > 126 {
                    return Err(format!("invalid qin value '{v}' (out of range 0..=126)"));
                }
                Some(n as u8)
            }
        };

        Ok(Self {
            in1,
            in2,
            out1: filter_null_path(out_primary),
            out2: filter_null_path(out2),
            outm1: filter_null_path(outm1),
            outm2: filter_null_path(outm2),
            interleaved,
            zip_level,
            max_reads,
            overwrite,
            qin,
        })
    }
}

fn filter_null_path(p: Option<String>) -> Option<String> {
    match p {
        Some(ref s) if s.eq_ignore_ascii_case("null") || s.eq_ignore_ascii_case("none") => None,
        other => other,
    }
}

pub fn is_stdin_spec(path: &str) -> bool {
    let lower = path.to_ascii_lowercase();
    lower == "-"
        || lower == "stdin"
        || lower == "stdin.fq"
        || lower == "stdin.fastq"
        || lower == "stdin.fa"
        || lower == "stdin.fna"
        || lower == "stdin.fasta"
        || lower == "stdin.fq.gz"
        || lower == "stdin.fastq.gz"
        || lower == "stdin.fa.gz"
        || lower == "stdin.fna.gz"
        || lower == "stdin.fasta.gz"
}

pub fn is_stdout_spec(path: &str) -> bool {
    let lower = path.to_ascii_lowercase();
    lower == "-"
        || lower == "stdout"
        || lower == "stdout.fq"
        || lower == "stdout.fastq"
        || lower == "stdout.fa"
        || lower == "stdout.fna"
        || lower == "stdout.fasta"
        || lower == "stdout.fq.gz"
        || lower == "stdout.fastq.gz"
        || lower == "stdout.fa.gz"
        || lower == "stdout.fna.gz"
        || lower == "stdout.fasta.gz"
}

pub fn wants_gzip_output(path: &str) -> bool {
    path.to_ascii_lowercase().ends_with(".gz")
}

/// Return true when `path` specifies a FASTA output extension (`.fa`, `.fna`, `.fasta`, optionally `.gz`).
pub fn wants_fasta_output(path: &str) -> bool {
    let lower = path.to_ascii_lowercase();
    let stem = lower.strip_suffix(".gz").unwrap_or(&lower);
    stem.ends_with(".fa") || stem.ends_with(".fna") || stem.ends_with(".fasta")
}
