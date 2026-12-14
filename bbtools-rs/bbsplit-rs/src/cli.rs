//! BBTools-compatible `key=value` CLI argument parser and shared option helpers.

use std::collections::HashMap;
use std::path::Path;

/// Parsed CLI key-value arguments, ordered named ref/out mappings, and positional paths.
#[derive(Debug, Clone, Default)]
pub struct ParsedArgs {
    pub kv: HashMap<String, String>,
    /// Ordered `(name, value)` pairs for `ref_<name>=<paths>` arguments.
    pub named_refs: Vec<(String, String)>,
    /// Ordered `(name, value)` pairs for `out_<name>=<path>` arguments.
    pub named_outs: Vec<(String, String)>,
    /// Bare positional arguments (for example FASTA files in `seal in=r.fq *.fa`).
    pub positionals: Vec<String>,
}

impl ParsedArgs {
    /// Parse BBTools `key=value` arguments, standard `--flag value` flags,
    /// bare boolean switches, and positional file paths while ignoring JVM flags.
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
            if arg == "--save-filter" || arg == "--savefilter" {
                i += 1;
                let val = args
                    .get(i)
                    .ok_or_else(|| format!("missing value for {arg}"))?;
                parsed.kv.insert("savefilter".to_string(), val.clone());
                i += 1;
                continue;
            }
            if let Some(val) = arg
                .strip_prefix("--save-filter=")
                .or_else(|| arg.strip_prefix("--savefilter="))
            {
                parsed.kv.insert("savefilter".to_string(), val.to_string());
                i += 1;
                continue;
            }
            if arg == "--load-filter" || arg == "--loadfilter" {
                i += 1;
                let val = args
                    .get(i)
                    .ok_or_else(|| format!("missing value for {arg}"))?;
                parsed.kv.insert("loadfilter".to_string(), val.clone());
                i += 1;
                continue;
            }
            if let Some(val) = arg
                .strip_prefix("--load-filter=")
                .or_else(|| arg.strip_prefix("--loadfilter="))
            {
                parsed.kv.insert("loadfilter".to_string(), val.to_string());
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
                let raw_key = k.trim_start_matches('-');
                let lower = raw_key.to_ascii_lowercase();
                if let Some(ref_name) = raw_key
                    .strip_prefix("ref_")
                    .or_else(|| raw_key.strip_prefix("REF_"))
                {
                    if !ref_name.is_empty() {
                        parsed
                            .named_refs
                            .push((ref_name.to_string(), v.to_string()));
                        i += 1;
                        continue;
                    }
                }
                if let Some(out_name) = raw_key
                    .strip_prefix("out_")
                    .or_else(|| raw_key.strip_prefix("OUT_"))
                {
                    if !out_name.is_empty() {
                        parsed
                            .named_outs
                            .push((out_name.to_string(), v.to_string()));
                        i += 1;
                        continue;
                    }
                }
                let norm_key = lower.replace('-', "");
                parsed.kv.insert(norm_key, v.to_string());
            } else {
                let lower = arg.trim_start_matches('-').to_ascii_lowercase();
                if is_known_bare_flag(&lower) {
                    parsed.kv.insert(lower.replace('-', ""), "t".to_string());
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

    pub fn get_path(&self, keys: &[&str]) -> Option<String> {
        self.get(keys).and_then(|s| {
            if s.eq_ignore_ascii_case("null") || s.eq_ignore_ascii_case("none") || s.is_empty() {
                None
            } else {
                Some(s.to_string())
            }
        })
    }

    pub fn get_bool(&self, keys: &[&str], default: bool) -> Result<bool, String> {
        match self.get(keys) {
            None => Ok(default),
            Some(v) => {
                parse_bool(v).ok_or_else(|| format!("invalid boolean '{v}' for {}", keys[0]))
            }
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

    pub fn get_u64(&self, keys: &[&str], default: u64) -> Result<u64, String> {
        match self.get(keys) {
            None => Ok(default),
            Some(v) => parse_u64_suffix(v)
                .ok_or_else(|| format!("invalid integer '{v}' for {}", keys[0])),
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

    pub fn zip_level(&self) -> Result<u8, String> {
        let zl = self.get_usize(&["zl", "ziplevel"], 3)?;
        Ok(zl.clamp(1, 9) as u8)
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
        "ordered"
            | "interleaved"
            | "int"
            | "ow"
            | "overwrite"
            | "rcomp"
            | "nzo"
            | "refnames"
            | "kpt"
            | "keeppairstogether"
            | "requireboth"
            | "rename"
            | "addcount"
            | "trd"
            | "forbidn"
            | "fn"
            | "mm"
            | "maskmiddle"
            | "nodisk"
            | "sw"
            | "symmetricwrite"
            | "usejni"
            | "pigz"
            | "unpigz"
            | "showspeed"
            | "ss"
            | "qtrim"
            | "untrim"
    )
}

pub fn parse_bool(s: &str) -> Option<bool> {
    match s.to_ascii_lowercase().as_str() {
        "t" | "true" | "1" | "yes" | "y" => Some(true),
        "f" | "false" | "0" | "no" | "n" => Some(false),
        _ => None,
    }
}

pub fn parse_usize_suffix(s: &str) -> Option<usize> {
    parse_u64_suffix(s).and_then(|v| usize::try_from(v).ok())
}

pub fn parse_u64_suffix(s: &str) -> Option<u64> {
    let s = s.trim();
    if let Ok(v) = s.parse::<u64>() {
        return Some(v);
    }
    let lower = s.to_ascii_lowercase();
    let (num_str, mult): (&str, u64) = if let Some(n) = lower.strip_suffix("gb") {
        (n, 1_073_741_824)
    } else if let Some(n) = lower.strip_suffix("mb") {
        (n, 1_048_576)
    } else if let Some(n) = lower.strip_suffix("kb") {
        (n, 1_024)
    } else if let Some(n) = lower.strip_suffix('g') {
        (n, 1_073_741_824)
    } else if let Some(n) = lower.strip_suffix('m') {
        (n, 1_048_576)
    } else if let Some(n) = lower.strip_suffix('k') {
        (n, 1_024)
    } else if let Some(n) = lower.strip_suffix('b') {
        (n, 1)
    } else {
        return None;
    };
    let num = num_str.trim().parse::<f64>().ok()?;
    if num < 0.0 || !num.is_finite() {
        None
    } else {
        Some((num * mult as f64) as u64)
    }
}

/// Derive a BBTools-style reference name from a FASTA path by stripping compression
/// and FASTA extensions (`.gz`, `.fasta`, `.fna`, `.fa`, `.fas`).
pub fn ref_name_from_path(path: &str) -> String {
    let fname = Path::new(path)
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or(path);
    let mut s = fname;
    for ext in [".gz", ".bgz", ".gzip"] {
        if let Some(stripped) = s.strip_suffix(ext) {
            s = stripped;
            break;
        }
    }
    for ext in [".fasta", ".fastq", ".fna", ".ffn", ".faa", ".fas", ".fa", ".fq"] {
        if let Some(stripped) = s.strip_suffix(ext) {
            s = stripped;
            break;
        }
    }
    if s.is_empty() {
        fname.to_string()
    } else {
        s.to_string()
    }
}

/// Expand a comma-delimited list of file or directory paths into sorted FASTA/FASTQ file paths.
pub fn expand_ref_paths(spec: &str) -> Result<Vec<String>, String> {
    let mut out = Vec::new();
    for raw in spec.split(',') {
        let p = raw.trim();
        if p.is_empty() {
            continue;
        }
        let path = Path::new(p);
        if path.is_dir() {
            let mut entries: Vec<String> = std::fs::read_dir(path)
                .map_err(|e| format!("failed to read directory '{p}': {e}"))?
                .filter_map(|e| e.ok())
                .map(|e| e.path())
                .filter(|ep| ep.is_file() && is_seq_file(ep))
                .filter_map(|ep| ep.to_str().map(str::to_string))
                .collect();
            entries.sort();
            if entries.is_empty() {
                return Err(format!("no FASTA/FASTQ files found in directory '{p}'"));
            }
            out.extend(entries);
        } else {
            if !path.exists() {
                return Err(format!("reference file not found: '{p}'"));
            }
            out.push(p.to_string());
        }
    }
    Ok(out)
}

fn is_seq_file(path: &Path) -> bool {
    let name = path
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("")
        .to_ascii_lowercase();
    let base = name.strip_suffix(".gz").unwrap_or(&name);
    base.ends_with(".fa")
        || base.ends_with(".fna")
        || base.ends_with(".fasta")
        || base.ends_with(".fas")
        || base.ends_with(".fq")
        || base.ends_with(".fastq")
}
