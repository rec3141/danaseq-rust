//! BBTools-compatible `key=value` CLI parser and shared argument helpers.

use std::collections::HashMap;

/// Parsed CLI key-value parameters and positional arguments.
#[derive(Debug, Clone, Default)]
pub struct ParsedArgs {
    pub kv: HashMap<String, String>,
    pub positionals: Vec<String>,
    pub xmx_bytes: Option<usize>,
}

impl ParsedArgs {
    /// Parses BBTools `key=value` tokens, bare boolean flags, `--threads`/`-t`,
    /// and JVM memory flags (`-Xmx...`).
    pub fn parse(args: &[String]) -> Result<Self, String> {
        let mut parsed = ParsedArgs::default();
        let mut i = 0;
        while i < args.len() {
            let arg = &args[i];
            if let Some(mem_str) = arg.strip_prefix("-Xmx") {
                if let Some(bytes) = parse_mem_bytes(mem_str) {
                    parsed.xmx_bytes = Some(bytes);
                }
                i += 1;
                continue;
            }
            if arg.starts_with("-Xms")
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

    pub fn get_u32(&self, keys: &[&str], default: u32) -> Result<u32, String> {
        Ok(self.get_usize(keys, default as usize)? as u32)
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

    pub fn mem_bytes(&self, default_bytes: usize) -> Result<usize, String> {
        if let Some(v) = self.get(&["mem", "memory"]) {
            return parse_mem_bytes(v)
                .ok_or_else(|| format!("invalid memory specification '{v}' for mem"));
        }
        if let Some(b) = self.xmx_bytes {
            return Ok(b);
        }
        Ok(default_bytes)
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
        "secondary"
            | "delcoverage"
            | "delcov"
            | "nzo"
            | "twocolumn"
            | "stdev"
            | "header"
            | "hdr"
            | "headerpound"
            | "keepshortbins"
            | "ksb"
            | "addfromref"
            | "ecc"
            | "ecco"
            | "ordered"
            | "interleaved"
            | "int"
            | "requireboth"
            | "tossjunk"
            | "callsnps"
            | "callsub"
            | "calldel"
            | "callins"
            | "clearfilters"
            | "nopassdot"
            | "passonly"
            | "ow"
            | "overwrite"
            | "pigz"
            | "unpigz"
            | "usejni"
            | "32bit"
            | "quiet"
            | "q"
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

/// Parses byte sizes with binary suffixes (`k`/`kb`, `m`/`mb`, `g`/`gb`).
pub fn parse_mem_bytes(s: &str) -> Option<usize> {
    let lower = s.trim().to_ascii_lowercase();
    if lower.is_empty() {
        return None;
    }
    if let Ok(raw) = lower.parse::<usize>() {
        // Bare numbers <= 65536 are treated as MiB when passed to `mem=`, larger as bytes.
        return Some(if raw <= 65_536 {
            raw.saturating_mul(1024 * 1024)
        } else {
            raw
        });
    }
    let (num_str, mult) = if let Some(n) = lower.strip_suffix("gb") {
        (n, 1024usize * 1024 * 1024)
    } else if let Some(n) = lower.strip_suffix('g') {
        (n, 1024usize * 1024 * 1024)
    } else if let Some(n) = lower.strip_suffix("mb") {
        (n, 1024usize * 1024)
    } else if let Some(n) = lower.strip_suffix('m') {
        (n, 1024usize * 1024)
    } else if let Some(n) = lower.strip_suffix("kb") {
        (n, 1024usize)
    } else if let Some(n) = lower.strip_suffix('k') {
        (n, 1024usize)
    } else if let Some(n) = lower.strip_suffix('b') {
        (n, 1usize)
    } else {
        return None;
    };
    let num = num_str.trim().parse::<f64>().ok()?;
    if num <= 0.0 || !num.is_finite() {
        return None;
    }
    Some((num * mult as f64) as usize)
}

pub fn filter_null_path(opt: Option<String>) -> Option<String> {
    match opt {
        Some(s) if s.is_empty() || s.eq_ignore_ascii_case("null") => None,
        other => other,
    }
}

pub fn is_stdin_spec(path: &str) -> bool {
    path == "-" || path.eq_ignore_ascii_case("stdin") || path.to_ascii_lowercase().starts_with("stdin.")
}

pub fn is_stdout_spec(path: &str) -> bool {
    path == "-" || path.eq_ignore_ascii_case("stdout") || path.to_ascii_lowercase().starts_with("stdout.")
}

pub fn wants_gzip_output(path: &str) -> bool {
    let lower = path.to_ascii_lowercase();
    lower.ends_with(".gz") || lower.ends_with(".bgz")
}
