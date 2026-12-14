//! Unified BBTools `key=value` and POSIX `--flag` CLI helpers.

use std::path::Path;

/// Parsed CLI key-value or positional argument.
#[derive(Debug, Clone)]
pub enum ArgItem {
    Kv { key: String, val: String },
    Flag(String),
    Positional(String),
}

/// Parse command-line arguments supporting both BBTools `k=v` and POSIX `--k v` / `--k=v` forms.
pub fn parse_args(args: &[String]) -> Vec<ArgItem> {
    let mut items = Vec::with_capacity(args.len());
    let mut i = 0usize;
    while i < args.len() {
        let a = &args[i];
        if a.starts_with("-Xmx") || a.starts_with("-Xms") || a == "-eoom" || a == "-da" {
            // Accept Java flags silently for drop-in BBTools compatibility.
            i += 1;
            continue;
        }
        if let Some(stripped) = a.strip_prefix("--") {
            if let Some(eq) = stripped.find('=') {
                items.push(ArgItem::Kv {
                    key: stripped[..eq].to_ascii_lowercase(),
                    val: stripped[eq + 1..].to_string(),
                });
            } else if i + 1 < args.len()
                && !args[i + 1].starts_with('-')
                && !args[i + 1].contains('=')
                && !is_known_bool_flag(stripped)
            {
                items.push(ArgItem::Kv {
                    key: stripped.to_ascii_lowercase(),
                    val: args[i + 1].clone(),
                });
                i += 1;
            } else {
                items.push(ArgItem::Flag(stripped.to_ascii_lowercase()));
            }
        } else if let Some(stripped) = a.strip_prefix('-') {
            if stripped.len() == 1 && i + 1 < args.len() && !args[i + 1].starts_with('-') {
                let key = match stripped {
                    "i" => "in",
                    "o" => "out",
                    "t" => "threads",
                    "h" => "help",
                    "v" => "version",
                    other => other,
                };
                if key == "help" || key == "version" {
                    items.push(ArgItem::Flag(key.to_string()));
                } else {
                    items.push(ArgItem::Kv {
                        key: key.to_string(),
                        val: args[i + 1].clone(),
                    });
                    i += 1;
                }
            } else if stripped == "h" {
                items.push(ArgItem::Flag("help".to_string()));
            } else if stripped == "v" || stripped == "V" {
                items.push(ArgItem::Flag("version".to_string()));
            } else {
                items.push(ArgItem::Positional(a.clone()));
            }
        } else if let Some(eq) = a.find('=') {
            items.push(ArgItem::Kv {
                key: a[..eq].to_ascii_lowercase(),
                val: a[eq + 1..].to_string(),
            });
        } else {
            items.push(ArgItem::Positional(a.clone()));
        }
        i += 1;
    }
    items
}

fn is_known_bool_flag(name: &str) -> bool {
    matches!(
        name.to_ascii_lowercase().as_str(),
        "help"
            | "version"
            | "discard-middle"
            | "discard_middle"
            | "lowercase"
            | "split"
            | "include"
            | "prefix"
            | "barcode"
            | "prefixmode"
            | "suffixmode"
            | "overwrite"
            | "ow"
    )
}

pub fn parse_bool(s: &str) -> Result<bool, String> {
    match s.trim().to_ascii_lowercase().as_str() {
        "t" | "true" | "1" | "yes" | "y" | "on" => Ok(true),
        "f" | "false" | "0" | "no" | "n" | "off" => Ok(false),
        _ => Err(format!("invalid boolean value: '{s}'")),
    }
}

pub fn parse_usize(s: &str, name: &str) -> Result<usize, String> {
    s.trim()
        .parse::<usize>()
        .map_err(|_| format!("invalid integer for {name}: '{s}'"))
}

pub fn parse_isize(s: &str, name: &str) -> Result<isize, String> {
    s.trim()
        .parse::<isize>()
        .map_err(|_| format!("invalid signed integer for {name}: '{s}'"))
}

pub fn parse_f64(s: &str, name: &str) -> Result<f64, String> {
    s.trim()
        .parse::<f64>()
        .map_err(|_| format!("invalid float for {name}: '{s}'"))
}

pub fn parse_threads(s: &str) -> Result<usize, String> {
    if s.eq_ignore_ascii_case("auto") {
        Ok(std::thread::available_parallelism()
            .map(|n| n.get())
            .unwrap_or(1))
    } else {
        let t = parse_usize(s, "threads")?;
        Ok(t.max(1))
    }
}

pub fn is_stdin_spec(path: &str) -> bool {
    let lower = path.to_ascii_lowercase();
    lower == "-" || lower == "stdin" || lower.starts_with("stdin.")
}

pub fn is_stdout_spec(path: &str) -> bool {
    let lower = path.to_ascii_lowercase();
    lower == "-" || lower == "stdout" || lower.starts_with("stdout.")
}

pub fn wants_gzip(path: &str) -> bool {
    let lower = path.to_ascii_lowercase();
    lower.ends_with(".gz") || lower.ends_with(".gzip") || lower.ends_with(".bgz")
}

pub fn check_overwrite(path: &str, overwrite: bool) -> Result<(), String> {
    if !overwrite && !is_stdout_spec(path) && Path::new(path).exists() {
        return Err(format!(
            "output file '{path}' already exists and overwrite=f"
        ));
    }
    Ok(())
}

/// Translate BBTools symbolic delimiter names (such as `whitespace`, `tab`, `dot`, `colon`)
/// into their corresponding literal byte or whitespace matcher.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Delimiter {
    Whitespace,
    Literal(Vec<u8>),
}

pub fn parse_delimiter(spec: &str) -> Delimiter {
    match spec.to_ascii_lowercase().as_str() {
        "whitespace" => Delimiter::Whitespace,
        "space" => Delimiter::Literal(b" ".to_vec()),
        "tab" => Delimiter::Literal(b"\t".to_vec()),
        "pound" | "hash" => Delimiter::Literal(b"#".to_vec()),
        "greaterthan" => Delimiter::Literal(b">".to_vec()),
        "lessthan" => Delimiter::Literal(b"<".to_vec()),
        "equals" => Delimiter::Literal(b"=".to_vec()),
        "colon" => Delimiter::Literal(b":".to_vec()),
        "semicolon" => Delimiter::Literal(b";".to_vec()),
        "bang" => Delimiter::Literal(b"!".to_vec()),
        "and" => Delimiter::Literal(b"&".to_vec()),
        "quote" => Delimiter::Literal(b"\"".to_vec()),
        "singlequote" => Delimiter::Literal(b"'".to_vec()),
        "backslash" => Delimiter::Literal(b"\\".to_vec()),
        "hat" => Delimiter::Literal(b"^".to_vec()),
        "dollar" => Delimiter::Literal(b"$".to_vec()),
        "dot" => Delimiter::Literal(b".".to_vec()),
        "pipe" => Delimiter::Literal(b"|".to_vec()),
        "questionmark" => Delimiter::Literal(b"?".to_vec()),
        "star" => Delimiter::Literal(b"*".to_vec()),
        "plus" => Delimiter::Literal(b"+".to_vec()),
        "openparen" => Delimiter::Literal(b"(".to_vec()),
        "closeparen" => Delimiter::Literal(b")".to_vec()),
        "opensquare" => Delimiter::Literal(b"[".to_vec()),
        "opencurly" => Delimiter::Literal(b"{".to_vec()),
        "underscore" => Delimiter::Literal(b"_".to_vec()),
        "slash" => Delimiter::Literal(b"/".to_vec()),
        "dash" | "hyphen" => Delimiter::Literal(b"-".to_vec()),
        "comma" => Delimiter::Literal(b",".to_vec()),
        _ => Delimiter::Literal(spec.as_bytes().to_vec()),
    }
}
