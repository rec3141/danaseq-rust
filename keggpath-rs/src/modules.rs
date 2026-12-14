//! `modules` subcommand (`KEGG_MODULES` + `KEGG_DECODER`): evaluates KEGG module
//! Boolean definitions and KEGG-Decoder biogeochemical functions across all MAGs.

use std::collections::BTreeMap;
use std::fs;
use std::io::Write;
use std::path::Path;

use crate::io::{for_each_ko, open_reader, open_writer, trim_line_end};
use crate::kegg_db::DECODER_FUNCTIONS;
use crate::kegg_expr::{ComplexMode, KeggExpr, KoSet, ModuleEval};

#[derive(Debug, Clone)]
pub struct ModulesArgs {
    pub input: String,
    pub output: String,
    pub long_out: Option<String>,
    pub decoder_out: Option<String>,
    pub definitions: Option<String>,
    pub complex_mode: ComplexMode,
    pub compat_danaseq: bool,
    pub threads: usize,
}

impl Default for ModulesArgs {
    fn default() -> Self {
        Self {
            input: String::new(),
            output: "kegg_modules.tsv".to_string(),
            long_out: None,
            decoder_out: None,
            definitions: None,
            complex_mode: ComplexMode::Strict,
            compat_danaseq: false,
            threads: 2,
        }
    }
}

#[derive(Debug, Clone)]
pub struct CompiledModule {
    pub id: String,
    pub name: String,
    pub category: String,
    pub expr: KeggExpr,
}

pub fn parse_modules_args(args: &[String]) -> Result<ModulesArgs, String> {
    let mut cfg = ModulesArgs::default();
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--input" | "-i" => {
                i += 1;
                cfg.input = require_arg(args, i, "--input")?;
            }
            "--output" | "-o" => {
                i += 1;
                cfg.output = require_arg(args, i, "--output")?;
            }
            "--long-out" => {
                i += 1;
                cfg.long_out = Some(require_arg(args, i, "--long-out")?);
            }
            "--decoder-out" | "--kegg-decoder" => {
                i += 1;
                cfg.decoder_out = Some(require_arg(args, i, "--decoder-out")?);
            }
            "--modules" | "--definitions" | "-d" => {
                i += 1;
                cfg.definitions = Some(require_arg(args, i, "--modules")?);
            }
            "--complex-mode" => {
                i += 1;
                let s = require_arg(args, i, "--complex-mode")?;
                cfg.complex_mode = match s.as_str() {
                    "strict" => ComplexMode::Strict,
                    "fractional" => ComplexMode::Fractional,
                    other => {
                        return Err(format!(
                            "Unknown --complex-mode '{other}' (expected 'strict' or 'fractional')"
                        ))
                    }
                };
            }
            "--compat-danaseq" => {
                cfg.compat_danaseq = true;
            }
            "--threads" | "-t" => {
                i += 1;
                let s = require_arg(args, i, "--threads")?;
                cfg.threads = s
                    .parse::<usize>()
                    .map_err(|_| format!("Invalid --threads: {s}"))?
                    .max(1);
            }
            "-h" | "--help" => {
                print_modules_help();
                std::process::exit(0);
            }
            other => return Err(format!("Unknown argument for modules: {other}")),
        }
        i += 1;
    }

    if cfg.input.is_empty() {
        return Err(
            "Missing required --input <per_mag_dir | community.tsv | mag_ko.tsv>".to_string(),
        );
    }
    Ok(cfg)
}

pub fn print_modules_help() {
    eprintln!(
        "Usage: keggpath-rs modules [OPTIONS]\n\
         \n\
         Evaluate KEGG module Boolean definitions and KEGG-Decoder matrices per MAG.\n\
         \n\
         Options:\n\
           --input <PATH>             Directory of per-MAG TSVs, community TSV, or bin_id\\tKO TSV\n\
           --output <FILE>            Output KEGG module completeness matrix (default: kegg_modules.tsv)\n\
           --long-out <FILE>          Optional long-form table (mag, module, steps_present, total_steps, completeness)\n\
           --decoder-out <FILE>       Optional KEGG-Decoder matrix TSV (e.g. kegg_decoder_matrix.tsv)\n\
           --modules, --definitions <FILE>\n\
                                      User-supplied KEGG modules file (TSV, JSON, or KEGG flat file;\n\
                                      also read from KEGG_MODULES_PATH env var)\n\
           --complex-mode <MODE>      Obligate complex (+) scoring: strict (default) or fractional\n\
           --compat-danaseq           Accepted for CLI compatibility with step-set definition files\n\
           --threads <INT>            Worker threads (default: 2)\n\
           -h, --help                 Show help"
    );
}

fn require_arg(args: &[String], idx: usize, flag: &str) -> Result<String, String> {
    args.get(idx)
        .cloned()
        .ok_or_else(|| format!("Missing value for {flag}"))
}

/// Loads per-MAG KO sets from a directory of per-MAG TSVs, a community TSV with `bin_id`,
/// or a two-column `mag_id\tKO` file.
pub fn load_mag_ko_sets(input_path: &str) -> Result<BTreeMap<String, KoSet>, String> {
    let p = Path::new(input_path);
    let mut mag_kos: BTreeMap<String, KoSet> = BTreeMap::new();

    if p.is_dir() {
        let mut tsv_files: Vec<String> = Vec::new();
        let entries = fs::read_dir(p)
            .map_err(|e| format!("Failed to read directory {}: {e}", p.display()))?;
        for entry in entries {
            let entry = entry.map_err(|e| format!("Dir entry error: {e}"))?;
            let fname = entry.file_name().to_string_lossy().into_owned();
            if fname.ends_with(".tsv") || fname.ends_with(".tsv.gz") {
                tsv_files.push(fname);
            }
        }
        tsv_files.sort();
        for fname in tsv_files {
            let mag_id = fname
                .strip_suffix(".tsv.gz")
                .or_else(|| fname.strip_suffix(".tsv"))
                .unwrap_or(&fname)
                .to_owned();
            let fpath = p.join(&fname);
            let kos = read_single_mag_kos(&fpath)?;
            mag_kos.insert(mag_id, kos);
        }
    } else {
        let mut reader = open_reader(p)?;
        let mut first_line = String::new();
        let n = reader
            .read_line(&mut first_line)
            .map_err(|e| format!("Read error in {input_path}: {e}"))?;
        if n == 0 {
            return Ok(mag_kos);
        }
        trim_line_end(&mut first_line);
        let cols: Vec<&str> = first_line.split('\t').collect();
        let idx_bin = cols.iter().position(|&c| {
            c.eq_ignore_ascii_case("bin_id")
                || c.eq_ignore_ascii_case("mag_id")
                || c.eq_ignore_ascii_case("genome_id")
        });
        let idx_ko = cols.iter().position(|&c| {
            c.eq_ignore_ascii_case("KO")
                || c.eq_ignore_ascii_case("ko_ids")
                || c.eq_ignore_ascii_case("ko_id")
                || c.eq_ignore_ascii_case("ko")
        });

        let mut line = String::with_capacity(256);

        if let (Some(ib), Some(ik)) = (idx_bin, idx_ko) {
            loop {
                line.clear();
                let n = reader
                    .read_line(&mut line)
                    .map_err(|e| format!("Read error in {input_path}: {e}"))?;
                if n == 0 {
                    break;
                }
                trim_line_end(&mut line);
                if line.is_empty() {
                    continue;
                }
                let parts: Vec<&str> = line.split('\t').collect();
                let bin_raw = parts.get(ib).copied().unwrap_or("").trim();
                let ko_raw = parts.get(ik).copied().unwrap_or("");
                if ko_raw.is_empty() {
                    continue;
                }
                let mut found_any = false;
                for_each_ko(ko_raw, |k| {
                    found_any = true;
                    mag_kos.entry("_community".to_string()).or_default().insert(k);
                });
                if !found_any {
                    continue;
                }
                if !bin_raw.is_empty() {
                    let entry = mag_kos.entry(bin_raw.to_owned()).or_default();
                    for_each_ko(ko_raw, |k| entry.insert(k));
                } else {
                    let unb = mag_kos.entry("_unbinned".to_string()).or_default();
                    for_each_ko(ko_raw, |k| unb.insert(k));
                }
            }
        } else {
            // Headerless 2-column format: `<mag_id>\t<KO>` or `<mag>_<protein>\t<KO>`.
            let mut process_pair = |l: &str| {
                if l.is_empty() || l.starts_with('#') {
                    return;
                }
                if let Some((left, right)) = l.split_once('\t') {
                    let mag = left.trim();
                    if !mag.is_empty() {
                        for_each_ko(right, |k| {
                            mag_kos.entry(mag.to_owned()).or_default().insert(k);
                        });
                    }
                }
            };
            process_pair(&first_line);
            loop {
                line.clear();
                let n = reader
                    .read_line(&mut line)
                    .map_err(|e| format!("Read error in {input_path}: {e}"))?;
                if n == 0 {
                    break;
                }
                trim_line_end(&mut line);
                process_pair(&line);
            }
        }
    }

    Ok(mag_kos)
}

fn read_single_mag_kos(path: &Path) -> Result<KoSet, String> {
    let mut reader = open_reader(path)?;
    let mut header = String::new();
    let n = reader
        .read_line(&mut header)
        .map_err(|e| format!("Read error in {}: {e}", path.display()))?;
    if n == 0 {
        return Ok(KoSet::new());
    }
    trim_line_end(&mut header);
    let cols: Vec<&str> = header.split('\t').collect();
    let idx_ko = cols.iter().position(|&c| {
        c.eq_ignore_ascii_case("KO")
            || c.eq_ignore_ascii_case("ko_ids")
            || c.eq_ignore_ascii_case("ko_id")
            || c.eq_ignore_ascii_case("ko")
    });

    let mut kos = KoSet::new();
    let mut line = String::with_capacity(256);

    if let Some(ik) = idx_ko {
        loop {
            line.clear();
            let n = reader
                .read_line(&mut line)
                .map_err(|e| format!("Read error in {}: {e}", path.display()))?;
            if n == 0 {
                break;
            }
            trim_line_end(&mut line);
            if line.is_empty() {
                continue;
            }
            if let Some(ko_raw) = line.split('\t').nth(ik) {
                if !ko_raw.is_empty() {
                    for_each_ko(ko_raw, |k| kos.insert(k));
                }
            }
        }
    } else {
        // Fallback: scan plain KO list (one KO per line or col 1).
        for_each_ko(&header, |k| kos.insert(k));
        loop {
            line.clear();
            let n = reader
                .read_line(&mut line)
                .map_err(|e| format!("Read error in {}: {e}", path.display()))?;
            if n == 0 {
                break;
            }
            trim_line_end(&mut line);
            for_each_ko(&line, |k| kos.insert(k));
        }
    }

    Ok(kos)
}

/// Environment variable checked when `--modules` / `--definitions` is not passed.
pub const ENV_KEGG_MODULES_PATH: &str = "KEGG_MODULES_PATH";

/// Loads compiled KEGG module definitions from an explicit file path (`--modules` /
/// `--definitions`) or the `KEGG_MODULES_PATH` environment variable.
///
/// Supports TSV (`id\tdef`, `id\tname\tdef`, `id\tname\tcategory\tdef`), JSON
/// (`[{"id": ..., "name": ..., "category": ..., "definition": ...}]` or `{"ID": "DEF"}`),
/// and KEGG MODULE flat-file format (`ENTRY`/`NAME`/`CLASS`/`DEFINITION`).
pub fn load_module_definitions(
    path: Option<&str>,
    _compat_danaseq: bool,
) -> Result<Vec<CompiledModule>, String> {
    let resolved = if let Some(def_path) = path {
        def_path.to_owned()
    } else if let Ok(env_val) = std::env::var(ENV_KEGG_MODULES_PATH) {
        let trimmed = env_val.trim();
        if trimmed.is_empty() {
            return Err(missing_modules_message());
        }
        trimmed.to_owned()
    } else {
        return Err(missing_modules_message());
    };
    parse_external_definitions(&resolved)
}

fn missing_modules_message() -> String {
    format!(
        "No KEGG module definitions supplied. KEGG module definitions are not bundled in \
         keggpath-rs (see https://www.kegg.jp/kegg/legal.html). Download module definitions \
         separately and pass --modules <tsv|json|kegg> (or --definitions <file>) or set {}=<file>.",
        ENV_KEGG_MODULES_PATH
    )
}

fn parse_external_definitions(path: &str) -> Result<Vec<CompiledModule>, String> {
    let mut reader = open_reader(path)?;
    let mut lines: Vec<String> = Vec::new();
    let mut buf = String::new();
    loop {
        buf.clear();
        let n = reader
            .read_line(&mut buf)
            .map_err(|e| format!("Read error in {path}: {e}"))?;
        if n == 0 {
            break;
        }
        trim_line_end(&mut buf);
        lines.push(buf.clone());
    }

    // Detect JSON format (`[` array of objects or `{` id -> definition map).
    if let Some(first_non_ws) = lines.iter().map(|l| l.trim()).find(|l| !l.is_empty()) {
        if first_non_ws.starts_with('[') || first_non_ws.starts_with('{') {
            return parse_json_modules(&lines.join("\n"));
        }
    }

    // Detect KEGG flat-file format (`ENTRY       M00001 ...`).
    if lines.iter().any(|l| l.starts_with("ENTRY ")) {
        return parse_kegg_flat_modules(&lines);
    }

    // TSV format: 2-col (id\tdef), 3-col (id\tname\tdef), or 4-col (id\tname\tcategory\tdef).
    let mut mods = Vec::new();
    for (idx, line) in lines.iter().enumerate() {
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let parts: Vec<&str> = line.split('\t').collect();
        if idx == 0 {
            let lower = parts[0].trim().to_ascii_lowercase();
            if lower == "module_id" || lower == "id" || lower == "module" {
                continue;
            }
        }
        let (id, name, cat, def) = match parts.len() {
            2 => (parts[0].trim(), parts[0].trim(), "Custom", parts[1].trim()),
            3 => (parts[0].trim(), parts[1].trim(), "Custom", parts[2].trim()),
            n if n >= 4 => (
                parts[0].trim(),
                parts[1].trim(),
                parts[2].trim(),
                parts[3].trim(),
            ),
            _ => continue,
        };
        if id.is_empty() || def.is_empty() {
            continue;
        }
        let expr = KeggExpr::parse(def)
            .map_err(|e| format!("Module {id} definition error: {e}"))?;
        mods.push(CompiledModule {
            id: id.to_owned(),
            name: name.to_owned(),
            category: cat.to_owned(),
            expr,
        });
    }
    mods.sort_by(|a, b| a.id.cmp(&b.id));
    Ok(mods)
}

/// Zero-dependency parser for JSON module definition files supporting either:
/// - Array of objects: `[{"id": "...", "name": "...", "category": "...", "definition": "..."}]`
/// - Flat map object: `{"M00001": "K00001 K00002", ...}`
fn parse_json_modules(src: &str) -> Result<Vec<CompiledModule>, String> {
    let bytes = src.as_bytes();
    let mut pos = 0usize;

    fn skip_ws(b: &[u8], p: &mut usize) {
        while *p < b.len() && b[*p].is_ascii_whitespace() {
            *p += 1;
        }
    }

    fn parse_str(b: &[u8], p: &mut usize) -> Result<String, String> {
        skip_ws(b, p);
        if *p >= b.len() || b[*p] != b'"' {
            return Err(format!("Expected JSON string at byte {}", *p));
        }
        *p += 1;
        let mut out = String::new();
        while *p < b.len() {
            let c = b[*p];
            *p += 1;
            if c == b'"' {
                return Ok(out);
            }
            if c == b'\\' {
                if *p >= b.len() {
                    return Err("Unterminated escape in JSON string".to_string());
                }
                let esc = b[*p];
                *p += 1;
                match esc {
                    b'"' => out.push('"'),
                    b'\\' => out.push('\\'),
                    b'/' => out.push('/'),
                    b'n' => out.push('\n'),
                    b'r' => out.push('\r'),
                    b't' => out.push('\t'),
                    other => out.push(other as char),
                }
            } else {
                out.push(c as char);
            }
        }
        Err("Unterminated JSON string".to_string())
    }

    fn parse_string_map(b: &[u8], p: &mut usize) -> Result<BTreeMap<String, String>, String> {
        skip_ws(b, p);
        if *p >= b.len() || b[*p] != b'{' {
            return Err(format!("Expected '{{' at byte {}", *p));
        }
        *p += 1;
        let mut map = BTreeMap::new();
        loop {
            skip_ws(b, p);
            if *p < b.len() && b[*p] == b'}' {
                *p += 1;
                break;
            }
            let key = parse_str(b, p)?;
            skip_ws(b, p);
            if *p >= b.len() || b[*p] != b':' {
                return Err(format!("Expected ':' after key '{key}'"));
            }
            *p += 1;
            let val = parse_str(b, p)?;
            map.insert(key, val);
            skip_ws(b, p);
            if *p < b.len() && b[*p] == b',' {
                *p += 1;
            } else if *p < b.len() && b[*p] == b'}' {
                *p += 1;
                break;
            } else {
                return Err(format!("Expected ',' or '}}' at byte {}", *p));
            }
        }
        Ok(map)
    }

    skip_ws(bytes, &mut pos);
    let mut mods = Vec::new();
    if pos < bytes.len() && bytes[pos] == b'[' {
        pos += 1;
        loop {
            skip_ws(bytes, &mut pos);
            if pos < bytes.len() && bytes[pos] == b']' {
                break;
            }
            let obj = parse_string_map(bytes, &mut pos)?;
            let id = obj
                .get("id")
                .or_else(|| obj.get("module_id"))
                .cloned()
                .ok_or_else(|| "JSON module object missing 'id' field".to_string())?;
            let def = obj
                .get("definition")
                .or_else(|| obj.get("def"))
                .cloned()
                .ok_or_else(|| format!("JSON module '{id}' missing 'definition' field"))?;
            let name = obj.get("name").cloned().unwrap_or_else(|| id.clone());
            let category = obj
                .get("category")
                .cloned()
                .unwrap_or_else(|| "Custom".to_string());
            let expr = KeggExpr::parse(&def)
                .map_err(|e| format!("Module {id} definition error: {e}"))?;
            mods.push(CompiledModule {
                id,
                name,
                category,
                expr,
            });
            skip_ws(bytes, &mut pos);
            if pos < bytes.len() && bytes[pos] == b',' {
                pos += 1;
            } else if pos < bytes.len() && bytes[pos] == b']' {
                break;
            } else {
                return Err(format!("Expected ',' or ']' in JSON array at byte {pos}"));
            }
        }
    } else if pos < bytes.len() && bytes[pos] == b'{' {
        let map = parse_string_map(bytes, &mut pos)?;
        for (id, def) in map {
            let expr = KeggExpr::parse(&def)
                .map_err(|e| format!("Module {id} definition error: {e}"))?;
            mods.push(CompiledModule {
                name: id.clone(),
                id,
                category: "Custom".to_string(),
                expr,
            });
        }
    } else {
        return Err("Invalid JSON modules file (expected '[' or '{')".to_string());
    }

    mods.sort_by(|a, b| a.id.cmp(&b.id));
    Ok(mods)
}

fn parse_kegg_flat_modules(lines: &[String]) -> Result<Vec<CompiledModule>, String> {
    let mut mods = Vec::new();
    let mut cur_id = String::new();
    let mut cur_name = String::new();
    let mut cur_cat = String::new();
    let mut cur_def: Vec<String> = Vec::new();
    let mut in_def = false;

    for line in lines {
        if line.starts_with("///") {
            if !cur_id.is_empty() && !cur_def.is_empty() {
                let def_str = cur_def.join("\n");
                if let Ok(expr) = KeggExpr::parse(&def_str) {
                    mods.push(CompiledModule {
                        id: cur_id.clone(),
                        name: if cur_name.is_empty() {
                            cur_id.clone()
                        } else {
                            cur_name.clone()
                        },
                        category: if cur_cat.is_empty() {
                            "KEGG".to_string()
                        } else {
                            cur_cat.clone()
                        },
                        expr,
                    });
                }
            }
            cur_id.clear();
            cur_name.clear();
            cur_cat.clear();
            cur_def.clear();
            in_def = false;
            continue;
        }
        if line.starts_with("ENTRY") {
            in_def = false;
            cur_id = line
                .split_whitespace()
                .nth(1)
                .unwrap_or("")
                .to_owned();
        } else if line.starts_with("NAME") {
            in_def = false;
            cur_name = line[4..].trim().to_owned();
        } else if line.starts_with("CLASS") {
            in_def = false;
            cur_cat = line[5..].trim().to_owned();
        } else if line.starts_with("DEFINITION") {
            in_def = true;
            cur_def.push(line[10..].trim().to_owned());
        } else if in_def && line.starts_with("            ") {
            cur_def.push(line.trim().to_owned());
        } else if !line.starts_with(' ') {
            in_def = false;
        }
    }
    mods.sort_by(|a, b| a.id.cmp(&b.id));
    Ok(mods)
}

/// Evaluates all modules (and optional KEGG-Decoder panel) across all MAGs.
pub fn run_modules(cfg: &ModulesArgs) -> Result<(usize, usize), String> {
    let mag_kos = load_mag_ko_sets(&cfg.input)?;
    let modules = load_module_definitions(cfg.definitions.as_deref(), cfg.compat_danaseq)?;
    eprintln!(
        "[INFO] Loaded {} MAGs and {} KEGG module definitions",
        mag_kos.len(),
        modules.len()
    );

    let mag_list: Vec<(&String, &KoSet)> = mag_kos.iter().collect();
    let n_mags = mag_list.len();
    let n_mods = modules.len();

    // Evaluate module matrix in parallel across MAGs.
    let eval_matrix: Vec<Vec<ModuleEval>> = eval_parallel(&mag_list, cfg.threads, |kos| {
        modules
            .iter()
            .map(|m| m.expr.evaluate(kos, cfg.complex_mode))
            .collect()
    });

    // Write matrix TSV matching danaSeq `module_completeness.tsv` header.
    {
        let mut out = open_writer(&cfg.output)?;
        write!(out, "mag_id").map_err(|e| format!("Write error: {e}"))?;
        for m in &modules {
            write!(out, "\t{}:{}", m.id, m.name).map_err(|e| format!("Write error: {e}"))?;
        }
        writeln!(out).map_err(|e| format!("Write error: {e}"))?;

        for (mi, (mag_id, _)) in mag_list.iter().enumerate() {
            write!(out, "{mag_id}").map_err(|e| format!("Write error: {e}"))?;
            for ev in &eval_matrix[mi] {
                write!(out, "\t{:.3}", ev.completeness)
                    .map_err(|e| format!("Write error: {e}"))?;
            }
            writeln!(out).map_err(|e| format!("Write error: {e}"))?;
        }
        out.flush().map_err(|e| format!("Flush error: {e}"))?;
    }

    // Optional long-form table with step counts and completion status.
    if let Some(ref long_path) = cfg.long_out {
        let mut out = open_writer(long_path)?;
        out.write_all(
            b"mag_id\tmodule_id\tname\tcategory\tsteps_present\ttotal_steps\tcompleteness\tstatus\n",
        )
        .map_err(|e| format!("Write error: {e}"))?;
        for (mi, (mag_id, _)) in mag_list.iter().enumerate() {
            for (ki, m) in modules.iter().enumerate() {
                let ev = eval_matrix[mi][ki];
                let status = if ev.total_steps > 0 && ev.completeness >= 1.0 - 1e-9 {
                    "complete"
                } else if ev.completeness >= 0.75 {
                    "partial_high"
                } else if ev.completeness > 0.0 {
                    "partial"
                } else {
                    "absent"
                };
                writeln!(
                    out,
                    "{}\t{}\t{}\t{}\t{:.2}\t{}\t{:.3}\t{}",
                    mag_id,
                    m.id,
                    m.name,
                    m.category,
                    ev.steps_present,
                    ev.total_steps,
                    ev.completeness,
                    status
                )
                .map_err(|e| format!("Write error: {e}"))?;
            }
        }
        out.flush().map_err(|e| format!("Flush error: {e}"))?;
    }

    // Optional KEGG-Decoder biogeochemical function matrix.
    if let Some(ref dec_path) = cfg.decoder_out {
        let decoder_compiled: Vec<(&str, KeggExpr)> = DECODER_FUNCTIONS
            .iter()
            .map(|f| {
                let expr = KeggExpr::parse(f.definition)
                    .map_err(|e| format!("Decoder function {} parse error: {e}", f.name))?;
                Ok((f.name, expr))
            })
            .collect::<Result<Vec<_>, String>>()?;

        let dec_matrix: Vec<Vec<f64>> = eval_parallel(&mag_list, cfg.threads, |kos| {
            decoder_compiled
                .iter()
                .map(|(_, expr)| expr.evaluate(kos, cfg.complex_mode).completeness)
                .collect()
        });

        let mut out = open_writer(dec_path)?;
        write!(out, "Function").map_err(|e| format!("Write error: {e}"))?;
        for (name, _) in &decoder_compiled {
            write!(out, "\t{name}").map_err(|e| format!("Write error: {e}"))?;
        }
        writeln!(out).map_err(|e| format!("Write error: {e}"))?;

        for (mi, (mag_id, _)) in mag_list.iter().enumerate() {
            write!(out, "{mag_id}").map_err(|e| format!("Write error: {e}"))?;
            for &score in &dec_matrix[mi] {
                write!(out, "\t{score:.3}").map_err(|e| format!("Write error: {e}"))?;
            }
            writeln!(out).map_err(|e| format!("Write error: {e}"))?;
        }
        out.flush().map_err(|e| format!("Flush error: {e}"))?;
        eprintln!(
            "[INFO] Wrote KEGG-Decoder matrix ({n_mags} MAGs x {} functions) to {dec_path}",
            decoder_compiled.len()
        );
    }

    eprintln!(
        "[INFO] Wrote module completeness matrix ({n_mags} MAGs x {n_mods} modules) to {}",
        cfg.output
    );
    Ok((n_mags, n_mods))
}

fn eval_parallel<T, F>(mag_list: &[(&String, &KoSet)], threads: usize, f: F) -> Vec<T>
where
    T: Send,
    F: Fn(&KoSet) -> T + Sync,
{
    let n = mag_list.len();
    if n == 0 {
        return Vec::new();
    }
    let n_threads = threads.min(n).max(1);
    if n_threads == 1 || n < 4 {
        return mag_list.iter().map(|(_, kos)| f(kos)).collect();
    }
    let chunk_size = n.div_ceil(n_threads);
    let mut results: Vec<Vec<T>> = Vec::with_capacity(n_threads);
    std::thread::scope(|s| {
        let mut handles = Vec::new();
        for chunk in mag_list.chunks(chunk_size) {
            let f_ref = &f;
            handles.push(s.spawn(move || {
                chunk.iter().map(|(_, kos)| f_ref(kos)).collect::<Vec<T>>()
            }));
        }
        for h in handles {
            results.push(h.join().expect("worker thread panicked"));
        }
    });
    results.into_iter().flatten().collect()
}
