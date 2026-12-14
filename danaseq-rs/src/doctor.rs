//! Binary discovery, executable & `--help` verification, stage-grouped registry
//! auditing, and diagnostic table/JSON output.

use crate::json::{escape_str, format_opt_str, format_str_array};
use crate::registry::{lookup_crate, stage_crates, STAGES, TOOL_REGISTRY};
use crate::sha256::sha256_file;
use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::os::unix::fs::PermissionsExt;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

#[derive(Debug, Clone)]
pub struct BinaryReport {
    pub name: String,
    pub stage: String,
    pub rel_dir: String,
    pub role: String,
    pub path: PathBuf,
    pub found: bool,
    pub executable: bool,
    pub help_ok: bool,
    pub version: String,
    pub size_bytes: u64,
    pub sha256: String,
    pub sha8: String,
    pub note: Option<String>,
}

fn is_executable_file(path: &Path) -> bool {
    if let Ok(meta) = fs::metadata(path) {
        if meta.is_file() {
            return (meta.permissions().mode() & 0o111) != 0;
        }
    }
    false
}

/// Scans a flat binary directory (e.g. `/opt/danaseq-rust/bin` or `DANASEQ_BIN_DIR`)
/// for any registered tool not yet present in `found`.
fn scan_flat_dir(dir: &Path, found: &mut BTreeMap<String, PathBuf>) {
    if !dir.is_dir() {
        return;
    }
    for spec in TOOL_REGISTRY {
        if found.contains_key(spec.name) {
            continue;
        }
        let candidate = dir.join(spec.name);
        if is_executable_file(&candidate) {
            found.insert(spec.name.to_string(), candidate);
        }
    }
}

/// Scans registered crate paths (`<root>/<crate>/target/release/<crate>` and
/// `<root>/bbtools-rs/<crate>/target/release/<crate>`), flat directories (`<root>`,
/// `<root>/bin`, `DANASEQ_BIN_DIR`), and falls back to the running executable's directory
/// and `PATH` when no binaries are found under `root` or `DANASEQ_BIN_DIR`.
pub fn discover_binaries(root: &Path) -> BTreeMap<String, PathBuf> {
    let mut found = BTreeMap::new();

    for spec in TOOL_REGISTRY {
        let candidate = root
            .join(spec.rel_dir)
            .join("target")
            .join("release")
            .join(spec.name);
        if is_executable_file(&candidate) {
            found.insert(spec.name.to_string(), candidate);
        }
    }

    let mut scan_dirs = vec![root.to_path_buf()];
    let bbtools_dir = root.join("bbtools-rs");
    if bbtools_dir.is_dir() {
        scan_dirs.push(bbtools_dir);
    }

    for base in scan_dirs {
        let entries = match fs::read_dir(&base) {
            Ok(e) => e,
            Err(_) => continue,
        };
        for entry in entries.flatten() {
            let crate_dir = entry.path();
            if !crate_dir.is_dir() {
                continue;
            }
            let crate_name = match crate_dir.file_name().and_then(|s| s.to_str()) {
                Some(s) => s.to_string(),
                None => continue,
            };
            if crate_name == "bbtools-rs"
                || crate_name == "bin"
                || crate_name.starts_with('.')
                || found.contains_key(&crate_name)
            {
                continue;
            }
            let candidate = crate_dir.join("target").join("release").join(&crate_name);
            if is_executable_file(&candidate) {
                found.insert(crate_name, candidate);
                continue;
            }
            // Fallback: inspect target/release when the binary uses underscores instead of hyphens.
            let rel_dir = crate_dir.join("target").join("release");
            if let Ok(rel_entries) = fs::read_dir(&rel_dir) {
                for re in rel_entries.flatten() {
                    let p = re.path();
                    if !is_executable_file(&p) {
                        continue;
                    }
                    let fname = match p.file_name().and_then(|s| s.to_str()) {
                        Some(f) => f,
                        None => continue,
                    };
                    if fname.ends_with(".d")
                        || fname.ends_with(".so")
                        || fname.ends_with(".rlib")
                        || fname.contains('-') && !fname.ends_with("-rs") && fname != crate_name
                    {
                        continue;
                    }
                    if fname == crate_name || fname == crate_name.replace('-', "_") {
                        found.insert(crate_name.clone(), p);
                        break;
                    }
                }
            }
        }
    }

    // Check flat binary layouts under `<root>` and `<root>/bin`.
    scan_flat_dir(root, &mut found);
    scan_flat_dir(&root.join("bin"), &mut found);

    // Check explicit flat binary directory override via `DANASEQ_BIN_DIR`.
    if let Some(bin_dir_val) = std::env::var_os("DANASEQ_BIN_DIR") {
        for dir in std::env::split_paths(&bin_dir_val) {
            if !dir.as_os_str().is_empty() {
                scan_flat_dir(&dir, &mut found);
            }
        }
    }

    // If nothing matched under `root` or `DANASEQ_BIN_DIR`, check sibling executables and `PATH`.
    if found.is_empty() {
        if let Ok(exe) = std::env::current_exe() {
            if let Some(exe_dir) = exe.parent() {
                scan_flat_dir(exe_dir, &mut found);
            }
        }
        if let Some(path_var) = std::env::var_os("PATH") {
            for dir in std::env::split_paths(&path_var) {
                scan_flat_dir(&dir, &mut found);
            }
        }
    }

    found
}

/// Extracts a semantic version string from `--help` or `--version` output.
fn extract_version(text: &str) -> String {
    for line in text.lines() {
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        for tok in trimmed.split_whitespace() {
            let clean = tok.trim_start_matches('v').trim_end_matches(|c: char| {
                !c.is_ascii_alphanumeric() && c != '.'
            });
            let mut dots = 0usize;
            let mut digits = 0usize;
            let mut valid = !clean.is_empty();
            for ch in clean.chars() {
                if ch == '.' {
                    dots += 1;
                } else if ch.is_ascii_digit() {
                    digits += 1;
                } else {
                    valid = false;
                    break;
                }
            }
            if valid && dots >= 2 && digits >= 3 {
                return clean.to_string();
            }
        }
        break;
    }
    "unknown".to_string()
}

/// Inspects a single binary: verifies executable bit, runs `--help`, and hashes with SHA-256.
pub fn check_binary(name: &str, path: &Path) -> BinaryReport {
    let spec = lookup_crate(name);
    let stage = spec
        .map(|s| s.stage.to_string())
        .unwrap_or_else(|| "unregistered".to_string());
    let rel_dir = spec
        .map(|s| s.rel_dir.to_string())
        .unwrap_or_else(|| name.to_string());
    let role = spec.map(|s| s.role.to_string()).unwrap_or_default();

    let found = path.exists();
    let executable = is_executable_file(path);
    let size_bytes = fs::metadata(path).map(|m| m.len()).unwrap_or(0);
    let sha256 = if found {
        sha256_file(path).unwrap_or_default()
    } else {
        String::new()
    };
    let sha8 = if sha256.len() >= 8 {
        sha256[..8].to_string()
    } else {
        String::new()
    };

    let mut help_ok = false;
    let mut version = "unknown".to_string();
    let mut note = None;

    if executable {
        match Command::new(path)
            .arg("--help")
            .stdin(Stdio::null())
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .output()
        {
            Ok(out) => {
                let stdout = String::from_utf8_lossy(&out.stdout);
                let stderr = String::from_utf8_lossy(&out.stderr);
                let combined = if !stdout.trim().is_empty() {
                    stdout.as_ref()
                } else {
                    stderr.as_ref()
                };
                let code = out.status.code().unwrap_or(-1);
                help_ok = (code == 0 || code == 2) && !combined.trim().is_empty();
                version = extract_version(combined);
                if !help_ok {
                    note = Some(format!("--help exited with code {}", code));
                }
            }
            Err(e) => {
                note = Some(format!("spawn failed: {}", e));
            }
        }
        if version == "unknown" {
            if let Ok(out) = Command::new(path)
                .arg("--version")
                .stdin(Stdio::null())
                .stdout(Stdio::piped())
                .stderr(Stdio::piped())
                .output()
            {
                let stdout = String::from_utf8_lossy(&out.stdout);
                let stderr = String::from_utf8_lossy(&out.stderr);
                let combined = if !stdout.trim().is_empty() {
                    stdout.as_ref()
                } else {
                    stderr.as_ref()
                };
                let v = extract_version(combined);
                if v != "unknown" {
                    version = v;
                }
            }
        }
    } else if !found {
        note = Some("binary not found".to_string());
    } else {
        note = Some("not executable".to_string());
    }

    BinaryReport {
        name: name.to_string(),
        stage,
        rel_dir,
        role,
        path: path.to_path_buf(),
        found,
        executable,
        help_ok,
        version,
        size_bytes,
        sha256,
        sha8,
        note,
    }
}

pub fn run_doctor(root: &Path, json_out: Option<&Path>) -> Result<Vec<BinaryReport>, String> {
    let bins = discover_binaries(root);
    let mut reports = Vec::with_capacity(TOOL_REGISTRY.len());
    let mut seen: BTreeSet<String> = BTreeSet::new();

    for stage in STAGES {
        for spec in stage_crates(stage) {
            seen.insert(spec.name.to_string());
            let expected_path = bins.get(spec.name).cloned().unwrap_or_else(|| {
                root.join(spec.rel_dir)
                    .join("target")
                    .join("release")
                    .join(spec.name)
            });
            reports.push(check_binary(spec.name, &expected_path));
        }
    }

    for (name, path) in &bins {
        if !seen.contains(name) {
            reports.push(check_binary(name, path));
        }
    }

    println!(
        "{:<18} {:<26} {:<7} {:<8} {:>9} {:<10} {}",
        "CRATE", "STAGE", "STATUS", "VERSION", "SIZE_KB", "SHA8", "BINARY"
    );
    println!("{}", "-".repeat(120));

    let mut found_count = 0usize;
    let mut ok_count = 0usize;
    let mut total_bytes = 0u64;
    let mut stage_stats: BTreeMap<&str, (usize, usize, usize, Vec<String>)> = BTreeMap::new();
    for stage in STAGES {
        stage_stats.insert(*stage, (0, 0, 0, Vec::new()));
    }

    for r in &reports {
        if r.found {
            found_count += 1;
        }
        let status = if r.executable && r.help_ok {
            ok_count += 1;
            "OK"
        } else if !r.found {
            "MISSING"
        } else {
            "FAIL"
        };
        total_bytes += r.size_bytes;

        if let Some(entry) = stage_stats.get_mut(r.stage.as_str()) {
            entry.0 += 1;
            if r.found {
                entry.1 += 1;
            }
            if r.executable && r.help_ok {
                entry.2 += 1;
            }
            entry.3.push(r.name.clone());
        }

        println!(
            "{:<18} {:<26} {:<7} {:<8} {:>9.1} {:<10} {}",
            r.name,
            r.stage,
            status,
            r.version,
            (r.size_bytes as f64) / 1024.0,
            if r.sha8.is_empty() { "-" } else { &r.sha8 },
            r.path.display()
        );
    }

    println!("{}", "-".repeat(120));
    println!("Stage summary:");
    for stage in STAGES {
        if let Some((total, found, ok, _)) = stage_stats.get(stage) {
            println!("  {:<26} {}/{} OK ({} found)", stage, ok, total, found);
        }
    }
    println!("{}", "-".repeat(120));
    println!(
        "Verified {}/{} registered pure-Rust binaries under {} (found: {}, total {:.2} MiB)",
        ok_count,
        reports.len(),
        root.display(),
        found_count,
        (total_bytes as f64) / (1024.0 * 1024.0)
    );

    if let Some(jpath) = json_out {
        if let Some(parent) = jpath.parent() {
            fs::create_dir_all(parent)
                .map_err(|e| format!("failed to create {}: {}", parent.display(), e))?;
        }
        let mut s = String::from("{\n");
        s.push_str(&format!(
            "  \"version\": {},\n",
            escape_str(env!("CARGO_PKG_VERSION"))
        ));
        s.push_str(&format!(
            "  \"root\": {},\n",
            escape_str(&root.display().to_string())
        ));
        s.push_str(&format!(
            "  \"registered_crates\": {},\n",
            TOOL_REGISTRY.len()
        ));
        s.push_str(&format!("  \"total_binaries\": {},\n", reports.len()));
        s.push_str(&format!("  \"found_binaries\": {},\n", found_count));
        s.push_str(&format!("  \"verified_ok\": {},\n", ok_count));
        s.push_str(&format!("  \"total_size_bytes\": {},\n", total_bytes));

        s.push_str("  \"stages\": {\n");
        for (idx, stage) in STAGES.iter().enumerate() {
            let (total, found, ok, crates) = stage_stats.get(stage).unwrap();
            s.push_str(&format!("    {}: {{\n", escape_str(stage)));
            s.push_str(&format!("      \"total\": {},\n", total));
            s.push_str(&format!("      \"found\": {},\n", found));
            s.push_str(&format!("      \"verified_ok\": {},\n", ok));
            s.push_str(&format!("      \"crates\": {}\n", format_str_array(crates)));
            if idx + 1 < STAGES.len() {
                s.push_str("    },\n");
            } else {
                s.push_str("    }\n");
            }
        }
        s.push_str("  },\n");

        s.push_str("  \"binaries\": [\n");
        for (i, r) in reports.iter().enumerate() {
            s.push_str("    {\n");
            s.push_str(&format!("      \"name\": {},\n", escape_str(&r.name)));
            s.push_str(&format!("      \"stage\": {},\n", escape_str(&r.stage)));
            s.push_str(&format!("      \"rel_dir\": {},\n", escape_str(&r.rel_dir)));
            s.push_str(&format!("      \"role\": {},\n", escape_str(&r.role)));
            s.push_str(&format!(
                "      \"path\": {},\n",
                escape_str(&r.path.display().to_string())
            ));
            s.push_str(&format!("      \"found\": {},\n", r.found));
            s.push_str(&format!("      \"executable\": {},\n", r.executable));
            s.push_str(&format!("      \"help_ok\": {},\n", r.help_ok));
            s.push_str(&format!("      \"version\": {},\n", escape_str(&r.version)));
            s.push_str(&format!("      \"size_bytes\": {},\n", r.size_bytes));
            s.push_str(&format!("      \"sha256\": {},\n", escape_str(&r.sha256)));
            s.push_str(&format!("      \"sha8\": {},\n", escape_str(&r.sha8)));
            s.push_str(&format!(
                "      \"note\": {}\n",
                format_opt_str(r.note.as_deref())
            ));
            if i + 1 < reports.len() {
                s.push_str("    },\n");
            } else {
                s.push_str("    }\n");
            }
        }
        s.push_str("  ]\n}\n");
        fs::write(jpath, s)
            .map_err(|e| format!("failed to write {}: {}", jpath.display(), e))?;
    }

    Ok(reports)
}
