//! File I/O with native `libz` gzip streaming, FASTA/FAA parsing, and GTDB TSV loaders.

use std::collections::HashMap;
use std::ffi::{c_char, c_int, c_uint, c_void, CStr, CString};
use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, Read};
use std::path::{Path, PathBuf};

#[link(name = "z")]
extern "C" {
    fn gzopen(path: *const c_char, mode: *const c_char) -> *mut c_void;
    fn gzbuffer(file: *mut c_void, size: c_uint) -> c_int;
    fn gzread(file: *mut c_void, buf: *mut c_void, len: c_uint) -> c_int;
    fn gzclose(file: *mut c_void) -> c_int;
    fn gzerror(file: *mut c_void, errnum: *mut c_int) -> *const c_char;
}

/// Streaming gzip reader backed by system `libz`.
pub struct GzReader {
    handle: *mut c_void,
}

impl GzReader {
    pub fn open(path: &Path) -> io::Result<Self> {
        let c_path = CString::new(path.to_string_lossy().as_bytes())
            .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "path contains NUL byte"))?;
        let c_mode = CString::new("rb").unwrap();
        let handle = unsafe { gzopen(c_path.as_ptr(), c_mode.as_ptr()) };
        if handle.is_null() {
            return Err(io::Error::new(
                io::ErrorKind::NotFound,
                format!("gzopen failed for {}", path.display()),
            ));
        }
        unsafe {
            gzbuffer(handle, 256 * 1024);
        }
        Ok(Self { handle })
    }

    fn last_gz_error(&self) -> io::Error {
        let mut errnum: c_int = 0;
        let msg = unsafe {
            let ptr = gzerror(self.handle, &mut errnum);
            if ptr.is_null() {
                "unknown zlib error".to_string()
            } else {
                CStr::from_ptr(ptr).to_string_lossy().into_owned()
            }
        };
        io::Error::new(io::ErrorKind::Other, format!("zlib error ({errnum}): {msg}"))
    }
}

impl Read for GzReader {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }
        let len = buf.len().min(i32::MAX as usize) as c_uint;
        let n = unsafe { gzread(self.handle, buf.as_mut_ptr() as *mut c_void, len) };
        if n < 0 {
            Err(self.last_gz_error())
        } else if n == 0 {
            let mut errnum: c_int = 0;
            let ptr = unsafe { gzerror(self.handle, &mut errnum) };
            if errnum != 0 {
                let msg = if ptr.is_null() {
                    "truncated gzip stream".to_string()
                } else {
                    unsafe { CStr::from_ptr(ptr) }.to_string_lossy().into_owned()
                };
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    format!("zlib EOF error ({errnum}): {msg}"),
                ));
            }
            Ok(0)
        } else {
            Ok(n as usize)
        }
    }
}

impl Drop for GzReader {
    fn drop(&mut self) {
        if !self.handle.is_null() {
            unsafe {
                gzclose(self.handle);
            }
            self.handle = std::ptr::null_mut();
        }
    }
}

/// Opens a plain or `.gz`-compressed file as a buffered reader.
pub fn open_maybe_gz(path: &Path) -> Result<Box<dyn BufRead>, String> {
    let is_gz = path
        .extension()
        .and_then(|e| e.to_str())
        .map(|e| e.eq_ignore_ascii_case("gz"))
        .unwrap_or(false);
    if is_gz {
        let gz = GzReader::open(path)
            .map_err(|e| format!("failed to open gzip file {}: {}", path.display(), e))?;
        Ok(Box::new(BufReader::with_capacity(256 * 1024, gz)))
    } else {
        let file =
            File::open(path).map_err(|e| format!("failed to open {}: {}", path.display(), e))?;
        Ok(Box::new(BufReader::with_capacity(256 * 1024, file)))
    }
}

/// One FASTA or FAA sequence record with uppercase ASCII bytes.
#[derive(Debug, Clone)]
pub struct FastaRecord {
    pub id: String,
    pub seq: Vec<u8>,
}

/// Reads all sequence records from a plain or gzipped FASTA/FAA file.
pub fn read_fasta(path: &Path) -> Result<Vec<FastaRecord>, String> {
    let mut reader = open_maybe_gz(path)?;
    let mut records = Vec::new();
    let mut cur_id: Option<String> = None;
    let mut cur_seq: Vec<u8> = Vec::new();
    let mut line = Vec::with_capacity(1024);

    loop {
        line.clear();
        let n = reader
            .read_until(b'\n', &mut line)
            .map_err(|e| format!("read error in {}: {}", path.display(), e))?;
        if n == 0 {
            break;
        }
        while matches!(line.last(), Some(b'\n' | b'\r')) {
            line.pop();
        }
        if line.is_empty() {
            continue;
        }
        if line[0] == b'>' {
            if let Some(id) = cur_id.take() {
                records.push(FastaRecord {
                    id,
                    seq: std::mem::take(&mut cur_seq),
                });
            }
            let header = &line[1..];
            let end = header
                .iter()
                .position(|&b| b == b' ' || b == b'\t')
                .unwrap_or(header.len());
            cur_id = Some(String::from_utf8_lossy(&header[..end]).into_owned());
        } else if cur_id.is_some() {
            for &b in &line {
                if !b.is_ascii_whitespace() {
                    cur_seq.push(b.to_ascii_uppercase());
                }
            }
        }
    }
    if let Some(id) = cur_id {
        records.push(FastaRecord { id, seq: cur_seq });
    }
    Ok(records)
}

/// Extracts a canonical genome identifier from a FASTA/FAA filename by stripping
/// `.gz` and standard sequence extensions (`.fasta`, `.fna`, `.fa`, `.faa`).
pub fn genome_stem(path: &Path) -> String {
    let name = path
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or_default();
    let s = strip_suffix_ci(name, ".gz").unwrap_or(name);
    for ext in &[".fasta", ".fna", ".fa", ".faa"] {
        if let Some(stem) = strip_suffix_ci(s, ext) {
            return stem.to_string();
        }
    }
    s.to_string()
}

fn strip_suffix_ci<'a>(s: &'a str, suffix: &str) -> Option<&'a str> {
    if s.len() >= suffix.len() {
        let split = s.len() - suffix.len();
        if s.is_char_boundary(split) && s[split..].eq_ignore_ascii_case(suffix) {
            return Some(&s[..split]);
        }
    }
    None
}

/// Checks whether a filename matches an optional extension filter or default FASTA extensions.
fn matches_fasta_ext(name: &str, ext_filter: Option<&str>) -> bool {
    let base = strip_suffix_ci(name, ".gz").unwrap_or(name);
    if let Some(ext) = ext_filter {
        let dot_ext = if ext.starts_with('.') {
            ext.to_string()
        } else {
            format!(".{}", ext)
        };
        return strip_suffix_ci(base, &dot_ext).is_some()
            || strip_suffix_ci(name, &dot_ext).is_some();
    }
    strip_suffix_ci(base, ".fa").is_some()
        || strip_suffix_ci(base, ".fna").is_some()
        || strip_suffix_ci(base, ".fasta").is_some()
}

/// Collects `(genome_id, path)` pairs from a directory in deterministic sorted order,
/// rejecting duplicate genome IDs.
pub fn collect_fasta_files(
    dir: &Path,
    ext_filter: Option<&str>,
) -> Result<Vec<(String, PathBuf)>, String> {
    let entries = fs::read_dir(dir)
        .map_err(|e| format!("failed to read directory {}: {}", dir.display(), e))?;
    let mut files = Vec::new();
    for entry in entries {
        let entry = entry.map_err(|e| format!("directory entry error: {}", e))?;
        let path = entry.path();
        if !path.is_file() {
            continue;
        }
        let name = match path.file_name().and_then(|s| s.to_str()) {
            Some(n) => n,
            None => continue,
        };
        if matches_fasta_ext(name, ext_filter) {
            let stem = genome_stem(&path);
            files.push((stem, path));
        }
    }
    files.sort_by(|a, b| a.0.cmp(&b.0).then_with(|| a.1.cmp(&b.1)));
    for pair in files.windows(2) {
        if pair[0].0 == pair[1].0 {
            return Err(format!(
                "duplicate genome ID '{}' in {}: '{}' collides with '{}'",
                pair[0].0,
                dir.display(),
                pair[0].1.display(),
                pair[1].1.display()
            ));
        }
    }
    Ok(files)
}

/// Builds a map from `genome_id` to protein `.faa[.gz]` file path inside a directory,
/// rejecting duplicate protein stems.
pub fn collect_protein_files(dir: &Path) -> Result<HashMap<String, PathBuf>, String> {
    let entries = fs::read_dir(dir)
        .map_err(|e| format!("failed to read proteins directory {}: {}", dir.display(), e))?;
    let mut files = Vec::new();
    for entry in entries {
        let entry = entry.map_err(|e| format!("directory entry error: {}", e))?;
        let path = entry.path();
        if !path.is_file() {
            continue;
        }
        let name = match path.file_name().and_then(|s| s.to_str()) {
            Some(n) => n,
            None => continue,
        };
        let base = strip_suffix_ci(name, ".gz").unwrap_or(name);
        if strip_suffix_ci(base, ".faa").is_some()
            || strip_suffix_ci(base, ".fa").is_some()
            || strip_suffix_ci(base, ".fasta").is_some()
        {
            files.push((genome_stem(&path), path));
        }
    }
    files.sort_by(|a, b| a.0.cmp(&b.0).then_with(|| a.1.cmp(&b.1)));
    for pair in files.windows(2) {
        if pair[0].0 == pair[1].0 {
            return Err(format!(
                "duplicate protein file ID '{}' in {}: '{}' collides with '{}'",
                pair[0].0,
                dir.display(),
                pair[0].1.display(),
                pair[1].1.display()
            ));
        }
    }
    Ok(files.into_iter().collect())
}

/// Reads a 2-column GTDB taxonomy TSV (`genome_id\td__...;p__...;...;s__...`).
pub fn read_taxonomy_tsv(path: &Path) -> Result<HashMap<String, String>, String> {
    let reader = open_maybe_gz(path)?;
    let mut map = HashMap::new();
    for (idx, line_res) in reader.lines().enumerate() {
        let line = line_res
            .map_err(|e| format!("error reading taxonomy {}: {}", path.display(), e))?;
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let mut parts = trimmed.split('\t');
        let id = match parts.next() {
            Some(v) => v.trim(),
            None => continue,
        };
        let tax = match parts.next() {
            Some(v) => v.trim(),
            None => {
                return Err(format!(
                    "taxonomy line {} missing tab separator: {}",
                    idx + 1,
                    trimmed
                ))
            }
        };
        if idx == 0 && !tax.starts_with("d__") {
            // Skip header row.
            continue;
        }
        map.insert(id.to_string(), tax.to_string());
    }
    Ok(map)
}

/// Reads optional GTDB species ANI radii TSV (`s__Species\tref_id\tradius` or `ref_id\tradius`).
pub fn read_radii_tsv(path: &Path) -> Result<(HashMap<String, f32>, HashMap<String, f32>), String> {
    let reader = open_maybe_gz(path)?;
    let mut by_genome = HashMap::new();
    let mut by_species = HashMap::new();
    for line_res in reader.lines() {
        let line = line_res
            .map_err(|e| format!("error reading radii {}: {}", path.display(), e))?;
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        if cols.len() >= 3 {
            if let Ok(r) = cols[2].trim().parse::<f32>() {
                by_species.insert(cols[0].trim().to_string(), r);
                by_genome.insert(cols[1].trim().to_string(), r);
            }
        } else if cols.len() == 2 {
            if let Ok(r) = cols[1].trim().parse::<f32>() {
                if cols[0].starts_with("s__") {
                    by_species.insert(cols[0].trim().to_string(), r);
                } else {
                    by_genome.insert(cols[0].trim().to_string(), r);
                }
            }
        }
    }
    Ok((by_genome, by_species))
}

/// Parses `RED_DIST_BAC_DICT` and `RED_DIST_ARC_DICT` rank medians from GTDB-Tk `metadata.txt`.
pub fn read_metadata_red(path: &Path) -> Result<([f64; 7], [f64; 7]), String> {
    let content = fs::read_to_string(path)
        .map_err(|e| format!("failed to read metadata {}: {}", path.display(), e))?;
    let mut bac = crate::taxonomy::RED_BAC_R232;
    let mut arc = crate::taxonomy::RED_ARC_R232;

    for line in content.lines() {
        let trimmed = line.trim();
        if let Some(rest) = trimmed.strip_prefix("RED_DIST_BAC_DICT=") {
            parse_red_dict_into(rest, &mut bac)?;
        } else if let Some(rest) = trimmed.strip_prefix("RED_DIST_ARC_DICT=") {
            parse_red_dict_into(rest, &mut arc)?;
        }
    }
    Ok((bac, arc))
}

fn parse_red_dict_into(dict_str: &str, out: &mut [f64; 7]) -> Result<(), String> {
    let inner = dict_str
        .trim()
        .trim_start_matches('{')
        .trim_end_matches('}');
    for entry in inner.split(',') {
        let entry = entry.trim();
        if entry.is_empty() {
            continue;
        }
        let mut kv = entry.splitn(2, ':');
        let k = kv
            .next()
            .unwrap_or("")
            .trim()
            .trim_matches('"')
            .trim_matches('\'');
        let v_str = kv.next().unwrap_or("").trim();
        let val: f64 = v_str
            .parse()
            .map_err(|_| format!("invalid RED value '{}' for key '{}'", v_str, k))?;
        let idx = match k {
            "d__" => 0,
            "p__" => 1,
            "c__" => 2,
            "o__" => 3,
            "f__" => 4,
            "g__" => 5,
            "s__" => 6,
            _ => continue,
        };
        out[idx] = val;
    }
    out[6] = 1.0;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_gzip_reader_valid_truncated_missing_footer_and_bad_trailer() {
        use std::io::Write;
        use std::process::{Command, Stdio};

        let dir = std::env::temp_dir().join(format!(
            "gtdb_place_rs_gz_test_{}",
            std::process::id()
        ));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();

        let mut payload = String::new();
        for i in 0..20_000u32 {
            payload.push_str(&format!("line_{:05}_ACGTACGT\n", i));
        }
        let payload_bytes = payload.as_bytes();

        let mut child = Command::new("gzip")
            .arg("-c")
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .spawn()
            .unwrap();
        child.stdin.as_mut().unwrap().write_all(payload_bytes).unwrap();
        let output = child.wait_with_output().unwrap();
        assert!(output.status.success());
        let gz_bytes = output.stdout;
        assert!(gz_bytes.len() > 64);

        // 1. Intact control succeeds with full uncompressed payload.
        let valid_path = dir.join("valid.txt.gz");
        fs::write(&valid_path, &gz_bytes).unwrap();
        let mut out = Vec::new();
        open_maybe_gz(&valid_path).unwrap().read_to_end(&mut out).unwrap();
        assert_eq!(out, payload_bytes);

        // 2. Truncated payload returns an error.
        let half_path = dir.join("half.txt.gz");
        fs::write(&half_path, &gz_bytes[..gz_bytes.len() / 2]).unwrap();
        let mut buf = Vec::new();
        assert!(
            open_maybe_gz(&half_path).unwrap().read_to_end(&mut buf).is_err(),
            "truncated gzip payload must return error"
        );

        // 3. Missing 8-byte footer returns an error.
        let no_footer_path = dir.join("no_footer.txt.gz");
        fs::write(&no_footer_path, &gz_bytes[..gz_bytes.len() - 8]).unwrap();
        buf.clear();
        assert!(
            open_maybe_gz(&no_footer_path).unwrap().read_to_end(&mut buf).is_err(),
            "gzip stream missing footer must return error"
        );

        // 4. Corrupted trailer CRC byte returns an error.
        let mut bad_crc = gz_bytes.clone();
        let crc_idx = bad_crc.len() - 6;
        bad_crc[crc_idx] ^= 0xff;
        let bad_crc_path = dir.join("bad_crc.txt.gz");
        fs::write(&bad_crc_path, &bad_crc).unwrap();
        buf.clear();
        assert!(
            open_maybe_gz(&bad_crc_path).unwrap().read_to_end(&mut buf).is_err(),
            "gzip stream with corrupted trailer must return error"
        );

        // 5. Concatenated multi-member gzip succeeds and truncated second member fails.
        let mut pair = gz_bytes.clone();
        pair.extend_from_slice(&gz_bytes);
        let pair_path = dir.join("pair.txt.gz");
        fs::write(&pair_path, &pair).unwrap();
        buf.clear();
        open_maybe_gz(&pair_path).unwrap().read_to_end(&mut buf).unwrap();
        assert_eq!(buf.len(), payload_bytes.len() * 2);

        let mut pair_trunc = gz_bytes.clone();
        pair_trunc.extend_from_slice(&gz_bytes[..gz_bytes.len() / 2]);
        let pair_trunc_path = dir.join("pair_trunc.txt.gz");
        fs::write(&pair_trunc_path, &pair_trunc).unwrap();
        buf.clear();
        assert!(
            open_maybe_gz(&pair_trunc_path).unwrap().read_to_end(&mut buf).is_err(),
            "multi-member gzip with truncated second member must return error"
        );

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_collect_fasta_and_protein_files_reject_duplicate_ids() {
        let root = std::env::temp_dir().join(format!(
            "gtdb_place_rs_dup_ids_{}",
            std::process::id()
        ));
        let _ = fs::remove_dir_all(&root);
        let genomes_dir = root.join("genomes");
        let proteins_dir = root.join("proteins");
        fs::create_dir_all(&genomes_dir).unwrap();
        fs::create_dir_all(&proteins_dir).unwrap();

        let fna = genomes_dir.join("sample.fna");
        let fna_gz = genomes_dir.join("sample.fna.gz");
        fs::write(&fna, ">c1\nACGT\n").unwrap();
        fs::write(&fna_gz, b"dummy").unwrap();

        let err_fa = collect_fasta_files(&genomes_dir, None).unwrap_err();
        assert!(err_fa.contains("sample"));
        assert!(err_fa.contains(&fna.display().to_string()));
        assert!(err_fa.contains(&fna_gz.display().to_string()));

        let faa = proteins_dir.join("sample.faa");
        let faa_gz = proteins_dir.join("sample.faa.gz");
        fs::write(&faa, ">p1\nMAAA\n").unwrap();
        fs::write(&faa_gz, b"dummy").unwrap();

        let err_prot = collect_protein_files(&proteins_dir).unwrap_err();
        assert!(err_prot.contains("sample"));
        assert!(err_prot.contains(&faa.display().to_string()));
        assert!(err_prot.contains(&faa_gz.display().to_string()));

        let _ = fs::remove_dir_all(&root);
    }
}
