//! File I/O with native `libz` gzip streaming, FASTA parsing, and distance matrix loaders/writers.

use std::collections::HashMap;
use std::ffi::{c_char, c_int, c_uint, c_void, CString};
use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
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
}

impl Read for GzReader {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }
        let len = buf.len().min(i32::MAX as usize) as c_uint;
        let n = unsafe { gzread(self.handle, buf.as_mut_ptr() as *mut c_void, len) };
        if n < 0 {
            let mut errnum: c_int = 0;
            let ptr = unsafe { gzerror(self.handle, &mut errnum) };
            let msg = if ptr.is_null() {
                "gzread error".to_string()
            } else {
                unsafe { std::ffi::CStr::from_ptr(ptr) }
                    .to_string_lossy()
                    .into_owned()
            };
            Err(io::Error::new(io::ErrorKind::Other, msg))
        } else if n == 0 {
            let mut errnum: c_int = 0;
            let ptr = unsafe { gzerror(self.handle, &mut errnum) };
            if errnum != 0 {
                let msg = if ptr.is_null() {
                    format!("truncated or corrupt gzip stream (zlib err {errnum})")
                } else {
                    unsafe { std::ffi::CStr::from_ptr(ptr) }
                        .to_string_lossy()
                        .into_owned()
                };
                return Err(io::Error::new(io::ErrorKind::UnexpectedEof, msg));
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

/// Streams FASTA records from a plain or `.gz` file without loading the entire file into memory.
pub fn for_each_fasta_record<F>(path: &Path, mut cb: F) -> Result<usize, String>
where
    F: FnMut(&str, &[u8]),
{
    let mut reader = open_maybe_gz(path)?;
    let mut line = Vec::with_capacity(1024);
    let mut header = String::new();
    let mut seq: Vec<u8> = Vec::with_capacity(16 * 1024);
    let mut count = 0usize;
    let mut in_record = false;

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
            if in_record {
                cb(&header, &seq);
                count += 1;
                seq.clear();
            }
            let raw = std::str::from_utf8(&line[1..]).unwrap_or("").trim();
            header.clear();
            header.push_str(raw.split_whitespace().next().unwrap_or(raw));
            in_record = true;
        } else if in_record {
            for &b in &line {
                if !b.is_ascii_whitespace() {
                    seq.push(b);
                }
            }
        }
    }
    if in_record {
        cb(&header, &seq);
        count += 1;
    }
    Ok(count)
}

/// Checks whether a filename has a recognized FASTA extension (plain or `.gz`).
pub fn is_fasta_path(path: &Path) -> bool {
    let name = match path.file_name().and_then(|s| s.to_str()) {
        Some(n) => n.to_ascii_lowercase(),
        None => return false,
    };
    let stem = name.strip_suffix(".gz").unwrap_or(&name);
    stem.ends_with(".fa")
        || stem.ends_with(".fna")
        || stem.ends_with(".fasta")
        || stem.ends_with(".faa")
        || stem.ends_with(".fas")
}

/// Derives a clean taxon name from a genome FASTA path by stripping `.gz` and FASTA extensions.
pub fn taxon_name_from_path(path: &Path) -> String {
    let name = path
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("unknown");
    let no_gz = if name.len() > 3 && name[name.len() - 3..].eq_ignore_ascii_case(".gz") {
        &name[..name.len() - 3]
    } else {
        name
    };
    for ext in [".fasta", ".fna", ".faa", ".fas", ".fa"] {
        if no_gz.len() > ext.len()
            && no_gz[no_gz.len() - ext.len()..].eq_ignore_ascii_case(ext)
        {
            return no_gz[..no_gz.len() - ext.len()].to_string();
        }
    }
    no_gz.to_string()
}

/// Resolves `--genomes` arguments, which may be directories, FASTA files, or newline-delimited lists.
pub fn collect_genome_files(inputs: &[PathBuf]) -> Result<Vec<PathBuf>, String> {
    let mut out: Vec<PathBuf> = Vec::new();
    for p in inputs {
        if p.is_dir() {
            let mut dir_files: Vec<PathBuf> = Vec::new();
            let entries = fs::read_dir(p)
                .map_err(|e| format!("failed to read directory {}: {}", p.display(), e))?;
            for entry in entries {
                let entry = entry.map_err(|e| format!("dir entry error: {}", e))?;
                let ep = entry.path();
                if ep.is_file() && is_fasta_path(&ep) {
                    dir_files.push(ep);
                }
            }
            dir_files.sort();
            out.extend(dir_files);
        } else if p.is_file() {
            if is_fasta_path(p) {
                out.push(p.clone());
            } else {
                // Treat as a file list (one path per line).
                let f = File::open(p)
                    .map_err(|e| format!("failed to open genome list {}: {}", p.display(), e))?;
                let r = BufReader::new(f);
                for line in r.lines() {
                    let line = line.map_err(|e| format!("read error: {}", e))?;
                    let trimmed = line.trim();
                    if trimmed.is_empty() || trimmed.starts_with('#') {
                        continue;
                    }
                    let gp = PathBuf::from(trimmed);
                    if !gp.exists() {
                        return Err(format!(
                            "genome path in list {} does not exist: {}",
                            p.display(),
                            gp.display()
                        ));
                    }
                    out.push(gp);
                }
            }
        } else {
            return Err(format!("input path does not exist: {}", p.display()));
        }
    }
    if out.is_empty() {
        return Err("no genome FASTA files found".to_string());
    }
    Ok(out)
}

/// Symmetric pairwise distance matrix with taxon labels.
#[derive(Clone, Debug)]
pub struct DistanceMatrix {
    pub names: Vec<String>,
    pub data: Vec<f64>,
}

impl DistanceMatrix {
    pub fn new(names: Vec<String>) -> Self {
        let n = names.len();
        Self {
            names,
            data: vec![0.0; n * n],
        }
    }

    pub fn from_data(names: Vec<String>, data: Vec<f64>) -> Result<Self, String> {
        let n = names.len();
        if data.len() != n * n {
            return Err(format!(
                "distance data length {} does not match {}x{}",
                data.len(),
                n,
                n
            ));
        }
        Ok(Self { names, data })
    }

    #[inline]
    pub fn n(&self) -> usize {
        self.names.len()
    }

    #[inline]
    pub fn get(&self, i: usize, j: usize) -> f64 {
        self.data[i * self.names.len() + j]
    }

    #[inline]
    pub fn set(&mut self, i: usize, j: usize, v: f64) {
        let n = self.names.len();
        self.data[i * n + j] = v;
    }

    #[inline]
    pub fn set_sym(&mut self, i: usize, j: usize, v: f64) {
        let n = self.names.len();
        self.data[i * n + j] = v;
        self.data[j * n + i] = v;
    }

    /// Enforces exact symmetry, zero diagonal, and finite non-negative entries.
    pub fn symmetrize(&mut self) {
        let n = self.n();
        for i in 0..n {
            self.set(i, i, 0.0);
            for j in (i + 1)..n {
                let a = self.get(i, j);
                let b = self.get(j, i);
                let v = if a.is_finite() && b.is_finite() {
                    0.5 * (a + b)
                } else if a.is_finite() {
                    a
                } else if b.is_finite() {
                    b
                } else {
                    1.0
                }
                .max(0.0);
                self.set_sym(i, j, v);
            }
        }
    }

    /// Writes a square tab-separated distance matrix with taxon header.
    pub fn write_tsv(&self, path: &Path) -> Result<(), String> {
        let file = File::create(path)
            .map_err(|e| format!("failed to create {}: {}", path.display(), e))?;
        let mut w = BufWriter::new(file);
        write!(w, "taxon").map_err(|e| format!("write error: {}", e))?;
        for name in &self.names {
            write!(w, "\t{}", name).map_err(|e| format!("write error: {}", e))?;
        }
        writeln!(w).map_err(|e| format!("write error: {}", e))?;
        let n = self.n();
        for i in 0..n {
            write!(w, "{}", self.names[i]).map_err(|e| format!("write error: {}", e))?;
            for j in 0..n {
                write!(w, "\t{:.6}", self.get(i, j)).map_err(|e| format!("write error: {}", e))?;
            }
            writeln!(w).map_err(|e| format!("write error: {}", e))?;
        }
        w.flush().map_err(|e| format!("flush error: {}", e))?;
        Ok(())
    }

    /// Reads a distance matrix from PHYLIP (square or lower-triangular), square TSV,
    /// `sketch-rs dist` TSV, or 3-column pairwise TSV.
    pub fn read_auto(path: &Path) -> Result<Self, String> {
        let reader = open_maybe_gz(path)?;
        let mut lines: Vec<String> = Vec::new();
        for line in reader.lines() {
            let l = line.map_err(|e| format!("read error in {}: {}", path.display(), e))?;
            if !l.trim().is_empty() {
                lines.push(l);
            }
        }
        if lines.is_empty() {
            return Err(format!("empty distance file: {}", path.display()));
        }

        // Check PHYLIP format: first non-empty line is a single positive integer N.
        let first_tokens: Vec<&str> = lines[0].split_whitespace().collect();
        if first_tokens.len() == 1 {
            if let Ok(n) = first_tokens[0].parse::<usize>() {
                if n >= 2 {
                    return Self::parse_phylip(n, &lines[1..]);
                }
            }
        }

        // Check `sketch-rs dist` pairwise TSV header.
        let first_cols: Vec<&str> = lines[0].split('\t').map(|s| s.trim()).collect();
        if first_cols.len() >= 7
            && first_cols[0].eq_ignore_ascii_case("genome_a")
            && first_cols[1].eq_ignore_ascii_case("genome_b")
        {
            return Self::parse_sketch_rs_dist(&first_cols, &lines[1..]);
        }

        // Check square TSV matrix using shape and row/column label agreement before 3-column pairwise detection.
        if let Some(has_header) = Self::detect_square_tsv(&lines) {
            return Self::parse_square_tsv_with_header(&lines, has_header);
        }

        // Check 3-column pairwise TSV (taxon_a \t taxon_b \t dist).
        if first_cols.len() == 3 && lines.len() >= 2 {
            let second_cols: Vec<&str> = lines[1].split('\t').map(|s| s.trim()).collect();
            if second_cols.len() == 3 && second_cols[2].parse::<f64>().is_ok() {
                let start = if first_cols[2].parse::<f64>().is_ok() {
                    0
                } else {
                    1
                };
                return Self::parse_pairwise_tsv(&lines[start..]);
            }
        }

        // Otherwise parse as square TSV matrix.
        Self::parse_square_tsv(&lines)
    }

    fn parse_phylip(n: usize, body: &[String]) -> Result<Self, String> {
        // Attempt lower-triangular vs square PHYLIP.
        // In relaxed PHYLIP, each taxon row starts with a name followed by numbers, possibly wrapped.
        // Detect lower-triangular: row 0 has 0 numbers (just the taxon name) and row 1 has 1 number.
        let mut names: Vec<String> = Vec::with_capacity(n);
        let mut rows: Vec<Vec<f64>> = Vec::with_capacity(n);

        let is_lower_tri = if body.len() >= n {
            let t0: Vec<&str> = body[0].split_whitespace().collect();
            let t1: Vec<&str> = body[1].split_whitespace().collect();
            t0.len() == 1 && t1.len() == 2 && t1[1].parse::<f64>().is_ok()
        } else {
            false
        };

        if is_lower_tri {
            let mut idx = 0usize;
            for r in 0..n {
                if idx >= body.len() {
                    return Err("truncated lower-triangular PHYLIP matrix".to_string());
                }
                let mut toks: Vec<&str> = body[idx].split_whitespace().collect();
                idx += 1;
                if toks.is_empty() {
                    return Err("empty row in PHYLIP matrix".to_string());
                }
                names.push(toks[0].to_string());
                let mut vals: Vec<f64> = Vec::with_capacity(r);
                for &s in &toks[1..] {
                    vals.push(
                        s.parse::<f64>()
                            .map_err(|_| format!("invalid PHYLIP float '{}'", s))?,
                    );
                }
                while vals.len() < r {
                    if idx >= body.len() {
                        return Err("truncated lower-triangular PHYLIP row".to_string());
                    }
                    toks = body[idx].split_whitespace().collect();
                    idx += 1;
                    for &s in &toks {
                        vals.push(
                            s.parse::<f64>()
                                .map_err(|_| format!("invalid PHYLIP float '{}'", s))?,
                        );
                    }
                }
                rows.push(vals);
            }
            let mut dm = Self::new(names);
            for i in 0..n {
                for j in 0..i {
                    dm.set_sym(i, j, rows[i][j]);
                }
            }
            dm.symmetrize();
            return Ok(dm);
        }

        // Square PHYLIP (possibly line-wrapped).
        let mut tokens: Vec<&str> = Vec::new();
        for l in body {
            tokens.extend(l.split_whitespace());
        }
        let expected = n * (n + 1);
        if tokens.len() < expected {
            return Err(format!(
                "PHYLIP matrix has {} tokens, expected at least {} for {}x{}",
                tokens.len(),
                expected,
                n,
                n
            ));
        }
        let mut pos = 0usize;
        let mut dm_data = vec![0.0f64; n * n];
        for i in 0..n {
            names.push(tokens[pos].to_string());
            pos += 1;
            for j in 0..n {
                let v = tokens[pos]
                    .parse::<f64>()
                    .map_err(|_| format!("invalid PHYLIP float '{}' at row {}", tokens[pos], i))?;
                dm_data[i * n + j] = v;
                pos += 1;
            }
        }
        let mut dm = Self::from_data(names, dm_data)?;
        dm.symmetrize();
        Ok(dm)
    }

    fn parse_sketch_rs_dist(header: &[&str], rows: &[String]) -> Result<Self, String> {
        let mash_idx = header
            .iter()
            .position(|c| c.eq_ignore_ascii_case("mash_ani"));
        let cont_idx = header
            .iter()
            .position(|c| c.eq_ignore_ascii_case("containment_ani"));
        let jac_idx = header
            .iter()
            .position(|c| c.eq_ignore_ascii_case("jaccard"));

        let mut name_to_idx: HashMap<String, usize> = HashMap::new();
        let mut names: Vec<String> = Vec::new();
        let mut edges: Vec<(usize, usize, f64)> = Vec::new();

        for line in rows {
            let cols: Vec<&str> = line.split('\t').map(|s| s.trim()).collect();
            if cols.len() < 3 {
                continue;
            }
            let a = cols[0].to_string();
            let b = cols[1].to_string();
            let ia = *name_to_idx.entry(a.clone()).or_insert_with(|| {
                let id = names.len();
                names.push(a);
                id
            });
            let ib = *name_to_idx.entry(b.clone()).or_insert_with(|| {
                let id = names.len();
                names.push(b);
                id
            });
            let ani = mash_idx
                .and_then(|k| cols.get(k))
                .and_then(|s| s.parse::<f64>().ok())
                .filter(|&v| v > 0.0)
                .or_else(|| {
                    cont_idx
                        .and_then(|k| cols.get(k))
                        .and_then(|s| s.parse::<f64>().ok())
                        .filter(|&v| v > 0.0)
                });
            let d = if let Some(a_pct) = ani {
                (1.0 - a_pct / 100.0).clamp(0.0, 1.0)
            } else if let Some(j) = jac_idx
                .and_then(|k| cols.get(k))
                .and_then(|s| s.parse::<f64>().ok())
            {
                (1.0 - j).clamp(0.0, 1.0)
            } else {
                1.0
            };
            edges.push((ia, ib, d));
        }
        let n = names.len();
        let mut dm = Self {
            names,
            data: vec![1.0; n * n],
        };
        for i in 0..n {
            dm.set(i, i, 0.0);
        }
        for (i, j, d) in edges {
            dm.set_sym(i, j, d);
        }
        dm.symmetrize();
        Ok(dm)
    }

    fn parse_pairwise_tsv(rows: &[String]) -> Result<Self, String> {
        let mut name_to_idx: HashMap<String, usize> = HashMap::new();
        let mut names: Vec<String> = Vec::new();
        let mut edges: Vec<(usize, usize, f64)> = Vec::new();

        for line in rows {
            let cols: Vec<&str> = line.split('\t').map(|s| s.trim()).collect();
            if cols.len() < 3 {
                continue;
            }
            let a = cols[0].to_string();
            let b = cols[1].to_string();
            let d = cols[2]
                .parse::<f64>()
                .map_err(|_| format!("invalid distance '{}' in pairwise TSV", cols[2]))?;
            if !d.is_finite() || d < 0.0 {
                return Err(format!(
                    "non-finite or negative distance '{}' in pairwise TSV",
                    cols[2]
                ));
            }
            let ia = *name_to_idx.entry(a.clone()).or_insert_with(|| {
                let id = names.len();
                names.push(a);
                id
            });
            let ib = *name_to_idx.entry(b.clone()).or_insert_with(|| {
                let id = names.len();
                names.push(b);
                id
            });
            edges.push((ia, ib, d));
        }
        let n = names.len();
        if n < 2 {
            return Err("pairwise distance TSV requires at least 2 taxa".to_string());
        }
        let mut dm = Self {
            names,
            data: vec![0.0; n * n],
        };
        let mut seen = vec![false; n * n];
        for i in 0..n {
            seen[i * n + i] = true;
        }
        for (i, j, d) in edges {
            if i == j {
                continue;
            }
            dm.set(i, j, d);
            if !seen[j * n + i] {
                dm.set(j, i, d);
            }
            seen[i * n + j] = true;
        }

        let mut missing = 0usize;
        let mut first_missing: Option<(usize, usize)> = None;
        for i in 0..n {
            for j in (i + 1)..n {
                if !seen[i * n + j] && !seen[j * n + i] {
                    missing += 1;
                    if first_missing.is_none() {
                        first_missing = Some((i, j));
                    }
                }
            }
        }
        if let Some((fi, fj)) = first_missing {
            let total_pairs = n * (n - 1) / 2;
            return Err(format!(
                "incomplete pairwise distance TSV: missing {} of {} taxon pair(s) (e.g. '{}' -- '{}')",
                missing, total_pairs, dm.names[fi], dm.names[fj]
            ));
        }

        dm.symmetrize();
        Ok(dm)
    }

    /// Detects whether `lines` forms a square TSV distance matrix (with or without a header row).
    fn detect_square_tsv(lines: &[String]) -> Option<bool> {
        let first_cols: Vec<&str> = lines[0].split('\t').map(|s| s.trim()).collect();

        // Candidate 1: Square TSV with header (`n = lines.len() - 1 >= 2`).
        if lines.len() >= 3 {
            let n = lines.len() - 1;
            let header_names: Option<&[&str]> = if first_cols.len() == n + 1 {
                Some(&first_cols[1..])
            } else if first_cols.len() == n {
                Some(&first_cols[..])
            } else {
                None
            };
            if let Some(col_names) = header_names {
                let mut col_set: HashMap<&str, usize> = HashMap::with_capacity(n);
                let mut unique_cols = true;
                for (j, &c) in col_names.iter().enumerate() {
                    if c.is_empty() || col_set.insert(c, j).is_some() {
                        unique_cols = false;
                        break;
                    }
                }
                if unique_cols {
                    let mut seen_rows = vec![false; n];
                    let mut all_valid = true;
                    for line in &lines[1..] {
                        let cols: Vec<&str> = line.split('\t').map(|s| s.trim()).collect();
                        if cols.len() != n + 1 {
                            all_valid = false;
                            break;
                        }
                        match col_set.get(cols[0]) {
                            Some(&r_idx) if !seen_rows[r_idx] => seen_rows[r_idx] = true,
                            _ => {
                                all_valid = false;
                                break;
                            }
                        }
                        if !cols[1..=n]
                            .iter()
                            .all(|s| s.parse::<f64>().map(|v| v.is_finite()).unwrap_or(false))
                        {
                            all_valid = false;
                            break;
                        }
                    }
                    if all_valid && seen_rows.iter().all(|&b| b) {
                        return Some(true);
                    }
                }
            }
        }

        // Candidate 2: Headerless square TSV (`n = lines.len() >= 2`, each row has `n + 1` columns).
        if lines.len() >= 2 {
            let n = lines.len();
            let mut row_names: HashMap<&str, usize> = HashMap::with_capacity(n);
            let mut all_valid = true;
            let mut diag_zero = true;
            for (i, line) in lines.iter().enumerate() {
                let cols: Vec<&str> = line.split('\t').map(|s| s.trim()).collect();
                if cols.len() != n + 1 || cols[0].is_empty() || row_names.insert(cols[0], i).is_some() {
                    all_valid = false;
                    break;
                }
                for j in 0..n {
                    match cols[j + 1].parse::<f64>() {
                        Ok(v) if v.is_finite() => {
                            if i == j && v.abs() > 1e-12 {
                                diag_zero = false;
                            }
                        }
                        _ => {
                            all_valid = false;
                            break;
                        }
                    }
                }
                if !all_valid {
                    break;
                }
            }
            // For n == 2 (width 3), require zero diagonal to distinguish from 2-row headerless pairwise TSV.
            if all_valid && (n >= 3 || diag_zero) {
                return Some(false);
            }
        }

        None
    }

    fn parse_square_tsv(lines: &[String]) -> Result<Self, String> {
        let first_cols: Vec<&str> = lines[0].split('\t').map(|s| s.trim()).collect();
        let has_header = if first_cols.len() >= 2 && first_cols[1].parse::<f64>().is_err() {
            true
        } else if lines.len() >= 3 {
            let n = lines.len() - 1;
            let col_names: Option<&[&str]> = if first_cols.len() == n + 1 {
                Some(&first_cols[1..])
            } else if first_cols.len() == n {
                Some(&first_cols[..])
            } else {
                None
            };
            col_names.is_some_and(|hdr| {
                lines[1..].iter().all(|l| {
                    let c = l.split('\t').next().map(|s| s.trim()).unwrap_or("");
                    hdr.contains(&c)
                })
            })
        } else {
            false
        };
        Self::parse_square_tsv_with_header(lines, has_header)
    }

    fn parse_square_tsv_with_header(lines: &[String], has_header: bool) -> Result<Self, String> {
        let first_cols: Vec<&str> = lines[0].split('\t').map(|s| s.trim()).collect();
        let data_lines = if has_header { &lines[1..] } else { lines };
        let n = data_lines.len();
        if n < 2 {
            return Err("distance matrix requires at least 2 taxa".to_string());
        }

        if has_header {
            // Support both `taxon\tA\tB\t...` (n+1 header fields) and cornerless `A\tB\t...` (n header fields).
            let col_names: Vec<String> = if first_cols.len() == n + 1 {
                first_cols[1..].iter().map(|s| s.to_string()).collect()
            } else if first_cols.len() == n {
                first_cols.iter().map(|s| s.to_string()).collect()
            } else {
                return Err(format!(
                    "square TSV header has {} column(s), expected {} or {} for {} data rows",
                    first_cols.len(),
                    n,
                    n + 1,
                    n
                ));
            };

            let mut col_idx: HashMap<&str, usize> = HashMap::with_capacity(n);
            for (j, cname) in col_names.iter().enumerate() {
                if col_idx.insert(cname.as_str(), j).is_some() {
                    return Err(format!(
                        "duplicate column label '{}' in square TSV distance matrix header",
                        cname
                    ));
                }
            }

            let mut seen_row = vec![false; n];
            let mut data = vec![0.0f64; n * n];
            for (i, line) in data_lines.iter().enumerate() {
                let cols: Vec<&str> = line.split('\t').map(|s| s.trim()).collect();
                if cols.len() < n + 1 {
                    return Err(format!(
                        "row {} has {} columns, expected {} (name + {} distances)",
                        i + 1,
                        cols.len(),
                        n + 1,
                        n
                    ));
                }
                let rname = cols[0];
                let r_idx = *col_idx.get(rname).ok_or_else(|| {
                    format!(
                        "row label '{}' at row {} is not present in distance matrix header",
                        rname,
                        i + 1
                    )
                })?;
                if seen_row[r_idx] {
                    return Err(format!(
                        "duplicate row label '{}' in square TSV distance matrix",
                        rname
                    ));
                }
                seen_row[r_idx] = true;
                for j in 0..n {
                    let v = cols[j + 1].parse::<f64>().map_err(|_| {
                        format!(
                            "invalid float '{}' at row '{}' col '{}'",
                            cols[j + 1], rname, col_names[j]
                        )
                    })?;
                    if !v.is_finite() {
                        return Err(format!(
                            "non-finite distance '{}' at row '{}' col '{}'",
                            cols[j + 1], rname, col_names[j]
                        ));
                    }
                    data[r_idx * n + j] = v;
                }
            }
            let mut dm = Self::from_data(col_names, data)?;
            dm.symmetrize();
            return Ok(dm);
        }

        let mut names = Vec::with_capacity(n);
        let mut data = vec![0.0f64; n * n];
        for (i, line) in data_lines.iter().enumerate() {
            let cols: Vec<&str> = line.split('\t').map(|s| s.trim()).collect();
            if cols.len() < n + 1 {
                return Err(format!(
                    "row {} has {} columns, expected {} (name + {} distances)",
                    i + 1,
                    cols.len(),
                    n + 1,
                    n
                ));
            }
            names.push(cols[0].to_string());
            for j in 0..n {
                let v = cols[j + 1]
                    .parse::<f64>()
                    .map_err(|_| format!("invalid float '{}' at row {} col {}", cols[j + 1], i + 1, j + 1))?;
                if !v.is_finite() {
                    return Err(format!(
                        "non-finite distance '{}' at row {} col {}",
                        cols[j + 1],
                        i + 1,
                        j + 1
                    ));
                }
                data[i * n + j] = v;
            }
        }
        let mut dm = Self::from_data(names, data)?;
        dm.symmetrize();
        Ok(dm)
    }
}
