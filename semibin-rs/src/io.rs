use std::collections::{HashMap, HashSet};
use std::fs::{self, File};
use std::io::{BufRead, BufReader, BufWriter, Read, Write};
use std::path::Path;

pub struct Contig {
    pub name: String,
    pub seq: Vec<u8>,
}

pub struct DepthTable {
    pub n_samples: usize,
    pub has_var: bool,
    /// Maps contig name to (per-sample mean depth, per-sample depth variance).
    pub map: HashMap<String, (Vec<f32>, Vec<f32>)>,
}

pub struct PrecomputedFeatures {
    pub names: Vec<String>,
    pub lengths: Vec<usize>,
    pub tnf: Vec<f32>, // [N * 136]
    pub n_samples: usize,
    pub has_var: bool,
    pub depth_mean: Vec<f32>, // [N * S]
    pub depth_var: Vec<f32>,  // [N * S]
}

/// Reads a FASTA file into memory, keeping the first whitespace-delimited header token as name.
pub fn read_fasta(path: &Path, min_len: usize) -> Result<Vec<Contig>, String> {
    let file = File::open(path).map_err(|e| format!("Failed to open FASTA {}: {}", path.display(), e))?;
    let mut reader = BufReader::with_capacity(1 << 20, file);
    let mut contigs = Vec::new();
    let mut cur_name: Option<String> = None;
    let mut cur_seq: Vec<u8> = Vec::with_capacity(65536);
    let mut line = Vec::with_capacity(4096);

    loop {
        line.clear();
        let n = reader
            .read_until(b'\n', &mut line)
            .map_err(|e| format!("Error reading FASTA {}: {}", path.display(), e))?;
        if n == 0 {
            break;
        }
        if line.starts_with(b">") {
            if let Some(name) = cur_name.take() {
                if cur_seq.len() >= min_len {
                    contigs.push(Contig {
                        name,
                        seq: std::mem::take(&mut cur_seq),
                    });
                } else {
                    cur_seq.clear();
                }
            }
            let header = &line[1..];
            let trimmed = trim_ascii(header);
            let name_bytes = trimmed
                .split(|&b| b == b' ' || b == b'\t')
                .next()
                .unwrap_or(b"");
            cur_name = Some(String::from_utf8_lossy(name_bytes).into_owned());
        } else if cur_name.is_some() {
            for &b in &line {
                if b > b' ' {
                    cur_seq.push(b);
                }
            }
        }
    }
    if let Some(name) = cur_name {
        if cur_seq.len() >= min_len {
            contigs.push(Contig { name, seq: cur_seq });
        }
    }
    Ok(contigs)
}

fn trim_ascii(mut s: &[u8]) -> &[u8] {
    while let Some(&first) = s.first() {
        if first <= b' ' {
            s = &s[1..];
        } else {
            break;
        }
    }
    while let Some(&last) = s.last() {
        if last <= b' ' {
            s = &s[..s.len() - 1];
        } else {
            break;
        }
    }
    s
}

fn parse_finite_f32(tok: &str, path: &Path, line_no: usize, col_label: &str) -> Result<f32, String> {
    let v = tok.parse::<f32>().map_err(|_| {
        format!(
            "Invalid float '{}' in column '{}' at {}:{}",
            tok,
            col_label,
            path.display(),
            line_no
        )
    })?;
    if !v.is_finite() {
        return Err(format!(
            "Non-finite value '{}' in column '{}' at {}:{}",
            tok,
            col_label,
            path.display(),
            line_no
        ));
    }
    Ok(v)
}

/// Parses a MetaBAT2 JGI depth table (`jgi_summarize_bam_contig_depths`) or plain contig-depth TSV.
pub fn read_depths(path: &Path) -> Result<DepthTable, String> {
    let file = File::open(path).map_err(|e| format!("Failed to open depths {}: {}", path.display(), e))?;
    let mut reader = BufReader::with_capacity(1 << 20, file);
    let mut header = String::new();
    let n = reader
        .read_line(&mut header)
        .map_err(|e| format!("Error reading depths header {}: {}", path.display(), e))?;
    if n == 0 {
        return Err(format!("Depths file {} is empty", path.display()));
    }

    let hcols: Vec<&str> = header.trim_end_matches(&['\r', '\n'][..]).split('\t').collect();
    if hcols.len() < 2 {
        return Err(format!("Depths file {} has fewer than 2 columns", path.display()));
    }

    let is_jgi_prefix = hcols.len() >= 3
        && hcols[0].eq_ignore_ascii_case("contigName")
        && hcols[1].eq_ignore_ascii_case("contigLen")
        && hcols[2].eq_ignore_ascii_case("totalAvgDepth");

    let mut mean_cols: Vec<usize> = Vec::new();
    let mut var_cols: Vec<usize> = Vec::new();
    let has_var: bool;
    let first_line_is_data: bool;

    if is_jgi_prefix {
        first_line_is_data = false;
        if hcols.len() == 3 {
            // 3-column JGI summary: read aggregate totalAvgDepth only; never read contigLen as depth.
            mean_cols.push(2);
            has_var = false;
        } else {
            let mut idx = 3usize;
            let mut detected_var = false;
            while idx < hcols.len() {
                if idx + 1 < hcols.len()
                    && (hcols[idx + 1].ends_with("-var") || hcols[idx + 1].ends_with(".var"))
                {
                    mean_cols.push(idx);
                    var_cols.push(idx + 1);
                    detected_var = true;
                    idx += 2;
                } else if hcols[idx].ends_with("-var") || hcols[idx].ends_with(".var") {
                    return Err(format!(
                        "Unexpected unpaired variance column '{}' in JGI depth file {}",
                        hcols[idx],
                        path.display()
                    ));
                } else {
                    mean_cols.push(idx);
                    idx += 1;
                }
            }
            has_var = detected_var && var_cols.len() == mean_cols.len();
        }
    } else {
        // Plain TSV: detect whether line 1 is data or a header row.
        first_line_is_data = hcols[1].parse::<f32>().is_ok();
        let start_col = if !first_line_is_data
            && (hcols[1].eq_ignore_ascii_case("length")
                || hcols[1].eq_ignore_ascii_case("contigLen"))
        {
            if hcols.len() < 3 {
                return Err(format!(
                    "Depths file {} has metadata header without any depth columns",
                    path.display()
                ));
            }
            2usize
        } else {
            1usize
        };
        for c in start_col..hcols.len() {
            mean_cols.push(c);
        }
        has_var = false;
    }

    let n_samples = mean_cols.len();
    if n_samples == 0 {
        return Err(format!("No sample depth columns found in {}", path.display()));
    }
    let max_needed_col = mean_cols
        .iter()
        .chain(var_cols.iter())
        .copied()
        .max()
        .unwrap_or(0);

    let mut map: HashMap<String, (Vec<f32>, Vec<f32>)> = HashMap::new();
    let mut parse_row = |line: &str, line_no: usize| -> Result<(), String> {
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        if trimmed.is_empty() {
            return Ok(());
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        if cols.len() <= max_needed_col {
            return Err(format!(
                "Too few columns at {}:{} (found {}, expected at least {})",
                path.display(),
                line_no,
                cols.len(),
                max_needed_col + 1
            ));
        }
        let cname = cols[0].split_whitespace().next().unwrap_or("");
        if cname.is_empty() {
            return Ok(());
        }
        let mut means = Vec::with_capacity(n_samples);
        let mut vars = Vec::with_capacity(n_samples);
        for s in 0..n_samples {
            let mc = mean_cols[s];
            let mlabel = if first_line_is_data {
                format!("col_{}", mc + 1)
            } else {
                hcols[mc].to_string()
            };
            let m = parse_finite_f32(cols[mc], path, line_no, &mlabel)?.max(0.0);
            means.push(m);
            if has_var {
                let vc = var_cols[s];
                let v = parse_finite_f32(cols[vc], path, line_no, hcols[vc])?.max(0.0);
                vars.push(v);
            } else {
                vars.push(0.0);
            }
        }
        map.insert(cname.to_string(), (means, vars));
        Ok(())
    };

    if first_line_is_data {
        parse_row(&header, 1)?;
    }

    let mut buf = String::new();
    let mut line_no = 1usize;
    loop {
        buf.clear();
        let r = reader
            .read_line(&mut buf)
            .map_err(|e| format!("Error reading depths {}: {}", path.display(), e))?;
        if r == 0 {
            break;
        }
        line_no += 1;
        parse_row(&buf, line_no)?;
    }

    Ok(DepthTable {
        n_samples,
        has_var,
        map,
    })
}

/// Reads optional per-contig single-copy markers from JSON (`{"contig": ["M1", ...]}`) or TSV (`contig\tmarker`).
pub fn read_markers(path: &Path) -> Result<HashMap<String, Vec<String>>, String> {
    let mut text = String::new();
    File::open(path)
        .map_err(|e| format!("Failed to open markers {}: {}", path.display(), e))?
        .read_to_string(&mut text)
        .map_err(|e| format!("Failed to read markers {}: {}", path.display(), e))?;

    let trimmed = text.trim_start();
    if trimmed.starts_with('{') {
        parse_markers_json(trimmed)
    } else {
        let mut out: HashMap<String, HashSet<String>> = HashMap::new();
        for line in text.lines() {
            let l = line.trim();
            if l.is_empty() || l.starts_with('#') {
                continue;
            }
            let mut parts = l.split('\t');
            let c = match parts.next() {
                Some(v) => v.trim(),
                None => continue,
            };
            let m_col = match parts.next() {
                Some(v) => v.trim(),
                None => continue,
            };
            if c.eq_ignore_ascii_case("contig") || c.eq_ignore_ascii_case("contig_id") {
                continue;
            }
            let entry = out.entry(c.to_string()).or_default();
            for m in m_col.split(',') {
                let mt = m.trim();
                if !mt.is_empty() {
                    entry.insert(mt.to_string());
                }
            }
        }
        Ok(out
            .into_iter()
            .map(|(k, v)| {
                let mut vec: Vec<String> = v.into_iter().collect();
                vec.sort();
                (k, vec)
            })
            .collect())
    }
}

fn parse_markers_json(input: &str) -> Result<HashMap<String, Vec<String>>, String> {
    let bytes = input.as_bytes();
    let mut pos = 0usize;
    let skip_ws = |p: &mut usize| {
        while *p < bytes.len() && bytes[*p].is_ascii_whitespace() {
            *p += 1;
        }
    };
    let parse_str = |p: &mut usize| -> Result<String, String> {
        skip_ws(p);
        if *p >= bytes.len() || bytes[*p] != b'"' {
            return Err(format!("Expected '\"' at byte {}", *p));
        }
        *p += 1;
        let mut s = String::new();
        while *p < bytes.len() {
            let b = bytes[*p];
            *p += 1;
            if b == b'"' {
                return Ok(s);
            } else if b == b'\\' && *p < bytes.len() {
                let esc = bytes[*p];
                *p += 1;
                match esc {
                    b'"' => s.push('"'),
                    b'\\' => s.push('\\'),
                    b'/' => s.push('/'),
                    b'n' => s.push('\n'),
                    b't' => s.push('\t'),
                    b'r' => s.push('\r'),
                    other => s.push(other as char),
                }
            } else {
                s.push(b as char);
            }
        }
        Err("Unterminated JSON string".to_string())
    };

    skip_ws(&mut pos);
    if pos >= bytes.len() || bytes[pos] != b'{' {
        return Err("Expected '{' at start of markers JSON".to_string());
    }
    pos += 1;
    let mut map: HashMap<String, Vec<String>> = HashMap::new();
    loop {
        skip_ws(&mut pos);
        if pos >= bytes.len() {
            return Err("Unexpected EOF in markers JSON".to_string());
        }
        if bytes[pos] == b'}' {
            break;
        }
        let key = parse_str(&mut pos)?;
        skip_ws(&mut pos);
        if pos >= bytes.len() || bytes[pos] != b':' {
            return Err(format!("Expected ':' at byte {}", pos));
        }
        pos += 1;
        skip_ws(&mut pos);
        if pos >= bytes.len() || bytes[pos] != b'[' {
            return Err(format!("Expected '[' at byte {}", pos));
        }
        pos += 1;
        let mut vals = Vec::new();
        let mut seen = HashSet::new();
        loop {
            skip_ws(&mut pos);
            if pos >= bytes.len() {
                return Err("Unexpected EOF inside markers array".to_string());
            }
            if bytes[pos] == b']' {
                pos += 1;
                break;
            }
            let val = parse_str(&mut pos)?;
            if seen.insert(val.clone()) {
                vals.push(val);
            }
            skip_ws(&mut pos);
            if pos < bytes.len() && bytes[pos] == b',' {
                pos += 1;
            }
        }
        vals.sort();
        map.insert(key, vals);
        skip_ws(&mut pos);
        if pos < bytes.len() && bytes[pos] == b',' {
            pos += 1;
        }
    }
    Ok(map)
}

/// Saves extracted raw CLR-TNF and depth features to a TSV file for reuse with `--features`.
pub fn write_features_tsv(
    path: &Path,
    names: &[String],
    lengths: &[usize],
    raw_tnf: &[f32],
    n_samples: usize,
    has_var: bool,
    depth_mean: &[f32],
    depth_var: &[f32],
) -> Result<(), String> {
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent)
                .map_err(|e| format!("Failed to create dir {}: {}", parent.display(), e))?;
        }
    }
    let file = File::create(path)
        .map_err(|e| format!("Failed to create features file {}: {}", path.display(), e))?;
    let mut w = BufWriter::with_capacity(1 << 20, file);
    write!(w, "contig\tlength").map_err(|e| e.to_string())?;
    for s in 0..n_samples {
        write!(w, "\td_{}", s).map_err(|e| e.to_string())?;
        if has_var {
            write!(w, "\tv_{}", s).map_err(|e| e.to_string())?;
        }
    }
    for k in 0..136 {
        write!(w, "\ttnf_{}", k).map_err(|e| e.to_string())?;
    }
    writeln!(w).map_err(|e| e.to_string())?;

    for i in 0..names.len() {
        write!(w, "{}\t{}", names[i], lengths[i]).map_err(|e| e.to_string())?;
        for s in 0..n_samples {
            write!(w, "\t{:.6}", depth_mean[i * n_samples + s]).map_err(|e| e.to_string())?;
            if has_var {
                write!(w, "\t{:.6}", depth_var[i * n_samples + s]).map_err(|e| e.to_string())?;
            }
        }
        for k in 0..136 {
            write!(w, "\t{:.6}", raw_tnf[i * 136 + k]).map_err(|e| e.to_string())?;
        }
        writeln!(w).map_err(|e| e.to_string())?;
    }
    w.flush().map_err(|e| e.to_string())
}

/// Reads precomputed features TSV generated by `--save-features`.
pub fn read_features_tsv(path: &Path, min_len: usize) -> Result<PrecomputedFeatures, String> {
    let file = File::open(path)
        .map_err(|e| format!("Failed to open features {}: {}", path.display(), e))?;
    let mut reader = BufReader::with_capacity(1 << 20, file);
    let mut header = String::new();
    if reader
        .read_line(&mut header)
        .map_err(|e| e.to_string())?
        == 0
    {
        return Err("Features TSV is empty".to_string());
    }
    let cols: Vec<&str> = header.trim_end_matches(&['\r', '\n'][..]).split('\t').collect();
    let tnf_start = cols
        .iter()
        .position(|&c| c == "tnf_0")
        .ok_or_else(|| "Features TSV missing tnf_0 column".to_string())?;
    if cols.len() < tnf_start + 136 {
        return Err("Features TSV has fewer than 136 TNF columns".to_string());
    }
    let depth_cols = tnf_start.saturating_sub(2);
    let has_var = cols.get(3).map(|c| c.starts_with("v_")).unwrap_or(false);
    let n_samples = if has_var { depth_cols / 2 } else { depth_cols };

    let mut names = Vec::new();
    let mut lengths = Vec::new();
    let mut tnf = Vec::new();
    let mut depth_mean = Vec::new();
    let mut depth_var = Vec::new();

    let mut line = String::new();
    let mut line_no = 1usize;
    loop {
        line.clear();
        if reader.read_line(&mut line).map_err(|e| e.to_string())? == 0 {
            break;
        }
        line_no += 1;
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        if trimmed.is_empty() {
            continue;
        }
        let parts: Vec<&str> = trimmed.split('\t').collect();
        if parts.len() < tnf_start + 136 {
            return Err(format!(
                "Too few columns at {}:{} (found {}, expected at least {})",
                path.display(),
                line_no,
                parts.len(),
                tnf_start + 136
            ));
        }
        let len: usize = parts[1].parse().map_err(|_| {
            format!(
                "Invalid contig length '{}' at {}:{}",
                parts[1],
                path.display(),
                line_no
            )
        })?;
        if len < min_len {
            continue;
        }
        let mut row_dm = Vec::with_capacity(n_samples);
        let mut row_dv = Vec::with_capacity(n_samples);
        if has_var {
            for s in 0..n_samples {
                let ci_d = 2 + 2 * s;
                let ci_v = 2 + 2 * s + 1;
                row_dm.push(parse_finite_f32(parts[ci_d], path, line_no, cols[ci_d])?.max(0.0));
                row_dv.push(parse_finite_f32(parts[ci_v], path, line_no, cols[ci_v])?.max(0.0));
            }
        } else {
            for s in 0..n_samples {
                let ci_d = 2 + s;
                row_dm.push(parse_finite_f32(parts[ci_d], path, line_no, cols[ci_d])?.max(0.0));
                row_dv.push(0.0);
            }
        }
        let mut row_tnf = Vec::with_capacity(136);
        for k in 0..136 {
            let ci = tnf_start + k;
            row_tnf.push(parse_finite_f32(parts[ci], path, line_no, cols[ci])?);
        }
        names.push(parts[0].to_string());
        lengths.push(len);
        depth_mean.extend_from_slice(&row_dm);
        depth_var.extend_from_slice(&row_dv);
        tnf.extend_from_slice(&row_tnf);
    }

    Ok(PrecomputedFeatures {
        names,
        lengths,
        tnf,
        n_samples,
        has_var,
        depth_mean,
        depth_var,
    })
}

/// Writes `contig_id\tbin_id` mapping TSV (headerless, standard contig2bin format).
pub fn write_contig2bin(path: &Path, assignments: &[(String, String)]) -> Result<(), String> {
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent)
                .map_err(|e| format!("Failed to create output dir {}: {}", parent.display(), e))?;
        }
    }
    let file = File::create(path)
        .map_err(|e| format!("Failed to create output file {}: {}", path.display(), e))?;
    let mut w = BufWriter::with_capacity(1 << 18, file);
    for (contig, bin) in assignments {
        writeln!(w, "{}\t{}", contig, bin).map_err(|e| e.to_string())?;
    }
    w.flush().map_err(|e| e.to_string())
}

/// Writes one FASTA file per bin into `out_dir`.
pub fn write_bin_fastas(
    out_dir: &Path,
    contigs: &[Contig],
    bin_members: &[(String, Vec<usize>)],
) -> Result<(), String> {
    fs::create_dir_all(out_dir)
        .map_err(|e| format!("Failed to create bin FASTA dir {}: {}", out_dir.display(), e))?;
    for (bin_id, members) in bin_members {
        let bin_path = out_dir.join(format!("{}.fa", bin_id));
        let file = File::create(&bin_path)
            .map_err(|e| format!("Failed to create {}: {}", bin_path.display(), e))?;
        let mut w = BufWriter::with_capacity(1 << 18, file);
        for &ci in members {
            let c = &contigs[ci];
            w.write_all(b">").map_err(|e| e.to_string())?;
            w.write_all(c.name.as_bytes()).map_err(|e| e.to_string())?;
            w.write_all(b"\n").map_err(|e| e.to_string())?;
            w.write_all(&c.seq).map_err(|e| e.to_string())?;
            w.write_all(b"\n").map_err(|e| e.to_string())?;
        }
        w.flush().map_err(|e| e.to_string())?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_markers_json_and_jgi_multi_sample() {
        let json = r#"{"c1": ["PF001", "PF002", "PF001"], "c2": ["TIGR01"]}"#;
        let parsed = parse_markers_json(json).expect("valid json");
        assert_eq!(parsed["c1"], vec!["PF001".to_string(), "PF002".to_string()]);
        assert_eq!(parsed["c2"], vec!["TIGR01".to_string()]);

        let tmp = std::env::temp_dir().join("semibin_rs_test_depths.tsv");
        {
            let mut f = File::create(&tmp).unwrap();
            writeln!(f, "contigName\tcontigLen\ttotalAvgDepth\ts1\ts1-var\ts2\ts2-var").unwrap();
            writeln!(f, "ctg1\t5000\t12.5\t10.0\t4.0\t15.0\t9.0").unwrap();
        }
        let dt = read_depths(&tmp).expect("read multi-sample jgi");
        let _ = fs::remove_file(&tmp);
        assert_eq!(dt.n_samples, 2);
        assert!(dt.has_var);
        let (m, v) = &dt.map["ctg1"];
        assert_eq!(m, &vec![10.0, 15.0]);
        assert_eq!(v, &vec![4.0, 9.0]);
    }

    #[test]
    fn features_tsv_roundtrip() {
        let tmp = std::env::temp_dir().join("semibin_rs_test_feats.tsv");
        let names = vec!["ctgA".to_string(), "ctgB".to_string()];
        let lengths = vec![4000usize, 2500usize];
        let raw_tnf: Vec<f32> = (0..(2 * 136)).map(|i| (i as f32) * 0.01 - 0.5).collect();
        let depth_mean = vec![10.0f32, 2.5, 4.0, 8.0];
        let depth_var = vec![20.0f32, 3.0, 5.0, 12.0];
        write_features_tsv(&tmp, &names, &lengths, &raw_tnf, 2, true, &depth_mean, &depth_var)
            .expect("write features");
        let loaded = read_features_tsv(&tmp, 2000).expect("read features");
        let _ = fs::remove_file(&tmp);
        assert_eq!(loaded.names, names);
        assert_eq!(loaded.lengths, lengths);
        assert_eq!(loaded.n_samples, 2);
        assert!(loaded.has_var);
        assert_eq!(loaded.tnf.len(), 2 * 136);
        assert!((loaded.depth_mean[3] - 8.0).abs() < 1e-4);
    }
}
