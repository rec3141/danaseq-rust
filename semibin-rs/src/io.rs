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
    let is_jgi = hcols.len() >= 4
        && hcols[0].eq_ignore_ascii_case("contigName")
        && hcols[1].eq_ignore_ascii_case("contigLen");

    let (start_col, has_var, n_samples, first_line_is_data) = if is_jgi {
        let rem = hcols.len() - 3;
        let paired_var = rem >= 2
            && rem % 2 == 0
            && hcols[4].ends_with("-var");
        if paired_var {
            (3usize, true, rem / 2, false)
        } else {
            (3usize, false, rem.max(1), false)
        }
    } else {
        // Plain TSV: detect whether line 1 is a header or data by checking if column 1 parses as float.
        let is_data = hcols.len() >= 2 && hcols[1].parse::<f32>().is_ok();
        let rem = hcols.len().saturating_sub(1);
        (1usize, false, rem.max(1), is_data)
    };

    let mut map: HashMap<String, (Vec<f32>, Vec<f32>)> = HashMap::new();
    let mut parse_row = |line: &str| {
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        if trimmed.is_empty() {
            return;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        let needed = start_col + if has_var { 2 * n_samples } else { n_samples };
        if cols.len() < needed {
            return;
        }
        let cname = cols[0].split_whitespace().next().unwrap_or("");
        if cname.is_empty() {
            return;
        }
        let mut means = Vec::with_capacity(n_samples);
        let mut vars = Vec::with_capacity(n_samples);
        if has_var {
            for s in 0..n_samples {
                let m = cols[start_col + 2 * s].parse::<f32>().unwrap_or(0.0).max(0.0);
                let v = cols[start_col + 2 * s + 1].parse::<f32>().unwrap_or(0.0).max(0.0);
                means.push(m);
                vars.push(v);
            }
        } else {
            for s in 0..n_samples {
                let m = cols[start_col + s].parse::<f32>().unwrap_or(0.0).max(0.0);
                means.push(m);
                vars.push(0.0);
            }
        }
        map.insert(cname.to_string(), (means, vars));
    };

    if first_line_is_data {
        parse_row(&header);
    }

    let mut buf = String::new();
    loop {
        buf.clear();
        let r = reader
            .read_line(&mut buf)
            .map_err(|e| format!("Error reading depths {}: {}", path.display(), e))?;
        if r == 0 {
            break;
        }
        parse_row(&buf);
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
    loop {
        line.clear();
        if reader.read_line(&mut line).map_err(|e| e.to_string())? == 0 {
            break;
        }
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        if trimmed.is_empty() {
            continue;
        }
        let parts: Vec<&str> = trimmed.split('\t').collect();
        if parts.len() < tnf_start + 136 {
            continue;
        }
        let len: usize = parts[1].parse().unwrap_or(0);
        if len < min_len {
            continue;
        }
        names.push(parts[0].to_string());
        lengths.push(len);
        if has_var {
            for s in 0..n_samples {
                depth_mean.push(parts[2 + 2 * s].parse().unwrap_or(0.0));
                depth_var.push(parts[2 + 2 * s + 1].parse().unwrap_or(0.0));
            }
        } else {
            for s in 0..n_samples {
                depth_mean.push(parts[2 + s].parse().unwrap_or(0.0));
                depth_var.push(0.0);
            }
        }
        for k in 0..136 {
            tnf.push(parts[tnf_start + k].parse().unwrap_or(0.0));
        }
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
