use std::collections::{BTreeMap, HashMap};
use std::fs::{self, File};
use std::io::{BufRead, BufReader, BufWriter, Read, Write};
use std::path::Path;

use crate::features::{TnfTables, TNF_DIM};
use crate::json::{parse_marker_sets_json, stream_contig_markers_json};
use crate::markers::{ContigMarkers, MarkerModel, DEFAULT_MARKER_SETS_JSON};

/// Raw contig features loaded from FASTA + depths or from a precomputed feature cache.
pub struct LoadedFeatures {
    pub names: Vec<String>,
    pub name_to_id: HashMap<String, u32>,
    pub lengths: Vec<u32>,
    pub gc: Vec<f32>,
    /// Flat `n_contigs * 136` normalized canonical 4-mer frequencies.
    pub tnf: Vec<f32>,
    /// Flat `n_contigs * n_samples` depth matrix.
    pub depths: Vec<f32>,
    pub n_samples: usize,
}

/// Compact 7-rank taxonomy tuple matching NCLB `RANKS = (domain, phylum, class, order, family, genus, species)`.
#[derive(Debug, Clone)]
pub struct Taxon {
    pub ranks: [String; 7],
    pub kind: ContigDomain,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ContigDomain {
    Host,
    Eukaryote,
    Virus,
    Archaea,
    Bacteria,
    Prokaryote,
    Unknown,
}

pub fn classify_contig_domain(ranks: &[String; 7]) -> ContigDomain {
    let dom = ranks[0].as_str();
    let phy = ranks[1].as_str();
    let gen = ranks[5].as_str();
    if matches!(
        phy,
        "Chordata"
            | "Metazoa"
            | "Arthropoda"
            | "Mollusca"
            | "Nematoda"
            | "Platyhelminthes"
            | "Annelida"
            | "Cnidaria"
            | "Echinodermata"
    ) || matches!(
        gen,
        "Homo" | "Mus" | "Rattus" | "Bos" | "Sus" | "Gallus" | "Canis" | "Danio"
    ) {
        return ContigDomain::Host;
    }
    if dom == "Eukaryota"
        || matches!(
            phy,
            "Streptophyta"
                | "Ascomycota"
                | "Basidiomycota"
                | "Mucoromycota"
                | "Chytridiomycota"
                | "Zoopagomycota"
                | "Blastocladiomycota"
                | "Apicomplexa"
                | "Ciliophora"
                | "Chlorophyta"
                | "Bacillariophyta"
                | "Oomycota"
                | "Evosea"
                | "Discosea"
                | "Euglenozoa"
                | "Microsporidia"
                | "Rhodophyta"
                | "Phaeophyceae"
        )
    {
        return ContigDomain::Eukaryote;
    }
    if dom == "Viruses" {
        return ContigDomain::Virus;
    }
    if dom == "Archaea" {
        return ContigDomain::Archaea;
    }
    if dom == "Bacteria" {
        return ContigDomain::Bacteria;
    }
    if !phy.is_empty() {
        return ContigDomain::Prokaryote;
    }
    ContigDomain::Unknown
}

/// Loads FASTA sequences >= `min_len`, computes GC & canonical 4-mer TNF in parallel,
/// and optionally loads JGI/MetaBAT2 or plain-TSV depths.
pub fn load_fasta_and_depths(
    fasta_path: &Path,
    depths_path: Option<&Path>,
    min_len: u32,
    threads: usize,
) -> Result<LoadedFeatures, String> {
    let file = File::open(fasta_path)
        .map_err(|e| format!("Failed to open FASTA {}: {}", fasta_path.display(), e))?;
    let mut reader = BufReader::with_capacity(512 * 1024, file);

    let mut names: Vec<String> = Vec::new();
    let mut seqs: Vec<Vec<u8>> = Vec::new();
    let mut cur_name: Option<String> = None;
    let mut cur_seq: Vec<u8> = Vec::new();

    let mut line = Vec::with_capacity(8192);
    loop {
        line.clear();
        let n = reader
            .read_until(b'\n', &mut line)
            .map_err(|e| format!("FASTA read error: {}", e))?;
        if n == 0 {
            break;
        }
        if line[0] == b'>' {
            if let Some(prev) = cur_name.take() {
                if cur_seq.len() >= min_len as usize {
                    names.push(prev);
                    seqs.push(std::mem::take(&mut cur_seq));
                } else {
                    cur_seq.clear();
                }
            }
            let header = std::str::from_utf8(&line[1..])
                .map_err(|e| format!("Invalid UTF-8 in FASTA header: {}", e))?
                .trim();
            let cid = header.split_whitespace().next().unwrap_or("").to_owned();
            cur_name = Some(cid);
        } else {
            let mut end = line.len();
            while end > 0 && matches!(line[end - 1], b'\n' | b'\r' | b' ' | b'\t') {
                end -= 1;
            }
            cur_seq.extend_from_slice(&line[..end]);
        }
    }
    if let Some(prev) = cur_name.take() {
        if cur_seq.len() >= min_len as usize {
            names.push(prev);
            seqs.push(cur_seq);
        }
    }

    let n = names.len();
    let mut name_to_id = HashMap::with_capacity(n * 2);
    let mut lengths = Vec::with_capacity(n);
    for (i, nm) in names.iter().enumerate() {
        name_to_id.insert(nm.clone(), i as u32);
        lengths.push(seqs[i].len().min(u32::MAX as usize) as u32);
    }

    let tables = TnfTables::new();
    let mut gc = vec![0.0f32; n];
    let mut tnf = vec![0.0f32; n * TNF_DIM];
    let n_threads = threads.max(1).min(n.max(1));
    let chunk = (n + n_threads - 1) / n_threads;

    std::thread::scope(|s| {
        let tbl = &tables;
        let seqs_ref = &seqs;
        let mut gc_rest = gc.as_mut_slice();
        let mut tnf_rest = tnf.as_mut_slice();
        for t in 0..n_threads {
            let start = t * chunk;
            if start >= n {
                break;
            }
            let end = (start + chunk).min(n);
            let cnt = end - start;
            let (gc_ch, gr) = gc_rest.split_at_mut(cnt);
            let (tnf_ch, tr) = tnf_rest.split_at_mut(cnt * TNF_DIM);
            gc_rest = gr;
            tnf_rest = tr;
            s.spawn(move || {
                for local_i in 0..cnt {
                    let (g, vec136) = tbl.compute_gc_and_tnf(&seqs_ref[start + local_i]);
                    gc_ch[local_i] = g;
                    tnf_ch[local_i * TNF_DIM..(local_i + 1) * TNF_DIM].copy_from_slice(&vec136);
                }
            });
        }
    });
    drop(seqs);

    let (depths, n_samples) = if let Some(dp) = depths_path {
        load_depths_file(dp, &name_to_id, n)?
    } else {
        (vec![1.0f32; n], 1usize)
    };

    Ok(LoadedFeatures {
        names,
        name_to_id,
        lengths,
        gc,
        tnf,
        depths,
        n_samples,
    })
}

/// Loads JGI/MetaBAT2 `depths.txt` or plain `contig\td1\td2...` TSV into a flat `n * n_samples` array.
pub fn load_depths_file(
    path: &Path,
    name_to_id: &HashMap<String, u32>,
    n_contigs: usize,
) -> Result<(Vec<f32>, usize), String> {
    let file = File::open(path)
        .map_err(|e| format!("Failed to open depths {}: {}", path.display(), e))?;
    let mut reader = BufReader::with_capacity(256 * 1024, file);

    let mut header_line = String::new();
    let n_read = reader
        .read_line(&mut header_line)
        .map_err(|e| format!("Depths read error: {}", e))?;
    if n_read == 0 {
        return Ok((vec![1.0f32; n_contigs], 1));
    }

    let header: Vec<&str> = header_line.trim_end_matches(&['\n', '\r'][..]).split('\t').collect();
    let is_jgi = header.len() >= 4
        && (header[0] == "contigName" || header[0] == "Contig")
        && header[1] == "contigLen";

    let mut rows_map: Vec<(usize, Vec<f32>)> = Vec::with_capacity(n_contigs);
    let mut n_cols = 0usize;

    if !is_jgi && header.len() >= 2 {
        // Attempt parsing first line as headerless data row.
        let parsed: Result<Vec<f32>, _> = header[1..].iter().map(|s| s.parse::<f32>()).collect();
        if let Ok(vals) = parsed {
            if let Some(&idx) = name_to_id.get(header[0]) {
                n_cols = vals.len();
                rows_map.push((idx as usize, vals));
            }
        }
    }

    let mut line = String::new();
    loop {
        line.clear();
        let nr = reader
            .read_line(&mut line)
            .map_err(|e| format!("Depths read error: {}", e))?;
        if nr == 0 {
            break;
        }
        let s = line.trim_end_matches(&['\n', '\r'][..]);
        if s.is_empty() {
            continue;
        }
        let parts: Vec<&str> = s.split('\t').collect();
        let idx = match name_to_id.get(parts[0]) {
            Some(&i) => i as usize,
            None => continue,
        };
        let vals: Vec<f32> = if is_jgi {
            let mut v = Vec::new();
            let mut col = 3;
            while col < parts.len() {
                v.push(parts[col].parse::<f32>().unwrap_or(0.0));
                col += 2;
            }
            if v.is_empty() && parts.len() > 2 {
                v.push(parts[2].parse::<f32>().unwrap_or(0.0));
            }
            v
        } else {
            parts[1..]
                .iter()
                .map(|x| x.parse::<f32>().unwrap_or(0.0))
                .collect()
        };
        if vals.len() > n_cols {
            n_cols = vals.len();
        }
        rows_map.push((idx, vals));
    }

    if n_cols == 0 {
        return Ok((vec![1.0f32; n_contigs], 1));
    }
    let mut depths = vec![0.0f32; n_contigs * n_cols];
    for (idx, vals) in rows_map {
        let base = idx * n_cols;
        for (j, &val) in vals.iter().enumerate() {
            if j < n_cols {
                depths[base + j] = if val.is_finite() { val } else { 0.0 };
            }
        }
    }
    Ok((depths, n_cols))
}

/// Loads precomputed contig features from binary `NCLBF1` format (exported from `tnf_1kb.npz`)
/// or from a tab-separated table (`contig\tlength\tgc\td_0...\ttnf_0...`).
pub fn load_features_file(path: &Path, min_len: u32) -> Result<LoadedFeatures, String> {
    let mut file = File::open(path)
        .map_err(|e| format!("Failed to open features {}: {}", path.display(), e))?;
    let mut magic = [0u8; 8];
    file.read_exact(&mut magic)
        .map_err(|e| format!("Failed to read features header: {}", e))?;

    if &magic == b"NCLBF1\0\0" {
        load_features_binary(file, min_len)
    } else {
        drop(file);
        load_features_tsv(path, min_len)
    }
}

fn load_features_binary(mut file: File, min_len: u32) -> Result<LoadedFeatures, String> {
    let mut data = Vec::new();
    file.read_to_end(&mut data)
        .map_err(|e| format!("Failed to read binary features: {}", e))?;

    let mut pos = 0usize;
    let read_u32 = |data: &[u8], pos: &mut usize| -> Result<u32, String> {
        if *pos + 4 > data.len() {
            return Err("Unexpected EOF in NCLBF1 binary features".to_string());
        }
        let v = u32::from_le_bytes(data[*pos..*pos + 4].try_into().unwrap());
        *pos += 4;
        Ok(v)
    };

    let n_total = read_u32(&data, &mut pos)? as usize;
    let n_samples = read_u32(&data, &mut pos)? as usize;

    let read_u32_vec = |data: &[u8], pos: &mut usize, count: usize| -> Result<Vec<u32>, String> {
        let bytes = count * 4;
        if *pos + bytes > data.len() {
            return Err("Unexpected EOF reading u32 array in NCLBF1".to_string());
        }
        let mut out = Vec::with_capacity(count);
        for chunk in data[*pos..*pos + bytes].chunks_exact(4) {
            out.push(u32::from_le_bytes(chunk.try_into().unwrap()));
        }
        *pos += bytes;
        Ok(out)
    };

    let read_f32_vec = |data: &[u8], pos: &mut usize, count: usize| -> Result<Vec<f32>, String> {
        let bytes = count * 4;
        if *pos + bytes > data.len() {
            return Err("Unexpected EOF reading f32 array in NCLBF1".to_string());
        }
        let mut out = Vec::with_capacity(count);
        for chunk in data[*pos..*pos + bytes].chunks_exact(4) {
            out.push(f32::from_le_bytes(chunk.try_into().unwrap()));
        }
        *pos += bytes;
        Ok(out)
    };

    let raw_lengths = read_u32_vec(&data, &mut pos, n_total)?;
    let raw_gc = read_f32_vec(&data, &mut pos, n_total)?;
    let raw_tnf = read_f32_vec(&data, &mut pos, n_total * TNF_DIM)?;
    let raw_depths = read_f32_vec(&data, &mut pos, n_total * n_samples)?;
    let names_len = read_u32(&data, &mut pos)? as usize;
    if pos + names_len > data.len() {
        return Err("Unexpected EOF reading contig names in NCLBF1".to_string());
    }
    let names_str = std::str::from_utf8(&data[pos..pos + names_len])
        .map_err(|e| format!("Invalid UTF-8 in NCLBF1 names: {}", e))?;
    let raw_names: Vec<&str> = names_str.split('\n').collect();
    if raw_names.len() < n_total {
        return Err(format!(
            "NCLBF1 name count mismatch: expected {}, got {}",
            n_total,
            raw_names.len()
        ));
    }

    let need_filter = raw_lengths.iter().any(|&l| l < min_len);
    if !need_filter {
        let mut names = Vec::with_capacity(n_total);
        let mut name_to_id = HashMap::with_capacity(n_total * 2);
        for (i, &nm) in raw_names.iter().take(n_total).enumerate() {
            let s = nm.to_owned();
            name_to_id.insert(s.clone(), i as u32);
            names.push(s);
        }
        return Ok(LoadedFeatures {
            names,
            name_to_id,
            lengths: raw_lengths,
            gc: raw_gc,
            tnf: raw_tnf,
            depths: raw_depths,
            n_samples,
        });
    }

    let mut names = Vec::new();
    let mut name_to_id = HashMap::new();
    let mut lengths = Vec::new();
    let mut gc = Vec::new();
    let mut tnf = Vec::new();
    let mut depths = Vec::new();
    for i in 0..n_total {
        if raw_lengths[i] < min_len {
            continue;
        }
        let id = names.len() as u32;
        let s = raw_names[i].to_owned();
        name_to_id.insert(s.clone(), id);
        names.push(s);
        lengths.push(raw_lengths[i]);
        gc.push(raw_gc[i]);
        tnf.extend_from_slice(&raw_tnf[i * TNF_DIM..(i + 1) * TNF_DIM]);
        depths.extend_from_slice(&raw_depths[i * n_samples..(i + 1) * n_samples]);
    }
    Ok(LoadedFeatures {
        names,
        name_to_id,
        lengths,
        gc,
        tnf,
        depths,
        n_samples,
    })
}

fn load_features_tsv(path: &Path, min_len: u32) -> Result<LoadedFeatures, String> {
    let file = File::open(path)
        .map_err(|e| format!("Failed to open features TSV {}: {}", path.display(), e))?;
    let mut reader = BufReader::with_capacity(512 * 1024, file);
    let mut header_line = String::new();
    reader
        .read_line(&mut header_line)
        .map_err(|e| format!("Read error in features TSV: {}", e))?;
    let cols: Vec<&str> = header_line.trim_end_matches(&['\n', '\r'][..]).split('\t').collect();
    if cols.len() < 3 + TNF_DIM {
        return Err(format!(
            "Features TSV requires at least {} columns, got {}",
            3 + TNF_DIM,
            cols.len()
        ));
    }
    let has_gc = cols[2] == "gc";
    let depth_start = if has_gc { 3 } else { 2 };
    let tnf_start = cols.len() - TNF_DIM;
    let n_samples = tnf_start - depth_start;

    let mut names = Vec::new();
    let mut name_to_id = HashMap::new();
    let mut lengths = Vec::new();
    let mut gc = Vec::new();
    let mut tnf = Vec::new();
    let mut depths = Vec::new();

    let mut line = String::new();
    loop {
        line.clear();
        let nr = reader
            .read_line(&mut line)
            .map_err(|e| format!("Read error in features TSV: {}", e))?;
        if nr == 0 {
            break;
        }
        let s = line.trim_end_matches(&['\n', '\r'][..]);
        if s.is_empty() {
            continue;
        }
        let parts: Vec<&str> = s.split('\t').collect();
        if parts.len() != cols.len() {
            continue;
        }
        let len: u32 = parts[1].parse().unwrap_or(0);
        if len < min_len {
            continue;
        }
        let id = names.len() as u32;
        let nm = parts[0].to_owned();
        name_to_id.insert(nm.clone(), id);
        names.push(nm);
        lengths.push(len);
        gc.push(if has_gc {
            parts[2].parse::<f32>().unwrap_or(0.5)
        } else {
            0.5
        });
        for j in depth_start..tnf_start {
            depths.push(parts[j].parse::<f32>().unwrap_or(0.0));
        }
        for j in tnf_start..cols.len() {
            tnf.push(parts[j].parse::<f32>().unwrap_or(0.0));
        }
    }

    Ok(LoadedFeatures {
        names,
        name_to_id,
        lengths,
        gc,
        tnf,
        depths,
        n_samples: n_samples.max(1),
    })
}

/// Loads CheckM1 collocated marker sets from an explicit path, sibling `marker_sets.json`,
/// or embedded CheckM1 Bacteria+Archaea defaults.
pub fn load_marker_sets(
    marker_sets_path: Option<&Path>,
    markers_path: &Path,
) -> Result<MarkerModel, String> {
    if let Some(p) = marker_sets_path {
        let bytes = fs::read(p)
            .map_err(|e| format!("Failed to read marker-sets {}: {}", p.display(), e))?;
        let sets = parse_marker_sets_json(&bytes)?;
        return Ok(MarkerModel::from_marker_sets(&sets));
    }
    if let Some(parent) = markers_path.parent() {
        let sibling = parent.join("marker_sets.json");
        if sibling.exists() {
            let bytes = fs::read(&sibling)
                .map_err(|e| format!("Failed to read {}: {}", sibling.display(), e))?;
            let sets = parse_marker_sets_json(&bytes)?;
            return Ok(MarkerModel::from_marker_sets(&sets));
        }
    }
    let sets = parse_marker_sets_json(DEFAULT_MARKER_SETS_JSON.as_bytes())?;
    Ok(MarkerModel::from_marker_sets(&sets))
}

/// Loads per-contig markers from NCLB JSON (`markers.json`), HMMER `--tblout`, or TSV.
pub fn load_contig_markers(
    path: &Path,
    name_to_id: &HashMap<String, u32>,
    n_contigs: usize,
    model: &MarkerModel,
    tblout_max_evalue: f64,
) -> Result<ContigMarkers, String> {
    let bytes =
        fs::read(path).map_err(|e| format!("Failed to read markers {}: {}", path.display(), e))?;
    let first_non_ws = bytes
        .iter()
        .copied()
        .find(|b| !matches!(b, b' ' | b'\t' | b'\n' | b'\r'));

    let mut per_contig: Vec<Vec<u16>> = vec![Vec::new(); n_contigs];

    if first_non_ws == Some(b'{') {
        stream_contig_markers_json(&bytes, |cid, ms| {
            if let Some(&idx) = name_to_id.get(cid) {
                let slot = &mut per_contig[idx as usize];
                for m in ms {
                    let base = m.split('.').next().unwrap_or(m.as_str());
                    if let Some(&mid) = model
                        .marker_to_id
                        .get(m)
                        .or_else(|| model.marker_to_id.get(base))
                    {
                        slot.push(mid);
                    }
                }
            }
        })?;
        return Ok(ContigMarkers::from_per_contig(n_contigs, per_contig));
    }

    let text = std::str::from_utf8(&bytes)
        .map_err(|e| format!("Invalid UTF-8 in markers {}: {}", path.display(), e))?;

    // Detect HMMER --tblout (whitespace-delimited with >= 6 columns where col 4 is E-value, col 5 is score).
    let mut is_tblout = false;
    for line in text.lines() {
        let s = line.trim();
        if s.is_empty() || s.starts_with('#') {
            continue;
        }
        if !s.contains('\t') {
            let cols: Vec<&str> = s.split_whitespace().collect();
            if cols.len() >= 6 && cols[4].parse::<f64>().is_ok() && cols[5].parse::<f64>().is_ok() {
                is_tblout = true;
            }
        }
        break;
    }

    if is_tblout {
        // Keep best-scoring marker hit per protein ID passing E-value cutoff.
        let mut best_per_prot: HashMap<String, (f64, u16)> = HashMap::new();
        for line in text.lines() {
            let s = line.trim();
            if s.is_empty() || s.starts_with('#') {
                continue;
            }
            let mut it = s.split_whitespace();
            let target = match it.next() {
                Some(v) => v,
                None => continue,
            };
            let _tacc = it.next();
            let qname = match it.next() {
                Some(v) => v,
                None => continue,
            };
            let qacc = match it.next() {
                Some(v) => v,
                None => continue,
            };
            let eval: f64 = match it.next().and_then(|v| v.parse().ok()) {
                Some(v) => v,
                None => continue,
            };
            let score: f64 = match it.next().and_then(|v| v.parse().ok()) {
                Some(v) => v,
                None => continue,
            };
            if eval > tblout_max_evalue {
                continue;
            }
            let acc_base = qacc.split('.').next().unwrap_or(qacc);
            let name_base = qname.split('.').next().unwrap_or(qname);
            let mid = match model
                .marker_to_id
                .get(acc_base)
                .or_else(|| model.marker_to_id.get(name_base))
            {
                Some(&m) => m,
                None => continue,
            };
            match best_per_prot.get_mut(target) {
                Some(entry) => {
                    if score > entry.0 {
                        *entry = (score, mid);
                    }
                }
                None => {
                    best_per_prot.insert(target.to_owned(), (score, mid));
                }
            }
        }

        // Deterministic insertion order by protein name.
        let mut prot_hits: Vec<(String, u16)> = best_per_prot
            .into_iter()
            .map(|(p, (_, m))| (p, m))
            .collect();
        prot_hits.sort_unstable_by(|a, b| a.0.cmp(&b.0));

        for (prot, mid) in prot_hits {
            if let Some(cid) = resolve_protein_to_contig(&prot, name_to_id) {
                per_contig[cid as usize].push(mid);
            }
        }
    } else {
        for line in text.lines() {
            let s = line.trim();
            if s.is_empty() || s.starts_with('#') {
                continue;
            }
            let mut parts = s.split('\t');
            let raw_cid = match parts.next() {
                Some(v) => v.trim(),
                None => continue,
            };
            let rest = match parts.next() {
                Some(v) => v.trim(),
                None => continue,
            };
            if let Some(cid) = resolve_protein_to_contig(raw_cid, name_to_id) {
                let slot = &mut per_contig[cid as usize];
                for tok in rest.split(',').map(str::trim).filter(|t| !t.is_empty()) {
                    let base = tok.split('.').next().unwrap_or(tok);
                    if let Some(&mid) = model
                        .marker_to_id
                        .get(tok)
                        .or_else(|| model.marker_to_id.get(base))
                    {
                        slot.push(mid);
                    }
                }
            }
        }
    }

    Ok(ContigMarkers::from_per_contig(n_contigs, per_contig))
}

fn resolve_protein_to_contig(prot: &str, name_to_id: &HashMap<String, u32>) -> Option<u32> {
    if let Some(&id) = name_to_id.get(prot) {
        return Some(id);
    }
    if let Some((prefix, _)) = prot.rsplit_once("__g") {
        if let Some(&id) = name_to_id.get(prefix) {
            return Some(id);
        }
    }
    if let Some((prefix, _)) = prot.rsplit_once('_') {
        if let Some(&id) = name_to_id.get(prefix) {
            return Some(id);
        }
    }
    None
}

/// Loads optional contig taxonomy (9-column NCLB `taxonomy_1kb.tsv` or 2-column `;`-delimited TSV).
pub fn load_taxonomy(
    path: &Path,
    name_to_id: &HashMap<String, u32>,
    n_contigs: usize,
) -> Result<Vec<Option<Taxon>>, String> {
    let file = File::open(path)
        .map_err(|e| format!("Failed to open taxonomy {}: {}", path.display(), e))?;
    let mut reader = BufReader::with_capacity(256 * 1024, file);
    let mut out: Vec<Option<Taxon>> = vec![None; n_contigs];

    let mut first = String::new();
    if reader
        .read_line(&mut first)
        .map_err(|e| format!("Taxonomy read error: {}", e))?
        == 0
    {
        return Ok(out);
    }
    let first_cols: Vec<&str> = first.trim_end_matches(&['\n', '\r'][..]).split('\t').collect();
    let has_header = !first_cols.is_empty()
        && matches!(
            first_cols[0].to_ascii_lowercase().as_str(),
            "contig" | "contig_id" | "sequenceid"
        );

    let parse_row = |s: &str, out: &mut [Option<Taxon>]| {
        let parts: Vec<&str> = s.split('\t').collect();
        if parts.is_empty() {
            return;
        }
        let idx = match name_to_id.get(parts[0]) {
            Some(&i) => i as usize,
            None => return,
        };
        if parts.len() >= 9 {
            let ranks = [
                parts[2].to_owned(),
                parts[3].to_owned(),
                parts[4].to_owned(),
                parts[5].to_owned(),
                parts[6].to_owned(),
                parts[7].to_owned(),
                parts[8].to_owned(),
            ];
            let kind = classify_contig_domain(&ranks);
            out[idx] = Some(Taxon { ranks, kind });
        } else if parts.len() >= 2 {
            let mut ranks: [String; 7] = Default::default();
            for (r_i, tok) in parts[parts.len() - 1].split(';').take(7).enumerate() {
                let cleaned = tok.trim().rsplit("__").next().unwrap_or("").trim();
                ranks[r_i] = cleaned.to_owned();
            }
            let kind = classify_contig_domain(&ranks);
            out[idx] = Some(Taxon { ranks, kind });
        }
    };

    if !has_header {
        parse_row(first.trim_end_matches(&['\n', '\r'][..]), &mut out);
    }

    let mut line = String::new();
    loop {
        line.clear();
        let nr = reader
            .read_line(&mut line)
            .map_err(|e| format!("Taxonomy read error: {}", e))?;
        if nr == 0 {
            break;
        }
        let s = line.trim_end_matches(&['\n', '\r'][..]);
        if !s.is_empty() {
            parse_row(s, &mut out);
        }
    }

    Ok(out)
}

/// Loads initial `contig\tbin` TSV mapping (supports CAMI `.binning` files with `@` headers).
pub fn load_binning_tsv(path: &Path) -> Result<Vec<(String, String)>, String> {
    let file = File::open(path)
        .map_err(|e| format!("Failed to open bins TSV {}: {}", path.display(), e))?;
    let reader = BufReader::with_capacity(256 * 1024, file);
    let mut map: BTreeMap<String, String> = BTreeMap::new();
    for line_res in reader.lines() {
        let line = line_res.map_err(|e| format!("Bins TSV read error: {}", e))?;
        let s = line.trim();
        if s.is_empty() || s.starts_with('#') || s.starts_with('@') {
            continue;
        }
        let mut parts = s.split('\t');
        let cid = match parts.next() {
            Some(c) if !c.is_empty() => c,
            _ => continue,
        };
        let bid = match parts.next() {
            Some(b) if !b.is_empty() => b,
            _ => continue,
        };
        if matches!(cid, "contig_id" | "contig" | "sequence_id" | "SEQUENCEID") {
            continue;
        }
        map.insert(cid.to_owned(), bid.to_owned());
    }
    Ok(map.into_iter().collect())
}

/// Writes sorted `contig\tbin` TSV.
pub fn write_binning_tsv(path: &Path, rows: &[(String, String)]) -> Result<(), String> {
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent)
                .map_err(|e| format!("Failed to create output dir {}: {}", parent.display(), e))?;
        }
    }
    let file = File::create(path)
        .map_err(|e| format!("Failed to create output TSV {}: {}", path.display(), e))?;
    let mut w = BufWriter::with_capacity(256 * 1024, file);
    for (cid, bid) in rows {
        writeln!(w, "{}\t{}", cid, bid)
            .map_err(|e| format!("Write error in {}: {}", path.display(), e))?;
    }
    w.flush()
        .map_err(|e| format!("Flush error in {}: {}", path.display(), e))
}

/// Streams input FASTA once to write per-bin `<bins_dir>/<bin_id>.fa` files for all bins
/// present in `contig_to_bin` whose bin ID is in `allowed_bins`.
pub fn write_bins_fasta_dir(
    fasta_path: &Path,
    bins_dir: &Path,
    contig_to_bin: &HashMap<String, String>,
    allowed_bins: &std::collections::HashSet<String>,
) -> Result<usize, String> {
    fs::create_dir_all(bins_dir)
        .map_err(|e| format!("Failed to create bins-dir {}: {}", bins_dir.display(), e))?;
    let mut writers: HashMap<String, BufWriter<File>> = HashMap::new();
    for bid in allowed_bins {
        let fp = bins_dir.join(format!("{}.fa", bid));
        let f = File::create(&fp)
            .map_err(|e| format!("Failed to create bin FASTA {}: {}", fp.display(), e))?;
        writers.insert(bid.clone(), BufWriter::with_capacity(64 * 1024, f));
    }

    let file = File::open(fasta_path)
        .map_err(|e| format!("Failed to open FASTA {}: {}", fasta_path.display(), e))?;
    let mut reader = BufReader::with_capacity(512 * 1024, file);
    let mut line = Vec::with_capacity(8192);
    let mut cur_bin: Option<String> = None;

    loop {
        line.clear();
        let nr = reader
            .read_until(b'\n', &mut line)
            .map_err(|e| format!("FASTA read error: {}", e))?;
        if nr == 0 {
            break;
        }
        if line[0] == b'>' {
            let header = std::str::from_utf8(&line[1..])
                .map_err(|e| format!("Invalid UTF-8 in FASTA header: {}", e))?
                .trim();
            let cid = header.split_whitespace().next().unwrap_or("");
            cur_bin = contig_to_bin
                .get(cid)
                .filter(|b| allowed_bins.contains(*b))
                .cloned();
            if let Some(ref bid) = cur_bin {
                if let Some(w) = writers.get_mut(bid) {
                    w.write_all(&line)
                        .map_err(|e| format!("Write error for bin {}: {}", bid, e))?;
                }
            }
        } else if let Some(ref bid) = cur_bin {
            if let Some(w) = writers.get_mut(bid) {
                w.write_all(&line)
                    .map_err(|e| format!("Write error for bin {}: {}", bid, e))?;
            }
        }
    }

    let count = writers.len();
    for (bid, mut w) in writers {
        w.flush()
            .map_err(|e| format!("Flush error for bin {}: {}", bid, e))?;
    }
    Ok(count)
}
