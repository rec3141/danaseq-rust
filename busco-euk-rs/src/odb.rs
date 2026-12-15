//! Compact `.eukodb` binary database format and `build-odb` implementation supporting
//! both HMM directories (BUSCO/Pfam/KOfam) and eukaryotic reference proteomes with
//! bacterial/archaeal negative-filter calibration.

use std::collections::{HashMap, HashSet};
use std::fs::{self, File};
use std::io::{self, Write};
use std::path::{Path, PathBuf};

use crate::fasta::{aa_to_idx, aa_to_murphy11, read_fasta, ALPH_SIZE};
use crate::hmm::{
    build_profile_from_orthologs, infer_category, parse_hmm_file, parse_ko_list,
    parse_lengths_cutoff, parse_scores_cutoff, MarkerProfile,
};
use crate::search::{search_proteins, PreparedOdb};
use crate::zlib::{compress_gzip_bytes, decompress_gzip_bytes};

const EUKODB_MAGIC_V1: &[u8; 8] = b"EUKODB01";
const EUKODB_MAGIC_V2: &[u8; 8] = b"EUKODB02";

/// Environment variable checked when `--odb` is not supplied on the command line.
pub const ENV_BUSCO_EUK_ODB: &str = "BUSCO_EUK_ODB";

/// Collection of calibrated eukaryotic marker profiles with lineage metadata.
#[derive(Debug, Clone)]
pub struct EukOdb {
    pub name: String,
    pub version: String,
    pub markers: Vec<MarkerProfile>,
}

impl EukOdb {
    /// Loads an `.eukodb` database from an explicit CLI path or the `BUSCO_EUK_ODB`
    /// environment variable.
    pub fn load_from_path_or_env(cli_path: Option<&Path>) -> Result<Self, String> {
        let path = if let Some(p) = cli_path {
            p.to_path_buf()
        } else if let Ok(env_val) = std::env::var(ENV_BUSCO_EUK_ODB) {
            let trimmed = env_val.trim();
            if trimmed.is_empty() {
                return Err(missing_odb_message());
            }
            PathBuf::from(trimmed)
        } else {
            return Err(missing_odb_message());
        };
        Self::load(&path)
            .map_err(|e| format!("Failed to load ODB {}: {}", path.display(), e))
    }

    /// Saves this ODB as a gzip-compressed binary `.eukodb` file.
    pub fn save(&self, path: &Path) -> io::Result<()> {
        let bytes = serialize_eukodb(self)?;
        if let Some(parent) = path.parent() {
            if !parent.as_os_str().is_empty() {
                fs::create_dir_all(parent)?;
            }
        }
        let mut f = File::create(path)?;
        f.write_all(&bytes)?;
        Ok(())
    }

    /// Loads an `.eukodb` binary file from disk.
    pub fn load(path: &Path) -> io::Result<Self> {
        let raw = fs::read(path)?;
        load_eukodb_bytes(&raw)
    }
}

/// Returns actionable guidance when no `.eukodb` marker database is provided.
pub fn missing_odb_message() -> String {
    format!(
        "No eukaryotic marker database specified. Pass --odb <file.eukodb>, set {}, \
         or supply --hmms <file|dir>. Build an .eukodb archive from BUSCO/Pfam/KOfam HMMs \
         or reference proteomes with `busco-euk-rs build-odb (--hmms <file|dir> | --proteomes <dir>) -o <out.eukodb>`.",
        ENV_BUSCO_EUK_ODB
    )
}

/// Serializes an `EukOdb` to `EUKODB02` header + gzipped binary payload with exact f32 weights.
pub fn serialize_eukodb(odb: &EukOdb) -> io::Result<Vec<u8>> {
    let mut payload = Vec::with_capacity(64 * 1024);
    write_str(&mut payload, &odb.name);
    write_str(&mut payload, &odb.version);
    payload.extend_from_slice(&(odb.markers.len() as u32).to_le_bytes());

    for m in &odb.markers {
        write_str(&mut payload, &m.id);
        write_str(&mut payload, &m.name);
        write_str(&mut payload, &m.category);
        write_str(&mut payload, &m.description);
        payload.extend_from_slice(&(m.length as u32).to_le_bytes());
        payload.extend_from_slice(&m.score_cutoff.to_le_bytes());
        payload.extend_from_slice(&m.length_mean.to_le_bytes());
        payload.extend_from_slice(&m.length_sigma.to_le_bytes());
        payload.extend_from_slice(&m.min_complete_frac.to_le_bytes());
        payload.extend_from_slice(&m.max_prok_score.to_le_bytes());
        payload.extend_from_slice(&m.evd_msv.0.to_le_bytes());
        payload.extend_from_slice(&m.evd_msv.1.to_le_bytes());
        payload.extend_from_slice(&m.evd_vit.0.to_le_bytes());
        payload.extend_from_slice(&m.evd_vit.1.to_le_bytes());
        payload.extend_from_slice(&m.evd_fwd.0.to_le_bytes());
        payload.extend_from_slice(&m.evd_fwd.1.to_le_bytes());
        payload.extend_from_slice(&m.consensus);
        let em_u8: &[u8] =
            unsafe { std::slice::from_raw_parts(m.em_lod_q.as_ptr() as *const u8, m.em_lod_q.len()) };
        payload.extend_from_slice(em_u8);
        let tr_u8: &[u8] =
            unsafe { std::slice::from_raw_parts(m.trans_q.as_ptr() as *const u8, m.trans_q.len()) };
        payload.extend_from_slice(tr_u8);
        let em_f32_len = m.length * ALPH_SIZE;
        if m.em_lod_exact.len() == em_f32_len {
            for &v in &m.em_lod_exact {
                payload.extend_from_slice(&v.to_le_bytes());
            }
        } else {
            for &q in &m.em_lod_q {
                payload.extend_from_slice(&((q as f32) / crate::hmm::QUANT_SCALE).to_le_bytes());
            }
        }
        let tr_f32_len = m.length * 7;
        if m.trans_exact.len() == tr_f32_len {
            for &v in &m.trans_exact {
                payload.extend_from_slice(&v.to_le_bytes());
            }
        } else {
            for &q in &m.trans_q {
                let v = if q <= -126 {
                    -1.0e30_f32
                } else {
                    (q as f32) / crate::hmm::QUANT_SCALE
                };
                payload.extend_from_slice(&v.to_le_bytes());
            }
        }
    }

    let gz = compress_gzip_bytes(&payload, 6)?;
    let mut out = Vec::with_capacity(8 + gz.len());
    out.extend_from_slice(EUKODB_MAGIC_V2);
    out.extend_from_slice(&gz);
    Ok(out)
}

/// Deserializes an `EukOdb` from raw bytes (`EUKODB01` or `EUKODB02` + gzipped payload).
pub fn load_eukodb_bytes(raw: &[u8]) -> io::Result<EukOdb> {
    if raw.len() < 8 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "Invalid .eukodb magic header (expected EUKODB01 or EUKODB02)",
        ));
    }
    let is_v2 = if &raw[..8] == EUKODB_MAGIC_V2 {
        true
    } else if &raw[..8] == EUKODB_MAGIC_V1 {
        false
    } else {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "Invalid .eukodb magic header (expected EUKODB01 or EUKODB02)",
        ));
    };
    let payload = decompress_gzip_bytes(&raw[8..])?;
    let mut pos = 0usize;
    let name = read_str(&payload, &mut pos)?;
    let version = read_str(&payload, &mut pos)?;
    let n_markers = read_u32(&payload, &mut pos)? as usize;

    let mut markers = Vec::with_capacity(n_markers);
    for _ in 0..n_markers {
        let id = read_str(&payload, &mut pos)?;
        let mname = read_str(&payload, &mut pos)?;
        let category = read_str(&payload, &mut pos)?;
        let description = read_str(&payload, &mut pos)?;
        let length = read_u32(&payload, &mut pos)? as usize;
        let score_cutoff = read_f32(&payload, &mut pos)?;
        let length_mean = read_f32(&payload, &mut pos)?;
        let length_sigma = read_f32(&payload, &mut pos)?;
        let min_complete_frac = read_f32(&payload, &mut pos)?;
        let max_prok_score = read_f32(&payload, &mut pos)?;
        let evd_msv = (read_f32(&payload, &mut pos)?, read_f32(&payload, &mut pos)?);
        let evd_vit = (read_f32(&payload, &mut pos)?, read_f32(&payload, &mut pos)?);
        let evd_fwd = (read_f32(&payload, &mut pos)?, read_f32(&payload, &mut pos)?);

        let consensus = read_bytes(&payload, &mut pos, length)?;
        let em_bytes = read_bytes(&payload, &mut pos, length * ALPH_SIZE)?;
        let em_lod_q: Vec<i8> = em_bytes.into_iter().map(|b| b as i8).collect();
        let tr_bytes = read_bytes(&payload, &mut pos, length * 7)?;
        let trans_q: Vec<i8> = tr_bytes.into_iter().map(|b| b as i8).collect();

        let (em_lod_exact, trans_exact) = if is_v2 {
            let mut em_ex = Vec::with_capacity(length * ALPH_SIZE);
            for _ in 0..(length * ALPH_SIZE) {
                em_ex.push(read_f32(&payload, &mut pos)?);
            }
            let mut tr_ex = Vec::with_capacity(length * 7);
            for _ in 0..(length * 7) {
                tr_ex.push(read_f32(&payload, &mut pos)?);
            }
            (em_ex, tr_ex)
        } else {
            let em_ex: Vec<f32> = em_lod_q
                .iter()
                .map(|&q| (q as f32) / crate::hmm::QUANT_SCALE)
                .collect();
            let tr_ex: Vec<f32> = trans_q
                .iter()
                .map(|&q| {
                    if q <= -126 {
                        -1.0e30_f32
                    } else {
                        (q as f32) / crate::hmm::QUANT_SCALE
                    }
                })
                .collect();
            (em_ex, tr_ex)
        };

        markers.push(MarkerProfile {
            id,
            name: mname,
            category,
            description,
            length,
            score_cutoff,
            length_mean,
            length_sigma,
            min_complete_frac,
            max_prok_score,
            evd_msv,
            evd_vit,
            evd_fwd,
            consensus,
            em_lod_q,
            trans_q,
            em_lod_exact,
            trans_exact,
        });
    }

    Ok(EukOdb {
        name,
        version,
        markers,
    })
}

fn write_str(buf: &mut Vec<u8>, s: &str) {
    let b = s.as_bytes();
    buf.extend_from_slice(&(b.len() as u32).to_le_bytes());
    buf.extend_from_slice(b);
}

fn read_u32(buf: &[u8], pos: &mut usize) -> io::Result<u32> {
    if *pos + 4 > buf.len() {
        return Err(io::Error::new(io::ErrorKind::UnexpectedEof, "truncated u32"));
    }
    let v = u32::from_le_bytes(buf[*pos..*pos + 4].try_into().unwrap());
    *pos += 4;
    Ok(v)
}

fn read_f32(buf: &[u8], pos: &mut usize) -> io::Result<f32> {
    if *pos + 4 > buf.len() {
        return Err(io::Error::new(io::ErrorKind::UnexpectedEof, "truncated f32"));
    }
    let v = f32::from_le_bytes(buf[*pos..*pos + 4].try_into().unwrap());
    *pos += 4;
    Ok(v)
}

fn read_bytes(buf: &[u8], pos: &mut usize, n: usize) -> io::Result<Vec<u8>> {
    if *pos + n > buf.len() {
        return Err(io::Error::new(io::ErrorKind::UnexpectedEof, "truncated bytes"));
    }
    let out = buf[*pos..*pos + n].to_vec();
    *pos += n;
    Ok(out)
}

fn read_str(buf: &[u8], pos: &mut usize) -> io::Result<String> {
    let len = read_u32(buf, pos)? as usize;
    let bytes = read_bytes(buf, pos, len)?;
    String::from_utf8(bytes).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
}

/// Configuration for `build-odb`.
#[derive(Debug, Clone)]
pub struct BuildOdbConfig {
    pub name: String,
    pub hmms_path: Option<PathBuf>,
    pub scores_cutoff: Option<PathBuf>,
    pub lengths_cutoff: Option<PathBuf>,
    pub ko_list: Option<PathBuf>,
    pub proteomes: Vec<PathBuf>,
    pub neg_proteomes: Option<PathBuf>,
    pub min_presence_frac: f32,
    pub max_markers: usize,
    pub threads: usize,
    pub out_path: PathBuf,
}

/// Builds an `EukOdb` from either an HMM file/directory or a set of eukaryotic proteomes,
/// with optional bacterial/archaeal negative-filter calibration.
pub fn build_odb(cfg: &BuildOdbConfig) -> Result<EukOdb, String> {
    let mut odb = if let Some(hmms_path) = &cfg.hmms_path {
        build_from_hmms(
            &cfg.name,
            hmms_path,
            cfg.scores_cutoff.as_deref(),
            cfg.lengths_cutoff.as_deref(),
            cfg.ko_list.as_deref(),
        )?
    } else if !cfg.proteomes.is_empty() {
        build_from_proteomes(
            &cfg.name,
            &cfg.proteomes,
            cfg.min_presence_frac,
            cfg.max_markers,
        )?
    } else {
        return Err("build-odb requires either --hmms <file|dir> or --proteomes <dir|files>".to_string());
    };

    if odb.markers.is_empty() {
        return Err("No valid marker profiles were extracted".to_string());
    }

    // Optional bacterial/archaeal negative-filter calibration
    if let Some(neg_path) = &cfg.neg_proteomes {
        calibrate_negative_filter(&mut odb, neg_path, cfg.threads)?;
    }

    odb.save(&cfg.out_path)
        .map_err(|e| format!("Failed to save .eukodb to {}: {}", cfg.out_path.display(), e))?;
    Ok(odb)
}

/// Loads all `.hmm`/`.hmm.gz` models from a file or directory and converts them into an `EukOdb`.
pub fn build_from_hmms(
    odb_name: &str,
    hmms_path: &Path,
    scores_path: Option<&Path>,
    lengths_path: Option<&Path>,
    ko_list_path: Option<&Path>,
) -> Result<EukOdb, String> {
    let scores = match scores_path {
        Some(p) => parse_scores_cutoff(p)
            .map_err(|e| format!("Failed to read scores_cutoff {}: {}", p.display(), e))?,
        None => HashMap::new(),
    };
    let lengths = match lengths_path {
        Some(p) => parse_lengths_cutoff(p)
            .map_err(|e| format!("Failed to read lengths_cutoff {}: {}", p.display(), e))?,
        None => HashMap::new(),
    };
    let ko_meta = match ko_list_path {
        Some(p) => parse_ko_list(p)
            .map_err(|e| format!("Failed to read ko_list {}: {}", p.display(), e))?,
        None => HashMap::new(),
    };

    let mut hmm_files = Vec::new();
    if hmms_path.is_dir() {
        let entries = fs::read_dir(hmms_path)
            .map_err(|e| format!("Failed to read directory {}: {}", hmms_path.display(), e))?;
        for entry in entries.flatten() {
            let p = entry.path();
            if p.is_file() {
                let s = p.to_string_lossy();
                if s.ends_with(".hmm") || s.ends_with(".hmm.gz") {
                    hmm_files.push(p);
                }
            }
        }
        hmm_files.sort();
    } else {
        hmm_files.push(hmms_path.to_path_buf());
    }

    let mut markers = Vec::new();
    for hf in &hmm_files {
        let raws = parse_hmm_file(hf)
            .map_err(|e| format!("Failed to parse HMM file {}: {}", hf.display(), e))?;
        for mut raw in raws {
            let key = raw.name.clone();
            let acc_key = if !raw.acc.is_empty() && raw.acc != "-" {
                raw.acc.clone()
            } else {
                key.clone()
            };

            if raw.desc.is_empty() {
                if let Some((_, d)) = ko_meta.get(&key).or_else(|| ko_meta.get(&acc_key)) {
                    raw.desc = d.clone();
                }
            }

            let cutoff = scores
                .get(&key)
                .or_else(|| scores.get(&acc_key))
                .copied()
                .or_else(|| ko_meta.get(&key).map(|x| x.0 * 0.55))
                .or_else(|| raw.tc.map(|x| x.0))
                .or_else(|| raw.ga.map(|x| x.0))
                .unwrap_or_else(|| (raw.length as f32 * 0.25).clamp(40.0, 200.0));

            let (l_mean, l_sigma) = lengths
                .get(&key)
                .or_else(|| lengths.get(&acc_key))
                .copied()
                .unwrap_or_else(|| {
                    let m = raw.length as f32;
                    (m, (m * 0.15).max(15.0))
                });

            let cat = infer_category(&raw.desc);
            markers.push(raw.into_marker_profile(cutoff, l_mean, l_sigma, cat, 0.0));
        }
    }

    markers.sort_by(|a, b| a.id.cmp(&b.id));
    Ok(EukOdb {
        name: odb_name.to_string(),
        version: "0.1.0".to_string(),
        markers,
    })
}

/// Automatically extracts pan-eukaryotic single-copy ortholog families from curated eukaryotic
/// reference proteomes using Murphy-11 spaced-seed reciprocal-best-hit clustering.
fn build_from_proteomes(
    odb_name: &str,
    proteome_inputs: &[PathBuf],
    min_presence_frac: f32,
    max_markers: usize,
) -> Result<EukOdb, String> {
    let mut files = Vec::new();
    for inp in proteome_inputs {
        if inp.is_dir() {
            let entries = fs::read_dir(inp)
                .map_err(|e| format!("Failed to read directory {}: {}", inp.display(), e))?;
            for entry in entries.flatten() {
                let p = entry.path();
                if p.is_file() {
                    let s = p.to_string_lossy();
                    if s.ends_with(".faa")
                        || s.ends_with(".faa.gz")
                        || s.ends_with(".fas")
                        || s.ends_with(".fasta")
                        || s.ends_with(".fa")
                    {
                        files.push(p);
                    }
                }
            }
        } else {
            files.push(inp.clone());
        }
    }
    files.sort();
    if files.is_empty() {
        return Err("No proteome FASTA files found for build-odb --proteomes".to_string());
    }

    // Load proteomes and encode amino acids (`>= 80 aa`)
    struct ProtSeq {
        id: String,
        desc: String,
        aa_idx: Vec<u8>,
    }
    let mut genomes: Vec<Vec<ProtSeq>> = Vec::with_capacity(files.len());
    for f in &files {
        let recs = read_fasta(f)
            .map_err(|e| format!("Failed to read proteome {}: {}", f.display(), e))?;
        let mut prots = Vec::new();
        for r in recs {
            if r.seq.len() >= 80 && r.seq.len() <= 2500 {
                let idx: Vec<u8> = r.seq.iter().map(|&b| aa_to_idx(b)).collect();
                prots.push(ProtSeq {
                    id: r.id,
                    desc: r.desc,
                    aa_idx: idx,
                });
            }
        }
        genomes.push(prots);
    }

    let n_genomes = genomes.len();
    let min_present = ((n_genomes as f32) * min_presence_frac).ceil().max(1.0) as usize;

    // Extract Murphy-11 spaced 6-mers (`111011`, weight 5) per protein
    let extract_seeds = |seq: &[u8]| -> Vec<u32> {
        if seq.len() < 6 {
            return Vec::new();
        }
        let mut out = Vec::with_capacity(seq.len() - 5);
        for i in 0..=seq.len() - 6 {
            let k = (aa_to_murphy11(seq[i]) as u32) * 14641
                + (aa_to_murphy11(seq[i + 1]) as u32) * 1331
                + (aa_to_murphy11(seq[i + 2]) as u32) * 121
                + (aa_to_murphy11(seq[i + 4]) as u32) * 11
                + (aa_to_murphy11(seq[i + 5]) as u32);
            out.push(k);
        }
        out.sort_unstable();
        out.dedup();
        out
    };

    // Build seed index for every genome `g >= 1` (and for genome 0 self-paralog filtering)
    let mut genome_seed_idx: Vec<HashMap<u32, Vec<usize>>> = Vec::with_capacity(n_genomes);
    for g in 0..n_genomes {
        let mut idx: HashMap<u32, Vec<usize>> = HashMap::new();
        for (pi, p) in genomes[g].iter().enumerate() {
            for s in extract_seeds(&p.aa_idx) {
                idx.entry(s).or_default().push(pi);
            }
        }
        // Drop ultra-repetitive seeds occurring in >20 proteins within one genome
        idx.retain(|_, v| v.len() <= 20);
        genome_seed_idx.push(idx);
    }

    // Use genome 0 as anchor: find single-copy ortholog families across all genomes
    let mut families: Vec<(usize, String, String, Vec<Vec<u8>>)> = Vec::new();
    let mut used_in_genome: Vec<HashSet<usize>> = vec![HashSet::new(); n_genomes];

    for (p0_idx, p0) in genomes[0].iter().enumerate() {
        let seeds0 = extract_seeds(&p0.aa_idx);
        if seeds0.len() < 20 {
            continue;
        }

        // Reject multi-copy paralogs within anchor genome 0
        let mut self_hits: HashMap<usize, usize> = HashMap::new();
        for &s in &seeds0 {
            if let Some(list) = genome_seed_idx[0].get(&s) {
                for &other in list {
                    if other != p0_idx {
                        *self_hits.entry(other).or_insert(0) += 1;
                    }
                }
            }
        }
        let max_self = self_hits.values().copied().max().unwrap_or(0);
        if max_self * 4 >= seeds0.len() {
            continue;
        }

        let mut members: Vec<(usize, usize)> = vec![(0, p0_idx)];
        let mut is_single_copy = true;

        for g in 1..n_genomes {
            let mut counts: HashMap<usize, usize> = HashMap::new();
            for &s in &seeds0 {
                if let Some(list) = genome_seed_idx[g].get(&s) {
                    for &pi in list {
                        *counts.entry(pi).or_insert(0) += 1;
                    }
                }
            }
            let min_shared = (seeds0.len() / 10).max(8);
            let mut passing: Vec<(usize, usize)> = counts
                .into_iter()
                .filter(|&(pi, c)| {
                    if c < min_shared {
                        return false;
                    }
                    let l1 = genomes[g][pi].aa_idx.len();
                    let l0 = p0.aa_idx.len();
                    l1 * 10 >= l0 * 6 && l0 * 10 >= l1 * 6
                })
                .collect();
            passing.sort_by(|a, b| b.1.cmp(&a.1));

            if passing.is_empty() {
                continue;
            }
            // Reject if genome g has a strong second paralog (>= 60% of best shared seeds)
            if passing.len() >= 2 && passing[1].1 * 10 >= passing[0].1 * 6 {
                is_single_copy = false;
                break;
            }
            let best_pi = passing[0].0;
            if used_in_genome[g].contains(&best_pi) {
                is_single_copy = false;
                break;
            }
            members.push((g, best_pi));
        }

        if is_single_copy && members.len() >= min_present {
            for &(g, pi) in &members {
                used_in_genome[g].insert(pi);
            }
            let seqs: Vec<Vec<u8>> = members
                .iter()
                .map(|&(g, pi)| genomes[g][pi].aa_idx.clone())
                .collect();
            let desc = if p0.desc.is_empty() {
                p0.id.clone()
            } else {
                p0.desc.clone()
            };
            families.push((members.len(), p0.id.clone(), desc, seqs));
            if families.len() >= max_markers {
                break;
            }
        }
    }

    let mut markers = Vec::with_capacity(families.len());
    for (idx, (_, orig_id, desc, seqs)) in families.into_iter().enumerate() {
        let id = format!("EUKOG{:04}", idx + 1);
        markers.push(build_profile_from_orthologs(id, orig_id, desc, &seqs, None));
    }

    Ok(EukOdb {
        name: odb_name.to_string(),
        version: "0.1.0".to_string(),
        markers,
    })
}

/// Calibrates marker score cutoffs against prokaryotic negative-control proteomes so bacterial
/// or archaeal homologs cannot trigger false eukaryotic completeness.
fn calibrate_negative_filter(odb: &mut EukOdb, neg_path: &Path, threads: usize) -> Result<(), String> {
    let neg_recs = read_fasta(neg_path)
        .map_err(|e| format!("Failed to read negative-control proteomes {}: {}", neg_path.display(), e))?;
    // Lower cutoffs temporarily to detect any prokaryotic cross-reactivity
    let orig_cutoffs: Vec<f32> = odb.markers.iter().map(|m| m.score_cutoff).collect();
    for m in &mut odb.markers {
        m.score_cutoff = 25.0;
    }
    let prepared = PreparedOdb::from_odb(odb);
    let hits = search_proteins(&prepared, &neg_recs, threads, false);

    let mut max_neg = vec![0.0f32; odb.markers.len()];
    for h in &hits {
        if h.bitscore > max_neg[h.marker_idx] {
            max_neg[h.marker_idx] = h.bitscore;
        }
    }

    // Restore cutoffs with negative-exclusion safety margin (`max(orig, max_neg * 1.30 + 30.0)`)
    let mut kept = Vec::with_capacity(odb.markers.len());
    for (i, mut m) in odb.markers.drain(..).enumerate() {
        m.max_prok_score = max_neg[i];
        let calibrated = orig_cutoffs[i].max(max_neg[i] * 1.30 + 30.0);
        // Drop markers where prokaryotic homology is excessively high relative to model length
        if max_neg[i] < (m.length as f32) * 0.90 {
            m.score_cutoff = calibrated;
            kept.push(m);
        }
    }
    odb.markers = kept;
    Ok(())
}
