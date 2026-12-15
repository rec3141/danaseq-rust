use std::cmp::Ordering;
use std::collections::HashMap;
use std::fs::{self, File};
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::thread;

/// Clustering strategy for ANI-based bin dereplication.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ClusterMode {
    Greedy,
    SingleLinkage,
}

/// Configuration for `magscot-rs derep`.
#[derive(Debug, Clone)]
pub struct DerepConfig {
    pub ani_threshold: f64,
    pub min_af_pct: f64,
    pub min_completeness: f64,
    pub max_contamination: f64,
    pub min_size_bp: u64,
    pub kmer_size: usize,
    pub mode: ClusterMode,
}

/// Quality metrics for one bin parsed from CheckM2 or marker QC TSV.
#[derive(Debug, Clone, Copy)]
pub struct QualityRecord {
    pub completeness: f64,
    pub contamination: f64,
}

/// Non-overlapping genomic window size (bp) for windowed FracMinHash aligned-fraction estimation.
pub const AF_WINDOW_BP: u64 = 10_000;

/// FracMinHash sketch, 10 kb window index, and assembly statistics for one bin FASTA.
#[derive(Debug, Clone)]
pub struct GenomeSketch {
    pub name: String,
    pub path: PathBuf,
    pub total_bp: u64,
    pub n_contigs: usize,
    pub n50: u64,
    /// Sorted, deduplicated canonical k-mer hashes `<= u64::MAX / scale`.
    pub hashes: Vec<u64>,
    /// Length in bp of each 10 kb genome window.
    pub window_bp: Vec<u32>,
    /// Number of distinct sketch hashes occurring in each window.
    pub window_hash_counts: Vec<u32>,
    /// CSR offsets parallel to `hashes` (length `hashes.len() + 1`) indexing into `hash_wins`.
    pub hash_win_offsets: Vec<u32>,
    /// Window indices (`0..window_bp.len()`) containing each hash in `hashes`.
    pub hash_wins: Vec<u32>,
}

#[derive(Debug, Clone)]
pub struct ClusterRow {
    pub genome: String,
    pub representative: Option<String>,
    pub ani: Option<f64>,
    pub af_genome: Option<f64>,
    pub af_representative: Option<f64>,
    pub completeness: Option<f64>,
    pub contamination: Option<f64>,
    pub status: String,
    pub rep_source_path: Option<PathBuf>,
}

#[derive(Debug, Clone, Default)]
pub struct DerepStats {
    pub total_genomes: usize,
    pub representatives: usize,
    pub members: usize,
    pub failed_quality: usize,
    pub too_small: usize,
    pub no_quality: usize,
    pub candidate_pairs_evaluated: usize,
}

#[derive(Debug)]
pub struct DerepOutput {
    pub rows: Vec<ClusterRow>,
    pub stats: DerepStats,
}

#[inline]
fn splitmix64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9E37_79B9_7F4A_7C15);
    x = (x ^ (x >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    x ^ (x >> 31)
}

#[inline]
fn encode_base(b: u8) -> Option<u64> {
    match b {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' => Some(3),
        _ => None,
    }
}

/// Computes canonical k-mer FracMinHash sketch (`k <= 31`) and assembly stats from DNA sequences.
pub fn sketch_fasta_reader<R: BufRead>(
    name: String,
    path: PathBuf,
    mut reader: R,
    k: usize,
    scale: u64,
) -> Result<GenomeSketch, String> {
    let k = k.clamp(7, 31);
    let max_hash = u64::MAX / scale.max(1);
    let mask: u64 = if k == 32 {
        u64::MAX
    } else {
        (1u64 << (2 * k)) - 1
    };
    let rc_shift = 2 * (k - 1);

    let mut raw_pairs: Vec<(u64, u32)> = Vec::new();
    let mut contig_lengths: Vec<u64> = Vec::new();
    let mut cur_len: u64 = 0;
    let mut cum_bp: u64 = 0;
    let mut in_seq = false;

    let mut fwd: u64 = 0;
    let mut rev: u64 = 0;
    let mut valid_run: usize = 0;

    let mut buf = Vec::with_capacity(4096);
    loop {
        buf.clear();
        let n = reader
            .read_until(b'\n', &mut buf)
            .map_err(|e| format!("FASTA read error in {}: {}", path.display(), e))?;
        if n == 0 {
            break;
        }
        if buf[0] == b'>' {
            if in_seq {
                contig_lengths.push(cur_len);
            }
            in_seq = true;
            cur_len = 0;
            fwd = 0;
            rev = 0;
            valid_run = 0;
            continue;
        }
        if !in_seq {
            continue;
        }
        for &b in &buf {
            if matches!(b, b'\n' | b'\r' | b' ' | b'\t') {
                continue;
            }
            let win_id = (cum_bp / AF_WINDOW_BP) as u32;
            cur_len += 1;
            cum_bp += 1;
            if let Some(code) = encode_base(b) {
                fwd = ((fwd << 2) | code) & mask;
                rev = (rev >> 2) | ((3 - code) << rc_shift);
                valid_run += 1;
                if valid_run >= k {
                    let canon = fwd.min(rev);
                    let h = splitmix64(canon);
                    if h <= max_hash {
                        raw_pairs.push((h, win_id));
                    }
                }
            } else {
                fwd = 0;
                rev = 0;
                valid_run = 0;
            }
        }
    }
    if in_seq {
        contig_lengths.push(cur_len);
    }

    let total_bp: u64 = contig_lengths.iter().sum();
    let n_contigs = contig_lengths.len();
    let n50 = compute_n50(&mut contig_lengths, total_bp);

    let n_windows = if total_bp == 0 {
        0
    } else {
        ((total_bp - 1) / AF_WINDOW_BP + 1) as usize
    };
    let mut window_bp = Vec::with_capacity(n_windows);
    for w in 0..n_windows {
        let start = (w as u64) * AF_WINDOW_BP;
        let end = ((w as u64 + 1) * AF_WINDOW_BP).min(total_bp);
        window_bp.push((end - start) as u32);
    }

    raw_pairs.sort_unstable();
    raw_pairs.dedup();

    let mut hashes: Vec<u64> = Vec::new();
    let mut hash_win_offsets: Vec<u32> = Vec::new();
    let mut hash_wins: Vec<u32> = Vec::with_capacity(raw_pairs.len());
    let mut window_hash_counts = vec![0u32; n_windows];

    let mut idx = 0usize;
    while idx < raw_pairs.len() {
        let h = raw_pairs[idx].0;
        hashes.push(h);
        hash_win_offsets.push(hash_wins.len() as u32);
        while idx < raw_pairs.len() && raw_pairs[idx].0 == h {
            let w = raw_pairs[idx].1;
            hash_wins.push(w);
            if (w as usize) < n_windows {
                window_hash_counts[w as usize] += 1;
            }
            idx += 1;
        }
    }
    hash_win_offsets.push(hash_wins.len() as u32);

    Ok(GenomeSketch {
        name,
        path,
        total_bp,
        n_contigs,
        n50,
        hashes,
        window_bp,
        window_hash_counts,
        hash_win_offsets,
        hash_wins,
    })
}

fn compute_n50(lengths: &mut [u64], total_bp: u64) -> u64 {
    if lengths.is_empty() || total_bp == 0 {
        return 0;
    }
    lengths.sort_unstable_by(|a, b| b.cmp(a));
    let half = (total_bp + 1) / 2;
    let mut acc = 0u64;
    for &l in lengths.iter() {
        acc += l;
        if acc >= half {
            return l;
        }
    }
    *lengths.last().unwrap_or(&0)
}

/// Discovers `.fa`, `.fna`, and `.fasta` files across one or more bin directories.
/// Rejects duplicate genome basenames across inputs so file-to-quality pairing is unambiguous
/// and independent of input directory order.
pub fn discover_bin_fastas(dirs: &[PathBuf]) -> Result<Vec<(String, PathBuf)>, String> {
    let mut seen: HashMap<String, PathBuf> = HashMap::new();
    let mut order: Vec<(String, PathBuf)> = Vec::new();

    for dir in dirs {
        let entries = fs::read_dir(dir)
            .map_err(|e| format!("Failed to read bins dir {}: {}", dir.display(), e))?;
        let mut paths: Vec<PathBuf> = Vec::new();
        for entry_res in entries {
            let entry = entry_res
                .map_err(|e| format!("Dir entry error in {}: {}", dir.display(), e))?;
            let p = entry.path();
            if !p.is_file() {
                continue;
            }
            if let Some(ext) = p.extension().and_then(|e| e.to_str()) {
                if matches!(ext.to_ascii_lowercase().as_str(), "fa" | "fna" | "fasta") {
                    paths.push(p);
                }
            }
        }
        paths.sort();
        for p in paths {
            let stem = strip_fasta_ext(
                p.file_name()
                    .and_then(|s| s.to_str())
                    .unwrap_or(""),
            );
            if stem.is_empty() {
                continue;
            }
            if let Some(prev) = seen.get(&stem) {
                return Err(format!(
                    "Duplicate genome identifier '{}' found in both '{}' and '{}'; genome basenames must be unique across --bins-dir inputs",
                    stem,
                    prev.display(),
                    p.display()
                ));
            }
            seen.insert(stem.clone(), p.clone());
            order.push((stem, p));
        }
    }

    order.sort_by(|a, b| a.0.cmp(&b.0));
    Ok(order)
}

fn strip_fasta_ext(fname: &str) -> String {
    for ext in [".fasta", ".fna", ".fa", ".FASTA", ".FNA", ".FA"] {
        if let Some(stem) = fname.strip_suffix(ext) {
            return stem.to_owned();
        }
    }
    fname.to_owned()
}

/// Parses one or more CheckM2 / marker QC TSV files into a `genome_name -> QualityRecord` map.
/// Rejects non-finite quality values and conflicting duplicate genome rows across or within tables.
pub fn load_quality_tsvs(paths: &[PathBuf]) -> Result<HashMap<String, QualityRecord>, String> {
    let mut map: HashMap<String, (QualityRecord, PathBuf, usize)> = HashMap::new();

    for path in paths {
        let file = File::open(path)
            .map_err(|e| format!("Failed to open quality TSV {}: {}", path.display(), e))?;
        let reader = BufReader::new(file);

        let mut name_col: usize = 0;
        let mut comp_col: usize = 1;
        let mut cont_col: usize = 2;
        let mut header_checked = false;
        let mut file_rows: Vec<(String, QualityRecord, usize)> = Vec::new();
        let mut max_comp_seen = 0.0f64;
        let mut max_cont_seen = 0.0f64;

        for (line_idx, line_res) in reader.lines().enumerate() {
            let line_no = line_idx + 1;
            let line =
                line_res.map_err(|e| format!("Read error in {}: {}", path.display(), e))?;
            let s = line.trim();
            if s.is_empty() || s.starts_with('#') {
                continue;
            }
            let cols: Vec<&str> = s.split('\t').collect();
            if cols.len() < 3 {
                continue;
            }

            if !header_checked {
                header_checked = true;
                // Detect header row by checking if column 1 fails float parsing.
                if cols[1].trim().parse::<f64>().is_err() {
                    for (idx, h) in cols.iter().enumerate() {
                        let hl = h.trim().to_ascii_lowercase();
                        if matches!(hl.as_str(), "name" | "genome" | "bin_id" | "bin") {
                            name_col = idx;
                        } else if hl == "completeness" {
                            comp_col = idx;
                        } else if hl == "contamination" {
                            cont_col = idx;
                        }
                    }
                    continue;
                }
            }

            let Some(&raw_name) = cols.get(name_col) else {
                continue;
            };
            let clean_name = strip_fasta_ext(raw_name.trim());
            let Some(&raw_comp) = cols.get(comp_col) else {
                continue;
            };
            let Some(&raw_cont) = cols.get(cont_col) else {
                continue;
            };
            let comp = raw_comp.trim().parse::<f64>().map_err(|_| {
                format!(
                    "Invalid completeness '{}' for genome '{}' at {}:{}",
                    raw_comp.trim(),
                    clean_name,
                    path.display(),
                    line_no
                )
            })?;
            if !comp.is_finite() {
                return Err(format!(
                    "Non-finite completeness '{}' for genome '{}' at {}:{}",
                    raw_comp.trim(),
                    clean_name,
                    path.display(),
                    line_no
                ));
            }
            let cont = raw_cont.trim().parse::<f64>().map_err(|_| {
                format!(
                    "Invalid contamination '{}' for genome '{}' at {}:{}",
                    raw_cont.trim(),
                    clean_name,
                    path.display(),
                    line_no
                )
            })?;
            if !cont.is_finite() {
                return Err(format!(
                    "Non-finite contamination '{}' for genome '{}' at {}:{}",
                    raw_cont.trim(),
                    clean_name,
                    path.display(),
                    line_no
                ));
            }

            if comp > max_comp_seen {
                max_comp_seen = comp;
            }
            if cont > max_cont_seen {
                max_cont_seen = cont;
            }
            file_rows.push((
                clean_name,
                QualityRecord {
                    completeness: comp,
                    contamination: cont,
                },
                line_no,
            ));
        }

        // Normalize fraction-scale [0, 1] tables to percentage [0, 100] per file.
        let is_fraction_scale = !file_rows.is_empty() && max_comp_seen <= 1.0 && max_cont_seen <= 1.0;
        for (clean_name, mut rec, line_no) in file_rows {
            if is_fraction_scale {
                rec.completeness *= 100.0;
                rec.contamination *= 100.0;
            }
            if let Some((prev, prev_path, prev_line)) = map.get(&clean_name) {
                if (prev.completeness - rec.completeness).abs() > 1e-9
                    || (prev.contamination - rec.contamination).abs() > 1e-9
                {
                    return Err(format!(
                        "Conflicting duplicate quality record for genome '{}': {}:{} has (C={:.4}, X={:.4}) while {}:{} has (C={:.4}, X={:.4})",
                        clean_name,
                        prev_path.display(),
                        prev_line,
                        prev.completeness,
                        prev.contamination,
                        path.display(),
                        line_no,
                        rec.completeness,
                        rec.contamination
                    ));
                }
            } else {
                map.insert(clean_name, (rec, path.clone(), line_no));
            }
        }
    }

    Ok(map.into_iter().map(|(k, (v, _, _))| (k, v)).collect())
}

/// Computes Parks2020_reduced quality rank: `C - 5*X - 0.5*log10(n_contigs)`.
#[inline]
pub fn parks2020_score(completeness: f64, contamination: f64, n_contigs: usize) -> f64 {
    completeness - 5.0 * contamination - 0.5 * (n_contigs.max(1) as f64).log10()
}

/// Pairwise containment-ANI and aligned fraction estimates from FracMinHash intersection count.
#[derive(Debug, Clone, Copy)]
pub struct PairwiseAni {
    pub ani_pct: f64,
    pub af_a_pct: f64,
    pub af_b_pct: f64,
}

/// Estimates pairwise ANI and aligned fraction (`af_a_pct`, `af_b_pct`) via windowed
/// FracMinHash matching over non-overlapping `AF_WINDOW_BP` (10 kb) genome windows.
///
/// Aligned fraction for each genome is the bp-weighted fraction of sketched 10 kb windows
/// that share at least one FracMinHash k-mer with the partner genome. ANI is estimated from
/// containment over the aligned windows (`shared / aligned_hashes`).
pub fn estimate_pairwise_ani(
    a: &GenomeSketch,
    b: &GenomeSketch,
    kmer_size: usize,
) -> PairwiseAni {
    if a.hashes.is_empty() || b.hashes.is_empty() || a.window_bp.is_empty() || b.window_bp.is_empty()
    {
        return PairwiseAni {
            ani_pct: 0.0,
            af_a_pct: 0.0,
            af_b_pct: 0.0,
        };
    }

    let mut hit_a = vec![false; a.window_bp.len()];
    let mut hit_b = vec![false; b.window_bp.len()];
    let mut shared: usize = 0;

    let (mut i, mut j) = (0usize, 0usize);
    while i < a.hashes.len() && j < b.hashes.len() {
        match a.hashes[i].cmp(&b.hashes[j]) {
            Ordering::Less => i += 1,
            Ordering::Greater => j += 1,
            Ordering::Equal => {
                shared += 1;
                let a0 = a.hash_win_offsets[i] as usize;
                let a1 = a.hash_win_offsets[i + 1] as usize;
                for &w in &a.hash_wins[a0..a1] {
                    hit_a[w as usize] = true;
                }
                let b0 = b.hash_win_offsets[j] as usize;
                let b1 = b.hash_win_offsets[j + 1] as usize;
                for &w in &b.hash_wins[b0..b1] {
                    hit_b[w as usize] = true;
                }
                i += 1;
                j += 1;
            }
        }
    }

    if shared == 0 {
        return PairwiseAni {
            ani_pct: 0.0,
            af_a_pct: 0.0,
            af_b_pct: 0.0,
        };
    }

    let mut matched_bp_a: u64 = 0;
    let mut sketched_bp_a: u64 = 0;
    let mut aligned_hashes_a: usize = 0;
    for w in 0..a.window_bp.len() {
        let wc = a.window_hash_counts[w] as usize;
        if wc == 0 {
            continue;
        }
        let wbp = a.window_bp[w] as u64;
        sketched_bp_a += wbp;
        if hit_a[w] {
            matched_bp_a += wbp;
            aligned_hashes_a += wc;
        }
    }

    let mut matched_bp_b: u64 = 0;
    let mut sketched_bp_b: u64 = 0;
    let mut aligned_hashes_b: usize = 0;
    for w in 0..b.window_bp.len() {
        let wc = b.window_hash_counts[w] as usize;
        if wc == 0 {
            continue;
        }
        let wbp = b.window_bp[w] as u64;
        sketched_bp_b += wbp;
        if hit_b[w] {
            matched_bp_b += wbp;
            aligned_hashes_b += wc;
        }
    }

    let af_a_pct = if sketched_bp_a > 0 {
        (100.0 * matched_bp_a as f64 / sketched_bp_a as f64).clamp(0.0, 100.0)
    } else {
        0.0
    };
    let af_b_pct = if sketched_bp_b > 0 {
        (100.0 * matched_bp_b as f64 / sketched_bp_b as f64).clamp(0.0, 100.0)
    } else {
        0.0
    };

    let denom_a = aligned_hashes_a.min(a.hashes.len()).max(shared) as f64;
    let denom_b = aligned_hashes_b.min(b.hashes.len()).max(shared) as f64;
    let c_a = (shared as f64 / denom_a).min(1.0);
    let c_b = (shared as f64 / denom_b).min(1.0);
    let c_max = c_a.max(c_b);
    let ani_pct = (100.0 * c_max.powf(1.0 / kmer_size as f64)).clamp(0.0, 100.0);

    PairwiseAni {
        ani_pct,
        af_a_pct,
        af_b_pct,
    }
}

/// Sketches all discovered bin FASTAs in parallel using `std::thread::scope`.
pub fn sketch_genomes_parallel(
    files: &[(String, PathBuf)],
    kmer_size: usize,
    scale: u64,
    threads: usize,
) -> Result<Vec<GenomeSketch>, String> {
    let n_threads = threads.max(1).min(files.len().max(1));
    if n_threads <= 1 || files.len() < 4 {
        let mut out = Vec::with_capacity(files.len());
        for (name, path) in files {
            let f = File::open(path)
                .map_err(|e| format!("Failed to open {}: {}", path.display(), e))?;
            let reader = BufReader::with_capacity(128 * 1024, f);
            out.push(sketch_fasta_reader(
                name.clone(),
                path.clone(),
                reader,
                kmer_size,
                scale,
            )?);
        }
        return Ok(out);
    }

    let chunk_size = (files.len() + n_threads - 1) / n_threads;
    let per_chunk: Vec<Result<Vec<GenomeSketch>, String>> = thread::scope(|s| {
        let mut handles = Vec::with_capacity(n_threads);
        for chunk in files.chunks(chunk_size) {
            handles.push(s.spawn(move || {
                let mut local = Vec::with_capacity(chunk.len());
                for (name, path) in chunk {
                    let f = File::open(path)
                        .map_err(|e| format!("Failed to open {}: {}", path.display(), e))?;
                    let reader = BufReader::with_capacity(128 * 1024, f);
                    local.push(sketch_fasta_reader(
                        name.clone(),
                        path.clone(),
                        reader,
                        kmer_size,
                        scale,
                    )?);
                }
                Ok(local)
            }));
        }
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });

    let mut out = Vec::with_capacity(files.len());
    for res in per_chunk {
        out.extend(res?);
    }
    Ok(out)
}

struct QualifiedGenome {
    sketch: GenomeSketch,
    quality: QualityRecord,
    rank_score: f64,
}

/// Runs FracMinHash dereplication on sketched genomes + quality metrics.
pub fn dereplicate_genomes(
    sketches: Vec<GenomeSketch>,
    quality_map: &HashMap<String, QualityRecord>,
    cfg: &DerepConfig,
) -> DerepOutput {
    let mut stats = DerepStats {
        total_genomes: sketches.len(),
        ..DerepStats::default()
    };

    let mut qualified: Vec<QualifiedGenome> = Vec::new();
    let mut filtered_rows: Vec<ClusterRow> = Vec::new();

    for sk in sketches {
        let Some(&q) = quality_map.get(&sk.name) else {
            stats.no_quality += 1;
            filtered_rows.push(ClusterRow {
                genome: sk.name,
                representative: None,
                ani: None,
                af_genome: None,
                af_representative: None,
                completeness: None,
                contamination: None,
                status: "no_checkm2".to_string(),
                rep_source_path: None,
            });
            continue;
        };

        if sk.total_bp < cfg.min_size_bp {
            stats.too_small += 1;
            filtered_rows.push(ClusterRow {
                genome: sk.name,
                representative: None,
                ani: None,
                af_genome: None,
                af_representative: None,
                completeness: Some(q.completeness),
                contamination: Some(q.contamination),
                status: "too_small".to_string(),
                rep_source_path: None,
            });
            continue;
        }

        if !q.completeness.is_finite()
            || !q.contamination.is_finite()
            || q.completeness < cfg.min_completeness
            || q.contamination > cfg.max_contamination
        {
            stats.failed_quality += 1;
            filtered_rows.push(ClusterRow {
                genome: sk.name,
                representative: None,
                ani: None,
                af_genome: None,
                af_representative: None,
                completeness: Some(q.completeness),
                contamination: Some(q.contamination),
                status: "failed_quality".to_string(),
                rep_source_path: None,
            });
            continue;
        }

        let rank_score = parks2020_score(q.completeness, q.contamination, sk.n_contigs);
        qualified.push(QualifiedGenome {
            sketch: sk,
            quality: q,
            rank_score,
        });
    }

    // Order qualifying genomes descending by Parks2020_reduced quality score.
    qualified.sort_by(|a, b| {
        b.rank_score
            .partial_cmp(&a.rank_score)
            .unwrap_or(Ordering::Equal)
            .then_with(|| b.sketch.n50.cmp(&a.sketch.n50))
            .then_with(|| b.sketch.total_bp.cmp(&a.sketch.total_bp))
            .then_with(|| a.sketch.name.cmp(&b.sketch.name))
    });

    let n = qualified.len();
    let mut rows: Vec<ClusterRow> = Vec::with_capacity(n + filtered_rows.len());

    if n > 0 {
        // Inverted index: sketch_hash -> list of genome indices (0..n).
        let total_hashes: usize = qualified.iter().map(|g| g.sketch.hashes.len()).sum();
        let mut inverted: HashMap<u64, Vec<u32>> = HashMap::with_capacity(total_hashes / 2 + 16);
        for (idx, g) in qualified.iter().enumerate() {
            for &h in &g.sketch.hashes {
                inverted.entry(h).or_default().push(idx as u32);
            }
        }

        // Evaluate windowed ANI and aligned fraction for all candidate pairs `(i, j)` sharing >= 1 hash.
        let mut adj: Vec<Vec<(usize, PairwiseAni)>> = vec![Vec::new(); n];
        let mut seen = vec![false; n];
        let mut touched: Vec<usize> = Vec::new();

        for i in 0..n {
            touched.clear();
            for &h in &qualified[i].sketch.hashes {
                if let Some(posting) = inverted.get(&h) {
                    for &j_u32 in posting {
                        let j = j_u32 as usize;
                        if j <= i {
                            continue;
                        }
                        if !seen[j] {
                            seen[j] = true;
                            touched.push(j);
                        }
                    }
                }
            }
            for &j in &touched {
                seen[j] = false;
                stats.candidate_pairs_evaluated += 1;
                let pair = estimate_pairwise_ani(
                    &qualified[i].sketch,
                    &qualified[j].sketch,
                    cfg.kmer_size,
                );
                if pair.ani_pct >= cfg.ani_threshold
                    && pair.af_a_pct.max(pair.af_b_pct) >= cfg.min_af_pct
                {
                    adj[i].push((j, pair));
                    let rev_pair = PairwiseAni {
                        ani_pct: pair.ani_pct,
                        af_a_pct: pair.af_b_pct,
                        af_b_pct: pair.af_a_pct,
                    };
                    adj[j].push((i, rev_pair));
                }
            }
        }

        // Assign representatives according to selected clustering mode.
        let mut rep_of: Vec<usize> = vec![usize::MAX; n];
        let mut rep_pair: Vec<Option<PairwiseAni>> = vec![None; n];

        match cfg.mode {
            ClusterMode::Greedy => {
                let mut is_rep = vec![false; n];
                for i in 0..n {
                    let mut best_rep: Option<(usize, PairwiseAni)> = None;
                    for &(other, pair) in &adj[i] {
                        if other < i && is_rep[other] {
                            // Prefer highest ANI representative; tie-break by higher-quality rep (lower index).
                            let replace = match best_rep {
                                None => true,
                                Some((cur_r, cur_pair)) => {
                                    pair.ani_pct > cur_pair.ani_pct + 1e-6
                                        || ((pair.ani_pct - cur_pair.ani_pct).abs() <= 1e-6
                                            && other < cur_r)
                                }
                            };
                            if replace {
                                best_rep = Some((other, pair));
                            }
                        }
                    }
                    if let Some((r, pair)) = best_rep {
                        rep_of[i] = r;
                        rep_pair[i] = Some(pair);
                    } else {
                        is_rep[i] = true;
                        rep_of[i] = i;
                    }
                }
            }
            ClusterMode::SingleLinkage => {
                let mut parent: Vec<usize> = (0..n).collect();
                for i in 0..n {
                    for &(j, _) in &adj[i] {
                        if j > i {
                            uf_union(&mut parent, i, j);
                        }
                    }
                }
                // Because `qualified` is sorted descending by quality, the minimum index in each
                // connected component is the highest-quality representative.
                let mut comp_min: HashMap<usize, usize> = HashMap::new();
                for i in 0..n {
                    let root = uf_find(&mut parent, i);
                    comp_min
                        .entry(root)
                        .and_modify(|m| {
                            if i < *m {
                                *m = i;
                            }
                        })
                        .or_insert(i);
                }
                for i in 0..n {
                    let root = uf_find(&mut parent, i);
                    let r = comp_min[&root];
                    rep_of[i] = r;
                    if r != i {
                        let p = estimate_pairwise_ani(
                            &qualified[i].sketch,
                            &qualified[r].sketch,
                            cfg.kmer_size,
                        );
                        if p.ani_pct > 0.0 {
                            rep_pair[i] = Some(p);
                        }
                    }
                }
            }
        }

        for i in 0..n {
            let r = rep_of[i];
            let g = &qualified[i];
            if r == i {
                stats.representatives += 1;
                rows.push(ClusterRow {
                    genome: g.sketch.name.clone(),
                    representative: Some(g.sketch.name.clone()),
                    ani: Some(100.0),
                    af_genome: Some(100.0),
                    af_representative: Some(100.0),
                    completeness: Some(g.quality.completeness),
                    contamination: Some(g.quality.contamination),
                    status: "representative".to_string(),
                    rep_source_path: Some(g.sketch.path.clone()),
                });
            } else {
                stats.members += 1;
                let (ani, af_g, af_r) = match rep_pair[i] {
                    Some(p) => (Some(p.ani_pct), Some(p.af_a_pct), Some(p.af_b_pct)),
                    None => (None, None, None),
                };
                rows.push(ClusterRow {
                    genome: g.sketch.name.clone(),
                    representative: Some(qualified[r].sketch.name.clone()),
                    ani,
                    af_genome: af_g,
                    af_representative: af_r,
                    completeness: Some(g.quality.completeness),
                    contamination: Some(g.quality.contamination),
                    status: "member".to_string(),
                    rep_source_path: None,
                });
            }
        }
    }

    rows.extend(filtered_rows);
    rows.sort_by(|a, b| a.genome.cmp(&b.genome));

    DerepOutput { rows, stats }
}

fn uf_find(parent: &mut [usize], mut x: usize) -> usize {
    while parent[x] != x {
        parent[x] = parent[parent[x]];
        x = parent[x];
    }
    x
}

fn uf_union(parent: &mut [usize], a: usize, b: usize) {
    let ra = uf_find(parent, a);
    let rb = uf_find(parent, b);
    if ra != rb {
        if ra < rb {
            parent[rb] = ra;
        } else {
            parent[ra] = rb;
        }
    }
}

/// Returns true when both paths exist and refer to the same underlying file or directory
/// (including across symlink aliases and hard links).
pub fn paths_refer_to_same_entry(a: &Path, b: &Path) -> bool {
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        if let (Ok(ma), Ok(mb)) = (fs::metadata(a), fs::metadata(b)) {
            return ma.dev() == mb.dev() && ma.ino() == mb.ino();
        }
    }
    if let (Ok(ca), Ok(cb)) = (fs::canonicalize(a), fs::canonicalize(b)) {
        return ca == cb;
    }
    false
}

/// Validates that no output path (`out_tsv` or `<reps_dir>/<genome>.fa`) aliases any input
/// representative file before opening or creating any output file.
pub fn validate_derep_output_paths(
    out_tsv: &Path,
    reps_dir: Option<&Path>,
    output: &DerepOutput,
) -> Result<(), String> {
    for row in &output.rows {
        if let Some(src) = &row.rep_source_path {
            if paths_refer_to_same_entry(src, out_tsv) {
                return Err(format!(
                    "Output TSV '{}' collides with input representative '{}'; refusing to overwrite input",
                    out_tsv.display(),
                    src.display()
                ));
            }
            if let Some(rdir) = reps_dir {
                let dst = rdir.join(format!("{}.fa", row.genome));
                if paths_refer_to_same_entry(src, &dst) {
                    return Err(format!(
                        "Representative destination '{}' refers to the same file as input '{}' (same path, symlink alias, or hard link); refusing to overwrite input",
                        dst.display(),
                        src.display()
                    ));
                }
            }
        }
    }
    Ok(())
}

/// Writes `derep_clusters.tsv` in `danaSeq` 8-column schema and optionally copies representative FASTAs.
pub fn write_derep_outputs(
    out_tsv: &Path,
    reps_dir: Option<&Path>,
    output: &DerepOutput,
) -> Result<(), String> {
    validate_derep_output_paths(out_tsv, reps_dir, output)?;

    if let Some(parent) = out_tsv.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent)
                .map_err(|e| format!("Failed to create dir {}: {}", parent.display(), e))?;
        }
    }
    let file = File::create(out_tsv)
        .map_err(|e| format!("Failed to create {}: {}", out_tsv.display(), e))?;
    let mut w = BufWriter::new(file);
    writeln!(
        w,
        "genome\trepresentative\tani\taf_genome\taf_representative\tcompleteness\tcontamination\tstatus"
    )
    .map_err(|e| format!("Write error: {}", e))?;

    let fmt_opt = |v: Option<f64>| -> String {
        match v {
            Some(x) => format!("{:.2}", x),
            None => "NA".to_string(),
        }
    };

    for row in &output.rows {
        let rep = row.representative.as_deref().unwrap_or("NA");
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            row.genome,
            rep,
            fmt_opt(row.ani),
            fmt_opt(row.af_genome),
            fmt_opt(row.af_representative),
            fmt_opt(row.completeness),
            fmt_opt(row.contamination),
            row.status
        )
        .map_err(|e| format!("Write error: {}", e))?;
    }
    w.flush().map_err(|e| format!("Flush error: {}", e))?;

    if let Some(rdir) = reps_dir {
        fs::create_dir_all(rdir)
            .map_err(|e| format!("Failed to create reps dir {}: {}", rdir.display(), e))?;
        for row in &output.rows {
            if let Some(src) = &row.rep_source_path {
                let dst = rdir.join(format!("{}.fa", row.genome));
                fs::copy(src, &dst).map_err(|e| {
                    format!(
                        "Failed to copy representative {} to {}: {}",
                        src.display(),
                        dst.display(),
                        e
                    )
                })?;
            }
        }
    }

    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    fn synthetic_dna(seed: u64, len: usize) -> Vec<u8> {
        const BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];
        let mut s = seed;
        let mut out = Vec::with_capacity(len);
        for _ in 0..len {
            s = splitmix64(s);
            out.push(BASES[(s & 3) as usize]);
        }
        out
    }

    fn mutate_dna(seq: &[u8], rate: f64, seed: u64) -> Vec<u8> {
        const BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];
        let mut s = seed;
        let mut out = seq.to_vec();
        let thresh = (rate * (u64::MAX as f64)) as u64;
        for b in &mut out {
            s = splitmix64(s);
            if s < thresh {
                let cur = encode_base(*b).unwrap() as usize;
                *b = BASES[(cur + 1 + ((s >> 8) as usize % 3)) % 4];
            }
        }
        out
    }

    fn to_fasta(header: &str, seq: &[u8]) -> Vec<u8> {
        let mut out = Vec::with_capacity(header.len() + seq.len() + 4);
        out.push(b'>');
        out.extend_from_slice(header.as_bytes());
        out.push(b'\n');
        out.extend_from_slice(seq);
        out.push(b'\n');
        out
    }

    #[test]
    fn test_fracminhash_ani_accuracy_and_clustering() {
        // Generate two 300 kb species; species 1 has a 97.5% ANI strain and a 60% partial copy.
        let sp1_seq = synthetic_dna(11, 300_000);
        let sp1_strain = mutate_dna(&sp1_seq, 0.025, 22);
        let sp1_partial = &sp1_seq[..180_000];
        let sp2_seq = synthetic_dna(99, 300_000);

        let sk1 = sketch_fasta_reader(
            "sp1_hq".to_string(),
            PathBuf::from("sp1_hq.fa"),
            Cursor::new(to_fasta("c1", &sp1_seq)),
            31,
            200,
        )
        .unwrap();
        let sk1_strain = sketch_fasta_reader(
            "sp1_strain".to_string(),
            PathBuf::from("sp1_strain.fa"),
            Cursor::new(to_fasta("c1", &sp1_strain)),
            31,
            200,
        )
        .unwrap();
        let sk1_part = sketch_fasta_reader(
            "sp1_partial".to_string(),
            PathBuf::from("sp1_partial.fa"),
            Cursor::new(to_fasta("c1", sp1_partial)),
            31,
            200,
        )
        .unwrap();
        let sk2 = sketch_fasta_reader(
            "sp2_hq".to_string(),
            PathBuf::from("sp2_hq.fa"),
            Cursor::new(to_fasta("c1", &sp2_seq)),
            31,
            200,
        )
        .unwrap();

        // Check ANI estimate on the 97.5% ANI pair.
        let p = estimate_pairwise_ani(&sk1, &sk1_strain, 31);
        assert!(
            (p.ani_pct - 97.5).abs() < 0.8,
            "expected ~97.5% ANI, got {:.2}%",
            p.ani_pct
        );
        assert!(p.af_a_pct > 95.0 && p.af_b_pct > 95.0);

        let mut qmap = HashMap::new();
        qmap.insert(
            "sp1_hq".to_string(),
            QualityRecord {
                completeness: 96.0,
                contamination: 1.0,
            },
        );
        qmap.insert(
            "sp1_strain".to_string(),
            QualityRecord {
                completeness: 92.0,
                contamination: 2.0,
            },
        );
        qmap.insert(
            "sp1_partial".to_string(),
            QualityRecord {
                completeness: 60.0,
                contamination: 0.5,
            },
        );
        qmap.insert(
            "sp2_hq".to_string(),
            QualityRecord {
                completeness: 94.0,
                contamination: 0.5,
            },
        );

        let cfg = DerepConfig {
            ani_threshold: 95.0,
            min_af_pct: 15.0,
            min_completeness: 50.0,
            max_contamination: 10.0,
            min_size_bp: 100_000,
            kmer_size: 31,
            mode: ClusterMode::Greedy,
        };

        let out = dereplicate_genomes(
            vec![sk1.clone(), sk1_strain.clone(), sk1_part.clone(), sk2.clone()],
            &qmap,
            &cfg,
        );
        assert_eq!(out.stats.representatives, 2);
        assert_eq!(out.stats.members, 2);
        let by_name: HashMap<_, _> = out.rows.iter().map(|r| (r.genome.as_str(), r)).collect();
        assert_eq!(by_name["sp1_hq"].status, "representative");
        assert_eq!(by_name["sp1_strain"].representative.as_deref(), Some("sp1_hq"));
        assert_eq!(by_name["sp1_partial"].representative.as_deref(), Some("sp1_hq"));
        assert_eq!(by_name["sp2_hq"].status, "representative");

        // Verify single-linkage mode produces the same 2 species representatives.
        let cfg_sl = DerepConfig {
            mode: ClusterMode::SingleLinkage,
            ..cfg
        };
        let out_sl = dereplicate_genomes(vec![sk1, sk1_strain, sk1_part, sk2], &qmap, &cfg_sl);
        assert_eq!(out_sl.stats.representatives, 2);
        assert_eq!(out_sl.stats.members, 2);
    }

    #[test]
    fn test_parks2020_ranking_prefers_cleaner_fewer_contigs() {
        let a = parks2020_score(95.0, 1.0, 10);
        let b = parks2020_score(95.0, 1.0, 1000);
        let c = parks2020_score(96.0, 3.0, 10);
        assert!(a > b);
        assert!(a > c);
    }

    #[test]
    fn test_partial_25pct_overlap_reports_real_af_and_blocked_by_min_af() {
        // Two 1 Mb genomes sharing only a 250 kb block (25% true AF, 100% ANI on shared block).
        let shared_250k = synthetic_dna(1001, 250_000);
        let uniq_a_750k = synthetic_dna(2002, 750_000);
        let uniq_b_750k = synthetic_dna(3003, 750_000);

        let mut seq_a = Vec::with_capacity(1_000_000);
        seq_a.extend_from_slice(&shared_250k);
        seq_a.extend_from_slice(&uniq_a_750k);

        let mut seq_b = Vec::with_capacity(1_000_000);
        seq_b.extend_from_slice(&shared_250k);
        seq_b.extend_from_slice(&uniq_b_750k);

        let sk_a = sketch_fasta_reader(
            "gen_a".to_string(),
            PathBuf::from("gen_a.fa"),
            Cursor::new(to_fasta("c1", &seq_a)),
            31,
            1000,
        )
        .unwrap();
        let sk_b = sketch_fasta_reader(
            "gen_b".to_string(),
            PathBuf::from("gen_b.fa"),
            Cursor::new(to_fasta("c1", &seq_b)),
            31,
            1000,
        )
        .unwrap();

        let pair = estimate_pairwise_ani(&sk_a, &sk_b, 31);
        assert!(
            (pair.af_a_pct - 25.0).abs() < 3.0 && (pair.af_b_pct - 25.0).abs() < 3.0,
            "expected ~25% AF for both genomes, got af_a={:.2}%, af_b={:.2}%",
            pair.af_a_pct,
            pair.af_b_pct
        );

        let mut qmap = HashMap::new();
        qmap.insert(
            "gen_a".to_string(),
            QualityRecord {
                completeness: 95.0,
                contamination: 1.0,
            },
        );
        qmap.insert(
            "gen_b".to_string(),
            QualityRecord {
                completeness: 90.0,
                contamination: 1.0,
            },
        );

        // At --min-af 50, the 25%-overlap pair must NOT cluster in either Greedy or SingleLinkage mode.
        let cfg_50 = DerepConfig {
            ani_threshold: 95.0,
            min_af_pct: 50.0,
            min_completeness: 50.0,
            max_contamination: 10.0,
            min_size_bp: 100_000,
            kmer_size: 31,
            mode: ClusterMode::Greedy,
        };
        let out_greedy = dereplicate_genomes(vec![sk_a.clone(), sk_b.clone()], &qmap, &cfg_50);
        assert_eq!(out_greedy.stats.representatives, 2);
        assert_eq!(out_greedy.stats.members, 0);

        let cfg_50_sl = DerepConfig {
            mode: ClusterMode::SingleLinkage,
            ..cfg_50.clone()
        };
        let out_sl = dereplicate_genomes(vec![sk_a.clone(), sk_b.clone()], &qmap, &cfg_50_sl);
        assert_eq!(out_sl.stats.representatives, 2);
        assert_eq!(out_sl.stats.members, 0);

        // At --min-af 15, they cluster and report genuine ~25% AF values in output rows.
        let cfg_15 = DerepConfig {
            min_af_pct: 15.0,
            ..cfg_50
        };
        let out_15 = dereplicate_genomes(vec![sk_a, sk_b], &qmap, &cfg_15);
        assert_eq!(out_15.stats.representatives, 1);
        assert_eq!(out_15.stats.members, 1);
        let member = out_15.rows.iter().find(|r| r.genome == "gen_b").unwrap();
        let af_g = member.af_genome.unwrap();
        let af_r = member.af_representative.unwrap();
        assert!(
            (af_g - 25.0).abs() < 3.0 && (af_r - 25.0).abs() < 3.0,
            "expected reported AF ~25%, got af_genome={:.2}%, af_rep={:.2}%",
            af_g,
            af_r
        );
    }

    fn unique_tmp_dir(tag: &str) -> PathBuf {
        let dir = std::env::temp_dir().join(format!(
            "magscot_derep_{}_{}_{}",
            tag,
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        fs::create_dir_all(&dir).unwrap();
        dir
    }

    #[test]
    fn test_derep_rejects_path_collisions_preserving_inputs_and_sentinel() {
        let root = unique_tmp_dir("collision");
        let dir_a = root.join("a");
        let dir_hard = root.join("hard");
        let dir_sym = root.join("sym_a");
        fs::create_dir_all(&dir_a).unwrap();
        fs::create_dir_all(&dir_hard).unwrap();

        let src = dir_a.join("x.fa");
        let orig_bytes = b">c1\nACGTACGT\n";
        fs::write(&src, orig_bytes).unwrap();
        fs::hard_link(&src, dir_hard.join("x.fa")).unwrap();
        #[cfg(unix)]
        std::os::unix::fs::symlink(&dir_a, &dir_sym).unwrap();

        let out_tsv = root.join("clusters.tsv");
        fs::write(&out_tsv, "SENTINEL\n").unwrap();

        let sk = sketch_fasta_reader(
            "x".to_string(),
            src.clone(),
            Cursor::new(orig_bytes.to_vec()),
            31,
            1000,
        )
        .unwrap();
        let mut qmap = HashMap::new();
        qmap.insert(
            "x".to_string(),
            QualityRecord {
                completeness: 95.0,
                contamination: 1.0,
            },
        );
        let cfg = DerepConfig {
            ani_threshold: 95.0,
            min_af_pct: 15.0,
            min_completeness: 50.0,
            max_contamination: 10.0,
            min_size_bp: 1,
            kmer_size: 31,
            mode: ClusterMode::Greedy,
        };
        let derep_out = dereplicate_genomes(vec![sk], &qmap, &cfg);

        // 1. Same directory collision.
        let err = write_derep_outputs(&out_tsv, Some(&dir_a), &derep_out)
            .expect_err("same-dir collision must fail");
        assert!(err.contains("same file"), "unexpected error: {}", err);
        assert_eq!(fs::read(&src).unwrap(), orig_bytes);
        assert_eq!(fs::read_to_string(&out_tsv).unwrap(), "SENTINEL\n");

        // 2. Symlinked directory alias collision.
        #[cfg(unix)]
        {
            let err = write_derep_outputs(&out_tsv, Some(&dir_sym), &derep_out)
                .expect_err("symlinked dir alias must fail");
            assert!(err.contains("same file"), "unexpected error: {}", err);
            assert_eq!(fs::read(&src).unwrap(), orig_bytes);
            assert_eq!(fs::read_to_string(&out_tsv).unwrap(), "SENTINEL\n");
        }

        // 3. Hard-link collision in a distinct directory.
        let err = write_derep_outputs(&out_tsv, Some(&dir_hard), &derep_out)
            .expect_err("hard-link collision must fail");
        assert!(err.contains("same file"), "unexpected error: {}", err);
        assert_eq!(fs::read(&src).unwrap(), orig_bytes);
        assert_eq!(fs::read_to_string(&out_tsv).unwrap(), "SENTINEL\n");

        let _ = fs::remove_dir_all(&root);
    }

    #[test]
    fn test_derep_duplicate_stems_conflicting_quality_and_order_invariance() {
        let root = unique_tmp_dir("order");
        let dir_a = root.join("a");
        let dir_b = root.join("b");
        fs::create_dir_all(&dir_a).unwrap();
        fs::create_dir_all(&dir_b).unwrap();

        // Duplicate basenames across dirs must fail in both orders.
        fs::write(dir_a.join("x.fa"), b">c1\nACGTACGT\n").unwrap();
        fs::write(dir_b.join("x.fa"), b">c2\nTGCATGCA\n").unwrap();
        assert!(discover_bin_fastas(&[dir_a.clone(), dir_b.clone()]).is_err());
        assert!(discover_bin_fastas(&[dir_b.clone(), dir_a.clone()]).is_err());

        // Conflicting quality tables for the same genome must fail in both orders.
        let q1 = root.join("q1.tsv");
        let q2 = root.join("q2.tsv");
        fs::write(&q1, "Name\tCompleteness\tContamination\nx\t1\t8\n").unwrap();
        fs::write(&q2, "Name\tCompleteness\tContamination\nx\t99\t0\n").unwrap();
        assert!(load_quality_tsvs(&[q1.clone(), q2.clone()]).is_err());
        assert!(load_quality_tsvs(&[q2.clone(), q1.clone()]).is_err());

        // Non-conflicting multi-dir and multi-quality inputs must produce identical results
        // regardless of argument order.
        let dir_c = root.join("c");
        let dir_d = root.join("d");
        fs::create_dir_all(&dir_c).unwrap();
        fs::create_dir_all(&dir_d).unwrap();
        let seq1 = synthetic_dna(555, 250_000);
        let seq2 = synthetic_dna(777, 250_000);
        fs::write(dir_c.join("g1.fa"), to_fasta("c1", &seq1)).unwrap();
        fs::write(dir_d.join("g2.fa"), to_fasta("c1", &seq2)).unwrap();
        let qc = root.join("qc.tsv");
        let qd = root.join("qd.tsv");
        fs::write(&qc, "Name\tCompleteness\tContamination\ng1\t95.0\t1.0\n").unwrap();
        fs::write(&qd, "Name\tCompleteness\tContamination\ng2\t88.0\t2.0\n").unwrap();

        let files_fwd = discover_bin_fastas(&[dir_c.clone(), dir_d.clone()]).unwrap();
        let files_rev = discover_bin_fastas(&[dir_d, dir_c]).unwrap();
        assert_eq!(files_fwd, files_rev);

        let qmap_fwd = load_quality_tsvs(&[qc.clone(), qd.clone()]).unwrap();
        let qmap_rev = load_quality_tsvs(&[qd, qc]).unwrap();
        assert_eq!(qmap_fwd.len(), qmap_rev.len());
        for (k, v) in &qmap_fwd {
            let rv = &qmap_rev[k];
            assert!((v.completeness - rv.completeness).abs() < 1e-12);
            assert!((v.contamination - rv.contamination).abs() < 1e-12);
        }

        let _ = fs::remove_dir_all(&root);
    }

    #[test]
    fn test_load_quality_tsvs_rejects_nonfinite_fields() {
        let root = unique_tmp_dir("nonfinite");
        let cases = [
            ("nan_comp", "Name\tCompleteness\tContamination\nx\tNaN\t1.0\n"),
            ("nan_cont", "Name\tCompleteness\tContamination\nx\t95.0\tNaN\n"),
            ("inf_comp", "Name\tCompleteness\tContamination\nx\tinf\t1.0\n"),
            ("inf_cont", "Name\tCompleteness\tContamination\nx\t95.0\t-inf\n"),
        ];
        for (name, body) in cases {
            let p = root.join(format!("{}.tsv", name));
            fs::write(&p, body).unwrap();
            let err = load_quality_tsvs(&[p])
                .expect_err(&format!("case {} must fail on non-finite quality value", name));
            assert!(
                err.contains("Non-finite") && err.contains(":2"),
                "case {} expected file+line context, got: {}",
                name,
                err
            );
        }
        let _ = fs::remove_dir_all(&root);
    }
}
