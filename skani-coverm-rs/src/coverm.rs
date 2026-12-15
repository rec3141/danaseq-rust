use std::collections::{BTreeMap, HashMap};
use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Arc;
use std::thread;

use crate::fasta::read_fasta_contig_headers;
use crate::zlib::{open_bam_stream, open_maybe_gz};

/// Supported CoverM quantification methods.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CovermMethod {
    RelativeAbundance,
    TrimmedMean,
    Mean,
    CoveredFraction,
    CoveredBases,
    Variance,
    Length,
    Count,
    ReadsPerBase,
    Rpkm,
    Tpm,
}

impl CovermMethod {
    pub fn from_str(s: &str) -> Option<Self> {
        match s.trim().to_ascii_lowercase().as_str() {
            "relative_abundance" => Some(Self::RelativeAbundance),
            "trimmed_mean" => Some(Self::TrimmedMean),
            "mean" => Some(Self::Mean),
            "covered_fraction" => Some(Self::CoveredFraction),
            "covered_bases" => Some(Self::CoveredBases),
            "variance" => Some(Self::Variance),
            "length" => Some(Self::Length),
            "count" | "counts" => Some(Self::Count),
            "reads_per_base" => Some(Self::ReadsPerBase),
            "rpkm" => Some(Self::Rpkm),
            "tpm" => Some(Self::Tpm),
            _ => None,
        }
    }

    pub fn header_label(self) -> &'static str {
        match self {
            Self::RelativeAbundance => "Relative Abundance (%)",
            Self::TrimmedMean => "Trimmed Mean",
            Self::Mean => "Mean",
            Self::CoveredFraction => "Covered Fraction",
            Self::CoveredBases => "Covered Bases",
            Self::Variance => "Variance",
            Self::Length => "Length",
            Self::Count => "Read Count",
            Self::ReadsPerBase => "Reads per base",
            Self::Rpkm => "RPKM",
            Self::Tpm => "TPM",
        }
    }
}

/// Minimum read percent identity policy (`--min-read-percent-identity`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum MinIdentityPolicy {
    /// Fixed threshold in percent (`0.0..=100.0`).
    Fixed(f64),
    /// Automatically probes initial aligned reads to pick 95% (short/HiFi) or 80% (ONT).
    Auto,
}

/// Configuration for `coverm-genome` and `coverm-contig`.
#[derive(Clone, Debug)]
pub struct CovermConfig {
    pub methods: Vec<CovermMethod>,
    pub min_read_percent_identity: MinIdentityPolicy,
    pub min_read_aligned_percent: f64,
    pub min_read_aligned_length: usize,
    /// Minimum fraction (`0.0..=1.0`) of genome/contig bases covered to report non-zero abundance.
    pub min_covered_fraction: f64,
    /// Lower percentile (`0.0..100.0`) dropped by `trimmed_mean`.
    pub trim_min: f64,
    /// Upper percentile (`0.0..100.0`) retained by `trimmed_mean`.
    pub trim_max: f64,
    /// Bases excluded from each contig end for `mean`/`trimmed_mean`/`variance` (default 75, matching CoverM).
    pub contig_end_exclusion: usize,
    pub exclude_supplementary: bool,
    pub include_secondary: bool,
    pub proper_pairs_only: bool,
    pub min_mapq: u8,
    pub threads: usize,
}

impl Default for CovermConfig {
    fn default() -> Self {
        Self {
            methods: vec![CovermMethod::RelativeAbundance],
            min_read_percent_identity: MinIdentityPolicy::Fixed(0.0),
            min_read_aligned_percent: 0.0,
            min_read_aligned_length: 0,
            min_covered_fraction: 0.10,
            trim_min: 5.0,
            trim_max: 95.0,
            contig_end_exclusion: 75,
            exclude_supplementary: false,
            include_secondary: false,
            proper_pairs_only: false,
            min_mapq: 0,
            threads: 1,
        }
    }
}

/// Definition of a MAG / genome bin: its name and member contigs `(contig_name, optional_fasta_len)`.
#[derive(Clone, Debug)]
pub struct GenomeBin {
    pub name: String,
    pub contigs: Vec<(String, usize)>,
}

/// Exact base-depth histogram supporting O(max_depth) exact mean, variance, and trimmed_mean.
#[derive(Clone, Debug, Default)]
struct DepthHistogram {
    low: Vec<u64>,
    high: BTreeMap<u32, u64>,
    total_eff_bases: u64,
    covered_bases: u64,
    full_depth_sum: u64,
}

const LOW_HIST_CAP: usize = 4096;

impl DepthHistogram {
    #[inline]
    fn add_depth(&mut self, depth: u32, count: u64) {
        if count == 0 {
            return;
        }
        self.total_eff_bases += count;
        let d = depth as usize;
        if d < LOW_HIST_CAP {
            if d >= self.low.len() {
                self.low.resize(d + 1, 0);
            }
            self.low[d] += count;
        } else {
            *self.high.entry(depth).or_insert(0) += count;
        }
    }

    /// Accumulates per-base depth from a contig difference array (`len` bases).
    fn add_contig_diff(&mut self, diff: &[i32], contig_len: usize, end_excl: usize) {
        if contig_len == 0 {
            return;
        }
        let eff_lo = if 2 * end_excl < contig_len { end_excl } else { 0 };
        let eff_hi = if 2 * end_excl < contig_len {
            contig_len - end_excl
        } else {
            contig_len
        };

        let mut cov = 0i32;
        for pos in 0..contig_len {
            cov += diff[pos];
            let d = cov.max(0) as u32;
            if d > 0 {
                self.covered_bases += 1;
                self.full_depth_sum += d as u64;
            }
            if pos >= eff_lo && pos < eff_hi {
                self.add_depth(d, 1);
            }
        }
    }

    /// Adds an uncovered contig (depth 0 everywhere) to the histogram.
    fn add_zero_contig(&mut self, contig_len: usize, end_excl: usize) {
        if contig_len == 0 {
            return;
        }
        let eff_len = if 2 * end_excl < contig_len {
            contig_len - 2 * end_excl
        } else {
            contig_len
        };
        self.add_depth(0, eff_len as u64);
    }

    /// Computes exact `(mean, trimmed_mean, variance)` from the depth histogram.
    fn summary(&self, trim_min: f64, trim_max: f64) -> (f64, f64, f64) {
        let n = self.total_eff_bases;
        if n == 0 {
            return (0.0, 0.0, 0.0);
        }

        let mut sum = 0.0f64;
        for (d, &cnt) in self.low.iter().enumerate() {
            if cnt > 0 {
                sum += (d as f64) * (cnt as f64);
            }
        }
        for (&d, &cnt) in &self.high {
            sum += (d as f64) * (cnt as f64);
        }
        let mean = sum / (n as f64);

        let mut sum_sq = 0.0f64;
        for (d, &cnt) in self.low.iter().enumerate() {
            if cnt > 0 {
                let diff = (d as f64) - mean;
                sum_sq += diff * diff * (cnt as f64);
            }
        }
        for (&d, &cnt) in &self.high {
            let diff = (d as f64) - mean;
            sum_sq += diff * diff * (cnt as f64);
        }
        let variance = if n > 1 {
            sum_sq / ((n - 1) as f64)
        } else {
            0.0
        };

        let lo_idx = ((n as f64) * (trim_min.clamp(0.0, 100.0) / 100.0)).floor() as u64;
        let hi_idx = ((n as f64) * (trim_max.clamp(0.0, 100.0) / 100.0)).floor() as u64;
        let hi_clamped = hi_idx.min(n);

        let trimmed_mean = if hi_clamped <= lo_idx {
            mean
        } else {
            let mut pos = 0u64;
            let mut trim_sum = 0.0f64;
            for (d, &cnt) in self.low.iter().enumerate() {
                if cnt == 0 {
                    continue;
                }
                let next = pos + cnt;
                let ov_lo = pos.max(lo_idx);
                let ov_hi = next.min(hi_clamped);
                if ov_hi > ov_lo {
                    trim_sum += (d as f64) * ((ov_hi - ov_lo) as f64);
                }
                pos = next;
                if pos >= hi_clamped {
                    break;
                }
            }
            if pos < hi_clamped {
                for (&d, &cnt) in &self.high {
                    let next = pos + cnt;
                    let ov_lo = pos.max(lo_idx);
                    let ov_hi = next.min(hi_clamped);
                    if ov_hi > ov_lo {
                        trim_sum += (d as f64) * ((ov_hi - ov_lo) as f64);
                    }
                    pos = next;
                    if pos >= hi_clamped {
                        break;
                    }
                }
            }
            trim_sum / ((hi_clamped - lo_idx) as f64)
        };

        (mean, trimmed_mean, variance)
    }
}

/// Per-entity (genome or contig) computed abundance metrics for one BAM/SAM sample.
#[derive(Clone, Debug, Default)]
pub struct EntityMetrics {
    pub relative_abundance: f64,
    pub trimmed_mean: f64,
    pub mean: f64,
    pub covered_fraction: f64,
    pub covered_bases: u64,
    pub variance: f64,
    pub length: u64,
    pub count: u64,
    pub reads_per_base: f64,
    pub rpkm: f64,
    pub tpm: f64,
}

impl EntityMetrics {
    pub fn format_method(&self, m: CovermMethod) -> String {
        match m {
            CovermMethod::RelativeAbundance => format!("{:.6}", self.relative_abundance),
            CovermMethod::TrimmedMean => format!("{:.6}", self.trimmed_mean),
            CovermMethod::Mean => format!("{:.6}", self.mean),
            CovermMethod::CoveredFraction => format!("{:.6}", self.covered_fraction),
            CovermMethod::CoveredBases => format!("{}", self.covered_bases),
            CovermMethod::Variance => format!("{:.6}", self.variance),
            CovermMethod::Length => format!("{}", self.length),
            CovermMethod::Count => format!("{}", self.count),
            CovermMethod::ReadsPerBase => format!("{:.6}", self.reads_per_base),
            CovermMethod::Rpkm => format!("{:.6}", self.rpkm),
            CovermMethod::Tpm => format!("{:.6}", self.tpm),
        }
    }
}

/// Complete profiling output for one BAM/SAM file.
#[derive(Clone, Debug)]
pub struct SampleProfile {
    pub sample_name: String,
    pub resolved_min_id_pct: f64,
    pub total_primary_reads: u64,
    pub mapped_passing_reads: u64,
    pub unmapped_pct: f64,
    pub entities: Vec<EntityMetrics>,
}

/// Parsed BAM header metadata.
struct BamHeader {
    contigs: Vec<(String, usize)>,
    coordinate_sorted: bool,
}

fn read_u32_le<R: Read>(r: &mut R) -> io::Result<u32> {
    let mut b = [0u8; 4];
    r.read_exact(&mut b)?;
    Ok(u32::from_le_bytes(b))
}

fn read_u32_le_or_eof<R: Read>(r: &mut R) -> io::Result<Option<u32>> {
    let mut b = [0u8; 4];
    let mut filled = 0usize;
    while filled < 4 {
        let n = r.read(&mut b[filled..])?;
        if n == 0 {
            if filled == 0 {
                return Ok(None);
            }
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "truncated BAM record length",
            ));
        }
        filled += n;
    }
    Ok(Some(u32::from_le_bytes(b)))
}

fn read_bam_header<R: Read>(r: &mut R) -> io::Result<BamHeader> {
    let mut magic = [0u8; 4];
    r.read_exact(&mut magic)?;
    if &magic != b"BAM\x01" {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid BAM magic header",
        ));
    }

    let l_text = read_u32_le(r)? as usize;
    let mut text = vec![0u8; l_text];
    if l_text > 0 {
        r.read_exact(&mut text)?;
    }

    let header_str = String::from_utf8_lossy(&text);
    let mut coordinate_sorted = false;
    for line in header_str.lines() {
        if line.starts_with("@HD\t") {
            if line.split('\t').any(|tok| tok == "SO:coordinate") {
                coordinate_sorted = true;
            }
            break;
        }
    }

    let n_ref = read_u32_le(r)? as usize;
    let mut contigs = Vec::with_capacity(n_ref);
    let mut name_buf = Vec::with_capacity(128);
    for _ in 0..n_ref {
        let l_name = read_u32_le(r)? as usize;
        name_buf.resize(l_name, 0);
        r.read_exact(&mut name_buf)?;
        let clean_len = name_buf
            .iter()
            .position(|&b| b == 0)
            .unwrap_or(name_buf.len());
        let name = String::from_utf8_lossy(&name_buf[..clean_len]).into_owned();
        let l_ref = read_u32_le(r)? as usize;
        contigs.push((name, l_ref));
    }

    Ok(BamHeader {
        contigs,
        coordinate_sorted,
    })
}

struct AuxExtract<'a> {
    nm: Option<u32>,
    de: Option<f32>,
    cg_bytes: Option<&'a [u8]>,
}

#[inline]
fn scan_aux_tags<'a>(aux: &'a [u8], need_cg: bool) -> AuxExtract<'a> {
    let mut nm: Option<u32> = None;
    let mut de: Option<f32> = None;
    let mut cg_bytes: Option<&'a [u8]> = None;

    let mut p = 0usize;
    let len = aux.len();
    while p + 3 <= len {
        let t0 = aux[p];
        let t1 = aux[p + 1];
        let val_type = aux[p + 2];
        p += 3;

        let is_nm = t0 == b'N' && t1 == b'M';
        let is_de = t0 == b'd' && t1 == b'e';
        let is_cg = need_cg && t0 == b'C' && t1 == b'G';

        match val_type {
            b'A' => p += 1,
            b'c' => {
                if p + 1 > len {
                    break;
                }
                if is_nm {
                    nm = Some((aux[p] as i8).max(0) as u32);
                }
                p += 1;
            }
            b'C' => {
                if p + 1 > len {
                    break;
                }
                if is_nm {
                    nm = Some(aux[p] as u32);
                }
                p += 1;
            }
            b's' => {
                if p + 2 > len {
                    break;
                }
                if is_nm {
                    nm = Some(i16::from_le_bytes([aux[p], aux[p + 1]]).max(0) as u32);
                }
                p += 2;
            }
            b'S' => {
                if p + 2 > len {
                    break;
                }
                if is_nm {
                    nm = Some(u16::from_le_bytes([aux[p], aux[p + 1]]) as u32);
                }
                p += 2;
            }
            b'i' => {
                if p + 4 > len {
                    break;
                }
                if is_nm {
                    nm = Some(
                        i32::from_le_bytes([aux[p], aux[p + 1], aux[p + 2], aux[p + 3]]).max(0)
                            as u32,
                    );
                }
                p += 4;
            }
            b'I' => {
                if p + 4 > len {
                    break;
                }
                if is_nm {
                    nm = Some(u32::from_le_bytes([
                        aux[p],
                        aux[p + 1],
                        aux[p + 2],
                        aux[p + 3],
                    ]));
                }
                p += 4;
            }
            b'f' => {
                if p + 4 > len {
                    break;
                }
                if is_de {
                    de = Some(f32::from_le_bytes([
                        aux[p],
                        aux[p + 1],
                        aux[p + 2],
                        aux[p + 3],
                    ]));
                }
                p += 4;
            }
            b'Z' | b'H' => {
                while p < len && aux[p] != 0 {
                    p += 1;
                }
                if p < len {
                    p += 1;
                }
            }
            b'B' => {
                if p + 5 > len {
                    break;
                }
                let sub = aux[p];
                let count =
                    u32::from_le_bytes([aux[p + 1], aux[p + 2], aux[p + 3], aux[p + 4]]) as usize;
                p += 5;
                let elem_size = match sub {
                    b'c' | b'C' => 1usize,
                    b's' | b'S' => 2usize,
                    b'i' | b'I' | b'f' => 4usize,
                    _ => break,
                };
                let byte_len = count.saturating_mul(elem_size);
                if p + byte_len > len {
                    break;
                }
                if is_cg && sub == b'I' {
                    cg_bytes = Some(&aux[p..p + byte_len]);
                }
                p += byte_len;
            }
            _ => break,
        }

        if nm.is_some() && (!need_cg || cg_bytes.is_some()) {
            break;
        }
    }

    AuxExtract { nm, de, cg_bytes }
}

/// Returns `(aligned_cols, aligned_query_bases, eq_len, x_len, indels, total_query_with_clips)`.
#[inline]
fn cigar_metrics_bam(cigar_bytes: &[u8]) -> (usize, usize, usize, usize, usize, usize) {
    let mut aligned_cols = 0usize;
    let mut aligned_query = 0usize;
    let mut eq_len = 0usize;
    let mut x_len = 0usize;
    let mut indels = 0usize;
    let mut query_total = 0usize;

    let mut i = 0usize;
    while i + 4 <= cigar_bytes.len() {
        let word = u32::from_le_bytes([
            cigar_bytes[i],
            cigar_bytes[i + 1],
            cigar_bytes[i + 2],
            cigar_bytes[i + 3],
        ]);
        i += 4;
        let op = word & 0xF;
        let len = (word >> 4) as usize;
        match op {
            0 => {
                aligned_cols += len;
                aligned_query += len;
                query_total += len;
            }
            1 => {
                aligned_cols += len;
                aligned_query += len;
                indels += len;
                query_total += len;
            }
            2 => {
                aligned_cols += len;
                indels += len;
            }
            4 | 5 => {
                query_total += len;
            }
            7 => {
                aligned_cols += len;
                aligned_query += len;
                eq_len += len;
                query_total += len;
            }
            8 => {
                aligned_cols += len;
                aligned_query += len;
                x_len += len;
                query_total += len;
            }
            _ => {}
        }
    }
    (
        aligned_cols,
        aligned_query,
        eq_len,
        x_len,
        indels,
        query_total,
    )
}

#[inline]
fn compute_identity_pct(
    aligned_cols: usize,
    eq_len: usize,
    x_len: usize,
    indels: usize,
    nm: Option<u32>,
    de: Option<f32>,
) -> f64 {
    if aligned_cols == 0 {
        return 0.0;
    }
    if let Some(nm_val) = nm {
        return (100.0 * (1.0 - (nm_val as f64) / (aligned_cols as f64))).clamp(0.0, 100.0);
    }
    if eq_len > 0 || x_len > 0 {
        let edits = x_len + indels;
        return (100.0 * (1.0 - (edits as f64) / (aligned_cols as f64))).clamp(0.0, 100.0);
    }
    if let Some(de_val) = de {
        return (100.0 * (1.0 - (de_val as f64))).clamp(0.0, 100.0);
    }
    100.0
}

#[inline]
fn emit_interval(start: usize, end: usize, contig_len: usize, diff: &mut [i32]) {
    if start < contig_len && end > start {
        let clamped_end = end.min(contig_len);
        diff[start] += 1;
        diff[clamped_end] -= 1;
    }
}

#[inline]
fn apply_bam_cigar_to_diff(
    cigar_bytes: &[u8],
    start_pos: usize,
    contig_len: usize,
    diff: &mut [i32],
) {
    let mut ref_pos = start_pos;
    let mut seg_start = start_pos;
    let mut in_seg = false;

    let mut i = 0usize;
    while i + 4 <= cigar_bytes.len() {
        let word = u32::from_le_bytes([
            cigar_bytes[i],
            cigar_bytes[i + 1],
            cigar_bytes[i + 2],
            cigar_bytes[i + 3],
        ]);
        i += 4;
        let op = word & 0xF;
        let len = (word >> 4) as usize;
        match op {
            0 | 7 | 8 => {
                if !in_seg {
                    seg_start = ref_pos;
                    in_seg = true;
                }
                ref_pos += len;
            }
            2 | 3 => {
                if in_seg {
                    emit_interval(seg_start, ref_pos, contig_len, diff);
                    in_seg = false;
                }
                ref_pos += len;
            }
            _ => {}
        }
    }
    if in_seg {
        emit_interval(seg_start, ref_pos, contig_len, diff);
    }
}

#[inline]
fn is_long_cigar_placeholder(n_cigar_op: usize, l_seq: usize, cigar_bytes: &[u8]) -> bool {
    if n_cigar_op != 2 || cigar_bytes.len() < 8 {
        return false;
    }
    let w0 = u32::from_le_bytes([cigar_bytes[0], cigar_bytes[1], cigar_bytes[2], cigar_bytes[3]]);
    let w1 = u32::from_le_bytes([cigar_bytes[4], cigar_bytes[5], cigar_bytes[6], cigar_bytes[7]]);
    (w0 & 0xF) == 4 && ((w0 >> 4) as usize) == l_seq && (w1 & 0xF) == 3
}

/// Checks whether a file is plain/gzipped SAM text rather than binary BAM.
fn is_sam_file(path: &Path) -> io::Result<bool> {
    let mut s = open_bam_stream(path, 1)?;
    let mut magic = [0u8; 4];
    let n = s.read(&mut magic)?;
    Ok(!(n == 4 && &magic == b"BAM\x01"))
}

/// Extracts sample label from a BAM/SAM path (strips `.bam`/`.sam`/`.gz`).
pub fn sample_label(path: &Path) -> String {
    let fname = path
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("sample");
    let s = fname.strip_suffix(".gz").unwrap_or(fname);
    for ext in [".bam", ".sam"] {
        if let Some(stem) = s.strip_suffix(ext) {
            return stem.to_string();
        }
    }
    s.to_string()
}

/// Loads genome bin definitions from a directory of FASTA files (sorted deterministically by filename).
pub fn load_bins_from_dir(dir: &Path, ext_filter: Option<&str>) -> io::Result<Vec<GenomeBin>> {
    let mut files: Vec<PathBuf> = Vec::new();
    for entry in fs::read_dir(dir)? {
        let entry = entry?;
        let p = entry.path();
        if !p.is_file() {
            continue;
        }
        let fname = match p.file_name().and_then(|s| s.to_str()) {
            Some(f) => f,
            None => continue,
        };
        if let Some(ext) = ext_filter {
            let dot_ext = if ext.starts_with('.') {
                ext.to_string()
            } else {
                format!(".{}", ext)
            };
            if fname.ends_with(&dot_ext) {
                files.push(p);
            }
        } else {
            let lc = fname.to_ascii_lowercase();
            if lc.ends_with(".fa")
                || lc.ends_with(".fna")
                || lc.ends_with(".fasta")
                || lc.ends_with(".fa.gz")
                || lc.ends_with(".fna.gz")
                || lc.ends_with(".fasta.gz")
            {
                files.push(p);
            }
        }
    }
    files.sort();
    load_bins_from_files(&files)
}

/// Rejects duplicate bin display identifiers before profiling so distinct bins cannot collide.
pub fn validate_unique_bin_names(bins: &[GenomeBin]) -> io::Result<()> {
    let mut seen: HashMap<&str, usize> = HashMap::with_capacity(bins.len());
    for (idx, b) in bins.iter().enumerate() {
        if let Some(prev) = seen.insert(b.name.as_str(), idx) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "duplicate genome bin identifier '{}' (bins #{} and #{}); use unique bin names",
                    b.name,
                    prev + 1,
                    idx + 1
                ),
            ));
        }
    }
    Ok(())
}

/// Loads genome bin definitions from an explicit list of FASTA files.
pub fn load_bins_from_files(files: &[PathBuf]) -> io::Result<Vec<GenomeBin>> {
    let mut bins = Vec::with_capacity(files.len());
    for p in files {
        let fname = p
            .file_name()
            .and_then(|s| s.to_str())
            .unwrap_or("genome");
        let stripped = fname.strip_suffix(".gz").unwrap_or(fname);
        let name = stripped
            .strip_suffix(".fasta")
            .or_else(|| stripped.strip_suffix(".fna"))
            .or_else(|| stripped.strip_suffix(".fa"))
            .unwrap_or(stripped)
            .to_string();
        let contigs = read_fasta_contig_headers(p)?;
        bins.push(GenomeBin { name, contigs });
    }
    validate_unique_bin_names(&bins)?;
    Ok(bins)
}

/// Loads genome bin definitions from a 2-column `contig\tbin` TSV file.
pub fn load_bins_from_tsv(path: &Path) -> io::Result<Vec<GenomeBin>> {
    let file = File::open(path)?;
    let reader = BufReader::new(file);
    let mut by_bin: BTreeMap<String, Vec<(String, usize)>> = BTreeMap::new();

    for (line_idx, line_res) in reader.lines().enumerate() {
        let line = line_res?;
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        if cols.len() < 2 {
            continue;
        }
        if line_idx == 0 {
            let c0 = cols[0].trim().to_ascii_lowercase();
            let c1 = cols[1].trim().to_ascii_lowercase();
            if matches!(c0.as_str(), "contig" | "contig_id" | "sequence" | "scaffold")
                || matches!(c1.as_str(), "bin" | "bin_id" | "genome" | "mag")
            {
                continue;
            }
        }
        let contig = cols[0].trim().to_string();
        let bin = cols[1].trim().to_string();
        if !contig.is_empty() && !bin.is_empty() {
            by_bin.entry(bin).or_default().push((contig, 0));
        }
    }

    Ok(by_bin
        .into_iter()
        .map(|(name, contigs)| GenomeBin { name, contigs })
        .collect())
}

/// Probes up to `max_samples` aligned BAM records to resolve `--min-read-percent-identity auto`.
fn probe_bam_auto_id(path: &Path, cfg: &CovermConfig, max_samples: usize) -> io::Result<f64> {
    let mut stream = open_bam_stream(path, 1)?;
    let _header = read_bam_header(&mut stream)?;

    let mut flag_mask: u16 = 0x4 | 0x200 | 0x400;
    if !cfg.include_secondary {
        flag_mask |= 0x100;
    }
    if cfg.exclude_supplementary {
        flag_mask |= 0x800;
    }

    let mut ids = Vec::with_capacity(max_samples);
    let mut lens = Vec::with_capacity(max_samples);
    let mut rec = Vec::with_capacity(4096);

    while ids.len() < max_samples {
        let block_size = match read_u32_le_or_eof(&mut stream)? {
            Some(sz) => sz as usize,
            None => break,
        };
        if block_size < 32 {
            break;
        }
        rec.resize(block_size, 0);
        stream.read_exact(&mut rec)?;

        let ref_id = i32::from_le_bytes([rec[0], rec[1], rec[2], rec[3]]);
        let pos = i32::from_le_bytes([rec[4], rec[5], rec[6], rec[7]]);
        let l_read_name = rec[8] as usize;
        let mapq = rec[9];
        let n_cigar_op = u16::from_le_bytes([rec[12], rec[13]]) as usize;
        let flag = u16::from_le_bytes([rec[14], rec[15]]);
        let l_seq = i32::from_le_bytes([rec[16], rec[17], rec[18], rec[19]]).max(0) as usize;

        if ref_id < 0 || pos < 0 || (flag & flag_mask) != 0 || mapq < cfg.min_mapq || n_cigar_op == 0
        {
            continue;
        }
        if cfg.proper_pairs_only && (flag & 0x3) != 0x3 {
            continue;
        }
        let cigar_off = 32 + l_read_name;
        let cigar_end = cigar_off + n_cigar_op * 4;
        let aux_off = cigar_end + ((l_seq + 1) >> 1) + l_seq;
        if aux_off > block_size {
            continue;
        }
        let raw_cigar = &rec[cigar_off..cigar_end];
        let need_cg = is_long_cigar_placeholder(n_cigar_op, l_seq, raw_cigar);
        let aux = scan_aux_tags(&rec[aux_off..block_size], need_cg);
        let cigar = aux.cg_bytes.unwrap_or(raw_cigar);

        let (aligned_cols, _aq, eq_len, x_len, indels, q_tot) = cigar_metrics_bam(cigar);
        if aligned_cols == 0 {
            continue;
        }
        let id = compute_identity_pct(aligned_cols, eq_len, x_len, indels, aux.nm, aux.de);
        ids.push(id);
        lens.push(if l_seq > 0 { l_seq } else { q_tot });
    }

    if ids.is_empty() {
        return Ok(95.0);
    }
    ids.sort_unstable_by(|a, b| a.total_cmp(b));
    lens.sort_unstable();
    let med_id = ids[ids.len() / 2];
    let med_len = lens[lens.len() / 2];
    // Short reads and HiFi (>=96% median identity) use 95%; noisy ONT long reads use 80%.
    if med_len >= 1000 && med_id < 96.0 {
        Ok(80.0)
    } else {
        Ok(95.0)
    }
}

/// Finalizes entity metrics (including relative abundance, RPKM, TPM, and min_covered_fraction gating).
fn finalize_entities(
    hists: &[DepthHistogram],
    lengths: &[u64],
    read_counts: &[u64],
    primary_read_counts: &[u64],
    total_primary_reads: u64,
    cfg: &CovermConfig,
    is_genome_mode: bool,
) -> (Vec<EntityMetrics>, f64, u64) {
    let n = hists.len();
    let mut entities = Vec::with_capacity(n);
    let mut passing = vec![false; n];
    let mut passing_reads = 0u64;
    let mut passing_primary_reads = 0u64;
    let mut passing_mean_sum = 0.0f64;

    for i in 0..n {
        let len = lengths[i];
        let cov_bases = hists[i].covered_bases;
        let cov_frac = if len > 0 {
            (cov_bases as f64) / (len as f64)
        } else {
            0.0
        };
        let pass = len > 0 && cov_frac >= cfg.min_covered_fraction;
        passing[i] = pass;

        let (mean, trimmed_mean, variance) = if pass {
            hists[i].summary(cfg.trim_min, cfg.trim_max)
        } else {
            (0.0, 0.0, 0.0)
        };

        let cnt = read_counts[i];
        if pass {
            passing_reads += cnt;
            passing_primary_reads += primary_read_counts[i];
            passing_mean_sum += mean;
        }
        let reads_per_base = if pass && len > 0 {
            (cnt as f64) / (len as f64)
        } else {
            0.0
        };

        entities.push(EntityMetrics {
            relative_abundance: 0.0,
            trimmed_mean,
            mean,
            covered_fraction: cov_frac,
            covered_bases: cov_bases,
            variance,
            length: len,
            count: cnt,
            reads_per_base,
            rpkm: 0.0,
            tpm: 0.0,
        });
    }

    // RPKM uses total mapped reads across passing entities (matching CoverM).
    let rpkm_denom = passing_reads as f64;
    let mut rpk_sum = 0.0f64;
    let mut rpks = vec![0.0f64; n];
    for i in 0..n {
        if passing[i] && lengths[i] > 0 {
            let rpk = (read_counts[i] as f64) / ((lengths[i] as f64) / 1000.0);
            rpks[i] = rpk;
            rpk_sum += rpk;
            if rpkm_denom > 0.0 {
                entities[i].rpkm = (read_counts[i] as f64) * 1e9
                    / ((lengths[i] as f64) * rpkm_denom);
            }
        }
    }

    if rpk_sum > 0.0 {
        for i in 0..n {
            if passing[i] {
                entities[i].tpm = 1e6 * rpks[i] / rpk_sum;
            }
        }
    }

    // Compare primary passing reads against total primary reads so secondary/supplementary
    // alignments cannot inflate mapped_pct or suppress unmapped_pct.
    // When end-exclusion zeros interior means for all passing entities, fall back to
    // full-length mean depth (then primary read counts) so nonempty samples sum to 100%.
    let unmapped_pct = if total_primary_reads > 0 {
        let mapped_pct = (100.0 * (passing_primary_reads as f64)
            / (total_primary_reads as f64))
            .clamp(0.0, 100.0);
        let mut distributed_mapped_pct = 0.0f64;
        if passing_mean_sum > 0.0 {
            for i in 0..n {
                if passing[i] {
                    entities[i].relative_abundance =
                        mapped_pct * (entities[i].mean / passing_mean_sum);
                }
            }
            distributed_mapped_pct = mapped_pct;
        } else if passing_primary_reads > 0 {
            let mut full_means = vec![0.0f64; n];
            let mut full_mean_sum = 0.0f64;
            for i in 0..n {
                if passing[i] && lengths[i] > 0 {
                    let fm = (hists[i].full_depth_sum as f64) / (lengths[i] as f64);
                    full_means[i] = fm;
                    full_mean_sum += fm;
                }
            }
            if full_mean_sum > 0.0 {
                for i in 0..n {
                    if passing[i] {
                        entities[i].relative_abundance =
                            mapped_pct * (full_means[i] / full_mean_sum);
                    }
                }
                distributed_mapped_pct = mapped_pct;
            } else {
                for i in 0..n {
                    if passing[i] {
                        entities[i].relative_abundance = mapped_pct
                            * ((primary_read_counts[i] as f64) / (passing_primary_reads as f64));
                    }
                }
                distributed_mapped_pct = mapped_pct;
            }
        }
        if is_genome_mode {
            (100.0 - distributed_mapped_pct).max(0.0)
        } else {
            0.0
        }
    } else {
        0.0
    };

    (entities, unmapped_pct, passing_primary_reads)
}

/// Parses a SAM CIGAR string and returns `(aligned_cols, aligned_query, eq_len, x_len, indels, query_total)`.
fn parse_sam_cigar_metrics(cigar: &str) -> (usize, usize, usize, usize, usize, usize) {
    let mut aligned_cols = 0usize;
    let mut aligned_query = 0usize;
    let mut eq_len = 0usize;
    let mut x_len = 0usize;
    let mut indels = 0usize;
    let mut query_total = 0usize;

    let mut num = 0usize;
    for b in cigar.bytes() {
        if b.is_ascii_digit() {
            num = num * 10 + (b - b'0') as usize;
        } else {
            match b {
                b'M' => {
                    aligned_cols += num;
                    aligned_query += num;
                    query_total += num;
                }
                b'I' => {
                    aligned_cols += num;
                    aligned_query += num;
                    indels += num;
                    query_total += num;
                }
                b'D' => {
                    aligned_cols += num;
                    indels += num;
                }
                b'S' | b'H' => {
                    query_total += num;
                }
                b'=' => {
                    aligned_cols += num;
                    aligned_query += num;
                    eq_len += num;
                    query_total += num;
                }
                b'X' => {
                    aligned_cols += num;
                    aligned_query += num;
                    x_len += num;
                    query_total += num;
                }
                _ => {}
            }
            num = 0;
        }
    }
    (
        aligned_cols,
        aligned_query,
        eq_len,
        x_len,
        indels,
        query_total,
    )
}

fn apply_sam_cigar_to_diff(cigar: &str, start_pos: usize, contig_len: usize, diff: &mut [i32]) {
    let mut ref_pos = start_pos;
    let mut seg_start = start_pos;
    let mut in_seg = false;
    let mut num = 0usize;

    for b in cigar.bytes() {
        if b.is_ascii_digit() {
            num = num * 10 + (b - b'0') as usize;
        } else {
            match b {
                b'M' | b'=' | b'X' => {
                    if !in_seg {
                        seg_start = ref_pos;
                        in_seg = true;
                    }
                    ref_pos += num;
                }
                b'D' | b'N' => {
                    if in_seg {
                        emit_interval(seg_start, ref_pos, contig_len, diff);
                        in_seg = false;
                    }
                    ref_pos += num;
                }
                _ => {}
            }
            num = 0;
        }
    }
    if in_seg {
        emit_interval(seg_start, ref_pos, contig_len, diff);
    }
}

enum BamPassOutcome {
    Done((Vec<String>, SampleProfile)),
    NotSorted,
}

/// Profiles one BAM or SAM file in either genome-bin mode (`bins = Some(...)`) or contig mode (`bins = None`).
pub fn profile_alignment_file(
    path: &Path,
    bins: Option<&[GenomeBin]>,
    cfg: &CovermConfig,
    bgzf_threads: usize,
) -> io::Result<(Vec<String>, SampleProfile)> {
    let is_sam = is_sam_file(path)?;
    if is_sam {
        return profile_sam_file(path, bins, cfg);
    }

    let resolved_min_id_pct = match cfg.min_read_percent_identity {
        MinIdentityPolicy::Fixed(v) => v,
        MinIdentityPolicy::Auto => probe_bam_auto_id(path, cfg, 2000)?,
    };

    match profile_bam_pass(path, bins, cfg, bgzf_threads, resolved_min_id_pct, true)? {
        BamPassOutcome::Done(res) => Ok(res),
        BamPassOutcome::NotSorted => {
            match profile_bam_pass(path, bins, cfg, bgzf_threads, resolved_min_id_pct, false)? {
                BamPassOutcome::Done(res) => Ok(res),
                BamPassOutcome::NotSorted => unreachable!("unsorted BAM pass never requests retry"),
            }
        }
    }
}

/// Streams one BAM file using either the single-contig coordinate-sorted fast path or the unsorted map path.
/// Returns `BamPassOutcome::NotSorted` if `allow_sorted_stream` is true and records revisit a previously flushed contig.
fn profile_bam_pass(
    path: &Path,
    bins: Option<&[GenomeBin]>,
    cfg: &CovermConfig,
    bgzf_threads: usize,
    resolved_min_id_pct: f64,
    allow_sorted_stream: bool,
) -> io::Result<BamPassOutcome> {
    let mut stream = open_bam_stream(path, bgzf_threads)?;
    let header = read_bam_header(&mut stream)?;
    let n_contigs = header.contigs.len();

    let (entity_names, contig_to_entity, entity_lengths, extra_zero_lens) =
        build_entity_mapping(&header.contigs, bins);
    let n_entities = entity_names.len();

    let mut hists: Vec<DepthHistogram> = vec![DepthHistogram::default(); n_entities];
    let mut read_counts: Vec<u64> = vec![0u64; n_entities];
    let mut primary_read_counts: Vec<u64> = vec![0u64; n_entities];
    let mut total_primary_reads = 0u64;

    let mut skip_flag_mask: u16 = 0x4 | 0x200 | 0x400;
    if !cfg.include_secondary {
        skip_flag_mask |= 0x100;
    }
    if cfg.exclude_supplementary {
        skip_flag_mask |= 0x800;
    }

    let need_aux_id = resolved_min_id_pct > 0.0;
    let need_cigar_check = resolved_min_id_pct > 0.0
        || cfg.min_read_aligned_percent > 0.0
        || cfg.min_read_aligned_length > 0;

    let mut rec = Vec::with_capacity(4096);
    let mut visited_contig = vec![false; n_contigs];

    // Coordinate-sorted fast path reuses one difference buffer; unsorted path accumulates per-contig diffs in a map.
    let use_sorted_stream = allow_sorted_stream && header.coordinate_sorted;
    let mut cur_ref: Option<usize> = None;
    let mut active_diff: Vec<i32> = Vec::new();
    let mut unsorted_diffs: HashMap<usize, Vec<i32>> = HashMap::new();

    while let Some(block_size) = read_u32_le_or_eof(&mut stream)? {
        let bsz = block_size as usize;
        if bsz < 32 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "BAM record shorter than 32-byte core",
            ));
        }
        rec.resize(bsz, 0);
        stream.read_exact(&mut rec)?;

        let ref_id = i32::from_le_bytes([rec[0], rec[1], rec[2], rec[3]]);
        let pos = i32::from_le_bytes([rec[4], rec[5], rec[6], rec[7]]);
        let l_read_name = rec[8] as usize;
        let mapq = rec[9];
        let n_cigar_op = u16::from_le_bytes([rec[12], rec[13]]) as usize;
        let flag = u16::from_le_bytes([rec[14], rec[15]]);
        let l_seq = i32::from_le_bytes([rec[16], rec[17], rec[18], rec[19]]).max(0) as usize;

        // Primary reads (not secondary, not supplementary, not QC-fail/dup) define total read denominator.
        if (flag & (0x100 | 0x200 | 0x400 | 0x800)) == 0 {
            total_primary_reads += 1;
        }

        if (flag & skip_flag_mask) != 0 || ref_id < 0 || pos < 0 || mapq < cfg.min_mapq {
            continue;
        }
        if cfg.proper_pairs_only && (flag & 0x3) != 0x3 {
            continue;
        }
        let cid = ref_id as usize;
        if cid >= n_contigs || n_cigar_op == 0 {
            continue;
        }
        let Some(ent_id) = contig_to_entity[cid] else {
            continue;
        };

        let cigar_off = 32 + l_read_name;
        let cigar_end = cigar_off + n_cigar_op * 4;
        let aux_off = cigar_end + ((l_seq + 1) >> 1) + l_seq;
        if aux_off > bsz {
            continue;
        }

        let raw_cigar = &rec[cigar_off..cigar_end];
        let need_cg = is_long_cigar_placeholder(n_cigar_op, l_seq, raw_cigar);
        let aux = if need_aux_id || need_cg {
            Some(scan_aux_tags(&rec[aux_off..bsz], need_cg))
        } else {
            None
        };
        let cigar = aux.as_ref().and_then(|a| a.cg_bytes).unwrap_or(raw_cigar);

        if need_cigar_check {
            let (aligned_cols, aligned_query, eq_len, x_len, indels, q_tot) =
                cigar_metrics_bam(cigar);
            if aligned_cols < cfg.min_read_aligned_length || aligned_cols == 0 {
                continue;
            }
            if cfg.min_read_aligned_percent > 0.0 {
                let read_len = if l_seq > 0 { l_seq } else { q_tot };
                if read_len == 0
                    || 100.0 * (aligned_query as f64) / (read_len as f64)
                        < cfg.min_read_aligned_percent
                {
                    continue;
                }
            }
            if resolved_min_id_pct > 0.0 {
                let (nm, de) = aux.as_ref().map(|a| (a.nm, a.de)).unwrap_or((None, None));
                let id_pct = compute_identity_pct(aligned_cols, eq_len, x_len, indels, nm, de);
                if id_pct < resolved_min_id_pct {
                    continue;
                }
            }
        }

        read_counts[ent_id] += 1;
        if (flag & (0x100 | 0x800)) == 0 {
            primary_read_counts[ent_id] += 1;
        }
        let clen = header.contigs[cid].1;
        if clen == 0 {
            continue;
        }

        if use_sorted_stream {
            if cur_ref != Some(cid) {
                if let Some(prev_cid) = cur_ref {
                    if visited_contig[cid] {
                        // BAM claims SO:coordinate but revisits an already-flushed contig; restart in unsorted mode.
                        return Ok(BamPassOutcome::NotSorted);
                    }
                    let prev_len = header.contigs[prev_cid].1;
                    if let Some(prev_ent) = contig_to_entity[prev_cid] {
                        hists[prev_ent].add_contig_diff(
                            &active_diff,
                            prev_len,
                            cfg.contig_end_exclusion,
                        );
                    }
                    active_diff[..=prev_len].fill(0);
                    if active_diff.len() < clen + 1 {
                        active_diff.resize(clen + 1, 0);
                    }
                    visited_contig[cid] = true;
                    cur_ref = Some(cid);
                } else {
                    if active_diff.len() < clen + 1 {
                        active_diff.resize(clen + 1, 0);
                    }
                    visited_contig[cid] = true;
                    cur_ref = Some(cid);
                }
            }
            apply_bam_cigar_to_diff(cigar, pos as usize, clen, &mut active_diff);
            continue;
        }

        // Unsorted path.
        visited_contig[cid] = true;
        let diff = unsorted_diffs
            .entry(cid)
            .or_insert_with(|| vec![0i32; clen + 1]);
        apply_bam_cigar_to_diff(cigar, pos as usize, clen, diff);
    }

    if let Some(prev_cid) = cur_ref {
        let prev_len = header.contigs[prev_cid].1;
        if let Some(prev_ent) = contig_to_entity[prev_cid] {
            hists[prev_ent].add_contig_diff(&active_diff, prev_len, cfg.contig_end_exclusion);
        }
    }
    for (cid, diff) in unsorted_diffs {
        if let Some(ent_id) = contig_to_entity[cid] {
            hists[ent_id].add_contig_diff(
                &diff,
                header.contigs[cid].1,
                cfg.contig_end_exclusion,
            );
        }
    }

    // Account for all unvisited BAM contigs and any FASTA-only bin contigs with 0 coverage.
    for cid in 0..n_contigs {
        if !visited_contig[cid] {
            if let Some(ent_id) = contig_to_entity[cid] {
                hists[ent_id].add_zero_contig(header.contigs[cid].1, cfg.contig_end_exclusion);
            }
        }
    }
    for (ent_id, extra_len) in extra_zero_lens {
        hists[ent_id].add_zero_contig(extra_len, cfg.contig_end_exclusion);
    }

    let (entities, unmapped_pct, mapped_passing_reads) = finalize_entities(
        &hists,
        &entity_lengths,
        &read_counts,
        &primary_read_counts,
        total_primary_reads,
        cfg,
        bins.is_some(),
    );

    Ok(BamPassOutcome::Done((
        entity_names,
        SampleProfile {
            sample_name: sample_label(path),
            resolved_min_id_pct,
            total_primary_reads,
            mapped_passing_reads,
            unmapped_pct,
            entities,
        },
    )))
}

/// Profiles a plain or gzipped SAM file.
fn profile_sam_file(
    path: &Path,
    bins: Option<&[GenomeBin]>,
    cfg: &CovermConfig,
) -> io::Result<(Vec<String>, SampleProfile)> {
    let resolved_min_id_pct = match cfg.min_read_percent_identity {
        MinIdentityPolicy::Fixed(v) => v,
        MinIdentityPolicy::Auto => 95.0,
    };

    let reader = BufReader::with_capacity(262144, open_maybe_gz(path)?);
    let mut contigs: Vec<(String, usize)> = Vec::new();
    let mut name_to_cid: HashMap<String, usize> = HashMap::new();
    let mut initialized = false;

    let mut entity_names: Vec<String> = Vec::new();
    let mut contig_to_entity: Vec<Option<usize>> = Vec::new();
    let mut entity_lengths: Vec<u64> = Vec::new();
    let mut extra_zero_lens: Vec<(usize, usize)> = Vec::new();
    let mut hists: Vec<DepthHistogram> = Vec::new();
    let mut read_counts: Vec<u64> = Vec::new();
    let mut primary_read_counts: Vec<u64> = Vec::new();
    let mut diffs: HashMap<usize, Vec<i32>> = HashMap::new();
    let mut visited: Vec<bool> = Vec::new();
    let mut total_primary_reads = 0u64;

    let mut skip_flag_mask: u16 = 0x4 | 0x200 | 0x400;
    if !cfg.include_secondary {
        skip_flag_mask |= 0x100;
    }
    if cfg.exclude_supplementary {
        skip_flag_mask |= 0x800;
    }

    for line_res in reader.lines() {
        let line = line_res?;
        if line.is_empty() {
            continue;
        }
        if line.starts_with('@') {
            if line.starts_with("@SQ\t") {
                let mut sn: Option<String> = None;
                let mut ln: Option<usize> = None;
                for tok in line.split('\t').skip(1) {
                    if let Some(v) = tok.strip_prefix("SN:") {
                        sn = Some(v.to_string());
                    } else if let Some(v) = tok.strip_prefix("LN:") {
                        ln = v.parse::<usize>().ok();
                    }
                }
                if let (Some(name), Some(len)) = (sn, ln) {
                    let cid = contigs.len();
                    name_to_cid.insert(name.clone(), cid);
                    contigs.push((name, len));
                }
            }
            continue;
        }

        if !initialized {
            let (en, cte, el, ezl) = build_entity_mapping(&contigs, bins);
            hists = vec![DepthHistogram::default(); en.len()];
            read_counts = vec![0u64; en.len()];
            primary_read_counts = vec![0u64; en.len()];
            visited = vec![false; contigs.len()];
            entity_names = en;
            contig_to_entity = cte;
            entity_lengths = el;
            extra_zero_lens = ezl;
            initialized = true;
        }

        let mut fields = line.split('\t');
        let _qname = fields.next();
        let flag = match fields.next().and_then(|s| s.parse::<u16>().ok()) {
            Some(f) => f,
            None => continue,
        };
        let rname = match fields.next() {
            Some(r) => r,
            None => continue,
        };
        let pos1 = match fields.next().and_then(|s| s.parse::<usize>().ok()) {
            Some(p) => p,
            None => continue,
        };
        let mapq = match fields.next().and_then(|s| s.parse::<u8>().ok()) {
            Some(m) => m,
            None => continue,
        };
        let cigar = match fields.next() {
            Some(c) => c,
            None => continue,
        };
        let _rnext = fields.next();
        let _pnext = fields.next();
        let _tlen = fields.next();
        let seq = fields.next().unwrap_or("*");
        let _qual = fields.next();

        if (flag & (0x100 | 0x200 | 0x400 | 0x800)) == 0 {
            total_primary_reads += 1;
        }
        if (flag & skip_flag_mask) != 0 || rname == "*" || pos1 == 0 || cigar == "*" || mapq < cfg.min_mapq {
            continue;
        }
        if cfg.proper_pairs_only && (flag & 0x3) != 0x3 {
            continue;
        }
        let Some(&cid) = name_to_cid.get(rname) else {
            continue;
        };
        let Some(ent_id) = contig_to_entity[cid] else {
            continue;
        };

        let mut nm: Option<u32> = None;
        let mut de: Option<f32> = None;
        if resolved_min_id_pct > 0.0 {
            for tag in fields {
                if let Some(v) = tag.strip_prefix("NM:i:") {
                    nm = v.parse::<u32>().ok();
                } else if let Some(v) = tag.strip_prefix("de:f:") {
                    de = v.parse::<f32>().ok();
                }
            }
        }

        let (aligned_cols, aligned_query, eq_len, x_len, indels, q_tot) =
            parse_sam_cigar_metrics(cigar);
        if aligned_cols == 0 || aligned_cols < cfg.min_read_aligned_length {
            continue;
        }
        if cfg.min_read_aligned_percent > 0.0 {
            let l_seq = if seq == "*" { 0 } else { seq.len() };
            let read_len = if l_seq > 0 { l_seq } else { q_tot };
            if read_len == 0
                || 100.0 * (aligned_query as f64) / (read_len as f64) < cfg.min_read_aligned_percent
            {
                continue;
            }
        }
        if resolved_min_id_pct > 0.0 {
            let id_pct = compute_identity_pct(aligned_cols, eq_len, x_len, indels, nm, de);
            if id_pct < resolved_min_id_pct {
                continue;
            }
        }

        read_counts[ent_id] += 1;
        if (flag & (0x100 | 0x800)) == 0 {
            primary_read_counts[ent_id] += 1;
        }
        visited[cid] = true;
        let clen = contigs[cid].1;
        let diff = diffs.entry(cid).or_insert_with(|| vec![0i32; clen + 1]);
        apply_sam_cigar_to_diff(cigar, pos1 - 1, clen, diff);
    }

    if !initialized {
        let (en, cte, el, ezl) = build_entity_mapping(&contigs, bins);
        hists = vec![DepthHistogram::default(); en.len()];
        read_counts = vec![0u64; en.len()];
        primary_read_counts = vec![0u64; en.len()];
        visited = vec![false; contigs.len()];
        entity_names = en;
        contig_to_entity = cte;
        entity_lengths = el;
        extra_zero_lens = ezl;
    }

    for (cid, diff) in diffs {
        if let Some(ent_id) = contig_to_entity[cid] {
            hists[ent_id].add_contig_diff(&diff, contigs[cid].1, cfg.contig_end_exclusion);
        }
    }
    for cid in 0..contigs.len() {
        if !visited[cid] {
            if let Some(ent_id) = contig_to_entity[cid] {
                hists[ent_id].add_zero_contig(contigs[cid].1, cfg.contig_end_exclusion);
            }
        }
    }
    for (ent_id, extra_len) in extra_zero_lens {
        hists[ent_id].add_zero_contig(extra_len, cfg.contig_end_exclusion);
    }

    let (entities, unmapped_pct, mapped_passing_reads) = finalize_entities(
        &hists,
        &entity_lengths,
        &read_counts,
        &primary_read_counts,
        total_primary_reads,
        cfg,
        bins.is_some(),
    );

    Ok((
        entity_names,
        SampleProfile {
            sample_name: sample_label(path),
            resolved_min_id_pct,
            total_primary_reads,
            mapped_passing_reads,
            unmapped_pct,
            entities,
        },
    ))
}

/// Maps BAM contigs to either genome bin indices or 1:1 contig indices, returning `(names, map, lengths, fasta_only_zero_contigs)`.
fn build_entity_mapping(
    bam_contigs: &[(String, usize)],
    bins: Option<&[GenomeBin]>,
) -> (Vec<String>, Vec<Option<usize>>, Vec<u64>, Vec<(usize, usize)>) {
    match bins {
        None => {
            let names = bam_contigs.iter().map(|(n, _)| n.clone()).collect();
            let map = (0..bam_contigs.len()).map(Some).collect();
            let lengths = bam_contigs.iter().map(|(_, l)| *l as u64).collect();
            (names, map, lengths, Vec::new())
        }
        Some(bin_list) => {
            let mut bam_name_to_cid: HashMap<&str, usize> =
                HashMap::with_capacity(bam_contigs.len());
            for (cid, (name, _)) in bam_contigs.iter().enumerate() {
                bam_name_to_cid.insert(name.as_str(), cid);
            }

            let mut names = Vec::with_capacity(bin_list.len());
            let mut map: Vec<Option<usize>> = vec![None; bam_contigs.len()];
            let mut lengths = vec![0u64; bin_list.len()];
            let mut extra_zero = Vec::new();

            for (gid, b) in bin_list.iter().enumerate() {
                names.push(b.name.clone());
                for (cname, fasta_len) in &b.contigs {
                    if let Some(&cid) = bam_name_to_cid.get(cname.as_str()) {
                        map[cid] = Some(gid);
                        lengths[gid] += bam_contigs[cid].1 as u64;
                    } else if *fasta_len > 0 {
                        lengths[gid] += *fasta_len as u64;
                        extra_zero.push((gid, *fasta_len));
                    }
                }
            }

            (names, map, lengths, extra_zero)
        }
    }
}

/// Unifies entity names across multiple BAM/SAM profiles in first-seen order and
/// reindexes each sample's metrics vector so differing `@SQ` order or contig subsets
/// align by name without swapping rows or panicking. Rejects duplicate entity names
/// within any single sample so rows are never silently overwritten.
fn reconcile_multi_bam_entities(
    items: Vec<(Vec<String>, SampleProfile)>,
) -> io::Result<(Vec<String>, Vec<SampleProfile>)> {
    if items.is_empty() {
        return Ok((Vec::new(), Vec::new()));
    }

    let mut entity_names: Vec<String> = Vec::new();
    let mut name_to_idx: HashMap<String, usize> = HashMap::new();
    for (names, prof) in &items {
        let mut seen_in_sample: HashMap<&str, usize> = HashMap::with_capacity(names.len());
        for (idx, name) in names.iter().enumerate() {
            if seen_in_sample.insert(name.as_str(), idx).is_some() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!(
                        "duplicate entity identifier '{}' in sample '{}'",
                        name, prof.sample_name
                    ),
                ));
            }
            if !name_to_idx.contains_key(name) {
                let new_idx = entity_names.len();
                name_to_idx.insert(name.clone(), new_idx);
                entity_names.push(name.clone());
            }
        }
    }

    if items.iter().all(|(names, _)| names == &entity_names) {
        let profiles = items.into_iter().map(|(_, p)| p).collect();
        return Ok((entity_names, profiles));
    }

    let n_entities = entity_names.len();
    let mut profiles = Vec::with_capacity(items.len());
    for (names, mut prof) in items {
        let mut reindexed = vec![EntityMetrics::default(); n_entities];
        for (old_idx, name) in names.into_iter().enumerate() {
            if let Some(&new_idx) = name_to_idx.get(&name) {
                if old_idx < prof.entities.len() {
                    reindexed[new_idx] = prof.entities[old_idx].clone();
                }
            }
        }
        prof.entities = reindexed;
        profiles.push(prof);
    }
    Ok((entity_names, profiles))
}

/// Profiles multiple BAM/SAM files in parallel, preserving deterministic sample & entity ordering.
pub fn profile_multi_bam(
    bam_paths: &[PathBuf],
    bins: Option<&[GenomeBin]>,
    cfg: &CovermConfig,
) -> io::Result<(Vec<String>, Vec<SampleProfile>)> {
    if bam_paths.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "at least one BAM/SAM file is required",
        ));
    }
    if let Some(bin_list) = bins {
        validate_unique_bin_names(bin_list)?;
    }

    let threads = cfg.threads.max(1);
    if bam_paths.len() == 1 || threads == 1 {
        let mut items = Vec::with_capacity(bam_paths.len());
        let bgzf_t = if bam_paths.len() == 1 { threads } else { 1 };
        for p in bam_paths {
            let (names, prof) = profile_alignment_file(p, bins, cfg, bgzf_t)?;
            items.push((names, prof));
        }
        return reconcile_multi_bam_entities(items);
    }

    let bam_workers = threads.min(bam_paths.len());
    let bgzf_per_worker = (threads / bam_workers).max(1);
    let next_idx = Arc::new(AtomicUsize::new(0));

    let results: io::Result<Vec<(usize, Vec<String>, SampleProfile)>> = thread::scope(|s| {
        let mut handles = Vec::with_capacity(bam_workers);
        for _ in 0..bam_workers {
            let idx_arc = Arc::clone(&next_idx);
            handles.push(s.spawn(move || {
                let mut local = Vec::new();
                loop {
                    let i = idx_arc.fetch_add(1, Ordering::Relaxed);
                    if i >= bam_paths.len() {
                        break;
                    }
                    let (names, prof) =
                        profile_alignment_file(&bam_paths[i], bins, cfg, bgzf_per_worker)?;
                    local.push((i, names, prof));
                }
                Ok::<_, io::Error>(local)
            }));
        }
        let mut all = Vec::with_capacity(bam_paths.len());
        for h in handles {
            let chunk = h.join().map_err(|_| {
                io::Error::new(io::ErrorKind::Other, "coverm worker thread panicked")
            })??;
            all.extend(chunk);
        }
        Ok(all)
    });

    let mut items = results?;
    items.sort_unstable_by_key(|(i, _, _)| *i);
    let ordered: Vec<(Vec<String>, SampleProfile)> =
        items.into_iter().map(|(_, n, p)| (n, p)).collect();
    reconcile_multi_bam_entities(ordered)
}

/// Formats CoverM-compatible multi-sample abundance TSV (`Genome` or `Contig` first column).
pub fn format_coverm_tsv<W: Write>(
    writer: &mut W,
    entity_names: &[String],
    profiles: &[SampleProfile],
    methods: &[CovermMethod],
    is_genome_mode: bool,
) -> io::Result<()> {
    write!(writer, "{}", if is_genome_mode { "Genome" } else { "Contig" })?;
    for prof in profiles {
        for &m in methods {
            write!(writer, "\t{} {}", prof.sample_name, m.header_label())?;
        }
    }
    writeln!(writer)?;

    let has_rel = methods.contains(&CovermMethod::RelativeAbundance);
    if is_genome_mode && has_rel {
        write!(writer, "unmapped")?;
        for prof in profiles {
            for &m in methods {
                if m == CovermMethod::RelativeAbundance {
                    write!(writer, "\t{:.6}", prof.unmapped_pct)?;
                } else {
                    write!(writer, "\tNA")?;
                }
            }
        }
        writeln!(writer)?;
    }

    for (idx, name) in entity_names.iter().enumerate() {
        write!(writer, "{}", name)?;
        for prof in profiles {
            let ent = &prof.entities[idx];
            for &m in methods {
                write!(writer, "\t{}", ent.format_method(m))?;
            }
        }
        writeln!(writer)?;
    }
    Ok(())
}
