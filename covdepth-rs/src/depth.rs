use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::Path;

/// Minimum alignment identity selection policy.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum MinIdPolicy {
    Fixed(f64),
    Auto,
}

/// Shared alignment filtering and depth options.
#[derive(Debug, Clone, Copy)]
pub struct DepthConfig {
    pub min_id: MinIdPolicy,
    pub end_trim: usize,
    pub min_mapq: u8,
    pub exclude_supplementary: bool,
    pub min_contig_len: usize,
}

impl Default for DepthConfig {
    fn default() -> Self {
        Self {
            min_id: MinIdPolicy::Fixed(0.97),
            end_trim: 75,
            min_mapq: 0,
            exclude_supplementary: false,
            min_contig_len: 0,
        }
    }
}

/// Reference contig name and length.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ContigMeta {
    pub name: String,
    pub len: usize,
}

/// Per-contig summary statistics for one alignment sample.
#[derive(Debug, Clone, Copy, Default)]
pub struct ContigStats {
    pub mean: f64,
    pub var: f64,
    pub breadth_1x: f64,
    pub breadth_5x: f64,
    pub breadth_10x: f64,
}

/// Summary of one processed alignment file (BAM, SAM, or PAF).
#[derive(Debug, Clone)]
pub struct SampleDepthResult {
    pub label: String,
    pub contigs: Vec<ContigMeta>,
    pub stats: Vec<ContigStats>,
    pub has_complete_header: bool,
    pub chosen_min_id: f64,
    pub reads_total: u64,
    pub reads_passed: u64,
}

/// Result of inspecting up to 2,000 aligned reads for `--min-id auto`.
#[derive(Debug, Clone, Copy)]
pub struct AutoIdDecision {
    pub sampled_reads: usize,
    pub median_read_len: usize,
    pub median_identity: f64,
    pub chosen_min_id: f64,
}

/// Collector for up to 2,000 aligned read lengths and identities.
pub struct AutoIdProbe {
    pub max_samples: usize,
    lengths: Vec<usize>,
    identities: Vec<f64>,
}

impl AutoIdProbe {
    pub fn new(max_samples: usize) -> Self {
        Self {
            max_samples,
            lengths: Vec::with_capacity(max_samples),
            identities: Vec::with_capacity(max_samples),
        }
    }

    #[inline]
    pub fn is_full(&self) -> bool {
        self.lengths.len() >= self.max_samples
    }

    #[inline]
    pub fn push(&mut self, read_len: usize, identity: f64) {
        if self.lengths.len() < self.max_samples {
            self.lengths.push(read_len);
            self.identities.push(identity);
        }
    }

    pub fn decide(mut self) -> AutoIdDecision {
        let n = self.lengths.len();
        if n == 0 {
            return AutoIdDecision {
                sampled_reads: 0,
                median_read_len: 0,
                median_identity: 1.0,
                chosen_min_id: 0.97,
            };
        }
        self.lengths.sort_unstable();
        self.identities
            .sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));

        let median_read_len = if n % 2 == 1 {
            self.lengths[n / 2]
        } else {
            (self.lengths[n / 2 - 1] + self.lengths[n / 2]) / 2
        };
        let median_identity = if n % 2 == 1 {
            self.identities[n / 2]
        } else {
            0.5 * (self.identities[n / 2 - 1] + self.identities[n / 2])
        };

        let chosen_min_id = if median_read_len >= 1000 || median_identity < 0.95 {
            0.80
        } else {
            0.97
        };

        AutoIdDecision {
            sampled_reads: n,
            median_read_len,
            median_identity,
            chosen_min_id,
        }
    }
}

/// Computes exact mean, sample variance (over trimmed interior), and full-contig breadth from a difference array.
pub fn finalize_diff_array(diff: &[i32], contig_len: usize, end_trim: usize) -> ContigStats {
    if contig_len == 0 {
        return ContigStats::default();
    }

    let trim = if end_trim > 0
        && end_trim
            .checked_mul(2)
            .and_then(|v| v.checked_add(1))
            .is_some_and(|min_len| contig_len > min_len)
    {
        end_trim
    } else {
        0
    };
    let trim_start = trim;
    let trim_end = contig_len - trim;
    let n_trim = trim_end - trim_start;

    let mut cur: i64 = 0;
    let mut sum_d: u128 = 0;
    let mut sum_d2: u128 = 0;
    let mut overflow = false;

    let mut ge1: usize = 0;
    let mut ge5: usize = 0;
    let mut ge10: usize = 0;

    for i in 0..contig_len {
        cur += diff[i] as i64;
        let d = if cur > 0 { cur as u64 } else { 0 };
        if d >= 1 {
            ge1 += 1;
            if d >= 5 {
                ge5 += 1;
                if d >= 10 {
                    ge10 += 1;
                }
            }
        }
        if i >= trim_start && i < trim_end {
            let d128 = d as u128;
            sum_d = sum_d.saturating_add(d128);
            match d128.checked_mul(d128).and_then(|sq| sum_d2.checked_add(sq)) {
                Some(v) => sum_d2 = v,
                None => overflow = true,
            }
        }
    }

    let mean = if n_trim > 0 {
        (sum_d as f64) / (n_trim as f64)
    } else {
        0.0
    };

    let var = if n_trim <= 1 {
        0.0
    } else if !overflow {
        let n128 = n_trim as u128;
        match n128
            .checked_mul(sum_d2)
            .and_then(|lhs| sum_d.checked_mul(sum_d).map(|rhs| lhs.saturating_sub(rhs)))
        {
            Some(num) => (num as f64) / ((n_trim as f64) * ((n_trim - 1) as f64)),
            None => two_pass_variance(diff, contig_len, trim_start, trim_end, mean),
        }
    } else {
        two_pass_variance(diff, contig_len, trim_start, trim_end, mean)
    };

    let len_f = contig_len as f64;
    ContigStats {
        mean,
        var,
        breadth_1x: (ge1 as f64) / len_f,
        breadth_5x: (ge5 as f64) / len_f,
        breadth_10x: (ge10 as f64) / len_f,
    }
}

fn two_pass_variance(
    diff: &[i32],
    contig_len: usize,
    trim_start: usize,
    trim_end: usize,
    mean: f64,
) -> f64 {
    let n_trim = trim_end - trim_start;
    if n_trim <= 1 {
        return 0.0;
    }
    let mut cur: i64 = 0;
    let mut sse: f64 = 0.0;
    for i in 0..contig_len {
        cur += diff[i] as i64;
        if i >= trim_start && i < trim_end {
            let d = if cur > 0 { cur as f64 } else { 0.0 };
            let delta = d - mean;
            sse += delta * delta;
        }
    }
    sse / ((n_trim - 1) as f64)
}

/// Difference-array depth accumulator supporting O(max_contig_len) streaming for coordinate-sorted inputs
/// and lazy per-contig arrays for unsorted inputs.
pub struct DepthAccumulator {
    contigs: Vec<ContigMeta>,
    end_trim: usize,
    streaming: bool,
    active_tid: Option<usize>,
    active_diff: Vec<i32>,
    seen: Vec<bool>,
    all_diffs: Vec<Vec<i32>>,
    stats: Vec<ContigStats>,
}

impl DepthAccumulator {
    pub fn new(contigs: Vec<ContigMeta>, end_trim: usize, coordinate_sorted: bool) -> Self {
        let n = contigs.len();
        Self {
            contigs,
            end_trim,
            streaming: coordinate_sorted,
            active_tid: None,
            active_diff: Vec::new(),
            seen: vec![false; n],
            all_diffs: if coordinate_sorted {
                Vec::new()
            } else {
                vec![Vec::new(); n]
            },
            stats: vec![ContigStats::default(); n],
        }
    }

    /// Switches into the target contig for a batch of intervals on `tid`.
    /// Returns a mutable slice of length `contig_len + 1`.
    #[inline]
    pub fn diff_for_contig(&mut self, tid: usize) -> io::Result<&mut [i32]> {
        if tid >= self.contigs.len() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("contig tid {} out of range ({})", tid, self.contigs.len()),
            ));
        }
        let clen = self.contigs[tid].len;

        if self.streaming {
            if self.active_tid != Some(tid) {
                if self.seen[tid] {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "input declared SO:coordinate but contig '{}' appeared out of order",
                            self.contigs[tid].name
                        ),
                    ));
                }
                if let Some(prev) = self.active_tid {
                    let prev_len = self.contigs[prev].len;
                    self.stats[prev] =
                        finalize_diff_array(&self.active_diff, prev_len, self.end_trim);
                    self.seen[prev] = true;
                    self.active_diff[..prev_len + 1].fill(0);
                }
                if self.active_diff.len() < clen + 1 {
                    self.active_diff.resize(clen + 1, 0);
                }
                self.active_tid = Some(tid);
            }
            Ok(&mut self.active_diff[..clen + 1])
        } else {
            let v = &mut self.all_diffs[tid];
            if v.is_empty() {
                v.resize(clen + 1, 0);
            }
            Ok(&mut v[..clen + 1])
        }
    }

    /// Finalizes remaining contigs and returns `(contigs, stats)`.
    pub fn finish(mut self) -> (Vec<ContigMeta>, Vec<ContigStats>) {
        if self.streaming {
            if let Some(prev) = self.active_tid {
                let prev_len = self.contigs[prev].len;
                self.stats[prev] =
                    finalize_diff_array(&self.active_diff, prev_len, self.end_trim);
            }
        } else {
            for (tid, diff) in self.all_diffs.iter().enumerate() {
                if !diff.is_empty() {
                    self.stats[tid] =
                        finalize_diff_array(diff, self.contigs[tid].len, self.end_trim);
                }
            }
        }
        (self.contigs, self.stats)
    }
}

/// Formats floating-point depth/variance cleanly in compact JGI style.
#[inline]
pub fn format_jgi_float(val: f64) -> String {
    if val == 0.0 || !val.is_finite() {
        return "0".to_string();
    }
    let s = format!("{:.6}", val);
    let trimmed = s.trim_end_matches('0').trim_end_matches('.');
    if trimmed == "-0" || trimmed.is_empty() {
        "0".to_string()
    } else {
        trimmed.to_string()
    }
}

/// Aligns contigs across samples by name and validates `(name, len)` consistency.
/// Samples with complete reference headers (BAM, SAM, or PAF with `--fasta`) must share
/// the exact same set of `(name, len)` contigs; headerless PAF samples contribute to the
/// canonical union while still checking length consistency for shared contig names.
fn align_sample_contigs(
    samples: &[SampleDepthResult],
) -> io::Result<(Vec<ContigMeta>, Vec<Vec<Option<usize>>>)> {
    let mut per_sample_maps: Vec<HashMap<&str, usize>> = Vec::with_capacity(samples.len());
    for s in samples {
        if s.contigs.len() != s.stats.len() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "internal contig/stats length mismatch in '{}' ({} vs {})",
                    s.label,
                    s.contigs.len(),
                    s.stats.len()
                ),
            ));
        }
        let mut map: HashMap<&str, usize> = HashMap::with_capacity(s.contigs.len());
        for (idx, c) in s.contigs.iter().enumerate() {
            if map.insert(c.name.as_str(), idx).is_some() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("duplicate contig '{}' in '{}'", c.name, s.label),
                ));
            }
        }
        per_sample_maps.push(map);
    }

    let first_complete_idx = samples.iter().position(|s| s.has_complete_header);
    let mut canonical: Vec<ContigMeta> = Vec::new();
    let mut canon_map: HashMap<&str, usize> = HashMap::new();

    if let Some(ref_si) = first_complete_idx {
        let ref_contigs = &samples[ref_si].contigs;
        let ref_map = &per_sample_maps[ref_si];
        for c in ref_contigs {
            canon_map.insert(c.name.as_str(), canonical.len());
            canonical.push(c.clone());
        }

        // Validate every complete dictionary against the immutable first complete dictionary
        // before unioning any headerless samples.
        for (si, s) in samples.iter().enumerate() {
            if !s.has_complete_header || si == ref_si {
                continue;
            }
            for c in &s.contigs {
                match ref_map.get(c.name.as_str()) {
                    Some(&ref_idx) => {
                        if ref_contigs[ref_idx].len != c.len {
                            return Err(io::Error::new(
                                io::ErrorKind::InvalidInput,
                                format!(
                                    "contig '{}' length mismatch: {} vs {} in '{}'",
                                    c.name, ref_contigs[ref_idx].len, c.len, s.label
                                ),
                            ));
                        }
                    }
                    None => {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidInput,
                            format!(
                                "contig '{}' present in '{}' but missing from '{}'",
                                c.name, s.label, samples[ref_si].label
                            ),
                        ));
                    }
                }
            }
            if s.contigs.len() != ref_contigs.len() {
                let missing = ref_contigs
                    .iter()
                    .find(|c| !per_sample_maps[si].contains_key(c.name.as_str()))
                    .map(|c| c.name.as_str())
                    .unwrap_or("<unknown>");
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!(
                        "contig '{}' present in '{}' but missing from '{}'",
                        missing, samples[ref_si].label, s.label
                    ),
                ));
            }
        }
    }

    for s in samples.iter().filter(|s| !s.has_complete_header) {
        for c in &s.contigs {
            if let Some(&canon_idx) = canon_map.get(c.name.as_str()) {
                if canonical[canon_idx].len != c.len {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!(
                            "contig '{}' length mismatch: {} vs {} in '{}'",
                            c.name, canonical[canon_idx].len, c.len, s.label
                        ),
                    ));
                }
            } else {
                canon_map.insert(c.name.as_str(), canonical.len());
                canonical.push(c.clone());
            }
        }
    }

    let sample_maps: Vec<Vec<Option<usize>>> = per_sample_maps
        .iter()
        .map(|map| {
            canonical
                .iter()
                .map(|c| map.get(c.name.as_str()).copied())
                .collect()
        })
        .collect();

    Ok((canonical, sample_maps))
}

/// Writes JGI MetaBAT2-compatible `depths.txt` (`contigName\tcontigLen\ttotalAvgDepth\t<bam>\t<bam>-var...`).
pub fn write_jgi_depths(
    samples: &[SampleDepthResult],
    min_contig_len: usize,
    output: Option<&Path>,
) -> io::Result<()> {
    if samples.is_empty() {
        return Ok(());
    }
    let (canonical, sample_maps) = align_sample_contigs(samples)?;

    let stdout_handle = io::stdout();
    let mut writer: Box<dyn Write> = match output {
        Some(path) => Box::new(BufWriter::with_capacity(262144, File::create(path)?)),
        None => Box::new(BufWriter::with_capacity(262144, stdout_handle.lock())),
    };

    write!(writer, "contigName\tcontigLen\ttotalAvgDepth")?;
    for s in samples {
        write!(writer, "\t{}\t{}-var", s.label, s.label)?;
    }
    writeln!(writer)?;

    for (canon_idx, contig) in canonical.iter().enumerate() {
        if contig.len < min_contig_len {
            continue;
        }
        let mut total_avg = 0.0f64;
        for (si, s) in samples.iter().enumerate() {
            if let Some(idx) = sample_maps[si][canon_idx] {
                total_avg += s.stats[idx].mean;
            }
        }
        write!(
            writer,
            "{}\t{}\t{}",
            contig.name,
            contig.len,
            format_jgi_float(total_avg)
        )?;
        for (si, s) in samples.iter().enumerate() {
            let st = sample_maps[si][canon_idx]
                .map(|idx| s.stats[idx])
                .unwrap_or_default();
            write!(
                writer,
                "\t{}\t{}",
                format_jgi_float(st.mean),
                format_jgi_float(st.var)
            )?;
        }
        writeln!(writer)?;
    }
    writer.flush()
}

/// Writes per-contig breadth TSV (`>=1x`, `>=5x`, `>=10x` covered fraction) for each sample.
pub fn write_breadth_tsv(
    samples: &[SampleDepthResult],
    min_contig_len: usize,
    output: &Path,
) -> io::Result<()> {
    if samples.is_empty() {
        return Ok(());
    }
    let (canonical, sample_maps) = align_sample_contigs(samples)?;
    let mut writer = BufWriter::with_capacity(262144, File::create(output)?);

    write!(writer, "contigName\tcontigLen")?;
    for s in samples {
        write!(
            writer,
            "\t{}-ge1x\t{}-ge5x\t{}-ge10x",
            s.label, s.label, s.label
        )?;
    }
    writeln!(writer)?;

    for (canon_idx, contig) in canonical.iter().enumerate() {
        if contig.len < min_contig_len {
            continue;
        }
        write!(writer, "{}\t{}", contig.name, contig.len)?;
        for (si, s) in samples.iter().enumerate() {
            let st = sample_maps[si][canon_idx]
                .map(|idx| s.stats[idx])
                .unwrap_or_default();
            write!(
                writer,
                "\t{:.6}\t{:.6}\t{:.6}",
                st.breadth_1x, st.breadth_5x, st.breadth_10x
            )?;
        }
        writeln!(writer)?;
    }
    writer.flush()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exact_mean_variance_and_breadth_with_trim() {
        // Contig len 500, 5 reads covering [150, 300) -> 150 bases at 5x, rest 0x.
        let mut diff = vec![0i32; 501];
        diff[150] += 5;
        diff[300] -= 5;

        // End trim 75 -> interior [75, 425), length 350: 150 at 5x, 200 at 0x.
        let st = finalize_diff_array(&diff, 500, 75);
        let expected_mean: f64 = 750.0 / 350.0;
        let expected_var: f64 = (150.0 * (5.0 - expected_mean).powi(2)
            + 200.0 * (0.0 - expected_mean).powi(2))
            / 349.0;
        assert!((st.mean - expected_mean).abs() < 1e-10);
        assert!((st.var - expected_var).abs() < 1e-10);
        assert!((st.breadth_1x - 0.30).abs() < 1e-10);
        assert!((st.breadth_5x - 0.30).abs() < 1e-10);
        assert!((st.breadth_10x - 0.0).abs() < 1e-10);

        // No end trim -> length 500: 150 at 5x, 350 at 0x.
        let st0 = finalize_diff_array(&diff, 500, 0);
        assert!((st0.mean - 1.5).abs() < 1e-10);
        assert!((st0.var - (2625.0 / 499.0)).abs() < 1e-10);
    }

    #[test]
    fn short_contig_falls_back_to_full_length() {
        let mut diff = vec![0i32; 101];
        diff[0] += 10;
        diff[100] -= 10;
        let st = finalize_diff_array(&diff, 100, 75);
        assert!((st.mean - 10.0).abs() < 1e-10);
        assert!(st.var.abs() < 1e-10);
        assert!((st.breadth_10x - 1.0).abs() < 1e-10);
    }

    #[test]
    fn contig_len_151_does_not_collapse_to_single_base_window() {
        // With end_trim = 75, contig_len = 151 (2 * 75 + 1) must fall back to full length
        // rather than collapsing to a 1-base window with zero variance.
        let mut diff = vec![0i32; 152];
        diff[0] += 10;
        diff[100] -= 10;
        let st151 = finalize_diff_array(&diff, 151, 75);
        let expected_mean: f64 = 1000.0 / 151.0;
        let expected_var: f64 = (100.0 * (10.0 - expected_mean).powi(2)
            + 51.0 * (0.0 - expected_mean).powi(2))
            / 150.0;
        assert!((st151.mean - expected_mean).abs() < 1e-10);
        assert!((st151.var - expected_var).abs() < 1e-10);
        assert!(st151.var > 20.0);

        // At contig_len = 152 (> 2 * 75 + 1), interior is [75, 77) (2 bases).
        let mut diff152 = vec![0i32; 153];
        diff152[75] += 4;
        diff152[76] -= 4;
        let st152 = finalize_diff_array(&diff152, 152, 75);
        assert!((st152.mean - 2.0).abs() < 1e-10);
        assert!((st152.var - 8.0).abs() < 1e-10);

        // Extreme end_trim values must not overflow 2 * end_trim + 1.
        let st_huge = finalize_diff_array(&diff, 151, usize::MAX / 2);
        assert!((st_huge.mean - expected_mean).abs() < 1e-10);
    }

    #[test]
    fn auto_id_probe_selects_ont_vs_illumina() {
        let mut illumina = AutoIdProbe::new(2000);
        for _ in 0..100 {
            illumina.push(150, 0.99);
        }
        assert_eq!(illumina.decide().chosen_min_id, 0.97);

        let mut ont_long = AutoIdProbe::new(2000);
        for _ in 0..100 {
            ont_long.push(5000, 0.96);
        }
        assert_eq!(ont_long.decide().chosen_min_id, 0.80);

        let mut ont_noisy = AutoIdProbe::new(2000);
        for _ in 0..100 {
            ont_noisy.push(800, 0.91);
        }
        assert_eq!(ont_noisy.decide().chosen_min_id, 0.80);
    }

    #[test]
    fn align_contigs_handles_headerless_paf_union_and_rejects_mismatches() {
        let s1 = SampleDepthResult {
            label: "s1.paf".into(),
            contigs: vec![
                ContigMeta { name: "c2".into(), len: 500 },
                ContigMeta { name: "c1".into(), len: 400 },
            ],
            stats: vec![
                ContigStats { mean: 10.0, var: 1.0, breadth_1x: 0.9, breadth_5x: 0.8, breadth_10x: 0.5 },
                ContigStats { mean: 2.0, var: 0.5, breadth_1x: 0.4, breadth_5x: 0.0, breadth_10x: 0.0 },
            ],
            has_complete_header: false,
            chosen_min_id: 0.97,
            reads_total: 10,
            reads_passed: 10,
        };
        let s2 = SampleDepthResult {
            label: "s2.paf".into(),
            contigs: vec![
                ContigMeta { name: "c1".into(), len: 400 },
                ContigMeta { name: "c3".into(), len: 600 },
            ],
            stats: vec![
                ContigStats { mean: 6.0, var: 2.0, breadth_1x: 0.7, breadth_5x: 0.5, breadth_10x: 0.0 },
                ContigStats { mean: 8.0, var: 3.0, breadth_1x: 0.6, breadth_5x: 0.4, breadth_10x: 0.1 },
            ],
            has_complete_header: false,
            chosen_min_id: 0.97,
            reads_total: 10,
            reads_passed: 10,
        };

        let ts = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let depth_path = std::env::temp_dir().join(format!("covdepth_paf_union_{}.tsv", ts));
        let breadth_path = std::env::temp_dir().join(format!("covdepth_paf_union_b_{}.tsv", ts));

        write_jgi_depths(&[s1.clone(), s2.clone()], 0, Some(&depth_path)).unwrap();
        write_breadth_tsv(&[s1, s2], 0, &breadth_path).unwrap();

        let depth_txt = std::fs::read_to_string(&depth_path).unwrap();
        let lines: Vec<&str> = depth_txt.lines().collect();
        assert_eq!(lines.len(), 4);
        assert_eq!(lines[1], "c2\t500\t10\t10\t1\t0\t0");
        assert_eq!(lines[2], "c1\t400\t8\t2\t0.5\t6\t2");
        assert_eq!(lines[3], "c3\t600\t8\t0\t0\t8\t3");

        let breadth_txt = std::fs::read_to_string(&breadth_path).unwrap();
        let blines: Vec<&str> = breadth_txt.lines().collect();
        assert_eq!(blines.len(), 4);
        assert!(blines[1].starts_with("c2\t500\t0.900000\t0.800000\t0.500000\t0.000000\t0.000000\t0.000000"));
        assert!(blines[2].starts_with("c1\t400\t0.400000\t0.000000\t0.000000\t0.700000\t0.500000\t0.000000"));
        assert!(blines[3].starts_with("c3\t600\t0.000000\t0.000000\t0.000000\t0.600000\t0.400000\t0.100000"));

        let _ = std::fs::remove_file(&depth_path);
        let _ = std::fs::remove_file(&breadth_path);

        // Length mismatch across BAM headers must fail in both writers.
        let b1 = SampleDepthResult {
            label: "b1.bam".into(),
            contigs: vec![ContigMeta { name: "c1".into(), len: 500 }],
            stats: vec![ContigStats::default()],
            has_complete_header: true,
            chosen_min_id: 0.97,
            reads_total: 0,
            reads_passed: 0,
        };
        let b2_bad_len = SampleDepthResult {
            label: "b2.bam".into(),
            contigs: vec![ContigMeta { name: "c1".into(), len: 600 }],
            stats: vec![ContigStats::default()],
            has_complete_header: true,
            chosen_min_id: 0.97,
            reads_total: 0,
            reads_passed: 0,
        };
        let b2_bad_name = SampleDepthResult {
            label: "b2_name.bam".into(),
            contigs: vec![ContigMeta { name: "c2".into(), len: 500 }],
            stats: vec![ContigStats::default()],
            has_complete_header: true,
            chosen_min_id: 0.97,
            reads_total: 0,
            reads_passed: 0,
        };
        assert!(write_jgi_depths(&[b1.clone(), b2_bad_len.clone()], 0, Some(&depth_path)).is_err());
        assert!(write_breadth_tsv(&[b1.clone(), b2_bad_len], 0, &breadth_path).is_err());
        assert!(write_jgi_depths(&[b1.clone(), b2_bad_name.clone()], 0, Some(&depth_path)).is_err());
        assert!(write_breadth_tsv(&[b1, b2_bad_name], 0, &breadth_path).is_err());
        let _ = std::fs::remove_file(&depth_path);
        let _ = std::fs::remove_file(&breadth_path);
    }

    #[test]
    fn complete_dictionary_mismatch_is_rejected_regardless_of_paf_argument_order() {
        let sam_a = SampleDepthResult {
            label: "a.sam".into(),
            contigs: vec![ContigMeta { name: "a".into(), len: 10 }],
            stats: vec![ContigStats::default()],
            has_complete_header: true,
            chosen_min_id: 0.97,
            reads_total: 0,
            reads_passed: 0,
        };
        let sam_b = SampleDepthResult {
            label: "b.sam".into(),
            contigs: vec![ContigMeta { name: "b".into(), len: 10 }],
            stats: vec![ContigStats::default()],
            has_complete_header: true,
            chosen_min_id: 0.97,
            reads_total: 0,
            reads_passed: 0,
        };
        let paf_b = SampleDepthResult {
            label: "b.paf".into(),
            contigs: vec![ContigMeta { name: "b".into(), len: 10 }],
            stats: vec![ContigStats::default()],
            has_complete_header: false,
            chosen_min_id: 0.97,
            reads_total: 0,
            reads_passed: 0,
        };

        let ts = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let depth_path = std::env::temp_dir().join(format!("covdepth_order_d_{}.tsv", ts));
        let breadth_path = std::env::temp_dir().join(format!("covdepth_order_b_{}.tsv", ts));

        let perms = [
            vec![sam_a.clone(), paf_b.clone(), sam_b.clone()],
            vec![sam_a.clone(), sam_b.clone(), paf_b.clone()],
            vec![paf_b.clone(), sam_a.clone(), sam_b.clone()],
            vec![paf_b.clone(), sam_b.clone(), sam_a.clone()],
            vec![sam_b.clone(), paf_b.clone(), sam_a.clone()],
            vec![sam_b.clone(), sam_a.clone(), paf_b.clone()],
        ];
        for perm in &perms {
            assert!(
                write_jgi_depths(perm, 0, Some(&depth_path)).is_err(),
                "depth writer must reject mismatched complete dictionaries across all permutations"
            );
            assert!(
                write_breadth_tsv(perm, 0, &breadth_path).is_err(),
                "breadth writer must reject mismatched complete dictionaries across all permutations"
            );
        }

        // Valid reordered complete headers with an intervening headerless PAF still succeed.
        let sam_ab = SampleDepthResult {
            label: "ab.sam".into(),
            contigs: vec![
                ContigMeta { name: "a".into(), len: 10 },
                ContigMeta { name: "b".into(), len: 20 },
            ],
            stats: vec![ContigStats::default(); 2],
            has_complete_header: true,
            chosen_min_id: 0.97,
            reads_total: 0,
            reads_passed: 0,
        };
        let sam_ba = SampleDepthResult {
            label: "ba.sam".into(),
            contigs: vec![
                ContigMeta { name: "b".into(), len: 20 },
                ContigMeta { name: "a".into(), len: 10 },
            ],
            stats: vec![ContigStats::default(); 2],
            has_complete_header: true,
            chosen_min_id: 0.97,
            reads_total: 0,
            reads_passed: 0,
        };
        let paf_c = SampleDepthResult {
            label: "c.paf".into(),
            contigs: vec![ContigMeta { name: "c".into(), len: 30 }],
            stats: vec![ContigStats::default()],
            has_complete_header: false,
            chosen_min_id: 0.97,
            reads_total: 0,
            reads_passed: 0,
        };
        write_jgi_depths(&[sam_ab.clone(), paf_c.clone(), sam_ba.clone()], 0, Some(&depth_path))
            .unwrap();
        write_breadth_tsv(&[sam_ab, paf_c, sam_ba], 0, &breadth_path).unwrap();
        let _ = std::fs::remove_file(&depth_path);
        let _ = std::fs::remove_file(&breadth_path);
    }
}
