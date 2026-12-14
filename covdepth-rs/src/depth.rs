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
            min_id: MinIdPolicy::Auto,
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

    let trim = if end_trim > 0 && contig_len > 2 * end_trim {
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

/// Writes JGI MetaBAT2-compatible `depths.txt` (`contigName\tcontigLen\ttotalAvgDepth\t<bam>\t<bam>-var...`).
pub fn write_jgi_depths(
    samples: &[SampleDepthResult],
    min_contig_len: usize,
    output: Option<&Path>,
) -> io::Result<()> {
    if samples.is_empty() {
        return Ok(());
    }
    let ref_contigs = &samples[0].contigs;
    for s in samples.iter().skip(1) {
        if s.contigs.len() != ref_contigs.len() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "contig count mismatch between '{}' ({}) and '{}' ({})",
                    samples[0].label,
                    ref_contigs.len(),
                    s.label,
                    s.contigs.len()
                ),
            ));
        }
    }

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

    for (idx, contig) in ref_contigs.iter().enumerate() {
        if contig.len < min_contig_len {
            continue;
        }
        let mut total_avg = 0.0f64;
        for s in samples {
            total_avg += s.stats[idx].mean;
        }
        write!(
            writer,
            "{}\t{}\t{}",
            contig.name,
            contig.len,
            format_jgi_float(total_avg)
        )?;
        for s in samples {
            let st = s.stats[idx];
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
    let ref_contigs = &samples[0].contigs;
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

    for (idx, contig) in ref_contigs.iter().enumerate() {
        if contig.len < min_contig_len {
            continue;
        }
        write!(writer, "{}\t{}", contig.name, contig.len)?;
        for s in samples {
            let st = s.stats[idx];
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
}
