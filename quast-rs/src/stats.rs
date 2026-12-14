//! Reference-free assembly statistics with exact QUAST parity.

use std::io;
use std::path::Path;

use crate::gz::open_buf_read;
use crate::seq::{FastaReader, FastaRecord};

/// Standard QUAST contig length thresholds.
pub const LENGTH_THRESHOLDS: [usize; 7] = [0, 500, 1000, 5000, 10000, 25000, 50000];

/// Complete reference-free statistics for one assembly.
#[derive(Clone, Debug)]
pub struct RefFreeStats {
    pub label: String,
    pub min_contig: usize,
    /// Contig counts for `LENGTH_THRESHOLDS` (`>= 0, 500, 1000, 5000, 10000, 25000, 50000`).
    pub contigs_ge: [usize; 7],
    /// Total lengths for `LENGTH_THRESHOLDS`.
    pub length_ge: [u64; 7],
    /// Contig count (`>= min_contig`).
    pub num_contigs: usize,
    /// Total length (`>= min_contig`).
    pub total_length: u64,
    /// Largest contig length (`>= min_contig`).
    pub largest_contig: usize,
    /// GC percentage across ACGT bases in kept contigs.
    pub gc_percent: f64,
    pub n50: usize,
    pub n75: usize,
    pub n90: usize,
    pub aun: f64,
    pub l50: usize,
    pub l75: usize,
    pub l90: usize,
    pub n_count: u64,
    pub ns_per_100kbp: f64,
    /// Exact Nx curve for `x = 0..=100`.
    pub nx_curve: Vec<usize>,
    /// Per-contig GC histogram across 20 5%-wide bins (`[0..5), [5..10), ..., [95..100]`).
    pub gc_hist_contigs: [usize; 20],
    /// Per-contig GC histogram weighted by bases across 20 5%-wide bins.
    pub gc_hist_bases: [u64; 20],
    /// Number of kept contigs marked circular in FASTA header metadata.
    pub circular_header_contigs: usize,
    /// Number of kept contigs (`>= 2000 bp`) with terminal exact 64 bp end-overlap.
    pub circular_overlap_contigs: usize,
    /// Homopolymer run summary across kept contigs.
    pub homopolymer_runs_ge6: u64,
    pub homopolymer_runs_ge10: u64,
    pub max_homopolymer_len: usize,
    pub homopolymers_ge6_per_100kbp: f64,
    /// Kept contig lengths sorted descending (used for cumulative curves and NGx).
    pub sorted_lengths: Vec<usize>,
}

/// Computes exact `(Nx, Lx)` from descending-sorted lengths and a denominator `target_total`.
///
/// Uses 128-bit integer comparison (`cum * 100 >= target_total * x`) to eliminate floating-point drift.
pub fn compute_nx_lx(sorted_desc: &[usize], target_total: u64, x: usize) -> (usize, usize) {
    if sorted_desc.is_empty() || target_total == 0 {
        return (0, 0);
    }
    if x == 0 {
        return (sorted_desc[0], 1);
    }
    let rhs = (target_total as u128) * (x as u128);
    let mut cum: u128 = 0;
    for (idx, &len) in sorted_desc.iter().enumerate() {
        cum += len as u128;
        if cum * 100 >= rhs {
            return (len, idx + 1);
        }
    }
    (0, 0)
}

/// Computes Heng Li's area under the Nx curve: `sum(L_i^2) / sum(L_i)`.
pub fn compute_aun(lengths: &[usize]) -> f64 {
    let mut total: u128 = 0;
    let mut sum_sq: u128 = 0;
    for &len in lengths {
        let l = len as u128;
        total += l;
        sum_sq += l * l;
    }
    if total == 0 {
        0.0
    } else {
        (sum_sq as f64) / (total as f64)
    }
}

/// Computes the exact 101-point Nx curve (`x = 0..=100`).
pub fn compute_nx_curve(sorted_desc: &[usize], total: u64) -> Vec<usize> {
    let mut curve = vec![0usize; 101];
    if sorted_desc.is_empty() || total == 0 {
        return curve;
    }
    curve[0] = sorted_desc[0];
    let mut idx = 0usize;
    let mut cum: u128 = 0;
    for x in 1..=100 {
        let rhs = (total as u128) * (x as u128);
        while idx < sorted_desc.len() && cum * 100 < rhs {
            cum += sorted_desc[idx] as u128;
            idx += 1;
        }
        if cum * 100 >= rhs && idx > 0 {
            curve[x] = sorted_desc[idx - 1];
        }
    }
    curve
}

/// Lookup table encoding ASCII base classes:
/// `0 = A, 1 = C, 2 = G, 3 = T/U, 4 = N, 5 = other`.
const BASE_CLASS: [u8; 256] = {
    let mut t = [5u8; 256];
    t[b'A' as usize] = 0;
    t[b'a' as usize] = 0;
    t[b'C' as usize] = 1;
    t[b'c' as usize] = 1;
    t[b'G' as usize] = 2;
    t[b'g' as usize] = 2;
    t[b'T' as usize] = 3;
    t[b't' as usize] = 3;
    t[b'U' as usize] = 3;
    t[b'u' as usize] = 3;
    t[b'N' as usize] = 4;
    t[b'n' as usize] = 4;
    t
};

/// Streaming reference-free statistics computation from a FASTA[.gz] file.
///
/// When `keep_records` is true, kept contigs (`len >= min_contig`) are returned for reference alignment.
pub fn compute_ref_free_from_file<P: AsRef<Path>>(
    path: P,
    label: &str,
    min_contig: usize,
    keep_records: bool,
) -> io::Result<(RefFreeStats, Vec<FastaRecord>)> {
    let reader = open_buf_read(path)?;
    let mut fr = FastaReader::new(reader);

    let mut acc = StatsAccumulator::new(label.to_string(), min_contig);
    let mut kept_records = Vec::new();

    if keep_records {
        while let Some(rec) = fr.next_record()? {
            if acc.add_record(&rec.name, &rec.desc, &rec.seq) {
                kept_records.push(rec);
            }
        }
    } else {
        let mut rec = FastaRecord {
            name: String::new(),
            desc: String::new(),
            seq: Vec::with_capacity(64 * 1024),
        };
        while fr.next_record_into(&mut rec)? {
            acc.add_record(&rec.name, &rec.desc, &rec.seq);
        }
    }

    Ok((acc.finish(), kept_records))
}

/// Computes reference-free statistics directly from in-memory FASTA records.
pub fn compute_ref_free_from_records(
    records: &[FastaRecord],
    label: &str,
    min_contig: usize,
) -> RefFreeStats {
    let mut acc = StatsAccumulator::new(label.to_string(), min_contig);
    for rec in records {
        acc.add_record(&rec.name, &rec.desc, &rec.seq);
    }
    acc.finish()
}

struct StatsAccumulator {
    label: String,
    min_contig: usize,
    contigs_ge: [usize; 7],
    length_ge: [u64; 7],
    kept_lengths: Vec<usize>,
    total_length: u64,
    gc_bases: u64,
    acgt_bases: u64,
    n_count: u64,
    gc_hist_contigs: [usize; 20],
    gc_hist_bases: [u64; 20],
    circular_header_contigs: usize,
    circular_overlap_contigs: usize,
    homopolymer_runs_ge6: u64,
    homopolymer_runs_ge10: u64,
    max_homopolymer_len: usize,
}

impl StatsAccumulator {
    fn new(label: String, min_contig: usize) -> Self {
        Self {
            label,
            min_contig,
            contigs_ge: [0; 7],
            length_ge: [0; 7],
            kept_lengths: Vec::new(),
            total_length: 0,
            gc_bases: 0,
            acgt_bases: 0,
            n_count: 0,
            gc_hist_contigs: [0; 20],
            gc_hist_bases: [0; 20],
            circular_header_contigs: 0,
            circular_overlap_contigs: 0,
            homopolymer_runs_ge6: 0,
            homopolymer_runs_ge10: 0,
            max_homopolymer_len: 0,
        }
    }

    fn add_record(&mut self, name: &str, desc: &str, seq: &[u8]) -> bool {
        let len = seq.len();
        for (i, &thr) in LENGTH_THRESHOLDS.iter().enumerate() {
            if len >= thr {
                self.contigs_ge[i] += 1;
                self.length_ge[i] += len as u64;
            }
        }
        if len < self.min_contig {
            return false;
        }

        self.kept_lengths.push(len);
        self.total_length += len as u64;

        let mut c_gc: u64 = 0;
        let mut c_acgt: u64 = 0;
        let mut c_n: u64 = 0;

        let mut prev_cls: u8 = 5;
        let mut run_len: usize = 0;

        for &b in seq {
            let cls = BASE_CLASS[b as usize];
            if cls < 4 {
                c_acgt += 1;
                if cls == 1 || cls == 2 {
                    c_gc += 1;
                }
                if cls == prev_cls {
                    run_len += 1;
                } else {
                    if run_len >= 6 {
                        self.record_run(run_len);
                    }
                    prev_cls = cls;
                    run_len = 1;
                }
            } else {
                if cls == 4 {
                    c_n += 1;
                }
                if run_len >= 6 {
                    self.record_run(run_len);
                }
                prev_cls = 5;
                run_len = 0;
            }
        }
        if run_len >= 6 {
            self.record_run(run_len);
        }

        self.gc_bases += c_gc;
        self.acgt_bases += c_acgt;
        self.n_count += c_n;

        if c_acgt > 0 {
            let gc_frac = (c_gc as f64) / (c_acgt as f64);
            let bin = ((gc_frac * 20.0).floor() as usize).min(19);
            self.gc_hist_contigs[bin] += 1;
            self.gc_hist_bases[bin] += len as u64;
        }

        if has_circular_header(name, desc) {
            self.circular_header_contigs += 1;
        }
        if has_terminal_overlap(seq) {
            self.circular_overlap_contigs += 1;
        }

        true
    }

    #[inline(always)]
    fn record_run(&mut self, run_len: usize) {
        if run_len >= 6 {
            self.homopolymer_runs_ge6 += 1;
            if run_len >= 10 {
                self.homopolymer_runs_ge10 += 1;
            }
            if run_len > self.max_homopolymer_len {
                self.max_homopolymer_len = run_len;
            }
        }
    }

    fn finish(mut self) -> RefFreeStats {
        self.kept_lengths.sort_unstable_by(|a, b| b.cmp(a));
        let num_contigs = self.kept_lengths.len();
        let largest_contig = self.kept_lengths.first().copied().unwrap_or(0);
        let gc_percent = if self.acgt_bases > 0 {
            100.0 * (self.gc_bases as f64) / (self.acgt_bases as f64)
        } else {
            0.0
        };
        let (n50, l50) = compute_nx_lx(&self.kept_lengths, self.total_length, 50);
        let (n75, l75) = compute_nx_lx(&self.kept_lengths, self.total_length, 75);
        let (n90, l90) = compute_nx_lx(&self.kept_lengths, self.total_length, 90);
        let aun = compute_aun(&self.kept_lengths);
        let ns_per_100kbp = if self.total_length > 0 {
            100_000.0 * (self.n_count as f64) / (self.total_length as f64)
        } else {
            0.0
        };
        let homopolymers_ge6_per_100kbp = if self.total_length > 0 {
            100_000.0 * (self.homopolymer_runs_ge6 as f64) / (self.total_length as f64)
        } else {
            0.0
        };
        let nx_curve = compute_nx_curve(&self.kept_lengths, self.total_length);

        RefFreeStats {
            label: self.label,
            min_contig: self.min_contig,
            contigs_ge: self.contigs_ge,
            length_ge: self.length_ge,
            num_contigs,
            total_length: self.total_length,
            largest_contig,
            gc_percent,
            n50,
            n75,
            n90,
            aun,
            l50,
            l75,
            l90,
            n_count: self.n_count,
            ns_per_100kbp,
            nx_curve,
            gc_hist_contigs: self.gc_hist_contigs,
            gc_hist_bases: self.gc_hist_bases,
            circular_header_contigs: self.circular_header_contigs,
            circular_overlap_contigs: self.circular_overlap_contigs,
            homopolymer_runs_ge6: self.homopolymer_runs_ge6,
            homopolymer_runs_ge10: self.homopolymer_runs_ge10,
            max_homopolymer_len: self.max_homopolymer_len,
            homopolymers_ge6_per_100kbp,
            sorted_lengths: self.kept_lengths,
        }
    }
}

fn has_circular_header(name: &str, desc: &str) -> bool {
    let check = |s: &str| {
        let lower = s.to_ascii_lowercase();
        lower.contains("circular=true")
            || lower.contains("circular=yes")
            || lower.contains("circular=y")
            || lower.contains("topology=circular")
            || lower.contains("circ=true")
            || lower.contains("[circular]")
            || lower.ends_with("_circular")
    };
    check(name) || check(desc)
}

/// Checks whether a contig `>= 2000 bp` ends with a 64 bp suffix repeating inside its prefix.
fn has_terminal_overlap(seq: &[u8]) -> bool {
    const SEED_LEN: usize = 64;
    if seq.len() < 2000 {
        return false;
    }
    let suffix = &seq[seq.len() - SEED_LEN..];
    if suffix.iter().all(|&b| b == b'N' || b == b'n') {
        return false;
    }
    let search_end = (seq.len() / 4).min(5000);
    if search_end < SEED_LEN {
        return false;
    }
    let prefix = &seq[..search_end];
    let s0 = suffix[0] | 0x20;
    let s1 = suffix[1] | 0x20;
    let s2 = suffix[2] | 0x20;
    let s3 = suffix[3] | 0x20;
    let limit = search_end - SEED_LEN;
    for i in 0..=limit {
        if (prefix[i] | 0x20) == s0
            && (prefix[i + 1] | 0x20) == s1
            && (prefix[i + 2] | 0x20) == s2
            && (prefix[i + 3] | 0x20) == s3
            && prefix[i..i + SEED_LEN].eq_ignore_ascii_case(suffix)
        {
            return true;
        }
    }
    false
}
