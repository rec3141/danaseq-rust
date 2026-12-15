//! Strand-invariant, length-invariant genomic feature extraction for eukaryotic and organelle screening.
//! Combines fast 6-frame prokaryotic ORF structure (Whokaryote signals) with k-mer/complexity profiles (Tiara signals).

use crate::prok_structure::{
    analyze_prok_structure, score_upstream_rbs_detailed, ProkStructure, SelectedOrfSummary,
};

pub const NUM_FEATURES: usize = 218;

// Feature index constants used by the biophysical organelle detector and TSV reporter.
pub const IDX_CODING_DENSITY_300: usize = 0;
pub const IDX_STOP_TGA_FRAC: usize = 22;
pub const IDX_GC: usize = 31;
pub const IDX_ENTROPY_4MER: usize = 35;
pub const IDX_HOMOPOLYMER_5: usize = 36;
pub const NUM_UNIVERSAL_FEATURES: usize = 50;

#[cfg(test)]
pub const IDX_SAME_STRAND_RATIO: usize = 15;
#[cfg(test)]
pub const IDX_RBS_SD_RATIO: usize = 17;

#[allow(dead_code)]
pub const FEATURE_NAMES: [&str; 40] = [
    "coding_density_300",
    "coding_density_450",
    "coding_density_600",
    "coding_density_900",
    "orf_density_per_kb",
    "mean_orf_kb",
    "median_orf_kb",
    "orf_len_std_kb",
    "max_orf_kb_cap",
    "intergenic_mean_kb",
    "intergenic_std_kb",
    "intergenic_q1_kb",
    "intergenic_median_kb",
    "intergenic_q3_kb",
    "operon_gap_frac",
    "same_strand_ratio",
    "strand_run_mean",
    "rbs_sd_ratio",
    "rbs_purine_excess",
    "kozak_atg_ratio",
    "alt_start_ratio",
    "stop_density_per_kb",
    "stop_tga_frac",
    "stop_frame_asym",
    "orf_gc1",
    "orf_gc2",
    "orf_gc3",
    "gc1_minus_gc2",
    "gc3_minus_gc2",
    "period3_autocorr",
    "dft_period3_power",
    "gc",
    "gc_skew_abs",
    "at_skew_abs",
    "entropy_3mer",
    "entropy_4mer",
    "homopolymer_5_frac",
    "homopolymer_7_frac",
    "dinuc_repeat_frac",
    "local_gc_std",
];

#[derive(Debug, Clone)]
pub struct ContigFeatures {
    pub values: [f64; NUM_FEATURES],
    #[cfg(test)]
    pub coding_density: f64,
    pub mean_orf_bp: f64,
    pub gc: f64,
    pub length: usize,
    pub valid_bases: usize,
    pub prok_structure: ProkStructure,
}

#[derive(Debug, Clone, Copy)]
struct CandidateOrf {
    start: usize,
    end: usize,
    strand: i8, // +1 forward, -1 reverse
    weight: f64,
    has_internal_start: bool,
    has_sd_rbs: bool,
    has_sd5: bool,
    rbs_purine_frac: f64,
    is_atg: bool,
    has_kozak: bool,
    is_alt_start: bool,
    gc1_count: u32,
    gc2_count: u32,
    gc3_count: u32,
    codons: u32,
}

/// Precomputed canonical k-mer index tables (reverse-complement merged).
pub struct KmerTables {
    pub k2_map: [u8; 16],
    pub k3_map: [u8; 64],
    pub k4_map: [u8; 256],
    pub k2_is_pal: [bool; 10],
    pub k2_bases: [(u8, u8); 10],
}

impl KmerTables {
    pub fn build() -> Self {
        let mut k2_map = [0u8; 16];
        let mut k2_is_pal = [false; 10];
        let mut k2_bases = [(0u8, 0u8); 10];
        let mut idx = 0u8;
        let mut seen2 = [255u8; 16];
        for code in 0usize..16 {
            let rc = revcomp_kmer(code, 2);
            let canon = code.min(rc);
            if seen2[canon] == 255 {
                seen2[canon] = idx;
                k2_is_pal[idx as usize] = code == rc;
                k2_bases[idx as usize] = (((canon >> 2) & 3) as u8, (canon & 3) as u8);
                idx += 1;
            }
            k2_map[code] = seen2[canon];
        }
        debug_assert_eq!(idx, 10);

        let mut k3_map = [0u8; 64];
        let mut seen3 = [255u8; 64];
        let mut idx3 = 0u8;
        for code in 0usize..64 {
            let rc = revcomp_kmer(code, 3);
            let canon = code.min(rc);
            if seen3[canon] == 255 {
                seen3[canon] = idx3;
                idx3 += 1;
            }
            k3_map[code] = seen3[canon];
        }
        debug_assert_eq!(idx3, 32);

        let mut k4_map = [0u8; 256];
        let mut seen4 = [255u8; 256];
        let mut idx4 = 0u8;
        for code in 0usize..256 {
            let rc = revcomp_kmer(code, 4);
            let canon = code.min(rc);
            if seen4[canon] == 255 {
                seen4[canon] = idx4;
                idx4 += 1;
            }
            k4_map[code] = seen4[canon];
        }
        debug_assert_eq!(idx4, 136);

        Self {
            k2_map,
            k3_map,
            k4_map,
            k2_is_pal,
            k2_bases,
        }
    }
}

#[inline]
fn revcomp_kmer(mut code: usize, k: usize) -> usize {
    let mut rc = 0usize;
    for _ in 0..k {
        let b = code & 3;
        rc = (rc << 2) | (3 - b);
        code >>= 2;
    }
    rc
}

#[inline]
fn encode_base(b: u8) -> u8 {
    match b {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' => 3,
        _ => 4,
    }
}

#[inline]
fn is_stop_codon(b0: u8, b1: u8, b2: u8) -> bool {
    // TAA (3,0,0), TAG (3,0,2), TGA (3,2,0)
    b0 == 3 && ((b1 == 0 && (b2 == 0 || b2 == 2)) || (b1 == 2 && b2 == 0))
}

#[inline]
fn is_tga_codon(b0: u8, b1: u8, b2: u8) -> bool {
    b0 == 3 && b1 == 2 && b2 == 0
}

#[inline]
fn start_codon_kind(b0: u8, b1: u8, b2: u8) -> u8 {
    // Returns 1 for ATG, 2 for GTG, 3 for TTG, 0 otherwise.
    if b1 == 3 && b2 == 2 {
        match b0 {
            0 => 1, // ATG
            2 => 2, // GTG
            3 => 3, // TTG
            _ => 0,
        }
    } else {
        0
    }
}

/// Evaluates eukaryotic Kozak initiation context around an ATG start codon (-3 purine + +4 G or yeast -3..-1 A-rich).
#[inline]
fn has_kozak_context(bases: &[u8], start_pos: usize) -> bool {
    if start_pos < 3 || start_pos + 3 >= bases.len() {
        return false;
    }
    let m3 = bases[start_pos - 3];
    let m2 = bases[start_pos - 2];
    let m1 = bases[start_pos - 1];
    let p4 = bases[start_pos + 3];
    let purine_m3 = m3 == 0 || m3 == 2;
    let classic_kozak = purine_m3 && p4 == 2;
    let yeast_kozak = m3 == 0 && ((m2 == 0) as u8 + (m1 == 0) as u8 >= 1);
    classic_kozak || yeast_kozak
}

fn scan_strand_orfs(
    bases: &[u8],
    strand: i8,
    min_orf_bp: usize,
    out: &mut Vec<CandidateOrf>,
    total_stops: &mut u64,
    total_tga: &mut u64,
    frame_asym_acc: &mut f64,
    frame_asym_cnt: &mut u32,
) {
    let n = bases.len();
    if n < 3 {
        return;
    }

    // Track per-1kb-window stop counts across the 3 reading frames for frame asymmetry.
    let win_bp = 1000usize;
    let n_wins = (n / win_bp).max(1);
    let mut win_stops = vec![[0u32; 3]; n_wins];

    for frame in 0..3 {
        let mut span_start = frame;
        let mut is_contig_5prime = true;
        let mut pos = frame;

        while pos + 3 <= n {
            let b0 = bases[pos];
            let b1 = bases[pos + 1];
            let b2 = bases[pos + 2];
            let stop = b0 < 4 && b1 < 4 && b2 < 4 && is_stop_codon(b0, b1, b2);
            if stop {
                *total_stops += 1;
                if is_tga_codon(b0, b1, b2) {
                    *total_tga += 1;
                }
                let wi = (pos / win_bp).min(n_wins - 1);
                win_stops[wi][frame] += 1;

                let span_end = pos + 3;
                if span_end - span_start >= min_orf_bp {
                    emit_best_orf_in_span(
                        bases,
                        span_start,
                        span_end,
                        is_contig_5prime,
                        strand,
                        min_orf_bp,
                        out,
                    );
                }
                span_start = span_end;
                is_contig_5prime = false;
            }
            pos += 3;
        }

        // Handle 3'-partial ORF reaching contig end.
        let span_end = frame + ((n - frame) / 3) * 3;
        if span_end > span_start && span_end - span_start >= min_orf_bp {
            emit_best_orf_in_span(
                bases,
                span_start,
                span_end,
                is_contig_5prime,
                strand,
                min_orf_bp,
                out,
            );
        }
    }

    for ws in &win_stops {
        let mn = ws[0].min(ws[1]).min(ws[2]) as f64;
        let mx = ws[0].max(ws[1]).max(ws[2]) as f64;
        let mean = (ws[0] + ws[1] + ws[2]) as f64 / 3.0;
        *frame_asym_acc += (mx - mn) / (mean + 1.0);
        *frame_asym_cnt += 1;
    }
}

fn emit_best_orf_in_span(
    bases: &[u8],
    span_start: usize,
    span_end: usize,
    allow_5prime_partial: bool,
    strand: i8,
    min_orf_bp: usize,
    out: &mut Vec<CandidateOrf>,
) {
    let n = bases.len();
    let mut best_start: Option<usize> = None;
    let mut best_score = f64::NEG_INFINITY;
    let mut best_has_internal = false;
    let mut best_sd = false;
    let mut best_sd5 = false;
    let mut best_pur = 0.5;
    let mut best_atg = false;
    let mut best_kozak = false;
    let mut best_alt = false;

    if allow_5prime_partial {
        let len = span_end - span_start;
        if len >= min_orf_bp {
            // Mild penalty compared to a confirmed internal start with RBS.
            best_start = Some(span_start);
            best_score = len as f64 - 15.0;
        }
    }

    // Scan internal candidate starts in the first 75% of the span where remaining length >= min_orf_bp.
    let mut p = span_start;
    while p + min_orf_bp <= span_end {
        let b0 = bases[p];
        let b1 = bases[p + 1];
        let b2 = bases[p + 2];
        let sk = start_codon_kind(b0, b1, b2);
        if sk != 0 {
            let len = span_end - p;
            let (rbs_bonus, strong_sd, strong_sd5, pur_frac) = score_upstream_rbs_detailed(bases, p);
            let start_bonus = match sk {
                1 => 35.0,
                2 => 15.0,
                _ => 5.0,
            };
            let score = len as f64 + rbs_bonus + start_bonus;
            if score > best_score {
                best_score = score;
                best_start = Some(p);
                best_has_internal = true;
                best_sd = strong_sd;
                best_sd5 = strong_sd5;
                best_pur = pur_frac;
                best_atg = sk == 1;
                best_kozak = sk == 1 && has_kozak_context(bases, p);
                best_alt = sk == 2 || sk == 3;
            }
        }
        p += 3;
    }

    let start = match best_start {
        Some(s) => s,
        None => return,
    };

    // Compute codon-position GC counts and coding-frame bonus.
    let mut gc1 = 0u32;
    let mut gc2 = 0u32;
    let mut gc3 = 0u32;
    let mut codons = 0u32;
    let mut cpos = start;
    while cpos + 3 <= span_end {
        let b0 = bases[cpos];
        let b1 = bases[cpos + 1];
        let b2 = bases[cpos + 2];
        if b0 < 4 && b1 < 4 && b2 < 4 {
            codons += 1;
            if b0 == 1 || b0 == 2 {
                gc1 += 1;
            }
            if b1 == 1 || b1 == 2 {
                gc2 += 1;
            }
            if b2 == 1 || b2 == 2 {
                gc3 += 1;
            }
        }
        cpos += 3;
    }

    if codons == 0 {
        return;
    }

    let gc1_f = gc1 as f64 / codons as f64;
    let gc2_f = gc2 as f64 / codons as f64;
    // Universal RNY rule: coding ORFs exhibit GC1 > GC2 across bacterial and archaeal GC ranges.
    let frame_mult = 1.0 + 0.35 * (gc1_f - gc2_f).clamp(-0.30, 0.40);
    let weight = best_score.max(1.0) * frame_mult;

    let (fwd_start, fwd_end) = if strand > 0 {
        (start, span_end)
    } else {
        (n - span_end, n - start)
    };

    out.push(CandidateOrf {
        start: fwd_start,
        end: fwd_end,
        strand,
        weight,
        has_internal_start: best_has_internal,
        has_sd_rbs: best_sd,
        has_sd5: best_sd5,
        rbs_purine_frac: best_pur,
        is_atg: best_atg,
        has_kozak: best_kozak,
        is_alt_start: best_alt,
        gc1_count: gc1,
        gc2_count: gc2,
        gc3_count: gc3,
        codons,
    });
}

/// Weighted interval scheduling allowing small prokaryotic gene overlaps up to `max_overlap` bp.
fn select_non_overlapping_orfs(mut candidates: Vec<CandidateOrf>, max_overlap: usize) -> Vec<CandidateOrf> {
    if candidates.is_empty() {
        return candidates;
    }
    // Sort deterministically by end coordinate, then start, then weight.
    candidates.sort_by(|a, b| {
        a.end
            .cmp(&b.end)
            .then(a.start.cmp(&b.start))
            .then(
                b.weight
                    .partial_cmp(&a.weight)
                    .unwrap_or(std::cmp::Ordering::Equal),
            )
    });

    let m = candidates.len();
    let mut dp = vec![0.0f64; m + 1];
    let mut take = vec![false; m];
    let mut pred = vec![0usize; m];

    for i in 0..m {
        let s_i = candidates[i].start;
        let e_i = candidates[i].end;
        // Latest candidate j < i whose end <= s_i + max_overlap and end <= e_i - 120.
        let limit_end = (s_i + max_overlap).min(e_i.saturating_sub(120));
        // Binary search for count of candidates in 0..i with end <= limit_end.
        let mut lo = 0usize;
        let mut hi = i;
        while lo < hi {
            let mid = (lo + hi) / 2;
            if candidates[mid].end <= limit_end {
                lo = mid + 1;
            } else {
                hi = mid;
            }
        }
        // Step back if candidate lo-1 encloses or starts at/after s_i.
        let mut p_idx = lo;
        while p_idx > 0 && candidates[p_idx - 1].start >= s_i {
            p_idx -= 1;
        }
        pred[i] = p_idx;

        let include_w = candidates[i].weight + dp[p_idx];
        let exclude_w = dp[i];
        if include_w > exclude_w {
            dp[i + 1] = include_w;
            take[i] = true;
        } else {
            dp[i + 1] = exclude_w;
        }
    }

    let mut selected = Vec::new();
    let mut cur = m;
    while cur > 0 {
        if take[cur - 1] {
            selected.push(candidates[cur - 1]);
            cur = pred[cur - 1];
        } else {
            cur -= 1;
        }
    }
    selected.reverse();
    selected
}

fn quantile_sorted(sorted: &[f64], q: f64) -> f64 {
    if sorted.is_empty() {
        return 0.0;
    }
    let idx = (q * (sorted.len() - 1) as f64).clamp(0.0, (sorted.len() - 1) as f64);
    let lo = idx.floor() as usize;
    let hi = idx.ceil() as usize;
    let frac = idx - lo as f64;
    sorted[lo] * (1.0 - frac) + sorted[hi] * frac
}

/// Computes local GC std dev using symmetric window placement from both ends for strand invariance.
fn symmetric_local_gc_std(bases: &[u8]) -> f64 {
    let n = bases.len();
    let win = 1000usize;
    if n < win * 2 {
        return 0.0;
    }
    let calc_std = |start_offset: usize| -> f64 {
        let mut vals = Vec::new();
        let mut i = start_offset;
        while i + win <= n {
            let mut gc = 0u32;
            let mut valid = 0u32;
            for &b in &bases[i..i + win] {
                if b < 4 {
                    valid += 1;
                    if b == 1 || b == 2 {
                        gc += 1;
                    }
                }
            }
            if valid >= 100 {
                vals.push(gc as f64 / valid as f64);
            }
            i += win;
        }
        if vals.len() < 2 {
            return 0.0;
        }
        let mean = vals.iter().sum::<f64>() / vals.len() as f64;
        let var = vals.iter().map(|v| (v - mean) * (v - mean)).sum::<f64>() / vals.len() as f64;
        var.sqrt()
    };
    let rem = n % win;
    0.5 * (calc_std(0) + calc_std(rem))
}

/// Computes exact 1/3-frequency DFT power averaged over 300 bp windows (symmetrized from both ends).
fn symmetric_dft_period3(bases: &[u8]) -> f64 {
    let n = bases.len();
    let win = 300usize;
    if n < win {
        return 0.0;
    }
    let calc_power = |start_offset: usize| -> f64 {
        let mut sum_p = 0.0f64;
        let mut cnt = 0u32;
        let mut i = start_offset;
        while i + win <= n {
            let mut c = [[0u32; 3]; 4];
            let mut valid = 0u32;
            for (k, &b) in bases[i..i + win].iter().enumerate() {
                if b < 4 {
                    c[b as usize][k % 3] += 1;
                    valid += 1;
                }
            }
            if valid >= 150 {
                // |c0 + c1*w + c2*w^2|^2 = c0^2 + c1^2 + c2^2 - c0*c1 - c1*c2 - c0*c2
                let mut p = 0.0f64;
                for row in &c {
                    let (a, b, d) = (row[0] as f64, row[1] as f64, row[2] as f64);
                    p += a * a + b * b + d * d - a * b - b * d - a * d;
                }
                sum_p += p / (valid as f64);
                cnt += 1;
            }
            i += win;
        }
        if cnt > 0 {
            sum_p / cnt as f64
        } else {
            0.0
        }
    };
    let rem = n % win;
    0.5 * (calc_power(0) + calc_power(rem))
}

/// Extracts all 218 strand-invariant, length-invariant features for a single contig.
pub fn extract_features(seq: &[u8], tables: &KmerTables) -> ContigFeatures {
    let n = seq.len();
    let mut bases = Vec::with_capacity(n);
    let mut rc_bases = vec![4u8; n];
    let mut base_cnt = [0u64; 4];

    for (i, &ch) in seq.iter().enumerate() {
        let b = encode_base(ch);
        bases.push(b);
        if b < 4 {
            base_cnt[b as usize] += 1;
            rc_bases[n - 1 - i] = 3 - b;
        }
    }

    let raw_valid_bases = base_cnt[0] + base_cnt[1] + base_cnt[2] + base_cnt[3];
    let valid_bases = raw_valid_bases.max(1);
    let gc = (base_cnt[1] + base_cnt[2]) as f64 / valid_bases as f64;
    let gc_sum = (base_cnt[1] + base_cnt[2]).max(1) as f64;
    let at_sum = (base_cnt[0] + base_cnt[3]).max(1) as f64;
    let gc_skew_abs = (base_cnt[2] as f64 - base_cnt[1] as f64).abs() / gc_sum;
    let at_skew_abs = (base_cnt[0] as f64 - base_cnt[3] as f64).abs() / at_sum;

    // Single pass for canonical 2-mers, 3-mers, 4-mers, lag 1..5 autocorrelation, homopolymers, dinuc repeats.
    let mut c2 = [0u64; 10];
    let mut c3 = [0u64; 32];
    let mut c4 = [0u64; 136];
    let mut tot2 = 0u64;
    let mut tot3 = 0u64;
    let mut tot4 = 0u64;

    let mut lag_match = [0u64; 6];
    let mut lag_total = [0u64; 6];

    let mut homo5_bases = 0u64;
    let mut homo7_bases = 0u64;
    let mut run_len = 0usize;
    let mut prev_b = 4u8;

    let mut dinuc_rep_bases = 0u64;
    let mut dinuc_run = 0usize;

    let mut rolling = 0usize;
    let mut valid_streak = 0usize;

    for i in 0..n {
        let b = bases[i];
        if b < 4 {
            rolling = ((rolling << 2) | (b as usize)) & 0xFF;
            valid_streak += 1;
            if valid_streak >= 2 {
                c2[tables.k2_map[rolling & 0x0F] as usize] += 1;
                tot2 += 1;
            }
            if valid_streak >= 3 {
                c3[tables.k3_map[rolling & 0x3F] as usize] += 1;
                tot3 += 1;
            }
            if valid_streak >= 4 {
                c4[tables.k4_map[rolling & 0xFF] as usize] += 1;
                tot4 += 1;
            }

            // Homopolymer tracking.
            if b == prev_b {
                run_len += 1;
            } else {
                if run_len >= 5 {
                    homo5_bases += run_len as u64;
                }
                if run_len >= 7 {
                    homo7_bases += run_len as u64;
                }
                run_len = 1;
                prev_b = b;
            }

            // Dinucleotide tandem repeat tracking (e.g. ATATATAT with a != b).
            if i >= 2 && bases[i - 2] == b && bases[i - 1] < 4 && bases[i - 1] != b {
                if dinuc_run == 0 {
                    dinuc_run = 3;
                } else {
                    dinuc_run += 1;
                }
            } else {
                if dinuc_run >= 8 {
                    dinuc_rep_bases += dinuc_run as u64;
                }
                dinuc_run = 0;
            }

            // Autocorrelation lags 1..5.
            for lag in 1..=5 {
                if i >= lag && bases[i - lag] < 4 {
                    lag_total[lag] += 1;
                    if bases[i - lag] == b {
                        lag_match[lag] += 1;
                    }
                }
            }
        } else {
            valid_streak = 0;
            rolling = 0;
            if run_len >= 5 {
                homo5_bases += run_len as u64;
            }
            if run_len >= 7 {
                homo7_bases += run_len as u64;
            }
            run_len = 0;
            prev_b = 4;
            if dinuc_run >= 8 {
                dinuc_rep_bases += dinuc_run as u64;
            }
            dinuc_run = 0;
        }
    }
    if run_len >= 5 {
        homo5_bases += run_len as u64;
    }
    if run_len >= 7 {
        homo7_bases += run_len as u64;
    }
    if dinuc_run >= 8 {
        dinuc_rep_bases += dinuc_run as u64;
    }

    let lag_rate = |l: usize| -> f64 {
        if lag_total[l] > 0 {
            lag_match[l] as f64 / lag_total[l] as f64
        } else {
            0.25
        }
    };
    let period3_autocorr =
        lag_rate(3) - 0.25 * (lag_rate(1) + lag_rate(2) + lag_rate(4) + lag_rate(5));

    // Normalized Shannon entropies for 3-mers and 4-mers.
    let mut ent3 = 0.0f64;
    let t3f = (tot3.max(1)) as f64;
    for &cnt in &c3 {
        if cnt > 0 {
            let p = cnt as f64 / t3f;
            ent3 -= p * p.ln();
        }
    }
    ent3 /= (32.0f64).ln();

    let mut ent4 = 0.0f64;
    let t4f = (tot4.max(1)) as f64;
    for &cnt in &c4 {
        if cnt > 0 {
            let p = cnt as f64 / t4f;
            ent4 -= p * p.ln();
        }
    }
    ent4 /= (136.0f64).ln();

    // 6-frame prokaryotic ORF finding on forward and reverse complement strands.
    let mut candidates = Vec::new();
    let mut total_stops = 0u64;
    let mut total_tga = 0u64;
    let mut frame_asym_acc = 0.0f64;
    let mut frame_asym_cnt = 0u32;

    scan_strand_orfs(
        &bases,
        1,
        300,
        &mut candidates,
        &mut total_stops,
        &mut total_tga,
        &mut frame_asym_acc,
        &mut frame_asym_cnt,
    );
    scan_strand_orfs(
        &rc_bases,
        -1,
        300,
        &mut candidates,
        &mut total_stops,
        &mut total_tga,
        &mut frame_asym_acc,
        &mut frame_asym_cnt,
    );

    let selected = select_non_overlapping_orfs(candidates, 60);

    // Compute covered bases for >=300, >=450, >=600, >=900 bp thresholds (handling small overlaps accurately).
    let covered_frac = |min_bp: usize| -> f64 {
        let mut cov = 0usize;
        let mut cur_s = 0usize;
        let mut cur_e = 0usize;
        let mut active = false;
        for o in &selected {
            let len = o.end - o.start;
            if len < min_bp {
                continue;
            }
            if !active {
                cur_s = o.start;
                cur_e = o.end;
                active = true;
            } else if o.start <= cur_e {
                cur_e = cur_e.max(o.end);
            } else {
                cov += cur_e - cur_s;
                cur_s = o.start;
                cur_e = o.end;
            }
        }
        if active {
            cov += cur_e - cur_s;
        }
        cov as f64 / (n.max(1)) as f64
    };

    let coding_density_300 = covered_frac(300);
    let coding_density_450 = covered_frac(450);
    let coding_density_600 = covered_frac(600);
    let coding_density_900 = covered_frac(900);

    let n_orfs = selected.len();
    let orf_density_per_kb = n_orfs as f64 / (n.max(1) as f64 / 1000.0);

    let mut orf_lens: Vec<f64> = selected.iter().map(|o| (o.end - o.start) as f64).collect();
    orf_lens.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    let mean_orf_bp = if n_orfs > 0 {
        orf_lens.iter().sum::<f64>() / n_orfs as f64
    } else {
        0.0
    };
    let median_orf_bp = quantile_sorted(&orf_lens, 0.5);
    let max_orf_bp = orf_lens.last().copied().unwrap_or(0.0);
    let orf_len_std = if n_orfs > 1 {
        let var = orf_lens
            .iter()
            .map(|&l| (l - mean_orf_bp) * (l - mean_orf_bp))
            .sum::<f64>()
            / n_orfs as f64;
        var.sqrt()
    } else {
        0.0
    };

    // Intergenic distance and strand-switching statistics.
    let mut gaps = Vec::with_capacity(n_orfs.saturating_sub(1));
    let mut same_strand = 0usize;
    let mut operon_gaps = 0usize;
    let mut strand_runs = Vec::new();
    let mut cur_run = 0usize;

    for i in 0..n_orfs {
        if i == 0 {
            cur_run = 1;
        } else {
            let gap = selected[i].start as isize - selected[i - 1].end as isize;
            gaps.push((gap.max(-60) as f64).min(10_000.0));
            if selected[i].strand == selected[i - 1].strand {
                same_strand += 1;
                cur_run += 1;
                if (-60..=50).contains(&gap) {
                    operon_gaps += 1;
                }
            } else {
                strand_runs.push(cur_run as f64);
                cur_run = 1;
            }
        }
    }
    if cur_run > 0 {
        strand_runs.push(cur_run as f64);
    }

    let (ig_mean, ig_std, ig_q1, ig_med, ig_q3) = if !gaps.is_empty() {
        let m = gaps.iter().sum::<f64>() / gaps.len() as f64;
        let v = gaps.iter().map(|&g| (g - m) * (g - m)).sum::<f64>() / gaps.len() as f64;
        let mut sg = gaps.clone();
        sg.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
        (
            m / 1000.0,
            v.sqrt() / 1000.0,
            quantile_sorted(&sg, 0.25) / 1000.0,
            quantile_sorted(&sg, 0.50) / 1000.0,
            quantile_sorted(&sg, 0.75) / 1000.0,
        )
    } else {
        // Default large intergenic gap when contig has 0 or 1 ORF.
        let fallback = (n as f64 * (1.0 - coding_density_300)).min(10_000.0) / 1000.0;
        (fallback, 0.0, fallback, fallback, fallback)
    };

    let n_pairs = n_orfs.saturating_sub(1);
    let same_strand_ratio = if n_pairs > 0 {
        same_strand as f64 / n_pairs as f64
    } else {
        0.5
    };
    let operon_gap_frac = if n_pairs > 0 {
        operon_gaps as f64 / n_pairs as f64
    } else {
        0.0
    };
    let strand_run_mean = if !strand_runs.is_empty() {
        (strand_runs.iter().sum::<f64>() / strand_runs.len() as f64).min(20.0) / 20.0
    } else {
        0.05
    };

    // Start codon, Shine-Dalgarno RBS, Kozak, and codon-position GC statistics.
    let mut n_internal = 0u32;
    let mut n_sd = 0u32;
    let mut pur_sum = 0.0f64;
    let mut n_atg = 0u32;
    let mut n_kozak = 0u32;
    let mut n_alt = 0u32;
    let mut sum_gc1 = 0u64;
    let mut sum_gc2 = 0u64;
    let mut sum_gc3 = 0u64;
    let mut sum_codons = 0u64;

    for o in &selected {
        if o.has_internal_start {
            n_internal += 1;
            if o.has_sd_rbs {
                n_sd += 1;
            }
            pur_sum += o.rbs_purine_frac - 0.5;
            if o.is_atg {
                n_atg += 1;
                if o.has_kozak {
                    n_kozak += 1;
                }
            }
            if o.is_alt_start {
                n_alt += 1;
            }
        }
        sum_gc1 += o.gc1_count as u64;
        sum_gc2 += o.gc2_count as u64;
        sum_gc3 += o.gc3_count as u64;
        sum_codons += o.codons as u64;
    }

    let rbs_sd_ratio = if n_internal > 0 {
        n_sd as f64 / n_internal as f64
    } else {
        0.0
    };
    let rbs_purine_excess = if n_internal > 0 {
        pur_sum / n_internal as f64
    } else {
        0.0
    };
    let kozak_atg_ratio = if n_atg > 0 {
        n_kozak as f64 / n_atg as f64
    } else {
        0.0
    };
    let alt_start_ratio = if n_internal > 0 {
        n_alt as f64 / n_internal as f64
    } else {
        0.0
    };

    let (orf_gc1, orf_gc2, orf_gc3) = if sum_codons > 0 {
        let sc = sum_codons as f64;
        (
            sum_gc1 as f64 / sc,
            sum_gc2 as f64 / sc,
            sum_gc3 as f64 / sc,
        )
    } else {
        (gc, gc, gc)
    };

    let stop_density_per_kb = (total_stops as f64 / (n.max(1) as f64 / 1000.0)) / 100.0;
    let stop_tga_frac = if total_stops > 0 {
        total_tga as f64 / total_stops as f64
    } else {
        0.333
    };
    let stop_frame_asym = if frame_asym_cnt > 0 {
        frame_asym_acc / frame_asym_cnt as f64
    } else {
        0.0
    };

    let dft_period3_power = symmetric_dft_period3(&bases);
    let local_gc_std = symmetric_local_gc_std(&bases);

    let mut values = [0.0f64; NUM_FEATURES];
    values[0] = coding_density_300;
    values[1] = coding_density_450;
    values[2] = coding_density_600;
    values[3] = coding_density_900;
    values[4] = orf_density_per_kb;
    values[5] = mean_orf_bp / 1000.0;
    values[6] = median_orf_bp / 1000.0;
    values[7] = orf_len_std / 1000.0;
    values[8] = max_orf_bp.min(6000.0) / 1000.0;
    values[9] = ig_mean;
    values[10] = ig_std;
    values[11] = ig_q1;
    values[12] = ig_med;
    values[13] = ig_q3;
    values[14] = operon_gap_frac;
    values[15] = same_strand_ratio;
    values[16] = strand_run_mean;
    values[17] = rbs_sd_ratio;
    values[18] = rbs_purine_excess;
    values[19] = kozak_atg_ratio;
    values[20] = alt_start_ratio;
    values[21] = stop_density_per_kb;
    values[22] = stop_tga_frac;
    values[23] = stop_frame_asym;
    values[24] = orf_gc1;
    values[25] = orf_gc2;
    values[26] = orf_gc3;
    values[27] = orf_gc1 - orf_gc2;
    values[28] = orf_gc3 - orf_gc2;
    values[29] = period3_autocorr;
    values[30] = dft_period3_power;
    values[31] = gc;
    values[32] = gc_skew_abs;
    values[33] = at_skew_abs;
    values[34] = ent3;
    values[35] = ent4;
    values[36] = homo5_bases as f64 / valid_bases as f64;
    values[37] = homo7_bases as f64 / valid_bases as f64;
    values[38] = dinuc_rep_bases as f64 / valid_bases as f64;
    values[39] = local_gc_std;

    // 10 canonical dinucleotide O/E ratios (indices 40..50) under strand-symmetric dsDNA frequencies.
    let p_at = ((base_cnt[0] + base_cnt[3]) as f64 / (2.0 * valid_bases as f64)).max(1e-4);
    let p_cg = ((base_cnt[1] + base_cnt[2]) as f64 / (2.0 * valid_bases as f64)).max(1e-4);
    let base_prob = |b: u8| if b == 0 || b == 3 { p_at } else { p_cg };
    let t2f = (tot2.max(1)) as f64;
    for i in 0..10 {
        let (b0, b1) = tables.k2_bases[i];
        let mult = if tables.k2_is_pal[i] { 1.0 } else { 2.0 };
        let expected = mult * base_prob(b0) * base_prob(b1);
        let obs = c2[i] as f64 / t2f;
        values[40 + i] = (obs / expected.max(1e-6)).clamp(0.0, 5.0);
    }

    // 32 canonical 3-mer frequencies (indices 50..82), scaled around 1.0.
    for i in 0..32 {
        values[50 + i] = (c3[i] as f64 / t3f) * 32.0;
    }

    // 136 canonical 4-mer frequencies (indices 82..218), scaled around 1.0.
    for i in 0..136 {
        values[82 + i] = (c4[i] as f64 / t4f) * 136.0;
    }

    let orf_summaries: Vec<SelectedOrfSummary> = selected
        .iter()
        .map(|o| SelectedOrfSummary {
            start: o.start,
            end: o.end,
            strand: o.strand,
            has_internal_start: o.has_internal_start,
            has_sd4: o.has_sd_rbs,
            has_sd5: o.has_sd5,
            rbs_purine_frac: o.rbs_purine_frac,
            gc1_count: o.gc1_count,
            gc2_count: o.gc2_count,
            codons: o.codons,
        })
        .collect();
    let prok_structure = analyze_prok_structure(
        &bases,
        &rc_bases,
        gc,
        dft_period3_power,
        stop_tga_frac,
        &orf_summaries,
    );

    ContigFeatures {
        values,
        #[cfg(test)]
        coding_density: coding_density_300,
        mean_orf_bp,
        gc,
        length: n,
        valid_bases: raw_valid_bases as usize,
        prok_structure,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn revcomp(seq: &[u8]) -> Vec<u8> {
        seq.iter()
            .rev()
            .map(|&b| match b {
                b'A' => b'T',
                b'T' => b'A',
                b'C' => b'G',
                b'G' => b'C',
                _ => b'N',
            })
            .collect()
    }

    fn make_synthetic_prok_contig() -> Vec<u8> {
        // 4 same-strand bacterial genes (~900 bp each) with Shine-Dalgarno RBS and short 15 bp operon gaps.
        let mut seq = Vec::new();
        let codons: [&[u8; 3]; 12] = [
            b"GCG", b"CTG", b"GAA", b"AAA", b"ATC", b"CCG", b"GTG", b"ACC", b"GAT", b"TTC", b"GGC",
            b"CAG",
        ];
        for g in 0..4 {
            seq.extend_from_slice(b"TTTAAAGGAGGTTAAC");
            seq.extend_from_slice(b"ATG");
            for c in 0..300 {
                seq.extend_from_slice(codons[(c + g * 3) % codons.len()]);
            }
            seq.extend_from_slice(b"TAA");
        }
        seq
    }

    fn make_synthetic_euk_contig() -> Vec<u8> {
        // Intergenic/intronic AT-rich sequence with frequent stops, homopolymers, and short fragments.
        let mut seq = Vec::new();
        let mut state: u64 = 0x123456789ABCDEF;
        let lut = [b'A', b'C', b'G', b'T'];
        for i in 0..4000 {
            if i % 97 == 0 {
                seq.extend_from_slice(b"AAAAAAA");
            }
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            let r = (state >> 32) % 10;
            let base = if r < 3 {
                lut[0]
            } else if r < 6 {
                lut[3]
            } else if r < 8 {
                lut[1]
            } else {
                lut[2]
            };
            seq.push(base);
        }
        seq
    }

    #[test]
    fn reverse_complement_invariance() {
        let tables = KmerTables::build();
        let seq = make_synthetic_prok_contig();
        let rc = revcomp(&seq);
        let f1 = extract_features(&seq, &tables);
        let f2 = extract_features(&rc, &tables);
        for i in 0..NUM_FEATURES {
            let diff = (f1.values[i] - f2.values[i]).abs();
            assert!(
                diff < 1e-4,
                "feature {} mismatch on revcomp: {} vs {}",
                i,
                f1.values[i],
                f2.values[i]
            );
        }
    }

    #[test]
    fn prok_vs_euk_gene_structure_separation() {
        let tables = KmerTables::build();
        let prok = extract_features(&make_synthetic_prok_contig(), &tables);
        let euk = extract_features(&make_synthetic_euk_contig(), &tables);
        assert!(prok.coding_density > 0.90, "prok cd={}", prok.coding_density);
        assert!(euk.coding_density < 0.30, "euk cd={}", euk.coding_density);
        assert!(prok.values[IDX_RBS_SD_RATIO] > 0.90);
        assert!(prok.values[IDX_SAME_STRAND_RATIO] > 0.95);
        assert!(prok.values[27] > 0.10, "GC1-GC2 should be positive in coding prok");
    }
}
