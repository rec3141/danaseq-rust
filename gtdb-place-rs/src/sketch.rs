//! FracMinHash canonical DNA 31-mer sketching, dual protein (exact 6-mer + Murphy-10 8-mer)
//! sketching, fragment-debiased ANI/AF estimation, and calibrated AAI estimation.

use crate::io::FastaRecord;
use crate::orf::{aa_to_idx, aa_to_murphy10};

/// Fragment length in base pairs used for aligned-fraction (AF) and Poisson zero-truncation
/// debiasing of ANI.
pub const QUERY_FRAG_BP: usize = 20_000;

/// Fast bijective 64-bit SplitMix64 hash.
#[inline]
pub fn mix64(mut x: u64) -> u64 {
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^ (x >> 31)
}

/// Fast bijective 32-bit Murmur3 finalizer for amino-acid k-mer subsampling.
#[inline]
pub fn mix32(mut x: u32) -> u32 {
    x ^= x >> 16;
    x = x.wrapping_mul(0x7feb_352d);
    x ^= x >> 15;
    x = x.wrapping_mul(0x846c_a68b);
    x ^ (x >> 16)
}

#[inline]
fn dna_2bit(b: u8) -> Option<u64> {
    match b {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' => Some(3),
        _ => None,
    }
}

/// Reference DNA FracMinHash sketch (sorted, deduplicated hashes).
#[derive(Debug, Clone)]
pub struct DnaSketch {
    pub hashes: Vec<u64>,
    pub total_bp: u64,
}

/// Query DNA FracMinHash sketch retaining per-fragment provenance for ANI/AF decoupling.
#[derive(Debug, Clone)]
pub struct QueryDnaSketch {
    pub unique_hashes: Vec<u64>,
    /// Pairs of `(hash, frag_id)` sorted by `(hash, frag_id)` and deduplicated.
    pub hash_frags: Vec<(u64, u32)>,
    pub frag_hash_counts: Vec<u32>,
    pub frag_bp: Vec<u32>,
    pub total_bp: u64,
}

/// Builds a deduplicated canonical k-mer FracMinHash sketch from contigs.
pub fn sketch_dna_ref(contigs: &[FastaRecord], k: usize, scale: u64) -> DnaSketch {
    assert!((1..=31).contains(&k), "DNA k must be in 1..=31");
    let scale = scale.max(1);
    let max_hash = u64::MAX / scale;
    let mask: u64 = if k == 32 { u64::MAX } else { (1u64 << (2 * k)) - 1 };
    let rev_shift = 2 * (k - 1);

    let mut total_bp: u64 = 0;
    for c in contigs {
        total_bp += c.seq.len() as u64;
    }
    let mut hashes = Vec::with_capacity((total_bp / scale + 64) as usize);

    for contig in contigs {
        let mut fwd: u64 = 0;
        let mut rev: u64 = 0;
        let mut valid: usize = 0;
        for &b in &contig.seq {
            if let Some(code) = dna_2bit(b) {
                fwd = ((fwd << 2) | code) & mask;
                rev = (rev >> 2) | ((3 - code) << rev_shift);
                valid += 1;
                if valid >= k {
                    let canon = fwd.min(rev);
                    let h = mix64(canon);
                    if h <= max_hash {
                        hashes.push(h);
                    }
                }
            } else {
                fwd = 0;
                rev = 0;
                valid = 0;
            }
        }
    }
    hashes.sort_unstable();
    hashes.dedup();
    DnaSketch { hashes, total_bp }
}

/// Builds a query DNA FracMinHash sketch partitioned into ~20 kb fragments so ANI and
/// aligned fraction (AF) are accurately decoupled on incomplete or chimeric MAGs.
pub fn sketch_dna_query(contigs: &[FastaRecord], k: usize, scale: u64) -> QueryDnaSketch {
    assert!((1..=31).contains(&k), "DNA k must be in 1..=31");
    let scale = scale.max(1);
    let max_hash = u64::MAX / scale;
    let mask: u64 = if k == 32 { u64::MAX } else { (1u64 << (2 * k)) - 1 };
    let rev_shift = 2 * (k - 1);

    let mut total_bp: u64 = 0;
    for c in contigs {
        total_bp += c.seq.len() as u64;
    }

    let mut hash_frags: Vec<(u64, u32)> = Vec::with_capacity((total_bp / scale + 128) as usize);
    let mut frag_bp: Vec<u32> = Vec::new();

    // Group tiny contigs (< QUERY_FRAG_BP / 2) into combined pseudo-fragments up to QUERY_FRAG_BP
    // so every fragment carries enough FracMinHash hashes for stable Poisson debiasing.
    let mut small_frag_id: Option<u32> = None;
    let mut small_frag_acc: usize = 0;

    for contig in contigs {
        let seq = &contig.seq;
        if seq.len() < k {
            continue;
        }
        if seq.len() < QUERY_FRAG_BP / 2 {
            let fid = match small_frag_id {
                Some(id) if small_frag_acc + seq.len() <= QUERY_FRAG_BP => id,
                _ => {
                    let id = frag_bp.len() as u32;
                    frag_bp.push(0);
                    small_frag_id = Some(id);
                    small_frag_acc = 0;
                    id
                }
            };
            frag_bp[fid as usize] += seq.len() as u32;
            small_frag_acc += seq.len();
            scan_segment_into_frag(seq, k, mask, rev_shift, max_hash, fid, &mut hash_frags);
        } else {
            let n_frags = (seq.len() + QUERY_FRAG_BP - 1) / QUERY_FRAG_BP;
            let step = (seq.len() + n_frags - 1) / n_frags;
            let mut start = 0;
            while start < seq.len() {
                let end = (start + step).min(seq.len());
                let fid = frag_bp.len() as u32;
                frag_bp.push((end - start) as u32);
                scan_segment_into_frag(
                    &seq[start..end],
                    k,
                    mask,
                    rev_shift,
                    max_hash,
                    fid,
                    &mut hash_frags,
                );
                start = end;
            }
        }
    }

    hash_frags.sort_unstable();
    hash_frags.dedup();

    let mut frag_hash_counts = vec![0u32; frag_bp.len()];
    let mut unique_hashes = Vec::with_capacity(hash_frags.len());
    let mut prev_h: Option<u64> = None;
    for &(h, fid) in &hash_frags {
        frag_hash_counts[fid as usize] += 1;
        if prev_h != Some(h) {
            unique_hashes.push(h);
            prev_h = Some(h);
        }
    }

    QueryDnaSketch {
        unique_hashes,
        hash_frags,
        frag_hash_counts,
        frag_bp,
        total_bp,
    }
}

fn scan_segment_into_frag(
    seg: &[u8],
    k: usize,
    mask: u64,
    rev_shift: usize,
    max_hash: u64,
    fid: u32,
    out: &mut Vec<(u64, u32)>,
) {
    let mut fwd: u64 = 0;
    let mut rev: u64 = 0;
    let mut valid: usize = 0;
    for &b in seg {
        if let Some(code) = dna_2bit(b) {
            fwd = ((fwd << 2) | code) & mask;
            rev = (rev >> 2) | ((3 - code) << rev_shift);
            valid += 1;
            if valid >= k {
                let canon = fwd.min(rev);
                let h = mix64(canon);
                if h <= max_hash {
                    out.push((h, fid));
                }
            }
        } else {
            fwd = 0;
            rev = 0;
            valid = 0;
        }
    }
}

/// Dual protein FracMinHash sketch combining exact 7-mers (`20^7 = 1.28e9`, `u32`) and
/// Murphy-10 reduced-alphabet 10-mers (`10^10`, `u64`), with low-complexity k-mer filtering.
#[derive(Debug, Clone)]
pub struct ProteinSketch {
    pub exact7: Vec<u32>,
    pub red10: Vec<u64>,
    pub total_aa: u64,
}

/// Builds a dual protein sketch from amino-acid sequences, filtering low-complexity repeats.
pub fn sketch_proteins<S: AsRef<[u8]>>(proteins: &[S], aa_scale: u64) -> ProteinSketch {
    let scale = aa_scale.max(1);
    let max_h32 = u32::MAX / (scale as u32);
    let max_h64 = u64::MAX / scale;
    let mut total_aa: u64 = 0;
    for p in proteins {
        total_aa += p.as_ref().len() as u64;
    }

    let cap = (total_aa as usize / scale as usize) + 64;
    let mut exact7 = Vec::with_capacity(cap);
    let mut red10 = Vec::with_capacity(cap);

    const MOD_EXACT7: u64 = 1_280_000_000; // 20^7
    const MOD_RED10: u64 = 10_000_000_000; // 10^10

    for p in proteins {
        let seq = p.as_ref();
        // Exact 7-mer rolling base-20 code + 7-element window for complexity check.
        let mut code7: u64 = 0;
        let mut valid7: usize = 0;
        let mut win7 = [0u8; 7];

        // Reduced-10 10-mer rolling base-10 code + 10-element window for complexity check.
        let mut code10: u64 = 0;
        let mut valid10: usize = 0;
        let mut win10 = [0u8; 10];

        for &b in seq {
            let ub = b.to_ascii_uppercase();
            if let Some(a) = aa_to_idx(ub) {
                code7 = (code7 * 20 + a as u64) % MOD_EXACT7;
                win7[valid7 % 7] = a;
                valid7 += 1;
                if valid7 >= 7 {
                    let c32 = code7 as u32;
                    if mix32(c32) <= max_h32 {
                        let mut mask: u32 = 0;
                        for &x in &win7 {
                            mask |= 1u32 << x;
                        }
                        if mask.count_ones() >= 4 {
                            exact7.push(c32);
                        }
                    }
                }
            } else {
                code7 = 0;
                valid7 = 0;
            }

            if let Some(r) = aa_to_murphy10(ub) {
                code10 = (code10 * 10 + r as u64) % MOD_RED10;
                win10[valid10 % 10] = r;
                valid10 += 1;
                if valid10 >= 10 && mix64(code10) <= max_h64 {
                    let mut mask: u16 = 0;
                    for &x in &win10 {
                        mask |= 1u16 << x;
                    }
                    if mask.count_ones() >= 5 {
                        red10.push(code10);
                    }
                }
            } else {
                code10 = 0;
                valid10 = 0;
            }
        }
    }

    exact7.sort_unstable();
    exact7.dedup();
    red10.sort_unstable();
    red10.dedup();

    ProteinSketch {
        exact7,
        red10,
        total_aa,
    }
}

/// Compact dual protein FracMinHash sketch using `u32` keys for both exact 7-mers
/// (`20^7 = 1.28e9`) and Murphy-10 reduced-alphabet 9-mers (`10^9`), with low-complexity filtering.
#[derive(Debug, Clone)]
pub struct CompactProteinSketch {
    pub exact7: Vec<u32>,
    pub red9: Vec<u32>,
    pub total_aa: u64,
}

/// Builds a compact `u32` dual protein sketch (`exact7` + `red9`) from amino-acid sequences.
pub fn sketch_proteins_compact<S: AsRef<[u8]>>(
    proteins: &[S],
    aa_scale: u64,
) -> CompactProteinSketch {
    let scale = aa_scale.max(1) as u32;
    let max_h32 = u32::MAX / scale;
    let mut total_aa: u64 = 0;
    for p in proteins {
        total_aa += p.as_ref().len() as u64;
    }

    let cap = (total_aa as usize / scale as usize) + 64;
    let mut exact7 = Vec::with_capacity(cap);
    let mut red9 = Vec::with_capacity(cap);

    const MOD_EXACT7: u64 = 1_280_000_000; // 20^7
    const MOD_RED9: u64 = 1_000_000_000; // 10^9

    for p in proteins {
        let seq = p.as_ref();
        let mut code7: u64 = 0;
        let mut valid7: usize = 0;
        let mut win7 = [0u8; 7];

        let mut code9: u64 = 0;
        let mut valid9: usize = 0;
        let mut win9 = [0u8; 9];

        for &b in seq {
            let ub = b.to_ascii_uppercase();
            if let Some(a) = aa_to_idx(ub) {
                code7 = (code7 * 20 + a as u64) % MOD_EXACT7;
                win7[valid7 % 7] = a;
                valid7 += 1;
                if valid7 >= 7 {
                    let c32 = code7 as u32;
                    if mix32(c32) <= max_h32 {
                        let mut mask: u32 = 0;
                        for &x in &win7 {
                            mask |= 1u32 << x;
                        }
                        if mask.count_ones() >= 4 {
                            exact7.push(c32);
                        }
                    }
                }
            } else {
                code7 = 0;
                valid7 = 0;
            }

            if let Some(r) = aa_to_murphy10(ub) {
                code9 = (code9 * 10 + r as u64) % MOD_RED9;
                win9[valid9 % 9] = r;
                valid9 += 1;
                if valid9 >= 9 {
                    let c32 = code9 as u32;
                    if mix32(c32) <= max_h32 {
                        let mut mask: u16 = 0;
                        for &x in &win9 {
                            mask |= 1u16 << x;
                        }
                        if mask.count_ones() >= 5 {
                            red9.push(c32);
                        }
                    }
                }
            } else {
                code9 = 0;
                valid9 = 0;
            }
        }
    }

    exact7.sort_unstable();
    exact7.dedup();
    red9.sort_unstable();
    red9.dedup();

    CompactProteinSketch {
        exact7,
        red9,
        total_aa,
    }
}

/// Extracts `exact7` and `red9` marker k-mers from one ungapped GTDB MSA sequence,
/// clearing and reusing scratch buffers to avoid per-genome heap churn during indexing.
pub fn sketch_ungapped_msa_into(
    ungapped: &[u8],
    aa_scale: u64,
    exact7_out: &mut Vec<u32>,
    red9_out: &mut Vec<u32>,
) {
    exact7_out.clear();
    red9_out.clear();
    let scale = aa_scale.max(1) as u32;
    let max_h32 = u32::MAX / scale;

    const MOD_EXACT7: u64 = 1_280_000_000;
    const MOD_RED9: u64 = 1_000_000_000;

    let mut code7: u64 = 0;
    let mut valid7: usize = 0;
    let mut win7 = [0u8; 7];

    let mut code9: u64 = 0;
    let mut valid9: usize = 0;
    let mut win9 = [0u8; 9];

    for &b in ungapped {
        let ub = b.to_ascii_uppercase();
        if let Some(a) = aa_to_idx(ub) {
            code7 = (code7 * 20 + a as u64) % MOD_EXACT7;
            win7[valid7 % 7] = a;
            valid7 += 1;
            if valid7 >= 7 {
                let c32 = code7 as u32;
                if mix32(c32) <= max_h32 {
                    let mut mask: u32 = 0;
                    for &x in &win7 {
                        mask |= 1u32 << x;
                    }
                    if mask.count_ones() >= 4 {
                        exact7_out.push(c32);
                    }
                }
            }
        } else {
            code7 = 0;
            valid7 = 0;
        }

        if let Some(r) = aa_to_murphy10(ub) {
            code9 = (code9 * 10 + r as u64) % MOD_RED9;
            win9[valid9 % 9] = r;
            valid9 += 1;
            if valid9 >= 9 {
                let c32 = code9 as u32;
                if mix32(c32) <= max_h32 {
                    let mut mask: u16 = 0;
                    for &x in &win9 {
                        mask |= 1u16 << x;
                    }
                    if mask.count_ones() >= 5 {
                        red9_out.push(c32);
                    }
                }
            }
        } else {
            code9 = 0;
            valid9 = 0;
        }
    }

    exact7_out.sort_unstable();
    exact7_out.dedup();
    red9_out.sort_unstable();
    red9_out.dedup();
}

/// Decoupled ANI and aligned-fraction estimate for one query-reference pair.
#[derive(Debug, Clone, Copy)]
pub struct AniEstimate {
    pub ani: f64,
    pub af: f64,
    pub af_query: f64,
    pub af_ref: f64,
    pub shared_hashes: u32,
}

/// Solves the zero-truncated Poisson equation `lambda / (1 - exp(-lambda)) = mu` for `lambda > 0`
/// via Newton-Raphson iterations. Requires `mu > 1.0`.
fn solve_zero_truncated_poisson(mu: f64) -> f64 {
    if mu <= 1.0001 {
        return 1e-4;
    }
    if mu > 20.0 {
        return mu;
    }
    let mut lam = (mu - 1.0).max(0.05);
    for _ in 0..16 {
        let e = (-lam).exp();
        let denom = 1.0 - e;
        if denom < 1e-12 {
            break;
        }
        let f = lam / denom - mu;
        let df = (denom - lam * e) / (denom * denom);
        if df.abs() < 1e-12 {
            break;
        }
        let next = (lam - f / df).max(1e-5);
        if (next - lam).abs() < 1e-7 {
            lam = next;
            break;
        }
        lam = next;
    }
    lam
}

/// Estimates ANI (0..=100) and AF (0..=1) from per-fragment FracMinHash intersections.
pub fn estimate_ani_af(
    shared_unique: u32,
    query_unique_len: u32,
    ref_unique_len: u32,
    dna_k: u32,
    frag_hits: &[u32],
    frag_hash_counts: &[u32],
    frag_bp: &[u32],
    total_query_bp: u64,
) -> AniEstimate {
    if shared_unique < 3 || query_unique_len == 0 || ref_unique_len == 0 || total_query_bp == 0 {
        return AniEstimate {
            ani: 0.0,
            af: 0.0,
            af_query: 0.0,
            af_ref: 0.0,
            shared_hashes: shared_unique,
        };
    }

    let k = dna_k as f64;
    let mut hit_frags = 0usize;
    let mut total_frag_hits: u64 = 0;
    let mut hit_frag_hashes: u64 = 0;
    let mut hit_frag_bp: u64 = 0;
    let mut nonempty_frags = 0usize;
    let mut total_frag_hashes: u64 = 0;

    for i in 0..frag_hits.len() {
        let fh = frag_hash_counts[i] as u64;
        if fh > 0 {
            nonempty_frags += 1;
            total_frag_hashes += fh;
        }
        if frag_hits[i] > 0 {
            hit_frags += 1;
            total_frag_hits += frag_hits[i] as u64;
            hit_frag_hashes += fh;
            hit_frag_bp += frag_bp[i] as u64;
        }
    }

    // Compute fragment-debiased survival probability p = a^k and aligned fraction.
    let (p_surv, af_q) = if hit_frags > 0 && hit_frag_hashes > 0 && nonempty_frags > 0 {
        let mu = total_frag_hits as f64 / hit_frags as f64;
        let mean_hashes_hit = hit_frag_hashes as f64 / hit_frags as f64;
        if mu > 1.05 && mean_hashes_hit >= 2.0 {
            let lam = solve_zero_truncated_poisson(mu);
            let p = (lam / mean_hashes_hit).clamp(1e-6, 1.0);
            // Adjust raw hit-fragment fraction by 1 / (1 - exp(-lam)) to recover aligned fragments
            // whose Poisson draw was zero.
            let detect_prob = (1.0 - (-lam).exp()).max(0.05);
            let raw_af = hit_frag_bp as f64 / total_query_bp as f64;
            let af_est = (raw_af / detect_prob).clamp(0.0, 1.0);
            (p, af_est)
        } else {
            // Very sparse hits (mu ~ 1.0): fall back to global containment so isolated hits
            // never inflate ANI.
            let c_q = shared_unique as f64 / query_unique_len as f64;
            let c_r = shared_unique as f64 / ref_unique_len as f64;
            let c_max = c_q.max(c_r).clamp(1e-6, 1.0);
            let af_est = (hit_frag_bp as f64 / total_query_bp as f64).clamp(0.0, 1.0);
            (c_max, af_est)
        }
    } else {
        let c_max = (shared_unique as f64 / query_unique_len.min(ref_unique_len) as f64)
            .clamp(1e-6, 1.0);
        (c_max, 0.0)
    };

    // Guard against inflated ANI when total_frag_hashes is tiny.
    let p_clamped = if total_frag_hashes == 0 {
        (shared_unique as f64 / query_unique_len.min(ref_unique_len) as f64).clamp(1e-6, 1.0)
    } else {
        p_surv
    };

    let ani = (p_clamped.powf(1.0 / k) * 100.0).clamp(0.0, 100.0);

    // Reference aligned fraction: I = AF_R * |R| * p => AF_R = I / (|R| * p).
    let af_r = if p_clamped > 1e-4 {
        (shared_unique as f64 / (ref_unique_len as f64 * p_clamped)).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let af = af_q.max(af_r);

    AniEstimate {
        ani,
        af,
        af_query: af_q,
        af_ref: af_r,
        shared_hashes: shared_unique,
    }
}

/// Calibrated AAI estimate (0..=100) from exact 7-mer and Murphy-10 10-mer FracMinHash
/// containment with non-uniform amino-acid background subtraction and rate-heterogeneity scaling.
pub fn estimate_aai(
    shared_exact7: u32,
    q7_len: u32,
    r7_len: u32,
    shared_red10: u32,
    qr10_len: u32,
    rr10_len: u32,
    aa_scale: u64,
    marker_mode: bool,
) -> f64 {
    let scale = aa_scale.max(1) as f64;
    // Full prokaryotic proteomes have strong rate heterogeneity across genes (conserved
    // ribosomal/housekeeping tail inflates raw k-mer survival relative to mean AAI via
    // Jensen's inequality), whereas homogeneous marker-only sets follow ~p^k directly.
    let (exp7, exp10, u_eff7, u_eff10) = if marker_mode {
        (7.0_f64, 5.5_f64, 1_280_000_000.0_f64, 10_000_000_000.0_f64)
    } else {
        (4.0_f64, 3.8_f64, 90_000_000.0_f64, 75_000_000.0_f64)
    };

    let mut aai7: Option<(f64, f64)> = None;
    if shared_exact7 >= 3 && q7_len > 0 && r7_len > 0 {
        let min_len = q7_len.min(r7_len) as f64;
        let max_len = q7_len.max(r7_len) as f64;
        let c_raw = (shared_exact7 as f64 / min_len).min(1.0);
        let bg = ((max_len * scale) / u_eff7).min(0.25);
        let c_adj = ((c_raw - bg) / (1.0 - bg)).max(0.0);
        if c_adj > 0.0 {
            let est = (c_adj.powf(1.0 / exp7) * 100.0).clamp(0.0, 100.0);
            aai7 = Some((est, shared_exact7 as f64));
        }
    }

    let mut aai10: Option<(f64, f64)> = None;
    if shared_red10 >= 4 && qr10_len > 0 && rr10_len > 0 {
        let min_len = qr10_len.min(rr10_len) as f64;
        let max_len = qr10_len.max(rr10_len) as f64;
        let c_raw = (shared_red10 as f64 / min_len).min(1.0);
        let bg = ((max_len * scale) / u_eff10).min(0.25);
        let c_adj = ((c_raw - bg) / (1.0 - bg)).max(0.0);
        if c_adj > 0.0 {
            let est = (c_adj.powf(1.0 / exp10) * 100.0).clamp(0.0, 100.0);
            aai10 = Some((est, shared_red10 as f64));
        }
    }

    match (aai7, aai10) {
        (Some((v7, w7)), Some((v10, w10))) => {
            let ew7 = w7 * 2.0;
            ((v7 * ew7 + v10 * w10) / (ew7 + w10)).clamp(0.0, 100.0)
        }
        (Some((v7, _)), None) => v7,
        (None, Some((v10, _))) => v10,
        (None, None) => 0.0,
    }
}
