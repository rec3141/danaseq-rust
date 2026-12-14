//! Eukaryotic contig sequence feature extraction:
//! canonical 4-mer CLR (136), canonical 5-mer CLR (512), dinucleotide O/E (10, including CpG O/E),
//! GC content, 3-bp codon-periodicity, 6-frame coding density, and intron-density proxy.

use crate::io::ContigRecord;

pub const K4_DIM: usize = 136;
pub const K5_DIM: usize = 512;
pub const DINUC_DIM: usize = 10;

/// Lookup tables mapping raw 2-bit k-mers to reverse-complement canonical indices.
pub struct KmerTables {
    pub k2_map: [u8; 16],
    pub cpg_idx: usize,
    pub k4_map: [u8; 256],
    pub k5_map: [u16; 1024],
}

impl KmerTables {
    /// Builds canonical reverse-complement lookup tables for 2-mers, 4-mers, and 5-mers.
    pub fn build() -> Self {
        let mut k2_map = [0u8; 16];
        let mut seen2 = [255u8; 16];
        let mut next2 = 0u8;
        for code in 0..16u16 {
            let rc = revcomp_code(code, 2);
            let canon = code.min(rc) as usize;
            if seen2[canon] == 255 {
                seen2[canon] = next2;
                next2 += 1;
            }
            k2_map[code as usize] = seen2[canon];
        }
        debug_assert_eq!(next2 as usize, DINUC_DIM);
        // CG in 2-bit encoding (A=0, C=1, G=2, T=3): (1 << 2) | 2 = 6.
        let cpg_idx = k2_map[6] as usize;

        let mut k4_map = [0u8; 256];
        let mut seen4 = [255u8; 256];
        let mut next4 = 0u8;
        for code in 0..256u16 {
            let rc = revcomp_code(code, 4);
            let canon = code.min(rc) as usize;
            if seen4[canon] == 255 {
                seen4[canon] = next4;
                next4 += 1;
            }
            k4_map[code as usize] = seen4[canon];
        }
        debug_assert_eq!(next4 as usize, K4_DIM);

        let mut k5_map = [0u16; 1024];
        let mut seen5 = [u16::MAX; 1024];
        let mut next5 = 0u16;
        for code in 0..1024u16 {
            let rc = revcomp_code(code, 5);
            let canon = code.min(rc) as usize;
            if seen5[canon] == u16::MAX {
                seen5[canon] = next5;
                next5 += 1;
            }
            k5_map[code as usize] = seen5[canon];
        }
        debug_assert_eq!(next5 as usize, K5_DIM);

        Self {
            k2_map,
            cpg_idx,
            k4_map,
            k5_map,
        }
    }
}

#[inline]
fn revcomp_code(mut code: u16, k: usize) -> u16 {
    let mut rc = 0u16;
    for _ in 0..k {
        let base = code & 3;
        rc = (rc << 2) | (3 - base);
        code >>= 2;
    }
    rc
}

#[inline]
pub fn base_to_bits(b: u8) -> u8 {
    match b {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' => 3,
        _ => 4,
    }
}

/// Extracted eukaryotic sequence features for a single contig.
#[derive(Debug, Clone)]
pub struct ContigFeatures {
    pub id: String,
    pub len: u32,
    pub gc: f32,
    pub cpg_oe: f32,
    pub dinuc_oe: [f32; DINUC_DIM],
    pub codon_periodicity: f32,
    pub coding_density: f32,
    #[allow(dead_code)]
    pub stop_density: f32,
    pub intron_proxy: f32,
    pub k4_clr: [f32; K4_DIM],
    pub k5_clr: [f32; K5_DIM],
}

/// Computes eukaryotic sequence features for one contig.
/// When `include_orf_stats` is false, skips the per-base 6-frame ORF mask allocation (used by `bin`/`peel`).
pub fn extract_contig_features_opts(
    rec: &ContigRecord,
    tables: &KmerTables,
    include_orf_stats: bool,
) -> ContigFeatures {
    let seq = &rec.seq;
    let len = seq.len() as u32;

    let mut base_cnt = [0u64; 4];
    let mut phase_cnt = [[0u64; 4]; 3];
    let mut k2_cnt = [0u64; DINUC_DIM];
    let mut k4_cnt = [0u32; K4_DIM];
    let mut k5_cnt = [0u32; K5_DIM];

    let mut run_len = 0usize;
    let mut k2_code = 0u16;
    let mut k4_code = 0u16;
    let mut k5_code = 0u16;
    let mut total_k2 = 0u64;
    let mut total_k4 = 0u64;
    let mut total_k5 = 0u64;

    for (pos, &b) in seq.iter().enumerate() {
        let bits = base_to_bits(b);
        if bits < 4 {
            base_cnt[bits as usize] += 1;
            phase_cnt[pos % 3][bits as usize] += 1;
            run_len += 1;
            k2_code = ((k2_code << 2) | bits as u16) & 0x0F;
            k4_code = ((k4_code << 2) | bits as u16) & 0xFF;
            k5_code = ((k5_code << 2) | bits as u16) & 0x3FF;
            if run_len >= 2 {
                k2_cnt[tables.k2_map[k2_code as usize] as usize] += 1;
                total_k2 += 1;
            }
            if run_len >= 4 {
                k4_cnt[tables.k4_map[k4_code as usize] as usize] += 1;
                total_k4 += 1;
            }
            if run_len >= 5 {
                k5_cnt[tables.k5_map[k5_code as usize] as usize] += 1;
                total_k5 += 1;
            }
        } else {
            run_len = 0;
            k2_code = 0;
            k4_code = 0;
            k5_code = 0;
        }
    }

    let valid_bases = (base_cnt[0] + base_cnt[1] + base_cnt[2] + base_cnt[3]).max(1) as f64;
    let p_at = ((base_cnt[0] + base_cnt[3]) as f64 / valid_bases) * 0.5;
    let p_gc = ((base_cnt[1] + base_cnt[2]) as f64 / valid_bases) * 0.5;
    let gc = ((base_cnt[1] + base_cnt[2]) as f64 / valid_bases) as f32;

    // Canonical dinucleotide O/E ratios on strand-symmetrized single-base expectations.
    let mut dinuc_oe = [1.0f32; DINUC_DIM];
    let tot2 = total_k2.max(1) as f64;
    let mut expected_canon = [0.0f64; DINUC_DIM];
    for code in 0..16usize {
        let b1 = (code >> 2) & 3;
        let b2 = code & 3;
        let p1 = if b1 == 0 || b1 == 3 { p_at } else { p_gc };
        let p2 = if b2 == 0 || b2 == 3 { p_at } else { p_gc };
        expected_canon[tables.k2_map[code] as usize] += p1 * p2;
    }
    for i in 0..DINUC_DIM {
        let obs = k2_cnt[i] as f64 / tot2;
        let exp = expected_canon[i].max(1e-6);
        dinuc_oe[i] = (obs / exp).clamp(0.05, 4.0) as f32;
    }
    let cpg_oe = dinuc_oe[tables.cpg_idx];

    // 3-bp codon-periodicity: normalized phase variance across positions mod 3 (FFT power at f=1/3).
    // For each base b, DFT at k=1 of (c0, c1, c2) has |X|^2 = c0^2 + c1^2 + c2^2 - c0*c1 - c1*c2 - c2*c0.
    // Under random i.i.d. DNA, E[sum_b |X_b|^2 / N] = sum_b p_b(1 - p_b) ~= 0.75; coding regions exceed this.
    let mut power3 = 0.0f64;
    for b in 0..4 {
        let c0 = phase_cnt[0][b] as f64;
        let c1 = phase_cnt[1][b] as f64;
        let c2 = phase_cnt[2][b] as f64;
        power3 += c0 * c0 + c1 * c1 + c2 * c2 - c0 * c1 - c1 * c2 - c2 * c0;
    }
    // Scale by sqrt(N) to keep periodicity comparable across contigs of different lengths.
    let codon_periodicity = ((power3.max(0.0) / valid_bases).sqrt() / valid_bases.sqrt().max(1.0) * 100.0)
        .min(50.0) as f32;

    // 6-frame ORF coding density, stop-codon density, and intron-density proxy (computed in `qc`).
    let (coding_density, stop_density, intron_proxy) = if include_orf_stats {
        compute_coding_and_intron_stats(seq)
    } else {
        (0.0, 0.0, 0.0)
    };

    // 4-mer CLR with adaptive pseudocount smoothing.
    let k4_clr = compute_clr_u32::<K4_DIM>(&k4_cnt, total_k4, 1.0);
    // 5-mer CLR with pseudocount 0.5 to prevent log(0) on shorter contigs.
    let k5_clr = compute_clr_u32::<K5_DIM>(&k5_cnt, total_k5, 0.5);

    ContigFeatures {
        id: rec.id.clone(),
        len,
        gc,
        cpg_oe,
        dinuc_oe,
        codon_periodicity,
        coding_density,
        stop_density,
        intron_proxy,
        k4_clr,
        k5_clr,
    }
}

fn compute_clr_u32<const D: usize>(counts: &[u32; D], total: u64, pseudo: f64) -> [f32; D] {
    let denom = total as f64 + pseudo * (D as f64);
    let mut logs = [0.0f64; D];
    let mut mean_log = 0.0f64;
    for i in 0..D {
        let lp = ((counts[i] as f64 + pseudo) / denom).ln();
        logs[i] = lp;
        mean_log += lp;
    }
    mean_log /= D as f64;
    let mut out = [0.0f32; D];
    for i in 0..D {
        out[i] = (logs[i] - mean_log) as f32;
    }
    out
}

/// Scans all 6 reading frames for long ORFs (`>= 300 bp`, standard eukaryotic code 1),
/// returning `(coding_density, stop_density_per_kb, intron_density_proxy)`.
pub fn compute_coding_and_intron_stats(seq: &[u8]) -> (f32, f32, f32) {
    let n = seq.len();
    if n < 300 {
        return (0.0, 0.0, 0.0);
    }
    const MIN_ORF_BP: usize = 300;
    let mut covered = vec![false; n];
    let mut total_stops = 0usize;
    let mut total_codons = 0usize;
    let mut orf_count = 0usize;
    let mut short_orf_count = 0usize;

    // Forward frames 0, 1, 2.
    for frame in 0..3 {
        let mut orf_start = frame;
        let mut pos = frame;
        while pos + 2 < n {
            let b0 = base_to_bits(seq[pos]);
            let b1 = base_to_bits(seq[pos + 1]);
            let b2 = base_to_bits(seq[pos + 2]);
            total_codons += 1;
            let is_stop = is_stop_codon_fwd(b0, b1, b2);
            if is_stop || b0 >= 4 || b1 >= 4 || b2 >= 4 {
                if is_stop {
                    total_stops += 1;
                }
                let span = pos.saturating_sub(orf_start);
                if span >= MIN_ORF_BP {
                    orf_count += 1;
                    for c in &mut covered[orf_start..pos] {
                        *c = true;
                    }
                } else if span >= 120 {
                    short_orf_count += 1;
                }
                orf_start = pos + 3;
            }
            pos += 3;
        }
        let span = pos.saturating_sub(orf_start);
        if span >= MIN_ORF_BP {
            orf_count += 1;
            for c in &mut covered[orf_start..pos] {
                *c = true;
            }
        }
    }

    // Reverse-complement frames 0, 1, 2.
    for frame in 0..3 {
        let mut pos = n.saturating_sub(frame);
        let mut orf_end = pos;
        while pos >= 3 {
            let i0 = pos - 1;
            let i1 = pos - 2;
            let i2 = pos - 3;
            let b0 = comp_bits(base_to_bits(seq[i0]));
            let b1 = comp_bits(base_to_bits(seq[i1]));
            let b2 = comp_bits(base_to_bits(seq[i2]));
            total_codons += 1;
            let is_stop = is_stop_codon_fwd(b0, b1, b2);
            if is_stop || b0 >= 4 || b1 >= 4 || b2 >= 4 {
                if is_stop {
                    total_stops += 1;
                }
                let span = orf_end.saturating_sub(pos);
                if span >= MIN_ORF_BP {
                    orf_count += 1;
                    for c in &mut covered[pos..orf_end] {
                        *c = true;
                    }
                } else if span >= 120 {
                    short_orf_count += 1;
                }
                orf_end = pos - 3;
            }
            pos -= 3;
        }
        let span = orf_end.saturating_sub(pos);
        if span >= MIN_ORF_BP {
            orf_count += 1;
            for c in &mut covered[pos..orf_end] {
                *c = true;
            }
        }
    }

    let cov_bp = covered.iter().filter(|&&c| c).count();
    let coding_density = (cov_bp as f64 / n as f64) as f32;
    let stop_density = if total_codons > 0 {
        (total_stops as f64 / (total_codons as f64 / 1000.0)) as f32
    } else {
        0.0
    };

    // Intron-density proxy: ratio of short exon-like fragmented ORFs (120..300 bp)
    // plus noncoding gap fraction weighted by canonical GT..AG splice-junction availability.
    let noncoding_frac = 1.0 - coding_density as f64;
    let frag_ratio = (short_orf_count as f64) / ((orf_count + short_orf_count).max(1) as f64);
    let mut gt_ag_windows = 0usize;
    let mut noncoding_steps = 0usize;
    let mut idx = 0usize;
    while idx + 60 < n {
        if !covered[idx] {
            noncoding_steps += 1;
            if (seq[idx] == b'G' && seq[idx + 1] == b'T')
                || (seq[idx] == b'C' && seq[idx + 1] == b'T')
            {
                // Look for canonical acceptor AG (or reverse AC) within typical fungal/euk intron span 45..250 bp.
                let end = (idx + 250).min(n - 1);
                let mut found = false;
                let mut j = idx + 45;
                while j < end {
                    if (seq[idx] == b'G' && seq[j] == b'A' && seq[j + 1] == b'G')
                        || (seq[idx] == b'C' && seq[j] == b'A' && seq[j + 1] == b'C')
                    {
                        found = true;
                        break;
                    }
                    j += 1;
                }
                if found {
                    gt_ag_windows += 1;
                }
            }
        }
        idx += 5;
    }
    let splice_rate = gt_ag_windows as f64 / noncoding_steps.max(1) as f64;
    let intron_proxy = (noncoding_frac * 0.55 + frag_ratio * 0.30 + (splice_rate * 2.5).min(0.15))
        .clamp(0.0, 1.0) as f32;

    (coding_density, stop_density, intron_proxy)
}

#[inline]
fn comp_bits(b: u8) -> u8 {
    if b < 4 {
        3 - b
    } else {
        4
    }
}

#[inline]
fn is_stop_codon_fwd(b0: u8, b1: u8, b2: u8) -> bool {
    // TAA (3,0,0), TAG (3,0,2), TGA (3,2,0).
    b0 == 3 && ((b1 == 0 && (b2 == 0 || b2 == 2)) || (b1 == 2 && b2 == 0))
}

/// Extracts full eukaryotic sequence features (including 6-frame ORF & intron proxy) in parallel.
pub fn extract_all_features(records: &[ContigRecord], threads: usize) -> Vec<ContigFeatures> {
    extract_features_impl(records, threads, true)
}

/// Extracts fast eukaryotic k-mer, dinucleotide O/E, GC, and codon-periodicity features for binning/peeling.
pub fn extract_bin_features(records: &[ContigRecord], threads: usize) -> Vec<ContigFeatures> {
    extract_features_impl(records, threads, false)
}

fn extract_features_impl(
    records: &[ContigRecord],
    threads: usize,
    include_orf_stats: bool,
) -> Vec<ContigFeatures> {
    let tables = KmerTables::build();
    let n = records.len();
    if n == 0 {
        return Vec::new();
    }
    let workers = threads.max(1).min(n);
    if workers == 1 {
        return records
            .iter()
            .map(|r| extract_contig_features_opts(r, &tables, include_orf_stats))
            .collect();
    }

    let chunk_size = (n + workers - 1) / workers;
    let mut chunks_out: Vec<Vec<ContigFeatures>> = Vec::with_capacity(workers);

    std::thread::scope(|s| {
        let mut handles = Vec::with_capacity(workers);
        for chunk in records.chunks(chunk_size) {
            let tbl = &tables;
            handles.push(s.spawn(move || {
                chunk
                    .iter()
                    .map(|r| extract_contig_features_opts(r, tbl, include_orf_stats))
                    .collect::<Vec<_>>()
            }));
        }
        for h in handles {
            chunks_out.push(h.join().expect("feature worker panicked"));
        }
    });

    let mut out = Vec::with_capacity(n);
    for mut c in chunks_out {
        out.append(&mut c);
    }
    out
}
