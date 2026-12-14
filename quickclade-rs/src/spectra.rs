//! Reverse-complement-invariant multi-scale canonical k-mer composition spectra (k = 1..5).

use std::sync::OnceLock;

pub const K2_DIM: usize = 10;
pub const K3_DIM: usize = 32;
pub const K4_DIM: usize = 136;
pub const K5_DIM: usize = 512;

/// Fast ASCII-to-2-bit lookup table (`A=0, C=1, G=2, T/U=3, invalid=4`).
pub const BASE_TO_2BIT: [u8; 256] = {
    let mut t = [4u8; 256];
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
    t
};

/// Reverse complement of a DNA sequence (uppercase ASCII).
pub fn revcomp(seq: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(seq.len());
    for &b in seq.iter().rev() {
        let rc = match b {
            b'A' | b'a' => b'T',
            b'C' | b'c' => b'G',
            b'G' | b'g' => b'C',
            b'T' | b't' | b'U' | b'u' => b'A',
            _ => b'N',
        };
        out.push(rc);
    }
    out
}

/// Precomputed maps from raw 2-bit k-mers to canonical k-mer indices for k = 2..5.
pub struct CanonicalTables {
    pub k2: [u16; 16],
    pub k3: [u16; 64],
    pub k4: [u16; 256],
    pub k5: [u16; 1024],
}

fn rc_bits(mut x: usize, k: usize) -> usize {
    let mut r = 0usize;
    for _ in 0..k {
        let base = x & 3;
        r = (r << 2) | (3 - base);
        x >>= 2;
    }
    r
}

fn build_canon_map<const RAW: usize, const CANON: usize>(k: usize) -> [u16; RAW] {
    let mut map = [u16::MAX; RAW];
    let mut next_idx = 0u16;
    for x in 0..RAW {
        let r = rc_bits(x, k);
        let c = x.min(r);
        if map[c] == u16::MAX {
            map[c] = next_idx;
            next_idx += 1;
        }
        map[x] = map[c];
    }
    debug_assert_eq!(next_idx as usize, CANON);
    map
}

pub fn canonical_tables() -> &'static CanonicalTables {
    static TABLES: OnceLock<CanonicalTables> = OnceLock::new();
    TABLES.get_or_init(|| CanonicalTables {
        k2: build_canon_map::<16, K2_DIM>(2),
        k3: build_canon_map::<64, K3_DIM>(3),
        k4: build_canon_map::<256, K4_DIM>(4),
        k5: build_canon_map::<1024, K5_DIM>(5),
    })
}

/// Normalized canonical composition spectrum across k = 1, 2, 3, 4, 5.
#[derive(Clone, Debug)]
pub struct CladeSpectrum {
    pub gc: f32,
    pub k2: [f32; K2_DIM],
    pub k3: [f32; K3_DIM],
    pub k4: [f32; K4_DIM],
    pub k5: [f32; K5_DIM],
}

impl CladeSpectrum {
    pub fn zero() -> Self {
        Self {
            gc: 0.0,
            k2: [0.0; K2_DIM],
            k3: [0.0; K3_DIM],
            k4: [0.0; K4_DIM],
            k5: [0.0; K5_DIM],
        }
    }

    /// Accumulate another spectrum with a scalar weight (for centroid building).
    pub fn add_weighted(&mut self, other: &Self, w: f32) {
        self.gc += other.gc * w;
        for i in 0..K2_DIM {
            self.k2[i] += other.k2[i] * w;
        }
        for i in 0..K3_DIM {
            self.k3[i] += other.k3[i] * w;
        }
        for i in 0..K4_DIM {
            self.k4[i] += other.k4[i] * w;
        }
        for i in 0..K5_DIM {
            self.k5[i] += other.k5[i] * w;
        }
    }

    /// Divide all spectrum entries by `denom` after weighted accumulation.
    pub fn scale_inv(&mut self, denom: f32) {
        if denom <= 0.0 {
            return;
        }
        let inv = 1.0 / denom;
        self.gc *= inv;
        for v in &mut self.k2 {
            *v *= inv;
        }
        for v in &mut self.k3 {
            *v *= inv;
        }
        for v in &mut self.k4 {
            *v *= inv;
        }
        for v in &mut self.k5 {
            *v *= inv;
        }
    }
}

/// Single-pass L1-cache-resident counter for canonical k = 1..5 composition spectra.
pub struct SpectrumCounter {
    valid_bp: u64,
    gc_bp: u64,
    c2: [u64; 16],
    c3: [u64; 64],
    c4: [u64; 256],
    c5: [u64; 1024],
}

impl SpectrumCounter {
    pub fn new() -> Self {
        Self {
            valid_bp: 0,
            gc_bp: 0,
            c2: [0; 16],
            c3: [0; 64],
            c4: [0; 256],
            c5: [0; 1024],
        }
    }

    #[inline]
    pub fn valid_bp(&self) -> u64 {
        self.valid_bp
    }

    /// Merge another counter into this counter (for zero-rescan bin aggregation from contigs).
    pub fn merge_from(&mut self, other: &Self) {
        self.valid_bp += other.valid_bp;
        self.gc_bp += other.gc_bp;
        for i in 0..16 {
            self.c2[i] += other.c2[i];
        }
        for i in 0..64 {
            self.c3[i] += other.c3[i];
        }
        for i in 0..256 {
            self.c4[i] += other.c4[i];
        }
        for i in 0..1024 {
            self.c5[i] += other.c5[i];
        }
    }

    /// Flush the tail k-mers of a contiguous valid-base run (`run >= 2`) so derived `c2..c4`
    /// counts from `c5` remain exact at run boundaries and reverse-complement invariant.
    #[inline]
    fn flush_run_tail(&mut self, win: usize, run: usize) {
        match run {
            0 | 1 => {}
            2 => {
                self.c2[win & 0xF] += 1;
            }
            3 => {
                self.c3[win & 0x3F] += 1;
                self.c2[(win >> 2) & 0xF] += 1;
                self.c2[win & 0xF] += 1;
            }
            4 => {
                self.c4[win & 0xFF] += 1;
                self.c3[(win >> 2) & 0x3F] += 1;
                self.c3[win & 0x3F] += 1;
                self.c2[(win >> 4) & 0xF] += 1;
                self.c2[(win >> 2) & 0xF] += 1;
                self.c2[win & 0xF] += 1;
            }
            _ => {
                // Every non-tail 4/3/2-mer is recovered by marginalizing c5 in `finalize`.
                // Only the final suffix 4-mer, 3-mer, and 2-mer lack a following base in c5.
                self.c4[win & 0xFF] += 1;
                self.c3[(win >> 2) & 0x3F] += 1;
                self.c3[win & 0x3F] += 1;
                self.c2[(win >> 4) & 0xF] += 1;
                self.c2[(win >> 2) & 0xF] += 1;
                self.c2[win & 0xF] += 1;
            }
        }
    }

    /// Stream one contig or sequence into the multi-scale counters using a single 5-mer
    /// increment per base in the inner loop.
    pub fn accumulate(&mut self, seq: &[u8]) {
        let mut win: usize = 0;
        let mut run: usize = 0;
        let mut valid_bp = self.valid_bp;
        let mut gc_bp = self.gc_bp;
        for &b in seq {
            let code = BASE_TO_2BIT[b as usize];
            if code > 3 {
                if run >= 2 {
                    self.flush_run_tail(win, run);
                }
                run = 0;
                win = 0;
                continue;
            }
            valid_bp += 1;
            gc_bp += ((code == 1) | (code == 2)) as u64;
            win = ((win << 2) | (code as usize)) & 0x3FF;
            run += 1;
            if run >= 5 {
                self.c5[win] += 1;
            }
        }
        if run >= 2 {
            self.flush_run_tail(win, run);
        }
        self.valid_bp = valid_bp;
        self.gc_bp = gc_bp;
    }

    /// Fold raw k-mer counts into normalized canonical frequency spectra.
    pub fn finalize(&self) -> CladeSpectrum {
        let tables = canonical_tables();
        let gc = if self.valid_bp > 0 {
            (self.gc_bp as f64 / self.valid_bp as f64) as f32
        } else {
            0.5
        };

        // Marginalize 5-mer counts into exact 4-mer, 3-mer, and 2-mer counts plus tail terms.
        let mut c4_all = self.c4;
        let mut c3_all = self.c3;
        let mut c2_all = self.c2;
        for (idx, &cnt) in self.c5.iter().enumerate() {
            if cnt != 0 {
                c4_all[idx >> 2] += cnt;
                c3_all[idx >> 4] += cnt;
                c2_all[idx >> 6] += cnt;
            }
        }

        let mut k2_raw = [0u64; K2_DIM];
        let mut s2 = 0u64;
        for (i, &cnt) in c2_all.iter().enumerate() {
            k2_raw[tables.k2[i] as usize] += cnt;
            s2 += cnt;
        }
        let mut k2 = [0.0f32; K2_DIM];
        normalize_counts(&k2_raw, s2, &mut k2);

        let mut k3_raw = [0u64; K3_DIM];
        let mut s3 = 0u64;
        for (i, &cnt) in c3_all.iter().enumerate() {
            k3_raw[tables.k3[i] as usize] += cnt;
            s3 += cnt;
        }
        let mut k3 = [0.0f32; K3_DIM];
        normalize_counts(&k3_raw, s3, &mut k3);

        let mut k4_raw = [0u64; K4_DIM];
        let mut s4 = 0u64;
        for (i, &cnt) in c4_all.iter().enumerate() {
            k4_raw[tables.k4[i] as usize] += cnt;
            s4 += cnt;
        }
        let mut k4 = [0.0f32; K4_DIM];
        normalize_counts(&k4_raw, s4, &mut k4);

        let mut k5_raw = [0u64; K5_DIM];
        let mut s5 = 0u64;
        for (i, &cnt) in self.c5.iter().enumerate() {
            k5_raw[tables.k5[i] as usize] += cnt;
            s5 += cnt;
        }
        let mut k5 = [0.0f32; K5_DIM];
        normalize_counts(&k5_raw, s5, &mut k5);

        CladeSpectrum { gc, k2, k3, k4, k5 }
    }
}

impl Default for SpectrumCounter {
    fn default() -> Self {
        Self::new()
    }
}

fn normalize_counts(raw: &[u64], total: u64, out: &mut [f32]) {
    if total == 0 {
        let u = 1.0 / (out.len() as f32);
        out.fill(u);
        return;
    }
    let inv = 1.0 / (total as f64);
    for (o, &c) in out.iter_mut().zip(raw.iter()) {
        *o = (c as f64 * inv) as f32;
    }
}

/// Fast coarse 4-mer total-variation distance used for shortlist pre-screening.
#[inline]
pub fn coarse_k4_dist(a: &CladeSpectrum, b: &CladeSpectrum) -> f32 {
    let mut l1 = 0.0f32;
    for i in 0..K4_DIM {
        l1 += (a.k4[i] - b.k4[i]).abs();
    }
    0.5 * l1 + 0.15 * (a.gc - b.gc).abs()
}

/// Detailed multi-scale composition distance output.
#[derive(Copy, Clone, Debug)]
pub struct CompDistance {
    pub total: f32,
    pub abs_dist: f32,
    pub cos_dist: f32,
    pub jsd_dist: f32,
    #[allow(dead_code)]
    pub gc_diff: f32,
}

#[inline]
fn vec_metrics(p: &[f32], q: &[f32]) -> (f32, f32, f32) {
    let mut l1 = 0.0f32;
    let mut dot = 0.0f32;
    let mut np = 0.0f32;
    let mut nq = 0.0f32;
    let mut jsd = 0.0f32;
    const EPS: f32 = 1e-10;

    for (&pi, &qi) in p.iter().zip(q.iter()) {
        l1 += (pi - qi).abs();
        dot += pi * qi;
        np += pi * pi;
        nq += qi * qi;
        let m = 0.5 * (pi + qi);
        if m > EPS {
            if pi > EPS {
                jsd += pi * (pi / m).ln();
            }
            if qi > EPS {
                jsd += qi * (qi / m).ln();
            }
        }
    }

    let abs_d = (0.5 * l1).clamp(0.0, 1.0);
    let denom = (np * nq).sqrt();
    let cos_d = if denom > EPS {
        (1.0 - (dot / denom).clamp(-1.0, 1.0)).max(0.0).sqrt()
    } else {
        1.0
    };
    let jsd_d = (0.5 * jsd / std::f32::consts::LN_2).clamp(0.0, 1.0).sqrt();
    (abs_d, cos_d, jsd_d)
}

/// Compute length-weighted multi-scale k = 1..5 composition distance in `[0, 1]`.
pub fn comp_distance(q: &CladeSpectrum, r: &CladeSpectrum, query_bp: u64) -> CompDistance {
    let l = (query_bp.max(1)) as f32;
    let d_gc = (q.gc - r.gc).abs();

    let (abs2, cos2, jsd2) = vec_metrics(&q.k2, &r.k2);
    let (abs3, cos3, jsd3) = vec_metrics(&q.k3, &r.k3);
    let (abs4, cos4, jsd4) = vec_metrics(&q.k4, &r.k4);
    let (abs5, cos5, jsd5) = vec_metrics(&q.k5, &r.k5);

    // Length-aware reliability scaling: downweight sparse high-k bins on short contigs.
    let rel1 = 1.0f32;
    let rel2 = (l / K2_DIM as f32) / (l / K2_DIM as f32 + 6.0);
    let rel3 = (l / K3_DIM as f32) / (l / K3_DIM as f32 + 6.0);
    let rel4 = (l / K4_DIM as f32) / (l / K4_DIM as f32 + 8.0);
    let rel5 = (l / K5_DIM as f32) / (l / K5_DIM as f32 + 10.0);

    let w1 = 0.07 * rel1;
    let w2 = 0.11 * rel2;
    let w3 = 0.17 * rel3;
    let w4 = 0.28 * rel4;
    let w5 = 0.37 * rel5;
    let w_sum = w1 + w2 + w3 + w4 + w5;

    let d2 = 0.45 * abs2 + 0.25 * cos2 + 0.30 * jsd2;
    let d3 = 0.45 * abs3 + 0.25 * cos3 + 0.30 * jsd3;
    let d4 = 0.45 * abs4 + 0.25 * cos4 + 0.30 * jsd4;
    let d5 = 0.45 * abs5 + 0.25 * cos5 + 0.30 * jsd5;

    let total = (w1 * d_gc + w2 * d2 + w3 * d3 + w4 * d4 + w5 * d5) / w_sum;
    let w_non1 = w2 + w3 + w4 + w5;
    let abs_dist = (w2 * abs2 + w3 * abs3 + w4 * abs4 + w5 * abs5) / w_non1;
    let cos_dist = (w2 * cos2 + w3 * cos3 + w4 * cos4 + w5 * cos5) / w_non1;
    let jsd_dist = (w2 * jsd2 + w3 * jsd3 + w4 * jsd4 + w5 * jsd5) / w_non1;

    CompDistance {
        total,
        abs_dist,
        cos_dist,
        jsd_dist,
        gc_diff: d_gc,
    }
}

/// Analytical finite-sample Poisson noise floor for `comp_distance` at sequence length `query_bp`.
pub fn expected_length_noise(query_bp: u64) -> f32 {
    let l = (query_bp.max(100)) as f32;
    let rel2 = (l / K2_DIM as f32) / (l / K2_DIM as f32 + 6.0);
    let rel3 = (l / K3_DIM as f32) / (l / K3_DIM as f32 + 6.0);
    let rel4 = (l / K4_DIM as f32) / (l / K4_DIM as f32 + 8.0);
    let rel5 = (l / K5_DIM as f32) / (l / K5_DIM as f32 + 10.0);

    let w1 = 0.07;
    let w2 = 0.11 * rel2;
    let w3 = 0.17 * rel3;
    let w4 = 0.28 * rel4;
    let w5 = 0.37 * rel5;
    let w_sum = w1 + w2 + w3 + w4 + w5;

    // Expected L1/JSD sampling fluctuation ~ 0.48 * sqrt(N_k / L).
    let n1 = 0.40 * (1.0 / l).sqrt();
    let n2 = 0.48 * (K2_DIM as f32 / l).sqrt();
    let n3 = 0.48 * (K3_DIM as f32 / l).sqrt();
    let n4 = 0.48 * (K4_DIM as f32 / l).sqrt();
    let n5 = 0.48 * (K5_DIM as f32 / l).sqrt();

    (w1 * n1 + w2 * n2 + w3 * n3 + w4 * n4 + w5 * n5) / w_sum
}
