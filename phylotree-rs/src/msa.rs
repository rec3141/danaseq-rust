//! Aligned protein/DNA MSA reader, gap filtering, evolutionary distance models
//! (Poisson, Jukes-Cantor, Kimura-2P, BLOSUM62 Scoredist, Whelan & Goldman WAG ML),
//! and multithreaded Felsenstein bootstrap support.

use crate::io::{for_each_fasta_record, DistanceMatrix};
use crate::rf::{extract_nontrivial_edge_splits, extract_nontrivial_split_set};
use crate::tree::{BuildMethod, Tree};
use std::collections::HashMap;
use std::path::Path;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::thread;

/// Sequence alphabet of an MSA.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Alphabet {
    Auto,
    Dna,
    Protein,
}

/// Pairwise evolutionary distance model.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DistanceModel {
    Auto,
    PDist,
    JukesCantor,
    Kimura2P,
    Poisson,
    Blosum,
    Wag,
}

impl DistanceModel {
    pub fn parse(s: &str) -> Result<Self, String> {
        match s.to_ascii_lowercase().as_str() {
            "auto" => Ok(Self::Auto),
            "p" | "p-dist" | "pdist" => Ok(Self::PDist),
            "jc" | "jc69" | "jukes-cantor" => Ok(Self::JukesCantor),
            "k2p" | "k80" | "kimura" | "kimura-2p" => Ok(Self::Kimura2P),
            "poisson" => Ok(Self::Poisson),
            "blosum" | "blosum62" => Ok(Self::Blosum),
            "wag" | "blosum-wag" => Ok(Self::Wag),
            _ => Err(format!(
                "unknown evolutionary model '{}'; expected auto|poisson|jc|k2p|blosum|wag|p-dist",
                s
            )),
        }
    }

    pub fn name(&self) -> &'static str {
        match self {
            Self::Auto => "auto",
            Self::PDist => "p-dist",
            Self::JukesCantor => "jc",
            Self::Kimura2P => "k2p",
            Self::Poisson => "poisson",
            Self::Blosum => "blosum",
            Self::Wag => "wag",
        }
    }
}

/// Gap-filtered aligned MSA encoded as compact integer sequences (`255` = gap/ambiguous).
#[derive(Clone, Debug)]
pub struct Alignment {
    pub names: Vec<String>,
    pub seqs: Vec<Vec<u8>>,
    pub alphabet: Alphabet,
    pub raw_columns: usize,
    pub kept_columns: usize,
}

/// Encodes a DNA base to `0..4` (`A=0, C=1, G=2, T/U=3`) or `255` for gap/ambiguous.
#[inline]
fn encode_dna(b: u8) -> u8 {
    match b.to_ascii_uppercase() {
        b'A' => 0,
        b'C' => 1,
        b'G' => 2,
        b'T' | b'U' => 3,
        _ => 255,
    }
}

/// Encodes a standard amino acid to `0..20` in BLOSUM62 order (`ARNDCQEGHILKMFPSTWYV`) or `255`.
#[inline]
fn encode_aa(b: u8) -> u8 {
    match b.to_ascii_uppercase() {
        b'A' => 0,
        b'R' => 1,
        b'N' => 2,
        b'D' => 3,
        b'C' => 4,
        b'Q' => 5,
        b'E' => 6,
        b'G' => 7,
        b'H' => 8,
        b'I' => 9,
        b'L' => 10,
        b'K' => 11,
        b'M' => 12,
        b'F' => 13,
        b'P' => 14,
        b'S' => 15,
        b'T' => 16,
        b'W' => 17,
        b'Y' => 18,
        b'V' => 19,
        _ => 255,
    }
}

/// Exact NCBI BLOSUM62 integer substitution matrix in order `A R N D C Q E G H I L K M F P S T W Y V`.
pub const BLOSUM62: [[i8; 20]; 20] = [
    //A   R   N   D   C   Q   E   G   H   I   L   K   M   F   P   S   T   W   Y   V
    [ 4, -1, -2, -2,  0, -1, -1,  0, -2, -1, -1, -1, -1, -2, -1,  1,  0, -3, -2,  0], // A
    [-1,  5,  0, -2, -3,  1,  0, -2,  0, -3, -2,  2, -1, -3, -2, -1, -1, -3, -2, -3], // R
    [-2,  0,  6,  1, -3,  0,  0,  0,  1, -3, -3,  0, -2, -3, -2,  1,  0, -4, -2, -3], // N
    [-2, -2,  1,  6, -3,  0,  2, -1, -1, -3, -4, -1, -3, -3, -1,  0, -1, -4, -3, -3], // D
    [ 0, -3, -3, -3,  9, -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1], // C
    [-1,  1,  0,  0, -3,  5,  2, -2,  0, -3, -2,  1,  0, -3, -1,  0, -1, -2, -1, -2], // Q
    [-1,  0,  0,  2, -4,  2,  5, -2,  0, -3, -3,  1, -2, -3, -1,  0, -1, -3, -2, -2], // E
    [ 0, -2,  0, -1, -3, -2, -2,  6, -2, -4, -4, -2, -3, -3, -2,  0, -2, -2, -3, -3], // G
    [-2,  0,  1, -1, -3,  0,  0, -2,  8, -3, -3, -1, -2, -1, -2, -1, -2, -2,  2, -3], // H
    [-1, -3, -3, -3, -1, -3, -3, -4, -3,  4,  2, -3,  1,  0, -3, -2, -1, -3, -1,  3], // I
    [-1, -2, -3, -4, -1, -2, -3, -4, -3,  2,  4, -2,  2,  0, -3, -2, -1, -2, -1,  1], // L
    [-1,  2,  0, -1, -3,  1,  1, -2, -1, -3, -2,  5, -1, -3, -1,  0, -1, -3, -2, -2], // K
    [-1, -1, -2, -3, -1,  0, -2, -3, -2,  1,  2, -1,  5,  0, -2, -1, -1, -1, -1,  1], // M
    [-2, -3, -3, -3, -2, -3, -3, -3, -1,  0,  0, -3,  0,  6, -4, -2, -2,  1,  3, -1], // F
    [-1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4,  7, -1, -1, -4, -3, -2], // P
    [ 1, -1,  1,  0, -1,  0,  0,  0, -1, -2, -2,  0, -1, -2, -1,  4,  1, -3, -2, -2], // S
    [ 0, -1,  0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1,  1,  5, -2, -2,  0], // T
    [-3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1,  1, -4, -3, -2, 11,  2, -3], // W
    [-2, -2, -2, -3, -2, -1, -2, -3,  2, -1, -1, -2, -1,  3, -3, -2, -2,  2,  7, -1], // Y
    [ 0, -3, -3, -3, -1, -2, -2, -3, -3,  3,  1, -2,  1, -1, -2, -2,  0, -3, -1,  4], // V
];

/// Empirical equilibrium amino acid frequencies (Whelan & Goldman 2001 WAG) in order `ARNDCQEGHILKMFPSTWYV`.
const AA_PI: [f64; 20] = [
    0.086628, 0.043972, 0.039089, 0.057045, 0.019308,
    0.036728, 0.058059, 0.083252, 0.024431, 0.048466,
    0.086209, 0.062029, 0.019503, 0.038432, 0.045763,
    0.069518, 0.061013, 0.014386, 0.035274, 0.070896,
];

/// Published Whelan & Goldman (2001) WAG symmetric exchangeability matrix (lower triangle, row-major
/// for `i = 1..20`, `j = 0..i`) in order `ARNDCQEGHILKMFPSTWYV`.
const WAG_LOWER: [f64; 190] = [
    // R
    0.551571,
    // N
    0.509848, 0.635346,
    // D
    0.738998, 0.147304, 5.429420,
    // C
    1.027040, 0.528191, 0.265256, 0.030295,
    // Q
    0.908598, 3.035500, 1.543640, 0.616783, 0.098818,
    // E
    1.582850, 0.439157, 0.947198, 6.174160, 0.021352, 5.469470,
    // G
    1.416720, 0.584665, 1.125560, 0.865584, 0.306674, 0.330052, 0.567717,
    // H
    0.316954, 2.137150, 3.956290, 0.930676, 0.248972, 4.294110, 0.570025, 0.249410,
    // I
    0.193335, 0.186979, 0.554236, 0.039437, 0.170135, 0.113917, 0.127395, 0.030450, 0.138190,
    // L
    0.397915, 0.497671, 0.131528, 0.084805, 0.384287, 0.869489, 0.154263, 0.061304, 0.499462,
    3.170970,
    // K
    0.906265, 5.351420, 3.012010, 0.479855, 0.074034, 3.894900, 2.584430, 0.373558, 0.890432,
    0.323832, 0.257555,
    // M
    0.893496, 0.683162, 0.198221, 0.103754, 0.390482, 1.545260, 0.315124, 0.174100, 0.404141,
    4.257460, 4.854020, 0.934276,
    // F
    0.210494, 0.102711, 0.096162, 0.046730, 0.398020, 0.099921, 0.081134, 0.049931, 0.679371,
    1.059470, 2.115170, 0.088836, 1.190630,
    // P
    1.438550, 0.679489, 0.195081, 0.423984, 0.109404, 0.933372, 0.682355, 0.243570, 0.696198,
    0.099929, 0.415844, 0.556896, 0.171329, 0.161444,
    // S
    3.370790, 1.224190, 3.974230, 1.071760, 1.407660, 1.028870, 0.704939, 1.341820, 0.740169,
    0.319440, 0.344739, 0.967130, 0.493905, 0.545931, 1.613280,
    // T
    2.121110, 0.554413, 2.030060, 0.374866, 0.512984, 0.857928, 0.822765, 0.225833, 0.473307,
    1.458160, 0.326622, 1.386980, 1.516120, 0.171903, 0.795384, 4.378020,
    // W
    0.113133, 1.163920, 0.071917, 0.129767, 0.717070, 0.215737, 0.156557, 0.336983, 0.262569,
    0.212483, 0.665309, 0.137505, 0.515706, 1.529640, 0.139405, 0.523742, 0.110864,
    // Y
    0.240735, 0.381533, 1.086000, 0.325711, 0.543833, 0.227710, 0.196303, 0.103604, 3.873440,
    0.420170, 0.398618, 0.133264, 0.428437, 6.454280, 0.216046, 0.786993, 0.291148, 2.485390,
    // V
    2.006010, 0.251849, 0.196246, 0.152335, 1.002140, 0.301281, 0.588731, 0.187247, 0.118358,
    7.821300, 1.800340, 0.305434, 2.058450, 0.649892, 0.314887, 0.232739, 1.388230, 0.365369,
    0.314730,
];

/// Precomputed eigendecomposition of the reversible Whelan & Goldman (2001) WAG rate matrix.
pub struct WagModel {
    pub(crate) pi: [f64; 20],
    pub(crate) sqrt_pi: [f64; 20],
    pub(crate) inv_sqrt_pi: [f64; 20],
    pub(crate) eigvals: [f64; 20],
    pub(crate) eigvecs: [[f64; 20]; 20], // columns are orthonormal eigenvectors of Pi^{1/2} Q Pi^{-1/2}
    pub(crate) rand_blosum: f64,
}

impl WagModel {
    /// Constructs and eigendecomposes the unit-rate reversible WAG substitution model.
    pub fn new() -> Self {
        let sum_pi: f64 = AA_PI.iter().sum();
        let mut pi = [0.0f64; 20];
        let mut sqrt_pi = [0.0f64; 20];
        let mut inv_sqrt_pi = [0.0f64; 20];
        for i in 0..20 {
            pi[i] = AA_PI[i] / sum_pi;
            sqrt_pi[i] = pi[i].sqrt();
            inv_sqrt_pi[i] = 1.0 / sqrt_pi[i];
        }

        // Expected random BLOSUM62 score under equilibrium frequencies.
        let mut rand_blosum = 0.0;
        for i in 0..20 {
            for j in 0..20 {
                rand_blosum += pi[i] * pi[j] * BLOSUM62[i][j] as f64;
            }
        }

        // Unpack symmetric WAG exchangeability matrix S.
        let mut s_mat = [[0.0f64; 20]; 20];
        let mut idx = 0usize;
        for i in 1..20 {
            for j in 0..i {
                let v = WAG_LOWER[idx];
                s_mat[i][j] = v;
                s_mat[j][i] = v;
                idx += 1;
            }
        }

        // Build reversible rate matrix Q_ij = S_ij * pi_j.
        let mut q = [[0.0f64; 20]; 20];
        let mut mean_rate = 0.0;
        for i in 0..20 {
            let mut row_off = 0.0;
            for j in 0..20 {
                if i != j {
                    let rate = s_mat[i][j] * pi[j];
                    q[i][j] = rate;
                    row_off += rate;
                }
            }
            q[i][i] = -row_off;
            mean_rate += pi[i] * row_off;
        }
        // Normalize Q so average substitution rate equals 1.0 substitution per site per unit branch length.
        for i in 0..20 {
            for j in 0..20 {
                q[i][j] /= mean_rate;
            }
        }

        // Symmetrize: A = Pi^{1/2} Q Pi^{-1/2}.
        let mut a = [[0.0f64; 20]; 20];
        for i in 0..20 {
            for j in 0..20 {
                a[i][j] = sqrt_pi[i] * q[i][j] * inv_sqrt_pi[j];
            }
        }
        // Enforce exact numerical symmetry.
        for i in 0..20 {
            for j in (i + 1)..20 {
                let avg = 0.5 * (a[i][j] + a[j][i]);
                a[i][j] = avg;
                a[j][i] = avg;
            }
        }

        let (eigvals, eigvecs) = jacobi_eigen_20(&a);
        Self {
            pi,
            sqrt_pi,
            inv_sqrt_pi,
            eigvals,
            eigvecs,
            rand_blosum,
        }
    }

    /// Evaluates transition matrix `P(t) = exp(Q t)`, first derivative `P'(t)`, and second derivative `P''(t)`.
    fn transition_derivs(&self, t: f64) -> ([[f64; 20]; 20], [[f64; 20]; 20], [[f64; 20]; 20]) {
        let mut e0 = [0.0f64; 20];
        let mut e1 = [0.0f64; 20];
        let mut e2 = [0.0f64; 20];
        for k in 0..20 {
            let lam = self.eigvals[k];
            let ex = (lam * t).exp();
            e0[k] = ex;
            e1[k] = lam * ex;
            e2[k] = lam * lam * ex;
        }
        let mut p = [[0.0f64; 20]; 20];
        let mut dp = [[0.0f64; 20]; 20];
        let mut d2p = [[0.0f64; 20]; 20];
        for i in 0..20 {
            let vi = &self.eigvecs[i];
            for j in i..20 {
                let vj = &self.eigvecs[j];
                let mut s0 = 0.0;
                let mut s1 = 0.0;
                let mut s2 = 0.0;
                for k in 0..20 {
                    let prod = vi[k] * vj[k];
                    s0 += prod * e0[k];
                    s1 += prod * e1[k];
                    s2 += prod * e2[k];
                }
                // P_ij = inv_sqrt_pi[i] * s0 * sqrt_pi[j]
                let f_ij = self.inv_sqrt_pi[i] * self.sqrt_pi[j];
                p[i][j] = (s0 * f_ij).max(1e-15);
                dp[i][j] = s1 * f_ij;
                d2p[i][j] = s2 * f_ij;
                if j != i {
                    let f_ji = self.inv_sqrt_pi[j] * self.sqrt_pi[i];
                    p[j][i] = (s0 * f_ji).max(1e-15);
                    dp[j][i] = s1 * f_ji;
                    d2p[j][i] = s2 * f_ji;
                }
            }
        }
        (p, dp, d2p)
    }

    /// Computes exact 1D maximum-likelihood evolutionary distance from a 20x20 observed substitution count table.
    pub fn ml_distance(&self, counts: &[[u32; 20]; 20], total_w: u32, diff_w: u32) -> f64 {
        if total_w == 0 {
            return 1.0;
        }
        if diff_w == 0 {
            return 0.0;
        }
        let p_obs = diff_w as f64 / total_w as f64;
        // Initialize from Kimura protein approximation.
        let inner = (1.0 - p_obs - 0.2 * p_obs * p_obs).max(0.02);
        let mut t = (-inner.ln()).clamp(1e-4, 4.5);

        // Collect nonzero (i, j, count) pairs once for fast Newton-Raphson iterations.
        let mut nz: Vec<(usize, usize, f64)> = Vec::with_capacity(64);
        for i in 0..20 {
            for j in 0..20 {
                let c = counts[i][j];
                if c > 0 {
                    nz.push((i, j, c as f64));
                }
            }
        }

        for _ in 0..25 {
            let (p, dp, d2p) = self.transition_derivs(t);
            let mut g1 = 0.0;
            let mut g2 = 0.0;
            for &(i, j, c) in &nz {
                let pij = p[i][j];
                let r1 = dp[i][j] / pij;
                let r2 = d2p[i][j] / pij - r1 * r1;
                g1 += c * r1;
                g2 += c * r2;
            }
            if g1.abs() < 1e-8 {
                break;
            }
            let step = if g2 < -1e-9 {
                -g1 / g2
            } else {
                // Fallback gradient ascent step if curvature is non-concave.
                0.05 * g1.signum()
            };
            let clamped_step = step.clamp(-0.5, 0.5);
            let next_t = (t + clamped_step).clamp(1e-6, 5.0);
            if (next_t - t).abs() < 1e-8 {
                t = next_t;
                break;
            }
            t = next_t;
        }
        let _ = self.pi[0];
        t
    }
}

/// Jacobi eigendecomposition for a 20x20 real symmetric matrix.
fn jacobi_eigen_20(mat: &[[f64; 20]; 20]) -> ([f64; 20], [[f64; 20]; 20]) {
    let mut a = *mat;
    let mut v = [[0.0f64; 20]; 20];
    for i in 0..20 {
        v[i][i] = 1.0;
    }

    for _ in 0..4000 {
        let mut max_off = 0.0;
        let mut p = 0usize;
        let mut q = 1usize;
        for i in 0..20 {
            for j in (i + 1)..20 {
                let val = a[i][j].abs();
                if val > max_off {
                    max_off = val;
                    p = i;
                    q = j;
                }
            }
        }
        if max_off < 1e-13 {
            break;
        }
        let app = a[p][p];
        let aqq = a[q][q];
        let apq = a[p][q];
        let tau = (aqq - app) / (2.0 * apq);
        let t = if tau >= 0.0 {
            1.0 / (tau + (1.0 + tau * tau).sqrt())
        } else {
            -1.0 / (-tau + (1.0 + tau * tau).sqrt())
        };
        let c = 1.0 / (1.0 + t * t).sqrt();
        let s = t * c;

        a[p][p] = app - t * apq;
        a[q][q] = aqq + t * apq;
        a[p][q] = 0.0;
        a[q][p] = 0.0;

        for k in 0..20 {
            if k != p && k != q {
                let akp = a[k][p];
                let akq = a[k][q];
                a[k][p] = c * akp - s * akq;
                a[p][k] = a[k][p];
                a[k][q] = s * akp + c * akq;
                a[q][k] = a[k][q];
            }
        }
        for k in 0..20 {
            let vkp = v[k][p];
            let vkq = v[k][q];
            v[k][p] = c * vkp - s * vkq;
            v[k][q] = s * vkp + c * vkq;
        }
    }

    let mut evals = [0.0f64; 20];
    for i in 0..20 {
        evals[i] = a[i][i];
    }
    (evals, v)
}

impl Alignment {
    /// Loads a FASTA MSA (plain or `.gz`), auto-detects alphabet if requested, and filters columns
    /// whose gap/ambiguous fraction exceeds `max_gap`.
    pub fn from_fasta(path: &Path, alphabet: Alphabet, max_gap: f64) -> Result<Self, String> {
        let mut names: Vec<String> = Vec::new();
        let mut raw_seqs: Vec<Vec<u8>> = Vec::new();
        for_each_fasta_record(path, |hdr, seq| {
            names.push(hdr.to_string());
            raw_seqs.push(seq.to_vec());
        })?;
        Self::from_raw(names, raw_seqs, alphabet, max_gap)
    }

    /// Constructs a gap-filtered alignment from in-memory sequences.
    pub fn from_raw(
        names: Vec<String>,
        raw_seqs: Vec<Vec<u8>>,
        alphabet: Alphabet,
        max_gap: f64,
    ) -> Result<Self, String> {
        if names.len() < 2 {
            return Err("MSA requires at least 2 aligned sequences".to_string());
        }
        let raw_cols = raw_seqs[0].len();
        if raw_cols == 0 {
            return Err("MSA sequences are empty".to_string());
        }
        for (i, s) in raw_seqs.iter().enumerate() {
            if s.len() != raw_cols {
                return Err(format!(
                    "unaligned MSA: sequence '{}' has length {}, expected {}",
                    names[i],
                    s.len(),
                    raw_cols
                ));
            }
        }

        let detected = match alphabet {
            Alphabet::Auto => detect_alphabet(&raw_seqs),
            other => other,
        };

        let n_taxa = names.len();
        let max_allowed_gaps = ((n_taxa as f64) * max_gap.clamp(0.0, 1.0)).floor() as usize;

        // Identify columns passing the gap threshold.
        let mut kept_indices = Vec::with_capacity(raw_cols);
        for c in 0..raw_cols {
            let mut gaps = 0usize;
            for s in &raw_seqs {
                let enc = match detected {
                    Alphabet::Dna => encode_dna(s[c]),
                    _ => encode_aa(s[c]),
                };
                if enc == 255 {
                    gaps += 1;
                }
            }
            if gaps <= max_allowed_gaps {
                kept_indices.push(c);
            }
        }
        if kept_indices.is_empty() {
            return Err(format!(
                "no MSA columns survived --max-gap {:.2} filter (raw columns = {})",
                max_gap, raw_cols
            ));
        }

        let kept_columns = kept_indices.len();
        let mut seqs = Vec::with_capacity(n_taxa);
        for s in &raw_seqs {
            let mut enc_seq = Vec::with_capacity(kept_columns);
            for &c in &kept_indices {
                let code = match detected {
                    Alphabet::Dna => encode_dna(s[c]),
                    _ => encode_aa(s[c]),
                };
                enc_seq.push(code);
            }
            seqs.push(enc_seq);
        }

        Ok(Self {
            names,
            seqs,
            alphabet: detected,
            raw_columns: raw_cols,
            kept_columns,
        })
    }

    /// Resolves `DistanceModel::Auto` to `Kimura2P` (DNA) or `Blosum` (Protein).
    pub fn resolve_model(&self, model: DistanceModel) -> DistanceModel {
        match model {
            DistanceModel::Auto => match self.alphabet {
                Alphabet::Dna => DistanceModel::Kimura2P,
                _ => DistanceModel::Blosum,
            },
            other => other,
        }
    }

    /// Computes the full pairwise evolutionary distance matrix (parallelized across `threads`).
    pub fn distance_matrix(&self, model: DistanceModel, threads: usize) -> DistanceMatrix {
        let resolved = self.resolve_model(model);
        let weights = vec![1u32; self.kept_columns];
        let wag = if matches!(resolved, DistanceModel::Wag | DistanceModel::Blosum) {
            Some(WagModel::new())
        } else {
            None
        };
        compute_weighted_distances(&self.names, &self.seqs, &weights, resolved, wag.as_ref(), threads)
    }
}

fn detect_alphabet(seqs: &[Vec<u8>]) -> Alphabet {
    let mut dna_chars = 0usize;
    let mut valid_chars = 0usize;
    for s in seqs {
        for &b in s {
            let u = b.to_ascii_uppercase();
            if u.is_ascii_alphabetic() {
                valid_chars += 1;
                if matches!(u, b'A' | b'C' | b'G' | b'T' | b'U' | b'N') {
                    dna_chars += 1;
                }
            }
        }
    }
    if valid_chars > 0 && (dna_chars as f64 / valid_chars as f64) >= 0.95 {
        Alphabet::Dna
    } else {
        Alphabet::Protein
    }
}

/// Computes pairwise evolutionary distance between two encoded sequences with per-column integer weights.
#[inline]
fn pair_distance(
    a: &[u8],
    b: &[u8],
    weights: &[u32],
    model: DistanceModel,
    wag: Option<&WagModel>,
) -> f64 {
    const MAX_DIST: f64 = 5.0;
    let len = a.len();

    match model {
        DistanceModel::PDist => {
            let mut valid = 0u32;
            let mut diff = 0u32;
            for c in 0..len {
                let ca = a[c];
                let cb = b[c];
                if ca != 255 && cb != 255 {
                    let w = weights[c];
                    valid += w;
                    if ca != cb {
                        diff += w;
                    }
                }
            }
            if valid == 0 {
                1.0
            } else {
                diff as f64 / valid as f64
            }
        }
        DistanceModel::JukesCantor => {
            let mut valid = 0u32;
            let mut diff = 0u32;
            for c in 0..len {
                let ca = a[c];
                let cb = b[c];
                if ca < 4 && cb < 4 {
                    let w = weights[c];
                    valid += w;
                    if ca != cb {
                        diff += w;
                    }
                }
            }
            if valid == 0 {
                return MAX_DIST;
            }
            if diff == 0 {
                return 0.0;
            }
            let p = diff as f64 / valid as f64;
            let inner = 1.0 - (4.0 / 3.0) * p;
            if inner <= 1e-6 {
                MAX_DIST
            } else {
                (-0.75 * inner.ln()).min(MAX_DIST)
            }
        }
        DistanceModel::Kimura2P => {
            let mut valid = 0u32;
            let mut ts = 0u32;
            let mut tv = 0u32;
            for c in 0..len {
                let ca = a[c];
                let cb = b[c];
                if ca < 4 && cb < 4 {
                    let w = weights[c];
                    valid += w;
                    if ca != cb {
                        // A=0, C=1, G=2, T=3 => transitions satisfy (ca ^ cb) == 2.
                        if (ca ^ cb) == 2 {
                            ts += w;
                        } else {
                            tv += w;
                        }
                    }
                }
            }
            if valid == 0 {
                return MAX_DIST;
            }
            if ts == 0 && tv == 0 {
                return 0.0;
            }
            let p = ts as f64 / valid as f64;
            let q = tv as f64 / valid as f64;
            let t1 = 1.0 - 2.0 * p - q;
            let t2 = 1.0 - 2.0 * q;
            if t1 <= 1e-6 || t2 <= 1e-6 {
                MAX_DIST
            } else {
                (-0.5 * t1.ln() - 0.25 * t2.ln()).min(MAX_DIST)
            }
        }
        DistanceModel::Poisson | DistanceModel::Auto => {
            let mut valid = 0u32;
            let mut diff = 0u32;
            for c in 0..len {
                let ca = a[c];
                let cb = b[c];
                if ca != 255 && cb != 255 {
                    let w = weights[c];
                    valid += w;
                    if ca != cb {
                        diff += w;
                    }
                }
            }
            if valid == 0 {
                return MAX_DIST;
            }
            if diff == 0 {
                return 0.0;
            }
            let p = diff as f64 / valid as f64;
            let inner = 1.0 - p;
            if inner <= 1e-6 {
                MAX_DIST
            } else {
                (-inner.ln()).min(MAX_DIST)
            }
        }
        DistanceModel::Blosum => {
            let rand_b = wag.map(|m| m.rand_blosum).unwrap_or(-0.84);
            let mut valid = 0u32;
            let mut s_obs = 0i64;
            let mut s_self2 = 0i64;
            let mut diff = 0u32;
            for c in 0..len {
                let ca = a[c];
                let cb = b[c];
                if ca < 20 && cb < 20 {
                    let w = weights[c];
                    valid += w;
                    if ca != cb {
                        diff += w;
                    }
                    let wi = w as i64;
                    s_obs += wi * BLOSUM62[ca as usize][cb as usize] as i64;
                    s_self2 += wi
                        * (BLOSUM62[ca as usize][ca as usize] as i64
                            + BLOSUM62[cb as usize][cb as usize] as i64);
                }
            }
            if valid == 0 {
                return MAX_DIST;
            }
            if diff == 0 {
                return 0.0;
            }
            let s_self = 0.5 * s_self2 as f64;
            let s_rand = valid as f64 * rand_b;
            let denom = s_self - s_rand;
            if denom <= 1e-9 {
                return MAX_DIST;
            }
            let frac = (s_obs as f64 - s_rand) / denom;
            if frac <= 1e-6 {
                MAX_DIST
            } else {
                // Sonnhammer & Hollich (2005) Scoredist calibration factor (1.337) converts
                // normalized BLOSUM62 log-similarity into substitutions per site.
                (-1.337 * frac.ln()).clamp(0.0, MAX_DIST)
            }
        }
        DistanceModel::Wag => {
            let mut counts = [[0u32; 20]; 20];
            let mut valid = 0u32;
            let mut diff = 0u32;
            for c in 0..len {
                let ca = a[c];
                let cb = b[c];
                if ca < 20 && cb < 20 {
                    let w = weights[c];
                    valid += w;
                    if ca != cb {
                        diff += w;
                    }
                    counts[ca as usize][cb as usize] += w;
                }
            }
            match wag {
                Some(m) => m.ml_distance(&counts, valid, diff),
                None => {
                    if valid == 0 {
                        MAX_DIST
                    } else if diff == 0 {
                        0.0
                    } else {
                        (-(1.0 - diff as f64 / valid as f64).max(1e-6).ln()).min(MAX_DIST)
                    }
                }
            }
        }
    }
}

fn compute_weighted_distances(
    names: &[String],
    seqs: &[Vec<u8>],
    weights: &[u32],
    model: DistanceModel,
    wag: Option<&WagModel>,
    threads: usize,
) -> DistanceMatrix {
    let n = names.len();
    let mut data = vec![0.0f64; n * n];
    if threads <= 1 || n < 16 {
        for i in 0..n {
            for j in (i + 1)..n {
                let d = pair_distance(&seqs[i], &seqs[j], weights, model, wag);
                data[i * n + j] = d;
                data[j * n + i] = d;
            }
        }
        return DistanceMatrix {
            names: names.to_vec(),
            data,
        };
    }

    let next_row = AtomicUsize::new(0);
    let n_threads = threads.min(n);
    let mut row_results: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n];

    thread::scope(|s| {
        let mut handles = Vec::with_capacity(n_threads);
        for _ in 0..n_threads {
            let next_ref = &next_row;
            handles.push(s.spawn(move || {
                let mut local = Vec::new();
                loop {
                    let i = next_ref.fetch_add(1, Ordering::Relaxed);
                    if i >= n {
                        break;
                    }
                    let mut row = Vec::with_capacity(n - i - 1);
                    for j in (i + 1)..n {
                        let d = pair_distance(&seqs[i], &seqs[j], weights, model, wag);
                        row.push((j, d));
                    }
                    local.push((i, row));
                }
                local
            }));
        }
        for h in handles {
            for (i, row) in h.join().expect("distance worker panicked") {
                row_results[i] = row;
            }
        }
    });

    for (i, row) in row_results.into_iter().enumerate() {
        for (j, d) in row {
            data[i * n + j] = d;
            data[j * n + i] = d;
        }
    }

    DistanceMatrix {
        names: names.to_vec(),
        data,
    }
}

/// Deterministic SplitMix64 PRNG for reproducible per-replicate bootstrap column sampling.
struct SplitMix64(u64);

impl SplitMix64 {
    #[inline]
    fn mix64(mut z: u64) -> u64 {
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// Derives an independent stream state for replicate `stream` from `seed` via avalanche mixing,
    /// avoiding linear Weyl-step overlap between consecutive replicates.
    fn derive(seed: u64, stream: u64) -> Self {
        let s = Self::mix64(stream.wrapping_add(1).wrapping_mul(0x9E37_79B9_7F4A_7C15));
        Self(Self::mix64(seed ^ s))
    }

    #[inline]
    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        Self::mix64(self.0)
    }

    #[inline]
    fn gen_range(&mut self, upper: usize) -> usize {
        (self.next_u64() as usize) % upper
    }
}

/// Annotates internal edges of `ref_tree` with Felsenstein nonparametric bootstrap support (`0.00..=1.00`),
/// parallelized across `threads`.
pub fn run_bootstrap(
    aln: &Alignment,
    ref_tree: &mut Tree,
    model: DistanceModel,
    method: BuildMethod,
    use_nni: bool,
    replicates: usize,
    threads: usize,
    seed: u64,
) -> Result<(), String> {
    if replicates == 0 || aln.names.len() < 4 {
        return Ok(());
    }
    let resolved = aln.resolve_model(model);
    let wag = if matches!(resolved, DistanceModel::Wag | DistanceModel::Blosum) {
        Some(WagModel::new())
    } else {
        None
    };

    // Build canonical taxon index map sorted by name so splits match deterministically.
    let mut sorted_names = aln.names.clone();
    sorted_names.sort();
    let taxon_to_idx: HashMap<String, usize> = sorted_names
        .iter()
        .enumerate()
        .map(|(i, s)| (s.clone(), i))
        .collect();

    let ref_edge_splits = extract_nontrivial_edge_splits(ref_tree, &taxon_to_idx)?;
    if ref_edge_splits.is_empty() {
        return Ok(());
    }

    let n_edges = ref_edge_splits.len();
    let next_rep = AtomicUsize::new(0);
    let n_threads = threads.max(1).min(replicates);
    let mut total_hits = vec![0usize; n_edges];

    thread::scope(|s| {
        let mut handles = Vec::with_capacity(n_threads);
        for _ in 0..n_threads {
            let next_ref = &next_rep;
            let splits_ref = &ref_edge_splits;
            let t2i_ref = &taxon_to_idx;
            let wag_ref = wag.as_ref();
            handles.push(s.spawn(move || {
                let mut local_hits = vec![0usize; n_edges];
                let n_taxa = aln.names.len();
                let n_cols = aln.kept_columns;
                let mut col_counts = vec![0u32; n_cols];
                let mut active_cols = Vec::with_capacity(n_cols);
                let mut active_weights = Vec::with_capacity(n_cols);
                let mut sub_seqs: Vec<Vec<u8>> = (0..n_taxa)
                    .map(|_| Vec::with_capacity(n_cols))
                    .collect();

                loop {
                    let rep = next_ref.fetch_add(1, Ordering::Relaxed);
                    if rep >= replicates {
                        break;
                    }
                    let mut rng = SplitMix64::derive(seed, rep as u64);
                    col_counts.fill(0);
                    for _ in 0..n_cols {
                        let c = rng.gen_range(n_cols);
                        col_counts[c] += 1;
                    }

                    // Pack active columns into contiguous slices for cache-friendly pairwise scanning.
                    active_cols.clear();
                    active_weights.clear();
                    for (c, &w) in col_counts.iter().enumerate() {
                        if w > 0 {
                            active_cols.push(c);
                            active_weights.push(w);
                        }
                    }
                    for i in 0..n_taxa {
                        let dst = &mut sub_seqs[i];
                        dst.clear();
                        let src = &aln.seqs[i];
                        for &c in &active_cols {
                            dst.push(src[c]);
                        }
                    }

                    let dm = compute_weighted_distances(
                        &aln.names,
                        &sub_seqs,
                        &active_weights,
                        resolved,
                        wag_ref,
                        1,
                    );
                    let mut rep_tree = Tree::build_distance_tree(&dm, method);
                    if use_nni {
                        rep_tree.bme_nni_refine(&dm);
                    }
                    if let Ok(rep_splits) = extract_nontrivial_split_set(&rep_tree, t2i_ref) {
                        for (idx, (_, sp)) in splits_ref.iter().enumerate() {
                            if rep_splits.contains(sp) {
                                local_hits[idx] += 1;
                            }
                        }
                    }
                }
                local_hits
            }));
        }
        for h in handles {
            let local = h.join().expect("bootstrap worker panicked");
            for i in 0..n_edges {
                total_hits[i] += local[i];
            }
        }
    });

    for (idx, &((u, v), _)) in ref_edge_splits.iter().enumerate() {
        let sup = total_hits[idx] as f64 / replicates as f64;
        ref_tree.set_edge_support(u, v, Some(sup));
    }
    Ok(())
}
