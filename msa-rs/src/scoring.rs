//! Substitution matrices, residue encoding, affine gap penalties, and exact bit-parallel Sum-of-Pairs scoring.

/// Sequence alphabet supported by `msa-rs`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Alphabet {
    /// DNA/RNA alphabet: `A=0, C=1, G=2, T/U=3, N=4` (5 symbols).
    Dna,
    /// Protein alphabet: 20 standard amino acids `0..20` plus `X=20` (21 symbols).
    Protein,
}

pub const DNA_ALPHA: usize = 5;
pub const PROT_ALPHA: usize = 21;
pub const MAX_ALPHA: usize = 21;
/// Sentinel code representing a gap (`'-'`) in encoded aligned sequences.
pub const GAP_CODE: u8 = 255;

impl Alphabet {
    #[inline]
    pub fn size(self) -> usize {
        match self {
            Alphabet::Dna => DNA_ALPHA,
            Alphabet::Protein => PROT_ALPHA,
        }
    }

    #[inline]
    pub fn as_str(self) -> &'static str {
        match self {
            Alphabet::Dna => "dna",
            Alphabet::Protein => "protein",
        }
    }

    /// Encodes an ASCII residue byte into `0..self.size()`.
    #[inline]
    pub fn encode(self, b: u8) -> u8 {
        match self {
            Alphabet::Dna => match b.to_ascii_uppercase() {
                b'A' => 0,
                b'C' => 1,
                b'G' => 2,
                b'T' | b'U' => 3,
                _ => 4,
            },
            Alphabet::Protein => match b.to_ascii_uppercase() {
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
                _ => 20,
            },
        }
    }
}

/// Substitution matrix and affine gap scoring parameters.
#[derive(Clone, Debug)]
pub struct ScoringParams {
    pub alphabet: Alphabet,
    /// Symmetric substitution matrix stored in row-major `[MAX_ALPHA][MAX_ALPHA]`.
    pub matrix: [[f32; MAX_ALPHA]; MAX_ALPHA],
    /// Interior gap opening penalty (negative value).
    pub gap_open: f32,
    /// Interior gap extension penalty per column (negative value).
    pub gap_extend: f32,
    /// Scaling factor applied to terminal gap-open penalties (e.g. `0.35`).
    pub terminal_open_scale: f32,
    /// Scaling factor applied to terminal gap-extend penalties (e.g. `0.5`).
    pub terminal_extend_scale: f32,
}

/// Standard NCBI BLOSUM62 21x21 integer matrix in order `A R N D C Q E G H I L K M F P S T W Y V X`.
pub const BLOSUM62: [[i8; 21]; 21] = [
    // A   R   N   D   C   Q   E   G   H   I   L   K   M   F   P   S   T   W   Y   V   X
    [  4, -1, -2, -2,  0, -1, -1,  0, -2, -1, -1, -1, -1, -2, -1,  1,  0, -3, -2,  0,  0], // A
    [ -1,  5,  0, -2, -3,  1,  0, -2,  0, -3, -2,  2, -1, -3, -2, -1, -1, -3, -2, -3, -1], // R
    [ -2,  0,  6,  1, -3,  0,  0,  0,  1, -3, -3,  0, -2, -3, -2,  1,  0, -4, -2, -3, -1], // N
    [ -2, -2,  1,  6, -3,  0,  2, -1, -1, -3, -4, -1, -3, -3, -1,  0, -1, -4, -3, -3, -1], // D
    [  0, -3, -3, -3,  9, -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1, -2], // C
    [ -1,  1,  0,  0, -3,  5,  2, -2,  0, -3, -2,  1,  0, -3, -1,  0, -1, -2, -1, -2, -1], // Q
    [ -1,  0,  0,  2, -4,  2,  5, -2,  0, -3, -3,  1, -2, -3, -1,  0, -1, -3, -2, -2, -1], // E
    [  0, -2,  0, -1, -3, -2, -2,  6, -2, -4, -4, -2, -3, -3, -2,  0, -2, -2, -3, -3, -1], // G
    [ -2,  0,  1, -1, -3,  0,  0, -2,  8, -3, -3, -1, -2, -1, -2, -1, -2, -2,  2, -3, -1], // H
    [ -1, -3, -3, -3, -1, -3, -3, -4, -3,  4,  2, -3,  1,  0, -3, -2, -1, -3, -1,  3, -1], // I
    [ -1, -2, -3, -4, -1, -2, -3, -4, -3,  2,  4, -2,  2,  0, -3, -2, -1, -2, -1,  1, -1], // L
    [ -1,  2,  0, -1, -3,  1,  1, -2, -1, -3, -2,  5, -1, -3, -1,  0, -1, -3, -2, -2, -1], // K
    [ -1, -1, -2, -3, -1,  0, -2, -3, -2,  1,  2, -1,  5,  0, -2, -1, -1, -1, -1,  1, -1], // M
    [ -2, -3, -3, -3, -2, -3, -3, -3, -1,  0,  0, -3,  0,  6, -4, -2, -2,  1,  3, -1, -1], // F
    [ -1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4,  7, -1, -1, -4, -3, -2, -2], // P
    [  1, -1,  1,  0, -1,  0,  0,  0, -1, -2, -2,  0, -1, -2, -1,  4,  1, -3, -2, -2,  0], // S
    [  0, -1,  0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1,  1,  5, -2, -2,  0,  0], // T
    [ -3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1,  1, -4, -3, -2, 11,  2, -3, -2], // W
    [ -2, -2, -2, -3, -2, -1, -2, -3,  2, -1, -1, -2, -1,  3, -3, -2, -2,  2,  7, -1, -1], // Y
    [  0, -3, -3, -3, -1, -2, -2, -3, -3,  3,  1, -2,  1, -1, -2, -2,  0, -3, -1,  4, -1], // V
    [  0, -1, -1, -1, -2, -1, -1, -1, -1, -1, -1, -1, -1, -1, -2,  0,  0, -2, -1, -1, -1], // X
];

/// Kimura-style DNA transition/transversion scoring matrix in order `A C G T N`.
pub const DNA_MATRIX: [[f32; 5]; 5] = [
    //   A     C     G     T     N
    [  4.0, -3.0, -1.0, -3.0, -0.5], // A
    [ -3.0,  4.0, -3.0, -1.0, -0.5], // C
    [ -1.0, -3.0,  4.0, -3.0, -0.5], // G
    [ -3.0, -1.0, -3.0,  4.0, -0.5], // T
    [ -0.5, -0.5, -0.5, -0.5, -0.5], // N
];

impl ScoringParams {
    /// Default scoring parameters for the given alphabet.
    pub fn default_for(alphabet: Alphabet) -> Self {
        let mut matrix = [[0.0f32; MAX_ALPHA]; MAX_ALPHA];
        match alphabet {
            Alphabet::Dna => {
                for i in 0..DNA_ALPHA {
                    for j in 0..DNA_ALPHA {
                        matrix[i][j] = DNA_MATRIX[i][j];
                    }
                }
                Self {
                    alphabet,
                    matrix,
                    gap_open: -16.0,
                    gap_extend: -1.0,
                    terminal_open_scale: 0.35,
                    terminal_extend_scale: 0.5,
                }
            }
            Alphabet::Protein => {
                for i in 0..PROT_ALPHA {
                    for j in 0..PROT_ALPHA {
                        matrix[i][j] = BLOSUM62[i][j] as f32;
                    }
                }
                Self {
                    alphabet,
                    matrix,
                    gap_open: -11.0,
                    gap_extend: -1.0,
                    terminal_open_scale: 0.35,
                    terminal_extend_scale: 0.5,
                }
            }
        }
    }

    #[inline]
    pub fn sub(&self, a: u8, b: u8) -> f32 {
        self.matrix[a as usize][b as usize]
    }
}

/// Computes the exact classical affine-gap Sum-of-Pairs (SP) score across all unordered sequence pairs
/// using an `O(L * (K^2 + N * ceil(N/64)))` bit-parallel algorithm.
///
/// For each unordered pair `(s, t)`:
/// - Residue-vs-residue columns contribute `scoring.sub(s[c], t[c])`.
/// - Residue-vs-gap columns contribute `gap_extend` (or terminal-scaled `gap_extend` for leading/trailing gaps).
/// - Each contiguous gap run in `t` against `s` (ignoring mutually gapped `(-,-)` columns) pays `gap_open`
///   (or terminal-scaled `gap_open` when the gap is leading or trailing in `t`).
pub fn compute_sp_score(aligned_codes: &[Vec<u8>], scoring: &ScoringParams) -> f64 {
    let n = aligned_codes.len();
    if n < 2 {
        return 0.0;
    }
    let len = aligned_codes[0].len();
    if len == 0 {
        return 0.0;
    }
    let k = scoring.alphabet.size();
    let words = (n + 63) / 64;

    // Precompute first and last non-gap column index per sequence to distinguish terminal vs interior gaps.
    let mut first_res = vec![len; n];
    let mut last_res = vec![0usize; n];
    for (s, seq) in aligned_codes.iter().enumerate() {
        if let Some(first) = seq.iter().position(|&code| code != GAP_CODE) {
            first_res[s] = first;
            last_res[s] = seq.iter().rposition(|&code| code != GAP_CODE).unwrap_or(first);
        }
    }

    let mut valid_mask = vec![!0u64; words];
    let rem = n % 64;
    if rem != 0 {
        valid_mask[words - 1] = (1u64 << rem) - 1;
    }

    // For each sequence `s`, `in_gap_against[s * words + w]` has bit `t` set iff the most recent
    // non-`(-,-)` column between `s` and `t` had `(residue in s, gap in t)`.
    let mut in_gap_against = vec![0u64; n * words];
    let mut any_in_gap = false;
    let mut res_bits = vec![0u64; words];
    let mut gap_bits = vec![0u64; words];
    let mut term_gap_bits = vec![0u64; words];
    let mut int_gap_bits = vec![0u64; words];

    let mut sub_score: f64 = 0.0;
    let mut int_ext_pairs: u64 = 0;
    let mut term_ext_pairs: u64 = 0;
    let mut int_open_pairs: u64 = 0;
    let mut term_open_pairs: u64 = 0;

    let mut counts = [0u32; MAX_ALPHA];

    for c in 0..len {
        counts.fill(0);
        res_bits.fill(0);
        term_gap_bits.fill(0);
        int_gap_bits.fill(0);

        let mut n_res: u64 = 0;
        let mut n_term_gap: u64 = 0;
        let mut n_int_gap: u64 = 0;

        for s in 0..n {
            let code = aligned_codes[s][c];
            let w = s >> 6;
            let bit = 1u64 << (s & 63);
            if code != GAP_CODE {
                counts[code as usize] += 1;
                res_bits[w] |= bit;
                n_res += 1;
            } else if c < first_res[s] || c > last_res[s] {
                term_gap_bits[w] |= bit;
                n_term_gap += 1;
            } else {
                int_gap_bits[w] |= bit;
                n_int_gap += 1;
            }
        }

        // Exact unordered pair substitution sum in O(K^2).
        let mut col_sub: f64 = 0.0;
        for a in 0..k {
            let ca = counts[a] as f64;
            if ca == 0.0 {
                continue;
            }
            col_sub += 0.5 * ca * (ca - 1.0) * scoring.matrix[a][a] as f64;
            for b in (a + 1)..k {
                let cb = counts[b] as f64;
                if cb > 0.0 {
                    col_sub += ca * cb * scoring.matrix[a][b] as f64;
                }
            }
        }
        sub_score += col_sub;

        // If every sequence has a residue in column `c`, no gaps extend or open and all active
        // pairwise gap runs close simultaneously.
        if n_res == n as u64 {
            if any_in_gap {
                in_gap_against.fill(0);
                any_in_gap = false;
            }
            continue;
        }
        // If `n_res == 0` (all-gap column), state is completely unchanged.
        if n_res == 0 {
            continue;
        }

        for w in 0..words {
            gap_bits[w] = (!res_bits[w]) & valid_mask[w];
        }

        // Exact residue-vs-gap extension counts split by terminal vs interior gap in the gapped sequence.
        term_ext_pairs += n_res * n_term_gap;
        int_ext_pairs += n_res * n_int_gap;
        any_in_gap = true;

        // Exact gap-open tracking per sequence `s`.
        let only_int = n_term_gap == 0;
        let only_term = n_int_gap == 0;
        for s in 0..n {
            let row_off = s * words;
            let s_has_res = (res_bits[s >> 6] & (1u64 << (s & 63))) != 0;
            if s_has_res {
                if only_int {
                    for w in 0..words {
                        let prev = in_gap_against[row_off + w];
                        let g = gap_bits[w];
                        int_open_pairs += (g & !prev).count_ones() as u64;
                        in_gap_against[row_off + w] = g;
                    }
                } else if only_term {
                    for w in 0..words {
                        let prev = in_gap_against[row_off + w];
                        let g = gap_bits[w];
                        term_open_pairs += (g & !prev).count_ones() as u64;
                        in_gap_against[row_off + w] = g;
                    }
                } else {
                    for w in 0..words {
                        let prev = in_gap_against[row_off + w];
                        let g = gap_bits[w];
                        let newly_opened = g & !prev;
                        term_open_pairs += (newly_opened & term_gap_bits[w]).count_ones() as u64;
                        int_open_pairs += (newly_opened & int_gap_bits[w]).count_ones() as u64;
                        in_gap_against[row_off + w] = g;
                    }
                }
            } else {
                // Sequence `s` is gapped: clear bits for any `t` that has a residue, keep `(-,-)` unchanged.
                for w in 0..words {
                    in_gap_against[row_off + w] &= !res_bits[w];
                }
            }
        }
    }

    let g_open = scoring.gap_open as f64;
    let g_ext = scoring.gap_extend as f64;
    let t_open = g_open * scoring.terminal_open_scale as f64;
    let t_ext = g_ext * scoring.terminal_extend_scale as f64;

    sub_score
        + (int_open_pairs as f64) * g_open
        + (term_open_pairs as f64) * t_open
        + (int_ext_pairs as f64) * g_ext
        + (term_ext_pairs as f64) * t_ext
}

/// Summary quality metrics computed over a multiple sequence alignment.
#[derive(Clone, Debug)]
pub struct AlignmentMetrics {
    pub num_seqs: usize,
    pub aligned_len: usize,
    pub sp_score: f64,
    pub mean_sp_per_pair: f64,
    pub mean_conservation: f64,
    pub mean_shannon_entropy: f64,
    pub gap_fraction: f64,
    pub mean_pairwise_identity: f64,
}

/// Computes quality metrics (SP score, column conservation, Shannon entropy, gap fraction, pairwise identity).
pub fn compute_alignment_metrics(
    aligned_codes: &[Vec<u8>],
    scoring: &ScoringParams,
) -> AlignmentMetrics {
    let n = aligned_codes.len();
    let len = aligned_codes.first().map(|s| s.len()).unwrap_or(0);
    if n == 0 || len == 0 {
        return AlignmentMetrics {
            num_seqs: n,
            aligned_len: len,
            sp_score: 0.0,
            mean_sp_per_pair: 0.0,
            mean_conservation: 0.0,
            mean_shannon_entropy: 0.0,
            gap_fraction: 0.0,
            mean_pairwise_identity: 0.0,
        };
    }
    let sp_score = compute_sp_score(aligned_codes, scoring);
    let n_pairs = (n * n.saturating_sub(1)) / 2;
    let mean_sp_per_pair = if n_pairs > 0 {
        sp_score / n_pairs as f64
    } else {
        0.0
    };

    let k = scoring.alphabet.size();
    let mut total_gaps: u64 = 0;
    let mut sum_conservation: f64 = 0.0;
    let mut sum_entropy: f64 = 0.0;
    let mut non_empty_cols: usize = 0;
    let mut total_res_pairs: u64 = 0;
    let mut identical_res_pairs: u64 = 0;

    let mut counts = [0u32; MAX_ALPHA];
    for c in 0..len {
        counts.fill(0);
        let mut n_res = 0u32;
        for seq in aligned_codes {
            let code = seq[c];
            if code == GAP_CODE {
                total_gaps += 1;
            } else {
                counts[code as usize] += 1;
                n_res += 1;
            }
        }
        if n_res > 0 {
            non_empty_cols += 1;
            let max_c = *counts[..k].iter().max().unwrap_or(&0);
            sum_conservation += max_c as f64 / n_res as f64;
            let mut h = 0.0f64;
            for &cnt in &counts[..k] {
                if cnt > 0 {
                    let p = cnt as f64 / n_res as f64;
                    h -= p * p.log2();
                }
            }
            sum_entropy += h;

            let nr = n_res as u64;
            total_res_pairs += nr * (nr - 1) / 2;
            for &cnt in &counts[..k] {
                let c64 = cnt as u64;
                identical_res_pairs += c64 * c64.saturating_sub(1) / 2;
            }
        }
    }

    let gap_fraction = total_gaps as f64 / (n * len) as f64;
    let mean_conservation = if non_empty_cols > 0 {
        sum_conservation / non_empty_cols as f64
    } else {
        0.0
    };
    let mean_shannon_entropy = if non_empty_cols > 0 {
        sum_entropy / non_empty_cols as f64
    } else {
        0.0
    };
    let mean_pairwise_identity = if total_res_pairs > 0 {
        identical_res_pairs as f64 / total_res_pairs as f64
    } else {
        0.0
    };

    AlignmentMetrics {
        num_seqs: n,
        aligned_len: len,
        sp_score,
        mean_sp_per_pair,
        mean_conservation,
        mean_shannon_entropy,
        gap_fraction,
        mean_pairwise_identity,
    }
}
