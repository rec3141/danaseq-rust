//! Standard NCBI BLOSUM62 scoring matrix, amino-acid encoding, and Karlin-Altschul statistics.

pub const ALPHABET_SIZE: usize = 24;

/// Gap penalties matching BLASTP / DIAMOND defaults (`cost(k) = GAP_OPEN + k * GAP_EXTEND`).
pub const GAP_OPEN: i32 = 11;
pub const GAP_EXTEND: i32 = 1;

/// Karlin-Altschul gapped statistical parameters for BLOSUM62 with (11, 1) gap penalties.
pub const KA_LAMBDA: f64 = 0.267;
pub const KA_K: f64 = 0.041;
pub const KA_ALPHA: f64 = 1.9;
pub const KA_BETA: f64 = -30.0;

/// Canonical 24-letter NCBI BLOSUM62 alphabet order:
/// `A R N D C Q E G H I L K M F P S T W Y V B Z X *`
pub const AA_CHARS: [u8; ALPHABET_SIZE] = *b"ARNDCQEGHILKMFPSTWYVBZX*";

/// Encodes an ASCII amino-acid byte into a `0..24` BLOSUM62 matrix index.
/// Unknown or non-standard residues map to `22` (`X`), stop (`*`) maps to `23`.
#[inline(always)]
pub fn encode_aa(b: u8) -> u8 {
    AA_TO_IDX[b as usize]
}

const AA_TO_IDX: [u8; 256] = {
    let mut tbl = [22u8; 256]; // default: X
    tbl[b'A' as usize] = 0;
    tbl[b'a' as usize] = 0;
    tbl[b'R' as usize] = 1;
    tbl[b'r' as usize] = 1;
    tbl[b'N' as usize] = 2;
    tbl[b'n' as usize] = 2;
    tbl[b'D' as usize] = 3;
    tbl[b'd' as usize] = 3;
    tbl[b'C' as usize] = 4;
    tbl[b'c' as usize] = 4;
    tbl[b'Q' as usize] = 5;
    tbl[b'q' as usize] = 5;
    tbl[b'E' as usize] = 6;
    tbl[b'e' as usize] = 6;
    tbl[b'G' as usize] = 7;
    tbl[b'g' as usize] = 7;
    tbl[b'H' as usize] = 8;
    tbl[b'h' as usize] = 8;
    tbl[b'I' as usize] = 9;
    tbl[b'i' as usize] = 9;
    tbl[b'L' as usize] = 10;
    tbl[b'l' as usize] = 10;
    tbl[b'K' as usize] = 11;
    tbl[b'k' as usize] = 11;
    tbl[b'M' as usize] = 12;
    tbl[b'm' as usize] = 12;
    tbl[b'F' as usize] = 13;
    tbl[b'f' as usize] = 13;
    tbl[b'P' as usize] = 14;
    tbl[b'p' as usize] = 14;
    tbl[b'S' as usize] = 15;
    tbl[b's' as usize] = 15;
    tbl[b'T' as usize] = 16;
    tbl[b't' as usize] = 16;
    tbl[b'W' as usize] = 17;
    tbl[b'w' as usize] = 17;
    tbl[b'Y' as usize] = 18;
    tbl[b'y' as usize] = 18;
    tbl[b'V' as usize] = 19;
    tbl[b'v' as usize] = 19;
    tbl[b'B' as usize] = 20;
    tbl[b'b' as usize] = 20;
    tbl[b'Z' as usize] = 21;
    tbl[b'z' as usize] = 21;
    tbl[b'X' as usize] = 22;
    tbl[b'x' as usize] = 22;
    tbl[b'*' as usize] = 23;
    // J (Leu/Ile) maps to L; U (Sec) and O (Pyl) map to X (22).
    tbl[b'J' as usize] = 10;
    tbl[b'j' as usize] = 10;
    tbl
};

/// Standard NCBI BLOSUM62 substitution matrix over `A R N D C Q E G H I L K M F P S T W Y V B Z X *`.
#[rustfmt::skip]
pub const BLOSUM62: [[i8; ALPHABET_SIZE]; ALPHABET_SIZE] = [
    // A   R   N   D   C   Q   E   G   H   I   L   K   M   F   P   S   T   W   Y   V   B   Z   X   *
    [  4, -1, -2, -2,  0, -1, -1,  0, -2, -1, -1, -1, -1, -2, -1,  1,  0, -3, -2,  0, -2, -1, -1, -4], // A
    [ -1,  5,  0, -2, -3,  1,  0, -2,  0, -3, -2,  2, -1, -3, -2, -1, -1, -3, -2, -3, -1,  0, -1, -4], // R
    [ -2,  0,  6,  1, -3,  0,  0,  0,  1, -3, -3,  0, -2, -3, -2,  1,  0, -4, -2, -3,  3,  0, -1, -4], // N
    [ -2, -2,  1,  6, -3,  0,  2, -1, -1, -3, -4, -1, -3, -3, -1,  0, -1, -4, -3, -3,  4,  1, -1, -4], // D
    [  0, -3, -3, -3,  9, -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1, -3, -3, -1, -4], // C
    [ -1,  1,  0,  0, -3,  5,  2, -2,  0, -3, -2,  1,  0, -3, -1,  0, -1, -2, -1, -2,  0,  3, -1, -4], // Q
    [ -1,  0,  0,  2, -4,  2,  5, -2,  0, -3, -3,  1, -2, -3, -1,  0, -1, -3, -2, -2,  1,  4, -1, -4], // E
    [  0, -2,  0, -1, -3, -2, -2,  6, -2, -4, -4, -2, -3, -3, -2,  0, -2, -2, -3, -3, -1, -2, -1, -4], // G
    [ -2,  0,  1, -1, -3,  0,  0, -2,  8, -3, -3, -1, -2, -1, -2, -1, -2, -2,  2, -3,  0,  0, -1, -4], // H
    [ -1, -3, -3, -3, -1, -3, -3, -4, -3,  4,  2, -3,  1,  0, -3, -2, -1, -3, -1,  3, -3, -3, -1, -4], // I
    [ -1, -2, -3, -4, -1, -2, -3, -4, -3,  2,  4, -2,  2,  0, -3, -2, -1, -2, -1,  1, -4, -3, -1, -4], // L
    [ -1,  2,  0, -1, -3,  1,  1, -2, -1, -3, -2,  5, -1, -3, -1,  0, -1, -3, -2, -2,  0,  1, -1, -4], // K
    [ -1, -1, -2, -3, -1,  0, -2, -3, -2,  1,  2, -1,  5,  0, -2, -1, -1, -1, -1,  1, -3, -1, -1, -4], // M
    [ -2, -3, -3, -3, -2, -3, -3, -3, -1,  0,  0, -3,  0,  6, -4, -2, -2,  1,  3, -1, -3, -3, -1, -4], // F
    [ -1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4,  7, -1, -1, -4, -3, -2, -2, -1, -1, -4], // P
    [  1, -1,  1,  0, -1,  0,  0,  0, -1, -2, -2,  0, -1, -2, -1,  4,  1, -3, -2, -2,  0,  0, -1, -4], // S
    [  0, -1,  0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1,  1,  5, -2, -2,  0, -1, -1, -1, -4], // T
    [ -3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1,  1, -4, -3, -2, 11,  2, -3, -4, -3, -1, -4], // W
    [ -2, -2, -2, -3, -2, -1, -2, -3,  2, -1, -1, -2, -1,  3, -3, -2, -2,  2,  7, -1, -3, -2, -1, -4], // Y
    [  0, -3, -3, -3, -1, -2, -2, -3, -3,  3,  1, -2,  1, -1, -2, -2,  0, -3, -1,  4, -3, -2, -1, -4], // V
    [ -2, -1,  3,  4, -3,  0,  1, -1,  0, -3, -4,  0, -3, -3, -2,  0, -1, -4, -3, -3,  4,  1, -1, -4], // B
    [ -1,  0,  0,  1, -3,  3,  4, -2,  0, -3, -3,  1, -1, -3, -1,  0, -1, -3, -2, -2,  1,  4, -1, -4], // Z
    [ -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -4], // X
    [ -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4,  1], // *
];

/// Returns the BLOSUM62 score for two encoded amino-acid indices (`0..24`).
#[inline(always)]
pub fn blosum62_score(a: u8, b: u8) -> i32 {
    BLOSUM62[a as usize][b as usize] as i32
}

/// Computes the Karlin-Altschul bitscore for a gapped BLOSUM62 `(11, 1)` raw score.
#[inline]
pub fn bitscore(raw_score: i32) -> f64 {
    (KA_LAMBDA * raw_score as f64 - KA_K.ln()) / std::f64::consts::LN_2
}

/// Computes the BLAST edge-effect length adjustment `l` for effective search space calculation.
#[inline]
pub fn length_adjustment(qlen: usize, db_residues: u64, db_seqs: u64) -> f64 {
    let m = qlen as f64;
    let n = db_residues as f64;
    let d = db_seqs as f64;
    if m <= 1.0 || n <= 1.0 {
        return 0.0;
    }
    let alpha_over_lambda = KA_ALPHA / KA_LAMBDA;
    let mut l = 0.0f64;
    for _ in 0..8 {
        let m_eff = (m - l).max(1.0);
        let n_eff = (n - d * l).max(1.0);
        let prod = KA_K * m_eff * n_eff;
        if prod <= 1.0 {
            l = 0.0;
            break;
        }
        let next = (alpha_over_lambda * prod.ln() + KA_BETA).max(0.0);
        let max_l = (m - 1.0).min(if d > 0.0 { 0.75 * n / d } else { m - 1.0 }).max(0.0);
        let clamped = next.min(max_l);
        if (clamped - l).abs() < 0.5 {
            l = clamped;
            break;
        }
        l = clamped;
    }
    l
}

/// Computes the Karlin-Altschul E-value using BLAST edge-effect length adjustment.
#[inline]
pub fn evalue(raw_score: i32, qlen: usize, db_residues: u64, db_seqs: u64) -> f64 {
    let m = qlen as f64;
    let n = db_residues as f64;
    let d = db_seqs as f64;
    let l = length_adjustment(qlen, db_residues, db_seqs);
    let m_eff = (m - l).max(1.0);
    let n_eff = (n - d * l).max(1.0);
    let eff_space = m_eff * n_eff;
    eff_space * KA_K * (-KA_LAMBDA * raw_score as f64).exp()
}

/// Encodes a protein ASCII byte slice into `0..24` BLOSUM62 indices.
pub fn encode_seq(ascii: &[u8]) -> Vec<u8> {
    ascii.iter().map(|&b| encode_aa(b)).collect()
}
