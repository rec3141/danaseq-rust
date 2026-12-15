//! Substitution matrices, amino-acid encodings (24-letter BLOSUM62 and Murphy-13
//! reduced alphabet), and 2-bit nucleotide encoding with reverse-complement helpers.

pub const AA_ALPHABET_SIZE: usize = 24;

/// Protein affine gap penalties matching MMseqs2 (`cost(k) = GAP_OPEN + (k - 1) * GAP_EXTEND`).
pub const PROT_GAP_OPEN: i32 = 11;
pub const PROT_GAP_EXTEND: i32 = 1;

/// Nucleotide alignment scores and affine gap penalties (`cost(k) = open + (k - 1) * extend`).
pub const NUCL_MATCH: i32 = 2;
pub const NUCL_MISMATCH: i32 = -3;
pub const NUCL_AMBIG: i32 = -1;
pub const NUCL_GAP_OPEN: i32 = 5;
pub const NUCL_GAP_EXTEND: i32 = 2;

/// Encodes an ASCII amino-acid byte into a `0..24` BLOSUM62 index.
/// Indices `0..20` are standard amino acids; `20..24` are `B, Z, X, *`.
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
    tbl[b'J' as usize] = 10;
    tbl[b'j' as usize] = 10;
    tbl
};

/// Maps a `0..24` BLOSUM62 amino-acid index into the 13-letter Murphy reduced alphabet (`0..13`),
/// or `255` for ambiguous/stop residues (`B, Z, X, *`).
/// Groups: `{A}, {C}, {D,E}, {F,Y}, {G}, {H}, {I,L,V,M}, {K,R}, {N}, {P}, {Q}, {S,T}, {W}`.
pub const AA_TO_MURPHY13: [u8; AA_ALPHABET_SIZE] = [
    0,   // A -> 0
    7,   // R -> 7 (K,R)
    8,   // N -> 8
    2,   // D -> 2 (D,E)
    1,   // C -> 1
    10,  // Q -> 10
    2,   // E -> 2 (D,E)
    4,   // G -> 4
    5,   // H -> 5
    6,   // I -> 6 (I,L,V,M)
    6,   // L -> 6 (I,L,V,M)
    7,   // K -> 7 (K,R)
    6,   // M -> 6 (I,L,V,M)
    3,   // F -> 3 (F,Y)
    9,   // P -> 9
    11,  // S -> 11 (S,T)
    11,  // T -> 11 (S,T)
    12,  // W -> 12
    3,   // Y -> 3 (F,Y)
    6,   // V -> 6 (I,L,V,M)
    255, // B -> skip
    255, // Z -> skip
    255, // X -> skip
    255, // * -> skip
];

/// Standard NCBI BLOSUM62 substitution matrix over `A R N D C Q E G H I L K M F P S T W Y V B Z X *`.
#[rustfmt::skip]
pub const BLOSUM62: [[i8; AA_ALPHABET_SIZE]; AA_ALPHABET_SIZE] = [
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

#[inline(always)]
pub fn blosum62_score(a: u8, b: u8) -> i32 {
    BLOSUM62[a as usize][b as usize] as i32
}

/// 32-entry padded BLOSUM62 rows enabling bounds-check-free indexing via `(res & 31) as usize`.
pub const BLOSUM62_PADDED: [[i8; 32]; AA_ALPHABET_SIZE] = {
    let mut out = [[0i8; 32]; AA_ALPHABET_SIZE];
    let mut i = 0;
    while i < AA_ALPHABET_SIZE {
        let mut j = 0;
        while j < AA_ALPHABET_SIZE {
            out[i][j] = BLOSUM62[i][j];
            j += 1;
        }
        i += 1;
    }
    out
};

/// Encodes an ASCII nucleotide byte into `0=A, 1=C, 2=G, 3=T/U, 4=ambiguous/N`.
#[inline(always)]
pub fn encode_nt(b: u8) -> u8 {
    NT_TO_IDX[b as usize]
}

const NT_TO_IDX: [u8; 256] = {
    let mut tbl = [4u8; 256];
    tbl[b'A' as usize] = 0;
    tbl[b'a' as usize] = 0;
    tbl[b'C' as usize] = 1;
    tbl[b'c' as usize] = 1;
    tbl[b'G' as usize] = 2;
    tbl[b'g' as usize] = 2;
    tbl[b'T' as usize] = 3;
    tbl[b't' as usize] = 3;
    tbl[b'U' as usize] = 3;
    tbl[b'u' as usize] = 3;
    tbl
};

/// Complement of an encoded nucleotide (`0<->3, 1<->2, 4->4`).
#[inline(always)]
pub fn comp_nt(b: u8) -> u8 {
    if b < 4 {
        3 - b
    } else {
        4
    }
}

/// Writes the reverse complement of an encoded nucleotide slice into `dst`.
pub fn revcomp_encoded(src: &[u8], dst: &mut Vec<u8>) {
    dst.clear();
    dst.reserve(src.len());
    for &b in src.iter().rev() {
        dst.push(comp_nt(b));
    }
}

/// Substitution score for two encoded nucleotides (`0..5`).
#[inline(always)]
pub fn nucl_score(a: u8, b: u8) -> i32 {
    if a >= 4 || b >= 4 {
        NUCL_AMBIG
    } else if a == b {
        NUCL_MATCH
    } else {
        NUCL_MISMATCH
    }
}
