//! Nucleotide encoding, reverse complement, standard eukaryotic genetic code,
//! BLOSUM62 scoring matrix, Karlin-Altschul statistics, and Murphy-11 spaced seeds.

/// Encodes ASCII nucleotide (`A/C/G/T`, case-insensitive) into `0..=3`, or `4` for ambiguous.
#[inline]
pub fn encode_base(b: u8) -> u8 {
    match b {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' | b'U' | b'u' => 3,
        _ => 4,
    }
}

/// Encodes an uppercase DNA sequence into `0..=4` bytes (`A=0, C=1, G=2, T=3, N=4`).
pub fn encode_dna(seq: &[u8]) -> Vec<u8> {
    seq.iter().map(|&b| encode_base(b)).collect()
}

/// Returns the reverse complement of an ASCII DNA slice.
pub fn revcomp_ascii(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .rev()
        .map(|&b| match b {
            b'A' | b'a' => b'T',
            b'C' | b'c' => b'G',
            b'G' | b'g' => b'C',
            b'T' | b't' | b'U' | b'u' => b'A',
            _ => b'N',
        })
        .collect()
}

/// Returns the reverse complement of an encoded `0..=4` DNA slice.
pub fn revcomp_encoded(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .rev()
        .map(|&b| if b < 4 { 3 - b } else { 4 })
        .collect()
}

/// Standard eukaryotic genetic code (NCBI table 1) indexed by 6-bit codon `(b0<<4)|(b1<<2)|b2`
/// where `A=0, C=1, G=2, T=3`. Returns ASCII amino-acid byte (`*` for stop).
pub const CODON_TABLE: [u8; 64] = [
    // AA*: AAA=K, AAC=N, AAG=K, AAT=N
    b'K', b'N', b'K', b'N',
    // AC*: ACA=T, ACC=T, ACG=T, ACT=T
    b'T', b'T', b'T', b'T',
    // AG*: AGA=R, AGC=S, AGG=R, AGT=S
    b'R', b'S', b'R', b'S',
    // AT*: ATA=I, ATC=I, ATG=M, ATT=I
    b'I', b'I', b'M', b'I',
    // CA*: CAA=Q, CAC=H, CAG=Q, CAT=H
    b'Q', b'H', b'Q', b'H',
    // CC*: CCA=P, CCC=P, CCG=P, CCT=P
    b'P', b'P', b'P', b'P',
    // CG*: CGA=R, CGC=R, CGG=R, CGT=R
    b'R', b'R', b'R', b'R',
    // CT*: CTA=L, CTC=L, CTG=L, CTT=L
    b'L', b'L', b'L', b'L',
    // GA*: GAA=E, GAC=D, GAG=E, GAT=D
    b'E', b'D', b'E', b'D',
    // GC*: GCA=A, GCC=A, GCG=A, GCT=A
    b'A', b'A', b'A', b'A',
    // GG*: GGA=G, GGC=G, GGG=G, GGT=G
    b'G', b'G', b'G', b'G',
    // GT*: GTA=V, GTC=V, GTG=V, GTT=V
    b'V', b'V', b'V', b'V',
    // TA*: TAA=*, TAC=Y, TAG=*, TAT=Y
    b'*', b'Y', b'*', b'Y',
    // TC*: TCA=S, TCC=S, TCG=S, TCT=S
    b'S', b'S', b'S', b'S',
    // TG*: TGA=*, TGC=C, TGG=W, TGT=C
    b'*', b'C', b'W', b'C',
    // TT*: TTA=L, TTC=F, TTG=L, TTT=F
    b'L', b'F', b'L', b'F',
];

/// Encodes 3 base codes (`0..=4`) into a 6-bit codon index (`0..=63`), or `64` if ambiguous.
#[inline]
pub fn encode_codon(b0: u8, b1: u8, b2: u8) -> usize {
    if b0 < 4 && b1 < 4 && b2 < 4 {
        ((b0 as usize) << 4) | ((b1 as usize) << 2) | (b2 as usize)
    } else {
        64
    }
}

/// Translates 3 encoded bases (`0..=4`) into an ASCII amino acid (`X` if ambiguous, `*` if stop).
#[inline]
pub fn translate_codon(b0: u8, b1: u8, b2: u8) -> u8 {
    let idx = encode_codon(b0, b1, b2);
    if idx < 64 {
        CODON_TABLE[idx]
    } else {
        b'X'
    }
}

/// Returns true iff the 3 encoded bases form a standard stop codon (`TAA`, `TAG`, or `TGA`).
#[inline]
pub fn is_stop_codon(b0: u8, b1: u8, b2: u8) -> bool {
    // T=3, A=0, G=2 -> TAA=(3,0,0), TAG=(3,0,2), TGA=(3,2,0)
    b0 == 3 && ((b1 == 0 && (b2 == 0 || b2 == 2)) || (b1 == 2 && b2 == 0))
}

/// Returns true iff the 3 encoded bases form `ATG`.
#[inline]
pub fn is_start_codon(b0: u8, b1: u8, b2: u8) -> bool {
    b0 == 0 && b1 == 3 && b2 == 2
}

/// Translates an ASCII DNA coding sequence (in 5'->3' coding orientation) into ASCII protein.
pub fn translate_cds_ascii(cds: &[u8]) -> Vec<u8> {
    let n_codons = cds.len() / 3;
    let mut prot = Vec::with_capacity(n_codons);
    for i in 0..n_codons {
        let b0 = encode_base(cds[3 * i]);
        let b1 = encode_base(cds[3 * i + 1]);
        let b2 = encode_base(cds[3 * i + 2]);
        prot.push(translate_codon(b0, b1, b2));
    }
    prot
}

/// Number of entries in the BLOSUM62 alphabet (`A..V`, `B`, `Z`, `X`, `*`).
pub const AA_ALPHABET_SIZE: usize = 24;
pub const AA_X: u8 = 22;
pub const AA_STOP: u8 = 23;

/// Encodes an ASCII amino acid into `0..24` BLOSUM62 index.
#[inline]
pub fn encode_aa(b: u8) -> u8 {
    match b {
        b'A' | b'a' => 0,
        b'R' | b'r' => 1,
        b'N' | b'n' => 2,
        b'D' | b'd' => 3,
        b'C' | b'c' => 4,
        b'Q' | b'q' => 5,
        b'E' | b'e' => 6,
        b'G' | b'g' => 7,
        b'H' | b'h' => 8,
        b'I' | b'i' => 9,
        b'L' | b'l' => 10,
        b'K' | b'k' => 11,
        b'M' | b'm' => 12,
        b'F' | b'f' => 13,
        b'P' | b'p' => 14,
        b'S' | b's' => 15,
        b'T' | b't' => 16,
        b'W' | b'w' => 17,
        b'Y' | b'y' => 18,
        b'V' | b'v' => 19,
        b'B' | b'b' => 20,
        b'Z' | b'z' => 21,
        b'*' => 23,
        _ => 22,
    }
}

/// Encodes an ASCII protein sequence into BLOSUM62 indices (`0..24`).
pub fn encode_protein(seq: &[u8]) -> Vec<u8> {
    seq.iter().map(|&b| encode_aa(b)).collect()
}

/// Translates 3 encoded DNA bases directly into a BLOSUM62 amino-acid index (`0..24`).
#[inline]
pub fn translate_codon_aa_idx(b0: u8, b1: u8, b2: u8) -> u8 {
    encode_aa(translate_codon(b0, b1, b2))
}

/// Standard NCBI BLOSUM62 substitution matrix (order: A R N D C Q E G H I L K M F P S T W Y V B Z X *).
#[rustfmt::skip]
pub const BLOSUM62: [[i8; AA_ALPHABET_SIZE]; AA_ALPHABET_SIZE] = [
    //  A   R   N   D   C   Q   E   G   H   I   L   K   M   F   P   S   T   W   Y   V   B   Z   X   *
    [   4, -1, -2, -2,  0, -1, -1,  0, -2, -1, -1, -1, -1, -2, -1,  1,  0, -3, -2,  0, -2, -1,  0, -4], // A
    [  -1,  5,  0, -2, -3,  1,  0, -2,  0, -3, -2,  2, -1, -3, -2, -1, -1, -3, -2, -3, -1,  0, -1, -4], // R
    [  -2,  0,  6,  1, -3,  0,  0,  0,  1, -3, -3,  0, -2, -3, -2,  1,  0, -4, -2, -3,  3,  0, -1, -4], // N
    [  -2, -2,  1,  6, -3,  0,  2, -1, -1, -3, -4, -1, -3, -3, -1,  0, -1, -4, -3, -3,  4,  1, -1, -4], // D
    [   0, -3, -3, -3,  9, -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1, -3, -3, -2, -4], // C
    [  -1,  1,  0,  0, -3,  5,  2, -2,  0, -3, -2,  1,  0, -3, -1,  0, -1, -2, -1, -2,  0,  3, -1, -4], // Q
    [  -1,  0,  0,  2, -4,  2,  5, -2,  0, -3, -3,  1, -2, -3, -1,  0, -1, -3, -2, -2,  1,  4, -1, -4], // E
    [   0, -2,  0, -1, -3, -2, -2,  6, -2, -4, -4, -2, -3, -3, -2,  0, -2, -2, -3, -3, -1, -2, -1, -4], // G
    [  -2,  0,  1, -1, -3,  0,  0, -2,  8, -3, -3, -1, -2, -1, -2, -1, -2, -2,  2, -3,  0,  0, -1, -4], // H
    [  -1, -3, -3, -3, -1, -3, -3, -4, -3,  4,  2, -3,  1,  0, -3, -2, -1, -3, -1,  3, -3, -3, -1, -4], // I
    [  -1, -2, -3, -4, -1, -2, -3, -4, -3,  2,  4, -2,  2,  0, -3, -2, -1, -2, -1,  1, -4, -3, -1, -4], // L
    [  -1,  2,  0, -1, -3,  1,  1, -2, -1, -3, -2,  5, -1, -3, -1,  0, -1, -3, -2, -2,  0,  1, -1, -4], // K
    [  -1, -1, -2, -3, -1,  0, -2, -3, -2,  1,  2, -1,  5,  0, -2, -1, -1, -1, -1,  1, -3, -1, -1, -4], // M
    [  -2, -3, -3, -3, -2, -3, -3, -3, -1,  0,  0, -3,  0,  6, -4, -2, -2,  1,  3, -1, -3, -3, -1, -4], // F
    [  -1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4,  7, -1, -1, -4, -3, -2, -2, -1, -2, -4], // P
    [   1, -1,  1,  0, -1,  0,  0,  0, -1, -2, -2,  0, -1, -2, -1,  4,  1, -3, -2, -2,  0,  0,  0, -4], // S
    [   0, -1,  0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1,  1,  5, -2, -2,  0, -1, -1,  0, -4], // T
    [  -3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1,  1, -4, -3, -2, 11,  2, -3, -4, -3, -2, -4], // W
    [  -2, -2, -2, -3, -2, -1, -2, -3,  2, -1, -1, -2, -1,  3, -3, -2, -2,  2,  7, -1, -3, -2, -1, -4], // Y
    [   0, -3, -3, -3, -1, -2, -2, -3, -3,  3,  1, -2,  1, -1, -2, -2,  0, -3, -1,  4, -3, -2, -1, -4], // V
    [  -2, -1,  3,  4, -3,  0,  1, -1,  0, -3, -4,  0, -3, -3, -2,  0, -1, -4, -3, -3,  4,  1, -1, -4], // B
    [  -1,  0,  0,  1, -3,  3,  4, -2,  0, -3, -3,  1, -1, -3, -1,  0, -1, -3, -2, -2,  1,  4, -1, -4], // Z
    [   0, -1, -1, -1, -2, -1, -1, -1, -1, -1, -1, -1, -1, -1, -2,  0,  0, -2, -1, -1, -1, -1, -1, -4], // X
    [  -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4,  1], // *
];

#[inline]
pub fn blosum62(a: u8, b: u8) -> i32 {
    BLOSUM62[a as usize][b as usize] as i32
}

/// Karlin-Altschul parameters for gapped BLOSUM62 (gap open 11, gap ext 1).
pub const KA_LAMBDA: f64 = 0.267;
pub const KA_K: f64 = 0.041;
const LN2: f64 = std::f64::consts::LN_2;

/// Converts a raw BLOSUM62 alignment score into a standard bitscore.
#[inline]
pub fn raw_to_bitscore(raw_score: f64) -> f64 {
    ((KA_LAMBDA * raw_score) - KA_K.ln()) / LN2
}

/// Computes Karlin-Altschul E-value for a raw BLOSUM62 score given query length and DB total residues.
#[inline]
pub fn raw_to_evalue(raw_score: f64, query_aa_len: usize, db_total_aa: usize) -> f64 {
    let m = (query_aa_len.max(1)) as f64;
    let n = (db_total_aa.max(10_000)) as f64;
    let e = KA_K * m * n * (-KA_LAMBDA * raw_score).exp();
    if e < 1e-300 {
        0.0
    } else {
        e
    }
}

/// Murphy-11 reduced amino-acid alphabet (`0..=10` valid classes; `11` marks `X`/`*`).
/// Groups: `{LVIM}, {C}, {A}, {G}, {ST}, {P}, {FYW}, {ED}, {NQ}, {KR}, {H}`.
pub const MURPHY11_CLASSES: u64 = 11;
pub const MURPHY11_INVALID: u8 = 11;

pub const MURPHY11: [u8; AA_ALPHABET_SIZE] = [
    2,  // A
    9,  // R -> {KR}
    8,  // N -> {NQ}
    7,  // D -> {ED}
    1,  // C
    8,  // Q -> {NQ}
    7,  // E -> {ED}
    3,  // G
    10, // H
    0,  // I -> {LVIM}
    0,  // L -> {LVIM}
    9,  // K -> {KR}
    0,  // M -> {LVIM}
    6,  // F -> {FYW}
    5,  // P
    4,  // S -> {ST}
    4,  // T -> {ST}
    6,  // W -> {FYW}
    6,  // Y -> {FYW}
    0,  // V -> {LVIM}
    7,  // B -> {ED}
    8,  // Z -> {NQ}
    11, // X -> invalid
    11, // * -> invalid
];

/// Complementary Murphy-11 spaced seed shapes of weight 8, span 10 (11× higher specificity
/// than weight 7 while retaining span 10 for short fungal/algal exons).
/// Shape 0: `1110110111` (weight 8, span 10)
/// Shape 1: `1101111011` (weight 8, span 10)
pub const SEED_WEIGHT: usize = 8;
pub const SEED_SPAN: usize = 10;
pub const SEED_SHAPES: [[usize; SEED_WEIGHT]; 2] = [
    [0, 1, 2, 4, 5, 7, 8, 9],
    [0, 1, 3, 4, 5, 6, 8, 9],
];

/// Computes the exact base-11 integer key (`< 11^8 = 214,358,881 < 2^28`) for a Murphy-11 spaced seed
/// starting at `pos` in a reduced sequence, returning `None` if any masked residue is hit.
#[inline]
pub fn compute_spaced_seed(reduced: &[u8], pos: usize, shape_idx: usize) -> Option<u32> {
    let offsets = &SEED_SHAPES[shape_idx];
    let mut key: u32 = 0;
    for &off in offsets {
        let c = unsafe { *reduced.get_unchecked(pos + off) };
        if c >= MURPHY11_INVALID {
            return None;
        }
        key = key * 11 + (c as u32);
    }
    Some(key)
}

/// Converts an encoded protein sequence (`0..24`) into Murphy-11 reduced classes (`0..=11`).
#[inline]
pub fn reduce_murphy11(aa: &[u8], out: &mut Vec<u8>) {
    out.clear();
    out.reserve(aa.len());
    for &a in aa {
        out.push(MURPHY11[a as usize]);
    }
}
