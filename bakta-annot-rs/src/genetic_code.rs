//! Prokaryotic translation tables with native support for standard (11),
//! Mycoplasma/Spiroplasma (4: TGA->W), Blepharisma/phage (15: TAG->Q),
//! Gracilibacteria (25: TGA->G), and H11 TTA-stop (111: table 11 + TTA->*).

use crate::fasta::{BASE_A, BASE_C, BASE_G, BASE_T};

/// Supported prokaryotic genetic codes.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum GeneticCode {
    /// Standard bacterial, archaeal and plant plastid code (stops: TAA, TAG, TGA).
    Code11,
    /// Mold, protozoan, and Mycoplasma/Spiroplasma code (TGA -> W; stops: TAA, TAG).
    Code4,
    /// Blepharisma / phage TAG-reassigned code (TAG -> Q; stops: TAA, TGA).
    Code15,
    /// Candidate Division SR1 and Gracilibacteria code (TGA -> G; stops: TAA, TAG).
    Code25,
    /// Table 11 with TTA also read as a stop codon (stops: TAA, TAG, TGA, TTA; starts: ATG, GTG, TTG).
    Code111,
}

/// CLI genetic code selection mode.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CodeMode {
    Fixed(GeneticCode),
    Auto,
}

/// Start codon category for scoring and Prodigal header reporting.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StartType {
    Atg,
    Gtg,
    Ttg,
    Edge,
}

impl StartType {
    pub fn as_str(self) -> &'static str {
        match self {
            StartType::Atg => "ATG",
            StartType::Gtg => "GTG",
            StartType::Ttg => "TTG",
            StartType::Edge => "Edge",
        }
    }
}

/// Encode three 2-bit bases `(0..4)` into a 6-bit codon index `0..64` (`A=0, C=1, G=2, T=3`).
#[inline(always)]
pub const fn codon_index(b0: u8, b1: u8, b2: u8) -> Option<usize> {
    if b0 < 4 && b1 < 4 && b2 < 4 {
        Some(((b0 as usize) << 4) | ((b1 as usize) << 2) | (b2 as usize))
    } else {
        None
    }
}

pub const CODON_TAA: usize = ((BASE_T as usize) << 4) | ((BASE_A as usize) << 2) | (BASE_A as usize);
pub const CODON_TAG: usize = ((BASE_T as usize) << 4) | ((BASE_A as usize) << 2) | (BASE_G as usize);
pub const CODON_TGA: usize = ((BASE_T as usize) << 4) | ((BASE_G as usize) << 2) | (BASE_A as usize);
pub const CODON_TTA: usize = ((BASE_T as usize) << 4) | ((BASE_T as usize) << 2) | (BASE_A as usize);
pub const CODON_ATG: usize = ((BASE_A as usize) << 4) | ((BASE_T as usize) << 2) | (BASE_G as usize);
pub const CODON_GTG: usize = ((BASE_G as usize) << 4) | ((BASE_T as usize) << 2) | (BASE_G as usize);
pub const CODON_TTG: usize = ((BASE_T as usize) << 4) | ((BASE_T as usize) << 2) | (BASE_G as usize);

/// Standard table 11 amino acid LUT indexed by `((b0<<4)|(b1<<2)|b2)` with `A=0, C=1, G=2, T=3`.
const TABLE_11_AA: [u8; 64] = {
    let mut t = [b'X'; 64];
    // A = 0, C = 1, G = 2, T = 3
    // AAx: AAA=K, AAC=N, AAG=K, AAT=N
    t[0] = b'K'; t[1] = b'N'; t[2] = b'K'; t[3] = b'N';
    // ACx: ACA=T, ACC=T, ACG=T, ACT=T
    t[4] = b'T'; t[5] = b'T'; t[6] = b'T'; t[7] = b'T';
    // AGx: AGA=R, AGC=S, AGG=R, AGT=S
    t[8] = b'R'; t[9] = b'S'; t[10] = b'R'; t[11] = b'S';
    // ATx: ATA=I, ATC=I, ATG=M, ATT=I
    t[12] = b'I'; t[13] = b'I'; t[14] = b'M'; t[15] = b'I';

    // CAx: CAA=Q, CAC=H, CAG=Q, CAT=H
    t[16] = b'Q'; t[17] = b'H'; t[18] = b'Q'; t[19] = b'H';
    // CCx: CCA=P, CCC=P, CCG=P, CCT=P
    t[20] = b'P'; t[21] = b'P'; t[22] = b'P'; t[23] = b'P';
    // CGx: CGA=R, CGC=R, CGG=R, CGT=R
    t[24] = b'R'; t[25] = b'R'; t[26] = b'R'; t[27] = b'R';
    // CTx: CTA=L, CTC=L, CTG=L, CTT=L
    t[28] = b'L'; t[29] = b'L'; t[30] = b'L'; t[31] = b'L';

    // GAx: GAA=E, GAC=D, GAG=E, GAT=D
    t[32] = b'E'; t[33] = b'D'; t[34] = b'E'; t[35] = b'D';
    // GCx: GCA=A, GCC=A, GCG=A, GCT=A
    t[36] = b'A'; t[37] = b'A'; t[38] = b'A'; t[39] = b'A';
    // GGx: GGA=G, GGC=G, GGG=G, GGT=G
    t[40] = b'G'; t[41] = b'G'; t[42] = b'G'; t[43] = b'G';
    // GTx: GTA=V, GTC=V, GTG=V, GTT=V
    t[44] = b'V'; t[45] = b'V'; t[46] = b'V'; t[47] = b'V';

    // TAx: TAA=*, TAC=Y, TAG=*, TAT=Y
    t[48] = b'*'; t[49] = b'Y'; t[50] = b'*'; t[51] = b'Y';
    // TCx: TCA=S, TCC=S, TCG=S, TCT=S
    t[52] = b'S'; t[53] = b'S'; t[54] = b'S'; t[55] = b'S';
    // TGx: TGA=*, TGC=C, TGG=W, TGT=C
    t[56] = b'*'; t[57] = b'C'; t[58] = b'W'; t[59] = b'C';
    // TTx: TTA=L, TTC=F, TTG=L, TTT=F
    t[60] = b'L'; t[61] = b'F'; t[62] = b'L'; t[63] = b'F';
    t
};

impl GeneticCode {
    pub fn id(self) -> u16 {
        match self {
            GeneticCode::Code11 => 11,
            GeneticCode::Code4 => 4,
            GeneticCode::Code15 => 15,
            GeneticCode::Code25 => 25,
            GeneticCode::Code111 => 111,
        }
    }

    pub fn from_str(s: &str) -> Result<CodeMode, String> {
        match s.trim().to_ascii_lowercase().as_str() {
            "11" => Ok(CodeMode::Fixed(GeneticCode::Code11)),
            "4" => Ok(CodeMode::Fixed(GeneticCode::Code4)),
            "15" => Ok(CodeMode::Fixed(GeneticCode::Code15)),
            "25" => Ok(CodeMode::Fixed(GeneticCode::Code25)),
            "111" => Ok(CodeMode::Fixed(GeneticCode::Code111)),
            "auto" => Ok(CodeMode::Auto),
            other => Err(format!(
                "unsupported genetic code '{}' (expected 11, 4, 15, 25, 111, or auto)",
                other
            )),
        }
    }

    /// Return the 64-entry amino acid LUT for this genetic code (`b'*'` marks stop codons).
    pub const fn aa_table(self) -> [u8; 64] {
        let mut t = TABLE_11_AA;
        match self {
            GeneticCode::Code11 => {}
            GeneticCode::Code4 => {
                t[CODON_TGA] = b'W';
            }
            GeneticCode::Code15 => {
                t[CODON_TAG] = b'Q';
            }
            GeneticCode::Code25 => {
                t[CODON_TGA] = b'G';
            }
            GeneticCode::Code111 => {
                t[CODON_TTA] = b'*';
            }
        }
        t
    }

    #[inline(always)]
    pub const fn is_stop_codon(self, idx: usize) -> bool {
        match self {
            GeneticCode::Code11 => idx == CODON_TAA || idx == CODON_TAG || idx == CODON_TGA,
            GeneticCode::Code4 | GeneticCode::Code25 => idx == CODON_TAA || idx == CODON_TAG,
            GeneticCode::Code15 => idx == CODON_TAA || idx == CODON_TGA,
            GeneticCode::Code111 => {
                idx == CODON_TAA || idx == CODON_TAG || idx == CODON_TGA || idx == CODON_TTA
            }
        }
    }

    #[inline(always)]
    pub fn is_stop(self, seq: &[u8], pos: usize) -> bool {
        if pos + 3 > seq.len() {
            return false;
        }
        match codon_index(seq[pos], seq[pos + 1], seq[pos + 2]) {
            Some(idx) => self.is_stop_codon(idx),
            None => false,
        }
    }

    #[inline(always)]
    pub const fn start_type_codon(self, idx: usize) -> Option<StartType> {
        if idx == CODON_ATG {
            return Some(StartType::Atg);
        }
        match self {
            GeneticCode::Code15 => None,
            GeneticCode::Code11
            | GeneticCode::Code4
            | GeneticCode::Code25
            | GeneticCode::Code111 => {
                if idx == CODON_GTG {
                    Some(StartType::Gtg)
                } else if idx == CODON_TTG {
                    Some(StartType::Ttg)
                } else {
                    None
                }
            }
        }
    }

    #[inline(always)]
    pub fn start_type(self, seq: &[u8], pos: usize) -> Option<StartType> {
        if pos + 3 > seq.len() {
            return None;
        }
        codon_index(seq[pos], seq[pos + 1], seq[pos + 2]).and_then(|idx| self.start_type_codon(idx))
    }

    /// Translate a single codon at `pos` (`is_init = true` translates valid bacterial start codons to `'M'`).
    #[inline(always)]
    pub fn translate_codon(self, seq: &[u8], pos: usize, is_init: bool) -> u8 {
        if pos + 3 > seq.len() {
            return b'X';
        }
        match codon_index(seq[pos], seq[pos + 1], seq[pos + 2]) {
            Some(idx) => {
                if self.is_stop_codon(idx) {
                    b'*'
                } else if is_init && self.start_type_codon(idx).is_some() {
                    b'M'
                } else {
                    self.aa_table()[idx]
                }
            }
            None => b'X',
        }
    }

    /// Translate a coding region `seq[start..end]` (length must be a multiple of 3).
    /// When `is_edge_start` is false, the initial start codon is translated as `'M'`.
    pub fn translate_slice(self, seq: &[u8], is_edge_start: bool) -> Vec<u8> {
        let n_codons = seq.len() / 3;
        let mut out = Vec::with_capacity(n_codons);
        let table = self.aa_table();
        for c in 0..n_codons {
            let pos = c * 3;
            let aa = match codon_index(seq[pos], seq[pos + 1], seq[pos + 2]) {
                Some(idx) => {
                    if self.is_stop_codon(idx) {
                        b'*'
                    } else if c == 0 && !is_edge_start && self.start_type_codon(idx).is_some() {
                        b'M'
                    } else {
                        table[idx]
                    }
                }
                None => b'X',
            };
            out.push(aa);
        }
        out
    }

    /// Probability that a random codon at GC fraction `gc` is NOT a stop codon.
    #[inline]
    pub fn no_stop_prob(self, gc: f64) -> f64 {
        let g = gc.clamp(0.15, 0.85);
        let at = 1.0 - g;
        let stop_p = match self {
            GeneticCode::Code11 => {
                // TAA: at^3/8, TAG: at^2*g/8, TGA: at^2*g/8
                (at * at * at + 2.0 * at * at * g) / 8.0
            }
            GeneticCode::Code4 | GeneticCode::Code15 | GeneticCode::Code25 => {
                // TAA + (TAG or TGA): at^3/8 + at^2*g/8 = at^2 / 8
                (at * at) / 8.0
            }
            GeneticCode::Code111 => {
                // TAA + TTA + TAG + TGA: 2*at^3/8 + 2*at^2*g/8 = at^2 / 4
                (at * at) / 4.0
            }
        };
        (1.0 - stop_p).clamp(0.5, 0.999)
    }

    /// Expected random ORF length in bp (before encountering an in-frame stop).
    #[inline]
    pub fn expected_random_orf_bp(self, gc: f64) -> f64 {
        3.0 / (1.0 - self.no_stop_prob(gc))
    }

    /// Check whether codon `idx` contains `GC` at positions 0, 1, 2.
    #[inline(always)]
    pub const fn codon_base_gc(base: u8) -> bool {
        base == BASE_C || base == BASE_G
    }
}
