//! Zero-DB built-in conserved PWM motif extractor for Bacterial 16S, Archaeal 16S, and Eukaryotic 18S SSU rRNA.

use std::sync::OnceLock;

use crate::spectra::{revcomp, BASE_TO_2BIT};

/// Domain inferred directly from the conserved SSU rRNA model.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
#[repr(u8)]
pub enum SsuDomain {
    None = 0,
    Bacteria = 1,
    Archaea = 2,
    Eukaryota = 3,
}

impl SsuDomain {
    pub fn from_u8(v: u8) -> Self {
        match v {
            1 => Self::Bacteria,
            2 => Self::Archaea,
            3 => Self::Eukaryota,
            _ => Self::None,
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            Self::None => "none",
            Self::Bacteria => "d__Bacteria",
            Self::Archaea => "d__Archaea",
            Self::Eukaryota => "d__Eukaryota",
        }
    }

    pub fn gene_name(self) -> &'static str {
        match self {
            Self::None => "none",
            Self::Bacteria => "16S_bac",
            Self::Archaea => "16S_arc",
            Self::Eukaryota => "18S_euk",
        }
    }
}

/// Extracted SSU rRNA gene sequence oriented to the `+` sense strand.
#[derive(Clone, Debug)]
pub struct ExtractedSsu {
    pub domain: SsuDomain,
    pub start: usize,
    pub end: usize,
    pub strand: char,
    pub score: f32,
    pub n_blocks: usize,
    pub seq: Vec<u8>,
}

/// A 16-bp conserved SSU motif block with model offset and quantized log-odds PWM.
#[derive(Copy, Clone, Debug)]
struct MotifBlock {
    model_pos: u16,
    core_off: u8,
    core_seq: [u8; 6],
    min_score: i16,
    max_score: i16,
    pwm: [[i8; 4]; 16],
}

const BAC_16S_LEN: usize = 1533;
const BAC_16S_BLOCKS: &[MotifBlock] = &[
    MotifBlock { model_pos: 48, core_off: 6, core_seq: [0, 3, 2, 1, 0, 0], min_score: 100, max_score: 209, pwm: [[-12, -12, -19, 15], [9, -9, -8, 0], [16, -18, -16, -14], [-6, 3, 0, 1], [5, -10, 6, -8], [-19, 14, -15, -5], [16, -20, -17, -15], [-16, -3, -12, 13], [-13, -20, 16, -19], [-20, 15, -16, -6], [16, -19, -15, -14], [16, -19, -16, -14], [-12, -20, 16, -19], [-17, 1, -13, 11], [-18, 14, -14, -4], [-4, -17, 13, -11]] },
    MotifBlock { model_pos: 97, core_off: 10, core_seq: [2, 0, 2, 3, 0, 0], min_score: 103, max_score: 215, pwm: [[-7, -15, 14, -13], [-22, 15, -17, -8], [-1, -16, 12, -10], [6, -5, -1, -2], [16, -20, -17, -15], [-4, 10, -14, -3], [-10, -20, 15, -13], [-12, -24, 16, -17], [-11, -14, 15, -15], [-11, -2, -5, 10], [-10, -13, 14, -13], [13, -9, -12, -7], [-12, -24, 16, -17], [-6, -8, -12, 12], [16, -18, -16, -14], [15, -17, -14, -11]] },
    MotifBlock { model_pos: 247, core_off: 7, core_seq: [2, 2, 2, 3, 0, 0], min_score: 96, max_score: 200, pwm: [[-12, -24, 16, -17], [-11, -1, -8, 10], [-11, -1, -7, 10], [-13, -20, 16, -19], [-12, -17, 15, -16], [-7, -1, -5, 8], [-2, -10, 10, -8], [-1, -8, 9, -6], [-12, -19, 16, -18], [-12, -24, 16, -17], [-10, -9, -17, 14], [15, -15, -12, -11], [15, -18, -13, -13], [3, 0, -8, 3], [-2, -14, 11, -8], [-12, -24, 16, -17]] },
    MotifBlock { model_pos: 293, core_off: 0, core_seq: [2, 0, 2, 0, 2, 2], min_score: 87, max_score: 183, pwm: [[-5, -14, 12, -7], [15, -17, -14, -12], [-10, -22, 16, -16], [15, -15, -14, -11], [-7, -15, 14, -13], [-4, -6, 10, -7], [2, -6, 5, -4], [-9, 4, -6, 6], [-12, -24, 16, -17], [8, -11, 0, -4], [0, 0, -10, 6], [-22, 16, -17, -9], [1, -4, 6, -6], [-5, -6, 11, -9], [-17, 13, -12, -4], [-16, 14, -11, -6]] },
    MotifBlock { model_pos: 338, core_off: 0, core_seq: [1, 3, 0, 1, 2, 2], min_score: 108, max_score: 226, pwm: [[-19, 14, -15, -4], [-12, -12, -19, 15], [16, -18, -14, -14], [-10, 14, -19, -7], [-12, -24, 16, -17], [-8, -17, 15, -15], [-6, -16, 14, -14], [7, -9, 3, -7], [-8, -17, 15, -15], [-10, -21, 15, -15], [-13, 15, -21, -8], [12, -12, -11, -4], [-10, -18, 15, -16], [-22, 16, -17, -9], [12, -14, 0, -13], [-8, -18, 15, -16]] },
    MotifBlock { model_pos: 395, core_off: 2, core_seq: [1, 2, 1, 2, 3, 2], min_score: 97, max_score: 203, pwm: [[-3, -12, 12, -10], [-18, 14, -14, -5], [-17, 14, -13, -5], [-6, -15, 14, -14], [-22, 15, -17, -8], [-11, -22, 16, -16], [-12, -12, -19, 15], [-11, -18, 15, -16], [-2, -2, 4, -2], [0, -10, 10, -9], [-7, -2, 5, 0], [-11, -23, 16, -16], [16, -20, -17, -15], [3, -6, -7, 6], [-10, -21, 15, -14], [16, -20, -17, -15]] },
    MotifBlock { model_pos: 504, core_off: 4, core_seq: [1, 0, 2, 1, 0, 2], min_score: 117, max_score: 244, pwm: [[-13, -20, 16, -19], [-12, -12, -19, 15], [-12, -23, 16, -17], [-13, 15, -21, -8], [-13, 15, -21, -8], [16, -20, -17, -15], [-13, -20, 16, -19], [-17, 14, -14, -5], [16, -20, -17, -15], [-12, -24, 16, -17], [-12, 14, -21, -7], [-7, 12, -16, -3], [-9, -16, 15, -14], [-22, 16, -17, -9], [-12, -24, 16, -17], [-12, -24, 16, -17]] },
    MotifBlock { model_pos: 551, core_off: 8, core_seq: [2, 3, 0, 0, 0, 2], min_score: 103, max_score: 216, pwm: [[-4, -1, -11, 9], [16, -20, -17, -15], [-6, 5, -13, 6], [-12, -12, -19, 15], [-10, -22, 16, -16], [-13, -20, 16, -19], [-13, -20, 16, -19], [-15, 11, -11, 1], [-6, -14, 11, -5], [-9, -11, -17, 14], [16, -20, -17, -15], [16, -20, -17, -15], [16, -20, -17, -15], [-12, -19, 16, -19], [0, -5, 6, -3], [-12, -19, 16, -18]] },
    MotifBlock { model_pos: 679, core_off: 1, core_seq: [2, 3, 2, 0, 0, 0], min_score: 103, max_score: 215, pwm: [[-2, -15, 12, -13], [-10, -21, 15, -15], [-12, -12, -19, 15], [-6, -19, 14, -13], [13, -14, -6, -9], [15, -16, -14, -11], [16, -20, -17, -15], [-16, -2, -12, 12], [-3, -5, 8, -5], [-20, 14, -15, -5], [-4, -15, 12, -7], [-8, -7, -16, 13], [14, -14, -12, -7], [-11, -22, 16, -16], [16, -20, -17, -15], [-4, -8, -6, 10]] },
    MotifBlock { model_pos: 770, core_off: 6, core_seq: [0, 3, 3, 0, 2, 0], min_score: 111, max_score: 233, pwm: [[16, -20, -17, -15], [16, -18, -16, -14], [-11, 10, -8, -1], [1, -5, 6, -5], [-13, -20, 16, -19], [-12, -19, 16, -18], [16, -18, -16, -14], [-12, -12, -19, 15], [-12, -12, -19, 15], [16, -20, -17, -15], [-11, -23, 16, -17], [16, -20, -17, -15], [-7, -9, -13, 13], [16, -20, -17, -15], [-13, 15, -21, -8], [-22, 15, -17, -8]] },
    MotifBlock { model_pos: 849, core_off: 0, core_seq: [0, 2, 1, 3, 0, 0], min_score: 91, max_score: 190, pwm: [[13, -11, -12, -8], [-11, -18, 15, -17], [-14, 10, -9, 1], [-2, -5, -7, 9], [16, -18, -16, -13], [16, -20, -17, -15], [-3, 10, -14, -3], [-4, -11, 12, -10], [-20, 14, -15, -6], [5, -11, 5, -5], [1, -6, -7, 7], [-7, -9, -13, 13], [15, -17, -13, -12], [16, -20, -17, -15], [-5, -15, 13, -13], [-13, 6, -9, 6]] },
    MotifBlock { model_pos: 896, core_off: 2, core_seq: [0, 1, 3, 1, 0, 0], min_score: 115, max_score: 240, pwm: [[16, -20, -17, -15], [16, -19, -15, -14], [16, -20, -17, -15], [-22, 16, -17, -9], [-15, -1, -11, 12], [-21, 15, -17, -7], [16, -20, -17, -15], [16, -20, -17, -15], [16, -19, -15, -14], [-6, -16, 13, -9], [-5, -18, 13, -11], [16, -19, -15, -14], [16, -20, -17, -15], [-12, -12, -19, 15], [-15, -3, -11, 12], [-13, -20, 16, -19]] },
    MotifBlock { model_pos: 958, core_off: 9, core_seq: [0, 1, 1, 3, 3, 0], min_score: 102, max_score: 214, pwm: [[16, -18, -14, -13], [-3, 10, -14, -3], [-2, -10, 10, -6], [-22, 16, -17, -9], [-8, -15, 14, -14], [9, -8, -1, -7], [9, -13, 3, -11], [-1, -16, 12, -10], [15, -17, -13, -12], [16, -20, -17, -15], [-12, 14, -20, -7], [-12, 14, -21, -7], [-12, -12, -19, 15], [-9, -8, -16, 14], [16, -20, -17, -15], [-20, 14, -16, -6]] },
    MotifBlock { model_pos: 1054, core_off: 2, core_seq: [0, 2, 1, 3, 1, 2], min_score: 110, max_score: 230, pwm: [[-12, -12, -19, 15], [-13, 15, -21, -8], [16, -20, -17, -15], [-13, -20, 16, -19], [-19, 14, -15, -5], [-16, -3, -12, 13], [-20, 15, -16, -6], [-13, -20, 16, -19], [-16, -3, -12, 13], [-4, -15, 13, -13], [-14, 4, -9, 8], [-18, 14, -14, -3], [-11, -21, 15, -15], [-11, -11, -18, 15], [-12, -24, 16, -17], [16, -20, -17, -15]] },
    MotifBlock { model_pos: 1168, core_off: 0, core_seq: [2, 0, 0, 2, 2, 3], min_score: 107, max_score: 224, pwm: [[-10, -18, 15, -16], [16, -20, -17, -15], [16, -20, -17, -15], [-12, -24, 16, -17], [-11, -23, 16, -17], [-2, -3, -10, 9], [-4, -11, 12, -9], [-2, -9, 10, -7], [-10, -16, 15, -14], [-10, -18, 15, -16], [16, -19, -14, -14], [-6, -1, -14, 10], [-9, -19, 15, -14], [16, -20, -17, -15], [-14, 12, -10, -4], [-10, -18, 15, -16]] },
    MotifBlock { model_pos: 1216, core_off: 10, core_seq: [0, 1, 0, 0, 3, 2], min_score: 103, max_score: 215, pwm: [[-19, 15, -13, -8], [16, -20, -17, -15], [-12, 12, -9, -5], [11, -13, 1, -12], [-21, 15, -15, -8], [-3, -13, 12, -12], [-14, 0, -9, 11], [-4, -8, 11, -9], [-12, 11, -9, -2], [-15, -5, -10, 13], [9, -7, -3, -5], [-22, 16, -17, -9], [16, -20, -17, -15], [16, -18, -14, -13], [-12, -12, -19, 15], [-13, -20, 16, -19]] },
    MotifBlock { model_pos: 1264, core_off: 1, core_seq: [0, 2, 1, 0, 0, 0], min_score: 87, max_score: 182, pwm: [[0, -12, 9, -6], [14, -14, -13, -9], [-9, -15, 14, -13], [-20, 15, -15, -7], [3, -3, -3, 2], [15, -17, -11, -12], [16, -20, -17, -15], [-4, -6, -12, 11], [-22, 16, -18, -8], [-8, 7, -3, 1], [-7, 6, -3, 0], [5, -4, -7, 2], [3, -5, -3, 3], [16, -20, -17, -15], [16, -20, -17, -15], [16, -20, -17, -15]] },
    MotifBlock { model_pos: 1327, core_off: 7, core_seq: [1, 3, 0, 2, 3, 0], min_score: 104, max_score: 217, pwm: [[-12, -24, 16, -17], [-12, -24, 16, -17], [16, -20, -17, -15], [5, -7, 4, -6], [-17, -2, -12, 13], [-18, 13, -13, -3], [-5, -14, 13, -12], [-19, 14, -13, -7], [-12, -12, -19, 15], [16, -20, -17, -15], [-12, -24, 16, -17], [-12, -12, -19, 15], [16, -20, -17, -15], [12, -13, -1, -12], [-15, 2, -12, 10], [-13, 11, -6, -2]] },
    MotifBlock { model_pos: 1383, core_off: 10, core_seq: [1, 1, 2, 3, 1, 0], min_score: 111, max_score: 233, pwm: [[-14, -1, -10, 11], [16, -20, -17, -15], [-22, 16, -17, -9], [11, -13, 0, -12], [-13, 15, -21, -8], [16, -20, -17, -15], [-20, 15, -16, -6], [-9, 13, -18, -4], [-13, -20, 16, -19], [-17, 13, -14, -3], [-13, 15, -21, -8], [-19, 14, -15, -6], [-13, -20, 16, -19], [-12, -12, -19, 15], [-13, 15, -21, -8], [16, -20, -17, -15]] },
    MotifBlock { model_pos: 1482, core_off: 0, core_seq: [0, 0, 2, 3, 1, 2], min_score: 112, max_score: 235, pwm: [[16, -20, -17, -15], [16, -20, -17, -15], [-12, -24, 16, -17], [-10, -11, -17, 14], [-22, 16, -17, -9], [-10, -18, 15, -16], [-9, -11, -16, 14], [16, -20, -17, -15], [11, -16, 3, -14], [-22, 16, -17, -9], [16, -20, -17, -15], [16, -18, -16, -14], [-10, -18, 15, -16], [-12, -24, 16, -17], [-15, 1, -11, 11], [11, -13, 0, -12]] },
];

const ARC_16S_LEN: usize = 1478;
const ARC_16S_BLOCKS: &[MotifBlock] = &[
    MotifBlock { model_pos: 41, core_off: 5, core_seq: [0, 2, 1, 1, 0, 3], min_score: 96, max_score: 200, pwm: [[-11, -14, 15, -14], [11, -11, -4, -6], [-4, 2, -12, 7], [-11, -11, -18, 15], [7, -8, -8, 2], [16, -19, -16, -14], [-10, -15, 15, -15], [-14, 12, -11, -3], [-19, 14, -14, -5], [16, -19, -16, -14], [-15, -2, -11, 12], [-13, -19, 16, -18], [-11, 9, -3, -2], [1, -7, 1, 3], [16, -19, -16, -14], [-12, -19, 16, -18]] },
    MotifBlock { model_pos: 87, core_off: 4, core_seq: [0, 2, 3, 0, 0, 1], min_score: 98, max_score: 205, pwm: [[-11, -22, 16, -16], [-19, 14, -14, -5], [-15, -2, -11, 12], [-11, 8, -1, -2], [14, -12, -12, -9], [-10, -21, 15, -15], [-9, -9, -16, 14], [16, -19, -16, -14], [15, -18, -13, -12], [-11, 14, -19, -5], [3, -4, 0, -1], [-19, 14, -14, -5], [-10, -18, 15, -17], [-15, 2, -11, 10], [-4, -7, 10, -6], [-11, -17, 15, -17]] },
    MotifBlock { model_pos: 133, core_off: 1, core_seq: [2, 2, 0, 0, 0, 1], min_score: 98, max_score: 205, pwm: [[-5, -14, 13, -13], [-10, -13, 14, -13], [-9, -20, 15, -13], [16, -19, -16, -14], [16, -19, -16, -14], [15, -17, -15, -12], [-17, 14, -11, -6], [-16, -1, -11, 12], [-7, -16, 14, -14], [3, -11, 8, -9], [-6, -13, 13, -11], [-4, -9, 10, -7], [-1, -1, 1, 0], [-8, -7, -15, 13], [15, -18, -13, -13], [16, -19, -16, -14]] },
    MotifBlock { model_pos: 216, core_off: 7, core_seq: [0, 3, 3, 0, 2, 2], min_score: 89, max_score: 186, pwm: [[-4, -13, 12, -11], [-20, 15, -15, -6], [-9, -17, 15, -15], [-4, -2, 4, 0], [-18, 13, -14, -3], [-11, 9, -5, 0], [-7, -1, 5, 0], [16, -19, -16, -14], [-11, -11, -18, 15], [-5, 2, -1, 3], [16, -19, -16, -14], [-12, -19, 16, -18], [-10, -16, 15, -15], [-13, 2, -10, 9], [7, -7, -9, 3], [-11, -22, 16, -16]] },
    MotifBlock { model_pos: 266, core_off: 10, core_seq: [3, 2, 0, 2, 0, 2], min_score: 91, max_score: 191, pwm: [[-8, -16, 14, -14], [-11, -11, -18, 15], [14, -15, -9, -10], [-8, 5, 1, -1], [-7, -11, 13, -11], [-9, -15, 15, -14], [-13, -19, 16, -18], [-11, 6, -6, 5], [-10, 4, -4, 5], [-5, -4, 8, -4], [-16, 1, -12, 11], [-11, -22, 16, -16], [11, -12, -2, -7], [-5, -17, 13, -11], [16, -19, -16, -14], [-6, -14, 13, -12]] },
    MotifBlock { model_pos: 318, core_off: 4, core_seq: [1, 3, 0, 1, 2, 2], min_score: 109, max_score: 229, pwm: [[-7, -20, 15, -14], [-7, -15, 14, -13], [-17, 13, -13, -3], [-15, 13, -12, -4], [-18, 14, -14, -4], [-11, -11, -18, 15], [15, -17, -15, -12], [-10, 13, -18, -4], [-11, -22, 16, -16], [-8, -16, 15, -15], [-8, -14, 14, -12], [-7, -15, 14, -14], [-17, 12, -12, -1], [-11, -22, 16, -16], [-12, 14, -20, -7], [16, -19, -16, -14]] },
    MotifBlock { model_pos: 459, core_off: 8, core_seq: [1, 2, 2, 3, 0, 0], min_score: 112, max_score: 235, pwm: [[16, -19, -16, -14], [-12, -19, 16, -18], [-19, 14, -14, -5], [-7, 12, -16, -5], [-11, -22, 16, -16], [-12, 14, -20, -7], [-12, 14, -20, -7], [-9, -17, 15, -15], [-21, 15, -16, -8], [-11, -22, 16, -16], [-11, -22, 16, -16], [-7, -9, -13, 13], [16, -19, -16, -14], [16, -19, -16, -14], [-4, -2, -12, 10], [16, -19, -16, -14]] },
    MotifBlock { model_pos: 505, core_off: 4, core_seq: [1, 3, 0, 0, 0, 2], min_score: 103, max_score: 215, pwm: [[-11, -22, 16, -16], [-8, -16, 14, -15], [-12, -19, 16, -18], [-15, 11, -11, 0], [-7, 10, -15, 0], [-11, -11, -18, 15], [16, -18, -14, -13], [16, -19, -16, -14], [16, -19, -16, -14], [-10, -18, 15, -17], [-5, 9, -9, -1], [-9, -17, 15, -16], [-12, 2, -6, 8], [-13, 10, -9, 1], [-15, 12, -11, -2], [-11, -22, 16, -16]] },
    MotifBlock { model_pos: 623, core_off: 8, core_seq: [2, 3, 2, 0, 0, 0], min_score: 102, max_score: 213, pwm: [[-11, -19, 16, -17], [-5, -12, 12, -10], [-11, -22, 16, -16], [-5, -8, -11, 12], [16, -19, -16, -14], [-9, -15, 15, -14], [-7, -7, 11, -8], [2, -12, 9, -10], [-11, -22, 16, -16], [-7, -5, -14, 12], [2, -14, 9, -8], [16, -19, -16, -14], [16, -19, -16, -14], [16, -19, -16, -14], [-14, 0, -10, 11], [-11, 10, -4, -4]] },
    MotifBlock { model_pos: 725, core_off: 0, core_seq: [2, 2, 0, 3, 3, 0], min_score: 112, max_score: 234, pwm: [[-13, -19, 16, -18], [-13, -19, 16, -18], [16, -19, -16, -14], [-11, -11, -18, 15], [-11, -11, -18, 15], [16, -19, -16, -14], [-11, -22, 16, -16], [16, -19, -16, -14], [-7, -9, -13, 13], [16, -19, -16, -14], [-12, 14, -20, -7], [-21, 15, -16, -8], [-21, 15, -16, -8], [-6, -5, 10, -7], [-5, -6, 9, -5], [-11, -22, 16, -16]] },
    MotifBlock { model_pos: 804, core_off: 0, core_seq: [0, 2, 2, 2, 0, 0], min_score: 96, max_score: 202, pwm: [[15, -17, -15, -12], [-9, -16, 15, -14], [-6, -3, 7, -2], [-10, -21, 15, -15], [16, -19, -16, -14], [16, -18, -14, -13], [-1, -16, 12, -9], [-5, 6, 0, -3], [-18, 13, -13, -2], [-7, -19, 14, -12], [-1, -5, -9, 9], [-4, -7, -5, 9], [16, -19, -16, -14], [16, -19, -16, -14], [-3, -13, 12, -12], [-15, 11, -11, 0]] },
    MotifBlock { model_pos: 851, core_off: 7, core_seq: [0, 0, 2, 2, 0, 0], min_score: 114, max_score: 238, pwm: [[16, -19, -16, -14], [16, -19, -16, -14], [16, -19, -16, -14], [-21, 15, -16, -8], [-16, -1, -11, 12], [-16, -1, -11, 12], [16, -18, -15, -13], [16, -19, -16, -14], [16, -19, -16, -14], [-9, -19, 15, -13], [-8, -18, 14, -13], [16, -19, -16, -14], [16, -19, -16, -14], [-11, -11, -18, 15], [-13, -2, -9, 11], [-12, -18, 16, -18]] },
    MotifBlock { model_pos: 896, core_off: 0, core_seq: [2, 1, 2, 2, 3, 3], min_score: 98, max_score: 205, pwm: [[-13, -19, 16, -18], [-19, 14, -14, -5], [-13, -19, 16, -18], [-12, -18, 16, -18], [-13, 2, -9, 9], [-11, -11, -18, 15], [-6, -3, -14, 11], [16, -19, -16, -14], [16, -19, -16, -14], [-10, 0, -5, 8], [-8, 0, -4, 7], [-5, -10, 12, -9], [-13, -19, 16, -18], [16, -19, -16, -14], [-2, 0, -4, 5], [-6, -7, -13, 12]] },
    MotifBlock { model_pos: 981, core_off: 0, core_seq: [2, 0, 2, 0, 2, 2], min_score: 106, max_score: 222, pwm: [[-9, -17, 15, -15], [16, -19, -16, -14], [-9, -21, 15, -14], [15, -17, -12, -12], [-11, -19, 16, -17], [-12, -18, 16, -18], [9, -9, -9, 1], [-9, -17, 15, -16], [-9, -9, 13, -9], [-16, 1, -12, 11], [-5, -14, 13, -12], [-12, 14, -20, -7], [16, -19, -16, -14], [-15, -2, -11, 12], [-5, -14, 13, -12], [-5, -14, 13, -13]] },
    MotifBlock { model_pos: 1036, core_off: 9, core_seq: [1, 2, 0, 2, 0, 1], min_score: 99, max_score: 208, pwm: [[-9, -17, 15, -15], [-3, -13, 12, -12], [-3, 5, -11, 4], [16, -19, -16, -14], [11, -13, 0, -12], [-21, 15, -16, -8], [-7, -14, 13, -11], [9, -11, 1, -9], [-2, -9, 10, -7], [-20, 15, -16, -7], [-6, -19, 14, -13], [15, -17, -15, -13], [-11, -22, 16, -16], [16, -19, -16, -14], [-9, 12, -17, -2], [-19, 14, -14, -5]] },
    MotifBlock { model_pos: 1144, core_off: 10, core_seq: [1, 1, 1, 2, 0, 0], min_score: 102, max_score: 213, pwm: [[-9, -17, 15, -15], [-16, -1, -11, 12], [-9, 13, -17, -6], [12, -8, -11, -5], [-11, -22, 16, -16], [-15, 5, -11, 8], [11, -13, 0, -12], [-16, 2, -11, 11], [-6, -14, 13, -12], [-12, 12, -7, -5], [-19, 14, -15, -5], [-21, 15, -16, -8], [-21, 15, -16, -7], [-8, -17, 14, -10], [16, -19, -16, -14], [16, -19, -16, -14]] },
    MotifBlock { model_pos: 1212, core_off: 0, core_seq: [2, 0, 0, 0, 2, 2], min_score: 88, max_score: 184, pwm: [[-11, -22, 16, -16], [16, -19, -16, -14], [9, -12, 0, -6], [16, -19, -16, -14], [-5, -15, 13, -13], [-4, -11, 12, -10], [-2, -4, 7, -3], [-5, -9, 11, -7], [7, -10, 2, -4], [7, -2, -9, -1], [-9, -17, 15, -15], [-5, 2, 4, -4], [-3, -1, -10, 8], [15, -17, -15, -12], [15, -17, -15, -12], [-7, -8, -15, 13]] },
    MotifBlock { model_pos: 1257, core_off: 0, core_seq: [2, 2, 2, 1, 3, 2], min_score: 99, max_score: 207, pwm: [[-13, -19, 16, -18], [-11, -16, 15, -16], [-6, -7, 11, -7], [-15, 11, -11, 0], [-11, -11, -18, 15], [-10, -21, 15, -15], [3, 0, -8, 3], [16, -19, -16, -14], [15, -16, -13, -11], [-9, 12, -17, -3], [-7, -4, -14, 12], [-11, 14, -19, -6], [-4, -13, 13, -12], [-11, 10, -5, -3], [-19, 14, -14, -7], [-21, 15, -16, -8]] },
    MotifBlock { model_pos: 1338, core_off: 9, core_seq: [2, 1, 1, 1, 2, 3], min_score: 108, max_score: 225, pwm: [[-9, -17, 15, -15], [-19, 14, -14, -4], [16, -19, -16, -14], [-21, 15, -16, -8], [10, -12, 0, -10], [-12, 14, -20, -7], [15, -18, -14, -13], [-19, 14, -14, -5], [-9, 12, -17, -2], [-12, -19, 16, -18], [-16, 13, -13, -2], [-12, 14, -20, -7], [-16, 12, -12, -2], [-13, -19, 16, -18], [-11, -11, -18, 15], [-17, 14, -13, -8]] },
    MotifBlock { model_pos: 1429, core_off: 0, core_seq: [0, 0, 2, 3, 1, 2], min_score: 101, max_score: 212, pwm: [[15, -18, -14, -13], [16, -19, -16, -14], [-11, -15, 15, -15], [-11, -11, -18, 15], [-21, 15, -16, -8], [-5, -15, 13, -13], [-6, -7, -13, 12], [14, -13, -13, -10], [10, -15, 3, -13], [-21, 15, -16, -8], [15, -16, -14, -11], [15, -17, -15, -12], [-9, -17, 15, -15], [-10, -21, 15, -14], [-6, 0, -3, 6], [6, -9, 4, -8]] },
];

const EUK_18S_LEN: usize = 1800;
const EUK_18S_BLOCKS: &[MotifBlock] = &[
    MotifBlock { model_pos: 65, core_off: 0, core_seq: [0, 0, 0, 1, 3, 2], min_score: 124, max_score: 249, pwm: [[16, -25, -25, -25], [15, -25, -22, -25], [15, -25, -25, -19], [-25, 16, -25, -25], [-25, -25, -25, 16], [-25, -25, 16, -25], [-25, 16, -25, -25], [-15, -25, 15, -25], [15, -25, -14, -25], [16, -25, -25, -25], [-25, -4, -25, 14], [-24, -25, 15, -25], [-25, -25, 16, -25], [-25, 16, -25, -25], [-25, -25, -25, 16], [-25, 16, -25, -25]] },
    MotifBlock { model_pos: 134, core_off: 10, core_seq: [1, 3, 0, 0, 3, 0], min_score: 124, max_score: 249, pwm: [[16, -25, -25, -25], [16, -25, -25, -25], [-12, -25, -25, 15], [-25, -25, -25, 15], [-25, 15, -20, -25], [-25, -25, -25, 16], [15, -25, -15, -25], [-22, -25, 15, -25], [15, -25, -9, -25], [-22, -25, 15, -25], [-25, 16, -25, -25], [-25, -25, -25, 16], [16, -25, -25, -25], [16, -25, -25, -25], [-25, -25, -25, 16], [16, -25, -25, -25]] },
    MotifBlock { model_pos: 281, core_off: 9, core_seq: [1, 1, 3, 0, 3, 1], min_score: 120, max_score: 241, pwm: [[15, -25, -25, -13], [9, -25, 6, -25], [-25, -19, -25, 15], [-25, -19, -24, 15], [-20, -25, -25, 15], [-25, 16, -25, -25], [-25, -25, -25, 16], [-25, -25, 16, -25], [-5, 14, -25, -25], [-25, 16, -25, -25], [-25, 15, -25, -22], [-25, -13, -25, 15], [16, -25, -25, -25], [-25, -25, -25, 16], [-25, 16, -25, -25], [16, -25, -25, -25]] },
    MotifBlock { model_pos: 356, core_off: 10, core_seq: [1, 1, 2, 2, 0, 2], min_score: 124, max_score: 249, pwm: [[-25, -25, 16, -25], [-25, -25, 15, -22], [-25, -25, 16, -25], [-25, -15, -25, 15], [-25, -25, -24, 15], [-25, 15, -23, -13], [-25, -25, 16, -25], [16, -25, -24, -25], [-25, -20, -25, 15], [-25, -20, -25, 15], [-25, 16, -25, -24], [-25, 15, -25, -20], [-25, -25, 16, -25], [-25, -25, 16, -25], [16, -25, -25, -25], [-25, -25, 16, -25]] },
    MotifBlock { model_pos: 401, core_off: 4, core_seq: [2, 2, 1, 0, 2, 1], min_score: 128, max_score: 255, pwm: [[-25, -25, 16, -25], [-25, -25, 16, -25], [16, -25, -25, -25], [15, -25, -25, -25], [-25, -25, 16, -25], [-25, -25, 16, -25], [-25, 16, -25, -25], [16, -25, -25, -25], [-25, -25, 16, -25], [-25, 16, -25, -25], [16, -25, -25, -25], [-25, -25, 16, -25], [-25, -25, 16, -25], [-25, 16, -25, -25], [-25, -25, 16, -25], [-25, 16, -25, -25]] },
    MotifBlock { model_pos: 554, core_off: 0, core_seq: [1, 1, 2, 1, 2, 2], min_score: 128, max_score: 256, pwm: [[-25, 16, -25, -25], [-25, 16, -25, -25], [-25, -25, 16, -25], [-25, 16, -25, -25], [-25, -25, 16, -25], [-25, -25, 16, -25], [-25, -25, -25, 16], [16, -25, -25, -25], [16, -25, -25, -25], [-25, -25, -25, 16], [-24, -25, -25, 16], [-25, 16, -25, -25], [-25, 16, -25, -25], [16, -25, -25, -25], [-25, -25, 16, -25], [-25, 16, -25, -25]] },
    MotifBlock { model_pos: 599, core_off: 0, core_seq: [3, 3, 0, 0, 0, 0], min_score: 126, max_score: 253, pwm: [[-25, -25, -25, 16], [-25, -25, -25, 16], [16, -25, -25, -25], [16, -25, -25, -25], [16, -25, -25, -25], [16, -25, -25, -25], [13, -1, -25, -25], [-25, -25, 16, -25], [-25, 16, -25, -25], [-25, -25, -25, 16], [-25, 16, -25, -25], [-25, -25, 16, -25], [-25, -25, -25, 16], [16, -25, -25, -25], [-25, -25, 16, -25], [-25, -25, -25, 16]] },
    MotifBlock { model_pos: 879, core_off: 2, core_seq: [2, 2, 3, 2, 0, 0], min_score: 123, max_score: 246, pwm: [[-25, -25, 16, -25], [15, -25, -25, -24], [-25, -25, 16, -25], [-25, -25, 16, -25], [-25, -25, -25, 16], [-25, -25, 16, -25], [16, -25, -25, -25], [16, -25, -25, -25], [16, -25, -25, -25], [-25, -25, -25, 16], [-24, -25, -25, 15], [-25, 16, -25, -25], [-25, -25, -13, 15], [-25, -8, -25, 14], [0, -25, 11, -10], [-25, -25, 16, -25]] },
    MotifBlock { model_pos: 953, core_off: 0, core_seq: [0, 3, 1, 0, 0, 2], min_score: 126, max_score: 253, pwm: [[16, -25, -25, -25], [-25, -25, -25, 16], [-25, 16, -25, -25], [16, -25, -25, -25], [16, -25, -25, -25], [-25, -25, 16, -25], [16, -25, -25, -25], [15, -25, -22, -25], [-25, 16, -25, -25], [-25, -25, 16, -25], [16, -25, -25, -25], [16, -25, -25, -25], [16, -25, -25, -25], [-25, -25, 16, -25], [-25, -25, -25, 16], [-19, -16, -25, 14]] },
    MotifBlock { model_pos: 1003, core_off: 0, core_seq: [3, 0, 2, 3, 1, 3], min_score: 123, max_score: 246, pwm: [[-25, -25, -25, 16], [16, -25, -25, -25], [-25, -25, 16, -25], [-25, -25, -25, 16], [-25, 16, -25, -23], [-25, -6, -25, 14], [-15, -5, -25, 13], [15, -25, -15, -18], [16, -25, -25, -25], [-25, 16, -25, -25], [-25, 13, -25, -3], [15, -25, -14, -25], [-25, -25, -25, 16], [16, -25, -25, -25], [16, -25, -25, -25], [16, -25, -25, -25]] },
    MotifBlock { model_pos: 1111, core_off: 0, core_seq: [3, 2, 0, 0, 0, 1], min_score: 128, max_score: 255, pwm: [[-25, -25, -25, 16], [-25, -25, 16, -25], [16, -25, -25, -25], [16, -25, -25, -25], [16, -25, -25, -25], [-25, 16, -25, -25], [-25, -25, -25, 16], [-25, -25, -25, 16], [16, -25, -25, -25], [16, -25, -25, -25], [16, -25, -25, -25], [-25, -25, 16, -25], [-15, -25, 15, -25], [16, -25, -25, -25], [16, -25, -25, -25], [-25, -25, -25, 16]] },
    MotifBlock { model_pos: 1161, core_off: 0, core_seq: [2, 2, 1, 3, 3, 0], min_score: 128, max_score: 256, pwm: [[-25, -25, 16, -25], [-25, -25, 16, -25], [-25, 16, -25, -25], [-25, -25, -25, 16], [-25, -25, -25, 16], [16, -25, -25, -25], [16, -25, -25, -25], [-25, -25, -25, 16], [-25, -25, -25, 16], [-25, -25, -25, 16], [-25, -25, 16, -25], [16, -25, -25, -25], [-25, 16, -25, -25], [-25, -25, -25, 16], [-25, 16, -25, -25], [16, -25, -25, -25]] },
    MotifBlock { model_pos: 1211, core_off: 2, core_seq: [2, 0, 3, 3, 2, 0], min_score: 126, max_score: 252, pwm: [[16, -25, -25, -25], [-25, -25, 15, -18], [-25, -25, 16, -25], [16, -25, -25, -25], [-25, -25, -25, 16], [-25, -25, -25, 16], [-25, -25, 16, -25], [16, -25, -25, -25], [-25, 16, -25, -25], [16, -25, -25, -25], [-25, -25, 16, -25], [16, -25, -25, -25], [-25, -8, -25, 14], [-25, -25, -25, 16], [-14, -25, 15, -25], [16, -25, -25, -25]] },
    MotifBlock { model_pos: 1261, core_off: 0, core_seq: [1, 2, 3, 3, 1, 3], min_score: 128, max_score: 255, pwm: [[-25, 16, -25, -25], [-25, -25, 16, -25], [-25, -25, -25, 16], [-25, -25, -25, 16], [-25, 16, -25, -24], [-25, -25, -25, 16], [-25, -25, -25, 16], [16, -25, -25, -25], [-25, -25, 16, -25], [-25, -25, -25, 16], [-25, -25, -25, 16], [-25, -16, 15, -25], [-25, -25, 16, -25], [-25, -25, -25, 16], [-25, -25, 16, -25], [-25, -25, 16, -25]] },
    MotifBlock { model_pos: 1412, core_off: 0, core_seq: [1, 0, 2, 2, 3, 1], min_score: 127, max_score: 254, pwm: [[-25, 16, -25, -25], [16, -25, -25, -25], [-25, -25, 16, -25], [-25, -25, 16, -25], [-25, -25, -25, 16], [-25, 16, -25, -25], [-20, -25, -25, 15], [-25, -25, 16, -25], [-21, -25, -25, 15], [-25, -25, 16, -25], [16, -25, -25, -25], [-25, -25, -25, 16], [-25, -25, 16, -25], [-25, 16, -25, -25], [-25, 16, -25, -25], [-25, 16, -25, -25]] },
    MotifBlock { model_pos: 1617, core_off: 0, core_seq: [3, 3, 2, 3, 0, 1], min_score: 128, max_score: 256, pwm: [[-25, -25, -25, 16], [-25, -25, -25, 16], [-25, -25, 16, -25], [-25, -25, -25, 16], [16, -25, -25, -25], [-25, 16, -25, -25], [16, -25, -25, -25], [-25, 16, -25, -25], [16, -25, -25, -25], [-25, 16, -25, -25], [-25, 16, -25, -25], [-25, -25, 16, -25], [-25, 16, -25, -25], [-25, 16, -25, -25], [-25, 16, -25, -25], [-25, -25, 16, -25]] },
    MotifBlock { model_pos: 1744, core_off: 1, core_seq: [0, 0, 2, 3, 1, 2], min_score: 128, max_score: 255, pwm: [[-16, -25, 15, -25], [16, -25, -25, -25], [16, -25, -25, -25], [-25, -25, 16, -25], [-25, -25, -25, 16], [-25, 16, -25, -25], [-25, -25, 16, -25], [-25, -25, -25, 16], [16, -25, -25, -25], [16, -25, -25, -25], [-25, 16, -25, -25], [16, -25, -25, -25], [16, -25, -25, -25], [-25, -25, 16, -25], [-25, -25, 16, -25], [-25, -25, -25, 16]] },
];

const N_BAC: usize = BAC_16S_BLOCKS.len();
const N_ARC: usize = ARC_16S_BLOCKS.len();
const N_EUK: usize = EUK_18S_BLOCKS.len();
const TOTAL_BLOCKS: usize = N_BAC + N_ARC + N_EUK;

struct CombinedSsuTable {
    /// Bitmask over all 57 blocks (0..20 = Bac16S, 20..40 = Arc16S, 40..57 = Euk18S).
    core_mask: [u64; 4096],
}

fn encode_6mer(seq: &[u8; 6]) -> usize {
    let mut v = 0usize;
    for &b in seq {
        v = (v << 2) | (b as usize & 3);
    }
    v
}

fn register_blocks(table: &mut [u64; 4096], blocks: &[MotifBlock], bit_offset: usize) {
    // Register exact 6-mer cores (~1.3% table density) for fast single-pass dual-strand scanning.
    for (idx, blk) in blocks.iter().enumerate() {
        let bit = 1u64 << (bit_offset + idx);
        let base_code = encode_6mer(&blk.core_seq);
        table[base_code] |= bit;
    }
}

fn combined_table() -> &'static CombinedSsuTable {
    static TABLE: OnceLock<CombinedSsuTable> = OnceLock::new();
    TABLE.get_or_init(|| {
        debug_assert!(TOTAL_BLOCKS <= 64);
        let mut core_mask = [0u64; 4096];
        register_blocks(&mut core_mask, BAC_16S_BLOCKS, 0);
        register_blocks(&mut core_mask, ARC_16S_BLOCKS, N_BAC);
        register_blocks(&mut core_mask, EUK_18S_BLOCKS, N_BAC + N_ARC);
        CombinedSsuTable { core_mask }
    })
}

#[inline(always)]
fn score_block_fwd(seq: &[u8], start: usize, blk: &MotifBlock) -> i32 {
    let mut s = 0i32;
    for j in 0..16 {
        let code = BASE_TO_2BIT[seq[start + j] as usize];
        if code < 4 {
            s += blk.pwm[j][code as usize] as i32;
        } else {
            s -= 5;
        }
    }
    s
}

#[inline(always)]
fn score_block_rc(seq: &[u8], f_start: usize, blk: &MotifBlock) -> i32 {
    let mut s = 0i32;
    for j in 0..16 {
        let code = BASE_TO_2BIT[seq[f_start + 15 - j] as usize];
        if code < 4 {
            s += blk.pwm[j][(3 - code) as usize] as i32;
        } else {
            s -= 5;
        }
    }
    s
}

#[derive(Copy, Clone, Debug)]
struct Hit {
    strand_pos: usize,
    block_idx: usize,
    model_pos: usize,
    score: i32,
}

fn chain_hits(
    mut hits: Vec<Hit>,
    seq: &[u8],
    is_rev: bool,
    domain: SsuDomain,
    model_len: usize,
    out: &mut Vec<ExtractedSsu>,
) {
    if hits.len() < 3 {
        return;
    }
    hits.sort_by_key(|h| (h.strand_pos, h.block_idx));

    // Deduplicate nearby identical block hits, keeping highest score.
    let mut dedup: Vec<Hit> = Vec::with_capacity(hits.len());
    for h in hits {
        if let Some(last) = dedup.last_mut() {
            if last.block_idx == h.block_idx && h.strand_pos.saturating_sub(last.strand_pos) <= 12 {
                if h.score > last.score {
                    *last = h;
                }
                continue;
            }
        }
        dedup.push(h);
    }
    if dedup.len() < 3 {
        return;
    }

    // Collinear dynamic programming chain along the gene coordinate.
    let n = dedup.len();
    let mut dp = vec![0i32; n];
    let mut prev = vec![usize::MAX; n];
    let mut cnt = vec![1usize; n];
    for i in 0..n {
        dp[i] = dedup[i].score;
        for j in (0..i).rev() {
            let d_contig = dedup[i].strand_pos.saturating_sub(dedup[j].strand_pos);
            if d_contig > model_len + 700 {
                break;
            }
            if dedup[i].block_idx <= dedup[j].block_idx {
                continue;
            }
            let d_model = dedup[i].model_pos.saturating_sub(dedup[j].model_pos);
            if d_model == 0 {
                continue;
            }
            let drift = (d_contig as isize - d_model as isize).abs() as usize;
            let max_drift = (d_model / 3).max(90).min(450);
            if drift <= max_drift {
                let cand = dp[j] + dedup[i].score - (drift as i32 / 8);
                if cand > dp[i] {
                    dp[i] = cand;
                    prev[i] = j;
                    cnt[i] = cnt[j] + 1;
                }
            }
        }
    }

    let mut used = vec![false; n];
    let orig_len = seq.len();
    loop {
        let mut best_i = usize::MAX;
        let mut best_sc = 0i32;
        for i in 0..n {
            if !used[i] && cnt[i] >= 3 && dp[i] > best_sc {
                best_sc = dp[i];
                best_i = i;
            }
        }
        if best_i == usize::MAX || best_sc < 450 {
            break;
        }
        let mut chain = Vec::new();
        let mut cur = best_i;
        while cur != usize::MAX {
            if used[cur] {
                break;
            }
            chain.push(cur);
            cur = prev[cur];
        }
        if chain.len() < 3 {
            used[best_i] = true;
            continue;
        }
        for &idx in &chain {
            used[idx] = true;
        }
        let first = dedup[*chain.last().unwrap()];
        let last = dedup[chain[0]];
        let raw_score: i32 = chain.iter().map(|&idx| dedup[idx].score).sum();
        if raw_score < 520 {
            continue;
        }

        // Extend gene boundaries to full SSU span using model_pos offsets.
        let s_start = first.strand_pos.saturating_sub(first.model_pos);
        let tail = model_len.saturating_sub(last.model_pos + 16);
        let s_end = (last.strand_pos + 16 + tail).min(orig_len);
        if s_end <= s_start + 200 {
            continue;
        }
        let (f_start, f_end, gene_seq) = if is_rev {
            let fs = orig_len - s_end;
            let fe = orig_len - s_start;
            (fs, fe, revcomp(&seq[fs..fe]))
        } else {
            (s_start, s_end, seq[s_start..s_end].to_ascii_uppercase())
        };

        // Mark any additional hits inside this locus as consumed.
        for (idx, h) in dedup.iter().enumerate() {
            if h.strand_pos >= s_start && h.strand_pos <= s_end {
                used[idx] = true;
            }
        }

        out.push(ExtractedSsu {
            domain,
            start: f_start,
            end: f_end,
            strand: if is_rev { '-' } else { '+' },
            score: raw_score as f32,
            n_blocks: chain.len(),
            seq: gene_seq,
        });
    }
}

/// Extract all non-overlapping SSU rRNA genes (16S_bac, 16S_arc, 18S_euk) from a single contig
/// in one allocation-free dual-strand scan.
pub fn extract_ssu_from_contig(seq: &[u8]) -> Vec<ExtractedSsu> {
    let orig_len = seq.len();
    if orig_len < 300 {
        return Vec::new();
    }
    let table = combined_table();

    let mut hits_bac_fwd = Vec::new();
    let mut hits_arc_fwd = Vec::new();
    let mut hits_euk_fwd = Vec::new();
    let mut hits_bac_rev = Vec::new();
    let mut hits_arc_rev = Vec::new();
    let mut hits_euk_rev = Vec::new();

    let mut fwd6: usize = 0;
    let mut rc6: usize = 0;
    let mut valid: usize = 0;

    for (i, &b) in seq.iter().enumerate() {
        let code = BASE_TO_2BIT[b as usize];
        if code > 3 {
            valid = 0;
            fwd6 = 0;
            rc6 = 0;
            continue;
        }
        let c = code as usize;
        fwd6 = ((fwd6 << 2) | c) & 0xFFF;
        rc6 = (rc6 >> 2) | ((3 - c) << 10);
        valid += 1;
        if valid < 6 {
            continue;
        }

        // Forward-strand core hits.
        let mut mask_f = table.core_mask[fwd6];
        if mask_f != 0 {
            let core_start = i + 1 - 6;
            while mask_f != 0 {
                let g_idx = mask_f.trailing_zeros() as usize;
                mask_f &= mask_f - 1;
                let (blk, local_idx, bucket) = if g_idx < N_BAC {
                    (&BAC_16S_BLOCKS[g_idx], g_idx, 0u8)
                } else if g_idx < N_BAC + N_ARC {
                    let li = g_idx - N_BAC;
                    (&ARC_16S_BLOCKS[li], li, 1u8)
                } else {
                    let li = g_idx - N_BAC - N_ARC;
                    (&EUK_18S_BLOCKS[li], li, 2u8)
                };
                let coff = blk.core_off as usize;
                if core_start >= coff && core_start - coff + 16 <= orig_len {
                    let bstart = core_start - coff;
                    let sc = score_block_fwd(seq, bstart, blk);
                    let eff_min = (blk.min_score as i32).max(((blk.max_score as i32) * 58) / 100);
                    if sc >= eff_min {
                        let hit = Hit {
                            strand_pos: bstart,
                            block_idx: local_idx,
                            model_pos: blk.model_pos as usize,
                            score: sc,
                        };
                        match bucket {
                            0 => hits_bac_fwd.push(hit),
                            1 => hits_arc_fwd.push(hit),
                            _ => hits_euk_fwd.push(hit),
                        }
                    }
                }
            }
        }

        // Reverse-strand core hits (in rc_seq coordinates).
        let mut mask_r = table.core_mask[rc6];
        if mask_r != 0 {
            let r_core = orig_len - 1 - i;
            while mask_r != 0 {
                let g_idx = mask_r.trailing_zeros() as usize;
                mask_r &= mask_r - 1;
                let (blk, local_idx, bucket) = if g_idx < N_BAC {
                    (&BAC_16S_BLOCKS[g_idx], g_idx, 0u8)
                } else if g_idx < N_BAC + N_ARC {
                    let li = g_idx - N_BAC;
                    (&ARC_16S_BLOCKS[li], li, 1u8)
                } else {
                    let li = g_idx - N_BAC - N_ARC;
                    (&EUK_18S_BLOCKS[li], li, 2u8)
                };
                let coff = blk.core_off as usize;
                if r_core >= coff {
                    let r_start = r_core - coff;
                    if r_start + 16 <= orig_len {
                        let f_start = orig_len - (r_start + 16);
                        let sc = score_block_rc(seq, f_start, blk);
                        let eff_min =
                            (blk.min_score as i32).max(((blk.max_score as i32) * 58) / 100);
                        if sc >= eff_min {
                            let hit = Hit {
                                strand_pos: r_start,
                                block_idx: local_idx,
                                model_pos: blk.model_pos as usize,
                                score: sc,
                            };
                            match bucket {
                                0 => hits_bac_rev.push(hit),
                                1 => hits_arc_rev.push(hit),
                                _ => hits_euk_rev.push(hit),
                            }
                        }
                    }
                }
            }
        }
    }

    let mut raw_calls = Vec::new();
    chain_hits(hits_bac_fwd, seq, false, SsuDomain::Bacteria, BAC_16S_LEN, &mut raw_calls);
    chain_hits(hits_arc_fwd, seq, false, SsuDomain::Archaea, ARC_16S_LEN, &mut raw_calls);
    chain_hits(hits_euk_fwd, seq, false, SsuDomain::Eukaryota, EUK_18S_LEN, &mut raw_calls);
    chain_hits(hits_bac_rev, seq, true, SsuDomain::Bacteria, BAC_16S_LEN, &mut raw_calls);
    chain_hits(hits_arc_rev, seq, true, SsuDomain::Archaea, ARC_16S_LEN, &mut raw_calls);
    chain_hits(hits_euk_rev, seq, true, SsuDomain::Eukaryota, EUK_18S_LEN, &mut raw_calls);

    if raw_calls.len() <= 1 {
        return raw_calls;
    }

    // Resolve overlapping calls across Bac16S / Arc16S / Euk18S by keeping highest score.
    raw_calls.sort_by(|a, b| b.score.total_cmp(&a.score));
    let mut kept: Vec<ExtractedSsu> = Vec::new();
    for call in raw_calls {
        let overlaps = kept.iter().any(|k| {
            let ov_start = call.start.max(k.start);
            let ov_end = call.end.min(k.end);
            ov_end > ov_start + 150
        });
        if !overlaps {
            kept.push(call);
        }
    }
    kept
}

/// Compute merged half-open `[start, end)` intervals covering each detected SSU rRNA gene
/// and its linked operon (`16S-ITS-23S-5S` / `18S-ITS-28S`) on a contig of length `seq_len`.
/// Used to exclude conserved rRNA operons from genome-wide 25-mer ANI sketching.
pub fn rrna_operon_intervals(ssus: &[ExtractedSsu], seq_len: usize) -> Vec<(usize, usize)> {
    let mut ivs: Vec<(usize, usize)> = Vec::with_capacity(ssus.len());
    for ssu in ssus {
        let (a, b) = if ssu.strand == '-' {
            (ssu.start.saturating_sub(5000), (ssu.end + 500).min(seq_len))
        } else {
            (ssu.start.saturating_sub(500), (ssu.end + 5000).min(seq_len))
        };
        if a < b {
            ivs.push((a, b));
        }
    }
    if ivs.len() <= 1 {
        return ivs;
    }
    ivs.sort_unstable();
    let mut merged: Vec<(usize, usize)> = Vec::with_capacity(ivs.len());
    for (a, b) in ivs {
        if let Some(last) = merged.last_mut() {
            if a <= last.1 {
                last.1 = last.1.max(b);
                continue;
            }
        }
        merged.push((a, b));
    }
    merged
}
