//! Eukaryotic splice-site position weight matrices (canonical `GT-AG` and `GC-AG`),
//! polypyrimidine tract, branch-point motif, Kozak start consensus, intron length prior,
//! and shared gene/exon prediction structs.

/// A single predicted exon in 0-based half-open coordinates on the forward (`+`) contig strand,
/// or on the working strand prior to finalization.
#[derive(Debug, Clone, PartialEq)]
pub struct Exon {
    /// 0-based inclusive start on the forward contig sequence.
    pub start: usize,
    /// 0-based inclusive end on the forward contig sequence (`start <= end`).
    pub end: usize,
    /// Per-exon alignment or coding score.
    pub score: f64,
    /// GFF3 CDS phase (`0`, `1`, or `2`: bases to skip at exon 5' end to reach next full codon).
    pub phase: u8,
}

/// A predicted eukaryotic multi-exon or single-exon gene.
#[derive(Debug, Clone)]
pub struct PredictedGene {
    pub target_id: String,
    pub target_idx: usize,
    pub contig_id: String,
    pub contig_idx: usize,
    pub strand: char, // '+' or '-'
    pub bitscore: i32,
    pub evalue: f64,
    pub raw_score: f64,
    /// Exons ordered in 5' -> 3' transcriptional order (ascending on `+`, descending on `-`).
    pub exons: Vec<Exon>,
    /// Spliced coding DNA sequence in 5' -> 3' orientation (exact multiple of 3, excluding terminal stop).
    pub cds_seq: Vec<u8>,
    /// Translated amino-acid sequence (exact `cds_seq.len() / 3`).
    pub protein_seq: Vec<u8>,
    /// Count of canonical `GT-AG` introns in this gene.
    pub n_gt_ag: usize,
    /// Count of non-canonical `GC-AG` introns in this gene.
    pub n_gc_ag: usize,
}

impl PredictedGene {
    /// 0-based inclusive minimum coordinate on the forward contig.
    pub fn gene_start(&self) -> usize {
        self.exons.iter().map(|e| e.start).min().unwrap_or(0)
    }

    /// 0-based inclusive maximum coordinate on the forward contig.
    pub fn gene_end(&self) -> usize {
        self.exons.iter().map(|e| e.end).max().unwrap_or(0)
    }

    /// Total spliced CDS length in nucleotides.
    pub fn cds_len(&self) -> usize {
        self.cds_seq.len()
    }
}

/// Shared prediction parameters used by both homology-guided and ab initio engines.
#[derive(Debug, Clone)]
pub struct PredictConfig {
    pub min_length_aa: usize,
    pub min_intron: usize,
    pub max_intron: usize,
    pub metaeuk_tcov: f64,
    pub metaeuk_eval: f64,
    pub allow_gc_ag: bool,
    pub threads: usize,
}

impl Default for PredictConfig {
    fn default() -> Self {
        Self {
            min_length_aa: 20,
            min_intron: 30,
            max_intron: 10_000,
            metaeuk_tcov: 0.6,
            metaeuk_eval: 1e-4,
            allow_gc_ag: true,
            threads: 1,
        }
    }
}

/// 5' splice donor PWM over positions `-3, -2, -1, (+0=G, +1=T/C), +2, +3, +4, +5`
/// around consensus `MAG | GTRAGT` (`A=0, C=1, G=2, T=3`).
/// Values are natural log-odds relative to uniform 0.25 background.
const DONOR_PWM: [[f32; 4]; 7] = [
    // pos -3: M (A/C)
    [0.35, 0.35, -0.35, -0.55],
    // pos -2: A
    [0.75, -0.55, -0.55, -0.45],
    // pos -1: G
    [-0.65, -1.25, 1.10, -0.95],
    // pos +2 (3rd intron base): R (A/G)
    [0.75, -1.10, 0.65, -0.95],
    // pos +3 (4th intron base): A
    [0.85, -0.75, -0.35, -0.55],
    // pos +4 (5th intron base): G
    [-0.85, -1.25, 1.15, -0.85],
    // pos +5 (6th intron base): T
    [-0.35, -0.30, -0.35, 0.65],
];

/// Penalty applied to `GC` donor relative to canonical `GT` donor (~99:1 eukaryotic ratio).
pub const GC_DONOR_PENALTY: f32 = -6.8;

/// Checks whether `d` is a valid 5' splice donor (`dna[d..d+2]` is `GT`, or `GC` if allowed).
/// `d` is the 0-based index of the first intronic base (`G`) on the encoded (`0..=4`) strand.
#[inline]
pub fn is_valid_donor(dna: &[u8], d: usize, allow_gc: bool) -> bool {
    if d + 2 > dna.len() || dna[d] != 2 {
        return false;
    }
    let b1 = dna[d + 1];
    b1 == 3 || (allow_gc && b1 == 1)
}

/// Returns true iff `dna[d..d+2]` is canonical `GT` (`2, 3`).
#[inline]
pub fn is_gt_donor(dna: &[u8], d: usize) -> bool {
    d + 2 <= dna.len() && dna[d] == 2 && dna[d + 1] == 3
}

/// Scores a 5' splice donor at `d` (where `dna[d..d+2]` is `GT` or `GC`).
/// Returns `None` if `dna[d..d+2]` is not a permitted donor dinucleotide.
#[inline]
pub fn score_donor(dna: &[u8], d: usize, allow_gc: bool) -> Option<f32> {
    if d + 2 > dna.len() || dna[d] != 2 {
        return None;
    }
    let b1 = dna[d + 1];
    let mut score = if b1 == 3 {
        // Canonical GT base log-odds (2 * ln(4) ≈ 2.77 scaled cleanly)
        2.5_f32
    } else if allow_gc && b1 == 1 {
        2.5_f32 + GC_DONOR_PENALTY
    } else {
        return None;
    };

    // Flanking exonic positions -3, -2, -1
    if d >= 3 {
        let b = dna[d - 3];
        if b < 4 {
            score += DONOR_PWM[0][b as usize];
        }
    }
    if d >= 2 {
        let b = dna[d - 2];
        if b < 4 {
            score += DONOR_PWM[1][b as usize];
        }
    }
    if d >= 1 {
        let b = dna[d - 1];
        if b < 4 {
            score += DONOR_PWM[2][b as usize];
        }
    }
    // Flanking intronic positions +2, +3, +4, +5
    let n = dna.len();
    for (idx, off) in [(3usize, 2usize), (4, 3), (5, 4), (6, 5)] {
        if d + off < n {
            let b = dna[d + off];
            if b < 4 {
                score += DONOR_PWM[idx][b as usize];
            }
        }
    }
    Some(score)
}

/// Checks whether `a` is a valid 3' splice acceptor (`dna[a-2..a] == AG`).
/// `a` is the 0-based index of the first exonic base after the intron.
#[inline]
pub fn is_valid_acceptor(dna: &[u8], a: usize) -> bool {
    a >= 2 && a <= dna.len() && dna[a - 2] == 0 && dna[a - 1] == 2
}

/// Scores a 3' splice acceptor at `a` (where `dna[a-2..a] == AG`), combining:
/// - Canonical `AG` dinucleotide
/// - `-3` pyrimidine consensus (`C/T` strongly favored, `G` strongly disfavored)
/// - `+0` exonic `G` mild preference
/// - Polypyrimidine tract (`C/T` density in `[-18..-4]`)
/// - Branch-point motif (`YTRAC` / `CTRAY` / `YTRAY` in `[-45..-12]`)
#[inline]
pub fn score_acceptor(dna: &[u8], a: usize) -> Option<f32> {
    if !is_valid_acceptor(dna, a) {
        return None;
    }
    let mut score = 2.5_f32;

    // Position -3: C/T strongly favored, G strongly penalized
    if a >= 3 {
        score += match dna[a - 3] {
            1 => 0.90,  // C
            3 => 0.70,  // T
            0 => -0.50, // A
            2 => -1.80, // G
            _ => 0.0,
        };
    }

    // Position -4: mild preference away from G
    if a >= 4 {
        score += match dna[a - 4] {
            1 | 3 => 0.25,
            0 => 0.05,
            2 => -0.35,
            _ => 0.0,
        };
    }

    // Position +0 (first exonic base): G preferred in MAG|GTRAGT...YAG|G
    if a < dna.len() {
        score += match dna[a] {
            2 => 0.45,
            0 => 0.10,
            1 => -0.15,
            3 => -0.35,
            _ => 0.0,
        };
    }

    // Polypyrimidine tract in [a-18 .. a-4]
    let ppt_start = a.saturating_sub(18);
    let ppt_end = a.saturating_sub(4);
    if ppt_end > ppt_start {
        let mut pyr = 0i32;
        let mut len = 0i32;
        for &b in &dna[ppt_start..ppt_end] {
            if b < 4 {
                len += 1;
                if b == 1 || b == 3 {
                    pyr += 1;
                }
            }
        }
        if len > 0 {
            let frac = (pyr as f32) / (len as f32);
            // Centered at 0.50 background; up to +1.8 for pure poly-Y, down to -1.2 for purine-rich
            score += (frac - 0.50) * 3.2;
        }
    }

    // Branch-point scan in [a-45 .. a-10] for canonical eukaryotic/fungal YTRAC / CTRAY
    let bp_start = a.saturating_sub(45);
    let bp_end = a.saturating_sub(10);
    if bp_end >= bp_start + 5 {
        let mut best_bp = 0.0_f32;
        for p in bp_start..=(bp_end - 5) {
            // Core consensus: [C/T] T [A/G] A [C/T] (fungal/eukaryotic CTAAC / TTAAC / CTGAC)
            let b0 = dna[p];
            let b1 = dna[p + 1];
            let b2 = dna[p + 2];
            let b3 = dna[p + 3];
            let b4 = dna[p + 4];
            if b3 == 0 && b1 == 3 {
                let mut m = 0.4_f32;
                if b0 == 1 || b0 == 3 {
                    m += 0.45;
                }
                if b2 == 0 || b2 == 2 {
                    m += 0.55;
                }
                if b4 == 1 || b4 == 3 {
                    m += 0.45;
                }
                // Extra bonus for exact fungal branch-point CTAAC / CTGAC / TACTAAC
                if b0 == 1 && b4 == 1 {
                    m += 0.35;
                }
                if m > best_bp {
                    best_bp = m;
                }
            }
        }
        score += best_bp;
    }

    Some(score)
}

/// Scores a Kozak translation initiation context around `ATG` at `pos` (`[A/G]NNATGG`).
#[inline]
pub fn score_kozak(dna: &[u8], pos: usize) -> f32 {
    let mut score = 0.0_f32;
    // -3: purine (A strongly preferred, then G)
    if pos >= 3 {
        score += match dna[pos - 3] {
            0 => 1.10,
            2 => 0.45,
            1 => -0.25,
            3 => -0.60,
            _ => 0.0,
        };
    }
    // -2: A/C preferred in fungi & general eukaryotes
    if pos >= 2 {
        score += match dna[pos - 2] {
            0 => 0.35,
            1 => 0.25,
            2 => -0.25,
            3 => -0.20,
            _ => 0.0,
        };
    }
    // -1: A/C preferred
    if pos >= 1 {
        score += match dna[pos - 1] {
            0 => 0.40,
            1 => 0.35,
            2 => -0.10,
            3 => -0.45,
            _ => 0.0,
        };
    }
    // +4 (first base after ATG): G preferred (canonical Kozak), A mild
    if pos + 3 < dna.len() {
        score += match dna[pos + 3] {
            2 => 0.55,
            0 => 0.15,
            1 => -0.10,
            3 => -0.35,
            _ => 0.0,
        };
    }
    score
}

/// Smooth log-prior for eukaryotic intron length (in bp).
/// Peaks in the microeukaryotic/fungal sweet spot (45..180 bp) and decays smoothly
/// toward `min_intron` and `max_intron`.
#[inline]
pub fn intron_length_score(len: usize) -> f32 {
    if len < 20 {
        return -50.0;
    }
    let lf = len as f32;
    if len < 40 {
        // Very short introns (20..39 bp) are rare and gently penalized
        -0.14 * (40.0 - lf)
    } else if len <= 160 {
        // Sweet spot for fungal/algal/protist introns
        0.5
    } else if len <= 1000 {
        0.5 - 1.75 * (lf / 160.0).ln()
    } else {
        // Long introns (1 kb .. 10 kb): smooth log decay
        0.5 - 1.75 * (1000.0_f32 / 160.0).ln() - 2.6 * (lf / 1000.0).ln()
    }
}
