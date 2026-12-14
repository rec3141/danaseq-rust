//! Pure-Rust native tRNA cloverleaf gene finder (ARAGORN-style Box-B / TΨC anchor,
//! 7-bp acceptor stem, D-loop Box-A, 5-bp anticodon stem, 7-nt anticodon loop) with
//! Table 11 anticodon-to-amino-acid decoding for MIMAG completeness.

use crate::io::ContigRecord;
use crate::orf::complement_base;

/// One detected tRNA gene on a contig.
#[derive(Debug, Clone)]
pub struct TrnaHit {
    pub contig_id: String,
    /// 1-based inclusive genomic start coordinate.
    pub start: usize,
    /// 1-based inclusive genomic end coordinate.
    pub end: usize,
    /// `+` or `-` strand.
    pub strand: char,
    /// 3-nt anticodon (5'->3' on tRNA coding strand, uppercase DNA).
    pub anticodon: [u8; 3],
    /// Standard 3-letter amino acid code (e.g. `Ala`, `Met`, or `Sup`/`SeC`).
    pub amino_acid: &'static str,
    /// Standard AA index `0..20` for the 20 canonical amino acids, or `None` for stop/SeC.
    pub aa_index: Option<u8>,
    /// Cloverleaf biophysical score.
    pub score: f32,
}

/// Summary of tRNA genes detected across a MAG.
#[derive(Debug, Clone, Default)]
pub struct TrnaSummary {
    pub total_trna: usize,
    pub unique_aa: usize,
    #[allow(dead_code)]
    pub aa_present: [bool; 20],
    pub hits: Vec<TrnaHit>,
}

const MIN_CLOVERLEAF_SCORE: f32 = 61.0;

/// Scans all contigs in a MAG on both strands for canonical tRNA cloverleaf genes.
pub fn scan_bin_trnas(contigs: &[ContigRecord]) -> TrnaSummary {
    let mut all_hits: Vec<TrnaHit> = Vec::new();
    let mut rc_buf: Vec<u8> = Vec::new();

    for contig in contigs {
        if contig.seq.len() < 70 {
            continue;
        }
        let mut contig_hits = Vec::new();
        scan_strand_trnas(&contig.id, &contig.seq, '+', contig.seq.len(), &mut contig_hits);

        rc_buf.clear();
        rc_buf.reserve(contig.seq.len());
        for &b in contig.seq.iter().rev() {
            rc_buf.push(complement_base(b));
        }
        scan_strand_trnas(&contig.id, &rc_buf, '-', contig.seq.len(), &mut contig_hits);

        if contig_hits.is_empty() {
            continue;
        }

        // Greedy non-maximum suppression per contig across both strands.
        contig_hits.sort_by(|a, b| {
            b.score
                .partial_cmp(&a.score)
                .unwrap_or(std::cmp::Ordering::Equal)
                .then_with(|| a.start.cmp(&b.start))
        });

        let mut kept: Vec<TrnaHit> = Vec::new();
        for hit in contig_hits {
            let overlaps = kept.iter().any(|k| {
                let ov_start = hit.start.max(k.start);
                let ov_end = hit.end.min(k.end);
                ov_end + 10 >= ov_start && ov_end >= ov_start
            });
            if !overlaps {
                kept.push(hit);
            }
        }
        kept.sort_by_key(|h| h.start);
        all_hits.extend(kept);
    }

    let mut aa_present = [false; 20];
    for h in &all_hits {
        if let Some(idx) = h.aa_index {
            aa_present[idx as usize] = true;
        }
    }
    let unique_aa = aa_present.iter().filter(|&&p| p).count();

    TrnaSummary {
        total_trna: all_hits.len(),
        unique_aa,
        aa_present,
        hits: all_hits,
    }
}

fn scan_strand_trnas(
    contig_id: &str,
    seq: &[u8],
    strand: char,
    contig_len: usize,
    out: &mut Vec<TrnaHit>,
) {
    let n = seq.len();
    if n < 70 {
        return;
    }

    // t53 is Sprinzl position 53 (0-based index of the 5' closing base of the 7-nt T-loop).
    // T-stem 5' is [t53-4..=t53], T-loop is [t53+1..=t53+7], T-stem 3' is [t53+8..=t53+12],
    // 3' acceptor stem is [t53+13..t53+20].
    let max_t53 = n.saturating_sub(20);
    for t53 in 48..=max_t53 {
        // Fast Box-B / TΨC-loop seed check (G53-T54-T55-C56-R57-A58-N59-Y60-C61).
        let b53 = seq[t53];
        let b54 = seq[t53 + 1];
        let b55 = seq[t53 + 2];
        let b56 = seq[t53 + 3];
        let b57 = seq[t53 + 4];
        let b58 = seq[t53 + 5];
        let b60 = seq[t53 + 7];
        let b61 = seq[t53 + 8];

        // Core invariant signature: T55-C56 and R57-A58 (allow at most 1 deviation in the 5-base core).
        let core_hits = (b54 == b'T') as u8
            + (b55 == b'T') as u8
            + (b56 == b'C') as u8
            + (b57 == b'A' || b57 == b'G') as u8
            + (b58 == b'A') as u8;
        if core_hits < 4 {
            continue;
        }
        // Require closing pair 53:61 to be base-paired (typically G53:C61).
        let p53_61 = pair_score(b53, b61);
        if p53_61 == 0.0 {
            continue;
        }

        // Evaluate 5-bp T-stem: (t53-k, t53+8+k) for k in 0..5.
        let mut t_stem_score = 0.0f32;
        let mut t_stem_pairs = 0u8;
        for k in 0..5 {
            let ps = pair_score(seq[t53 - k], seq[t53 + 8 + k]);
            if ps > 0.0 {
                t_stem_pairs += 1;
                t_stem_score += ps;
            }
        }
        if t_stem_pairs < 4 || t_stem_score < 7.0 {
            continue;
        }

        // T-loop conservation score (max 12.0).
        let mut t_loop_score = 0.0f32;
        if b53 == b'G' && b61 == b'C' {
            t_loop_score += 2.5;
        } else if p53_61 >= 2.0 {
            t_loop_score += 1.0;
        }
        if b54 == b'T' {
            t_loop_score += 2.0;
        }
        if b55 == b'T' {
            t_loop_score += 2.5;
        }
        if b56 == b'C' {
            t_loop_score += 2.5;
        }
        if b57 == b'A' || b57 == b'G' {
            t_loop_score += 1.0;
        }
        if b58 == b'A' {
            t_loop_score += 1.5;
        }
        if b60 == b'T' || b60 == b'C' {
            t_loop_score += 1.0;
        }
        if t_loop_score < 8.0 {
            continue;
        }

        let acc3 = &seq[t53 + 13..t53 + 20];
        let min_off = 47usize;
        let max_off = 78usize.min(t53);
        let mut best_cand: Option<(f32, usize, usize, [u8; 3])> = None;

        // Search 5' acceptor stem start `s = t53 - offset` covering Type I (70-78 nt) and Type II (79-96 nt).
        for offset in min_off..=max_off {
            let s = t53 - offset;
            let acc5 = &seq[s..s + 7];

            let mut acc_score = 0.0f32;
            let mut acc_pairs = 0u8;
            let mut acc_wc = 0u8;
            for k in 0..7 {
                let ps = pair_score(acc5[k], acc3[6 - k]);
                if ps > 0.0 {
                    acc_pairs += 1;
                    acc_score += ps;
                    if ps >= 2.0 {
                        acc_wc += 1;
                    }
                }
            }
            if acc_pairs < 5 || acc_wc < 4 || acc_score < 10.0 {
                continue;
            }

            // Conserved linker T8 (pos 8 = s+7) and purine R9 (s+8).
            let mut d_base_bonus = 0.0f32;
            if seq[s + 7] == b'T' {
                d_base_bonus += 2.5;
            }
            if seq[s + 8] == b'A' || seq[s + 8] == b'G' {
                d_base_bonus += 0.8;
            }

            // Evaluate best D-stem + D-loop (Box-A) and immediately following 5-bp anticodon stem + 7-nt loop.
            // D-stem 5' starts at s+9 (pos 10), length 4 bp (or 3 bp); D-loop length is 6..=12 nt.
            // Position 26 linker is at d3_end, so anticodon stem 5' starts at ac5 = d3_end + 1.
            let t_stem_5p_start = t53 - 4;
            for d_loop_len in 6..=12usize {
                let d3_start = s + 13 + d_loop_len;
                let ac5 = d3_start + 5; // 4-bp D-stem 3' + 1-nt pos 26 linker
                let ac3_end = ac5 + 17; // 5-bp AC-stem 5' + 7-nt loop + 5-bp AC-stem 3'
                if ac3_end + 3 > t_stem_5p_start {
                    continue;
                }
                let var_len = t_stem_5p_start - ac3_end;
                if !(3..=25).contains(&var_len) {
                    continue;
                }

                // Score 4-bp D-stem (s+9..s+13 paired with d3_start..d3_start+4).
                let mut d_stem_pairs = 0u8;
                let mut d_stem_score = 0.0f32;
                for k in 0..4 {
                    let ps = pair_score(seq[s + 9 + k], seq[d3_start + 3 - k]);
                    if ps > 0.0 {
                        d_stem_pairs += 1;
                        d_stem_score += ps;
                    }
                }
                if d_stem_pairs < 2 {
                    continue;
                }

                // Check conserved Box-A elements in D-loop: A14 (s+13) and GG dinucleotide (G18-G19).
                let mut d_loop_score = 0.0f32;
                if seq[s + 13] == b'A' {
                    d_loop_score += 1.8;
                }
                let d_loop = &seq[s + 13..d3_start];
                let has_gg = d_loop.windows(2).any(|w| w == b"GG");
                if has_gg {
                    d_loop_score += 3.2;
                } else {
                    // Penalize missing G18-G19 motif.
                    d_loop_score -= 2.5;
                }

                // Score 5-bp anticodon stem: [ac5..ac5+5] paired with [ac5+12..ac5+17].
                let mut ac_stem_pairs = 0u8;
                let mut ac_stem_score = 0.0f32;
                for k in 0..5 {
                    let ps = pair_score(seq[ac5 + k], seq[ac5 + 16 - k]);
                    if ps > 0.0 {
                        ac_stem_pairs += 1;
                        ac_stem_score += ps;
                    }
                }
                if ac_stem_pairs < 4 || ac_stem_score < 7.0 {
                    continue;
                }

                // Anticodon loop [ac5+5..ac5+12]: Y32, T33, anticodon(34..36), R37, N38.
                let b32 = seq[ac5 + 5];
                let b33 = seq[ac5 + 6];
                let ac0 = seq[ac5 + 7];
                let ac1 = seq[ac5 + 8];
                let ac2 = seq[ac5 + 9];
                let b37 = seq[ac5 + 10];
                if !is_acgt(ac0) || !is_acgt(ac1) || !is_acgt(ac2) {
                    continue;
                }

                let mut ac_loop_score = 0.0f32;
                if b33 == b'T' {
                    ac_loop_score += 4.5;
                } else {
                    // Non-U33 anticodon loops are extremely rare in bacteria/archaea.
                    ac_loop_score -= 3.5;
                }
                if b32 == b'C' || b32 == b'T' {
                    ac_loop_score += 1.5;
                }
                if b37 == b'A' || b37 == b'G' {
                    ac_loop_score += 1.8;
                }

                // Variable loop plausibility bonus: Type I (4-5 nt) or Type II (10-23 nt with hairpin).
                let var_bonus = if (4..=5).contains(&var_len) {
                    3.0f32
                } else if var_len == 3 || var_len == 6 {
                    1.0f32
                } else if (10..=23).contains(&var_len) {
                    // Check for variable arm stem-loop pairing (Type II Leu/Ser/Tyr).
                    let var_seq = &seq[ac3_end..t_stem_5p_start];
                    let v_pairs = best_variable_arm_pairs(var_seq);
                    if v_pairs >= 3 {
                        2.5f32
                    } else {
                        -2.0f32
                    }
                } else {
                    -1.5f32
                };

                // Optional 3' CCA tail bonus (t53+21..t53+24).
                let mut cca_bonus = 0.0f32;
                let mut gene_end_0 = t53 + 21; // includes discriminator base pos 73
                if t53 + 24 <= n && &seq[t53 + 21..t53 + 24] == b"CCA" {
                    cca_bonus = 1.5;
                    gene_end_0 = t53 + 24;
                } else if gene_end_0 > n {
                    gene_end_0 = n;
                }

                let total_score = t_loop_score
                    + t_stem_score
                    + acc_score
                    + d_base_bonus
                    + d_stem_score
                    + d_loop_score
                    + ac_stem_score
                    + ac_loop_score
                    + var_bonus
                    + cca_bonus;

                if total_score >= MIN_CLOVERLEAF_SCORE {
                    let replace = match best_cand {
                        Some((bs, _, _, _)) => total_score > bs,
                        None => true,
                    };
                    if replace {
                        best_cand = Some((total_score, s, gene_end_0, [ac0, ac1, ac2]));
                    }
                }
            }
        }

        if let Some((score, s0, e0, anticodon)) = best_cand {
            let (g_start, g_end) = if strand == '+' {
                (s0 + 1, e0)
            } else {
                (contig_len - e0 + 1, contig_len - s0)
            };
            let (amino_acid, aa_index) = decode_anticodon(anticodon);
            out.push(TrnaHit {
                contig_id: contig_id.to_owned(),
                start: g_start,
                end: g_end,
                strand,
                anticodon,
                amino_acid,
                aa_index,
                score,
            });
        }
    }
}

/// Evaluates canonical Watson-Crick (`2.0`) and G:U wobble (`1.0`) RNA base pairing.
#[inline]
fn pair_score(a: u8, b: u8) -> f32 {
    match (a, b) {
        (b'A', b'T') | (b'T', b'A') | (b'C', b'G') | (b'G', b'C') => 2.0,
        (b'G', b'T') | (b'T', b'G') => 1.0,
        _ => 0.0,
    }
}

#[inline]
fn is_acgt(b: u8) -> bool {
    matches!(b, b'A' | b'C' | b'G' | b'T')
}

/// Checks for a short stem-loop (3+ bp hairpin) inside a Type II tRNA variable arm.
fn best_variable_arm_pairs(var_seq: &[u8]) -> u8 {
    let m = var_seq.len();
    if m < 9 {
        return 0;
    }
    let mut best = 0u8;
    for s in 0..=m.saturating_sub(9) {
        for e in (s + 9)..=m {
            let mut pairs = 0u8;
            for k in 0..4 {
                if s + k >= e - 1 - k {
                    break;
                }
                if pair_score(var_seq[s + k], var_seq[e - 1 - k]) > 0.0 {
                    pairs += 1;
                }
            }
            if pairs > best {
                best = pairs;
            }
        }
    }
    best
}

/// Translates a 5'->3' DNA anticodon to the standard Table 11 amino acid and index `0..20`.
/// Stop-codon suppressors (`TTA`, `CTA`, `TCA`) return `None` for `aa_index`.
pub fn decode_anticodon(anticodon: [u8; 3]) -> (&'static str, Option<u8>) {
    // Reverse-complement anticodon (5'->3') to mRNA codon (5'->3' in DNA alphabet).
    let codon = [
        complement_base(anticodon[2]),
        complement_base(anticodon[1]),
        complement_base(anticodon[0]),
    ];
    match &codon {
        b"TTT" | b"TTC" => ("Phe", Some(0)),
        b"TTA" | b"TTG" | b"CTT" | b"CTC" | b"CTA" | b"CTG" => ("Leu", Some(1)),
        b"ATT" | b"ATC" | b"ATA" => ("Ile", Some(2)),
        b"ATG" => ("Met", Some(3)),
        b"GTT" | b"GTC" | b"GTA" | b"GTG" => ("Val", Some(4)),
        b"TCT" | b"TCC" | b"TCA" | b"TCG" | b"AGT" | b"AGC" => ("Ser", Some(5)),
        b"CCT" | b"CCC" | b"CCA" | b"CCG" => ("Pro", Some(6)),
        b"ACT" | b"ACC" | b"ACA" | b"ACG" => ("Thr", Some(7)),
        b"GCT" | b"GCC" | b"GCA" | b"GCG" => ("Ala", Some(8)),
        b"TAT" | b"TAC" => ("Tyr", Some(9)),
        b"CAT" | b"CAC" => ("His", Some(10)),
        b"CAA" | b"CAG" => ("Gln", Some(11)),
        b"AAT" | b"AAC" => ("Asn", Some(12)),
        b"AAA" | b"AAG" => ("Lys", Some(13)),
        b"GAT" | b"GAC" => ("Asp", Some(14)),
        b"GAA" | b"GAG" => ("Glu", Some(15)),
        b"TGT" | b"TGC" => ("Cys", Some(16)),
        b"TGG" => ("Trp", Some(17)),
        b"CGT" | b"CGC" | b"CGA" | b"CGG" | b"AGA" | b"AGG" => ("Arg", Some(18)),
        b"GGT" | b"GGC" | b"GGA" | b"GGG" => ("Gly", Some(19)),
        b"TGA" => ("SeC", None),
        b"TAA" | b"TAG" => ("Sup", None),
        _ => ("Unk", None),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Synthesizes a valid canonical bacterial cloverleaf tRNA carrying the given 3-nt anticodon.
    fn make_synthetic_trna(anticodon: &[u8; 3]) -> Vec<u8> {
        let mut s = Vec::new();
        // 5' acceptor stem (7 bp): CGCGGGG
        s.extend_from_slice(b"CGCGGGG");
        // Linker pos 8-9: TG
        s.extend_from_slice(b"TG");
        // D-stem 5' (4 bp): GAGC
        s.extend_from_slice(b"GAGC");
        // D-loop (8 nt, A14 + G18G19): AGTTCGGT
        s.extend_from_slice(b"AGTTCGGT");
        // D-stem 3' (4 bp, pairs with GAGC): GCTC
        s.extend_from_slice(b"GCTC");
        // Pos 26 linker: G
        s.push(b'G');
        // AC-stem 5' (5 bp): CCGGG
        s.extend_from_slice(b"CCGGG");
        // AC-loop (7 nt): C, T, anticodon(3), A, A
        s.push(b'C');
        s.push(b'T');
        s.extend_from_slice(anticodon);
        s.push(b'A');
        s.push(b'A');
        // AC-stem 3' (5 bp, pairs with CCGGG): CCCGG
        s.extend_from_slice(b"CCCGG");
        // Variable loop (5 nt): AGGTC
        s.extend_from_slice(b"AGGTC");
        // T-stem 5' (5 bp): GTAGG
        s.extend_from_slice(b"GTAGG");
        // T-loop (7 nt): TTCAAAT
        s.extend_from_slice(b"TTCAAAT");
        // T-stem 3' (5 bp, pairs with GTAGG): CCTGC (with G:U) -> CCTAC
        s.extend_from_slice(b"CCTAC");
        // 3' acceptor stem (7 bp, pairs with CGCGGGG): CCCCGCG
        s.extend_from_slice(b"CCCCGCG");
        // Discriminator + CCA
        s.extend_from_slice(b"ACCA");
        s
    }

    #[test]
    fn test_all_20_amino_acids_detected_and_decoded() {
        // One canonical anticodon for each of the 20 standard amino acids.
        let anticodons: [[u8; 3]; 20] = [
            *b"GAA", // Phe
            *b"CAG", // Leu
            *b"GAT", // Ile
            *b"CAT", // Met
            *b"TAC", // Val
            *b"TGA", // Ser
            *b"TGG", // Pro
            *b"TGT", // Thr
            *b"TGC", // Ala
            *b"GTA", // Tyr
            *b"GTG", // His
            *b"TTG", // Gln
            *b"GTT", // Asn
            *b"TTT", // Lys
            *b"GTC", // Asp
            *b"TTC", // Glu
            *b"GCA", // Cys
            *b"CCA", // Trp
            *b"ACG", // Arg
            *b"GCC", // Gly
        ];

        let mut seq = Vec::new();
        let spacer = b"ATATATATACGCGCGCGTATATATACGCGCATATATATACGCGCGCGTATATATACGCGC";
        seq.extend_from_slice(spacer);
        for (i, ac) in anticodons.iter().enumerate() {
            let mut gene = make_synthetic_trna(ac);
            // Place half on the reverse strand to test both-strand detection.
            if i % 2 == 1 {
                gene = gene.iter().rev().map(|&b| complement_base(b)).collect();
            }
            seq.extend_from_slice(&gene);
            seq.extend_from_slice(spacer);
        }

        let summary = scan_bin_trnas(&[ContigRecord {
            id: "synth_trna".to_string(),
            seq,
        }]);
        assert_eq!(summary.total_trna, 20, "expected 20 tRNA genes, got {}", summary.total_trna);
        assert_eq!(summary.unique_aa, 20, "expected 20/20 unique AAs, got {}", summary.unique_aa);
    }
}
