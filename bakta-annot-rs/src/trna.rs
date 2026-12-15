//! Cloverleaf 20-AA prokaryotic tRNA detector and bacterial tmRNA (ssrA) motif detector.
//! Anchors on the conserved T-arm (`GTTC[AG]A`), evaluates full secondary structure
//! (acceptor stem, D-arm, anticodon arm, variable loop, T-arm) and invariant nucleotides.

use crate::fasta::{complement_base, decode_base, Contig, BASE_A, BASE_C, BASE_G, BASE_T};
use crate::genetic_code::{codon_index, GeneticCode};

/// A detected prokaryotic tRNA gene in 0-based half-open genomic coordinates `[start, end)`.
#[derive(Clone, Debug)]
pub struct TrnaCall {
    pub contig_index: usize,
    pub start: usize,
    pub end: usize,
    pub strand: i8,
    /// Three-letter amino acid code (e.g. `"Ala"`, `"Met"`, `"Leu"`, `"Sec"`, `"Sup"`).
    pub amino_acid: &'static str,
    /// Three-letter lowercase DNA anticodon (5'->3' on tRNA strand), e.g. `"ctg"`.
    pub anticodon: String,
    /// 1-based position of anticodon within the tRNA gene.
    pub anticodon_pos: usize,
    pub score: f64,
}

impl TrnaCall {
    pub fn gene_symbol(&self) -> String {
        format!("trn{}", aa3_to_aa1(self.amino_acid))
    }

    pub fn product(&self) -> String {
        format!("tRNA-{}({})", self.amino_acid, self.anticodon)
    }

    pub fn name(&self) -> String {
        format!("tRNA-{}", self.amino_acid)
    }
}

/// A detected bacterial tmRNA (`ssrA`) gene in 0-based half-open genomic coordinates `[start, end)`.
#[derive(Clone, Debug)]
pub struct TmrnaCall {
    pub contig_index: usize,
    pub start: usize,
    pub end: usize,
    pub strand: i8,
    /// Predicted proteolysis tag peptide (e.g. `"ANDENYALAA"`).
    pub tag_peptide: String,
    pub score: f64,
}

/// Precomputed 6-mer seed table for fast T-arm anchoring (`GTTC[GA]A` + 1-mismatch neighbors).
pub struct TrnaScanner {
    /// Bit 0 = exact or 1-mismatch match to `GTTC[GA]A` starting at `t-1` (where `t` is T54).
    tloop_seed: [u8; 4096],
    pub min_trna_score: f64,
    pub min_tmrna_score: f64,
}

impl TrnaScanner {
    pub fn new() -> Self {
        Self {
            tloop_seed: build_tloop_seed_table(),
            min_trna_score: 112.0,
            min_tmrna_score: 72.0,
        }
    }

    /// Scan both strands of a contig for canonical cloverleaf tRNAs and tmRNAs.
    pub fn scan_contig(&self, contig: &Contig, rc: &[u8]) -> (Vec<TrnaCall>, Vec<TmrnaCall>) {
        let len = contig.len();
        if len < 68 {
            return (Vec::new(), Vec::new());
        }
        let mut trnas = Vec::new();
        let mut tmrnas = Vec::new();

        for (seq, is_rev) in [(&contig.seq[..], false), (rc, true)] {
            self.scan_strand_trna(seq, len, is_rev, contig.index, &mut trnas);
            if len >= 290 {
                self.scan_strand_tmrna(seq, len, is_rev, contig.index, &mut tmrnas);
            }
        }

        // Deduplicate overlapping tRNA hits (keep highest cloverleaf score).
        trnas.sort_by(|a, b| {
            b.score
                .partial_cmp(&a.score)
                .unwrap_or(std::cmp::Ordering::Equal)
        });
        let mut kept_trnas: Vec<TrnaCall> = Vec::new();
        for c in trnas {
            let ov = kept_trnas
                .iter()
                .any(|k| c.start < k.end && k.start < c.end);
            if !ov {
                kept_trnas.push(c);
            }
        }
        kept_trnas.sort_by_key(|c| (c.start, c.end));

        // Deduplicate tmRNAs and suppress any tmRNA whose 3' TLD is already a stronger standalone tRNA.
        tmrnas.sort_by(|a, b| {
            b.score
                .partial_cmp(&a.score)
                .unwrap_or(std::cmp::Ordering::Equal)
        });
        let mut kept_tmrnas: Vec<TmrnaCall> = Vec::new();
        for m in tmrnas {
            let ov_tm = kept_tmrnas
                .iter()
                .any(|k| m.start < k.end && k.start < m.end);
            let ov_trna = kept_trnas.iter().any(|t| {
                // Only conflict if the tRNA covers the exact 3' TLD or 5' acceptor region of tmRNA.
                let ov_s = m.start.max(t.start);
                let ov_e = m.end.min(t.end);
                ov_e > ov_s && (ov_e - ov_s) >= 40
            });
            if !ov_tm && !ov_trna {
                kept_tmrnas.push(m);
            }
        }
        kept_tmrnas.sort_by_key(|c| (c.start, c.end));

        (kept_trnas, kept_tmrnas)
    }

    fn scan_strand_trna(
        &self,
        seq: &[u8],
        orig_len: usize,
        is_rev: bool,
        contig_index: usize,
        out: &mut Vec<TrnaCall>,
    ) {
        let slen = seq.len();
        let mut kmer6 = 0usize;
        let mut valid = 0usize;

        for (i, &code) in seq.iter().enumerate() {
            if code > 3 {
                valid = 0;
                kmer6 = 0;
                continue;
            }
            kmer6 = ((kmer6 << 2) | (code as usize)) & 0xFFF;
            valid += 1;
            if valid < 6 {
                continue;
            }
            if self.tloop_seed[kmer6] == 0 {
                continue;
            }
            // Seed starts at `i - 5` (G53), so T54 (start of 7-nt T-loop) is at `t = i - 4`.
            let t = i - 4;
            if t < 46 || t + 20 > slen {
                continue;
            }

            // Score T-stem (5 bp: [t-5..t] paired with [t+7..t+12]) and T-loop ([t..t+7]).
            let (t_pairs, t_wc, t_stem_sc) = score_stem(seq, t - 5, t + 7, 5);
            if t_pairs < 4 || t_wc < 3 {
                continue;
            }
            let t_loop_sc = score_t_loop(seq, t);
            if t_loop_sc < 14.0 {
                continue;
            }

            // Search for optimal Acceptor 5' (`a5`) and Anticodon arm (`ac5`) for this T-arm.
            let mut best_sc = self.min_trna_score - 1e-6;
            let mut best_call: Option<(usize, usize, usize, String, &'static str, f64)> = None;

            let min_a5 = t.saturating_sub(74);
            let max_a5 = t.saturating_sub(45);

            for a5 in min_a5..=max_a5 {
                // Acceptor stem: 7 bp `[a5..a5+7]` paired with `[t+12..t+19]`.
                let (acc_pairs, acc_wc, acc_sc) = score_stem(seq, a5, t + 12, 7);
                if acc_pairs < 5 || acc_wc < 4 {
                    continue;
                }
                // Disallow double mismatch in inner 5 bp of acceptor stem.
                let (inner_p, _, _) = score_stem(seq, a5 + 1, t + 13, 5);
                if inner_p < 4 {
                    continue;
                }

                // Invariant T8 (a5+7) and R9 (a5+8) between acceptor and D-arm.
                let mut inv_sc = 0.0;
                if seq[a5 + 7] == BASE_T {
                    inv_sc += 4.5;
                } else if seq[a5 + 7] == BASE_A {
                    inv_sc += 0.5;
                } else {
                    inv_sc -= 2.5;
                }
                if seq[a5 + 8] == BASE_A || seq[a5 + 8] == BASE_G {
                    inv_sc += 2.0;
                }

                // Anticodon arm (`ac5..ac5+17`): distance from `a5+7` is 16..=23 (D-arm + spacers),
                // and variable loop `vlen = (t-5) - (ac5+17)` is 3..=25.
                let ac_min = a5 + 22;
                let ac_max = (a5 + 31).min(t - 25);
                if ac_min > ac_max {
                    continue;
                }

                for ac5 in ac_min..=ac_max {
                    let vlen = (t - 5) - (ac5 + 17);
                    if !(3..=25).contains(&vlen) {
                        continue;
                    }

                    // Anticodon stem: 5 bp `[ac5..ac5+5]` paired with `[ac5+12..ac5+17]`.
                    let (ac_pairs, ac_wc, ac_stem_sc) = score_stem(seq, ac5, ac5 + 12, 5);
                    if ac_pairs < 4 || ac_wc < 3 {
                        continue;
                    }

                    // Anticodon loop `[ac5+5..ac5+12]`: Y32-T33-NNN-R37-Y38.
                    // Strongly prefer T33, while allowing rare non-canonical A33/C33/G33 variants
                    // (such as some bacterial Type II tRNA-Ser isoacceptors) when stems are strong.
                    let b32 = seq[ac5 + 5];
                    let b33 = seq[ac5 + 6];
                    let b37 = seq[ac5 + 10];
                    let mut ac_loop_sc = 0.0;
                    if b33 == BASE_T {
                        ac_loop_sc += 6.5;
                    } else if b33 == BASE_C {
                        ac_loop_sc -= 2.0;
                    } else {
                        ac_loop_sc -= 4.5;
                    }
                    if b32 == BASE_C || b32 == BASE_T {
                        ac_loop_sc += 3.0;
                    } else {
                        ac_loop_sc -= 2.0;
                    }
                    if b37 == BASE_A || b37 == BASE_G {
                        ac_loop_sc += 4.0;
                    } else {
                        ac_loop_sc -= 3.0;
                    }
                    // Position 38 is usually A/C/T (rarely G).
                    if seq[ac5 + 11] == BASE_A {
                        ac_loop_sc += 1.5;
                    }

                    // D-arm resides in `[a5+9 .. ac5-1]`.
                    let d_sc = score_d_arm(seq, a5 + 9, ac5 - 1);
                    if d_sc < 8.0 {
                        continue;
                    }

                    // Variable loop geometry: Type I (4-5 nt) vs Type II (11-24 nt with stem).
                    let var_start = ac5 + 17;
                    let var_end = t - 5;
                    let var_sc = score_variable_loop(seq, var_start, var_end);

                    // Tertiary base-pair bonuses: G19-C56 (implicit in T-loop C56 + D-loop GG),
                    // R15-Y48 (Levitt pair: pos `a5+14` or `a5+13` vs `t-6`), discriminator & CCA.
                    let mut tert_sc = 0.0;
                    let b48 = seq[t - 6];
                    if b48 == BASE_C || b48 == BASE_T {
                        tert_sc += 2.0;
                    }
                    // G53-C61 base pair closing T-loop.
                    if seq[t - 1] == BASE_G && seq[t + 7] == BASE_C {
                        tert_sc += 3.0;
                    }
                    // Optional encoded 3' CCA tail bonus.
                    let has_cca = t + 23 <= slen
                        && seq[t + 20] == BASE_C
                        && seq[t + 21] == BASE_C
                        && seq[t + 22] == BASE_A;
                    if has_cca {
                        tert_sc += 2.5;
                    }
                    // Penalize N bases inside candidate tRNA.
                    if seq[a5..t + 20].iter().any(|&b| b >= 4) {
                        continue;
                    }

                    let total = acc_sc + t_stem_sc + t_loop_sc + ac_stem_sc + ac_loop_sc + d_sc
                        + var_sc + inv_sc + tert_sc;

                    if total > best_sc {
                        let ac_b0 = seq[ac5 + 7];
                        let ac_b1 = seq[ac5 + 8];
                        let ac_b2 = seq[ac5 + 9];
                        if let Some(aa) = anticodon_to_aa(ac_b0, ac_b1, ac_b2) {
                            let ac_str = String::from_utf8(vec![
                                decode_base(ac_b0).to_ascii_lowercase(),
                                decode_base(ac_b1).to_ascii_lowercase(),
                                decode_base(ac_b2).to_ascii_lowercase(),
                            ])
                            .unwrap();
                            let end_excl = if has_cca { t + 23 } else { t + 20 };
                            let ac_pos_1based = (ac5 + 7) - a5 + 1;
                            best_sc = total;
                            best_call = Some((a5, end_excl, ac_pos_1based, ac_str, aa, total));
                        }
                    }
                }
            }

            if let Some((st, en, ac_pos, ac_str, aa, sc)) = best_call {
                let (g_start, g_end, strand) = if !is_rev {
                    (st, en, 1i8)
                } else {
                    (orig_len - en, orig_len - st, -1i8)
                };
                out.push(TrnaCall {
                    contig_index,
                    start: g_start,
                    end: g_end,
                    strand,
                    amino_acid: aa,
                    anticodon: ac_str,
                    anticodon_pos: ac_pos,
                    score: sc,
                });
            }
        }
    }

    /// Detect bacterial tmRNA (`ssrA`): 3' T-arm + 7-bp acceptor stem pairing with a 5' end
    /// `290..440` bp upstream (`GGGG...` / `...CCCC[AT]CCA`) plus an internal proteolysis tag ORF
    /// terminating in `...ALAA*` / `...LAA*` / `...VAA*`.
    fn scan_strand_tmrna(
        &self,
        seq: &[u8],
        orig_len: usize,
        is_rev: bool,
        contig_index: usize,
        out: &mut Vec<TmrnaCall>,
    ) {
        let slen = seq.len();
        let mut kmer6 = 0usize;
        let mut valid = 0usize;

        for (i, &code) in seq.iter().enumerate() {
            if code > 3 {
                valid = 0;
                kmer6 = 0;
                continue;
            }
            kmer6 = ((kmer6 << 2) | (code as usize)) & 0xFFF;
            valid += 1;
            if valid < 6 {
                continue;
            }
            if self.tloop_seed[kmer6] == 0 {
                continue;
            }
            let t = i - 4;
            if t < 10 || t + 20 > slen {
                continue;
            }
            // Strong T-arm required for tmRNA TLD.
            let (t_pairs, t_wc, t_stem_sc) = score_stem(seq, t - 5, t + 7, 5);
            if t_pairs < 4 || t_wc < 4 {
                continue;
            }
            let t_loop_sc = score_t_loop(seq, t);
            if t_loop_sc < 18.0 {
                continue;
            }
            // Classic bacterial tmRNA 3' acceptor arm contains a C-rich stretch pairing with 5' GGGG.
            let acc3 = &seq[t + 12..t + 19];
            let c_count = acc3.iter().filter(|&&b| b == BASE_C).count();
            if c_count < 3 {
                continue;
            }

            let has_cca = t + 23 <= slen
                && seq[t + 20] == BASE_C
                && seq[t + 21] == BASE_C
                && seq[t + 22] == BASE_A;

            let mut best: Option<(usize, usize, String, f64)> = None;

            // 1. Canonical one-piece tmRNA: 5' acceptor stem `270..420` bp upstream of T-loop.
            if t >= 270 {
                let min_a5 = t.saturating_sub(420);
                let max_a5 = t.saturating_sub(270);

                for a5 in min_a5..=max_a5 {
                    // tmRNA 5' starts almost universally with `GGG` (or `GG[GA]`).
                    if !(seq[a5] == BASE_G
                        && seq[a5 + 1] == BASE_G
                        && (seq[a5 + 2] == BASE_G || seq[a5 + 2] == BASE_A))
                    {
                        continue;
                    }
                    let (acc_pairs, acc_wc, acc_sc) = score_stem(seq, a5, t + 12, 7);
                    if acc_pairs < 6 || acc_wc < 5 {
                        continue;
                    }
                    // Check tmRNA invariant G-U wobble at position 3-70 (alaRS recognition!) or strong GC stem.
                    let has_gu3 = seq[a5 + 2] == BASE_G && seq[t + 16] == BASE_T;

                    // Search for internal proteolysis tag ORF `65..220` bp downstream of `a5`,
                    // coding for 8-18 residues ending in `[LAIVF]AA*` (classic `ANDENYALAA*`).
                    if let Some((tag_pep, tag_sc)) =
                        find_tmrna_tag_orf(seq, a5 + 65, (a5 + 220).min(t - 40))
                    {
                        let total = acc_sc
                            + t_stem_sc
                            + t_loop_sc
                            + tag_sc
                            + if has_gu3 { 5.0 } else { 0.0 }
                            + if has_cca { 4.0 } else { 0.0 };
                        if total >= self.min_tmrna_score {
                            let end_excl = if has_cca { t + 23 } else { t + 20 };
                            if best.as_ref().map_or(true, |b| total > b.3) {
                                best = Some((a5, end_excl, tag_pep, total));
                            }
                        }
                    }
                }
            }

            // 2. Permuted (two-piece) tmRNA (e.g. Cyanobacteria / Alphaproteobacteria):
            // 3' T-arm + acceptor 3' precedes the 5' acceptor stem (`GGG...`) by a short intervening
            // sequence (`5..60` bp), followed downstream by the internal proteolysis tag ORF.
            if best.is_none() && t + 210 <= slen {
                let min_a5 = (t + 22).min(slen);
                let max_a5 = (t + 80).min(slen.saturating_sub(150));
                for a5 in min_a5..=max_a5 {
                    if !(seq[a5] == BASE_G
                        && seq[a5 + 1] == BASE_G
                        && (seq[a5 + 2] == BASE_G || seq[a5 + 2] == BASE_A))
                    {
                        continue;
                    }
                    let (acc_pairs, acc_wc, acc_sc) = score_stem(seq, a5, t + 12, 7);
                    if acc_pairs < 6 || acc_wc < 5 {
                        continue;
                    }
                    let has_gu3 = seq[a5 + 2] == BASE_G && seq[t + 16] == BASE_T;
                    let tag_from = a5 + 45;
                    let tag_to = (a5 + 210).min(slen);
                    if let Some((tag_pep, tag_sc)) = find_tmrna_tag_orf(seq, tag_from, tag_to) {
                        let total = acc_sc
                            + t_stem_sc
                            + t_loop_sc
                            + tag_sc
                            + if has_gu3 { 5.0 } else { 0.0 }
                            + if has_cca { 4.0 } else { 0.0 };
                        if total >= self.min_tmrna_score {
                            let st = t.saturating_sub(15);
                            let en = (a5 + 190).min(slen);
                            if best.as_ref().map_or(true, |b| total > b.3) {
                                best = Some((st, en, tag_pep, total));
                            }
                        }
                    }
                }
            }

            if let Some((st, en, tag_pep, sc)) = best {
                let (g_start, g_end, strand) = if !is_rev {
                    (st, en, 1i8)
                } else {
                    (orig_len - en, orig_len - st, -1i8)
                };
                out.push(TmrnaCall {
                    contig_index,
                    start: g_start,
                    end: g_end,
                    strand,
                    tag_peptide: tag_pep,
                    score: sc,
                });
            }
        }
    }
}

impl Default for TrnaScanner {
    fn default() -> Self {
        Self::new()
    }
}

/// Build a 4096-entry LUT matching 6-mers `GTTC[GA]A` (at `t-1..t+5`) with `<= 1` mismatch
/// (excluding mismatches that break both T54 and C56 simultaneously).
fn build_tloop_seed_table() -> [u8; 4096] {
    let mut tbl = [0u8; 4096];
    let cores: [[u8; 6]; 2] = [
        [BASE_G, BASE_T, BASE_T, BASE_C, BASE_G, BASE_A], // GTTCGA
        [BASE_G, BASE_T, BASE_T, BASE_C, BASE_A, BASE_A], // GTTCAA
    ];
    for core in &cores {
        let mut code = 0usize;
        for &b in core {
            code = (code << 2) | (b as usize);
        }
        tbl[code] = 1;
        // Register 1-mismatch neighbors at every position.
        for pos in 0..6 {
            let shift = 2 * (5 - pos);
            let orig = (code >> shift) & 3;
            for alt in 0..4usize {
                if alt != orig {
                    let mut_code = (code & !(3 << shift)) | (alt << shift);
                    tbl[mut_code] = 1;
                }
            }
        }
    }
    tbl
}

/// Score an antiparallel RNA stem of `len` base pairs between `seq[s5..s5+len]` and
/// `seq[s3..s3+len]` (pairing `s5 + i` with `s3 + len - 1 - i`).
/// Returns `(total_pairs, watson_crick_pairs, score)`.
#[inline(always)]
fn score_stem(seq: &[u8], s5: usize, s3: usize, len: usize) -> (u8, u8, f64) {
    let mut pairs = 0u8;
    let mut wc = 0u8;
    let mut sc = 0.0f64;
    for i in 0..len {
        let a = seq[s5 + i];
        let b = seq[s3 + len - 1 - i];
        if (a == BASE_G && b == BASE_C) || (a == BASE_C && b == BASE_G) {
            pairs += 1;
            wc += 1;
            sc += 3.6;
        } else if (a == BASE_A && b == BASE_T) || (a == BASE_T && b == BASE_A) {
            pairs += 1;
            wc += 1;
            sc += 3.0;
        } else if (a == BASE_G && b == BASE_T) || (a == BASE_T && b == BASE_G) {
            pairs += 1;
            sc += 1.6;
        } else {
            sc -= 2.5;
        }
    }
    (pairs, wc, sc)
}

/// Score the 7-nt T-loop starting at `t` (`T54 T55 C56 R57 A58 N59 Y60`).
#[inline(always)]
fn score_t_loop(seq: &[u8], t: usize) -> f64 {
    let mut sc = 0.0;
    // Pos 54: T (strongly conserved)
    sc += if seq[t] == BASE_T { 5.0 } else { -3.0 };
    // Pos 55: T (almost universal)
    sc += if seq[t + 1] == BASE_T { 5.5 } else { -3.5 };
    // Pos 56: C (almost universal)
    sc += if seq[t + 2] == BASE_C { 5.5 } else { -3.5 };
    // Pos 57: R (G or A)
    sc += if seq[t + 3] == BASE_G || seq[t + 3] == BASE_A {
        3.5
    } else {
        -2.5
    };
    // Pos 58: A (almost universal)
    sc += if seq[t + 4] == BASE_A { 5.0 } else { -3.0 };
    // Pos 59: any (slight A/T preference)
    if seq[t + 5] == BASE_A || seq[t + 5] == BASE_T {
        sc += 0.5;
    }
    // Pos 60: Y (C or T)
    sc += if seq[t + 6] == BASE_C || seq[t + 6] == BASE_T {
        2.5
    } else {
        -1.5
    };
    sc
}

/// Score the D-arm within `[d_start..d_end]` (3-4 bp stem + 6-11 nt loop with invariant A14, GG18-19).
fn score_d_arm(seq: &[u8], d_start: usize, d_end: usize) -> f64 {
    if d_end <= d_start + 10 {
        return -10.0;
    }
    let mut best = -10.0f64;
    for stem_len in [4usize, 3] {
        for off5 in 0..=1usize {
            for off3 in 0..=4usize {
                let s5 = d_start + off5;
                let s3_end = d_end.saturating_sub(off3);
                if s3_end < s5 + 2 * stem_len + 5 {
                    continue;
                }
                let s3 = s3_end - stem_len;
                let loop_len = s3 - (s5 + stem_len);
                if !(5..=12).contains(&loop_len) {
                    continue;
                }
                let (pairs, wc, stem_sc) = score_stem(seq, s5, s3, stem_len);
                if pairs < 2 || wc < 2 {
                    continue;
                }
                let l_start = s5 + stem_len;
                let l_end = s3;
                let mut loop_sc = 0.0;
                // Invariant A14 is at first base of D-loop (for 4-bp stem) or second base (3-bp stem).
                if seq[l_start] == BASE_A || (l_start + 1 < l_end && seq[l_start + 1] == BASE_A) {
                    loop_sc += 4.0;
                }
                // Invariant G18-G19 dinucleotide inside D-loop.
                let has_gg = (l_start + 1..l_end - 1)
                    .any(|p| seq[p] == BASE_G && seq[p + 1] == BASE_G);
                if has_gg {
                    loop_sc += 6.5;
                } else {
                    loop_sc -= 2.5;
                }
                // Invariant A21 near 3' end of D-loop.
                if seq[l_end - 1] == BASE_A || (l_end >= l_start + 2 && seq[l_end - 2] == BASE_A) {
                    loop_sc += 2.0;
                }
                let total = stem_sc + loop_sc + if stem_len == 4 { 1.5 } else { 0.0 };
                if total > best {
                    best = total;
                }
            }
        }
    }
    best
}

/// Score variable loop (Type I: 4-5 nt; Type II: 11-24 nt containing an internal variable hairpin).
fn score_variable_loop(seq: &[u8], v_start: usize, v_end: usize) -> f64 {
    let vlen = v_end - v_start;
    if vlen == 4 || vlen == 5 {
        // Canonical Type I variable loop; bonus for G46 / T47 / C48.
        let mut sc = 6.0;
        if seq[v_start + 1] == BASE_G || seq[v_start + 2] == BASE_G {
            sc += 1.5;
        }
        return sc;
    }
    if vlen == 3 || vlen == 6 {
        return 3.0;
    }
    if (11..=25).contains(&vlen) {
        // Type II tRNA (Leu, Ser, Tyr): search for a 3-6 bp variable arm hairpin.
        let mut best_hairpin = 0.0f64;
        for slen in [5usize, 4, 3] {
            if vlen < 2 * slen + 3 {
                continue;
            }
            for s5 in (v_start + 1)..=(v_end - 2 * slen - 3) {
                for s3 in (s5 + slen + 3)..=(v_end - slen) {
                    let (pairs, wc, hsc) = score_stem(seq, s5, s3, slen);
                    if pairs >= slen as u8 - 1 && wc >= slen as u8 - 1 && hsc > best_hairpin {
                        best_hairpin = hsc;
                    }
                }
            }
        }
        if best_hairpin >= 9.0 {
            return 4.0 + (best_hairpin * 0.25).min(4.0);
        }
        return -4.0;
    }
    -2.0
}

/// Search `[from..to]` for a bacterial tmRNA proteolysis tag coding sequence ending in
/// `[LAIV]AA*` preceded by an Ala-starting tag of 8..16 residues.
fn find_tmrna_tag_orf(seq: &[u8], from: usize, to: usize) -> Option<(String, f64)> {
    if to <= from + 24 {
        return None;
    }
    let table = GeneticCode::Code11.aa_table();
    let mut best: Option<(String, f64)> = None;

    for stop_pos in (from + 24)..=(to - 3) {
        let Some(stop_c) = codon_index(seq[stop_pos], seq[stop_pos + 1], seq[stop_pos + 2]) else {
            continue;
        };
        if !GeneticCode::Code11.is_stop_codon(stop_c) {
            continue;
        }
        // Check last 3 amino acids before stop: `[LAIVM][AST]A` (canonical `LAA` or `VAA` or `IAA`).
        let mut tail = [b'X'; 3];
        let mut ok = true;
        for k in 0..3 {
            let p = stop_pos - (3 - k) * 3;
            match codon_index(seq[p], seq[p + 1], seq[p + 2]) {
                Some(ci) => tail[k] = table[ci],
                None => {
                    ok = false;
                    break;
                }
            }
        }
        if !ok {
            continue;
        }
        if tail[2] != b'A' || tail[1] != b'A' || !matches!(tail[0], b'L' | b'V' | b'I' | b'F') {
            continue;
        }

        // Extend upstream 8..=18 codons looking for the resume codon (GCA/GCU/GCC = Ala, or Gly/Ser).
        for n_aa in 8..=18usize {
            if stop_pos < n_aa * 3 + from.saturating_sub(15) {
                break;
            }
            let start_p = stop_pos - n_aa * 3;
            let mut pep = Vec::with_capacity(n_aa);
            let mut valid_orf = true;
            for c in 0..n_aa {
                let p = start_p + c * 3;
                match codon_index(seq[p], seq[p + 1], seq[p + 2]) {
                    Some(ci) => {
                        let aa = table[ci];
                        if aa == b'*' {
                            valid_orf = false;
                            break;
                        }
                        pep.push(aa);
                    }
                    None => {
                        valid_orf = false;
                        break;
                    }
                }
            }
            if !valid_orf {
                continue;
            }
            // Standard bacterial resume codon is Ala (`GCA`/`GCT`/`GCC`) followed by N/D/K/E.
            if pep[0] != b'A' {
                continue;
            }
            let mut sc = 18.0;
            if tail == [b'L', b'A', b'A'] {
                sc += 6.0;
            }
            if pep.len() >= 4 && matches!(pep[1], b'N' | b'D' | b'K' | b'E' | b'A') {
                sc += 4.0;
            }
            if pep.len() >= 5 && matches!(pep[2], b'D' | b'E' | b'N') {
                sc += 3.0;
            }
            // Classic `YALAA` / `FALAA` / `VALAA` motif.
            if n_aa >= 5 && matches!(pep[n_aa - 4], b'A' | b'Y' | b'F' | b'V' | b'L') {
                sc += 3.0;
            }
            let pep_str = String::from_utf8(pep).unwrap();
            if best.as_ref().map_or(true, |b| sc > b.1) {
                best = Some((pep_str, sc));
            }
        }
    }
    best
}

/// Convert a 3-nt anticodon (5'->3' on tRNA) into the standard 3-letter amino acid name.
pub fn anticodon_to_aa(b0: u8, b1: u8, b2: u8) -> Option<&'static str> {
    if b0 >= 4 || b1 >= 4 || b2 >= 4 {
        return None;
    }
    // Codon is reverse complement of anticodon.
    let c0 = complement_base(b2);
    let c1 = complement_base(b1);
    let c2 = complement_base(b0);
    let idx = codon_index(c0, c1, c2)?;
    let aa1 = GeneticCode::Code11.aa_table()[idx];
    Some(match aa1 {
        b'A' => "Ala",
        b'R' => "Arg",
        b'N' => "Asn",
        b'D' => "Asp",
        b'C' => "Cys",
        b'Q' => "Gln",
        b'E' => "Glu",
        b'G' => "Gly",
        b'H' => "His",
        b'I' => "Ile",
        b'L' => "Leu",
        b'K' => "Lys",
        b'M' => "Met",
        b'F' => "Phe",
        b'P' => "Pro",
        b'S' => "Ser",
        b'T' => "Thr",
        b'W' => "Trp",
        b'Y' => "Tyr",
        b'V' => "Val",
        b'*' => {
            // TGA (anticodon TCA) is selenocysteine (Sec) in bacteria; TAA/TAG are Sup.
            if c0 == BASE_T && c1 == BASE_G && c2 == BASE_A {
                "Sec"
            } else {
                "Sup"
            }
        }
        _ => return None,
    })
}

fn aa3_to_aa1(aa3: &str) -> &'static str {
    match aa3 {
        "Ala" => "A",
        "Arg" => "R",
        "Asn" => "N",
        "Asp" => "D",
        "Cys" => "C",
        "Gln" => "Q",
        "Glu" => "E",
        "Gly" => "G",
        "His" => "H",
        "Ile" => "I",
        "Leu" => "L",
        "Lys" => "K",
        "Met" => "M",
        "Phe" => "F",
        "Pro" => "P",
        "Ser" => "S",
        "Thr" => "T",
        "Trp" => "W",
        "Tyr" => "Y",
        "Val" => "V",
        "Sec" => "U",
        _ => "X",
    }
}
