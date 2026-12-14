//! Pure-Rust universal 16S, 23S, and 5S rRNA seed-and-extend IUPAC motif cluster scanner.
//! Uses a 4096-entry L1-resident 6-mer seed table to rapidly locate conserved bacterial and
//! archaeal rRNA motifs on both strands, then chains ordered motif clusters into rRNA gene calls.

use crate::io::ContigRecord;
use crate::orf::complement_base;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RrnaKind {
    Ssu16S,
    Lsu23S,
    Rrna5S,
}

impl RrnaKind {
    pub fn as_str(&self) -> &'static str {
        match self {
            RrnaKind::Ssu16S => "16S_rRNA",
            RrnaKind::Lsu23S => "23S_rRNA",
            RrnaKind::Rrna5S => "5S_rRNA",
        }
    }
}

/// One detected rRNA gene locus on a contig.
#[derive(Debug, Clone)]
pub struct RrnaHit {
    pub contig_id: String,
    pub kind: RrnaKind,
    /// 1-based inclusive genomic start coordinate.
    pub start: usize,
    /// 1-based inclusive genomic end coordinate.
    pub end: usize,
    pub strand: char,
    pub matched_motifs: usize,
    pub score: f32,
}

/// Summary of rRNA genes detected across a MAG.
#[derive(Debug, Clone, Default)]
pub struct RrnaSummary {
    pub has_16s: bool,
    pub has_23s: bool,
    pub has_5s: bool,
    pub count_16s: usize,
    pub count_23s: usize,
    pub count_5s: usize,
    pub hits: Vec<RrnaHit>,
}

struct MotifDef {
    kind: RrnaKind,
    /// Motif index within its rRNA kind (ordered 5' -> 3').
    order_idx: u8,
    /// Expected canonical position from 5' start of the rRNA gene (nt).
    canonical_pos: usize,
    /// Offset of the 6-nt seed core within `pattern`.
    seed_offset: usize,
    /// Maximum allowed mismatches against IUPAC masks.
    max_mm: u8,
    /// IUPAC pattern bytes.
    pattern: &'static [u8],
}

/// Universal bacterial + archaeal 16S, 23S, and 5S conserved rRNA motifs.
/// Total <= 32 motifs so each 6-mer seed table entry fits in a `u32` bitmask.
const MOTIFS: &[MotifDef] = &[
    // 16S rRNA (canonical length ~1520 nt)
    MotifDef { kind: RrnaKind::Ssu16S, order_idx: 0, canonical_pos: 340,  seed_offset: 1, max_mm: 2, pattern: b"CCTACGGGRBGCASCAG" },
    MotifDef { kind: RrnaKind::Ssu16S, order_idx: 1, canonical_pos: 515,  seed_offset: 8, max_mm: 2, pattern: b"GTGYCAGCMGCCGCGGTAA" },
    MotifDef { kind: RrnaKind::Ssu16S, order_idx: 2, canonical_pos: 785,  seed_offset: 5, max_mm: 1, pattern: b"GGATTAGATACCC" },
    MotifDef { kind: RrnaKind::Ssu16S, order_idx: 3, canonical_pos: 907,  seed_offset: 11, max_mm: 2, pattern: b"AAACTYAAAKGAATTGACGG" },
    MotifDef { kind: RrnaKind::Ssu16S, order_idx: 4, canonical_pos: 1055, seed_offset: 6, max_mm: 2, pattern: b"ATGGCTGTCGTCAGCTCGT" },
    MotifDef { kind: RrnaKind::Ssu16S, order_idx: 5, canonical_pos: 1100, seed_offset: 4, max_mm: 2, pattern: b"GCAACGAGCGCAACCC" },
    MotifDef { kind: RrnaKind::Ssu16S, order_idx: 6, canonical_pos: 1185, seed_offset: 4, max_mm: 2, pattern: b"GAAGGTGGGGAYGACGT" },
    MotifDef { kind: RrnaKind::Ssu16S, order_idx: 7, canonical_pos: 1390, seed_offset: 7, max_mm: 2, pattern: b"TGYACACACCGCCCGTC" },
    MotifDef { kind: RrnaKind::Ssu16S, order_idx: 8, canonical_pos: 1492, seed_offset: 4, max_mm: 2, pattern: b"AAGTCGTAACAAGGTARCC" },
    // 23S rRNA (canonical length ~2900-3100 nt)
    MotifDef { kind: RrnaKind::Lsu23S, order_idx: 0, canonical_pos: 190,  seed_offset: 6, max_mm: 2, pattern: b"GAACTGAAACATCTAAGT" },
    MotifDef { kind: RrnaKind::Lsu23S, order_idx: 1, canonical_pos: 455,  seed_offset: 8, max_mm: 2, pattern: b"GTTGGCTTAGAAGCAGCC" },
    MotifDef { kind: RrnaKind::Lsu23S, order_idx: 2, canonical_pos: 1070, seed_offset: 10, max_mm: 2, pattern: b"TAACGGTCCTAAGGTAGCG" },
    MotifDef { kind: RrnaKind::Lsu23S, order_idx: 3, canonical_pos: 1930, seed_offset: 7, max_mm: 2, pattern: b"GTAGCGAAATTCCTTGTCGG" },
    MotifDef { kind: RrnaKind::Lsu23S, order_idx: 4, canonical_pos: 2060, seed_offset: 5, max_mm: 1, pattern: b"GACGGAAAGACCC" },
    MotifDef { kind: RrnaKind::Lsu23S, order_idx: 5, canonical_pos: 2450, seed_offset: 6, max_mm: 2, pattern: b"GGGATAACAGGCTGAT" },
    MotifDef { kind: RrnaKind::Lsu23S, order_idx: 6, canonical_pos: 2500, seed_offset: 4, max_mm: 2, pattern: b"CGATGTCGGCTCATC" },
    MotifDef { kind: RrnaKind::Lsu23S, order_idx: 7, canonical_pos: 2580, seed_offset: 6, max_mm: 2, pattern: b"CCTGGGGTGAAGTCG" },
    MotifDef { kind: RrnaKind::Lsu23S, order_idx: 8, canonical_pos: 2660, seed_offset: 5, max_mm: 1, pattern: b"AGTACGAGAGGACC" },
    // 5S rRNA (canonical length ~117 nt, universal Bacteria + Archaea motifs)
    MotifDef { kind: RrnaKind::Rrna5S, order_idx: 0, canonical_pos: 8,   seed_offset: 2, max_mm: 0, pattern: b"GYCATAGC" },
    MotifDef { kind: RrnaKind::Rrna5S, order_idx: 1, canonical_pos: 40,  seed_offset: 0, max_mm: 0, pattern: b"CCGAAC" },
    MotifDef { kind: RrnaKind::Rrna5S, order_idx: 1, canonical_pos: 38,  seed_offset: 3, max_mm: 1, pattern: b"TTCGATCCC" },
    MotifDef { kind: RrnaKind::Rrna5S, order_idx: 2, canonical_pos: 49,  seed_offset: 0, max_mm: 1, pattern: b"GAAGYTAAG" },
    MotifDef { kind: RrnaKind::Rrna5S, order_idx: 3, canonical_pos: 70,  seed_offset: 2, max_mm: 1, pattern: b"CGATGGTAYT" },
    MotifDef { kind: RrnaKind::Rrna5S, order_idx: 3, canonical_pos: 62,  seed_offset: 0, max_mm: 0, pattern: b"AGTAGTKR" },
    MotifDef { kind: RrnaKind::Rrna5S, order_idx: 4, canonical_pos: 95,  seed_offset: 2, max_mm: 0, pattern: b"GRGRRTAGG" },
    MotifDef { kind: RrnaKind::Rrna5S, order_idx: 4, canonical_pos: 96,  seed_offset: 0, max_mm: 0, pattern: b"AGTAGTGGA" },
];

/// Precompiled 6-mer seed table and IUPAC bitmask patterns for fast rRNA scanning.
pub struct RrnaScanner {
    seed_table: [u32; 4096],
    masks: Vec<Vec<u8>>,
}

impl RrnaScanner {
    pub fn new() -> Self {
        let mut seed_table = [0u32; 4096];
        let mut masks = Vec::with_capacity(MOTIFS.len());
        debug_assert!(MOTIFS.len() <= 32);

        for (idx, m) in MOTIFS.iter().enumerate() {
            let pat_masks: Vec<u8> = m.pattern.iter().map(|&b| iupac_mask(b)).collect();
            let seed_slice = &pat_masks[m.seed_offset..m.seed_offset + 6];
            // Expand concrete 6-mers matching the IUPAC seed core (at most a few variants).
            expand_seed_masks(seed_slice, 0, 0, idx, &mut seed_table);
            masks.push(pat_masks);
        }

        Self { seed_table, masks }
    }

    /// Scans all contigs in a MAG on both strands for 16S, 23S, and 5S rRNA genes.
    pub fn scan_bin(&self, contigs: &[ContigRecord]) -> RrnaSummary {
        let mut all_hits: Vec<RrnaHit> = Vec::new();
        let mut rc_buf: Vec<u8> = Vec::new();

        for contig in contigs {
            if contig.seq.len() < 100 {
                continue;
            }
            let mut contig_hits = Vec::new();
            self.scan_strand(&contig.id, &contig.seq, '+', contig.seq.len(), &mut contig_hits);

            rc_buf.clear();
            rc_buf.reserve(contig.seq.len());
            for &b in contig.seq.iter().rev() {
                rc_buf.push(complement_base(b));
            }
            self.scan_strand(&contig.id, &rc_buf, '-', contig.seq.len(), &mut contig_hits);

            if contig_hits.is_empty() {
                continue;
            }

            // Deduplicate overlapping hits of the same rRNA class by keeping the highest-scoring call.
            contig_hits.sort_by(|a, b| {
                b.score
                    .partial_cmp(&a.score)
                    .unwrap_or(std::cmp::Ordering::Equal)
                    .then_with(|| a.start.cmp(&b.start))
            });
            let mut kept: Vec<RrnaHit> = Vec::new();
            for h in contig_hits {
                let dup = kept.iter().any(|k| {
                    k.kind == h.kind && h.start <= k.end && k.start <= h.end
                });
                if !dup {
                    kept.push(h);
                }
            }
            kept.sort_by_key(|h| h.start);
            all_hits.extend(kept);
        }

        let mut summary = RrnaSummary::default();
        for h in &all_hits {
            match h.kind {
                RrnaKind::Ssu16S => {
                    summary.has_16s = true;
                    summary.count_16s += 1;
                }
                RrnaKind::Lsu23S => {
                    summary.has_23s = true;
                    summary.count_23s += 1;
                }
                RrnaKind::Rrna5S => {
                    summary.has_5s = true;
                    summary.count_5s += 1;
                }
            }
        }
        summary.hits = all_hits;
        summary
    }

    fn scan_strand(
        &self,
        contig_id: &str,
        seq: &[u8],
        strand: char,
        contig_len: usize,
        out: &mut Vec<RrnaHit>,
    ) {
        let n = seq.len();
        if n < 100 {
            return;
        }

        let mut hits_16s: Vec<MotifMatch> = Vec::new();
        let mut hits_23s: Vec<MotifMatch> = Vec::new();
        let mut hits_5s: Vec<MotifMatch> = Vec::new();

        // Rolling 12-bit 6-mer code across sequence.
        let mut code: usize = 0;
        let mut valid_run: usize = 0;
        for i in 0..n {
            if let Some(b2) = base_to_2bit(seq[i]) {
                code = ((code << 2) | b2) & 0xFFF;
                valid_run += 1;
            } else {
                valid_run = 0;
                code = 0;
                continue;
            }
            if valid_run < 6 {
                continue;
            }
            let mut mask = self.seed_table[code];
            if mask == 0 {
                continue;
            }
            let seed_start = i - 5;
            while mask != 0 {
                let m_idx = mask.trailing_zeros() as usize;
                mask &= mask - 1;
                let m = &MOTIFS[m_idx];
                if seed_start < m.seed_offset {
                    continue;
                }
                let pat_start = seed_start - m.seed_offset;
                let pat_end = pat_start + m.pattern.len();
                if pat_end > n {
                    continue;
                }
                let pat_masks = &self.masks[m_idx];
                let mut mm = 0u8;
                for k in 0..pat_masks.len() {
                    let b_mask = base_bit(seq[pat_start + k]);
                    if (b_mask & pat_masks[k]) == 0 {
                        mm += 1;
                        if mm > m.max_mm {
                            break;
                        }
                    }
                }
                if mm <= m.max_mm {
                    let mmatch = MotifMatch {
                        pos: pat_start,
                        end: pat_end,
                        order_idx: m.order_idx,
                        canonical_pos: m.canonical_pos,
                        mm,
                    };
                    match m.kind {
                        RrnaKind::Ssu16S => hits_16s.push(mmatch),
                        RrnaKind::Lsu23S => hits_23s.push(mmatch),
                        RrnaKind::Rrna5S => hits_5s.push(mmatch),
                    }
                }
            }
        }

        chain_long_rrna(
            contig_id,
            RrnaKind::Ssu16S,
            1520,
            1850,
            450,
            strand,
            contig_len,
            &hits_16s,
            out,
        );
        chain_long_rrna(
            contig_id,
            RrnaKind::Lsu23S,
            3050,
            3550,
            750,
            strand,
            contig_len,
            &hits_23s,
            out,
        );
        chain_5s_rrna(contig_id, seq, strand, contig_len, &hits_5s, out);
    }
}

impl Default for RrnaScanner {
    fn default() -> Self {
        Self::new()
    }
}

#[derive(Debug, Clone, Copy)]
struct MotifMatch {
    pos: usize,
    end: usize,
    order_idx: u8,
    canonical_pos: usize,
    mm: u8,
}

#[allow(clippy::too_many_arguments)]
fn chain_long_rrna(
    contig_id: &str,
    kind: RrnaKind,
    canonical_len: usize,
    max_span: usize,
    max_drift: usize,
    strand: char,
    contig_len: usize,
    matches: &[MotifMatch],
    out: &mut Vec<RrnaHit>,
) {
    if matches.len() < 2 {
        return;
    }

    let mut used = vec![false; matches.len()];
    for i in 0..matches.len() {
        if used[i] {
            continue;
        }
        let anchor = matches[i];
        let mut best_by_order: [Option<(usize, MotifMatch)>; 10] = [None; 10];
        best_by_order[anchor.order_idx as usize] = Some((i, anchor));

        for (j, &cand) in matches.iter().enumerate().skip(i + 1) {
            if cand.pos.saturating_sub(anchor.pos) > max_span {
                break;
            }
            if cand.order_idx <= anchor.order_idx {
                continue;
            }
            let obs_dist = cand.pos - anchor.pos;
            let exp_dist = cand.canonical_pos.saturating_sub(anchor.canonical_pos);
            let drift = obs_dist.abs_diff(exp_dist);
            if drift <= max_drift {
                let slot = &mut best_by_order[cand.order_idx as usize];
                let replace = match slot {
                    Some((_, prev)) => cand.mm < prev.mm,
                    None => true,
                };
                if replace {
                    *slot = Some((j, cand));
                }
            }
        }

        let mut chain: Vec<(usize, MotifMatch)> = best_by_order.into_iter().flatten().collect();
        if chain.len() < 2 {
            continue;
        }
        chain.sort_by_key(|(_, m)| m.pos);

        // Verify monotonicity in canonical order.
        let mut valid_chain = Vec::with_capacity(chain.len());
        let mut last_ord = 0u8;
        for (idx, m) in chain {
            if valid_chain.is_empty() || m.order_idx > last_ord {
                valid_chain.push((idx, m));
                last_ord = m.order_idx;
            }
        }
        if valid_chain.len() < 2 {
            continue;
        }

        for &(idx, _) in &valid_chain {
            used[idx] = true;
        }

        // Estimate full gene bounds from median anchor offset.
        let mut est_starts: Vec<isize> = valid_chain
            .iter()
            .map(|(_, m)| (m.pos as isize) - (m.canonical_pos as isize))
            .collect();
        est_starts.sort_unstable();
        let med_start = est_starts[est_starts.len() / 2];
        let s0 = (med_start.max(0) as usize).min(valid_chain[0].1.pos);
        let e0 = ((med_start + canonical_len as isize).max(0) as usize)
            .max(valid_chain.last().unwrap().1.end)
            .min(contig_len);

        let score: f32 = valid_chain
            .iter()
            .map(|(_, m)| 10.0 - 2.0 * (m.mm as f32))
            .sum();

        let (g_start, g_end) = if strand == '+' {
            (s0 + 1, e0)
        } else {
            (contig_len - e0 + 1, contig_len - s0)
        };

        out.push(RrnaHit {
            contig_id: contig_id.to_owned(),
            kind,
            start: g_start,
            end: g_end,
            strand,
            matched_motifs: valid_chain.len(),
            score,
        });
    }
}

fn chain_5s_rrna(
    contig_id: &str,
    seq: &[u8],
    strand: char,
    contig_len: usize,
    matches: &[MotifMatch],
    out: &mut Vec<RrnaHit>,
) {
    if matches.len() < 2 {
        return;
    }

    let mut used = vec![false; matches.len()];
    for i in 0..matches.len() {
        if used[i] {
            continue;
        }
        let anchor = matches[i];
        let mut seen = [false; 6];
        let mut chain = vec![(i, anchor)];
        seen[anchor.order_idx as usize] = true;

        for (j, &cand) in matches.iter().enumerate().skip(i + 1) {
            if cand.pos.saturating_sub(anchor.pos) > 115 {
                break;
            }
            if seen[cand.order_idx as usize] {
                continue;
            }
            if cand.order_idx <= anchor.order_idx {
                continue;
            }
            let obs_dist = cand.pos - anchor.pos;
            let exp_dist = cand.canonical_pos.saturating_sub(anchor.canonical_pos);
            if obs_dist.abs_diff(exp_dist) <= 28 {
                seen[cand.order_idx as usize] = true;
                chain.push((j, cand));
            }
        }

        // Require >= 3 distinct ordered conserved 5S motif slots including Box-C (slot 1).
        let n_distinct = chain.len();
        let has_box_c = chain.iter().any(|(_, m)| m.order_idx == 1);
        let total_mm: u8 = chain.iter().map(|(_, m)| m.mm).sum();
        if n_distinct < 3 || !has_box_c || total_mm > 1 {
            continue;
        }

        // Estimate 5' start from anchor canonical offset.
        let est_start = (anchor.pos as isize - anchor.canonical_pos as isize).max(0) as usize;
        let est_end = (est_start + 118).min(contig_len);
        let term_pairs = check_5s_terminal_stem(seq, est_start, est_end);

        for &(idx, _) in &chain {
            used[idx] = true;
        }

        let score: f32 = chain
            .iter()
            .map(|(_, m)| 8.0 - 2.0 * (m.mm as f32))
            .sum::<f32>()
            + (term_pairs as f32);

        let (g_start, g_end) = if strand == '+' {
            (est_start + 1, est_end)
        } else {
            (contig_len - est_end + 1, contig_len - est_start)
        };

        out.push(RrnaHit {
            contig_id: contig_id.to_owned(),
            kind: RrnaKind::Rrna5S,
            start: g_start,
            end: g_end,
            strand,
            matched_motifs: n_distinct,
            score,
        });
    }
}

/// Checks for a 5S Helix-I terminal inverted repeat (`5'..3'`) within ±8 nt of estimated ends.
fn check_5s_terminal_stem(seq: &[u8], est_start: usize, est_end: usize) -> u8 {
    let n = seq.len();
    let s_lo = est_start.saturating_sub(8);
    let s_hi = (est_start + 8).min(n.saturating_sub(100));
    let mut best = 0u8;
    for s in s_lo..=s_hi {
        for len in 106..=126usize {
            let e = s + len;
            if e > n || e.abs_diff(est_end) > 12 {
                continue;
            }
            let mut pairs = 0u8;
            for k in 0..7 {
                if is_rna_pair(seq[s + k], seq[e - 1 - k]) {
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

#[inline]
fn is_rna_pair(a: u8, b: u8) -> bool {
    matches!(
        (a, b),
        (b'A', b'T') | (b'T', b'A') | (b'C', b'G') | (b'G', b'C') | (b'G', b'T') | (b'T', b'G')
    )
}

#[inline]
fn base_to_2bit(b: u8) -> Option<usize> {
    match b {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

#[inline]
fn base_bit(b: u8) -> u8 {
    match b {
        b'A' => 1,
        b'C' => 2,
        b'G' => 4,
        b'T' => 8,
        _ => 0,
    }
}

fn iupac_mask(b: u8) -> u8 {
    match b {
        b'A' => 1,
        b'C' => 2,
        b'G' => 4,
        b'T' | b'U' => 8,
        b'R' => 1 | 4,
        b'Y' => 2 | 8,
        b'S' => 2 | 4,
        b'W' => 1 | 8,
        b'K' => 4 | 8,
        b'M' => 1 | 2,
        b'B' => 2 | 4 | 8,
        b'D' => 1 | 4 | 8,
        b'H' => 1 | 2 | 8,
        b'V' => 1 | 2 | 4,
        _ => 15,
    }
}

fn expand_seed_masks(
    masks: &[u8],
    depth: usize,
    code: usize,
    motif_idx: usize,
    table: &mut [u32; 4096],
) {
    if depth == 6 {
        table[code] |= 1u32 << motif_idx;
        return;
    }
    let m = masks[depth];
    for bit_idx in 0..4usize {
        if (m & (1u8 << bit_idx)) != 0 {
            expand_seed_masks(masks, depth + 1, (code << 2) | bit_idx, motif_idx, table);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_rrna_16s_23s_5s_operon_detection() {
        // Build a synthetic rRNA operon on the reverse strand to test both-strand detection.
        let mut operon = vec![b'A'; 5200];

        // Embed canonical 16S motifs starting at offset 100.
        let place = |buf: &mut [u8], pos: usize, pat: &[u8]| {
            buf[pos..pos + pat.len()].copy_from_slice(pat);
        };
        place(&mut operon, 100 + 340, b"CCTACGGGAGGCAGCAG");
        place(&mut operon, 100 + 515, b"GTGCCAGCAGCCGCGGTAA");
        place(&mut operon, 100 + 785, b"GGATTAGATACCC");
        place(&mut operon, 100 + 1390, b"TGTACACACCGCCCGTC");

        // Embed canonical 23S motifs starting at offset 1800.
        place(&mut operon, 1800 + 190, b"GAACTGAAACATCTAAGT");
        place(&mut operon, 1800 + 1070, b"TAACGGTCCTAAGGTAGCG");
        place(&mut operon, 1800 + 2060, b"GACGGAAAGACCC");
        place(&mut operon, 1800 + 2660, b"AGTACGAGAGGACC");

        // Embed canonical 5S rRNA starting at offset 4950.
        let r5s = b"TTCGGCGGCCATAGCGAGAGGGAAACGCCCGGTTACATTCCGAACCCGGAAGCTAAGACTCTCAGCGCCGATGGTACTGCAGGGGAGACCCTGTGGGAGAGTAGGACACCGCCGGAC";
        place(&mut operon, 4950, r5s);

        // Reverse-complement the entire operon to verify minus-strand scanning.
        let rc_operon: Vec<u8> = operon.iter().rev().map(|&b| complement_base(b)).collect();

        let scanner = RrnaScanner::new();
        let res = scanner.scan_bin(&[ContigRecord {
            id: "rrna_contig".to_string(),
            seq: rc_operon,
        }]);
        assert!(res.has_16s, "16S not detected");
        assert!(res.has_23s, "23S not detected");
        assert!(res.has_5s, "5S not detected");
        assert_eq!(res.count_16s, 1);
        assert_eq!(res.count_23s, 1);
        assert_eq!(res.count_5s, 1);
        assert!(res.hits.iter().all(|h| h.strand == '-'));
    }
}
