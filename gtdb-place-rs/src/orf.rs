//! Fast 6-frame prokaryotic ORF caller (translation tables 11 and 4) and amino-acid alphabet encoders.

use crate::io::FastaRecord;

/// Standard 20-amino-acid alphabetical index (`A=0 .. Y=19`). Returns `None` for ambiguous/stop.
#[inline]
pub fn aa_to_idx(aa: u8) -> Option<u8> {
    match aa {
        b'A' => Some(0),
        b'C' => Some(1),
        b'D' => Some(2),
        b'E' => Some(3),
        b'F' => Some(4),
        b'G' => Some(5),
        b'H' => Some(6),
        b'I' => Some(7),
        b'K' => Some(8),
        b'L' => Some(9),
        b'M' => Some(10),
        b'N' => Some(11),
        b'P' => Some(12),
        b'Q' => Some(13),
        b'R' => Some(14),
        b'S' => Some(15),
        b'T' => Some(16),
        b'V' => Some(17),
        b'W' => Some(18),
        b'Y' => Some(19),
        _ => None,
    }
}

/// Murphy-10 physicochemical reduced amino-acid alphabet (`0..10`).
/// Groups conservative substitutions: `{L,V,I,M}`, `{C}`, `{A}`, `{G}`, `{S,T}`,
/// `{P}`, `{F,Y,W}`, `{E,D,N,Q}`, `{K,R}`, `{H}`.
#[inline]
pub fn aa_to_murphy10(aa: u8) -> Option<u8> {
    match aa {
        b'L' | b'V' | b'I' | b'M' => Some(0),
        b'C' => Some(1),
        b'A' => Some(2),
        b'G' => Some(3),
        b'S' | b'T' => Some(4),
        b'P' => Some(5),
        b'F' | b'Y' | b'W' => Some(6),
        b'E' | b'D' | b'N' | b'Q' => Some(7),
        b'K' | b'R' => Some(8),
        b'H' => Some(9),
        _ => None,
    }
}

/// Encodes a 6-mer of uppercase amino acids into a base-20 `u32` (`< 64_000_000`).
#[inline]
pub fn encode_aa6(seq: &[u8]) -> Option<u32> {
    if seq.len() < 6 {
        return None;
    }
    let mut code: u32 = 0;
    for &b in &seq[..6] {
        code = code * 20 + aa_to_idx(b)? as u32;
    }
    Some(code)
}

#[inline]
fn base_to_2bit(b: u8) -> Option<u8> {
    match b {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' => Some(3),
        _ => None,
    }
}

/// Standard genetic code (NCBI translation table 11) lookup indexed by `(b0<<4)|(b1<<2)|b2`
/// where A=0, C=1, G=2, T=3.
const CODON_TABLE_11: [u8; 64] = [
    // AAA, AAC, AAG, AAT, ACA, ACC, ACG, ACT, AGA, AGC, AGG, AGT, ATA, ATC, ATG, ATT
    b'K', b'N', b'K', b'N', b'T', b'T', b'T', b'T', b'R', b'S', b'R', b'S', b'I', b'I', b'M', b'I',
    // CAA, CAC, CAG, CAT, CCA, CCC, CCG, CCT, CGA, CGC, CGG, CGT, CTA, CTC, CTG, CTT
    b'Q', b'H', b'Q', b'H', b'P', b'P', b'P', b'P', b'R', b'R', b'R', b'R', b'L', b'L', b'L', b'L',
    // GAA, GAC, GAG, GAT, GCA, GCC, GCG, GCT, GGA, GGC, GGG, GGT, GTA, GTC, GTG, GTT
    b'E', b'D', b'E', b'D', b'A', b'A', b'A', b'A', b'G', b'G', b'G', b'G', b'V', b'V', b'V', b'V',
    // TAA, TAC, TAG, TAT, TCA, TCC, TCG, TCT, TGA, TGC, TGG, TGT, TTA, TTC, TTG, TTT
    b'*', b'Y', b'*', b'Y', b'S', b'S', b'S', b'S', b'*', b'C', b'W', b'C', b'L', b'F', b'L', b'F',
];

/// Mycoplasma/Spiroplasma/CPR genetic code (NCBI translation table 4): identical to table 11
/// except `UGA` (`TGA`) translates to tryptophan (`W`) instead of stop (`*`).
const CODON_TABLE_4: [u8; 64] = [
    // AAA, AAC, AAG, AAT, ACA, ACC, ACG, ACT, AGA, AGC, AGG, AGT, ATA, ATC, ATG, ATT
    b'K', b'N', b'K', b'N', b'T', b'T', b'T', b'T', b'R', b'S', b'R', b'S', b'I', b'I', b'M', b'I',
    // CAA, CAC, CAG, CAT, CCA, CCC, CCG, CCT, CGA, CGC, CGG, CGT, CTA, CTC, CTG, CTT
    b'Q', b'H', b'Q', b'H', b'P', b'P', b'P', b'P', b'R', b'R', b'R', b'R', b'L', b'L', b'L', b'L',
    // GAA, GAC, GAG, GAT, GCA, GCC, GCG, GCT, GGA, GGC, GGG, GGT, GTA, GTC, GTG, GTT
    b'E', b'D', b'E', b'D', b'A', b'A', b'A', b'A', b'G', b'G', b'G', b'G', b'V', b'V', b'V', b'V',
    // TAA, TAC, TAG, TAT, TCA, TCC, TCG, TCT, TGA, TGC, TGG, TGT, TTA, TTC, TTG, TTT
    b'*', b'Y', b'*', b'Y', b'S', b'S', b'S', b'S', b'W', b'C', b'W', b'C', b'L', b'F', b'L', b'F',
];

#[inline]
fn translate_codon(b0: u8, b1: u8, b2: u8, table: &[u8; 64]) -> u8 {
    match (base_to_2bit(b0), base_to_2bit(b1), base_to_2bit(b2)) {
        (Some(c0), Some(c1), Some(c2)) => {
            table[((c0 as usize) << 4) | ((c1 as usize) << 2) | (c2 as usize)]
        }
        _ => b'X',
    }
}

#[inline]
fn is_table11_start(b0: u8, b1: u8, b2: u8) -> bool {
    matches!(
        (
            b0.to_ascii_uppercase(),
            b1.to_ascii_uppercase(),
            b2.to_ascii_uppercase()
        ),
        (b'A', b'T', b'G') | (b'G', b'T', b'G') | (b'T', b'T', b'G')
    )
}

#[inline]
fn complement(b: u8) -> u8 {
    match b {
        b'A' | b'a' => b'T',
        b'C' | b'c' => b'G',
        b'G' | b'g' => b'C',
        b'T' | b't' => b'A',
        _ => b'N',
    }
}

struct CandidateOrf {
    /// Coordinates on the forward strand (`[start_bp, end_bp)`).
    start_bp: usize,
    end_bp: usize,
    aa: Vec<u8>,
}

/// Output of the built-in 6-frame prokaryotic ORF caller.
pub struct CalledProteome {
    pub proteins: Vec<Vec<u8>>,
    pub total_aa: u64,
    pub coding_density: f64,
    /// Selected NCBI genetic code (`11` or `4`).
    pub translation_table: u8,
}

/// Calls prokaryotic ORFs using both NCBI translation table 11 and table 4,
/// selecting table 4 when `cd4 - cd11 > 0.05 && cd4 > 0.7` (matching GTDB-Tk / CheckM2).
pub fn call_orfs(contigs: &[FastaRecord], min_aa: usize) -> CalledProteome {
    let p11 = call_orfs_with_table(contigs, min_aa, 11);
    let p4 = call_orfs_with_table(contigs, min_aa, 4);
    if (p4.coding_density - p11.coding_density > 0.05) && p4.coding_density > 0.7 {
        p4
    } else {
        p11
    }
}

/// Detects the preferred prokaryotic translation table (`4` or `11`) from up to 200 kb of contigs.
pub fn detect_translation_table(contigs: &[FastaRecord], min_aa: usize) -> u8 {
    const MAX_SAMPLE_BP: usize = 199_998;
    let mut sample: Vec<FastaRecord> = Vec::new();
    let mut acc_bp = 0usize;
    for c in contigs {
        if acc_bp >= MAX_SAMPLE_BP {
            break;
        }
        let rem = MAX_SAMPLE_BP - acc_bp;
        if c.seq.len() <= rem {
            acc_bp += c.seq.len();
            sample.push(FastaRecord {
                id: c.id.clone(),
                seq: c.seq.clone(),
            });
        } else {
            let take = (rem / 3) * 3;
            if take >= min_aa * 3 {
                sample.push(FastaRecord {
                    id: c.id.clone(),
                    seq: c.seq[..take].to_vec(),
                });
            }
            break;
        }
    }
    if sample.is_empty() {
        return 11;
    }
    call_orfs(&sample, min_aa).translation_table
}

/// Calls prokaryotic ORFs across all 6 reading frames for a specific translation table (`11` or `4`)
/// with overlap pruning to suppress antisense shadow ORFs. Keeps ORFs with length >= `min_aa`.
pub fn call_orfs_with_table(
    contigs: &[FastaRecord],
    min_aa: usize,
    translation_table: u8,
) -> CalledProteome {
    let (codon_table, eff_table) = if translation_table == 4 {
        (&CODON_TABLE_4, 4u8)
    } else {
        (&CODON_TABLE_11, 11u8)
    };
    let mut proteins: Vec<Vec<u8>> = Vec::new();
    let mut total_aa: u64 = 0;
    let mut total_bp: u64 = 0;
    let mut covered_bp: u64 = 0;

    let mut rc_buf: Vec<u8> = Vec::new();

    for contig in contigs {
        let seq = &contig.seq;
        let len = seq.len();
        total_bp += len as u64;
        if len < min_aa * 3 {
            continue;
        }

        let mut cands: Vec<CandidateOrf> = Vec::new();

        // Forward strand (frames 0, 1, 2)
        extract_strand_orfs(seq, len, false, min_aa, codon_table, &mut cands);

        // Reverse complement strand (frames 0, 1, 2)
        rc_buf.clear();
        rc_buf.reserve(len);
        for &b in seq.iter().rev() {
            rc_buf.push(complement(b));
        }
        extract_strand_orfs(&rc_buf, len, true, min_aa, codon_table, &mut cands);

        // Sort longest-first and suppress antisense/frame shadow ORFs that overlap >75%
        // with an already accepted longer ORF.
        cands.sort_unstable_by(|a, b| {
            b.aa.len()
                .cmp(&a.aa.len())
                .then_with(|| a.start_bp.cmp(&b.start_bp))
        });

        let mut kept_intervals: Vec<(usize, usize)> = Vec::new();
        for cand in cands {
            let span = cand.end_bp.saturating_sub(cand.start_bp);
            if span == 0 {
                continue;
            }
            let mut max_ov = 0usize;
            for &(ks, ke) in &kept_intervals {
                let ov_start = cand.start_bp.max(ks);
                let ov_end = cand.end_bp.min(ke);
                if ov_end > ov_start {
                    let ov = ov_end - ov_start;
                    if ov > max_ov {
                        max_ov = ov;
                    }
                }
            }
            if max_ov * 4 <= span * 3 {
                kept_intervals.push((cand.start_bp, cand.end_bp));
                total_aa += cand.aa.len() as u64;
                proteins.push(cand.aa);
            }
        }

        if !kept_intervals.is_empty() {
            kept_intervals.sort_unstable_by_key(|&(s, e)| (s, e));
            let mut cur_s = kept_intervals[0].0;
            let mut cur_e = kept_intervals[0].1;
            for &(s, e) in &kept_intervals[1..] {
                if s <= cur_e {
                    if e > cur_e {
                        cur_e = e;
                    }
                } else {
                    covered_bp += (cur_e - cur_s) as u64;
                    cur_s = s;
                    cur_e = e;
                }
            }
            covered_bp += (cur_e - cur_s) as u64;
        }
    }

    let coding_density = if total_bp > 0 {
        (covered_bp as f64 / total_bp as f64).min(1.0)
    } else {
        0.0
    };

    CalledProteome {
        proteins,
        total_aa,
        coding_density,
        translation_table: eff_table,
    }
}

fn extract_strand_orfs(
    strand: &[u8],
    contig_len: usize,
    is_rev: bool,
    min_aa: usize,
    codon_table: &[u8; 64],
    out: &mut Vec<CandidateOrf>,
) {
    let n = strand.len();
    for frame in 0..3 {
        let mut region_start: usize = frame;
        let mut first_start: Option<usize> = None;
        let mut aa_buf: Vec<u8> = Vec::with_capacity(512);
        let mut pos = frame;
        let mut at_contig_edge = true;

        while pos + 3 <= n {
            let b0 = strand[pos];
            let b1 = strand[pos + 1];
            let b2 = strand[pos + 2];
            let aa = translate_codon(b0, b1, b2, codon_table);
            if aa == b'*' {
                flush_orf(
                    region_start,
                    pos,
                    first_start,
                    at_contig_edge,
                    &aa_buf,
                    contig_len,
                    is_rev,
                    min_aa,
                    out,
                );
                aa_buf.clear();
                first_start = None;
                region_start = pos + 3;
                at_contig_edge = false;
            } else {
                if first_start.is_none() && is_table11_start(b0, b1, b2) {
                    first_start = Some(aa_buf.len());
                }
                aa_buf.push(aa);
            }
            pos += 3;
        }
        // Flush trailing partial ORF at contig end.
        flush_orf(
            region_start,
            pos,
            first_start,
            at_contig_edge,
            &aa_buf,
            contig_len,
            is_rev,
            min_aa,
            out,
        );
    }
}

#[allow(clippy::too_many_arguments)]
fn flush_orf(
    region_start: usize,
    region_end: usize,
    first_start: Option<usize>,
    at_contig_edge: bool,
    aa_buf: &[u8],
    contig_len: usize,
    is_rev: bool,
    min_aa: usize,
    out: &mut Vec<CandidateOrf>,
) {
    // Allow partial edge ORFs without an in-frame start codon, otherwise require a start codon.
    let offset = if let Some(s_idx) = first_start {
        if at_contig_edge && s_idx > 30 && aa_buf.len() >= min_aa {
            0
        } else {
            s_idx
        }
    } else if at_contig_edge {
        0
    } else {
        return;
    };

    if aa_buf.len() < offset + min_aa {
        return;
    }

    let mut orf_aa = aa_buf[offset..].to_vec();
    // Standardize prokaryotic start codon translation to M when initiated by GTG/TTG.
    if first_start == Some(offset) && !orf_aa.is_empty() {
        orf_aa[0] = b'M';
    }

    let s_bp = region_start + offset * 3;
    let e_bp = region_end;
    let (fwd_s, fwd_e) = if is_rev {
        (contig_len.saturating_sub(e_bp), contig_len.saturating_sub(s_bp))
    } else {
        (s_bp, e_bp)
    };

    out.push(CandidateOrf {
        start_bp: fwd_s,
        end_bp: fwd_e,
        aa: orf_aa,
    });
}
