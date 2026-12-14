//! Assembly statistics, fast 6-frame greedy non-overlapping prokaryotic ORF calling,
//! and biophysical Bacteria/Archaea/Likely_Eukarya domain classification.

use crate::io::ContigRecord;
use crate::markers::MarkerScore;

const MIN_ORF_NT: usize = 300;
const MAX_OVERLAP_NT: usize = 60;
const BIT_STEP: usize = 4;

/// High-level taxonomic domain call for a MAG.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum DomainCall {
    Bacteria,
    Archaea,
    LikelyEukarya,
    Unknown,
    Custom(String),
}

impl DomainCall {
    pub fn as_str(&self) -> &str {
        match self {
            DomainCall::Bacteria => "Bacteria",
            DomainCall::Archaea => "Archaea",
            DomainCall::LikelyEukarya => "Likely_Eukarya",
            DomainCall::Unknown => "Unknown",
            DomainCall::Custom(s) => s.as_str(),
        }
    }

    pub fn is_prokaryote(&self) -> bool {
        !matches!(self, DomainCall::LikelyEukarya | DomainCall::Unknown)
    }
}

/// Combined assembly, composition, and 6-frame ORF statistics for one MAG.
#[derive(Debug, Clone, Default)]
pub struct AssemblyOrfStats {
    pub total_bp: u64,
    pub total_contigs: usize,
    pub contig_n50: u64,
    pub contig_l50: usize,
    pub max_contig_length: u64,
    pub gc_content: f64,
    pub gc_std: f64,
    pub n_fraction: f64,
    pub coding_density: f64,
    pub average_gene_length_aa: f64,
    pub mean_orf_bp: f64,
    pub total_coding_sequences: usize,
    pub sd_ratio: f64,
    pub operon_gap_frac: f64,
    pub same_strand_ratio: f64,
    pub n_adj_pairs: usize,
    /// Per-contig GC fraction aligned with input contig slice.
    pub contig_gcs: Vec<f32>,
}

/// Computes assembly-only length statistics when only contig lengths (metadata mode) are provided.
pub fn compute_length_only_stats(lengths: &[u64]) -> AssemblyOrfStats {
    let mut stats = AssemblyOrfStats::default();
    if lengths.is_empty() {
        return stats;
    }
    stats.total_contigs = lengths.len();
    stats.total_bp = lengths.iter().sum();
    let (n50, l50, max_c) = compute_n50_l50(lengths);
    stats.contig_n50 = n50;
    stats.contig_l50 = l50;
    stats.max_contig_length = max_c;
    stats
}

/// Computes assembly composition and fast 6-frame greedy non-overlapping ORF statistics for a bin.
pub fn analyze_bin_sequences(contigs: &[ContigRecord]) -> AssemblyOrfStats {
    let mut stats = AssemblyOrfStats::default();
    if contigs.is_empty() {
        return stats;
    }

    let mut lengths = Vec::with_capacity(contigs.len());
    let mut total_gc = 0u64;
    let mut total_acgt = 0u64;
    let mut total_n = 0u64;
    let mut contig_gcs = Vec::with_capacity(contigs.len());

    let mut total_coding_bp = 0u64;
    let mut total_orf_bp = 0u64;
    let mut total_cds = 0usize;
    let mut n_sd = 0usize;
    let mut n_adj = 0usize;
    let mut n_same_strand = 0usize;
    let mut n_operon_gap = 0usize;

    let mut rc_buf: Vec<u8> = Vec::new();
    let mut cands: Vec<CandidateOrf> = Vec::new();
    let mut chosen: Vec<CandidateOrf> = Vec::new();
    let mut bits: Vec<u64> = Vec::new();

    for contig in contigs {
        let seq = &contig.seq;
        let len = seq.len();
        lengths.push(len as u64);

        let mut c_gc = 0u64;
        let mut c_acgt = 0u64;
        for &b in seq {
            match b {
                b'G' | b'C' => {
                    c_gc += 1;
                    c_acgt += 1;
                }
                b'A' | b'T' => {
                    c_acgt += 1;
                }
                _ => {
                    total_n += 1;
                }
            }
        }
        total_gc += c_gc;
        total_acgt += c_acgt;
        let c_gc_frac = if c_acgt > 0 {
            (c_gc as f32) / (c_acgt as f32)
        } else {
            0.0
        };
        contig_gcs.push(c_gc_frac);

        if len < MIN_ORF_NT {
            continue;
        }

        // Build reverse complement into reusable buffer.
        rc_buf.clear();
        rc_buf.reserve(len);
        for &b in seq.iter().rev() {
            rc_buf.push(complement_base(b));
        }

        cands.clear();
        scan_strand_orfs(seq, len, 1, &mut cands);
        scan_strand_orfs(&rc_buf, len, -1, &mut cands);

        if cands.is_empty() {
            continue;
        }

        // Greedy longest-first selection allowing <= MAX_OVERLAP_NT overlap.
        cands.sort_unstable_by(|a, b| b.len.cmp(&a.len).then_with(|| a.gs.cmp(&b.gs)));

        let n_slots = (len + BIT_STEP - 1) / BIT_STEP;
        let n_words = (n_slots + 63) / 64;
        bits.clear();
        bits.resize(n_words, 0u64);
        let max_overlap_bits = (MAX_OVERLAP_NT / BIT_STEP) as u32;

        chosen.clear();
        for cand in &cands {
            let b_start = cand.gs / BIT_STEP;
            let b_end = (cand.ge + BIT_STEP - 1) / BIT_STEP;
            if count_set_bits(&bits, b_start, b_end) <= max_overlap_bits {
                set_bits(&mut bits, b_start, b_end);
                chosen.push(*cand);
            }
        }

        if chosen.is_empty() {
            continue;
        }

        chosen.sort_unstable_by_key(|c| c.gs);

        // Exact union of covered coding bases.
        let mut cur_s = chosen[0].gs;
        let mut cur_e = chosen[0].ge;
        for c in &chosen[1..] {
            if c.gs <= cur_e {
                if c.ge > cur_e {
                    cur_e = c.ge;
                }
            } else {
                total_coding_bp += (cur_e - cur_s) as u64;
                cur_s = c.gs;
                cur_e = c.ge;
            }
        }
        total_coding_bp += (cur_e - cur_s) as u64;

        // Per-ORF biophysical structure metrics (Shine-Dalgarno RBS, strand runs, operon gaps).
        for (i, c) in chosen.iter().enumerate() {
            total_cds += 1;
            total_orf_bp += c.len as u64;
            let s = if c.strand == 1 { seq.as_slice() } else { rc_buf.as_slice() };
            if has_shine_dalgarno(s, c.spos) {
                n_sd += 1;
            }
            if i > 0 {
                let prev = chosen[i - 1];
                n_adj += 1;
                if prev.strand == c.strand {
                    n_same_strand += 1;
                    let gap = (c.gs as isize) - (prev.ge as isize);
                    if (-60..=60).contains(&gap) {
                        n_operon_gap += 1;
                    }
                }
            }
        }
    }

    let total_bp: u64 = lengths.iter().sum();
    let (n50, l50, max_c) = compute_n50_l50(&lengths);
    let gc_mean = if total_acgt > 0 {
        (total_gc as f64) / (total_acgt as f64)
    } else {
        0.0
    };

    // Length-weighted contig GC standard deviation.
    let mut gc_var = 0.0f64;
    if total_bp > 0 {
        for (idx, &len) in lengths.iter().enumerate() {
            let diff = (contig_gcs[idx] as f64) - gc_mean;
            gc_var += (len as f64) * diff * diff;
        }
        gc_var /= total_bp as f64;
    }

    let mean_orf_bp = if total_cds > 0 {
        (total_orf_bp as f64) / (total_cds as f64)
    } else {
        0.0
    };

    stats.total_bp = total_bp;
    stats.total_contigs = contigs.len();
    stats.contig_n50 = n50;
    stats.contig_l50 = l50;
    stats.max_contig_length = max_c;
    stats.gc_content = gc_mean;
    stats.gc_std = gc_var.sqrt();
    stats.n_fraction = if total_bp > 0 {
        (total_n as f64) / (total_bp as f64)
    } else {
        0.0
    };
    stats.coding_density = if total_bp > 0 {
        (total_coding_bp as f64) / (total_bp as f64)
    } else {
        0.0
    };
    stats.mean_orf_bp = mean_orf_bp;
    stats.average_gene_length_aa = mean_orf_bp / 3.0;
    stats.total_coding_sequences = total_cds;
    stats.sd_ratio = if total_cds > 0 {
        (n_sd as f64) / (total_cds as f64)
    } else {
        0.0
    };
    stats.operon_gap_frac = if n_adj > 0 {
        (n_operon_gap as f64) / (n_adj as f64)
    } else {
        0.0
    };
    stats.same_strand_ratio = if n_adj > 0 {
        (n_same_strand as f64) / (n_adj as f64)
    } else {
        0.0
    };
    stats.n_adj_pairs = n_adj;
    stats.contig_gcs = contig_gcs;
    stats
}

/// Classifies a MAG into `Bacteria`, `Archaea`, `Likely_Eukarya`, or `Unknown`,
/// combining prokaryotic ORF structure signals with CheckM single-copy marker evidence.
pub fn classify_domain(
    stats: &AssemblyOrfStats,
    markers: &MarkerScore,
    has_sequence: bool,
    has_markers: bool,
) -> (DomainCall, Option<String>) {
    let max_prok_comp = markers
        .bacteria_completeness
        .max(markers.archaea_completeness)
        .max(markers.completeness);

    if has_sequence && stats.total_bp >= 5_000 {
        // Require non-trivial gene density so random/blank DNA maps to Unknown (LQ),
        // and never override bins with meaningful prokaryotic marker completeness (>= 15%).
        let has_genes = stats.coding_density >= 0.05 && stats.total_coding_sequences >= 5;
        let not_prok_markers = !has_markers || max_prok_comp < 15.0;

        let low_cd_euk = has_genes
            && stats.coding_density < 0.55
            && stats.operon_gap_frac < 0.20
            && stats.sd_ratio < 0.25;

        let compact_yeast_euk = has_genes
            && stats.coding_density < 0.78
            && stats.n_adj_pairs >= 50
            && stats.operon_gap_frac < 0.16
            && stats.same_strand_ratio < 0.60
            && stats.sd_ratio < 0.20;

        if not_prok_markers && (low_cd_euk || compact_yeast_euk) {
            let note = format!(
                "Likely_Eukarya(cd={:.3},operon={:.3},sd={:.3},same_strand={:.3})",
                stats.coding_density, stats.operon_gap_frac, stats.sd_ratio, stats.same_strand_ratio
            );
            return (DomainCall::LikelyEukarya, Some(note));
        }
    }

    if has_markers && markers.completeness > 0.0 {
        let dom = match markers.best_domain.as_str() {
            "Bacteria" => DomainCall::Bacteria,
            "Archaea" => DomainCall::Archaea,
            other => DomainCall::Custom(other.to_owned()),
        };
        return (dom, None);
    }

    (DomainCall::Unknown, None)
}

#[derive(Debug, Clone, Copy)]
struct CandidateOrf {
    len: usize,
    gs: usize,
    ge: usize,
    strand: i8,
    spos: usize,
}

fn scan_strand_orfs(seq: &[u8], n: usize, strand: i8, out: &mut Vec<CandidateOrf>) {
    for frame in 0..3 {
        let mut start_pos: Option<usize> = None;
        let mut pos = frame;
        while pos + 3 <= n {
            let c0 = seq[pos];
            let c1 = seq[pos + 1];
            let c2 = seq[pos + 2];
            if is_stop_codon(c0, c1, c2) {
                if let Some(sp) = start_pos.take() {
                    let end = pos + 3;
                    let olen = end - sp;
                    if olen >= MIN_ORF_NT {
                        let (gs, ge) = if strand == 1 {
                            (sp, end)
                        } else {
                            (n - end, n - sp)
                        };
                        out.push(CandidateOrf {
                            len: olen,
                            gs,
                            ge,
                            strand,
                            spos: sp,
                        });
                    }
                }
            } else if start_pos.is_none() && is_start_codon(c0, c1, c2) {
                start_pos = Some(pos);
            }
            pos += 3;
        }
        if let Some(sp) = start_pos {
            let olen = pos - sp;
            if olen >= MIN_ORF_NT {
                let (gs, ge) = if strand == 1 {
                    (sp, pos)
                } else {
                    (n - pos, n - sp)
                };
                out.push(CandidateOrf {
                    len: olen,
                    gs,
                    ge,
                    strand,
                    spos: sp,
                });
            }
        }
    }
}

#[inline]
fn is_start_codon(a: u8, b: u8, c: u8) -> bool {
    b == b'T' && c == b'G' && matches!(a, b'A' | b'G' | b'T')
}

#[inline]
fn is_stop_codon(a: u8, b: u8, c: u8) -> bool {
    a == b'T' && ((b == b'A' && (c == b'A' || c == b'G')) || (b == b'G' && c == b'A'))
}

#[inline]
pub fn complement_base(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'T' => b'A',
        b'C' => b'G',
        b'G' => b'C',
        b'a' => b't',
        b't' => b'a',
        b'c' => b'g',
        b'g' => b'c',
        _ => b'N',
    }
}

/// Checks for a Shine-Dalgarno RBS tetramer (`GAGG`, `GGAG`, `AGGA`) in `[-18..-3]` upstream of `spos`.
#[inline]
fn has_shine_dalgarno(seq: &[u8], spos: usize) -> bool {
    if spos < 7 {
        return false;
    }
    let start = spos.saturating_sub(18);
    let end = spos.saturating_sub(3);
    if end < start + 4 {
        return false;
    }
    let win = &seq[start..end];
    for w in win.windows(4) {
        if w == b"GAGG" || w == b"GGAG" || w == b"AGGA" {
            return true;
        }
    }
    false
}

fn count_set_bits(bits: &[u64], start: usize, end: usize) -> u32 {
    if start >= end {
        return 0;
    }
    let first_w = start / 64;
    let last_w = (end - 1) / 64;
    let first_b = start % 64;
    let last_b = (end - 1) % 64;
    if first_w == last_w {
        let mask = (!0u64 << first_b) & (!0u64 >> (63 - last_b));
        return (bits[first_w] & mask).count_ones();
    }
    let mut total = (bits[first_w] & (!0u64 << first_b)).count_ones();
    for &w in &bits[(first_w + 1)..last_w] {
        total += w.count_ones();
    }
    total += (bits[last_w] & (!0u64 >> (63 - last_b))).count_ones();
    total
}

fn set_bits(bits: &mut [u64], start: usize, end: usize) {
    if start >= end {
        return;
    }
    let first_w = start / 64;
    let last_w = (end - 1) / 64;
    let first_b = start % 64;
    let last_b = (end - 1) % 64;
    if first_w == last_w {
        let mask = (!0u64 << first_b) & (!0u64 >> (63 - last_b));
        bits[first_w] |= mask;
        return;
    }
    bits[first_w] |= !0u64 << first_b;
    for w in &mut bits[(first_w + 1)..last_w] {
        *w = !0u64;
    }
    bits[last_w] |= !0u64 >> (63 - last_b);
}

fn compute_n50_l50(lengths: &[u64]) -> (u64, usize, u64) {
    if lengths.is_empty() {
        return (0, 0, 0);
    }
    let mut sorted: Vec<u64> = lengths.to_vec();
    sorted.sort_unstable_by(|a, b| b.cmp(a));
    let total: u64 = sorted.iter().sum();
    let half = (total + 1) / 2;
    let mut acc = 0u64;
    for (i, &l) in sorted.iter().enumerate() {
        acc += l;
        if acc >= half {
            return (l, i + 1, sorted[0]);
        }
    }
    (sorted[sorted.len() - 1], sorted.len(), sorted[0])
}

#[cfg(test)]
mod tests {
    use super::*;

    fn make_prokaryotic_contig(n_genes: usize) -> Vec<u8> {
        // Dense operon of 900-nt coding genes separated by 12-bp RBS-containing spacers.
        let mut seq = Vec::new();
        for g in 0..n_genes {
            seq.extend_from_slice(b"AAGGAGGAATAT");
            seq.extend_from_slice(b"ATG");
            for k in 0..298 {
                let codon = match (g + k) % 4 {
                    0 => b"GCT",
                    1 => b"GAA",
                    2 => b"CTG",
                    _ => b"AAA",
                };
                seq.extend_from_slice(codon);
            }
            seq.extend_from_slice(b"TAA");
        }
        seq
    }

    fn make_eukaryotic_contig(n_genes: usize) -> Vec<u8> {
        // Sparse genes with long AT-rich stop-riddled intergenic/intronic spacers and no SD RBS.
        let mut seq = Vec::new();
        for g in 0..n_genes {
            // 1600 bp non-coding spacer (16-bp repeat cycles stop codons through all 6 frames).
            for _ in 0..100 {
                seq.extend_from_slice(b"TAATAGTGATTACTAA");
            }
            seq.extend_from_slice(b"ATG");
            for k in 0..165 {
                let codon = match (g + k) % 3 {
                    0 => b"GCT",
                    1 => b"AAA",
                    _ => b"GTT",
                };
                seq.extend_from_slice(codon);
            }
            seq.extend_from_slice(b"TAA");
        }
        seq
    }

    #[test]
    fn test_domain_discrimination_prok_vs_euk() {
        let prok_seq = make_prokaryotic_contig(25);
        let prok_stats = analyze_bin_sequences(&[ContigRecord {
            id: "prok_1".to_string(),
            seq: prok_seq,
        }]);
        assert!(prok_stats.coding_density > 0.90);
        assert!(prok_stats.operon_gap_frac > 0.80);
        assert!(prok_stats.sd_ratio > 0.90);

        let mut bac_score = MarkerScore::default();
        bac_score.best_domain = "Bacteria".to_string();
        bac_score.completeness = 92.0;
        bac_score.bacteria_completeness = 92.0;
        let (dom_p, _) = classify_domain(&prok_stats, &bac_score, true, true);
        assert_eq!(dom_p, DomainCall::Bacteria);

        let euk_seq = make_eukaryotic_contig(20);
        let euk_stats = analyze_bin_sequences(&[ContigRecord {
            id: "euk_1".to_string(),
            seq: euk_seq,
        }]);
        assert!(euk_stats.coding_density >= 0.05 && euk_stats.coding_density < 0.40);

        // True eukaryotic bin with low prokaryotic marker completeness (< 15%) -> Likely_Eukarya.
        let mut low_markers = MarkerScore::default();
        low_markers.best_domain = "Archaea".to_string();
        low_markers.completeness = 8.0;
        low_markers.archaea_completeness = 8.0;
        let (dom_e, note) = classify_domain(&euk_stats, &low_markers, true, true);
        assert_eq!(dom_e, DomainCall::LikelyEukarya);
        assert!(note.is_some());

        // Low-completeness prokaryotic bin (>= 15% markers) must NOT be overridden as Likely_Eukarya.
        let mut low_prok = MarkerScore::default();
        low_prok.best_domain = "Bacteria".to_string();
        low_prok.completeness = 22.0;
        low_prok.bacteria_completeness = 22.0;
        let (dom_lp, note_lp) = classify_domain(&euk_stats, &low_prok, true, true);
        assert_eq!(dom_lp, DomainCall::Bacteria);
        assert!(note_lp.is_none());

        // Frameshifted bacterial genome (cd ~ 0.50, completeness 60%) stays Bacteria.
        let mut frameshift_stats = euk_stats.clone();
        frameshift_stats.coding_density = 0.50;
        let mut fs_markers = MarkerScore::default();
        fs_markers.best_domain = "Bacteria".to_string();
        fs_markers.completeness = 60.0;
        fs_markers.bacteria_completeness = 60.0;
        let (dom_fs, _) = classify_domain(&frameshift_stats, &fs_markers, true, true);
        assert_eq!(dom_fs, DomainCall::Bacteria);

        // Shuffled / random DNA with near-zero coding density maps to Unknown, not Likely_Eukarya.
        let mut blank_stats = AssemblyOrfStats::default();
        blank_stats.total_bp = 500_000;
        blank_stats.coding_density = 0.02;
        blank_stats.total_coding_sequences = 2;
        let empty_markers = MarkerScore::default();
        let (dom_rand, note_rand) = classify_domain(&blank_stats, &empty_markers, true, false);
        assert_eq!(dom_rand, DomainCall::Unknown);
        assert!(note_rand.is_none());
    }
}
