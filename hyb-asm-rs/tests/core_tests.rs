use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};

use hyb_asm_rs::align::{
    cigar_ref_len, hash_qname, write_bam, AlignFormat, Alignment, CIGAR_D, CIGAR_I, CIGAR_M,
    FLAG_MATE_REVERSE, FLAG_MATE_UNMAPPED, FLAG_PAIRED, FLAG_PROPER_PAIR, FLAG_READ1, FLAG_READ2,
    FLAG_REVERSE, FLAG_SECONDARY, FLAG_UNMAPPED,
};
use hyb_asm_rs::fasta::{bit2_to_base, reverse_complement, write_fasta, Contig};
use hyb_asm_rs::gapclose::{close_gaps, GapCloseConfig};
use hyb_asm_rs::polish::{polish_contigs, write_changes, write_polish_stats_json, PolishConfig};

static TEST_COUNTER: AtomicUsize = AtomicUsize::new(0);

fn temp_dir(tag: &str) -> PathBuf {
    let id = TEST_COUNTER.fetch_add(1, Ordering::Relaxed);
    let p = std::env::temp_dir().join(format!(
        "hyb_asm_rs_test_{}_{}_{}",
        tag,
        std::process::id(),
        id
    ));
    let _ = std::fs::create_dir_all(&p);
    p
}

/// Deterministic xorshift64 PRNG for reproducible tests.
struct Rng(u64);

impl Rng {
    fn new(seed: u64) -> Self {
        Self(seed | 1)
    }
    fn next_u64(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.0 = x;
        x
    }
    fn next_usize(&mut self, bound: usize) -> usize {
        (self.next_u64() as usize) % bound
    }
    fn next_f64(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 / ((1u64 << 53) as f64)
    }
}

fn rand_dna(rng: &mut Rng, len: usize) -> Vec<u8> {
    (0..len).map(|_| bit2_to_base(rng.next_usize(4) as u8)).collect()
}

/// Generates a valid coding ORF (ATG + sense codons + TAA) with embedded homopolymers.
fn make_coding_orf(rng: &mut Rng, num_codons: usize) -> Vec<u8> {
    let mut seq = Vec::with_capacity((num_codons + 2) * 3);
    seq.extend_from_slice(b"ATG");
    // Sense codons including homopolymer-rich codons AAA (Lys), CCC (Pro), GGG (Gly), TTT (Phe).
    const CODONS: &[&[u8; 3]] = &[
        b"AAA", b"AAA", b"CCC", b"GGG", b"TTT", b"TTT", b"GCT", b"GCC", b"GAT", b"GAC", b"GAA",
        b"GAG", b"ATC", b"ATT", b"CTG", b"CTC", b"AAG", b"ATG", b"AAC", b"AAT", b"CCG", b"CAG",
        b"CGT", b"AGC", b"ACC", b"ACG", b"GTT", b"GTG", b"TAC", b"TAT",
    ];
    for _ in 0..num_codons {
        let c = CODONS[rng.next_usize(CODONS.len())];
        seq.extend_from_slice(c);
    }
    seq.extend_from_slice(b"TAA");
    seq
}

/// Checks whether a sequence contains an intact ORF matching `truth_orf` without premature stops.
fn count_intact_orfs(seq: &[u8], truth_orfs: &[Vec<u8>]) -> usize {
    let mut found = 0usize;
    for orf in truth_orfs {
        if seq.windows(orf.len()).any(|w| w == orf.as_slice()) {
            found += 1;
        }
    }
    found
}

/// Formats packed CIGAR ops back to SAM CIGAR string.
fn cigar_to_str(cigar: &[u32]) -> String {
    if cigar.is_empty() {
        return "*".to_string();
    }
    let mut s = String::new();
    for &c in cigar {
        let n = c >> 4;
        let op = match (c & 0xF) as u8 {
            0 => 'M',
            1 => 'I',
            2 => 'D',
            3 => 'N',
            4 => 'S',
            5 => 'H',
            6 => 'P',
            7 => '=',
            8 => 'X',
            _ => 'M',
        };
        s.push_str(&format!("{n}{op}"));
    }
    s
}

/// Writes `Alignment` records to a SAM file matching `write_bam`.
fn write_sam(path: &Path, contigs: &[Contig], records: &[Alignment]) {
    let file = File::create(path).unwrap();
    let mut w = BufWriter::new(file);
    writeln!(w, "@HD\tVN:1.6\tSO:coordinate").unwrap();
    for c in contigs {
        writeln!(w, "@SQ\tSN:{}\tLN:{}", c.name, c.seq.len()).unwrap();
    }
    for a in records {
        let rname = a
            .contig_idx
            .map(|i| contigs[i].name.as_str())
            .unwrap_or("*");
        let pos1 = if a.is_unmapped() && a.contig_idx.is_none() {
            0
        } else {
            a.pos + 1
        };
        let rnext = match (a.contig_idx, a.mate_contig_idx) {
            (Some(c), Some(mc)) if c == mc => "=",
            (_, Some(mc)) => contigs[mc].name.as_str(),
            _ => "*",
        };
        let pnext1 = if a.mate_contig_idx.is_none() {
            0
        } else {
            a.mate_pos + 1
        };
        let seq_s = if a.seq.is_empty() {
            "*".to_string()
        } else {
            String::from_utf8_lossy(&a.seq).into_owned()
        };
        let qual_s = if a.qual.is_empty() || a.qual.len() != a.seq.len() {
            "*".to_string()
        } else {
            a.qual.iter().map(|&q| (q + 33) as char).collect()
        };
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            a.qname,
            a.flag,
            rname,
            pos1,
            a.mapq,
            cigar_to_str(&a.cigar),
            rnext,
            pnext1,
            a.tlen,
            seq_s,
            qual_s
        )
        .unwrap();
    }
    w.flush().unwrap();
}

/// Mutates a truth sequence with ONT-like homopolymer indels and SNPs, returning
/// `(draft_seq, truth_to_draft_ops)` so reads from truth can be aligned with exact CIGARs.
#[derive(Clone, Copy)]
enum TruthOp {
    Match(usize), // truth base maps to draft_pos
    Sub(usize),   // truth base substituted at draft_pos
    DraftDel,     // truth base deleted in draft (read shows I relative to draft)
    DraftIns,     // extra base inserted in draft (read shows D relative to draft)
}

fn mutate_ont_draft(
    truth: &[u8],
    hp_indel_rate: f64,
    snp_rate: f64,
    rng: &mut Rng,
) -> (Vec<u8>, Vec<TruthOp>, usize) {
    let mut draft: Vec<u8> = Vec::with_capacity(truth.len());
    let mut ops: Vec<TruthOp> = Vec::with_capacity(truth.len() + truth.len() / 16);
    let mut errors = 0usize;

    let mut i = 0usize;
    while i < truth.len() {
        let b = truth[i];
        // Measure homopolymer run in truth.
        let mut run_end = i + 1;
        while run_end < truth.len() && truth[run_end] == b {
            run_end += 1;
        }
        let run_len = run_end - i;

        // Avoid mutating the first/last 60 bp so read ends stay clean.
        if i >= 60 && run_end + 60 <= truth.len() {
            // Higher indel probability on homopolymers (run_len >= 2).
            let p_indel = if run_len >= 3 {
                (hp_indel_rate * 4.5).min(0.30)
            } else if run_len == 2 {
                (hp_indel_rate * 2.0).min(0.15)
            } else {
                hp_indel_rate * 0.25
            };
            if rng.next_f64() < p_indel {
                if rng.next_f64() < 0.5 && run_len >= 2 {
                    // Draft deletes 1 base from this homopolymer (read has 1I vs draft).
                    ops.push(TruthOp::DraftDel);
                    for _ in 1..run_len {
                        let dpos = draft.len();
                        draft.push(b);
                        ops.push(TruthOp::Match(dpos));
                    }
                    errors += 1;
                    i = run_end;
                    continue;
                } else {
                    // Draft inserts 1 extra homopolymer base (read has 1D vs draft).
                    for _ in 0..run_len {
                        let dpos = draft.len();
                        draft.push(b);
                        ops.push(TruthOp::Match(dpos));
                    }
                    draft.push(b);
                    ops.push(TruthOp::DraftIns);
                    errors += 1;
                    i = run_end;
                    continue;
                }
            }
        }

        for k in i..run_end {
            let tb = truth[k];
            if k >= 60 && k + 60 <= truth.len() && rng.next_f64() < snp_rate {
                let mut alt = bit2_to_base(rng.next_usize(4) as u8);
                while alt == tb {
                    alt = bit2_to_base(rng.next_usize(4) as u8);
                }
                let dpos = draft.len();
                draft.push(alt);
                ops.push(TruthOp::Sub(dpos));
                errors += 1;
            } else {
                let dpos = draft.len();
                draft.push(tb);
                ops.push(TruthOp::Match(dpos));
            }
        }
        i = run_end;
    }

    (draft, ops, errors)
}

/// Builds a CIGAR and draft start position for a read slicing truth `[t_start .. t_end)`.
fn truth_slice_to_draft_aln(
    truth: &[u8],
    ops: &[TruthOp],
    t_start: usize,
    t_end: usize,
    seq_err_rate: f64,
    rng: &mut Rng,
) -> Option<(u32, Vec<u32>, Vec<u8>)> {
    // Map each truth index to its position in `ops`.
    let mut t_idx = 0usize;
    let mut op_start = None;
    let mut op_end = None;
    for (oi, &op) in ops.iter().enumerate() {
        let consumes_truth = !matches!(op, TruthOp::DraftIns);
        if consumes_truth {
            if t_idx == t_start {
                op_start = Some(oi);
            }
            t_idx += 1;
            if t_idx == t_end {
                op_end = Some(oi + 1);
                break;
            }
        }
    }
    let (mut oi_s, mut oi_e) = (op_start?, op_end?);
    // Trim leading/trailing indels so read starts/ends on an aligned base.
    while oi_s < oi_e && matches!(ops[oi_s], TruthOp::DraftDel | TruthOp::DraftIns) {
        oi_s += 1;
    }
    while oi_e > oi_s && matches!(ops[oi_e - 1], TruthOp::DraftDel | TruthOp::DraftIns) {
        oi_e -= 1;
    }
    if oi_e <= oi_s {
        return None;
    }

    let mut start_dpos: Option<usize> = None;
    let mut cigar: Vec<u32> = Vec::new();
    let mut read_seq: Vec<u8> = Vec::with_capacity(t_end - t_start);

    // Recompute truth index at `oi_s`.
    let mut cur_t = 0usize;
    for &op in &ops[..oi_s] {
        if !matches!(op, TruthOp::DraftIns) {
            cur_t += 1;
        }
    }

    let push_op = |cigar: &mut Vec<u32>, code: u8| {
        if let Some(last) = cigar.last_mut() {
            if (*last & 0xF) as u8 == code {
                *last = ((*last >> 4) + 1) << 4 | (code as u32);
                return;
            }
        }
        cigar.push((1u32 << 4) | (code as u32));
    };

    for &op in &ops[oi_s..oi_e] {
        match op {
            TruthOp::Match(dp) | TruthOp::Sub(dp) => {
                if start_dpos.is_none() {
                    start_dpos = Some(dp);
                }
                let mut b = truth[cur_t];
                if seq_err_rate > 0.0 && rng.next_f64() < seq_err_rate {
                    b = bit2_to_base(((rng.next_usize(3) + 1) as u8) % 4);
                }
                read_seq.push(b);
                push_op(&mut cigar, CIGAR_M);
                cur_t += 1;
            }
            TruthOp::DraftDel => {
                // Truth has an extra base -> insertion in read relative to draft.
                read_seq.push(truth[cur_t]);
                push_op(&mut cigar, CIGAR_I);
                cur_t += 1;
            }
            TruthOp::DraftIns => {
                // Draft has an extra base -> deletion in read relative to draft.
                push_op(&mut cigar, CIGAR_D);
            }
        }
    }

    Some((start_dpos? as u32, cigar, read_seq))
}

#[test]
fn test_ont_homopolymer_frameshift_polishing_q16_to_q45_and_orf_restoration() {
    let dir = temp_dir("ont_hp_orf");
    let mut rng = Rng::new(42);

    // Build a 12 kb bacterial contig with 10 non-overlapping 906 bp intact ORFs.
    let mut truth = Vec::new();
    let mut truth_orfs = Vec::new();
    truth.extend_from_slice(&rand_dna(&mut rng, 300));
    for _ in 0..10 {
        let orf = make_coding_orf(&mut rng, 300);
        truth_orfs.push(orf.clone());
        truth.extend_from_slice(&orf);
        truth.extend_from_slice(&rand_dna(&mut rng, 200));
    }
    truth.extend_from_slice(&rand_dna(&mut rng, 300));
    assert_eq!(count_intact_orfs(&truth, &truth_orfs), 10);

    // Inject realistic ONT-like errors: ~2% homopolymer indels + ~0.5% SNPs (~Q16).
    let (draft_seq, ops, injected_errors) = mutate_ont_draft(&truth, 0.02, 0.005, &mut rng);
    let err_rate = injected_errors as f64 / truth.len() as f64;
    let pre_qv = -10.0 * err_rate.log10();
    assert!(
        err_rate >= 0.015 && pre_qv < 19.0,
        "expected ~Q16 draft, got err_rate={err_rate:.4}, QV={pre_qv:.2}"
    );
    let pre_orfs = count_intact_orfs(&draft_seq, &truth_orfs);
    assert!(
        pre_orfs <= 2,
        "expected ONT frameshifts to break most ORFs, got {pre_orfs}/10"
    );

    let contigs = vec![Contig {
        name: "ctg_ont".to_string(),
        desc: String::new(),
        seq: draft_seq.clone(),
    }];

    // Simulate 30x 2x150 bp paired-end Illumina reads (insert 350 +/- 35 bp, 0.1% read error).
    let read_len = 150usize;
    let num_pairs = (truth.len() * 30) / (2 * read_len);
    let mut alns: Vec<Alignment> = Vec::with_capacity(num_pairs * 2);

    for pid in 0..num_pairs {
        let insert = 315 + rng.next_usize(71); // 315..385
        if insert >= truth.len() {
            continue;
        }
        let frag_start = rng.next_usize(truth.len() - insert);
        let r1_s = frag_start;
        let r1_e = r1_s + read_len;
        let r2_e = frag_start + insert;
        let r2_s = r2_e - read_len;

        let Some((p1, c1, s1)) = truth_slice_to_draft_aln(&truth, &ops, r1_s, r1_e, 0.001, &mut rng)
        else {
            continue;
        };
        let Some((p2, c2, s2)) = truth_slice_to_draft_aln(&truth, &ops, r2_s, r2_e, 0.001, &mut rng)
        else {
            continue;
        };
        let end1 = p1 + cigar_ref_len(&c1);
        let end2 = p2 + cigar_ref_len(&c2);
        let tlen = (end2 as i32) - (p1 as i32);
        let qname = format!("read_{pid}");
        let qh = hash_qname(qname.as_bytes());
        let q1 = vec![37u8; s1.len()];
        let q2 = vec![37u8; s2.len()];

        alns.push(Alignment {
            qname: qname.clone(),
            qname_hash: qh,
            flag: FLAG_PAIRED | FLAG_PROPER_PAIR | FLAG_MATE_REVERSE | FLAG_READ1,
            contig_idx: Some(0),
            pos: p1,
            ref_end: end1,
            mapq: 60,
            cigar: c1,
            mate_contig_idx: Some(0),
            mate_pos: p2,
            tlen,
            seq: s1,
            qual: q1,
        });
        alns.push(Alignment {
            qname,
            qname_hash: qh,
            flag: FLAG_PAIRED | FLAG_PROPER_PAIR | FLAG_REVERSE | FLAG_READ2,
            contig_idx: Some(0),
            pos: p2,
            ref_end: end2,
            mapq: 60,
            cigar: c2,
            mate_contig_idx: Some(0),
            mate_pos: p1,
            tlen: -tlen,
            seq: s2,
            qual: q2,
        });
    }
    alns.sort_by_key(|a| a.pos);

    let bam_path = dir.join("reads.sorted.bam");
    write_bam(&bam_path, &contigs, &alns).unwrap();

    let cfg = PolishConfig {
        min_depth: 5.0,
        min_frac: 0.5,
        max_indel: 50,
        insert_filter: true,
        threads: 2,
        quiet: true,
        ..Default::default()
    };
    let (polished, edits, stats) =
        polish_contigs(&contigs, &bam_path, Some(AlignFormat::Bam), &cfg).unwrap();

    assert!(stats.streamed_sorted);
    assert_eq!(
        polished[0].seq, truth,
        "polished sequence should match truth 100% (>= Q45, 0 residual errors)"
    );
    let post_orfs = count_intact_orfs(&polished[0].seq, &truth_orfs);
    assert_eq!(post_orfs, 10, "expected 100% ORF restoration (10/10)");
    assert!(stats.homopolymer_indels_fixed > 50);
    assert!(stats.snps_fixed > 20);

    // Verify VCF and TSV audit trail outputs.
    let vcf_path = dir.join("changes.vcf");
    let tsv_path = dir.join("changes.tsv");
    let stats_path = dir.join("stats.json");
    write_changes(&vcf_path, &contigs, &edits).unwrap();
    write_changes(&tsv_path, &contigs, &edits).unwrap();
    write_polish_stats_json(&stats_path, &stats).unwrap();

    let vcf_txt = std::fs::read_to_string(&vcf_path).unwrap();
    assert!(vcf_txt.starts_with("##fileformat=VCFv4.2\n"));
    let vcf_records = vcf_txt.lines().filter(|l| !l.starts_with('#')).count();
    assert_eq!(vcf_records, edits.len());

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn test_polypolish_insert_filter_prevents_repeat_copy_corruption() {
    let dir = temp_dir("repeat_filter");
    let mut rng = Rng::new(777);

    // Construct 20 kb genome with two 360 bp repeat copies at 4,000 and 14,000 differing by 2 SNPs.
    let mut truth = rand_dna(&mut rng, 20_000);
    let rep_a = rand_dna(&mut rng, 360);
    let mut rep_b = rep_a.clone();
    // 2 true diverging SNPs inside the repeat (offsets 70 and 290).
    let flip = |b: u8| match b {
        b'A' => b'G',
        b'G' => b'A',
        b'C' => b'T',
        _ => b'C',
    };
    rep_b[70] = flip(rep_a[70]);
    rep_b[290] = flip(rep_a[290]);

    let pos_a = 4_000usize;
    let pos_b = 14_000usize;
    truth[pos_a..pos_a + 360].copy_from_slice(&rep_a);
    truth[pos_b..pos_b + 360].copy_from_slice(&rep_b);

    let contigs = vec![Contig {
        name: "ctg_rep".to_string(),
        desc: String::new(),
        seq: truth.clone(),
    }];

    // Simulate multi-mapped (`ambig=all`) paired-end reads (`insert = 340..360`).
    // Copy B has 3x higher read depth than Copy A (simulating copy-number / GC bias)
    // so discordant flank-anchored reads from Copy B would overwrite Copy A's 2 SNPs
    // if the Polypolish insert-size filter did not remove discordant placements.
    let read_len = 150usize;
    let mut alns: Vec<Alignment> = Vec::new();
    let mut pid = 0usize;

    let mut add_pair = |frag_start: usize, insert: usize, is_copy_b_extra: bool| {
        let r1_s = frag_start;
        let r1_e = r1_s + read_len;
        let r2_e = frag_start + insert;
        let r2_s = r2_e - read_len;
        let qname = format!("rep_read_{pid}");
        pid += 1;
        let qh = hash_qname(qname.as_bytes());
        let s1 = truth[r1_s..r1_e].to_vec();
        let s2 = truth[r2_s..r2_e].to_vec();
        let cigar = vec![(read_len as u32) << 4 | (CIGAR_M as u32)];
        let qual = vec![38u8; read_len];

        // True placement (primary).
        let tlen = insert as i32;
        alns.push(Alignment {
            qname: qname.clone(),
            qname_hash: qh,
            flag: FLAG_PAIRED | FLAG_PROPER_PAIR | FLAG_MATE_REVERSE | FLAG_READ1,
            contig_idx: Some(0),
            pos: r1_s as u32,
            ref_end: r1_e as u32,
            mapq: 0,
            cigar: cigar.clone(),
            mate_contig_idx: Some(0),
            mate_pos: r2_s as u32,
            tlen,
            seq: s1.clone(),
            qual: qual.clone(),
        });
        alns.push(Alignment {
            qname: qname.clone(),
            qname_hash: qh,
            flag: FLAG_PAIRED | FLAG_PROPER_PAIR | FLAG_REVERSE | FLAG_READ2,
            contig_idx: Some(0),
            pos: r2_s as u32,
            ref_end: r2_e as u32,
            mapq: 0,
            cigar: cigar.clone(),
            mate_contig_idx: Some(0),
            mate_pos: r1_s as u32,
            tlen: -tlen,
            seq: s2.clone(),
            qual: qual.clone(),
        });

        // If a read lies completely inside one repeat copy, emit secondary multi-map on the other copy.
        let in_a = |s: usize, e: usize| s >= pos_a && e <= pos_a + 360;
        let in_b = |s: usize, e: usize| s >= pos_b && e <= pos_b + 360;
        if in_a(r1_s, r1_e) || in_b(r1_s, r1_e) {
            let alt_p1 = if in_a(r1_s, r1_e) {
                r1_s - pos_a + pos_b
            } else {
                r1_s - pos_b + pos_a
            };
            // Alternate between explicit SEQ and empty (`*`) SEQ on secondary alignments.
            let sec_seq = if pid % 2 == 0 { s1.clone() } else { Vec::new() };
            let sec_qual = if pid % 2 == 0 { qual.clone() } else { Vec::new() };
            alns.push(Alignment {
                qname: qname.clone(),
                qname_hash: qh,
                flag: FLAG_PAIRED | FLAG_MATE_REVERSE | FLAG_READ1 | FLAG_SECONDARY,
                contig_idx: Some(0),
                pos: alt_p1 as u32,
                ref_end: (alt_p1 + read_len) as u32,
                mapq: 0,
                cigar: cigar.clone(),
                mate_contig_idx: Some(0),
                mate_pos: r2_s as u32,
                tlen: 0,
                seq: sec_seq,
                qual: sec_qual,
            });
        }
        if in_a(r2_s, r2_e) || in_b(r2_s, r2_e) {
            let alt_p2 = if in_a(r2_s, r2_e) {
                r2_s - pos_a + pos_b
            } else {
                r2_s - pos_b + pos_a
            };
            let sec_seq = if is_copy_b_extra { s2.clone() } else { Vec::new() };
            let sec_qual = if is_copy_b_extra { qual.clone() } else { Vec::new() };
            alns.push(Alignment {
                qname: qname.clone(),
                qname_hash: qh,
                flag: FLAG_PAIRED | FLAG_REVERSE | FLAG_READ2 | FLAG_SECONDARY,
                contig_idx: Some(0),
                pos: alt_p2 as u32,
                ref_end: (alt_p2 + read_len) as u32,
                mapq: 0,
                cigar: cigar.clone(),
                mate_contig_idx: Some(0),
                mate_pos: r1_s as u32,
                tlen: 0,
                seq: sec_seq,
                qual: sec_qual,
            });
        }
    };

    // Baseline 25x coverage across the whole 20 kb genome.
    let base_pairs = (20_000 * 25) / (2 * read_len);
    for _ in 0..base_pairs {
        let ins = 340 + rng.next_usize(21);
        let start = rng.next_usize(20_000 - ins);
        add_pair(start, ins, false);
    }
    // Extra 75x flank-spanning pairs around Copy B (mate 1 in unique flank, mate 2 inside Copy B)
    // whose secondary alignment lands discordantly (~10 kb away) on Copy A!
    for _ in 0..300 {
        let ins = 340 + rng.next_usize(21);
        // R1 in Copy B's unique left flank -> R2 lands on Copy B offset 0..170 (covering SNP at 70).
        let r1_s = pos_b - 200 + rng.next_usize(60);
        add_pair(r1_s, ins, true);
        // R1 inside Copy B offset 180..360 (covering SNP at 290) -> R2 in Copy B's unique right flank.
        let r1_s2 = pos_b + 180 + rng.next_usize(40);
        add_pair(r1_s2, ins, true);
    }

    alns.sort_by_key(|a| a.pos);
    let bam_path = dir.join("repeat.sorted.bam");
    write_bam(&bam_path, &contigs, &alns).unwrap();

    // 1) WITHOUT insert-size filter: discordant Copy B flank-spanning reads corrupt Copy A's 2 SNPs!
    let cfg_no_filter = PolishConfig {
        insert_filter: false,
        threads: 2,
        quiet: true,
        ..Default::default()
    };
    let (pol_nofilt, edits_nofilt, _) =
        polish_contigs(&contigs, &bam_path, Some(AlignFormat::Bam), &cfg_no_filter).unwrap();
    assert_ne!(
        pol_nofilt[0].seq[pos_a..pos_a + 360],
        rep_a,
        "without insert filter, discordant repeat alignments should corrupt Copy A"
    );
    assert!(edits_nofilt.len() >= 2);

    // 2) WITH Polypolish insert-size filter: discordant 10 kb alignments are purged, 0 false edits!
    let cfg_filter = PolishConfig {
        insert_filter: true,
        threads: 2,
        quiet: true,
        ..Default::default()
    };
    let (pol_filt, edits_filt, stats_filt) =
        polish_contigs(&contigs, &bam_path, Some(AlignFormat::Bam), &cfg_filter).unwrap();
    assert_eq!(
        pol_filt[0].seq, truth,
        "Polypolish insert-size filter must prevent repeat-copy corruption (0 false SNPs)"
    );
    assert_eq!(edits_filt.len(), 0);
    assert!(stats_filt.filter.alignments_discarded > 400);
    assert!(stats_filt.filter.pairs_filtered_to_concordant > 400);
    assert!(stats_filt.filter.insert_median >= 340 && stats_filt.filter.insert_median <= 360);

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn test_polypolish_repairs_error_inside_identical_repeat_via_all_alignments() {
    let dir = temp_dir("repeat_repair");
    let mut rng = Rng::new(1234);

    let mut truth = rand_dna(&mut rng, 10_000);
    let rep = rand_dna(&mut rng, 300);
    truth[2_000..2_300].copy_from_slice(&rep);
    truth[7_000..7_300].copy_from_slice(&rep);

    // Introduce 1 SNP error in Copy A at pos 2,150.
    let mut draft = truth.clone();
    draft[2_150] = if truth[2_150] == b'A' { b'C' } else { b'A' };

    let contigs = vec![Contig {
        name: "ctg_idrep".to_string(),
        desc: String::new(),
        seq: draft,
    }];

    // Simulate reads from BOTH copies, emitting multi-mapped alignments on BOTH copies.
    let read_len = 150usize;
    let mut alns = Vec::new();
    let mut pid = 0usize;
    for _ in 0..800 {
        let ins = 330 + rng.next_usize(41);
        let start = rng.next_usize(10_000 - ins);
        let r1_s = start;
        let r2_s = start + ins - read_len;
        let qname = format!("r_{pid}");
        pid += 1;
        let qh = hash_qname(qname.as_bytes());
        let s1 = truth[r1_s..r1_s + read_len].to_vec();
        let s2 = truth[r2_s..r2_s + read_len].to_vec();
        let cigar = vec![(read_len as u32) << 4 | (CIGAR_M as u32)];
        let qual = vec![38u8; read_len];

        // Primary on origin copy.
        alns.push(Alignment {
            qname: qname.clone(),
            qname_hash: qh,
            flag: FLAG_PAIRED | FLAG_PROPER_PAIR | FLAG_MATE_REVERSE | FLAG_READ1,
            contig_idx: Some(0),
            pos: r1_s as u32,
            ref_end: (r1_s + read_len) as u32,
            mapq: 0,
            cigar: cigar.clone(),
            mate_contig_idx: Some(0),
            mate_pos: r2_s as u32,
            tlen: ins as i32,
            seq: s1.clone(),
            qual: qual.clone(),
        });
        alns.push(Alignment {
            qname: qname.clone(),
            qname_hash: qh,
            flag: FLAG_PAIRED | FLAG_PROPER_PAIR | FLAG_REVERSE | FLAG_READ2,
            contig_idx: Some(0),
            pos: r2_s as u32,
            ref_end: (r2_s + read_len) as u32,
            mapq: 0,
            cigar: cigar.clone(),
            mate_contig_idx: Some(0),
            mate_pos: r1_s as u32,
            tlen: -(ins as i32),
            seq: s2.clone(),
            qual: qual.clone(),
        });
        // If whole fragment is inside Copy B, also add concordant secondary pair on Copy A!
        if r1_s >= 7_000 && r2_s + read_len <= 7_300 {
            let a1 = r1_s - 5_000;
            let a2 = r2_s - 5_000;
            alns.push(Alignment {
                qname: qname.clone(),
                qname_hash: qh,
                flag: FLAG_PAIRED | FLAG_MATE_REVERSE | FLAG_READ1 | FLAG_SECONDARY,
                contig_idx: Some(0),
                pos: a1 as u32,
                ref_end: (a1 + read_len) as u32,
                mapq: 0,
                cigar: cigar.clone(),
                mate_contig_idx: Some(0),
                mate_pos: a2 as u32,
                tlen: ins as i32,
                seq: s1,
                qual: qual.clone(),
            });
            alns.push(Alignment {
                qname,
                qname_hash: qh,
                flag: FLAG_PAIRED | FLAG_REVERSE | FLAG_READ2 | FLAG_SECONDARY,
                contig_idx: Some(0),
                pos: a2 as u32,
                ref_end: (a2 + read_len) as u32,
                mapq: 0,
                cigar,
                mate_contig_idx: Some(0),
                mate_pos: a1 as u32,
                tlen: -(ins as i32),
                seq: s2,
                qual,
            });
        }
    }
    alns.sort_by_key(|a| a.pos);
    let bam_path = dir.join("idrep.sorted.bam");
    write_bam(&bam_path, &contigs, &alns).unwrap();

    let cfg = PolishConfig {
        insert_filter: true,
        threads: 2,
        quiet: true,
        ..Default::default()
    };
    let (polished, edits, _) =
        polish_contigs(&contigs, &bam_path, Some(AlignFormat::Bam), &cfg).unwrap();
    assert_eq!(polished[0].seq, truth);
    assert_eq!(edits.len(), 1);
    assert_eq!(edits[0].pos0, 2_150);

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn test_ngap_local_debruijn_closure_exact_150bp() {
    let dir = temp_dir("ngap_150");
    let mut rng = Rng::new(2026);

    // 6 kb true sequence; replace [3000..3150) (150 bp) with 100 Ns in the draft.
    let truth = rand_dna(&mut rng, 6_000);
    let mut draft = Vec::with_capacity(5_950);
    draft.extend_from_slice(&truth[..3_000]);
    draft.extend_from_slice(&vec![b'N'; 100]);
    draft.extend_from_slice(&truth[3_150..]);

    let contigs = vec![Contig {
        name: "ctg_gap".to_string(),
        desc: String::new(),
        seq: draft,
    }];

    // Simulate 35x 2x150 bp paired-end reads (`insert = 350 +/- 30 bp`) from truth.
    // Reads completely inside flanks map to draft; reads overlapping the missing 150 bp gap
    // are emitted as unmapped mates (raw FASTQ orientation) paired with their mapped flank mates!
    let read_len = 150usize;
    let num_pairs = (6_000 * 35) / (2 * read_len);
    let mut alns = Vec::new();
    let cigar_full = vec![(read_len as u32) << 4 | (CIGAR_M as u32)];

    let map_to_draft = |s: usize, e: usize| -> Option<u32> {
        if e <= 3_000 {
            Some(s as u32)
        } else if s >= 3_150 {
            Some((s - 50) as u32) // 150 true bp replaced by 100 Ns -> offset -50
        } else {
            None // overlaps gap -> unmapped mate
        }
    };

    for pid in 0..num_pairs {
        let ins = 320 + rng.next_usize(61);
        let frag_start = rng.next_usize(6_000 - ins);
        let r1_s = frag_start;
        let r1_e = r1_s + read_len;
        let r2_e = frag_start + ins;
        let r2_s = r2_e - read_len;

        let p1 = map_to_draft(r1_s, r1_e);
        let p2 = map_to_draft(r2_s, r2_e);
        if p1.is_none() && p2.is_none() {
            continue;
        }
        let qname = format!("gap_r_{pid}");
        let qh = hash_qname(qname.as_bytes());
        // R1 is forward strand of fragment; R2 in raw FASTQ is reverse complement of truth[r2_s..r2_e].
        let r1_fwd = truth[r1_s..r1_e].to_vec();
        let r2_fwd = truth[r2_s..r2_e].to_vec();
        let r2_fastq = reverse_complement(&r2_fwd);
        let qual = vec![38u8; read_len];

        match (p1, p2) {
            (Some(d1), Some(d2)) => {
                alns.push(Alignment {
                    qname: qname.clone(),
                    qname_hash: qh,
                    flag: FLAG_PAIRED | FLAG_PROPER_PAIR | FLAG_MATE_REVERSE | FLAG_READ1,
                    contig_idx: Some(0),
                    pos: d1,
                    ref_end: d1 + read_len as u32,
                    mapq: 60,
                    cigar: cigar_full.clone(),
                    mate_contig_idx: Some(0),
                    mate_pos: d2,
                    tlen: (d2 + read_len as u32) as i32 - d1 as i32,
                    seq: r1_fwd,
                    qual: qual.clone(),
                });
                alns.push(Alignment {
                    qname,
                    qname_hash: qh,
                    flag: FLAG_PAIRED | FLAG_PROPER_PAIR | FLAG_REVERSE | FLAG_READ2,
                    contig_idx: Some(0),
                    pos: d2,
                    ref_end: d2 + read_len as u32,
                    mapq: 60,
                    cigar: cigar_full.clone(),
                    mate_contig_idx: Some(0),
                    mate_pos: d1,
                    tlen: d1 as i32 - (d2 + read_len as u32) as i32,
                    seq: r2_fwd,
                    qual,
                });
            }
            (Some(d1), None) => {
                // R1 mapped forward in left flank; R2 unmapped (stored in original FASTQ RC orientation).
                alns.push(Alignment {
                    qname: qname.clone(),
                    qname_hash: qh,
                    flag: FLAG_PAIRED | FLAG_MATE_UNMAPPED | FLAG_READ1,
                    contig_idx: Some(0),
                    pos: d1,
                    ref_end: d1 + read_len as u32,
                    mapq: 60,
                    cigar: cigar_full.clone(),
                    mate_contig_idx: Some(0),
                    mate_pos: d1,
                    tlen: 0,
                    seq: r1_fwd,
                    qual: qual.clone(),
                });
                alns.push(Alignment {
                    qname,
                    qname_hash: qh,
                    flag: FLAG_PAIRED | FLAG_UNMAPPED | FLAG_READ2,
                    contig_idx: Some(0),
                    pos: d1,
                    ref_end: d1,
                    mapq: 0,
                    cigar: Vec::new(),
                    mate_contig_idx: Some(0),
                    mate_pos: d1,
                    tlen: 0,
                    seq: r2_fastq,
                    qual,
                });
            }
            (None, Some(d2)) => {
                // R2 mapped reverse in right flank; R1 unmapped (stored in original FASTQ fwd orientation).
                alns.push(Alignment {
                    qname: qname.clone(),
                    qname_hash: qh,
                    flag: FLAG_PAIRED | FLAG_UNMAPPED | FLAG_MATE_REVERSE | FLAG_READ1,
                    contig_idx: Some(0),
                    pos: d2,
                    ref_end: d2,
                    mapq: 0,
                    cigar: Vec::new(),
                    mate_contig_idx: Some(0),
                    mate_pos: d2,
                    tlen: 0,
                    seq: r1_fwd,
                    qual: qual.clone(),
                });
                alns.push(Alignment {
                    qname,
                    qname_hash: qh,
                    flag: FLAG_PAIRED | FLAG_MATE_UNMAPPED | FLAG_REVERSE | FLAG_READ2,
                    contig_idx: Some(0),
                    pos: d2,
                    ref_end: d2 + read_len as u32,
                    mapq: 60,
                    cigar: cigar_full.clone(),
                    mate_contig_idx: Some(0),
                    mate_pos: d2,
                    tlen: 0,
                    seq: r2_fwd,
                    qual,
                });
            }
            (None, None) => unreachable!(),
        }
    }

    alns.sort_by_key(|a| a.pos);
    let bam_path = dir.join("gap.sorted.bam");
    write_bam(&bam_path, &contigs, &alns).unwrap();

    let cfg = GapCloseConfig {
        min_gap: 10,
        k: 25,
        flank: 500,
        max_gap_len: 1000,
        min_kmer_depth: 2,
        threads: 2,
        quiet: true,
    };
    let (closed, recs, stats) =
        close_gaps(&contigs, &bam_path, Some(AlignFormat::Bam), None, &cfg).unwrap();

    assert_eq!(stats.n_gaps_found, 1);
    assert_eq!(stats.n_gaps_closed, 1);
    assert_eq!(stats.n_bases_resolved, 100);
    assert_eq!(recs[0].filled_bp, 150);
    assert_eq!(
        closed[0].seq, truth,
        "local k=25 de Bruijn walk must recover the exact 150 bp missing sequence"
    );

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn test_gfa_dead_end_mate_pair_scaffolding() {
    let dir = temp_dir("gfa_join");
    let mut rng = Rng::new(909);

    // 4,500 bp truth split into segA [0..2200) and segB [2300..4500) with 100 bp missing gap.
    let truth = rand_dna(&mut rng, 4_500);
    let contigs = vec![
        Contig {
            name: "segA".to_string(),
            desc: String::new(),
            seq: truth[..2_200].to_vec(),
        },
        Contig {
            name: "segB".to_string(),
            desc: String::new(),
            seq: truth[2_300..].to_vec(),
        },
    ];
    let gfa_path = dir.join("asm.gfa");
    std::fs::write(
        &gfa_path,
        format!(
            "H\tVN:Z:1.0\nS\tsegA\t{}\nS\tsegB\t{}\n",
            String::from_utf8_lossy(&contigs[0].seq),
            String::from_utf8_lossy(&contigs[1].seq)
        ),
    )
    .unwrap();

    // Emit bridging pairs (R1 in segA's 3' flank, R2 in segB's 5' flank) plus overhanging
    // reads mapped to flanks that carry the 100 bp junction sequence.
    let read_len = 150usize;
    let cigar = vec![(read_len as u32) << 4 | (CIGAR_M as u32)];
    let qual = vec![38u8; read_len];
    let mut alns = Vec::new();
    let mut pid = 0usize;

    // 20 bridging mate pairs linking segA 3' -> segB 5'.
    for _ in 0..20 {
        let r1_s = 1_900 + rng.next_usize(150);
        let r2_s = 2_300 + rng.next_usize(150);
        let qname = format!("bridge_{pid}");
        pid += 1;
        let qh = hash_qname(qname.as_bytes());
        alns.push(Alignment {
            qname: qname.clone(),
            qname_hash: qh,
            flag: FLAG_PAIRED | FLAG_MATE_REVERSE | FLAG_READ1,
            contig_idx: Some(0),
            pos: r1_s as u32,
            ref_end: (r1_s + read_len) as u32,
            mapq: 60,
            cigar: cigar.clone(),
            mate_contig_idx: Some(1),
            mate_pos: (r2_s - 2_300) as u32,
            tlen: 0,
            seq: truth[r1_s..r1_s + read_len].to_vec(),
            qual: qual.clone(),
        });
        alns.push(Alignment {
            qname,
            qname_hash: qh,
            flag: FLAG_PAIRED | FLAG_REVERSE | FLAG_READ2,
            contig_idx: Some(1),
            pos: (r2_s - 2_300) as u32,
            ref_end: (r2_s - 2_300 + read_len) as u32,
            mapq: 60,
            cigar: cigar.clone(),
            mate_contig_idx: Some(0),
            mate_pos: r1_s as u32,
            tlen: 0,
            seq: truth[r2_s..r2_s + read_len].to_vec(),
            qual: qual.clone(),
        });
    }
    // Overhanging soft-clipped reads anchored in segA 3' or segB 5' covering the 100 bp gap.
    for off in (2_060..2_240).step_by(6) {
        for rep in 0..3 {
            let qname = format!("ov_{off}_{rep}");
            let qh = hash_qname(qname.as_bytes());
            let (cid, pos) = if off < 2_150 { (0, off) } else { (1, 0) };
            alns.push(Alignment {
                qname,
                qname_hash: qh,
                flag: 0,
                contig_idx: Some(cid),
                pos: pos as u32,
                ref_end: (pos + 40) as u32,
                mapq: 60,
                cigar: vec![(40u32 << 4) | (CIGAR_M as u32)],
                mate_contig_idx: None,
                mate_pos: 0,
                tlen: 0,
                seq: truth[off..off + read_len].to_vec(),
                qual: qual.clone(),
            });
        }
    }

    let sam_path = dir.join("gfa.sam");
    write_sam(&sam_path, &contigs, &alns);

    let cfg = GapCloseConfig {
        k: 25,
        flank: 500,
        min_kmer_depth: 2,
        threads: 2,
        quiet: true,
        ..Default::default()
    };
    let (closed, _, stats) = close_gaps(
        &contigs,
        &sam_path,
        Some(AlignFormat::Sam),
        Some(&gfa_path),
        &cfg,
    )
    .unwrap();

    assert_eq!(stats.gfa_joins_closed, 1);
    assert_eq!(stats.contigs_out, 1);
    assert_eq!(closed[0].seq, truth);

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn test_direct_bgzf_bam_and_sam_exact_parity() {
    let dir = temp_dir("bam_sam_parity");
    let mut rng = Rng::new(31415);

    let truth = rand_dna(&mut rng, 5_000);
    let (draft_seq, ops, _) = mutate_ont_draft(&truth, 0.015, 0.005, &mut rng);
    let contigs = vec![Contig {
        name: "ctg_parity".to_string(),
        desc: String::new(),
        seq: draft_seq,
    }];
    let fa_path = dir.join("draft.fa");
    write_fasta(&fa_path, &contigs).unwrap();

    let read_len = 150usize;
    let num_pairs = (5_000 * 25) / (2 * read_len);
    let mut alns = Vec::new();
    for pid in 0..num_pairs {
        let ins = 320 + rng.next_usize(60);
        let start = rng.next_usize(5_000 - ins);
        let Some((p1, c1, s1)) =
            truth_slice_to_draft_aln(&truth, &ops, start, start + read_len, 0.0, &mut rng)
        else {
            continue;
        };
        let Some((p2, c2, s2)) = truth_slice_to_draft_aln(
            &truth,
            &ops,
            start + ins - read_len,
            start + ins,
            0.0,
            &mut rng,
        ) else {
            continue;
        };
        let end1 = p1 + cigar_ref_len(&c1);
        let end2 = p2 + cigar_ref_len(&c2);
        let qname = format!("p_{pid}");
        let qh = hash_qname(qname.as_bytes());
        alns.push(Alignment {
            qname: qname.clone(),
            qname_hash: qh,
            flag: FLAG_PAIRED | FLAG_PROPER_PAIR | FLAG_MATE_REVERSE | FLAG_READ1,
            contig_idx: Some(0),
            pos: p1,
            ref_end: end1,
            mapq: 60,
            cigar: c1,
            mate_contig_idx: Some(0),
            mate_pos: p2,
            tlen: end2 as i32 - p1 as i32,
            seq: s1.clone(),
            qual: vec![37u8; s1.len()],
        });
        alns.push(Alignment {
            qname,
            qname_hash: qh,
            flag: FLAG_PAIRED | FLAG_PROPER_PAIR | FLAG_REVERSE | FLAG_READ2,
            contig_idx: Some(0),
            pos: p2,
            ref_end: end2,
            mapq: 60,
            cigar: c2,
            mate_contig_idx: Some(0),
            mate_pos: p1,
            tlen: p1 as i32 - end2 as i32,
            seq: s2.clone(),
            qual: vec![37u8; s2.len()],
        });
    }

    // Save unsorted SAM and coordinate-sorted BAM + SAM to verify 3-way exact parity.
    let sam_unsorted = dir.join("reads.unsorted.sam");
    write_sam(&sam_unsorted, &contigs, &alns);

    alns.sort_by_key(|a| a.pos);
    let sam_sorted = dir.join("reads.sorted.sam");
    let bam_sorted = dir.join("reads.sorted.bam");
    write_sam(&sam_sorted, &contigs, &alns);
    write_bam(&bam_sorted, &contigs, &alns).unwrap();

    let cfg1 = PolishConfig {
        threads: 1,
        quiet: true,
        ..Default::default()
    };
    let cfg2 = PolishConfig {
        threads: 2,
        quiet: true,
        ..Default::default()
    };

    let (pol_sam_s, ed_sam_s, st_sam_s) =
        polish_contigs(&contigs, &sam_sorted, None, &cfg1).unwrap();
    let (pol_sam_u, ed_sam_u, st_sam_u) =
        polish_contigs(&contigs, &sam_unsorted, None, &cfg1).unwrap();
    let (pol_bam_1, ed_bam_1, st_bam_1) =
        polish_contigs(&contigs, &bam_sorted, None, &cfg1).unwrap();
    let (pol_bam_2, ed_bam_2, st_bam_2) =
        polish_contigs(&contigs, &bam_sorted, None, &cfg2).unwrap();

    assert!(st_sam_s.streamed_sorted);
    assert!(!st_sam_u.streamed_sorted);
    assert!(st_bam_1.streamed_sorted);
    assert!(st_bam_2.streamed_sorted);

    assert_eq!(pol_sam_s[0].seq, truth);
    assert_eq!(pol_bam_1[0].seq, pol_sam_s[0].seq);
    assert_eq!(pol_bam_2[0].seq, pol_sam_s[0].seq);
    assert_eq!(pol_sam_u[0].seq, pol_sam_s[0].seq);

    assert_eq!(ed_bam_1.len(), ed_sam_s.len());
    assert_eq!(ed_bam_2.len(), ed_sam_s.len());
    assert_eq!(ed_sam_u.len(), ed_sam_s.len());
    assert_eq!(st_bam_1.filter.alignments_kept, st_sam_s.filter.alignments_kept);
    assert_eq!(st_bam_2.total_edits, st_sam_s.total_edits);

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn test_secondary_alignment_empty_seq_rc_resolution() {
    let dir = temp_dir("sec_empty_seq");
    let mut rng = Rng::new(555);

    let mut truth = rand_dna(&mut rng, 4_000);
    let rep = rand_dna(&mut rng, 200);
    let rep_rc = reverse_complement(&rep);
    // Inverted 2-copy repeat: forward at 1000, reverse complement at 2500.
    truth[1_000..1_200].copy_from_slice(&rep);
    truth[2_500..2_700].copy_from_slice(&rep_rc);

    // Put a SNP error in Copy 2 (reverse-complement copy) at 2600.
    let mut draft = truth.clone();
    draft[2_600] = if truth[2_600] == b'G' { b'T' } else { b'G' };

    let contigs = vec![Contig {
        name: "ctg_inv".to_string(),
        desc: String::new(),
        seq: draft,
    }];

    // Emit 20 primary forward reads on Copy 1 + 20 opposite-strand secondary alignments on Copy 2
    // with empty SEQ (`*`) so `resolve_secondary_seq` must reverse-complement primary SEQ!
    let mut alns = Vec::new();
    let cigar = vec![(150u32 << 4) | (CIGAR_M as u32)];
    for i in 0..20 {
        let qname = format!("inv_{i}");
        let qh = hash_qname(qname.as_bytes());
        alns.push(Alignment {
            qname: qname.clone(),
            qname_hash: qh,
            flag: 0, // unpaired forward primary on Copy 1 [1025..1175)
            contig_idx: Some(0),
            pos: 1_025,
            ref_end: 1_175,
            mapq: 0,
            cigar: cigar.clone(),
            mate_contig_idx: None,
            mate_pos: 0,
            tlen: 0,
            seq: truth[1_025..1_175].to_vec(),
            qual: vec![37u8; 150],
        });
        alns.push(Alignment {
            qname,
            qname_hash: qh,
            flag: FLAG_REVERSE | FLAG_SECONDARY, // opposite strand secondary on Copy 2 [2525..2675), empty SEQ!
            contig_idx: Some(0),
            pos: 2_525,
            ref_end: 2_675,
            mapq: 0,
            cigar: cigar.clone(),
            mate_contig_idx: None,
            mate_pos: 0,
            tlen: 0,
            seq: Vec::new(),
            qual: Vec::new(),
        });
    }
    let sam_path = dir.join("inv.sam");
    write_sam(&sam_path, &contigs, &alns);

    let cfg = PolishConfig {
        insert_filter: false,
        threads: 2,
        quiet: true,
        ..Default::default()
    };
    let (polished, edits, _) = polish_contigs(&contigs, &sam_path, None, &cfg).unwrap();
    assert_eq!(polished[0].seq, truth);
    assert_eq!(edits.len(), 1);
    assert_eq!(edits[0].pos0, 2_600);

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn test_multi_base_indels_and_left_normalization() {
    let dir = temp_dir("indel_norm");
    // Draft has:
    //  - homopolymer AAAAAAAA at [100..108) (truth has 7 As -> 1D, placed at different positions across reads!)
    //  - extra 12 bp insertion at [250..262) (truth lacks it -> 12D)
    //  - missing 15 bp at [400] (truth has 15 bp -> 15I)
    let mut rng = Rng::new(8888);
    let mut draft = rand_dna(&mut rng, 600);
    draft[99] = b'C';
    for p in 100..108 {
        draft[p] = b'A';
    }
    draft[108] = b'G';
    let ins15 = b"ACGTTGCATGCATGC";

    let mut truth = Vec::new();
    truth.extend_from_slice(&draft[..100]);
    truth.extend_from_slice(b"AAAAAAA"); // 7 As instead of 8 As
    truth.extend_from_slice(&draft[108..250]);
    // 12 bp [250..262) deleted in truth
    truth.extend_from_slice(&draft[262..400]);
    truth.extend_from_slice(ins15); // 15 bp inserted in truth
    truth.extend_from_slice(&draft[400..]);

    let contigs = vec![Contig {
        name: "ctg_norm".to_string(),
        desc: String::new(),
        seq: draft.clone(),
    }];

    let mut alns = Vec::new();
    // 1) 12 reads across the homopolymer, deliberately placing the 1D at varying offsets (100..107)!
    for i in 0..12usize {
        let del_off = i % 8; // 0..7 inside the 8-A run!
        let start = 50usize;
        let pre_m = (100 - start) + del_off;
        let post_m = 100 - pre_m - 1;
        let cigar = vec![
            (pre_m as u32) << 4 | (CIGAR_M as u32),
            (1u32 << 4) | (CIGAR_D as u32),
            (post_m as u32) << 4 | (CIGAR_M as u32),
        ];
        let mut rseq = Vec::new();
        rseq.extend_from_slice(&draft[start..start + pre_m]);
        rseq.extend_from_slice(&draft[start + pre_m + 1..start + pre_m + 1 + post_m]);
        let qname = format!("hp_{i}");
        alns.push(Alignment {
            qname: qname.clone(),
            qname_hash: hash_qname(qname.as_bytes()),
            flag: 0,
            contig_idx: Some(0),
            pos: start as u32,
            ref_end: (start + pre_m + 1 + post_m) as u32,
            mapq: 60,
            cigar,
            mate_contig_idx: None,
            mate_pos: 0,
            tlen: 0,
            seq: rseq.clone(),
            qual: vec![37u8; rseq.len()],
        });
    }
    // 2) 12 reads carrying the 12 bp deletion at [250..262).
    for i in 0..12usize {
        let start = 200usize;
        let cigar = vec![
            (50u32 << 4) | (CIGAR_M as u32),
            (12u32 << 4) | (CIGAR_D as u32),
            (50u32 << 4) | (CIGAR_M as u32),
        ];
        let mut rseq = Vec::new();
        rseq.extend_from_slice(&draft[200..250]);
        rseq.extend_from_slice(&draft[262..312]);
        let qname = format!("del12_{i}");
        alns.push(Alignment {
            qname: qname.clone(),
            qname_hash: hash_qname(qname.as_bytes()),
            flag: 0,
            contig_idx: Some(0),
            pos: start as u32,
            ref_end: 312,
            mapq: 60,
            cigar,
            mate_contig_idx: None,
            mate_pos: 0,
            tlen: 0,
            seq: rseq.clone(),
            qual: vec![37u8; rseq.len()],
        });
    }
    // 3) 12 reads carrying the 15 bp insertion at 400.
    for i in 0..12usize {
        let start = 350usize;
        let cigar = vec![
            (50u32 << 4) | (CIGAR_M as u32),
            (15u32 << 4) | (CIGAR_I as u32),
            (50u32 << 4) | (CIGAR_M as u32),
        ];
        let mut rseq = Vec::new();
        rseq.extend_from_slice(&draft[350..400]);
        rseq.extend_from_slice(ins15);
        rseq.extend_from_slice(&draft[400..450]);
        let qname = format!("ins15_{i}");
        alns.push(Alignment {
            qname: qname.clone(),
            qname_hash: hash_qname(qname.as_bytes()),
            flag: 0,
            contig_idx: Some(0),
            pos: start as u32,
            ref_end: 450,
            mapq: 60,
            cigar,
            mate_contig_idx: None,
            mate_pos: 0,
            tlen: 0,
            seq: rseq.clone(),
            qual: vec![37u8; rseq.len()],
        });
    }

    let sam_path = dir.join("norm.sam");
    write_sam(&sam_path, &contigs, &alns);
    let cfg = PolishConfig {
        insert_filter: false,
        max_indel: 50,
        threads: 2,
        quiet: true,
        ..Default::default()
    };
    let (polished, edits, stats) = polish_contigs(&contigs, &sam_path, None, &cfg).unwrap();

    assert_eq!(polished[0].seq, truth);
    assert_eq!(edits.len(), 3);
    assert_eq!(stats.del_events_fixed, 2);
    assert_eq!(stats.del_bp_removed, 13);
    assert_eq!(stats.ins_events_fixed, 1);
    assert_eq!(stats.ins_bp_added, 15);
    assert_eq!(stats.homopolymer_indels_fixed, 1);

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn test_polish_50_50_repeat_snp_and_exact_tie_preserved() {
    let dir = temp_dir("tie_max_ref_frac");
    let mut rng = Rng::new(5050);
    let mut draft = rand_dna(&mut rng, 200);
    draft[75] = b'T';
    let contigs = vec![Contig {
        name: "ctg_tie".to_string(),
        desc: String::new(),
        seq: draft.clone(),
    }];

    // 5 reads supporting draft 'T' and 5 reads supporting 'A' (lower index than 'T').
    let cigar = vec![(150u32 << 4) | (CIGAR_M as u32)];
    let qual = vec![38u8; 150];
    let mut alns = Vec::new();
    for i in 0..10 {
        let mut s = draft[0..150].to_vec();
        if i < 5 {
            s[75] = b'A';
        }
        let qname = format!("tie_{i}");
        alns.push(Alignment {
            qname: qname.clone(),
            qname_hash: hash_qname(qname.as_bytes()),
            flag: 0,
            contig_idx: Some(0),
            pos: 0,
            ref_end: 150,
            mapq: 60,
            cigar: cigar.clone(),
            mate_contig_idx: None,
            mate_pos: 0,
            tlen: 0,
            seq: s,
            qual: qual.clone(),
        });
    }
    let sam_path = dir.join("tie.sam");
    write_sam(&sam_path, &contigs, &alns);

    // 1) Default PolishConfig uses max_ref_frac=0.2 (Polypolish fraction_invalid) -> 0 edits.
    let cfg_def = PolishConfig {
        insert_filter: false,
        quiet: true,
        ..Default::default()
    };
    assert!((cfg_def.max_ref_frac - 0.2).abs() < 1e-9);
    let (pol_def, edits_def, _) = polish_contigs(&contigs, &sam_path, None, &cfg_def).unwrap();
    assert_eq!(pol_def[0].seq, draft);
    assert!(edits_def.is_empty());

    // 2) Even with max_ref_frac=1.0, an exact 50/50 tie must NOT overwrite the draft base.
    let cfg_relaxed = PolishConfig {
        insert_filter: false,
        max_ref_frac: 1.0,
        quiet: true,
        ..Default::default()
    };
    let (pol_rel, edits_rel, _) = polish_contigs(&contigs, &sam_path, None, &cfg_relaxed).unwrap();
    assert_eq!(pol_rel[0].seq, draft);
    assert!(edits_rel.is_empty());

    // 3) With 7 alt vs 3 ref (ref_frac=0.30 > 0.20): default max_ref_frac=0.2 leaves draft intact.
    for i in 5..7 {
        alns[i].seq[75] = b'A';
    }
    let sam_7v3 = dir.join("s7v3.sam");
    write_sam(&sam_7v3, &contigs, &alns);
    let (pol_73, edits_73, _) = polish_contigs(&contigs, &sam_7v3, None, &cfg_def).unwrap();
    assert_eq!(pol_73[0].seq, draft);
    assert!(edits_73.is_empty());

    // 4) With 9 alt vs 1 ref (ref_frac=0.10 <= 0.20): default edits T -> A cleanly.
    for i in 7..9 {
        alns[i].seq[75] = b'A';
    }
    let sam_9v1 = dir.join("s9v1.sam");
    write_sam(&sam_9v1, &contigs, &alns);
    let (pol_91, edits_91, _) = polish_contigs(&contigs, &sam_9v1, None, &cfg_def).unwrap();
    assert_eq!(edits_91.len(), 1);
    assert_eq!(pol_91[0].seq[75], b'A');

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn test_concatenated_single_end_sam_ambiguous_secondary_not_corrupted() {
    let dir = temp_dir("concat_se_sec");
    let mut rng = Rng::new(6060);
    let draft = rand_dna(&mut rng, 800);
    let contigs = vec![Contig {
        name: "ctg_se".to_string(),
        desc: String::new(),
        seq: draft.clone(),
    }];

    // Simulate R1 and R2 aligned separately (`bwa mem -a`, flags 0 and 256, no 0x40/0x80) and concatenated:
    // - R1 primary at [0..150) (seq A)
    // - R2 primary at [400..550) (seq X)
    // - R2 secondary at [200..350) with SEQ '*' (empty)
    // Without ambiguity detection, R2 secondary receives R1's sequence and overwrites [200..350)!
    let cigar = vec![(150u32 << 4) | (CIGAR_M as u32)];
    let qual = vec![38u8; 150];
    let mut alns = Vec::new();
    for i in 0..18 {
        let qname = format!("pair_{i}");
        let qh = hash_qname(qname.as_bytes());
        // R1 primary (flag 0)
        alns.push(Alignment {
            qname: qname.clone(),
            qname_hash: qh,
            flag: 0,
            contig_idx: Some(0),
            pos: 0,
            ref_end: 150,
            mapq: 60,
            cigar: cigar.clone(),
            mate_contig_idx: None,
            mate_pos: 0,
            tlen: 0,
            seq: draft[0..150].to_vec(),
            qual: qual.clone(),
        });
        // R2 primary (flag 0 — same qname, no 0x80 flag!)
        alns.push(Alignment {
            qname: qname.clone(),
            qname_hash: qh,
            flag: 0,
            contig_idx: Some(0),
            pos: 400,
            ref_end: 550,
            mapq: 60,
            cigar: cigar.clone(),
            mate_contig_idx: None,
            mate_pos: 0,
            tlen: 0,
            seq: draft[400..550].to_vec(),
            qual: qual.clone(),
        });
        // R2 secondary at 200 with empty SEQ '*'
        alns.push(Alignment {
            qname,
            qname_hash: qh,
            flag: FLAG_SECONDARY,
            contig_idx: Some(0),
            pos: 200,
            ref_end: 350,
            mapq: 0,
            cigar: cigar.clone(),
            mate_contig_idx: None,
            mate_pos: 0,
            tlen: 0,
            seq: Vec::new(),
            qual: Vec::new(),
        });
    }

    let sam_path = dir.join("se_merged.sam");
    write_sam(&sam_path, &contigs, &alns);
    alns.sort_by_key(|a| a.pos);
    let bam_path = dir.join("se_merged.bam");
    write_bam(&bam_path, &contigs, &alns).unwrap();

    let cfg = PolishConfig {
        insert_filter: false,
        quiet: true,
        ..Default::default()
    };
    let (pol_sam, edits_sam, _) = polish_contigs(&contigs, &sam_path, None, &cfg).unwrap();
    assert_eq!(pol_sam[0].seq, draft, "ambiguous unflagged R1/R2 secondary must not corrupt draft (SAM)");
    assert!(edits_sam.is_empty());

    let (pol_bam, edits_bam, _) = polish_contigs(&contigs, &bam_path, None, &cfg).unwrap();
    assert_eq!(pol_bam[0].seq, draft, "ambiguous unflagged R1/R2 secondary must not corrupt draft (BAM)");
    assert!(edits_bam.is_empty());

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn test_polish_trailing_insertion_and_intercontig_unique_pairs() {
    let dir = temp_dir("trail_and_interctg");
    let mut rng = Rng::new(9091);
    let c0_truth = rand_dna(&mut rng, 500);
    let c1_truth = rand_dna(&mut rng, 500);

    // Draft c0 is missing its final 4 bases (trailing insertion) and has a SNP near its 3' end (pos 450).
    let mut c0_draft = c0_truth[..496].to_vec();
    let trail_ins = &c0_truth[496..500];
    c0_draft[450] = if c0_truth[450] == b'A' { b'C' } else { b'A' };

    let contigs = vec![
        Contig { name: "c0".into(), desc: String::new(), seq: c0_draft.clone() },
        Contig { name: "c1".into(), desc: String::new(), seq: c1_truth.clone() },
    ];

    let read_len = 100usize;
    let cigar_m = vec![(read_len as u32) << 4 | (CIGAR_M as u32)];
    let qual = vec![38u8; read_len];
    let mut alns = Vec::new();
    let mut pid = 0usize;

    // 1) Concordant intra-contig pairs to establish empirical insert distribution (~300 bp).
    for _ in 0..80 {
        let start = rng.next_usize(180);
        let ins = 290 + rng.next_usize(20);
        let r2_s = start + ins - read_len;
        let qname = format!("conc_{pid}");
        pid += 1;
        let qh = hash_qname(qname.as_bytes());
        alns.push(Alignment {
            qname: qname.clone(),
            qname_hash: qh,
            flag: FLAG_PAIRED | FLAG_PROPER_PAIR | FLAG_MATE_REVERSE | FLAG_READ1,
            contig_idx: Some(0),
            pos: start as u32,
            ref_end: (start + read_len) as u32,
            mapq: 60,
            cigar: cigar_m.clone(),
            mate_contig_idx: Some(0),
            mate_pos: r2_s as u32,
            tlen: ins as i32,
            seq: c0_truth[start..start + read_len].to_vec(),
            qual: qual.clone(),
        });
        alns.push(Alignment {
            qname,
            qname_hash: qh,
            flag: FLAG_PAIRED | FLAG_PROPER_PAIR | FLAG_REVERSE | FLAG_READ2,
            contig_idx: Some(0),
            pos: r2_s as u32,
            ref_end: (r2_s + read_len) as u32,
            mapq: 60,
            cigar: cigar_m.clone(),
            mate_contig_idx: Some(0),
            mate_pos: start as u32,
            tlen: -(ins as i32),
            seq: c0_truth[r2_s..r2_s + read_len].to_vec(),
            qual: qual.clone(),
        });
    }

    // 2) 10 uniquely mapped inter-contig pairs spanning c0's 3' end (pos 396..496 + 4I) and c1's 5' end (0..100).
    let cigar_trail = vec![
        (100u32 << 4) | (CIGAR_M as u32),
        (4u32 << 4) | (CIGAR_I as u32),
    ];
    let mut seq_r1 = c0_truth[396..496].to_vec();
    seq_r1.extend_from_slice(trail_ins);
    for _ in 0..10 {
        let qname = format!("inter_{pid}");
        pid += 1;
        let qh = hash_qname(qname.as_bytes());
        alns.push(Alignment {
            qname: qname.clone(),
            qname_hash: qh,
            flag: FLAG_PAIRED | FLAG_MATE_REVERSE | FLAG_READ1,
            contig_idx: Some(0),
            pos: 396,
            ref_end: 496,
            mapq: 60,
            cigar: cigar_trail.clone(),
            mate_contig_idx: Some(1),
            mate_pos: 0,
            tlen: 0,
            seq: seq_r1.clone(),
            qual: vec![38u8; seq_r1.len()],
        });
        alns.push(Alignment {
            qname,
            qname_hash: qh,
            flag: FLAG_PAIRED | FLAG_REVERSE | FLAG_READ2,
            contig_idx: Some(1),
            pos: 0,
            ref_end: 100,
            mapq: 60,
            cigar: cigar_m.clone(),
            mate_contig_idx: Some(0),
            mate_pos: 396,
            tlen: 0,
            seq: c1_truth[0..100].to_vec(),
            qual: qual.clone(),
        });
    }

    // Test both unsorted batched and coordinate-sorted streaming paths.
    let sam_unsorted = dir.join("unsorted.sam");
    write_sam(&sam_unsorted, &contigs, &alns);
    alns.sort_by_key(|a| (a.contig_idx.unwrap_or(usize::MAX), a.pos));
    let sam_sorted = dir.join("sorted.sam");
    write_sam(&sam_sorted, &contigs, &alns);

    let cfg = PolishConfig {
        insert_filter: true,
        quiet: true,
        ..Default::default()
    };
    let (pol_s, edits_s, st_s) = polish_contigs(&contigs, &sam_sorted, None, &cfg).unwrap();
    let (pol_u, edits_u, st_u) = polish_contigs(&contigs, &sam_unsorted, None, &cfg).unwrap();
    assert!(st_s.streamed_sorted);
    assert!(!st_u.streamed_sorted);
    assert_eq!(pol_s[0].seq, c0_truth, "sorted streaming must apply both end SNP and trailing 4 bp insertion");
    assert_eq!(pol_u[0].seq, c0_truth, "unsorted batched must apply both end SNP and trailing 4 bp insertion");
    assert_eq!(edits_s.len(), 2);
    assert_eq!(edits_u.len(), 2);

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn test_gapclose_tandem_repeat_not_collapsed() {
    let dir = temp_dir("tandem_gap");
    let mut rng = Rng::new(7070);

    // 4 kb genome with a 60 bp unit repeated 12 times in the middle; replace units 4..9 (360 bp) with Ns.
    let unit = rand_dna(&mut rng, 60);
    let left_uniq = rand_dna(&mut rng, 1_500);
    let right_uniq = rand_dna(&mut rng, 1_500);
    let mut truth = Vec::new();
    truth.extend_from_slice(&left_uniq);
    let rep_start = truth.len();
    for _ in 0..12 {
        truth.extend_from_slice(&unit);
    }
    truth.extend_from_slice(&right_uniq);

    let gap_start = rep_start + 3 * 60;
    let gap_end = rep_start + 9 * 60;
    let mut draft = truth.clone();
    for b in &mut draft[gap_start..gap_end] {
        *b = b'N';
    }

    let contigs = vec![Contig {
        name: "chr_tandem".into(),
        desc: String::new(),
        seq: draft.clone(),
    }];

    // Simulate 30x 2x150 PE reads from truth.
    let read_len = 150usize;
    let cigar = vec![(read_len as u32) << 4 | (CIGAR_M as u32)];
    let qual = vec![38u8; read_len];
    let mut alns = Vec::new();
    let num_pairs = (truth.len() * 30) / (2 * read_len);
    for pid in 0..num_pairs {
        let ins = 330 + rng.next_usize(41);
        let s1 = rng.next_usize(truth.len() - ins);
        let e1 = s1 + read_len;
        let e2 = s1 + ins;
        let s2 = e2 - read_len;
        let map_pos = |s: usize, e: usize| -> Option<u32> {
            if e <= gap_start || s >= gap_end { Some(s as u32) } else { None }
        };
        let p1 = map_pos(s1, e1);
        let p2 = map_pos(s2, e2);
        if p1.is_none() && p2.is_none() {
            continue;
        }
        let qname = format!("tr_{pid}");
        let qh = hash_qname(qname.as_bytes());
        let r1 = truth[s1..e1].to_vec();
        let r2 = truth[s2..e2].to_vec();
        if let Some(d1) = p1 {
            alns.push(Alignment {
                qname: qname.clone(),
                qname_hash: qh,
                flag: FLAG_PAIRED | FLAG_READ1 | if p2.is_none() { FLAG_MATE_UNMAPPED } else { FLAG_MATE_REVERSE },
                contig_idx: Some(0),
                pos: d1,
                ref_end: d1 + read_len as u32,
                mapq: 60,
                cigar: cigar.clone(),
                mate_contig_idx: Some(0),
                mate_pos: p2.unwrap_or(d1),
                tlen: 0,
                seq: r1,
                qual: qual.clone(),
            });
        } else {
            alns.push(Alignment {
                qname: qname.clone(),
                qname_hash: qh,
                flag: FLAG_PAIRED | FLAG_UNMAPPED | FLAG_READ1,
                contig_idx: Some(0),
                pos: p2.unwrap(),
                ref_end: p2.unwrap(),
                mapq: 0,
                cigar: Vec::new(),
                mate_contig_idx: Some(0),
                mate_pos: p2.unwrap(),
                tlen: 0,
                seq: r1,
                qual: qual.clone(),
            });
        }
        if let Some(d2) = p2 {
            alns.push(Alignment {
                qname,
                qname_hash: qh,
                flag: FLAG_PAIRED | FLAG_REVERSE | FLAG_READ2 | if p1.is_none() { FLAG_MATE_UNMAPPED } else { 0 },
                contig_idx: Some(0),
                pos: d2,
                ref_end: d2 + read_len as u32,
                mapq: 60,
                cigar: cigar.clone(),
                mate_contig_idx: Some(0),
                mate_pos: p1.unwrap_or(d2),
                tlen: 0,
                seq: r2,
                qual: qual.clone(),
            });
        } else {
            alns.push(Alignment {
                qname,
                qname_hash: qh,
                flag: FLAG_PAIRED | FLAG_UNMAPPED | FLAG_READ2,
                contig_idx: Some(0),
                pos: p1.unwrap(),
                ref_end: p1.unwrap(),
                mapq: 0,
                cigar: Vec::new(),
                mate_contig_idx: Some(0),
                mate_pos: p1.unwrap(),
                tlen: 0,
                seq: reverse_complement(&r2),
                qual: qual.clone(),
            });
        }
    }
    let sam_path = dir.join("tandem.sam");
    write_sam(&sam_path, &contigs, &alns);

    let cfg = GapCloseConfig {
        quiet: true,
        ..Default::default()
    };
    let (closed, recs, stats) = close_gaps(&contigs, &sam_path, None, None, &cfg).unwrap();
    assert_eq!(stats.n_gaps_found, 1);
    assert_eq!(
        stats.n_gaps_closed, 0,
        "tandem-repeat gap with non-unique anchors must be left open instead of collapsed"
    );
    assert!(!recs[0].closed);
    assert_eq!(closed[0].seq.len(), draft.len());

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn test_gapclose_gfa_dead_end_reverse_orientation_and_mate_rescue() {
    let dir = temp_dir("gfa_rc_rescue");
    let mut rng = Rng::new(8080);

    // 5 kb truth split into segA [0..2350) and segB [2600..5000) with a 250 bp missing gap.
    // All reads overlapping [2350..2600) are UNMAPPED mates paired with mapped flank reads.
    // Store segB reverse-complemented to exercise BOTH mate rescue AND A+ -> B- orientation!
    let truth = rand_dna(&mut rng, 5_000);
    let seg_a = truth[..2_350].to_vec();
    let seg_b_rc = reverse_complement(&truth[2_600..]);
    let contigs = vec![
        Contig { name: "segA".into(), desc: String::new(), seq: seg_a.clone() },
        Contig { name: "segB".into(), desc: String::new(), seq: seg_b_rc.clone() },
    ];
    let gfa_path = dir.join("split_rc.gfa");
    std::fs::write(
        &gfa_path,
        format!(
            "H\tVN:Z:1.0\nS\tsegA\t{}\nS\tsegB\t{}\n",
            String::from_utf8_lossy(&seg_a),
            String::from_utf8_lossy(&seg_b_rc)
        ),
    )
    .unwrap();

    let read_len = 150usize;
    let cigar = vec![(read_len as u32) << 4 | (CIGAR_M as u32)];
    let qual = vec![38u8; read_len];
    let mut alns = Vec::new();
    let num_pairs = (truth.len() * 55) / (2 * read_len);

    // Map interval [s..e) on truth onto (contig_idx, pos, is_rev_on_contig).
    let map_truth = |s: usize, e: usize, truth_rev: bool| -> Option<(usize, u32, bool)> {
        if e <= 2_350 {
            Some((0, s as u32, truth_rev))
        } else if s >= 2_600 {
            // Position on segB (RC of truth[2600..5000]): truth[s..e) maps to [5000-e .. 5000-s) with flipped strand.
            Some((1, (5_000 - e) as u32, !truth_rev))
        } else {
            None
        }
    };

    for pid in 0..num_pairs {
        let ins = 400 + rng.next_usize(220);
        let s1 = rng.next_usize(truth.len() - ins);
        let e1 = s1 + read_len;
        let e2 = s1 + ins;
        let s2 = e2 - read_len;
        let m1 = map_truth(s1, e1, false);
        let m2 = map_truth(s2, e2, true);
        if m1.is_none() && m2.is_none() {
            continue;
        }
        let qname = format!("gr_{pid}");
        let qh = hash_qname(qname.as_bytes());
        let r1_raw = truth[s1..e1].to_vec();
        let r2_raw = reverse_complement(&truth[s2..e2]);

        match m1 {
            Some((cid, pos, is_rev)) => {
                let seq = if is_rev { reverse_complement(&r1_raw) } else { r1_raw.clone() };
                let flag = FLAG_PAIRED
                    | FLAG_READ1
                    | if is_rev { FLAG_REVERSE } else { 0 }
                    | if m2.is_none() { FLAG_MATE_UNMAPPED } else { 0 };
                alns.push(Alignment {
                    qname: qname.clone(),
                    qname_hash: qh,
                    flag,
                    contig_idx: Some(cid),
                    pos,
                    ref_end: pos + read_len as u32,
                    mapq: 60,
                    cigar: cigar.clone(),
                    mate_contig_idx: None,
                    mate_pos: 0,
                    tlen: 0,
                    seq,
                    qual: qual.clone(),
                });
            }
            None => {
                let (mcid, mpos, _) = m2.unwrap();
                alns.push(Alignment {
                    qname: qname.clone(),
                    qname_hash: qh,
                    flag: FLAG_PAIRED | FLAG_UNMAPPED | FLAG_READ1,
                    contig_idx: Some(mcid),
                    pos: mpos,
                    ref_end: mpos,
                    mapq: 0,
                    cigar: Vec::new(),
                    mate_contig_idx: Some(mcid),
                    mate_pos: mpos,
                    tlen: 0,
                    seq: r1_raw,
                    qual: qual.clone(),
                });
            }
        }
        match m2 {
            Some((cid, pos, is_rev)) => {
                let seq = if is_rev { reverse_complement(&r2_raw) } else { r2_raw.clone() };
                let flag = FLAG_PAIRED
                    | FLAG_READ2
                    | if is_rev { FLAG_REVERSE } else { 0 }
                    | if m1.is_none() { FLAG_MATE_UNMAPPED } else { 0 };
                alns.push(Alignment {
                    qname,
                    qname_hash: qh,
                    flag,
                    contig_idx: Some(cid),
                    pos,
                    ref_end: pos + read_len as u32,
                    mapq: 60,
                    cigar: cigar.clone(),
                    mate_contig_idx: None,
                    mate_pos: 0,
                    tlen: 0,
                    seq,
                    qual: qual.clone(),
                });
            }
            None => {
                let (mcid, mpos, _) = m1.unwrap();
                alns.push(Alignment {
                    qname,
                    qname_hash: qh,
                    flag: FLAG_PAIRED | FLAG_UNMAPPED | FLAG_READ2,
                    contig_idx: Some(mcid),
                    pos: mpos,
                    ref_end: mpos,
                    mapq: 0,
                    cigar: Vec::new(),
                    mate_contig_idx: Some(mcid),
                    mate_pos: mpos,
                    tlen: 0,
                    seq: r2_raw,
                    qual: qual.clone(),
                });
            }
        }
    }

    let sam_path = dir.join("split_rc.sam");
    write_sam(&sam_path, &contigs, &alns);
    let cfg = GapCloseConfig {
        flank: 600,
        quiet: true,
        ..Default::default()
    };
    let (closed, _, stats) =
        close_gaps(&contigs, &sam_path, None, Some(&gfa_path), &cfg).unwrap();
    assert_eq!(stats.gfa_joins_attempted, 1);
    assert_eq!(stats.gfa_joins_closed, 1);
    assert_eq!(closed.len(), 1);
    assert!(
        closed[0].seq == truth || closed[0].seq == reverse_complement(&truth),
        "A+ -> B- dead-end join with unmapped mate rescue must reconstruct exact 250 bp gap"
    );

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn test_gapclose_other_contig_reverse_mate_orientation_and_invalid_k() {
    let dir = temp_dir("other_ctg_mate");
    let mut rng = Rng::new(9292);

    // 3 kb truth with 120 bp replaced by 100 Ns; gap-filling mates are mapped in REVERSE on decoy ctg1.
    let truth = rand_dna(&mut rng, 3_000);
    let mut draft = Vec::new();
    draft.extend_from_slice(&truth[..1_500]);
    draft.extend_from_slice(&vec![b'N'; 100]);
    draft.extend_from_slice(&truth[1_620..]);

    let decoy = reverse_complement(&truth[1_400..1_750]);
    let contigs = vec![
        Contig { name: "ctg0".into(), desc: String::new(), seq: draft },
        Contig { name: "decoy".into(), desc: String::new(), seq: decoy },
    ];

    let read_len = 150usize;
    let cigar = vec![(read_len as u32) << 4 | (CIGAR_M as u32)];
    let qual = vec![38u8; read_len];
    let mut alns = Vec::new();
    let num_pairs = (3_000 * 40) / (2 * read_len);
    for pid in 0..num_pairs {
        let ins = 320 + rng.next_usize(60);
        let s1 = rng.next_usize(3_000 - ins);
        let e1 = s1 + read_len;
        let e2 = s1 + ins;
        let s2 = e2 - read_len;
        let qname = format!("om_{pid}");
        let qh = hash_qname(qname.as_bytes());
        // R1 mapped forward in ctg0 left flank, R2 overlaps gap -> mapped REVERSE on decoy ctg1!
        if e1 <= 1_500 && s2 < 1_620 && e2 > 1_500 {
            let r1_seq = truth[s1..e1].to_vec();
            let r2_fwd_on_ctg0 = truth[s2..e2].to_vec();
            // On decoy = RC(truth[1400..1750]), r2_raw = RC(truth[s2..e2]) maps FORWARD,
            // OR if decoy is RC and mate maps REVERSE (FLAG_REVERSE), SAM SEQ = truth[s2..e2] = RC(r2_raw).
            alns.push(Alignment {
                qname: qname.clone(),
                qname_hash: qh,
                flag: FLAG_PAIRED | FLAG_READ1,
                contig_idx: Some(0),
                pos: s1 as u32,
                ref_end: e1 as u32,
                mapq: 60,
                cigar: cigar.clone(),
                mate_contig_idx: Some(1),
                mate_pos: 0,
                tlen: 0,
                seq: r1_seq,
                qual: qual.clone(),
            });
            alns.push(Alignment {
                qname,
                qname_hash: qh,
                flag: FLAG_PAIRED | FLAG_REVERSE | FLAG_READ2,
                contig_idx: Some(1),
                pos: 0,
                ref_end: read_len as u32,
                mapq: 60,
                cigar: cigar.clone(),
                mate_contig_idx: Some(0),
                mate_pos: s1 as u32,
                tlen: 0,
                // SAM SEQ for a reverse-mapped read is RC(raw FASTQ) = truth[s2..e2] (already ctg0 forward!).
                seq: r2_fwd_on_ctg0,
                qual: qual.clone(),
            });
        }
    }

    let sam_path = dir.join("other_ctg.sam");
    write_sam(&sam_path, &contigs, &alns);

    // Invalid k must return an InvalidInput error instead of silently clamping.
    let bad_cfg = GapCloseConfig {
        k: 11,
        quiet: true,
        ..Default::default()
    };
    assert!(close_gaps(&contigs, &sam_path, None, None, &bad_cfg).is_err());

    let cfg = GapCloseConfig {
        quiet: true,
        ..Default::default()
    };
    let (closed, _, stats) = close_gaps(&contigs, &sam_path, None, None, &cfg).unwrap();
    assert_eq!(stats.n_gaps_closed, 1);
    assert_eq!(closed[0].seq, truth);

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn test_equal_seq_conflicting_qual_is_order_independent_sam_and_bam() {
    let dir = temp_dir("conflicting_qual");
    let contigs = vec![
        Contig { name: "c1".into(), desc: String::new(), seq: b"AAAA".to_vec() },
        Contig { name: "c2".into(), desc: String::new(), seq: b"AAAA".to_vec() },
    ];
    let cigar = vec![4u32 << 4 | (CIGAR_M as u32)];
    let low_q = vec![0u8; 4]; // '!' (Phred 0, below min_base_qual=10)
    let high_q = vec![40u8; 4]; // 'I' (Phred 40, above min_base_qual=10)

    let build_records = |high_first: bool| -> Vec<Alignment> {
        let mut recs = Vec::new();
        for idx in 0..20usize {
            let qname = format!("r{idx:02}");
            let qh = hash_qname(qname.as_bytes());
            let (q_a, q_b) = if high_first {
                (&high_q, &low_q)
            } else {
                (&low_q, &high_q)
            };
            for q in [q_a, q_b] {
                recs.push(Alignment {
                    qname: qname.clone(),
                    qname_hash: qh,
                    flag: 0,
                    contig_idx: Some(0),
                    pos: 0,
                    ref_end: 4,
                    mapq: 60,
                    cigar: cigar.clone(),
                    mate_contig_idx: None,
                    mate_pos: 0,
                    tlen: 0,
                    seq: b"CCCC".to_vec(),
                    qual: q.clone(),
                });
            }
            recs.push(Alignment {
                qname,
                qname_hash: qh,
                flag: FLAG_SECONDARY,
                contig_idx: Some(1),
                pos: 0,
                ref_end: 4,
                mapq: 60,
                cigar: cigar.clone(),
                mate_contig_idx: None,
                mate_pos: 0,
                tlen: 0,
                seq: Vec::new(),
                qual: Vec::new(),
            });
        }
        recs
    };

    let cfg = PolishConfig {
        insert_filter: false,
        quiet: true,
        ..Default::default()
    };

    for use_bam in [false, true] {
        let mut outputs = Vec::new();
        for high_first in [false, true] {
            let recs = build_records(high_first);
            let p = dir.join(format!(
                "conflict_{}_{}.{}",
                if use_bam { "bam" } else { "sam" },
                if high_first { "hi" } else { "lo" },
                if use_bam { "bam" } else { "sam" }
            ));
            if use_bam {
                write_bam(&p, &contigs, &recs).unwrap();
            } else {
                write_sam(&p, &contigs, &recs);
            }
            let fmt = if use_bam { AlignFormat::Bam } else { AlignFormat::Sam };
            let (polished, edits, _) = polish_contigs(&contigs, &p, Some(fmt), &cfg).unwrap();
            // Conflicting QUAL on equal SEQ evicts the ambiguous key, so c2 remains unedited.
            assert_eq!(polished[1].seq, b"AAAA");
            assert!(edits.iter().all(|e| e.contig_idx != 1));
            outputs.push(polished);
        }
        assert_eq!(outputs[0][0].seq, outputs[1][0].seq);
        assert_eq!(outputs[0][1].seq, outputs[1][1].seq);
    }

    // Matching forward-oriented SEQ and QUAL (including opposite-strand RC + reversed QUAL) resolves cleanly.
    let fwd_seq = b"ACGT".to_vec();
    let rc_seq = reverse_complement(&fwd_seq);
    let fwd_qual = vec![30u8, 35, 38, 40];
    let rev_qual: Vec<u8> = fwd_qual.iter().rev().copied().collect();
    let mut recs_a = Vec::new();
    let mut recs_b = Vec::new();
    for idx in 0..20usize {
        let qname = format!("m{idx:02}");
        let qh = hash_qname(qname.as_bytes());
        let p_fwd = Alignment {
            qname: qname.clone(),
            qname_hash: qh,
            flag: 0,
            contig_idx: Some(0),
            pos: 0,
            ref_end: 4,
            mapq: 60,
            cigar: cigar.clone(),
            mate_contig_idx: None,
            mate_pos: 0,
            tlen: 0,
            seq: fwd_seq.clone(),
            qual: fwd_qual.clone(),
        };
        let p_rev = Alignment {
            qname: qname.clone(),
            qname_hash: qh,
            flag: FLAG_REVERSE,
            contig_idx: Some(0),
            pos: 0,
            ref_end: 4,
            mapq: 60,
            cigar: cigar.clone(),
            mate_contig_idx: None,
            mate_pos: 0,
            tlen: 0,
            seq: rc_seq.clone(),
            qual: rev_qual.clone(),
        };
        let sec = Alignment {
            qname,
            qname_hash: qh,
            flag: FLAG_SECONDARY,
            contig_idx: Some(1),
            pos: 0,
            ref_end: 4,
            mapq: 60,
            cigar: cigar.clone(),
            mate_contig_idx: None,
            mate_pos: 0,
            tlen: 0,
            seq: Vec::new(),
            qual: Vec::new(),
        };
        recs_a.push(p_fwd.clone());
        recs_a.push(p_rev.clone());
        recs_a.push(sec.clone());
        recs_b.push(p_rev);
        recs_b.push(p_fwd);
        recs_b.push(sec);
    }
    for use_bam in [false, true] {
        let pa = dir.join(format!("match_a.{}", if use_bam { "bam" } else { "sam" }));
        let pb = dir.join(format!("match_b.{}", if use_bam { "bam" } else { "sam" }));
        if use_bam {
            write_bam(&pa, &contigs, &recs_a).unwrap();
            write_bam(&pb, &contigs, &recs_b).unwrap();
        } else {
            write_sam(&pa, &contigs, &recs_a);
            write_sam(&pb, &contigs, &recs_b);
        }
        let fmt = if use_bam { AlignFormat::Bam } else { AlignFormat::Sam };
        let (pol_a, _, _) = polish_contigs(&contigs, &pa, Some(fmt), &cfg).unwrap();
        let (pol_b, _, _) = polish_contigs(&contigs, &pb, Some(fmt), &cfg).unwrap();
        assert_eq!(pol_a[1].seq, b"ACGT");
        assert_eq!(pol_b[1].seq, b"ACGT");
    }

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn test_bgzf_framing_error_and_crc_corruption_single_and_parallel() {
    use hyb_asm_rs::zlib::BgzfReader;
    use std::io::Read;

    let dir = temp_dir("bgzf_integrity");
    let contigs = vec![Contig {
        name: "c1".into(),
        desc: String::new(),
        seq: b"ACGTACGT".to_vec(),
    }];
    let intact_bam = dir.join("intact.bam");
    write_bam(&intact_bam, &contigs, &[]).unwrap();
    let intact_bytes = std::fs::read(&intact_bam).unwrap();
    // Standard BGZF EOF block is 28 bytes at the end.
    assert!(intact_bytes.len() > 28);
    let first_block_len = intact_bytes.len() - 28;

    // Intact control passes at both thread counts.
    for threads in [1usize, 2] {
        let mut r = BgzfReader::open(&intact_bam, threads).unwrap();
        let mut raw = Vec::new();
        r.read_to_end(&mut raw).unwrap();
        assert!(raw.starts_with(b"BAM\x01"));
        let cfg = PolishConfig {
            threads,
            quiet: true,
            ..Default::default()
        };
        polish_contigs(&contigs, &intact_bam, Some(AlignFormat::Bam), &cfg).unwrap();
    }

    // Valid first BGZF block followed by 1 byte of a truncated next BGZF header.
    let mut trunc_bytes = intact_bytes[..first_block_len].to_vec();
    trunc_bytes.push(31);
    let trunc_bam = dir.join("trunc_hdr.bam");
    std::fs::write(&trunc_bam, &trunc_bytes).unwrap();
    for threads in [1usize, 2] {
        let mut r = BgzfReader::open(&trunc_bam, threads).unwrap();
        let mut raw = Vec::new();
        assert!(
            r.read_to_end(&mut raw).is_err(),
            "truncated BGZF header must fail at threads={threads}"
        );
        let cfg = PolishConfig {
            threads,
            quiet: true,
            ..Default::default()
        };
        assert!(
            polish_contigs(&contigs, &trunc_bam, Some(AlignFormat::Bam), &cfg).is_err(),
            "polish_contigs must reject truncated BGZF header at threads={threads}"
        );
    }

    // Complete BAM with one bit flipped in the first block's CRC32 trailer.
    let mut bad_crc_bytes = intact_bytes.clone();
    let crc_offset = first_block_len - 8;
    bad_crc_bytes[crc_offset] ^= 0x01;
    let bad_crc_bam = dir.join("bad_crc.bam");
    std::fs::write(&bad_crc_bam, &bad_crc_bytes).unwrap();
    for threads in [1usize, 2] {
        let mut r = BgzfReader::open(&bad_crc_bam, threads).unwrap();
        let mut raw = Vec::new();
        assert!(
            r.read_to_end(&mut raw).is_err(),
            "corrupt first-block CRC32 must fail at threads={threads}"
        );
        let cfg = PolishConfig {
            threads,
            quiet: true,
            ..Default::default()
        };
        assert!(
            polish_contigs(&contigs, &bad_crc_bam, Some(AlignFormat::Bam), &cfg).is_err(),
            "polish_contigs must reject corrupt CRC32 at threads={threads}"
        );
    }

    // Complete BAM with one bit flipped in the empty EOF block's CRC32 trailer.
    let mut bad_eof_crc = intact_bytes;
    let eof_crc_offset = bad_eof_crc.len() - 8;
    bad_eof_crc[eof_crc_offset] ^= 0x01;
    let bad_eof_bam = dir.join("bad_eof_crc.bam");
    std::fs::write(&bad_eof_bam, &bad_eof_crc).unwrap();
    for threads in [1usize, 2] {
        let mut r = BgzfReader::open(&bad_eof_bam, threads).unwrap();
        let mut raw = Vec::new();
        assert!(
            r.read_to_end(&mut raw).is_err(),
            "corrupt EOF-block CRC32 must fail at threads={threads}"
        );
    }

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn test_gapclose_flank_overflow_and_missing_input_validation() {
    use std::process::Command;

    let dir = temp_dir("gapclose_cli_checks");
    let n12_fa = dir.join("n12.fa");
    let nogap_fa = dir.join("nogap.fa");
    let empty_sam = dir.join("empty.sam");
    let missing_bam = dir.join("does_not_exist.bam");
    let out_fa = dir.join("out.fa");

    let n12_contigs = vec![Contig {
        name: "n12".into(),
        desc: String::new(),
        seq: b"NNNNNNNNNNNN".to_vec(),
    }];
    let nogap_contigs = vec![Contig {
        name: "c1".into(),
        desc: String::new(),
        seq: b"ACGTACGT".to_vec(),
    }];
    write_fasta(&n12_fa, &n12_contigs).unwrap();
    write_fasta(&nogap_fa, &nogap_contigs).unwrap();
    write_sam(&empty_sam, &n12_contigs, &[]);

    // Library API handles usize::MAX flank without arithmetic overflow or slice panic.
    let huge_flank_cfg = GapCloseConfig {
        flank: usize::MAX,
        quiet: true,
        ..Default::default()
    };
    let (closed, _, _) =
        close_gaps(&n12_contigs, &empty_sam, Some(AlignFormat::Sam), None, &huge_flank_cfg)
            .unwrap();
    assert_eq!(closed[0].seq, b"NNNNNNNNNNNN");

    // Library API rejects missing alignment input even when there are no N-gaps.
    let err = close_gaps(
        &nogap_contigs,
        &missing_bam,
        Some(AlignFormat::Bam),
        None,
        &GapCloseConfig {
            quiet: true,
            ..Default::default()
        },
    )
    .unwrap_err();
    assert_eq!(err.kind(), std::io::ErrorKind::NotFound);

    let bin = env!("CARGO_BIN_EXE_hyb-asm-rs");

    // CLI rejects out-of-range --flank with exit code 2 (never panics).
    let status = Command::new(bin)
        .args([
            "gapclose",
            "--draft",
            n12_fa.to_str().unwrap(),
            "--sam",
            empty_sam.to_str().unwrap(),
            "--flank",
            "18446744073709551615",
            "-o",
            out_fa.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert_eq!(status.status.code(), Some(2));
    assert!(!out_fa.exists());

    // CLI rejects missing --bam even on a gap-free draft with exit code 1 and writes no output.
    let status = Command::new(bin)
        .args([
            "gapclose",
            "--draft",
            nogap_fa.to_str().unwrap(),
            "--bam",
            missing_bam.to_str().unwrap(),
            "-o",
            out_fa.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert_eq!(status.status.code(), Some(1));
    assert!(!out_fa.exists());

    // CLI polish rejects nonfinite numeric option with exit code 2.
    let status = Command::new(bin)
        .args([
            "polish",
            "--draft",
            nogap_fa.to_str().unwrap(),
            "--sam",
            empty_sam.to_str().unwrap(),
            "--min-depth",
            "inf",
            "-o",
            out_fa.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert_eq!(status.status.code(), Some(2));
    assert!(!out_fa.exists());

    let _ = std::fs::remove_dir_all(&dir);
}
