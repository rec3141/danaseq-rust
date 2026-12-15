use std::fs;
use std::path::PathBuf;

use lr_polish_rs::bam::{encode_bam_bytes, parse_sam_cigar, BaiIndex};
use lr_polish_rs::fasta::Contig;
use lr_polish_rs::polish::{polish_assembly, AlignInput, PolishConfig, PolishMode};
use lr_polish_rs::zlib::compress_bgzf;

struct Lcg(u64);
impl Lcg {
    fn new(seed: u64) -> Self {
        Self(seed)
    }
    fn next_u64(&mut self) -> u64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        self.0
    }
    fn next_base(&mut self) -> u8 {
        b"ACGT"[(self.next_u64() >> 62) as usize]
    }
}

fn random_dna(len: usize, seed: u64) -> Vec<u8> {
    let mut rng = Lcg::new(seed);
    (0..len).map(|_| rng.next_base()).collect()
}

fn mutate_base(b: u8) -> u8 {
    match b {
        b'A' => b'G',
        b'C' => b'T',
        b'G' => b'A',
        _ => b'C',
    }
}

fn temp_path(tag: &str) -> PathBuf {
    std::env::temp_dir().join(format!(
        "lr_polish_rs_int_{}_{}",
        std::process::id(),
        tag
    ))
}

fn encode_bam_nibble(b: u8) -> u8 {
    match b.to_ascii_uppercase() {
        b'=' => 0,
        b'A' => 1,
        b'C' => 2,
        b'M' => 3,
        b'G' => 4,
        b'R' => 5,
        b'S' => 6,
        b'V' => 7,
        b'T' => 8,
        b'W' => 9,
        b'Y' => 10,
        b'H' => 11,
        b'K' => 12,
        b'D' => 13,
        b'B' => 14,
        _ => 15,
    }
}

fn append_bam_record(
    raw: &mut Vec<u8>,
    qname: &str,
    ref_id: i32,
    pos: i32,
    mapq: u8,
    flag: u16,
    cigar_str: &str,
    seq: &[u8],
    qual_opt: Option<&[u8]>,
) {
    let mut cigar_buf = Vec::new();
    if cigar_str != "*" {
        parse_sam_cigar(cigar_str, &mut cigar_buf).unwrap();
    }
    let l_read_name = qname.len() + 1;
    let l_seq = seq.len();
    let seq_bytes = (l_seq + 1) / 2;
    let block_size = 32 + l_read_name + cigar_buf.len() * 4 + seq_bytes + l_seq;

    raw.extend_from_slice(&(block_size as u32).to_le_bytes());
    raw.extend_from_slice(&ref_id.to_le_bytes());
    raw.extend_from_slice(&pos.to_le_bytes());
    raw.push(l_read_name as u8);
    raw.push(mapq);
    raw.extend_from_slice(&0u16.to_le_bytes());
    raw.extend_from_slice(&(cigar_buf.len() as u16).to_le_bytes());
    raw.extend_from_slice(&flag.to_le_bytes());
    raw.extend_from_slice(&(l_seq as u32).to_le_bytes());
    raw.extend_from_slice(&(-1i32).to_le_bytes());
    raw.extend_from_slice(&(-1i32).to_le_bytes());
    raw.extend_from_slice(&0i32.to_le_bytes());
    raw.extend_from_slice(qname.as_bytes());
    raw.push(0);
    for &c in &cigar_buf {
        raw.extend_from_slice(&c.to_le_bytes());
    }
    for pair in seq.chunks(2) {
        let hi = encode_bam_nibble(pair[0]);
        let lo = if pair.len() > 1 {
            encode_bam_nibble(pair[1])
        } else {
            0
        };
        raw.push((hi << 4) | lo);
    }
    if let Some(q) = qual_opt {
        raw.extend_from_slice(q);
    } else {
        raw.resize(raw.len() + l_seq, 0xFF);
    }
}

/// Writes a minimal valid BAI index with one bin chunk per populated reference sequence.
fn build_bai_bytes(ref_voffsets: &[Option<(u64, u64)>]) -> Vec<u8> {
    let mut out = Vec::new();
    out.extend_from_slice(b"BAI\x01");
    out.extend_from_slice(&(ref_voffsets.len() as u32).to_le_bytes());
    for &opt in ref_voffsets {
        if let Some((beg, end)) = opt {
            out.extend_from_slice(&1u32.to_le_bytes()); // n_bin = 1
            out.extend_from_slice(&4680u32.to_le_bytes()); // bin_id
            out.extend_from_slice(&1u32.to_le_bytes()); // n_chunk = 1
            out.extend_from_slice(&beg.to_le_bytes());
            out.extend_from_slice(&end.to_le_bytes());
            out.extend_from_slice(&0u32.to_le_bytes()); // n_intv = 0
        } else {
            out.extend_from_slice(&0u32.to_le_bytes()); // n_bin = 0
            out.extend_from_slice(&0u32.to_le_bytes()); // n_intv = 0
        }
    }
    out
}

#[test]
fn test_large_window_above_65536_insertion_positions() {
    // 72 kb draft with missing insertions both before (<65536) and after (>65536) the u16 boundary.
    let draft = random_dna(72_000, 1701);
    let ins_early_pos = 1_500usize;
    let ins_late_pos = 67_500usize;
    let ins_early_seq = b"ACGTAC";
    let ins_late_seq = b"TGCAAT";
    let snp_late_pos = 69_000usize;

    // Construct expected polished truth from draft edits.
    let mut truth = Vec::with_capacity(draft.len() + ins_early_seq.len() + ins_late_seq.len());
    for (i, &b) in draft.iter().enumerate() {
        if i == snp_late_pos {
            truth.push(mutate_base(b));
        } else {
            truth.push(b);
        }
        if i == ins_early_pos {
            truth.extend_from_slice(ins_early_seq);
        }
        if i == ins_late_pos {
            truth.extend_from_slice(ins_late_seq);
        }
    }

    // Build tiled reads covering the entire 72 kb draft, carrying the early and late insertions.
    let mut sam = format!("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:big\tLN:{}\n", draft.len());
    let mut r_id = 0usize;
    let tile_len = 4_000usize;
    let tile_step = 2_000usize;
    let mut pos = 0usize;
    while pos < draft.len() {
        let end = (pos + tile_len).min(draft.len());
        let span = end - pos;
        let mut rseq = Vec::with_capacity(span + 16);
        let mut cigar = String::new();
        let mut m_run = 0usize;

        for p in pos..end {
            let b = if p == snp_late_pos {
                mutate_base(draft[p])
            } else {
                draft[p]
            };
            rseq.push(b);
            m_run += 1;

            if p == ins_early_pos && p + 1 < end {
                cigar.push_str(&format!("{}M{}I", m_run, ins_early_seq.len()));
                rseq.extend_from_slice(ins_early_seq);
                m_run = 0;
            } else if p == ins_late_pos && p + 1 < end {
                cigar.push_str(&format!("{}M{}I", m_run, ins_late_seq.len()));
                rseq.extend_from_slice(ins_late_seq);
                m_run = 0;
            }
        }
        if m_run > 0 {
            cigar.push_str(&format!("{}M", m_run));
        }

        let seq_str = String::from_utf8(rseq).unwrap();
        for _ in 0..6 {
            sam.push_str(&format!(
                "r_{r_id}\t0\tbig\t{}\t60\t{cigar}\t*\t0\t0\t{seq_str}\t*\n",
                pos + 1
            ));
            r_id += 1;
        }
        if end == draft.len() {
            break;
        }
        pos += tile_step;
    }

    let sam_path = temp_path("big_win.sam");
    fs::write(&sam_path, sam).unwrap();
    let drafts = vec![Contig {
        name: "big".to_string(),
        desc: None,
        seq: draft,
    }];

    let cfg_500 = PolishConfig {
        mode: PolishMode::Pileup,
        window: 500,
        threads: 2,
        ..Default::default()
    };
    let cfg_80k = PolishConfig {
        mode: PolishMode::Pileup,
        window: 80_000,
        threads: 2,
        ..Default::default()
    };

    let (pol_500, st_500) = polish_assembly(&drafts, AlignInput::Sam(&sam_path), &cfg_500).unwrap();
    let (pol_80k, st_80k) = polish_assembly(&drafts, AlignInput::Sam(&sam_path), &cfg_80k).unwrap();
    let _ = fs::remove_file(&sam_path);

    assert_eq!(pol_500[0].seq, truth);
    assert_eq!(pol_80k[0].seq, truth);
    assert_eq!(st_500.total_ins_events_fixed, 2);
    assert_eq!(st_80k.total_ins_events_fixed, 2);
    assert_eq!(st_80k.total_snps_fixed, 1);
}

#[test]
fn test_mislabeled_so_coordinate_unsorted_sam_and_bam_fallback() {
    // Two contigs (40 kb and 10 kb) with shuffled positions and interleaved contigs,
    // whose headers erroneously declare SO:coordinate.
    let truth1 = random_dna(40_000, 1801);
    let truth2 = random_dna(10_000, 1802);

    let mut draft1 = truth1.clone();
    let mut draft2 = truth2.clone();
    for p in (250..39_750).step_by(1_000) {
        draft1[p] = mutate_base(draft1[p]);
    }
    for p in (250..9_750).step_by(1_000) {
        draft2[p] = mutate_base(draft2[p]);
    }

    // Generate tiled reads across both contigs, then shuffle deterministically so:
    // - late positions on ctg1 (> FLUSH_BATCH windows) appear before early positions,
    // - ctg1 and ctg2 records are interleaved,
    // - an unmapped record appears in the middle.
    struct Rec {
        qname: String,
        ref_idx: usize,
        pos: usize,
        seq: Vec<u8>,
        cigar: String,
    }
    let mut recs = Vec::new();
    let mut idx = 0usize;
    for (ref_idx, truth) in [(0usize, &truth1), (1usize, &truth2)] {
        let mut pos = 0usize;
        while pos < truth.len() {
            let end = (pos + 2_000).min(truth.len());
            let slice = truth[pos..end].to_vec();
            let cigar = format!("{}M", slice.len());
            for _ in 0..5 {
                recs.push(Rec {
                    qname: format!("rd_{idx}"),
                    ref_idx,
                    pos,
                    seq: slice.clone(),
                    cigar: cigar.clone(),
                });
                idx += 1;
            }
            if end == truth.len() {
                break;
            }
            pos += 1_000;
        }
    }

    // Deterministic Fisher-Yates shuffle.
    let mut rng = Lcg::new(1803);
    for i in (1..recs.len()).rev() {
        let j = (rng.next_u64() as usize) % (i + 1);
        recs.swap(i, j);
    }

    let ref_names = ["ctg1", "ctg2"];
    let mut mis_sam = format!(
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:ctg1\tLN:{}\n@SQ\tSN:ctg2\tLN:{}\n",
        draft1.len(),
        draft2.len()
    );
    let mut uns_sam = format!(
        "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:ctg1\tLN:{}\n@SQ\tSN:ctg2\tLN:{}\n",
        draft1.len(),
        draft2.len()
    );
    for (k, r) in recs.iter().enumerate() {
        if k == recs.len() / 2 {
            // Unmapped record in the middle of the mislabeled stream.
            mis_sam.push_str("unmap_mid\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\t*\n");
            uns_sam.push_str("unmap_mid\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\t*\n");
        }
        let line = format!(
            "{}\t0\t{}\t{}\t60\t{}\t*\t0\t0\t{}\t*\n",
            r.qname,
            ref_names[r.ref_idx],
            r.pos + 1,
            r.cigar,
            String::from_utf8(r.seq.clone()).unwrap()
        );
        mis_sam.push_str(&line);
        uns_sam.push_str(&line);
    }

    let mis_sam_path = temp_path("mislabeled.sam");
    let uns_sam_path = temp_path("unsorted.sam");
    fs::write(&mis_sam_path, mis_sam).unwrap();
    fs::write(&uns_sam_path, uns_sam).unwrap();

    // Also encode a mislabeled SO:coordinate BAM with the same shuffled records.
    let bam_recs: Vec<(&str, usize, usize, u8, u16, &str, &[u8], Option<&[u8]>)> = recs
        .iter()
        .map(|r| {
            (
                r.qname.as_str(),
                r.ref_idx,
                r.pos,
                60u8,
                0u16,
                r.cigar.as_str(),
                r.seq.as_slice(),
                None,
            )
        })
        .collect();
    let mis_bam_bytes = encode_bam_bytes(
        &[("ctg1", draft1.len()), ("ctg2", draft2.len())],
        true,
        &bam_recs,
    )
    .unwrap();
    let mis_bam_path = temp_path("mislabeled.bam");
    fs::write(&mis_bam_path, mis_bam_bytes).unwrap();

    let drafts = vec![
        Contig {
            name: "ctg1".to_string(),
            desc: None,
            seq: draft1,
        },
        Contig {
            name: "ctg2".to_string(),
            desc: None,
            seq: draft2,
        },
    ];
    let cfg = PolishConfig {
        mode: PolishMode::Auto,
        window: 500,
        threads: 2,
        ..Default::default()
    };

    let (pol_mis_sam, st_mis_sam) =
        polish_assembly(&drafts, AlignInput::Sam(&mis_sam_path), &cfg).unwrap();
    let (pol_uns_sam, st_uns_sam) =
        polish_assembly(&drafts, AlignInput::Sam(&uns_sam_path), &cfg).unwrap();
    let (pol_mis_bam, st_mis_bam) =
        polish_assembly(&drafts, AlignInput::Bam(&mis_bam_path), &cfg).unwrap();

    let _ = fs::remove_file(&mis_sam_path);
    let _ = fs::remove_file(&uns_sam_path);
    let _ = fs::remove_file(&mis_bam_path);

    assert_eq!(pol_mis_sam[0].seq, truth1);
    assert_eq!(pol_mis_sam[1].seq, truth2);
    assert_eq!(pol_mis_sam[0].seq, pol_uns_sam[0].seq);
    assert_eq!(pol_mis_sam[1].seq, pol_uns_sam[1].seq);
    assert_eq!(pol_mis_bam[0].seq, truth1);
    assert_eq!(pol_mis_bam[1].seq, truth2);
    assert_eq!(st_mis_sam.total_snps_fixed, st_uns_sam.total_snps_fixed);
    assert_eq!(st_mis_bam.total_snps_fixed, st_uns_sam.total_snps_fixed);
}

#[test]
fn test_streaming_flush_batch_and_realistic_tiled_alignments() {
    // 40 kb contig (80 windows of 500 bp > FLUSH_BATCH = 64) polished from staggered tiled reads
    // with leading/trailing soft clips, reverse-strand flags (0x10), and filtered records.
    let truth = random_dna(40_000, 1901);
    let mut draft = truth.clone();
    let mut expected_snps = 0u64;
    for p in (300..39_700).step_by(800) {
        draft[p] = mutate_base(draft[p]);
        expected_snps += 1;
    }

    let mut sam = format!(
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:long_ctg\tLN:{}\n",
        draft.len()
    );
    let mut rid = 0usize;
    let mut pos = 0usize;
    while pos < truth.len() {
        let end = (pos + 2_000).min(truth.len());
        let core = &truth[pos..end];
        for rep in 0..6 {
            let lead_clip = 30 + (rep % 3) * 15;
            let trail_clip = 25 + (rep % 2) * 20;
            let mut full_seq = vec![b'C'; lead_clip];
            full_seq.extend_from_slice(core);
            full_seq.extend(std::iter::repeat_n(b'G', trail_clip));
            let cigar = format!("{}S{}M{}S", lead_clip, core.len(), trail_clip);
            let flag = if rep % 2 == 1 { 16 } else { 0 };
            let qual = "I".repeat(full_seq.len());
            sam.push_str(&format!(
                "tile_{rid}\t{flag}\tlong_ctg\t{}\t60\t{cigar}\t*\t0\t0\t{}\t{qual}\n",
                pos + 1,
                String::from_utf8(full_seq).unwrap()
            ));
            rid += 1;
        }
        // Inject supplementary (0x800), secondary (0x100), and low-MAPQ decoy records at select offsets.
        if pos % 8_000 == 0 {
            let bogus = "A".repeat(core.len());
            let cigar = format!("{}M", core.len());
            sam.push_str(&format!(
                "supp_{rid}\t2048\tlong_ctg\t{}\t60\t{cigar}\t*\t0\t0\t{bogus}\t*\n",
                pos + 1
            ));
            sam.push_str(&format!(
                "sec_{rid}\t256\tlong_ctg\t{}\t60\t{cigar}\t*\t0\t0\t{bogus}\t*\n",
                pos + 1
            ));
            sam.push_str(&format!(
                "lowq_{rid}\t0\tlong_ctg\t{}\t5\t{cigar}\t*\t0\t0\t{bogus}\t*\n",
                pos + 1
            ));
        }
        if end == truth.len() {
            break;
        }
        pos += 1_000;
    }

    let sam_path = temp_path("tiled_flush.sam");
    fs::write(&sam_path, sam).unwrap();
    let drafts = vec![Contig {
        name: "long_ctg".to_string(),
        desc: None,
        seq: draft,
    }];
    let cfg = PolishConfig {
        mode: PolishMode::Auto,
        window: 500,
        overlap: 50,
        min_mapq: 10,
        threads: 2,
        ..Default::default()
    };
    let (pol, stats) = polish_assembly(&drafts, AlignInput::Sam(&sam_path), &cfg).unwrap();
    let _ = fs::remove_file(&sam_path);

    assert_eq!(pol[0].seq, truth);
    assert_eq!(stats.total_snps_fixed, expected_snps);
    assert_eq!(stats.reads_filtered, 15);
    assert!(stats.total_windows >= 80);
}

#[test]
fn test_bai_indexed_bam_and_reads_filtered_parity() {
    // Decoy ref 0 (non-target, 200 alignments) + target ref 1 (36 kb = 72 windows > FLUSH_BATCH = 64).
    // Verifies BAI seek path (target_refs[0] > 0), batched flush inside BAI path, and exact
    // reads_accepted / reads_filtered parity across BAI BAM, non-BAI BAM, sorted SAM, and unsorted SAM.
    let decoy_len = 5_000usize;
    let truth1 = random_dna(36_000, 2001);
    let mut draft1 = truth1.clone();
    let mut expected_snps = 0u64;
    for p in (400..35_600).step_by(900) {
        draft1[p] = mutate_base(draft1[p]);
        expected_snps += 1;
    }

    // Build raw BAM header + ref 0 records as BGZF block group 0.
    let mut part0_raw = Vec::new();
    part0_raw.extend_from_slice(b"BAM\x01");
    let sam_hdr_sorted = format!(
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:decoy0\tLN:{decoy_len}\n@SQ\tSN:target1\tLN:{}\n",
        draft1.len()
    );
    let sam_hdr_unsorted = format!(
        "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:decoy0\tLN:{decoy_len}\n@SQ\tSN:target1\tLN:{}\n",
        draft1.len()
    );
    part0_raw.extend_from_slice(&(sam_hdr_sorted.len() as u32).to_le_bytes());
    part0_raw.extend_from_slice(sam_hdr_sorted.as_bytes());
    part0_raw.extend_from_slice(&2u32.to_le_bytes());
    for (name, len) in [("decoy0", decoy_len), ("target1", draft1.len())] {
        part0_raw.extend_from_slice(&((name.len() + 1) as u32).to_le_bytes());
        part0_raw.extend_from_slice(name.as_bytes());
        part0_raw.push(0);
        part0_raw.extend_from_slice(&(len as u32).to_le_bytes());
    }
    let ref0_start_uoff = part0_raw.len() as u64;

    let mut sam_body = String::new();
    let decoy_seq = vec![b'A'; 500];
    let decoy_str = String::from_utf8(decoy_seq.clone()).unwrap();
    for i in 0..200usize {
        let pos = (i * 20) % 4_500;
        let mapq = if i % 5 == 0 { 3u8 } else { 60u8 };
        let qn = format!("decoy_r{i}");
        append_bam_record(&mut part0_raw, &qn, 0, pos as i32, mapq, 0, "500M", &decoy_seq, None);
        sam_body.push_str(&format!(
            "{qn}\t0\tdecoy0\t{}\t{mapq}\t500M\t*\t0\t0\t{decoy_str}\t*\n",
            pos + 1
        ));
    }

    // Build ref 1 records (including 4 target-contig filtered records) as BGZF block group 1.
    let mut part1_raw = Vec::new();
    let mut pos = 0usize;
    let mut rid = 0usize;
    while pos < truth1.len() {
        let end = (pos + 2_000).min(truth1.len());
        let slice = &truth1[pos..end];
        let cigar = format!("{}M", slice.len());
        let slice_str = String::from_utf8(slice.to_vec()).unwrap();
        for rep in 0..5 {
            let flag = if rep % 2 == 1 { 16u16 } else { 0u16 };
            let qn = format!("t1_{rid}");
            append_bam_record(&mut part1_raw, &qn, 1, pos as i32, 60, flag, &cigar, slice, None);
            sam_body.push_str(&format!(
                "{qn}\t{flag}\ttarget1\t{}\t60\t{cigar}\t*\t0\t0\t{slice_str}\t*\n",
                pos + 1
            ));
            rid += 1;
        }
        if pos == 0 || pos == 12_000 || pos == 24_000 || pos == 34_000 {
            let qn = format!("t1_lowq_{pos}");
            let bogus = vec![b'T'; 500];
            let bogus_str = String::from_utf8(bogus.clone()).unwrap();
            append_bam_record(&mut part1_raw, &qn, 1, pos as i32, 4, 0, "500M", &bogus, None);
            sam_body.push_str(&format!(
                "{qn}\t0\ttarget1\t{}\t4\t500M\t*\t0\t0\t{bogus_str}\t*\n",
                pos + 1
            ));
        }
        if end == truth1.len() {
            break;
        }
        pos += 1_000;
    }
    // Add a trailing unmapped record with no coordinates.
    append_bam_record(&mut part1_raw, "unmap_tail", -1, -1, 0, 4, "*", b"ACGT", None);
    sam_body.push_str("unmap_tail\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\t*\n");

    let part0_bgzf = compress_bgzf(&part0_raw).unwrap();
    let part1_bgzf = compress_bgzf(&part1_raw).unwrap();
    // Strip the 28-byte EOF block from part0 so part1 begins at an exact BGZF block boundary.
    let part1_coff = (part0_bgzf.len() - 28) as u64;
    let mut full_bam = Vec::with_capacity(part0_bgzf.len() - 28 + part1_bgzf.len());
    full_bam.extend_from_slice(&part0_bgzf[..part0_bgzf.len() - 28]);
    full_bam.extend_from_slice(&part1_bgzf);
    let end_voff = ((full_bam.len() - 28) as u64) << 16;

    let ref1_voff = part1_coff << 16;
    let bai_bytes = build_bai_bytes(&[
        Some((ref0_start_uoff, ref1_voff)),
        Some((ref1_voff, end_voff)),
    ]);

    let bam_bai_path = temp_path("parity_bai.bam");
    let bai_path = PathBuf::from(format!("{}.bai", bam_bai_path.display()));
    let bam_nobai_path = temp_path("parity_nobai.bam");
    let sam_sorted_path = temp_path("parity_sorted.sam");
    let sam_unsorted_path = temp_path("parity_unsorted.sam");

    fs::write(&bam_bai_path, &full_bam).unwrap();
    fs::write(&bai_path, &bai_bytes).unwrap();
    fs::write(&bam_nobai_path, &full_bam).unwrap();
    fs::write(&sam_sorted_path, format!("{sam_hdr_sorted}{sam_body}")).unwrap();
    fs::write(&sam_unsorted_path, format!("{sam_hdr_unsorted}{sam_body}")).unwrap();

    // Confirm BaiIndex loads and points ref 1 to the exact BGZF block boundary.
    let loaded_bai = BaiIndex::load_for_bam(&bam_bai_path).expect("BAI must parse");
    assert_eq!(loaded_bai.ref_min_voffset[1], Some(ref1_voff));

    let drafts = vec![Contig {
        name: "target1".to_string(),
        desc: None,
        seq: draft1,
    }];
    let cfg = PolishConfig {
        mode: PolishMode::Auto,
        window: 500,
        overlap: 50,
        min_mapq: 10,
        threads: 2,
        ..Default::default()
    };

    let (pol_bai, st_bai) = polish_assembly(&drafts, AlignInput::Bam(&bam_bai_path), &cfg).unwrap();
    let (pol_nobai, st_nobai) =
        polish_assembly(&drafts, AlignInput::Bam(&bam_nobai_path), &cfg).unwrap();
    let (pol_ssam, st_ssam) =
        polish_assembly(&drafts, AlignInput::Sam(&sam_sorted_path), &cfg).unwrap();
    let (pol_usam, st_usam) =
        polish_assembly(&drafts, AlignInput::Sam(&sam_unsorted_path), &cfg).unwrap();

    let _ = fs::remove_file(&bam_bai_path);
    let _ = fs::remove_file(&bai_path);
    let _ = fs::remove_file(&bam_nobai_path);
    let _ = fs::remove_file(&sam_sorted_path);
    let _ = fs::remove_file(&sam_unsorted_path);

    // Exact sequence parity and truth recovery across all 4 input paths.
    assert_eq!(pol_bai[0].seq, truth1);
    assert_eq!(pol_nobai[0].seq, truth1);
    assert_eq!(pol_ssam[0].seq, truth1);
    assert_eq!(pol_usam[0].seq, truth1);

    // Exact reads_accepted and reads_filtered parity (4 target-contig low-MAPQ reads, 0 decoy reads).
    assert_eq!(st_bai.total_snps_fixed, expected_snps);
    assert_eq!(st_bai.reads_filtered, 4);
    assert_eq!(st_nobai.reads_filtered, 4);
    assert_eq!(st_ssam.reads_filtered, 4);
    assert_eq!(st_usam.reads_filtered, 4);
    assert_eq!(st_bai.reads_accepted, st_nobai.reads_accepted);
    assert_eq!(st_bai.reads_accepted, st_ssam.reads_accepted);
    assert_eq!(st_bai.reads_accepted, st_usam.reads_accepted);
}

#[test]
fn test_nonseekable_piped_sam_out_of_order_preserves_reads() {
    use std::io::Write;
    use std::process::{Command, Stdio};

    let draft_path = temp_path("pipe_draft.fa");
    let sam_path = temp_path("pipe_input.sam");
    let file_out = temp_path("pipe_file_out.fa");
    let file_stats = temp_path("pipe_file_stats.json");
    let pipe_out = temp_path("pipe_stdin_out.fa");
    let pipe_stats = temp_path("pipe_stdin_stats.json");

    fs::write(&draft_path, ">x\nAAAAA\n").unwrap();
    let sam_text = concat!(
        "@HD\tVN:1.6\tSO:coordinate\n",
        "@SQ\tSN:x\tLN:5\n",
        "r1\t0\tx\t2\t60\t4M\t*\t0\t0\tCCCC\tIIII\n",
        "r2\t0\tx\t1\t60\t5M\t*\t0\t0\tACCCC\tIIIII\n",
    );
    fs::write(&sam_path, sam_text).unwrap();

    let bin = env!("CARGO_BIN_EXE_lr-polish-rs");

    let status_file = Command::new(bin)
        .args([
            "--draft",
            draft_path.to_str().unwrap(),
            "--sam",
            sam_path.to_str().unwrap(),
            "--min-cov",
            "2",
            "-o",
            file_out.to_str().unwrap(),
            "--stats",
            file_stats.to_str().unwrap(),
        ])
        .output()
        .expect("run lr-polish-rs on regular SAM");
    assert!(
        status_file.status.success(),
        "regular file run failed: {}",
        String::from_utf8_lossy(&status_file.stderr)
    );

    let mut child = Command::new(bin)
        .args([
            "--draft",
            draft_path.to_str().unwrap(),
            "--sam",
            "/dev/stdin",
            "--min-cov",
            "2",
            "-o",
            pipe_out.to_str().unwrap(),
            "--stats",
            pipe_stats.to_str().unwrap(),
        ])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("spawn lr-polish-rs with piped SAM");
    child
        .stdin
        .take()
        .unwrap()
        .write_all(sam_text.as_bytes())
        .unwrap();
    let out_pipe = child.wait_with_output().unwrap();
    assert!(
        out_pipe.status.success(),
        "piped SAM run failed: {}",
        String::from_utf8_lossy(&out_pipe.stderr)
    );

    let file_fa = fs::read_to_string(&file_out).unwrap();
    let pipe_fa = fs::read_to_string(&pipe_out).unwrap();
    let file_js = fs::read_to_string(&file_stats).unwrap();
    let pipe_js = fs::read_to_string(&pipe_stats).unwrap();

    assert_eq!(pipe_fa, file_fa);
    assert!(
        pipe_js.contains("\"reads_accepted\": 2"),
        "expected 2 accepted reads from piped SAM, got: {pipe_js}"
    );
    assert!(file_js.contains("\"reads_accepted\": 2"));

    let _ = fs::remove_file(&draft_path);
    let _ = fs::remove_file(&sam_path);
    let _ = fs::remove_file(&file_out);
    let _ = fs::remove_file(&file_stats);
    let _ = fs::remove_file(&pipe_out);
    let _ = fs::remove_file(&pipe_stats);
}

#[test]
fn test_indexed_bam_detects_interleaved_unplaced_and_mismatched_bai() {
    let mut raw_interleaved = Vec::new();
    raw_interleaved.extend_from_slice(b"BAM\x01");
    let hdr = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:y\tLN:5\n@SQ\tSN:x\tLN:5\n";
    raw_interleaved.extend_from_slice(&(hdr.len() as u32).to_le_bytes());
    raw_interleaved.extend_from_slice(hdr.as_bytes());
    raw_interleaved.extend_from_slice(&2u32.to_le_bytes());
    for name in ["y", "x"] {
        raw_interleaved.extend_from_slice(&((name.len() + 1) as u32).to_le_bytes());
        raw_interleaved.extend_from_slice(name.as_bytes());
        raw_interleaved.push(0);
        raw_interleaved.extend_from_slice(&5u32.to_le_bytes());
    }
    let first_rec_off = raw_interleaved.len() as u64;
    append_bam_record(&mut raw_interleaved, "r0", 1, 0, 60, 0, "5M", b"CCCCC", None);
    append_bam_record(&mut raw_interleaved, "un", -1, -1, 0, 4, "*", b"AAAAA", None);
    append_bam_record(&mut raw_interleaved, "r1", 1, 0, 60, 0, "5M", b"CCCCC", None);
    let end_interleaved = raw_interleaved.len() as u64;
    let interleaved_bam_bytes = compress_bgzf(&raw_interleaved).unwrap();

    let mut raw_sorted = Vec::new();
    raw_sorted.extend_from_slice(&raw_interleaved[..first_rec_off as usize]);
    append_bam_record(&mut raw_sorted, "s0", 1, 0, 60, 0, "5M", b"CCCCC", None);
    append_bam_record(&mut raw_sorted, "s1", 1, 0, 60, 0, "5M", b"CCCCC", None);
    let sorted_bam_bytes = compress_bgzf(&raw_sorted).unwrap();

    let indexed_bam = temp_path("interleaved_indexed.bam");
    let indexed_bai = PathBuf::from(format!("{}.bai", indexed_bam.display()));
    let short_bam = temp_path("sorted_short_bai.bam");
    let short_bai = PathBuf::from(format!("{}.bai", short_bam.display()));

    fs::write(&indexed_bam, &interleaved_bam_bytes).unwrap();
    fs::write(
        &indexed_bai,
        build_bai_bytes(&[None, Some((first_rec_off, end_interleaved))]),
    )
    .unwrap();
    fs::write(&short_bam, &sorted_bam_bytes).unwrap();
    // Incompatible 1-reference BAI for a 2-reference BAM.
    fs::write(&short_bai, build_bai_bytes(&[None])).unwrap();

    let drafts = vec![Contig {
        name: "x".to_string(),
        desc: None,
        seq: b"AAAAA".to_vec(),
    }];
    let cfg = PolishConfig {
        mode: PolishMode::Pileup,
        min_cov: 2,
        threads: 1,
        ..Default::default()
    };

    let (pol_idx, st_idx) = polish_assembly(&drafts, AlignInput::Bam(&indexed_bam), &cfg).unwrap();
    let (pol_short, st_short) =
        polish_assembly(&drafts, AlignInput::Bam(&short_bam), &cfg).unwrap();

    let _ = fs::remove_file(&indexed_bam);
    let _ = fs::remove_file(&indexed_bai);
    let _ = fs::remove_file(&short_bam);
    let _ = fs::remove_file(&short_bai);

    assert_eq!(st_idx.reads_accepted, 2);
    assert_eq!(pol_idx[0].seq, b"CCCCC");
    assert_eq!(st_short.reads_accepted, 2);
    assert_eq!(pol_short[0].seq, b"CCCCC");
}

#[test]
fn test_cli_rejects_overlapping_output_and_stats_before_creating_files() {
    use std::process::Command;

    let draft_path = temp_path("overlap_draft.fa");
    let sam_path = temp_path("overlap_input.sam");
    let collision_path = temp_path("overlap_collision.fa");
    let _ = fs::remove_file(&collision_path);

    fs::write(&draft_path, ">x\nAAAAA\n").unwrap();
    fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:x\tLN:5\nr1\t0\tx\t1\t60\t5M\t*\t0\t0\tCCCCC\tIIIII\n",
    )
    .unwrap();

    let bin = env!("CARGO_BIN_EXE_lr-polish-rs");
    let parent = collision_path.parent().unwrap();
    let fname = collision_path.file_name().unwrap().to_str().unwrap();
    let alias = parent.join(".").join(fname);

    let out = Command::new(bin)
        .args([
            "--draft",
            draft_path.to_str().unwrap(),
            "--sam",
            sam_path.to_str().unwrap(),
            "-o",
            collision_path.to_str().unwrap(),
            "--stats",
            alias.to_str().unwrap(),
        ])
        .output()
        .expect("run lr-polish-rs with overlapping outputs");

    assert!(!out.status.success(), "overlapping outputs must fail");
    assert!(
        !collision_path.exists(),
        "overlapping outputs must be rejected before creating files"
    );

    let _ = fs::remove_file(&draft_path);
    let _ = fs::remove_file(&sam_path);
    let _ = fs::remove_file(&collision_path);
}

#[test]
fn test_bgzf_readers_reject_corrupted_crc32_single_and_multi_thread() {
    let bam_bytes = lr_polish_rs::bam::encode_bam_bytes(
        &[("x", 5)],
        true,
        &[("r1", 0, 0, 60, 0, "5M", b"CCCCC", None)],
    )
    .unwrap();

    // Flip one bit in the first BGZF block's CRC32 trailer (8 bytes before end of block 0).
    let bsize = u16::from_le_bytes([bam_bytes[16], bam_bytes[17]]) as usize;
    let block0_len = bsize + 1;
    let mut bad_crc_bam = bam_bytes.clone();
    bad_crc_bam[block0_len - 8] ^= 0x01;

    let bad_path = temp_path("bad_crc.bam");
    fs::write(&bad_path, &bad_crc_bam).unwrap();

    let drafts = vec![Contig {
        name: "x".to_string(),
        desc: None,
        seq: b"AAAAA".to_vec(),
    }];

    for threads in [1usize, 2usize] {
        let cfg = PolishConfig {
            threads,
            ..Default::default()
        };
        let res = polish_assembly(&drafts, AlignInput::Bam(&bad_path), &cfg);
        assert!(
            res.is_err(),
            "BGZF reader with threads={threads} must reject corrupted CRC32"
        );
        let msg = res.unwrap_err().to_string();
        assert!(
            msg.contains("CRC32"),
            "expected CRC32 mismatch error, got: {msg}"
        );
    }

    let _ = fs::remove_file(&bad_path);
}
