//! Unit tests covering k-mer matching (`hdist`, `mink`, `rcomp`, `kmask`),
//! Mott quality trimming, O(1) Shannon entropy, overlap detection, gzip round-trip,
//! and header coordinate parsing.

use std::io::{ErrorKind, Read, Write};

use crate::cli::{wants_fasta_output, IoConfig, ParsedArgs};
use crate::io::{
    gunzip_bytes, header_first_token_colons, headers_look_paired, parse_illumina_coord,
    FastqReader, FastqRecord, GzipReader, GzipWriter, PairReader, ReadUnit, RefSequence,
};
use crate::kmer::{KmerIndex, KtrimMode, COMPLEMENT_BYTE};
use crate::qc::{
    find_best_overlap, ftm_new_len, revcomp_into, EntropyConfig, EntropyScratch, OverlapParams,
    QtrimMode, QualLut,
};
use crate::refs::load_references;

fn rc(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .rev()
        .map(|&b| COMPLEMENT_BYTE[b as usize])
        .collect()
}

#[test]
fn test_gzip_multimember_roundtrip() {
    let part1 = b"@r1\nACGTACGT\n+\nIIIIIIII\n";
    let part2 = b"@r2\nTGCATGCA\n+\nHHHHHHHH\n";
    let mut gz_combined = Vec::new();
    {
        let mut w = GzipWriter::new(&mut gz_combined, 4).unwrap();
        w.write_all(part1).unwrap();
        w.finish().unwrap();
    }
    {
        let mut w = GzipWriter::new(&mut gz_combined, 4).unwrap();
        w.write_all(part2).unwrap();
        w.finish().unwrap();
    }
    let decoded = gunzip_bytes(&gz_combined).unwrap();
    let mut expected = Vec::new();
    expected.extend_from_slice(part1);
    expected.extend_from_slice(part2);
    assert_eq!(decoded, expected);

    // Also test streaming reader chunk-by-chunk
    let mut reader = GzipReader::new(gz_combined.as_slice()).unwrap();
    let mut out = Vec::new();
    let mut buf = [0u8; 7];
    loop {
        let n = reader.read(&mut buf).unwrap();
        if n == 0 {
            break;
        }
        out.extend_from_slice(&buf[..n]);
    }
    assert_eq!(out, expected);
}

#[test]
fn test_builtin_references_load() {
    let refs = load_references(Some("adapters,artifacts,phix,lambda"), None).unwrap();
    assert!(refs.len() > 100);
    assert!(refs.iter().any(|r| r.name.to_ascii_lowercase().contains("phix")));
}

#[test]
fn test_kmer_index_hdist_0_1_2_and_rcomp() {
    let target = b"ACGTACGTAGCTAGCTAGCTAGCTAGCTAGC"; // 31 bp
    let refs = vec![RefSequence {
        name: "ref1".to_string(),
        seq: target.to_vec(),
    }];

    // Exact match + reverse complement
    let ix0 = KmerIndex::build(&refs, 31, 0, 0, true, KtrimMode::None);
    assert!(ix0.match_filter(target, 1).is_some());
    assert!(ix0.match_filter(&rc(target), 1).is_some());

    // 1-mismatch rejected at hdist=0, accepted at hdist=1
    let mut mut1 = target.to_vec();
    mut1[15] = if mut1[15] == b'A' { b'T' } else { b'A' };
    assert!(ix0.match_filter(&mut1, 1).is_none());
    let ix1 = KmerIndex::build(&refs, 31, 0, 1, true, KtrimMode::None);
    assert!(ix1.match_filter(&mut1, 1).is_some());
    assert!(ix1.match_filter(&rc(&mut1), 1).is_some());

    // 2-mismatch rejected at hdist=1, accepted at hdist=2 (meet-in-the-middle)
    let mut mut2 = mut1.clone();
    mut2[5] = if mut2[5] == b'C' { b'G' } else { b'C' };
    assert!(ix1.match_filter(&mut2, 1).is_none());
    let ix2 = KmerIndex::build(&refs, 31, 0, 2, true, KtrimMode::None);
    assert!(ix2.match_filter(&mut2, 1).is_some());
    assert!(ix2.match_filter(&rc(&mut2), 1).is_some());

    // rcomp=f only matches forward strand
    let ix_fwd = KmerIndex::build(&refs, 31, 0, 0, false, KtrimMode::None);
    assert!(ix_fwd.match_filter(target, 1).is_some());
    assert!(ix_fwd.match_filter(&rc(target), 1).is_none());
}

#[test]
fn test_ktrim_right_mink_and_kmask() {
    let adapter = b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCA";
    let refs = vec![RefSequence {
        name: "truseq".to_string(),
        seq: adapter.to_vec(),
    }];
    let ix = KmerIndex::build(&refs, 23, 11, 1, true, KtrimMode::Right);

    // 50 bp clean insert + 12 bp adapter tip (with 1 mismatch!) -> trimmed to 50
    let insert = b"GCTACGTAGCTGATCGTAGCTACGATCGATCGATGCTAGCTGATCGTAGC";
    let mut tip = adapter[..12].to_vec();
    tip[4] = b'T'; // 1 mismatch inside the 12 bp tip
    let mut read = insert.to_vec();
    read.extend_from_slice(&tip);
    let trim = ix.find_right_trim(&read);
    assert_eq!(trim.map(|(p, _)| p), Some(50));

    // kmask=N masks the exact 23-mer region
    let ix_mask = KmerIndex::build(&refs, 23, 0, 0, true, KtrimMode::None);
    let mut seq = insert.to_vec();
    seq.extend_from_slice(&adapter[..23]);
    let res = ix_mask.mask_kmers(&mut seq, Some(b'N'));
    assert_eq!(res.map(|(n, _)| n), Some(23));
    assert_eq!(&seq[..50], insert);
    assert!(seq[50..].iter().all(|&b| b == b'N'));
}

#[test]
fn test_mott_qtrim_maq_and_ftm() {
    let lut = QualLut::new(33);
    // 10 low-Q bases (`!` = Q0), 80 high-Q (`I` = Q40), 10 low-Q (`!` = Q0)
    let mut qual = vec![b'!'; 10];
    qual.extend(std::iter::repeat(b'I').take(80));
    qual.extend(std::iter::repeat(b'!').take(10));

    assert_eq!(lut.mott_trim_bounds(&qual, QtrimMode::Right, 10.0), (0, 90));
    assert_eq!(lut.mott_trim_bounds(&qual, QtrimMode::Left, 10.0), (10, 100));
    assert_eq!(lut.mott_trim_bounds(&qual, QtrimMode::Both, 10.0), (10, 90));

    // MAQ check: uniform Q30 (`?`) -> ~30.0
    let q30 = vec![b'?'; 100];
    assert!((lut.average_quality(&q30) - 30.0).abs() < 0.05);

    // FTM check
    assert_eq!(ftm_new_len(151, 5), 150);
    assert_eq!(ftm_new_len(150, 5), 150);
    assert_eq!(ftm_new_len(62, 5), 60);
}

#[test]
fn test_entropy_sliding_window() {
    let cfg = EntropyConfig::new(5, 50);
    let mut scratch = EntropyScratch::new(&cfg);

    let homopolymer = vec![b'A'; 150];
    assert!(scratch.average_entropy(&homopolymer, &cfg) < 0.01);

    let dinuc: Vec<u8> = b"AT".iter().copied().cycle().take(150).collect();
    assert!(scratch.average_entropy(&dinuc, &cfg) < 0.30);

    // Pseudo-random complex 150 bp sequence (LCG) should have entropy > 0.95
    let bases = [b'A', b'C', b'G', b'T'];
    let mut state = 0x1234_5678_9abc_def1u64;
    let mut complex = Vec::with_capacity(150);
    for _ in 0..150 {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        complex.push(bases[((state >> 62) & 3) as usize]);
    }
    let e = scratch.average_entropy(&complex, &cfg);
    assert!(e > 0.95, "expected high entropy > 0.95, got {e}");
}

#[test]
fn test_overlap_normal_and_readthrough() {
    // Generate a 180 bp fragment; R1 = frag[0..120], R2 = rc(frag[60..180]) -> 60 bp overlap
    let bases = [b'A', b'C', b'G', b'T'];
    let mut state = 42u64;
    let mut frag = Vec::with_capacity(180);
    for _ in 0..180 {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        frag.push(bases[((state >> 60) & 3) as usize]);
    }
    let r1 = &frag[..120];
    let r2 = rc(&frag[60..180]);
    let q = vec![b'I'; 120];
    let mut r2_rc = Vec::new();
    let mut q2_rc = Vec::new();
    revcomp_into(&r2, &q, &mut r2_rc, &mut q2_rc);

    let hit = find_best_overlap(r1, &q, &r2_rc, &q2_rc, &OverlapParams::default_merge(), true)
        .expect("expected normal overlap");
    assert_eq!(hit.insert_len, 180);
    assert_eq!(hit.overlap_len, 60);

    // Short read-through insert of 85 bp with 35 bp adapter tails
    let insert = &frag[..85];
    let mut rt_r1 = insert.to_vec();
    rt_r1.extend_from_slice(b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCACG");
    let mut rt_r2 = rc(insert);
    rt_r2.extend_from_slice(b"AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAG");
    revcomp_into(&rt_r2, &q, &mut r2_rc, &mut q2_rc);

    let rt_hit = find_best_overlap(
        &rt_r1,
        &q,
        &r2_rc,
        &q2_rc,
        &OverlapParams::tbo_default(),
        true,
    )
    .expect("expected read-through overlap");
    assert_eq!(rt_hit.insert_len, 85);
}

#[test]
fn test_header_parsing_native_and_sra() {
    let native1 = b"M03602:297:000000000-J3257:1:1101:23378:6312 1:N:0:1";
    let native2 = b"M03602:297:000000000-J3257:1:1101:23378:6312 2:N:0:1";
    assert_eq!(header_first_token_colons(native1), 6);
    assert!(headers_look_paired(native1, native2));
    let coord = parse_illumina_coord(native1).unwrap();
    assert_eq!((coord.lane, coord.tile, coord.x, coord.y), (1, 1101, 23378, 6312));

    let sra1 = b"SRR27033710.1 M03602:297:000000000-J3257:1:1101:23378:6312 length=300";
    let sra2 = b"SRR27033710.1 M03602:297:000000000-J3257:1:1101:23378:6312 length=300";
    let sra_next = b"SRR27033710.2 M03602:297:000000000-J3257:1:1101:20109:6316 length=300";
    assert_eq!(header_first_token_colons(sra1), 0);
    assert!(headers_look_paired(sra1, sra2));
    assert!(!headers_look_paired(sra1, sra_next));
    assert!(parse_illumina_coord(sra1).is_none());
}

#[test]
fn test_cli_flag_parsing() {
    let raw: Vec<String> = [
        "-Xmx4g",
        "in=stdin.fq",
        "interleaved=t",
        "out=stdout.fq",
        "ktrim=r",
        "k=23",
        "mink=11",
        "hdist=1",
        "tbo",
        "tpe",
        "ftm=5",
        "ordered",
        "--threads",
        "2",
    ]
    .iter()
    .map(|s| s.to_string())
    .collect();
    let parsed = ParsedArgs::parse(&raw).unwrap();
    assert_eq!(parsed.get(&["in"]), Some("stdin.fq"));
    assert_eq!(parsed.get_bool(&["tbo"], false).unwrap(), true);
    assert_eq!(parsed.get_bool(&["tpe"], false).unwrap(), true);
    assert_eq!(parsed.get_bool(&["interleaved"], false).unwrap(), true);
    assert_eq!(parsed.threads().unwrap(), 2);
}

#[test]
fn test_clumpify_dedup_exact_1mm_and_optical() {
    let s1 = b"GCTACGTAGCTGATCGTAGCTACGATCGATCGATGCTAGCTGATCGTAGC".to_vec();
    let mut s1_mm = s1.clone();
    s1_mm[10] = b'A'; // 1 mismatch in left half
    let q_low = vec![b'5'; s1.len()];
    let q_high = vec![b'I'; s1.len()];

    let mk = |hdr: &[u8], seq: Vec<u8>, qual: Vec<u8>| ReadUnit {
        r1: FastqRecord {
            header: hdr.to_vec(),
            seq,
            qual,
        },
        r2: None,
    };

    // Native Illumina optical dedup:
    // Read 0 & 1 are on same tile within distance 10 -> keep higher-Q read 1.
    // Read 2 is identical sequence but distance 2000 away -> kept under optical dedup!
    let units = vec![
        mk(b"M1:1:FC:1:1101:100:100", s1.clone(), q_low.clone()),
        mk(b"M1:1:FC:1:1101:105:105", s1_mm.clone(), q_high.clone()),
        mk(b"M1:1:FC:1:1101:5000:5000", s1.clone(), q_high.clone()),
    ];
    let keep_opt = crate::clumpify::deduplicate_units(&units, true, 40.0, 1, 33);
    assert_eq!(keep_opt, vec![false, true, true]);

    // Non-optical dedup removes both duplicates, keeping one high-Q representative
    let keep_seq = crate::clumpify::deduplicate_units(&units, false, 40.0, 1, 33);
    assert_eq!(keep_seq.iter().filter(|&&k| k).count(), 1);
    assert!(!keep_seq[0]);
}

#[test]
fn test_entropy_single_n_all_n_and_short_seq() {
    let cfg = EntropyConfig::new(5, 50);
    let mut scratch = EntropyScratch::new(&cfg);

    // Complex 150 bp read with 1 mid-read N behaves identically to replacing N with A
    // and stays above the 0.95 cutoff.
    let bases = [b'A', b'C', b'G', b'T'];
    let mut state = 0x1234_5678_9abc_def1u64;
    let mut seq = Vec::with_capacity(150);
    for _ in 0..150 {
        state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        seq.push(bases[((state >> 62) & 3) as usize]);
    }
    let mut with_n = seq.clone();
    with_n[75] = b'N';
    let mut with_a = seq.clone();
    with_a[75] = b'A';

    let e_n = scratch.average_entropy(&with_n, &cfg);
    let e_a = scratch.average_entropy(&with_a, &cfg);
    assert!((e_n - e_a).abs() < 1e-12, "N must map to A (got {e_n} vs {e_a})");
    assert!(e_n > 0.95, "single mid-read N must keep entropy > 0.95, got {e_n}");

    // All-N and homopolymer reads score 0.0.
    let all_n = vec![b'N'; 150];
    let all_a = vec![b'A'; 150];
    let all_g = vec![b'G'; 150];
    assert_eq!(scratch.average_entropy(&all_n, &cfg), 0.0);
    assert_eq!(scratch.average_entropy(&all_a, &cfg), 0.0);
    assert_eq!(scratch.average_entropy(&all_g, &cfg), 0.0);

    // Short sequence (< window_bases) normalizes by cfg.inv_max_entropy (not ln(total)).
    let short_seq = &seq[..30]; // 26 5-mers out of 46 window k-mers
    let e_short = scratch.average_entropy(short_seq, &cfg);
    let expected_upper = 26.0 / (cfg.window_kmers as f64) + 1e-9;
    assert!(
        e_short > 0.4 && e_short <= expected_upper,
        "short_entropy must scale by inv_max_entropy (<= {expected_upper}), got {e_short}"
    );
}

#[test]
fn test_gzip_truncated_returns_error() {
    let payload = b"@r1\nACGTACGTACGTACGTACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n"
        .repeat(20);
    let mut gz = Vec::new();
    {
        let mut w = GzipWriter::new(&mut gz, 6).unwrap();
        w.write_all(&payload).unwrap();
        w.finish().unwrap();
    }

    // Truncating trailer bytes, mid-stream, or header must return UnexpectedEof.
    for cut in [gz.len() - 1, gz.len() - 4, gz.len() - 8, gz.len() / 2, 2] {
        let mut r = GzipReader::new(&gz[..cut]).unwrap();
        let mut out = Vec::new();
        let err = r
            .read_to_end(&mut out)
            .expect_err(&format!("cut={cut} must fail"));
        assert_eq!(err.kind(), ErrorKind::UnexpectedEof, "cut={cut}: {err}");
    }

    // Multi-member stream where the second member is truncated must also fail.
    let mut multi_trunc = gz.clone();
    multi_trunc.extend_from_slice(&gz[..gz.len() - 4]);
    let mut r = GzipReader::new(multi_trunc.as_slice()).unwrap();
    let mut out = Vec::new();
    let err = r
        .read_to_end(&mut out)
        .expect_err("truncated second gzip member must fail");
    assert_eq!(err.kind(), ErrorKind::UnexpectedEof);
}

#[test]
fn test_fastq_seq_qual_length_mismatch_errors() {
    let short_qual = b"@r1\nACGTACGT\n+\nFFFF\n";
    let mut r = FastqReader::new(Box::new(&short_qual[..]));
    let err = r.next_record().expect_err("short quality must return Err");
    assert_eq!(err.kind(), ErrorKind::InvalidData);

    let long_qual = b"@r1\nACGT\n+\nFFFFFFFF\n";
    let mut r2 = FastqReader::new(Box::new(&long_qual[..]));
    let err2 = r2.next_record().expect_err("long quality must return Err");
    assert_eq!(err2.kind(), ErrorKind::InvalidData);
}

#[test]
fn test_pair_reader_unequal_r1_r2_errors() {
    let dir = std::env::temp_dir().join(format!(
        "bbduk_rs_pair_unequal_{}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();

    let one = dir.join("one.fq");
    let three = dir.join("three.fq");
    let rec = "@r1\nACGTACGT\n+\nIIIIIIII\n";
    std::fs::write(&one, rec).unwrap();
    std::fs::write(&three, rec.repeat(3)).unwrap();

    // R1 > R2
    let cfg_r1_longer = IoConfig {
        in1: Some(three.to_string_lossy().into_owned()),
        in2: Some(one.to_string_lossy().into_owned()),
        out1: None,
        out2: None,
        outm1: None,
        outm2: None,
        interleaved: None,
        zip_level: 1,
        max_reads: None,
        overwrite: true,
        qin: Some(33),
    };
    let mut pr1 = PairReader::open(&cfg_r1_longer, false).unwrap();
    assert!(pr1.next_unit().unwrap().is_some());
    let err1 = pr1.next_unit().expect_err("R1 > R2 must error");
    assert_eq!(err1.kind(), ErrorKind::UnexpectedEof);

    // R2 > R1
    let cfg_r2_longer = IoConfig {
        in1: Some(one.to_string_lossy().into_owned()),
        in2: Some(three.to_string_lossy().into_owned()),
        ..cfg_r1_longer
    };
    let mut pr2 = PairReader::open(&cfg_r2_longer, false).unwrap();
    assert!(pr2.next_unit().unwrap().is_some());
    let err2 = pr2.next_unit().expect_err("R2 > R1 must error");
    assert_eq!(err2.kind(), ErrorKind::UnexpectedEof);

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn test_ktrim_mink_ignores_internal_adapter_lmers() {
    let adapter = b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCACATCACGATCTCGTATGCCGTCTTCTGCTTG";
    let refs = vec![RefSequence {
        name: "truseq_long".to_string(),
        seq: adapter.to_vec(),
    }];
    let ix_r = KmerIndex::build(&refs, 23, 11, 1, true, KtrimMode::Right);

    let insert = b"GCTACGTAGCTGATCGTAGCTACGATCGATCGATGCTAGCTGATCGTAGCGCTACGTAGCTGATCGTAGC";
    // Internal 12-mer from adapter[25..37] at read 3' tip must NOT trigger mink trimming.
    let mut read_internal = insert.to_vec();
    read_internal.extend_from_slice(&adapter[25..37]);
    assert_eq!(
        ix_r.find_right_trim(&read_internal),
        None,
        "internal adapter L-mer must not trigger ktrim=r mink trim"
    );

    // True 12-mer adapter prefix tip adapter[0..12] MUST still trim at insert.len().
    let mut read_tip = insert.to_vec();
    read_tip.extend_from_slice(&adapter[..12]);
    assert_eq!(
        ix_r.find_right_trim(&read_tip).map(|(p, _)| p),
        Some(insert.len())
    );

    // Same check for ktrim=l: internal L-mer at 5' end must not trim, suffix tip must trim.
    let ix_l = KmerIndex::build(&refs, 23, 11, 1, true, KtrimMode::Left);
    let mut left_internal = adapter[25..37].to_vec();
    left_internal.extend_from_slice(insert);
    assert_eq!(ix_l.find_left_trim(&left_internal), None);

    let mut left_tip = adapter[adapter.len() - 12..].to_vec();
    left_tip.extend_from_slice(insert);
    assert_eq!(ix_l.find_left_trim(&left_tip).map(|(p, _)| p), Some(12));
}

#[test]
fn test_overlap_low_complexity_rejected_and_quality_weighted_vstrict() {
    let q = vec![b'I'; 150];
    let mut r2_rc = Vec::new();
    let mut q2_rc = Vec::new();

    // 1) Pure homopolymer (A*150 / T*150) must never merge under any mode.
    let poly_a = vec![b'A'; 150];
    let poly_t = vec![b'T'; 150];
    revcomp_into(&poly_t, &q, &mut r2_rc, &mut q2_rc);
    for params in [
        OverlapParams::default_merge(),
        OverlapParams::strict_merge(),
        OverlapParams::vstrict_merge(),
        OverlapParams::loose_merge(),
    ] {
        assert!(
            find_best_overlap(&poly_a, &q, &r2_rc, &q2_rc, &params, true).is_none(),
            "homopolymer pair must not merge"
        );
    }

    // 2) Dinucleotide periodic repeat (AC)_75 / (GT)_75 must never merge.
    let ac75: Vec<u8> = b"AC".iter().copied().cycle().take(150).collect();
    let gt75: Vec<u8> = b"GT".iter().copied().cycle().take(150).collect();
    revcomp_into(&gt75, &q, &mut r2_rc, &mut q2_rc);
    for params in [
        OverlapParams::default_merge(),
        OverlapParams::strict_merge(),
        OverlapParams::vstrict_merge(),
    ] {
        assert!(
            find_best_overlap(&ac75, &q, &r2_rc, &q2_rc, &params, true).is_none(),
            "(AC)_75 / (GT)_75 periodic repeat must not merge"
        );
    }

    // 3) Quality-weighted vstrict scoring: genuine 100-bp overlap with 8 Q2 errors merges,
    // while 8 high-Q (Q35) mismatches are rejected.
    let bases = [b'A', b'C', b'G', b'T'];
    let mut state = 0xfeed_face_cafe_beefu64;
    let mut frag = Vec::with_capacity(200);
    for _ in 0..200 {
        state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        frag.push(bases[((state >> 62) & 3) as usize]);
    }
    let mut r1_lowq = frag[..150].to_vec();
    let mut q1_lowq = vec![b'I'; 150];
    let q1_hiq = vec![b'D'; 150]; // Q35
    for k in 0..8 {
        let pos = 55 + k * 10;
        r1_lowq[pos] = if r1_lowq[pos] == b'A' { b'C' } else { b'A' };
        q1_lowq[pos] = b'#'; // Q2 sequencing error
    }
    let r2 = rc(&frag[50..200]);
    let q2 = vec![b'D'; 150]; // Q35
    revcomp_into(&r2, &q2, &mut r2_rc, &mut q2_rc);

    let hit_lowq = find_best_overlap(
        &r1_lowq,
        &q1_lowq,
        &r2_rc,
        &q2_rc,
        &OverlapParams::vstrict_merge(),
        true,
    )
    .expect("8 Q2 errors in 100-bp overlap must merge under quality-weighted vstrict");
    assert_eq!(hit_lowq.insert_len, 200);
    assert_eq!(hit_lowq.overlap_len, 100);

    let hit_hiq = find_best_overlap(
        &r1_lowq,
        &q1_hiq,
        &r2_rc,
        &q2_rc,
        &OverlapParams::vstrict_merge(),
        true,
    );
    assert!(
        hit_hiq.is_none(),
        "8 Q35 mismatches in 100-bp overlap must be rejected under vstrict"
    );
}

#[test]
fn test_ecco_concordant_qual_n_fix_and_qdiff_guard() {
    use crate::bbmerge::error_correct_overlap;
    use crate::qc::OverlapHit;

    // 20-bp full overlap:
    // pos 0..16: concordant Q30 ('?') -> boosted to Q37 ('F')
    // pos 16: R1='N' at Q40 ('I'), R2_rc='G' (R2='C') at Q20 ('5') -> R1 fixed to 'G' @ '5'
    // pos 17: R1='A' at Q20 ('5'), R2_rc='N' (R2='N') at Q40 ('I') -> R2 fixed to 'T' @ '5'
    // pos 18: discordant R1='A'@Q35 ('D') vs R2_rc='C'@Q32 ('A') (diff=3 < 6) -> untouched
    // pos 19: discordant R1='G'@Q2 ('#') vs R2_rc='T'@Q38 ('G') (diff=36 >= 6) -> R1 fixed to 'T'
    let mut r1 = FastqRecord {
        header: b"r1".to_vec(),
        seq: b"ACGTACGTACGTACGTNAAG".to_vec(),
        qual: b"????????????????I5D#".to_vec(),
    };
    let r2_rc_seq = b"ACGTACGTACGTACGTGNCT";
    let r2_rc_qual = b"????????????????5IAG";
    let mut r2_seq = Vec::new();
    let mut r2_qual = Vec::new();
    revcomp_into(r2_rc_seq, r2_rc_qual, &mut r2_seq, &mut r2_qual);
    let mut r2 = FastqRecord {
        header: b"r2".to_vec(),
        seq: r2_seq,
        qual: r2_qual,
    };

    let hit = OverlapHit {
        insert_len: 20,
        r1_start: 0,
        r2_rc_start: 0,
        overlap_len: 20,
        mismatches: 2,
    };

    let corrected = error_correct_overlap(&mut r1, &mut r2, hit, 33);
    assert_eq!(corrected, 3, "expected 2 N-fixes + 1 high-qdiff fix");
    // Concordant Q30+Q30 -> 30 + 30/4 = 37 -> ASCII 33+37 = 70 ('F')
    assert!(r1.qual[..16].iter().all(|&q| q == b'F'));
    assert!(r2.qual[4..].iter().all(|&q| q == b'F'));
    // N in R1 replaced by mate even though N had higher quality
    assert_eq!(r1.seq[16], b'G');
    assert_eq!(r1.qual[16], b'5');
    // N in R2 replaced by complement of R1 ('A' -> 'T')
    assert_eq!(r2.seq[20 - 1 - 17], b'T');
    assert_eq!(r2.qual[20 - 1 - 17], b'5');
    // Small qdiff (3 < 6) left untouched
    assert_eq!(r1.seq[18], b'A');
    assert_eq!(r2.seq[20 - 1 - 18], b'G'); // complement of 'C'
    // Large qdiff (36 >= 6) corrected
    assert_eq!(r1.seq[19], b'T');
    assert_eq!(r1.qual[19], 33 + 36);
}

#[test]
fn test_clumpify_dupesubs_2_pigeonhole_and_bucket_scan() {
    let s1 = b"GCTACGTAGCTGATCGTAGCTACGATCGATCGATGCTAGCTGATCGTAGCGCTACGTAGC".to_vec(); // 60 bp
    let s2 = b"TGCATGCATCGATCGATCGTACGATCGTAGCTAGCATCGATCGATCGATCATCGATCGAT".to_vec(); // 60 bp
    let q_lo = vec![b'5'; 60];
    let q_hi = vec![b'I'; 60];

    let mk_pair = |hdr: &[u8], r1s: Vec<u8>, r1q: Vec<u8>, r2s: Vec<u8>, r2q: Vec<u8>| ReadUnit {
        r1: FastqRecord {
            header: hdr.to_vec(),
            seq: r1s,
            qual: r1q,
        },
        r2: Some(FastqRecord {
            header: hdr.to_vec(),
            seq: r2s,
            qual: r2q,
        }),
    };

    // 2-substitution duplicate: 1 sub in R1 + 1 sub in R2.
    let mut s1_1mm = s1.clone();
    s1_1mm[10] = if s1_1mm[10] == b'A' { b'T' } else { b'A' };
    let mut s2_1mm = s2.clone();
    s2_1mm[50] = if s2_1mm[50] == b'C' { b'G' } else { b'C' };

    // Distinct pair differing by >= 3 substitutions from both p0 and p1.
    let mut s1_2mm = s1_1mm.clone();
    s1_2mm[35] = if s1_2mm[35] == b'A' { b'G' } else { b'A' };
    let mut s2_3mm = s2_1mm.clone();
    s2_3mm[15] = if s2_3mm[15] == b'A' { b'C' } else { b'A' };
    s2_3mm[25] = if s2_3mm[25] == b'T' { b'G' } else { b'T' };

    let units = vec![
        mk_pair(b"p0", s1.clone(), q_lo.clone(), s2.clone(), q_lo.clone()),
        mk_pair(b"p1", s1_1mm.clone(), q_hi.clone(), s2_1mm.clone(), q_hi.clone()),
        mk_pair(b"p3", s1_2mm.clone(), q_hi.clone(), s2_3mm.clone(), q_hi.clone()),
    ];
    // With subs=2: p0 and p1 collapse (keep higher-Q p1); p3 (>=3 subs away) is kept.
    let keep_s2 = crate::clumpify::deduplicate_units(&units, false, 40.0, 2, 33);
    assert_eq!(keep_s2, vec![false, true, true]);

    // With subs=1: p0 and p1 (2 subs apart) are NOT collapsed.
    let keep_s1 = crate::clumpify::deduplicate_units(&units[..2], false, 40.0, 1, 33);
    assert_eq!(keep_s1, vec![true, true]);

    // Dead-entry MAX_BUCKET_SCAN regression: 40 copies with strictly increasing quality.
    // All 39 replaced entries must not saturate MAX_BUCKET_SCAN=32.
    let mut rising_units = Vec::new();
    for i in 0..40u8 {
        let qual = vec![35 + i; 60];
        rising_units.push(ReadUnit {
            r1: FastqRecord {
                header: format!("r{i}").into_bytes(),
                seq: s1.clone(),
                qual,
            },
            r2: None,
        });
    }
    let keep_rising = crate::clumpify::deduplicate_units(&rising_units, false, 40.0, 2, 33);
    assert_eq!(keep_rising.iter().filter(|&&k| k).count(), 1);
    assert!(keep_rising[39], "only the highest-quality 40th copy should remain");

    // Optical tile-crowding regression: 40 copies on tiles 1101..1140 must not hide
    // a true optical duplicate pair on tile 1141 within distance 10.
    let mut opt_units = Vec::new();
    for t in 0..40 {
        let hdr = format!("M1:1:FC:1:{}:500:500", 1101 + t);
        opt_units.push(ReadUnit {
            r1: FastqRecord {
                header: hdr.into_bytes(),
                seq: s1.clone(),
                qual: q_hi.clone(),
            },
            r2: None,
        });
    }
    opt_units.push(ReadUnit {
        r1: FastqRecord {
            header: b"M1:1:FC:1:1141:500:500".to_vec(),
            seq: s1.clone(),
            qual: q_lo.clone(),
        },
        r2: None,
    });
    opt_units.push(ReadUnit {
        r1: FastqRecord {
            header: b"M1:1:FC:1:1141:505:505".to_vec(),
            seq: s1_1mm.clone(),
            qual: q_hi.clone(),
        },
        r2: None,
    });
    let keep_opt = crate::clumpify::deduplicate_units(&opt_units, true, 40.0, 2, 33);
    assert_eq!(keep_opt.iter().filter(|&&k| k).count(), 41);
    assert!(!keep_opt[40], "lower-Q optical duplicate on tile 1141 must be removed");
    assert!(keep_opt[41], "higher-Q optical duplicate on tile 1141 must be kept");
}

#[test]
fn test_multiline_fasta_read_input_and_n_q0() {
    let fasta = b">rec1 desc\nACGTACGT\nTGCATGCA\nAANnTT\n\n>rec2\nGGGG\r\nCCCC\r\n>empty\n>rec3\nACGT\n";
    let mut reader = FastqReader::new(Box::new(&fasta[..]));

    let r1 = reader.next_record().unwrap().expect("rec1");
    assert_eq!(r1.header, b"rec1 desc");
    assert_eq!(r1.seq, b"ACGTACGTTGCATGCAAANnTT");
    assert_eq!(r1.qual.len(), r1.seq.len());
    // N/n bases get Q0 ('!'); ACGT bases keep synthesized Q30 ('?').
    assert_eq!(r1.qual[18], b'!');
    assert_eq!(r1.qual[19], b'!');
    assert_eq!(r1.qual[0], b'?');

    let r2 = reader.next_record().unwrap().expect("rec2");
    assert_eq!(r2.header, b"rec2");
    assert_eq!(r2.seq, b"GGGGCCCC");

    let empty = reader.next_record().unwrap().expect("empty");
    assert_eq!(empty.header, b"empty");
    assert!(empty.seq.is_empty());

    let r3 = reader.next_record().unwrap().expect("rec3");
    assert_eq!(r3.header, b"rec3");
    assert_eq!(r3.seq, b"ACGT");

    assert!(reader.next_record().unwrap().is_none());
}

#[test]
fn test_fastq_n_base_quality_normalized_to_q0() {
    let fq = b"@r1\nACNGnT\n+\nII#II?\n";
    let mut reader = FastqReader::new(Box::new(&fq[..]));
    let rec = reader.next_record().unwrap().expect("r1");
    assert_eq!(rec.seq, b"ACNGnT");
    assert_eq!(rec.qual, b"II!I!?");
}

#[test]
fn test_qin_auto_parsing_and_phred64_conversion() {
    let parsed_auto = ParsedArgs::parse(&["qin=auto".to_string()]).unwrap();
    assert_eq!(IoConfig::from_args(&parsed_auto).unwrap().qin, None);

    let parsed_default = ParsedArgs::parse(&[]).unwrap();
    assert_eq!(IoConfig::from_args(&parsed_default).unwrap().qin, None);

    let parsed_64 = ParsedArgs::parse(&["qin=64".to_string()]).unwrap();
    assert_eq!(IoConfig::from_args(&parsed_64).unwrap().qin, Some(64));

    let dir = std::env::temp_dir().join(format!(
        "bbduk_rs_qin_auto_{}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();

    // Phred+64 read containing an N base (quality 'B' = 66 = Q2 in Phred+64) and Q40 ('h' = 104).
    let p64 = dir.join("p64.fq");
    std::fs::write(&p64, "@r1\nACNTG\n+\nhhBhB\n").unwrap();

    let cfg = IoConfig {
        in1: Some(p64.to_string_lossy().into_owned()),
        in2: None,
        out1: None,
        out2: None,
        outm1: None,
        outm2: None,
        interleaved: Some(false),
        zip_level: 1,
        max_reads: None,
        overwrite: true,
        qin: None,
    };
    let mut pr = PairReader::open(&cfg, false).unwrap();
    assert_eq!(pr.detected_qin(), 64);
    let unit = pr.next_unit().unwrap().expect("unit");
    // 'h' (104) -> 33 + 40 = 'I'; 'B' (66) -> 33 + 2 = '#'; N base at index 2 -> '!' (Q0).
    assert_eq!(unit.r1.qual, b"II!I#");

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn test_wants_fasta_output_extensions() {
    for p in [
        "out.fa",
        "out.fna",
        "out.fasta",
        "out.fa.gz",
        "out.fna.gz",
        "out.fasta.gz",
        "OUT.FASTA.GZ",
        "stdout.fa",
    ] {
        assert!(wants_fasta_output(p), "expected FASTA for {p}");
    }
    for p in ["out.fq", "out.fastq", "out.fq.gz", "out.fastq.gz", "stdout.fq", "-"] {
        assert!(!wants_fasta_output(p), "expected FASTQ for {p}");
    }
}

#[test]
fn test_pair_reader_qin_auto_samples_both_mates_symmetrically() {
    let dir = std::env::temp_dir().join(format!(
        "bbduk_rs_qin_auto_sym_{}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();

    let high_q = dir.join("high_q.fq");
    let low_q = dir.join("low_q.fq");
    let extra_r2 = dir.join("extra_r2.fq");
    let inter = dir.join("inter.fq");
    std::fs::write(&high_q, "@p1/1\nAC\n+\nKK\n").unwrap();
    std::fs::write(&low_q, "@p1/2\nGT\n+\n!!\n").unwrap();
    std::fs::write(&extra_r2, "@p1/2\nGT\n+\n!!\n@p2/2\nTT\n+\n!!\n").unwrap();
    std::fs::write(&inter, "@p1/1\nAC\n+\nKK\n@p1/2\nGT\n+\n!!\n").unwrap();

    let mk_cfg = |in1: &std::path::Path, in2: Option<&std::path::Path>, max_reads: Option<usize>| {
        IoConfig {
            in1: Some(in1.to_string_lossy().into_owned()),
            in2: in2.map(|p| p.to_string_lossy().into_owned()),
            out1: None,
            out2: None,
            outm1: None,
            outm2: None,
            interleaved: if in2.is_none() { Some(true) } else { None },
            zip_level: 1,
            max_reads,
            overwrite: true,
            qin: None,
        }
    };

    // Split (KK, !!) -> detects +33 and preserves KK and !!.
    let mut pr_split = PairReader::open(&mk_cfg(&high_q, Some(&low_q), None), false).unwrap();
    assert_eq!(pr_split.detected_qin(), 33);
    let u_split = pr_split.next_unit().unwrap().expect("split pair");
    assert_eq!(u_split.r1.qual, b"KK");
    assert_eq!(u_split.r2.as_ref().unwrap().qual, b"!!");
    assert!(pr_split.next_unit().unwrap().is_none());

    // Reversed split (!!, KK) -> identical +33 decision.
    let mut pr_rev = PairReader::open(&mk_cfg(&low_q, Some(&high_q), None), false).unwrap();
    assert_eq!(pr_rev.detected_qin(), 33);
    let u_rev = pr_rev.next_unit().unwrap().expect("reversed split pair");
    assert_eq!(u_rev.r1.qual, b"!!");
    assert_eq!(u_rev.r2.as_ref().unwrap().qual, b"KK");

    // Interleaved matches split.
    let mut pr_inter = PairReader::open(&mk_cfg(&inter, None, None), true).unwrap();
    assert_eq!(pr_inter.detected_qin(), 33);
    let u_inter = pr_inter.next_unit().unwrap().expect("interleaved pair");
    assert_eq!(u_inter.r1.qual, b"KK");
    assert_eq!(u_inter.r2.as_ref().unwrap().qual, b"!!");

    // Unequal inputs still error under qin=auto.
    let mut pr_unequal1 = PairReader::open(&mk_cfg(&high_q, Some(&extra_r2), None), false).unwrap();
    assert!(pr_unequal1.next_unit().unwrap().is_some());
    assert_eq!(
        pr_unequal1.next_unit().expect_err("in1 < in2 must fail").kind(),
        ErrorKind::UnexpectedEof
    );

    let mut pr_unequal2 = PairReader::open(&mk_cfg(&extra_r2, Some(&high_q), None), false).unwrap();
    assert!(pr_unequal2.next_unit().unwrap().is_some());
    assert_eq!(
        pr_unequal2.next_unit().expect_err("in2 < in1 must fail").kind(),
        ErrorKind::UnexpectedEof
    );

    // max_reads=1 stops cleanly after 1 pair without failing on trailing records.
    let mut pr_lim = PairReader::open(&mk_cfg(&high_q, Some(&extra_r2), Some(1)), false).unwrap();
    assert_eq!(pr_lim.detected_qin(), 33);
    assert!(pr_lim.next_unit().unwrap().is_some());
    assert!(pr_lim.next_unit().unwrap().is_none());

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn test_pair_writer_finish_propagates_gzip_finalization_error() {
    use crate::io::{FinishWrite, PairWriter};

    /// Accepts up to `limit` bytes (enough for the 10-byte gzip header) then fails on subsequent writes.
    struct LimitedSink {
        written: usize,
        limit: usize,
    }
    impl Write for LimitedSink {
        fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
            if self.written >= self.limit {
                return Err(std::io::Error::new(
                    ErrorKind::Other,
                    "simulated disk full at compressor finish",
                ));
            }
            let allow = (self.limit - self.written).min(buf.len());
            self.written += allow;
            Ok(allow)
        }
        fn flush(&mut self) -> std::io::Result<()> {
            Ok(())
        }
    }

    let gz = GzipWriter::new(LimitedSink { written: 0, limit: 10 }, 4).unwrap();
    let sink: Box<dyn FinishWrite> = Box::new(gz);
    let mut pw = PairWriter::from_sinks(Some(sink), None, false, false);
    let rec = FastqRecord {
        header: b"r1".to_vec(),
        seq: b"ACGT".to_vec(),
        qual: b"IIII".to_vec(),
    };
    pw.write_unit(&rec, None).unwrap();
    // Flush does not finalize the gzip trailer; finish() must surface the final write failure.
    pw.flush().unwrap();
    let err = pw
        .finish()
        .expect_err("PairWriter::finish must propagate gzip finalization failure");
    assert!(
        err.to_string().contains("simulated disk full"),
        "unexpected error: {err}"
    );
}
