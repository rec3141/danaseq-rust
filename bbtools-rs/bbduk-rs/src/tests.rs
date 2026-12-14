//! Unit tests covering k-mer matching (`hdist`, `mink`, `rcomp`, `kmask`),
//! Mott quality trimming, O(1) Shannon entropy, overlap detection, gzip round-trip,
//! and header coordinate parsing.

use std::io::{ErrorKind, Read, Write};

use crate::cli::{IoConfig, ParsedArgs};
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
        qin: 33,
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
