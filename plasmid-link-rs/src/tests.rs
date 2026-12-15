//! Comprehensive unit tests for all 4 evidence channels, calibrated multi-evidence scoring,
//! and pre-binning MGE extraction evaluation.

use std::collections::{HashMap, HashSet};
use std::ffi::CString;
use std::fs::{self, File};
use std::io::Write;
use std::os::raw::{c_char, c_int, c_uint, c_void};
use std::path::PathBuf;

use crate::bam_gfa::{scan_bams, scan_gfa};
use crate::coabund_tnf::{
    build_host_profiles, build_mge_profiles, score_mge_against_hosts, TnfTables,
};
use crate::crispr::{
    collect_host_spacers, detect_crispr_arrays, match_spacers_to_mges, CrisprConfig,
};
use crate::fasta::{decode_seq, encode_seq, revcomp_2bit, Contig};
use crate::inputs::{load_gff3_features, DepthMatrix, GffTrnaRegion, MgeMeta};
use crate::kmer_anchor::find_kmer_anchors;
use crate::scorer::{
    classify_confidence, evaluate_prebinning, link_all_mges, score_pair, LinkConfidence,
    ScoringConfig,
};

#[link(name = "z")]
extern "C" {
    fn gzopen(path: *const c_char, mode: *const c_char) -> *mut c_void;
    fn gzwrite(file: *mut c_void, buf: *const c_void, len: c_uint) -> c_int;
    fn gzclose(file: *mut c_void) -> c_int;
}

/// Deterministic xorshift64 pseudo-random DNA generator (2-bit encoded).
fn rand_dna(seed: u64, len: usize) -> Vec<u8> {
    let mut x = seed.max(1);
    let mut seq = Vec::with_capacity(len);
    for _ in 0..len {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        seq.push((x & 3) as u8);
    }
    seq
}

/// Generates a Markov-biased DNA sequence with a specific GC / dinucleotide signature.
fn biased_dna(seed: u64, len: usize, weights: [u32; 4]) -> Vec<u8> {
    let total: u32 = weights.iter().sum();
    let mut x = seed.max(1);
    let mut seq = Vec::with_capacity(len);
    for _ in 0..len {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        let r = (x as u32) % total;
        let mut acc = 0u32;
        let mut base = 0u8;
        for (b, &w) in weights.iter().enumerate() {
            acc += w;
            if r < acc {
                base = b as u8;
                break;
            }
        }
        seq.push(base);
    }
    seq
}

fn temp_test_path(name: &str) -> PathBuf {
    let mut p = std::env::temp_dir();
    p.push(format!("plasmid_link_rs_test_{}_{}", std::process::id(), name));
    p
}

fn write_gz_bytes(path: &PathBuf, data: &[u8]) {
    let c_path = CString::new(path.to_str().unwrap()).unwrap();
    let c_mode = CString::new("wb").unwrap();
    unsafe {
        let fh = gzopen(c_path.as_ptr(), c_mode.as_ptr());
        assert!(!fh.is_null(), "gzopen failed for test BAM");
        let n = gzwrite(fh, data.as_ptr() as *const c_void, data.len() as c_uint);
        assert_eq!(n as usize, data.len());
        gzclose(fh);
    }
}

#[test]
fn test_crispr_exact_and_1mm_linking_zero_fp_decoys() {
    let repeat = encode_seq(b"GTTTCAATCCACGCGCCCACGCGGGGCGAC"); // 30 bp
    let sp1 = encode_seq(b"ACGTCTGAACCTAGTCGATGCTAGCTTGACGA"); // 32 bp
    let sp2 = encode_seq(b"TGCATCGATGCCAATTGGCCATGCTACGTATC"); // 32 bp
    let sp3 = encode_seq(b"CGTACGTAGCTTGAACCGGTTACGTACGTTAG"); // 32 bp

    // Build host MAG 0 contig containing a 4-repeat CRISPR array.
    let mut host0_seq = rand_dna(101, 2000);
    host0_seq.extend_from_slice(&repeat);
    host0_seq.extend_from_slice(&sp1);
    host0_seq.extend_from_slice(&repeat);
    host0_seq.extend_from_slice(&sp2);
    host0_seq.extend_from_slice(&repeat);
    host0_seq.extend_from_slice(&sp3);
    host0_seq.extend_from_slice(&repeat);
    host0_seq.extend_from_slice(&rand_dna(102, 2000));

    let host0 = Contig {
        id: "host0_c1".to_string(),
        seq: host0_seq,
    };
    let host1 = Contig {
        id: "host1_c1".to_string(),
        seq: rand_dna(201, 8000),
    };

    // Build phage_exact (exact match to sp1 on forward strand) and phage_1mm (1-mm RC match to sp2).
    let mut phage_exact_seq = rand_dna(301, 3000);
    phage_exact_seq.extend_from_slice(&sp1);
    phage_exact_seq.extend_from_slice(&rand_dna(302, 3000));

    let mut sp2_1mm = revcomp_2bit(&sp2);
    sp2_1mm[14] = (sp2_1mm[14] + 1) % 4;
    let mut phage_1mm_seq = rand_dna(401, 3000);
    phage_1mm_seq.extend_from_slice(&sp2_1mm);
    phage_1mm_seq.extend_from_slice(&rand_dna(402, 3000));

    // Create 20 random 10-kb decoy MGEs to verify 0 false positives.
    let mut mge_owned = vec![
        Contig {
            id: "phage_exact".to_string(),
            seq: phage_exact_seq,
        },
        Contig {
            id: "phage_1mm".to_string(),
            seq: phage_1mm_seq,
        },
    ];
    for d in 0..20u64 {
        mge_owned.push(Contig {
            id: format!("decoy_{}", d),
            seq: rand_dna(1000 + d, 10_000),
        });
    }

    let cfg = CrisprConfig::default();
    let detected = detect_crispr_arrays(&host0.seq, &cfg);
    assert_eq!(detected.len(), 1, "expected exactly 1 CRISPR array on host0");
    assert_eq!(detected[0].spacers.len(), 3);

    let mut contig_to_mag = HashMap::new();
    contig_to_mag.insert("host0_c1".to_string(), 0usize);
    contig_to_mag.insert("host1_c1".to_string(), 1usize);
    let host_refs = vec![&host0, &host1];
    let mge_refs: Vec<&Contig> = mge_owned.iter().collect();

    let (spacers, n_arr) =
        collect_host_spacers(&host_refs, &contig_to_mag, &[], &cfg, true, 2);
    assert_eq!(n_arr, 1);
    assert_eq!(spacers.len(), 3);

    let hits = match_spacers_to_mges(&spacers, &mge_refs, &cfg, 2);
    assert_eq!(hits.len(), 2, "expected exactly 2 true CRISPR links and 0 FP on 20 decoys");

    let h_exact = hits.get(&(0, 0)).expect("missing exact CRISPR hit");
    assert_eq!(h_exact.n_spacers, 1);
    assert_eq!(h_exact.min_mm, 0);

    let h_1mm = hits.get(&(1, 0)).expect("missing 1-mm RC CRISPR hit");
    assert_eq!(h_1mm.n_spacers, 1);
    assert_eq!(h_1mm.min_mm, 1);
}

#[test]
fn test_crispr_gff3_extraction_and_self_array_masking() {
    let repeat = encode_seq(b"GTTTCAATCCACGCGCCCACGCGGGGCGAC");
    let sp1 = encode_seq(b"ACGTCTGAACCTAGTCGATGCTAGCTTGACGA");
    let sp2 = encode_seq(b"TGCATCGATGCCAATTGGCCATGCTACGTATC");
    let sp3 = encode_seq(b"CGTACGTAGCTTGAACCGGTTACGTACGTTAG");

    let mut host_seq = rand_dna(501, 1000);
    let arr_start = host_seq.len();
    host_seq.extend_from_slice(&repeat);
    host_seq.extend_from_slice(&sp1);
    host_seq.extend_from_slice(&repeat);
    host_seq.extend_from_slice(&sp2);
    host_seq.extend_from_slice(&repeat);
    host_seq.extend_from_slice(&sp3);
    host_seq.extend_from_slice(&repeat);
    let arr_end = host_seq.len();
    host_seq.extend_from_slice(&rand_dna(502, 1000));

    let gff_path = temp_test_path("crispr.gff3");
    {
        let mut f = File::create(&gff_path).unwrap();
        writeln!(f, "##gff-version 3").unwrap();
        writeln!(
            f,
            "host_c1\tbakta-annot-rs\trepeat_region\t{}\t{}\t.\t+\t.\tID=CR1;rpt_family=CRISPR;rpt_type=direct;rpt_unit_seq={}",
            arr_start + 1,
            arr_end,
            decode_seq(&repeat)
        )
        .unwrap();
    }

    let (gff_crisprs, _) = load_gff3_features(&gff_path).unwrap();
    let _ = fs::remove_file(&gff_path);
    assert_eq!(gff_crisprs.len(), 1);

    let host_c = Contig {
        id: "host_c1".to_string(),
        seq: host_seq.clone(),
    };
    // An MGE carrying the exact same CRISPR array must be masked so CRISPR-to-CRISPR matches do not fire.
    let mge_with_crispr = Contig {
        id: "plasmid_crispr".to_string(),
        seq: host_seq,
    };

    let mut contig_to_mag = HashMap::new();
    contig_to_mag.insert("host_c1".to_string(), 0usize);
    let cfg = CrisprConfig::default();
    let (spacers, _) =
        collect_host_spacers(&[&host_c], &contig_to_mag, &gff_crisprs, &cfg, false, 1);
    assert_eq!(spacers.len(), 3);

    let hits = match_spacers_to_mges(&spacers, &[&mge_with_crispr], &cfg, 1);
    assert!(
        hits.is_empty(),
        "CRISPR array inside MGE must be masked to prevent CRISPR-to-CRISPR false positives"
    );
}

#[test]
fn test_trna_and_exact_kmer_anchor_specificity() {
    let trna_att = encode_seq(b"GCTAGCATGCCTAGGCTAGCATGCATGCGAT"); // 31 bp unique tRNA anchor
    let promiscuous_is = encode_seq(b"TTAACCGGAATTCCGGAATTCCGGAATTCCGGTTA"); // 35 bp shared by 5 MAGs

    let mut hosts = Vec::new();
    let mut contig_to_mag = HashMap::new();
    for m in 0..5usize {
        let mut seq = rand_dna(700 + m as u64, 1500);
        if m == 2 {
            seq.extend_from_slice(&trna_att);
        }
        seq.extend_from_slice(&rand_dna(800 + m as u64, 500));
        seq.extend_from_slice(&promiscuous_is);
        seq.extend_from_slice(&rand_dna(900 + m as u64, 1500));
        let cid = format!("mag{}_c1", m);
        contig_to_mag.insert(cid.clone(), m);
        hosts.push(Contig { id: cid, seq });
    }

    let mut mge_seq = rand_dna(950, 2000);
    mge_seq.extend_from_slice(&revcomp_2bit(&trna_att));
    mge_seq.extend_from_slice(&rand_dna(951, 500));
    mge_seq.extend_from_slice(&promiscuous_is);
    mge_seq.extend_from_slice(&rand_dna(952, 2000));
    let mge = Contig {
        id: "prophage_1".to_string(),
        seq: mge_seq,
    };

    let trna_regions = vec![GffTrnaRegion {
        contig_id: "mag2_c1".to_string(),
        start: 1490,
        end: 1560,
        product: "tRNA-Arg".to_string(),
    }];

    let host_refs: Vec<&Contig> = hosts.iter().collect();
    let anchors = find_kmer_anchors(
        &[&mge],
        &host_refs,
        &contig_to_mag,
        &trna_regions,
        25,
        3,
        2,
    );

    // Only MAG 2 should match (promiscuous_is is shared by 5 > max_shared_mags=3 and filtered out).
    assert_eq!(anchors.len(), 1);
    let ev = anchors.get(&(0, 2)).expect("expected unique tRNA anchor link to MAG 2");
    assert!(ev.is_trna_anchor);
    assert!(ev.max_anchor_bp >= 31);
    assert_eq!(ev.best_n_mags_sharing, 1);
    assert!(ev.anchor_score >= 0.80);
}

#[test]
fn test_bam_paired_end_cross_contig_bridges() {
    // Construct a minimal valid BAM stream (gzip/BGZF compressed) with 3 references:
    // ref 0: plasmid_1, ref 1: magA_c1, ref 2: magB_c1.
    let mut raw = Vec::new();
    raw.extend_from_slice(b"BAM\x01");
    let sam_hdr = b"@HD\tVN:1.6\n@SQ\tSN:plasmid_1\tLN:5000\n@SQ\tSN:magA_c1\tLN:50000\n@SQ\tSN:magB_c1\tLN:50000\n";
    raw.extend_from_slice(&(sam_hdr.len() as u32).to_le_bytes());
    raw.extend_from_slice(sam_hdr);
    raw.extend_from_slice(&3u32.to_le_bytes()); // n_ref = 3

    for (name, len) in [("plasmid_1\0", 5000u32), ("magA_c1\0", 50000u32), ("magB_c1\0", 50000u32)] {
        raw.extend_from_slice(&(name.len() as u32).to_le_bytes());
        raw.extend_from_slice(name.as_bytes());
        raw.extend_from_slice(&len.to_le_bytes());
    }

    let push_aln = |buf: &mut Vec<u8>, ref_id: i32, next_ref_id: i32, flag: u16, mapq: u8| {
        let rname = b"read\0";
        let block_size = 32u32 + rname.len() as u32;
        buf.extend_from_slice(&block_size.to_le_bytes());
        buf.extend_from_slice(&ref_id.to_le_bytes());
        buf.extend_from_slice(&100i32.to_le_bytes()); // pos
        buf.push(rname.len() as u8); // l_read_name
        buf.push(mapq);
        buf.extend_from_slice(&4680u16.to_le_bytes()); // bin
        buf.extend_from_slice(&0u16.to_le_bytes()); // n_cigar_op
        buf.extend_from_slice(&flag.to_le_bytes());
        buf.extend_from_slice(&0i32.to_le_bytes()); // l_seq
        buf.extend_from_slice(&next_ref_id.to_le_bytes());
        buf.extend_from_slice(&200i32.to_le_bytes()); // next_pos
        buf.extend_from_slice(&0i32.to_le_bytes()); // tlen
        buf.extend_from_slice(rname);
    };

    // 6 clean paired-end bridges between plasmid_1 (0) and magA_c1 (1), emitting both R1 and R2 records.
    for _ in 0..6 {
        push_aln(&mut raw, 0, 1, 0x1 | 0x40, 60); // R1 on plasmid_1, mate on magA_c1
        push_aln(&mut raw, 1, 0, 0x1 | 0x80, 60); // R2 on magA_c1, mate on plasmid_1
    }
    // Noise records that must be ignored: low MAPQ, secondary alignment, same-contig pair.
    push_aln(&mut raw, 0, 2, 0x1 | 0x40, 5); // MAPQ 5 < 20
    push_aln(&mut raw, 0, 2, 0x1 | 0x40 | 0x100, 60); // secondary
    push_aln(&mut raw, 0, 0, 0x1 | 0x40, 60); // same contig

    let bam_path = temp_test_path("bridges.bam");
    write_gz_bytes(&bam_path, &raw);

    let mut mge_map = HashMap::new();
    mge_map.insert("plasmid_1".to_string(), 0usize);
    let mut contig_to_mag = HashMap::new();
    contig_to_mag.insert("magA_c1".to_string(), 0usize);
    contig_to_mag.insert("magB_c1".to_string(), 1usize);

    let (pe_map, n_reads) = scan_bams(&[&bam_path], &mge_map, &contig_to_mag, 20).unwrap();
    let _ = fs::remove_file(&bam_path);

    assert_eq!(n_reads, 15);
    assert_eq!(pe_map.len(), 1);
    let ev = pe_map.get(&(0, 0)).expect("expected bridge to magA");
    assert_eq!(ev.bridges, 6, "R1+R2 records must count 6 unique pairs, not 12");
    assert!((ev.purity - 1.0).abs() < 1e-9);
}

#[test]
fn test_gfa_direct_and_two_hop_linking_with_hub_filter() {
    let gfa_path = temp_test_path("assembly.gfa");
    {
        let mut f = File::create(&gfa_path).unwrap();
        writeln!(f, "H\tVN:Z:1.0").unwrap();
        // Direct 1-hop link: plasmid_1 -- magA_c1
        writeln!(f, "L\tplasmid_1\t+\tmagA_c1\t+\t55M").unwrap();
        // 2-hop link via low-degree connector: plasmid_2 -- conn1 -- magB_c1
        writeln!(f, "L\tplasmid_2\t+\tconn1\t+\t55M").unwrap();
        writeln!(f, "L\tconn1\t+\tmagB_c1\t+\t55M").unwrap();
        // Noisy 2-hop link via degree-25 hub: plasmid_3 -- hub -- magC_c1 + 23 other nodes
        writeln!(f, "L\tplasmid_3\t+\thub\t+\t55M").unwrap();
        writeln!(f, "L\thub\t+\tmagC_c1\t+\t55M").unwrap();
        for k in 0..23 {
            writeln!(f, "L\thub\t+\trand_{}\t+\t55M", k).unwrap();
        }
    }

    let mut mge_map = HashMap::new();
    mge_map.insert("plasmid_1".to_string(), 0usize);
    mge_map.insert("plasmid_2".to_string(), 1usize);
    mge_map.insert("plasmid_3".to_string(), 2usize);

    let mut contig_to_mag = HashMap::new();
    contig_to_mag.insert("magA_c1".to_string(), 0usize);
    contig_to_mag.insert("magB_c1".to_string(), 1usize);
    contig_to_mag.insert("magC_c1".to_string(), 2usize);

    let (gmap, n_links) = scan_gfa(&gfa_path, &mge_map, &contig_to_mag, 20).unwrap();
    let _ = fs::remove_file(&gfa_path);

    assert_eq!(n_links, 28);
    let e1 = gmap.get(&(0, 0)).expect("expected 1-hop GFA link for plasmid_1");
    assert_eq!(e1.hops, 1);
    assert_eq!(e1.direct_edges, 1);

    let e2 = gmap.get(&(1, 1)).expect("expected 2-hop GFA link for plasmid_2");
    assert_eq!(e2.hops, 2);
    assert_eq!(e2.two_hop_paths, 1);

    assert!(
        !gmap.contains_key(&(2, 2)),
        "high-degree repeat hub (>20) must be rejected for 2-hop GFA linking"
    );
}

#[test]
fn test_multisample_5x_plasmid_coabundance_and_copy_floor() {
    // 10 host MAGs across 10 samples with orthogonal abundance profiles.
    let n_mags = 10usize;
    let n_samples = 10usize;
    let mut host_contigs = Vec::new();
    let mut mag_names = Vec::new();
    let mut contig_to_mag = HashMap::new();
    let mut depth_map: HashMap<String, Vec<f32>> = HashMap::new();

    // Distinct host profiles across 10 samples.
    let host_patterns: [[f32; 10]; 10] = [
        [20.0, 2.0, 0.0, 15.0, 0.0, 5.0, 0.0, 0.0, 10.0, 1.0],
        [0.0, 30.0, 12.0, 0.0, 8.0, 0.0, 25.0, 4.0, 0.0, 0.0],
        [1.0, 0.0, 0.0, 22.0, 18.0, 0.0, 0.0, 35.0, 9.0, 0.0],
        [5.0, 14.0, 0.0, 0.0, 28.0, 19.0, 0.0, 0.0, 0.0, 24.0], // True host = mag_3!
        [0.0, 0.0, 40.0, 10.0, 0.0, 0.0, 15.0, 20.0, 0.0, 2.0],
        [12.0, 0.0, 6.0, 0.0, 0.0, 33.0, 11.0, 0.0, 17.0, 0.0],
        [0.0, 9.0, 0.0, 27.0, 3.0, 0.0, 0.0, 14.0, 22.0, 8.0],
        [18.0, 16.0, 14.0, 0.0, 0.0, 0.0, 29.0, 0.0, 0.0, 5.0], // Low-ratio decoy host = mag_7
        [0.0, 0.0, 5.0, 0.0, 31.0, 12.0, 0.0, 8.0, 26.0, 0.0],
        [7.0, 0.0, 19.0, 6.0, 0.0, 21.0, 4.0, 0.0, 0.0, 30.0],
    ];

    for m in 0..n_mags {
        let mname = format!("mag_{}", m);
        let cid = format!("mag_{}_c1", m);
        mag_names.push(mname);
        contig_to_mag.insert(cid.clone(), m);
        // Distinct nucleotide bias per MAG so TNF also varies across hosts.
        let w = [
            20 + ((m * 7) % 15) as u32,
            20 + ((m * 11) % 15) as u32,
            20 + ((m * 13) % 15) as u32,
            20 + ((m * 5) % 15) as u32,
        ];
        host_contigs.push(Contig {
            id: cid.clone(),
            seq: biased_dna(2000 + m as u64, 20_000, w),
        });
        depth_map.insert(cid, host_patterns[m].to_vec());
    }

    // Plasmid at ~5x copy number of mag_3 across all 10 samples (with +/-5% noise).
    let plasmid_5x_depths: Vec<f32> = host_patterns[3]
        .iter()
        .enumerate()
        .map(|(i, &d)| d * (5.0 + if i % 2 == 0 { 0.15 } else { -0.15 }))
        .collect();
    // Low-copy decoy at 0.3x of mag_7 (must fail the MGE_depth >= 0.8 * host_depth gate!).
    let decoy_03x_depths: Vec<f32> = host_patterns[7].iter().map(|&d| d * 0.30).collect();

    let mge_contigs_owned = vec![
        Contig {
            id: "plasmid_5x".to_string(),
            seq: biased_dna(3001, 10_000, [25, 25, 25, 25]), // neutral TNF so co-abundance drives the link
        },
        Contig {
            id: "decoy_03x".to_string(),
            seq: biased_dna(3002, 10_000, [25, 25, 25, 25]),
        },
    ];
    depth_map.insert("plasmid_5x".to_string(), plasmid_5x_depths);
    depth_map.insert("decoy_03x".to_string(), decoy_03x_depths);

    let dm = DepthMatrix {
        sample_names: (0..n_samples).map(|i| format!("S{}", i)).collect(),
        depths: depth_map,
    };

    let tables = TnfTables::new();
    let host_refs: Vec<&Contig> = host_contigs.iter().collect();
    let mge_refs: Vec<&Contig> = mge_contigs_owned.iter().collect();
    let mge_id_set: HashSet<String> = mge_contigs_owned.iter().map(|c| c.id.clone()).collect();

    let hosts = build_host_profiles(
        &mag_names,
        &host_refs,
        &contig_to_mag,
        &mge_id_set,
        Some(&dm),
        &tables,
    );
    let mges = build_mge_profiles(&mge_refs, Some(&dm), &tables, 2);

    let ct_5x = score_mge_against_hosts(&mges[0], &hosts);
    assert!(ct_5x[3].coabund_r > 0.995);
    assert!((ct_5x[3].median_copy_ratio - 5.0).abs() < 0.25);
    assert!((ct_5x[3].frac_ge_08 - 1.0).abs() < 1e-9);

    let score_cfg = ScoringConfig::default();
    let metas = vec![
        MgeMeta {
            id: "plasmid_5x".to_string(),
            mge_type: "plasmid".to_string(),
            topology: "DTR".to_string(),
        },
        MgeMeta {
            id: "decoy_03x".to_string(),
            mge_type: "plasmid".to_string(),
            topology: "linear".to_string(),
        },
    ];

    let links = link_all_mges(
        &mge_refs,
        &metas,
        &mges,
        &hosts,
        &contig_to_mag,
        &HashMap::new(),
        &HashMap::new(),
        &HashMap::new(),
        &HashMap::new(),
        n_samples,
        &score_cfg,
        2,
    );

    let p5 = links
        .iter()
        .find(|l| l.mge_id == "plasmid_5x")
        .expect("5x plasmid must be linked");
    assert_eq!(p5.host_mag, "mag_3");
    assert_eq!(p5.confidence, LinkConfidence::High);
    assert!(p5.evidence_channels.contains(&"coabund"));

    // Verify the 0.3x decoy never triggers the coabund channel.
    if let Some(d03) = links.iter().find(|l| l.mge_id == "decoy_03x") {
        assert!(
            !d03.evidence_channels.contains(&"coabund"),
            "0.3x decoy must be blocked by MGE_depth >= 0.8 * host_depth floor"
        );
    }
}

#[test]
fn test_calibrated_multi_evidence_and_prebinning_eval() {
    let cfg = ScoringConfig::default();

    // Multi-channel corroboration: moderate coabund + tnf elevates to High (>= 0.80).
    let ct = crate::coabund_tnf::CoabundTnfMetrics {
        tnf_cos: 0.84,
        tnf_z: 2.6,
        tnf_margin: 0.06,
        markov5_ll: -1.2,
        markov5_z: 2.8,
        markov5_margin: 0.03,
        coabund_r: 0.88,
        coabund_cos: 0.90,
        n_mge_present: 4,
        n_host_present: 4,
        n_both_present: 4,
        median_copy_ratio: 3.2,
        frac_ge_08: 1.0,
        mge_mass_in_host: 0.98,
        coabund_r_margin: 0.08,
    };
    let (score_both, ch_both, _) = score_pair(8000, 50, 10, None, None, None, None, &ct, &cfg);
    assert_eq!(classify_confidence(score_both), Some(LinkConfidence::High));
    assert_eq!(ch_both, vec!["coabund", "tnf"]);

    // TNF alone stays Low/Medium (< 0.80).
    let ct_tnf_only = crate::coabund_tnf::CoabundTnfMetrics {
        tnf_cos: 0.82,
        tnf_z: 2.3,
        tnf_margin: 0.05,
        markov5_z: 2.4,
        markov5_margin: 0.02,
        ..Default::default()
    };
    let (score_tnf, ch_tnf, _) =
        score_pair(8000, 50, 1, None, None, None, None, &ct_tnf_only, &cfg);
    assert!(score_tnf < 0.80, "TNF alone must not emit high confidence");
    assert_eq!(ch_tnf, vec!["tnf"]);

    // Verify pre-binning evaluator counts binned high-copy MGEs vs unbinned re-linked MGEs.
    let h0 = Contig {
        id: "h0_c1".to_string(),
        seq: rand_dna(4001, 20_000),
    };
    let m_binned = Contig {
        id: "m_binned".to_string(),
        seq: rand_dna(4002, 5000),
    };
    let m_unbinned = Contig {
        id: "m_unbinned".to_string(),
        seq: rand_dna(4003, 6000),
    };
    let mut contig_to_mag = HashMap::new();
    contig_to_mag.insert("h0_c1".to_string(), 0usize);
    contig_to_mag.insert("m_binned".to_string(), 0usize);

    let mut dm_map = HashMap::new();
    dm_map.insert("h0_c1".to_string(), vec![10.0f32]);
    dm_map.insert("m_binned".to_string(), vec![40.0f32]); // 4x host copy!
    dm_map.insert("m_unbinned".to_string(), vec![30.0f32]);
    let dm = DepthMatrix {
        sample_names: vec!["S0".to_string()],
        depths: dm_map,
    };
    let tables = TnfTables::new();
    let mge_set: HashSet<String> = ["m_binned", "m_unbinned"]
        .iter()
        .map(|s| s.to_string())
        .collect();
    let hosts = build_host_profiles(
        &["MAG_0".to_string()],
        &[&h0, &m_binned],
        &contig_to_mag,
        &mge_set,
        Some(&dm),
        &tables,
    );
    let mges = build_mge_profiles(&[&m_binned, &m_unbinned], Some(&dm), &tables, 1);

    let fake_high = crate::scorer::MgeHostLink {
        mge_idx: 1,
        mge_id: "m_unbinned".to_string(),
        mge_len: 6000,
        mge_type: "plasmid".to_string(),
        mge_topology: "DTR".to_string(),
        host_mag_idx: 0,
        host_mag: "MAG_0".to_string(),
        mge_in_mag: "unbinned".to_string(),
        score: 0.92,
        confidence: LinkConfidence::High,
        evidence_channels: vec!["crispr"],
        s_crispr: 0.92,
        s_kmer: 0.0,
        s_graph: 0.0,
        s_pe: 0.0,
        s_coabund: 0.0,
        s_tnf: 0.0,
        crispr_spacers: 1,
        crispr_min_mm: Some(0),
        trna_kmer_bp: 0,
        is_trna_anchor: false,
        graph_hops: 0,
        graph_edges: 0,
        pe_bridges: 0,
        coabund_r: f64::NAN,
        coabund_cos: f64::NAN,
        n_both_present: 1,
        copy_ratio: 3.0,
        frac_ge_08: 1.0,
        tnf_cos: 0.80,
        tnf_z: 0.0,
        markov5_z: 0.0,
    };

    let mut tsv_buf: Vec<u8> = Vec::new();
    let summary = evaluate_prebinning(
        Some(&mut tsv_buf),
        &[&m_binned, &m_unbinned],
        &mges,
        &hosts,
        &contig_to_mag,
        &[fake_high],
    )
    .unwrap();

    assert_eq!(summary.total_mges, 2);
    assert_eq!(summary.mges_currently_binned, 1);
    assert_eq!(summary.binned_high_copy_ge2x, 1);
    assert_eq!(summary.mges_currently_unbinned, 1);
    assert_eq!(summary.unbinned_relinked_high, 1);
    let tsv_str = String::from_utf8(tsv_buf).unwrap();
    assert!(tsv_str.contains("MAG_0\t2\t25000\t10.000\t1\t5000\t1\t1\t0\t0\t6000"));
}

#[test]
fn test_writers_flush_and_propagate_dev_full_errors() {
    use crate::scorer::write_links_tsv;
    use std::io::BufWriter;
    use std::path::Path;
    if !Path::new("/dev/full").exists() {
        return;
    }
    // Header-only links TSV written via BufWriter to /dev/full must error on flush.
    let mut lw = BufWriter::new(File::create("/dev/full").unwrap());
    let res_links = write_links_tsv(&mut lw, &[]);
    assert!(res_links.is_err(), "write_links_tsv to /dev/full must fail");

    // Header-only pre-binning eval TSV written via BufWriter to /dev/full must error on flush.
    let mut ew = BufWriter::new(File::create("/dev/full").unwrap());
    let empty_map: HashMap<String, usize> = HashMap::new();
    let res_eval = evaluate_prebinning(Some(&mut ew), &[], &[], &[], &empty_map, &[]);
    assert!(res_eval.is_err(), "evaluate_prebinning to /dev/full must fail");
}
