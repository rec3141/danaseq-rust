//! Unit and integration tests for `strobe-rs`.

use std::collections::HashSet;
use std::fs;
use std::io::Write;
use std::path::PathBuf;

use strobe_rs::align::{align_candidate, AlignConfig, AlignScratch};
use strobe_rs::index::StrobeIndex;
use strobe_rs::mapper::{
    map_read_pair, map_single_read, run_mapping, InsertSizeDist, MapConfig, PairScratch, ReadInput,
};
use strobe_rs::sam::{cigar_to_string, ReadGroup};
use strobe_rs::seq::{revcomp, FastqRecord, RefContig};
use strobe_rs::strobe::{
    extract_open_syncmers, extract_randstrobes, Randstrobe, StrobeParams, Syncmer,
};

struct XorShift64(u64);

impl XorShift64 {
    fn next(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.0 = x;
        x
    }

    fn random_dna(&mut self, len: usize) -> Vec<u8> {
        const BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];
        (0..len).map(|_| BASES[(self.next() & 3) as usize]).collect()
    }
}

fn temp_path(name: &str) -> PathBuf {
    let mut p = std::env::temp_dir();
    p.push(format!("strobe_rs_test_{}_{}", std::process::id(), name));
    p
}

#[test]
fn test_open_syncmer_and_randstrobe_rc_symmetry() {
    let mut rng = XorShift64(0xdead_beef_cafe_1234);
    let seq = rng.random_dna(5000);
    let rc = revcomp(&seq);

    // Default (k=20, s=16, t=3) specialized path AND general path (k=18, s=14, t=3).
    for params in [
        StrobeParams::default(),
        StrobeParams {
            k: 18,
            s: 14,
            t: 3,
            w_min: 3,
            w_max: 8,
        },
    ] {
        let mut s_fwd: Vec<Syncmer> = Vec::new();
        let mut s_rc: Vec<Syncmer> = Vec::new();
        extract_open_syncmers(&seq, &params, &mut s_fwd);
        extract_open_syncmers(&rc, &params, &mut s_rc);

        assert!(!s_fwd.is_empty());
        assert_eq!(s_fwd.len(), s_rc.len(), "syncmer count must match on RC");

        let n = seq.len();
        for (idx, sf) in s_fwd.iter().enumerate() {
            let sr = s_rc[s_rc.len() - 1 - idx];
            assert_eq!(
                sf.pos as usize + sr.pos as usize + params.k,
                n,
                "syncmer positions must be exact mirror images under RC"
            );
        }

        // Substring read taken from reverse strand: randstrobes(RC(read)) must match ref forward randstrobes.
        let sub_start = 1000usize;
        let sub_len = 200usize;
        let ref_slice = &seq[sub_start..sub_start + sub_len];
        let rev_read = revcomp(ref_slice);
        let rev_read_rc = revcomp(&rev_read);

        let mut st_ref: Vec<Randstrobe> = Vec::new();
        let mut st_read_rc: Vec<Randstrobe> = Vec::new();
        let mut sb = Vec::new();
        extract_randstrobes(&seq, &params, &mut sb, &mut st_ref);
        extract_randstrobes(&rev_read_rc, &params, &mut sb, &mut st_read_rc);

        let ref_hashes: HashSet<u64> = st_ref
            .iter()
            .filter(|st| {
                st.pos1 as usize >= sub_start && (st.pos2 as usize + params.k) <= sub_start + sub_len
            })
            .map(|st| st.hash)
            .collect();
        let matched = st_read_rc
            .iter()
            .filter(|st| ref_hashes.contains(&st.hash))
            .count();
        assert!(
            matched >= 10,
            "RC of reverse-strand read should recover interior forward randstrobes, got {}",
            matched
        );
    }
}

#[test]
fn test_randstrobe_spans_snp_and_indel() {
    let mut rng = XorShift64(0x1234_5678_9abc_def0);
    let seq = rng.random_dna(300);
    let params = StrobeParams::default();

    let mut sb = Vec::new();
    let mut orig: Vec<Randstrobe> = Vec::new();
    extract_randstrobes(&seq, &params, &mut sb, &mut orig);
    let orig_hashes: HashSet<u64> = orig.iter().map(|s| s.hash).collect();

    // Introduce 2 SNPs and a 3-bp deletion in the middle.
    let mut mutated = seq.clone();
    mutated[120] = if mutated[120] == b'A' { b'T' } else { b'A' };
    mutated[180] = if mutated[180] == b'C' { b'G' } else { b'C' };
    mutated.drain(150..153);

    let mut mut_strobes: Vec<Randstrobe> = Vec::new();
    extract_randstrobes(&mutated, &params, &mut sb, &mut mut_strobes);
    let shared = mut_strobes
        .iter()
        .filter(|s| orig_hashes.contains(&s.hash))
        .count();
    assert!(
        shared >= 15,
        "randstrobes should survive SNPs and 3-bp deletion, shared={}",
        shared
    );
}

#[test]
fn test_stridx_build_save_load_roundtrip() {
    let mut rng = XorShift64(0x9876_5432_10fe_dcba);
    let contigs = vec![
        RefContig {
            name: "ctg_1".to_string(),
            seq: rng.random_dna(4000),
        },
        RefContig {
            name: "ctg_2".to_string(),
            seq: rng.random_dna(3500),
        },
    ];
    let params = StrobeParams::default();
    let idx = StrobeIndex::build(contigs.clone(), params, 2).unwrap();

    let path = temp_path("roundtrip.stridx");
    idx.save(&path).unwrap();
    assert!(StrobeIndex::is_stridx_file(&path));

    let loaded = StrobeIndex::load(&path, true).unwrap();
    assert_eq!(loaded.params, idx.params);
    assert_eq!(loaded.bucket_bits, idx.bucket_bits);
    assert_eq!(loaded.filter_cutoff, idx.filter_cutoff);
    assert_eq!(loaded.refs.len(), idx.refs.len());
    assert_eq!(loaded.offsets, idx.offsets);
    assert_eq!(loaded.entries, idx.entries);
    assert_eq!(loaded.seq_data, idx.seq_data);

    // Verify queries match between in-memory and reloaded index, and all interior strobes hit.
    let mut sb = Vec::new();
    let mut strobes = Vec::new();
    extract_randstrobes(&contigs[1].seq[500..700], &params, &mut sb, &mut strobes);
    assert!(strobes.len() > params.w_max);
    for (i, st) in strobes.iter().enumerate() {
        assert_eq!(idx.query(st.hash), loaded.query(st.hash));
        if i + params.w_max < strobes.len() {
            assert!(
                !loaded.query(st.hash).is_empty(),
                "interior strobe {} should match reference index",
                i
            );
        }
    }

    // Verify `load_seqs = false` (--aemb mode) loads CSR table without sequence bytes.
    let loaded_aemb = StrobeIndex::load(&path, false).unwrap();
    assert!(loaded_aemb.seq_data.is_empty());
    assert_eq!(loaded_aemb.entries, idx.entries);

    let _ = fs::remove_file(&path);
}

#[test]
fn test_alignment_exact_snp_indel_and_softclip() {
    let mut rng = XorShift64(0x4242_4242_1111_2222);
    let ref_seq = rng.random_dna(4000);
    let contigs = vec![RefContig {
        name: "ref0".to_string(),
        seq: ref_seq.clone(),
    }];
    let idx = StrobeIndex::build(contigs, StrobeParams::default(), 2).unwrap();
    let cfg = AlignConfig::default();
    let mut scratch = AlignScratch::new();

    // 1. Exact forward match
    let r_exact = FastqRecord {
        name: b"exact".to_vec(),
        seq: ref_seq[1000..1150].to_vec(),
        qual: vec![b'I'; 150],
    };
    let res = map_single_read(&r_exact, &idx, &cfg, &mut scratch);
    let a = res.aln.expect("exact read must map");
    assert_eq!(a.pos, 1000);
    assert!(!a.is_rev);
    assert_eq!(a.nm, 0);
    assert_eq!(cigar_to_string(&a.cigar), "150M");
    assert_eq!(a.score, 300);

    // 2. Reverse strand with 2 SNPs
    let mut s_snp = ref_seq[2000..2150].to_vec();
    s_snp[40] = if s_snp[40] == b'A' { b'G' } else { b'A' };
    s_snp[110] = if s_snp[110] == b'C' { b'T' } else { b'C' };
    let r_snp = FastqRecord {
        name: b"rev_snp".to_vec(),
        seq: revcomp(&s_snp),
        qual: vec![b'I'; 150],
    };
    let res = map_single_read(&r_snp, &idx, &cfg, &mut scratch);
    let a = res.aln.expect("rev SNP read must map");
    assert_eq!(a.pos, 2000);
    assert!(a.is_rev);
    assert_eq!(a.nm, 2);
    assert_eq!(cigar_to_string(&a.cigar), "150M");

    // 3. 3-bp deletion inside read
    let mut s_del = ref_seq[500..653].to_vec();
    s_del.drain(70..73);
    let r_del = FastqRecord {
        name: b"del3".to_vec(),
        seq: s_del,
        qual: vec![b'I'; 150],
    };
    let res = map_single_read(&r_del, &idx, &cfg, &mut scratch);
    let a = res.aln.expect("deletion read must map");
    assert_eq!(a.pos, 500);
    assert_eq!(a.nm, 3);
    assert!(cigar_to_string(&a.cigar).contains("3D"));
    let q_sum: u32 = a.cigar.iter().map(|op| op.query_len()).sum();
    assert_eq!(q_sum, 150);

    // 4. 3-bp insertion inside read
    let mut s_ins = ref_seq[1500..1647].to_vec();
    s_ins.splice(75..75, [b'A', b'C', b'G']);
    let r_ins = FastqRecord {
        name: b"ins3".to_vec(),
        seq: s_ins,
        qual: vec![b'I'; 150],
    };
    let res = map_single_read(&r_ins, &idx, &cfg, &mut scratch);
    let a = res.aln.expect("insertion read must map");
    assert_eq!(a.pos, 1500);
    assert_eq!(a.nm, 3);
    assert!(cigar_to_string(&a.cigar).contains("3I"));
    let q_sum: u32 = a.cigar.iter().map(|op| op.query_len()).sum();
    assert_eq!(q_sum, 150);

    // 5. Soft-clipped 3' adapter (20 random/mismatched bases at end)
    let mut s_clip = ref_seq[2500..2630].to_vec();
    for b in &ref_seq[2630..2650] {
        s_clip.push(if *b == b'A' { b'C' } else { b'A' });
    }
    let a_clip = align_candidate(&s_clip, false, 0, &ref_seq, 2500, 0, &cfg, &mut scratch)
        .expect("soft-clipped read must align");
    assert_eq!(a_clip.pos, 2500);
    assert!(
        cigar_to_string(&a_clip.cigar).ends_with('S'),
        "expected trailing soft-clip, got {}",
        cigar_to_string(&a_clip.cigar)
    );
    let q_sum: u32 = a_clip.cigar.iter().map(|op| op.query_len()).sum();
    assert_eq!(q_sum, 150);
}

#[test]
fn test_paired_end_concordant_and_mate_rescue() {
    let mut rng = XorShift64(0xfeed_face_0001_0002);
    let ref_seq = rng.random_dna(10000);
    let idx = StrobeIndex::build(
        vec![RefContig {
            name: "chr1".to_string(),
            seq: ref_seq.clone(),
        }],
        StrobeParams::default(),
        2,
    )
    .unwrap();
    let cfg = AlignConfig::default();
    let dist = InsertSizeDist {
        mu: 400.0,
        sigma: 40.0,
        min_proper: 200,
        max_proper: 600,
        estimated: true,
        n_samples: 1000,
    };
    let mut ps = PairScratch::new();

    // Concordant FR pair: R1 at 2000..2150 (+), R2 at 2250..2400 (-) => tlen = 400.
    let r1 = FastqRecord {
        name: b"pair1".to_vec(),
        seq: ref_seq[2000..2150].to_vec(),
        qual: vec![b'I'; 150],
    };
    let r2 = FastqRecord {
        name: b"pair1".to_vec(),
        seq: revcomp(&ref_seq[2250..2400]),
        qual: vec![b'I'; 150],
    };
    let res = map_read_pair(&r1, &r2, &idx, &cfg, &dist, &mut ps, true);
    assert!(res.proper_pair);
    assert!(!res.rescued);
    let a1 = res.aln1.unwrap();
    let a2 = res.aln2.unwrap();
    assert_eq!(a1.pos, 2000);
    assert!(!a1.is_rev);
    assert_eq!(a2.pos, 2250);
    assert!(a2.is_rev);

    // Mate rescue: mutate R2 every 15 bases (10 SNPs) so NO 20-mer syncmer matches,
    // while 11-mer rescue anchors inside the expected insert window still recover it!
    let mut noisy_r2_fwd = ref_seq[2250..2400].to_vec();
    for p in (7..150).step_by(15) {
        noisy_r2_fwd[p] = if noisy_r2_fwd[p] == b'A' { b'T' } else { b'A' };
    }
    let r2_noisy = FastqRecord {
        name: b"pair_rescue".to_vec(),
        seq: revcomp(&noisy_r2_fwd),
        qual: vec![b'I'; 150],
    };
    let res2 = map_read_pair(&r1, &r2_noisy, &idx, &cfg, &dist, &mut ps, true);
    assert!(res2.proper_pair, "rescued pair should be marked proper_pair");
    assert!(res2.rescued, "noisy mate should be rescued via mate window");
    let a2_res = res2.aln2.expect("rescued mate alignment must exist");
    assert_eq!(a2_res.pos, 2250);
    assert!(a2_res.is_rev);
    assert_eq!(a2_res.nm, 10);
}

#[test]
fn test_aemb_abundance_and_sam_streaming() {
    let mut rng = XorShift64(0x1122_3344_5566_7788);
    let contig_len = 10_000usize;
    let true_depths = [0.0f64, 2.0, 6.0, 15.0, 30.0];
    let contigs: Vec<RefContig> = (0..true_depths.len())
        .map(|i| RefContig {
            name: format!("ctg_{}", i),
            seq: rng.random_dna(contig_len),
        })
        .collect();
    let idx = StrobeIndex::build(contigs.clone(), StrobeParams::default(), 2).unwrap();

    // Generate interleaved paired-end FASTQ with exact known depths and 1% substitution errors.
    let fq_path = temp_path("aemb_interleaved.fq");
    let mut fq = fs::File::create(&fq_path).unwrap();
    let read_len = 150usize;
    let frag_len = 350usize;
    let mut read_id = 0u64;

    for (cid, &depth) in true_depths.iter().enumerate() {
        let n_pairs = ((depth * contig_len as f64) / (2.0 * read_len as f64)).round() as usize;
        let seq = &contigs[cid].seq;
        for _ in 0..n_pairs {
            let start = (rng.next() as usize) % (contig_len - frag_len);
            let mut r1 = seq[start..start + read_len].to_vec();
            let mut r2 = revcomp(&seq[start + frag_len - read_len..start + frag_len]);
            // Inject ~1% substitutions.
            for b in r1.iter_mut().chain(r2.iter_mut()) {
                if (rng.next() % 100) == 0 {
                    *b = match *b {
                        b'A' => b'C',
                        b'C' => b'G',
                        b'G' => b'T',
                        _ => b'A',
                    };
                }
            }
            let qual = "I".repeat(read_len);
            writeln!(
                fq,
                "@r{}/1\n{}\n+\n{}",
                read_id,
                std::str::from_utf8(&r1).unwrap(),
                qual
            )
            .unwrap();
            writeln!(
                fq,
                "@r{}/2\n{}\n+\n{}",
                read_id,
                std::str::from_utf8(&r2).unwrap(),
                qual
            )
            .unwrap();
            read_id += 1;
        }
    }
    fq.flush().unwrap();

    // 1. Test --aemb abundance estimation
    let cfg_aemb = MapConfig {
        threads: 2,
        align: AlignConfig::default(),
        aemb: true,
        omit_unmapped: false,
        rg: ReadGroup::default(),
        cmdline: "strobe-rs map --aemb".to_string(),
    };
    let mut aemb_out: Vec<u8> = Vec::new();
    let stats_aemb = run_mapping(
        &idx,
        &ReadInput::Interleaved(fq_path.to_string_lossy().into_owned()),
        &cfg_aemb,
        &mut aemb_out,
    )
    .unwrap();
    assert!(stats_aemb.mapped_reads as f64 / stats_aemb.total_reads as f64 > 0.99);

    let aemb_str = String::from_utf8(aemb_out).unwrap();
    let obs: Vec<f64> = aemb_str
        .lines()
        .map(|l| l.split('\t').nth(1).unwrap().parse::<f64>().unwrap())
        .collect();
    assert_eq!(obs.len(), true_depths.len());
    assert_eq!(obs[0], 0.0);
    let r = pearson_r(&true_depths, &obs);
    assert!(
        r > 0.999,
        "aemb Pearson r must be > 0.999 vs true depth, got {} (obs={:?})",
        r,
        obs
    );

    // 2. Test SAM streaming with @RG and online insert-size estimation
    let cfg_sam = MapConfig {
        threads: 2,
        align: AlignConfig::default(),
        aemb: false,
        omit_unmapped: true,
        rg: ReadGroup {
            id: Some("sample1".to_string()),
            tags: vec!["SM:sample1".to_string()],
        },
        cmdline: "strobe-rs map".to_string(),
    };
    let mut sam_out: Vec<u8> = Vec::new();
    let stats_sam = run_mapping(
        &idx,
        &ReadInput::Interleaved(fq_path.to_string_lossy().into_owned()),
        &cfg_sam,
        &mut sam_out,
    )
    .unwrap();
    assert!(stats_sam.insert_dist.estimated);
    assert!((stats_sam.insert_dist.mu - 350.0).abs() < 10.0);
    assert!(stats_sam.proper_pairs as f64 / (stats_sam.total_reads as f64 / 2.0) > 0.99);

    let sam_str = String::from_utf8(sam_out).unwrap();
    assert!(sam_str.contains("@HD\tVN:1.6\tSO:unsorted"));
    assert!(sam_str.contains("@RG\tID:sample1\tSM:sample1"));
    let first_aln = sam_str.lines().find(|l| !l.starts_with('@')).unwrap();
    let cols: Vec<&str> = first_aln.split('\t').collect();
    assert!(cols.len() >= 14);
    assert!(first_aln.contains("NM:i:"));
    assert!(first_aln.contains("AS:i:"));
    assert!(first_aln.contains("RG:Z:sample1"));

    let _ = fs::remove_file(&fq_path);
}

fn pearson_r(xs: &[f64], ys: &[f64]) -> f64 {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut dx2 = 0.0;
    let mut dy2 = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        num += dx * dy;
        dx2 += dx * dx;
        dy2 += dy * dy;
    }
    num / (dx2 * dy2).sqrt()
}

#[test]
fn test_fasta_query_reads_and_fastq_plus_validation() {
    use std::io::Cursor;
    use strobe_rs::seq::FastqReader;

    let mut rng = XorShift64(0xabcd_ef01_2345_6789);
    let ref_seq = rng.random_dna(5000);
    let idx = StrobeIndex::build(
        vec![RefContig {
            name: "ctg_fa".to_string(),
            seq: ref_seq.clone(),
        }],
        StrobeParams::default(),
        2,
    )
    .unwrap();

    // Multi-line and single-line FASTA query reads (including reverse strand).
    let read1 = &ref_seq[500..650];
    let read2 = revcomp(&ref_seq[1500..1650]);
    let read3 = &ref_seq[2500..2650];
    let fa_path = temp_path("query_reads.fa");
    {
        let mut f = fs::File::create(&fa_path).unwrap();
        writeln!(f, ">fa_r1 extra comment").unwrap();
        writeln!(f, "{}", std::str::from_utf8(&read1[..75]).unwrap()).unwrap();
        writeln!(f, "{}", std::str::from_utf8(&read1[75..]).unwrap()).unwrap();
        writeln!(f, ">fa_r2/1").unwrap();
        writeln!(f, "{}", std::str::from_utf8(&read2).unwrap()).unwrap();
        writeln!(f, ">fa_r3").unwrap();
        writeln!(f, "{}", std::str::from_utf8(read3).unwrap()).unwrap();
    }

    // Direct parser check: 3 records, clean names without '>', empty qual.
    let mut reader = FastqReader::open(fa_path.to_str().unwrap()).unwrap();
    let r1 = reader.next_record(false).unwrap().unwrap();
    let r2 = reader.next_record(true).unwrap().unwrap();
    let r3 = reader.next_record(false).unwrap().unwrap();
    assert!(reader.next_record(false).unwrap().is_none());
    assert_eq!(r1.name, b"fa_r1");
    assert_eq!(r1.seq, read1);
    assert!(r1.qual.is_empty());
    assert_eq!(r2.name, b"fa_r2");
    assert_eq!(r2.seq, read2);
    assert_eq!(r3.name, b"fa_r3");
    assert_eq!(r3.seq, read3);

    // End-to-end SAM mapping of FASTA reads must map all 3 with valid QNAME and QUAL = '*'.
    let cfg = MapConfig {
        threads: 2,
        align: AlignConfig::default(),
        aemb: false,
        omit_unmapped: false,
        rg: ReadGroup::default(),
        cmdline: "strobe-rs map fasta".to_string(),
    };
    let mut sam_out = Vec::new();
    let stats = run_mapping(
        &idx,
        &ReadInput::SingleEnd(fa_path.to_string_lossy().into_owned()),
        &cfg,
        &mut sam_out,
    )
    .unwrap();
    let _ = fs::remove_file(&fa_path);

    assert_eq!(stats.total_reads, 3);
    assert_eq!(stats.mapped_reads, 3);
    let sam_str = String::from_utf8(sam_out).unwrap();
    let aln_lines: Vec<&str> = sam_str.lines().filter(|l| !l.starts_with('@')).collect();
    assert_eq!(aln_lines.len(), 3);
    let names: Vec<&str> = aln_lines
        .iter()
        .map(|l| l.split('\t').next().unwrap())
        .collect();
    assert_eq!(names, vec!["fa_r1", "fa_r2/1", "fa_r3"]);
    for line in &aln_lines {
        let cols: Vec<&str> = line.split('\t').collect();
        assert_eq!(cols[9].len(), 150);
        assert_eq!(cols[10], "*", "FASTA query SAM record must emit QUAL='*'");
    }

    // FASTQ record missing '+' separator must fail with InvalidData.
    let bad_fq = b"@r1\nACGTACGT\nNOT_A_PLUS\nIIIIIIII\n";
    let mut bad_reader = FastqReader::from_bufread(Box::new(Cursor::new(&bad_fq[..])));
    let err = bad_reader
        .next_record(false)
        .expect_err("FASTQ without '+' line must return Err");
    assert_eq!(err.kind(), std::io::ErrorKind::InvalidData);

    // Garbage header byte (neither '@' nor '>') must fail with InvalidData.
    let bad_hdr = b"#not_a_record\nACGT\n";
    let mut bad_hdr_reader = FastqReader::from_bufread(Box::new(Cursor::new(&bad_hdr[..])));
    let err2 = bad_hdr_reader
        .next_record(false)
        .expect_err("unrecognized header byte must return Err");
    assert_eq!(err2.kind(), std::io::ErrorKind::InvalidData);
}

#[test]
fn test_aemb_multithreaded_returns_err_on_malformed_input_without_panic() {
    let mut rng = XorShift64(0x2233_4455_6677_8899);
    let idx = StrobeIndex::build(
        vec![RefContig {
            name: "ctg_aemb".to_string(),
            seq: rng.random_dna(3000),
        }],
        StrobeParams::default(),
        2,
    )
    .unwrap();

    // Truncated FASTQ (missing quality line).
    let bad_se = temp_path("bad_aemb_se.fq");
    fs::write(&bad_se, "@r1\nACGTACGTACGTACGTACGTACGT\n+\n").unwrap();

    let cfg = MapConfig {
        threads: 2,
        align: AlignConfig::default(),
        aemb: true,
        omit_unmapped: false,
        rg: ReadGroup::default(),
        cmdline: "strobe-rs map --aemb".to_string(),
    };

    let mut out = Vec::new();
    let res_se = run_mapping(
        &idx,
        &ReadInput::SingleEnd(bad_se.to_string_lossy().into_owned()),
        &cfg,
        &mut out,
    );
    assert!(
        res_se.is_err(),
        "--aemb SE under -t 2 must return Err cleanly without panicking"
    );

    // Malformed PE (interleaved with invalid '+' separator).
    let bad_pe = temp_path("bad_aemb_pe.fq");
    fs::write(
        &bad_pe,
        "@p1/1\nACGTACGT\n+\nIIIIIIII\n@p1/2\nACGTACGT\nBADSEP\nIIIIIIII\n",
    )
    .unwrap();
    out.clear();
    let res_pe = run_mapping(
        &idx,
        &ReadInput::Interleaved(bad_pe.to_string_lossy().into_owned()),
        &cfg,
        &mut out,
    );
    assert!(
        res_pe.is_err(),
        "--aemb PE under -t 2 must return Err cleanly without panicking"
    );

    let _ = fs::remove_file(&bad_se);
    let _ = fs::remove_file(&bad_pe);
}

#[test]
fn test_truncated_gzip_returns_unexpected_eof() {
    use std::io::Read;
    use strobe_rs::gz::{GzReader, GzWriter};

    let mut rng = XorShift64(0x7777_8888_9999_aaaa);
    let ref_seq = rng.random_dna(4000);
    let idx = StrobeIndex::build(
        vec![RefContig {
            name: "ctg_gz".to_string(),
            seq: ref_seq.clone(),
        }],
        StrobeParams::default(),
        2,
    )
    .unwrap();

    let full_gz = temp_path("full_reads.fa.gz");
    {
        let mut gz = GzWriter::create(&full_gz, 6).unwrap();
        for i in 0..20 {
            let start = (i * 100) % 3500;
            writeln!(
                gz,
                ">r{}\n{}",
                i,
                std::str::from_utf8(&ref_seq[start..start + 150]).unwrap()
            )
            .unwrap();
        }
        gz.finish().unwrap();
    }
    let gz_bytes = fs::read(&full_gz).unwrap();
    let _ = fs::remove_file(&full_gz);
    assert!(gz_bytes.len() > 20);

    let cfg = MapConfig {
        threads: 2,
        align: AlignConfig::default(),
        aemb: true,
        omit_unmapped: false,
        rg: ReadGroup::default(),
        cmdline: "strobe-rs map --aemb".to_string(),
    };

    // Test both trailer truncation (4 bytes) and mid-stream truncation (50%).
    for &cut in &[4usize, gz_bytes.len() / 2] {
        let trunc_gz = temp_path(&format!("trunc_{}.fa.gz", cut));
        fs::write(&trunc_gz, &gz_bytes[..gz_bytes.len() - cut]).unwrap();

        let mut reader = GzReader::open(&trunc_gz).unwrap();
        let mut buf = Vec::new();
        let err = reader
            .read_to_end(&mut buf)
            .expect_err("truncated .gz must return Err in GzReader");
        assert_eq!(err.kind(), std::io::ErrorKind::UnexpectedEof);

        let mut out = Vec::new();
        let map_res = run_mapping(
            &idx,
            &ReadInput::SingleEnd(trunc_gz.to_string_lossy().into_owned()),
            &cfg,
            &mut out,
        );
        let _ = fs::remove_file(&trunc_gz);
        assert!(
            map_res.is_err(),
            "truncated .fa.gz (cut={}) must return Err in run_mapping",
            cut
        );
    }
}
