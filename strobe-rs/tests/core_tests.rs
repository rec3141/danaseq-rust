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

#[test]
fn test_omit_unmapped_retains_half_mapped_pair_and_drops_both_unmapped() {
    use strobe_rs::sam::format_pe_sam;

    let mut rng = XorShift64(0x9090_1234_5678_9abc);
    let ref_seq = rng.random_dna(4000);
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
    let mut scratch = AlignScratch::new();

    let r1_mapped = FastqRecord {
        name: b"half1".to_vec(),
        seq: ref_seq[1000..1150].to_vec(),
        qual: vec![b'I'; 150],
    };
    let r2_unmapped = FastqRecord {
        name: b"half1".to_vec(),
        seq: vec![b'N'; 150],
        qual: vec![b'I'; 150],
    };
    let aln1 = map_single_read(&r1_mapped, &idx, &cfg, &mut scratch)
        .aln
        .expect("r1 should map");

    // Half-mapped pair with omit_unmapped = true MUST emit BOTH mates.
    let mut buf = Vec::new();
    format_pe_sam(
        &mut buf,
        &r1_mapped,
        &r2_unmapped,
        Some(&aln1),
        None,
        60,
        0,
        false,
        &idx,
        None,
        true,
    );
    let txt = String::from_utf8(buf).unwrap();
    let lines: Vec<&str> = txt.lines().collect();
    assert_eq!(lines.len(), 2, "half-mapped pair under -U must keep both mates");
    let c1: Vec<&str> = lines[0].split('\t').collect();
    let c2: Vec<&str> = lines[1].split('\t').collect();
    let f1: u16 = c1[1].parse().unwrap();
    let f2: u16 = c2[1].parse().unwrap();
    assert_eq!(f1 & 0x4, 0, "mate 1 should be mapped");
    assert_ne!(f1 & 0x8, 0, "mate 1 should mark mate unmapped");
    assert_ne!(f2 & 0x4, 0, "mate 2 should be unmapped");
    assert_eq!(f2 & 0x8, 0, "mate 2 should mark mate mapped");
    assert_eq!(c2[2], "chr1", "unmapped mate placed at mapped mate's RNAME");

    // Both-unmapped pair with omit_unmapped = true MUST emit 0 records.
    let mut buf_both = Vec::new();
    format_pe_sam(
        &mut buf_both,
        &r2_unmapped,
        &r2_unmapped,
        None,
        None,
        0,
        0,
        false,
        &idx,
        None,
        true,
    );
    assert!(
        buf_both.is_empty(),
        "both-unmapped pair under -U must be omitted"
    );
}

#[test]
fn test_strobealign_default_scoring_and_unique_softclip_mapq() {
    use strobe_rs::sam::compute_mapq;

    let cfg = AlignConfig::default();
    assert_eq!(cfg.match_score, 2);
    assert_eq!(cfg.mismatch_pen, 8);
    assert_eq!(cfg.gap_open, 12);
    assert_eq!(cfg.gap_ext, 1);
    assert_eq!(cfg.clip_pen, 10);

    // Unique soft-clipped alignment (s1=150 out of max_possible=300, s2=0) must get MAPQ=60.
    assert_eq!(compute_mapq(150, 0, 0, 300), 60);
    // Competing equal hit still gets MAPQ=0.
    assert_eq!(compute_mapq(200, 200, 1, 300), 0);
    // Close suboptimal hit gets intermediate MAPQ.
    let mq_sub = compute_mapq(200, 190, 1, 300);
    assert!(mq_sub > 0 && mq_sub < 60, "expected intermediate MAPQ, got {}", mq_sub);

    // Verify default alignment score with 2 SNPs reflects B=8 (148*2 - 2*8 = 280).
    let mut rng = XorShift64(0x1357_2468_aaaa_bbbb);
    let ref_seq = rng.random_dna(3000);
    let idx = StrobeIndex::build(
        vec![RefContig {
            name: "r".to_string(),
            seq: ref_seq.clone(),
        }],
        StrobeParams::default(),
        2,
    )
    .unwrap();
    let mut s = ref_seq[500..650].to_vec();
    s[40] = if s[40] == b'A' { b'G' } else { b'A' };
    s[100] = if s[100] == b'C' { b'T' } else { b'C' };
    let rec = FastqRecord {
        name: b"snp2".to_vec(),
        seq: s,
        qual: vec![b'I'; 150],
    };
    let mut scratch = AlignScratch::new();
    let res = map_single_read(&rec, &idx, &cfg, &mut scratch);
    let a = res.aln.expect("2-SNP read must map");
    assert_eq!(a.score, 280);
    assert_eq!(res.mapq, 60);
}

#[test]
fn test_read_len_estimation_and_short_read_cli_auto_r() {
    use std::process::Command;
    use strobe_rs::mapper::estimate_read_len_for_input;

    let mut rng = XorShift64(0x7777_8888_9999_aaaa);
    let ref_seq = rng.random_dna(4000);
    let ref_path = temp_path("short_r_ref.fa");
    let fq_path = temp_path("short_r_50bp.fq");
    let out_sam = temp_path("short_r_out.sam");

    fs::write(
        &ref_path,
        format!(">chr1\n{}\n", std::str::from_utf8(&ref_seq).unwrap()),
    )
    .unwrap();
    {
        let mut f = fs::File::create(&fq_path).unwrap();
        for i in 0..40 {
            let start = 200 + i * 70;
            let seq = &ref_seq[start..start + 50];
            writeln!(
                f,
                "@s{}\n{}\n+\n{}",
                i,
                std::str::from_utf8(seq).unwrap(),
                "I".repeat(50)
            )
            .unwrap();
        }
    }

    let est = estimate_read_len_for_input(
        &ReadInput::SingleEnd(fq_path.to_string_lossy().into_owned()),
        500,
    )
    .unwrap();
    assert_eq!(est, Some(50));
    let sp = StrobeParams::from_read_len(est.unwrap());
    assert_eq!((sp.w_min, sp.w_max), (2, 6));

    // Run CLI without -r: must auto-estimate r=50 -> (w_min=2, w_max=6) and map more
    // 50 bp reads than forcing -r 150 -> (w_min=3, w_max=9).
    let out_sam_150 = temp_path("short_r_out_150.sam");
    let status = Command::new(env!("CARGO_BIN_EXE_strobe-rs"))
        .args([
            "map",
            "-t",
            "1",
            "-o",
            out_sam.to_str().unwrap(),
            ref_path.to_str().unwrap(),
            fq_path.to_str().unwrap(),
        ])
        .status()
        .unwrap();
    assert!(status.success(), "strobe-rs CLI map failed on 50 bp reads");

    let status_150 = Command::new(env!("CARGO_BIN_EXE_strobe-rs"))
        .args([
            "map",
            "-r",
            "150",
            "-t",
            "1",
            "-o",
            out_sam_150.to_str().unwrap(),
            ref_path.to_str().unwrap(),
            fq_path.to_str().unwrap(),
        ])
        .status()
        .unwrap();
    assert!(status_150.success(), "strobe-rs CLI map -r 150 failed");

    let count_mapped = |path: &std::path::Path| -> usize {
        fs::read_to_string(path)
            .unwrap()
            .lines()
            .filter(|l| !l.starts_with('@'))
            .filter(|l| {
                let flag: u16 = l.split('\t').nth(1).unwrap().parse().unwrap();
                (flag & 0x4) == 0
            })
            .count()
    };
    let mapped_auto = count_mapped(&out_sam);
    let mapped_150 = count_mapped(&out_sam_150);
    assert!(
        mapped_auto >= mapped_150 && mapped_auto >= 38,
        "auto -r should map at least as many 50-bp reads as -r 150 (auto={}, r150={})",
        mapped_auto,
        mapped_150
    );

    let _ = fs::remove_file(&ref_path);
    let _ = fs::remove_file(&fq_path);
    let _ = fs::remove_file(&out_sam);
    let _ = fs::remove_file(&out_sam_150);
}

#[test]
fn test_wrong_length_fastq_quality_rejected_with_invalid_data() {
    use std::io::Cursor;
    use strobe_rs::seq::FastqReader;

    let short_qual = b"@r1\nACGTACGT\n+\nIIII\n";
    let mut r_short = FastqReader::from_bufread(Box::new(Cursor::new(&short_qual[..])));
    let err1 = r_short
        .next_record(false)
        .expect_err("shorter quality line must return Err");
    assert_eq!(err1.kind(), std::io::ErrorKind::InvalidData);

    let long_qual = b"@r2\nACGT\n+\nIIIIIIII\n";
    let mut r_long = FastqReader::from_bufread(Box::new(Cursor::new(&long_qual[..])));
    let err2 = r_long
        .next_record(false)
        .expect_err("longer quality line must return Err");
    assert_eq!(err2.kind(), std::io::ErrorKind::InvalidData);
}

#[test]
fn test_zero_length_read_emits_star_seq_and_qual_valid_sam() {
    use std::process::Command;

    let mut rng = XorShift64(0x5555_6666_7777_8888);
    let ref_seq = rng.random_dna(2000);
    let idx = StrobeIndex::build(
        vec![RefContig {
            name: "chr1".to_string(),
            seq: ref_seq,
        }],
        StrobeParams::default(),
        1,
    )
    .unwrap();

    let z_fq = temp_path("zero_len.fq");
    fs::write(&z_fq, "@z0\n\n+\n\n").unwrap();

    let cfg = MapConfig {
        threads: 1,
        align: AlignConfig::default(),
        aemb: false,
        omit_unmapped: false,
        rg: ReadGroup::default(),
        cmdline: "strobe-rs map zero".to_string(),
    };
    let mut sam_out = Vec::new();
    let stats = run_mapping(
        &idx,
        &ReadInput::SingleEnd(z_fq.to_string_lossy().into_owned()),
        &cfg,
        &mut sam_out,
    )
    .unwrap();
    assert_eq!(stats.total_reads, 1);
    assert_eq!(stats.mapped_reads, 0);

    let sam_str = String::from_utf8(sam_out).unwrap();
    let aln_line = sam_str.lines().find(|l| !l.starts_with('@')).unwrap();
    assert_eq!(aln_line, "z0\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*");

    let sam_path = temp_path("zero_len_check.sam");
    let bam_path = temp_path("zero_len_check.bam");
    fs::write(&sam_path, &sam_str).unwrap();
    if let Ok(status) = Command::new("samtools")
        .args(["view", "-bS", "-o"])
        .arg(&bam_path)
        .arg(&sam_path)
        .status()
    {
        assert!(status.success(), "samtools view must accept zero-length SAM record");
    }

    let _ = fs::remove_file(&z_fq);
    let _ = fs::remove_file(&sam_path);
    let _ = fs::remove_file(&bam_path);
}

#[test]
fn test_paired_end_detects_trailing_r2_and_mismatched_qnames() {
    let mut rng = XorShift64(0xaaaa_bbbb_cccc_dddd);
    let ref_seq = rng.random_dna(3000);
    let idx = StrobeIndex::build(
        vec![RefContig {
            name: "chr1".to_string(),
            seq: ref_seq.clone(),
        }],
        StrobeParams::default(),
        2,
    )
    .unwrap();

    let s1 = std::str::from_utf8(&ref_seq[200..350]).unwrap();
    let s2 = std::str::from_utf8(&ref_seq[400..550]).unwrap();
    let q = "I".repeat(150);

    // Case 1: Extra trailing record in R2 after R1 EOF.
    let r1_extra = temp_path("pe_r1_short.fq");
    let r2_extra = temp_path("pe_r2_long.fq");
    fs::write(&r1_extra, format!("@pair1/1\n{}\n+\n{}\n", s1, q)).unwrap();
    fs::write(
        &r2_extra,
        format!("@pair1/2\n{}\n+\n{}\n@pair2/2\n{}\n+\n{}\n", s2, q, s2, q),
    )
    .unwrap();

    let cfg = MapConfig {
        threads: 2,
        align: AlignConfig::default(),
        aemb: false,
        omit_unmapped: false,
        rg: ReadGroup::default(),
        cmdline: "strobe-rs map pe".to_string(),
    };
    let mut out = Vec::new();
    let err_extra = run_mapping(
        &idx,
        &ReadInput::PairedEnd(
            r1_extra.to_string_lossy().into_owned(),
            r2_extra.to_string_lossy().into_owned(),
        ),
        &cfg,
        &mut out,
    )
    .expect_err("extra R2 record after R1 EOF must return Err");
    assert_eq!(err_extra.kind(), std::io::ErrorKind::InvalidData);

    // Case 2: Mismatched mate QNAMEs.
    let r1_mis = temp_path("pe_r1_mis.fq");
    let r2_mis = temp_path("pe_r2_mis.fq");
    fs::write(&r1_mis, format!("@readA/1\n{}\n+\n{}\n", s1, q)).unwrap();
    fs::write(&r2_mis, format!("@readB/2\n{}\n+\n{}\n", s2, q)).unwrap();

    out.clear();
    let err_mis = run_mapping(
        &idx,
        &ReadInput::PairedEnd(
            r1_mis.to_string_lossy().into_owned(),
            r2_mis.to_string_lossy().into_owned(),
        ),
        &cfg,
        &mut out,
    )
    .expect_err("mismatched paired-end mate QNAMEs must return Err");
    assert_eq!(err_mis.kind(), std::io::ErrorKind::InvalidData);

    let _ = fs::remove_file(&r1_extra);
    let _ = fs::remove_file(&r2_extra);
    let _ = fs::remove_file(&r1_mis);
    let _ = fs::remove_file(&r2_mis);
}

#[test]
fn test_pe_sam_field_level_validation_and_samtools_check() {
    use std::process::Command;

    let mut rng = XorShift64(0x1234_9876_5555_aaaa);
    let ref_seq = rng.random_dna(8000);
    let idx = StrobeIndex::build(
        vec![RefContig {
            name: "chr_val".to_string(),
            seq: ref_seq.clone(),
        }],
        StrobeParams::default(),
        2,
    )
    .unwrap();

    // Pair 1: concordant FR pair: R1 at 1000..1150 (+), R2 at 1250..1400 (-) -> TLEN = +400 / -400.
    // Pair 2: half-mapped pair (R1 mapped at 3000..3150 (+), R2 unmapped) -> retained under -U.
    // Pair 3: both-unmapped pair -> omitted under -U.
    let r1_path = temp_path("sam_val_r1.fq");
    let r2_path = temp_path("sam_val_r2.fq");
    let q150 = "I".repeat(150);
    let p1_r1 = std::str::from_utf8(&ref_seq[1000..1150]).unwrap();
    let p1_r2_rc = revcomp(&ref_seq[1250..1400]);
    let p1_r2 = std::str::from_utf8(&p1_r2_rc).unwrap();
    let p2_r1 = std::str::from_utf8(&ref_seq[3000..3150]).unwrap();
    let unmap_seq = "N".repeat(150);

    fs::write(
        &r1_path,
        format!(
            "@pair_ok/1\n{p1_r1}\n+\n{q150}\n\
             @pair_half/1\n{p2_r1}\n+\n{q150}\n\
             @pair_none/1\n{unmap_seq}\n+\n{q150}\n"
        ),
    )
    .unwrap();
    fs::write(
        &r2_path,
        format!(
            "@pair_ok/2\n{p1_r2}\n+\n{q150}\n\
             @pair_half/2\n{unmap_seq}\n+\n{q150}\n\
             @pair_none/2\n{unmap_seq}\n+\n{q150}\n"
        ),
    )
    .unwrap();

    let cfg = MapConfig {
        threads: 2,
        align: AlignConfig::default(),
        aemb: false,
        omit_unmapped: true,
        rg: ReadGroup {
            id: Some("rg1".to_string()),
            tags: vec!["SM:s1".to_string()],
        },
        cmdline: "strobe-rs map -U".to_string(),
    };
    let mut sam_out = Vec::new();
    run_mapping(
        &idx,
        &ReadInput::PairedEnd(
            r1_path.to_string_lossy().into_owned(),
            r2_path.to_string_lossy().into_owned(),
        ),
        &cfg,
        &mut sam_out,
    )
    .unwrap();

    let sam_str = String::from_utf8(sam_out).unwrap();
    let alns: Vec<Vec<&str>> = sam_str
        .lines()
        .filter(|l| !l.starts_with('@'))
        .map(|l| l.split('\t').collect())
        .collect();
    // pair_ok (2 records) + pair_half (2 records); pair_none omitted by -U.
    assert_eq!(alns.len(), 4, "expected 4 SAM records, got:\n{}", sam_str);

    // Pair 1 R1: flag=99 (0x1|0x2|0x20|0x40), pos=1001, cigar=150M, rnext==, pnext=1251, tlen=400.
    assert_eq!(alns[0][0], "pair_ok");
    assert_eq!(alns[0][1].parse::<u16>().unwrap(), 99);
    assert_eq!(alns[0][2], "chr_val");
    assert_eq!(alns[0][3], "1001");
    assert_eq!(alns[0][4].parse::<u8>().unwrap(), 60);
    assert_eq!(alns[0][5], "150M");
    assert_eq!(alns[0][6], "=");
    assert_eq!(alns[0][7], "1251");
    assert_eq!(alns[0][8], "400");
    assert!(alns[0][11..].contains(&"NM:i:0"));
    assert!(alns[0][11..].contains(&"AS:i:300"));
    assert!(alns[0][11..].contains(&"RG:Z:rg1"));

    // Pair 1 R2: flag=147 (0x1|0x2|0x10|0x80), pos=1251, cigar=150M, rnext==, pnext=1001, tlen=-400.
    assert_eq!(alns[1][0], "pair_ok");
    assert_eq!(alns[1][1].parse::<u16>().unwrap(), 147);
    assert_eq!(alns[1][2], "chr_val");
    assert_eq!(alns[1][3], "1251");
    assert_eq!(alns[1][4].parse::<u8>().unwrap(), 60);
    assert_eq!(alns[1][5], "150M");
    assert_eq!(alns[1][6], "=");
    assert_eq!(alns[1][7], "1001");
    assert_eq!(alns[1][8], "-400");

    // Pair 2 R1 (mapped) & R2 (unmapped mate kept under -U, placed at R1's coordinate).
    assert_eq!(alns[2][0], "pair_half");
    assert_eq!(alns[2][1].parse::<u16>().unwrap(), 0x1 | 0x8 | 0x40);
    assert_eq!(alns[2][2], "chr_val");
    assert_eq!(alns[2][3], "3001");
    assert_eq!(alns[2][5], "150M");
    assert_eq!(alns[2][6], "=");
    assert_eq!(alns[2][7], "3001");
    assert_eq!(alns[2][8], "0");

    assert_eq!(alns[3][0], "pair_half");
    assert_eq!(alns[3][1].parse::<u16>().unwrap(), 0x1 | 0x4 | 0x80);
    assert_eq!(alns[3][2], "chr_val");
    assert_eq!(alns[3][3], "3001");
    assert_eq!(alns[3][5], "*");
    assert_eq!(alns[3][6], "=");
    assert_eq!(alns[3][7], "3001");
    assert_eq!(alns[3][8], "0");

    // Validate SAM via upstream samtools view & quickcheck when available.
    let sam_path = temp_path("sam_val_out.sam");
    let bam_path = temp_path("sam_val_out.bam");
    fs::write(&sam_path, &sam_str).unwrap();
    if let Ok(st) = Command::new("samtools")
        .args(["view", "-bS", "-o"])
        .arg(&bam_path)
        .arg(&sam_path)
        .status()
    {
        assert!(st.success(), "samtools view failed on paired-end SAM");
        let qc = Command::new("samtools")
            .args(["quickcheck", "-v"])
            .arg(&bam_path)
            .status()
            .unwrap();
        assert!(qc.success(), "samtools quickcheck failed on paired-end BAM");
    }

    let _ = fs::remove_file(&r1_path);
    let _ = fs::remove_file(&r2_path);
    let _ = fs::remove_file(&sam_path);
    let _ = fs::remove_file(&bam_path);
}

#[test]
fn test_multithread_sam_and_aemb_determinism() {
    let mut rng = XorShift64(0x3141_5926_5358_9793);
    let contigs: Vec<RefContig> = (0..4)
        .map(|i| RefContig {
            name: format!("det_ctg_{}", i),
            seq: rng.random_dna(5000),
        })
        .collect();
    let idx = StrobeIndex::build(contigs.clone(), StrobeParams::default(), 2).unwrap();

    let r1_path = temp_path("det_r1.fq");
    let r2_path = temp_path("det_r2.fq");
    {
        let mut f1 = fs::File::create(&r1_path).unwrap();
        let mut f2 = fs::File::create(&r2_path).unwrap();
        let q = "I".repeat(150);
        for i in 0..400usize {
            let cid = i % contigs.len();
            let start = (i * 37) % 4400;
            let s1 = &contigs[cid].seq[start..start + 150];
            let s2 = revcomp(&contigs[cid].seq[start + 200..start + 350]);
            writeln!(f1, "@d{}/1\n{}\n+\n{}", i, std::str::from_utf8(s1).unwrap(), q).unwrap();
            writeln!(f2, "@d{}/2\n{}\n+\n{}", i, std::str::from_utf8(&s2).unwrap(), q).unwrap();
        }
    }

    let input = ReadInput::PairedEnd(
        r1_path.to_string_lossy().into_owned(),
        r2_path.to_string_lossy().into_owned(),
    );

    // 1. SAM determinism: -t 1 vs -t 4 must be byte-for-byte identical.
    let mut sam_t1 = Vec::new();
    let mut sam_t4 = Vec::new();
    let cfg_sam_1 = MapConfig {
        threads: 1,
        align: AlignConfig::default(),
        aemb: false,
        omit_unmapped: false,
        rg: ReadGroup::default(),
        cmdline: "strobe-rs map det".to_string(),
    };
    let mut cfg_sam_4 = cfg_sam_1.clone();
    cfg_sam_4.threads = 4;
    run_mapping(&idx, &input, &cfg_sam_1, &mut sam_t1).unwrap();
    run_mapping(&idx, &input, &cfg_sam_4, &mut sam_t4).unwrap();
    assert_eq!(sam_t1, sam_t4, "SAM output must be identical across -t 1 and -t 4");

    // 2. --aemb determinism: -t 1 vs -t 4 must be byte-for-byte identical.
    let mut aemb_t1 = Vec::new();
    let mut aemb_t4 = Vec::new();
    let cfg_aemb_1 = MapConfig {
        threads: 1,
        align: AlignConfig::default(),
        aemb: true,
        omit_unmapped: false,
        rg: ReadGroup::default(),
        cmdline: "strobe-rs map --aemb det".to_string(),
    };
    let mut cfg_aemb_4 = cfg_aemb_1.clone();
    cfg_aemb_4.threads = 4;
    run_mapping(&idx, &input, &cfg_aemb_1, &mut aemb_t1).unwrap();
    run_mapping(&idx, &input, &cfg_aemb_4, &mut aemb_t4).unwrap();
    assert_eq!(aemb_t1, aemb_t4, "--aemb output must be identical across -t 1 and -t 4");

    let _ = fs::remove_file(&r1_path);
    let _ = fs::remove_file(&r2_path);
}

#[test]
fn test_empty_reference_and_u32_max_contig_rejected() {
    use strobe_rs::index::validate_contig_len;
    use strobe_rs::seq::load_fasta;

    // Contig > u32::MAX must fail with InvalidData.
    assert_eq!(
        validate_contig_len("ok", u32::MAX as usize).unwrap(),
        u32::MAX
    );
    let err_len = validate_contig_len("too_big", (u32::MAX as usize) + 1)
        .expect_err("contig > u32::MAX must be rejected");
    assert_eq!(err_len.kind(), std::io::ErrorKind::InvalidData);

    // Empty contig list and 0-length-only contigs must fail in StrobeIndex::build.
    let err_empty = StrobeIndex::build(Vec::new(), StrobeParams::default(), 1)
        .err()
        .expect("empty contig vec must fail");
    assert_eq!(err_empty.kind(), std::io::ErrorKind::InvalidData);

    let err_zero = StrobeIndex::build(
        vec![RefContig {
            name: "empty".to_string(),
            seq: Vec::new(),
        }],
        StrobeParams::default(),
        1,
    )
    .err()
    .expect("0-length-only reference must fail");
    assert_eq!(err_zero.kind(), std::io::ErrorKind::InvalidData);

    // Empty FASTA file must fail in load_fasta and CLI.
    let empty_fa = temp_path("empty_ref.fa");
    fs::write(&empty_fa, "").unwrap();
    let err_fa = load_fasta(empty_fa.to_str().unwrap())
        .expect_err("empty reference FASTA must fail in load_fasta");
    assert_eq!(err_fa.kind(), std::io::ErrorKind::InvalidData);

    let status = std::process::Command::new(env!("CARGO_BIN_EXE_strobe-rs"))
        .args(["index", empty_fa.to_str().unwrap()])
        .output()
        .unwrap();
    assert!(
        !status.status.success(),
        "strobe-rs index must fail on empty reference FASTA"
    );

    let _ = fs::remove_file(&empty_fa);
}

#[test]
fn test_strobe_path_collision_preserves_inputs() {
    use std::process::Command;

    let bin = env!("CARGO_BIN_EXE_strobe-rs");
    let ref_fa = temp_path("coll_ref.fa");
    let q1 = temp_path("coll_q1.fq");
    let q2 = temp_path("coll_q2.fq");
    let ref_bytes = b">c1\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n";
    let q1_bytes = b"@r1/1\nACGTACGTACGT\n+\nIIIIIIIIIIII\n";
    let q2_bytes = b"@r1/2\nTGCATGCATGCA\n+\nJJJJJJJJJJJJ\n";
    fs::write(&ref_fa, ref_bytes).unwrap();
    fs::write(&q1, q1_bytes).unwrap();
    fs::write(&q2, q2_bytes).unwrap();

    // Same query path as -o (single-end, paired mate 2, and reference).
    let cases = vec![
        vec!["map", ref_fa.to_str().unwrap(), q1.to_str().unwrap(), "-o", q1.to_str().unwrap()],
        vec![
            "map",
            ref_fa.to_str().unwrap(),
            q1.to_str().unwrap(),
            q2.to_str().unwrap(),
            "-o",
            q2.to_str().unwrap(),
        ],
        vec!["map", ref_fa.to_str().unwrap(), q1.to_str().unwrap(), "-o", ref_fa.to_str().unwrap()],
        vec!["index", ref_fa.to_str().unwrap(), "-o", ref_fa.to_str().unwrap()],
    ];
    for args in cases {
        let out = Command::new(bin).args(&args).output().unwrap();
        assert!(!out.status.success(), "collision must fail for {:?}", args);
        assert_eq!(fs::read(&ref_fa).unwrap(), ref_bytes);
        assert_eq!(fs::read(&q1).unwrap(), q1_bytes);
        assert_eq!(fs::read(&q2).unwrap(), q2_bytes);
    }

    #[cfg(unix)]
    {
        let hard = temp_path("coll_hard.fq");
        let sym = temp_path("coll_sym.fq");
        let _ = fs::remove_file(&hard);
        let _ = fs::remove_file(&sym);
        fs::hard_link(&q1, &hard).unwrap();
        std::os::unix::fs::symlink(&q2, &sym).unwrap();

        let out_h = Command::new(bin)
            .args([
                "map",
                ref_fa.to_str().unwrap(),
                q1.to_str().unwrap(),
                "-o",
                hard.to_str().unwrap(),
            ])
            .output()
            .unwrap();
        assert!(!out_h.status.success(), "hard-link collision must fail");
        assert_eq!(fs::read(&q1).unwrap(), q1_bytes);

        let out_s = Command::new(bin)
            .args([
                "map",
                ref_fa.to_str().unwrap(),
                q1.to_str().unwrap(),
                q2.to_str().unwrap(),
                "-o",
                sym.to_str().unwrap(),
            ])
            .output()
            .unwrap();
        assert!(!out_s.status.success(), "symlink collision on mate 2 must fail");
        assert_eq!(fs::read(&q2).unwrap(), q2_bytes);

        let _ = fs::remove_file(&hard);
        let _ = fs::remove_file(&sym);
    }

    let _ = fs::remove_file(&ref_fa);
    let _ = fs::remove_file(&q1);
    let _ = fs::remove_file(&q2);
}

#[test]
fn test_strobe_gzip_output_checked_finish_and_roundtrip() {
    use std::io::Read;
    use std::process::Command;

    let bin = env!("CARGO_BIN_EXE_strobe-rs");
    let ref_fa = temp_path("gz_out_ref.fa");
    let q1 = temp_path("gz_out_q1.fq");
    let out_gz = temp_path("gz_out_res.sam.gz");
    fs::write(&ref_fa, ">c1\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n").unwrap();
    fs::write(&q1, "@r1\nACGTACGTACGT\n+\nIIIIIIIIIIII\n").unwrap();

    // 1. Successful gzip round-trip.
    let ok = Command::new(bin)
        .args([
            "map",
            "-t",
            "1",
            ref_fa.to_str().unwrap(),
            q1.to_str().unwrap(),
            "-o",
            out_gz.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(ok.status.success(), "{}", String::from_utf8_lossy(&ok.stderr));
    let mut gr = strobe_rs::gz::GzReader::open(&out_gz).unwrap();
    let mut sam = String::new();
    gr.read_to_string(&mut sam).unwrap();
    assert!(sam.contains("@HD\tVN:1.6"), "missing SAM header in gzip output");
    assert!(sam.contains("\nr1\t"), "missing read record in gzip output");

    // 2. Small buffered gzip write whose finalization fails on /dev/full must exit non-zero.
    #[cfg(unix)]
    if std::path::Path::new("/dev/full").exists() {
        let full_gz = temp_path("gz_out_full.sam.gz");
        let _ = fs::remove_file(&full_gz);
        std::os::unix::fs::symlink("/dev/full", &full_gz).unwrap();
        let bad = Command::new(bin)
            .args([
                "map",
                "-t",
                "1",
                ref_fa.to_str().unwrap(),
                q1.to_str().unwrap(),
                "-o",
                full_gz.to_str().unwrap(),
            ])
            .output()
            .unwrap();
        assert!(
            !bad.status.success(),
            "gzip close error to /dev/full must exit non-zero"
        );
        let _ = fs::remove_file(&full_gz);
    }

    let _ = fs::remove_file(&ref_fa);
    let _ = fs::remove_file(&q1);
    let _ = fs::remove_file(&out_gz);
}

#[test]
fn test_strobe_threaded_sam_write_failure_exits_without_deadlock() {
    use std::io::Write;
    use std::sync::mpsc;
    use std::time::Duration;

    /// Accepts SAM header bytes then fails with ENOSPC-equivalent error on the first body write.
    struct FailAfterHeader {
        writes: usize,
    }
    impl Write for FailAfterHeader {
        fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
            self.writes += 1;
            if self.writes <= 4 {
                Ok(buf.len())
            } else {
                Err(std::io::Error::new(
                    std::io::ErrorKind::Other,
                    "simulated ENOSPC on SAM body write",
                ))
            }
        }
        fn flush(&mut self) -> std::io::Result<()> {
            Ok(())
        }
    }

    let mut rng = XorShift64(0x55aa_1234_9988_7766);
    let ref_seq = rng.random_dna(500);
    let idx = std::sync::Arc::new(
        StrobeIndex::build(
            vec![RefContig {
                name: "c1".to_string(),
                seq: ref_seq,
            }],
            StrobeParams::default(),
            1,
        )
        .unwrap(),
    );

    // Generate > queue capacity of chunks (40,000 empty FASTA records: 10 SE chunks, 20 PE chunks).
    let big_fa = temp_path("deadlock_big.fa");
    {
        let mut s = String::with_capacity(40_000 * 10);
        for i in 0..40_000 {
            s.push_str(&format!(">r{i}\n\n"));
        }
        fs::write(&big_fa, s).unwrap();
    }

    let cfg = MapConfig {
        threads: 2,
        align: AlignConfig::default(),
        aemb: false,
        omit_unmapped: false,
        rg: ReadGroup::default(),
        cmdline: "strobe-rs map -t 2".to_string(),
    };

    // Single-end threaded write failure must finish promptly under 5s with I/O error.
    let (tx_se, rx_se) = mpsc::channel();
    let idx_se = idx.clone();
    let cfg_se = cfg.clone();
    let p_se = big_fa.to_string_lossy().into_owned();
    std::thread::spawn(move || {
        let mut w = FailAfterHeader { writes: 0 };
        let res = run_mapping(&idx_se, &ReadInput::SingleEnd(p_se), &cfg_se, &mut w);
        let _ = tx_se.send(res);
    });
    let res_se = rx_se
        .recv_timeout(Duration::from_secs(5))
        .expect("threaded SE SAM write failure deadlocked");
    assert!(res_se.is_err(), "expected I/O error in threaded SE mode");

    // Paired-end threaded write failure must finish promptly under 5s with I/O error.
    let (tx_pe, rx_pe) = mpsc::channel();
    let idx_pe = idx.clone();
    let cfg_pe = cfg.clone();
    let p1 = big_fa.to_string_lossy().into_owned();
    let p2 = big_fa.to_string_lossy().into_owned();
    std::thread::spawn(move || {
        let mut w = FailAfterHeader { writes: 0 };
        let res = run_mapping(&idx_pe, &ReadInput::PairedEnd(p1, p2), &cfg_pe, &mut w);
        let _ = tx_pe.send(res);
    });
    let res_pe = rx_pe
        .recv_timeout(Duration::from_secs(5))
        .expect("threaded PE SAM write failure deadlocked");
    assert!(res_pe.is_err(), "expected I/O error in threaded PE mode");

    let _ = fs::remove_file(&big_fa);
}

#[test]
fn test_strobe_rejects_conflicting_inputs_and_overflowing_numeric_flags() {
    use std::process::Command;

    let bin = env!("CARGO_BIN_EXE_strobe-rs");
    let ref_fa = temp_path("cli_val_ref.fa");
    let q1 = temp_path("cli_val_q1.fq");
    let q2 = temp_path("cli_val_q2.fq");
    fs::write(&ref_fa, ">c1\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n").unwrap();
    fs::write(&q1, "@r1/1\nACGTACGTACGT\n+\nIIIIIIIIIIII\n").unwrap();
    fs::write(&q2, "@r1/2\nTGCATGCATGCA\n+\nJJJJJJJJJJJJ\n").unwrap();

    // 1. Conflicting or extra query input specifications must fail with diagnostic.
    let bad_input_cases = vec![
        // Positional query + -2 missing.fq
        vec!["map", ref_fa.to_str().unwrap(), q1.to_str().unwrap(), "-2", "missing.fq"],
        // --interleaved with 3 positional query files
        vec![
            "map",
            "--interleaved",
            ref_fa.to_str().unwrap(),
            q1.to_str().unwrap(),
            q2.to_str().unwrap(),
            "missing.fq",
        ],
        // 3 positional query files without --interleaved
        vec![
            "map",
            ref_fa.to_str().unwrap(),
            q1.to_str().unwrap(),
            q2.to_str().unwrap(),
            "missing.fq",
        ],
        // --interleaved with both -1 and -2
        vec![
            "map",
            "--interleaved",
            ref_fa.to_str().unwrap(),
            "-1",
            q1.to_str().unwrap(),
            "-2",
            q2.to_str().unwrap(),
        ],
        // -2 without -1
        vec!["map", ref_fa.to_str().unwrap(), "-2", q2.to_str().unwrap()],
    ];
    for args in bad_input_cases {
        let out = Command::new(bin).args(&args).output().unwrap();
        assert!(
            !out.status.success(),
            "conflicting input flags must fail for {:?}",
            args
        );
        assert!(
            !out.stderr.is_empty(),
            "expected error diagnostic on stderr for {:?}",
            args
        );
    }

    // 2. Numeric flags exceeding i32::MAX (2^31 and 2^32) must be rejected without wrapping.
    for flag in ["-A", "-B", "-O", "-E", "-L", "--min-score"] {
        for bad_val in ["2147483648", "4294967295", "4294967296", "-1"] {
            let out = Command::new(bin)
                .args([
                    "map",
                    flag,
                    bad_val,
                    ref_fa.to_str().unwrap(),
                    q1.to_str().unwrap(),
                ])
                .output()
                .unwrap();
            assert!(
                !out.status.success(),
                "{flag} {bad_val} must be rejected instead of wrapping"
            );
        }
    }

    let _ = fs::remove_file(&ref_fa);
    let _ = fs::remove_file(&q1);
    let _ = fs::remove_file(&q2);
}

#[test]
fn test_partial_strobe1_recovers_clipped_and_divergent_reads() {
    let mut rng = XorShift64(0x55aa_1122_3344_7788);
    let ref_seq = rng.random_dna(8000);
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
    let mut scratch = AlignScratch::new();

    // 1. 3'-aligned 55-bp fragment with 96 bp of unrelated leading sequence (96S55M):
    // too short for a full 2-strobe match in some windows, recovered via partial strobe-1 lookup.
    let mut seq_clip = rng.random_dna(96);
    seq_clip.extend_from_slice(&ref_seq[3000..3055]);
    let rec_clip = FastqRecord {
        name: b"clipped_55".to_vec(),
        seq: seq_clip,
        qual: vec![b'I'; 151],
    };
    let res_clip = map_single_read(&rec_clip, &idx, &cfg, &mut scratch);
    let aln_clip = res_clip
        .aln
        .expect("partial strobe-1 lookup must recover 96S55M read");
    assert_eq!(aln_clip.pos, 3000);
    assert!(!aln_clip.is_rev);
    assert_eq!(aln_clip.nm, 0);

    // 2. Divergent 151-bp read with 1 SNP every 25 bp (6 SNPs total):
    // destroys most 2-strobe pairs while preserving individual 20-bp syncmers.
    let mut seq_div = ref_seq[5000..5151].to_vec();
    for p in (12..151).step_by(25) {
        seq_div[p] = if seq_div[p] == b'A' { b'G' } else { b'A' };
    }
    let rec_div = FastqRecord {
        name: b"div_6snp".to_vec(),
        seq: revcomp(&seq_div),
        qual: vec![b'I'; 151],
    };
    let res_div = map_single_read(&rec_div, &idx, &cfg, &mut scratch);
    let aln_div = res_div
        .aln
        .expect("partial strobe-1 lookup must recover 6-SNP reverse read");
    assert_eq!(aln_div.pos, 5000);
    assert!(aln_div.is_rev);
    assert_eq!(aln_div.nm, 6);
}
