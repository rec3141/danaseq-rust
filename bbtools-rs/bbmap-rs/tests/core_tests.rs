//! Comprehensive unit and integration tests for `bbmap-rs`.

use bbmap_rs::align::{align_pair, align_single, AlignConfig, AlignScratch, AmbigMode};
use bbmap_rs::covstats::CovAccumulator;
use bbmap_rs::dehost::{
    run_dehost, BlockedBloomIndex, DehostFilterConfig, DehostIndexConfig, SplitWriter,
};
use bbmap_rs::gz::open_writer;
use bbmap_rs::minimizer::{extract_minimizers_ascii, MinimizerIndex};
use bbmap_rs::sam::SortOrder;
use bbmap_rs::seq::{
    quality_trim_bounds, revcomp, Contig, FastqReader, FastqRecord, PackedSeq, QTrimMode, ReadInput,
};
use bbmap_rs::{run_map, MapConfig};
use std::io::Write;
use std::path::PathBuf;

/// Deterministic xorshift64 PRNG for reproducible synthetic sequences.
struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.0 = x;
        x
    }
    fn seq(&mut self, len: usize) -> Vec<u8> {
        const BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];
        (0..len).map(|_| BASES[(self.next() & 3) as usize]).collect()
    }
    fn mutate_snps(&mut self, seq: &[u8], n_snps: usize) -> Vec<u8> {
        const BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];
        let mut out = seq.to_vec();
        for _ in 0..n_snps {
            let pos = (self.next() as usize) % out.len();
            let orig = out[pos];
            let mut alt = BASES[(self.next() & 3) as usize];
            if alt == orig {
                alt = match orig {
                    b'A' => b'C',
                    b'C' => b'G',
                    b'G' => b'T',
                    _ => b'A',
                };
            }
            out[pos] = alt;
        }
        out
    }
}

fn temp_dir(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("bbmap_rs_test_{}_{}", name, std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

fn mk_rec(name: &str, seq: &[u8]) -> FastqRecord {
    FastqRecord {
        header: name.as_bytes().to_vec(),
        seq: seq.to_vec(),
        qual: vec![b'I'; seq.len()],
    }
}

#[test]
fn test_packed_seq_and_n_mask() {
    let raw = b"ACGTNNacgtGGCC";
    let packed = PackedSeq::from_ascii(raw);
    assert_eq!(packed.len, raw.len());
    assert_eq!(packed.acgt_count, 12);
    assert_eq!(packed.gc_count, 8);
    assert!((packed.gc_fraction() - (8.0 / 12.0)).abs() < 1e-9);

    let mut unpacked = Vec::new();
    packed.unpack_slice(0, packed.len, &mut unpacked);
    assert_eq!(&unpacked, b"ACGTNNACGTGGCC");

    packed.unpack_slice(4, 10, &mut unpacked);
    assert_eq!(&unpacked, b"NNACGT");
}

#[test]
fn test_minimizer_rc_symmetry_and_index_lookup() {
    let mut rng = Rng(0x1234_5678_9abc_def0);
    let seq = rng.seq(2000);
    let rc = revcomp(&seq);

    let mut m_fwd = Vec::new();
    let mut m_rc = Vec::new();
    extract_minimizers_ascii(&seq, 17, 7, &mut m_fwd);
    extract_minimizers_ascii(&rc, 17, 7, &mut m_rc);
    assert!(!m_fwd.is_empty());
    assert_eq!(m_fwd.len(), m_rc.len());

    // Every forward minimizer hash must appear in the reverse-complement minimizer set.
    let rc_hashes: std::collections::HashSet<u64> = m_rc.iter().map(|m| m.hash).collect();
    for m in &m_fwd {
        assert!(rc_hashes.contains(&m.hash));
    }

    let contigs = vec![
        Contig {
            name: "c1".into(),
            seq: PackedSeq::from_ascii(&seq),
        },
        Contig {
            name: "c2".into(),
            seq: PackedSeq::from_ascii(&rng.seq(1500)),
        },
    ];
    let idx = MinimizerIndex::build(contigs, 17, 7, 500, 2);
    assert!(idx.num_unique_keys() > 200);
    for m in &m_fwd {
        assert!(!idx.lookup(m.hash).is_empty());
    }
}

#[test]
fn test_forward_rc_and_indel_cigar_nm() {
    let mut rng = Rng(0xdead_beef_cafe_1111);
    let ref_seq = rng.seq(4000);
    let contigs = vec![Contig {
        name: "ctg1".into(),
        seq: PackedSeq::from_ascii(&ref_seq),
    }];
    let idx = MinimizerIndex::build(contigs, 17, 7, 500, 2);
    let cfg = AlignConfig::default();
    let mut scratch = AlignScratch::new();

    // 1. Exact forward read at pos 500
    let r_fwd = mk_rec("r_fwd", &ref_seq[500..650]);
    let alns = align_single(&r_fwd, &idx, &cfg, &mut scratch);
    assert_eq!(alns.len(), 1);
    assert_eq!(alns[0].pos, 500);
    assert!(!alns[0].is_rev);
    assert_eq!(alns[0].nm, 0);
    assert_eq!(bbmap_rs::align::format_cigar(&alns[0].cigar), "150M");

    // 2. Exact reverse-complement read from pos 1200..1350
    let rc_read_seq = revcomp(&ref_seq[1200..1350]);
    let r_rc = mk_rec("r_rc", &rc_read_seq);
    let alns = align_single(&r_rc, &idx, &cfg, &mut scratch);
    assert_eq!(alns.len(), 1);
    assert_eq!(alns[0].pos, 1200);
    assert!(alns[0].is_rev);
    assert_eq!(alns[0].nm, 0);
    assert_eq!(bbmap_rs::align::format_cigar(&alns[0].cigar), "150M");

    // 3. Read with 3 known SNPs at positions 20, 75, 130
    let mut snp_seq = ref_seq[1800..1950].to_vec();
    for &p in &[20usize, 75, 130] {
        snp_seq[p] = if snp_seq[p] == b'A' { b'T' } else { b'A' };
    }
    let r_snp = mk_rec("r_snp", &snp_seq);
    let alns = align_single(&r_snp, &idx, &cfg, &mut scratch);
    assert_eq!(alns.len(), 1);
    assert_eq!(alns[0].pos, 1800);
    assert_eq!(alns[0].nm, 3);
    assert_eq!(bbmap_rs::align::format_cigar(&alns[0].cigar), "150M");

    // 4. Read with a 5 bp insertion in the middle
    let mut ins_seq = Vec::new();
    ins_seq.extend_from_slice(&ref_seq[2400..2475]);
    ins_seq.extend_from_slice(b"ACGTA");
    ins_seq.extend_from_slice(&ref_seq[2475..2550]);
    let r_ins = mk_rec("r_ins", &ins_seq);
    let alns = align_single(&r_ins, &idx, &cfg, &mut scratch);
    assert_eq!(alns.len(), 1);
    assert_eq!(alns[0].pos, 2400);
    assert_eq!(alns[0].nm, 5);
    assert!(
        bbmap_rs::align::format_cigar(&alns[0].cigar).contains("5I"),
        "expected 5I in cigar, got {}",
        bbmap_rs::align::format_cigar(&alns[0].cigar)
    );

    // 5. Read with a 7 bp deletion in the middle
    let mut del_seq = Vec::new();
    del_seq.extend_from_slice(&ref_seq[3000..3075]);
    del_seq.extend_from_slice(&ref_seq[3082..3157]);
    let r_del = mk_rec("r_del", &del_seq);
    let alns = align_single(&r_del, &idx, &cfg, &mut scratch);
    assert_eq!(alns.len(), 1);
    assert_eq!(alns[0].pos, 3000);
    assert_eq!(alns[0].nm, 7);
    assert!(
        bbmap_rs::align::format_cigar(&alns[0].cigar).contains("7D"),
        "expected 7D in cigar, got {}",
        bbmap_rs::align::format_cigar(&alns[0].cigar)
    );

    // 6. Read overhanging left contig edge by 60 bp (negative est_pos) with a 2 bp deletion in aligned part
    let mut ov_seq = rng.seq(60);
    ov_seq.extend_from_slice(&ref_seq[0..45]);
    ov_seq.extend_from_slice(&ref_seq[47..92]);
    let r_ov = mk_rec("r_left_overhang", &ov_seq);
    let alns = align_single(&r_ov, &idx, &cfg, &mut scratch);
    assert_eq!(alns.len(), 1);
    assert_eq!(alns[0].pos, 0);
    assert!(bbmap_rs::align::format_cigar(&alns[0].cigar).starts_with("60S"));
}

#[test]
fn test_qtrim_untrim_cigar_invariant() {
    let mut rng = Rng(0x5555_aaaa_7777_8888);
    let ref_seq = rng.seq(3000);
    let contigs = vec![Contig {
        name: "c1".into(),
        seq: PackedSeq::from_ascii(&ref_seq),
    }];
    let idx = MinimizerIndex::build(contigs, 17, 7, 500, 2);

    // Build a reverse-strand read with 12 bp garbage + Q2 at 5' end and 8 bp garbage + Q2 at 3' end.
    let core_rc = revcomp(&ref_seq[1000..1130]);
    let mut seq = Vec::new();
    seq.extend_from_slice(b"GGGGGGGGGGGG"); // 12 bp junk left
    seq.extend_from_slice(&core_rc);
    seq.extend_from_slice(b"CCCCCCCC"); // 8 bp junk right

    let mut qual = Vec::new();
    qual.extend_from_slice(&[b'#'; 12]); // Phred 2
    qual.extend_from_slice(&[b'I'; 130]); // Phred 40
    qual.extend_from_slice(&[b'#'; 8]); // Phred 2

    let (ts, te) = quality_trim_bounds(&qual, QTrimMode::Both, 10.0);
    assert_eq!((ts, te), (12, 142));

    let rec = FastqRecord {
        header: b"qtrim_rc".to_vec(),
        seq,
        qual,
    };
    let mut cfg = AlignConfig::default();
    cfg.qtrim_mode = QTrimMode::Both;
    cfg.trimq = 10.0;
    cfg.untrim = true;

    let mut scratch = AlignScratch::new();
    let alns = align_single(&rec, &idx, &cfg, &mut scratch);
    assert_eq!(alns.len(), 1);
    assert!(alns[0].is_rev);
    assert_eq!(alns[0].pos, 1000);
    assert_eq!(alns[0].nm, 0);
    // On reverse strand, original right trim (8) becomes leading 8S and left trim (12) becomes trailing 12S.
    assert_eq!(bbmap_rs::align::format_cigar(&alns[0].cigar), "8S130M12S");
    let cigar_qlen: u32 = alns[0]
        .cigar
        .iter()
        .filter(|op| matches!(op.op, b'M' | b'I' | b'S'))
        .map(|op| op.len)
        .sum();
    assert_eq!(cigar_qlen as usize, rec.seq.len());
}

#[test]
fn test_paired_end_mate_rescue() {
    let mut rng = Rng(0x9999_8888_7777_6666);
    let ref_seq = rng.seq(5000);
    let contigs = vec![Contig {
        name: "ctg_rescue".into(),
        seq: PackedSeq::from_ascii(&ref_seq),
    }];
    let idx = MinimizerIndex::build(contigs, 19, 7, 500, 2);
    let mut cfg = AlignConfig::default();
    cfg.minid = 0.88;
    let mut scratch = AlignScratch::new();

    // R1 is clean forward at 1000..1150.
    let r1 = mk_rec("pair1/1", &ref_seq[1000..1150]);

    // R2 is reverse at 1300..1450 with an interior SNP every 15 bp (9 SNPs -> 94.0% identity,
    // zero exact 19-mers so global minimizer seeding misses it, requiring 11-mer mate rescue!).
    let mut r2_ref_oriented = ref_seq[1300..1450].to_vec();
    for pos in (14..145).step_by(15) {
        r2_ref_oriented[pos] = if r2_ref_oriented[pos] == b'A' { b'C' } else { b'A' };
    }
    let r2 = mk_rec("pair1/2", &revcomp(&r2_ref_oriented));

    // Verify R2 alone misses global k=19 index.
    assert!(align_single(&r2, &idx, &cfg, &mut scratch).is_empty());

    // Paired alignment must rescue R2 into a proper FR pair!
    let pair = align_pair(&r1, &r2, &idx, &cfg, &mut scratch);
    assert!(pair.proper_pair, "expected mate rescue to form proper pair");
    assert_eq!(pair.r1_alns.len(), 1);
    assert_eq!(pair.r2_alns.len(), 1);
    assert_eq!(pair.r1_alns[0].pos, 1000);
    assert_eq!(pair.r2_alns[0].pos, 1300);
    assert!(!pair.r1_alns[0].is_rev);
    assert!(pair.r2_alns[0].is_rev);
    assert_eq!(pair.r2_alns[0].nm, 9);
}

#[test]
fn test_ambig_all_vs_best() {
    let mut rng = Rng(0x2222_3333_4444_5555);
    let seq = rng.seq(2000);
    let contigs = vec![
        Contig {
            name: "dupA".into(),
            seq: PackedSeq::from_ascii(&seq),
        },
        Contig {
            name: "dupB".into(),
            seq: PackedSeq::from_ascii(&seq),
        },
    ];
    let idx = MinimizerIndex::build(contigs, 17, 7, 500, 2);
    let r = mk_rec("ambig_read", &seq[400..550]);
    let mut scratch = AlignScratch::new();

    let mut cfg_best = AlignConfig::default();
    cfg_best.ambig = AmbigMode::Best;
    let alns_best = align_single(&r, &idx, &cfg_best, &mut scratch);
    assert_eq!(alns_best.len(), 1);
    assert_eq!(alns_best[0].mapq, 0);

    let mut cfg_all = AlignConfig::default();
    cfg_all.ambig = AmbigMode::All;
    let alns_all = align_single(&r, &idx, &cfg_all, &mut scratch);
    assert_eq!(alns_all.len(), 2);
    assert!(!alns_all[0].is_secondary);
    assert!(alns_all[1].is_secondary);
    assert_eq!(alns_all[0].mapq, 0);
    assert_eq!(alns_all[1].mapq, 0);
}

#[test]
fn test_covstats_and_covhist_exact_math() {
    // 100 bp contig with 50% GC (50 G, 50 A).
    let mut seq = Vec::with_capacity(100);
    for i in 0..100 {
        seq.push(if i % 2 == 0 { b'G' } else { b'A' });
    }
    let contigs = vec![Contig {
        name: "c_exact".into(),
        seq: PackedSeq::from_ascii(&seq),
    }];
    let acc = CovAccumulator::new(&contigs);

    // Tile depth 2 across [0..50) (two plus reads) and depth 4 across [50..80) (four minus reads),
    // leaving [80..100) uncovered (depth 0).
    let mk_aln = |pos: u32, len: u32, is_rev: bool| bbmap_rs::align::Alignment {
        contig_id: 0,
        pos,
        ref_end: pos + len,
        is_rev,
        score: (len * 2) as i32,
        nm: 0,
        matches: len,
        aligned_cols: len,
        identity: 1.0,
        mapq: 60,
        is_secondary: false,
        cigar: vec![bbmap_rs::align::CigarOp { len, op: b'M' }],
        emit_trim_left: 0,
        emit_trim_right: 0,
    };

    for _ in 0..2 {
        acc.record_alignment(&mk_aln(0, 50, false), &seq[0..50]);
    }
    for _ in 0..4 {
        acc.record_alignment(&mk_aln(50, 30, true), &seq[50..80]);
    }

    let (stats, hist) = acc.finalize(&contigs);
    assert_eq!(stats.len(), 1);
    let s = &stats[0];

    // Total depth sum = 50*2 + 30*4 + 20*0 = 220 -> avg_fold = 2.20
    assert!((s.avg_fold - 2.20).abs() < 1e-9);
    assert_eq!(s.length, 100);
    assert!((s.ref_gc - 0.50).abs() < 1e-9);
    assert_eq!(s.covered_bases, 80);
    assert!((s.covered_percent - 80.0).abs() < 1e-9);
    assert_eq!(s.plus_reads, 2);
    assert_eq!(s.minus_reads, 4);
    assert!((s.read_gc - 0.50).abs() < 1e-9);
    // Sorted depths: 20 zeros, 50 twos, 30 fours -> index 50 is 2.
    assert_eq!(s.median_fold, 2);
    // Variance = (20*0 + 50*4 + 30*16)/100 - 2.2^2 = 6.80 - 4.84 = 1.96 -> std_dev = 1.40
    assert!((s.std_dev - 1.40).abs() < 1e-9);

    assert_eq!(hist.get(&0), Some(&20));
    assert_eq!(hist.get(&2), Some(&50));
    assert_eq!(hist.get(&4), Some(&30));
    let total_hist_bases: u64 = hist.values().sum();
    assert_eq!(total_hist_bases, 100);
}

#[test]
fn test_dehost_bbidx_roundtrip_and_sensitivity_specificity() {
    let dir = temp_dir("dehost");
    let host_fa = dir.join("host.fa.gz");
    let idx_path = dir.join("host.bbidx");
    let in_fq = dir.join("mixed.fq.gz");
    let outu_fq = dir.join("clean.fq.gz");
    let outm_fq = dir.join("host_matched.fq.gz");

    let mut rng = Rng(0xfeed_face_0123_4567);
    let host_seq = rng.seq(100_000);
    let microbe_seq = rng.seq(100_000);

    // Write gzipped host FASTA.
    {
        let mut w = open_writer(host_fa.to_str().unwrap()).unwrap();
        writeln!(w, ">chr_host").unwrap();
        w.write_all(&host_seq).unwrap();
        writeln!(w).unwrap();
        w.flush().unwrap();
    }

    // Build and serialize .bbidx, then reload from disk.
    let idx_cfg = DehostIndexConfig {
        k: 31,
        w: 1,
        bits_per_kmer: 14,
        max_ram_bytes: 64 * 1024 * 1024,
        threads: 2,
    };
    let idx_built = BlockedBloomIndex::build_from_fasta(host_fa.to_str().unwrap(), &idx_cfg).unwrap();
    idx_built.save(&idx_path).unwrap();
    let idx = BlockedBloomIndex::load(&idx_path).unwrap();
    assert_eq!(idx.k, 31);
    assert_eq!(idx.ref_bp, 100_000);

    // Create 200 microbial pairs + 100 spiked host pairs (with 2% SNPs) + 10 chimeric pairs
    // (R1 host, R2 microbe -> must route BOTH to outm to preserve pairing!).
    {
        let mut w = open_writer(in_fq.to_str().unwrap()).unwrap();
        let qual = vec![b'I'; 150];
        for i in 0..200 {
            let p1 = (rng.next() as usize) % (microbe_seq.len() - 400);
            let r1 = &microbe_seq[p1..p1 + 150];
            let r2 = revcomp(&microbe_seq[p1 + 200..p1 + 350]);
            writeln!(w, "@microbe_{}/1", i).unwrap();
            w.write_all(r1).unwrap();
            writeln!(w, "\n+").unwrap();
            w.write_all(&qual).unwrap();
            writeln!(w, "\n@microbe_{}/2", i).unwrap();
            w.write_all(&r2).unwrap();
            writeln!(w, "\n+").unwrap();
            w.write_all(&qual).unwrap();
            writeln!(w).unwrap();
        }
        for i in 0..100 {
            let p1 = (rng.next() as usize) % (host_seq.len() - 400);
            let r1 = rng.mutate_snps(&host_seq[p1..p1 + 150], 3);
            let r2 = revcomp(&rng.mutate_snps(&host_seq[p1 + 200..p1 + 350], 3));
            writeln!(w, "@host_{}/1", i).unwrap();
            w.write_all(&r1).unwrap();
            writeln!(w, "\n+").unwrap();
            w.write_all(&qual).unwrap();
            writeln!(w, "\n@host_{}/2", i).unwrap();
            w.write_all(&r2).unwrap();
            writeln!(w, "\n+").unwrap();
            w.write_all(&qual).unwrap();
            writeln!(w).unwrap();
        }
        for i in 0..10 {
            let ph = (rng.next() as usize) % (host_seq.len() - 200);
            let pm = (rng.next() as usize) % (microbe_seq.len() - 200);
            let r1 = &host_seq[ph..ph + 150];
            let r2 = &microbe_seq[pm..pm + 150];
            writeln!(w, "@chim_{}/1", i).unwrap();
            w.write_all(r1).unwrap();
            writeln!(w, "\n+").unwrap();
            w.write_all(&qual).unwrap();
            writeln!(w, "\n@chim_{}/2", i).unwrap();
            w.write_all(r2).unwrap();
            writeln!(w, "\n+").unwrap();
            w.write_all(&qual).unwrap();
            writeln!(w).unwrap();
        }
        w.flush().unwrap();
    }

    let mut input = ReadInput::open(in_fq.to_str().unwrap(), None, Some(true)).unwrap();
    let outu = SplitWriter::open(Some(outu_fq.to_str().unwrap()), None).unwrap();
    let outm = SplitWriter::open(Some(outm_fq.to_str().unwrap()), None).unwrap();
    let fcfg = DehostFilterConfig {
        min_hits: 2,
        min_id: 0.90,
        threads: 2,
    };
    let stats = run_dehost(&idx, &mut input, outu, outm, &fcfg).unwrap();

    assert_eq!(stats.total_units, 310);
    assert_eq!(stats.total_reads, 620);
    // Expect all 110 host+chimeric pairs in outm and all 200 microbial pairs in outu.
    assert_eq!(stats.host_units, 110, "expected 100% host+chimeric sensitivity");
    assert_eq!(stats.clean_units, 200, "expected 100% microbial specificity");

    // Verify strict pair preservation in both gzipped output files.
    let mut ru = FastqReader::open(outu_fq.to_str().unwrap()).unwrap();
    let mut clean_pairs = 0usize;
    while let Some(a) = ru.next_record().unwrap() {
        let b = ru.next_record().unwrap().expect("clean output must be paired");
        assert_eq!(a.qname(), b.qname());
        assert!(std::str::from_utf8(a.qname()).unwrap().starts_with("microbe_"));
        clean_pairs += 1;
    }
    assert_eq!(clean_pairs, 200);

    let mut rm = FastqReader::open(outm_fq.to_str().unwrap()).unwrap();
    let mut host_pairs = 0usize;
    while let Some(a) = rm.next_record().unwrap() {
        let b = rm.next_record().unwrap().expect("host output must be paired");
        assert_eq!(a.qname(), b.qname());
        host_pairs += 1;
    }
    assert_eq!(host_pairs, 110);

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn test_end_to_end_map_coordinate_sort_and_empty_ref() {
    let dir = temp_dir("e2e_map");
    let ref_fa = dir.join("asm.fa");
    let r1_fq = dir.join("r1.fq.gz");
    let r2_fq = dir.join("r2.fq.gz");
    let sam_out = dir.join("out.sam");
    let covstats_out = dir.join("covstats.txt");
    let covhist_out = dir.join("covhist.txt");

    let mut rng = Rng(0xabcd_ef01_2345_6789);
    let c1 = rng.seq(3000);
    let c2 = rng.seq(2000);
    {
        let mut f = std::fs::File::create(&ref_fa).unwrap();
        writeln!(f, ">contig_1\n{}\n>contig_2\n{}", std::str::from_utf8(&c1).unwrap(), std::str::from_utf8(&c2).unwrap()).unwrap();
    }
    {
        let mut w1 = open_writer(r1_fq.to_str().unwrap()).unwrap();
        let mut w2 = open_writer(r2_fq.to_str().unwrap()).unwrap();
        let q = "I".repeat(120);
        // Emit pair on contig_2 first, then pair on contig_1 to verify coordinate sorting.
        writeln!(w1, "@p2/1\n{}\n+\n{}", std::str::from_utf8(&c2[500..620]).unwrap(), q).unwrap();
        writeln!(w2, "@p2/2\n{}\n+\n{}", std::str::from_utf8(&revcomp(&c2[700..820])).unwrap(), q).unwrap();
        writeln!(w1, "@p1/1\n{}\n+\n{}", std::str::from_utf8(&c1[200..320]).unwrap(), q).unwrap();
        writeln!(w2, "@p1/2\n{}\n+\n{}", std::str::from_utf8(&revcomp(&c1[400..520])).unwrap(), q).unwrap();
        w1.flush().unwrap();
        w2.flush().unwrap();
    }

    let cfg = MapConfig {
        ref_path: ref_fa.to_str().unwrap().to_string(),
        in1: r1_fq.to_str().unwrap().to_string(),
        in2: Some(r2_fq.to_str().unwrap().to_string()),
        interleaved: None,
        out_sam: Some(sam_out.to_str().unwrap().to_string()),
        covstats_path: Some(covstats_out.to_str().unwrap().to_string()),
        covhist_path: Some(covhist_out.to_str().unwrap().to_string()),
        k: 17,
        w: 7,
        max_occ: 500,
        threads: 2,
        sort_order: SortOrder::Coordinate,
        overwrite: true,
        align: AlignConfig::default(),
        cmdline: "bbmap-rs test".to_string(),
    };
    let stats = run_map(&cfg).unwrap();
    assert_eq!(stats.total_reads, 4);
    assert_eq!(stats.mapped_reads, 4);
    assert_eq!(stats.proper_pairs, 2);

    // Verify coordinate ordering in SAM (contig_1 records appear before contig_2 records).
    let sam_text = std::fs::read_to_string(&sam_out).unwrap();
    assert!(sam_text.contains("@HD\tVN:1.6\tSO:coordinate"));
    let data_lines: Vec<&str> = sam_text.lines().filter(|l| !l.starts_with('@')).collect();
    assert_eq!(data_lines.len(), 4);
    let rnames: Vec<&str> = data_lines.iter().map(|l| l.split('\t').nth(2).unwrap()).collect();
    assert_eq!(rnames, vec!["contig_1", "contig_1", "contig_2", "contig_2"]);

    // Verify covstats header matches BBMap exactly.
    let cov_text = std::fs::read_to_string(&covstats_out).unwrap();
    assert_eq!(
        cov_text.lines().next().unwrap(),
        "#ID\tAvg_fold\tLength\tRef_GC\tCovered_percent\tCovered_bases\tPlus_reads\tMinus_reads\tRead_GC\tMedian_fold\tStd_Dev"
    );

    // Empty reference assembly edge case.
    let empty_fa = dir.join("empty.fa");
    std::fs::File::create(&empty_fa).unwrap();
    let mut empty_cfg = cfg.clone();
    empty_cfg.ref_path = empty_fa.to_str().unwrap().to_string();
    empty_cfg.out_sam = Some(dir.join("empty.sam").to_str().unwrap().to_string());
    let estats = run_map(&empty_cfg).unwrap();
    assert_eq!(estats.contigs, 0);
    assert_eq!(estats.mapped_reads, 0);

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn test_dehost_minimizer_mode_w3() {
    let dir = temp_dir("dehost_w3");
    let host_fa = dir.join("host.fa");
    let mut rng = Rng(0x7777_1111_2222_3333);
    let host_seq = rng.seq(80_000);
    let microbe_seq = rng.seq(80_000);
    std::fs::write(&host_fa, format!(">h1\n{}\n", std::str::from_utf8(&host_seq).unwrap())).unwrap();

    let idx_cfg = DehostIndexConfig {
        k: 31,
        w: 3,
        bits_per_kmer: 14,
        max_ram_bytes: 32 * 1024 * 1024,
        threads: 2,
    };
    let idx = BlockedBloomIndex::build_from_fasta(host_fa.to_str().unwrap(), &idx_cfg).unwrap();
    assert_eq!(idx.w, 3);

    let fcfg = DehostFilterConfig {
        min_hits: 2,
        min_id: 0.90,
        threads: 2,
    };
    let mut min_buf = Vec::new();
    let mut tp = 0usize;
    let mut fp = 0usize;
    for _ in 0..200 {
        let p = (rng.next() as usize) % (host_seq.len() - 200);
        let r = rng.mutate_snps(&host_seq[p..p + 150], 3);
        if idx.is_host_read(&r, &fcfg, &mut min_buf) {
            tp += 1;
        }
        let pm = (rng.next() as usize) % (microbe_seq.len() - 200);
        if idx.is_host_read(&microbe_seq[pm..pm + 150], &fcfg, &mut min_buf) {
            fp += 1;
        }
    }
    assert!(tp >= 198, "expected >=99% sensitivity in w=3 mode, got {}/200", tp);
    assert_eq!(fp, 0, "expected 0 false positives in w=3 mode, got {}/200", fp);

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn test_cli_bbtools_kv_dropin() {
    let dir = temp_dir("cli_kv");
    let ref_fa = dir.join("asm.fa");
    let reads_fq = dir.join("interleaved.fq.gz");
    let sam_out = dir.join("mapped.sam");
    let covstats = dir.join("covstats.txt");
    let covhist = dir.join("covhist.txt");
    let idx_path = dir.join("host.bbidx");
    let outu = dir.join("clean.fq.gz");
    let outm = dir.join("host.fq.gz");

    let mut rng = Rng(0x3141_5926_5358_9793);
    let c1 = rng.seq(3000);
    let decoy = rng.seq(3000);
    std::fs::write(&ref_fa, format!(">ctgA\n{}\n", std::str::from_utf8(&c1).unwrap())).unwrap();

    {
        let mut w = open_writer(reads_fq.to_str().unwrap()).unwrap();
        let q = "I".repeat(150);
        // 20 pairs from ctgA + 20 pairs from decoy
        for i in 0..20 {
            let p = 100 + i * 80;
            writeln!(w, "@hit_{}/1\n{}\n+\n{}", i, std::str::from_utf8(&c1[p..p + 150]).unwrap(), q).unwrap();
            writeln!(w, "@hit_{}/2\n{}\n+\n{}", i, std::str::from_utf8(&revcomp(&c1[p + 180..p + 330])).unwrap(), q).unwrap();
        }
        for i in 0..20 {
            let p = 100 + i * 80;
            writeln!(w, "@bg_{}/1\n{}\n+\n{}", i, std::str::from_utf8(&decoy[p..p + 150]).unwrap(), q).unwrap();
            writeln!(w, "@bg_{}/2\n{}\n+\n{}", i, std::str::from_utf8(&revcomp(&decoy[p + 180..p + 330])).unwrap(), q).unwrap();
        }
        w.flush().unwrap();
    }

    let bin = env!("CARGO_BIN_EXE_bbmap-rs");

    // 1. Bare BBTools mapping invocation matching danaSeq mapping.nf flags
    let status = std::process::Command::new(bin)
        .args([
            "-Xmx32g",
            &format!("in={}", reads_fq.display()),
            &format!("ref={}", ref_fa.display()),
            &format!("out={}", sam_out.display()),
            "nodisk",
            "maxindel=200",
            "minid=90",
            "qtrim=10",
            "untrim",
            "ambig=all",
            &format!("covhist={}", covhist.display()),
            &format!("covstats={}", covstats.display()),
            "ow=t",
            "t=2",
        ])
        .status()
        .unwrap();
    assert!(status.success(), "BBTools-style map CLI failed");
    assert!(sam_out.exists() && covstats.exists() && covhist.exists());

    // 2. Build .bbidx then run bare BBTools removehuman-style invocation
    let status_idx = std::process::Command::new(bin)
        .args([
            "index",
            &format!("ref={}", ref_fa.display()),
            &format!("out={}", idx_path.display()),
            "t=2",
        ])
        .status()
        .unwrap();
    assert!(status_idx.success(), "index CLI failed");

    let status_dh = std::process::Command::new(bin)
        .args([
            "-Xmx32g",
            &format!("in={}", reads_fq.display()),
            &format!("outu={}", outu.display()),
            &format!("outm={}", outm.display()),
            &format!("path={}", idx_path.display()),
            "t=2",
        ])
        .status()
        .unwrap();
    assert!(status_dh.success(), "BBTools-style dehost CLI failed");

    let mut ru = FastqReader::open(outu.to_str().unwrap()).unwrap();
    let mut u_cnt = 0;
    while ru.next_record().unwrap().is_some() {
        u_cnt += 1;
    }
    let mut rm = FastqReader::open(outm.to_str().unwrap()).unwrap();
    let mut m_cnt = 0;
    while rm.next_record().unwrap().is_some() {
        m_cnt += 1;
    }
    assert_eq!(u_cnt, 40, "expected 20 clean pairs (40 reads)");
    assert_eq!(m_cnt, 40, "expected 20 host pairs (40 reads)");

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn test_cli_fasta_reads_bam_error_unknown_opt_and_ambig_modes() {
    let dir = temp_dir("cli_edge_cases");
    let mut rng = Rng(0x3141_5926_5358_9793);
    let rep = rng.seq(2500);

    let ref_fa = dir.join("ref.fa");
    {
        let mut f = std::fs::File::create(&ref_fa).unwrap();
        writeln!(f, ">contigA").unwrap();
        f.write_all(&rep).unwrap();
        writeln!(f).unwrap();
        writeln!(f, ">contigB").unwrap();
        f.write_all(&rep).unwrap();
        writeln!(f).unwrap();
    }

    // FASTA input reads (multi-line FASTA)
    let reads_fa = dir.join("reads.fa");
    {
        let mut f = std::fs::File::create(&reads_fa).unwrap();
        for i in 0..30 {
            let s = &rep[100 + i * 20..250 + i * 20];
            writeln!(f, ">fa_read_{i}").unwrap();
            f.write_all(&s[..75]).unwrap();
            writeln!(f).unwrap();
            f.write_all(&s[75..]).unwrap();
            writeln!(f).unwrap();
        }
    }

    let bin = env!("CARGO_BIN_EXE_bbmap-rs");

    // 1. FASTA read input with ambig=toss leaves all 30 repeat reads unmapped
    let sam_toss = dir.join("toss.sam");
    let st = std::process::Command::new(bin)
        .args([
            "map",
            &format!("ref={}", ref_fa.display()),
            &format!("in={}", reads_fa.display()),
            &format!("out={}", sam_toss.display()),
            "ambig=toss",
            "t=2",
        ])
        .status()
        .unwrap();
    assert!(st.success(), "map on FASTA input failed");
    let toss_txt = std::fs::read_to_string(&sam_toss).unwrap();
    let toss_alns: Vec<&str> = toss_txt.lines().filter(|l| !l.starts_with('@')).collect();
    assert_eq!(toss_alns.len(), 30);
    for line in &toss_alns {
        let cols: Vec<&str> = line.split('\t').collect();
        let flag: u16 = cols[1].parse().unwrap();
        assert_ne!(flag & 4, 0, "ambig=toss should mark tied read unmapped: {line}");
    }

    // 2. ambig=random distributes across contigA and contigB identically for t=1 and t=2
    let sam_r1 = dir.join("rand_t1.sam");
    let sam_r2 = dir.join("rand_t2.sam");
    for (out, thr) in [(&sam_r1, "t=1"), (&sam_r2, "t=2")] {
        let st = std::process::Command::new(bin)
            .args([
                "map",
                &format!("ref={}", ref_fa.display()),
                &format!("in={}", reads_fa.display()),
                &format!("out={}", out.display()),
                "ambig=random",
                thr,
            ])
            .status()
            .unwrap();
        assert!(st.success());
    }
    let r1_str = std::fs::read_to_string(&sam_r1).unwrap();
    let r1_body: Vec<&str> = r1_str.lines().filter(|l| !l.starts_with('@')).collect();
    let r2_str = std::fs::read_to_string(&sam_r2).unwrap();
    let r2_body: Vec<&str> = r2_str.lines().filter(|l| !l.starts_with('@')).collect();
    assert_eq!(r1_body, r2_body, "ambig=random must be identical across thread counts");
    let cnt_a = r2_body.iter().filter(|l| l.split('\t').nth(2) == Some("contigA")).count();
    let cnt_b = r2_body.iter().filter(|l| l.split('\t').nth(2) == Some("contigB")).count();
    assert!(cnt_a > 5 && cnt_b > 5, "ambig=random should spread hits: A={cnt_a} B={cnt_b}");

    // 3. .bam output path fails cleanly instead of writing plain SAM into .bam
    let bam_out = dir.join("bad.bam");
    let out_bam = std::process::Command::new(bin)
        .args([
            "map",
            &format!("ref={}", ref_fa.display()),
            &format!("in={}", reads_fa.display()),
            &format!("out={}", bam_out.display()),
        ])
        .output()
        .unwrap();
    assert!(!out_bam.status.success(), ".bam output must fail cleanly");
    assert!(
        String::from_utf8_lossy(&out_bam.stderr).contains("BAM"),
        "expected BAM diagnostic on stderr"
    );

    // 4. Unknown key=value option fails cleanly
    let out_unk = std::process::Command::new(bin)
        .args([
            "map",
            &format!("ref={}", ref_fa.display()),
            &format!("in={}", reads_fa.display()),
            "out=null",
            "totallyunknownflag=123",
        ])
        .output()
        .unwrap();
    assert!(!out_unk.status.success(), "unknown option must fail cleanly");
    assert!(
        String::from_utf8_lossy(&out_unk.stderr).contains("totallyunknownflag"),
        "expected unknown option name on stderr"
    );

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn test_dehost_bbidx_deterministic_across_threads() {
    let dir = temp_dir("dehost_det");
    let mut rng = Rng(0xfeed_face_cafe_babe);
    // Exceeds the 131_072 bp parallel chunk threshold to exercise multi-threaded minimizer extraction.
    let mut seq = rng.seq(160_000);
    // Insert an interior N run crossing potential chunk boundaries.
    for b in &mut seq[40_000..40_050] {
        *b = b'N';
    }
    let host_fa = dir.join("host.fa");
    {
        let mut f = std::fs::File::create(&host_fa).unwrap();
        writeln!(f, ">chr_long").unwrap();
        f.write_all(&seq).unwrap();
        writeln!(f).unwrap();
    }

    let cfg1 = DehostIndexConfig {
        k: 31,
        w: 3,
        bits_per_kmer: 14,
        max_ram_bytes: 8 * 1024 * 1024,
        threads: 1,
    };
    let cfg4 = DehostIndexConfig { threads: 4, ..cfg1 };

    let idx1 = BlockedBloomIndex::build_from_fasta(host_fa.to_str().unwrap(), &cfg1).unwrap();
    let idx4 = BlockedBloomIndex::build_from_fasta(host_fa.to_str().unwrap(), &cfg4).unwrap();

    assert_eq!(idx1.num_kmers_inserted, idx4.num_kmers_inserted);
    let p1 = dir.join("t1.bbidx");
    let p4 = dir.join("t4.bbidx");
    idx1.save(&p1).unwrap();
    idx4.save(&p4).unwrap();
    assert_eq!(std::fs::read(&p1).unwrap(), std::fs::read(&p4).unwrap());

    let _ = std::fs::remove_dir_all(&dir);
}

#[cfg(unix)]
#[test]
fn test_map_gzip_write_propagates_dev_full_error() {
    use std::os::unix::fs::symlink;

    if !std::path::Path::new("/dev/full").exists() {
        return;
    }

    let dir = temp_dir("map_gz_full");
    let ref_fa = dir.join("ref.fa");
    let reads_fa = dir.join("reads.fa");
    let full_gz = dir.join("full.sam.gz");
    std::fs::write(&ref_fa, ">c1\nACGTACGTACGTACGTACGTACGT\n").unwrap();
    std::fs::write(&reads_fa, ">r1\nACGTACGTACGTACGTACGT\n>r2\nCGTACGTACGTACGTACGTA\n").unwrap();
    symlink("/dev/full", &full_gz).unwrap();

    let bin = env!("CARGO_BIN_EXE_bbmap-rs");
    let out = std::process::Command::new(bin)
        .args([
            "map",
            &format!("ref={}", ref_fa.display()),
            &format!("in={}", reads_fa.display()),
            &format!("out={}", full_gz.display()),
            "t=1",
        ])
        .output()
        .unwrap();
    assert!(
        !out.status.success(),
        "map writing compressed SAM to /dev/full must fail"
    );

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn test_map_and_index_enforce_overwrite_refusal() {
    let dir = temp_dir("ow_refusal");
    let ref_fa = dir.join("ref.fa");
    let reads_fa = dir.join("reads.fa");
    let exist_sam = dir.join("exist.sam");
    let exist_idx = dir.join("exist.bbidx");
    std::fs::write(&ref_fa, ">c1\nACGTACGTACGTACGTACGTACGT\n").unwrap();
    std::fs::write(&reads_fa, ">r1\nACGTACGTACGTACGTACGT\n").unwrap();
    std::fs::write(&exist_sam, "SENTINEL_SAM").unwrap();
    std::fs::write(&exist_idx, "SENTINEL_IDX").unwrap();

    let bin = env!("CARGO_BIN_EXE_bbmap-rs");

    for flag in ["ow=f", "overwrite=f"] {
        let out = std::process::Command::new(bin)
            .args([
                "map",
                &format!("ref={}", ref_fa.display()),
                &format!("in={}", reads_fa.display()),
                &format!("out={}", exist_sam.display()),
                flag,
                "t=1",
            ])
            .output()
            .unwrap();
        assert!(!out.status.success(), "map with {flag} must refuse overwrite");
        assert_eq!(
            std::fs::read_to_string(&exist_sam).unwrap(),
            "SENTINEL_SAM",
            "existing SAM must remain untouched with {flag}"
        );
    }

    let out_idx = std::process::Command::new(bin)
        .args([
            "index",
            &format!("ref={}", ref_fa.display()),
            &format!("out={}", exist_idx.display()),
            "ow=f",
        ])
        .output()
        .unwrap();
    assert!(!out_idx.status.success(), "index with ow=f must refuse overwrite");
    assert_eq!(std::fs::read_to_string(&exist_idx).unwrap(), "SENTINEL_IDX");

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn test_fastq_reader_rejects_mixed_fasta_fastq_and_bad_separator() {
    let dir = temp_dir("malformed_fastx");
    let mixed = dir.join("mixed.fa");
    std::fs::write(&mixed, ">r1\nAAAAA\n@Q\nCCCCC\n+\nIIIII\n").unwrap();

    let mut r = FastqReader::open(mixed.to_str().unwrap()).unwrap();
    let err = r
        .next_record()
        .expect_err("concatenated FASTQ record inside FASTA must be rejected");
    assert_eq!(err.kind(), std::io::ErrorKind::InvalidData);

    let bad_sep = dir.join("bad_sep.fq");
    std::fs::write(&bad_sep, "@r1\nACGTACGT\nBAD\nIIIIIIII\n").unwrap();
    let mut r2 = FastqReader::open(bad_sep.to_str().unwrap()).unwrap();
    let err2 = r2
        .next_record()
        .expect_err("FASTQ record with non-'+' separator must be rejected");
    assert_eq!(err2.kind(), std::io::ErrorKind::InvalidData);

    let _ = std::fs::remove_dir_all(&dir);
}

