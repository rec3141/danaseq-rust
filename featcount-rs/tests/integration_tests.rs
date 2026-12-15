use std::fs::{self, File};
use std::io::{Cursor, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};

use featcount_rs::annotation::{
    load_annotation, parse_annotation_reader, AnnotationConfig, Strand,
};
use featcount_rs::bam::{AlignReader, AlignRecord, CigarMode, DecodeOptions};
use featcount_rs::count::{
    compute_normalizations, count_bams, write_count_outputs, CountConfig, StrandMode,
};
use featcount_rs::depths::{compute_gene_depths, write_gene_depths, GeneDepthConfig};
use featcount_rs::zlib::compress_bgzf;

static NEXT_TMP: AtomicU64 = AtomicU64::new(1);

fn temp_dir(label: &str) -> PathBuf {
    let id = NEXT_TMP.fetch_add(1, Ordering::Relaxed);
    let p = std::env::temp_dir().join(format!(
        "featcount_rs_test_{}_{}_{}",
        label,
        std::process::id(),
        id
    ));
    let _ = fs::remove_dir_all(&p);
    fs::create_dir_all(&p).unwrap();
    p
}

/// Encodes a BAM binary record into `out` following SAMv1 specification.
#[allow(clippy::too_many_arguments)]
fn push_bam_record(
    out: &mut Vec<u8>,
    ref_id: i32,
    pos: i32,
    mapq: u8,
    flag: u16,
    next_ref_id: i32,
    next_pos: i32,
    tlen: i32,
    qname: &str,
    cigar_ops: &[u32],
    seq_len: usize,
    aux: &[u8],
) {
    let l_read_name = qname.len() + 1;
    let n_cigar_op = cigar_ops.len();
    let seq_bytes = (seq_len + 1) / 2;
    let block_size = 32 + l_read_name + n_cigar_op * 4 + seq_bytes + seq_len + aux.len();

    out.extend_from_slice(&(block_size as u32).to_le_bytes());
    out.extend_from_slice(&ref_id.to_le_bytes());
    out.extend_from_slice(&pos.to_le_bytes());
    out.push(l_read_name as u8);
    out.push(mapq);
    out.extend_from_slice(&0u16.to_le_bytes()); // bin
    out.extend_from_slice(&(n_cigar_op as u16).to_le_bytes());
    out.extend_from_slice(&flag.to_le_bytes());
    out.extend_from_slice(&(seq_len as u32).to_le_bytes());
    out.extend_from_slice(&next_ref_id.to_le_bytes());
    out.extend_from_slice(&next_pos.to_le_bytes());
    out.extend_from_slice(&tlen.to_le_bytes());
    out.extend_from_slice(qname.as_bytes());
    out.push(0);
    for &op in cigar_ops {
        out.extend_from_slice(&op.to_le_bytes());
    }
    out.resize(out.len() + seq_bytes, 0x11); // 'A' packed nibbles
    out.resize(out.len() + seq_len, 30); // Phred Q30
    out.extend_from_slice(aux);
}

fn cigar_op(len: u32, op_code: u32) -> u32 {
    (len << 4) | (op_code & 0xF)
}

fn make_nh_aux(nh: u32) -> Vec<u8> {
    let mut aux = Vec::new();
    aux.extend_from_slice(b"NHi");
    aux.extend_from_slice(&(nh as i32).to_le_bytes());
    aux
}

fn write_bgzf_bam_with_sort(
    path: &Path,
    contigs: &[(&str, u32)],
    records_bytes: &[u8],
    coordinate_sorted: bool,
) {
    let mut raw = Vec::new();
    raw.extend_from_slice(b"BAM\x01");
    let hdr_text = if coordinate_sorted {
        "@HD\tVN:1.6\tSO:coordinate\n"
    } else {
        "@HD\tVN:1.6\tSO:unsorted\n"
    };
    raw.extend_from_slice(&(hdr_text.len() as u32).to_le_bytes());
    raw.extend_from_slice(hdr_text.as_bytes());
    raw.extend_from_slice(&(contigs.len() as u32).to_le_bytes());
    for &(name, len) in contigs {
        let l_name = name.len() + 1;
        raw.extend_from_slice(&(l_name as u32).to_le_bytes());
        raw.extend_from_slice(name.as_bytes());
        raw.push(0);
        raw.extend_from_slice(&len.to_le_bytes());
    }
    raw.extend_from_slice(records_bytes);

    let bgzf = compress_bgzf(&raw).unwrap();
    let mut f = File::create(path).unwrap();
    f.write_all(&bgzf).unwrap();
}

fn write_bgzf_bam(path: &Path, contigs: &[(&str, u32)], records_bytes: &[u8]) {
    write_bgzf_bam_with_sort(path, contigs, records_bytes, true);
}

#[test]
fn test_gff3_gtf_saf_and_gz_parsing() {
    let gff3 = "\
##gff-version 3
chr1\tBakta\tregion\t1\t5000\t.\t+\t.\tID=chr1
chr1\tPyrodigal\tCDS\t101\t400\t.\t+\t0\tID=id1;locus_tag=GENE_1;product=Catalase%20A
chr1\tPyrodigal\tCDS\t501\t900\t.\t-\t0\tID=GENE_2
chr1\tInfernal\trRNA\t1001\t1500\t.\t+\t.\tID=RRNA_1;locus_tag=RRNA_1
##FASTA
>chr1
ACGTACGT
";
    let cfg = AnnotationConfig::for_count("CDS,rRNA", "locus_tag");
    let ann = parse_annotation_reader(Cursor::new(gff3), &cfg, false).unwrap();
    assert_eq!(ann.genes.len(), 3);
    assert_eq!(ann.genes[0].id, "GENE_1");
    assert_eq!(ann.genes[0].length, 300);
    assert_eq!(ann.genes[0].strand, Strand::Plus);
    // Fallback to ID when locus_tag is absent.
    assert_eq!(ann.genes[1].id, "GENE_2");
    assert_eq!(ann.genes[1].length, 400);
    assert_eq!(ann.genes[1].strand, Strand::Minus);
    assert_eq!(ann.genes[2].id, "RRNA_1");
    assert_eq!(ann.genes[2].feature_type, "rRNA");

    // Multi-exon GTF grouping by gene_id with overlapping exons merged cleanly.
    let gtf = "\
chr1\thavana\texon\t101\t200\t.\t+\t.\tgene_id \"ENSG0001\"; transcript_id \"ENST0001\";
chr1\thavana\texon\t151\t250\t.\t+\t.\tgene_id \"ENSG0001\"; transcript_id \"ENST0002\";
chr1\thavana\texon\t501\t600\t.\t+\t.\tgene_id \"ENSG0001\"; transcript_id \"ENST0001\";
chr1\thavana\texon\t801\t900\t.\t-\t.\tgene_id \"ENSG0002\";
";
    let gtf_cfg = AnnotationConfig::for_count("exon", "gene_id");
    let gtf_ann = parse_annotation_reader(Cursor::new(gtf), &gtf_cfg, false).unwrap();
    assert_eq!(gtf_ann.genes.len(), 2);
    assert_eq!(gtf_ann.genes[0].id, "ENSG0001");
    // [100,200) U [150,250) = [100,250) (150 bp) + [500,600) (100 bp) = 250 bp.
    assert_eq!(gtf_ann.genes[0].length, 250);
    assert_eq!(gtf_ann.genes[0].start, 101);
    assert_eq!(gtf_ann.genes[0].end, 600);
    assert_eq!(gtf_ann.genes[0].intervals, vec![(100, 250), (500, 600)]);

    // Gzipped GFF3 via libz gzopen.
    let dir = temp_dir("gff_gz");
    let gz_path = dir.join("test.gff3.gz");
    let gz_bytes = compress_bgzf(gff3.as_bytes()).unwrap();
    fs::write(&gz_path, gz_bytes).unwrap();
    let ann_gz = load_annotation(&gz_path, &cfg).unwrap();
    assert_eq!(ann_gz.genes.len(), 3);
    assert_eq!(ann_gz.genes[0].id, "GENE_1");

    // SAF format parsing.
    let saf = "GeneID\tChr\tStart\tEnd\tStrand\nS1\tchr1\t10\t109\t+\nS2\tchr1\t200\t399\t-\n";
    let ann_saf = parse_annotation_reader(Cursor::new(saf), &cfg, true).unwrap();
    assert_eq!(ann_saf.genes.len(), 2);
    assert_eq!(ann_saf.genes[0].length, 100);
    assert_eq!(ann_saf.genes[1].length, 200);
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_direct_bam_bgzf_decode_single_and_parallel() {
    let dir = temp_dir("bam_bgzf");
    let bam_path = dir.join("direct.bam");

    let mut recs = Vec::new();
    // Normal read with spliced CIGAR 50M100N50M and NH:i:2
    push_bam_record(
        &mut recs,
        0,
        100,
        60,
        0,
        -1,
        -1,
        0,
        "read_spliced",
        &[cigar_op(50, 0), cigar_op(100, 3), cigar_op(50, 0)],
        100,
        &make_nh_aux(2),
    );
    // Long-CIGAR sentinel read using CG:B:I auxiliary array (10M5D15M).
    let mut cg_aux = Vec::new();
    cg_aux.extend_from_slice(b"CGBI");
    cg_aux.extend_from_slice(&3u32.to_le_bytes());
    cg_aux.extend_from_slice(&cigar_op(10, 0).to_le_bytes());
    cg_aux.extend_from_slice(&cigar_op(5, 2).to_le_bytes());
    cg_aux.extend_from_slice(&cigar_op(15, 0).to_le_bytes());
    push_bam_record(
        &mut recs,
        0,
        400,
        42,
        16,
        -1,
        -1,
        0,
        "read_long_cigar",
        &[cigar_op(25, 4), cigar_op(30, 3)], // sentinel 25S30N
        25,
        &cg_aux,
    );

    write_bgzf_bam(&bam_path, &[("chr1", 5000)], &recs);

    for threads in [1usize, 2usize] {
        let mut reader = AlignReader::open(&bam_path, threads).unwrap();
        assert_eq!(reader.header().contigs.len(), 1);
        assert_eq!(reader.header().contigs[0].name, "chr1");
        assert!(reader.header().coordinate_sorted);

        let opts = DecodeOptions {
            need_qname: true,
            need_nh: true,
            cigar_mode: CigarMode::SplitOnSkip,
        };
        let mut rec = AlignRecord::default();

        assert!(reader.next_record(opts, &mut rec).unwrap());
        assert_eq!(rec.qname, b"read_spliced");
        assert_eq!(rec.nh, Some(2));
        assert_eq!(rec.blocks, vec![(100, 150), (250, 300)]);

        assert!(reader.next_record(opts, &mut rec).unwrap());
        assert_eq!(rec.qname, b"read_long_cigar");
        assert_eq!(rec.mapq, 42);
        assert!(rec.is_reverse());
        // 10M5D15M coalesced under SplitOnSkip -> [400, 430)
        assert_eq!(rec.blocks, vec![(400, 430)]);

        assert!(!reader.next_record(opts, &mut rec).unwrap());
    }

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_strand_modes_single_and_paired_end() {
    let dir = temp_dir("strand");
    let gff = "\
##gff-version 3
chr1\tsrc\tCDS\t101\t300\t.\t+\t0\tlocus_tag=PLUS_GENE
chr1\tsrc\tCDS\t101\t300\t.\t-\t0\tlocus_tag=MINUS_GENE
";
    let ann = parse_annotation_reader(
        Cursor::new(gff),
        &AnnotationConfig::for_count("CDS", "locus_tag"),
        false,
    )
    .unwrap();

    // Single-end BAM: 3 forward reads (flag=0) and 1 reverse read (flag=16) over [120, 220).
    let se_bam = dir.join("se.bam");
    let mut recs = Vec::new();
    for i in 0..3 {
        push_bam_record(
            &mut recs,
            0,
            120,
            60,
            0,
            -1,
            -1,
            0,
            &format!("f{}", i),
            &[cigar_op(100, 0)],
            100,
            &[],
        );
    }
    push_bam_record(
        &mut recs,
        0,
        120,
        60,
        16,
        -1,
        -1,
        0,
        "r0",
        &[cigar_op(100, 0)],
        100,
        &[],
    );
    write_bgzf_bam(&se_bam, &[("chr1", 1000)], &recs);

    // -s 0 (unstranded): both PLUS_GENE and MINUS_GENE overlap -> all 4 ambiguous without -O.
    let mut cfg = CountConfig::default();
    cfg.strand_mode = StrandMode::Unstranded;
    let res0 = count_bams(&ann, &[se_bam.clone()], None, &cfg, false).unwrap();
    assert_eq!(res0[0].summary.assigned, 0);
    assert_eq!(res0[0].summary.unassigned_ambiguity, 4);

    // -s 1 (forward): 3 forward -> PLUS_GENE, 1 reverse -> MINUS_GENE.
    cfg.strand_mode = StrandMode::Forward;
    let res1 = count_bams(&ann, &[se_bam.clone()], None, &cfg, false).unwrap();
    assert_eq!(res1[0].counts, vec![3.0, 1.0]);
    assert_eq!(res1[0].summary.assigned, 4);

    // -s 2 (reverse): 3 forward -> MINUS_GENE, 1 reverse -> PLUS_GENE.
    cfg.strand_mode = StrandMode::Reverse;
    let res2 = count_bams(&ann, &[se_bam], None, &cfg, false).unwrap();
    assert_eq!(res2[0].counts, vec![1.0, 3.0]);
    assert_eq!(res2[0].summary.assigned, 4);

    // Paired-end BAM: 2 FR pairs with R1 forward (0x63: paired+proper+mate_rev+R1) + R2 reverse (0x93),
    // and 1 RF pair with R1 reverse (0x53) + R2 forward (0xa3).
    let pe_bam = dir.join("pe.bam");
    let mut pe_recs = Vec::new();
    for i in 0..2 {
        let qn = format!("pair_f1r2_{}", i);
        // R1 forward at 110..210, R2 reverse at 180..280 (overlapping mates!)
        push_bam_record(
            &mut pe_recs,
            0,
            110,
            60,
            0x01 | 0x02 | 0x20 | 0x40,
            0,
            180,
            170,
            &qn,
            &[cigar_op(100, 0)],
            100,
            &[],
        );
        push_bam_record(
            &mut pe_recs,
            0,
            180,
            60,
            0x01 | 0x02 | 0x10 | 0x80,
            0,
            110,
            -170,
            &qn,
            &[cigar_op(100, 0)],
            100,
            &[],
        );
    }
    // Pair with R1 reverse (at 180..280) and R2 forward (at 110..210) -> sorted by pos: R2 first, R1 second!
    push_bam_record(
        &mut pe_recs,
        0,
        110,
        60,
        0x01 | 0x02 | 0x20 | 0x80,
        0,
        180,
        170,
        "pair_r1f2",
        &[cigar_op(100, 0)],
        100,
        &[],
    );
    push_bam_record(
        &mut pe_recs,
        0,
        180,
        60,
        0x01 | 0x02 | 0x10 | 0x40,
        0,
        110,
        -170,
        "pair_r1f2",
        &[cigar_op(100, 0)],
        100,
        &[],
    );
    write_bgzf_bam(&pe_bam, &[("chr1", 1000)], &pe_recs);

    // -p -s 1 (forward): R1-forward pairs (2) -> PLUS_GENE, R1-reverse pair (1) -> MINUS_GENE. Each pair counted ONCE.
    let mut pe_cfg = CountConfig::default();
    pe_cfg.paired = true;
    pe_cfg.strand_mode = StrandMode::Forward;
    let pe_res1 = count_bams(&ann, &[pe_bam.clone()], None, &pe_cfg, false).unwrap();
    assert_eq!(pe_res1[0].counts, vec![2.0, 1.0]);
    assert_eq!(pe_res1[0].summary.assigned, 3);

    // -p -s 2 (reverse, TruSeq): R1-forward pairs (2) -> MINUS_GENE, R1-reverse pair (1) -> PLUS_GENE.
    pe_cfg.strand_mode = StrandMode::Reverse;
    let pe_res2 = count_bams(&ann, &[pe_bam], None, &pe_cfg, false).unwrap();
    assert_eq!(pe_res2[0].counts, vec![1.0, 2.0]);
    assert_eq!(pe_res2[0].summary.assigned, 3);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_multi_overlap_ties_multimapping_mapq_and_min_overlap() {
    let dir = temp_dir("overlap_ties");
    // G1: [100, 200), G2: [180, 300) -> 20 bp overlap region [180, 200)
    let gff = "\
##gff-version 3
chr1\tsrc\tCDS\t101\t200\t.\t+\t0\tlocus_tag=G1
chr1\tsrc\tCDS\t181\t300\t.\t+\t0\tlocus_tag=G2
";
    let ann = parse_annotation_reader(
        Cursor::new(gff),
        &AnnotationConfig::for_count("CDS", "locus_tag"),
        false,
    )
    .unwrap();

    let bam = dir.join("ties.bam");
    let mut recs = Vec::new();
    // 1. Read overlapping G1 by 60 bp and G2 by 20 bp: [140, 200) -> G1 wins largestOverlap
    push_bam_record(&mut recs, 0, 140, 60, 0, -1, -1, 0, "r_g1_bigger", &[cigar_op(60, 0)], 60, &[]);
    // 2. Read overlapping G1 by 20 bp and G2 by 20 bp: [180, 200) -> exact tie!
    push_bam_record(&mut recs, 0, 180, 60, 0, -1, -1, 0, "r_exact_tie", &[cigar_op(20, 0)], 20, &[]);
    // 3. Multi-mapping read with NH=2 on G1 only: [100, 150)
    push_bam_record(&mut recs, 0, 100, 60, 0, -1, -1, 0, "r_multimap", &[cigar_op(50, 0)], 50, &make_nh_aux(2));
    // 4. Low MAPQ read (MAPQ=5) on G2 only: [220, 270)
    push_bam_record(&mut recs, 0, 220, 5, 0, -1, -1, 0, "r_low_mapq", &[cigar_op(50, 0)], 50, &[]);
    // 5. Short overlap read (only 5 bp on G2): [295, 345)
    push_bam_record(&mut recs, 0, 295, 60, 0, -1, -1, 0, "r_short_ov", &[cigar_op(50, 0)], 50, &[]);
    // 6. Soft-clipped read (40S10M -> aligned frac = 0.2 < 0.8) on G2: [220, 230)
    push_bam_record(
        &mut recs,
        0,
        220,
        60,
        0,
        -1,
        -1,
        0,
        "r_clipped",
        &[cigar_op(40, 4), cigar_op(10, 0)],
        50,
        &[],
    );
    write_bgzf_bam(&bam, &[("chr1", 1000)], &recs);

    // Case A: default strict mode with min_mapq=10, min_overlap=10, min_aligned_frac=0.8
    let mut cfg = CountConfig::default();
    cfg.min_mapq = 10;
    cfg.min_overlap = 10;
    cfg.min_aligned_frac = 0.8;
    let res_a = count_bams(&ann, &[bam.clone()], None, &cfg, false).unwrap();
    assert_eq!(res_a[0].summary.assigned, 0);
    assert_eq!(res_a[0].summary.unassigned_ambiguity, 2); // r_g1_bigger + r_exact_tie
    assert_eq!(res_a[0].summary.unassigned_multi_mapping, 1); // r_multimap
    assert_eq!(res_a[0].summary.unassigned_mapping_quality, 1); // r_low_mapq
    assert_eq!(res_a[0].summary.unassigned_no_features, 1); // r_short_ov (< 10 bp)
    assert_eq!(res_a[0].summary.unassigned_clipped, 1); // r_clipped

    // Case B: --largest-overlap without -O -> r_g1_bigger goes to G1, r_exact_tie stays ambiguous!
    cfg.largest_overlap = true;
    let res_b = count_bams(&ann, &[bam.clone()], None, &cfg, false).unwrap();
    assert_eq!(res_b[0].counts, vec![1.0, 0.0]);
    assert_eq!(res_b[0].summary.assigned, 1);
    assert_eq!(res_b[0].summary.unassigned_ambiguity, 1);

    // Case C: --largest-overlap -O -M --fraction (min_mapq=10, min_overlap=10, min_aligned_frac=0.8)
    // r_g1_bigger -> G1 (+1.0)
    // r_exact_tie -> G1 (+0.5), G2 (+0.5)
    // r_multimap (NH=2) -> G1 (+0.5)
    cfg.allow_multi_overlap = true;
    cfg.count_multi_mapping = true;
    cfg.fraction = true;
    let res_c = count_bams(&ann, &[bam], None, &cfg, false).unwrap();
    assert!((res_c[0].counts[0] - 2.0).abs() < 1e-9);
    assert!((res_c[0].counts[1] - 0.5).abs() < 1e-9);
    assert_eq!(res_c[0].summary.assigned, 3);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_tpm_rpkm_cpm_mathematical_identities() {
    let gff = "\
##gff-version 3
chr1\tsrc\tCDS\t1\t1000\t.\t+\t0\tlocus_tag=G1
chr1\tsrc\tCDS\t2001\t4000\t.\t+\t0\tlocus_tag=G2
chr1\tsrc\tCDS\t5001\t5500\t.\t-\t0\tlocus_tag=G3
chr1\tsrc\trRNA\t6001\t7500\t.\t+\t0\tlocus_tag=R1
";
    let ann = parse_annotation_reader(
        Cursor::new(gff),
        &AnnotationConfig::for_count("CDS,rRNA", "locus_tag"),
        false,
    )
    .unwrap();

    let dir = temp_dir("norm_identities");
    let sam = dir.join("s1.sam");
    let mut f = File::create(&sam).unwrap();
    writeln!(f, "@HD\tVN:1.6\tSO:coordinate").unwrap();
    writeln!(f, "@SQ\tSN:chr1\tLN:10000").unwrap();
    // G1 (1000 bp): 100 reads, G2 (2000 bp): 200 reads, G3 (500 bp): 50 reads, R1 (1500 bp): 600 reads
    for i in 0..100 {
        writeln!(f, "g1_{}\t0\tchr1\t100\t60\t50M\t*\t0\t0\t*\t*", i).unwrap();
    }
    for i in 0..200 {
        writeln!(f, "g2_{}\t0\tchr1\t2100\t60\t50M\t*\t0\t0\t*\t*", i).unwrap();
    }
    for i in 0..50 {
        writeln!(f, "g3_{}\t0\tchr1\t5100\t60\t50M\t*\t0\t0\t*\t*", i).unwrap();
    }
    for i in 0..600 {
        writeln!(f, "r1_{}\t0\tchr1\t6100\t60\t50M\t*\t0\t0\t*\t*", i).unwrap();
    }
    drop(f);

    let cfg = CountConfig::default();
    let samples = count_bams(&ann, &[sam], None, &cfg, false).unwrap();
    assert_eq!(samples[0].counts, vec![100.0, 200.0, 50.0, 600.0]);

    // All-gene TPM: sums to 1e6 and matches RPKM / sum(RPKM) * 1e6.
    let norms = compute_normalizations(&ann, &samples, None);
    let tpm_sum: f64 = norms.tpm[0].iter().sum();
    let cpm_sum: f64 = norms.cpm[0].iter().sum();
    let rpkm_sum: f64 = norms.rpkm[0].iter().sum();
    assert!((tpm_sum - 1_000_000.0).abs() < 1e-6);
    assert!((cpm_sum - 1_000_000.0).abs() < 1e-6);

    // G1 (100/1kb=100), G2 (200/2kb=100), G3 (50/0.5kb=100) have identical RPK -> identical TPM and RPKM!
    assert!((norms.tpm[0][0] - norms.tpm[0][1]).abs() < 1e-9);
    assert!((norms.tpm[0][0] - norms.tpm[0][2]).abs() < 1e-9);
    assert!((norms.rpkm[0][0] - norms.rpkm[0][1]).abs() < 1e-9);

    for i in 0..4 {
        let tpm_from_rpkm = norms.rpkm[0][i] / rpkm_sum * 1e6;
        assert!((norms.tpm[0][i] - tpm_from_rpkm).abs() < 1e-6);
    }

    // CDS-only TPM denominator (danaSeq summarize_expression.py convention):
    // CDS genes sum to 1e6 while rRNA does not dilute them.
    let cds_norms = compute_normalizations(&ann, &samples, Some("CDS"));
    let cds_tpm_sum: f64 = cds_norms.tpm[0][0..3].iter().sum();
    assert!((cds_tpm_sum - 1_000_000.0).abs() < 1e-6);
    assert!((cds_norms.tpm[0][0] - 1_000_000.0 / 3.0).abs() < 1e-6);

    // Verify writing all output files succeeds and headers match featureCounts format.
    let out = dir.join("counts.tsv");
    write_count_outputs(&out, &ann, &samples, &norms, false, None).unwrap();
    let counts_txt = fs::read_to_string(&out).unwrap();
    assert!(counts_txt.starts_with("Geneid\tChr\tStart\tEnd\tStrand\tLength\ts1\n"));
    let summary_txt = fs::read_to_string(dir.join("counts.tsv.summary")).unwrap();
    assert!(summary_txt.contains("Assigned\t950\n"));
    assert!(dir.join("counts.tpm.tsv").exists());
    assert!(dir.join("counts.rpkm.tsv").exists());
    assert!(dir.join("counts.cpm.tsv").exists());

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_gene_depths_sorted_unsorted_and_multi_bam() {
    let dir = temp_dir("gene_depths");
    let gff = "\
##gff-version 3
chr1\tsrc\tCDS\t11\t30\t.\t+\t0\tlocus_tag=G1
chr1\tsrc\tCDS\t51\t70\t.\t+\t0\tlocus_tag=G2
chr2\tsrc\tCDS\t1\t20\t.\t-\t0\tlocus_tag=G3
";
    let ann = parse_annotation_reader(
        Cursor::new(gff),
        &AnnotationConfig::for_gene_depths("CDS", "locus_tag"),
        false,
    )
    .unwrap();

    // BAM 1 (sorted):
    // G1 [10,30) len=20: read1 [10,20) (10M), read2 [15,25) (5M2D3M -> ref span [15,25))
    //   default (includes D): bases 10..15 cov=1 (5), 15..20 cov=2 (10), 20..25 cov=1 (5), 25..30 cov=0 -> sum=20, mean=1.00, covered=15/20=0.75, reads=2
    //   skip_del (-j): read2 covers [15,20) and [22,25) -> sum=18, mean=0.90, covered=13/20=0.65
    // G3 on chr2 [0,20) len=20: read3 [0,20) (20M) -> sum=20, mean=1.00, breadth=1.00, reads=1
    let bam1 = dir.join("s1.bam");
    let mut r1 = Vec::new();
    push_bam_record(&mut r1, 0, 10, 60, 0, -1, -1, 0, "a", &[cigar_op(10, 0)], 10, &[]);
    push_bam_record(
        &mut r1,
        0,
        15,
        60,
        0,
        -1,
        -1,
        0,
        "b",
        &[cigar_op(5, 0), cigar_op(2, 2), cigar_op(3, 0)],
        8,
        &[],
    );
    // Secondary read (0x100) must be excluded by default 0x704.
    push_bam_record(&mut r1, 0, 10, 60, 0x100, -1, -1, 0, "sec", &[cigar_op(20, 0)], 20, &[]);
    push_bam_record(&mut r1, 1, 0, 60, 0, -1, -1, 0, "c", &[cigar_op(20, 0)], 20, &[]);
    write_bgzf_bam(&bam1, &[("chr1", 100), ("chr2", 100)], &r1);

    // BAM 2 (intentionally interleaved/unsorted across chr1 and chr2): identical reads to BAM 1!
    let bam2 = dir.join("s2.bam");
    let mut r2 = Vec::new();
    push_bam_record(&mut r2, 0, 10, 60, 0, -1, -1, 0, "a", &[cigar_op(10, 0)], 10, &[]);
    push_bam_record(&mut r2, 1, 0, 60, 0, -1, -1, 0, "c", &[cigar_op(20, 0)], 20, &[]);
    push_bam_record(
        &mut r2,
        0,
        15,
        60,
        0,
        -1,
        -1,
        0,
        "b",
        &[cigar_op(5, 0), cigar_op(2, 2), cigar_op(3, 0)],
        8,
        &[],
    );
    write_bgzf_bam_with_sort(&bam2, &[("chr1", 100), ("chr2", 100)], &r2, false);

    // Default mode (matches samtools bedcov)
    let mut cfg = GeneDepthConfig::default();
    cfg.threads = 2;
    let res = compute_gene_depths(&ann, &[bam1.clone(), bam2.clone()], None, &cfg).unwrap();
    assert_eq!(res[0].depth_sums, vec![20, 0, 20]);
    assert_eq!(res[0].covered_bases, vec![15, 0, 20]);
    assert_eq!(res[0].read_counts, vec![2, 0, 1]);
    // Unsorted BAM2 depth sums, covered bases, and read counts match BAM1 identically.
    assert_eq!(res[1].depth_sums, vec![20, 0, 20]);
    assert_eq!(res[1].covered_bases, vec![15, 0, 20]);
    assert_eq!(res[1].read_counts, vec![2, 0, 1]);

    // -j / --skip-del mode (matches samtools bedcov -j)
    cfg.skip_del = true;
    let res_j = compute_gene_depths(&ann, &[bam1], None, &cfg).unwrap();
    assert_eq!(res_j[0].depth_sums, vec![18, 0, 20]);
    assert_eq!(res_j[0].covered_bases, vec![13, 0, 20]);

    // Verify output format writing.
    let out_tsv = dir.join("gene_depths.tsv");
    write_gene_depths(&out_tsv, &ann, &res, false).unwrap();
    let txt = fs::read_to_string(&out_tsv).unwrap();
    assert!(txt.starts_with(
        "locus_tag\tcontig\tstart\tend\tmean_depth\tbreadth\tread_count\ts1_depth\ts1_breadth\ts1_reads\ts2_depth\ts2_breadth\ts2_reads\n"
    ));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_paired_overlap_dedup_singletons_chimera_and_multibam_parallel() {
    let dir = temp_dir("pe_edge_cases");
    // G1: [100, 150) (len 50), G2 on chr2: [200, 300)
    let gff = "\
##gff-version 3
chr1\tsrc\tCDS\t101\t150\t.\t+\t0\tlocus_tag=G1
chr2\tsrc\tCDS\t201\t300\t.\t+\t0\tlocus_tag=G2
";
    let ann = parse_annotation_reader(
        Cursor::new(gff),
        &AnnotationConfig::for_count("CDS", "locus_tag"),
        false,
    )
    .unwrap();

    let bam = dir.join("pe_edges.bam");
    let mut recs = Vec::new();
    // Pair 1: R1 covers [80, 120) -> 20 bp on G1; R2 covers [90, 120) -> identical 20 bp on G1!
    // Merged union overlap on G1 is 20 bp (NOT 40 bp). With min_overlap=25 this MUST NOT assign!
    push_bam_record(&mut recs, 0, 80, 60, 0x01 | 0x02 | 0x20 | 0x40, 0, 90, 40, "p_ov", &[cigar_op(40, 0)], 40, &[]);
    push_bam_record(&mut recs, 0, 90, 60, 0x01 | 0x02 | 0x10 | 0x80, 0, 80, -40, "p_ov", &[cigar_op(30, 0)], 30, &[]);
    // Pair 2: singleton (mate unmapped 0x08), covers [100, 140) -> 40 bp on G1
    push_bam_record(&mut recs, 0, 100, 60, 0x01 | 0x08 | 0x40, -1, -1, 0, "p_sing", &[cigar_op(40, 0)], 40, &[]);
    // Pair 3: chimeric (R1 on chr1 [100, 140), R2 on chr2 [200, 240))
    push_bam_record(&mut recs, 0, 100, 60, 0x01 | 0x40, 1, 200, 0, "p_chim", &[cigar_op(40, 0)], 40, &[]);
    push_bam_record(&mut recs, 1, 200, 60, 0x01 | 0x80, 0, 100, 0, "p_chim", &[cigar_op(40, 0)], 40, &[]);
    write_bgzf_bam(&bam, &[("chr1", 500), ("chr2", 500)], &recs);

    // Check overlap union: with min_overlap=25, p_ov (20 bp union) -> Unassigned_NoFeatures.
    let mut cfg = CountConfig::default();
    cfg.paired = true;
    cfg.min_overlap = 25;
    cfg.require_both_ends = true;
    cfg.ignore_chimeric = true;
    let res = count_bams(&ann, &[bam.clone()], None, &cfg, true).unwrap();
    assert_eq!(res[0].summary.unassigned_no_features, 1); // p_ov
    assert_eq!(res[0].summary.unassigned_singleton, 1); // p_sing
    assert_eq!(res[0].summary.unassigned_chimera, 1); // p_chim
    assert_eq!(res[0].summary.assigned, 0);

    // With min_overlap=20, require_both_ends=false, ignore_chimeric=false, multi-BAM parallel (2 threads vs 1 thread):
    cfg.min_overlap = 20;
    cfg.require_both_ends = false;
    cfg.ignore_chimeric = false;
    cfg.threads = 1;
    let res_1t = count_bams(&ann, &[bam.clone(), bam.clone()], None, &cfg, true).unwrap();
    cfg.threads = 2;
    let res_2t = count_bams(&ann, &[bam.clone(), bam], None, &cfg, true).unwrap();
    // p_ov -> G1, p_sing -> G1, p_chim -> overlaps both G1 and G2 -> Unassigned_Ambiguity
    assert_eq!(res_1t[0].counts, vec![2.0, 0.0]);
    assert_eq!(res_1t[0].summary.assigned, 2);
    assert_eq!(res_1t[0].summary.unassigned_ambiguity, 1);
    assert_eq!(res_1t[0].counts, res_2t[0].counts);
    assert_eq!(res_1t[1].counts, res_2t[1].counts);
    assert!(res_2t[0].contig_counts.is_some());

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_sam_and_bam_exact_parity() {
    let dir = temp_dir("sam_bam_parity");
    let gff = "\
##gff-version 3
chr1\tsrc\tCDS\t101\t500\t.\t+\t0\tlocus_tag=G1
chr1\tsrc\tCDS\t601\t900\t.\t-\t0\tlocus_tag=G2
";
    let ann = parse_annotation_reader(
        Cursor::new(gff),
        &AnnotationConfig::for_count("CDS", "locus_tag"),
        false,
    )
    .unwrap();

    let sam = dir.join("p.sam");
    let mut f = File::create(&sam).unwrap();
    writeln!(f, "@HD\tVN:1.6\tSO:coordinate").unwrap();
    writeln!(f, "@SQ\tSN:chr1\tLN:2000").unwrap();
    writeln!(f, "r1\t0\tchr1\t151\t60\t50M\t*\t0\t0\t*\t*").unwrap();
    writeln!(f, "r2\t16\tchr1\t651\t60\t50M\t*\t0\t0\t*\t*").unwrap();
    writeln!(f, "r3\t0\tchr1\t1001\t60\t50M\t*\t0\t0\t*\t*").unwrap();
    drop(f);

    let bam = dir.join("p.bam");
    let mut recs = Vec::new();
    push_bam_record(&mut recs, 0, 150, 60, 0, -1, -1, 0, "r1", &[cigar_op(50, 0)], 50, &[]);
    push_bam_record(&mut recs, 0, 650, 60, 16, -1, -1, 0, "r2", &[cigar_op(50, 0)], 50, &[]);
    push_bam_record(&mut recs, 0, 1000, 60, 0, -1, -1, 0, "r3", &[cigar_op(50, 0)], 50, &[]);
    write_bgzf_bam(&bam, &[("chr1", 2000)], &recs);

    let mut cfg = CountConfig::default();
    cfg.strand_mode = StrandMode::Forward;
    let r_sam = count_bams(&ann, &[sam.clone()], None, &cfg, false).unwrap();
    let r_bam = count_bams(&ann, &[bam.clone()], None, &cfg, false).unwrap();
    assert_eq!(r_sam[0].counts, r_bam[0].counts);
    assert_eq!(r_sam[0].summary.assigned, r_bam[0].summary.assigned);
    assert_eq!(
        r_sam[0].summary.unassigned_no_features,
        r_bam[0].summary.unassigned_no_features
    );

    let dcfg = GeneDepthConfig::default();
    let d_sam = compute_gene_depths(&ann, &[sam], None, &dcfg).unwrap();
    let d_bam = compute_gene_depths(&ann, &[bam], None, &dcfg).unwrap();
    assert_eq!(d_sam[0].depth_sums, d_bam[0].depth_sums);
    assert_eq!(d_sam[0].covered_bases, d_bam[0].covered_bases);
    assert_eq!(d_sam[0].read_counts, d_bam[0].read_counts);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_gene_depths_unsorted_multi_interval_and_reentered_contig() {
    let dir = temp_dir("gd_multi_iv");
    let gff = "\
##gff-version 3
c1\tsrc\tCDS\t101\t200\t.\t+\t0\tlocus_tag=GX
c1\tsrc\tCDS\t301\t400\t.\t+\t0\tlocus_tag=GX
c2\tsrc\tCDS\t101\t200\t.\t+\t0\tlocus_tag=GY
";
    let ann = parse_annotation_reader(
        Cursor::new(gff),
        &AnnotationConfig::for_count("CDS", "locus_tag"),
        false,
    )
    .unwrap();
    assert_eq!(ann.genes[0].length, 200);

    // 1. One 300M read starting at 101 spans both merged intervals [100,200) and [300,400) of GX.
    // Both SO:coordinate and SO:unsorted must yield depth_sum = 200 (mean 1.00), covered = 200, reads = 1.
    let sam_sorted = dir.join("sorted.sam");
    fs::write(
        &sam_sorted,
        "@HD\tVN:1.6\tSO:coordinate\n\
         @SQ\tSN:c1\tLN:1000\n\
         @SQ\tSN:c2\tLN:1000\n\
         r1\t0\tc1\t101\t60\t300M\t*\t0\t0\t*\t*\n",
    )
    .unwrap();
    let sam_unsorted = dir.join("unsorted.sam");
    fs::write(
        &sam_unsorted,
        "@HD\tVN:1.6\tSO:unsorted\n\
         @SQ\tSN:c1\tLN:1000\n\
         @SQ\tSN:c2\tLN:1000\n\
         r1\t0\tc1\t101\t60\t300M\t*\t0\t0\t*\t*\n",
    )
    .unwrap();

    let dcfg = GeneDepthConfig::default();
    let ds = compute_gene_depths(&ann, &[sam_sorted], None, &dcfg).unwrap();
    let du = compute_gene_depths(&ann, &[sam_unsorted], None, &dcfg).unwrap();
    assert_eq!(ds[0].depth_sums[0], 200);
    assert_eq!(du[0].depth_sums[0], 200);
    assert_eq!(du[0].covered_bases[0], 200);
    assert_eq!(du[0].read_counts[0], 1);

    // 2. File tagged SO:coordinate whose contig c1 is re-entered after c2:
    // read1 covers [100,200) of GX (100 bp), read2 on c2, read3 covers [300,400) of GX (100 bp).
    // Exact union breadth must be 200 (not max(100, 100) = 100).
    let sam_reenter = dir.join("reenter.sam");
    fs::write(
        &sam_reenter,
        "@HD\tVN:1.6\tSO:coordinate\n\
         @SQ\tSN:c1\tLN:1000\n\
         @SQ\tSN:c2\tLN:1000\n\
         r1\t0\tc1\t101\t60\t100M\t*\t0\t0\t*\t*\n\
         r2\t0\tc2\t101\t60\t50M\t*\t0\t0\t*\t*\n\
         r3\t0\tc1\t301\t60\t100M\t*\t0\t0\t*\t*\n",
    )
    .unwrap();
    let dr = compute_gene_depths(&ann, &[sam_reenter], None, &dcfg).unwrap();
    assert_eq!(dr[0].depth_sums[0], 200);
    assert_eq!(dr[0].covered_bases[0], 200);
    assert_eq!(dr[0].read_counts[0], 2);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_multicontig_metafeature_and_empty_annotation_error() {
    let dir = temp_dir("multicontig_empty");

    // 1. SAF meta-feature GX spanning two contigs c1 and c2.
    let saf = "GeneID\tChr\tStart\tEnd\tStrand\nGX\tc1\t101\t200\t+\nGX\tc2\t101\t200\t+\n";
    let ann = parse_annotation_reader(
        Cursor::new(saf),
        &AnnotationConfig::for_count("CDS", "locus_tag"),
        true,
    )
    .unwrap();
    assert_eq!(ann.genes.len(), 1);
    assert_eq!(ann.genes[0].contig, "c1;c2");
    assert_eq!(ann.genes[0].length, 200);

    let sam = dir.join("t2.sam");
    fs::write(
        &sam,
        "@HD\tVN:1.6\tSO:coordinate\n\
         @SQ\tSN:c1\tLN:1000\n\
         @SQ\tSN:c2\tLN:1000\n\
         r1\t0\tc1\t101\t60\t50M\t*\t0\t0\t*\t*\n\
         r2\t0\tc2\t101\t60\t50M\t*\t0\t0\t*\t*\n",
    )
    .unwrap();
    let res = count_bams(&ann, &[sam.clone()], None, &CountConfig::default(), false).unwrap();
    assert_eq!(res[0].counts[0], 2.0);
    assert_eq!(res[0].summary.assigned, 2);
    assert_eq!(res[0].summary.unassigned_no_features, 0);

    let gd = compute_gene_depths(&ann, &[sam], None, &GeneDepthConfig::default()).unwrap();
    assert_eq!(gd[0].depth_sums[0], 100);
    assert_eq!(gd[0].covered_bases[0], 100);
    assert_eq!(gd[0].read_counts[0], 2);

    // 2. Zero usable features (headerless SAF parsed as GFF, or GFF without ID attributes) must error.
    let nohdr = "GX\tc1\t101\t200\t+\n";
    assert!(parse_annotation_reader(
        Cursor::new(nohdr),
        &AnnotationConfig::for_count("CDS", "locus_tag"),
        false,
    )
    .is_err());

    let noid = "c1\tsrc\tCDS\t101\t200\t.\t+\t0\tproduct=foo\n";
    assert!(parse_annotation_reader(
        Cursor::new(noid),
        &AnnotationConfig::for_count("CDS", "locus_tag"),
        false,
    )
    .is_err());

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_saf_mixed_strand_order_invariance_and_per_interval_metadata() {
    let dir = temp_dir("saf_order_invariant");
    let ab_saf = "GeneID\tChr\tStart\tEnd\tStrand\nf\tc1\t1\t4\t+\nf\tc2\t5\t8\t-\n";
    let ba_saf = "GeneID\tChr\tStart\tEnd\tStrand\nf\tc2\t5\t8\t-\nf\tc1\t1\t4\t+\n";

    let ann_ab = parse_annotation_reader(
        Cursor::new(ab_saf),
        &AnnotationConfig::for_count("CDS", "locus_tag"),
        true,
    )
    .unwrap();
    let ann_ba = parse_annotation_reader(
        Cursor::new(ba_saf),
        &AnnotationConfig::for_count("CDS", "locus_tag"),
        true,
    )
    .unwrap();

    let sam = dir.join("ab.sam");
    fs::write(
        &sam,
        "@HD\tVN:1.6\tSO:coordinate\n\
         @SQ\tSN:c1\tLN:12\n\
         @SQ\tSN:c2\tLN:12\n\
         r\t16\tc2\t5\t60\t4M\t*\t0\t0\tNNNN\tIIII\n",
    )
    .unwrap();

    let mut cfg = CountConfig::default();
    cfg.strand_mode = StrandMode::Forward;

    let res_ab = count_bams(&ann_ab, &[sam.clone()], None, &cfg, false).unwrap();
    let res_ba = count_bams(&ann_ba, &[sam], None, &cfg, false).unwrap();

    assert_eq!(res_ab[0].counts, vec![1.0]);
    assert_eq!(res_ba[0].counts, vec![1.0]);
    assert_eq!(res_ab[0].summary.assigned, 1);
    assert_eq!(res_ba[0].summary.assigned, 1);

    let out_ab = dir.join("ab.tsv");
    let out_ba = dir.join("ba.tsv");
    let norms_ab = compute_normalizations(&ann_ab, &res_ab, None);
    let norms_ba = compute_normalizations(&ann_ba, &res_ba, None);
    write_count_outputs(&out_ab, &ann_ab, &res_ab, &norms_ab, false, None).unwrap();
    write_count_outputs(&out_ba, &ann_ba, &res_ba, &norms_ba, false, None).unwrap();

    let txt_ab = fs::read_to_string(&out_ab).unwrap();
    let txt_ba = fs::read_to_string(&out_ba).unwrap();
    assert_eq!(txt_ab, txt_ba);
    assert!(txt_ab.contains("f\tc1;c2\t1;5\t4;8\t+;-\t8\t1\n"), "{txt_ab}");

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_paired_end_mate_vote_resolution() {
    let dir = temp_dir("pe_mate_vote");
    // Adjacent prokaryotic CDS genes: G1 [100, 300), G2 [300, 500)
    let gff = "\
##gff-version 3
chr1\tsrc\tCDS\t101\t300\t.\t+\t0\tlocus_tag=G1
chr1\tsrc\tCDS\t301\t500\t.\t+\t0\tlocus_tag=G2
";
    let ann = parse_annotation_reader(
        Cursor::new(gff),
        &AnnotationConfig::for_count("CDS", "locus_tag"),
        false,
    )
    .unwrap();

    let bam = dir.join("pe_vote.bam");
    let mut recs = Vec::new();
    // Pair 1: R1 strictly inside G1 [120, 220), R2 mostly in G1 touching G2 [210, 310) -> G1 gets 2 votes, G2 gets 1 -> Assigned G1.
    push_bam_record(&mut recs, 0, 120, 60, 0x63, 0, 210, 190, "p_2v1", &[cigar_op(100, 0)], 100, &[]);
    push_bam_record(&mut recs, 0, 210, 60, 0x93, 0, 120, -190, "p_2v1", &[cigar_op(100, 0)], 100, &[]);
    // Pair 2: R1 strictly in G1 [150, 250), R2 strictly in G2 [350, 450) -> 1 vote each -> Unassigned_Ambiguity.
    push_bam_record(&mut recs, 0, 150, 60, 0x63, 0, 350, 300, "p_1v1", &[cigar_op(100, 0)], 100, &[]);
    push_bam_record(&mut recs, 0, 350, 60, 0x93, 0, 150, -300, "p_1v1", &[cigar_op(100, 0)], 100, &[]);
    // Pair 3: Both R1 and R2 straddle G1/G2 boundary [250, 350) -> 2 votes each -> Unassigned_Ambiguity.
    push_bam_record(&mut recs, 0, 250, 60, 0x63, 0, 260, 110, "p_2v2", &[cigar_op(100, 0)], 100, &[]);
    push_bam_record(&mut recs, 0, 260, 60, 0x93, 0, 250, -110, "p_2v2", &[cigar_op(100, 0)], 100, &[]);
    write_bgzf_bam(&bam, &[("chr1", 1000)], &recs);

    let mut cfg = CountConfig::default();
    cfg.paired = true;
    let res = count_bams(&ann, &[bam], None, &cfg, false).unwrap();
    assert_eq!(res[0].counts, vec![1.0, 0.0]);
    assert_eq!(res[0].summary.assigned, 1);
    assert_eq!(res[0].summary.unassigned_ambiguity, 2);

    let _ = fs::remove_dir_all(&dir);
}


