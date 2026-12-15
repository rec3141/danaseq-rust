//! Comprehensive unit and integration tests for `bcftools-rs`.

use std::fs;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};

use bcftools_rs::cmd_norm::tan_normalize;
use bcftools_rs::expr::FilterExpr;
use bcftools_rs::vcf::VcfRecordRef;
use bcftools_rs::{
    cmd_consensus, cmd_isec, cmd_merge, cmd_norm, cmd_query, cmd_stats, cmd_view_filter,
};

static COUNTER: AtomicUsize = AtomicUsize::new(0);

fn temp_dir(name: &str) -> PathBuf {
    let id = COUNTER.fetch_add(1, Ordering::Relaxed);
    let p = std::env::temp_dir().join(format!("bcftools_rs_test_{}_{}_{}", std::process::id(), name, id));
    let _ = fs::remove_dir_all(&p);
    fs::create_dir_all(&p).unwrap();
    p
}

fn svec(items: &[&str]) -> Vec<String> {
    items.iter().map(|s| (*s).to_string()).collect()
}

fn write_text(path: &Path, content: &str) {
    fs::write(path, content).unwrap();
}

const SAMPLE_VCF: &str = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=100>
##FILTER=<ID=PASS,Description=\"All filters passed\">
##FILTER=<ID=LowQual,Description=\"Low quality\">
##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Total depth\">
##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele frequency\">
##INFO=<ID=MQ,Number=1,Type=Float,Description=\"Mapping quality\">
##INFO=<ID=SB,Number=1,Type=Float,Description=\"Strand bias\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Sample depth\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2
chr1\t2\t.\tC\tT,G\t50\tPASS\tDP=30;AF=0.3,0.2;MQ=60;SB=0.1\tGT:DP\t0/1:15\t1/2:15
chr1\t7\t.\tAA\tA\t40\tPASS\tDP=20;AF=0.5;MQ=55;SB=0.2\tGT:DP\t0/1:10\t0/0:10
chr1\t10\t.\tG\tA\t35\tPASS\tDP=25;AF=0.4;MQ=50;SB=0.3\tGT:DP\t1/1:12\t0/1:13
chr1\t14\t.\tA\tT\t15\tLowQual\tDP=4;AF=0.8;MQ=20;SB=0.9\tGT:DP\t0/1:2\t0/0:2
chr1\t15\t.\tT\tTA\t60\tPASS\tDP=40;AF=0.6;MQ=60;SB=0.05\tGT:DP\t0/0:20\t1/1:20
";

#[test]
fn test_filter_expression_parser_and_evaluator() {
    let rec_pass = VcfRecordRef::parse(
        "chr1\t10\t.\tG\tA\t35\tPASS\tDP=8;AF=0.6;MQ=55;BQ=30;SB=0.1\tGT:DP\t0/1:8",
    )
    .unwrap();
    let rec_fail = VcfRecordRef::parse(
        "chr1\t12\t.\tAT\tA\t25\tLowQual\tDP=5;AF=0.2;MQ=20;BQ=15;SB=0.8\tGT:DP\t0/0:5",
    )
    .unwrap();

    let e1 = FilterExpr::parse("QUAL>=30 && (DP>=10 || AF>0.5)").unwrap();
    assert!(e1.eval(&rec_pass));
    assert!(!e1.eval(&rec_fail));

    let e2 = FilterExpr::parse("!(QUAL<30) && FILTER=\"PASS\" && TYPE=\"snp\" && INFO/MQ>=50 && FMT/DP>=8").unwrap();
    assert!(e2.eval(&rec_pass));
    assert!(!e2.eval(&rec_fail));

    let e3 = FilterExpr::parse("TYPE=\"indel\" && SB>0.5 && !(FILTER=\"PASS\")").unwrap();
    assert!(!e3.eval(&rec_pass));
    assert!(e3.eval(&rec_fail));
}

#[test]
fn test_tan_left_alignment_and_norm_split_join_rmdup() {
    // Direct Algorithm 1 unit check: right-aligned deletion in homopolymer `ACGTAAAACGTACGT`
    let ref_seq = b"ACGTAAAACGTACGT";
    let mut pos = 7u64;
    let mut r = b"AA".to_vec();
    let mut alts = vec![b"A".to_vec()];
    let changed = tan_normalize(&mut pos, &mut r, &mut alts, ref_seq);
    assert!(changed);
    assert_eq!(pos, 4);
    assert_eq!(r, b"TA");
    assert_eq!(alts[0], b"T");

    // End-to-end norm -m -any followed by norm -m +any and -d exact.
    let dir = temp_dir("norm");
    let ref_p = dir.join("ref.fa");
    let in_p = dir.join("in.vcf");
    let split_p = dir.join("split.vcf");
    let join_p = dir.join("join.vcf");
    let dup_in = dir.join("dup_in.vcf");
    let dedup_p = dir.join("dedup.vcf");

    write_text(&ref_p, ">chr1\nACGTAAAACGTACGT\n");
    write_text(
        &in_p,
        "##fileformat=VCFv4.2\n\
         ##contig=<ID=chr1,length=15>\n\
         ##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n\
         ##INFO=<ID=AF,Number=A,Type=Float,Description=\"AF\">\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n\
         chr1\t2\t.\tC\tT,G\t50\tPASS\tDP=30;AF=0.3,0.2\tGT\t0/1\t1/2\n\
         chr1\t7\t.\tAA\tA\t40\tPASS\tDP=20;AF=0.5\tGT\t0/1\t0/0\n",
    );

    cmd_norm::run(&svec(&[
        "-f",
        ref_p.to_str().unwrap(),
        "-m",
        "-any",
        "-o",
        split_p.to_str().unwrap(),
        in_p.to_str().unwrap(),
    ]))
    .unwrap();

    let split_txt = fs::read_to_string(&split_p).unwrap();
    let body: Vec<&str> = split_txt.lines().filter(|l| !l.starts_with('#')).collect();
    assert_eq!(body.len(), 3);
    assert!(body[0].starts_with("chr1\t2\t.\tC\tT\t50\tPASS\tDP=30;AF=0.3\tGT\t0/1\t1/0"));
    assert!(body[1].starts_with("chr1\t2\t.\tC\tG\t50\tPASS\tDP=30;AF=0.2\tGT\t0/0\t0/1"));
    assert!(body[2].starts_with("chr1\t4\t.\tTA\tT\t40\tPASS\tDP=20;AF=0.5\tGT\t0/1\t0/0"));

    // Join back with -m +any.
    cmd_norm::run(&svec(&[
        "-f",
        ref_p.to_str().unwrap(),
        "-m",
        "+any",
        "-o",
        join_p.to_str().unwrap(),
        split_p.to_str().unwrap(),
    ]))
    .unwrap();
    let join_txt = fs::read_to_string(&join_p).unwrap();
    let jbody: Vec<&str> = join_txt.lines().filter(|l| !l.starts_with('#')).collect();
    assert_eq!(jbody.len(), 2);
    assert!(jbody[0].contains("\tC\tT,G\t"));
    assert!(jbody[0].ends_with("\t0/1\t1/2"));

    // Deduplication with -d exact.
    write_text(
        &dup_in,
        "##fileformat=VCFv4.2\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
         chr1\t2\t.\tC\tT\t50\tPASS\t.\n\
         chr1\t2\t.\tC\tT\t50\tPASS\t.\n\
         chr1\t2\t.\tC\tG\t50\tPASS\t.\n",
    );
    cmd_norm::run(&svec(&[
        "-d",
        "exact",
        "-o",
        dedup_p.to_str().unwrap(),
        dup_in.to_str().unwrap(),
    ]))
    .unwrap();
    let dedup_lines: Vec<String> = fs::read_to_string(&dedup_p)
        .unwrap()
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|s| s.to_string())
        .collect();
    assert_eq!(dedup_lines.len(), 2);
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_norm_check_ref_modes() {
    let dir = temp_dir("norm_checkref");
    let ref_p = dir.join("ref.fa");
    let in_p = dir.join("in.vcf");
    let out_x = dir.join("out_x.vcf");
    let out_s = dir.join("out_s.vcf");
    write_text(&ref_p, ">chr1\nACGTACGT\n");
    write_text(
        &in_p,
        "##fileformat=VCFv4.2\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
         chr1\t2\t.\tG\tT\t50\tPASS\t.\n\
         chr1\t3\t.\tG\tA\t50\tPASS\t.\n",
    );

    // -c e errors out on mismatch at pos 2 (FASTA has C, VCF has G).
    assert!(cmd_norm::run(&svec(&[
        "-f",
        ref_p.to_str().unwrap(),
        "-c",
        "e",
        in_p.to_str().unwrap()
    ]))
    .is_err());

    // -c x excludes mismatched record.
    cmd_norm::run(&svec(&[
        "-f",
        ref_p.to_str().unwrap(),
        "-c",
        "x",
        "-o",
        out_x.to_str().unwrap(),
        in_p.to_str().unwrap(),
    ]))
    .unwrap();
    let x_body: Vec<String> = fs::read_to_string(&out_x)
        .unwrap()
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|s| s.to_string())
        .collect();
    assert_eq!(x_body.len(), 1);
    assert!(x_body[0].starts_with("chr1\t3\t"));

    // -c s fixes REF to C.
    cmd_norm::run(&svec(&[
        "-f",
        ref_p.to_str().unwrap(),
        "-c",
        "s",
        "-o",
        out_s.to_str().unwrap(),
        in_p.to_str().unwrap(),
    ]))
    .unwrap();
    let s_body: Vec<String> = fs::read_to_string(&out_s)
        .unwrap()
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|s| s.to_string())
        .collect();
    assert_eq!(s_body.len(), 2);
    assert!(s_body[0].starts_with("chr1\t2\t.\tC\tT\t"));
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_stats_exact_sn_tstv_st_idd_psc_and_json() {
    let dir = temp_dir("stats");
    let in_p = dir.join("in.vcf");
    let tsv_p = dir.join("stats.txt");
    let json_p = dir.join("stats.json");
    write_text(&in_p, SAMPLE_VCF);

    cmd_stats::run(&svec(&[
        "-o",
        tsv_p.to_str().unwrap(),
        "--json",
        json_p.to_str().unwrap(),
        in_p.to_str().unwrap(),
    ]))
    .unwrap();

    let tsv = fs::read_to_string(&tsv_p).unwrap();
    assert!(tsv.contains("SN\t0\tnumber of samples:\t2\n"));
    assert!(tsv.contains("SN\t0\tnumber of records:\t5\n"));
    assert!(tsv.contains("SN\t0\tnumber of SNPs:\t3\n"));
    assert!(tsv.contains("SN\t0\tnumber of indels:\t2\n"));
    assert!(tsv.contains("SN\t0\tnumber of multiallelic sites:\t1\n"));
    // SNPs: C>T (ts), C>G (tv), G>A (ts), A>T (tv) => ts=2, tv=2, ratio=1.00; 1st ALT: C>T (ts), G>A (ts), A>T (tv) => 2, 1, 2.00
    assert!(tsv.contains("TSTV\t0\t2\t2\t1.00\t2\t1\t2.00\n"));
    assert!(tsv.contains("ST\t0\tC>T\t1\n"));
    assert!(tsv.contains("ST\t0\tC>G\t1\n"));
    assert!(tsv.contains("ST\t0\tG>A\t1\n"));
    assert!(tsv.contains("ST\t0\tA>T\t1\n"));
    // Indels: AA->A (-1) and T->TA (+1)
    assert!(tsv.contains("IDD\t0\t-1\t1\t1\t.\n"));
    assert!(tsv.contains("IDD\t0\t1\t1\t1\t.\n"));
    // PSC S1: 0/1 (C>T het), 0/1 (del), 1/1 (G>A hom), 0/1 (A>T het), 0/0 (ins refHom)
    // => nRefHom=1, nNonRefHom=1, nHets=2, nTs=2, nTv=1, nIndels=1, avgDP=(15+10+12+2+20)/5=11.8
    assert!(tsv.contains("PSC\t0\tS1\t1\t1\t2\t2\t1\t1\t11.8\t"));

    let json = fs::read_to_string(&json_p).unwrap();
    assert!(json.contains("\"records\": 5"));
    assert!(json.contains("\"ts\": 2"));
    assert!(json.contains("\"tv\": 2"));
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_isec_exact_tp_fp_fn_and_eval_summary() {
    let dir = temp_dir("isec");
    let truth = dir.join("truth.vcf");
    let query = dir.join("query.vcf");
    let out_dir = dir.join("isec_out");
    let eval_json = dir.join("eval.json");

    write_text(
        &truth,
        "##fileformat=VCFv4.2\n\
         ##contig=<ID=chr1,length=100>\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
         chr1\t10\t.\tA\tG\t50\tPASS\t.\n\
         chr1\t20\t.\tC\tT\t50\tPASS\t.\n\
         chr1\t30\t.\tAT\tA\t50\tPASS\t.\n",
    );
    write_text(
        &query,
        "##fileformat=VCFv4.2\n\
         ##contig=<ID=chr1,length=100>\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
         chr1\t10\t.\tA\tG\t50\tPASS\t.\n\
         chr1\t20\t.\tC\tA\t50\tPASS\t.\n\
         chr1\t30\t.\tAT\tA\t50\tPASS\t.\n\
         chr1\t40\t.\tG\tGT\t50\tPASS\t.\n",
    );

    cmd_isec::run(&svec(&[
        "-p",
        out_dir.to_str().unwrap(),
        "--eval-summary",
        eval_json.to_str().unwrap(),
        truth.to_str().unwrap(),
        query.to_str().unwrap(),
    ]))
    .unwrap();

    let count_recs = |p: PathBuf| -> usize {
        fs::read_to_string(p)
            .unwrap()
            .lines()
            .filter(|l| !l.starts_with('#') && !l.is_empty())
            .count()
    };
    // 0000 = private to truth (FN): chr1:20 C>T (1)
    assert_eq!(count_recs(out_dir.join("0000.vcf")), 1);
    // 0001 = private to query (FP): chr1:20 C>A, chr1:40 G>GT (2)
    assert_eq!(count_recs(out_dir.join("0001.vcf")), 2);
    // 0002 & 0003 = shared (TP): chr1:10 A>G, chr1:30 AT>A (2)
    assert_eq!(count_recs(out_dir.join("0002.vcf")), 2);
    assert_eq!(count_recs(out_dir.join("0003.vcf")), 2);

    let eval_txt = fs::read_to_string(&eval_json).unwrap();
    assert!(eval_txt.contains("\"tp\": 2"));
    assert!(eval_txt.contains("\"fp\": 2"));
    assert!(eval_txt.contains("\"fn\": 1"));
    // Precision = 2/4 = 0.5, Recall = 2/3 = 0.666667
    assert!(eval_txt.contains("\"precision\": 0.500000"));
    assert!(eval_txt.contains("\"recall\": 0.666667"));
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_merge_multisample_alt_remapping_and_missing_fill() {
    let dir = temp_dir("merge");
    let v1 = dir.join("s1.vcf");
    let v2 = dir.join("s2.vcf");
    let v3 = dir.join("s3.vcf");
    let out = dir.join("merged.vcf");

    write_text(
        &v1,
        "##fileformat=VCFv4.2\n\
         ##contig=<ID=chr1,length=100>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         ##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n\
         chr1\t10\t.\tA\tG\t50\tPASS\tDP=20\tGT:DP\t0/1:20\n\
         chr1\t20\t.\tC\tT\t40\tPASS\tDP=15\tGT:DP\t1/1:15\n",
    );
    write_text(
        &v2,
        "##fileformat=VCFv4.2\n\
         ##contig=<ID=chr1,length=100>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         ##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS2\n\
         chr1\t10\t.\tA\tT\t60\tPASS\tDP=25\tGT:DP\t1|1:25\n",
    );
    write_text(
        &v3,
        "##fileformat=VCFv4.2\n\
         ##contig=<ID=chr1,length=100>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS3\n\
         chr1\t10\t.\tAT\tA\t55\tPASS\tDP=30\tGT\t0/1\n",
    );

    cmd_merge::run(&svec(&[
        "-o",
        out.to_str().unwrap(),
        v1.to_str().unwrap(),
        v2.to_str().unwrap(),
        v3.to_str().unwrap(),
    ]))
    .unwrap();

    let txt = fs::read_to_string(&out).unwrap();
    assert!(txt.contains("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\n"));
    let body: Vec<&str> = txt.lines().filter(|l| !l.starts_with('#')).collect();
    assert_eq!(body.len(), 2);
    // At pos 10: REF padded to AT; ALTs = GT,TT,A; S1=0/1:20, S2=2|2:25, S3=0/3:.
    assert!(body[0].contains("\tAT\tGT,TT,A\t60\tPASS\t"));
    assert!(body[0].ends_with("\tGT:DP\t0/1:20\t2|2:25\t0/3:."));
    // At pos 20: S2 and S3 absent -> ./.:.
    assert!(body[1].ends_with("\tGT:DP\t1/1:15\t./.:.\t./.:."));
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_consensus_snp_del_ins_overlap_mask_and_chain() {
    let dir = temp_dir("consensus");
    let ref_p = dir.join("ref.fa");
    let vcf_p = dir.join("v.vcf");
    let mask_p = dir.join("mask.bed");
    let out_h1 = dir.join("cons_h1.fa");
    let out_h2 = dir.join("cons_h2.fa");
    let chain_p = dir.join("out.chain");

    // Reference (20 bp): 1-based positions
    // 1..5: ACGTA, 6..10: CCCCC, 11..15: GGGGG, 16..20: TTTTT
    write_text(&ref_p, ">chr1\nACGTACCCCCGGGGGTTTTT\n");
    write_text(
        &vcf_p,
        "##fileformat=VCFv4.2\n\
         ##contig=<ID=chr1,length=20>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n\
         chr1\t2\t.\tC\tG\t50\tPASS\t.\tGT\t1|0\n\
         chr1\t6\t.\tCCC\tC\t50\tPASS\t.\tGT\t1|1\n\
         chr1\t7\t.\tC\tA\t50\tPASS\t.\tGT\t1|1\n\
         chr1\t12\t.\tG\tGAA\t50\tPASS\t.\tGT\t1|1\n",
    );
    // Mask 0-based [16, 19) -> 1-based positions 17, 18, 19 (inside TTTTT -> TNNNT).
    write_text(&mask_p, "chr1\t16\t19\n");

    cmd_consensus::run(&svec(&[
        "-f",
        ref_p.to_str().unwrap(),
        "-H",
        "1",
        "-m",
        mask_p.to_str().unwrap(),
        "-c",
        chain_p.to_str().unwrap(),
        "-o",
        out_h1.to_str().unwrap(),
        vcf_p.to_str().unwrap(),
    ]))
    .unwrap();

    // Expected H1:
    // pos 1..5: ACGTA -> pos2 C->G => AGGTA (5 bp)
    // pos 6..10: CCCCC -> pos6 CCC->C (pos7 C->A skipped due to overlap!) => CCC (3 bp)
    // pos 11..15: GGGGG -> pos12 G->GAA => GGAAGGG (7 bp)
    // pos 16..20: TTTTT -> mask [16,19) => TNNNT (5 bp)
    // Total = 5 + 3 + 7 + 5 = 20 bp
    let h1 = fs::read_to_string(&out_h1).unwrap();
    assert_eq!(h1, ">chr1\nAGGTACCCGGAAGGGTNNNT\n");

    // Verify chain tracks deletion (dt=2, dq=0) and insertion (dt=0, dq=2).
    let chain = fs::read_to_string(&chain_p).unwrap();
    assert!(chain.contains("chain 20 chr1 20 + 0 20 chr1 20 + 0 20 1\n"));
    assert!(chain.contains("\t2\t0\n"));
    assert!(chain.contains("\t0\t2\n"));

    // H2 has 0 at pos 2 (keeps C).
    cmd_consensus::run(&svec(&[
        "-f",
        ref_p.to_str().unwrap(),
        "-H",
        "2",
        "-o",
        out_h2.to_str().unwrap(),
        vcf_p.to_str().unwrap(),
    ]))
    .unwrap();
    let h2 = fs::read_to_string(&out_h2).unwrap();
    assert_eq!(h2, ">chr1\nACGTACCCGGAAGGGTTTTT\n");
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_query_format_string_and_header_and_list_samples() {
    let dir = temp_dir("query");
    let in_p = dir.join("in.vcf");
    let out_p = dir.join("q.tsv");
    let list_p = dir.join("samples.txt");
    write_text(&in_p, SAMPLE_VCF);

    cmd_query::run(&svec(&[
        "-H",
        "-f",
        "%CHROM\\t%POS\\t%REF\\t%ALT\\t%QUAL\\t%INFO/DP\\t[%GT\\t%DP\\t]\\n",
        "-o",
        out_p.to_str().unwrap(),
        in_p.to_str().unwrap(),
    ]))
    .unwrap();

    let out = fs::read_to_string(&out_p).unwrap();
    let lines: Vec<&str> = out.lines().collect();
    assert_eq!(lines.len(), 6);
    assert!(lines[0].starts_with("#[1]CHROM\t[2]POS"));
    assert_eq!(lines[1], "chr1\t2\tC\tT,G\t50\t30\t0/1\t15\t1/2\t15\t");
    assert_eq!(lines[3], "chr1\t10\tG\tA\t35\t25\t1/1\t12\t0/1\t13\t");

    cmd_query::run(&svec(&[
        "-l",
        "-o",
        list_p.to_str().unwrap(),
        in_p.to_str().unwrap(),
    ]))
    .unwrap();
    assert_eq!(fs::read_to_string(&list_p).unwrap(), "S1\nS2\n");
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_vcf_gz_bgzf_roundtrip_and_thread_determinism() {
    let dir = temp_dir("bgzf_roundtrip");
    let in_p = dir.join("in.vcf");
    let gz1_p = dir.join("out_t1.vcf.gz");
    let gz2_p = dir.join("out_t2.vcf.gz");
    let back_p = dir.join("back.vcf");
    let st1_p = dir.join("stats_t1.txt");
    let st2_p = dir.join("stats_t2.txt");

    // Generate 5,000 variants so multiple BGZF blocks and parallel chunks are exercised.
    let mut big = String::from(
        "##fileformat=VCFv4.2\n\
         ##contig=<ID=chr1,length=1000000>\n\
         ##INFO=<ID=DP,Number=1,Type=Integer,Description=\"DP\">\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         ##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n",
    );
    let bases = ['A', 'C', 'G', 'T'];
    for k in 0..5000usize {
        let pos = k * 10 + 1;
        let r = bases[k % 4];
        let a = bases[(k + 1 + (k % 3)) % 4];
        let q = 10 + (k % 60);
        let dp = 5 + (k % 40);
        let gt1 = if k % 3 == 0 { "0/1" } else if k % 3 == 1 { "1/1" } else { "0/0" };
        let gt2 = if k % 2 == 0 { "0/1" } else { "0/0" };
        big.push_str(&format!(
            "chr1\t{pos}\t.\t{r}\t{a}\t{q}\tPASS\tDP={dp}\tGT:DP\t{gt1}:{}\t{gt2}:{}\n",
            dp / 2,
            dp - dp / 2
        ));
    }
    write_text(&in_p, &big);

    // Compress with --threads 1 and --threads 2.
    cmd_view_filter::run(
        &svec(&[
            "-O",
            "z",
            "--threads",
            "1",
            "-o",
            gz1_p.to_str().unwrap(),
            in_p.to_str().unwrap(),
        ]),
        cmd_view_filter::Mode::View,
    )
    .unwrap();
    cmd_view_filter::run(
        &svec(&[
            "-O",
            "z",
            "--threads",
            "2",
            "-o",
            gz2_p.to_str().unwrap(),
            in_p.to_str().unwrap(),
        ]),
        cmd_view_filter::Mode::View,
    )
    .unwrap();

    // Check BGZF magic and BC subfield.
    let gz_bytes = fs::read(&gz2_p).unwrap();
    assert_eq!(&gz_bytes[0..4], &[0x1f, 0x8b, 0x08, 0x04]);
    assert_eq!(&gz_bytes[12..14], b"BC");
    // Exact byte-level determinism between --threads 1 and --threads 2 BGZF output.
    assert_eq!(fs::read(&gz1_p).unwrap(), gz_bytes);

    // Decompress back with --threads 2 and verify exact byte parity with original VCF.
    cmd_view_filter::run(
        &svec(&[
            "-O",
            "v",
            "--threads",
            "2",
            "-o",
            back_p.to_str().unwrap(),
            gz2_p.to_str().unwrap(),
        ]),
        cmd_view_filter::Mode::View,
    )
    .unwrap();
    assert_eq!(fs::read_to_string(&back_p).unwrap(), big);

    // Stats --threads 1 vs --threads 2 determinism.
    cmd_stats::run(&svec(&[
        "--threads",
        "1",
        "-o",
        st1_p.to_str().unwrap(),
        gz2_p.to_str().unwrap(),
    ]))
    .unwrap();
    cmd_stats::run(&svec(&[
        "--threads",
        "2",
        "-o",
        st2_p.to_str().unwrap(),
        gz2_p.to_str().unwrap(),
    ]))
    .unwrap();
    assert_eq!(
        fs::read_to_string(&st1_p).unwrap(),
        fs::read_to_string(&st2_p).unwrap()
    );
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_view_flags_and_filter_soft_filter() {
    let dir = temp_dir("view_filter");
    let in_p = dir.join("in.vcf");
    let out_v = dir.join("view.vcf");
    let out_f = dir.join("soft.vcf");
    write_text(&in_p, SAMPLE_VCF);

    // view: -f PASS -v snps -m 2 -M 2 -s S2 -r chr1:5-15
    cmd_view_filter::run(
        &svec(&[
            "-f",
            "PASS",
            "-v",
            "snps",
            "-m",
            "2",
            "-M",
            "2",
            "-s",
            "S2",
            "-r",
            "chr1:5-15",
            "-o",
            out_v.to_str().unwrap(),
            in_p.to_str().unwrap(),
        ]),
        cmd_view_filter::Mode::View,
    )
    .unwrap();
    let vtxt = fs::read_to_string(&out_v).unwrap();
    assert!(vtxt.contains("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS2\n"));
    let vbody: Vec<&str> = vtxt.lines().filter(|l| !l.starts_with('#')).collect();
    assert_eq!(vbody.len(), 1);
    assert!(vbody[0].starts_with("chr1\t10\t.\tG\tA\t35\tPASS\t"));
    assert!(vbody[0].ends_with("\t0/1:13"));

    // filter: soft-filter records failing QUAL>=30 with -s LowQ -m +
    cmd_view_filter::run(
        &svec(&[
            "-i",
            "QUAL>=30",
            "-s",
            "LowQ",
            "-m",
            "+",
            "-o",
            out_f.to_str().unwrap(),
            in_p.to_str().unwrap(),
        ]),
        cmd_view_filter::Mode::Filter,
    )
    .unwrap();
    let ftxt = fs::read_to_string(&out_f).unwrap();
    assert!(ftxt.contains("chr1\t14\t.\tA\tT\t15\tLowQual;LowQ\t"));
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_view_exclude_types_and_header_flags() {
    let dir = temp_dir("view_hdr");
    let in_p = dir.join("in.vcf");
    let no_hdr = dir.join("nohdr.vcf");
    let hdr_only = dir.join("hdronly.vcf");
    write_text(&in_p, SAMPLE_VCF);

    cmd_view_filter::run(
        &svec(&[
            "-H",
            "-V",
            "indels",
            "-o",
            no_hdr.to_str().unwrap(),
            in_p.to_str().unwrap(),
        ]),
        cmd_view_filter::Mode::View,
    )
    .unwrap();
    let nh = fs::read_to_string(&no_hdr).unwrap();
    assert!(!nh.contains("#CHROM"));
    assert_eq!(nh.lines().count(), 3);

    cmd_view_filter::run(
        &svec(&[
            "-h",
            "-o",
            hdr_only.to_str().unwrap(),
            in_p.to_str().unwrap(),
        ]),
        cmd_view_filter::Mode::View,
    )
    .unwrap();
    let ho = fs::read_to_string(&hdr_only).unwrap();
    assert!(ho.lines().all(|l| l.starts_with('#')));
    assert!(ho.contains("#CHROM\tPOS"));
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_query_translated_genotypes_and_filter_expr() {
    let dir = temp_dir("query_tgt");
    let in_p = dir.join("in.vcf");
    let out_p = dir.join("out.tsv");
    write_text(&in_p, SAMPLE_VCF);

    cmd_query::run(&svec(&[
        "-i",
        "QUAL>=35 && TYPE=\"snp\"",
        "-s",
        "S1",
        "-f",
        "%POS\\t[%SAMPLE=%TGT]\\n",
        "-o",
        out_p.to_str().unwrap(),
        in_p.to_str().unwrap(),
    ]))
    .unwrap();
    let out = fs::read_to_string(&out_p).unwrap();
    assert_eq!(out, "2\tS1=C/T\n10\tS1=A/A\n");
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_filter_same_sample_conjunction_subscripts_and_dot_to_pass() {
    // S1 has DP=40, GQ=20, AD=30,5, GT=0/0; S2 has DP=15, GQ=80, AD=5,20, GT=0/1.
    // Across samples: DP>30 && GQ>50 is TRUE (S1 satisfies DP>30, S2 satisfies GQ>50),
    // but same-sample DP>30 & GQ>50 is FALSE!
    let rec_split = VcfRecordRef::parse(
        "chr1\t10\t.\tA\tG\t60\t.\tDP=55\tGT:DP:GQ:AD\t0/0:40:20:30,5\t0/1:15:80:5,20",
    )
    .unwrap();
    // S2 satisfies both DP>30 and GQ>50 and GT="het".
    let rec_same = VcfRecordRef::parse(
        "chr1\t20\t.\tC\tT\t60\t.\tDP=55\tGT:DP:GQ:AD\t0/0:10:20:10,0\t0/1:45:80:20,25",
    )
    .unwrap();

    let e_cross = FilterExpr::parse("FMT/DP>30 && FMT/GQ>50").unwrap();
    let e_same = FilterExpr::parse("FMT/DP>30 & FMT/GQ>50").unwrap();
    let e_gt_dp = FilterExpr::parse("GT=\"het\" & FMT/DP>40").unwrap();
    assert!(e_cross.eval(&rec_split));
    assert!(!e_same.eval(&rec_split));
    assert!(e_same.eval(&rec_same));
    assert!(!e_gt_dp.eval(&rec_split));
    assert!(e_gt_dp.eval(&rec_same));

    // Sample subscripts FMT/DP[0], FMT/AD[0:1], and wildcard FMT/AD[*:1].
    let e_dp0 = FilterExpr::parse("FMT/DP[0]>30").unwrap();
    let e_dp1 = FilterExpr::parse("FMT/DP[1]>30").unwrap();
    let e_ad01 = FilterExpr::parse("FMT/AD[0:1]>10").unwrap();
    let e_ad11 = FilterExpr::parse("FMT/AD[1:1]>10").unwrap();
    let e_ad_any1 = FilterExpr::parse("FMT/AD[*:1]>10").unwrap();
    assert!(e_dp0.eval(&rec_split));
    assert!(!e_dp0.eval(&rec_same));
    assert!(!e_dp1.eval(&rec_split));
    assert!(e_dp1.eval(&rec_same));
    assert!(!e_ad01.eval(&rec_split));
    assert!(e_ad11.eval(&rec_split));
    assert!(e_ad_any1.eval(&rec_split));

    // bcftools filter sets FILTER="." to PASS for passing records.
    let dir = temp_dir("filter_pass");
    let in_p = dir.join("in.vcf");
    let out_p = dir.join("out.vcf");
    write_text(
        &in_p,
        "##fileformat=VCFv4.2\n\
         ##contig=<ID=chr1,length=100>\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
         chr1\t10\t.\tA\tG\t60\t.\t.\n\
         chr1\t20\t.\tC\tT\t10\t.\t.\n",
    );
    cmd_view_filter::run(
        &svec(&["-i", "QUAL>50", "-o", out_p.to_str().unwrap(), in_p.to_str().unwrap()]),
        cmd_view_filter::Mode::Filter,
    )
    .unwrap();
    let out = fs::read_to_string(&out_p).unwrap();
    let body: Vec<&str> = out.lines().filter(|l| !l.starts_with('#')).collect();
    assert_eq!(body.len(), 1);
    assert_eq!(body[0], "chr1\t10\t.\tA\tG\t60\tPASS\t.");
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_view_subset_recomputes_ac_an_and_respects_no_update() {
    let dir = temp_dir("view_acan");
    let in_p = dir.join("in.vcf");
    let out_upd = dir.join("upd.vcf");
    let out_noupd = dir.join("noupd.vcf");
    write_text(
        &in_p,
        "##fileformat=VCFv4.2\n\
         ##contig=<ID=chr1,length=100>\n\
         ##INFO=<ID=DP,Number=1,Type=Integer,Description=\"DP\">\n\
         ##INFO=<ID=AC,Number=A,Type=Integer,Description=\"AC\">\n\
         ##INFO=<ID=AN,Number=1,Type=Integer,Description=\"AN\">\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n\
         chr1\t10\t.\tC\tT,G\t50\tPASS\tDP=30;AC=2,1;AN=4\tGT\t0/1\t1/2\n",
    );
    cmd_view_filter::run(
        &svec(&["-H", "-s", "S2", "-o", out_upd.to_str().unwrap(), in_p.to_str().unwrap()]),
        cmd_view_filter::Mode::View,
    )
    .unwrap();
    assert_eq!(
        fs::read_to_string(&out_upd).unwrap().trim(),
        "chr1\t10\t.\tC\tT,G\t50\tPASS\tDP=30;AC=1,1;AN=2\tGT\t1/2"
    );

    // -I suppresses AC/AN recomputation.
    cmd_view_filter::run(
        &svec(&["-H", "-I", "-s", "S2", "-o", out_noupd.to_str().unwrap(), in_p.to_str().unwrap()]),
        cmd_view_filter::Mode::View,
    )
    .unwrap();
    assert_eq!(
        fs::read_to_string(&out_noupd).unwrap().trim(),
        "chr1\t10\t.\tC\tT,G\t50\tPASS\tDP=30;AC=2,1;AN=4\tGT\t1/2"
    );
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_norm_check_ref_set_swaps_matching_alt_and_recodes_gt() {
    let dir = temp_dir("norm_swap");
    let ref_p = dir.join("ref.fa");
    let in_p = dir.join("in.vcf");
    let out_p = dir.join("out.vcf");
    write_text(&ref_p, ">chr1\nGGGGGGGGGG\n");
    write_text(
        &in_p,
        "##fileformat=VCFv4.2\n\
         ##contig=<ID=chr1,length=10>\n\
         ##INFO=<ID=DP,Number=1,Type=Integer,Description=\"DP\">\n\
         ##INFO=<ID=AC,Number=A,Type=Integer,Description=\"AC\">\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n\
         chr1\t2\t.\tA\tG\t50\tPASS\tDP=10;AC=1\tGT\t0/1\t0/0\n\
         chr1\t5\t.\tA\tC,G\t50\tPASS\tDP=10;AC=1,2\tGT\t0/2\t1|2\n",
    );
    cmd_norm::run(&svec(&[
        "-f",
        ref_p.to_str().unwrap(),
        "-c",
        "s",
        "-o",
        out_p.to_str().unwrap(),
        in_p.to_str().unwrap(),
    ]))
    .unwrap();
    let txt = fs::read_to_string(&out_p).unwrap();
    let body: Vec<&str> = txt.lines().filter(|l| !l.starts_with('#')).collect();
    assert_eq!(body.len(), 2);
    // Biallelic A>G with FASTA=G becomes G>A, GT 0/1 -> 1/0, 0/0 -> 1/1, AC=3.
    assert_eq!(body[0], "chr1\t2\t.\tG\tA\t50\tPASS\tDP=10;AC=3\tGT\t1/0\t1/1");
    // Multiallelic A>C,G with FASTA=G becomes G>C,A, GT 0/2 -> 2/0, 1|2 -> 1|0, AC=1,1.
    assert_eq!(body[1], "chr1\t5\t.\tG\tC,A\t50\tPASS\tDP=10;AC=1,1\tGT\t2/0\t1|0");
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_merge_preserves_info_and_remaps_format_ad_and_pl() {
    let dir = temp_dir("merge_info_ad");
    let v1 = dir.join("a.vcf");
    let v2 = dir.join("b.vcf");
    let out = dir.join("m.vcf");
    write_text(
        &v1,
        "##fileformat=VCFv4.2\n\
         ##contig=<ID=chr1,length=10000>\n\
         ##INFO=<ID=DP,Number=1,Type=Integer,Description=\"DP\">\n\
         ##INFO=<ID=AF,Number=A,Type=Float,Description=\"AF\">\n\
         ##INFO=<ID=XS,Number=1,Type=String,Description=\"Tag\">\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         ##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">\n\
         ##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">\n\
         ##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"PL\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n\
         chr1\t7373\t.\tC\tG\t50\tPASS\tDP=20;AF=0.761;XS=foo\tGT:DP:AD:PL\t0/1:20:10,10:30,0,40\n",
    );
    write_text(
        &v2,
        "##fileformat=VCFv4.2\n\
         ##contig=<ID=chr1,length=10000>\n\
         ##INFO=<ID=DP,Number=1,Type=Integer,Description=\"DP\">\n\
         ##INFO=<ID=AF,Number=A,Type=Float,Description=\"AF\">\n\
         ##INFO=<ID=XS,Number=1,Type=String,Description=\"Tag\">\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         ##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">\n\
         ##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">\n\
         ##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"PL\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS3\n\
         chr1\t7373\t.\tC\tA\t60\tPASS\tDP=29;AF=0.472;XS=bar\tGT:DP:AD:PL\t0/1:38:26,4:50,0,90\n",
    );
    cmd_merge::run(&svec(&["-o", out.to_str().unwrap(), v1.to_str().unwrap(), v2.to_str().unwrap()]))
        .unwrap();
    let txt = fs::read_to_string(&out).unwrap();
    let body: Vec<&str> = txt.lines().filter(|l| !l.starts_with('#')).collect();
    assert_eq!(body.len(), 1);
    let cols: Vec<&str> = body[0].split('\t').collect();
    assert_eq!(cols[4], "G,A");
    // INFO keeps DP=49, remapped AF=0.761,0.472, and XS=foo; does not inject AN/AC when absent.
    assert_eq!(cols[7], "DP=49;AF=0.761,0.472;XS=foo");
    // S1 (C>G -> alt 1): AD=10,10,. ; PL indices for (0/0,0/1,1/1,0/2,1/2,2/2) = 30,0,40,.,.,.
    assert_eq!(cols[9], "0/1:20:10,10,.:30,0,40,.,.,.");
    // S3 (C>A -> alt 2): AD=26,.,4 ; PL indices = 50,.,.,0,.,90
    assert_eq!(cols[10], "0/2:38:26,.,4:50,.,.,0,.,90");
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_isec_collapse_some_indels_and_multiallelic_sets() {
    let dir = temp_dir("isec_collapse");
    let a = dir.join("a.vcf");
    let b = dir.join("b.vcf");
    let hdr = "##fileformat=VCFv4.2\n##contig=<ID=c1,length=1000>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    write_text(
        &a,
        &format!(
            "{hdr}\
             c1\t10\t.\tC\tA\t50\tPASS\t.\n\
             c1\t20\t.\tC\tA,G\t50\tPASS\t.\n\
             c1\t30\t.\tC\tA,G\t50\tPASS\t.\n"
        ),
    );
    write_text(
        &b,
        &format!(
            "{hdr}\
             c1\t10\t.\tC\tG\t50\tPASS\t.\n\
             c1\t20\t.\tC\tG,T\t50\tPASS\t.\n\
             c1\t30\t.\tC\tG,A\t50\tPASS\t.\n"
        ),
    );

    let run_isec = |mode: &str, ncond: &str| -> Vec<String> {
        let out = dir.join(format!("out_{mode}_{ncond}.txt"));
        cmd_isec::run(&svec(&[
            "-c",
            mode,
            "-n",
            ncond,
            "-o",
            out.to_str().unwrap(),
            a.to_str().unwrap(),
            b.to_str().unwrap(),
        ]))
        .unwrap();
        fs::read_to_string(&out)
            .unwrap()
            .lines()
            .map(|s| s.to_string())
            .collect()
    };

    // -c some: pos 10 (C>A vs C>G) is NOT shared; pos 20 (shares G) and pos 30 (shares A,G) ARE shared.
    assert_eq!(run_isec("some", "=2").len(), 2);
    assert_eq!(run_isec("some", "~01").len(), 1);
    // -c all: all 3 positions match.
    assert_eq!(run_isec("all", "=2").len(), 3);
    // -c none: only pos 30 matches (same ALT set {A,G} in different order).
    assert_eq!(run_isec("none", "=2").len(), 1);
    // -c indels: implies shared-ALT matching on multiallelic SNPs (pos 20 & 30 match, pos 10 does not).
    assert_eq!(run_isec("indels", "=2").len(), 2);
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_stats_padded_snp_idd_vaf_psc_qual_sis_af() {
    let dir = temp_dir("stats_compat");
    let in_p = dir.join("s.vcf");
    let out_p = dir.join("stats.txt");
    write_text(
        &in_p,
        "##fileformat=VCFv4.2\n\
         ##contig=<ID=c1,length=1000>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         ##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n\
         c1\t10\t.\tA\tG\t50.5\tPASS\t.\tGT:AD\t0/1:10,10\t0/0:20,0\n\
         c1\t20\t.\tAT\tAC,A\t25.7\tPASS\t.\tGT:AD\t0/1:10,10,0\t0/2:15,0,5\n\
         c1\t30\t.\tAC\tGT\t60.0\tPASS\t.\tGT:AD\t0/1:10,10\t1/1:0,20\n\
         c1\t40\t.\tC\tT\t.\t.\t.\tGT:AD\t1/1:0,20\t./.:.\n",
    );
    cmd_stats::run(&svec(&["-s", "-", "-o", out_p.to_str().unwrap(), in_p.to_str().unwrap()]))
        .unwrap();
    let txt = fs::read_to_string(&out_p).unwrap();
    // Padded SNP AT>AC is excluded from TSTV (only A>G and C>T counted -> ts=2, tv=0).
    assert!(txt.contains("TSTV\t0\t2\t0\t0.00\t2\t0\t0.00\n"), "{txt}");
    // IDD emits mean VAF from AD (pos 20 S2 0/2 AD=15,0,5 -> VAF=0.25).
    assert!(txt.contains("IDD\t0\t-1\t1\t1\t0.25\n"), "{txt}");
    // QUAL preserves 0.1 resolution and missing `.`.
    assert!(txt.contains("QUAL\t0\t.\t1\t1\t0\t0\n"), "{txt}");
    assert!(txt.contains("QUAL\t0\t25.7\t0\t0\t0\t1\n"), "{txt}");
    assert!(txt.contains("QUAL\t0\t50.5\t1\t1\t0\t0\n"), "{txt}");
    // SiS and AF sections are emitted.
    assert!(txt.contains("SiS\t0\t1\t1\t1\t0\t1\t0\t0\t1\n"), "{txt}");
    assert!(txt.contains("AF\t0\t0.000000\t"), "{txt}");
    // PSC S2: pos 30 MNP 1/1 is NOT counted in nNonRefHom (must be 0).
    assert!(txt.contains("PSC\t0\tS2\t1\t0\t0\t0\t0\t1\t20.0\t"), "{txt}");
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_consensus_iupac_default_and_1piu_2piu() {
    let dir = temp_dir("cons_iupac");
    let ref_p = dir.join("ref.fa");
    let vcf_p = dir.join("v.vcf");
    write_text(&ref_p, ">c1\nGGGGGGGGGG\n");
    write_text(
        &vcf_p,
        "##fileformat=VCFv4.2\n\
         ##contig=<ID=c1,length=10>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n\
         c1\t2\t.\tG\tA\t50\tPASS\t.\tGT\t0/1\n\
         c1\t4\t.\tG\tC\t50\tPASS\t.\tGT\t0|1\n\
         c1\t6\t.\tG\tT\t50\tPASS\t.\tGT\t1|0\n\
         c1\t8\t.\tG\tA,C\t50\tPASS\t.\tGT\t1/2\n\
         c1\t10\t.\tG\tT\t50\tPASS\t.\tGT\t1/1\n",
    );

    let run_cons = |extra: &[&str]| -> String {
        let out = dir.join(format!("c_{}.fa", extra.join("_")));
        let mut args: Vec<&str> = vec!["-f", ref_p.to_str().unwrap()];
        args.extend_from_slice(extra);
        args.extend_from_slice(&["-o", out.to_str().unwrap(), vcf_p.to_str().unwrap()]);
        cmd_consensus::run(&svec(&args)).unwrap();
        fs::read_to_string(&out)
            .unwrap()
            .lines()
            .filter(|l| !l.starts_with('>'))
            .collect()
    };

    // Matches verified bcftools 1.23.1 consensus outputs byte for byte.
    assert_eq!(run_cons(&["-s", "S1"]), "GRGSGKGMGT");
    assert_eq!(run_cons(&["-s", "S1", "-H", "1"]), "GGGGGTGAGT");
    assert_eq!(run_cons(&["-s", "S1", "-H", "1pIu"]), "GRGGGTGMGT");
    assert_eq!(run_cons(&["-s", "S1", "-H", "2pIu"]), "GRGCGGGMGT");
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_merge_custom_number_a_r_fields_and_input_order() {
    let dir = temp_dir("merge_custom_ar");
    let vx = dir.join("X.vcf");
    let vy = dir.join("Y.vcf");
    let out_xy = dir.join("xy.vcf");
    let out_yx = dir.join("yx.vcf");
    let hdr = "##fileformat=VCFv4.2\n\
               ##contig=<ID=c,length=20>\n\
               ##INFO=<ID=Z,Number=A,Type=Integer,Description=\"size\">\n\
               ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
               ##FORMAT=<ID=QX,Number=R,Type=Integer,Description=\"custom\">\n";
    write_text(
        &vx,
        &format!("{hdr}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tX\nc\t1\t.\tA\tC\t.\tPASS\tZ=7\tGT:QX\t0/1:1,7\n"),
    );
    write_text(
        &vy,
        &format!("{hdr}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tY\nc\t1\t.\tA\tG\t.\tPASS\tZ=8\tGT:QX\t0/1:1,8\n"),
    );

    cmd_merge::run(&svec(&[
        "-o",
        out_xy.to_str().unwrap(),
        vx.to_str().unwrap(),
        vy.to_str().unwrap(),
    ]))
    .unwrap();
    let body_xy: Vec<String> = fs::read_to_string(&out_xy)
        .unwrap()
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(String::from)
        .collect();
    assert_eq!(body_xy.len(), 1);
    assert_eq!(body_xy[0], "c\t1\t.\tA\tC,G\t.\tPASS\tZ=7,8\tGT:QX\t0/1:1,7,.\t0/2:1,.,8");

    cmd_merge::run(&svec(&[
        "-o",
        out_yx.to_str().unwrap(),
        vy.to_str().unwrap(),
        vx.to_str().unwrap(),
    ]))
    .unwrap();
    let body_yx: Vec<String> = fs::read_to_string(&out_yx)
        .unwrap()
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(String::from)
        .collect();
    assert_eq!(body_yx.len(), 1);
    assert_eq!(body_yx[0], "c\t1\t.\tA\tG,C\t.\tPASS\tZ=8,7\tGT:QX\t0/1:1,8,.\t0/2:1,.,7");
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_merge_rejects_contradictory_ref_alleles() {
    let dir = temp_dir("merge_conflict_ref");
    let vx = dir.join("X.vcf");
    let vc = dir.join("conflict.vcf");
    let vi = dir.join("indel_conflict.vcf");
    let out = dir.join("out.vcf");
    let hdr = "##fileformat=VCFv4.2\n\
               ##contig=<ID=c,length=20>\n\
               ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n";
    write_text(
        &vx,
        &format!("{hdr}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tX\nc\t1\t.\tAT\tA\t.\tPASS\t.\tGT\t0/1\n"),
    );
    write_text(
        &vc,
        &format!("{hdr}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tY\nc\t1\t.\tT\tG\t.\tPASS\t.\tGT\t0/1\n"),
    );
    write_text(
        &vi,
        &format!("{hdr}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tZ\nc\t1\t.\tAC\tA\t.\tPASS\t.\tGT\t0/1\n"),
    );

    let err1 = cmd_merge::run(&svec(&[
        "-o",
        out.to_str().unwrap(),
        vx.to_str().unwrap(),
        vc.to_str().unwrap(),
    ]))
    .unwrap_err();
    assert!(err1.to_string().contains("incompatible REF"), "{err1}");

    let err2 = cmd_merge::run(&svec(&[
        "-o",
        out.to_str().unwrap(),
        vx.to_str().unwrap(),
        vi.to_str().unwrap(),
    ]))
    .unwrap_err();
    assert!(err2.to_string().contains("incompatible REF"), "{err2}");
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_filter_site_aggregates_isolated_from_same_sample_scope() {
    let rec = VcfRecordRef::parse("c\t1\t.\tA\tC\t.\tPASS\t.\tDP\t4\t8").unwrap();

    // SUM(FMT/DP) is 12 site-wide under both `&&` and `&`.
    assert!(FilterExpr::parse("SUM(FMT/DP)>10 && FMT/DP>0").unwrap().eval(&rec));
    assert!(FilterExpr::parse("SUM(FMT/DP)>10 & FMT/DP>0").unwrap().eval(&rec));
    assert!(FilterExpr::parse("AVG(FMT/DP)==6 & FMT/DP==4").unwrap().eval(&rec));
    assert!(FilterExpr::parse("MAX(FMT/DP)==8 & FMT/DP==4").unwrap().eval(&rec));
    assert!(FilterExpr::parse("MIN(FMT/DP)==4 & FMT/DP==8").unwrap().eval(&rec));
    assert!(!FilterExpr::parse("SUM(FMT/DP)>10 & FMT/DP>9").unwrap().eval(&rec));
    // Explicit sample subscript inside aggregate remains respected.
    assert!(!FilterExpr::parse("SUM(FMT/DP[0])>10 & FMT/DP>0").unwrap().eval(&rec));
}

#[test]
fn test_consensus_multisample_default_iupac_and_haplotype_check() {
    let dir = temp_dir("cons_multisample");
    let ref_p = dir.join("ref.fa");
    let vcf_p = dir.join("xy.vcf");
    write_text(&ref_p, ">c\nAAACCC\n");
    write_text(
        &vcf_p,
        "##fileformat=VCFv4.2\n\
         ##contig=<ID=c,length=6>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tX\tY\n\
         c\t1\t.\tA\tC\t.\tPASS\t.\tGT\t0/0\t1/1\n\
         c\t2\t.\tA\tG\t.\tPASS\t.\tGT\t1/1\t1/1\n\
         c\t3\t.\tA\tT\t.\tPASS\t.\tGT\t0/0\t0/0\n",
    );

    let run_cons = |tag: &str, extra: &[&str]| -> String {
        let out = dir.join(format!("c_{tag}.fa"));
        let mut args: Vec<&str> = vec!["-f", ref_p.to_str().unwrap()];
        args.extend_from_slice(extra);
        args.extend_from_slice(&["-o", out.to_str().unwrap(), vcf_p.to_str().unwrap()]);
        cmd_consensus::run(&svec(&args)).unwrap();
        fs::read_to_string(&out)
            .unwrap()
            .lines()
            .filter(|l| !l.starts_with('>'))
            .collect()
    };

    // Default and -I pool alleles across all samples (0/0 + 1/1 -> M).
    assert_eq!(run_cons("default", &[]), "MGACCC");
    assert_eq!(run_cons("iupac", &["-I"]), "MGACCC");
    assert_eq!(run_cons("both", &["-s", "X,Y"]), "MGACCC");
    assert_eq!(run_cons("x", &["-s", "X"]), "AGACCC");
    assert_eq!(run_cons("y", &["-s", "Y"]), "CGACCC");
    assert_eq!(run_cons("nosample", &["-s", "-"]), "CGTCCC");

    // -H requires a single sample when multiple samples are selected.
    let out_err = dir.join("err.fa");
    let err = cmd_consensus::run(&svec(&[
        "-f",
        ref_p.to_str().unwrap(),
        "-H",
        "1",
        "-o",
        out_err.to_str().unwrap(),
        vcf_p.to_str().unwrap(),
    ]))
    .unwrap_err();
    assert!(err.to_string().contains("too many samples"), "{err}");
    let _ = fs::remove_dir_all(&dir);
}
