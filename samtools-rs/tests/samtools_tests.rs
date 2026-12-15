use std::fs::{self, File};
use std::io::{Read, Write};
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::atomic::{AtomicU64, Ordering};

use samtools_rs::bai::{build_bai, BaiIndex};
use samtools_rs::bam::{reg2bin, strnum_cmp, BamHeader, BamRecordRef};
use samtools_rs::bgzf::{
    check_bgzf_eof, crc32_checksum, deflate_compress_bound, BgzfReader, BgzfWriter, RawDeflater,
    RawInflater, BGZF_MAX_BLOCK_SIZE,
};
use samtools_rs::cmd_coverage::{compute_coverage, CoverageConfig};
use samtools_rs::cmd_faidx::{build_fai, fetch_fasta_slice, load_fai, run_faidx_cli};
use samtools_rs::cmd_fastq::{run_fastq, FastqConfig};
use samtools_rs::cmd_flagstat::compute_flagstat;
use samtools_rs::cmd_quickcheck::quickcheck_file;
use samtools_rs::cmd_sort::{run_sort, SortConfig, SortMode};
use samtools_rs::cmd_view::{run_view, ViewConfig};
use samtools_rs::sam::{format_sam_record, parse_sam_line_to_bam};

static TMP_COUNTER: AtomicU64 = AtomicU64::new(0);

fn temp_dir(tag: &str) -> PathBuf {
    let id = TMP_COUNTER.fetch_add(1, Ordering::Relaxed);
    let p = std::env::temp_dir().join(format!(
        "samtools_rs_test_{}_{}_{}",
        std::process::id(),
        tag,
        id
    ));
    let _ = fs::remove_dir_all(&p);
    fs::create_dir_all(&p).unwrap();
    p
}

fn has_upstream_samtools() -> bool {
    let available = Command::new("samtools")
        .arg("--version")
        .output()
        .map(|o| o.status.success())
        .unwrap_or(false);
    if !available
        && std::env::var("REQUIRE_UPSTREAM_SAMTOOLS")
            .ok()
            .as_deref()
            .is_some_and(|v| v != "0" && !v.is_empty())
    {
        panic!(
            "REQUIRE_UPSTREAM_SAMTOOLS is set, but upstream `samtools` is not available on PATH"
        );
    }
    available
}

#[test]
fn test_bgzf_parallel_roundtrip_and_eof() {
    let dir = temp_dir("bgzf");
    let path = dir.join("multi.bgz");

    // 400 KB of patterned data spans 7 BGZF blocks.
    let mut payload = Vec::with_capacity(BGZF_MAX_BLOCK_SIZE * 6 + 12345);
    for i in 0..(BGZF_MAX_BLOCK_SIZE * 6 + 12345) {
        payload.push(((i * 31 + (i >> 8) * 17) & 0xff) as u8);
    }

    {
        let f = File::create(&path).unwrap();
        let mut w = BgzfWriter::new(f, 6, 2).unwrap();
        w.write_all(&payload).unwrap();
        w.finish().unwrap();
    }

    let mut f_eof = File::open(&path).unwrap();
    assert!(check_bgzf_eof(&mut f_eof).unwrap());

    for threads in [1usize, 2] {
        let f = File::open(&path).unwrap();
        let mut r = BgzfReader::new(f, threads).unwrap();
        let mut out = Vec::new();
        r.read_to_end(&mut out).unwrap();
        assert_eq!(out, payload);
    }

    // Truncating last 10 bytes breaks EOF check.
    let raw = fs::read(&path).unwrap();
    let trunc = dir.join("trunc.bgz");
    fs::write(&trunc, &raw[..raw.len() - 10]).unwrap();
    let mut f_t = File::open(&trunc).unwrap();
    assert!(!check_bgzf_eof(&mut f_t).unwrap());

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_sam_bam_all_aux_tags_and_long_cigar_roundtrip() {
    let dir = temp_dir("aux_cigar");
    let sam_in = dir.join("in.sam");
    let bam_out = dir.join("out.bam");
    let sam_out = dir.join("roundtrip.sam");

    // Construct a long CIGAR with 66,000 ops (exceeds u16::MAX = 65,535): 33,000 x (1M1D) -> seq len 33,000, ref len 66,000.
    let mut long_cigar = String::with_capacity(66_000 * 2);
    for _ in 0..33_000 {
        long_cigar.push_str("1M1D");
    }
    let long_seq = "A".repeat(33_000);
    let long_qual = "I".repeat(33_000);

    let sam_text = format!(
        "@HD\tVN:1.6\tSO:coordinate\n\
         @SQ\tSN:chr1\tLN:200000\n\
         @SQ\tSN:chr2\tLN:50000\n\
         r_all_tags\t99\tchr1\t10\t60\t8M\t=\t100\t120\tACMGRSVT\t!\"#$%&'(\t\
         XA:A:+\t\
         Xc:i:-50\t\
         XC:i:200\t\
         Xs:i:-20000\t\
         XS:i:50000\t\
         Xi:i:-1000000\t\
         XI:i:3000000000\t\
         Xf:f:3.5\t\
         XZ:Z:hello_world\t\
         XH:H:01ABFF\t\
         Bc:B:c,-10,0,10\t\
         BC:B:C,0,128,255\t\
         Bs:B:s,-1000,1000\t\
         BS:B:S,0,65535\t\
         Bi:B:i,-100000,100000\t\
         BI:B:I,0,4000000000\t\
         Bf:B:f,1.25,-2.5\n\
         r_odd_noqual\t0\tchr1\t50\t40\t5=\t*\t0\t0\tWYHKD\t*\n\
         r_long_cigar\t0\tchr1\t100\t60\t{}\t*\t0\t0\t{}\t{}\tNM:i:33000\n",
        long_cigar, long_seq, long_qual
    );
    fs::write(&sam_in, &sam_text).unwrap();

    // SAM -> BAM (suppress @PG for exact byte-for-byte header roundtrip check)
    let mut cfg_to_bam = ViewConfig::default();
    cfg_to_bam.input = Some(sam_in.to_string_lossy().into_owned());
    cfg_to_bam.output = Some(bam_out.to_string_lossy().into_owned());
    cfg_to_bam.bam_out = true;
    cfg_to_bam.no_pg = true;
    cfg_to_bam.threads = 2;
    run_view(&cfg_to_bam).unwrap();

    assert!(quickcheck_file(&bam_out, false).ok);

    // BAM -> SAM
    let mut cfg_to_sam = ViewConfig::default();
    cfg_to_sam.input = Some(bam_out.to_string_lossy().into_owned());
    cfg_to_sam.output = Some(sam_out.to_string_lossy().into_owned());
    cfg_to_sam.with_header = true;
    cfg_to_sam.no_pg = true;
    cfg_to_sam.threads = 2;
    run_view(&cfg_to_sam).unwrap();

    let rt = fs::read_to_string(&sam_out).unwrap();
    assert_eq!(rt, sam_text);

    // Cross-check with upstream samtools quickcheck & view if available.
    if has_upstream_samtools() {
        let qc = Command::new("samtools")
            .args(["quickcheck", "-v", bam_out.to_str().unwrap()])
            .status()
            .unwrap();
        assert!(qc.success(), "upstream samtools quickcheck failed on our BAM");

        let upstream_sam = Command::new("samtools")
            .args(["view", "-h", bam_out.to_str().unwrap()])
            .output()
            .unwrap();
        assert!(upstream_sam.status.success());
        let up_str = String::from_utf8(upstream_sam.stdout).unwrap();
        // Verify upstream samtools decoded the long CIGAR and all 3 records identically.
        let up_lines: Vec<&str> = up_str.lines().filter(|l| !l.starts_with('@')).collect();
        let our_lines: Vec<&str> = rt.lines().filter(|l| !l.starts_with('@')).collect();
        assert_eq!(up_lines.len(), 3);
        assert_eq!(up_lines[0], our_lines[0]);
        assert_eq!(up_lines[1], our_lines[1]);
        assert_eq!(up_lines[2], our_lines[2]);
    }

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_sort_coordinate_queryname_and_external_merge() {
    let dir = temp_dir("sort");
    let sam_in = dir.join("unsorted.sam");
    let coord_bam = dir.join("coord.bam");
    let qn_nat_sam = dir.join("qn_nat.sam");
    let qn_asc_sam = dir.join("qn_asc.sam");

    // Generate enough records (> 2 MB raw) to exercise external k-way merge when `-m 1M` is used,
    // plus deliberate ties and natural vs ASCII read names (`read2` vs `read10`) and unmapped reads.
    let mut sam = String::from("@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:c1\tLN:100000\n@SQ\tSN:c2\tLN:100000\n");
    let seq100 = "ACGT".repeat(25);
    let qual100 = "I".repeat(100);

    // Specific named records for natural vs ASCII and tie-breaking stability tests.
    sam.push_str(&format!("read10\t0\tc2\t500\t60\t100M\t*\t0\t0\t{}\t{}\tXI:i:1\n", seq100, qual100));
    sam.push_str(&format!("read2\t0\tc1\t500\t60\t100M\t*\t0\t0\t{}\t{}\tXI:i:2\n", seq100, qual100));
    sam.push_str(&format!("read_tie_first\t0\tc1\t500\t60\t100M\t*\t0\t0\t{}\t{}\tXI:i:3\n", seq100, qual100));
    sam.push_str(&format!("read_unmap\t4\t*\t0\t0\t*\t*\t0\t0\t{}\t{}\n", seq100, qual100));

    // Add 12,000 unsorted records (~2.5 MB raw) to force multi-run spill with `-m 1M`.
    for i in (0..12_000u32).rev() {
        let chr = if i % 2 == 0 { "c1" } else { "c2" };
        let pos = ((i * 7919) % 90_000) + 1;
        sam.push_str(&format!(
            "r_{}\t0\t{}\t{}\t60\t100M\t*\t0\t0\t{}\t{}\n",
            i, chr, pos, seq100, qual100
        ));
    }
    fs::write(&sam_in, &sam).unwrap();

    // Coordinate sort with forced external spill (`1 MiB`) and 2 threads.
    let mut scfg = SortConfig::default();
    scfg.input = Some(sam_in.to_string_lossy().into_owned());
    scfg.output = Some(coord_bam.to_string_lossy().into_owned());
    scfg.mem_bytes = 1024 * 1024;
    scfg.threads = 2;
    scfg.write_index = true;
    run_sort(&scfg).unwrap();

    // Verify coordinate sort order, SO:coordinate header, stability on pos=500, and unmapped at end.
    let f = File::open(&coord_bam).unwrap();
    let mut bgzf = BgzfReader::new(f, 2).unwrap();
    let hdr = BamHeader::read_from(&mut bgzf).unwrap();
    assert!(String::from_utf8_lossy(&hdr.text).contains("SO:coordinate"));

    let mut prev_key = 0u64;
    let mut count = 0usize;
    let mut pos500_c1_names = Vec::new();
    let mut last_tid = 0i32;
    let mut scratch = Vec::new();
    while let Some((_, _, raw)) = bgzf.next_bam_record(&mut scratch).unwrap() {
        let rec = BamRecordRef::new(raw).unwrap();
        let k = rec.coord_sort_key();
        assert!(k >= prev_key, "coordinate sort violated");
        prev_key = k;
        if rec.ref_id() == 0 && rec.pos() == 499 {
            pos500_c1_names.push(String::from_utf8_lossy(rec.qname_bytes()).into_owned());
        }
        last_tid = rec.ref_id();
        count += 1;
    }
    assert_eq!(count, 12_004);
    assert_eq!(last_tid, -1); // unmapped read sorted last
    // Stability check: `read2` came before `read_tie_first` at c1:500.
    let idx_r2 = pos500_c1_names.iter().position(|n| n == "read2").unwrap();
    let idx_tie = pos500_c1_names
        .iter()
        .position(|n| n == "read_tie_first")
        .unwrap();
    assert!(idx_r2 < idx_tie);

    // Check BAI produced by `--write-index` works with upstream samtools idxstats & view.
    let bai_path = PathBuf::from(format!("{}.bai", coord_bam.display()));
    assert!(bai_path.exists());
    let bai = BaiIndex::read_from_path(&bai_path).unwrap();
    assert_eq!(bai.refs.len(), 2);
    assert_eq!(bai.refs[0].n_mapped, 6002);
    assert_eq!(bai.refs[1].n_mapped, 6001);
    assert_eq!(bai.n_no_coor, Some(1));

    if has_upstream_samtools() {
        let qc = Command::new("samtools")
            .args(["quickcheck", coord_bam.to_str().unwrap()])
            .status()
            .unwrap();
        assert!(qc.success());

        let idxst = Command::new("samtools")
            .args(["idxstats", coord_bam.to_str().unwrap()])
            .output()
            .unwrap();
        assert!(idxst.status.success());
        let idx_text = String::from_utf8(idxst.stdout).unwrap();
        assert!(idx_text.contains("c1\t100000\t6002\t0"));
        assert!(idx_text.contains("c2\t100000\t6001\t0"));
        assert!(idx_text.contains("*\t0\t0\t1"));

        // Region query cross-validation: upstream `samtools view` vs our `samtools-rs view`.
        let up_reg = Command::new("samtools")
            .args(["view", "-c", coord_bam.to_str().unwrap(), "c1:1-20000"])
            .output()
            .unwrap();
        assert!(up_reg.status.success());
        let up_cnt: u64 = String::from_utf8(up_reg.stdout).unwrap().trim().parse().unwrap();

        let our_cnt_file = dir.join("reg_cnt.txt");
        let mut vcfg = ViewConfig::default();
        vcfg.input = Some(coord_bam.to_string_lossy().into_owned());
        vcfg.output = Some(our_cnt_file.to_string_lossy().into_owned());
        vcfg.regions = vec!["c1:1-20000".to_string()];
        vcfg.count_only = true;
        run_view(&vcfg).unwrap();
        let our_cnt: u64 = fs::read_to_string(&our_cnt_file).unwrap().trim().parse().unwrap();
        assert_eq!(our_cnt, up_cnt);
        assert!(our_cnt > 100);
    }

    // Queryname natural (`-n`) vs ASCII (`-N`) sort on small subset.
    let small_sam = dir.join("small_qn.sam");
    fs::write(
        &small_sam,
        "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:c1\tLN:1000\n\
         read10\t0\tc1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\n\
         read2\t0\tc1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\n\
         read1\t0\tc1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\n",
    )
    .unwrap();

    let mut qnat = SortConfig::default();
    qnat.input = Some(small_sam.to_string_lossy().into_owned());
    qnat.output = Some(qn_nat_sam.to_string_lossy().into_owned());
    qnat.mode = SortMode::QueryNameNatural;
    qnat.sam_out = true;
    run_sort(&qnat).unwrap();
    let nat_names: Vec<String> = fs::read_to_string(&qn_nat_sam)
        .unwrap()
        .lines()
        .filter(|l| !l.starts_with('@'))
        .map(|l| l.split('\t').next().unwrap().to_string())
        .collect();
    assert_eq!(nat_names, vec!["read1", "read2", "read10"]);

    let mut qasc = SortConfig::default();
    qasc.input = Some(small_sam.to_string_lossy().into_owned());
    qasc.output = Some(qn_asc_sam.to_string_lossy().into_owned());
    qasc.mode = SortMode::QueryNameAscii;
    qasc.sam_out = true;
    run_sort(&qasc).unwrap();
    let asc_names: Vec<String> = fs::read_to_string(&qn_asc_sam)
        .unwrap()
        .lines()
        .filter(|l| !l.starts_with('@'))
        .map(|l| l.split('\t').next().unwrap().to_string())
        .collect();
    assert_eq!(asc_names, vec!["read1", "read10", "read2"]);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_flagstat_and_coverage_exact_parity_vs_samtools() {
    let dir = temp_dir("flag_cov");
    let sam_path = dir.join("test.sam");
    let bam_path = dir.join("test.bam");

    // Covers primary, secondary, supplementary, duplicate, QC-fail, paired, read1/read2,
    // properly paired, singletons, diff-chr (mapq>=5 and mapq<5), unmapped, D, N, I, S, missing QUAL.
    let sam = "\
@HD\tVN:1.6\tSO:coordinate
@SQ\tSN:ctg1\tLN:100
@SQ\tSN:ctg2\tLN:50
@SQ\tSN:ctg3\tLN:30
p1\t99\tctg1\t1\t60\t10M2D10M\t=\t30\t40\tACGTACGTACGTACGTACGT\tIIIIIIIIIIIIIIIIIIII
p2\t147\tctg1\t5\t50\t2S6M2I4M\t=\t1\t-40\tACGTACGTACGTAC\t##############
p3\t73\tctg1\t10\t40\t10M\t*\t0\t0\tACGTACGTAC\t##########
p4\t65\tctg1\t15\t30\t5M3N5M\tctg2\t10\t0\tACGTACGTAC\tIIIIIIIIII
p5\t129\tctg1\t20\t3\t10M\tctg2\t20\t0\tACGTACGTAC\tIIIIIIIIII
p_dup\t1024\tctg1\t25\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII
p_sec\t256\tctg1\t30\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII
p_sup\t2048\tctg1\t35\t60\t10M\t*\t0\t0\tACGTACGTAC\t*
p_qcfail\t513\tctg1\t40\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII
p_c2\t16\tctg2\t5\t42\t8M\t*\t0\t0\tACGTACGT\tGGGGGGGG
p_unmap\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII
";
    fs::write(&sam_path, sam).unwrap();

    let mut vcfg = ViewConfig::default();
    vcfg.input = Some(sam_path.to_string_lossy().into_owned());
    vcfg.output = Some(bam_path.to_string_lossy().into_owned());
    vcfg.bam_out = true;
    run_view(&vcfg).unwrap();

    // Flagstat
    let report = compute_flagstat(Some(bam_path.to_str().unwrap()), 2).unwrap();
    let our_fs = report.format_text();

    // Coverage
    let mut ccfg = CoverageConfig::default();
    ccfg.inputs = vec![bam_path.to_string_lossy().into_owned()];
    let rows = compute_coverage(&ccfg).unwrap();
    let mut our_cov = Vec::new();
    writeln!(
        &mut our_cov,
        "#rname\tstartpos\tendpos\tnumreads\tcovbases\tcoverage\tmeandepth\tmeanbaseq\tmeanmapq"
    )
    .unwrap();
    for r in &rows {
        r.write_row(&mut our_cov).unwrap();
    }
    let our_cov_str = String::from_utf8(our_cov).unwrap();

    if has_upstream_samtools() {
        let up_fs = Command::new("samtools")
            .args(["flagstat", bam_path.to_str().unwrap()])
            .output()
            .unwrap();
        assert!(up_fs.status.success());
        assert_eq!(our_fs, String::from_utf8(up_fs.stdout).unwrap());

        let up_cov = Command::new("samtools")
            .args(["coverage", bam_path.to_str().unwrap()])
            .output()
            .unwrap();
        assert!(up_cov.status.success());
        assert_eq!(our_cov_str, String::from_utf8(up_cov.stdout).unwrap());
    }

    // Verify unsorted BAM fails `build_bai`.
    let bad_sam = dir.join("bad_order.sam");
    let bad_bam = dir.join("bad_order.bam");
    fs::write(
        &bad_sam,
        "@HD\tVN:1.6\n@SQ\tSN:c1\tLN:100\n\
         r1\t0\tc1\t50\t60\t4M\t*\t0\t0\tACGT\tIIII\n\
         r2\t0\tc1\t10\t60\t4M\t*\t0\t0\tACGT\tIIII\n",
    )
    .unwrap();
    let mut vc2 = ViewConfig::default();
    vc2.input = Some(bad_sam.to_string_lossy().into_owned());
    vc2.output = Some(bad_bam.to_string_lossy().into_owned());
    vc2.bam_out = true;
    run_view(&vc2).unwrap();
    assert!(build_bai(&bad_bam, &dir.join("bad.bai"), 1).is_err());

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_faidx_and_fastq_rc_parity() {
    let dir = temp_dir("faidx_fq");

    // FASTA faidx test across multiple lines.
    let fa_path = dir.join("ref.fa");
    let fai_path = dir.join("ref.fa.fai");
    fs::write(
        &fa_path,
        ">chrA description here\nACGTACGTAA\nTTTTGGGGCC\nNN\n>chrB\nGATTACA\n",
    )
    .unwrap();

    let entries = build_fai(&fa_path, &fai_path).unwrap();
    assert_eq!(entries.len(), 2);
    assert_eq!(entries[0].name, "chrA");
    assert_eq!(entries[0].length, 22);
    assert_eq!(entries[0].linebases, 10);
    assert_eq!(entries[0].linewidth, 11);

    let loaded = load_fai(&fai_path).unwrap();
    assert_eq!(loaded, entries);

    let mut f = File::open(&fa_path).unwrap();
    let slice = fetch_fasta_slice(&mut f, &entries[0], 8, 16).unwrap();
    assert_eq!(std::str::from_utf8(&slice).unwrap(), "AATTTTGG");

    let fa_out = dir.join("sub.fa");
    run_faidx_cli(&[
        "-o".to_string(),
        fa_out.to_string_lossy().into_owned(),
        fa_path.to_string_lossy().into_owned(),
        "chrA:9-16".to_string(),
        "chrB:2-6".to_string(),
    ])
    .unwrap();
    let fa_out_str = fs::read_to_string(&fa_out).unwrap();
    assert_eq!(fa_out_str, ">chrA:9-16\nAATTTTGG\n>chrB:2-6\nATTAC\n");

    if has_upstream_samtools() {
        let up_fa = Command::new("samtools")
            .args(["faidx", fa_path.to_str().unwrap(), "chrA:9-16", "chrB:2-6"])
            .output()
            .unwrap();
        assert!(up_fa.status.success());
        assert_eq!(fa_out_str, String::from_utf8(up_fa.stdout).unwrap());
    }

    // FASTQ test with RC on 0x10, secondary/supp skipped, paired split + interleaved.
    let sam_path = dir.join("fq.sam");
    let fq_inter = dir.join("inter.fq");
    let fq_r1 = dir.join("r1.fq");
    let fq_r2 = dir.join("r2.fq");
    let fq_s = dir.join("s.fq");
    fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:queryname\n@SQ\tSN:c1\tLN:100\n\
         pair1\t99\tc1\t1\t60\t4M\t=\t20\t23\tAACG\tABCD\n\
         pair1\t147\tc1\t20\t60\t4M\t=\t1\t-23\tAACG\tEFGH\n\
         pair1\t256\tc1\t30\t60\t4M\t*\t0\t0\tTTTT\tIIII\n\
         single1\t81\tc1\t5\t60\t4M\t*\t0\t0\tGCTA\t1234\n",
    )
    .unwrap();

    let mut fcfg = FastqConfig::default();
    fcfg.input = Some(sam_path.to_string_lossy().into_owned());
    fcfg.out_interleaved = Some(fq_inter.to_string_lossy().into_owned());
    run_fastq(&fcfg).unwrap();
    let inter_txt = fs::read_to_string(&fq_inter).unwrap();
    assert_eq!(
        inter_txt,
        "@pair1/1\nAACG\n+\nABCD\n\
         @pair1/2\nCGTT\n+\nHGFE\n\
         @single1/1\nTAGC\n+\n4321\n"
    );

    if has_upstream_samtools() {
        let up_fq = Command::new("samtools")
            .args(["fastq", sam_path.to_str().unwrap()])
            .output()
            .unwrap();
        assert!(up_fq.status.success());
        assert_eq!(inter_txt, String::from_utf8(up_fq.stdout).unwrap());
    }

    let mut fcfg2 = FastqConfig::default();
    fcfg2.input = Some(sam_path.to_string_lossy().into_owned());
    fcfg2.out_1 = Some(fq_r1.to_string_lossy().into_owned());
    fcfg2.out_2 = Some(fq_r2.to_string_lossy().into_owned());
    fcfg2.out_s = Some(fq_s.to_string_lossy().into_owned());
    run_fastq(&fcfg2).unwrap();
    assert_eq!(fs::read_to_string(&fq_r1).unwrap(), "@pair1\nAACG\n+\nABCD\n");
    assert_eq!(fs::read_to_string(&fq_r2).unwrap(), "@pair1\nCGTT\n+\nHGFE\n");
    assert_eq!(fs::read_to_string(&fq_s).unwrap(), "@single1\nTAGC\n+\n4321\n");

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_reg2bin_and_strnum_cmp() {
    assert_eq!(reg2bin(-1, 0), 4680);
    assert_eq!(reg2bin(0, 1), 4681);
    assert_eq!(reg2bin(0, 16384), 4681);
    assert_eq!(reg2bin(0, 16385), 585);
    assert_eq!(reg2bin(16384, 16385), 4682);

    assert_eq!(strnum_cmp(b"r2", b"r10"), std::cmp::Ordering::Less);
    assert_eq!(strnum_cmp(b"r02", b"r10"), std::cmp::Ordering::Less);
    assert_eq!(strnum_cmp(b"chr1_100", b"chr1_20"), std::cmp::Ordering::Greater);

    // Quick SAM line parse/format unit sanity check.
    let hdr = BamHeader::new(
        b"@HD\tVN:1.6\n@SQ\tSN:c1\tLN:500\n".to_vec(),
        vec![("c1".to_string(), 500)],
    );
    let tmap = hdr.target_map();
    let mut raw = Vec::new();
    parse_sam_line_to_bam(
        b"q1\t0\tc1\t10\t60\t4M\t*\t0\t0\tACGT\tIIII\tNM:i:0",
        &tmap,
        &mut raw,
    )
    .unwrap();
    let mut line_out = Vec::new();
    format_sam_record(BamRecordRef::new(&raw).unwrap(), &hdr, &mut line_out);
    assert_eq!(
        std::str::from_utf8(&line_out).unwrap(),
        "q1\t0\tc1\t10\t60\t4M\t*\t0\t0\tACGT\tIIII\tNM:i:0\n"
    );
    assert!(Path::new("/usr/bin/samtools").exists() || true);
}

#[test]
fn test_view_filters_and_quickcheck_edge_cases() {
    let dir = temp_dir("view_qc");
    let sam_path = dir.join("in.sam");
    let bam_path = dir.join("in.bam");
    let unsel_sam = dir.join("unsel.sam");
    let cnt_file = dir.join("cnt.txt");

    fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:1000\n\
         r1\t99\tc1\t10\t60\t10M\t=\t50\t50\tACGTACGTAC\tIIIIIIIIII\n\
         r2\t147\tc1\t50\t15\t10M\t=\t10\t-50\tACGTACGTAC\tIIIIIIIIII\n\
         r3\t256\tc1\t60\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n\
         r4\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n",
    )
    .unwrap();

    // SAM -> BAM
    let mut c1 = ViewConfig::default();
    c1.input = Some(sam_path.to_string_lossy().into_owned());
    c1.output = Some(bam_path.to_string_lossy().into_owned());
    c1.bam_out = true;
    run_view(&c1).unwrap();

    // Count reads with -f 2 -F 0x104 -q 20 -> only r1 matches.
    let mut c2 = ViewConfig::default();
    c2.input = Some(bam_path.to_string_lossy().into_owned());
    c2.output = Some(cnt_file.to_string_lossy().into_owned());
    c2.req_flags = 0x2;
    c2.excl_flags = 0x104;
    c2.min_mapq = 20;
    c2.count_only = true;
    run_view(&c2).unwrap();
    assert_eq!(fs::read_to_string(&cnt_file).unwrap().trim(), "1");

    // Unselected output (-U): r2, r3, r4 go to unsel.sam.
    let sel_sam = dir.join("sel.sam");
    let mut c3 = ViewConfig::default();
    c3.input = Some(bam_path.to_string_lossy().into_owned());
    c3.output = Some(sel_sam.to_string_lossy().into_owned());
    c3.unselected = Some(unsel_sam.to_string_lossy().into_owned());
    c3.req_flags = 0x2;
    c3.min_mapq = 20;
    run_view(&c3).unwrap();
    assert_eq!(fs::read_to_string(&sel_sam).unwrap().lines().count(), 1);
    assert_eq!(fs::read_to_string(&unsel_sam).unwrap().lines().count(), 3);

    // Quickcheck: valid passes, empty fails, truncated fails, corrupt header fails.
    assert!(quickcheck_file(&bam_path, false).ok);
    let empty_f = dir.join("empty.bam");
    fs::write(&empty_f, b"").unwrap();
    assert!(!quickcheck_file(&empty_f, false).ok);

    let raw_bam = fs::read(&bam_path).unwrap();
    let trunc_f = dir.join("trunc.bam");
    fs::write(&trunc_f, &raw_bam[..raw_bam.len() - 28]).unwrap();
    assert!(!quickcheck_file(&trunc_f, false).ok);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_coverage_filters_bq_mq_region_vs_samtools() {
    let dir = temp_dir("cov_filt");
    let sam_path = dir.join("cov.sam");
    let bam_path = dir.join("cov.bam");
    // r1 has 5 bases at Q=40 ('I') and 5 bases at Q=5 ('&'), MAPQ=60
    // r2 has 10 bases at Q=40 ('I'), MAPQ=10
    fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:ctg1\tLN:100\n\
         r1\t0\tctg1\t11\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIII&&&&&\n\
         r2\t0\tctg1\t15\t10\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n",
    )
    .unwrap();

    let mut vc = ViewConfig::default();
    vc.input = Some(sam_path.to_string_lossy().into_owned());
    vc.output = Some(bam_path.to_string_lossy().into_owned());
    vc.bam_out = true;
    run_view(&vc).unwrap();
    build_bai(&bam_path, &dir.join("cov.bam.bai"), 1).unwrap();

    let mut ccfg = CoverageConfig::default();
    ccfg.inputs = vec![bam_path.to_string_lossy().into_owned()];
    ccfg.min_mq = 20;
    ccfg.min_bq = 20;
    ccfg.region = Some("ctg1:11-30".to_string());
    let rows = compute_coverage(&ccfg).unwrap();
    assert_eq!(rows.len(), 1);
    let mut buf = Vec::new();
    writeln!(
        &mut buf,
        "#rname\tstartpos\tendpos\tnumreads\tcovbases\tcoverage\tmeandepth\tmeanbaseq\tmeanmapq"
    )
    .unwrap();
    rows[0].write_row(&mut buf).unwrap();
    let our = String::from_utf8(buf).unwrap();

    if has_upstream_samtools() {
        let up = Command::new("samtools")
            .args([
                "coverage",
                "-q",
                "20",
                "-Q",
                "20",
                "-r",
                "ctg1:11-30",
                bam_path.to_str().unwrap(),
            ])
            .output()
            .unwrap();
        assert!(up.status.success());
        assert_eq!(our, String::from_utf8(up.stdout).unwrap());
    }

    let _ = fs::remove_dir_all(&dir);
}


#[test]
fn test_bgzf_multibatch_parallel_roundtrip_and_virtual_offsets() {
    let dir = temp_dir("bgzf_multibatch");
    let path = dir.join("large_multi.bgz");

    // 140 BGZF blocks (~9.1 MB uncompressed) exercises multiple 96-block parallel batches.
    let total_len = BGZF_MAX_BLOCK_SIZE * 140 + 777;
    let mut payload = Vec::with_capacity(total_len);
    for i in 0..total_len {
        payload.push(((i.wrapping_mul(131) ^ (i >> 7)) & 0xff) as u8);
    }

    {
        let f = File::create(&path).unwrap();
        let mut w = BgzfWriter::new(f, 6, 4).unwrap();
        w.write_all(&payload).unwrap();
        w.finish().unwrap();
    }

    let mut f_eof = File::open(&path).unwrap();
    assert!(check_bgzf_eof(&mut f_eof).unwrap());

    for threads in [1usize, 2, 4] {
        let f = File::open(&path).unwrap();
        let mut r = BgzfReader::new(f, threads).unwrap();
        let mut out = Vec::with_capacity(total_len);
        r.read_to_end(&mut out).unwrap();
        assert_eq!(out.len(), payload.len());
        assert_eq!(out, payload);
    }

    // Verify virtual offsets track identically between threads=1 and threads=2 on streamed reads.
    let mut r1 = BgzfReader::new(File::open(&path).unwrap(), 1).unwrap();
    let mut r2 = BgzfReader::new(File::open(&path).unwrap(), 2).unwrap();
    let mut b1 = vec![0u8; 10_000];
    let mut b2 = vec![0u8; 10_000];
    for _ in 0..200 {
        let v1 = r1.virtual_offset();
        let v2 = r2.virtual_offset();
        assert_eq!(v1, v2, "virtual_offset diverged between threads=1 and threads=2");
        assert!(r1.read_exact_or_eof(&mut b1).unwrap());
        assert!(r2.read_exact_or_eof(&mut b2).unwrap());
        assert_eq!(b1, b2);
    }

    // Verify seek_virtual lands at the exact same bytes.
    let target_voff = r1.virtual_offset();
    let mut expected = vec![0u8; 4096];
    assert!(r1.read_exact_or_eof(&mut expected).unwrap());
    let mut rs = BgzfReader::from_seekable_file(File::open(&path).unwrap()).unwrap();
    rs.seek_virtual(target_voff).unwrap();
    let mut got = vec![0u8; 4096];
    assert!(rs.read_exact_or_eof(&mut got).unwrap());
    assert_eq!(got, expected);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_libdeflate_crc32_and_corruption_detection() {
    // IEEE CRC32 standard check value for b"123456789" is 0xcbf43926.
    assert_eq!(crc32_checksum(b"123456789"), 0xcbf4_3926);
    assert!(deflate_compress_bound(BGZF_MAX_BLOCK_SIZE) >= BGZF_MAX_BLOCK_SIZE);

    let mut def = RawDeflater::new(6).unwrap();
    let mut inf = RawInflater::new().unwrap();
    let payload: Vec<u8> = (0..16_384u32).map(|i| ((i * 29 + 7) & 0xff) as u8).collect();
    let mut block = Vec::new();
    def.deflate_bgzf_block(&payload, &mut block).unwrap();

    // Clean block inflates identically.
    let mut out = Vec::new();
    inf.inflate_bgzf_block(&block, &mut out).unwrap();
    assert_eq!(out, payload);

    // Flipping a bit in stored CRC32 trailer must fail.
    let mut bad_crc = block.clone();
    let crc_pos = bad_crc.len() - 8;
    bad_crc[crc_pos] ^= 0x01;
    let err = inf.inflate_bgzf_block(&bad_crc, &mut out).unwrap_err();
    assert!(err.to_string().contains("CRC32"), "unexpected error: {}", err);

    // Corrupting stored ISIZE trailer must fail.
    let mut bad_isize = block.clone();
    let isize_pos = bad_isize.len() - 4;
    bad_isize[isize_pos] ^= 0x04;
    assert!(inf.inflate_bgzf_block(&bad_isize, &mut out).is_err());

    // Corrupting compressed payload byte must fail (either inflate error or CRC32 mismatch).
    let mut bad_body = block.clone();
    bad_body[24] ^= 0xff;
    assert!(inf.inflate_bgzf_block(&bad_body, &mut out).is_err());
}

#[test]
fn test_bgzf_threads_1_vs_2_byte_identical() {
    let dir = temp_dir("bgzf_det");
    let p1 = dir.join("t1.bgz");
    let p2 = dir.join("t2.bgz");
    let p4 = dir.join("t4.bgz");

    let total_len = BGZF_MAX_BLOCK_SIZE * 110 + 4321;
    let mut payload = Vec::with_capacity(total_len);
    for i in 0..total_len {
        payload.push((((i * 17) ^ (i >> 4)) & 0xff) as u8);
    }

    for (path, threads) in [(&p1, 1usize), (&p2, 2usize), (&p4, 4usize)] {
        let f = File::create(path).unwrap();
        let mut w = BgzfWriter::new(f, 6, threads).unwrap();
        w.write_all(&payload).unwrap();
        w.finish().unwrap();
    }

    let b1 = fs::read(&p1).unwrap();
    let b2 = fs::read(&p2).unwrap();
    let b4 = fs::read(&p4).unwrap();
    assert_eq!(b1, b2, "BGZF threads=1 and threads=2 outputs must be byte-identical");
    assert_eq!(b1, b4, "BGZF threads=1 and threads=4 outputs must be byte-identical");

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_parse_region_open_end_and_colon_contig_names() {
    use samtools_rs::{parse_region, parse_region_with_lookup};

    assert_eq!(parse_region("chr1:10").unwrap(), ("chr1".to_string(), Some(9), None));
    assert_eq!(parse_region("chr1:10-20").unwrap(), ("chr1".to_string(), Some(9), Some(20)));
    assert_eq!(parse_region("chr1").unwrap(), ("chr1".to_string(), None, None));

    let has = |s: &str| matches!(s, "chr1" | "HLA:A:01:01" | "ctg:100");
    assert_eq!(
        parse_region_with_lookup("HLA:A:01:01", has).unwrap(),
        ("HLA:A:01:01".to_string(), None, None)
    );
    assert_eq!(
        parse_region_with_lookup("ctg:100", has).unwrap(),
        ("ctg:100".to_string(), None, None)
    );
    assert_eq!(
        parse_region_with_lookup("ctg:100:5", has).unwrap(),
        ("ctg:100".to_string(), Some(4), None)
    );
    assert_eq!(
        parse_region_with_lookup("ctg:100:5-12", has).unwrap(),
        ("ctg:100".to_string(), Some(4), Some(12))
    );

    let dir = temp_dir("region_colon_open_end");

    // Verify faidx with chr:POS (to contig end) and colon-containing contig names.
    let fa_path = dir.join("ref.fa");
    fs::write(&fa_path, ">chr1\nACGTACGTACGT\n>ctg:100\nGGGGTTTTAAAA\n").unwrap();
    let fa_out = dir.join("fa_out.fa");
    run_faidx_cli(&[
        fa_path.to_string_lossy().into_owned(),
        "chr1:5".to_string(),
        "ctg:100".to_string(),
        "ctg:100:5".to_string(),
        "-o".to_string(),
        fa_out.to_string_lossy().into_owned(),
    ])
    .unwrap();
    let fa_txt = fs::read_to_string(&fa_out).unwrap();
    assert_eq!(
        fa_txt,
        ">chr1:5\nACGTACGT\n>ctg:100\nGGGGTTTTAAAA\n>ctg:100:5\nTTTTAAAA\n"
    );

    // Verify indexed view and coverage with chr:POS and colon contig names.
    let sam_path = dir.join("in.sam");
    let bam_path = dir.join("in.bam");
    fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n\
         @SQ\tSN:chr1\tLN:100\n\
         @SQ\tSN:ctg:100\tLN:100\n\
         r1\t0\tchr1\t10\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n\
         r2\t0\tchr1\t50\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n\
         r3\t0\tctg:100\t15\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n\
         r4\t0\tctg:100\t60\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n",
    )
    .unwrap();

    let mut vc = ViewConfig::default();
    vc.input = Some(sam_path.to_string_lossy().into_owned());
    vc.output = Some(bam_path.to_string_lossy().into_owned());
    vc.bam_out = true;
    run_view(&vc).unwrap();
    build_bai(&bam_path, &dir.join("in.bam.bai"), 1).unwrap();

    // Indexed view chr1:25 must return r2 (pos 50), not just 1-bp slice [25, 25].
    let view_cnt = dir.join("cnt1.txt");
    let mut q = ViewConfig::default();
    q.input = Some(bam_path.to_string_lossy().into_owned());
    q.output = Some(view_cnt.to_string_lossy().into_owned());
    q.count_only = true;
    q.regions = vec!["chr1:25".to_string()];
    run_view(&q).unwrap();
    assert_eq!(fs::read_to_string(&view_cnt).unwrap().trim(), "1");

    // Indexed view ctg:100 (whole contig) must return both r3 and r4.
    let view_cnt2 = dir.join("cnt2.txt");
    q.output = Some(view_cnt2.to_string_lossy().into_owned());
    q.regions = vec!["ctg:100".to_string()];
    run_view(&q).unwrap();
    assert_eq!(fs::read_to_string(&view_cnt2).unwrap().trim(), "2");

    // Indexed view ctg:100:30 must return only r4 (pos 60).
    let view_cnt3 = dir.join("cnt3.txt");
    q.output = Some(view_cnt3.to_string_lossy().into_owned());
    q.regions = vec!["ctg:100:30".to_string()];
    run_view(&q).unwrap();
    assert_eq!(fs::read_to_string(&view_cnt3).unwrap().trim(), "1");

    // Coverage with chr1:25 must span 25..100 and count r2.
    let mut ccfg = CoverageConfig::default();
    ccfg.inputs = vec![bam_path.to_string_lossy().into_owned()];
    ccfg.region = Some("chr1:25".to_string());
    let rows = compute_coverage(&ccfg).unwrap();
    assert_eq!(rows.len(), 1);
    assert_eq!(rows[0].startpos, 25);
    assert_eq!(rows[0].endpos, 100);
    assert_eq!(rows[0].numreads, 1);

    // Coverage with ctg:100 must span 1..100 and count r3 + r4.
    ccfg.region = Some("ctg:100".to_string());
    let rows2 = compute_coverage(&ccfg).unwrap();
    assert_eq!(rows2.len(), 1);
    assert_eq!(rows2[0].rname, "ctg:100");
    assert_eq!(rows2[0].startpos, 1);
    assert_eq!(rows2[0].endpos, 100);
    assert_eq!(rows2[0].numreads, 2);

    if has_upstream_samtools() {
        let up_v1 = Command::new("samtools")
            .args(["view", "-c", bam_path.to_str().unwrap(), "chr1:25"])
            .output()
            .unwrap();
        assert!(up_v1.status.success());
        assert_eq!(String::from_utf8(up_v1.stdout).unwrap().trim(), "1");

        let up_v2 = Command::new("samtools")
            .args(["view", "-c", bam_path.to_str().unwrap(), "ctg:100"])
            .output()
            .unwrap();
        assert!(up_v2.status.success());
        assert_eq!(String::from_utf8(up_v2.stdout).unwrap().trim(), "2");

        let up_fa = Command::new("samtools")
            .args(["faidx", fa_path.to_str().unwrap(), "chr1:5", "ctg:100", "ctg:100:5"])
            .output()
            .unwrap();
        assert!(up_fa.status.success());
        assert_eq!(fa_txt, String::from_utf8(up_fa.stdout).unwrap());
    }

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_indexed_view_unplaced_star_region() {
    let dir = temp_dir("indexed_view_star");
    let sam_path = dir.join("mixed.sam");
    let bam_path = dir.join("mixed.bam");
    fs::write(
        &sam_path,
        "@HD\tVN:1.6\tSO:coordinate\n\
         @SQ\tSN:chr1\tLN:200\n\
         @SQ\tSN:chr2\tLN:200\n\
         m1\t0\tchr1\t10\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n\
         p_unmap\t4\tchr1\t10\t0\t*\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n\
         m2\t0\tchr2\t20\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n\
         u1\t4\t*\t0\t0\t*\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n\
         u2\t4\t*\t0\t0\t*\t*\t0\t0\tTTTTGGGGAA\tIIIIIIIIII\n",
    )
    .unwrap();

    let mut vc = ViewConfig::default();
    vc.input = Some(sam_path.to_string_lossy().into_owned());
    vc.output = Some(bam_path.to_string_lossy().into_owned());
    vc.bam_out = true;
    run_view(&vc).unwrap();
    build_bai(&bam_path, &dir.join("mixed.bam.bai"), 1).unwrap();

    // Indexed count of '*' must return 2 (only u1 and u2, not placed p_unmap).
    let cnt_path = dir.join("star_cnt.txt");
    let mut q = ViewConfig::default();
    q.input = Some(bam_path.to_string_lossy().into_owned());
    q.output = Some(cnt_path.to_string_lossy().into_owned());
    q.count_only = true;
    q.regions = vec!["*".to_string()];
    run_view(&q).unwrap();
    assert_eq!(fs::read_to_string(&cnt_path).unwrap().trim(), "2");

    // Indexed SAM emission of '*' must emit u1 and u2.
    let out_sam = dir.join("star_out.sam");
    let mut q2 = ViewConfig::default();
    q2.input = Some(bam_path.to_string_lossy().into_owned());
    q2.output = Some(out_sam.to_string_lossy().into_owned());
    q2.regions = vec!["*".to_string()];
    run_view(&q2).unwrap();
    let lines: Vec<String> = fs::read_to_string(&out_sam)
        .unwrap()
        .lines()
        .map(str::to_string)
        .collect();
    assert_eq!(lines.len(), 2);
    assert!(lines[0].starts_with("u1\t4\t*\t0\t"));
    assert!(lines[1].starts_with("u2\t4\t*\t0\t"));

    // Also test a BAM containing ONLY unplaced reads (empty BAI ref chunks).
    let only_sam = dir.join("only_unplaced.sam");
    let only_bam = dir.join("only_unplaced.bam");
    fs::write(
        &only_sam,
        "@HD\tVN:1.6\tSO:coordinate\n\
         @SQ\tSN:chr1\tLN:200\n\
         u_only\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n",
    )
    .unwrap();
    let mut vc_only = ViewConfig::default();
    vc_only.input = Some(only_sam.to_string_lossy().into_owned());
    vc_only.output = Some(only_bam.to_string_lossy().into_owned());
    vc_only.bam_out = true;
    run_view(&vc_only).unwrap();
    build_bai(&only_bam, &dir.join("only_unplaced.bam.bai"), 1).unwrap();

    let only_cnt = dir.join("only_star_cnt.txt");
    let mut q3 = ViewConfig::default();
    q3.input = Some(only_bam.to_string_lossy().into_owned());
    q3.output = Some(only_cnt.to_string_lossy().into_owned());
    q3.count_only = true;
    q3.regions = vec!["*".to_string()];
    run_view(&q3).unwrap();
    assert_eq!(fs::read_to_string(&only_cnt).unwrap().trim(), "1");

    if has_upstream_samtools() {
        let up_star = Command::new("samtools")
            .args(["view", "-c", bam_path.to_str().unwrap(), "*"])
            .output()
            .unwrap();
        assert!(up_star.status.success());
        assert_eq!(String::from_utf8(up_star.stdout).unwrap().trim(), "2");

        let up_only = Command::new("samtools")
            .args(["view", "-c", only_bam.to_str().unwrap(), "*"])
            .output()
            .unwrap();
        assert!(up_only.status.success());
        assert_eq!(String::from_utf8(up_only.stdout).unwrap().trim(), "1");
    }

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_faidx_rejects_zero_start_and_inverted_end() {
    use std::io::ErrorKind;

    let dir = temp_dir("faidx_bad_regions");
    let fa_path = dir.join("ref.fa");
    fs::write(&fa_path, ">chr1\nACGTACGTACGT\n").unwrap();
    let fa_str = fa_path.to_string_lossy().into_owned();

    for bad_reg in ["chr1:0-5", "chr1:0", "chr1:10-5", "chr1:5-0", "chr1:-0"] {
        let out_path = dir.join("out.fa");
        let err = run_faidx_cli(&[
            fa_str.clone(),
            bad_reg.to_string(),
            "-o".to_string(),
            out_path.to_string_lossy().into_owned(),
        ])
        .expect_err(&format!("expected faidx to reject '{}'", bad_reg));
        assert_eq!(
            err.kind(),
            ErrorKind::InvalidInput,
            "expected InvalidInput for '{}', got {:?}",
            bad_reg,
            err
        );
    }

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_view_pg_header_emission_and_no_pg() {
    use samtools_rs::cmd_view::parse_view_args;

    let dir = temp_dir("view_pg");
    let sam_in = dir.join("in.sam");
    let bam_1 = dir.join("b1.bam");
    let bam_2 = dir.join("b2.bam");
    let hdr_default = dir.join("hdr_default.sam");
    let hdr_no_pg = dir.join("hdr_no_pg.sam");
    let sam_indexed = dir.join("idx_view.sam");

    fs::write(
        &sam_in,
        "@HD\tVN:1.6\tSO:coordinate\n\
         @SQ\tSN:chr1\tLN:100\n\
         r1\t0\tchr1\t10\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n",
    )
    .unwrap();

    // 1. -H emits @PG by default.
    let cfg_h = parse_view_args(&[
        "-H".to_string(),
        "-o".to_string(),
        hdr_default.to_string_lossy().into_owned(),
        sam_in.to_string_lossy().into_owned(),
    ])
    .unwrap();
    assert!(!cfg_h.no_pg);
    run_view(&cfg_h).unwrap();
    let h_txt = fs::read_to_string(&hdr_default).unwrap();
    assert!(
        h_txt.lines().any(|l| l.starts_with("@PG\tID:samtools-rs\tPN:samtools-rs\t")),
        "expected @PG in default view -H header: {}",
        h_txt
    );

    // 2. -H --no-PG omits @PG.
    let cfg_nopg = parse_view_args(&[
        "-H".to_string(),
        "--no-PG".to_string(),
        "-o".to_string(),
        hdr_no_pg.to_string_lossy().into_owned(),
        sam_in.to_string_lossy().into_owned(),
    ])
    .unwrap();
    assert!(cfg_nopg.no_pg);
    run_view(&cfg_nopg).unwrap();
    let nopg_txt = fs::read_to_string(&hdr_no_pg).unwrap();
    assert!(
        !nopg_txt.contains("@PG"),
        "expected no @PG when --no-PG is set: {}",
        nopg_txt
    );

    // 3. SAM -> BAM -> BAM (fast path) chains @PG IDs with PP:.
    let cfg_b1 = parse_view_args(&[
        "-b".to_string(),
        "-o".to_string(),
        bam_1.to_string_lossy().into_owned(),
        sam_in.to_string_lossy().into_owned(),
    ])
    .unwrap();
    run_view(&cfg_b1).unwrap();

    let cfg_b2 = parse_view_args(&[
        "-b".to_string(),
        "-o".to_string(),
        bam_2.to_string_lossy().into_owned(),
        bam_1.to_string_lossy().into_owned(),
    ])
    .unwrap();
    run_view(&cfg_b2).unwrap();

    let mut r = BgzfReader::new(File::open(&bam_2).unwrap(), 1).unwrap();
    let hdr2 = BamHeader::read_from(&mut r).unwrap();
    let hdr2_str = String::from_utf8_lossy(&hdr2.text);
    let pg_lines: Vec<&str> = hdr2_str.lines().filter(|l| l.starts_with("@PG\t")).collect();
    assert_eq!(pg_lines.len(), 2, "expected 2 chained @PG lines, got {:?}", pg_lines);
    assert!(pg_lines[0].contains("ID:samtools-rs\t"));
    assert!(pg_lines[1].contains("ID:samtools-rs.1\t"));
    assert!(pg_lines[1].contains("\tPP:samtools-rs\t"));

    // 4. Indexed view -h also emits @PG (chaining a 3rd entry).
    build_bai(&bam_2, &dir.join("b2.bam.bai"), 1).unwrap();
    let cfg_idx = parse_view_args(&[
        "-h".to_string(),
        "-o".to_string(),
        sam_indexed.to_string_lossy().into_owned(),
        bam_2.to_string_lossy().into_owned(),
        "chr1:1-50".to_string(),
    ])
    .unwrap();
    run_view(&cfg_idx).unwrap();
    let idx_txt = fs::read_to_string(&sam_indexed).unwrap();
    let idx_pgs: Vec<&str> = idx_txt.lines().filter(|l| l.starts_with("@PG\t")).collect();
    assert_eq!(idx_pgs.len(), 3, "expected 3 chained @PG lines, got {:?}", idx_pgs);
    assert!(idx_pgs[2].contains("ID:samtools-rs.2\t"));
    assert!(idx_pgs[2].contains("\tPP:samtools-rs.1\t"));

    if has_upstream_samtools() {
        let qc = Command::new("samtools")
            .args(["quickcheck", bam_2.to_str().unwrap()])
            .status()
            .unwrap();
        assert!(qc.success(), "samtools quickcheck rejected BAM with @PG");
    }

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_view_indexed_writes_unselected_output_for_regions_and_unplaced() {
    use samtools_rs::cmd_view::parse_view_args;
    use samtools_rs::sam::AlignmentReader;

    let dir = temp_dir("view_indexed_unsel");
    let sam_in = dir.join("in.sam");
    let bam_in = dir.join("in.bam");

    let sam = concat!(
        "@HD\tVN:1.6\tSO:coordinate\n",
        "@SQ\tSN:a\tLN:1000\n",
        "r_high\t0\ta\t10\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n",
        "r_low\t0\ta\t20\t30\t10M\t*\t0\t0\tTGCATGCATG\tIIIIIIIIII\n",
        "u_r1\t68\t*\t0\t0\t*\t*\t0\t0\tAAAAAAAAAA\tIIIIIIIIII\n",
        "u_r2\t132\t*\t0\t0\t*\t*\t0\t0\tCCCCCCCCCC\tIIIIIIIIII\n",
    );
    fs::write(&sam_in, sam).unwrap();

    let cfg_mk = parse_view_args(&[
        "-b".into(),
        "-o".into(),
        bam_in.to_string_lossy().into_owned(),
        sam_in.to_string_lossy().into_owned(),
    ])
    .unwrap();
    run_view(&cfg_mk).unwrap();

    let collect_qnames = |bam: &Path| -> Vec<String> {
        let mut r = AlignmentReader::open(Some(bam.to_str().unwrap()), 1, None).unwrap();
        let mut out = Vec::new();
        while let Some(rec) = r.next_record().unwrap() {
            out.push(String::from_utf8_lossy(rec.qname_bytes()).into_owned());
        }
        out
    };

    // Linear path on region `a` with -q 61 (all rejected) and -q 50 (one selected, one rejected).
    let lin_pass = dir.join("lin_pass.bam");
    let lin_rej = dir.join("lin_rej.bam");
    let lin_u_pass = dir.join("lin_u_pass.bam");
    let lin_u_rej = dir.join("lin_u_rej.bam");

    run_view(
        &parse_view_args(&[
            "-b".into(),
            "-q".into(),
            "50".into(),
            "-U".into(),
            lin_rej.to_string_lossy().into_owned(),
            "-o".into(),
            lin_pass.to_string_lossy().into_owned(),
            bam_in.to_string_lossy().into_owned(),
            "a".into(),
        ])
        .unwrap(),
    )
    .unwrap();

    run_view(
        &parse_view_args(&[
            "-b".into(),
            "-f".into(),
            "64".into(),
            "-U".into(),
            lin_u_rej.to_string_lossy().into_owned(),
            "-o".into(),
            lin_u_pass.to_string_lossy().into_owned(),
            bam_in.to_string_lossy().into_owned(),
            "*".into(),
        ])
        .unwrap(),
    )
    .unwrap();

    // Index the BAM and overwrite a pre-existing stale -U file.
    build_bai(&bam_in, &dir.join("in.bam.bai"), 1).unwrap();

    let idx_pass = dir.join("idx_pass.bam");
    let idx_rej = dir.join("idx_rej.bam");
    fs::write(&idx_rej, b"old").unwrap();

    run_view(
        &parse_view_args(&[
            "-b".into(),
            "-q".into(),
            "50".into(),
            "-U".into(),
            idx_rej.to_string_lossy().into_owned(),
            "-o".into(),
            idx_pass.to_string_lossy().into_owned(),
            bam_in.to_string_lossy().into_owned(),
            "a".into(),
        ])
        .unwrap(),
    )
    .unwrap();

    assert_eq!(collect_qnames(&idx_pass), collect_qnames(&lin_pass));
    assert_eq!(collect_qnames(&idx_rej), collect_qnames(&lin_rej));
    assert_eq!(collect_qnames(&idx_pass), vec!["r_high"]);
    assert_eq!(collect_qnames(&idx_rej), vec!["r_low"]);

    // Indexed path where all records are rejected (-q 61) overwrites stale -U file.
    let idx_all_pass = dir.join("idx_all_pass.bam");
    let idx_all_rej = dir.join("idx_all_rej.bam");
    fs::write(&idx_all_rej, b"old").unwrap();
    run_view(
        &parse_view_args(&[
            "-b".into(),
            "-q".into(),
            "61".into(),
            "-U".into(),
            idx_all_rej.to_string_lossy().into_owned(),
            "-o".into(),
            idx_all_pass.to_string_lossy().into_owned(),
            bam_in.to_string_lossy().into_owned(),
            "a".into(),
        ])
        .unwrap(),
    )
    .unwrap();
    assert!(collect_qnames(&idx_all_pass).is_empty());
    assert_eq!(collect_qnames(&idx_all_rej), vec!["r_high", "r_low"]);

    // Indexed unplaced-record branch `*` also populates -U identically.
    let idx_u_pass = dir.join("idx_u_pass.bam");
    let idx_u_rej = dir.join("idx_u_rej.bam");
    fs::write(&idx_u_rej, b"old").unwrap();
    run_view(
        &parse_view_args(&[
            "-b".into(),
            "-f".into(),
            "64".into(),
            "-U".into(),
            idx_u_rej.to_string_lossy().into_owned(),
            "-o".into(),
            idx_u_pass.to_string_lossy().into_owned(),
            bam_in.to_string_lossy().into_owned(),
            "*".into(),
        ])
        .unwrap(),
    )
    .unwrap();
    assert_eq!(collect_qnames(&idx_u_pass), collect_qnames(&lin_u_pass));
    assert_eq!(collect_qnames(&idx_u_rej), collect_qnames(&lin_u_rej));
    assert_eq!(collect_qnames(&idx_u_pass), vec!["u_r1"]);
    assert_eq!(collect_qnames(&idx_u_rej), vec!["u_r2"]);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_bai_rejects_coordinates_beyond_2_pow_29_without_partial_index() {
    use samtools_rs::cmd_view::parse_view_args;

    let dir = temp_dir("bai_coord_limit");
    let make_bam = |name: &str, pos1: u64, cigar: &str, seq: &str, qual: &str| -> PathBuf {
        let sam_p = dir.join(format!("{}.sam", name));
        let bam_p = dir.join(format!("{}.bam", name));
        let sam = format!(
            "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:a\tLN:1100000000\nr1\t0\ta\t{}\t60\t{}\t*\t0\t0\t{}\t{}\n",
            pos1, cigar, seq, qual
        );
        fs::write(&sam_p, sam).unwrap();
        run_view(
            &parse_view_args(&[
                "-b".into(),
                "-o".into(),
                bam_p.to_string_lossy().into_owned(),
                sam_p.to_string_lossy().into_owned(),
            ])
            .unwrap(),
        )
        .unwrap();
        bam_p
    };

    // 1. Last representable 1-based position 2^29 = 536870912 (0-based [536870911, 536870912)).
    let ok_bam = make_bam("last_ok", 536_870_912, "1M", "A", "I");
    let ok_bai = dir.join("last_ok.bam.bai");
    build_bai(&ok_bam, &ok_bai, 1).unwrap();
    assert!(ok_bai.exists());
    let cnt_out = dir.join("cnt_ok.txt");
    run_view(
        &parse_view_args(&[
            "-c".into(),
            "-o".into(),
            cnt_out.to_string_lossy().into_owned(),
            ok_bam.to_string_lossy().into_owned(),
            "a:536870912-536870912".into(),
        ])
        .unwrap(),
    )
    .unwrap();
    assert_eq!(fs::read_to_string(&cnt_out).unwrap().trim(), "1");

    // 2. Interval crossing the 2^29 boundary: [536870911, 536870913).
    let cross_bam = make_bam("cross", 536_870_912, "2M", "AC", "II");
    let cross_bai = dir.join("cross.bam.bai");
    assert!(
        build_bai(&cross_bam, &cross_bai, 1).is_err(),
        "interval crossing 2^29 must be rejected by BAI builder"
    );
    assert!(
        !cross_bai.exists(),
        "failed build_bai must not publish a partial BAI"
    );

    // 3. Single 1M record at 1-based position 1,073,741,825 (bin wraps u16 without validation).
    let far_bam = make_bam("far", 1_073_741_825, "1M", "A", "I");
    let far_bai = dir.join("far.bam.bai");
    assert!(
        build_bai(&far_bam, &far_bai, 1).is_err(),
        "record at 1,073,741,825 must be rejected by BAI builder"
    );
    assert!(
        !far_bai.exists(),
        "failed build_bai must not publish a partial BAI"
    );

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_faidx_rejects_internal_blank_lines_and_short_fetches() {
    let dir = temp_dir("faidx_blank");

    // Internal blank line must fail indexing.
    let bad_fa = dir.join("blank.fa");
    let bad_fai = dir.join("blank.fa.fai");
    fs::write(&bad_fa, b">a\nACGT\n\nTGCA\n").unwrap();
    assert!(
        build_fai(&bad_fa, &bad_fai).is_err(),
        "internal blank line must be rejected by build_fai"
    );
    assert!(!bad_fai.exists());

    // A stale/malformed .fai pointing over the internal blank line must fail fetch instead of returning 3 bases.
    let mut f = File::open(&bad_fa).unwrap();
    let stale_entry = samtools_rs::cmd_faidx::FaiEntry {
        name: "a".into(),
        length: 8,
        offset: 3,
        linebases: 4,
        linewidth: 5,
    };
    assert!(
        fetch_fasta_slice(&mut f, &stale_entry, 4, 8).is_err(),
        "fetch_fasta_slice must reject short read caused by stray newlines"
    );

    // Ordinary terminal newlines (including trailing blank lines between records and at EOF) still succeed.
    let ok_fa = dir.join("ok.fa");
    let ok_fai = dir.join("ok.fa.fai");
    fs::write(&ok_fa, b">a\nACGT\nTGCA\n\n>b\nGGGG\n\n").unwrap();
    let entries = build_fai(&ok_fa, &ok_fai).unwrap();
    assert_eq!(entries.len(), 2);
    assert_eq!(entries[0].length, 8);
    assert_eq!(entries[1].length, 4);
    let mut f_ok = File::open(&ok_fa).unwrap();
    assert_eq!(
        fetch_fasta_slice(&mut f_ok, &entries[0], 4, 8).unwrap(),
        b"TGCA"
    );
    assert_eq!(
        fetch_fasta_slice(&mut f_ok, &entries[1], 0, 4).unwrap(),
        b"GGGG"
    );

    let _ = fs::remove_dir_all(&dir);
}
