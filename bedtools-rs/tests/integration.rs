//! Comprehensive unit and integration tests for `bedtools-rs`.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::atomic::{AtomicUsize, Ordering};

use bedtools_rs::bam::build_synthetic_bam;
use bedtools_rs::io_util::open_output;

static TEST_COUNTER: AtomicUsize = AtomicUsize::new(0);

fn temp_dir(name: &str) -> PathBuf {
    let n = TEST_COUNTER.fetch_add(1, Ordering::SeqCst);
    let dir = std::env::temp_dir().join(format!(
        "bedtools_rs_test_{}_{}_{}",
        std::process::id(),
        name,
        n
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    dir
}

fn bin_path() -> &'static str {
    env!("CARGO_BIN_EXE_bedtools-rs")
}

fn run_cli(args: &[&str]) -> String {
    let out = Command::new(bin_path())
        .args(args)
        .output()
        .expect("failed to execute bedtools-rs");
    assert!(
        out.status.success(),
        "bedtools-rs {:?} failed: stderr={}",
        args,
        String::from_utf8_lossy(&out.stderr)
    );
    String::from_utf8(out.stdout).unwrap()
}

fn write_text(dir: &Path, name: &str, content: &str) -> String {
    let p = dir.join(name);
    fs::write(&p, content).unwrap();
    p.to_string_lossy().into_owned()
}

#[test]
fn test_sort_bed_gff_and_genome_order() {
    let d = temp_dir("sort");
    let bed = write_text(
        &d,
        "in.bed",
        "chrB\t20\t30\tb2\t0\t+\nchrA\t10\t20\ta1\t0\t+\nchrB\t5\t15\tb1\t0\t-\nchrB\t5\t12\tb0\t0\t+\n",
    );
    let genome = write_text(&d, "g.fai", "chrB\t100\nchrA\t100\n");

    let out_default = run_cli(&["sort", "-i", &bed]);
    assert_eq!(
        out_default,
        "chrA\t10\t20\ta1\t0\t+\nchrB\t5\t12\tb0\t0\t+\nchrB\t5\t15\tb1\t0\t-\nchrB\t20\t30\tb2\t0\t+\n"
    );

    let out_g = run_cli(&["sort", "-i", &bed, "-g", &genome]);
    assert_eq!(
        out_g,
        "chrB\t5\t12\tb0\t0\t+\nchrB\t5\t15\tb1\t0\t-\nchrB\t20\t30\tb2\t0\t+\nchrA\t10\t20\ta1\t0\t+\n"
    );
    let _ = fs::remove_dir_all(&d);
}

#[test]
fn test_merge_dist_strand_and_aggregations() {
    let d = temp_dir("merge");
    let bed = write_text(
        &d,
        "in.bed",
        "chr1\t10\t20\ta1\t5\t+\nchr1\t15\t25\ta2\t10\t+\nchr1\t12\t22\ta3\t7\t-\nchr1\t30\t40\ta4\t2\t+\n",
    );

    let out_basic = run_cli(&["merge", "-i", &bed]);
    assert_eq!(out_basic, "chr1\t10\t25\nchr1\t30\t40\n");

    let out_d5 = run_cli(&["merge", "-i", &bed, "-d", "5", "-c", "5,4,6", "-o", "sum,count,distinct"]);
    assert_eq!(out_d5, "chr1\t10\t40\t24\t4\t+,-\n");

    let out_strand = run_cli(&[
        "merge", "-i", &bed, "-s", "-c", "5,4,6", "-o", "sum,collapse,distinct",
    ]);
    assert_eq!(
        out_strand,
        "chr1\t10\t25\t15\ta1,a2\t+\nchr1\t12\t22\t7\ta3\t-\nchr1\t30\t40\t2\ta4\t+\n"
    );

    let out_stats = run_cli(&[
        "merge", "-i", &bed, "-c", "5,5,5", "-o", "mean,min,max",
    ]);
    assert_eq!(out_stats, "chr1\t10\t25\t7.333333333\t5\t10\nchr1\t30\t40\t2\t2\t2\n");
    let _ = fs::remove_dir_all(&d);
}

#[test]
fn test_intersect_all_modes() {
    let d = temp_dir("intersect");
    // Unsorted B to verify unsorted transparent indexing.
    let a = write_text(
        &d,
        "a.bed",
        "chr1\t10\t30\ta1\t1\t+\nchr1\t40\t50\ta2\t1\t-\nchr1\t70\t90\ta3\t1\t+\n",
    );
    let b = write_text(
        &d,
        "b.bed",
        "chr1\t20\t45\tb2\t2\t-\nchr1\t0\t15\tb1\t2\t+\n",
    );

    // Default clipped intersection
    assert_eq!(
        run_cli(&["intersect", "-a", &a, "-b", &b]),
        "chr1\t10\t15\ta1\t1\t+\nchr1\t20\t30\ta1\t1\t+\nchr1\t40\t45\ta2\t1\t-\n"
    );
    // -wa -wb
    assert_eq!(
        run_cli(&["intersect", "-a", &a, "-b", &b, "-wa", "-wb"]),
        "chr1\t10\t30\ta1\t1\t+\tchr1\t0\t15\tb1\t2\t+\n\
         chr1\t10\t30\ta1\t1\t+\tchr1\t20\t45\tb2\t2\t-\n\
         chr1\t40\t50\ta2\t1\t-\tchr1\t20\t45\tb2\t2\t-\n"
    );
    // -wo
    assert_eq!(
        run_cli(&["intersect", "-a", &a, "-b", &b, "-wo"]),
        "chr1\t10\t30\ta1\t1\t+\tchr1\t0\t15\tb1\t2\t+\t5\n\
         chr1\t10\t30\ta1\t1\t+\tchr1\t20\t45\tb2\t2\t-\t10\n\
         chr1\t40\t50\ta2\t1\t-\tchr1\t20\t45\tb2\t2\t-\t5\n"
    );
    // -v (no overlap)
    assert_eq!(
        run_cli(&["intersect", "-a", &a, "-b", &b, "-v"]),
        "chr1\t70\t90\ta3\t1\t+\n"
    );
    // -u (unique A)
    assert_eq!(
        run_cli(&["intersect", "-a", &a, "-b", &b, "-u"]),
        "chr1\t10\t30\ta1\t1\t+\nchr1\t40\t50\ta2\t1\t-\n"
    );
    // -c (count)
    assert_eq!(
        run_cli(&["intersect", "-a", &a, "-b", &b, "-c"]),
        "chr1\t10\t30\ta1\t1\t+\t2\nchr1\t40\t50\ta2\t1\t-\t1\nchr1\t70\t90\ta3\t1\t+\t0\n"
    );
    // -f 0.5 -r (reciprocal: a1[10,30) len 20 vs b2[20,45) len 25 -> ov 10 -> 0.5 of A, 0.4 of B -> fails -r!)
    assert_eq!(
        run_cli(&["intersect", "-a", &a, "-b", &b, "-f", "0.5", "-r", "-u"]),
        ""
    );
    // -f 0.4 -r (ov 10/20=0.5 >= 0.4 and 10/25=0.4 >= 0.4 -> passes!)
    assert_eq!(
        run_cli(&["intersect", "-a", &a, "-b", &b, "-f", "0.4", "-r", "-u"]),
        "chr1\t10\t30\ta1\t1\t+\n"
    );
    // -s (same strand) and -S (opposite strand)
    assert_eq!(
        run_cli(&["intersect", "-a", &a, "-b", &b, "-s", "-wo"]),
        "chr1\t10\t30\ta1\t1\t+\tchr1\t0\t15\tb1\t2\t+\t5\n\
         chr1\t40\t50\ta2\t1\t-\tchr1\t20\t45\tb2\t2\t-\t5\n"
    );
    assert_eq!(
        run_cli(&["intersect", "-a", &a, "-b", &b, "-S", "-wo"]),
        "chr1\t10\t30\ta1\t1\t+\tchr1\t20\t45\tb2\t2\t-\t10\n"
    );
    let _ = fs::remove_dir_all(&d);
}

#[test]
fn test_subtract_partial_splits_and_entire_removal() {
    let d = temp_dir("subtract");
    let a = write_text(
        &d,
        "a.bed",
        "chr1\t10\t50\ta1\t0\t+\nchr1\t60\t80\ta2\t0\t-\n",
    );
    let b = write_text(
        &d,
        "b.bed",
        "chr1\t15\t25\tb1\t0\t+\nchr1\t35\t45\tb2\t0\t-\nchr1\t60\t80\tb3\t0\t+\n",
    );

    // Partial split produces 3 pieces from a1, completely removes a2
    assert_eq!(
        run_cli(&["subtract", "-a", &a, "-b", &b]),
        "chr1\t10\t15\ta1\t0\t+\nchr1\t25\t35\ta1\t0\t+\nchr1\t45\t50\ta1\t0\t+\n"
    );
    // -s only subtracts same-strand b1 from a1, leaves a2 intact
    assert_eq!(
        run_cli(&["subtract", "-a", &a, "-b", &b, "-s"]),
        "chr1\t10\t15\ta1\t0\t+\nchr1\t25\t50\ta1\t0\t+\nchr1\t60\t80\ta2\t0\t-\n"
    );
    // -A removes entire a1 on any overlap
    assert_eq!(run_cli(&["subtract", "-a", &a, "-b", &b, "-A"]), "");
    // -A -f 0.5 removes a2 (100% overlap) but keeps a1 (each B only 25% of a1)
    assert_eq!(
        run_cli(&["subtract", "-a", &a, "-b", &b, "-A", "-f", "0.5"]),
        "chr1\t10\t50\ta1\t0\t+\n"
    );
    let _ = fs::remove_dir_all(&d);
}

#[test]
fn test_closest_distance_io_iu_id_strand_and_ties() {
    let d = temp_dir("closest");
    let a = write_text(
        &d,
        "a.bed",
        "chr1\t20\t30\ta1\t0\t+\nchr2\t5\t10\ta2\t0\t+\n",
    );
    // Two equidistant B features around [20, 30): [10, 15) (dist=6) and [35, 40) (dist=6), plus overlap [22, 28)
    let b = write_text(
        &d,
        "b.bed",
        "chr1\t10\t15\tb_left\t0\t+\nchr1\t22\t28\tb_ov\t0\t-\nchr1\t35\t40\tb_right\t0\t+\n",
    );

    // Default includes overlap (dist 0) and null hit on chr2 (dist -1)
    assert_eq!(
        run_cli(&["closest", "-a", &a, "-b", &b, "-d"]),
        "chr1\t20\t30\ta1\t0\t+\tchr1\t22\t28\tb_ov\t0\t-\t0\n\
         chr2\t5\t10\ta2\t0\t+\t.\t-1\t-1\t.\t-1\t.\t-1\n"
    );
    // -io -d -t all returns both tied features at distance 6
    assert_eq!(
        run_cli(&["closest", "-a", &a, "-b", &b, "-io", "-d", "-t", "all"]),
        "chr1\t20\t30\ta1\t0\t+\tchr1\t10\t15\tb_left\t0\t+\t6\n\
         chr1\t20\t30\ta1\t0\t+\tchr1\t35\t40\tb_right\t0\t+\t6\n\
         chr2\t5\t10\ta2\t0\t+\t.\t-1\t-1\t.\t-1\t.\t-1\n"
    );
    // -io -t first / -t last
    assert_eq!(
        run_cli(&["closest", "-a", &a, "-b", &b, "-io", "-d", "-t", "first"]),
        "chr1\t20\t30\ta1\t0\t+\tchr1\t10\t15\tb_left\t0\t+\t6\n\
         chr2\t5\t10\ta2\t0\t+\t.\t-1\t-1\t.\t-1\t.\t-1\n"
    );
    assert_eq!(
        run_cli(&["closest", "-a", &a, "-b", &b, "-io", "-d", "-t", "last"]),
        "chr1\t20\t30\ta1\t0\t+\tchr1\t35\t40\tb_right\t0\t+\t6\n\
         chr2\t5\t10\ta2\t0\t+\t.\t-1\t-1\t.\t-1\t.\t-1\n"
    );
    // -io -iu ignores upstream (b_left), picks b_right with signed -D ref = +6
    assert_eq!(
        run_cli(&["closest", "-a", &a, "-b", &b, "-io", "-iu", "-D", "ref"]),
        "chr1\t20\t30\ta1\t0\t+\tchr1\t35\t40\tb_right\t0\t+\t6\n\
         chr2\t5\t10\ta2\t0\t+\t.\t-1\t-1\t.\t-1\t.\t-1\n"
    );
    // -s skips opposite-strand b_ov automatically
    assert_eq!(
        run_cli(&["closest", "-a", &a, "-b", &b, "-s", "-d", "-t", "first"]),
        "chr1\t20\t30\ta1\t0\t+\tchr1\t10\t15\tb_left\t0\t+\t6\n\
         chr2\t5\t10\ta2\t0\t+\t.\t-1\t-1\t.\t-1\t.\t-1\n"
    );
    let _ = fs::remove_dir_all(&d);
}

#[test]
fn test_complement_exact_gaps_and_uncovered_chrom() {
    let d = temp_dir("complement");
    let genome = write_text(&d, "g.fai", "c1\t30\nc2\t15\n");
    let bed = write_text(&d, "in.bed", "c1\t5\t10\nc1\t8\t15\nc1\t20\t30\n");

    assert_eq!(
        run_cli(&["complement", "-i", &bed, "-g", &genome]),
        "c1\t0\t5\nc1\t15\t20\nc2\t0\t15\n"
    );
    let _ = fs::remove_dir_all(&d);
}

#[test]
fn test_slop_and_flank_clamping_and_strand() {
    let d = temp_dir("slop_flank");
    let genome = write_text(&d, "g.fai", "c1\t20\n");
    let gff = write_text(
        &d,
        "in.gff3",
        "##gff-version 3\nc1\tSrc\tCDS\t5\t10\t.\t+\t0\tID=g1\nc1\tSrc\tCDS\t12\t18\t.\t-\t0\tID=g2\nc1\tSrc\tCDS\t1\t4\t.\t+\t0\tID=g0\n",
    );

    assert_eq!(
        run_cli(&["slop", "-i", &gff, "-g", &genome, "-l", "5", "-r", "2", "-s"]),
        "c1\tSrc\tCDS\t1\t12\t.\t+\t0\tID=g1\n\
         c1\tSrc\tCDS\t10\t20\t.\t-\t0\tID=g2\n\
         c1\tSrc\tCDS\t1\t6\t.\t+\t0\tID=g0\n"
    );
    // Flank skips g0 because its upstream flank at start=0 has length 0.
    assert_eq!(
        run_cli(&["flank", "-i", &gff, "-g", &genome, "-l", "5", "-r", "0", "-s"]),
        "c1\tSrc\tCDS\t1\t4\t.\t+\t0\tID=g1\n\
         c1\tSrc\tCDS\t19\t20\t.\t-\t0\tID=g2\n"
    );
    let _ = fs::remove_dir_all(&d);
}

#[test]
fn test_getfasta_strand_rc_fai_and_header_modes() {
    let d = temp_dir("getfasta");
    let fa = write_text(&d, "ref.fa", ">c1 desc\nACGTACGTAC\nGTACGTACGT\n");
    let bed = write_text(
        &d,
        "q.bed",
        "c1\t4\t10\tg1\t0\t+\nc1\t11\t18\tg2\t0\t-\n",
    );

    // Auto-creates ref.fa.fai on first run
    let out = run_cli(&["getfasta", "-fi", &fa, "-bed", &bed, "-s"]);
    assert_eq!(out, ">c1:4-10(+)\nACGTAC\n>c1:11-18(-)\nGTACGTA\n");
    assert!(Path::new(&format!("{fa}.fai")).exists());

    // Reuses ref.fa.fai with -name and -tab
    let out_name = run_cli(&["getfasta", "-fi", &fa, "-bed", &bed, "-s", "-name", "-tab"]);
    assert_eq!(out_name, "g1::c1:4-10(+)\tACGTAC\ng2::c1:11-18(-)\tGTACGTA\n");

    let out_name_only = run_cli(&["getfasta", "-fi", &fa, "-bed", &bed, "-s", "-nameOnly"]);
    assert_eq!(out_name_only, ">g1(+)\nACGTAC\n>g2(-)\nGTACGTA\n");
    let _ = fs::remove_dir_all(&d);
}

#[test]
fn test_maskfasta_hard_custom_char_and_soft() {
    let d = temp_dir("maskfasta");
    let fa = write_text(&d, "ref.fa", ">c1\nACGTACGT\nACGTACGT\n");
    let bed = write_text(&d, "m.bed", "c1\t2\t10\n");
    let fo_soft = d.join("soft.fa").to_string_lossy().into_owned();
    let fo_hard = d.join("hard.fa").to_string_lossy().into_owned();

    run_cli(&["maskfasta", "-fi", &fa, "-bed", &bed, "-fo", &fo_soft, "-soft"]);
    assert_eq!(fs::read_to_string(&fo_soft).unwrap(), ">c1\nACgtacgt\nacGTACGT\n");

    run_cli(&["maskfasta", "-fi", &fa, "-bed", &bed, "-fo", &fo_hard, "-mc", "X"]);
    assert_eq!(fs::read_to_string(&fo_hard).unwrap(), ">c1\nACXXXXXX\nXXGTACGT\n");
    let _ = fs::remove_dir_all(&d);
}

#[test]
fn test_genomecov_bam_and_bed_bg_bga_d_split() {
    let d = temp_dir("genomecov");
    // Synthetic BAM with 2 contigs: c1 (len 20), c2 (len 10).
    // Read 1 on c1: pos=2, 2M2D2M -> [2, 4) and [6, 8) by default; [2, 8) with -ignoreD
    // Read 2 on c1: pos=4, 4M4N4M -> [4, 16) unsplit; [4, 8) and [12, 16) with -split
    // Read 3: unmapped (flag 4) -> ignored
    let bam_bytes = build_synthetic_bam(
        &[("c1", 20), ("c2", 10)],
        &[
            (0, 2, 0, &[(2, 0), (2, 2), (2, 0)]),
            (0, 4, 16, &[(4, 0), (4, 3), (4, 0)]),
            (-1, -1, 4, &[]),
        ],
    )
    .unwrap();
    let bam_path = d.join("test.bam").to_string_lossy().into_owned();
    fs::write(&bam_path, bam_bytes).unwrap();

    // Default -bg splits D [4, 6) but bridges N [8, 12)
    assert_eq!(
        run_cli(&["genomecov", "-ibam", &bam_path, "-bg"]),
        "c1\t2\t6\t1\nc1\t6\t8\t2\nc1\t8\t16\t1\n"
    );
    // -ignoreD -bg bridges both D and N
    assert_eq!(
        run_cli(&["genomecov", "-ibam", &bam_path, "-bg", "-ignoreD"]),
        "c1\t2\t4\t1\nc1\t4\t8\t2\nc1\t8\t16\t1\n"
    );
    // -split -bg splits both D and N
    assert_eq!(
        run_cli(&["genomecov", "-ibam", &bam_path, "-bg", "-split"]),
        "c1\t2\t6\t1\nc1\t6\t8\t2\nc1\t12\t16\t1\n"
    );
    // -split -bga includes zero regions and uncovered c2
    assert_eq!(
        run_cli(&["genomecov", "-ibam", &bam_path, "-bga", "-split"]),
        "c1\t0\t2\t0\nc1\t2\t6\t1\nc1\t6\t8\t2\nc1\t8\t12\t0\nc1\t12\t16\t1\nc1\t16\t20\t0\nc2\t0\t10\t0\n"
    );
    // BED -i -g -d
    let genome = write_text(&d, "g.fai", "c2\t4\n");
    let bed = write_text(&d, "in.bed", "c2\t1\t3\n");
    assert_eq!(
        run_cli(&["genomecov", "-i", &bed, "-g", &genome, "-d"]),
        "c2\t1\t0\nc2\t2\t1\nc2\t3\t1\nc2\t4\t0\n"
    );
    let _ = fs::remove_dir_all(&d);
}

#[test]
fn test_coverage_bam_and_bed_exact_depth_breadth() {
    let d = temp_dir("coverage");
    let bam_bytes = build_synthetic_bam(
        &[("c1", 30)],
        &[
            (0, 2, 0, &[(8, 0)]),   // [2, 10) +
            (0, 6, 16, &[(6, 0)]),  // [6, 12) -
            (0, 20, 0, &[(5, 0)]),  // [20, 25) +
        ],
    )
    .unwrap();
    let bam_path = d.join("reads.bam").to_string_lossy().into_owned();
    fs::write(&bam_path, bam_bytes).unwrap();

    let a = write_text(
        &d,
        "genes.bed",
        "c1\t0\t10\tg1\t0\t+\nc1\t10\t20\tg2\t0\t+\nc1\t25\t30\tg3\t0\t-\n",
    );

    // g1 [0,10): 2 overlaps ([2,10) and [6,12)), covered [2,10) = 8/10 = 0.8000000
    // g2 [10,20): 1 overlap ([6,12)), covered [10,12) = 2/10 = 0.2000000
    // g3 [25,30): 0 overlaps, 0/5 = 0.0000000
    assert_eq!(
        run_cli(&["coverage", "-a", &a, "-b", &bam_path]),
        "c1\t0\t10\tg1\t0\t+\t2\t8\t10\t0.8000000\n\
         c1\t10\t20\tg2\t0\t+\t1\t2\t10\t0.2000000\n\
         c1\t25\t30\tg3\t0\t-\t0\t0\t5\t0.0000000\n"
    );
    // Same-strand (-s) excludes the reverse-strand read [6,12) from g1 and g2
    assert_eq!(
        run_cli(&["coverage", "-a", &a, "-b", &bam_path, "-s"]),
        "c1\t0\t10\tg1\t0\t+\t1\t8\t10\t0.8000000\n\
         c1\t10\t20\tg2\t0\t+\t0\t0\t10\t0.0000000\n\
         c1\t25\t30\tg3\t0\t-\t0\t0\t5\t0.0000000\n"
    );
    // BED-vs-BED -mean: g1 has depth 1 on [2,6) (4bp) + depth 2 on [6,10) (4bp) => sum 12 / 10 = 1.2
    let b_bed = write_text(&d, "b.bed", "c1\t2\t10\tr1\t0\t+\nc1\t6\t12\tr2\t0\t-\n");
    assert_eq!(
        run_cli(&["coverage", "-a", &a, "-b", &b_bed, "-mean"]),
        "c1\t0\t10\tg1\t0\t+\t1.2000000\n\
         c1\t10\t20\tg2\t0\t+\t0.2000000\n\
         c1\t25\t30\tg3\t0\t-\t0.0000000\n"
    );
    let _ = fs::remove_dir_all(&d);
}

#[test]
fn test_gzip_io_and_determinism() {
    let d = temp_dir("gz_det");
    let gz_bed = d.join("in.bed.gz").to_string_lossy().into_owned();
    {
        let mut w = open_output(Some(&gz_bed)).unwrap();
        use std::io::Write;
        writeln!(w, "chr1\t5\t15\tx1\t10\t+").unwrap();
        writeln!(w, "chr1\t10\t25\tx2\t20\t+").unwrap();
        w.flush().unwrap();
    }
    let out1 = run_cli(&["merge", "-i", &gz_bed, "-c", "5", "-o", "sum"]);
    let out2 = run_cli(&["--threads", "2", "merge", "-i", &gz_bed, "-c", "5", "-o", "sum"]);
    assert_eq!(out1, "chr1\t5\t25\t30\n");
    assert_eq!(out1, out2);

    // Also test .gz output in getfasta -fo
    let fa = write_text(&d, "ref.fa", ">chr1\nACGTACGTACGTACGTACGTACGTACGT\n");
    let gz_fa = d.join("out.fa.gz").to_string_lossy().into_owned();
    run_cli(&["getfasta", "-fi", &fa, "-bed", &gz_bed, "-fo", &gz_fa]);
    let mut r = bedtools_rs::io_util::open_input(&gz_fa).unwrap();
    let mut content = String::new();
    r.read_to_string(&mut content).unwrap();
    assert_eq!(content, ">chr1:5-15\nCGTACGTACG\n>chr1:10-25\nGTACGTACGTACGTA\n");
    let _ = fs::remove_dir_all(&d);
}

#[test]
fn test_closest_iu_id_honors_d_ref_a_and_b() {
    let d = temp_dir("closest_d_modes");
    let a = write_text(
        &d,
        "a.bed",
        "chr1\t100\t110\ta_minus\t0\t-\nchr1\t100\t110\ta_plus\t0\t+\n",
    );
    let b = write_text(
        &d,
        "b.bed",
        "chr1\t50\t60\tb_left_plus\t0\t+\n\
         chr1\t50\t60\tb_left_minus\t0\t-\n\
         chr1\t150\t160\tb_right_plus\t0\t+\n\
         chr1\t150\t160\tb_right_minus\t0\t-\n",
    );

    // -D ref -iu ignores left (upstream relative to ref) even for '-' strand A.
    assert_eq!(
        run_cli(&["closest", "-a", &a, "-b", &b, "-D", "ref", "-iu"]),
        "chr1\t100\t110\ta_minus\t0\t-\tchr1\t150\t160\tb_right_plus\t0\t+\t41\n\
         chr1\t100\t110\ta_minus\t0\t-\tchr1\t150\t160\tb_right_minus\t0\t-\t41\n\
         chr1\t100\t110\ta_plus\t0\t+\tchr1\t150\t160\tb_right_plus\t0\t+\t41\n\
         chr1\t100\t110\ta_plus\t0\t+\tchr1\t150\t160\tb_right_minus\t0\t-\t41\n"
    );
    // -D ref -id ignores right (downstream relative to ref) even for '-' strand A.
    assert_eq!(
        run_cli(&["closest", "-a", &a, "-b", &b, "-D", "ref", "-id"]),
        "chr1\t100\t110\ta_minus\t0\t-\tchr1\t50\t60\tb_left_plus\t0\t+\t-41\n\
         chr1\t100\t110\ta_minus\t0\t-\tchr1\t50\t60\tb_left_minus\t0\t-\t-41\n\
         chr1\t100\t110\ta_plus\t0\t+\tchr1\t50\t60\tb_left_plus\t0\t+\t-41\n\
         chr1\t100\t110\ta_plus\t0\t+\tchr1\t50\t60\tb_left_minus\t0\t-\t-41\n"
    );
    // -D a -iu flips upstream for '-' strand A (ignores right, keeps left with +41).
    assert_eq!(
        run_cli(&["closest", "-a", &a, "-b", &b, "-D", "a", "-iu"]),
        "chr1\t100\t110\ta_minus\t0\t-\tchr1\t50\t60\tb_left_plus\t0\t+\t41\n\
         chr1\t100\t110\ta_minus\t0\t-\tchr1\t50\t60\tb_left_minus\t0\t-\t41\n\
         chr1\t100\t110\ta_plus\t0\t+\tchr1\t150\t160\tb_right_plus\t0\t+\t41\n\
         chr1\t100\t110\ta_plus\t0\t+\tchr1\t150\t160\tb_right_minus\t0\t-\t41\n"
    );
    // -D a -id flips downstream for '-' strand A (ignores left, keeps right with -41).
    assert_eq!(
        run_cli(&["closest", "-a", &a, "-b", &b, "-D", "a", "-id"]),
        "chr1\t100\t110\ta_minus\t0\t-\tchr1\t150\t160\tb_right_plus\t0\t+\t-41\n\
         chr1\t100\t110\ta_minus\t0\t-\tchr1\t150\t160\tb_right_minus\t0\t-\t-41\n\
         chr1\t100\t110\ta_plus\t0\t+\tchr1\t50\t60\tb_left_plus\t0\t+\t-41\n\
         chr1\t100\t110\ta_plus\t0\t+\tchr1\t50\t60\tb_left_minus\t0\t-\t-41\n"
    );
    // -D b -iu uses each candidate B's strand: keeps left '+' (+41) and right '-' (+41).
    assert_eq!(
        run_cli(&["closest", "-a", &a, "-b", &b, "-D", "b", "-iu"]),
        "chr1\t100\t110\ta_minus\t0\t-\tchr1\t50\t60\tb_left_plus\t0\t+\t41\n\
         chr1\t100\t110\ta_minus\t0\t-\tchr1\t150\t160\tb_right_minus\t0\t-\t41\n\
         chr1\t100\t110\ta_plus\t0\t+\tchr1\t50\t60\tb_left_plus\t0\t+\t41\n\
         chr1\t100\t110\ta_plus\t0\t+\tchr1\t150\t160\tb_right_minus\t0\t-\t41\n"
    );
    // -D b -id keeps left '-' (-41) and right '+' (-41).
    assert_eq!(
        run_cli(&["closest", "-a", &a, "-b", &b, "-D", "b", "-id"]),
        "chr1\t100\t110\ta_minus\t0\t-\tchr1\t50\t60\tb_left_minus\t0\t-\t-41\n\
         chr1\t100\t110\ta_minus\t0\t-\tchr1\t150\t160\tb_right_plus\t0\t+\t-41\n\
         chr1\t100\t110\ta_plus\t0\t+\tchr1\t50\t60\tb_left_minus\t0\t-\t-41\n\
         chr1\t100\t110\ta_plus\t0\t+\tchr1\t150\t160\tb_right_plus\t0\t+\t-41\n"
    );

    let _ = fs::remove_dir_all(&d);
}

#[test]
fn test_slop_and_flank_pct_truncates_not_rounds() {
    let d = temp_dir("slop_flank_pct");
    let genome = write_text(&d, "g.fai", "chr1\t1000\n");
    let bed = write_text(&d, "in.bed", "chr1\t100\t201\n");

    // 101 * 0.5 = 50.5 -> truncates to 50 (not 51) -> [50, 251)
    assert_eq!(
        run_cli(&["slop", "-i", &bed, "-g", &genome, "-b", "0.5", "-pct"]),
        "chr1\t50\t251\n"
    );
    // 101 * 0.0099 = 0.9999 -> truncates to 0 -> [100, 201)
    assert_eq!(
        run_cli(&["slop", "-i", &bed, "-g", &genome, "-b", "0.0099", "-pct"]),
        "chr1\t100\t201\n"
    );
    // Flank 101 * 0.5 = 50.5 -> truncates to 50 -> [50, 100) and [201, 251)
    assert_eq!(
        run_cli(&["flank", "-i", &bed, "-g", &genome, "-b", "0.5", "-pct"]),
        "chr1\t50\t100\nchr1\t201\t251\n"
    );

    let _ = fs::remove_dir_all(&d);
}

#[test]
fn test_zero_length_bed_features_2bp_window() {
    let d = temp_dir("zero_len");
    let genome = write_text(&d, "g.fai", "chr1\t1000\n");
    let z = write_text(&d, "z.bed", "chr1\t100\t100\tz1\n");
    let b = write_text(
        &d,
        "b.bed",
        "chr1\t98\t99\tb_98_99\n\
         chr1\t99\t100\tb_99_100\n\
         chr1\t100\t101\tb_100_101\n\
         chr1\t101\t102\tb_101_102\n",
    );

    // Intersect: zero-length [100, 100) overlaps [99, 100) and [100, 101) via [99, 101).
    assert_eq!(
        run_cli(&["intersect", "-a", &z, "-b", &b, "-wo"]),
        "chr1\t100\t100\tz1\tchr1\t99\t100\tb_99_100\t0\n\
         chr1\t100\t100\tz1\tchr1\t100\t101\tb_100_101\t0\n"
    );
    assert_eq!(
        run_cli(&["intersect", "-a", &b, "-b", &z]),
        "chr1\t99\t100\tb_99_100\nchr1\t100\t101\tb_100_101\n"
    );

    // Coverage: zero-length A has 2 bp span [99, 101) covered by 2 features; zero-length B covers [99, 101).
    assert_eq!(
        run_cli(&["coverage", "-a", &z, "-b", &b]),
        "chr1\t100\t100\tz1\t2\t2\t2\t1.0000000\n"
    );
    assert_eq!(
        run_cli(&["coverage", "-a", &b, "-b", &z]),
        "chr1\t98\t99\tb_98_99\t0\t0\t1\t0.0000000\n\
         chr1\t99\t100\tb_99_100\t1\t1\t1\t1.0000000\n\
         chr1\t100\t101\tb_100_101\t1\t1\t1\t1.0000000\n\
         chr1\t101\t102\tb_101_102\t0\t0\t1\t0.0000000\n"
    );

    // Genomecov: zero-length [100, 100) covers [99, 101).
    assert_eq!(
        run_cli(&["genomecov", "-i", &z, "-g", &genome, "-bg"]),
        "chr1\t99\t101\t1\n"
    );

    // Flank widens zero-length to [99, 101) before flanking; slop uses [100, 100).
    assert_eq!(
        run_cli(&["flank", "-i", &z, "-g", &genome, "-b", "10"]),
        "chr1\t89\t99\tz1\nchr1\t101\t111\tz1\n"
    );
    assert_eq!(
        run_cli(&["slop", "-i", &z, "-g", &genome, "-b", "10"]),
        "chr1\t90\t110\tz1\n"
    );

    let _ = fs::remove_dir_all(&d);
}

#[test]
fn test_getfasta_rna_split_and_maskfasta_full_header() {
    let d = temp_dir("getfasta_maskfasta_flags");
    let fa = write_text(&d, "r.fa", ">chr1 extra header info\nAAAACCCCGGGGTTTT\n");
    let bed12 = write_text(
        &d,
        "b12.bed",
        "chr1\t0\t12\tg1\t0\t-\t0\t12\t0\t2\t4,4,\t0,8,\n",
    );
    let bed_strand = write_text(
        &d,
        "bs.bed",
        "chr1\t0\t16\tp\t0\t+\nchr1\t0\t16\tm\t0\t-\n",
    );

    // BED12 -split extracts blocks [0,4)=AAAA and [8,12)=GGGG -> AAAAGGGG; -s -rna revcomps to CCCCUUUU.
    assert_eq!(
        run_cli(&["getfasta", "-fi", &fa, "-bed", &bed12, "-split", "-s", "-rna"]),
        ">chr1:0-12(-)\nCCCCUUUU\n"
    );
    // -split without -s returns forward spliced sequence.
    assert_eq!(
        run_cli(&["getfasta", "-fi", &fa, "-bed", &bed12, "-split"]),
        ">chr1:0-12\nAAAAGGGG\n"
    );
    // -s -rna keeps '+' as-is and complements A->U on '-' strand.
    assert_eq!(
        run_cli(&["getfasta", "-fi", &fa, "-bed", &bed_strand, "-s", "-rna"]),
        ">chr1:0-16(+)\nAAAACCCCGGGGTTTT\n>chr1:0-16(-)\nAAAACCCCGGGGUUUU\n"
    );

    // maskfasta strips header description by default and preserves full header with -fullHeader.
    let mbed = write_text(&d, "m.bed", "chr1\t2\t6\n");
    let fo_def = d.join("m_def.fa").to_string_lossy().into_owned();
    let fo_full = d.join("m_full.fa").to_string_lossy().into_owned();
    run_cli(&["maskfasta", "-fi", &fa, "-bed", &mbed, "-fo", &fo_def]);
    assert_eq!(fs::read_to_string(&fo_def).unwrap(), ">chr1\nAANNNNCCGGGGTTTT\n");

    run_cli(&[
        "maskfasta", "-fi", &fa, "-bed", &mbed, "-fo", &fo_full, "-fullHeader",
    ]);
    assert_eq!(
        fs::read_to_string(&fo_full).unwrap(),
        ">chr1 extra header info\nAANNNNCCGGGGTTTT\n"
    );

    // Zero-length BED in maskfasta masks [start-1, end+1).
    let zbed = write_text(&d, "mz.bed", "chr1\t5\t5\n");
    let fo_z = d.join("m_z.fa").to_string_lossy().into_owned();
    run_cli(&["maskfasta", "-fi", &fa, "-bed", &zbed, "-fo", &fo_z]);
    assert_eq!(fs::read_to_string(&fo_z).unwrap(), ">chr1\nAAAANNCCGGGGTTTT\n");

    let _ = fs::remove_dir_all(&d);
}

#[test]
fn test_merge_strand_output_strictly_position_sorted() {
    let d = temp_dir("merge_s_sorted");
    // A long '+' cluster [0, 100) spans two separate '-' clusters [10, 20) and [40, 50),
    // and ties at start=120 test (start, end, strand) tie-breaking.
    let bed = write_text(
        &d,
        "in.bed",
        "chr1\t0\t100\ta1\t1\t+\n\
         chr1\t10\t20\ta2\t2\t-\n\
         chr1\t40\t50\ta3\t3\t-\n\
         chr1\t80\t110\ta4\t4\t+\n\
         chr1\t120\t130\ta5\t5\t-\n\
         chr1\t120\t130\ta6\t6\t+\n\
         chr1\t120\t125\ta7\t7\t.\n\
         chr2\t0\t50\tb1\t1\t+\n\
         chr2\t5\t10\tb2\t2\t-\n\
         chr2\t30\t60\tb3\t3\t+\n",
    );

    // Lightweight path (no -c/-o).
    let out_light = run_cli(&["merge", "-i", &bed, "-s"]);
    assert_eq!(
        out_light,
        "chr1\t0\t110\n\
         chr1\t10\t20\n\
         chr1\t40\t50\n\
         chr1\t120\t125\n\
         chr1\t120\t130\n\
         chr1\t120\t130\n\
         chr2\t0\t60\n\
         chr2\t5\t10\n"
    );

    // Aggregated path (with -c/-o): '+' (43) < '-' (45) when (start, end) are equal.
    let out_agg = run_cli(&[
        "merge", "-i", &bed, "-s", "-c", "4,6", "-o", "collapse,distinct",
    ]);
    assert_eq!(
        out_agg,
        "chr1\t0\t110\ta1,a4\t+\n\
         chr1\t10\t20\ta2\t-\n\
         chr1\t40\t50\ta3\t-\n\
         chr1\t120\t125\ta7\t.\n\
         chr1\t120\t130\ta6\t+\n\
         chr1\t120\t130\ta5\t-\n\
         chr2\t0\t60\tb1,b3\t+\n\
         chr2\t5\t10\tb2\t-\n"
    );

    let _ = fs::remove_dir_all(&d);
}

#[test]
fn test_malformed_start_gt_end_rejected() {
    use bedtools_rs::record::{parse_interval_line, Format};
    use std::io::ErrorKind;

    let err_bed = parse_interval_line(b"chr1\t50\t20\ta\t0\t+", Format::Bed).unwrap_err();
    assert_eq!(err_bed.kind(), ErrorKind::InvalidData);

    let err_gff =
        parse_interval_line(b"chr1\tSrc\tCDS\t50\t20\t.\t+\t0\tID=x", Format::Gff).unwrap_err();
    assert_eq!(err_gff.kind(), ErrorKind::InvalidData);

    let d = temp_dir("bad_interval");
    let bad = write_text(&d, "bad.bed", "chr1\t100\t50\tbad\t0\t+\n");
    let ok = write_text(&d, "ok.bed", "chr1\t10\t20\tok\t0\t+\n");

    for args in [
        vec!["merge", "-i", &bad],
        vec!["sort", "-i", &bad],
        vec!["intersect", "-a", &bad, "-b", &ok],
    ] {
        let out = Command::new(bin_path()).args(&args).output().unwrap();
        assert!(
            !out.status.success(),
            "expected bedtools-rs {:?} to reject start > end",
            args
        );
    }

    let _ = fs::remove_dir_all(&d);
}

#[test]
fn test_genomecov_g_formatting_and_coverage_hist_precision() {
    use bedtools_rs::cmd_genomecov::format_g6;

    assert_eq!(format_g6(0.0), "0");
    assert_eq!(format_g6(1.0), "1");
    assert_eq!(format_g6(0.5), "0.5");
    assert_eq!(format_g6(1.0 / 3.0), "0.333333");
    assert_eq!(format_g6(2.0 / 3.0), "0.666667");
    assert_eq!(format_g6(1e-4), "0.0001");
    assert_eq!(format_g6(1e-5), "1e-05");
    assert_eq!(format_g6(9.0 / 1_110_013.0), "8.10801e-06");

    let d = temp_dir("genomecov_g");
    let genome = write_text(
        &d,
        "g.fai",
        "c1\t3\nc2\t10\nc3\t10000\nc4\t100000\nc5\t1000000\n",
    );
    let bed = write_text(
        &d,
        "a.bed",
        "c1\t0\t1\nc2\t0\t5\nc3\t0\t1\nc4\t0\t1\nc5\t0\t1\n",
    );
    let out = run_cli(&["genomecov", "-i", &bed, "-g", &genome]);
    assert_eq!(
        out,
        "c1\t0\t2\t3\t0.666667\n\
         c1\t1\t1\t3\t0.333333\n\
         c2\t0\t5\t10\t0.5\n\
         c2\t1\t5\t10\t0.5\n\
         c3\t0\t9999\t10000\t0.9999\n\
         c3\t1\t1\t10000\t0.0001\n\
         c4\t0\t99999\t100000\t0.99999\n\
         c4\t1\t1\t100000\t1e-05\n\
         c5\t0\t999999\t1000000\t0.999999\n\
         c5\t1\t1\t1000000\t1e-06\n\
         genome\t0\t1110004\t1110013\t0.999992\n\
         genome\t1\t9\t1110013\t8.10801e-06\n"
    );

    // Verify coverage -hist retains f64 precision for exact fraction formatting.
    let a = write_text(&d, "cov_a.bed", "c1\t0\t3\n");
    let b = write_text(&d, "cov_b.bed", "c1\t0\t1\n");
    let hist = run_cli(&["coverage", "-a", &a, "-b", &b, "-hist"]);
    assert_eq!(
        hist,
        "c1\t0\t3\t0\t2\t3\t0.6666667\n\
         c1\t0\t3\t1\t1\t3\t0.3333333\n\
         all\t0\t2\t3\t0.6666667\n\
         all\t1\t1\t3\t0.3333333\n"
    );

    let _ = fs::remove_dir_all(&d);
}

#[test]
fn test_bgzf_corrupt_crc_and_partial_header_rejection() {
    use bedtools_rs::bam::{encode_bgzf, BamReader};
    use bedtools_rs::io_util::zlib_crc32;

    fn stored_bgzf_block(payload: &[u8]) -> (Vec<u8>, usize) {
        let len = payload.len() as u16;
        let nlen = !len;
        let mut cdata = Vec::with_capacity(5 + payload.len());
        cdata.push(0x01); // BFINAL=1, BTYPE=00 (stored)
        cdata.extend_from_slice(&len.to_le_bytes());
        cdata.extend_from_slice(&nlen.to_le_bytes());
        cdata.extend_from_slice(payload);
        let crc = zlib_crc32(payload);
        let bsize = (18 + cdata.len() + 8 - 1) as u16;
        let mut blk = Vec::new();
        blk.extend_from_slice(&[
            31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, b'B', b'C', 2, 0,
        ]);
        blk.extend_from_slice(&bsize.to_le_bytes());
        let payload_off = blk.len() + 5;
        blk.extend_from_slice(&cdata);
        blk.extend_from_slice(&crc.to_le_bytes());
        blk.extend_from_slice(&(payload.len() as u32).to_le_bytes());
        (blk, payload_off)
    }

    let d = temp_dir("bgzf_crc_partial");

    // Build BAM header payload + single mapped record payload.
    let mut hdr_raw = Vec::new();
    hdr_raw.extend_from_slice(b"BAM\x01");
    hdr_raw.extend_from_slice(&0u32.to_le_bytes());
    hdr_raw.extend_from_slice(&1u32.to_le_bytes());
    hdr_raw.extend_from_slice(&2u32.to_le_bytes());
    hdr_raw.extend_from_slice(b"a\0");
    hdr_raw.extend_from_slice(&100u32.to_le_bytes());

    let mut rec_raw = Vec::new();
    let qname = b"r1\0";
    let block_size = (32 + qname.len() + 4) as u32;
    rec_raw.extend_from_slice(&block_size.to_le_bytes());
    rec_raw.extend_from_slice(&0i32.to_le_bytes()); // refID
    rec_raw.extend_from_slice(&0i32.to_le_bytes()); // pos
    rec_raw.push(qname.len() as u8);
    rec_raw.push(60);
    rec_raw.extend_from_slice(&4680u16.to_le_bytes());
    rec_raw.extend_from_slice(&1u16.to_le_bytes()); // n_cigar_op
    rec_raw.extend_from_slice(&0u16.to_le_bytes()); // flag = 0 (offset 18 in rec_raw)
    rec_raw.extend_from_slice(&0i32.to_le_bytes());
    rec_raw.extend_from_slice(&(-1i32).to_le_bytes());
    rec_raw.extend_from_slice(&(-1i32).to_le_bytes());
    rec_raw.extend_from_slice(&0i32.to_le_bytes());
    rec_raw.extend_from_slice(qname);
    rec_raw.extend_from_slice(&((10u32 << 4) | 0u32).to_le_bytes()); // 10M

    let (hdr_blk, _) = stored_bgzf_block(&hdr_raw);
    let (rec_blk, rec_pay_off) = stored_bgzf_block(&rec_raw);
    let eof_blk = encode_bgzf(&[]).unwrap();

    // 1. Single record block (sequential) and 5 repeated record blocks (parallel worker path).
    for (label, reps, threads) in [("seq", 1usize, 1usize), ("par", 5usize, 4usize)] {
        let mut ok_bytes = hdr_blk.clone();
        for _ in 0..reps {
            ok_bytes.extend_from_slice(&rec_blk);
        }
        ok_bytes.extend_from_slice(&eof_blk);

        let mut bad_bytes = ok_bytes.clone();
        // Flip BAM_FUNMAP bit (0x04) in the first record block without updating CRC32.
        let flag_offset = hdr_blk.len() + rec_pay_off + 4 + 14;
        bad_bytes[flag_offset] ^= 0x04;

        let ok_path = d.join(format!("ok_{label}.bam"));
        let bad_path = d.join(format!("bad_{label}.bam"));
        fs::write(&ok_path, &ok_bytes).unwrap();
        fs::write(&bad_path, &bad_bytes).unwrap();

        let mut r_ok = BamReader::open(ok_path.to_str().unwrap(), threads).unwrap();
        let mut blks = Vec::new();
        let mut cnt = 0usize;
        while r_ok.next_alignment(false, false, &mut blks).unwrap().is_some() {
            cnt += 1;
        }
        assert_eq!(cnt, reps);

        let mut r_bad_res = BamReader::open(bad_path.to_str().unwrap(), threads);
        let mut got_err = r_bad_res.is_err();
        if let Ok(ref mut r_bad) = r_bad_res {
            loop {
                match r_bad.next_alignment(false, false, &mut blks) {
                    Ok(Some(_)) => {}
                    Ok(None) => break,
                    Err(_) => {
                        got_err = true;
                        break;
                    }
                }
            }
        }
        assert!(
            got_err,
            "corrupt BGZF CRC must fail in {label} path (threads={threads})"
        );
    }

    // 2. Partial BGZF header (1..=11 trailing bytes after a complete header block) must error.
    for cut in 1..=11usize {
        let mut short_bytes = hdr_blk.clone();
        short_bytes.extend_from_slice(&rec_blk[..cut]);
        let short_path = d.join(format!("short_{cut}.bam"));
        fs::write(&short_path, &short_bytes).unwrap();

        let res = BamReader::open(short_path.to_str().unwrap(), 1).and_then(|mut r| {
            let mut blks = Vec::new();
            while r.next_alignment(false, false, &mut blks)?.is_some() {}
            Ok(())
        });
        assert!(
            res.is_err(),
            "partial {cut}-byte next BGZF header must fail instead of returning clean EOF"
        );
    }

    let _ = fs::remove_dir_all(&d);
}

#[test]
fn test_long_cigar_cg_tag_split_mode_in_coverage_and_genomecov() {
    use bedtools_rs::bam::encode_bgzf;

    fn build_long_cigar_bam(n_ops: usize) -> Vec<u8> {
        let mut raw = Vec::new();
        raw.extend_from_slice(b"BAM\x01");
        raw.extend_from_slice(&0u32.to_le_bytes());
        raw.extend_from_slice(&1u32.to_le_bytes());
        raw.extend_from_slice(&2u32.to_le_bytes());
        raw.extend_from_slice(b"a\0");
        raw.extend_from_slice(&((n_ops as u32) + 100).to_le_bytes());

        // Alternating 1= (op 7) and 1X (op 8) operations consuming n_ops ref and n_ops query bases.
        let mut real_cigar = Vec::with_capacity(n_ops);
        for i in 0..n_ops {
            let op = if i % 2 == 0 { 7u32 } else { 8u32 };
            real_cigar.push((1u32 << 4) | op);
        }

        let qname = b"r0\0";
        let l_seq = n_ops;
        let seq_bytes_len = (l_seq + 1) / 2;
        let use_cg = n_ops > 65535;
        let core_cigar: Vec<u32> = if use_cg {
            vec![((l_seq as u32) << 4) | 4u32, ((n_ops as u32) << 4) | 3u32]
        } else {
            real_cigar.clone()
        };
        let mut aux = Vec::new();
        if use_cg {
            aux.extend_from_slice(b"CGBI");
            aux.extend_from_slice(&(real_cigar.len() as u32).to_le_bytes());
            for w in &real_cigar {
                aux.extend_from_slice(&w.to_le_bytes());
            }
        }
        let block_size = (32 + qname.len() + core_cigar.len() * 4 + seq_bytes_len + l_seq + aux.len()) as u32;
        raw.extend_from_slice(&block_size.to_le_bytes());
        raw.extend_from_slice(&0i32.to_le_bytes()); // refID
        raw.extend_from_slice(&0i32.to_le_bytes()); // pos
        raw.push(qname.len() as u8);
        raw.push(60);
        raw.extend_from_slice(&4680u16.to_le_bytes());
        raw.extend_from_slice(&(core_cigar.len() as u16).to_le_bytes());
        raw.extend_from_slice(&0u16.to_le_bytes()); // flag
        raw.extend_from_slice(&(l_seq as i32).to_le_bytes());
        raw.extend_from_slice(&(-1i32).to_le_bytes());
        raw.extend_from_slice(&(-1i32).to_le_bytes());
        raw.extend_from_slice(&0i32.to_le_bytes());
        raw.extend_from_slice(qname);
        for w in &core_cigar {
            raw.extend_from_slice(&w.to_le_bytes());
        }
        raw.resize(raw.len() + seq_bytes_len, 0x11);
        raw.resize(raw.len() + l_seq, 30);
        raw.extend_from_slice(&aux);
        encode_bgzf(&raw).unwrap()
    }

    let d = temp_dir("long_cigar_split");
    let a_bed = write_text(&d, "a.bed", "a\t0\t10\n");

    for n_ops in [65534usize, 65536usize] {
        let bam_path = d.join(format!("cigar_{n_ops}.bam"));
        fs::write(&bam_path, build_long_cigar_bam(n_ops)).unwrap();

        let cov = run_cli(&[
            "coverage",
            "-a",
            &a_bed,
            "-b",
            bam_path.to_str().unwrap(),
            "-split",
        ]);
        assert_eq!(
            cov.trim(),
            "a\t0\t10\t1\t10\t10\t1.0000000",
            "coverage -split failed for {n_ops} CIGAR ops"
        );

        let gcov = run_cli(&[
            "genomecov",
            "-ibam",
            bam_path.to_str().unwrap(),
            "-split",
            "-bga",
        ]);
        let first_line = gcov.lines().next().unwrap_or("");
        assert_eq!(
            first_line,
            format!("a\t0\t{n_ops}\t1"),
            "genomecov -split -bga failed for {n_ops} CIGAR ops"
        );
    }

    let _ = fs::remove_dir_all(&d);
}

#[test]
fn test_zero_length_consistency_across_closest_intersect_and_coverage() {
    let d = temp_dir("zero_len_consistency");
    let a = write_text(&d, "a.bed", "chr1\t4\t5\n");
    let b_both = write_text(&d, "b_both.bed", "chr1\t0\t1\nchr1\t5\t5\n");
    let b_pt = write_text(&d, "b_pt.bed", "chr1\t5\t5\n");

    // closest -d reports point [5,5) as overlapping at distance 0.
    let cl_d = run_cli(&["closest", "-a", &a, "-b", &b_both, "-d"]);
    assert_eq!(cl_d.trim(), "chr1\t4\t5\tchr1\t5\t5\t0");

    // closest -d -io must exclude the distance-0 point [5,5) and pick [0,1) instead.
    let cl_io = run_cli(&["closest", "-a", &a, "-b", &b_both, "-d", "-io"]);
    assert_eq!(cl_io.trim(), "chr1\t4\t5\tchr1\t0\t1\t4");

    // Fraction filter consistency between intersect -c and coverage -counts.
    let inter_f05 = run_cli(&["intersect", "-a", &a, "-b", &b_pt, "-f", "0.5", "-c"]);
    let cov_f05 = run_cli(&["coverage", "-a", &a, "-b", &b_pt, "-f", "0.5", "-counts"]);
    assert_eq!(inter_f05.trim(), "chr1\t4\t5\t1");
    assert_eq!(cov_f05.trim(), "chr1\t4\t5\t1");

    // Printed overlap length for -wo remains 0 for zero-length features even when -f 0.5 passes.
    let inter_wo = run_cli(&["intersect", "-a", &a, "-b", &b_pt, "-f", "0.5", "-wo"]);
    assert_eq!(inter_wo.trim(), "chr1\t4\t5\tchr1\t5\t5\t0");

    // Reversed A=[5,5), B=[4,5) with -f 1: effective A is [4,6) (len 2), overlap is 1 (0.5 < 1.0).
    let inter_rev = run_cli(&["intersect", "-a", &b_pt, "-b", &a, "-f", "1", "-c"]);
    let cov_rev = run_cli(&["coverage", "-a", &b_pt, "-b", &a, "-f", "1", "-counts"]);
    assert_eq!(inter_rev.trim(), "chr1\t5\t5\t0");
    assert_eq!(cov_rev.trim(), "chr1\t5\t5\t0");

    let _ = fs::remove_dir_all(&d);
}

#[test]
fn test_gzip_reader_rejects_truncation_and_accepts_concatenated_members() {
    use bedtools_rs::bam::encode_bgzf;
    use bedtools_rs::io_util::open_input;
    use std::io::Read;

    let d = temp_dir("gzip_strict");
    let mut payload = Vec::with_capacity(65536);
    for i in 0..65536usize {
        payload.push(b'A' + (i % 4) as u8);
    }
    // encode_bgzf produces valid RFC 1952 gzip members.
    let gz_one = encode_bgzf(&payload).unwrap();
    // Strip the 28-byte empty EOF block so gz_single is a single non-empty gzip member.
    let gz_single = &gz_one[..gz_one.len() - 28];

    // 1. Valid single member.
    let p_valid = d.join("valid.gz");
    fs::write(&p_valid, gz_single).unwrap();
    let mut out = Vec::new();
    open_input(p_valid.to_str().unwrap())
        .unwrap()
        .read_to_end(&mut out)
        .unwrap();
    assert_eq!(out, payload);

    // 2. Missing 8-byte trailer must error.
    let p_notrailer = d.join("no_trailer.gz");
    fs::write(&p_notrailer, &gz_single[..gz_single.len() - 8]).unwrap();
    let mut out2 = Vec::new();
    assert!(open_input(p_notrailer.to_str().unwrap())
        .unwrap()
        .read_to_end(&mut out2)
        .is_err());

    // 3. Half stream must error.
    let p_half = d.join("half.gz");
    fs::write(&p_half, &gz_single[..gz_single.len() / 2]).unwrap();
    let mut out3 = Vec::new();
    assert!(open_input(p_half.to_str().unwrap())
        .unwrap()
        .read_to_end(&mut out3)
        .is_err());

    // 4. Valid concatenated 2-member stream.
    let mut pair = Vec::with_capacity(gz_single.len() * 2);
    pair.extend_from_slice(gz_single);
    pair.extend_from_slice(gz_single);
    let p_pair = d.join("pair.gz");
    fs::write(&p_pair, &pair).unwrap();
    let mut out4 = Vec::new();
    open_input(p_pair.to_str().unwrap())
        .unwrap()
        .read_to_end(&mut out4)
        .unwrap();
    assert_eq!(out4.len(), payload.len() * 2);

    // 5. Truncated second member must error.
    let mut pair_trunc = gz_single.to_vec();
    pair_trunc.extend_from_slice(&gz_single[..gz_single.len() / 2]);
    let p_pair_trunc = d.join("pair_trunc.gz");
    fs::write(&p_pair_trunc, &pair_trunc).unwrap();
    let mut out5 = Vec::new();
    assert!(open_input(p_pair_trunc.to_str().unwrap())
        .unwrap()
        .read_to_end(&mut out5)
        .is_err());

    let _ = fs::remove_dir_all(&d);
}
