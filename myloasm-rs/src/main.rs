//! CLI front-end for `myloasm-rs`.

use std::env;
use std::fs::File;
use std::io::Write;
use std::path::PathBuf;
use std::process;

use myloasm_rs::io::json_escape;
use myloasm_rs::{run_pipeline, AssemblyConfig, AssemblyReport};

fn print_usage() {
    eprintln!(
        "myloasm-rs 0.1.0 — strain-aware long-read OLC string-graph assembler\n\n\
         USAGE:\n\
         \tmyloasm-rs --in <reads.fq[.gz]|fa[.gz]> -o <out_dir> [OPTIONS]\n\n\
         OPTIONS:\n\
         \t-i, --in <path>          Input FASTQ/FASTA reads (plain or .gz)\n\
         \t-o, --out <dir>          Output directory (writes assembly_primary.fa & assembly_graph.gfa)\n\
         \t    --min-overlap <int>  Minimum overlap length in bp [default: 2000]\n\
         \t    --min-id <float>     Minimum overlap base identity [default: 0.97]\n\
         \t    --contain-id <float> Minimum identity for containment removal [default: --min-id (0.97)]\n\
         \t    --snp-filter         Enable informative-SNP strain-phasing overlap filter\n\
         \t    --no-snp-filter      Disable informative-SNP overlap filter\n\
         \t    --min-contig <int>   Minimum output contig length in bp [default: 5000]\n\
         \t-t, --threads <int>      Number of worker threads [default: 2]\n\
         \t-k <int>                 HPC minimizer k-mer size [default: 17]\n\
         \t-w <int>                 HPC minimizer window size [default: 10]\n\
         \t    --stats <path>       Write run statistics JSON to file\n\
         \t-h, --help               Show this help message\n\
         \t-V, --version            Show version"
    );
}

fn write_stats_json(
    path: &PathBuf,
    input: &str,
    out_dir: &str,
    cfg: &AssemblyConfig,
    r: &AssemblyReport,
) -> std::io::Result<()> {
    let floats_ok = cfg.drop_top_frac.is_finite()
        && cfg.min_id.is_finite()
        && cfg.contain_id.is_finite()
        && r.stage_index_sec.is_finite()
        && r.stage_overlap_sec.is_finite()
        && r.stage_graph_sec.is_finite()
        && r.stage_consensus_sec.is_finite()
        && r.total_sec.is_finite();
    if !floats_ok {
        return Err(std::io::Error::new(
            std::io::ErrorKind::InvalidData,
            "cannot emit stats JSON with nonfinite floating-point values",
        ));
    }
    let mut f = File::create(path)?;
    writeln!(
        f,
        "{{\n\
         \x20 \"tool\": \"myloasm-rs\",\n\
         \x20 \"version\": \"0.1.0\",\n\
         \x20 \"input\": {},\n\
         \x20 \"out_dir\": {},\n\
         \x20 \"params\": {{\n\
         \x20   \"k\": {},\n\
         \x20   \"w\": {},\n\
         \x20   \"drop_top_frac\": {},\n\
         \x20   \"min_overlap\": {},\n\
         \x20   \"min_id\": {},\n\
         \x20   \"contain_id\": {},\n\
         \x20   \"snp_filter\": {},\n\
         \x20   \"min_contig\": {},\n\
         \x20   \"threads\": {}\n\
         \x20 }},\n\
         \x20 \"reads\": {{\n\
         \x20   \"input_total\": {},\n\
         \x20   \"used\": {},\n\
         \x20   \"input_bp_used\": {},\n\
         \x20   \"contained\": {}\n\
         \x20 }},\n\
         \x20 \"index\": {{\n\
         \x20   \"distinct_minimizers\": {},\n\
         \x20   \"dropped_repetitive\": {},\n\
         \x20   \"max_occ_cutoff\": {}\n\
         \x20 }},\n\
         \x20 \"overlaps\": {{\n\
         \x20   \"raw\": {},\n\
         \x20   \"snp_informative_sites\": {},\n\
         \x20   \"snp_rejected\": {},\n\
         \x20   \"surviving_dovetail\": {}\n\
         \x20 }},\n\
         \x20 \"graph\": {{\n\
         \x20   \"vertices_active\": {},\n\
         \x20   \"directed_edges_initial\": {},\n\
         \x20   \"transitive_edges_removed\": {},\n\
         \x20   \"tips_clipped\": {},\n\
         \x20   \"bubbles_popped\": {},\n\
         \x20   \"raw_unitigs\": {},\n\
         \x20   \"circular_unitigs\": {},\n\
         \x20   \"gfa_links\": {}\n\
         \x20 }},\n\
         \x20 \"assembly\": {{\n\
         \x20   \"contigs\": {},\n\
         \x20   \"circular_contigs\": {},\n\
         \x20   \"total_bp\": {},\n\
         \x20   \"n50\": {},\n\
         \x20   \"max_contig\": {}\n\
         \x20 }},\n\
         \x20 \"timing_sec\": {{\n\
         \x20   \"index\": {:.4},\n\
         \x20   \"overlap_and_snp\": {:.4},\n\
         \x20   \"graph\": {:.4},\n\
         \x20   \"consensus\": {:.4},\n\
         \x20   \"total\": {:.4}\n\
         \x20 }}\n\
         }}",
        json_escape(input),
        json_escape(out_dir),
        cfg.k,
        cfg.w,
        cfg.drop_top_frac,
        cfg.min_overlap,
        cfg.min_id,
        cfg.contain_id,
        cfg.snp_filter,
        cfg.min_contig,
        cfg.threads,
        r.input_reads_total,
        r.reads_used,
        r.input_bp_used,
        r.overlap_stats.contained_reads,
        r.distinct_minimizers,
        r.dropped_repetitive_minimizers,
        r.max_occ_cutoff,
        r.overlap_stats.raw_overlaps,
        r.overlap_stats.snp_informative_sites,
        r.overlap_stats.snp_rejected_overlaps,
        r.overlap_stats.surviving_dovetail_overlaps,
        r.graph_stats.vertices_active,
        r.graph_stats.directed_edges_initial,
        r.graph_stats.transitive_edges_removed,
        r.graph_stats.tips_clipped,
        r.graph_stats.bubbles_popped,
        r.graph_stats.raw_unitigs,
        r.graph_stats.circular_unitigs,
        r.gfa_links,
        r.contigs_emitted,
        r.circular_contigs,
        r.total_bp,
        r.n50,
        r.max_contig,
        r.stage_index_sec,
        r.stage_overlap_sec,
        r.stage_graph_sec,
        r.stage_consensus_sec,
        r.total_sec
    )
}

fn main() {
    let args: Vec<String> = env::args().skip(1).collect();
    if args.is_empty() {
        print_usage();
        process::exit(1);
    }

    let mut input_path: Option<PathBuf> = None;
    let mut out_dir: Option<PathBuf> = None;
    let mut stats_path: Option<PathBuf> = None;
    let mut cfg = AssemblyConfig::default();
    let mut contain_id_explicit = false;

    let mut i = 0usize;
    while i < args.len() {
        let arg = args[i].as_str();
        match arg {
            "-h" | "--help" => {
                print_usage();
                process::exit(0);
            }
            "-V" | "--version" => {
                println!("myloasm-rs 0.1.0");
                process::exit(0);
            }
            "-i" | "--in" => {
                i += 1;
                input_path = Some(PathBuf::from(args.get(i).unwrap_or_else(|| {
                    eprintln!("error: --in requires a path");
                    process::exit(2);
                })));
            }
            "-o" | "--out" => {
                i += 1;
                out_dir = Some(PathBuf::from(args.get(i).unwrap_or_else(|| {
                    eprintln!("error: -o/--out requires a directory");
                    process::exit(2);
                })));
            }
            "--min-overlap" => {
                i += 1;
                cfg.min_overlap = args
                    .get(i)
                    .and_then(|s| s.parse().ok())
                    .unwrap_or_else(|| {
                        eprintln!("error: invalid --min-overlap");
                        process::exit(2);
                    });
            }
            "--min-id" => {
                i += 1;
                cfg.min_id = args
                    .get(i)
                    .and_then(|s| s.parse::<f32>().ok())
                    .filter(|v| v.is_finite() && (0.0..=1.0).contains(v))
                    .unwrap_or_else(|| {
                        eprintln!("error: invalid --min-id (must be a finite number in 0..=1)");
                        process::exit(2);
                    });
            }
            "--contain-id" => {
                i += 1;
                cfg.contain_id = args
                    .get(i)
                    .and_then(|s| s.parse::<f32>().ok())
                    .filter(|v| v.is_finite() && (0.0..=1.0).contains(v))
                    .unwrap_or_else(|| {
                        eprintln!("error: invalid --contain-id (must be a finite number in 0..=1)");
                        process::exit(2);
                    });
                contain_id_explicit = true;
            }
            "--snp-filter" => {
                cfg.snp_filter = true;
            }
            "--no-snp-filter" => {
                cfg.snp_filter = false;
            }
            "--min-contig" => {
                i += 1;
                cfg.min_contig = args
                    .get(i)
                    .and_then(|s| s.parse().ok())
                    .unwrap_or_else(|| {
                        eprintln!("error: invalid --min-contig");
                        process::exit(2);
                    });
            }
            "-t" | "--threads" => {
                i += 1;
                cfg.threads = args
                    .get(i)
                    .and_then(|s| s.parse::<usize>().ok())
                    .filter(|&t| t >= 1)
                    .unwrap_or_else(|| {
                        eprintln!("error: invalid --threads");
                        process::exit(2);
                    });
            }
            "-k" => {
                i += 1;
                cfg.k = args
                    .get(i)
                    .and_then(|s| s.parse().ok())
                    .unwrap_or_else(|| {
                        eprintln!("error: invalid -k");
                        process::exit(2);
                    });
            }
            "-w" => {
                i += 1;
                cfg.w = args
                    .get(i)
                    .and_then(|s| s.parse().ok())
                    .unwrap_or_else(|| {
                        eprintln!("error: invalid -w");
                        process::exit(2);
                    });
            }
            "--stats" => {
                i += 1;
                stats_path = Some(PathBuf::from(args.get(i).unwrap_or_else(|| {
                    eprintln!("error: --stats requires a path");
                    process::exit(2);
                })));
            }
            other if !other.starts_with('-') && input_path.is_none() => {
                input_path = Some(PathBuf::from(other));
            }
            other => {
                eprintln!("error: unknown argument '{}'", other);
                print_usage();
                process::exit(2);
            }
        }
        i += 1;
    }

    let input_path = input_path.unwrap_or_else(|| {
        eprintln!("error: missing required --in <reads>");
        process::exit(2);
    });
    let out_dir = out_dir.unwrap_or_else(|| {
        eprintln!("error: missing required -o <out_dir>");
        process::exit(2);
    });

    if !contain_id_explicit {
        cfg.contain_id = cfg.min_id;
    }

    match run_pipeline(&input_path, &out_dir, &cfg) {
        Ok(report) => {
            eprintln!(
                "[myloasm-rs] reads={} (used={}, contained={}) overlaps={} (snp_rejected={}, dovetail={}) \
                 graph(tr_removed={}, tips={}, bubbles={}) contigs={} (circular={}) total_bp={} n50={} max={} time={:.2}s",
                report.input_reads_total,
                report.reads_used,
                report.overlap_stats.contained_reads,
                report.overlap_stats.raw_overlaps,
                report.overlap_stats.snp_rejected_overlaps,
                report.overlap_stats.surviving_dovetail_overlaps,
                report.graph_stats.transitive_edges_removed,
                report.graph_stats.tips_clipped,
                report.graph_stats.bubbles_popped,
                report.contigs_emitted,
                report.circular_contigs,
                report.total_bp,
                report.n50,
                report.max_contig,
                report.total_sec
            );
            if let Some(sp) = stats_path {
                if let Err(e) = write_stats_json(
                    &sp,
                    &input_path.to_string_lossy(),
                    &out_dir.to_string_lossy(),
                    &cfg,
                    &report,
                ) {
                    eprintln!("error writing stats JSON: {}", e);
                    process::exit(1);
                }
            }
        }
        Err(e) => {
            eprintln!("error: {}", e);
            process::exit(1);
        }
    }
}
