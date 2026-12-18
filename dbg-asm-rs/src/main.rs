//! CLI entrypoint for `dbg-asm-rs`.

use std::env;
use std::fs::{self, File};
use std::io::{self, Write};
use std::path::{Path, PathBuf};
use std::process;
use std::time::Instant;

use dbg_asm_rs::fastq::ReadStore;
use dbg_asm_rs::simplify::PruneConfig;
use dbg_asm_rs::{assemble, AssembleConfig, AssembleResult, Junctions};

struct CliArgs {
    r1: Option<PathBuf>,
    r2: Option<PathBuf>,
    interleaved: Option<PathBuf>,
    k_list: Vec<usize>,
    min_count: u32,
    min_contig: usize,
    out_fasta: Option<PathBuf>,
    out_gfa: Option<PathBuf>,
    keep_all_k_gfa: Option<PathBuf>,
    threads: usize,
    stats_json: Option<PathBuf>,
    min_pe_links: usize,
    enable_scaffold: bool,
    max_pairs: Option<usize>,
    prune: PruneConfig,
    junctions: Junctions,
}

fn print_usage() {
    eprintln!(
        "dbg-asm-rs 0.1.0 — zero-dependency multi-k metagenomic de Bruijn graph assembler\n\
         \n\
         USAGE:\n\
           dbg-asm-rs (-1 <r1.fq[.gz]> -2 <r2.fq[.gz]> | --interleaved <pe.fq[.gz]>) [OPTIONS]\n\
         \n\
         OPTIONS:\n\
           -1 <FILE>               Paired-end R1 FASTQ/FASTA (plain or .gz)\n\
           -2 <FILE>               Paired-end R2 FASTQ/FASTA (plain or .gz)\n\
           --interleaved <FILE>    Interleaved paired-end FASTQ/FASTA (alias: -12)\n\
           --k-list <CSV>          Odd k-mer sizes in 3..=127 [default: 21,33,55,77]\n\
           --min-count <INT>       Minimum k-mer multiplicity [default: 2]\n\
           --min-contig <INT>      Minimum contig length for FASTA output [default: 500]\n\
           --out-fasta <FILE>      Output contigs FASTA path\n\
           --out-gfa <FILE>        Output final assembly graph GFA v1.0 path\n\
           --keep-all-k-gfa <DIR>  Write GFA v1.0 graph at every k into DIR\n\
           --threads <INT>         Worker threads [default: 2]\n\
           --stats <FILE>          Write JSON summary statistics\n\
           --min-pe-links <INT>    Minimum mate-pair links for repeat/scaffold [default: 3]\n\
           --junctions <MODE>      k-mers kept at each larger k: recount (>= min-count), rescue (also single reads\n\
                                   through the previous graph), graph (only those) [default: rescue]\n\
           --weak-link-ratio <F>   Cut branch links carrying <= F of the branch coverage [default: 0.05]\n\
           --bubble-ratio <F>      Pop a bubble arm only below F of the other arm's coverage [default: 0.05]\n\
           --low-local-ratio <F>   Remove short unitigs below F of their neighbours' coverage [default: 0.05]\n\
           --max-pairs <INT>       Optional limit on input read pairs\n\
           --no-scaffold           Disable paired-end repeat resolution & scaffolding\n\
           -h, --help              Print help\n\
           -V, --version           Print version"
    );
}

fn parse_args() -> Result<CliArgs, String> {
    let args: Vec<String> = env::args().skip(1).collect();
    if args.is_empty() {
        print_usage();
        process::exit(0);
    }

    let mut cli = CliArgs {
        r1: None,
        r2: None,
        interleaved: None,
        k_list: vec![21, 33, 55, 77],
        min_count: 2,
        min_contig: 500,
        out_fasta: None,
        out_gfa: None,
        keep_all_k_gfa: None,
        threads: 2,
        stats_json: None,
        min_pe_links: 3,
        enable_scaffold: true,
        max_pairs: None,
        prune: AssembleConfig::default().prune,
        junctions: AssembleConfig::default().junctions,
    };

    let mut i = 0usize;
    while i < args.len() {
        let flag = args[i].as_str();
        let next_val = |idx: &mut usize, name: &str| -> Result<String, String> {
            *idx += 1;
            args.get(*idx)
                .cloned()
                .ok_or_else(|| format!("missing value for {name}"))
        };
        match flag {
            "-h" | "--help" => {
                print_usage();
                process::exit(0);
            }
            "-V" | "--version" => {
                println!("dbg-asm-rs 0.1.0");
                process::exit(0);
            }
            "-1" => cli.r1 = Some(PathBuf::from(next_val(&mut i, "-1")?)),
            "-2" => cli.r2 = Some(PathBuf::from(next_val(&mut i, "-2")?)),
            "--interleaved" | "-12" => {
                cli.interleaved = Some(PathBuf::from(next_val(&mut i, "--interleaved")?))
            }
            "--k-list" | "-k" => {
                let raw = next_val(&mut i, "--k-list")?;
                let mut ks = Vec::new();
                for part in raw.split(',') {
                    let trimmed = part.trim();
                    if trimmed.is_empty() {
                        continue;
                    }
                    let v: usize = trimmed
                        .parse()
                        .map_err(|_| format!("invalid k value '{trimmed}'"))?;
                    ks.push(v);
                }
                if ks.is_empty() {
                    return Err("--k-list requires at least one integer".to_string());
                }
                cli.k_list = ks;
            }
            "--min-count" => {
                cli.min_count = next_val(&mut i, "--min-count")?
                    .parse()
                    .map_err(|_| "invalid --min-count".to_string())?;
            }
            "--min-contig" => {
                cli.min_contig = next_val(&mut i, "--min-contig")?
                    .parse()
                    .map_err(|_| "invalid --min-contig".to_string())?;
            }
            "--out-fasta" => {
                cli.out_fasta = Some(PathBuf::from(next_val(&mut i, "--out-fasta")?));
            }
            "--out-gfa" => {
                cli.out_gfa = Some(PathBuf::from(next_val(&mut i, "--out-gfa")?));
            }
            "--keep-all-k-gfa" => {
                cli.keep_all_k_gfa = Some(PathBuf::from(next_val(&mut i, "--keep-all-k-gfa")?));
            }
            "--threads" | "-t" => {
                cli.threads = next_val(&mut i, "--threads")?
                    .parse::<usize>()
                    .map_err(|_| "invalid --threads".to_string())?
                    .max(1);
            }
            "--stats" => {
                cli.stats_json = Some(PathBuf::from(next_val(&mut i, "--stats")?));
            }
            "--min-pe-links" => {
                cli.min_pe_links = next_val(&mut i, "--min-pe-links")?
                    .parse()
                    .map_err(|_| "invalid --min-pe-links".to_string())?;
            }
            "--max-pairs" => {
                cli.max_pairs = Some(
                    next_val(&mut i, "--max-pairs")?
                        .parse()
                        .map_err(|_| "invalid --max-pairs".to_string())?,
                );
            }
            "--weak-link-ratio" | "--low-local-ratio" | "--bubble-ratio" => {
                let name = flag.to_string();
                let v = next_val(&mut i, &name)?;
                let r: f64 = v.parse().map_err(|_| format!("invalid {name}: {v}"))?;
                if !(0.0..=1.0).contains(&r) {
                    return Err(format!("{name} must be in [0, 1], got {v}"));
                }
                if name == "--weak-link-ratio" {
                    cli.prune.weak_link_ratio = r;
                } else if name == "--bubble-ratio" {
                    cli.prune.bubble_ratio = r;
                } else {
                    cli.prune.low_local_ratio = r;
                }
            }
            "--junctions" => {
                cli.junctions = match next_val(&mut i, "--junctions")?.as_str() {
                    "recount" => Junctions::Recount,
                    "rescue" => Junctions::Rescue,
                    "graph" => Junctions::GraphOnly,
                    other => return Err(format!("--junctions must be recount, rescue or graph, got {other}")),
                }
            }
            "--no-scaffold" => cli.enable_scaffold = false,
            other => return Err(format!("unknown argument: {other}")),
        }
        i += 1;
    }

    match (&cli.r1, &cli.r2, &cli.interleaved) {
        (Some(_), Some(_), None) => {}
        (None, None, Some(_)) => {}
        _ => {
            return Err("provide either (-1 <r1> -2 <r2>) OR (--interleaved <pe>)".to_string());
        }
    }

    Ok(cli)
}

fn ensure_parent_dir(path: &Path) -> io::Result<()> {
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent)?;
        }
    }
    Ok(())
}

fn json_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len() + 2);
    out.push('"');
    for ch in s.chars() {
        match ch {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c => out.push(c),
        }
    }
    out.push('"');
    out
}

fn write_stats_json(
    path: &Path,
    reads: &ReadStore,
    load_secs: f64,
    total_wall_secs: f64,
    cfg: &AssembleConfig,
    res: &AssembleResult,
) -> io::Result<()> {
    ensure_parent_dir(path)?;
    let mut f = File::create(path)?;
    writeln!(f, "{{")?;
    writeln!(f, "  \"tool\": \"dbg-asm-rs\",")?;
    writeln!(f, "  \"version\": \"0.1.0\",")?;
    writeln!(
        f,
        "  \"k_list\": [{}],",
        cfg.k_list
            .iter()
            .map(|k| k.to_string())
            .collect::<Vec<_>>()
            .join(", ")
    )?;
    writeln!(f, "  \"min_count\": {},", cfg.min_count)?;
    writeln!(f, "  \"min_contig\": {},", cfg.min_contig)?;
    writeln!(f, "  \"threads\": {},", cfg.threads)?;
    writeln!(f, "  \"input_reads\": {},", reads.num_reads())?;
    writeln!(f, "  \"input_pairs\": {},", reads.n_pairs)?;
    writeln!(f, "  \"input_bases\": {},", reads.total_bases())?;
    writeln!(f, "  \"load_secs\": {:.4},", load_secs)?;
    writeln!(f, "  \"assemble_secs\": {:.4},", res.total_elapsed_secs)?;
    writeln!(f, "  \"wall_secs\": {:.4},", total_wall_secs)?;

    writeln!(f, "  \"k_iterations\": [")?;
    for (idx, kr) in res.k_reports.iter().enumerate() {
        let comma = if idx + 1 < res.k_reports.len() { "," } else { "" };
        let gfa_str = match &kr.gfa_path {
            Some(p) => json_escape(p),
            None => "null".to_string(),
        };
        writeln!(f, "    {{")?;
        writeln!(f, "      \"k\": {},", kr.k)?;
        writeln!(f, "      \"total_kmer_obs\": {},", kr.count_stats.total_kmer_obs)?;
        writeln!(f, "      \"solid_kmers\": {},", kr.count_stats.solid_kmers)?;
        writeln!(
            f,
            "      \"prev_unitigs_carried\": {},",
            kr.count_stats.prev_unitigs_carried
        )?;
        writeln!(
            f,
            "      \"used_bloom_prefilter\": {},",
            kr.count_stats.used_bloom_prefilter
        )?;
        writeln!(f, "      \"raw_unitigs\": {},", kr.raw_unitigs)?;
        writeln!(f, "      \"raw_links\": {},", kr.raw_links)?;
        writeln!(f, "      \"simplify_rounds\": {},", kr.simplify_stats.rounds)?;
        writeln!(
            f,
            "      \"tips_clipped\": {},",
            kr.simplify_stats.tips_clipped
        )?;
        writeln!(
            f,
            "      \"bubbles_popped\": {},",
            kr.simplify_stats.bubbles_popped
        )?;
        writeln!(
            f,
            "      \"chimeric_links_pruned\": {},\n      \"low_local_removed\": {},",
            kr.simplify_stats.chimeric_links_pruned, kr.simplify_stats.low_local_removed
        )?;
        writeln!(f, "      \"final_unitigs\": {},", kr.final_unitigs)?;
        writeln!(f, "      \"final_links\": {},", kr.final_links)?;
        writeln!(f, "      \"total_bp\": {},", kr.total_bp)?;
        writeln!(f, "      \"n50\": {},", kr.n50)?;
        writeln!(
            f,
            "      \"gfa_overlaps_verified\": {},",
            kr.gfa_overlaps_verified
        )?;
        writeln!(f, "      \"gfa_path\": {},", gfa_str)?;
        writeln!(f, "      \"elapsed_secs\": {:.4}", kr.elapsed_secs)?;
        writeln!(f, "    }}{comma}")?;
    }
    writeln!(f, "  ],")?;

    let sc = &res.scaffold_stats;
    writeln!(f, "  \"scaffolding\": {{")?;
    writeln!(f, "    \"enabled\": {},", cfg.enable_scaffold)?;
    writeln!(f, "    \"pairs_total\": {},", sc.pairs_total)?;
    writeln!(f, "    \"pairs_both_mapped\": {},", sc.pairs_both_mapped)?;
    writeln!(
        f,
        "    \"concordant_intra_pairs\": {},",
        sc.concordant_intra_pairs
    )?;
    writeln!(f, "    \"insert_mean\": {:.2},", sc.insert_mean)?;
    writeln!(f, "    \"insert_std\": {:.2},", sc.insert_std)?;
    writeln!(f, "    \"repeats_resolved\": {},", sc.repeats_resolved)?;
    writeln!(f, "    \"scaffolds_joined\": {},", sc.scaffolds_joined)?;
    writeln!(
        f,
        "    \"exact_overlaps_merged\": {},",
        sc.exact_overlaps_merged
    )?;
    writeln!(f, "    \"n_gaps_inserted\": {}", sc.n_gaps_inserted)?;
    writeln!(f, "  }},")?;

    let st = &res.assembly_stats;
    writeln!(f, "  \"final_assembly\": {{")?;
    writeln!(f, "    \"contigs\": {},", st.n_contigs)?;
    writeln!(f, "    \"total_bp\": {},", st.total_bp)?;
    writeln!(f, "    \"n50\": {},", st.n50)?;
    writeln!(f, "    \"l50\": {},", st.l50)?;
    writeln!(f, "    \"max_contig\": {},", st.max_contig)?;
    writeln!(f, "    \"gc_pct\": {:.3},", st.gc_pct)?;
    writeln!(f, "    \"n_bases\": {},", st.n_bases)?;
    writeln!(f, "    \"gfa_segments\": {},", st.gfa_segments)?;
    writeln!(f, "    \"gfa_links\": {},", st.gfa_links)?;
    writeln!(
        f,
        "    \"gfa_overlaps_verified\": {}",
        res.gfa_overlaps_verified
    )?;
    writeln!(f, "  }}")?;
    writeln!(f, "}}")?;
    Ok(())
}

fn run() -> Result<(), Box<dyn std::error::Error>> {
    let cli = parse_args().map_err(|e| format!("argument error: {e}"))?;
    let t_wall = Instant::now();

    let t_load = Instant::now();
    let reads = if let Some(inter) = &cli.interleaved {
        ReadStore::load_interleaved(inter, cli.max_pairs)?
    } else {
        ReadStore::load_paired(
            cli.r1.as_ref().unwrap(),
            cli.r2.as_ref().unwrap(),
            cli.max_pairs,
        )?
    };
    let load_secs = t_load.elapsed().as_secs_f64();
    eprintln!(
        "[dbg-asm-rs] loaded {} reads ({} pairs, {} bp) in {:.2}s",
        reads.num_reads(),
        reads.n_pairs,
        reads.total_bases(),
        load_secs
    );

    let cfg = AssembleConfig {
        k_list: cli.k_list,
        min_count: cli.min_count,
        min_contig: cli.min_contig,
        threads: cli.threads,
        min_pe_links: cli.min_pe_links,
        enable_scaffold: cli.enable_scaffold,
        keep_all_k_gfa: cli.keep_all_k_gfa,
        prune: cli.prune,
        junctions: cli.junctions,
    };

    let res = assemble(&reads, &cfg)?;

    for kr in &res.k_reports {
        eprintln!(
            "[dbg-asm-rs] k={:<3} solid={:<9} utgs={}->{} links={} tips={} bubbles={} chim={} N50={} ({:.2}s)",
            kr.k,
            kr.count_stats.solid_kmers,
            kr.raw_unitigs,
            kr.final_unitigs,
            kr.final_links,
            kr.simplify_stats.tips_clipped,
            kr.simplify_stats.bubbles_popped,
            kr.simplify_stats.chimeric_links_pruned,
            kr.n50,
            kr.elapsed_secs
        );
    }

    if cfg.enable_scaffold {
        let sc = &res.scaffold_stats;
        eprintln!(
            "[dbg-asm-rs] PE scaffold: mapped_pairs={} insert={:.1}+/-{:.1} repeats_resolved={} scaffolds_joined={} (ov={}, N_gaps={})",
            sc.pairs_both_mapped,
            sc.insert_mean,
            sc.insert_std,
            sc.repeats_resolved,
            sc.scaffolds_joined,
            sc.exact_overlaps_merged,
            sc.n_gaps_inserted
        );
    }

    if let Some(out_fa) = &cli.out_fasta {
        ensure_parent_dir(out_fa)?;
        res.graph.write_fasta(out_fa, cfg.min_contig)?;
    }

    if let Some(out_gfa) = &cli.out_gfa {
        ensure_parent_dir(out_gfa)?;
        res.graph.write_gfa(out_gfa)?;
    }

    let wall_secs = t_wall.elapsed().as_secs_f64();
    if let Some(stats_path) = &cli.stats_json {
        write_stats_json(stats_path, &reads, load_secs, wall_secs, &cfg, &res)?;
    }

    let st = &res.assembly_stats;
    eprintln!(
        "[dbg-asm-rs] done in {:.2}s: contigs(>={})={} total_bp={} N50={} max={} GFA=({} segs, {} links, {} verified)",
        wall_secs,
        cfg.min_contig,
        st.n_contigs,
        st.total_bp,
        st.n50,
        st.max_contig,
        st.gfa_segments,
        st.gfa_links,
        res.gfa_overlaps_verified
    );

    Ok(())
}

fn main() {
    if let Err(e) = run() {
        eprintln!("[dbg-asm-rs] ERROR: {e}");
        process::exit(1);
    }
}
