//! CLI entry point for `phylotree-rs`.

use phylotree_rs::genome::{
    pairwise_genome_distances, sketch_from_assembly_and_bins, sketch_genome_files, GenomeConfig,
};
use phylotree_rs::io::{collect_genome_files, DistanceMatrix};
use phylotree_rs::ml::ml_refine_wag;
use phylotree_rs::msa::{run_bootstrap, Alignment, Alphabet, DistanceModel};
use phylotree_rs::newick::{parse_newick, render_ascii, to_newick};
use phylotree_rs::rf::robinson_foulds;
use phylotree_rs::tree::{BmeStats, BuildMethod, RootMode, Tree};
use std::env;
use std::fs;
use std::path::{Path, PathBuf};
use std::process;
use std::time::Instant;

fn print_usage() {
    eprintln!(
        "phylotree-rs v{} — Zero-dependency pure-Rust phylogenomic & marker-gene tree builder\n\
         \n\
         USAGE:\n\
         \tphylotree-rs <SUBCOMMAND> [OPTIONS]\n\
         \n\
         SUBCOMMANDS:\n\
         \tfrom-msa       Build BioNJ/NJ + BME-NNI + bootstrap tree from aligned protein/DNA MSA\n\
         \tfrom-genomes   Build whole-genome phylogenomic tree from MAG/genome FASTAs (DNA+AAI)\n\
         \tfrom-dist      Build BioNJ/NJ + BME-NNI tree from PHYLIP, TSV, or sketch-rs dist matrix\n\
         \trf-dist        Compute exact unweighted & weighted Robinson-Foulds distance between trees\n\
         \n\
         Run `phylotree-rs <SUBCOMMAND> --help` for detailed options.",
        env!("CARGO_PKG_VERSION")
    );
}

fn parse_method(s: &str) -> Result<BuildMethod, String> {
    match s.to_ascii_lowercase().as_str() {
        "bionj" => Ok(BuildMethod::BioNj),
        "nj" => Ok(BuildMethod::Nj),
        _ => Err(format!("unknown --method '{}'; expected bionj|nj", s)),
    }
}

fn parse_root_mode(s: &str) -> RootMode {
    match s.to_ascii_lowercase().as_str() {
        "none" | "unrooted" => RootMode::None,
        "midpoint" | "mid" => RootMode::Midpoint,
        _ => RootMode::Outgroup(s.to_string()),
    }
}

fn parse_alphabet(s: &str) -> Result<Alphabet, String> {
    match s.to_ascii_lowercase().as_str() {
        "auto" => Ok(Alphabet::Auto),
        "dna" | "nt" | "fna" => Ok(Alphabet::Dna),
        "aa" | "protein" | "prot" | "faa" => Ok(Alphabet::Protein),
        _ => Err(format!("unknown --alphabet '{}'; expected auto|dna|aa", s)),
    }
}

fn json_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for c in s.chars() {
        match c {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c => out.push(c),
        }
    }
    out
}

#[allow(clippy::too_many_arguments)]
fn write_tree_outputs(
    tree: &Tree,
    dm: &DistanceMatrix,
    out_nwk: Option<&Path>,
    dist_out: Option<&Path>,
    stats_out: Option<&Path>,
    show_ascii: bool,
    mode_name: &str,
    method: BuildMethod,
    root_mode: &RootMode,
    bme: &BmeStats,
    bootstraps: usize,
    elapsed_ms: f64,
    extra_json: &str,
) -> Result<(), String> {
    let nwk = to_newick(tree);
    if let Some(path) = out_nwk {
        if let Some(parent) = path.parent() {
            if !parent.as_os_str().is_empty() {
                fs::create_dir_all(parent)
                    .map_err(|e| format!("failed to create dir {}: {}", parent.display(), e))?;
            }
        }
        fs::write(path, format!("{}\n", nwk))
            .map_err(|e| format!("failed to write {}: {}", path.display(), e))?;
    } else if !show_ascii {
        println!("{}", nwk);
    }

    if let Some(dpath) = dist_out {
        if let Some(parent) = dpath.parent() {
            if !parent.as_os_str().is_empty() {
                fs::create_dir_all(parent)
                    .map_err(|e| format!("failed to create dir {}: {}", parent.display(), e))?;
            }
        }
        dm.write_tsv(dpath)?;
    }

    if show_ascii {
        print!("{}", render_ascii(tree));
    }

    if let Some(spath) = stats_out {
        if let Some(parent) = spath.parent() {
            if !parent.as_os_str().is_empty() {
                fs::create_dir_all(parent)
                    .map_err(|e| format!("failed to create dir {}: {}", parent.display(), e))?;
            }
        }
        let n_taxa = tree.num_leaves();
        let n_edges = tree.num_edges();
        let n_internal = tree.nodes.len().saturating_sub(n_taxa);
        let total_bl = tree.total_branch_length();
        let mean_bl = if n_edges > 0 {
            total_bl / n_edges as f64
        } else {
            0.0
        };
        let diam = tree.diameter();
        let (min_rtt, max_rtt) = tree.root_to_tip_range();
        let mean_bs = match tree.mean_bootstrap_support() {
            Some(v) => format!("{:.4}", v),
            None => "null".to_string(),
        };
        let method_str = match method {
            BuildMethod::BioNj => "bionj",
            BuildMethod::Nj => "nj",
        };
        let root_str = match root_mode {
            RootMode::None => "none".to_string(),
            RootMode::Midpoint => "midpoint".to_string(),
            RootMode::Outgroup(t) => format!("outgroup:{}", t),
        };
        let json = format!(
            "{{\n\
             \x20 \"mode\": \"{}\",\n\
             \x20 \"method\": \"{}\",\n\
             \x20 \"rooting\": \"{}\",\n\
             \x20 \"is_rooted\": {},\n\
             \x20 \"n_taxa\": {},\n\
             \x20 \"n_internal_nodes\": {},\n\
             \x20 \"n_edges\": {},\n\
             \x20 \"total_branch_length\": {:.6},\n\
             \x20 \"mean_branch_length\": {:.6},\n\
             \x20 \"diameter\": {:.6},\n\
             \x20 \"min_root_to_tip\": {:.6},\n\
             \x20 \"max_root_to_tip\": {:.6},\n\
             \x20 \"bme_initial_length\": {:.6},\n\
             \x20 \"bme_final_length\": {:.6},\n\
             \x20 \"nni_swaps\": {},\n\
             \x20 \"bootstrap_replicates\": {},\n\
             \x20 \"mean_bootstrap_support\": {},\n\
             \x20 \"elapsed_ms\": {:.3}{}\n\
             }}\n",
            json_escape(mode_name),
            method_str,
            json_escape(&root_str),
            tree.is_rooted,
            n_taxa,
            n_internal,
            n_edges,
            total_bl,
            mean_bl,
            diam,
            min_rtt,
            max_rtt,
            bme.initial_length,
            bme.final_length,
            bme.nni_swaps,
            bootstraps,
            mean_bs,
            elapsed_ms,
            extra_json
        );
        fs::write(spath, json)
            .map_err(|e| format!("failed to write {}: {}", spath.display(), e))?;
    }

    Ok(())
}

fn cmd_from_msa(args: &[String]) -> Result<(), String> {
    let mut msa_path: Option<PathBuf> = None;
    let mut out_path: Option<PathBuf> = None;
    let mut dist_out: Option<PathBuf> = None;
    let mut stats_out: Option<PathBuf> = None;
    let mut alphabet = Alphabet::Auto;
    let mut model = DistanceModel::Auto;
    let mut max_gap: f64 = 0.5;
    let mut method = BuildMethod::BioNj;
    let mut use_nni = true;
    let mut bootstraps: usize = 0;
    let mut seed: u64 = 42;
    let mut root_mode = RootMode::Midpoint;
    let mut threads: usize = 1;
    let mut show_ascii = false;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => {
                eprintln!(
                    "USAGE: phylotree-rs from-msa --msa <aligned.faa|fna[.gz]> [OPTIONS]\n\
                     OPTIONS:\n\
                     \t--msa <FILE>            Aligned FASTA MSA (plain or .gz)\n\
                     \t-o, --out <FILE>        Output Newick (.nwk) path\n\
                     \t--dist-out <FILE>       Output pairwise distance TSV\n\
                     \t--stats <FILE>          Output tree_stats.json\n\
                     \t--alphabet <auto|dna|aa> Sequence alphabet (default: auto)\n\
                     \t--model <MODEL>         auto|poisson|jc|k2p|blosum|wag|p-dist (default: auto; blosum=Scoredist, wag=WAG ML)\n\
                     \t--max-gap <FLOAT>       Max gap fraction per column (default: 0.5)\n\
                     \t--method <bionj|nj>     Distance tree algorithm (default: bionj)\n\
                     \t--no-nni                Disable BME-NNI branch-swap optimization\n\
                     \t--bootstrap <INT>       Bootstrap replicates (default: 0)\n\
                     \t--seed <INT>            Bootstrap PRNG seed (default: 42)\n\
                     \t--root <MODE>           midpoint|none|<taxon> (default: midpoint)\n\
                     \t-t, --threads <INT>     Worker threads (default: 1)\n\
                     \t--ascii                 Print ASCII tree diagram"
                );
                return Ok(());
            }
            "--msa" => {
                i += 1;
                msa_path = Some(PathBuf::from(args.get(i).ok_or("--msa requires a path")?));
            }
            "-o" | "--out" => {
                i += 1;
                out_path = Some(PathBuf::from(args.get(i).ok_or("--out requires a path")?));
            }
            "--dist-out" => {
                i += 1;
                dist_out = Some(PathBuf::from(
                    args.get(i).ok_or("--dist-out requires a path")?,
                ));
            }
            "--stats" => {
                i += 1;
                stats_out = Some(PathBuf::from(args.get(i).ok_or("--stats requires a path")?));
            }
            "--alphabet" => {
                i += 1;
                alphabet = parse_alphabet(args.get(i).ok_or("--alphabet requires a value")?)?;
            }
            "--model" => {
                i += 1;
                model = DistanceModel::parse(args.get(i).ok_or("--model requires a value")?)?;
            }
            "--max-gap" => {
                i += 1;
                max_gap = args
                    .get(i)
                    .ok_or("--max-gap requires a float")?
                    .parse()
                    .map_err(|_| "invalid --max-gap")?;
            }
            "--method" => {
                i += 1;
                method = parse_method(args.get(i).ok_or("--method requires a value")?)?;
            }
            "--no-nni" => use_nni = false,
            "--bootstrap" => {
                i += 1;
                bootstraps = args
                    .get(i)
                    .ok_or("--bootstrap requires an integer")?
                    .parse()
                    .map_err(|_| "invalid --bootstrap")?;
            }
            "--seed" => {
                i += 1;
                seed = args
                    .get(i)
                    .ok_or("--seed requires an integer")?
                    .parse()
                    .map_err(|_| "invalid --seed")?;
            }
            "--root" => {
                i += 1;
                root_mode = parse_root_mode(args.get(i).ok_or("--root requires a value")?);
            }
            "-t" | "--threads" => {
                i += 1;
                threads = args
                    .get(i)
                    .ok_or("--threads requires an integer")?
                    .parse::<usize>()
                    .map_err(|_| "invalid --threads")?
                    .max(1);
            }
            "--ascii" => show_ascii = true,
            other => return Err(format!("unknown option for from-msa: {}", other)),
        }
        i += 1;
    }

    let msa_file = msa_path.ok_or("from-msa requires --msa <FILE>")?;
    let t0 = Instant::now();
    let aln = Alignment::from_fasta(&msa_file, alphabet, max_gap)?;
    let resolved_model = aln.resolve_model(model);
    let dm = aln.distance_matrix(resolved_model, threads);

    let mut tree = Tree::build_distance_tree(&dm, method);
    let mut bme = if use_nni {
        tree.bme_nni_refine(&dm)
    } else {
        let len = tree.pauplin_bme_length(&dm);
        BmeStats {
            initial_length: len,
            final_length: len,
            nni_swaps: 0,
        }
    };

    let ml_stats = if use_nni && resolved_model == DistanceModel::Wag && aln.alphabet == Alphabet::Protein {
        let stats = ml_refine_wag(&mut tree, &aln, threads);
        bme.nni_swaps += stats.nni_swaps;
        Some(stats)
    } else {
        None
    };

    if bootstraps > 0 {
        run_bootstrap(
            &aln,
            &mut tree,
            resolved_model,
            method,
            use_nni,
            bootstraps,
            threads,
            seed,
        )?;
    }

    tree.apply_rooting(&root_mode)?;
    let elapsed_ms = t0.elapsed().as_secs_f64() * 1000.0;

    let alpha_str = match aln.alphabet {
        Alphabet::Dna => "dna",
        _ => "protein",
    };
    if let Some(ref ml) = ml_stats {
        eprintln!(
            "[phylotree-rs] from-msa: taxa={} cols={}/{} alpha={} model={} nni_swaps={} bme={:.4}->{:.4} ml_ll={:.1}->{:.1} ml_swaps={} alpha_cat={:.2} bs={} elapsed={:.1}ms",
            aln.names.len(),
            aln.kept_columns,
            aln.raw_columns,
            alpha_str,
            resolved_model.name(),
            bme.nni_swaps,
            bme.initial_length,
            bme.final_length,
            ml.initial_ll,
            ml.final_ll,
            ml.nni_swaps,
            ml.gamma_alpha,
            bootstraps,
            elapsed_ms
        );
    } else {
        eprintln!(
            "[phylotree-rs] from-msa: taxa={} cols={}/{} alpha={} model={} nni_swaps={} bme={:.4}->{:.4} bs={} elapsed={:.1}ms",
            aln.names.len(),
            aln.kept_columns,
            aln.raw_columns,
            alpha_str,
            resolved_model.name(),
            bme.nni_swaps,
            bme.initial_length,
            bme.final_length,
            bootstraps,
            elapsed_ms
        );
    }

    let extra = format!(
        ",\n  \"alphabet\": \"{}\",\n  \"model\": \"{}\",\n  \"raw_columns\": {},\n  \"kept_columns\": {}",
        alpha_str,
        resolved_model.name(),
        aln.raw_columns,
        aln.kept_columns
    );

    write_tree_outputs(
        &tree,
        &dm,
        out_path.as_deref(),
        dist_out.as_deref(),
        stats_out.as_deref(),
        show_ascii,
        "from-msa",
        method,
        &root_mode,
        &bme,
        bootstraps,
        elapsed_ms,
        &extra,
    )
}

fn cmd_from_genomes(args: &[String]) -> Result<(), String> {
    let mut genome_inputs: Vec<PathBuf> = Vec::new();
    let mut assembly_path: Option<PathBuf> = None;
    let mut bins_tsv_path: Option<PathBuf> = None;
    let mut out_path: Option<PathBuf> = None;
    let mut dist_out: Option<PathBuf> = None;
    let mut stats_out: Option<PathBuf> = None;
    let mut cfg = GenomeConfig::default();
    let mut method = BuildMethod::BioNj;
    let mut use_nni = true;
    let mut root_mode = RootMode::Midpoint;
    let mut show_ascii = false;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => {
                eprintln!(
                    "USAGE: phylotree-rs from-genomes (--genomes <DIR|FILE|LIST>... | --assembly <FA> --bins-tsv <TSV>) [OPTIONS]\n\
                     OPTIONS:\n\
                     \t--genomes <PATH>        Genome FASTA directory, file, or path list (repeatable)\n\
                     \t--assembly <FILE>       Pooled assembly FASTA[.gz] (used with --bins-tsv)\n\
                     \t--bins-tsv <FILE>       Contig-to-bin TSV (used with --assembly)\n\
                     \t-o, --out <FILE>        Output Newick (.nwk) path\n\
                     \t--dist-out <FILE>       Output pairwise distance TSV (Mash nt subs/site <0.15, transitioning to Murphy-10 AAI)\n\
                     \t--stats <FILE>          Output tree_stats.json\n\
                     \t--dna-k <INT>           Canonical DNA k-mer length (default: 21)\n\
                     \t--dna-scale <INT>       DNA FracMinHash scale factor (default: 1000)\n\
                     \t--aa-k <INT>            Reduced-alphabet protein k-mer length (default: 12)\n\
                     \t--aa-scale <INT>        Protein FracMinHash scale factor (default: 25)\n\
                     \t--min-orf-aa <INT>      Min stop-free ORF length in aa (default: 60)\n\
                     \t--method <bionj|nj>     Distance tree algorithm (default: bionj)\n\
                     \t--no-nni                Disable BME-NNI branch-swap optimization\n\
                     \t--root <MODE>           midpoint|none|<taxon> (default: midpoint)\n\
                     \t-t, --threads <INT>     Worker threads (default: 1)\n\
                     \t--ascii                 Print ASCII tree diagram"
                );
                return Ok(());
            }
            "--genomes" => {
                i += 1;
                genome_inputs.push(PathBuf::from(
                    args.get(i).ok_or("--genomes requires a path")?,
                ));
            }
            "--assembly" => {
                i += 1;
                assembly_path = Some(PathBuf::from(
                    args.get(i).ok_or("--assembly requires a path")?,
                ));
            }
            "--bins-tsv" => {
                i += 1;
                bins_tsv_path = Some(PathBuf::from(
                    args.get(i).ok_or("--bins-tsv requires a path")?,
                ));
            }
            "-o" | "--out" => {
                i += 1;
                out_path = Some(PathBuf::from(args.get(i).ok_or("--out requires a path")?));
            }
            "--dist-out" => {
                i += 1;
                dist_out = Some(PathBuf::from(
                    args.get(i).ok_or("--dist-out requires a path")?,
                ));
            }
            "--stats" => {
                i += 1;
                stats_out = Some(PathBuf::from(args.get(i).ok_or("--stats requires a path")?));
            }
            "--dna-k" => {
                i += 1;
                cfg.dna_k = args
                    .get(i)
                    .ok_or("--dna-k requires an integer")?
                    .parse()
                    .map_err(|_| "invalid --dna-k")?;
            }
            "--dna-scale" => {
                i += 1;
                cfg.dna_scale = args
                    .get(i)
                    .ok_or("--dna-scale requires an integer")?
                    .parse()
                    .map_err(|_| "invalid --dna-scale")?;
            }
            "--aa-k" => {
                i += 1;
                cfg.aa_k = args
                    .get(i)
                    .ok_or("--aa-k requires an integer")?
                    .parse()
                    .map_err(|_| "invalid --aa-k")?;
            }
            "--aa-scale" => {
                i += 1;
                cfg.aa_scale = args
                    .get(i)
                    .ok_or("--aa-scale requires an integer")?
                    .parse()
                    .map_err(|_| "invalid --aa-scale")?;
            }
            "--min-orf-aa" => {
                i += 1;
                cfg.min_orf_aa = args
                    .get(i)
                    .ok_or("--min-orf-aa requires an integer")?
                    .parse()
                    .map_err(|_| "invalid --min-orf-aa")?;
            }
            "--method" => {
                i += 1;
                method = parse_method(args.get(i).ok_or("--method requires a value")?)?;
            }
            "--no-nni" => use_nni = false,
            "--root" => {
                i += 1;
                root_mode = parse_root_mode(args.get(i).ok_or("--root requires a value")?);
            }
            "-t" | "--threads" => {
                i += 1;
                cfg.threads = args
                    .get(i)
                    .ok_or("--threads requires an integer")?
                    .parse::<usize>()
                    .map_err(|_| "invalid --threads")?
                    .max(1);
            }
            "--ascii" => show_ascii = true,
            other => return Err(format!("unknown option for from-genomes: {}", other)),
        }
        i += 1;
    }

    let t0 = Instant::now();
    let sketches = if let (Some(asm), Some(bins)) = (assembly_path.as_deref(), bins_tsv_path.as_deref()) {
        sketch_from_assembly_and_bins(asm, bins, &cfg)?
    } else if !genome_inputs.is_empty() {
        let files = collect_genome_files(&genome_inputs)?;
        sketch_genome_files(&files, &cfg)?
    } else {
        return Err("from-genomes requires --genomes <PATH> or (--assembly <FA> --bins-tsv <TSV>)".to_string());
    };

    if sketches.len() < 2 {
        return Err(format!(
            "from-genomes requires at least 2 genomes, found {}",
            sketches.len()
        ));
    }

    let t_sketch_ms = t0.elapsed().as_secs_f64() * 1000.0;
    let total_bp: u64 = sketches.iter().map(|s| s.bp).sum();
    let total_dna_hashes: usize = sketches.iter().map(|s| s.dna_hashes.len()).sum();
    let total_aa_hashes: usize = sketches.iter().map(|s| s.aa_hashes.len()).sum();

    let dm = pairwise_genome_distances(&sketches, &cfg);
    let t_dist_ms = t0.elapsed().as_secs_f64() * 1000.0 - t_sketch_ms;

    let mut tree = Tree::build_distance_tree(&dm, method);
    let bme = if use_nni {
        tree.bme_nni_refine(&dm)
    } else {
        let len = tree.pauplin_bme_length(&dm);
        BmeStats {
            initial_length: len,
            final_length: len,
            nni_swaps: 0,
        }
    };
    tree.apply_rooting(&root_mode)?;
    let elapsed_ms = t0.elapsed().as_secs_f64() * 1000.0;

    eprintln!(
        "[phylotree-rs] from-genomes: genomes={} total_mb={:.2} dna_hashes={} aa_hashes={} nni_swaps={} bme={:.4}->{:.4} sketch={:.1}ms dist={:.1}ms total={:.1}ms",
        sketches.len(),
        total_bp as f64 / 1e6,
        total_dna_hashes,
        total_aa_hashes,
        bme.nni_swaps,
        bme.initial_length,
        bme.final_length,
        t_sketch_ms,
        t_dist_ms,
        elapsed_ms
    );

    let extra = format!(
        ",\n  \"total_bp\": {},\n  \"dna_k\": {},\n  \"dna_scale\": {},\n  \"aa_k\": {},\n  \"aa_scale\": {},\n  \"min_orf_aa\": {},\n  \"total_dna_hashes\": {},\n  \"total_aa_hashes\": {},\n  \"sketch_ms\": {:.3},\n  \"dist_ms\": {:.3}",
        total_bp,
        cfg.dna_k,
        cfg.dna_scale,
        cfg.aa_k,
        cfg.aa_scale,
        cfg.min_orf_aa,
        total_dna_hashes,
        total_aa_hashes,
        t_sketch_ms,
        t_dist_ms
    );

    write_tree_outputs(
        &tree,
        &dm,
        out_path.as_deref(),
        dist_out.as_deref(),
        stats_out.as_deref(),
        show_ascii,
        "from-genomes",
        method,
        &root_mode,
        &bme,
        0,
        elapsed_ms,
        &extra,
    )
}

fn cmd_from_dist(args: &[String]) -> Result<(), String> {
    let mut dist_path: Option<PathBuf> = None;
    let mut out_path: Option<PathBuf> = None;
    let mut dist_out: Option<PathBuf> = None;
    let mut stats_out: Option<PathBuf> = None;
    let mut method = BuildMethod::BioNj;
    let mut use_nni = true;
    let mut root_mode = RootMode::Midpoint;
    let mut show_ascii = false;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => {
                eprintln!(
                    "USAGE: phylotree-rs from-dist --dist <PHYLIP_OR_TSV> [OPTIONS]\n\
                     OPTIONS:\n\
                     \t--dist <FILE>           PHYLIP, square TSV, 3-col TSV, or sketch-rs dist TSV\n\
                     \t-o, --out <FILE>        Output Newick (.nwk) path\n\
                     \t--dist-out <FILE>       Output normalized square TSV matrix\n\
                     \t--stats <FILE>          Output tree_stats.json\n\
                     \t--method <bionj|nj>     Distance tree algorithm (default: bionj)\n\
                     \t--no-nni                Disable BME-NNI branch-swap optimization\n\
                     \t--root <MODE>           midpoint|none|<taxon> (default: midpoint)\n\
                     \t--ascii                 Print ASCII tree diagram"
                );
                return Ok(());
            }
            "--dist" => {
                i += 1;
                dist_path = Some(PathBuf::from(args.get(i).ok_or("--dist requires a path")?));
            }
            "-o" | "--out" => {
                i += 1;
                out_path = Some(PathBuf::from(args.get(i).ok_or("--out requires a path")?));
            }
            "--dist-out" => {
                i += 1;
                dist_out = Some(PathBuf::from(
                    args.get(i).ok_or("--dist-out requires a path")?,
                ));
            }
            "--stats" => {
                i += 1;
                stats_out = Some(PathBuf::from(args.get(i).ok_or("--stats requires a path")?));
            }
            "--method" => {
                i += 1;
                method = parse_method(args.get(i).ok_or("--method requires a value")?)?;
            }
            "--no-nni" => use_nni = false,
            "--root" => {
                i += 1;
                root_mode = parse_root_mode(args.get(i).ok_or("--root requires a value")?);
            }
            "--ascii" => show_ascii = true,
            other => return Err(format!("unknown option for from-dist: {}", other)),
        }
        i += 1;
    }

    let path = dist_path.ok_or("from-dist requires --dist <FILE>")?;
    let t0 = Instant::now();
    let dm = DistanceMatrix::read_auto(&path)?;
    let mut tree = Tree::build_distance_tree(&dm, method);
    let bme = if use_nni {
        tree.bme_nni_refine(&dm)
    } else {
        let len = tree.pauplin_bme_length(&dm);
        BmeStats {
            initial_length: len,
            final_length: len,
            nni_swaps: 0,
        }
    };
    tree.apply_rooting(&root_mode)?;
    let elapsed_ms = t0.elapsed().as_secs_f64() * 1000.0;

    eprintln!(
        "[phylotree-rs] from-dist: taxa={} nni_swaps={} bme={:.4}->{:.4} elapsed={:.1}ms",
        dm.n(),
        bme.nni_swaps,
        bme.initial_length,
        bme.final_length,
        elapsed_ms
    );

    write_tree_outputs(
        &tree,
        &dm,
        out_path.as_deref(),
        dist_out.as_deref(),
        stats_out.as_deref(),
        show_ascii,
        "from-dist",
        method,
        &root_mode,
        &bme,
        0,
        elapsed_ms,
        "",
    )
}

fn cmd_rf_dist(args: &[String]) -> Result<(), String> {
    let mut positional: Vec<PathBuf> = Vec::new();
    let mut out_path: Option<PathBuf> = None;
    let mut as_json = false;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => {
                eprintln!(
                    "USAGE: phylotree-rs rf-dist <tree1.nwk> <tree2.nwk> [--json] [-o <FILE>]\n\
                     OPTIONS:\n\
                     \t--tree1 <FILE>     First Newick tree file\n\
                     \t--tree2 <FILE>     Second Newick tree file\n\
                     \t--json             Emit JSON output\n\
                     \t-o, --out <FILE>   Write output to file"
                );
                return Ok(());
            }
            "--tree1" | "--tree2" => {
                i += 1;
                positional.push(PathBuf::from(args.get(i).ok_or("missing tree path")?));
            }
            "--json" => as_json = true,
            "-o" | "--out" => {
                i += 1;
                out_path = Some(PathBuf::from(args.get(i).ok_or("--out requires a path")?));
            }
            other if !other.starts_with('-') => positional.push(PathBuf::from(other)),
            other => return Err(format!("unknown option for rf-dist: {}", other)),
        }
        i += 1;
    }

    if positional.len() != 2 {
        return Err("rf-dist requires exactly two Newick tree files".to_string());
    }

    let s1 = fs::read_to_string(&positional[0])
        .map_err(|e| format!("failed to read {}: {}", positional[0].display(), e))?;
    let s2 = fs::read_to_string(&positional[1])
        .map_err(|e| format!("failed to read {}: {}", positional[1].display(), e))?;

    let t1 = parse_newick(&s1)?;
    let t2 = parse_newick(&s2)?;
    let res = robinson_foulds(&t1, &t2)?;

    let text = if as_json {
        format!(
            "{{\n\
             \x20 \"n_taxa\": {},\n\
             \x20 \"splits_tree1\": {},\n\
             \x20 \"splits_tree2\": {},\n\
             \x20 \"shared_splits\": {},\n\
             \x20 \"rf_distance\": {},\n\
             \x20 \"max_rf\": {},\n\
             \x20 \"normalized_rf\": {:.6},\n\
             \x20 \"weighted_rf\": {:.8},\n\
             \x20 \"shared_branch_mae\": {:.8}\n\
             }}\n",
            res.n_taxa,
            res.splits_t1,
            res.splits_t2,
            res.shared_splits,
            res.rf_distance,
            res.max_rf,
            res.normalized_rf,
            res.weighted_rf,
            res.shared_branch_mae
        )
    } else {
        format!(
            "n_taxa\t{}\nsplits_tree1\t{}\nsplits_tree2\t{}\nshared_splits\t{}\nrf_distance\t{}\nmax_rf\t{}\nnormalized_rf\t{:.6}\nweighted_rf\t{:.8}\nshared_branch_mae\t{:.8}\n",
            res.n_taxa,
            res.splits_t1,
            res.splits_t2,
            res.shared_splits,
            res.rf_distance,
            res.max_rf,
            res.normalized_rf,
            res.weighted_rf,
            res.shared_branch_mae
        )
    };

    if let Some(p) = out_path {
        fs::write(&p, &text).map_err(|e| format!("failed to write {}: {}", p.display(), e))?;
    } else {
        print!("{}", text);
    }
    Ok(())
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 2 {
        print_usage();
        process::exit(1);
    }
    let res = match args[1].as_str() {
        "-h" | "--help" | "help" => {
            print_usage();
            Ok(())
        }
        "-V" | "--version" => {
            println!("phylotree-rs {}", env!("CARGO_PKG_VERSION"));
            Ok(())
        }
        "from-msa" => cmd_from_msa(&args[2..]),
        "from-genomes" => cmd_from_genomes(&args[2..]),
        "from-dist" => cmd_from_dist(&args[2..]),
        "rf-dist" => cmd_rf_dist(&args[2..]),
        other => Err(format!("unknown subcommand '{}'", other)),
    };

    if let Err(e) = res {
        eprintln!("[ERROR] {}", e);
        process::exit(1);
    }
}
