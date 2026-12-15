//! `bgc-defense-rs` — Zero-dependency pure-Rust syntenic gene-cluster and prokaryotic system finder
//! covering DefenseFinder, MacSyFinder (TXSScan + CONJScan), and antiSMASH BGC detection.

mod engine;
mod io;
mod model;
mod msf_xml;
mod output;
mod rules;

use std::env;
use std::path::{Path, PathBuf};
use std::process;
use std::time::Instant;

use engine::scan_dataset;
use io::{validate_io_paths, FxHashSet};
use model::{
    load_bakta_tsv, load_bins_tsv, load_circular_list, load_gff3, load_hmmer_tblout, load_pfam_tsv,
    GenomeDataset,
};
use msf_xml::load_macsyfinder_models;
use output::write_all_outputs;
use rules::{builtin_rules, load_custom_rules_tsv, SystemDomain, SystemRule};

const VERSION: &str = "0.1.0";

struct CliConfig {
    gff: Option<PathBuf>,
    bakta: Option<PathBuf>,
    hmms: Vec<PathBuf>,
    pfams: Vec<PathBuf>,
    rules_arg: String,
    rules_explicit: bool,
    extra_rules: Option<PathBuf>,
    models_dirs: Vec<PathBuf>,
    include_antidefense: bool,
    circular_list: Option<PathBuf>,
    circular_all: bool,
    bins: Option<PathBuf>,
    outdir: PathBuf,
    run_defense: bool,
    run_macsy: bool,
    run_bgc: bool,
    threads: usize,
    max_evalue: f64,
    max_evalue_explicit: bool,
    min_score: f64,
    min_profile_cov: f64,
    min_profile_cov_explicit: bool,
    list_rules: bool,
}

impl Default for CliConfig {
    fn default() -> Self {
        Self {
            gff: None,
            bakta: None,
            hmms: Vec::new(),
            pfams: Vec::new(),
            rules_arg: "builtin".to_string(),
            rules_explicit: false,
            extra_rules: None,
            models_dirs: Vec::new(),
            include_antidefense: false,
            circular_list: None,
            circular_all: false,
            bins: None,
            outdir: PathBuf::from("bgc_defense_out"),
            run_defense: true,
            run_macsy: true,
            run_bgc: true,
            threads: 1,
            max_evalue: 1e-5,
            max_evalue_explicit: false,
            min_score: 0.0,
            min_profile_cov: 0.5,
            min_profile_cov_explicit: false,
            list_rules: false,
        }
    }
}

fn print_help() {
    eprintln!(
        "bgc-defense-rs {} — Zero-dependency Rust syntenic DefenseFinder + MacSyFinder + antiSMASH BGC finder\n\
         \n\
         USAGE:\n\
           bgc-defense-rs --gff <annotation.gff3> [OPTIONS]\n\
         \n\
         INPUT OPTIONS:\n\
           --gff <path>             GFF3 annotation file (plain or .gz)\n\
           --bakta <path>           Bakta annotation.tsv (enriches GFF3 or standalone; plain or .gz)\n\
           --hmm <path>             HMMER3 --tblout or --domtblout (repeatable; plain or .gz)\n\
           --pfam <path>            PFAM TSV (gene_id\\tpfam_acc[\\tscore\\tevalue]; repeatable)\n\
           --circular-list <path>   File listing circular contig IDs (one per line)\n\
           --circular               Treat all contigs as circular\n\
           --bins <path>            Contig-to-bin TSV (contig\\tbin_id) for per-MAG rollup\n\
         \n\
         RULE & SCAN OPTIONS:\n\
           --modes <list>           Comma-separated modes: all, defense, macsy, bgc [default: all]\n\
           --rules <builtin|path>   Built-in rules or custom rule TSV [default: builtin]\n\
           --extra-rules <path>     Additional custom rule TSV merged with --rules\n\
           --models <dir>           MacSyFinder v2 / DefenseFinder / CasFinder XML models dir (repeatable)\n\
           --antidefense            Include Anti-DefenseFinder (ADF) XML models when loading --models\n\
           --max-evalue <float>     Max HMMER/PFAM E-value [default: 1e-5; per-model when --models used]\n\
           --min-score <float>      Min HMMER bitscore [default: 0.0]\n\
           --min-profile-cov <flt>  Min HMMER domtblout profile coverage [default: 0.5]\n\
           --threads <int>          Worker threads [default: 1]\n\
           --outdir <dir>           Output directory [default: bgc_defense_out]\n\
           --list-rules             Print loaded rule catalog and exit\n\
           -V, --version            Print version\n\
           -h, --help               Print this help",
        VERSION
    );
}

fn parse_args(args: &[String]) -> Result<CliConfig, String> {
    let mut cfg = CliConfig::default();
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => {
                print_help();
                process::exit(0);
            }
            "-V" | "--version" => {
                println!("bgc-defense-rs {}", VERSION);
                process::exit(0);
            }
            "--list-rules" => cfg.list_rules = true,
            "--circular" => cfg.circular_all = true,
            "--gff" => {
                i += 1;
                cfg.gff = Some(PathBuf::from(args.get(i).ok_or("--gff requires a path")?));
            }
            "--bakta" => {
                i += 1;
                cfg.bakta = Some(PathBuf::from(args.get(i).ok_or("--bakta requires a path")?));
            }
            "--hmm" => {
                i += 1;
                let v = args.get(i).ok_or("--hmm requires a path")?;
                for part in v.split(',') {
                    if !part.is_empty() {
                        cfg.hmms.push(PathBuf::from(part));
                    }
                }
            }
            "--pfam" => {
                i += 1;
                let v = args.get(i).ok_or("--pfam requires a path")?;
                for part in v.split(',') {
                    if !part.is_empty() {
                        cfg.pfams.push(PathBuf::from(part));
                    }
                }
            }
            "--rules" => {
                i += 1;
                cfg.rules_arg = args.get(i).ok_or("--rules requires builtin or a path")?.clone();
                cfg.rules_explicit = true;
            }
            "--extra-rules" => {
                i += 1;
                cfg.extra_rules = Some(PathBuf::from(args.get(i).ok_or("--extra-rules requires a path")?));
            }
            "--models" | "--models-dir" => {
                i += 1;
                let v = args.get(i).ok_or("--models requires a directory path")?;
                for part in v.split(',') {
                    if !part.is_empty() {
                        cfg.models_dirs.push(PathBuf::from(part));
                    }
                }
            }
            "--antidefense" | "--antidefensefinder" => {
                cfg.include_antidefense = true;
            }
            "--circular-list" => {
                i += 1;
                cfg.circular_list = Some(PathBuf::from(args.get(i).ok_or("--circular-list requires a path")?));
            }
            "--bins" => {
                i += 1;
                cfg.bins = Some(PathBuf::from(args.get(i).ok_or("--bins requires a path")?));
            }
            "--outdir" | "-o" => {
                i += 1;
                cfg.outdir = PathBuf::from(args.get(i).ok_or("--outdir requires a directory")?);
            }
            "--modes" | "--mode" => {
                i += 1;
                let v = args.get(i).ok_or("--modes requires a value")?;
                cfg.run_defense = false;
                cfg.run_macsy = false;
                cfg.run_bgc = false;
                for m in v.split(',') {
                    match m.trim().to_ascii_lowercase().as_str() {
                        "all" => {
                            cfg.run_defense = true;
                            cfg.run_macsy = true;
                            cfg.run_bgc = true;
                        }
                        "defense" | "defensefinder" => cfg.run_defense = true,
                        "macsy" | "macsyfinder" => cfg.run_macsy = true,
                        "bgc" | "antismash" => cfg.run_bgc = true,
                        other => return Err(format!("unknown mode: {}", other)),
                    }
                }
            }
            "--threads" | "-t" => {
                i += 1;
                cfg.threads = args
                    .get(i)
                    .ok_or("--threads requires an integer")?
                    .parse::<usize>()
                    .map_err(|_| "invalid --threads value")?
                    .max(1);
            }
            "--max-evalue" => {
                i += 1;
                let v = args
                    .get(i)
                    .ok_or("--max-evalue requires a float")?
                    .parse::<f64>()
                    .map_err(|_| "invalid --max-evalue value")?;
                if !v.is_finite() || v < 0.0 {
                    return Err("--max-evalue must be a finite number >= 0.0".to_string());
                }
                cfg.max_evalue = v;
                cfg.max_evalue_explicit = true;
            }
            "--min-score" => {
                i += 1;
                let v = args
                    .get(i)
                    .ok_or("--min-score requires a float")?
                    .parse::<f64>()
                    .map_err(|_| "invalid --min-score value")?;
                if !v.is_finite() {
                    return Err("--min-score must be a finite number".to_string());
                }
                cfg.min_score = v;
            }
            "--min-profile-cov" | "--coverage-profile" => {
                i += 1;
                let v = args
                    .get(i)
                    .ok_or("--min-profile-cov requires a float")?
                    .parse::<f64>()
                    .map_err(|_| "invalid --min-profile-cov value")?;
                if !v.is_finite() || !(0.0..=1.0).contains(&v) {
                    return Err("--min-profile-cov must be a finite number in [0.0, 1.0]".to_string());
                }
                cfg.min_profile_cov = v;
                cfg.min_profile_cov_explicit = true;
            }
            other => return Err(format!("unknown argument: {}", other)),
        }
        i += 1;
    }
    Ok(cfg)
}

fn load_rules(cfg: &CliConfig) -> Result<Vec<SystemRule>, String> {
    let mut xml_rules: Vec<SystemRule> = Vec::new();
    for dir in &cfg.models_dirs {
        let loaded = load_macsyfinder_models(dir, cfg.include_antidefense)
            .map_err(|e| format!("failed to load models from '{}': {}", dir.display(), e))?;
        xml_rules.extend(loaded);
    }

    let mut rules = if cfg.models_dirs.is_empty() || cfg.rules_explicit {
        if cfg.rules_arg.eq_ignore_ascii_case("builtin") {
            builtin_rules()
        } else {
            load_custom_rules_tsv(&cfg.rules_arg)
                .map_err(|e| format!("failed to load rules '{}': {}", cfg.rules_arg, e))?
        }
    } else {
        // When --models is provided without explicit --rules, replace built-in rules
        // for any domain covered by the XML models while keeping built-in rules for other domains.
        let has_xml_def = xml_rules.iter().any(|r| r.domain == SystemDomain::Defense);
        let has_xml_msf = xml_rules.iter().any(|r| r.domain == SystemDomain::MacSy);
        builtin_rules()
            .into_iter()
            .filter(|r| match r.domain {
                SystemDomain::Defense => !has_xml_def,
                SystemDomain::MacSy => !has_xml_msf,
                SystemDomain::Bgc => true,
            })
            .collect()
    };

    rules.extend(xml_rules);

    if let Some(ref extra) = cfg.extra_rules {
        let more = load_custom_rules_tsv(extra)
            .map_err(|e| format!("failed to load extra rules '{}': {}", extra.display(), e))?;
        rules.extend(more);
    }
    Ok(rules)
}

fn validate_planned_paths(cfg: &CliConfig) -> Result<(), String> {
    let mut input_bufs: Vec<PathBuf> = Vec::new();
    if let Some(ref p) = cfg.gff {
        input_bufs.push(p.clone());
    }
    if let Some(ref p) = cfg.bakta {
        input_bufs.push(p.clone());
    }
    for p in &cfg.hmms {
        input_bufs.push(p.clone());
    }
    for p in &cfg.pfams {
        input_bufs.push(p.clone());
    }
    if !cfg.rules_arg.eq_ignore_ascii_case("builtin") {
        input_bufs.push(PathBuf::from(&cfg.rules_arg));
    }
    if let Some(ref p) = cfg.extra_rules {
        input_bufs.push(p.clone());
    }
    if let Some(ref p) = cfg.circular_list {
        input_bufs.push(p.clone());
    }
    if let Some(ref p) = cfg.bins {
        input_bufs.push(p.clone());
    }

    let mut output_bufs: Vec<PathBuf> = Vec::new();
    if cfg.run_defense {
        output_bufs.push(cfg.outdir.join("defense_systems.tsv"));
        output_bufs.push(cfg.outdir.join("defense_genes.tsv"));
    }
    if cfg.run_macsy {
        output_bufs.push(cfg.outdir.join("macsy_systems.tsv"));
        output_bufs.push(cfg.outdir.join("macsy_summary.tsv"));
    }
    if cfg.run_bgc {
        output_bufs.push(cfg.outdir.join("bgc_regions.tsv"));
        output_bufs.push(cfg.outdir.join("bgc_regions.gff3"));
        output_bufs.push(cfg.outdir.join("bgc_regions.gbk"));
    }
    if cfg.bins.is_some() {
        output_bufs.push(cfg.outdir.join("mag_systems_detail.tsv"));
        output_bufs.push(cfg.outdir.join("mag_summary.tsv"));
    }

    let inputs: Vec<&Path> = input_bufs.iter().map(|p| p.as_path()).collect();
    let outputs: Vec<&Path> = output_bufs.iter().map(|p| p.as_path()).collect();
    validate_io_paths(&inputs, &outputs).map_err(|e| e.to_string())
}

fn run(cfg: CliConfig) -> Result<(), String> {
    let t0 = Instant::now();
    let rules = load_rules(&cfg)?;

    if cfg.list_rules {
        println!("domain\tsystem_type\tsubtype\tactivity\tmin_mandatory\tmin_genes\tmax_space\tslots");
        for r in &rules {
            let slot_names: Vec<String> = r
                .slots
                .iter()
                .map(|s| format!("{}({})", s.name, s.role.as_str()))
                .collect();
            println!(
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                r.domain.as_str(),
                r.system_type,
                r.subtype,
                r.activity,
                r.min_mandatory_genes_required,
                r.min_genes_required,
                r.inter_gene_max_space,
                slot_names.join(",")
            );
        }
        return Ok(());
    }

    if cfg.gff.is_none() && cfg.bakta.is_none() {
        return Err("provide at least --gff <annotation.gff3> or --bakta <annotation.tsv>".to_string());
    }

    validate_planned_paths(&cfg)?;

    let mut dataset = GenomeDataset::default();
    if let Some(ref gff) = cfg.gff {
        load_gff3(gff, &mut dataset)
            .map_err(|e| format!("failed to load GFF3 '{}': {}", gff.display(), e))?;
    }
    if let Some(ref bakta) = cfg.bakta {
        load_bakta_tsv(bakta, &mut dataset)
            .map_err(|e| format!("failed to load Bakta TSV '{}': {}", bakta.display(), e))?;
    }

    let circular_set = if let Some(ref circ) = cfg.circular_list {
        load_circular_list(circ)
            .map_err(|e| format!("failed to load circular list '{}': {}", circ.display(), e))?
    } else {
        FxHashSet::default()
    };

    dataset.finalize(cfg.circular_all, &circular_set);

    let load_max_evalue = if cfg.max_evalue_explicit || cfg.models_dirs.is_empty() {
        cfg.max_evalue
    } else {
        rules
            .iter()
            .filter_map(|r| r.max_evalue)
            .fold(cfg.max_evalue, f64::max)
    };
    let load_min_profile_cov = if cfg.min_profile_cov_explicit || cfg.models_dirs.is_empty() {
        cfg.min_profile_cov
    } else {
        rules
            .iter()
            .filter_map(|r| r.min_profile_cov)
            .fold(cfg.min_profile_cov, f64::min)
    };

    let mut hmm_hits = 0usize;
    for hmm in &cfg.hmms {
        hmm_hits += load_hmmer_tblout(
            hmm,
            &mut dataset,
            load_max_evalue,
            cfg.min_score,
            load_min_profile_cov,
        )
            .map_err(|e| format!("failed to load HMMER '{}': {}", hmm.display(), e))?;
    }
    let mut pfam_hits = 0usize;
    for pf in &cfg.pfams {
        pfam_hits += load_pfam_tsv(pf, &mut dataset, cfg.max_evalue)
            .map_err(|e| format!("failed to load PFAM '{}': {}", pf.display(), e))?;
    }

    let bins = if let Some(ref bp) = cfg.bins {
        Some(
            load_bins_tsv(bp)
                .map_err(|e| format!("failed to load bins '{}': {}", bp.display(), e))?,
        )
    } else {
        None
    };

    let t_load = t0.elapsed();
    let results = scan_dataset(
        &dataset,
        &rules,
        cfg.run_defense,
        cfg.run_macsy,
        cfg.run_bgc,
        cfg.threads,
    );
    let t_scan = t0.elapsed();

    write_all_outputs(
        &cfg.outdir,
        &dataset,
        bins.as_ref(),
        &results,
        cfg.run_defense,
        cfg.run_macsy,
        cfg.run_bgc,
    )
    .map_err(|e| format!("failed to write outputs to '{}': {}", cfg.outdir.display(), e))?;

    let t_total = t0.elapsed();
    let n_def_rules = rules.iter().filter(|r| r.domain == SystemDomain::Defense).count();
    let n_msf_rules = rules.iter().filter(|r| r.domain == SystemDomain::MacSy).count();
    let n_bgc_rules = rules.iter().filter(|r| r.domain == SystemDomain::Bgc).count();

    eprintln!(
        "[bgc-defense-rs] contigs={} cds={} hmm_hits={} pfam_hits={} rules={}/{}/{} threads={}",
        dataset.contigs.len(),
        dataset.total_genes(),
        hmm_hits,
        pfam_hits,
        n_def_rules,
        n_msf_rules,
        n_bgc_rules,
        cfg.threads
    );
    eprintln!(
        "[bgc-defense-rs] detected: defense={} macsy={} bgc_regions={} | load={:.1}ms scan={:.1}ms total={:.1}ms",
        results.defense_systems.len(),
        results.macsy_systems.len(),
        results.bgc_regions.len(),
        t_load.as_secs_f64() * 1000.0,
        (t_scan - t_load).as_secs_f64() * 1000.0,
        t_total.as_secs_f64() * 1000.0
    );

    Ok(())
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let cfg = match parse_args(&args) {
        Ok(c) => c,
        Err(e) => {
            eprintln!("error: {}", e);
            process::exit(2);
        }
    };
    if let Err(e) = run(cfg) {
        eprintln!("error: {}", e);
        process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::{Contig, Gene};
    use crate::rules::{GeneMatcher, GeneRole, RuleGeneSlot, SpaceMode};

    fn make_gene(
        idx: usize,
        _contig: &str,
        id: &str,
        start: u64,
        end: u64,
        sym: &str,
        prod: &str,
        pfams: &[&str],
    ) -> Gene {
        Gene {
            idx,
            id: id.to_string(),
            start,
            end,
            strand: 1,
            gene_symbol: sym.to_string(),
            gene_symbol_lc: sym.to_ascii_lowercase(),
            product: prod.to_string(),
            product_lc: prod.to_ascii_lowercase(),
            pfams: pfams.iter().map(|s| s.to_ascii_uppercase()).collect(),
            hmms: Vec::new(),
        }
    }

    fn dataset_from_genes(contig_name: &str, length: u64, circular: bool, genes: Vec<Gene>) -> GenomeDataset {
        let mut ds = GenomeDataset::default();
        ds.contig_index.insert(contig_name.to_string(), 0);
        ds.contigs.push(Contig {
            name: contig_name.to_string(),
            length,
            circular,
            genes,
        });
        ds.finalize(circular, &FxHashSet::default());
        ds
    }

    fn filler_gene(idx: usize, contig: &str) -> Gene {
        let s = (idx as u64) * 1200 + 100;
        make_gene(idx, contig, &format!("G_{:03}", idx), s, s + 900, "", "hypothetical protein", &[])
    }

    #[test]
    fn test_syntenic_gap_enforcement() {
        let rules = builtin_rules();
        // TA_VapBC has inter_gene_max_space = 2.
        // Gap == 2 intervening genes -> MUST detect.
        let mut genes_ok = vec![
            make_gene(0, "c1", "G0", 100, 500, "vapC", "Ribonuclease VapC", &["PF01850"]),
            filler_gene(1, "c1"),
            filler_gene(2, "c1"),
            make_gene(3, "c1", "G3", 3700, 4100, "vapB", "Antitoxin VapB", &["PF09957"]),
        ];
        let ds_ok = dataset_from_genes("c1", 6000, false, genes_ok.drain(..).collect());
        let res_ok = scan_dataset(&ds_ok, &rules, true, false, false, 1);
        assert_eq!(res_ok.defense_systems.len(), 1);
        assert_eq!(res_ok.defense_systems[0].subtype, "TA_VapBC");

        // Gap == 3 intervening genes -> MUST NOT detect.
        let genes_far = vec![
            make_gene(0, "c1", "G0", 100, 500, "vapC", "Ribonuclease VapC", &["PF01850"]),
            filler_gene(1, "c1"),
            filler_gene(2, "c1"),
            filler_gene(3, "c1"),
            make_gene(4, "c1", "G4", 4900, 5300, "vapB", "Antitoxin VapB", &["PF09957"]),
        ];
        let ds_far = dataset_from_genes("c1", 7000, false, genes_far);
        let res_far = scan_dataset(&ds_far, &rules, true, false, false, 1);
        assert!(res_far.defense_systems.is_empty());
    }

    #[test]
    fn test_forbidden_gene_rejection() {
        let rules = builtin_rules();
        // T3SS core genes with a forbidden Flagellum gene (`motA`) adjacent -> T3SS rejected!
        let genes_with_forb = vec![
            make_gene(0, "c1", "G0", 100, 1000, "hrcV", "Type III secretion HrcV", &["PF00771"]),
            make_gene(1, "c1", "G1", 1100, 2000, "hrcR", "Type III secretion HrcR", &["PF00813"]),
            make_gene(2, "c1", "G2", 2100, 3000, "hrcU", "Type III secretion HrcU", &["PF01312"]),
            make_gene(3, "c1", "G3", 3100, 4000, "motA", "Flagellar motor protein MotA", &[]),
        ];
        let ds_forb = dataset_from_genes("c1", 5000, false, genes_with_forb);
        let res_forb = scan_dataset(&ds_forb, &rules, false, true, false, 1);
        assert!(
            !res_forb.macsy_systems.iter().any(|s| s.system_type == "T3SS"),
            "T3SS must be rejected when forbidden flagellar motor gene is present"
        );

        // Removing the forbidden gene allows clean T3SS detection.
        let genes_clean = vec![
            make_gene(0, "c1", "G0", 100, 1000, "hrcV", "Type III secretion HrcV", &["PF00771"]),
            make_gene(1, "c1", "G1", 1100, 2000, "hrcR", "Type III secretion HrcR", &["PF00813"]),
            make_gene(2, "c1", "G2", 2100, 3000, "hrcU", "Type III secretion HrcU", &["PF01312"]),
        ];
        let ds_clean = dataset_from_genes("c1", 5000, false, genes_clean);
        let res_clean = scan_dataset(&ds_clean, &rules, false, true, false, 1);
        assert_eq!(res_clean.macsy_systems.len(), 1);
        assert_eq!(res_clean.macsy_systems[0].system_type, "T3SS");
    }

    #[test]
    fn test_mandatory_and_accessory_thresholds() {
        let rules = builtin_rules();
        // CRISPR-Cas Type I requires mandatory Cas3 + min_genes=2.
        // Only Cas3 alone -> below min_genes=2 -> not detected.
        let ds_only_mand = dataset_from_genes(
            "c1",
            4000,
            false,
            vec![make_gene(0, "c1", "G0", 100, 1500, "cas3", "CRISPR-associated helicase Cas3", &[])],
        );
        let res1 = scan_dataset(&ds_only_mand, &rules, true, false, false, 1);
        assert!(res1.defense_systems.is_empty());

        // Only accessory genes Cas5 + Cas7 (no Cas3, no Cas1) -> missing mandatory -> not detected.
        let ds_only_acc = dataset_from_genes(
            "c1",
            4000,
            false,
            vec![
                make_gene(0, "c1", "G0", 100, 900, "cas5", "CRISPR-associated protein Cas5", &["PF09704"]),
                make_gene(1, "c1", "G1", 1000, 1900, "cas7", "CRISPR-associated protein Cas7", &["PF05107"]),
            ],
        );
        let res2 = scan_dataset(&ds_only_acc, &rules, true, false, false, 1);
        assert!(res2.defense_systems.is_empty());

        // Mandatory Cas3 + accessory Cas7 -> satisfies min_mandatory=1 and min_genes=2 -> detected!
        let ds_ok = dataset_from_genes(
            "c1",
            4000,
            false,
            vec![
                make_gene(0, "c1", "G0", 100, 1500, "cas3", "CRISPR-associated helicase Cas3", &[]),
                make_gene(1, "c1", "G1", 1600, 2400, "cas7", "CRISPR-associated protein Cas7", &["PF05107"]),
            ],
        );
        let res3 = scan_dataset(&ds_ok, &rules, true, false, false, 1);
        assert_eq!(res3.defense_systems.len(), 1);
        assert_eq!(res3.defense_systems[0].subtype, "CAS_Class1-Subtype-I");
    }

    #[test]
    fn test_circular_contig_wrap_around() {
        let rules = builtin_rules();
        // Place HsdR at end of 15-gene plasmid (idx 14) and HsdM at start (idx 0), separated linearly by 13 filler genes.
        let mut genes: Vec<Gene> = (0..15).map(|i| filler_gene(i, "plasmid1")).collect();
        genes[0] = make_gene(0, "plasmid1", "G00", 100, 1000, "hsdM", "Type I restriction-modification subunit M", &["PF02384"]);
        genes[14] = make_gene(14, "plasmid1", "G14", 17000, 18500, "hsdR", "Type I restriction-modification subunit R", &["PF04313"]);

        // Linear contig: too far apart (13 genes > 5) -> NOT detected.
        let ds_lin = dataset_from_genes("plasmid1", 19000, false, genes.clone());
        let res_lin = scan_dataset(&ds_lin, &rules, true, false, false, 1);
        assert!(res_lin.defense_systems.is_empty());

        // Circular contig: wrap-around gap is 0 genes -> DETECTED with is_wrapped=true!
        let ds_circ = dataset_from_genes("plasmid1", 19000, true, genes);
        let res_circ = scan_dataset(&ds_circ, &rules, true, false, false, 1);
        assert_eq!(res_circ.defense_systems.len(), 1);
        assert_eq!(res_circ.defense_systems[0].subtype, "RM_Type_I");
        assert!(res_circ.defense_systems[0].is_wrapped);
        assert_eq!(res_circ.defense_systems[0].sys_beg, "G14");
        assert_eq!(res_circ.defense_systems[0].sys_end, "G00");
    }

    #[test]
    fn test_overlapping_rule_arbitration_and_hybrid_bgc() {
        // Custom competing Defense rules sharing gene G1: RuleB has higher score/completeness and must win!
        let rule_a = SystemRule {
            domain: SystemDomain::Defense,
            system_type: "Comp".to_string(),
            subtype: "Comp_Weak".to_string(),
            activity: "Defense".to_string(),
            min_mandatory_genes_required: 1,
            min_genes_required: 1,
            inter_gene_max_space: 3,
            max_bp_space: None,
            space_mode: SpaceMode::GeneSteps,
            flank_bp: 0,
            max_nb_genes: None,
            arbitration_group: String::new(),
            max_evalue: None,
            min_profile_cov: None,
            single_slot_per_gene: false,
            slots: vec![RuleGeneSlot {
                name: "S1".to_string(),
                role: GeneRole::Mandatory,
                weight: 1.0,
                inter_gene_max_space: None,
                multi_model: false,
                matcher: GeneMatcher {
                    symbols: vec!["x1".to_string()],
                    ..Default::default()
                },
            }],
        };
        let rule_b = SystemRule {
            domain: SystemDomain::Defense,
            system_type: "Comp".to_string(),
            subtype: "Comp_Strong".to_string(),
            activity: "Defense".to_string(),
            min_mandatory_genes_required: 2,
            min_genes_required: 2,
            inter_gene_max_space: 3,
            max_bp_space: None,
            space_mode: SpaceMode::GeneSteps,
            flank_bp: 0,
            max_nb_genes: None,
            arbitration_group: String::new(),
            max_evalue: None,
            min_profile_cov: None,
            single_slot_per_gene: false,
            slots: vec![
                RuleGeneSlot {
                    name: "S1".to_string(),
                    role: GeneRole::Mandatory,
                    weight: 1.0,
                    inter_gene_max_space: None,
                    multi_model: false,
                    matcher: GeneMatcher {
                        symbols: vec!["x1".to_string()],
                        ..Default::default()
                    },
                },
                RuleGeneSlot {
                    name: "S2".to_string(),
                    role: GeneRole::Mandatory,
                    weight: 1.0,
                    inter_gene_max_space: None,
                    multi_model: false,
                    matcher: GeneMatcher {
                        symbols: vec!["x2".to_string()],
                        ..Default::default()
                    },
                },
            ],
        };

        let ds = dataset_from_genes(
            "c1",
            5000,
            false,
            vec![
                make_gene(0, "c1", "G0", 100, 900, "x1", "protein X1", &[]),
                make_gene(1, "c1", "G1", 1000, 1900, "x2", "protein X2", &[]),
            ],
        );
        let res = scan_dataset(&ds, &[rule_a, rule_b], true, false, false, 1);
        assert_eq!(res.defense_systems.len(), 1);
        assert_eq!(res.defense_systems[0].subtype, "Comp_Strong");

        // Hybrid BGC: adjacent NRPS + T1PKS merge into a single hybrid region `NRPS,T1PKS`.
        let rules = builtin_rules();
        let ds_bgc = dataset_from_genes(
            "c_hyb",
            30_000,
            false,
            vec![
                make_gene(0, "c_hyb", "B1", 5000, 9000, "", "NRPS module", &["PF00668", "PF00501", "PF00550"]),
                make_gene(1, "c_hyb", "B2", 9500, 14000, "", "PKS module", &["PF00109", "PF00698", "PF08659"]),
            ],
        );
        let res_bgc = scan_dataset(&ds_bgc, &rules, false, false, true, 1);
        assert_eq!(res_bgc.bgc_regions.len(), 1);
        assert!(res_bgc.bgc_regions[0].is_hybrid);
        assert_eq!(res_bgc.bgc_regions[0].products, vec!["NRPS", "T1PKS"]);
    }

    #[test]
    fn test_synthetic_genome_recovery_and_shuffled_negative_control() {
        let rules = builtin_rules();

        // Build a synthetic 85-gene contig containing 5 well-separated canonical clusters:
        // 1. CRISPR-Cas Type I (genes 2..5)
        // 2. RM Type I (genes 14..16)
        // 3. T4SS/CONJ (genes 26..29)
        // 4. NRPS (genes 40..41, ~48-52 kb)
        // 5. Terpene (genes 76..77, ~91-94 kb, >20 kb downstream of NRPS so flanks stay distinct)
        let mut genes: Vec<Gene> = (0..85).map(|i| filler_gene(i, "syn1")).collect();
        // CRISPR-Cas Type I
        genes[2] = make_gene(2, "syn1", "SYN_02", 2500, 4000, "cas3", "CRISPR-associated helicase Cas3", &[]);
        genes[3] = make_gene(3, "syn1", "SYN_03", 4100, 5000, "cas7", "CRISPR-associated protein Cas7", &["PF05107"]);
        genes[4] = make_gene(4, "syn1", "SYN_04", 5100, 6000, "cas1", "CRISPR-associated endonuclease Cas1", &["PF01867"]);
        genes[5] = make_gene(5, "syn1", "SYN_05", 6100, 6500, "cas2", "CRISPR-associated protein Cas2", &["PF09827"]);
        // RM Type I
        genes[14] = make_gene(14, "syn1", "SYN_14", 16900, 19500, "hsdR", "Type I restriction enzyme R protein", &["PF04313"]);
        genes[15] = make_gene(15, "syn1", "SYN_15", 19600, 21100, "hsdM", "Type I restriction-modification system methyltransferase", &["PF02384"]);
        genes[16] = make_gene(16, "syn1", "SYN_16", 21200, 22400, "hsdS", "Type I restriction-modification specificity subunit", &["PF01420"]);
        // T4SS / CONJ
        genes[26] = make_gene(26, "syn1", "SYN_26", 31300, 33600, "virB4", "Type IV secretion system protein VirB4", &["PF12846"]);
        genes[27] = make_gene(27, "syn1", "SYN_27", 33700, 35500, "virD4", "Type IV coupling protein VirD4", &["PF02534"]);
        genes[28] = make_gene(28, "syn1", "SYN_28", 35600, 37000, "mobA", "Conjugative relaxase MobA", &["PF03432"]);
        genes[29] = make_gene(29, "syn1", "SYN_29", 37100, 38300, "virB10", "Type IV secretion system protein VirB10", &["PF03743"]);
        // NRPS (two-gene operon: Condensation on SYN_40 + AMP-binding on SYN_41)
        genes[40] = make_gene(40, "syn1", "SYN_40", 48100, 50500, "", "Condensation domain protein", &["PF00668"]);
        genes[41] = make_gene(41, "syn1", "SYN_41", 50600, 52500, "", "AMP-binding enzyme", &["PF00501"]);
        // Terpene (carotenoid operon)
        genes[76] = make_gene(76, "syn1", "SYN_76", 91300, 92300, "crtB", "Phytoene synthase", &["PF00494"]);
        genes[77] = make_gene(77, "syn1", "SYN_77", 92400, 93900, "crtI", "Phytoene desaturase", &["PF01593"]);

        let ds_pos = dataset_from_genes("syn1", 105_000, false, genes);
        let res_pos = scan_dataset(&ds_pos, &rules, true, true, true, 2);

        // Verify exact recovery of all 5 synthetic clusters.
        assert_eq!(res_pos.defense_systems.len(), 2);
        assert!(res_pos.defense_systems.iter().any(|s| s.subtype == "CAS_Class1-Subtype-I"));
        assert!(res_pos.defense_systems.iter().any(|s| s.subtype == "RM_Type_I"));

        assert_eq!(res_pos.macsy_systems.len(), 1);
        assert_eq!(res_pos.macsy_systems[0].system_type, "T4SS_CONJ");

        assert_eq!(res_pos.bgc_regions.len(), 2);
        assert!(res_pos.bgc_regions.iter().any(|r| r.products == vec!["NRPS"]));
        assert!(res_pos.bgc_regions.iter().any(|r| r.products == vec!["terpene"]));

        // Negative control: disperse every multi-gene operon component far apart (>15 genes and >30 kb)
        // on a 250-gene shuffled contig, verifying 0 false positives on all multi-gene rules!
        let mut neg_genes: Vec<Gene> = (0..250).map(|i| {
            let s = (i as u64) * 2500 + 100;
            make_gene(i, "neg1", &format!("N_{:03}", i), s, s + 1000, "", "hypothetical protein", &[])
        }).collect();
        // Place isolated single components separated by >= 20 genes (50 kb):
        neg_genes[5] = make_gene(5, "neg1", "N_005", 12600, 14000, "cas3", "CRISPR-associated helicase Cas3", &[]);
        neg_genes[30] = make_gene(30, "neg1", "N_030", 75100, 76000, "cas7", "CRISPR-associated protein Cas7", &["PF05107"]);
        neg_genes[55] = make_gene(55, "neg1", "N_055", 137600, 139000, "hsdR", "Type I restriction enzyme R protein", &["PF04313"]);
        neg_genes[80] = make_gene(80, "neg1", "N_080", 200100, 201500, "hsdM", "Type I restriction-modification methyltransferase", &["PF02384"]);
        neg_genes[105] = make_gene(105, "neg1", "N_105", 262600, 264500, "virB4", "Type IV secretion system protein VirB4", &["PF12846"]);
        neg_genes[130] = make_gene(130, "neg1", "N_130", 325100, 326800, "virD4", "Type IV coupling protein VirD4", &["PF02534"]);
        neg_genes[155] = make_gene(155, "neg1", "N_155", 387600, 389000, "mobA", "Conjugative relaxase MobA", &["PF03432"]);
        neg_genes[180] = make_gene(180, "neg1", "N_180", 450100, 452000, "", "Condensation domain protein", &["PF00668"]);
        neg_genes[205] = make_gene(205, "neg1", "N_205", 512600, 514000, "", "AMP-binding enzyme", &["PF00501"]);
        // Also add common housekeeping look-alikes that must produce 0 false positives:
        neg_genes[220] = make_gene(220, "neg1", "N_220", 550100, 551100, "trpC", "Indole-3-glycerol-phosphate synthase", &[]);
        neg_genes[221] = make_gene(221, "neg1", "N_221", 552600, 553600, "ehuB", "Ectoine/hydroxyectoine ABC transporter substrate-binding protein", &[]);
        neg_genes[222] = make_gene(222, "neg1", "N_222", 555100, 556100, "phnC", "Phosphonates import ATP-binding protein PhnC", &[]);
        neg_genes[223] = make_gene(223, "neg1", "N_223", 557600, 558600, "trmI", "tRNA (adenine(58)-N(1))-methyltransferase TrmI", &[]);
        neg_genes[224] = make_gene(224, "neg1", "N_224", 560100, 561100, "fabB", "3-oxoacyl-[acyl-carrier-protein] synthase 1", &["PF00109"]);

        let ds_neg = dataset_from_genes("neg1", 630_000, false, neg_genes);
        let res_neg = scan_dataset(&ds_neg, &rules, true, true, true, 2);
        assert_eq!(res_neg.defense_systems.len(), 0, "expected 0 defense FPs, got {:?}", res_neg.defense_systems);
        assert_eq!(res_neg.macsy_systems.len(), 0, "expected 0 macsy FPs, got {:?}", res_neg.macsy_systems);
        assert_eq!(res_neg.bgc_regions.len(), 0, "expected 0 BGC FPs, got {:?}", res_neg.bgc_regions);
    }

    #[test]
    fn test_hmmer_tblout_custom_rules_and_end_to_end_outputs() {
        let tmp = std::env::temp_dir().join(format!("bgc_def_test_{}", process::id()));
        let _ = std::fs::remove_dir_all(&tmp);
        std::fs::create_dir_all(&tmp).unwrap();

        let gff_path = tmp.join("test.gff3");
        std::fs::write(
            &gff_path,
            "##gff-version 3\n\
             ##sequence-region ctg1 1 25000\n\
             ctg1\tPyrodigal\tCDS\t100\t1200\t.\t+\t0\tID=G1;locus_tag=G1;product=hypothetical protein\n\
             ctg1\tPyrodigal\tCDS\t1300\t2400\t.\t+\t0\tID=G2;locus_tag=G2;product=hypothetical protein\n\
             ctg1\tPyrodigal\tCDS\t10000\t11000\t.\t-\t0\tID=G3;locus_tag=G3;product=L-ectoine synthase;Dbxref=PFAM:PF06339.14\n",
        )
        .unwrap();

        // HMMER tblout attaches Gabija GajA + GajB hits to G1 & G2.
        let hmm_path = tmp.join("hits.tblout");
        std::fs::write(
            &hmm_path,
            "# target name accession query name accession E-value score bias\n\
             G1 - Gabija__GajA PF13175.8 1.2e-45 155.3 0.1 1.5e-45 155.0 0.1 1.0 1 0 0 1 1 1 1 desc\n\
             G2 - Gabija__GajB - 3.4e-30 102.7 0.0 4.0e-30 102.1 0.0 1.0 1 0 0 1 1 1 1 desc\n",
        )
        .unwrap();

        let bins_path = tmp.join("bins.tsv");
        std::fs::write(&bins_path, "contig\tbin_id\nctg1\tMAG_01\n").unwrap();

        let outdir = tmp.join("out");
        let cfg = CliConfig {
            gff: Some(gff_path),
            hmms: vec![hmm_path],
            bins: Some(bins_path),
            outdir: outdir.clone(),
            threads: 2,
            ..Default::default()
        };
        run(cfg).expect("end-to-end run must succeed");

        let def_tsv = std::fs::read_to_string(outdir.join("defense_systems.tsv")).unwrap();
        assert!(def_tsv.starts_with(
            "sys_id\ttype\tsubtype\tactivity\tsys_beg\tsys_end\tprotein_in_syst\tgenes_count\tname_of_profiles_in_sys\n"
        ));
        assert!(def_tsv.contains("Gabija"));
        assert!(def_tsv.contains("\tG1,G2\t2\t"));
        let bgc_tsv = std::fs::read_to_string(outdir.join("bgc_regions.tsv")).unwrap();
        assert!(bgc_tsv.contains("ectoine"));
        let gbk = std::fs::read_to_string(outdir.join("bgc_regions.gbk")).unwrap();
        assert!(gbk.contains("LOCUS       ctg1.region001"));
        let mag_tsv = std::fs::read_to_string(outdir.join("mag_summary.tsv")).unwrap();
        assert!(mag_tsv.contains("MAG_01\t1\t3\t1\tGabija\t0\tnone\tfalse\t1\tectoine"));

        let _ = std::fs::remove_dir_all(&tmp);
    }

    #[test]
    fn test_custom_tsv_rule_parser_and_multithread_determinism() {
        let tmp = std::env::temp_dir().join(format!("bgc_def_custom_{}", process::id()));
        let _ = std::fs::remove_dir_all(&tmp);
        std::fs::create_dir_all(&tmp).unwrap();

        let rules_path = tmp.join("custom_rules.tsv");
        std::fs::write(
            &rules_path,
            "#domain\tsystem_type\tsubtype\tactivity\tmin_mandatory\tmin_genes\tinter_gene_max_space\tmax_bp_space\tflank_bp\tslot_name\trole\tpfams\thmms\tsymbols\tproducts\texclude_products\n\
             defense\tMyDef\tMyDef_v1\tDefense\t2\t2\t3\t0\t0\tAlpha\tmandatory\tPF99901\t-\tmya\t-\t-\n\
             defense\tMyDef\tMyDef_v1\tDefense\t2\t2\t3\t0\t0\tBeta\tmandatory\tPF99902\t-\tmyb\t-\t-\n",
        )
        .unwrap();

        let custom = load_custom_rules_tsv(&rules_path).unwrap();
        assert_eq!(custom.len(), 1);
        assert_eq!(custom[0].slots.len(), 2);

        let mut ds = GenomeDataset::default();
        for c in 0..8 {
            let cname = format!("contig_{}", c);
            ds.contig_index.insert(cname.clone(), c);
            ds.contigs.push(Contig {
                name: cname.clone(),
                length: 10_000,
                circular: false,
                genes: vec![
                    make_gene(0, &cname, &format!("G{}_0", c), 100, 900, "myA", "alpha", &["PF99901"]),
                    make_gene(1, &cname, &format!("G{}_1", c), 1000, 1900, "myB", "beta", &["PF99902"]),
                ],
            });
        }
        ds.finalize(false, &FxHashSet::default());

        let r1 = scan_dataset(&ds, &custom, true, false, false, 1);
        let r2 = scan_dataset(&ds, &custom, true, false, false, 2);
        assert_eq!(r1.defense_systems.len(), 8);
        assert_eq!(r1.defense_systems.len(), r2.defense_systems.len());
        for (a, b) in r1.defense_systems.iter().zip(r2.defense_systems.iter()) {
            assert_eq!(a.sys_id, b.sys_id);
            assert_eq!(a.contig, b.contig);
        }

        let _ = std::fs::remove_dir_all(&tmp);
    }

    #[test]
    fn test_single_gene_cannot_fake_multigene_defense_or_macsy() {
        let rules = builtin_rules();
        // A single isolated Cas1 gene must not trigger the 2-gene CAS_Cluster rule.
        let ds_cas1 = dataset_from_genes(
            "c1",
            3000,
            false,
            vec![make_gene(0, "c1", "G0", 100, 1100, "cas1", "CRISPR-associated endonuclease Cas1", &["PF01867"])],
        );
        let res_cas1 = scan_dataset(&ds_cas1, &rules, true, false, false, 1);
        assert!(res_cas1.defense_systems.is_empty());

        // A single isolated TadA gene must not trigger the 3-gene T4P_Tad rule.
        let ds_tada = dataset_from_genes(
            "c2",
            3000,
            false,
            vec![make_gene(0, "c2", "G0", 100, 1700, "tadA", "Flp pilus assembly complex ATPase component TadA", &[])],
        );
        let res_tada = scan_dataset(&ds_tada, &rules, false, true, false, 1);
        assert!(res_tada.macsy_systems.is_empty());
    }

    #[test]
    fn test_hmmer_domtblout_and_pfam_tsv_loaders() {
        let tmp = std::env::temp_dir().join(format!("bgc_def_dom_{}", process::id()));
        let _ = std::fs::remove_dir_all(&tmp);
        std::fs::create_dir_all(&tmp).unwrap();

        let gff_path = tmp.join("g.gff3");
        std::fs::write(
            &gff_path,
            "##gff-version 3\n\
             ##sequence-region c1 1 10000\n\
             c1\tProdigal\tCDS\t100\t1200\t.\t+\t0\tID=P1;product=hypothetical protein\n\
             c1\tProdigal\tCDS\t1300\t2400\t.\t+\t0\tID=P2;product=hypothetical protein\n",
        )
        .unwrap();

        // Standard 22+ column HMMER domtblout line attaching ThsB + ThsA (Thoeris) to P1 & P2.
        let dom_path = tmp.join("hits.domtblout");
        std::fs::write(
            &dom_path,
            "# target accession tlen query accession qlen E-value score bias # of c-Evalue i-Evalue score bias hmm_from hmm_to ali_from ali_to env_from env_to acc desc\n\
             P1 - 366 Thoeris__ThsB PF01582.20 150 1e-25 90.0 0.0 1 1 1e-25 1e-25 89.5 0.0 5 145 10 150 8 152 0.95 ThsB\n\
             P2 - 366 Thoeris__ThsA PF02146.18 220 1e-30 110.2 0.0 1 1 1e-30 1e-30 109.8 0.0 10 210 20 220 15 225 0.96 ThsA\n",
        )
        .unwrap();

        let pfam_path = tmp.join("pfams.tsv");
        std::fs::write(&pfam_path, "P1\tPF01582.20\t89.5\t1e-25\n").unwrap();

        let mut ds = GenomeDataset::default();
        load_gff3(&gff_path, &mut ds).unwrap();
        ds.finalize(false, &FxHashSet::default());
        let n_hmm = load_hmmer_tblout(&dom_path, &mut ds, 1e-5, 20.0, 0.5).unwrap();
        let n_pf = load_pfam_tsv(&pfam_path, &mut ds, 1e-5).unwrap();
        assert_eq!(n_hmm, 2);
        assert_eq!(n_pf, 1);

        let rules = builtin_rules();
        let res = scan_dataset(&ds, &rules, true, false, false, 1);
        assert_eq!(res.defense_systems.len(), 1);
        assert_eq!(res.defense_systems[0].subtype, "Thoeris");

        let _ = std::fs::remove_dir_all(&tmp);
    }

    #[test]
    fn test_fab_operon_with_pfam_dbxrefs_excluded_from_t1pks() {
        let rules = builtin_rules();
        let fab_genes = vec![
            make_gene(0, "ecoli", "fabH", 100, 1050, "fabH", "3-oxoacyl-[acyl-carrier-protein] synthase 3", &["PF08545", "PF08541"]),
            make_gene(1, "ecoli", "fabD", 1100, 2030, "fabD", "Malonyl CoA-acyl carrier protein transacylase", &["PF00698"]),
            make_gene(2, "ecoli", "fabG", 2050, 2790, "fabG", "3-oxoacyl-[acyl-carrier-protein] reductase", &["PF00106"]),
            make_gene(3, "ecoli", "acpP", 2850, 3090, "acpP", "Acyl carrier protein", &["PF00550"]),
            make_gene(4, "ecoli", "fabF", 3150, 4400, "fabF", "3-oxoacyl-[acyl-carrier-protein] synthase 2", &["PF00109", "PF02801"]),
        ];
        let ds_fab = dataset_from_genes("ecoli", 10_000, false, fab_genes);
        let res_fab = scan_dataset(&ds_fab, &rules, false, false, true, 1);
        assert_eq!(res_fab.bgc_regions.len(), 0, "E. coli fab operon with Pfam xrefs must not be called T1PKS, got {:?}", res_fab.bgc_regions);

        // Positive control: genuine T1PKS genes with PF00109 + PF00698 still match T1PKS.
        let pks_genes = vec![
            make_gene(0, "strep", "pksA", 100, 3500, "pksA", "Type I polyketide synthase", &["PF00109", "PF02801"]),
            make_gene(1, "strep", "pksB", 3600, 6200, "pksB", "Polyketide synthase acyltransferase", &["PF00698"]),
        ];
        let ds_pks = dataset_from_genes("strep", 15_000, false, pks_genes);
        let res_pks = scan_dataset(&ds_pks, &rules, false, false, true, 1);
        assert_eq!(res_pks.bgc_regions.len(), 1);
        assert_eq!(res_pks.bgc_regions[0].products, vec!["T1PKS"]);
    }

    #[test]
    fn test_hmmscan_indel_coverage_and_profile_cov_filter() {
        let tmp = std::env::temp_dir().join(format!("bgc_def_hmmscan_cov_{}", process::id()));
        let _ = std::fs::remove_dir_all(&tmp);
        std::fs::create_dir_all(&tmp).unwrap();

        let gff_path = tmp.join("g.gff3");
        std::fs::write(
            &gff_path,
            "##gff-version 3\n\
             ##sequence-region c1 1 10000\n\
             c1\tProdigal\tCDS\t100\t1200\t.\t+\t0\tID=G_PASS;product=hypothetical protein\n\
             c1\tProdigal\tCDS\t1300\t2400\t.\t+\t0\tID=G_LOWCOV;product=hypothetical protein\n",
        )
        .unwrap();

        // hmmscan layout: col0=profile (tlen=200), col3=gene (qlen=400).
        // Indel case on G_PASS: hmm_from=1..120 (span 120 -> profile_cov = 0.60), ali_from=1..200 (span 200 -> seq_cov = 0.50).
        // Low profile cov on G_LOWCOV: hmm_from=1..60 (span 60 -> profile_cov = 0.30 < 0.50 -> filtered out).
        let dom_path = tmp.join("scan.domtblout");
        std::fs::write(
            &dom_path,
            "# target accession tlen query accession qlen E-value score bias # of c-Evalue i-Evalue score bias hmm_from hmm_to ali_from ali_to env_from env_to acc desc\n\
             Thoeris__ThsB PF01582.20 200 G_PASS - 400 1e-30 110.0 0.0 1 1 1e-30 1e-30 109.5 0.0 1 120 1 200 1 200 0.95 ThsB\n\
             Thoeris__ThsA PF02146.18 200 G_LOWCOV - 400 1e-20 80.0 0.0 1 1 1e-20 1e-20 79.5 0.0 1 60 1 150 1 150 0.90 ThsA\n",
        )
        .unwrap();

        let mut ds = GenomeDataset::default();
        load_gff3(&gff_path, &mut ds).unwrap();
        ds.finalize(false, &FxHashSet::default());
        let n_hmm = load_hmmer_tblout(&dom_path, &mut ds, 1e-5, 0.0, 0.5).unwrap();
        assert_eq!(n_hmm, 1, "low-coverage domain (<0.5 profile_cov) must be filtered out");

        let g_pass = &ds.contigs[0].genes[0];
        assert_eq!(g_pass.hmms.len(), 1);
        assert!((g_pass.hmms[0].profile_cov - 0.60).abs() < 1e-6, "hmmscan profile_cov must use hmm_span/tlen");
        assert!((g_pass.hmms[0].seq_cov - 0.50).abs() < 1e-6, "hmmscan seq_cov must use ali_span/qlen");

        let _ = std::fs::remove_dir_all(&tmp);
    }

    #[test]
    fn test_circular_wrapped_and_linear_bgc_regions_merge() {
        let rules = builtin_rules();
        // Circular 100 kb contig:
        // - NRPS spans the origin (Condensation at 98,500..99,800; AMP-binding at 200..1,600) -> wrapped region
        // - Terpene sits linearly at 1,800..3,000 (within flanking overlap of the wrapped region's head)
        let genes = vec![
            make_gene(0, "circ1", "G_AMP", 200, 1600, "", "AMP-binding enzyme", &["PF00501"]),
            make_gene(1, "circ1", "G_TERP", 1800, 3000, "crtB", "Phytoene synthase", &["PF00494"]),
            make_gene(2, "circ1", "G_FILL1", 40_000, 41_000, "", "hypothetical protein", &[]),
            make_gene(3, "circ1", "G_FILL2", 60_000, 61_000, "", "hypothetical protein", &[]),
            make_gene(4, "circ1", "G_COND", 98_500, 99_800, "", "Condensation domain protein", &["PF00668"]),
        ];
        let ds = dataset_from_genes("circ1", 100_000, true, genes);
        let res = scan_dataset(&ds, &rules, false, false, true, 1);
        assert_eq!(
            res.bgc_regions.len(),
            1,
            "overlapping wrapped NRPS and linear terpene must merge into 1 hybrid region, got {:?}",
            res.bgc_regions
        );
        assert!(res.bgc_regions[0].is_hybrid);
        assert!(res.bgc_regions[0].products.contains(&"NRPS".to_string()));
        assert!(res.bgc_regions[0].products.contains(&"terpene".to_string()));
    }

    #[test]
    fn test_cli_rejects_nonfinite_numeric_options() {
        for flag in ["--min-profile-cov", "--max-evalue", "--min-score"] {
            for bad in ["NaN", "inf", "-inf"] {
                let args = vec![
                    "bgc-defense-rs".to_string(),
                    "--gff".to_string(),
                    "in.gff".to_string(),
                    flag.to_string(),
                    bad.to_string(),
                ];
                assert!(
                    parse_args(&args).is_err(),
                    "expected parse_args error for {} {}",
                    flag,
                    bad
                );
            }
        }
        let neg_cov = vec![
            "bgc-defense-rs".to_string(),
            "--min-profile-cov".to_string(),
            "-0.1".to_string(),
        ];
        assert!(parse_args(&neg_cov).is_err());
        let high_cov = vec![
            "bgc-defense-rs".to_string(),
            "--min-profile-cov".to_string(),
            "1.5".to_string(),
        ];
        assert!(parse_args(&high_cov).is_err());
    }

    #[test]
    fn test_implicit_output_input_alias_rejected() {
        let tmp = std::env::temp_dir().join(format!("bgc_def_alias_{}", process::id()));
        let _ = std::fs::remove_dir_all(&tmp);
        std::fs::create_dir_all(&tmp).unwrap();

        let gff_in = tmp.join("defense_systems.tsv");
        std::fs::write(&gff_in, "sentinel_gff_bytes\n").unwrap();

        let args = vec![
            "bgc-defense-rs".to_string(),
            "--gff".to_string(),
            gff_in.to_string_lossy().into_owned(),
            "-o".to_string(),
            tmp.to_string_lossy().into_owned(),
        ];
        let cfg = parse_args(&args).unwrap();
        assert!(run(cfg).is_err());
        assert_eq!(
            std::fs::read_to_string(&gff_in).unwrap(),
            "sentinel_gff_bytes\n"
        );

        let _ = std::fs::remove_dir_all(&tmp);
    }

    #[cfg(unix)]
    #[test]
    fn test_gzip_reader_preserves_magic_on_fifo_pipe() {
        use std::io::Write;
        use std::process::Command;

        const GZ_GFF3: &[u8] = &[
            31, 139, 8, 0, 0, 0, 0, 0, 2, 3, 83, 86, 78, 79, 75, 211, 45, 75, 45, 42, 206, 204,
            207, 83, 48, 230, 74, 46, 73, 55, 228, 12, 40, 202, 79, 201, 76, 79, 204, 225, 116,
            118, 9, 230, 52, 228, 52, 54, 48, 224, 212, 227, 212, 230, 52, 224, 244, 116, 177, 77,
            55, 180, 46, 0, 74, 151, 38, 151, 216, 102, 84, 22, 228, 151, 100, 164, 150, 100, 38,
            39, 230, 112, 1, 0, 226, 132, 148, 130, 73, 0, 0, 0,
        ];

        let tmp = std::env::temp_dir().join(format!("bgc_def_fifo_gz_{}", process::id()));
        let _ = std::fs::remove_dir_all(&tmp);
        std::fs::create_dir_all(&tmp).unwrap();
        let fifo = tmp.join("in.gff3.gz");
        assert!(Command::new("mkfifo").arg(&fifo).status().unwrap().success());

        let fifo_w = fifo.clone();
        let writer = std::thread::spawn(move || {
            let mut f = std::fs::File::create(&fifo_w).unwrap();
            f.write_all(GZ_GFF3).unwrap();
        });

        let mut ds = GenomeDataset::default();
        load_gff3(&fifo, &mut ds).unwrap();
        writer.join().unwrap();
        ds.finalize(false, &FxHashSet::default());

        assert_eq!(ds.total_genes(), 1);
        assert_eq!(ds.contigs[0].genes[0].id, "g1");

        let _ = std::fs::remove_dir_all(&tmp);
    }

    #[test]
    fn test_macsyfinder_xml_model_loader_exchangeables_and_aliases() {
        let tmp = std::env::temp_dir().join(format!("bgc_def_msf_xml_{}", process::id()));
        let _ = std::fs::remove_dir_all(&tmp);
        let defs = tmp.join("defense-finder-models/definitions/DefenseFinder/MySys");
        let profs = tmp.join("defense-finder-models/profiles");
        let adf = tmp.join("defense-finder-models/definitions/ADF/AntiMySys");
        std::fs::create_dir_all(&defs).unwrap();
        std::fs::create_dir_all(&profs).unwrap();
        std::fs::create_dir_all(&adf).unwrap();

        std::fs::write(
            defs.join("MySys_I.xml"),
            r#"<!-- sample model -->
<model inter_gene_max_space="2" min_mandatory_genes_required="2" min_genes_required="2" vers="2.0">
  <gene name="MySys__A" presence="mandatory"/>
  <gene name="MySys__B1" presence="mandatory">
    <exchangeables>
      <gene name="MySys__B2"/>
    </exchangeables>
  </gene>
  <gene name="MySys__N" presence="neutral"/>
  <gene name="MySys__Forb" presence="forbidden"/>
</model>"#,
        )
        .unwrap();
        std::fs::write(
            adf.join("AntiMySys.xml"),
            r#"<model inter_gene_max_space="1" min_mandatory_genes_required="1" min_genes_required="1" vers="2.0">
  <gene name="Anti__X" presence="mandatory"/>
</model>"#,
        )
        .unwrap();
        // Profile whose internal NAME differs from its filename stem
        std::fs::write(
            profs.join("MySys__B2.hmm"),
            "HMMER3/f [3.3]\nNAME  MySys_B2_internal\nLENG  200\n",
        )
        .unwrap();

        let rules_no_adf = load_macsyfinder_models(&tmp, false).unwrap();
        assert_eq!(rules_no_adf.len(), 1);
        assert_eq!(rules_no_adf[0].system_type, "MySys");
        assert_eq!(rules_no_adf[0].subtype, "MySys_I");

        let rules_with_adf = load_macsyfinder_models(&tmp, true).unwrap();
        assert_eq!(rules_with_adf.len(), 2);

        // Build contig where G0 hits MySys__A and G1 hits MySys_B2_internal (via alias)
        let mut g0 = make_gene(0, "c1", "G0", 1, 900, "", "", &[]);
        g0.hmms.push(crate::model::HmmHit {
            profile_name: "MySys__A".to_string(),
            profile_name_lc: "mysys__a".to_string(),
            profile_acc: String::new(),
            score: 80.0,
            evalue: 1e-20,
            profile_cov: 0.8,
            seq_cov: 0.8,
            begin_match: 1,
            end_match: 200,
        });
        let mut g1 = make_gene(1, "c1", "G1", 1000, 1900, "", "", &[]);
        g1.hmms.push(crate::model::HmmHit {
            profile_name: "MySys_B2_internal".to_string(),
            profile_name_lc: "mysys_b2_internal".to_string(),
            profile_acc: String::new(),
            score: 90.0,
            evalue: 1e-25,
            profile_cov: 0.85,
            seq_cov: 0.85,
            begin_match: 1,
            end_match: 200,
        });
        let ds = dataset_from_genes("c1", 3000, false, vec![g0, g1]);
        let res = scan_dataset(&ds, &rules_no_adf, true, false, false, 1);
        assert_eq!(res.defense_systems.len(), 1);
        assert_eq!(res.defense_systems[0].subtype, "MySys_I");
        assert_eq!(res.defense_systems[0].genes_count, 2);

        let _ = std::fs::remove_dir_all(&tmp);
    }
}
