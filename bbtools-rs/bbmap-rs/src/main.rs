//! CLI entry point for `bbmap-rs`, supporting both clean subcommands (`map`, `dehost`, `index`)
//! and BBTools `key=value` drop-in flags (`in=`, `ref=`, `out=`, `outu=`, `outm=`, `covstats=`, etc.).

use bbmap_rs::align::{AlignConfig, AmbigMode};
use bbmap_rs::dehost::{
    is_bbidx_file, run_dehost, BlockedBloomIndex, DehostFilterConfig, DehostIndexConfig,
    SplitWriter,
};
use bbmap_rs::gz::check_overwrite;
use bbmap_rs::sam::SortOrder;
use bbmap_rs::seq::{QTrimMode, ReadInput};
use bbmap_rs::{run_map, MapConfig};
use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::process;

fn print_usage() {
    eprintln!(
        "bbmap-rs 0.1.0 — zero-dependency pure-Rust BBMap + removehuman replacement for danaSeq\n\
         \n\
         USAGE:\n\
           bbmap-rs map    [OPTIONS | key=value ...]\n\
           bbmap-rs dehost [OPTIONS | key=value ...]\n\
           bbmap-rs index  [OPTIONS | key=value ...]\n\
           bbmap-rs        [BBTools key=value ...]   (auto-dispatches to map or dehost)\n\
         \n\
         MAP OPTIONS (both --flag val and BBTools key=val accepted):\n\
           --ref / ref=            Reference assembly FASTA (.fa/.fasta/.gz)\n\
           --in / in= / in1=       Input FASTQ/FASTA (interleaved or single, or R1 if in2 given)\n\
           --in2 / in2=            Paired R2 FASTQ/FASTA\n\
           --out / out=            Output SAM path (default: stdout.sam; use null to skip SAM)\n\
           --covstats / covstats=  BBMap-format per-contig coverage stats TSV\n\
           --covhist / covhist=    BBMap-format coverage histogram TSV\n\
           --minid / minid=        Minimum alignment identity (0.76 or 76; default: 0.76)\n\
           --maxindel / maxindel=  Maximum indel length (default: 200)\n\
           --qtrim / qtrim=        Quality trim mode/threshold (e.g. 10, rl, r, l, f)\n\
           --trimq / trimq=        Quality trim Phred threshold (default: 10)\n\
           --untrim / untrim       Restore soft-clipped untrimmed sequence in SAM\n\
           --ambig / ambig=        Ambiguous mapping policy: best | random | toss | all (default: best)\n\
           --k / k=                Minimizer k-mer size 17..21 (default: 17)\n\
           --w / w=                Minimizer window size 5..10 (default: 7)\n\
           --maxinsert / maxinsert= Max concordant paired insert size (default: 1500)\n\
           --sort / sort=          SAM output order: query | coordinate (default: query)\n\
           --interleaved           Force interleaved input (auto-detected if omitted)\n\
           --single                Force single-end input\n\
           --threads / -t / t=     Worker threads (default: 2)\n\
         \n\
         DEHOST OPTIONS (removehuman.sh essence):\n\
           --ref / ref= / path=    Host FASTA or pre-built .bbidx index (file or directory)\n\
           --in / in= / in1=       Input FASTQ (interleaved or R1)\n\
           --in2 / in2=            Paired R2 FASTQ\n\
           --outu / outu= / outu1= Clean (unmatched) output FASTQ (.fq/.fq.gz)\n\
           --outu2 / outu2=        Clean R2 output FASTQ (optional)\n\
           --outm / outm= / outm1= Host-matched output FASTQ (optional)\n\
           --outm2 / outm2=        Host-matched R2 output FASTQ (optional)\n\
           --min-hits / minhits=   Minimum matching k-mer hits per read (default: 2)\n\
           --min-id / minid=       Minimum estimated read identity (default: 0.90)\n\
           --k / k=                Bloom k-mer size (default: 31)\n\
           --w / w=                Minimizer window (0=auto, 1=all kmers; default: 0)\n\
           --max-ram / maxram=     Bloom RAM cap e.g. 2G, 3500M (default: 3500M)\n\
           --save-index            Optional path to save newly built .bbidx\n\
           --threads / -t / t=     Worker threads (default: 2)\n\
         \n\
         INDEX OPTIONS (pre-build .bbidx for dehost):\n\
           --ref / ref=            Host reference FASTA (.fa/.fa.gz)\n\
           --out / out=            Output .bbidx file path\n\
           --k / k=                k-mer size (default: 31)\n\
           --w / w=                Minimizer window (0=auto; default: 0)\n\
           --bits / bits=          Bits per k-mer (default: 14)\n\
           --max-ram / maxram=     Max RAM budget (default: 3500M)\n\
           --threads / -t / t=     Worker threads (default: 2)"
    );
}

#[derive(Default)]
struct ParsedArgs {
    kv: HashMap<String, String>,
    flags: HashMap<String, bool>,
}

impl ParsedArgs {
    fn get(&self, keys: &[&str]) -> Option<&str> {
        for &k in keys {
            if let Some(v) = self.kv.get(k) {
                return Some(v.as_str());
            }
        }
        None
    }

    fn has_flag(&self, keys: &[&str]) -> bool {
        for &k in keys {
            if let Some(&b) = self.flags.get(k) {
                return b;
            }
            if let Some(v) = self.kv.get(k) {
                if parse_bool(v).unwrap_or(false) {
                    return true;
                }
            }
        }
        false
    }

    fn validate_keys(&self, mode: &str, allowed_kv: &[&str], allowed_flags: &[&str]) -> Result<(), String> {
        let mut unknown: Vec<String> = Vec::new();
        for k in self.kv.keys() {
            if !allowed_kv.contains(&k.as_str()) {
                unknown.push(format!("{k}=..."));
            }
        }
        for k in self.flags.keys() {
            if !allowed_flags.contains(&k.as_str()) {
                unknown.push(k.clone());
            }
        }
        if !unknown.is_empty() {
            unknown.sort();
            return Err(format!(
                "unknown {} option(s): {}",
                mode,
                unknown.join(", ")
            ));
        }
        Ok(())
    }
}

fn parse_bool(s: &str) -> Option<bool> {
    match s.to_ascii_lowercase().as_str() {
        "t" | "true" | "1" | "yes" | "y" => Some(true),
        "f" | "false" | "0" | "no" | "n" => Some(false),
        _ => None,
    }
}

fn parse_overwrite(parsed: &ParsedArgs) -> Result<bool, String> {
    if let Some(v) = parsed.get(&["ow", "overwrite"]) {
        parse_bool(v).ok_or_else(|| format!("invalid overwrite value: {}", v))
    } else {
        Ok(true)
    }
}

fn parse_minid(s: &str) -> Result<f64, String> {
    let v: f64 = s
        .parse()
        .map_err(|_| format!("invalid minid value: {}", s))?;
    if v > 1.0 && v <= 100.0 {
        Ok(v / 100.0)
    } else if (0.0..=1.0).contains(&v) {
        Ok(v)
    } else {
        Err(format!("minid out of range: {}", s))
    }
}

fn parse_bytes(s: &str) -> Result<usize, String> {
    let trimmed = s.trim().to_ascii_uppercase();
    let (num_str, mult): (&str, f64) = if let Some(x) = trimmed.strip_suffix("GB") {
        (x, 1_000_000_000.0)
    } else if let Some(x) = trimmed.strip_suffix('G') {
        (x, 1_000_000_000.0)
    } else if let Some(x) = trimmed.strip_suffix("MB") {
        (x, 1_000_000.0)
    } else if let Some(x) = trimmed.strip_suffix('M') {
        (x, 1_000_000.0)
    } else if let Some(x) = trimmed.strip_suffix("KB") {
        (x, 1_000.0)
    } else if let Some(x) = trimmed.strip_suffix('K') {
        (x, 1_000.0)
    } else {
        (trimmed.as_str(), 1.0)
    };
    let val: f64 = num_str
        .parse()
        .map_err(|_| format!("invalid byte size: {}", s))?;
    Ok((val * mult).max(65536.0) as usize)
}

fn parse_args(args: &[String]) -> Result<ParsedArgs, String> {
    let mut parsed = ParsedArgs::default();
    let mut i = 0;
    while i < args.len() {
        let a = &args[i];
        // Ignore JVM heap flags passed by BBTools wrapper scripts (e.g. -Xmx32g).
        if a.starts_with("-Xmx") || a.starts_with("-Xms") || a.starts_with("-XX:") {
            i += 1;
            continue;
        }
        if let Some(rest) = a.strip_prefix("--") {
            if let Some((k, v)) = rest.split_once('=') {
                parsed.kv.insert(k.to_ascii_lowercase(), v.to_string());
            } else {
                let k = rest.to_ascii_lowercase();
                if matches!(
                    k.as_str(),
                    "untrim" | "nodisk" | "interleaved" | "single" | "ow" | "help" | "version"
                ) {
                    parsed.flags.insert(k, true);
                } else if i + 1 < args.len() {
                    parsed.kv.insert(k, args[i + 1].clone());
                    i += 1;
                } else {
                    return Err(format!("missing value for flag --{}", rest));
                }
            }
        } else if a == "-t" || a == "-k" || a == "-w" || a == "-o" || a == "-r" {
            if i + 1 >= args.len() {
                return Err(format!("missing value for {}", a));
            }
            let key = match a.as_str() {
                "-t" => "threads",
                "-k" => "k",
                "-w" => "w",
                "-o" => "out",
                "-r" => "ref",
                _ => unreachable!(),
            };
            parsed.kv.insert(key.to_string(), args[i + 1].clone());
            i += 1;
        } else if a == "-h" {
            parsed.flags.insert("help".to_string(), true);
        } else if let Some((k, v)) = a.split_once('=') {
            parsed.kv.insert(k.to_ascii_lowercase(), v.to_string());
        } else {
            // Bare BBTools boolean flags like `nodisk`, `untrim`, `int`.
            let k = a.to_ascii_lowercase();
            parsed.flags.insert(k, true);
        }
        i += 1;
    }
    Ok(parsed)
}

/// Resolves a host reference path (either a `.bbidx` file, a FASTA file, or a directory containing one).
fn resolve_dehost_index(
    path_str: &str,
    idx_cfg: &DehostIndexConfig,
    save_idx: Option<&str>,
) -> Result<BlockedBloomIndex, String> {
    let p = Path::new(path_str);
    if p.is_dir() {
        let mut bbidx_found: Option<PathBuf> = None;
        let mut fasta_found: Option<PathBuf> = None;
        let entries = std::fs::read_dir(p)
            .map_err(|e| format!("failed to read directory {}: {}", path_str, e))?;
        for entry in entries.flatten() {
            let ep = entry.path();
            if let Some(name) = ep.file_name().and_then(|n| n.to_str()) {
                if name.ends_with(".bbidx") {
                    bbidx_found = Some(ep);
                    break;
                } else if name.ends_with(".fa")
                    || name.ends_with(".fasta")
                    || name.ends_with(".fna")
                    || name.ends_with(".fa.gz")
                    || name.ends_with(".fasta.gz")
                    || name.ends_with(".fna.gz")
                {
                    fasta_found = Some(ep);
                }
            }
        }
        if let Some(bp) = bbidx_found {
            return BlockedBloomIndex::load(&bp)
                .map_err(|e| format!("failed to load {}: {}", bp.display(), e));
        }
        if let Some(fp) = fasta_found {
            let idx = BlockedBloomIndex::build_from_fasta(
                fp.to_str().ok_or("non-UTF8 fasta path")?,
                idx_cfg,
            )
            .map_err(|e| format!("failed to build index from {}: {}", fp.display(), e))?;
            if let Some(sp) = save_idx {
                idx.save(sp)
                    .map_err(|e| format!("failed to save index {}: {}", sp, e))?;
            }
            return Ok(idx);
        }
        return Err(format!(
            "no .bbidx or FASTA file found inside directory {}",
            path_str
        ));
    }

    if is_bbidx_file(p) {
        BlockedBloomIndex::load(p).map_err(|e| format!("failed to load {}: {}", path_str, e))
    } else {
        let idx = BlockedBloomIndex::build_from_fasta(path_str, idx_cfg)
            .map_err(|e| format!("failed to build index from {}: {}", path_str, e))?;
        if let Some(sp) = save_idx {
            idx.save(sp)
                .map_err(|e| format!("failed to save index {}: {}", sp, e))?;
        }
        Ok(idx)
    }
}

fn cmd_map(parsed: &ParsedArgs, cmdline: String) -> Result<(), String> {
    parsed.validate_keys(
        "map",
        &[
            "ref",
            "reference",
            "in",
            "in1",
            "in2",
            "out",
            "covstats",
            "covhist",
            "k",
            "w",
            "max-occ",
            "maxocc",
            "threads",
            "t",
            "minid",
            "min-id",
            "maxindel",
            "max-indel",
            "maxinsert",
            "max-insert",
            "maxinsertsize",
            "mininsert",
            "min-insert",
            "qtrim",
            "trimq",
            "untrim",
            "ambig",
            "sort",
            "interleaved",
            "int",
            "nodisk",
            "ow",
            "overwrite",
            "pigz",
            "unpigz",
            "usejni",
        ],
        &[
            "untrim",
            "nodisk",
            "interleaved",
            "int",
            "single",
            "ow",
            "overwrite",
            "help",
            "version",
        ],
    )?;
    let ref_path = parsed
        .get(&["ref", "reference"])
        .ok_or("map requires ref=<assembly.fa>")?
        .to_string();
    let in1 = parsed
        .get(&["in", "in1"])
        .ok_or("map requires in=<reads.fq> or in1=<R1.fq>")?
        .to_string();
    let in2 = parsed.get(&["in2"]).map(|s| s.to_string());
    let out_sam = Some(parsed.get(&["out"]).unwrap_or("stdout.sam").to_string());
    let covstats_path = parsed.get(&["covstats"]).map(|s| s.to_string());
    let covhist_path = parsed.get(&["covhist"]).map(|s| s.to_string());

    let k: usize = parsed
        .get(&["k"])
        .map(|s| s.parse().map_err(|_| format!("invalid k: {}", s)))
        .transpose()?
        .unwrap_or(17);
    let w: usize = parsed
        .get(&["w"])
        .map(|s| s.parse().map_err(|_| format!("invalid w: {}", s)))
        .transpose()?
        .unwrap_or(7);
    let max_occ: usize = parsed
        .get(&["max-occ", "maxocc"])
        .map(|s| s.parse().map_err(|_| format!("invalid maxocc: {}", s)))
        .transpose()?
        .unwrap_or(500);
    let threads: usize = parsed
        .get(&["threads", "t"])
        .map(|s| s.parse().map_err(|_| format!("invalid threads: {}", s)))
        .transpose()?
        .unwrap_or(2);
    let minid = parsed
        .get(&["minid", "min-id"])
        .map(parse_minid)
        .transpose()?
        .unwrap_or(0.76);
    let maxindel: usize = parsed
        .get(&["maxindel", "max-indel"])
        .map(|s| s.parse().map_err(|_| format!("invalid maxindel: {}", s)))
        .transpose()?
        .unwrap_or(200);
    let max_insert: usize = parsed
        .get(&["maxinsert", "max-insert", "maxinsertsize"])
        .map(|s| s.parse().map_err(|_| format!("invalid maxinsert: {}", s)))
        .transpose()?
        .unwrap_or(1500);
    let min_insert: usize = parsed
        .get(&["mininsert", "min-insert"])
        .map(|s| s.parse().map_err(|_| format!("invalid mininsert: {}", s)))
        .transpose()?
        .unwrap_or(0);

    // Parse BBMap-style `qtrim=` (either numeric threshold like `qtrim=10` or mode `r`/`l`/`rl`/`f`).
    let mut qtrim_mode = QTrimMode::None;
    let mut trimq: f64 = parsed
        .get(&["trimq"])
        .map(|s| s.parse().map_err(|_| format!("invalid trimq: {}", s)))
        .transpose()?
        .unwrap_or(10.0);
    if let Some(qt) = parsed.get(&["qtrim"]) {
        match qt.to_ascii_lowercase().as_str() {
            "f" | "false" | "none" | "0" => qtrim_mode = QTrimMode::None,
            "r" | "right" => qtrim_mode = QTrimMode::Right,
            "l" | "left" => qtrim_mode = QTrimMode::Left,
            "rl" | "lr" | "both" | "t" | "true" => qtrim_mode = QTrimMode::Both,
            other => {
                let val: f64 = other
                    .parse()
                    .map_err(|_| format!("invalid qtrim value: {}", qt))?;
                if val > 0.0 {
                    qtrim_mode = QTrimMode::Both;
                    trimq = val;
                }
            }
        }
    }

    let untrim = parsed.has_flag(&["untrim"]);
    let ambig = match parsed.get(&["ambig"]).unwrap_or("best").to_ascii_lowercase().as_str() {
        "all" => AmbigMode::All,
        "best" => AmbigMode::Best,
        "random" => AmbigMode::Random,
        "toss" => AmbigMode::Toss,
        other => return Err(format!("invalid ambig mode: {}", other)),
    };
    let sort_order = match parsed.get(&["sort"]).unwrap_or("query").to_ascii_lowercase().as_str() {
        "coordinate" | "coord" => SortOrder::Coordinate,
        "query" | "unsorted" => SortOrder::Query,
        other => return Err(format!("invalid sort order: {}", other)),
    };

    let interleaved = if parsed.has_flag(&["single"]) {
        Some(false)
    } else if let Some(iv) = parsed.get(&["interleaved", "int"]) {
        parse_bool(iv)
    } else if parsed.has_flag(&["interleaved", "int"]) {
        Some(true)
    } else {
        None
    };

    let overwrite = parse_overwrite(parsed)?;

    let cfg = MapConfig {
        ref_path,
        in1,
        in2,
        interleaved,
        out_sam,
        covstats_path,
        covhist_path,
        k: k.clamp(11, 25),
        w: w.clamp(1, 20),
        max_occ,
        threads,
        sort_order,
        overwrite,
        align: AlignConfig {
            minid,
            maxindel,
            qtrim_mode,
            trimq,
            untrim,
            ambig,
            max_insert,
            min_insert,
            max_chains: 24,
        },
        cmdline,
    };

    let stats = run_map(&cfg).map_err(|e| format!("map failed: {}", e))?;
    let pct = if stats.total_reads == 0 {
        0.0
    } else {
        100.0 * (stats.mapped_reads as f64) / (stats.total_reads as f64)
    };
    let rps = if stats.map_secs > 0.0 {
        stats.total_reads as f64 / stats.map_secs
    } else {
        0.0
    };
    eprintln!(
        "[bbmap-rs map] contigs={} ref_bp={} index={:.2}s | reads={} mapped={} ({:.2}%) proper_pairs={} secondary={} map={:.2}s ({:.0} reads/s)",
        stats.contigs,
        stats.total_ref_bp,
        stats.index_secs,
        stats.total_reads,
        stats.mapped_reads,
        pct,
        stats.proper_pairs,
        stats.secondary_alns,
        stats.map_secs,
        rps
    );
    Ok(())
}

fn cmd_index(parsed: &ParsedArgs) -> Result<(), String> {
    parsed.validate_keys(
        "index",
        &[
            "ref",
            "reference",
            "in",
            "out",
            "index",
            "path",
            "k",
            "w",
            "bits",
            "bits-per-kmer",
            "max-ram",
            "maxram",
            "threads",
            "t",
            "ow",
            "overwrite",
        ],
        &["ow", "overwrite", "help", "version"],
    )?;
    let ref_path = parsed
        .get(&["ref", "reference", "in"])
        .ok_or("index requires ref=<host.fa>")?;
    let out_path = parsed
        .get(&["out", "index", "path"])
        .ok_or("index requires out=<host.bbidx>")?;
    let k: usize = parsed
        .get(&["k"])
        .map(|s| s.parse().map_err(|_| format!("invalid k: {}", s)))
        .transpose()?
        .unwrap_or(31);
    let w: usize = parsed
        .get(&["w"])
        .map(|s| s.parse().map_err(|_| format!("invalid w: {}", s)))
        .transpose()?
        .unwrap_or(0);
    let bits_per_kmer: usize = parsed
        .get(&["bits", "bits-per-kmer"])
        .map(|s| s.parse().map_err(|_| format!("invalid bits: {}", s)))
        .transpose()?
        .unwrap_or(14);
    let max_ram_bytes = parsed
        .get(&["max-ram", "maxram"])
        .map(parse_bytes)
        .transpose()?
        .unwrap_or(3_500_000_000);
    let threads: usize = parsed
        .get(&["threads", "t"])
        .map(|s| s.parse().map_err(|_| format!("invalid threads: {}", s)))
        .transpose()?
        .unwrap_or(2);
    let overwrite = parse_overwrite(parsed)?;
    check_overwrite(out_path, overwrite).map_err(|e| format!("index failed: {}", e))?;

    let t0 = std::time::Instant::now();
    let idx_cfg = DehostIndexConfig {
        k,
        w,
        bits_per_kmer,
        max_ram_bytes,
        threads,
    };
    let idx = BlockedBloomIndex::build_from_fasta(ref_path, &idx_cfg)
        .map_err(|e| format!("index build failed: {}", e))?;
    idx.save(out_path)
        .map_err(|e| format!("failed to write {}: {}", out_path, e))?;
    eprintln!(
        "[bbmap-rs index] ref_bp={} k={} w={} probes={} blocks={} size={:.2}MB time={:.2}s -> {}",
        idx.ref_bp,
        idx.k,
        idx.w,
        idx.k_probes,
        idx.num_blocks,
        idx.size_bytes() as f64 / (1024.0 * 1024.0),
        t0.elapsed().as_secs_f64(),
        out_path
    );
    Ok(())
}

fn cmd_dehost(parsed: &ParsedArgs) -> Result<(), String> {
    parsed.validate_keys(
        "dehost",
        &[
            "path",
            "index",
            "ref",
            "reference",
            "in",
            "in1",
            "in2",
            "outu",
            "outu1",
            "out",
            "outu2",
            "outm",
            "outm1",
            "outm2",
            "k",
            "w",
            "bits",
            "bits-per-kmer",
            "max-ram",
            "maxram",
            "threads",
            "t",
            "min-hits",
            "minhits",
            "min-id",
            "minid",
            "save-index",
            "saveindex",
            "interleaved",
            "int",
            "ow",
            "overwrite",
            "nodisk",
            "pigz",
            "unpigz",
            "usejni",
        ],
        &[
            "interleaved",
            "int",
            "single",
            "ow",
            "overwrite",
            "nodisk",
            "help",
            "version",
        ],
    )?;
    let ref_or_idx = parsed
        .get(&["path", "index", "ref", "reference"])
        .ok_or("dehost requires path=<host.bbidx|host.fa> or ref=<host.fa>")?;
    let in1 = parsed
        .get(&["in", "in1"])
        .ok_or("dehost requires in=<reads.fq> or in1=<R1.fq>")?;
    let in2 = parsed.get(&["in2"]);

    let outu1 = parsed.get(&["outu", "outu1", "out"]);
    let outu2 = parsed.get(&["outu2"]);
    let outm1 = parsed.get(&["outm", "outm1"]);
    let outm2 = parsed.get(&["outm2"]);

    if outu1.is_none() && outm1.is_none() {
        return Err("dehost requires at least outu=<clean.fq> or outm=<host.fq>".to_string());
    }

    let k: usize = parsed
        .get(&["k"])
        .map(|s| s.parse().map_err(|_| format!("invalid k: {}", s)))
        .transpose()?
        .unwrap_or(31);
    let w: usize = parsed
        .get(&["w"])
        .map(|s| s.parse().map_err(|_| format!("invalid w: {}", s)))
        .transpose()?
        .unwrap_or(0);
    let bits_per_kmer: usize = parsed
        .get(&["bits", "bits-per-kmer"])
        .map(|s| s.parse().map_err(|_| format!("invalid bits: {}", s)))
        .transpose()?
        .unwrap_or(14);
    let max_ram_bytes = parsed
        .get(&["max-ram", "maxram"])
        .map(parse_bytes)
        .transpose()?
        .unwrap_or(3_500_000_000);
    let threads: usize = parsed
        .get(&["threads", "t"])
        .map(|s| s.parse().map_err(|_| format!("invalid threads: {}", s)))
        .transpose()?
        .unwrap_or(2);
    let min_hits: usize = parsed
        .get(&["min-hits", "minhits"])
        .map(|s| s.parse().map_err(|_| format!("invalid min-hits: {}", s)))
        .transpose()?
        .unwrap_or(2);
    let min_id = parsed
        .get(&["min-id", "minid"])
        .map(parse_minid)
        .transpose()?
        .unwrap_or(0.90);
    let save_idx = parsed.get(&["save-index", "saveindex"]);

    let interleaved = if parsed.has_flag(&["single"]) {
        Some(false)
    } else if let Some(iv) = parsed.get(&["interleaved", "int"]) {
        parse_bool(iv)
    } else if parsed.has_flag(&["interleaved", "int"]) {
        Some(true)
    } else {
        None
    };

    let overwrite = parse_overwrite(parsed)?;
    for p in [outu1, outu2, outm1, outm2, save_idx].into_iter().flatten() {
        check_overwrite(p, overwrite).map_err(|e| format!("dehost failed: {}", e))?;
    }

    let t0 = std::time::Instant::now();
    let idx_cfg = DehostIndexConfig {
        k,
        w,
        bits_per_kmer,
        max_ram_bytes,
        threads,
    };
    let index = resolve_dehost_index(ref_or_idx, &idx_cfg, save_idx)?;
    let idx_secs = t0.elapsed().as_secs_f64();

    let t1 = std::time::Instant::now();
    let mut input =
        ReadInput::open(in1, in2, interleaved).map_err(|e| format!("failed to open input: {}", e))?;
    let outu = SplitWriter::open_with_overwrite(outu1, outu2, overwrite)
        .map_err(|e| format!("failed to open outu: {}", e))?;
    let outm = SplitWriter::open_with_overwrite(outm1, outm2, overwrite)
        .map_err(|e| format!("failed to open outm: {}", e))?;
    let filter_cfg = DehostFilterConfig {
        min_hits,
        min_id,
        threads,
    };
    let stats = run_dehost(&index, &mut input, outu, outm, &filter_cfg)
        .map_err(|e| format!("dehost failed: {}", e))?;
    let run_secs = t1.elapsed().as_secs_f64();
    let rps = if run_secs > 0.0 {
        stats.total_reads as f64 / run_secs
    } else {
        0.0
    };
    let host_pct = if stats.total_reads == 0 {
        0.0
    } else {
        100.0 * (stats.host_reads as f64) / (stats.total_reads as f64)
    };
    eprintln!(
        "[bbmap-rs dehost] index={:.2}s size={:.2}MB (k={},w={}) | reads={} clean={} host={} ({:.2}%) time={:.2}s ({:.0} reads/s)",
        idx_secs,
        index.size_bytes() as f64 / (1024.0 * 1024.0),
        index.k,
        index.w,
        stats.total_reads,
        stats.clean_reads,
        stats.host_reads,
        host_pct,
        run_secs,
        rps
    );
    Ok(())
}

fn main() {
    let raw_args: Vec<String> = std::env::args().collect();
    if raw_args.len() <= 1
        || matches!(raw_args[1].as_str(), "-h" | "--help" | "help")
    {
        print_usage();
        return;
    }
    if matches!(raw_args[1].as_str(), "-V" | "--version") {
        println!("bbmap-rs 0.1.0");
        return;
    }

    let cmdline = raw_args.join(" ");
    let (subcmd, rest) = match raw_args[1].as_str() {
        "map" | "dehost" | "index" => (Some(raw_args[1].as_str()), &raw_args[2..]),
        _ => (None, &raw_args[1..]),
    };

    let parsed = match parse_args(rest) {
        Ok(p) => p,
        Err(e) => {
            eprintln!("[ERROR] {}", e);
            process::exit(1);
        }
    };

    if parsed.has_flag(&["help"]) {
        print_usage();
        return;
    }

    let mode = match subcmd {
        Some(m) => m,
        None => {
            // Auto-dispatch bare BBTools invocations: outu=/outm=/path= without covstats/SAM => dehost.
            if parsed.get(&["outu", "outu1", "outm", "outm1", "path"]).is_some()
                && parsed.get(&["covstats", "covhist"]).is_none()
            {
                "dehost"
            } else {
                "map"
            }
        }
    };

    let res = match mode {
        "map" => cmd_map(&parsed, cmdline),
        "dehost" => cmd_dehost(&parsed),
        "index" => cmd_index(&parsed),
        other => Err(format!("unknown subcommand: {}", other)),
    };

    if let Err(e) = res {
        eprintln!("[ERROR] {}", e);
        process::exit(1);
    }
}
