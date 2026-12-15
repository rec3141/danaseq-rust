//! Auto-discovering parsers across Read QC, Alignment, Assembly/Binning, Taxonomy, MGE, and Function tools.

use std::collections::BTreeMap;
use std::io::BufRead;
use std::path::{Path, PathBuf};

use crate::io::{
    discover_candidate_files, open_text_reader, peek_head_lines, read_text_bounded,
    MAX_REPORT_READ_BYTES,
};
use crate::json::{parse_json, JsonValue};
use crate::model::*;

/// Parsed payload yielded by sniffing and parsing a single file.
enum ParsedFile {
    Fastqc(FastqcEntry),
    Fastprep(FastprepEntry),
    Filtlong(FiltlongEntry),
    RrnaSort(RrnaSortEntry),
    Flagstat(FlagstatEntry),
    Covstats(CovstatsEntry),
    Featcount(Vec<FeatcountEntry>),
    AssemblyStats(Vec<AssemblyStatsEntry>),
    Checkm2(Vec<Checkm2Entry>),
    Mimag(Vec<MimagEntry>),
    Eukscreen(EukscreenEntry),
    StarMetrics(StarMetricsEntry),
    Kraken(KrakenReport),
    MgePart(MgeSummary),
    BgcDefense(Vec<BgcDefenseMag>),
    Kegg(KeggMatrix),
}

/// Scans one or more directories/files in parallel and aggregates all recognized QC reports.
pub fn scan_paths(
    inputs: &[PathBuf],
    threads: usize,
    max_depth: usize,
    title: String,
) -> ReportData {
    let candidates = discover_candidate_files(inputs, max_depth);
    let mut report = ReportData {
        title,
        input_dirs: inputs.iter().map(|p| p.display().to_string()).collect(),
        files_scanned: candidates.len(),
        ..Default::default()
    };

    if candidates.is_empty() {
        return report;
    }

    let n_threads = threads.max(1).min(candidates.len());
    let per_file_results: Vec<Option<Result<ParsedFile, String>>> = if n_threads == 1 {
        candidates.iter().map(|p| try_parse_file(p)).collect()
    } else {
        let mut results: Vec<Option<Result<ParsedFile, String>>> =
            (0..candidates.len()).map(|_| None).collect();
        let chunk_size = (candidates.len() + n_threads - 1) / n_threads;
        std::thread::scope(|s| {
            for (c_chunk, r_chunk) in candidates
                .chunks(chunk_size)
                .zip(results.chunks_mut(chunk_size))
            {
                s.spawn(move || {
                    for (path, slot) in c_chunk.iter().zip(r_chunk.iter_mut()) {
                        *slot = try_parse_file(path);
                    }
                });
            }
        });
        results
    };

    let mut mge_by_sample: BTreeMap<String, MgeSummary> = BTreeMap::new();

    for res in per_file_results.into_iter().flatten() {
        match res {
            Ok(parsed) => {
                report.files_parsed += 1;
                match parsed {
                    ParsedFile::Fastqc(e) => report.fastqc.push(e),
                    ParsedFile::Fastprep(e) => report.fastprep.push(e),
                    ParsedFile::Filtlong(e) => report.filtlong.push(e),
                    ParsedFile::RrnaSort(e) => report.rrna_sort.push(e),
                    ParsedFile::Flagstat(e) => report.flagstat.push(e),
                    ParsedFile::Covstats(e) => report.covstats.push(e),
                    ParsedFile::Featcount(v) => report.featcount.extend(v),
                    ParsedFile::AssemblyStats(v) => report.assembly_stats.extend(v),
                    ParsedFile::Checkm2(v) => report.checkm2.extend(v),
                    ParsedFile::Mimag(v) => report.mimag.extend(v),
                    ParsedFile::Eukscreen(e) => report.eukscreen.push(e),
                    ParsedFile::StarMetrics(e) => report.star_metrics.push(e),
                    ParsedFile::Kraken(e) => report.kraken.push(e),
                    ParsedFile::MgePart(part) => {
                        let entry = mge_by_sample
                            .entry(part.sample.clone())
                            .or_insert_with(|| MgeSummary {
                                sample: part.sample.clone(),
                                ..Default::default()
                            });
                        entry.source_files.extend(part.source_files);
                        entry.classify_total += part.classify_total;
                        entry.chromosome += part.chromosome;
                        entry.plasmid += part.plasmid;
                        entry.virus += part.virus;
                        entry.provirus += part.provirus;
                        entry.total_islands += part.total_islands;
                        entry.total_island_bp += part.total_island_bp;
                        entry.integron_replicons += part.integron_replicons;
                        entry.integron_complete += part.integron_complete;
                        entry.integron_calin += part.integron_calin;
                        entry.integron_in0 += part.integron_in0;
                    }
                    ParsedFile::BgcDefense(v) => report.bgc_defense.extend(v),
                    ParsedFile::Kegg(e) => report.kegg.push(e),
                }
            }
            Err(warn) => report.warnings.push(warn),
        }
    }

    report.mge = mge_by_sample.into_values().collect();
    deduplicate_fastqc_entries(&mut report.fastqc);
    report.sort_deterministic();
    report
}

/// Extracts `(canonical_parent, pair_stem, is_json)` when `source_file` is a recognizable
/// FastQC text or JSON report filename that can form a sibling text/JSON pair.
fn fastqc_pair_key(source_file: &str) -> Option<(String, String, bool)> {
    let p = Path::new(source_file);
    let fname = p.file_name()?.to_string_lossy().to_ascii_lowercase();
    let base = fname.strip_suffix(".gz").unwrap_or(&fname);
    let (prefix, is_json) = if base == "fastqc_data.txt" {
        ("", false)
    } else if let Some(stem) = base
        .strip_suffix(".fastqc_data.txt")
        .or_else(|| base.strip_suffix("_fastqc_data.txt"))
    {
        (stem, false)
    } else if base == "fastqc_summary.json" {
        ("", true)
    } else if let Some(stem) = base
        .strip_suffix(".fastqc_summary.json")
        .or_else(|| base.strip_suffix("_fastqc_summary.json"))
    {
        (stem, true)
    } else {
        return None;
    };
    let parent_key = p
        .parent()
        .map(|d| {
            let dir = if d.as_os_str().is_empty() {
                Path::new(".")
            } else {
                d
            };
            std::fs::canonicalize(dir)
                .unwrap_or_else(|_| dir.to_path_buf())
                .to_string_lossy()
                .into_owned()
        })
        .unwrap_or_default();
    Some((parent_key, prefix.to_string(), is_json))
}

/// Deduplicates only matching sibling FastQC text and JSON reports emitted for the same job
/// (e.g. `fastqc_data.txt` + `fastqc_summary.json` in one directory, or matching `<stem>` pairs),
/// preferring the richer JSON summary while preserving independent same-sample JSON or text reports.
fn deduplicate_fastqc_entries(entries: &mut Vec<FastqcEntry>) {
    if entries.len() <= 1 {
        return;
    }
    let mut pairs: BTreeMap<(String, String, String), (Option<FastqcEntry>, Option<FastqcEntry>)> =
        BTreeMap::new();
    let mut kept: Vec<FastqcEntry> = Vec::with_capacity(entries.len());

    for entry in entries.drain(..) {
        let Some((parent_key, pair_stem, is_json)) = fastqc_pair_key(&entry.source_file) else {
            kept.push(entry);
            continue;
        };
        let key = (parent_key, pair_stem, entry.sample.clone());
        let slot = pairs.entry(key).or_insert((None, None));
        if is_json {
            if slot.0.is_none() {
                slot.0 = Some(entry);
            } else {
                kept.push(entry);
            }
        } else if slot.1.is_none() {
            slot.1 = Some(entry);
        } else {
            kept.push(entry);
        }
    }

    for (_, (json_opt, text_opt)) in pairs {
        match (json_opt, text_opt) {
            (Some(mut json_e), Some(text_e)) => {
                if json_e.per_base_mean_q.is_empty() && !text_e.per_base_mean_q.is_empty() {
                    json_e.per_base_mean_q = text_e.per_base_mean_q;
                }
                kept.push(json_e);
            }
            (Some(json_e), None) => kept.push(json_e),
            (None, Some(text_e)) => kept.push(text_e),
            (None, None) => {}
        }
    }
    *entries = kept;
}

/// Derives a readable sample label from a file path when the file does not embed one.
pub fn derive_sample_name(path: &Path) -> String {
    let fname = path
        .file_name()
        .map(|s| s.to_string_lossy().into_owned())
        .unwrap_or_else(|| "sample".to_string());
    let base = fname.strip_suffix(".gz").unwrap_or(&fname);
    let generic_names = [
        "fastqc_data.txt",
        "fastqc_summary.json",
        "qc.json",
        "stats.json",
        "quality_report.tsv",
        "mimag_report.tsv",
        "star_metrics.json",
        "star-metric.tsv",
        "star_metric.tsv",
        "mag_summary.tsv",
        "covstats.txt",
        "flagstat.txt",
        "classify.tsv",
        "islands.tsv",
        "integrons.tsv",
        "integrons_summary.tsv",
        "virus_summary.tsv",
        "plasmid_summary.tsv",
        "modules.tsv",
        "completeness.tsv",
        "kegg_modules.tsv",
        "eukscreen.tsv",
        "tiara.tsv",
        "kraken2.report",
        "report.txt",
    ];
    let lower = base.to_ascii_lowercase();
    if generic_names.contains(&lower.as_str()) {
        if let Some(parent) = path.parent().and_then(|p| p.file_name()) {
            let p_str = parent.to_string_lossy();
            let cleaned = p_str.strip_suffix("_fastqc").unwrap_or(&p_str);
            if !cleaned.is_empty() && cleaned != "." && cleaned != "/" {
                return cleaned.to_string();
            }
        }
    }

    // Strip common report suffixes to expose the sample stem.
    let suffixes = [
        ".covstats.txt",
        ".assembly_stats.txt",
        ".flagstat.txt",
        ".flagstat",
        ".kraken2.report",
        ".kraken.report",
        ".taxkmer.report",
        ".report.tsv",
        ".report.txt",
        ".report",
        ".summary",
        ".fastqc_summary.json",
        ".qc.json",
        ".stats.json",
        ".tsv",
        ".txt",
        ".json",
    ];
    for suf in suffixes {
        if lower.ends_with(suf) && base.len() > suf.len() {
            return base[..base.len() - suf.len()].to_string();
        }
    }
    base.to_string()
}

/// Sniffs and parses a single candidate file. Returns `None` when the file is not a recognized QC format.
fn try_parse_file(path: &Path) -> Option<Result<ParsedFile, String>> {
    let head = match peek_head_lines(path, 16, 16 * 1024) {
        Ok(lines) if !lines.is_empty() => lines,
        _ => return None,
    };

    let first_non_empty = head.iter().find(|l| !l.trim().is_empty())?;
    let trimmed0 = first_non_empty.trim();

    // 1. JSON formats (fast header-key sniff avoids parsing unrelated large JSON files)
    if trimmed0.starts_with('{') {
        let has_known_key = head.iter().any(|l| {
            l.contains("\"fastqc-rs\"")
                || l.contains("\"fastprep-rs\"")
                || l.contains("\"kept_reads\"")
                || l.contains("\"total_reads\"")
                || l.contains("\"rrna_reads\"")
                || l.contains("\"by_binner\"")
                || l.contains("\"primary_binner\"")
                || l.contains("\"eligible_totals\"")
        });
        if has_known_key {
            return try_parse_json_file(path);
        }
        return None;
    }

    // 2. FastQC data.txt
    if trimmed0.starts_with("##FastQC") {
        return Some(parse_fastqc_data(path).map(ParsedFile::Fastqc));
    }

    // 3. samtools flagstat
    if head
        .iter()
        .any(|l| l.contains("in total (QC-passed reads + QC-failed reads)"))
    {
        return Some(parse_flagstat(path).map(ParsedFile::Flagstat));
    }

    // 4. Tab-delimited reports with known headers
    let header_cols: Vec<&str> = first_non_empty.split('\t').map(|s| s.trim()).collect();

    // 4a. BBMap covstats.txt
    if header_cols.len() >= 6
        && (header_cols[0] == "#ID" || header_cols[0] == "ID")
        && header_cols.iter().any(|&c| c == "Avg_fold")
        && header_cols.iter().any(|&c| c == "Covered_percent")
    {
        return Some(parse_covstats(path).map(ParsedFile::Covstats));
    }

    // 4b. dedupe-rs / statswrapper assembly stats
    if header_cols.len() >= 8
        && header_cols[0] == "n_scaffolds"
        && header_cols.iter().any(|&c| c == "scaf_bp")
        && header_cols.iter().any(|&c| c == "scaf_N50")
    {
        return Some(parse_assembly_stats(path).map(ParsedFile::AssemblyStats));
    }

    // 4c. checkm-rs mimag_report.tsv
    if header_cols.len() >= 10
        && header_cols[0] == "Name"
        && header_cols.iter().any(|&c| c == "Completeness")
        && (header_cols.iter().any(|&c| c == "MIMAG_Tier")
            || header_cols.iter().any(|&c| c == "Has_16S"))
    {
        return Some(parse_mimag_report(path).map(ParsedFile::Mimag));
    }

    // 4d. CheckM2 quality_report.tsv
    if header_cols.len() >= 5
        && header_cols[0] == "Name"
        && header_cols.iter().any(|&c| c == "Completeness")
        && header_cols.iter().any(|&c| c == "Contamination")
        && (header_cols.iter().any(|&c| c == "Genome_Size")
            || header_cols.iter().any(|&c| c == "Completeness_Model_Used"))
    {
        return Some(parse_checkm2_report(path).map(ParsedFile::Checkm2));
    }

    // 4e. eukscreen-rs / tiara TSV
    if header_cols.len() >= 2
        && header_cols[0] == "sequence_id"
        && header_cols[1] == "class_fst_stage"
    {
        return Some(parse_eukscreen(path).map(ParsedFile::Eukscreen));
    }

    // 4f. featcount-rs / featureCounts .summary
    if header_cols.len() >= 2
        && header_cols[0] == "Status"
        && head.iter().skip(1).any(|l| l.starts_with("Assigned\t"))
    {
        return Some(parse_featcount_summary(path).map(ParsedFile::Featcount));
    }

    // 4g. bgc-defense-rs mag_summary.tsv
    if header_cols.len() >= 9
        && header_cols[0] == "bin_id"
        && header_cols.iter().any(|&c| c == "defense_count")
        && header_cols.iter().any(|&c| c == "bgc_count")
    {
        return Some(parse_bgc_defense_mag_summary(path).map(ParsedFile::BgcDefense));
    }

    // 4h. mge-scan-rs classify / islands / integrons
    if header_cols.len() >= 7
        && header_cols[0] == "seq_name"
        && header_cols.iter().any(|&c| c == "classification")
        && header_cols.iter().any(|&c| c == "plasmid_score")
    {
        return Some(parse_mge_classify(path).map(ParsedFile::MgePart));
    }
    if header_cols.len() >= 6
        && header_cols[0] == "island_id"
        && header_cols.iter().any(|&c| c == "mean_delta")
        && header_cols.iter().any(|&c| c == "max_z")
    {
        return Some(parse_mge_islands(path).map(ParsedFile::MgePart));
    }
    if header_cols.len() >= 4
        && header_cols[0] == "ID_replicon"
        && header_cols.iter().any(|&c| c == "CALIN")
        && header_cols.iter().any(|&c| c == "complete")
    {
        return Some(parse_mge_integrons_summary(path).map(ParsedFile::MgePart));
    }
    if header_cols.len() >= 8
        && header_cols[0] == "ID_integron"
        && header_cols[1] == "ID_replicon"
        && header_cols.iter().any(|&c| c == "type")
    {
        return Some(parse_mge_integrons_detail(path).map(ParsedFile::MgePart));
    }

    // 4i. keggpath-rs long or wide module completeness matrix
    if header_cols.len() >= 7
        && header_cols[0] == "mag_id"
        && header_cols[1] == "module_id"
        && header_cols.iter().any(|&c| c == "completeness")
    {
        return Some(parse_kegg_long(path).map(ParsedFile::Kegg));
    }
    if header_cols.len() >= 2
        && (header_cols[0] == "mag_id" || header_cols[0] == "bin_id" || header_cols[0] == "MAG")
        && header_cols[1..]
            .iter()
            .filter(|c| looks_like_kegg_module_col(c))
            .count()
            >= 1
    {
        return Some(parse_kegg_wide(path).map(ParsedFile::Kegg));
    }

    // 4j. star-metric.tsv
    if header_cols.len() >= 5
        && header_cols
            .iter()
            .any(|&c| c.eq_ignore_ascii_case("binner") || c.eq_ignore_ascii_case("sample"))
        && header_cols.iter().any(|&c| {
            c.eq_ignore_ascii_case("bp_out_pct")
                || c.eq_ignore_ascii_case("out_bp_pct")
                || c.eq_ignore_ascii_case("contigs_out_pct")
        })
    {
        return Some(parse_star_metric_tsv(path).map(ParsedFile::StarMetrics));
    }

    // 5. Kraken2 / taxkmer-rs 6-col .report (headerless TSV)
    if looks_like_kraken_report(&head) {
        return Some(parse_kraken_report(path).map(ParsedFile::Kraken));
    }

    None
}

fn looks_like_kegg_module_col(col: &str) -> bool {
    let bytes = col.as_bytes();
    if bytes.len() < 6 || bytes[0] != b'M' {
        return false;
    }
    bytes[1..6].iter().all(|b| b.is_ascii_digit())
}

fn looks_like_kraken_report(lines: &[String]) -> bool {
    let mut valid_rows = 0usize;
    let mut has_root_or_domain_or_unclass = false;
    let mut expected_cols: Option<usize> = None;
    for line in lines {
        if line.trim().is_empty() {
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        if cols.len() != 6 && cols.len() != 8 {
            return false;
        }
        if let Some(exp) = expected_cols {
            if cols.len() != exp {
                return false;
            }
        } else {
            expected_cols = Some(cols.len());
        }
        let pct_ok = cols[0]
            .trim()
            .parse::<f64>()
            .map(|v| (0.0..=100.05).contains(&v))
            .unwrap_or(false);
        let clade_ok = cols[1].trim().parse::<u64>().is_ok();
        let direct_ok = cols[2].trim().parse::<u64>().is_ok();
        let (rank_idx, taxid_idx, extra_ok) = if cols.len() == 8 {
            let m_tot = cols[3].trim().parse::<u64>().is_ok();
            let m_dist = cols[4].trim().parse::<u64>().is_ok();
            (5usize, 6usize, m_tot && m_dist)
        } else {
            (3usize, 4usize, true)
        };
        let rank = cols[rank_idx].trim();
        let rank_ok = is_valid_kraken_rank(rank);
        let taxid_ok = cols[taxid_idx].trim().parse::<u64>().is_ok();
        if !(pct_ok && clade_ok && direct_ok && extra_ok && rank_ok && taxid_ok) {
            return false;
        }
        if matches!(rank, "U" | "R" | "D" | "K" | "P") {
            has_root_or_domain_or_unclass = true;
        }
        valid_rows += 1;
    }
    valid_rows >= 1 && has_root_or_domain_or_unclass
}

fn is_valid_kraken_rank(rank: &str) -> bool {
    if rank.is_empty() || rank.len() > 3 {
        return false;
    }
    let bytes = rank.as_bytes();
    matches!(
        bytes[0],
        b'U' | b'R' | b'D' | b'K' | b'P' | b'C' | b'O' | b'F' | b'G' | b'S' | b'-'
    ) && bytes[1..].iter().all(|b| b.is_ascii_digit())
}

fn try_parse_json_file(path: &Path) -> Option<Result<ParsedFile, String>> {
    let text = match read_text_bounded(path, MAX_REPORT_READ_BYTES) {
        Ok(t) => t,
        Err(e) => return Some(Err(format!("{}: read error: {e}", path.display()))),
    };
    let val = match parse_json(&text) {
        Ok(v) => v,
        Err(_) => return None,
    };
    let obj = val.as_obj()?;

    // fastqc_summary.json
    if obj.get("tool").and_then(|v| v.as_str()) == Some("fastqc-rs")
        && obj.contains_key("basic_statistics")
    {
        return Some(parse_fastqc_json(&val, path).map(ParsedFile::Fastqc));
    }

    // fastprep-rs qc.json
    if obj.get("tool").and_then(|v| v.as_str()) == Some("fastprep-rs")
        && obj.contains_key("stages")
    {
        return Some(parse_fastprep_json(&val, path).map(ParsedFile::Fastprep));
    }

    // filtlong-rs stats JSON
    if obj.contains_key("total_reads")
        && obj.contains_key("input_bases")
        && obj.contains_key("kept_reads")
        && (obj.contains_key("nano_hq_unfit_reads") || obj.contains_key("low_mean_q_reads"))
    {
        return Some(parse_filtlong_json(&val, path).map(ParsedFile::Filtlong));
    }

    // rrna-sort-rs stats JSON
    if obj.contains_key("rrna_reads")
        && obj.contains_key("other_reads")
        && obj.contains_key("rrna_pct")
    {
        return Some(parse_rrna_sort_json(&val, path).map(ParsedFile::RrnaSort));
    }

    // vizprep-rs star_metrics.json
    if obj.contains_key("by_binner")
        && (obj.contains_key("primary_binner") || obj.contains_key("eligible_totals"))
    {
        return Some(parse_star_metrics_json(&val, path).map(ParsedFile::StarMetrics));
    }

    None
}

fn parse_fastqc_json(val: &JsonValue, path: &Path) -> Result<FastqcEntry, String> {
    let bs = val
        .get("basic_statistics")
        .ok_or_else(|| format!("{}: missing basic_statistics", path.display()))?;
    let filename = bs
        .get_str("filename")
        .map(String::from)
        .unwrap_or_else(|| derive_sample_name(path));
    let sample = clean_fastq_sample_name(&filename);
    let mut module_statuses = BTreeMap::new();
    if let Some(ms) = val.get("module_statuses").and_then(|v| v.as_obj()) {
        for (k, v) in ms {
            if let Some(s) = v.as_str() {
                module_statuses.insert(k.clone(), s.to_string());
            }
        }
    }
    let mut per_base_mean_q = Vec::new();
    if let Some(arr) = val.get("per_base_mean_q").and_then(|v| v.as_array()) {
        for item in arr {
            if let Some(q) = item.as_f64() {
                per_base_mean_q.push(q);
            }
        }
    }

    Ok(FastqcEntry {
        sample,
        source_file: path.display().to_string(),
        filename,
        total_sequences: bs.get_u64("total_sequences").unwrap_or(0),
        total_bases: bs.get_u64("total_bases").unwrap_or(0),
        gc_pct: bs.get_f64("gc_pct").unwrap_or(0.0),
        q20_pct: bs.get_f64("q20_pct"),
        q30_pct: bs.get_f64("q30_pct"),
        mean_q: bs.get_f64("mean_q"),
        min_len: bs.get_u64("min_length").unwrap_or(0),
        max_len: bs.get_u64("max_length").unwrap_or(0),
        poor_quality: bs.get_u64("poor_quality_sequences").unwrap_or(0),
        module_statuses,
        per_base_mean_q,
    })
}

fn parse_fastqc_range(token: &str) -> Option<(u64, u64)> {
    let t = token.trim();
    if let Some((a, b)) = t.split_once('-') {
        let lo = a.trim().parse::<u64>().ok()?;
        let hi = b.trim().parse::<u64>().ok()?;
        Some((lo, hi.max(lo)))
    } else {
        let v = t.parse::<u64>().ok()?;
        Some((v, v))
    }
}

/// Average base overlap of `[1..=L]` with `[b_lo..=b_hi]` for `L` uniformly distributed in `[l_lo..=l_hi]`.
fn expected_bin_base_overlap(b_lo: u64, b_hi: u64, l_lo: u64, l_hi: u64) -> f64 {
    if l_hi < b_lo {
        return 0.0;
    }
    let width = (b_hi - b_lo + 1) as f64;
    if l_lo >= b_hi {
        return width;
    }
    let span = (l_hi - l_lo + 1) as f64;
    let mut sum = 0.0f64;
    let ramp_lo = l_lo.max(b_lo);
    let ramp_hi = l_hi.min(b_hi);
    if ramp_lo <= ramp_hi {
        let n_ramp = (ramp_hi - ramp_lo + 1) as f64;
        let first = (ramp_lo - b_lo + 1) as f64;
        let last = (ramp_hi - b_lo + 1) as f64;
        sum += 0.5 * n_ramp * (first + last);
    }
    if l_hi > b_hi {
        let full_lo = l_lo.max(b_hi + 1);
        let n_full = (l_hi - full_lo + 1) as f64;
        sum += n_full * width;
    }
    sum / span
}

fn parse_fastqc_data(path: &Path) -> Result<FastqcEntry, String> {
    let reader = open_text_reader(path)
        .map_err(|e| format!("{}: open failed: {e}", path.display()))?;
    let mut filename = derive_sample_name(path);
    let mut total_sequences = 0u64;
    let mut total_bases = 0u64;
    let mut gc_pct = 0.0f64;
    let mut min_len = 0u64;
    let mut max_len = 0u64;
    let mut poor_quality = 0u64;
    let mut module_statuses = BTreeMap::new();
    let mut per_base_mean_q = Vec::new();
    let mut per_base_bins: Vec<(u64, u64, f64)> = Vec::new();
    let mut length_bins: Vec<(u64, u64, f64)> = Vec::new();
    let mut current_module = String::new();

    for line_res in reader.lines() {
        let line = line_res.map_err(|e| format!("{}: read error: {e}", path.display()))?;
        if let Some(rest) = line.strip_prefix(">>") {
            if rest == "END_MODULE" {
                current_module.clear();
            } else if let Some((mod_name, status)) = rest.split_once('\t') {
                current_module = mod_name.trim().to_string();
                module_statuses.insert(current_module.clone(), status.trim().to_ascii_uppercase());
            }
            continue;
        }
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        if current_module == "Basic Statistics" {
            if let Some((k, v)) = line.split_once('\t') {
                let v = v.trim();
                match k.trim() {
                    "Filename" => filename = v.to_string(),
                    "Total Sequences" => total_sequences = v.parse().unwrap_or(0),
                    "Total Bases" => total_bases = parse_human_bases(v),
                    "Sequences flagged as poor quality" => poor_quality = v.parse().unwrap_or(0),
                    "Sequence length" => {
                        if let Some((a, b)) = v.split_once('-') {
                            min_len = a.trim().parse().unwrap_or(0);
                            max_len = b.trim().parse().unwrap_or(min_len);
                        } else {
                            let l = v.parse().unwrap_or(0);
                            min_len = l;
                            max_len = l;
                        }
                    }
                    "%GC" => gc_pct = v.parse().unwrap_or(0.0),
                    _ => {}
                }
            }
        } else if current_module == "Per base sequence quality" {
            let mut cols = line.split('\t');
            let base_tok = cols.next().unwrap_or("");
            if let Some(mean_s) = cols.next() {
                if let Ok(q) = mean_s.trim().parse::<f64>() {
                    per_base_mean_q.push(q);
                    if let Some((lo, hi)) = parse_fastqc_range(base_tok) {
                        per_base_bins.push((lo, hi, q));
                    }
                }
            }
        } else if current_module == "Sequence Length Distribution" {
            let mut cols = line.split('\t');
            let len_tok = cols.next().unwrap_or("");
            if let Some(cnt_s) = cols.next() {
                if let (Some((lo, hi)), Ok(cnt)) =
                    (parse_fastqc_range(len_tok), cnt_s.trim().parse::<f64>())
                {
                    if cnt > 0.0 {
                        length_bins.push((lo, hi, cnt));
                    }
                }
            }
        }
    }

    let mean_q = if !per_base_bins.is_empty() && !length_bins.is_empty() {
        let mut w_sum = 0.0f64;
        let mut q_sum = 0.0f64;
        for &(b_lo, b_hi, q) in &per_base_bins {
            let mut bases_in_bin = 0.0f64;
            for &(l_lo, l_hi, cnt) in &length_bins {
                bases_in_bin += cnt * expected_bin_base_overlap(b_lo, b_hi, l_lo, l_hi);
            }
            w_sum += bases_in_bin;
            q_sum += bases_in_bin * q;
        }
        if w_sum > 0.0 {
            Some(q_sum / w_sum)
        } else {
            Some(per_base_mean_q.iter().sum::<f64>() / per_base_mean_q.len() as f64)
        }
    } else if !per_base_bins.is_empty() {
        let mut w_sum = 0.0f64;
        let mut q_sum = 0.0f64;
        for &(b_lo, b_hi, q) in &per_base_bins {
            let w = (b_hi - b_lo + 1) as f64;
            w_sum += w;
            q_sum += w * q;
        }
        Some(q_sum / w_sum)
    } else if !per_base_mean_q.is_empty() {
        Some(per_base_mean_q.iter().sum::<f64>() / per_base_mean_q.len() as f64)
    } else {
        None
    };

    Ok(FastqcEntry {
        sample: clean_fastq_sample_name(&filename),
        source_file: path.display().to_string(),
        filename,
        total_sequences,
        total_bases,
        gc_pct,
        q20_pct: None,
        q30_pct: None,
        mean_q,
        min_len,
        max_len,
        poor_quality,
        module_statuses,
        per_base_mean_q,
    })
}

fn parse_human_bases(s: &str) -> u64 {
    let parts: Vec<&str> = s.split_whitespace().collect();
    if parts.is_empty() {
        return 0;
    }
    let val: f64 = parts[0].parse().unwrap_or(0.0);
    let mult = match parts.get(1).copied().unwrap_or("") {
        "Gbp" | "Gb" => 1e9,
        "Mbp" | "Mb" => 1e6,
        "kbp" | "Kbp" | "kb" => 1e3,
        _ => 1.0,
    };
    (val * mult).round().max(0.0) as u64
}

fn clean_fastq_sample_name(name: &str) -> String {
    let mut s = name.to_string();
    for suf in [".fastq.gz", ".fq.gz", ".fastq", ".fq", "_fastqc"] {
        if let Some(stripped) = s.strip_suffix(suf) {
            s = stripped.to_string();
        }
    }
    s
}

fn parse_fastprep_json(val: &JsonValue, path: &Path) -> Result<FastprepEntry, String> {
    let st = val
        .get("stages")
        .ok_or_else(|| format!("{}: missing stages object", path.display()))?;
    let pre = val.get("pre_qc");
    let post = val.get("post_qc");

    let sample = val
        .get_str("sample")
        .map(String::from)
        .unwrap_or_else(|| derive_sample_name(path));

    Ok(FastprepEntry {
        sample,
        source_file: path.display().to_string(),
        raw_pairs: st.get_u64("raw_pairs").unwrap_or(0),
        pairs_after_dedupe: st.get_u64("pairs_after_dedupe").unwrap_or(0),
        pairs_after_filter: st.get_u64("pairs_after_filter").unwrap_or(0),
        pairs_after_qtrim: st.get_u64("pairs_after_qtrim").unwrap_or(0),
        merged_pairs: st.get_u64("merged_pairs").unwrap_or(0),
        unmerged_pairs: st.get_u64("unmerged_pairs").unwrap_or(0),
        dup_rate: st.get_f64("duplication_rate").unwrap_or(0.0),
        adapter_hit_rate: st.get_f64("adapter_hit_rate").unwrap_or(0.0),
        phix_hit_rate: st.get_f64("phix_artifact_hit_rate").unwrap_or(0.0),
        low_entropy_rate: st.get_f64("low_entropy_rate").unwrap_or(0.0),
        survival_rate: st.get_f64("pair_survival_rate").unwrap_or(0.0),
        merge_rate: st.get_f64("merge_rate").unwrap_or(0.0),
        pre_q30_pct: pre.and_then(|v| v.get_f64("q30_pct")),
        post_q30_pct: post.and_then(|v| v.get_f64("q30_pct")),
        pre_gc_pct: pre.and_then(|v| v.get_f64("gc_pct")),
        post_gc_pct: post.and_then(|v| v.get_f64("gc_pct")),
        insert_size_mean: st.get_f64("insert_size_mean"),
    })
}

fn parse_filtlong_json(val: &JsonValue, path: &Path) -> Result<FiltlongEntry, String> {
    let sample = val
        .get_str("sample")
        .map(String::from)
        .unwrap_or_else(|| derive_sample_name(path));
    Ok(FiltlongEntry {
        sample,
        source_file: path.display().to_string(),
        total_reads: val.get_u64("total_reads").unwrap_or(0),
        input_bases: val.get_u64("input_bases").unwrap_or(0),
        passing_reads: val.get_u64("passing_reads").unwrap_or(0),
        passing_bases: val.get_u64("passing_bases").unwrap_or(0),
        kept_reads: val.get_u64("kept_reads").unwrap_or(0),
        kept_bases: val.get_u64("kept_bases").unwrap_or(0),
        short_reads: val.get_u64("short_reads").unwrap_or(0),
        low_mean_q_reads: val.get_u64("low_mean_q_reads").unwrap_or(0),
        duplicate_reads: val.get_u64("duplicate_reads").unwrap_or(0),
        score_threshold: val.get_f64("score_threshold"),
    })
}

fn parse_rrna_sort_json(val: &JsonValue, path: &Path) -> Result<RrnaSortEntry, String> {
    let sample = val
        .get_str("sample")
        .map(String::from)
        .unwrap_or_else(|| derive_sample_name(path));
    let mut rrna_type_counts = BTreeMap::new();
    if let Some(obj) = val.get("rrna_type_counts").and_then(|v| v.as_obj()) {
        for (k, v) in obj {
            if let Some(c) = v.as_u64() {
                if c > 0 {
                    rrna_type_counts.insert(k.clone(), c);
                }
            }
        }
    }
    Ok(RrnaSortEntry {
        sample,
        source_file: path.display().to_string(),
        paired_mode: val.get_bool("paired_mode").unwrap_or(false),
        input_reads: val.get_u64("input_reads").unwrap_or(0),
        input_pairs: val.get_u64("input_pairs").unwrap_or(0),
        input_bases: val.get_u64("input_bases").unwrap_or(0),
        rrna_reads: val.get_u64("rrna_reads").unwrap_or(0),
        rrna_pairs: val.get_u64("rrna_pairs").unwrap_or(0),
        rrna_pct: val.get_f64("rrna_pct").unwrap_or(0.0),
        other_reads: val.get_u64("other_reads").unwrap_or(0),
        other_pairs: val.get_u64("other_pairs").unwrap_or(0),
        rrna_type_counts,
    })
}

fn parse_flagstat(path: &Path) -> Result<FlagstatEntry, String> {
    let reader = open_text_reader(path)
        .map_err(|e| format!("{}: open failed: {e}", path.display()))?;
    let mut total_reads = 0u64;
    let mut mapped_reads = 0u64;
    let mut mapped_pct = 0.0f64;
    let mut primary_mapped = None;
    let mut properly_paired = 0u64;
    let mut properly_paired_pct = 0.0f64;
    let mut duplicates = 0u64;
    let mut secondary = 0u64;
    let mut supplementary = 0u64;
    let mut singletons = 0u64;

    for line_res in reader.lines() {
        let line = line_res.map_err(|e| format!("{}: read error: {e}", path.display()))?;
        let parts: Vec<&str> = line.split_whitespace().collect();
        if parts.len() < 4 || parts[1] != "+" {
            continue;
        }
        let pass: u64 = parts[0].parse().unwrap_or(0);
        let fail: u64 = parts[2].parse().unwrap_or(0);
        let sum = pass + fail;
        let desc = parts[3..].join(" ");
        if desc.starts_with("in total") {
            total_reads = sum;
        } else if desc.starts_with("primary mapped (") {
            primary_mapped = Some(sum);
        } else if desc.starts_with("mapped (") {
            mapped_reads = sum;
            mapped_pct = extract_first_pct(&desc).unwrap_or_else(|| {
                if total_reads > 0 {
                    sum as f64 * 100.0 / total_reads as f64
                } else {
                    0.0
                }
            });
        } else if desc.starts_with("properly paired") {
            properly_paired = sum;
            properly_paired_pct = extract_first_pct(&desc).unwrap_or(0.0);
        } else if desc.starts_with("duplicates") {
            duplicates = sum;
        } else if desc.starts_with("secondary") {
            secondary = sum;
        } else if desc.starts_with("supplementary") {
            supplementary = sum;
        } else if desc.starts_with("singletons") {
            singletons = sum;
        }
    }

    Ok(FlagstatEntry {
        sample: derive_sample_name(path),
        source_file: path.display().to_string(),
        total_reads,
        mapped_reads,
        mapped_pct,
        primary_mapped,
        properly_paired,
        properly_paired_pct,
        duplicates,
        secondary,
        supplementary,
        singletons,
    })
}

fn extract_first_pct(s: &str) -> Option<f64> {
    let pct_pos = s.find('%')?;
    let prefix = &s[..pct_pos];
    let start = prefix
        .rfind(|c: char| !(c.is_ascii_digit() || c == '.'))
        .map(|i| i + 1)
        .unwrap_or(0);
    prefix[start..].parse::<f64>().ok()
}

fn parse_covstats(path: &Path) -> Result<CovstatsEntry, String> {
    let reader = open_text_reader(path)
        .map_err(|e| format!("{}: open failed: {e}", path.display()))?;
    let mut lines = reader.lines();
    let header_line = lines
        .next()
        .ok_or_else(|| format!("{}: empty file", path.display()))?
        .map_err(|e| format!("{}: read error: {e}", path.display()))?;
    let cols: Vec<&str> = header_line.split('\t').map(|s| s.trim()).collect();
    let idx = |name: &str| cols.iter().position(|&c| c == name);
    let i_fold = idx("Avg_fold").ok_or_else(|| "missing Avg_fold".to_string())?;
    let i_len = idx("Length").ok_or_else(|| "missing Length".to_string())?;
    let i_gc = idx("Ref_GC");
    let i_cov = idx("Covered_percent");
    let i_plus = idx("Plus_reads");
    let i_minus = idx("Minus_reads");

    let mut n_contigs = 0u64;
    let mut total_bp = 0u64;
    let mut weighted_fold = 0.0f64;
    let mut weighted_cov = 0.0f64;
    let mut weighted_gc = 0.0f64;
    let mut total_reads = 0u64;
    let mut folds: Vec<f64> = Vec::new();

    for line_res in lines {
        let line = line_res.map_err(|e| format!("{}: read error: {e}", path.display()))?;
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() <= i_fold.max(i_len) {
            continue;
        }
        let fold: f64 = f[i_fold].trim().parse().unwrap_or(0.0);
        let len: u64 = f[i_len].trim().parse().unwrap_or(0);
        if len == 0 {
            continue;
        }
        let gc: f64 = i_gc
            .and_then(|i| f.get(i))
            .and_then(|s| s.trim().parse().ok())
            .unwrap_or(0.0);
        let cov: f64 = i_cov
            .and_then(|i| f.get(i))
            .and_then(|s| s.trim().parse().ok())
            .unwrap_or(0.0);
        let plus: u64 = i_plus
            .and_then(|i| f.get(i))
            .and_then(|s| s.trim().parse().ok())
            .unwrap_or(0);
        let minus: u64 = i_minus
            .and_then(|i| f.get(i))
            .and_then(|s| s.trim().parse().ok())
            .unwrap_or(0);

        n_contigs += 1;
        total_bp += len;
        weighted_fold += fold * len as f64;
        weighted_cov += cov * len as f64;
        weighted_gc += gc * len as f64;
        total_reads += plus + minus;
        folds.push(fold);
    }

    let denom = total_bp.max(1) as f64;
    let median_contig_fold = if folds.is_empty() {
        0.0
    } else {
        folds.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
        let mid = folds.len() / 2;
        if folds.len() % 2 == 1 {
            folds[mid]
        } else {
            0.5 * (folds[mid - 1] + folds[mid])
        }
    };

    Ok(CovstatsEntry {
        sample: derive_sample_name(path),
        source_file: path.display().to_string(),
        n_contigs,
        total_length_bp: total_bp,
        weighted_mean_fold: weighted_fold / denom,
        median_contig_fold,
        weighted_covered_pct: weighted_cov / denom,
        total_mapped_reads: total_reads,
        mean_ref_gc: weighted_gc / denom,
    })
}

fn parse_featcount_summary(path: &Path) -> Result<Vec<FeatcountEntry>, String> {
    let reader = open_text_reader(path)
        .map_err(|e| format!("{}: open failed: {e}", path.display()))?;
    let mut lines = reader.lines();
    let header_line = lines
        .next()
        .ok_or_else(|| format!("{}: empty file", path.display()))?
        .map_err(|e| format!("{}: read error: {e}", path.display()))?;
    let cols: Vec<&str> = header_line.split('\t').map(|s| s.trim()).collect();
    if cols.len() < 2 {
        return Err(format!("{}: invalid featureCounts summary header", path.display()));
    }
    let samples: Vec<String> = cols[1..]
        .iter()
        .map(|s| {
            Path::new(s)
                .file_stem()
                .map(|st| st.to_string_lossy().into_owned())
                .unwrap_or_else(|| (*s).to_string())
        })
        .collect();
    let mut entries: Vec<FeatcountEntry> = samples
        .into_iter()
        .map(|sample| FeatcountEntry {
            sample,
            source_file: path.display().to_string(),
            assigned: 0,
            unassigned_unmapped: 0,
            unassigned_multimapping: 0,
            unassigned_nofeatures: 0,
            unassigned_ambiguity: 0,
            unassigned_mapq: 0,
            unassigned_other: 0,
            total_fragments: 0,
            assigned_pct: 0.0,
        })
        .collect();

    for line_res in lines {
        let line = line_res.map_err(|e| format!("{}: read error: {e}", path.display()))?;
        if line.trim().is_empty() {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 2 {
            continue;
        }
        let status = f[0].trim();
        for (i, entry) in entries.iter_mut().enumerate() {
            let v: u64 = f
                .get(i + 1)
                .and_then(|s| s.trim().parse().ok())
                .unwrap_or(0);
            match status {
                "Assigned" => entry.assigned += v,
                "Unassigned_Unmapped" => entry.unassigned_unmapped += v,
                "Unassigned_MultiMapping" => entry.unassigned_multimapping += v,
                "Unassigned_NoFeatures" => entry.unassigned_nofeatures += v,
                "Unassigned_Ambiguity" => entry.unassigned_ambiguity += v,
                "Unassigned_MappingQuality" => entry.unassigned_mapq += v,
                _ => entry.unassigned_other += v,
            }
        }
    }

    for e in &mut entries {
        e.total_fragments = e.assigned
            + e.unassigned_unmapped
            + e.unassigned_multimapping
            + e.unassigned_nofeatures
            + e.unassigned_ambiguity
            + e.unassigned_mapq
            + e.unassigned_other;
        e.assigned_pct = if e.total_fragments > 0 {
            e.assigned as f64 * 100.0 / e.total_fragments as f64
        } else {
            0.0
        };
    }

    Ok(entries)
}

fn parse_assembly_stats(path: &Path) -> Result<Vec<AssemblyStatsEntry>, String> {
    let reader = open_text_reader(path)
        .map_err(|e| format!("{}: open failed: {e}", path.display()))?;
    let mut lines = reader.lines();
    let header_line = lines
        .next()
        .ok_or_else(|| format!("{}: empty file", path.display()))?
        .map_err(|e| format!("{}: read error: {e}", path.display()))?;
    let cols: Vec<&str> = header_line.split('\t').map(|s| s.trim()).collect();
    let idx = |name: &str| cols.iter().position(|&c| c == name);

    let mut out = Vec::new();
    for line_res in lines {
        let line = line_res.map_err(|e| format!("{}: read error: {e}", path.display()))?;
        if line.trim().is_empty() {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 8 {
            continue;
        }
        let get_u64 = |name: &str| {
            idx(name)
                .and_then(|i| f.get(i))
                .and_then(|s| s.trim().parse::<u64>().ok())
                .unwrap_or(0)
        };
        let get_f64 = |name: &str| {
            idx(name)
                .and_then(|i| f.get(i))
                .and_then(|s| s.trim().parse::<f64>().ok())
                .unwrap_or(0.0)
        };
        let raw_fn = idx("filename")
            .and_then(|i| f.get(i))
            .map(|s| s.trim().to_string())
            .unwrap_or_else(|| derive_sample_name(path));
        let base_fn = Path::new(&raw_fn)
            .file_name()
            .map(|s| s.to_string_lossy().into_owned())
            .unwrap_or(raw_fn);
        let sample = base_fn
            .strip_suffix(".fasta")
            .or_else(|| base_fn.strip_suffix(".fa"))
            .or_else(|| base_fn.strip_suffix(".fna"))
            .unwrap_or(&base_fn)
            .to_string();

        // BBTools statswrapper format=3 (and dedupe-rs) puts contig count (L50) in `*_N50`
        // and length in bp (N50) in `*_L50`. Use classic orientation only when `*_N50` exceeds
        // scaffold/contig count and `*_L50` fits within the count.
        let n_scaffolds = get_u64("n_scaffolds");
        let n_contigs = get_u64("n_contigs");
        let raw_n50 = get_u64("scaf_N50");
        let raw_l50 = get_u64("scaf_L50");
        let scaf_max = get_u64("scaf_max");
        let (scaf_n50, scaf_l50) =
            if n_scaffolds > 0 && raw_n50 > n_scaffolds && raw_l50 <= n_scaffolds {
                (raw_n50, raw_l50)
            } else {
                (raw_l50, raw_n50)
            };
        let raw_ctg_n50 = get_u64("ctg_N50");
        let raw_ctg_l50 = get_u64("ctg_L50");
        let ctg_n50 = if n_contigs > 0 && raw_ctg_n50 > n_contigs && raw_ctg_l50 <= n_contigs {
            raw_ctg_n50
        } else if idx("ctg_L50").is_some() {
            raw_ctg_l50
        } else {
            raw_ctg_n50
        };

        out.push(AssemblyStatsEntry {
            sample,
            source_file: path.display().to_string(),
            filename: base_fn,
            n_scaffolds,
            n_contigs,
            scaf_bp: get_u64("scaf_bp"),
            contig_bp: get_u64("contig_bp"),
            gap_pct: get_f64("gap_pct"),
            scaf_n50,
            scaf_l50,
            ctg_n50,
            scaf_max,
            n_gt50k: get_u64("scaf_n_gt50K"),
            gc_avg: get_f64("gc_avg"),
        });
    }
    Ok(out)
}

fn parse_checkm2_report(path: &Path) -> Result<Vec<Checkm2Entry>, String> {
    let reader = open_text_reader(path)
        .map_err(|e| format!("{}: open failed: {e}", path.display()))?;
    let mut lines = reader.lines();
    let header_line = lines
        .next()
        .ok_or_else(|| format!("{}: empty file", path.display()))?
        .map_err(|e| format!("{}: read error: {e}", path.display()))?;
    let cols: Vec<&str> = header_line.split('\t').map(|s| s.trim()).collect();
    let idx = |name: &str| cols.iter().position(|&c| c == name);

    let i_name = idx("Name").ok_or_else(|| "missing Name".to_string())?;
    let i_comp = idx("Completeness").ok_or_else(|| "missing Completeness".to_string())?;
    let i_cont = idx("Contamination").ok_or_else(|| "missing Contamination".to_string())?;

    let mut out = Vec::new();
    for line_res in lines {
        let line = line_res.map_err(|e| format!("{}: read error: {e}", path.display()))?;
        if line.trim().is_empty() {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() <= i_name.max(i_comp).max(i_cont) {
            continue;
        }
        let completeness: f64 = f[i_comp].trim().parse().unwrap_or(0.0);
        let contamination: f64 = f[i_cont].trim().parse().unwrap_or(0.0);
        let get_u64 = |name: &str| {
            idx(name)
                .and_then(|i| f.get(i))
                .and_then(|s| s.trim().parse::<u64>().ok())
                .unwrap_or(0)
        };
        let get_f64 = |name: &str| {
            idx(name)
                .and_then(|i| f.get(i))
                .and_then(|s| s.trim().parse::<f64>().ok())
                .unwrap_or(0.0)
        };
        let model_used = idx("Completeness_Model_Used")
            .and_then(|i| f.get(i))
            .map(|s| s.trim().to_string())
            .unwrap_or_default();

        out.push(Checkm2Entry {
            name: f[i_name].trim().to_string(),
            source_file: path.display().to_string(),
            completeness,
            contamination,
            genome_size: get_u64("Genome_Size"),
            gc_content: get_f64("GC_Content"),
            contig_n50: get_u64("Contig_N50"),
            total_contigs: get_u64("Total_Contigs"),
            coding_density: get_f64("Coding_Density"),
            total_cds: get_u64("Total_Coding_Sequences"),
            model_used,
            tier: MagTier::from_scores(completeness, contamination),
        });
    }
    Ok(out)
}

fn parse_mimag_report(path: &Path) -> Result<Vec<MimagEntry>, String> {
    let reader = open_text_reader(path)
        .map_err(|e| format!("{}: open failed: {e}", path.display()))?;
    let mut lines = reader.lines();
    let header_line = lines
        .next()
        .ok_or_else(|| format!("{}: empty file", path.display()))?
        .map_err(|e| format!("{}: read error: {e}", path.display()))?;
    let cols: Vec<&str> = header_line.split('\t').map(|s| s.trim()).collect();
    let idx = |name: &str| cols.iter().position(|&c| c == name);

    let i_name = idx("Name").ok_or_else(|| "missing Name".to_string())?;
    let i_comp = idx("Completeness").ok_or_else(|| "missing Completeness".to_string())?;
    let i_cont = idx("Contamination").ok_or_else(|| "missing Contamination".to_string())?;

    let mut out = Vec::new();
    for line_res in lines {
        let line = line_res.map_err(|e| format!("{}: read error: {e}", path.display()))?;
        if line.trim().is_empty() {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() <= i_name.max(i_comp).max(i_cont) {
            continue;
        }
        let completeness: f64 = f[i_comp].trim().parse().unwrap_or(0.0);
        let contamination: f64 = f[i_cont].trim().parse().unwrap_or(0.0);
        let get_u64 = |name: &str| {
            idx(name)
                .and_then(|i| f.get(i))
                .and_then(|s| s.trim().parse::<u64>().ok())
                .unwrap_or(0)
        };
        let get_f64 = |name: &str| {
            idx(name)
                .and_then(|i| f.get(i))
                .and_then(|s| s.trim().parse::<f64>().ok())
                .unwrap_or(0.0)
        };
        let get_bool = |name: &str| {
            idx(name)
                .and_then(|i| f.get(i))
                .map(|s| matches!(s.trim().to_ascii_lowercase().as_str(), "true" | "1" | "yes"))
                .unwrap_or(false)
        };
        let domain = idx("Domain")
            .and_then(|i| f.get(i))
            .map(|s| s.trim().to_string())
            .unwrap_or_else(|| "Unknown".to_string());
        let tier = idx("MIMAG_Tier")
            .and_then(|i| f.get(i))
            .map(|s| MagTier::from_label(s))
            .unwrap_or_else(|| MagTier::from_scores(completeness, contamination));

        out.push(MimagEntry {
            name: f[i_name].trim().to_string(),
            source_file: path.display().to_string(),
            completeness,
            contamination,
            domain,
            coding_density: get_f64("Coding_Density"),
            genome_size: get_u64("Genome_Size"),
            contigs: get_u64("Contigs"),
            n50: get_u64("N50"),
            gc: get_f64("GC"),
            has_16s: get_bool("Has_16S"),
            has_23s: get_bool("Has_23S"),
            has_5s: get_bool("Has_5S"),
            unique_trna_aa: get_u64("Unique_tRNA_AA"),
            total_trna: get_u64("Total_tRNA"),
            mimag_tier: tier,
        });
    }
    Ok(out)
}

fn parse_eukscreen(path: &Path) -> Result<EukscreenEntry, String> {
    let reader = open_text_reader(path)
        .map_err(|e| format!("{}: open failed: {e}", path.display()))?;
    let mut lines = reader.lines();
    let header_line = lines
        .next()
        .ok_or_else(|| format!("{}: empty file", path.display()))?
        .map_err(|e| format!("{}: read error: {e}", path.display()))?;
    let cols: Vec<&str> = header_line.split('\t').map(|s| s.trim()).collect();
    let i_class = cols
        .iter()
        .position(|&c| c == "class_fst_stage")
        .unwrap_or(1);
    let i_gc = cols.iter().position(|&c| c == "gc");
    let i_cd = cols.iter().position(|&c| c == "coding_density");

    let mut total = 0u64;
    let mut prok = 0u64;
    let mut euk = 0u64;
    let mut org = 0u64;
    let mut unk = 0u64;
    let mut gc_sum = 0.0f64;
    let mut gc_n = 0u64;
    let mut cd_sum = 0.0f64;
    let mut cd_n = 0u64;

    for line_res in lines {
        let line = line_res.map_err(|e| format!("{}: read error: {e}", path.display()))?;
        if line.trim().is_empty() {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() <= i_class {
            continue;
        }
        total += 1;
        match f[i_class].trim().to_ascii_lowercase().as_str() {
            "prokarya" | "bacteria" | "archaea" | "prokaryote" => prok += 1,
            "eukarya" | "eukaryote" => euk += 1,
            "organelle" | "mitochondrion" | "plastid" => org += 1,
            _ => unk += 1,
        }
        if let Some(ig) = i_gc {
            if let Some(Ok(v)) = f.get(ig).map(|s| s.trim().parse::<f64>()) {
                gc_sum += v;
                gc_n += 1;
            }
        }
        if let Some(ic) = i_cd {
            if let Some(Ok(v)) = f.get(ic).map(|s| s.trim().parse::<f64>()) {
                cd_sum += v;
                cd_n += 1;
            }
        }
    }

    let euk_pct = if total > 0 {
        euk as f64 * 100.0 / total as f64
    } else {
        0.0
    };

    Ok(EukscreenEntry {
        sample: derive_sample_name(path),
        source_file: path.display().to_string(),
        total_contigs: total,
        prokarya: prok,
        eukarya: euk,
        organelle: org,
        unknown: unk,
        euk_pct,
        mean_gc: if gc_n > 0 {
            Some(gc_sum / gc_n as f64)
        } else {
            None
        },
        mean_coding_density: if cd_n > 0 {
            Some(cd_sum / cd_n as f64)
        } else {
            None
        },
    })
}

fn parse_binner_star_obj(name: &str, v: &JsonValue) -> BinnerStarEntry {
    let binner = v
        .get_str("binner")
        .map(String::from)
        .unwrap_or_else(|| name.to_string());
    BinnerStarEntry {
        binner,
        hq: v.get_u64("hq").unwrap_or(0) as usize,
        mq: v.get_u64("mq").unwrap_or(0) as usize,
        lq: v.get_u64("lq").unwrap_or(0) as usize,
        mq_plus: v.get_u64("mq_plus").unwrap_or(0) as usize,
        contigs_total: v.get_u64("contigs_total").unwrap_or(0),
        contigs_in_hqmq: v.get_u64("contigs_in_hqmq").unwrap_or(0),
        contigs_out_hqmq: v.get_u64("contigs_out_hqmq").unwrap_or(0),
        contigs_in_pct: v.get_f64("contigs_in_pct").unwrap_or(0.0),
        contigs_out_pct: v.get_f64("contigs_out_pct").unwrap_or(0.0),
        bp_total: v.get_u64("bp_total").unwrap_or(0),
        bp_in_hqmq: v.get_u64("bp_in_hqmq").unwrap_or(0),
        bp_out_hqmq: v.get_u64("bp_out_hqmq").unwrap_or(0),
        bp_in_pct: v.get_f64("bp_in_pct").unwrap_or(0.0),
        bp_out_pct: v.get_f64("bp_out_pct").unwrap_or(0.0),
        depth_proxy_in_pct: v.get_f64("depth_proxy_in_pct").unwrap_or(0.0),
        depth_proxy_out_pct: v.get_f64("depth_proxy_out_pct").unwrap_or(0.0),
        binned_any_bp_pct: v.get_f64("binned_any_bp_pct").unwrap_or(0.0),
    }
}

fn parse_star_metrics_json(val: &JsonValue, path: &Path) -> Result<StarMetricsEntry, String> {
    let primary_binner = val
        .get_str("primary_binner")
        .unwrap_or("primary")
        .to_string();
    let min_contig_len = val.get_u64("min_contig_len").unwrap_or(1000);

    let mut by_binner = Vec::new();
    if let Some(obj) = val.get("by_binner").and_then(|v| v.as_obj()) {
        for (k, v) in obj {
            by_binner.push(parse_binner_star_obj(k, v));
        }
    }

    let primary = if let Some(p) = val.get("primary") {
        parse_binner_star_obj(&primary_binner, p)
    } else if let Some(found) = by_binner.iter().find(|b| b.binner == primary_binner) {
        found.clone()
    } else if let Some(first) = by_binner.first() {
        first.clone()
    } else {
        return Err(format!("{}: no binner star metrics found", path.display()));
    };

    Ok(StarMetricsEntry {
        sample: derive_sample_name(path),
        source_file: path.display().to_string(),
        primary_binner: primary.binner.clone(),
        min_contig_len,
        primary,
        by_binner,
    })
}

fn parse_star_metric_tsv(path: &Path) -> Result<StarMetricsEntry, String> {
    let reader = open_text_reader(path)
        .map_err(|e| format!("{}: open failed: {e}", path.display()))?;
    let mut lines = reader.lines();
    let header_line = lines
        .next()
        .ok_or_else(|| format!("{}: empty file", path.display()))?
        .map_err(|e| format!("{}: read error: {e}", path.display()))?;
    let cols: Vec<String> = header_line
        .split('\t')
        .map(|s| s.trim().to_ascii_lowercase())
        .collect();
    let idx = |names: &[&str]| cols.iter().position(|c| names.contains(&c.as_str()));

    let mut by_binner = Vec::new();
    for line_res in lines {
        let line = line_res.map_err(|e| format!("{}: read error: {e}", path.display()))?;
        if line.trim().is_empty() {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        let get_u64 = |names: &[&str]| {
            idx(names)
                .and_then(|i| f.get(i))
                .and_then(|s| s.trim().parse::<u64>().ok())
                .unwrap_or(0)
        };
        let get_f64 = |names: &[&str]| {
            idx(names)
                .and_then(|i| f.get(i))
                .and_then(|s| s.trim().parse::<f64>().ok())
                .unwrap_or(0.0)
        };
        let binner = idx(&["binner", "sample", "name"])
            .and_then(|i| f.get(i))
            .map(|s| s.trim().to_string())
            .unwrap_or_else(|| "primary".to_string());
        let hq = get_u64(&["hq", "hq_mags"]) as usize;
        let mq = get_u64(&["mq", "mq_mags"]) as usize;
        let lq = get_u64(&["lq", "lq_mags"]) as usize;
        let mq_plus = {
            let v = get_u64(&["mq_plus", "mq+"]) as usize;
            if v > 0 { v } else { hq + mq }
        };
        let bp_out_pct = get_f64(&["bp_out_pct", "out_bp_pct"]);
        let bp_in_pct = {
            let v = get_f64(&["bp_in_pct", "in_bp_pct"]);
            if v > 0.0 { v } else { (100.0 - bp_out_pct).max(0.0) }
        };
        let contigs_out_pct = get_f64(&["contigs_out_pct", "out_contigs_pct"]);
        let contigs_in_pct = {
            let v = get_f64(&["contigs_in_pct", "in_contigs_pct"]);
            if v > 0.0 { v } else { (100.0 - contigs_out_pct).max(0.0) }
        };
        let dp_out = get_f64(&["depth_proxy_out_pct", "out_dp_pct"]);
        let dp_in = {
            let v = get_f64(&["depth_proxy_in_pct", "in_dp_pct"]);
            if v > 0.0 { v } else { (100.0 - dp_out).max(0.0) }
        };

        by_binner.push(BinnerStarEntry {
            binner,
            hq,
            mq,
            lq,
            mq_plus,
            contigs_total: get_u64(&["contigs_total", "eligible_contigs"]),
            contigs_in_hqmq: get_u64(&["contigs_in_hqmq"]),
            contigs_out_hqmq: get_u64(&["contigs_out_hqmq"]),
            contigs_in_pct,
            contigs_out_pct,
            bp_total: get_u64(&["bp_total", "eligible_bp"]),
            bp_in_hqmq: get_u64(&["bp_in_hqmq"]),
            bp_out_hqmq: get_u64(&["bp_out_hqmq"]),
            bp_in_pct,
            bp_out_pct,
            depth_proxy_in_pct: dp_in,
            depth_proxy_out_pct: dp_out,
            binned_any_bp_pct: get_f64(&["binned_any_bp_pct"]),
        });
    }

    let primary = by_binner
        .first()
        .cloned()
        .ok_or_else(|| format!("{}: no rows in star-metric TSV", path.display()))?;

    Ok(StarMetricsEntry {
        sample: derive_sample_name(path),
        source_file: path.display().to_string(),
        primary_binner: primary.binner.clone(),
        min_contig_len: 1000,
        primary,
        by_binner,
    })
}

fn parse_kraken_report(path: &Path) -> Result<KrakenReport, String> {
    let reader = open_text_reader(path)
        .map_err(|e| format!("{}: open failed: {e}", path.display()))?;
    let mut rows = Vec::new();
    let mut unclassified_reads = 0u64;
    let mut classified_reads = 0u64;

    for line_res in reader.lines() {
        let line = line_res.map_err(|e| format!("{}: read error: {e}", path.display()))?;
        if line.trim().is_empty() {
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        if cols.len() != 6 && cols.len() != 8 {
            continue;
        }
        let (rank_idx, taxid_idx, name_idx) = if cols.len() == 8 {
            (5usize, 6usize, 7usize)
        } else {
            (3usize, 4usize, 5usize)
        };
        let pct: f64 = cols[0].trim().parse().unwrap_or(0.0);
        let clade_reads: u64 = cols[1].trim().parse().unwrap_or(0);
        let direct_reads: u64 = cols[2].trim().parse().unwrap_or(0);
        let rank_code = cols[rank_idx].trim().to_string();
        let taxid: u64 = cols[taxid_idx].trim().parse().unwrap_or(0);
        let raw_name = cols[name_idx];
        let indent_spaces = raw_name.bytes().take_while(|&b| b == b' ').count();
        let indent = indent_spaces / 2;
        let name = raw_name.trim().to_string();

        if rank_code == "U" {
            unclassified_reads = clade_reads;
        } else if rank_code == "R" && classified_reads == 0 {
            classified_reads = clade_reads;
        }

        rows.push(KrakenRow {
            pct,
            clade_reads,
            direct_reads,
            rank_code,
            taxid,
            indent,
            name,
        });
    }

    // Fallback when report lacks an explicit `R` root row: sum top-level domain/indent-0 rows.
    if classified_reads == 0 {
        let min_indent = rows
            .iter()
            .filter(|r| r.rank_code != "U")
            .map(|r| r.indent)
            .min()
            .unwrap_or(0);
        classified_reads = rows
            .iter()
            .filter(|r| r.rank_code != "U" && r.indent == min_indent)
            .map(|r| r.clade_reads)
            .sum();
    }

    let total_reads = classified_reads + unclassified_reads;
    let classified_pct = if total_reads > 0 {
        classified_reads as f64 * 100.0 / total_reads as f64
    } else {
        0.0
    };

    Ok(KrakenReport {
        sample: derive_sample_name(path),
        source_file: path.display().to_string(),
        total_reads,
        classified_reads,
        unclassified_reads,
        classified_pct,
        rows,
    })
}

fn mge_sample_key(path: &Path) -> String {
    if let Some(parent) = path.parent().and_then(|p| p.file_name()) {
        let p = parent.to_string_lossy();
        if !p.is_empty() && p != "." && p != "/" {
            return p.into_owned();
        }
    }
    derive_sample_name(path)
}

fn parse_mge_classify(path: &Path) -> Result<MgeSummary, String> {
    let reader = open_text_reader(path)
        .map_err(|e| format!("{}: open failed: {e}", path.display()))?;
    let mut lines = reader.lines();
    let header_line = lines
        .next()
        .ok_or_else(|| format!("{}: empty file", path.display()))?
        .map_err(|e| format!("{}: read error: {e}", path.display()))?;
    let cols: Vec<&str> = header_line.split('\t').map(|s| s.trim()).collect();
    let i_class = cols
        .iter()
        .position(|&c| c == "classification")
        .ok_or_else(|| "missing classification column".to_string())?;

    let mut summary = MgeSummary {
        sample: mge_sample_key(path),
        source_files: vec![path.display().to_string()],
        ..Default::default()
    };

    for line_res in lines {
        let line = line_res.map_err(|e| format!("{}: read error: {e}", path.display()))?;
        if line.trim().is_empty() {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() <= i_class {
            continue;
        }
        summary.classify_total += 1;
        match f[i_class].trim().to_ascii_lowercase().as_str() {
            "chromosome" => summary.chromosome += 1,
            "plasmid" => summary.plasmid += 1,
            "virus" => summary.virus += 1,
            "provirus" => summary.provirus += 1,
            _ => {}
        }
    }

    Ok(summary)
}

fn parse_mge_islands(path: &Path) -> Result<MgeSummary, String> {
    let reader = open_text_reader(path)
        .map_err(|e| format!("{}: open failed: {e}", path.display()))?;
    let mut lines = reader.lines();
    let header_line = lines
        .next()
        .ok_or_else(|| format!("{}: empty file", path.display()))?
        .map_err(|e| format!("{}: read error: {e}", path.display()))?;
    let cols: Vec<&str> = header_line.split('\t').map(|s| s.trim()).collect();
    let i_len = cols.iter().position(|&c| c == "length").unwrap_or(4);

    let mut summary = MgeSummary {
        sample: mge_sample_key(path),
        source_files: vec![path.display().to_string()],
        ..Default::default()
    };

    for line_res in lines {
        let line = line_res.map_err(|e| format!("{}: read error: {e}", path.display()))?;
        if line.trim().is_empty() {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        if f.is_empty() {
            continue;
        }
        summary.total_islands += 1;
        summary.total_island_bp += f
            .get(i_len)
            .and_then(|s| s.trim().parse::<u64>().ok())
            .unwrap_or(0);
    }

    Ok(summary)
}

fn parse_mge_integrons_summary(path: &Path) -> Result<MgeSummary, String> {
    let reader = open_text_reader(path)
        .map_err(|e| format!("{}: open failed: {e}", path.display()))?;
    let mut lines = reader.lines();
    let header_line = lines
        .next()
        .ok_or_else(|| format!("{}: empty file", path.display()))?
        .map_err(|e| format!("{}: read error: {e}", path.display()))?;
    let cols: Vec<&str> = header_line.split('\t').map(|s| s.trim()).collect();
    let i_calin = cols.iter().position(|&c| c == "CALIN").unwrap_or(1);
    let i_comp = cols.iter().position(|&c| c == "complete").unwrap_or(2);
    let i_in0 = cols.iter().position(|&c| c == "In0").unwrap_or(3);

    let mut summary = MgeSummary {
        sample: mge_sample_key(path),
        source_files: vec![path.display().to_string()],
        ..Default::default()
    };

    for line_res in lines {
        let line = line_res.map_err(|e| format!("{}: read error: {e}", path.display()))?;
        if line.trim().is_empty() {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 4 {
            continue;
        }
        summary.integron_replicons += 1;
        summary.integron_calin += f
            .get(i_calin)
            .and_then(|s| s.trim().parse::<u64>().ok())
            .unwrap_or(0);
        summary.integron_complete += f
            .get(i_comp)
            .and_then(|s| s.trim().parse::<u64>().ok())
            .unwrap_or(0);
        summary.integron_in0 += f
            .get(i_in0)
            .and_then(|s| s.trim().parse::<u64>().ok())
            .unwrap_or(0);
    }

    Ok(summary)
}

fn parse_mge_integrons_detail(path: &Path) -> Result<MgeSummary, String> {
    let reader = open_text_reader(path)
        .map_err(|e| format!("{}: open failed: {e}", path.display()))?;
    let mut lines = reader.lines();
    let header_line = lines
        .next()
        .ok_or_else(|| format!("{}: empty file", path.display()))?
        .map_err(|e| format!("{}: read error: {e}", path.display()))?;
    let cols: Vec<&str> = header_line.split('\t').map(|s| s.trim()).collect();
    let i_id = cols.iter().position(|&c| c == "ID_integron").unwrap_or(0);
    let i_rep = cols.iter().position(|&c| c == "ID_replicon").unwrap_or(1);
    let i_type = cols.iter().position(|&c| c == "type").unwrap_or(10);

    let mut seen_integrons: BTreeMap<String, String> = BTreeMap::new();
    let mut seen_replicons: std::collections::BTreeSet<String> = std::collections::BTreeSet::new();

    for line_res in lines {
        let line = line_res.map_err(|e| format!("{}: read error: {e}", path.display()))?;
        if line.trim().is_empty() {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() <= i_type.max(i_rep) {
            continue;
        }
        let id = f[i_id].trim().to_string();
        let rep = f[i_rep].trim().to_string();
        let typ = f[i_type].trim().to_string();
        seen_replicons.insert(rep);
        seen_integrons.entry(id).or_insert(typ);
    }

    let mut summary = MgeSummary {
        sample: mge_sample_key(path),
        source_files: vec![path.display().to_string()],
        integron_replicons: seen_replicons.len() as u64,
        ..Default::default()
    };

    for typ in seen_integrons.values() {
        match typ.to_ascii_lowercase().as_str() {
            "complete" => summary.integron_complete += 1,
            "calin" => summary.integron_calin += 1,
            "in0" => summary.integron_in0 += 1,
            _ => {}
        }
    }

    Ok(summary)
}

fn parse_bgc_defense_mag_summary(path: &Path) -> Result<Vec<BgcDefenseMag>, String> {
    let reader = open_text_reader(path)
        .map_err(|e| format!("{}: open failed: {e}", path.display()))?;
    let mut lines = reader.lines();
    let header_line = lines
        .next()
        .ok_or_else(|| format!("{}: empty file", path.display()))?
        .map_err(|e| format!("{}: read error: {e}", path.display()))?;
    let cols: Vec<&str> = header_line.split('\t').map(|s| s.trim()).collect();
    let idx = |name: &str| cols.iter().position(|&c| c == name);

    let mut out = Vec::new();
    for line_res in lines {
        let line = line_res.map_err(|e| format!("{}: read error: {e}", path.display()))?;
        if line.trim().is_empty() {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 9 {
            continue;
        }
        let get_u64 = |name: &str| {
            idx(name)
                .and_then(|i| f.get(i))
                .and_then(|s| s.trim().parse::<u64>().ok())
                .unwrap_or(0)
        };
        let get_str = |name: &str| {
            idx(name)
                .and_then(|i| f.get(i))
                .map(|s| s.trim().to_string())
                .unwrap_or_default()
        };
        let conj = matches!(
            get_str("conjugative_flag").to_ascii_lowercase().as_str(),
            "true" | "1" | "yes"
        );
        out.push(BgcDefenseMag {
            bin_id: get_str("bin_id"),
            source_file: path.display().to_string(),
            contigs: get_u64("contigs"),
            cds_count: get_u64("cds_count"),
            defense_count: get_u64("defense_count"),
            defense_types: get_str("defense_types"),
            macsy_count: get_u64("macsy_count"),
            macsy_types: get_str("macsy_types"),
            conjugative: conj,
            bgc_count: get_u64("bgc_count"),
            bgc_products: get_str("bgc_products"),
        });
    }
    Ok(out)
}

fn parse_kegg_wide(path: &Path) -> Result<KeggMatrix, String> {
    let reader = open_text_reader(path)
        .map_err(|e| format!("{}: open failed: {e}", path.display()))?;
    let mut lines = reader.lines();
    let header_line = lines
        .next()
        .ok_or_else(|| format!("{}: empty file", path.display()))?
        .map_err(|e| format!("{}: read error: {e}", path.display()))?;
    let cols: Vec<&str> = header_line.split('\t').map(|s| s.trim()).collect();
    let modules: Vec<KeggModuleHeader> = cols[1..]
        .iter()
        .map(|&col| {
            if let Some((id, name)) = col.split_once(':') {
                KeggModuleHeader {
                    id: id.trim().to_string(),
                    name: name.trim().to_string(),
                    category: String::new(),
                }
            } else {
                KeggModuleHeader {
                    id: col.to_string(),
                    name: col.to_string(),
                    category: String::new(),
                }
            }
        })
        .collect();

    let mut mags = Vec::new();
    let mut values = Vec::new();
    let mut complete_cells = 0usize;
    let mut partial_high_cells = 0usize;

    for line_res in lines {
        let line = line_res.map_err(|e| format!("{}: read error: {e}", path.display()))?;
        if line.trim().is_empty() {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 2 {
            continue;
        }
        mags.push(f[0].trim().to_string());
        let mut row = Vec::with_capacity(modules.len());
        for ci in 0..modules.len() {
            let v: f64 = f
                .get(ci + 1)
                .and_then(|s| s.trim().parse().ok())
                .unwrap_or(0.0);
            let clamped = v.clamp(0.0, 1.0);
            if clamped >= 0.999 {
                complete_cells += 1;
            } else if clamped >= 0.75 {
                partial_high_cells += 1;
            }
            row.push(clamped);
        }
        values.push(row);
    }

    Ok(KeggMatrix {
        sample: derive_sample_name(path),
        source_file: path.display().to_string(),
        mags,
        modules,
        values,
        complete_cells,
        partial_high_cells,
    })
}

fn parse_kegg_long(path: &Path) -> Result<KeggMatrix, String> {
    let reader = open_text_reader(path)
        .map_err(|e| format!("{}: open failed: {e}", path.display()))?;
    let mut lines = reader.lines();
    let header_line = lines
        .next()
        .ok_or_else(|| format!("{}: empty file", path.display()))?
        .map_err(|e| format!("{}: read error: {e}", path.display()))?;
    let cols: Vec<&str> = header_line.split('\t').map(|s| s.trim()).collect();
    let idx = |name: &str| cols.iter().position(|&c| c == name);
    let i_mag = idx("mag_id").unwrap_or(0);
    let i_mod = idx("module_id").unwrap_or(1);
    let i_name = idx("name");
    let i_cat = idx("category");
    let i_comp = idx("completeness").ok_or_else(|| "missing completeness".to_string())?;

    let mut mag_map: BTreeMap<String, usize> = BTreeMap::new();
    let mut mags: Vec<String> = Vec::new();
    let mut mod_map: BTreeMap<String, usize> = BTreeMap::new();
    let mut modules: Vec<KeggModuleHeader> = Vec::new();
    let mut cells: Vec<(usize, usize, f64)> = Vec::new();

    for line_res in lines {
        let line = line_res.map_err(|e| format!("{}: read error: {e}", path.display()))?;
        if line.trim().is_empty() {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() <= i_comp {
            continue;
        }
        let mag_id = f[i_mag].trim().to_string();
        let mod_id = f[i_mod].trim().to_string();
        let mod_name = i_name
            .and_then(|i| f.get(i))
            .map(|s| s.trim().to_string())
            .unwrap_or_else(|| mod_id.clone());
        let mod_cat = i_cat
            .and_then(|i| f.get(i))
            .map(|s| s.trim().to_string())
            .unwrap_or_default();
        let comp: f64 = f[i_comp].trim().parse::<f64>().unwrap_or(0.0).clamp(0.0, 1.0);

        let mi = *mag_map.entry(mag_id.clone()).or_insert_with(|| {
            let idx = mags.len();
            mags.push(mag_id);
            idx
        });
        let ki = *mod_map.entry(mod_id.clone()).or_insert_with(|| {
            let idx = modules.len();
            modules.push(KeggModuleHeader {
                id: mod_id,
                name: mod_name,
                category: mod_cat,
            });
            idx
        });
        cells.push((mi, ki, comp));
    }

    let mut values = vec![vec![0.0; modules.len()]; mags.len()];
    let mut complete_cells = 0usize;
    let mut partial_high_cells = 0usize;
    for (mi, ki, v) in cells {
        values[mi][ki] = v;
    }
    for row in &values {
        for &v in row {
            if v >= 0.999 {
                complete_cells += 1;
            } else if v >= 0.75 {
                partial_high_cells += 1;
            }
        }
    }

    Ok(KeggMatrix {
        sample: derive_sample_name(path),
        source_file: path.display().to_string(),
        mags,
        modules,
        values,
        complete_cells,
        partial_high_cells,
    })
}
