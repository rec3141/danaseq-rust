//! FastQC 0.12-compatible `fastqc_data.txt`, `summary.txt`, and `fastqc_summary.json` writers.

use std::fmt::Write as FmtWrite;

use crate::adapters::ADAPTERS;
use crate::stats::{FastqcReport, ModuleStatus};

/// Format human-readable base count matching FastQC 0.12 (`BasicStats.formatLength`).
pub fn format_total_bases(bases: u64) -> String {
    let (divisor, suffix) = if bases >= 1_000_000_000 {
        (1_000_000_000u64, "Gbp")
    } else if bases >= 1_000_000 {
        (1_000_000u64, "Mbp")
    } else if bases >= 1_000 {
        (1_000u64, "kbp")
    } else {
        return format!("{bases} bp");
    };
    let tenths = bases / (divisor / 10);
    let whole = tenths / 10;
    let frac = tenths % 10;
    if frac == 0 {
        format!("{whole} {suffix}")
    } else {
        format!("{whole}.{frac} {suffix}")
    }
}

fn format_fastqc_count(val: f64) -> String {
    if (val - val.round()).abs() < 1e-12 {
        format!("{:.1}", val.round())
    } else {
        format!("{val}")
    }
}

/// Format sequence length string matching FastQC (`151` or `132-170`).
pub fn format_length_range(min_len: usize, max_len: usize) -> String {
    if min_len == max_len {
        format!("{min_len}")
    } else {
        format!("{min_len}-{max_len}")
    }
}

/// Generate exact FastQC 0.12-compatible `fastqc_data.txt` readable natively by MultiQC.
pub fn format_fastqc_data(r: &FastqcReport) -> String {
    let mut s = String::with_capacity(32 * 1024);

    // Header
    s.push_str("##FastQC\t0.12.1\n");

    // 1. Basic Statistics
    let b = &r.basic_stats;
    let _ = writeln!(s, ">>Basic Statistics\t{}", b.status.as_str());
    s.push_str("#Measure\tValue\n");
    let _ = writeln!(s, "Filename\t{}", b.filename);
    let _ = writeln!(s, "File type\t{}", b.file_type);
    let _ = writeln!(s, "Encoding\t{}", b.encoding);
    let _ = writeln!(s, "Total Sequences\t{}", b.total_sequences);
    let _ = writeln!(s, "Total Bases\t{}", format_total_bases(b.total_bases));
    let _ = writeln!(
        s,
        "Sequences flagged as poor quality\t{}",
        b.poor_quality_sequences
    );
    let _ = writeln!(
        s,
        "Sequence length\t{}",
        format_length_range(b.min_length, b.max_length)
    );
    let _ = writeln!(s, "%GC\t{}", b.gc_pct_rounded);
    s.push_str(">>END_MODULE\n");

    // 2. Per base sequence quality
    let _ = writeln!(
        s,
        ">>Per base sequence quality\t{}",
        r.per_base_quality.status.as_str()
    );
    s.push_str("#Base\tMean\tMedian\tLower Quartile\tUpper Quartile\t10th Percentile\t90th Percentile\n");
    for row in &r.per_base_quality.rows {
        let _ = writeln!(
            s,
            "{}\t{:.6}\t{:.1}\t{:.1}\t{:.1}\t{:.1}\t{:.1}",
            row.base,
            row.mean,
            row.median,
            row.lower_quartile,
            row.upper_quartile,
            row.p10,
            row.p90
        );
    }
    s.push_str(">>END_MODULE\n");

    // 3. Per tile sequence quality (emitted only when native Illumina tile headers are present)
    if r.per_tile_quality.status != ModuleStatus::Skipped {
        let _ = writeln!(
            s,
            ">>Per tile sequence quality\t{}",
            r.per_tile_quality.status.as_str()
        );
        s.push_str("#Tile\tBase\tMean\n");
        for row in &r.per_tile_quality.rows {
            let _ = writeln!(s, "{}\t{}\t{:.6}", row.tile, row.base, row.delta);
        }
        s.push_str(">>END_MODULE\n");
    }

    // 4. Per sequence quality scores
    let _ = writeln!(
        s,
        ">>Per sequence quality scores\t{}",
        r.per_seq_quality.status.as_str()
    );
    s.push_str("#Quality\tCount\n");
    for &(q, cnt) in &r.per_seq_quality.rows {
        let _ = writeln!(s, "{q}\t{cnt}.0");
    }
    s.push_str(">>END_MODULE\n");

    // 5. Per base sequence content
    let _ = writeln!(
        s,
        ">>Per base sequence content\t{}",
        r.per_base_content.status.as_str()
    );
    s.push_str("#Base\tG\tA\tT\tC\n");
    for row in &r.per_base_content.rows {
        let _ = writeln!(
            s,
            "{}\t{:.6}\t{:.6}\t{:.6}\t{:.6}",
            row.base, row.g_pct, row.a_pct, row.t_pct, row.c_pct
        );
    }
    s.push_str(">>END_MODULE\n");

    // 6. Per sequence GC content
    let _ = writeln!(
        s,
        ">>Per sequence GC content\t{}",
        r.per_seq_gc.status.as_str()
    );
    s.push_str("#GC Content\tCount\n");
    for (gc, &cnt) in r.per_seq_gc.observed.iter().enumerate() {
        let _ = writeln!(s, "{gc}\t{}", format_fastqc_count(cnt));
    }
    s.push_str(">>END_MODULE\n");

    // 7. Per base N content
    let _ = writeln!(s, ">>Per base N content\t{}", r.per_base_n.status.as_str());
    s.push_str("#Base\tN-Count\n");
    for row in &r.per_base_n.rows {
        let _ = writeln!(s, "{}\t{:.6}", row.base, row.n_pct);
    }
    s.push_str(">>END_MODULE\n");

    // 8. Sequence Length Distribution
    let _ = writeln!(
        s,
        ">>Sequence Length Distribution\t{}",
        r.length_dist.status.as_str()
    );
    s.push_str("#Length\tCount\n");
    for (len, cnt) in &r.length_dist.rows {
        let _ = writeln!(s, "{len}\t{cnt}.0");
    }
    s.push_str(">>END_MODULE\n");

    // 9. Sequence Duplication Levels
    let _ = writeln!(
        s,
        ">>Sequence Duplication Levels\t{}",
        r.duplication.status.as_str()
    );
    let _ = writeln!(
        s,
        "#Total Deduplicated Percentage\t{:.6}",
        r.duplication.total_deduplicated_pct
    );
    s.push_str("#Duplication Level\tPercentage of total\n");
    for row in &r.duplication.bins {
        let _ = writeln!(s, "{}\t{:.6}", row.label, row.pct_total);
    }
    s.push_str(">>END_MODULE\n");

    // 10. Overrepresented sequences
    let _ = writeln!(
        s,
        ">>Overrepresented sequences\t{}",
        r.overrepresented.status.as_str()
    );
    if !r.overrepresented.rows.is_empty() {
        s.push_str("#Sequence\tCount\tPercentage\tPossible Source\n");
        for row in &r.overrepresented.rows {
            let _ = writeln!(
                s,
                "{}\t{}\t{:.6}\t{}",
                row.sequence, row.count, row.percentage, row.possible_source
            );
        }
    }
    s.push_str(">>END_MODULE\n");

    // 11. Adapter Content
    let _ = writeln!(
        s,
        ">>Adapter Content\t{}",
        r.adapter_content.status.as_str()
    );
    s.push_str("#Position");
    for a in &ADAPTERS {
        s.push('\t');
        s.push_str(a.name);
    }
    s.push('\n');
    for row in &r.adapter_content.rows {
        let _ = write!(s, "{}", row.position);
        for &p in &row.pcts {
            let _ = write!(s, "\t{p:.6}");
        }
        s.push('\n');
    }
    s.push_str(">>END_MODULE\n");

    s
}

/// Generate FastQC-compatible `summary.txt`.
pub fn format_summary_txt(r: &FastqcReport) -> String {
    let mut s = String::with_capacity(512);
    for (name, status) in r.module_statuses() {
        if status == ModuleStatus::Skipped {
            continue;
        }
        let _ = writeln!(s, "{}\t{}\t{}", status.as_upper(), name, r.basic_stats.filename);
    }
    s
}

/// Escape a string for JSON output.
pub fn json_escape(input: &str) -> String {
    let mut out = String::with_capacity(input.len() + 2);
    out.push('"');
    for ch in input.chars() {
        match ch {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if (c as u32) < 0x20 => {
                let _ = write!(out, "\\u{:04x}", c as u32);
            }
            c => out.push(c),
        }
    }
    out.push('"');
    out
}

/// Serialize a single `FastqcReport` as structured `fastqc_summary.json`.
pub fn format_summary_json(r: &FastqcReport) -> String {
    let mut s = String::with_capacity(16 * 1024);
    let b = &r.basic_stats;

    s.push_str("{\n");
    s.push_str("  \"tool\": \"fastqc-rs\",\n");
    s.push_str("  \"version\": \"0.1.0\",\n");
    s.push_str("  \"fastqc_compat_version\": \"0.12.1\",\n");

    // Basic statistics
    s.push_str("  \"basic_statistics\": {\n");
    let _ = writeln!(s, "    \"filename\": {},", json_escape(&b.filename));
    let _ = writeln!(s, "    \"file_type\": {},", json_escape(b.file_type));
    let _ = writeln!(s, "    \"encoding\": {},", json_escape(b.encoding));
    let _ = writeln!(s, "    \"total_sequences\": {},", b.total_sequences);
    let _ = writeln!(s, "    \"total_bases\": {},", b.total_bases);
    let _ = writeln!(
        s,
        "    \"total_bases_human\": {},",
        json_escape(&format_total_bases(b.total_bases))
    );
    let _ = writeln!(
        s,
        "    \"poor_quality_sequences\": {},",
        b.poor_quality_sequences
    );
    let _ = writeln!(s, "    \"low_q20_sequences\": {},", b.low_q20_sequences);
    let _ = writeln!(s, "    \"min_length\": {},", b.min_length);
    let _ = writeln!(s, "    \"max_length\": {},", b.max_length);
    let _ = writeln!(s, "    \"gc_pct\": {:.4},", b.gc_pct);
    let _ = writeln!(s, "    \"gc_pct_rounded\": {},", b.gc_pct_rounded);
    let _ = writeln!(s, "    \"q20_pct\": {:.4},", b.q20_pct);
    let _ = writeln!(s, "    \"q30_pct\": {:.4},", b.q30_pct);
    let _ = writeln!(s, "    \"mean_q\": {:.4},", b.mean_q);
    let _ = writeln!(s, "    \"n_bases\": {}", b.n_bases);
    s.push_str("  },\n");

    // Module statuses
    s.push_str("  \"module_statuses\": {\n");
    let statuses = r.module_statuses();
    for (idx, (name, st)) in statuses.iter().enumerate() {
        let comma = if idx + 1 < statuses.len() { "," } else { "" };
        let _ = writeln!(s, "    {}: {}{}", json_escape(name), json_escape(st.as_upper()), comma);
    }
    s.push_str("  },\n");

    // Per-base range labels matching per_base_mean_q and per_base_median_q
    s.push_str("  \"per_base_labels\": [");
    for (i, row) in r.per_base_quality.rows.iter().enumerate() {
        if i > 0 {
            s.push_str(", ");
        }
        s.push_str(&json_escape(&row.base));
    }
    s.push_str("],\n");

    // Per-base mean Q vector for quick programmatic parity checks
    s.push_str("  \"per_base_mean_q\": [");
    for (i, row) in r.per_base_quality.rows.iter().enumerate() {
        if i > 0 {
            s.push_str(", ");
        }
        let _ = write!(s, "{:.4}", row.mean);
    }
    s.push_str("],\n");

    // Per-base median Q vector
    s.push_str("  \"per_base_median_q\": [");
    for (i, row) in r.per_base_quality.rows.iter().enumerate() {
        if i > 0 {
            s.push_str(", ");
        }
        let _ = write!(s, "{:.1}", row.median);
    }
    s.push_str("],\n");

    // Per-tile summary
    s.push_str("  \"per_tile_quality\": {\n");
    let _ = writeln!(
        s,
        "    \"status\": {},",
        json_escape(r.per_tile_quality.status.as_upper())
    );
    let _ = writeln!(s, "    \"tile_count\": {},", r.per_tile_quality.tile_ids.len());
    let _ = writeln!(s, "    \"min_delta\": {:.4},", r.per_tile_quality.min_delta);
    let _ = writeln!(s, "    \"max_delta\": {:.4}", r.per_tile_quality.max_delta);
    s.push_str("  },\n");

    // Per-sequence GC summary
    s.push_str("  \"per_sequence_gc\": {\n");
    let _ = writeln!(
        s,
        "    \"status\": {},",
        json_escape(r.per_seq_gc.status.as_upper())
    );
    let _ = writeln!(s, "    \"mode\": {},", r.per_seq_gc.mode);
    let _ = writeln!(s, "    \"stdev\": {:.4},", r.per_seq_gc.stdev);
    let _ = writeln!(s, "    \"deviation_pct\": {:.4}", r.per_seq_gc.deviation_pct);
    s.push_str("  },\n");

    // Per-sequence quality mode
    s.push_str("  \"per_sequence_quality\": {\n");
    let _ = writeln!(
        s,
        "    \"status\": {},",
        json_escape(r.per_seq_quality.status.as_upper())
    );
    let _ = writeln!(s, "    \"mode_q\": {}", r.per_seq_quality.mode);
    s.push_str("  },\n");

    // Duplication summary
    s.push_str("  \"sequence_duplication\": {\n");
    let _ = writeln!(
        s,
        "    \"status\": {},",
        json_escape(r.duplication.status.as_upper())
    );
    let _ = writeln!(
        s,
        "    \"total_deduplicated_pct\": {:.4},",
        r.duplication.total_deduplicated_pct
    );
    s.push_str("    \"bins\": [");
    for (i, row) in r.duplication.bins.iter().enumerate() {
        if i > 0 {
            s.push_str(", ");
        }
        let _ = write!(
            s,
            "{{\"level\": {}, \"pct_dedup\": {:.4}, \"pct_total\": {:.4}}}",
            json_escape(row.label),
            row.pct_dedup,
            row.pct_total
        );
    }
    s.push_str("]\n  },\n");

    // Overrepresented sequences
    s.push_str("  \"overrepresented_sequences\": [\n");
    for (i, row) in r.overrepresented.rows.iter().enumerate() {
        let comma = if i + 1 < r.overrepresented.rows.len() { "," } else { "" };
        let _ = writeln!(
            s,
            "    {{\"sequence\": {}, \"count\": {}, \"percentage\": {:.4}, \"possible_source\": {}}}{}",
            json_escape(&row.sequence),
            row.count,
            row.percentage,
            json_escape(&row.possible_source),
            comma
        );
    }
    s.push_str("  ],\n");

    // Adapter content summary (final cumulative % per adapter)
    s.push_str("  \"adapter_content\": {\n");
    let _ = writeln!(
        s,
        "    \"status\": {},",
        json_escape(r.adapter_content.status.as_upper())
    );
    let _ = writeln!(s, "    \"max_pct\": {:.4},", r.adapter_content.max_pct);
    s.push_str("    \"final_pct_by_adapter\": {\n");
    let last_pcts = r
        .adapter_content
        .rows
        .last()
        .map(|row| row.pcts)
        .unwrap_or([0.0; 6]);
    for (i, a) in ADAPTERS.iter().enumerate() {
        let comma = if i + 1 < ADAPTERS.len() { "," } else { "" };
        let _ = writeln!(s, "      {}: {:.4}{}", json_escape(a.name), last_pcts[i], comma);
    }
    s.push_str("    }\n  }\n");

    s.push_str("}\n");
    s
}

/// Combine multiple sample reports into a single JSON array envelope.
pub fn format_combined_json(reports: &[(&str, &FastqcReport)]) -> String {
    let mut s = String::with_capacity(reports.len() * 16 * 1024);
    s.push_str("{\n  \"tool\": \"fastqc-rs\",\n  \"version\": \"0.1.0\",\n  \"reports\": {\n");
    for (i, (stem, rep)) in reports.iter().enumerate() {
        let comma = if i + 1 < reports.len() { "," } else { "" };
        let inner = format_summary_json(rep);
        let _ = write!(s, "    {}: ", json_escape(stem));
        for (lno, line) in inner.lines().enumerate() {
            if lno > 0 {
                s.push_str("    ");
            }
            s.push_str(line);
            s.push('\n');
        }
        // Replace final newline with comma if needed.
        if !comma.is_empty() && s.ends_with('\n') {
            s.pop();
            s.push_str(",\n");
        }
    }
    s.push_str("  }\n}\n");
    s
}
