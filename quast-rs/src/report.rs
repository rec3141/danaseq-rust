//! QUAST and metaQUAST tabular (TSV) and JSON report writers.

use std::fs::{self, File};
use std::io::{self, BufWriter, Write};
use std::path::Path;

use crate::cli::Config;
use crate::eval::RefEvalStats;
use crate::index::RefIndex;
use crate::stats::{RefFreeStats, LENGTH_THRESHOLDS};

/// Combined evaluation record for a single assembly.
#[derive(Clone, Debug)]
pub struct AssemblyResult {
    pub path: String,
    pub ref_free: RefFreeStats,
    pub ref_eval: Option<RefEvalStats>,
}

/// Writes all QUAST / metaQUAST reports into `cfg.output_dir`.
pub fn write_all_reports(
    cfg: &Config,
    results: &[AssemblyResult],
    ref_index: Option<&RefIndex>,
) -> io::Result<()> {
    fs::create_dir_all(&cfg.output_dir)?;

    let table = build_report_table(results, ref_index);
    write_tsv(&cfg.output_dir.join("report.tsv"), &table)?;
    write_transposed_tsv(&cfg.output_dir.join("transposed_report.tsv"), &table)?;
    write_json(&cfg.output_dir.join("report.json"), cfg, results, ref_index)?;

    if let Some(idx) = ref_index {
        write_misassemblies_tsv(&cfg.output_dir.join("misassemblies.tsv"), results)?;
        if idx.is_metaquast() {
            let comb_dir = cfg.output_dir.join("combined_reference");
            fs::create_dir_all(&comb_dir)?;
            write_metaquast_matrices(&comb_dir, results, idx)?;
        }
    }

    Ok(())
}

/// Builds the QUAST metric table (`rows[row_idx][col_idx]`, where col 0 is metric name).
pub fn build_report_table(
    results: &[AssemblyResult],
    ref_index: Option<&RefIndex>,
) -> Vec<Vec<String>> {
    let mut rows: Vec<Vec<String>> = Vec::new();

    // Header row.
    let mut header = vec!["Assembly".to_string()];
    for r in results {
        header.push(r.ref_free.label.clone());
    }
    rows.push(header);

    // Threshold contig counts.
    for (ti, &thr) in LENGTH_THRESHOLDS.iter().enumerate() {
        let mut row = vec![format!("# contigs (>= {} bp)", thr)];
        for r in results {
            row.push(r.ref_free.contigs_ge[ti].to_string());
        }
        rows.push(row);
    }

    // Threshold total lengths.
    for (ti, &thr) in LENGTH_THRESHOLDS.iter().enumerate() {
        let mut row = vec![format!("Total length (>= {} bp)", thr)];
        for r in results {
            row.push(r.ref_free.length_ge[ti].to_string());
        }
        rows.push(row);
    }

    // Primary kept-contig reference-free metrics.
    push_row(&mut rows, "# contigs", results, |r| {
        r.ref_free.num_contigs.to_string()
    });
    push_row(&mut rows, "Largest contig", results, |r| {
        r.ref_free.largest_contig.to_string()
    });
    push_row(&mut rows, "Total length", results, |r| {
        r.ref_free.total_length.to_string()
    });

    if let Some(idx) = ref_index {
        let ref_len = idx.total_ref_bp.to_string();
        let ref_gc = format!("{:.2}", idx.ref_gc_percent());
        push_row(&mut rows, "Reference length", results, |_| ref_len.clone());
        push_row(&mut rows, "GC (%)", results, |r| {
            format!("{:.2}", r.ref_free.gc_percent)
        });
        push_row(&mut rows, "Reference GC (%)", results, |_| ref_gc.clone());
    } else {
        push_row(&mut rows, "GC (%)", results, |r| {
            format!("{:.2}", r.ref_free.gc_percent)
        });
    }

    push_row(&mut rows, "N50", results, |r| r.ref_free.n50.to_string());
    push_row(&mut rows, "N75", results, |r| r.ref_free.n75.to_string());
    push_row(&mut rows, "N90", results, |r| r.ref_free.n90.to_string());
    push_row(&mut rows, "auN", results, |r| {
        format!("{:.1}", r.ref_free.aun)
    });
    push_row(&mut rows, "L50", results, |r| r.ref_free.l50.to_string());
    push_row(&mut rows, "L75", results, |r| r.ref_free.l75.to_string());
    push_row(&mut rows, "L90", results, |r| r.ref_free.l90.to_string());

    if ref_index.is_some() {
        push_row(&mut rows, "NG50", results, |r| {
            fmt_opt_nz(r.ref_eval.as_ref().map(|e| e.ng50))
        });
        push_row(&mut rows, "NG75", results, |r| {
            fmt_opt_nz(r.ref_eval.as_ref().map(|e| e.ng75))
        });
        push_row(&mut rows, "LG50", results, |r| {
            fmt_opt_nz(r.ref_eval.as_ref().map(|e| e.lg50))
        });
        push_row(&mut rows, "LG75", results, |r| {
            fmt_opt_nz(r.ref_eval.as_ref().map(|e| e.lg75))
        });
        push_row(&mut rows, "# misassemblies", results, |r| {
            r.ref_eval
                .as_ref()
                .map(|e| e.extensive_misassemblies.to_string())
                .unwrap_or_else(|| "-".to_string())
        });
        push_row(&mut rows, "    # relocations", results, |r| {
            r.ref_eval
                .as_ref()
                .map(|e| e.relocations.to_string())
                .unwrap_or_else(|| "-".to_string())
        });
        push_row(&mut rows, "    # translocations", results, |r| {
            r.ref_eval
                .as_ref()
                .map(|e| e.translocations.to_string())
                .unwrap_or_else(|| "-".to_string())
        });
        push_row(&mut rows, "    # inversions", results, |r| {
            r.ref_eval
                .as_ref()
                .map(|e| e.inversions.to_string())
                .unwrap_or_else(|| "-".to_string())
        });
        if ref_index.map(|i| i.is_metaquast()).unwrap_or(false) {
            push_row(
                &mut rows,
                "    # interspecies translocations",
                results,
                |r| {
                    r.ref_eval
                        .as_ref()
                        .map(|e| e.interspecies_translocations.to_string())
                        .unwrap_or_else(|| "-".to_string())
                },
            );
        }
        push_row(&mut rows, "# misassembled contigs", results, |r| {
            r.ref_eval
                .as_ref()
                .map(|e| e.misassembled_contigs.to_string())
                .unwrap_or_else(|| "-".to_string())
        });
        push_row(&mut rows, "Misassembled contigs length", results, |r| {
            r.ref_eval
                .as_ref()
                .map(|e| e.misassembled_contigs_length.to_string())
                .unwrap_or_else(|| "-".to_string())
        });
        push_row(&mut rows, "# local misassemblies", results, |r| {
            r.ref_eval
                .as_ref()
                .map(|e| e.local_misassemblies.to_string())
                .unwrap_or_else(|| "-".to_string())
        });
        push_row(&mut rows, "# unaligned contigs", results, |r| {
            r.ref_eval
                .as_ref()
                .map(|e| {
                    format!(
                        "{} + {} part",
                        e.fully_unaligned_contigs, e.partially_unaligned_contigs
                    )
                })
                .unwrap_or_else(|| "-".to_string())
        });
        push_row(&mut rows, "Unaligned length", results, |r| {
            r.ref_eval
                .as_ref()
                .map(|e| e.unaligned_length.to_string())
                .unwrap_or_else(|| "-".to_string())
        });
        push_row(&mut rows, "Genome fraction (%)", results, |r| {
            r.ref_eval
                .as_ref()
                .map(|e| format!("{:.3}", e.genome_fraction))
                .unwrap_or_else(|| "-".to_string())
        });
        push_row(&mut rows, "Duplication ratio", results, |r| {
            r.ref_eval
                .as_ref()
                .map(|e| format!("{:.3}", e.duplication_ratio))
                .unwrap_or_else(|| "-".to_string())
        });
        push_row(&mut rows, "Largest alignment", results, |r| {
            r.ref_eval
                .as_ref()
                .map(|e| e.largest_alignment.to_string())
                .unwrap_or_else(|| "-".to_string())
        });
        push_row(&mut rows, "Total aligned length", results, |r| {
            r.ref_eval
                .as_ref()
                .map(|e| e.total_aligned_length.to_string())
                .unwrap_or_else(|| "-".to_string())
        });
        push_row(&mut rows, "NA50", results, |r| {
            fmt_opt_nz(r.ref_eval.as_ref().map(|e| e.na50))
        });
        push_row(&mut rows, "NA75", results, |r| {
            fmt_opt_nz(r.ref_eval.as_ref().map(|e| e.na75))
        });
        push_row(&mut rows, "NGA50", results, |r| {
            fmt_opt_nz(r.ref_eval.as_ref().map(|e| e.nga50))
        });
        push_row(&mut rows, "NGA75", results, |r| {
            fmt_opt_nz(r.ref_eval.as_ref().map(|e| e.nga75))
        });
        push_row(&mut rows, "LA50", results, |r| {
            fmt_opt_nz(r.ref_eval.as_ref().map(|e| e.la50))
        });
        push_row(&mut rows, "LGA50", results, |r| {
            fmt_opt_nz(r.ref_eval.as_ref().map(|e| e.lga50))
        });
        push_row(&mut rows, "# mismatches per 100 kbp", results, |r| {
            r.ref_eval
                .as_ref()
                .map(|e| format!("{:.2}", e.mismatches_per_100kbp))
                .unwrap_or_else(|| "-".to_string())
        });
        push_row(&mut rows, "# indels per 100 kbp", results, |r| {
            r.ref_eval
                .as_ref()
                .map(|e| format!("{:.2}", e.indels_per_100kbp))
                .unwrap_or_else(|| "-".to_string())
        });
        push_row(&mut rows, "# short indels (<= 5 bp)", results, |r| {
            r.ref_eval
                .as_ref()
                .map(|e| e.short_indels.to_string())
                .unwrap_or_else(|| "-".to_string())
        });
        push_row(&mut rows, "# long indels (> 5 bp)", results, |r| {
            r.ref_eval
                .as_ref()
                .map(|e| e.long_indels.to_string())
                .unwrap_or_else(|| "-".to_string())
        });
    }

    push_row(&mut rows, "# N's per 100 kbp", results, |r| {
        format!("{:.2}", r.ref_free.ns_per_100kbp)
    });
    push_row(&mut rows, "# circular contigs (header)", results, |r| {
        r.ref_free.circular_header_contigs.to_string()
    });
    push_row(&mut rows, "# circular contigs (end-overlap)", results, |r| {
        r.ref_free.circular_overlap_contigs.to_string()
    });
    push_row(&mut rows, "# homopolymers (>= 6 bp) per 100 kbp", results, |r| {
        format!("{:.2}", r.ref_free.homopolymers_ge6_per_100kbp)
    });
    push_row(&mut rows, "Max homopolymer length", results, |r| {
        r.ref_free.max_homopolymer_len.to_string()
    });

    rows
}

fn push_row<F>(rows: &mut Vec<Vec<String>>, name: &str, results: &[AssemblyResult], f: F)
where
    F: Fn(&AssemblyResult) -> String,
{
    let mut row = Vec::with_capacity(results.len() + 1);
    row.push(name.to_string());
    for r in results {
        row.push(f(r));
    }
    rows.push(row);
}

fn fmt_opt_nz(v: Option<usize>) -> String {
    match v {
        Some(x) if x > 0 => x.to_string(),
        _ => "-".to_string(),
    }
}

fn write_tsv(path: &Path, rows: &[Vec<String>]) -> io::Result<()> {
    let mut w = BufWriter::new(File::create(path)?);
    for row in rows {
        writeln!(w, "{}", row.join("\t"))?;
    }
    w.flush()
}

fn write_transposed_tsv(path: &Path, rows: &[Vec<String>]) -> io::Result<()> {
    let mut w = BufWriter::new(File::create(path)?);
    if rows.is_empty() {
        return Ok(());
    }
    let ncols = rows[0].len();
    for c in 0..ncols {
        let mut line = Vec::with_capacity(rows.len());
        for row in rows {
            line.push(row[c].as_str());
        }
        writeln!(w, "{}", line.join("\t"))?;
    }
    w.flush()
}

fn write_misassemblies_tsv(path: &Path, results: &[AssemblyResult]) -> io::Result<()> {
    let mut w = BufWriter::new(File::create(path)?);
    writeln!(
        w,
        "assembly\tcontig\tcontig_len\tbreakpoint_qpos\tkind\tref1\tr1_start\tr1_end\tstrand1\tref2\tr2_start\tr2_end\tstrand2\tref_gap\tquery_gap\tinconsistency\tspecies1\tspecies2"
    )?;
    for r in results {
        if let Some(ev) = &r.ref_eval {
            for e in &ev.events {
                writeln!(
                    w,
                    "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                    e.assembly,
                    e.contig,
                    e.contig_len,
                    e.breakpoint_qpos,
                    e.kind.as_str(),
                    e.ref1,
                    e.r1_start,
                    e.r1_end,
                    e.strand1,
                    e.ref2,
                    e.r2_start,
                    e.r2_end,
                    e.strand2,
                    e.ref_gap,
                    e.query_gap,
                    e.inconsistency,
                    e.species1,
                    e.species2
                )?;
            }
        }
    }
    w.flush()
}

fn write_metaquast_matrices(
    comb_dir: &Path,
    results: &[AssemblyResult],
    index: &RefIndex,
) -> io::Result<()> {
    let write_matrix = |filename: &str, fmt: fn(&crate::eval::SpeciesEvalStats) -> String| -> io::Result<()> {
        let mut w = BufWriter::new(File::create(comb_dir.join(filename))?);
        write!(w, "Reference")?;
        for r in results {
            write!(w, "\t{}", r.ref_free.label)?;
        }
        writeln!(w)?;
        for (sp_idx, sp) in index.species.iter().enumerate() {
            write!(w, "{}", sp.name)?;
            for r in results {
                if let Some(ev) = &r.ref_eval {
                    write!(w, "\t{}", fmt(&ev.per_species[sp_idx]))?;
                } else {
                    write!(w, "\t-")?;
                }
            }
            writeln!(w)?;
        }
        w.flush()
    };

    write_matrix("genome_fraction.tsv", |s| format!("{:.3}", s.genome_fraction))?;
    write_matrix("misassemblies.tsv", |s| s.extensive_misassemblies.to_string())?;
    write_matrix("nga50.tsv", |s| {
        if s.nga50 > 0 {
            s.nga50.to_string()
        } else {
            "-".to_string()
        }
    })?;
    write_matrix("duplication_ratio.tsv", |s| {
        format!("{:.3}", s.duplication_ratio)
    })?;
    write_matrix("mismatches_per_100kbp.tsv", |s| {
        format!("{:.2}", s.mismatches_per_100kbp)
    })?;
    write_matrix("indels_per_100kbp.tsv", |s| {
        format!("{:.2}", s.indels_per_100kbp)
    })?;

    // Full long-format per-species summary table.
    let mut sw = BufWriter::new(File::create(comb_dir.join("summary.tsv"))?);
    writeln!(
        sw,
        "assembly\treference\tref_length\tcovered_bases\tgenome_fraction\tduplication_ratio\ttotal_aligned_length\tlargest_alignment\tna50\tnga50\tlga50\textensive_misassemblies\trelocations\tinversions\ttranslocations\tinterspecies_translocations\tlocal_misassemblies\tmismatches_per_100kbp\tindels_per_100kbp"
    )?;
    for r in results {
        if let Some(ev) = &r.ref_eval {
            for s in &ev.per_species {
                writeln!(
                    sw,
                    "{}\t{}\t{}\t{}\t{:.3}\t{:.3}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.2}\t{:.2}",
                    r.ref_free.label,
                    s.species_name,
                    s.ref_length,
                    s.covered_ref_bases,
                    s.genome_fraction,
                    s.duplication_ratio,
                    s.total_aligned_length,
                    s.largest_alignment,
                    s.na50,
                    s.nga50,
                    s.lga50,
                    s.extensive_misassemblies,
                    s.relocations,
                    s.inversions,
                    s.translocations,
                    s.interspecies_translocations,
                    s.local_misassemblies,
                    s.mismatches_per_100kbp,
                    s.indels_per_100kbp
                )?;
            }
        }
    }
    sw.flush()
}

/// Escapes a string as a valid JSON string literal.
pub fn json_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len() + 2);
    out.push('"');
    for ch in s.chars() {
        match ch {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if (c as u32) < 0x20 => {
                out.push_str(&format!("\\u{:04x}", c as u32));
            }
            c => out.push(c),
        }
    }
    out.push('"');
    out
}

fn fmt_f64(v: f64, prec: usize) -> String {
    if v.is_finite() {
        format!("{:.*}", prec, v)
    } else {
        "0.0".to_string()
    }
}

fn write_json(
    path: &Path,
    cfg: &Config,
    results: &[AssemblyResult],
    ref_index: Option<&RefIndex>,
) -> io::Result<()> {
    let mut w = BufWriter::new(File::create(path)?);
    writeln!(w, "{{")?;
    writeln!(w, "  \"tool\": \"quast-rs\",")?;
    writeln!(w, "  \"version\": {},", json_escape(crate::cli::VERSION))?;
    let is_metaquast = ref_index.map_or(false, |idx| idx.is_metaquast());
    let effective_min_identity = cfg.effective_min_identity(is_metaquast);
    writeln!(w, "  \"config\": {{")?;
    writeln!(w, "    \"min_contig\": {},", cfg.min_contig)?;
    writeln!(w, "    \"min_alignment\": {},", cfg.min_alignment)?;
    writeln!(w, "    \"min_identity\": {},", fmt_f64(effective_min_identity, 2))?;
    writeln!(w, "    \"circular\": {},", cfg.circular)?;
    writeln!(w, "    \"extensive_mis_size\": {},", cfg.extensive_mis_size)?;
    writeln!(w, "    \"local_mis_size\": {},", cfg.local_mis_size)?;
    writeln!(w, "    \"threads\": {},", cfg.threads)?;
    writeln!(w, "    \"k\": {},", cfg.k)?;
    writeln!(w, "    \"w\": {}", cfg.w)?;
    writeln!(w, "  }},")?;

    if let Some(idx) = ref_index {
        writeln!(w, "  \"reference\": {{")?;
        writeln!(w, "    \"metaquast_mode\": {},", idx.is_metaquast())?;
        writeln!(w, "    \"num_species\": {},", idx.species.len())?;
        writeln!(w, "    \"num_sequences\": {},", idx.refs.len())?;
        writeln!(w, "    \"total_length\": {},", idx.total_ref_bp)?;
        writeln!(w, "    \"gc_percent\": {}", fmt_f64(idx.ref_gc_percent(), 3))?;
        writeln!(w, "  }},")?;
    } else {
        writeln!(w, "  \"reference\": null,")?;
    }

    writeln!(w, "  \"assemblies\": [")?;
    for (ai, r) in results.iter().enumerate() {
        let rf = &r.ref_free;
        writeln!(w, "    {{")?;
        writeln!(w, "      \"label\": {},", json_escape(&rf.label))?;
        writeln!(w, "      \"path\": {},", json_escape(&r.path))?;
        writeln!(w, "      \"num_contigs\": {},", rf.num_contigs)?;
        writeln!(w, "      \"total_length\": {},", rf.total_length)?;
        writeln!(w, "      \"largest_contig\": {},", rf.largest_contig)?;
        writeln!(w, "      \"gc_percent\": {},", fmt_f64(rf.gc_percent, 3))?;
        writeln!(w, "      \"n50\": {},", rf.n50)?;
        writeln!(w, "      \"n75\": {},", rf.n75)?;
        writeln!(w, "      \"n90\": {},", rf.n90)?;
        writeln!(w, "      \"aun\": {},", fmt_f64(rf.aun, 2))?;
        writeln!(w, "      \"l50\": {},", rf.l50)?;
        writeln!(w, "      \"l75\": {},", rf.l75)?;
        writeln!(w, "      \"l90\": {},", rf.l90)?;
        writeln!(w, "      \"n_count\": {},", rf.n_count)?;
        writeln!(w, "      \"ns_per_100kbp\": {},", fmt_f64(rf.ns_per_100kbp, 3))?;

        writeln!(w, "      \"thresholds\": {{")?;
        for (ti, &thr) in LENGTH_THRESHOLDS.iter().enumerate() {
            let comma = if ti + 1 < LENGTH_THRESHOLDS.len() { "," } else { "" };
            writeln!(
                w,
                "        \"ge_{}\": {{\"contigs\": {}, \"length\": {}}}{}",
                thr, rf.contigs_ge[ti], rf.length_ge[ti], comma
            )?;
        }
        writeln!(w, "      }},")?;

        writeln!(w, "      \"circular_homopolymer\": {{")?;
        writeln!(w, "        \"circular_header_contigs\": {},", rf.circular_header_contigs)?;
        writeln!(w, "        \"circular_overlap_contigs\": {},", rf.circular_overlap_contigs)?;
        writeln!(w, "        \"homopolymer_runs_ge6\": {},", rf.homopolymer_runs_ge6)?;
        writeln!(w, "        \"homopolymer_runs_ge10\": {},", rf.homopolymer_runs_ge10)?;
        writeln!(w, "        \"max_homopolymer_len\": {},", rf.max_homopolymer_len)?;
        writeln!(
            w,
            "        \"homopolymers_ge6_per_100kbp\": {}",
            fmt_f64(rf.homopolymers_ge6_per_100kbp, 3)
        )?;
        writeln!(w, "      }},")?;

        // GC histogram (20 bins).
        write!(w, "      \"gc_hist_contigs\": [")?;
        for (bi, &v) in rf.gc_hist_contigs.iter().enumerate() {
            if bi > 0 {
                write!(w, ", ")?;
            }
            write!(w, "{}", v)?;
        }
        writeln!(w, "],")?;

        write!(w, "      \"gc_hist_bases\": [")?;
        for (bi, &v) in rf.gc_hist_bases.iter().enumerate() {
            if bi > 0 {
                write!(w, ", ")?;
            }
            write!(w, "{}", v)?;
        }
        writeln!(w, "],")?;

        if let Some(ev) = &r.ref_eval {
            writeln!(w, "      \"ref_eval\": {{")?;
            writeln!(w, "        \"covered_ref_bases\": {},", ev.covered_ref_bases)?;
            writeln!(w, "        \"genome_fraction\": {},", fmt_f64(ev.genome_fraction, 4))?;
            writeln!(w, "        \"total_aligned_length\": {},", ev.total_aligned_length)?;
            writeln!(w, "        \"duplication_ratio\": {},", fmt_f64(ev.duplication_ratio, 4))?;
            writeln!(w, "        \"largest_alignment\": {},", ev.largest_alignment)?;
            writeln!(w, "        \"ng50\": {},", ev.ng50)?;
            writeln!(w, "        \"ng75\": {},", ev.ng75)?;
            writeln!(w, "        \"lg50\": {},", ev.lg50)?;
            writeln!(w, "        \"lg75\": {},", ev.lg75)?;
            writeln!(w, "        \"na50\": {},", ev.na50)?;
            writeln!(w, "        \"na75\": {},", ev.na75)?;
            writeln!(w, "        \"na90\": {},", ev.na90)?;
            writeln!(w, "        \"la50\": {},", ev.la50)?;
            writeln!(w, "        \"nga50\": {},", ev.nga50)?;
            writeln!(w, "        \"nga75\": {},", ev.nga75)?;
            writeln!(w, "        \"lga50\": {},", ev.lga50)?;
            writeln!(w, "        \"extensive_misassemblies\": {},", ev.extensive_misassemblies)?;
            writeln!(w, "        \"relocations\": {},", ev.relocations)?;
            writeln!(w, "        \"inversions\": {},", ev.inversions)?;
            writeln!(w, "        \"translocations\": {},", ev.translocations)?;
            writeln!(
                w,
                "        \"interspecies_translocations\": {},",
                ev.interspecies_translocations
            )?;
            writeln!(w, "        \"misassembled_contigs\": {},", ev.misassembled_contigs)?;
            writeln!(
                w,
                "        \"misassembled_contigs_length\": {},",
                ev.misassembled_contigs_length
            )?;
            writeln!(w, "        \"local_misassemblies\": {},", ev.local_misassemblies)?;
            writeln!(w, "        \"fully_unaligned_contigs\": {},", ev.fully_unaligned_contigs)?;
            writeln!(
                w,
                "        \"partially_unaligned_contigs\": {},",
                ev.partially_unaligned_contigs
            )?;
            writeln!(w, "        \"unaligned_length\": {},", ev.unaligned_length)?;
            writeln!(w, "        \"total_mismatches\": {},", ev.total_mismatches)?;
            writeln!(
                w,
                "        \"mismatches_per_100kbp\": {},",
                fmt_f64(ev.mismatches_per_100kbp, 3)
            )?;
            writeln!(w, "        \"total_indels\": {},", ev.total_indels)?;
            writeln!(w, "        \"short_indels\": {},", ev.short_indels)?;
            writeln!(w, "        \"long_indels\": {},", ev.long_indels)?;
            writeln!(w, "        \"indel_bases\": {},", ev.indel_bases)?;
            writeln!(
                w,
                "        \"indels_per_100kbp\": {},",
                fmt_f64(ev.indels_per_100kbp, 3)
            )?;
            writeln!(w, "        \"avg_identity\": {},", fmt_f64(ev.avg_identity, 4))?;
            writeln!(w, "        \"per_species\": [")?;
            for (si, s) in ev.per_species.iter().enumerate() {
                let scomma = if si + 1 < ev.per_species.len() { "," } else { "" };
                writeln!(
                    w,
                    "          {{\"species\": {}, \"ref_length\": {}, \"covered_ref_bases\": {}, \"genome_fraction\": {}, \"duplication_ratio\": {}, \"total_aligned_length\": {}, \"largest_alignment\": {}, \"na50\": {}, \"nga50\": {}, \"lga50\": {}, \"extensive_misassemblies\": {}, \"relocations\": {}, \"inversions\": {}, \"translocations\": {}, \"interspecies_translocations\": {}, \"local_misassemblies\": {}, \"mismatches_per_100kbp\": {}, \"indels_per_100kbp\": {}}}{}",
                    json_escape(&s.species_name),
                    s.ref_length,
                    s.covered_ref_bases,
                    fmt_f64(s.genome_fraction, 4),
                    fmt_f64(s.duplication_ratio, 4),
                    s.total_aligned_length,
                    s.largest_alignment,
                    s.na50,
                    s.nga50,
                    s.lga50,
                    s.extensive_misassemblies,
                    s.relocations,
                    s.inversions,
                    s.translocations,
                    s.interspecies_translocations,
                    s.local_misassemblies,
                    fmt_f64(s.mismatches_per_100kbp, 3),
                    fmt_f64(s.indels_per_100kbp, 3),
                    scomma
                )?;
            }
            writeln!(w, "        ]")?;
            writeln!(w, "      }}")?;
        } else {
            writeln!(w, "      \"ref_eval\": null")?;
        }

        let comma = if ai + 1 < results.len() { "," } else { "" };
        writeln!(w, "    }}{}", comma)?;
    }
    writeln!(w, "  ]")?;
    writeln!(w, "}}")?;
    w.flush()
}
