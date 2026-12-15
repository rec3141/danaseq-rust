//! Multi-file assembly statistics calculator (`statswrapper.sh` / `stats.sh` equivalent).
//!
//! Computes contig/scaffold counts, total bp, N50/L50, N90/L90, max length, GC%,
//! and length-bin counts/bp (`>=1kb`, `>=2.5kb`, `>=10kb`, `>=50kb`) in TSV, JSON,
//! or BBTools `format=3` TSV layout.

use std::io::{self, Write};

use crate::fastx::{infer_format_from_name, FastxReader, FastxRecord, QualityOffset};
use crate::gzip::{open_auto_reader, validate_output_paths, AutoWriter};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StatsFormat {
    Tsv,
    Json,
    Bbtools3,
}

#[derive(Debug, Clone)]
pub struct StatsConfig {
    pub inputs: Vec<String>,
    pub out: Option<String>,
    pub format: StatsFormat,
    pub gap_len: usize,
    pub min_len: usize,
    pub threads: usize,
    pub overwrite: bool,
}

impl Default for StatsConfig {
    fn default() -> Self {
        Self {
            inputs: Vec::new(),
            out: None,
            format: StatsFormat::Tsv,
            gap_len: 10,
            min_len: 0,
            threads: 2,
            overwrite: true,
        }
    }
}

#[derive(Debug, Clone, Default)]
pub struct AssemblyStats {
    pub filename: String,
    pub n_scaffolds: usize,
    pub n_contigs: usize,
    pub scaf_bp: u64,
    pub contig_bp: u64,
    pub gap_pct: f64,
    pub scaf_n50: usize,
    pub scaf_l50: usize,
    pub scaf_n90: usize,
    pub scaf_l90: usize,
    pub ctg_n50: usize,
    pub ctg_l50: usize,
    pub ctg_n90: usize,
    pub ctg_l90: usize,
    pub scaf_max: usize,
    pub ctg_max: usize,
    pub gc_pct: f64,
    pub gc_std: f64,
    pub n_ge_1kb: usize,
    pub bp_ge_1kb: u64,
    pub n_ge_2_5kb: usize,
    pub bp_ge_2_5kb: u64,
    pub n_ge_10kb: usize,
    pub bp_ge_10kb: u64,
    pub n_ge_50kb: usize,
    pub bp_ge_50kb: u64,
}

/// Computes assembly statistics for a single FASTA/FASTQ file.
pub fn compute_file_stats(path: &str, gap_len: usize, min_len: usize) -> io::Result<AssemblyStats> {
    let reader = open_auto_reader(path)?;
    let mut fx = FastxReader::new(reader, infer_format_from_name(path), QualityOffset::Auto);
    let mut rec = FastxRecord::default();

    let mut scaf_lens: Vec<usize> = Vec::new();
    let mut ctg_lens: Vec<usize> = Vec::new();
    let mut scaf_gcs: Vec<f64> = Vec::new();

    let mut total_acgt: u64 = 0;
    let mut total_gc: u64 = 0;
    let mut scaf_bp: u64 = 0;
    let mut contig_bp: u64 = 0;

    let mut n_ge_1kb = 0usize;
    let mut bp_ge_1kb = 0u64;
    let mut n_ge_2_5kb = 0usize;
    let mut bp_ge_2_5kb = 0u64;
    let mut n_ge_10kb = 0usize;
    let mut bp_ge_10kb = 0u64;
    let mut n_ge_50kb = 0usize;
    let mut bp_ge_50kb = 0u64;

    while fx.next_record(&mut rec)? {
        let len = rec.seq.len();
        if len < min_len {
            continue;
        }
        scaf_lens.push(len);
        scaf_bp += len as u64;

        if len >= 1_000 {
            n_ge_1kb += 1;
            bp_ge_1kb += len as u64;
            if len >= 2_500 {
                n_ge_2_5kb += 1;
                bp_ge_2_5kb += len as u64;
                if len >= 10_000 {
                    n_ge_10kb += 1;
                    bp_ge_10kb += len as u64;
                    if len >= 50_000 {
                        n_ge_50kb += 1;
                        bp_ge_50kb += len as u64;
                    }
                }
            }
        }

        let mut s_acgt = 0u64;
        let mut s_gc = 0u64;
        let mut cur_ctg = 0usize;
        let mut n_run = 0usize;

        for &b in &rec.seq {
            match b {
                b'G' | b'g' | b'C' | b'c' => {
                    s_acgt += 1;
                    s_gc += 1;
                    if n_run >= gap_len {
                        if cur_ctg > 0 {
                            ctg_lens.push(cur_ctg);
                            contig_bp += cur_ctg as u64;
                            cur_ctg = 0;
                        }
                    } else {
                        cur_ctg += n_run;
                    }
                    n_run = 0;
                    cur_ctg += 1;
                }
                b'A' | b'a' | b'T' | b't' | b'U' | b'u' => {
                    s_acgt += 1;
                    if n_run >= gap_len {
                        if cur_ctg > 0 {
                            ctg_lens.push(cur_ctg);
                            contig_bp += cur_ctg as u64;
                            cur_ctg = 0;
                        }
                    } else {
                        cur_ctg += n_run;
                    }
                    n_run = 0;
                    cur_ctg += 1;
                }
                b'N' | b'n' => {
                    n_run += 1;
                }
                _ => {
                    if n_run >= gap_len {
                        if cur_ctg > 0 {
                            ctg_lens.push(cur_ctg);
                            contig_bp += cur_ctg as u64;
                            cur_ctg = 0;
                        }
                    } else {
                        cur_ctg += n_run;
                    }
                    n_run = 0;
                    cur_ctg += 1;
                }
            }
        }
        if n_run < gap_len {
            cur_ctg += n_run;
        }
        if cur_ctg > 0 {
            ctg_lens.push(cur_ctg);
            contig_bp += cur_ctg as u64;
        }

        total_acgt += s_acgt;
        total_gc += s_gc;
        if s_acgt > 0 {
            scaf_gcs.push((s_gc as f64) / (s_acgt as f64));
        }
    }

    let (scaf_n50, scaf_l50, scaf_n90, scaf_l90, scaf_max) = compute_nx_lx(&mut scaf_lens, scaf_bp);
    let (ctg_n50, ctg_l50, ctg_n90, ctg_l90, ctg_max) = compute_nx_lx(&mut ctg_lens, contig_bp);

    let gap_pct = if scaf_bp > 0 {
        100.0 * ((scaf_bp.saturating_sub(contig_bp)) as f64) / (scaf_bp as f64)
    } else {
        0.0
    };
    let gc_frac = if total_acgt > 0 {
        (total_gc as f64) / (total_acgt as f64)
    } else {
        0.0
    };
    let gc_std = if scaf_gcs.len() > 1 {
        let mean = scaf_gcs.iter().sum::<f64>() / (scaf_gcs.len() as f64);
        let var = scaf_gcs
            .iter()
            .map(|&v| {
                let d = v - mean;
                d * d
            })
            .sum::<f64>()
            / (scaf_gcs.len() as f64);
        var.sqrt()
    } else {
        0.0
    };

    Ok(AssemblyStats {
        filename: path.to_string(),
        n_scaffolds: scaf_lens.len(),
        n_contigs: ctg_lens.len(),
        scaf_bp,
        contig_bp,
        gap_pct,
        scaf_n50,
        scaf_l50,
        scaf_n90,
        scaf_l90,
        ctg_n50,
        ctg_l50,
        ctg_n90,
        ctg_l90,
        scaf_max,
        ctg_max,
        gc_pct: gc_frac * 100.0,
        gc_std,
        n_ge_1kb,
        bp_ge_1kb,
        n_ge_2_5kb,
        bp_ge_2_5kb,
        n_ge_10kb,
        bp_ge_10kb,
        n_ge_50kb,
        bp_ge_50kb,
    })
}

/// Computes standard `(N50, L50, N90, L90, max_len)` from sequence lengths and total bp.
/// N50/N90 are contig lengths; L50/L90 are contig counts.
pub fn compute_nx_lx(lens: &mut [usize], total_bp: u64) -> (usize, usize, usize, usize, usize) {
    if lens.is_empty() || total_bp == 0 {
        return (0, 0, 0, 0, 0);
    }
    lens.sort_unstable_by(|a, b| b.cmp(a));
    let max_len = lens[0];
    let half_target = (total_bp + 1) / 2;
    let ninety_target = (total_bp * 9 + 9) / 10;

    let mut cum: u64 = 0;
    let mut n50 = 0usize;
    let mut l50 = 0usize;
    let mut n90 = 0usize;
    let mut l90 = 0usize;

    for (idx, &len) in lens.iter().enumerate() {
        cum += len as u64;
        if l50 == 0 && cum >= half_target {
            n50 = len;
            l50 = idx + 1;
        }
        if l90 == 0 && cum >= ninety_target {
            n90 = len;
            l90 = idx + 1;
            break;
        }
    }

    (n50, l50, n90, l90, max_len)
}

/// Computes statistics across all input files and writes the formatted report.
pub fn run_stats(cfg: &StatsConfig) -> io::Result<Vec<AssemblyStats>> {
    if cfg.inputs.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "stats requires at least one input FASTA/FASTQ file",
        ));
    }
    let out_spec = cfg.out.as_deref().unwrap_or("stdout");
    let input_refs: Vec<&str> = cfg.inputs.iter().map(String::as_str).collect();
    validate_output_paths(&input_refs, &[out_spec], cfg.overwrite)?;

    let threads = cfg.threads.max(1).min(cfg.inputs.len());
    let mut results: Vec<Option<io::Result<AssemblyStats>>> = (0..cfg.inputs.len()).map(|_| None).collect();

    if threads <= 1 || cfg.inputs.len() == 1 {
        for (i, path) in cfg.inputs.iter().enumerate() {
            results[i] = Some(compute_file_stats(path, cfg.gap_len, cfg.min_len));
        }
    } else {
        let chunk = (cfg.inputs.len() + threads - 1) / threads;
        std::thread::scope(|s| {
            for (c_idx, out_chunk) in results.chunks_mut(chunk).enumerate() {
                let start = c_idx * chunk;
                let inputs = &cfg.inputs;
                let gap_len = cfg.gap_len;
                let min_len = cfg.min_len;
                s.spawn(move || {
                    for (off, slot) in out_chunk.iter_mut().enumerate() {
                        *slot = Some(compute_file_stats(&inputs[start + off], gap_len, min_len));
                    }
                });
            }
        });
    }

    let mut stats = Vec::with_capacity(cfg.inputs.len());
    for res in results {
        stats.push(res.unwrap()?);
    }

    let out_spec = cfg.out.as_deref().unwrap_or("stdout");
    let mut writer = AutoWriter::create(out_spec, cfg.overwrite, 2)?;
    match cfg.format {
        StatsFormat::Tsv => write_tsv(&mut writer, &stats)?,
        StatsFormat::Json => write_json(&mut writer, &stats)?,
        StatsFormat::Bbtools3 => write_bbtools_format3(&mut writer, &stats)?,
    }
    writer.finish()?;

    Ok(stats)
}

fn write_tsv<W: Write>(w: &mut W, rows: &[AssemblyStats]) -> io::Result<()> {
    writeln!(
        w,
        "file\tn_contigs\ttotal_bp\tn50\tl50\tn90\tl90\tmax_bp\tgc_pct\tn_ge_1kb\tbp_ge_1kb\tn_ge_2_5kb\tbp_ge_2_5kb\tn_ge_10kb\tbp_ge_10kb\tn_ge_50kb\tbp_ge_50kb"
    )?;
    for r in rows {
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.3}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            r.filename,
            r.n_scaffolds,
            r.scaf_bp,
            r.scaf_n50,
            r.scaf_l50,
            r.scaf_n90,
            r.scaf_l90,
            r.scaf_max,
            r.gc_pct,
            r.n_ge_1kb,
            r.bp_ge_1kb,
            r.n_ge_2_5kb,
            r.bp_ge_2_5kb,
            r.n_ge_10kb,
            r.bp_ge_10kb,
            r.n_ge_50kb,
            r.bp_ge_50kb
        )?;
    }
    Ok(())
}

/// Emits BBTools `statswrapper.sh format=3` TSV layout (BBTools labels L50 as `*_N50` and N50 as `*_L50`).
fn write_bbtools_format3<W: Write>(w: &mut W, rows: &[AssemblyStats]) -> io::Result<()> {
    writeln!(
        w,
        "n_scaffolds\tn_contigs\tscaf_bp\tcontig_bp\tgap_pct\tscaf_N50\tscaf_L50\tctg_N50\tctg_L50\tscaf_N90\tscaf_L90\tctg_N90\tctg_L90\tscaf_max\tctg_max\tscaf_n_gt50K\tscaf_pct_gt50K\tgc_avg\tgc_std\tfilename"
    )?;
    for r in rows {
        let pct_gt50k = if r.scaf_bp > 0 {
            100.0 * (r.bp_ge_50kb as f64) / (r.scaf_bp as f64)
        } else {
            0.0
        };
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{:.3}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.3}\t{:.5}\t{:.5}\t{}",
            r.n_scaffolds,
            r.n_contigs,
            r.scaf_bp,
            r.contig_bp,
            r.gap_pct,
            r.scaf_l50,
            r.scaf_n50,
            r.ctg_l50,
            r.ctg_n50,
            r.scaf_l90,
            r.scaf_n90,
            r.ctg_l90,
            r.ctg_n90,
            r.scaf_max,
            r.ctg_max,
            r.n_ge_50kb,
            pct_gt50k,
            r.gc_pct / 100.0,
            r.gc_std,
            r.filename
        )?;
    }
    Ok(())
}

fn write_json<W: Write>(w: &mut W, rows: &[AssemblyStats]) -> io::Result<()> {
    writeln!(w, "[")?;
    for (idx, r) in rows.iter().enumerate() {
        let comma = if idx + 1 < rows.len() { "," } else { "" };
        writeln!(w, "  {{")?;
        writeln!(w, "    \"file\": \"{}\",", json_escape(&r.filename))?;
        writeln!(w, "    \"n_scaffolds\": {},", r.n_scaffolds)?;
        writeln!(w, "    \"n_contigs\": {},", r.n_contigs)?;
        writeln!(w, "    \"total_bp\": {},", r.scaf_bp)?;
        writeln!(w, "    \"contig_bp\": {},", r.contig_bp)?;
        writeln!(w, "    \"gap_pct\": {:.4},", r.gap_pct)?;
        writeln!(w, "    \"n50\": {},", r.scaf_n50)?;
        writeln!(w, "    \"l50\": {},", r.scaf_l50)?;
        writeln!(w, "    \"n90\": {},", r.scaf_n90)?;
        writeln!(w, "    \"l90\": {},", r.scaf_l90)?;
        writeln!(w, "    \"max_bp\": {},", r.scaf_max)?;
        writeln!(w, "    \"gc_pct\": {:.4},", r.gc_pct)?;
        writeln!(w, "    \"gc_std\": {:.6},", r.gc_std)?;
        writeln!(w, "    \"n_ge_1kb\": {},", r.n_ge_1kb)?;
        writeln!(w, "    \"bp_ge_1kb\": {},", r.bp_ge_1kb)?;
        writeln!(w, "    \"n_ge_2_5kb\": {},", r.n_ge_2_5kb)?;
        writeln!(w, "    \"bp_ge_2_5kb\": {},", r.bp_ge_2_5kb)?;
        writeln!(w, "    \"n_ge_10kb\": {},", r.n_ge_10kb)?;
        writeln!(w, "    \"bp_ge_10kb\": {},", r.bp_ge_10kb)?;
        writeln!(w, "    \"n_ge_50kb\": {},", r.n_ge_50kb)?;
        writeln!(w, "    \"bp_ge_50kb\": {}", r.bp_ge_50kb)?;
        writeln!(w, "  }}{}", comma)?;
    }
    writeln!(w, "]")
}

fn json_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for ch in s.chars() {
        match ch {
            '\\' => out.push_str("\\\\"),
            '"' => out.push_str("\\\""),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if (c as u32) < 0x20 => out.push_str(&format!("\\u{:04x}", c as u32)),
            c => out.push(c),
        }
    }
    out
}
