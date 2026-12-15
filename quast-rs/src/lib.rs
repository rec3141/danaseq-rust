//! Pure-Rust QUAST and metaQUAST genome and metagenome assembly evaluation library.

pub mod align;
pub mod cli;
pub mod eval;
pub mod gz;
pub mod index;
pub mod minimizer;
pub mod report;
pub mod seq;
pub mod stats;
pub mod svg;

use std::fs;
use std::io;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::Instant;

use crate::align::{align_contigs, AlignParams};
use crate::cli::Config;
use crate::eval::evaluate_assembly;
use crate::index::{collect_reference_files, RefIndex};
use crate::report::{write_all_reports, AssemblyResult};
use crate::stats::compute_ref_free_from_file;
use crate::svg::write_svg;

/// Executes a full `quast-rs` evaluation pipeline and writes all reports and SVG charts.
pub fn run_pipeline(cfg: &Config) -> io::Result<(Vec<AssemblyResult>, Option<RefIndex>)> {
    let t0 = Instant::now();

    // Load and index references when `-r` or `--refs-dir` is provided.
    let ref_files = collect_reference_files(&cfg.references, cfg.refs_dir.as_deref())?;
    let ref_index = if !ref_files.is_empty() {
        let t_idx = Instant::now();
        let idx = RefIndex::build_from_files(&ref_files, cfg.k, cfg.w, cfg.threads)?;
        eprintln!(
            "[quast-rs] Indexed {} species ({} sequences, {} bp) in {:.2}s (k={}, w={}, max_occ={})",
            idx.species.len(),
            idx.refs.len(),
            idx.total_ref_bp,
            t_idx.elapsed().as_secs_f64(),
            idx.k,
            idx.w,
            idx.max_occ
        );
        Some(idx)
    } else {
        None
    };

    let results = if let Some(ref idx) = ref_index {
        let effective_min_identity = if cfg.min_identity_explicit {
            cfg.min_identity
        } else if idx.is_metaquast() {
            90.0
        } else {
            cfg.min_identity
        };
        let params = AlignParams {
            min_alignment: cfg.min_alignment,
            min_identity: effective_min_identity,
            extensive_mis_size: cfg.extensive_mis_size,
            local_mis_size: cfg.local_mis_size,
            circular: cfg.circular,
            threads: cfg.threads,
        };
        let mut out = Vec::with_capacity(cfg.assemblies.len());
        for (asm_path, label) in cfg.assemblies.iter().zip(cfg.labels.iter()) {
            let t_asm = Instant::now();
            let (ref_free, kept_contigs) =
                compute_ref_free_from_file(asm_path, label, cfg.min_contig, true)?;
            let alignments = align_contigs(&kept_contigs, idx, params);
            let ref_eval = evaluate_assembly(label, &ref_free, &alignments, idx, params);
            eprintln!(
                "[quast-rs] Evaluated {} ({} contigs, {} bp, GF={:.2}%, NGA50={}, mis={}) in {:.2}s",
                label,
                ref_free.num_contigs,
                ref_free.total_length,
                ref_eval.genome_fraction,
                ref_eval.nga50,
                ref_eval.extensive_misassemblies,
                t_asm.elapsed().as_secs_f64()
            );
            out.push(AssemblyResult {
                path: asm_path.to_string_lossy().into_owned(),
                ref_free,
                ref_eval: Some(ref_eval),
            });
        }
        out
    } else {
        // Reference-free mode: evaluate independent assemblies in parallel while preserving order.
        let n = cfg.assemblies.len();
        let workers = cfg.threads.max(1).min(n.max(1));
        if workers == 1 || n <= 1 {
            let mut out = Vec::with_capacity(n);
            for (asm_path, label) in cfg.assemblies.iter().zip(cfg.labels.iter()) {
                let (ref_free, _) =
                    compute_ref_free_from_file(asm_path, label, cfg.min_contig, false)?;
                out.push(AssemblyResult {
                    path: asm_path.to_string_lossy().into_owned(),
                    ref_free,
                    ref_eval: None,
                });
            }
            out
        } else {
            let mut slots: Vec<Option<io::Result<AssemblyResult>>> =
                (0..n).map(|_| None).collect();
            let next_idx = AtomicUsize::new(0);
            std::thread::scope(|scope| {
                let slot_base = slots.as_mut_ptr() as usize;
                let next_ref = &next_idx;
                let mut handles = Vec::with_capacity(workers);
                for _ in 0..workers {
                    handles.push(scope.spawn(move || loop {
                        let idx = next_ref.fetch_add(1, Ordering::Relaxed);
                        if idx >= n {
                            break;
                        }
                        let asm_path = &cfg.assemblies[idx];
                        let label = &cfg.labels[idx];
                        let res = compute_ref_free_from_file(asm_path, label, cfg.min_contig, false)
                            .map(|(ref_free, _)| AssemblyResult {
                                path: asm_path.to_string_lossy().into_owned(),
                                ref_free,
                                ref_eval: None,
                            });
                        // Safety: each `idx` is claimed by at most one thread.
                        unsafe {
                            *(slot_base as *mut Option<io::Result<AssemblyResult>>).add(idx) =
                                Some(res);
                        }
                    }));
                }
                for h in handles {
                    h.join().expect("ref-free worker panicked");
                }
            });
            let mut out = Vec::with_capacity(n);
            for slot in slots {
                out.push(slot.expect("missing assembly result")?);
            }
            out
        }
    };

    write_all_reports(cfg, &results, ref_index.as_ref())?;

    // Write standalone inline SVG inside output_dir and optionally to `--svg <path>`.
    let default_svg = cfg.output_dir.join("report.svg");
    write_svg(&default_svg, &results, ref_index.as_ref())?;
    if let Some(ref custom_svg) = cfg.svg_path {
        if let Some(parent) = custom_svg.parent() {
            if !parent.as_os_str().is_empty() {
                fs::create_dir_all(parent)?;
            }
        }
        write_svg(custom_svg, &results, ref_index.as_ref())?;
    }

    eprintln!(
        "[quast-rs] Wrote reports to {} in {:.2}s",
        cfg.output_dir.display(),
        t0.elapsed().as_secs_f64()
    );

    Ok((results, ref_index))
}
