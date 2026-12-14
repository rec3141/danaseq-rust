//! End-to-end prokaryotic genome & metagenome annotation pipeline:
//! Stage 1 (rRNA, tRNA, tmRNA, CRISPR) -> Stage 2 (masked CDS calling) ->
//! Stage 3 (protein DB + HMMER functional transfer & locus tagging) -> Stage 4 (outputs).

use std::collections::HashMap;
use std::fs::{self, File};
use std::io::{self, BufWriter, Write};
use std::path::{Path, PathBuf};

use crate::annotate::{
    build_annotated_features, AnnotatedFeature, HmmHit, ProteinDb, ProteinSearchConfig,
};
use crate::cds::{call_all_auto_masked, call_all_fixed_masked, CallConfig};
use crate::crispr::{scan_crispr_contig, CrisprArray, CrisprConfig};
use crate::fasta::Contig;
use crate::genetic_code::CodeMode;
use crate::output::{
    write_faa, write_ffn, write_fna, write_gbff, write_gff3, write_summary_txt, write_tsv,
    AnnotationSummary,
};
use crate::rrna::{RrnaCall, RrnaScanner};
use crate::trna::{TmrnaCall, TrnaCall, TrnaScanner};

/// Full configuration for `run_annotation`.
#[derive(Clone, Debug)]
pub struct AnnotateConfig {
    pub code_mode: CodeMode,
    pub cds_cfg: CallConfig,
    pub crispr_cfg: CrisprConfig,
    pub prot_cfg: ProteinSearchConfig,
    pub locus_tag: String,
    pub prefix: String,
    pub threads: usize,
    pub skip_rrna: bool,
    pub skip_trna: bool,
    pub skip_tmrna: bool,
    pub skip_crispr: bool,
    pub include_gff_fasta: bool,
    pub write_gbff: bool,
    pub write_fna: bool,
}

impl Default for AnnotateConfig {
    fn default() -> Self {
        Self {
            code_mode: CodeMode::Fixed(crate::genetic_code::GeneticCode::Code11),
            cds_cfg: CallConfig::default(),
            crispr_cfg: CrisprConfig::default(),
            prot_cfg: ProteinSearchConfig::default(),
            locus_tag: "BAKTA".to_string(),
            prefix: "annotation".to_string(),
            threads: 2,
            skip_rrna: false,
            skip_trna: false,
            skip_tmrna: false,
            skip_crispr: false,
            include_gff_fasta: false,
            write_gbff: true,
            write_fna: true,
        }
    }
}

/// Complete in-memory result of an annotation run.
pub struct AnnotationResult {
    pub features: Vec<AnnotatedFeature>,
    pub summary: AnnotationSummary,
}

/// Execute Stages 1–3 across `contigs` in parallel and return all annotated features & summary stats.
pub fn annotate_contigs(
    contigs: &[Contig],
    cfg: &AnnotateConfig,
    protein_db: Option<&ProteinDb>,
    hmm_hits: Option<&HashMap<String, Vec<HmmHit>>>,
) -> AnnotationResult {
    let n = contigs.len();
    let n_threads = cfg.threads.max(1).min(n.max(1));

    // Stage 1: Parallel structural RNA (rRNA, tRNA, tmRNA) and CRISPR scanning.
    let rrna_scanner = RrnaScanner::new();
    let trna_scanner = TrnaScanner::new();

    type Stage1Tuple = (
        Vec<RrnaCall>,
        Vec<TrnaCall>,
        Vec<TmrnaCall>,
        Vec<CrisprArray>,
    );
    let mut stage1: Vec<Option<Stage1Tuple>> = (0..n).map(|_| None).collect();

    if n > 0 {
        let next_idx = std::sync::atomic::AtomicUsize::new(0);
        let batches: Vec<Vec<(usize, Stage1Tuple)>> = std::thread::scope(|scope| {
            let mut handles = Vec::with_capacity(n_threads);
            for _ in 0..n_threads {
                let next_ref = &next_idx;
                let rrna_ref = &rrna_scanner;
                let trna_ref = &trna_scanner;
                handles.push(scope.spawn(move || {
                    let mut local = Vec::new();
                    loop {
                        let i = next_ref.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                        if i >= n {
                            break;
                        }
                        let c = &contigs[i];
                        let need_rc = !cfg.skip_rrna || !cfg.skip_trna || !cfg.skip_tmrna;
                        let rc = if need_rc { c.revcomp() } else { Vec::new() };

                        let rrnas = if cfg.skip_rrna {
                            Vec::new()
                        } else {
                            rrna_ref.scan_contig(c, &rc)
                        };

                        let (mut trnas, mut tmrnas) = if cfg.skip_trna && cfg.skip_tmrna {
                            (Vec::new(), Vec::new())
                        } else {
                            trna_ref.scan_contig(c, &rc)
                        };
                        if cfg.skip_trna {
                            trnas.clear();
                        }
                        if cfg.skip_tmrna {
                            tmrnas.clear();
                        }

                        // Suppress tRNAs/tmRNAs that fall inside a detected rRNA gene.
                        if !rrnas.is_empty() {
                            trnas.retain(|t| {
                                !rrnas.iter().any(|r| t.start < r.end && r.start < t.end)
                            });
                            tmrnas.retain(|m| {
                                !rrnas.iter().any(|r| m.start < r.end && r.start < m.end)
                            });
                        }

                        let mut crisprs = if cfg.skip_crispr {
                            Vec::new()
                        } else {
                            scan_crispr_contig(c, &cfg.crispr_cfg)
                        };
                        // Suppress CRISPRs overlapping rRNAs/tRNAs.
                        if !crisprs.is_empty() && (!rrnas.is_empty() || !trnas.is_empty()) {
                            crisprs.retain(|cr| {
                                !rrnas.iter().any(|r| cr.start < r.end && r.start < cr.end)
                                    && !trnas.iter().any(|t| cr.start < t.end && t.start < cr.end)
                            });
                        }

                        local.push((i, (rrnas, trnas, tmrnas, crisprs)));
                    }
                    local
                }));
            }
            handles.into_iter().map(|h| h.join().unwrap()).collect()
        });

        for batch in batches {
            for (i, tup) in batch {
                stage1[i] = Some(tup);
            }
        }
    }

    let mut rrnas_per_contig = Vec::with_capacity(n);
    let mut trnas_per_contig = Vec::with_capacity(n);
    let mut tmrnas_per_contig = Vec::with_capacity(n);
    let mut crisprs_per_contig = Vec::with_capacity(n);
    let mut masked_per_contig: Vec<Vec<(usize, usize)>> = Vec::with_capacity(n);

    for slot in stage1 {
        let (rrnas, trnas, tmrnas, crisprs) = slot.unwrap();
        let mut masks: Vec<(usize, usize)> =
            Vec::with_capacity(rrnas.len() + trnas.len() + tmrnas.len() + crisprs.len());
        for r in &rrnas {
            masks.push((r.start, r.end));
        }
        for t in &trnas {
            masks.push((t.start, t.end));
        }
        for m in &tmrnas {
            masks.push((m.start, m.end));
        }
        for cr in &crisprs {
            masks.push((cr.start, cr.end));
        }
        masks.sort_unstable();
        masked_per_contig.push(masks);
        rrnas_per_contig.push(rrnas);
        trnas_per_contig.push(trnas);
        tmrnas_per_contig.push(tmrnas);
        crisprs_per_contig.push(crisprs);
    }

    // Stage 2: Prokaryotic CDS calling masking out all Stage 1 structural RNAs & CRISPR arrays.
    let mut cds_cfg = cfg.cds_cfg;
    cds_cfg.threads = cfg.threads.max(1);
    let cds_results = match cfg.code_mode {
        CodeMode::Fixed(code) => call_all_fixed_masked(contigs, code, &cds_cfg, &masked_per_contig),
        CodeMode::Auto => call_all_auto_masked(contigs, &cds_cfg, &masked_per_contig),
    };
    let cds_per_contig: Vec<Vec<_>> = cds_results.into_iter().map(|r| r.genes).collect();

    // Stage 3: Functional product transfer (`--proteins` & `--hmm-tblout`) and locus tagging.
    let features = build_annotated_features(
        contigs,
        &rrnas_per_contig,
        &trnas_per_contig,
        &tmrnas_per_contig,
        &crisprs_per_contig,
        &cds_per_contig,
        &cfg.locus_tag,
        protein_db,
        &cfg.prot_cfg,
        hmm_hits,
        cfg.threads,
    );

    let summary = AnnotationSummary::compute(contigs, &features);
    AnnotationResult { features, summary }
}

/// Write Stage 4 output suite into `outdir` using `cfg.prefix`.
pub fn write_output_suite(
    outdir: &Path,
    contigs: &[Contig],
    result: &AnnotationResult,
    cfg: &AnnotateConfig,
) -> io::Result<Vec<PathBuf>> {
    fs::create_dir_all(outdir)?;
    let pfx = &cfg.prefix;
    let mut written = Vec::new();

    // 1. <prefix>.gff3
    let gff_path = outdir.join(format!("{}.gff3", pfx));
    {
        let mut w = BufWriter::with_capacity(256 * 1024, File::create(&gff_path)?);
        write_gff3(&mut w, contigs, &result.features, cfg.include_gff_fasta)?;
        w.flush()?;
    }
    written.push(gff_path);

    // 2. <prefix>.tsv
    let tsv_path = outdir.join(format!("{}.tsv", pfx));
    {
        let mut w = BufWriter::with_capacity(256 * 1024, File::create(&tsv_path)?);
        write_tsv(&mut w, &result.features)?;
        w.flush()?;
    }
    written.push(tsv_path);

    // 3. <prefix>.faa & <prefix>.hypotheticals.faa
    let faa_path = outdir.join(format!("{}.faa", pfx));
    {
        let mut w = BufWriter::with_capacity(256 * 1024, File::create(&faa_path)?);
        write_faa(&mut w, &result.features, false)?;
        w.flush()?;
    }
    written.push(faa_path);

    let hyp_path = outdir.join(format!("{}.hypotheticals.faa", pfx));
    {
        let mut w = BufWriter::with_capacity(256 * 1024, File::create(&hyp_path)?);
        write_faa(&mut w, &result.features, true)?;
        w.flush()?;
    }
    written.push(hyp_path);

    // 4. <prefix>.ffn
    let ffn_path = outdir.join(format!("{}.ffn", pfx));
    {
        let mut w = BufWriter::with_capacity(256 * 1024, File::create(&ffn_path)?);
        write_ffn(&mut w, &result.features)?;
        w.flush()?;
    }
    written.push(ffn_path);

    // 5. <prefix>.fna
    if cfg.write_fna {
        let fna_path = outdir.join(format!("{}.fna", pfx));
        {
            let mut w = BufWriter::with_capacity(256 * 1024, File::create(&fna_path)?);
            write_fna(&mut w, contigs)?;
            w.flush()?;
        }
        written.push(fna_path);
    }

    // 6. <prefix>.gbff
    if cfg.write_gbff {
        let gbff_path = outdir.join(format!("{}.gbff", pfx));
        {
            let mut w = BufWriter::with_capacity(512 * 1024, File::create(&gbff_path)?);
            write_gbff(&mut w, contigs, &result.features)?;
            w.flush()?;
        }
        written.push(gbff_path);
    }

    // 7. <prefix>.txt
    let txt_path = outdir.join(format!("{}.txt", pfx));
    {
        let mut w = BufWriter::with_capacity(64 * 1024, File::create(&txt_path)?);
        write_summary_txt(&mut w, &result.summary)?;
        w.flush()?;
    }
    written.push(txt_path);

    Ok(written)
}
