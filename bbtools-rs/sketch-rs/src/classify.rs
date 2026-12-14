use std::io::Write;
use std::path::Path;
use std::sync::atomic::{AtomicUsize, Ordering};

use crate::db::SketchDb;
use crate::io::{SeqReader, SeqRecord};
use crate::kmer::{containment_ani, sketch_below_threshold, SketchMode};
use crate::taxonomy::Lineage;

/// Parameters controlling contig/MAG taxonomic classification and LCA resolution.
#[derive(Clone, Debug)]
pub struct ClassifyConfig {
    pub min_hits: u32,
    pub min_ani: f64,
    pub min_containment: f64,
    pub lca_margin: f64,
    pub threads: usize,
    pub id_col: String,
    pub extended: bool,
}

impl Default for ClassifyConfig {
    fn default() -> Self {
        Self {
            min_hits: 2,
            min_ani: 75.0,
            min_containment: 0.01,
            lca_margin: 1.0,
            threads: 1,
            id_col: "contig_id".to_string(),
            extended: false,
        }
    }
}

/// Classification outcome for a single query sequence.
#[derive(Clone, Debug)]
pub struct ClassifyResult {
    pub id: String,
    pub classified: bool,
    pub ani: f64,
    pub ref_name: String,
    pub lineage: String,
    pub hits: u32,
    pub sketch_len: u32,
    pub containment: f64,
    pub n_lca_hits: usize,
    pub best_ref: String,
}

#[derive(Clone, Copy, Debug)]
struct CandidateHit {
    genome_id: u32,
    hits: u32,
    denom: u32,
    containment: f64,
    ani: f64,
}

/// Reusable per-thread scratch buffers to avoid per-contig heap allocations.
pub struct ClassifyScratch {
    q_hashes: Vec<u64>,
    counts: Vec<u32>,
    touched: Vec<u32>,
    candidates: Vec<CandidateHit>,
}

impl ClassifyScratch {
    pub fn new(n_genomes: usize) -> Self {
        Self {
            q_hashes: Vec::with_capacity(4096),
            counts: vec![0u32; n_genomes],
            touched: Vec::with_capacity(64),
            candidates: Vec::with_capacity(64),
        }
    }
}

/// Classifies a single query sequence against `db` using containment ANI and near-top LCA.
pub fn classify_sequence(
    db: &SketchDb,
    id: &str,
    seq: &[u8],
    cfg: &ClassifyConfig,
    scratch: &mut ClassifyScratch,
) -> ClassifyResult {
    sketch_below_threshold(seq, db.k, db.global_max_hash, &mut scratch.q_hashes);
    let q_len = scratch.q_hashes.len() as u32;

    if q_len == 0 || db.genomes.is_empty() {
        return unclassified_result(id, q_len);
    }

    scratch.touched.clear();
    scratch.candidates.clear();

    for &h in &scratch.q_hashes {
        let posting = db.lookup(h);
        for &gid in posting {
            let idx = gid as usize;
            if scratch.counts[idx] == 0 {
                scratch.touched.push(gid);
            }
            scratch.counts[idx] += 1;
        }
    }

    for &gid in &scratch.touched {
        let idx = gid as usize;
        let hits = scratch.counts[idx];
        scratch.counts[idx] = 0;

        if hits < cfg.min_hits {
            continue;
        }
        let denom = match db.mode {
            SketchMode::FracMinHash { .. } => q_len,
            SketchMode::BottomK { .. } => {
                let t = db.genomes[idx].max_hash;
                scratch.q_hashes.partition_point(|&h| h <= t) as u32
            }
        };
        if denom == 0 {
            continue;
        }
        let containment = (hits as f64 / denom as f64).min(1.0);
        if containment < cfg.min_containment {
            continue;
        }
        let ani = containment_ani(containment, db.k);
        if ani < cfg.min_ani {
            continue;
        }
        scratch.candidates.push(CandidateHit {
            genome_id: gid,
            hits,
            denom,
            containment,
            ani,
        });
    }

    if scratch.candidates.is_empty() {
        return unclassified_result(id, q_len);
    }

    scratch.candidates.sort_unstable_by(|a, b| {
        b.ani
            .total_cmp(&a.ani)
            .then_with(|| b.hits.cmp(&a.hits))
            .then_with(|| a.genome_id.cmp(&b.genome_id))
    });

    let best = scratch.candidates[0];
    let best_meta = &db.genomes[best.genome_id as usize];
    let ani_cutoff = best.ani - cfg.lca_margin;

    let mut near_hits = 0usize;
    let mut near_lineages: Vec<&Lineage> = Vec::new();
    for cand in &scratch.candidates {
        if cand.ani < ani_cutoff {
            break;
        }
        near_hits += 1;
        let lin = &db.genomes[cand.genome_id as usize].lineage;
        if !lin.is_empty() {
            near_lineages.push(lin);
        }
    }

    let (ref_name, lineage_str) = if !near_lineages.is_empty() {
        let lca = Lineage::lca(&near_lineages);
        if lca.is_empty() {
            // Near-top hits disagree even at domain level.
            return ClassifyResult {
                id: id.to_string(),
                classified: false,
                ani: 0.0,
                ref_name: "Unclassified".to_string(),
                lineage: "Unclassified".to_string(),
                hits: best.hits,
                sketch_len: best.denom,
                containment: best.containment,
                n_lca_hits: near_hits,
                best_ref: best_meta.name.clone(),
            };
        }
        let formatted = lca.format_gtdb();
        let name = match lca.deepest() {
            Some((6, _)) => best_meta.name.clone(),
            Some((_, taxon)) => taxon.to_string(),
            None => "Unclassified".to_string(),
        };
        (name, formatted)
    } else {
        (best_meta.name.clone(), "Unclassified".to_string())
    };

    ClassifyResult {
        id: id.to_string(),
        classified: true,
        ani: best.ani,
        ref_name,
        lineage: lineage_str,
        hits: best.hits,
        sketch_len: best.denom,
        containment: best.containment,
        n_lca_hits: near_hits,
        best_ref: best_meta.name.clone(),
    }
}

fn unclassified_result(id: &str, sketch_len: u32) -> ClassifyResult {
    ClassifyResult {
        id: id.to_string(),
        classified: false,
        ani: 0.0,
        ref_name: "Unclassified".to_string(),
        lineage: "Unclassified".to_string(),
        hits: 0,
        sketch_len,
        containment: 0.0,
        n_lca_hits: 0,
        best_ref: "Unclassified".to_string(),
    }
}

/// Streams a query FASTA/FASTQ file, classifies batches in parallel, and writes danaSeq TSV.
pub fn classify_file<W: Write>(
    db: &SketchDb,
    in_path: &Path,
    out: &mut W,
    cfg: &ClassifyConfig,
) -> Result<(usize, usize), String> {
    let mut reader = SeqReader::open(in_path)?;

    if cfg.extended {
        writeln!(
            out,
            "{}\tstatus\tANI\tref_name\tlineage\thits\tsketch_len\tcontainment\tn_lca_hits\tbest_ref",
            cfg.id_col
        )
        .map_err(|e| format!("Output write error: {}", e))?;
    } else {
        writeln!(out, "{}\tstatus\tANI\tref_name\tlineage", cfg.id_col)
            .map_err(|e| format!("Output write error: {}", e))?;
    }

    let n_threads = cfg.threads.max(1);
    let mut n_total = 0usize;
    let mut n_classified = 0usize;

    loop {
        let batch = reader.read_batch(256, 8 * 1024 * 1024)?;
        if batch.is_empty() {
            break;
        }
        let results = classify_batch(db, &batch, cfg, n_threads);
        for res in results {
            n_total += 1;
            if res.classified {
                n_classified += 1;
                if cfg.extended {
                    writeln!(
                        out,
                        "{}\tC\t{:.2}\t{}\t{}\t{}\t{}\t{:.6}\t{}\t{}",
                        res.id,
                        res.ani,
                        res.ref_name,
                        res.lineage,
                        res.hits,
                        res.sketch_len,
                        res.containment,
                        res.n_lca_hits,
                        res.best_ref
                    )
                    .map_err(|e| format!("Output write error: {}", e))?;
                } else {
                    writeln!(
                        out,
                        "{}\tC\t{:.2}\t{}\t{}",
                        res.id, res.ani, res.ref_name, res.lineage
                    )
                    .map_err(|e| format!("Output write error: {}", e))?;
                }
            } else if cfg.extended {
                writeln!(
                    out,
                    "{}\tU\t0\tUnclassified\tUnclassified\t{}\t{}\t{:.6}\t{}\t{}",
                    res.id,
                    res.hits,
                    res.sketch_len,
                    res.containment,
                    res.n_lca_hits,
                    res.best_ref
                )
                .map_err(|e| format!("Output write error: {}", e))?;
            } else {
                writeln!(out, "{}\tU\t0\tUnclassified\tUnclassified", res.id)
                    .map_err(|e| format!("Output write error: {}", e))?;
            }
        }
    }

    out.flush()
        .map_err(|e| format!("Output flush error: {}", e))?;
    Ok((n_classified, n_total))
}

fn classify_batch(
    db: &SketchDb,
    batch: &[SeqRecord],
    cfg: &ClassifyConfig,
    n_threads: usize,
) -> Vec<ClassifyResult> {
    if n_threads <= 1 || batch.len() <= 1 {
        let mut scratch = ClassifyScratch::new(db.genomes.len());
        return batch
            .iter()
            .map(|rec| classify_sequence(db, &rec.id, &rec.seq, cfg, &mut scratch))
            .collect();
    }

    let workers = n_threads.min(batch.len());
    let next_idx = AtomicUsize::new(0);
    let mut per_worker: Vec<Vec<(usize, ClassifyResult)>> = Vec::with_capacity(workers);

    std::thread::scope(|s| {
        let mut handles = Vec::with_capacity(workers);
        for _ in 0..workers {
            let next_ref = &next_idx;
            handles.push(s.spawn(move || {
                let mut scratch = ClassifyScratch::new(db.genomes.len());
                let mut local = Vec::new();
                loop {
                    let i = next_ref.fetch_add(1, Ordering::Relaxed);
                    if i >= batch.len() {
                        break;
                    }
                    let rec = &batch[i];
                    let res = classify_sequence(db, &rec.id, &rec.seq, cfg, &mut scratch);
                    local.push((i, res));
                }
                local
            }));
        }
        for h in handles {
            per_worker.push(h.join().expect("classify worker panicked"));
        }
    });

    let mut ordered: Vec<Option<ClassifyResult>> = vec![None; batch.len()];
    for local in per_worker {
        for (i, res) in local {
            ordered[i] = Some(res);
        }
    }
    ordered.into_iter().map(|r| r.unwrap()).collect()
}
