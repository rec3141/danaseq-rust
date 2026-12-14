use std::io::Write;
use std::path::PathBuf;
use std::sync::atomic::{AtomicUsize, Ordering};

use crate::db::SketchDb;
use crate::io::{genome_id_from_path, SeqReader};
use crate::kmer::{compare_sketches, PairwiseMetrics, Sketch, SketchBuilder, SketchMode};

/// Configuration for all-vs-all pairwise genome ANI and containment computation.
#[derive(Clone, Debug)]
pub struct DistConfig {
    pub k: u8,
    pub mode: SketchMode,
    pub min_ani: f64,
    pub include_self: bool,
    pub threads: usize,
}

impl Default for DistConfig {
    fn default() -> Self {
        Self {
            k: 31,
            mode: SketchMode::FracMinHash { scaled: 1000 },
            min_ani: 0.0,
            include_self: false,
            threads: 1,
        }
    }
}

/// Computes all-vs-all pairwise distances from genome sequence files.
pub fn dist_from_files<W: Write>(
    files: &[PathBuf],
    out: &mut W,
    cfg: &DistConfig,
) -> Result<usize, String> {
    let n = files.len();
    let n_threads = cfg.threads.max(1).min(n.max(1));
    let next_idx = AtomicUsize::new(0);
    let mut sketched: Vec<Option<(String, Sketch)>> = vec![None; n];

    let mut errors: Vec<String> = Vec::new();
    std::thread::scope(|s| {
        let mut handles = Vec::with_capacity(n_threads);
        for _ in 0..n_threads {
            let next_ref = &next_idx;
            handles.push(s.spawn(move || {
                let mut local: Vec<(usize, Result<(String, Sketch), String>)> = Vec::new();
                let mut id_buf = String::new();
                let mut seq_buf = Vec::new();
                loop {
                    let i = next_ref.fetch_add(1, Ordering::Relaxed);
                    if i >= n {
                        break;
                    }
                    let path = &files[i];
                    let res = (|| -> Result<(String, Sketch), String> {
                        let gid = genome_id_from_path(path);
                        let mut reader = SeqReader::open(path)?;
                        let mut builder = SketchBuilder::new(cfg.k, cfg.mode);
                        while reader.next_record(&mut id_buf, &mut seq_buf)? {
                            builder.add_sequence(&seq_buf);
                        }
                        Ok((gid, builder.finish()))
                    })();
                    local.push((i, res));
                }
                local
            }));
        }
        for h in handles {
            for (i, res) in h.join().expect("dist sketch worker panicked") {
                match res {
                    Ok(item) => sketched[i] = Some(item),
                    Err(e) => errors.push(e),
                }
            }
        }
    });

    if let Some(first_err) = errors.into_iter().next() {
        return Err(first_err);
    }

    let names: Vec<String> = sketched.iter().map(|x| x.as_ref().unwrap().0.clone()).collect();
    let sketches: Vec<Sketch> = sketched.into_iter().map(|x| x.unwrap().1).collect();

    write_pairwise(&names, &sketches, cfg.k, cfg.mode, cfg, out)
}

/// Computes all-vs-all pairwise distances directly from an indexed `.skdb` database.
pub fn dist_from_db<W: Write>(
    db: &SketchDb,
    out: &mut W,
    cfg: &DistConfig,
) -> Result<usize, String> {
    let names: Vec<String> = db.genomes.iter().map(|g| g.id.clone()).collect();
    let sketches = db.reconstruct_sketches();
    write_pairwise(&names, &sketches, db.k, db.mode, cfg, out)
}

fn write_pairwise<W: Write>(
    names: &[String],
    sketches: &[Sketch],
    k: u8,
    mode: SketchMode,
    cfg: &DistConfig,
    out: &mut W,
) -> Result<usize, String> {
    writeln!(
        out,
        "genome_a\tgenome_b\tjaccard\tcontainment_ab\tcontainment_ba\tmax_containment\tmash_ani\tcontainment_ani\tshared_hashes\thashes_a\thashes_b"
    )
    .map_err(|e| format!("Write error: {}", e))?;

    let n = sketches.len();
    let mut pairs = Vec::new();
    for i in 0..n {
        let start_j = if cfg.include_self { i } else { i + 1 };
        for j in start_j..n {
            pairs.push((i, j));
        }
    }

    let n_threads = cfg.threads.max(1).min(pairs.len().max(1));
    let next_idx = AtomicUsize::new(0);
    let mut results: Vec<(usize, usize, PairwiseMetrics)> = Vec::new();

    if n_threads <= 1 || pairs.len() <= 16 {
        for &(i, j) in &pairs {
            let m = compare_sketches(&sketches[i], &sketches[j], k, mode);
            if m.containment_ani >= cfg.min_ani || m.mash_ani >= cfg.min_ani {
                results.push((i, j, m));
            }
        }
    } else {
        let mut buckets: Vec<Vec<(usize, usize, PairwiseMetrics)>> = Vec::with_capacity(n_threads);
        std::thread::scope(|s| {
            let mut handles = Vec::with_capacity(n_threads);
            for _ in 0..n_threads {
                let next_ref = &next_idx;
                let pairs_ref = &pairs;
                handles.push(s.spawn(move || {
                    let mut local = Vec::new();
                    loop {
                        let idx = next_ref.fetch_add(1, Ordering::Relaxed);
                        if idx >= pairs_ref.len() {
                            break;
                        }
                        let (i, j) = pairs_ref[idx];
                        let m = compare_sketches(&sketches[i], &sketches[j], k, mode);
                        if m.containment_ani >= cfg.min_ani || m.mash_ani >= cfg.min_ani {
                            local.push((i, j, m));
                        }
                    }
                    local
                }));
            }
            for h in handles {
                buckets.push(h.join().expect("dist pair worker panicked"));
            }
        });
        for b in buckets {
            results.extend(b);
        }
        results.sort_unstable_by_key(|&(i, j, _)| (i, j));
    }

    for &(i, j, m) in &results {
        writeln!(
            out,
            "{}\t{}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.2}\t{:.2}\t{}\t{}\t{}",
            names[i],
            names[j],
            m.jaccard,
            m.containment_ab,
            m.containment_ba,
            m.max_containment,
            m.mash_ani,
            m.containment_ani,
            m.shared_hashes,
            m.hashes_a,
            m.hashes_b
        )
        .map_err(|e| format!("Write error: {}", e))?;
    }

    out.flush().map_err(|e| format!("Flush error: {}", e))?;
    Ok(results.len())
}
