//! Genomic island detection via sliding-window Karlin dinucleotide bias (`delta*`)
//! and mobility-gene / IS-TIR density (`ISLANDPATH_DIMOB` essence).

use std::collections::HashMap;
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

use crate::fasta::{base_to_idx, validate_io_paths, Contig, FastaStream};
use crate::features::{is_mobility_gene, karlin_delta, rho_from_counts};
use crate::gff::{load_annotations, GeneRecord};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum IslandFormat {
    Tsv,
    Bed,
    Gff3,
}

#[derive(Debug, Clone)]
pub struct IslandConfig {
    pub input: PathBuf,
    pub output: PathBuf,
    pub gff: Option<PathBuf>,
    pub tsv: Option<PathBuf>,
    pub format: IslandFormat,
    pub window: usize,
    pub step: usize,
    pub min_island_len: usize,
    pub min_contig_len: usize,
    pub z_thresh: f64,
    pub min_delta: f64,
    pub require_mobility: bool,
    pub threads: usize,
}

#[derive(Debug, Clone)]
pub struct GenomicIsland {
    pub contig: String,
    /// 1-based inclusive start coordinate.
    pub start: usize,
    /// 1-based inclusive end coordinate.
    pub end: usize,
    pub mean_delta: f64,
    pub max_z: f64,
    pub n_mobility: usize,
    pub n_is_tir: usize,
    pub gc_diff: f64,
}

impl GenomicIsland {
    #[inline]
    pub fn len(&self) -> usize {
        self.end.saturating_sub(self.start) + 1
    }
}

/// Detects genomic islands on a single contig using `window` / `step` Karlin `delta*` z-scores
/// plus mobility gene annotations (or sequence-level IS terminal inverted repeats).
pub fn detect_islands_on_contig(
    contig_id: &str,
    seq: &[u8],
    genes: Option<&[GeneRecord]>,
    window: usize,
    step: usize,
    min_island_len: usize,
    z_thresh: f64,
    min_delta: f64,
    require_mobility: bool,
) -> Vec<GenomicIsland> {
    let n = seq.len();
    if n < window.saturating_mul(2) || window < 1000 || step == 0 {
        return Vec::new();
    }

    // Partition contig into blocks of size `step` for O(1) sliding window Karlin rho*.
    let n_blocks = (n + step - 1) / step;
    let mut blk_mono = vec![[0u64; 4]; n_blocks];
    let mut blk_di = vec![[0u64; 16]; n_blocks];
    let mut total_mono = [0u64; 4];
    let mut total_di = [0u64; 16];

    let mut prev = 4usize;
    for (pos, &b) in seq.iter().enumerate() {
        let blk = pos / step;
        let idx = base_to_idx(b);
        if idx < 4 {
            blk_mono[blk][idx] += 1;
            blk_mono[blk][3 - idx] += 1;
            total_mono[idx] += 1;
            total_mono[3 - idx] += 1;
            if prev < 4 {
                blk_di[blk][prev * 4 + idx] += 1;
                blk_di[blk][(3 - idx) * 4 + (3 - prev)] += 1;
                total_di[prev * 4 + idx] += 1;
                total_di[(3 - idx) * 4 + (3 - prev)] += 1;
            }
        }
        prev = idx;
    }

    let total_m_sum: u64 = total_mono.iter().sum();
    if total_m_sum < window as u64 {
        return Vec::new();
    }
    let contig_gc = (total_mono[1] + total_mono[2]) as f64 / total_m_sum as f64;
    let contig_rho = rho_from_counts(&total_mono, &total_di);

    let win_blocks = (window / step).max(1);
    if n_blocks <= win_blocks + 2 {
        return Vec::new();
    }
    let n_win = n_blocks - win_blocks + 1;

    // Prefix sums over block counts.
    let mut pref_mono = vec![[0u64; 4]; n_blocks + 1];
    let mut pref_di = vec![[0u64; 16]; n_blocks + 1];
    for b in 0..n_blocks {
        for k in 0..4 {
            pref_mono[b + 1][k] = pref_mono[b][k] + blk_mono[b][k];
        }
        for k in 0..16 {
            pref_di[b + 1][k] = pref_di[b][k] + blk_di[b][k];
        }
    }

    let mut deltas = Vec::with_capacity(n_win);
    let mut win_gcs = Vec::with_capacity(n_win);
    for w in 0..n_win {
        let mut wm = [0u64; 4];
        let mut wd = [0u64; 16];
        for k in 0..4 {
            wm[k] = pref_mono[w + win_blocks][k] - pref_mono[w][k];
        }
        for k in 0..16 {
            wd[k] = pref_di[w + win_blocks][k] - pref_di[w][k];
        }
        let wsum: u64 = wm.iter().sum();
        let wgc = if wsum > 0 {
            (wm[1] + wm[2]) as f64 / wsum as f64
        } else {
            contig_gc
        };
        win_gcs.push(wgc);
        let wrho = rho_from_counts(&wm, &wd);
        deltas.push(karlin_delta(&wrho, &contig_rho));
    }

    // Compute median and SD across windows on this contig.
    let mut sorted = deltas.clone();
    sorted.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    let median = if sorted.len() % 2 == 0 {
        0.5 * (sorted[sorted.len() / 2 - 1] + sorted[sorted.len() / 2])
    } else {
        sorted[sorted.len() / 2]
    };
    let mean = deltas.iter().sum::<f64>() / deltas.len() as f64;
    let var = deltas
        .iter()
        .map(|&d| {
            let diff = d - mean;
            diff * diff
        })
        .sum::<f64>()
        / deltas.len() as f64;
    let sd = var.sqrt();
    if sd < 1e-6 {
        return Vec::new();
    }

    // Collect mobility intervals (annotated mobility genes + sequence-level IS-TIR pairs).
    let mut mob_spans: Vec<(usize, usize)> = Vec::new();
    let has_ann = genes.map(|g| !g.is_empty()).unwrap_or(false);
    if let Some(glist) = genes {
        for g in glist {
            if is_mobility_gene(g) {
                mob_spans.push((g.start, g.end));
            }
        }
    }
    let tir_spans = detect_is_tir_spans(seq);

    // Mark significant windows.
    let mut marked = vec![false; n_win];
    let mut z_scores = vec![0.0f64; n_win];
    for w in 0..n_win {
        let z = (deltas[w] - median) / sd;
        z_scores[w] = z;
        let ws = w * step + 1;
        let we = ((w + win_blocks) * step).min(n);

        let w_mob = mob_spans.iter().filter(|&&(s, e)| s <= we && e >= ws).count();
        let w_tir = tir_spans.iter().filter(|&&(s, e)| s <= we && e >= ws).count();

        if (z >= z_thresh && deltas[w] >= min_delta)
            || (z >= (z_thresh - 0.45).max(0.85)
                && deltas[w] >= (min_delta * 0.72)
                && (w_mob > 0 || w_tir > 0))
        {
            marked[w] = true;
        }
    }

    // Collect raw marked window spans and merge any overlapping or nearby (<= 2000 bp gap) spans in bp coordinates.
    let mut raw_spans: Vec<(usize, usize)> = Vec::new();
    for w in 0..n_win {
        if marked[w] {
            let ws = w * step + 1;
            let we = ((w + win_blocks) * step).min(n);
            if let Some(last) = raw_spans.last_mut() {
                if ws <= last.1 + 2000 {
                    if we > last.1 {
                        last.1 = we;
                    }
                    continue;
                }
            }
            raw_spans.push((ws, we));
        }
    }

    let mut islands = Vec::new();
    for (isl_start, isl_end) in raw_spans {
        let isl_len = isl_end.saturating_sub(isl_start) + 1;
        if isl_len < min_island_len {
            continue;
        }

        // Reject if island covers > 65% of the entire contig (indicates split/chimera rather than island).
        if isl_len * 100 > n * 65 {
            continue;
        }

        let start_w = (isl_start.saturating_sub(1)) / step;
        let end_w = ((isl_end / step).saturating_sub(win_blocks)).min(n_win - 1);
        let mut d_sum = 0.0;
        let mut gc_sum = 0.0;
        let mut max_z = f64::NEG_INFINITY;
        let mut max_d = 0.0f64;
        let mut count_w = 0.0f64;
        for w in start_w..=end_w.max(start_w) {
            if w < n_win {
                d_sum += deltas[w];
                gc_sum += win_gcs[w];
                if z_scores[w] > max_z {
                    max_z = z_scores[w];
                }
                if deltas[w] > max_d {
                    max_d = deltas[w];
                }
                count_w += 1.0;
            }
        }
        if count_w == 0.0 {
            continue;
        }
        let mean_delta = d_sum / count_w;
        let mean_gc = gc_sum / count_w;

        let n_mob = mob_spans
            .iter()
            .filter(|&&(s, e)| s <= isl_end && e >= isl_start)
            .count();
        let n_tir = tir_spans
            .iter()
            .filter(|&&(s, e)| s <= isl_end && e >= isl_start)
            .count();

        let passes_mobility = if has_ann && require_mobility {
            n_mob >= 1
        } else if require_mobility {
            n_tir >= 1 || (max_z >= (z_thresh + 0.6) && max_d >= (min_delta + 18.0))
        } else {
            true
        };

        if passes_mobility {
            islands.push(GenomicIsland {
                contig: contig_id.to_string(),
                start: isl_start,
                end: isl_end,
                mean_delta,
                max_z,
                n_mobility: n_mob,
                n_is_tir: n_tir,
                gc_diff: mean_gc - contig_gc,
            });
        }
    }

    islands
}

/// Detects IS-like terminal inverted repeat (16 bp exact reverse-complement) pairs spaced `650..=4000 bp`.
fn detect_is_tir_spans(seq: &[u8]) -> Vec<(usize, usize)> {
    let n = seq.len();
    if n < 700 {
        return Vec::new();
    }
    const HT_SIZE: usize = 16384;
    const HT_MASK: usize = HT_SIZE - 1;
    let mut ht_key = vec![u32::MAX; HT_SIZE];
    let mut ht_pos = vec![0u32; HT_SIZE];
    let mut spans = Vec::new();
    let mut k16: u32 = 0;
    let mut valid = 0usize;
    let mut last_hit_end = 0usize;

    for (pos, &b) in seq.iter().enumerate() {
        let idx = base_to_idx(b);
        if idx < 4 {
            k16 = (k16 << 2) | (idx as u32);
            valid += 1;
            if valid >= 16 {
                // Skip homopolymer/dinucleotide 16-mers (period <= 2).
                let is_trivial = (k16 ^ (k16 >> 4)) & 0x0fff_ffff == 0;
                if !is_trivial {
                    let rc = revcomp_kmer16(k16);
                    let rc_slot = (rc.wrapping_mul(0x9E37_79B1) >> 18) as usize & HT_MASK;
                    if ht_key[rc_slot] == rc {
                        let prev_pos = ht_pos[rc_slot] as usize;
                        let dist = pos.saturating_sub(prev_pos);
                        if (650..=4000).contains(&dist) && pos > last_hit_end + 100 {
                            spans.push((prev_pos.saturating_sub(14), pos + 1));
                            last_hit_end = pos;
                        }
                    }
                    let slot = (k16.wrapping_mul(0x9E37_79B1) >> 18) as usize & HT_MASK;
                    ht_key[slot] = k16;
                    ht_pos[slot] = pos as u32;
                }
            }
        } else {
            valid = 0;
        }
    }
    spans
}

#[inline]
fn revcomp_kmer16(mut k: u32) -> u32 {
    let mut rc = 0u32;
    for _ in 0..16 {
        let base = k & 3;
        rc = (rc << 2) | (3 - base);
        k >>= 2;
    }
    rc
}

/// Runs the `islands` subcommand across the input assembly.
pub fn run_islands(cfg: &IslandConfig) -> Result<(), String> {
    let mut inputs: Vec<&Path> = vec![cfg.input.as_path()];
    if let Some(p) = cfg.gff.as_deref() {
        inputs.push(p);
    }
    if let Some(p) = cfg.tsv.as_deref() {
        inputs.push(p);
    }
    validate_io_paths(&inputs, &[cfg.output.as_path()])?;

    let annotations = load_annotations(cfg.gff.as_deref(), cfg.tsv.as_deref())?;
    let mut stream = FastaStream::open(&cfg.input, cfg.min_contig_len)?;

    if let Some(parent) = cfg.output.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent)
                .map_err(|e| format!("failed to create output directory: {}", e))?;
        }
    }
    let mut out = BufWriter::with_capacity(
        256 * 1024,
        File::create(&cfg.output)
            .map_err(|e| format!("failed to create {}: {}", cfg.output.display(), e))?,
    );

    match cfg.format {
        IslandFormat::Tsv => {
            writeln!(
                out,
                "island_id\tcontig\tstart\tend\tlength\tmean_delta\tmax_z\tn_mobility_genes\tn_is_tir\tgc_diff"
            )
            .map_err(|e| format!("write error: {}", e))?;
        }
        IslandFormat::Gff3 => {
            writeln!(out, "##gff-version 3").map_err(|e| format!("write error: {}", e))?;
        }
        IslandFormat::Bed => {}
    }

    let n_threads = cfg.threads.max(1);
    let ann_ref = annotations.as_ref();
    let mut gi_counter = 0usize;
    let mut contigs_with_islands = 0usize;

    loop {
        let batch = stream.next_batch(128, 32 * 1024 * 1024)?;
        if batch.is_empty() {
            break;
        }
        let batch_islands = process_islands_batch(&batch, ann_ref, cfg, n_threads);
        for isl_list in batch_islands {
            if !isl_list.is_empty() {
                contigs_with_islands += 1;
            }
            for isl in isl_list {
                gi_counter += 1;
                let id = format!("GI_{}", gi_counter);
                match cfg.format {
                    IslandFormat::Tsv => {
                        writeln!(
                            out,
                            "{}\t{}\t{}\t{}\t{}\t{:.2}\t{:.2}\t{}\t{}\t{:+.4}",
                            id,
                            isl.contig,
                            isl.start,
                            isl.end,
                            isl.len(),
                            isl.mean_delta,
                            isl.max_z,
                            isl.n_mobility,
                            isl.n_is_tir,
                            isl.gc_diff
                        )
                        .map_err(|e| format!("write error: {}", e))?;
                    }
                    IslandFormat::Bed => {
                        let score = (isl.max_z * 100.0).clamp(0.0, 1000.0) as usize;
                        writeln!(
                            out,
                            "{}\t{}\t{}\t{}\t{}\t.",
                            isl.contig,
                            isl.start.saturating_sub(1),
                            isl.end,
                            id,
                            score
                        )
                        .map_err(|e| format!("write error: {}", e))?;
                    }
                    IslandFormat::Gff3 => {
                        writeln!(
                            out,
                            "{}\tmge-scan-rs\tgenomic_island\t{}\t{}\t{:.2}\t.\t.\tID={};mean_delta={:.2};max_z={:.2};mobility_genes={};is_tir={};gc_diff={:+.4}",
                            isl.contig,
                            isl.start,
                            isl.end,
                            isl.max_z,
                            id,
                            isl.mean_delta,
                            isl.max_z,
                            isl.n_mobility,
                            isl.n_is_tir,
                            isl.gc_diff
                        )
                        .map_err(|e| format!("write error: {}", e))?;
                    }
                }
            }
        }
    }

    out.flush().map_err(|e| format!("flush error: {}", e))?;
    eprintln!(
        "[mge-scan-rs islands] contigs_seen={} eligible(>={} bp)={} contigs_with_islands={} total_islands={}",
        stream.total_seen, cfg.min_contig_len, stream.total_kept, contigs_with_islands, gi_counter
    );
    Ok(())
}

fn process_islands_batch(
    batch: &[Contig],
    ann: Option<&HashMap<String, Vec<GeneRecord>>>,
    cfg: &IslandConfig,
    n_threads: usize,
) -> Vec<Vec<GenomicIsland>> {
    if n_threads <= 1 || batch.len() < 4 {
        return batch
            .iter()
            .map(|c| {
                let g = ann.and_then(|m| m.get(&c.id)).map(|v| v.as_slice());
                detect_islands_on_contig(
                    &c.id,
                    &c.seq,
                    g,
                    cfg.window,
                    cfg.step,
                    cfg.min_island_len,
                    cfg.z_thresh,
                    cfg.min_delta,
                    cfg.require_mobility,
                )
            })
            .collect();
    }

    let chunk_size = (batch.len() + n_threads - 1) / n_threads;
    let mut out = vec![Vec::new(); (batch.len() + chunk_size - 1) / chunk_size];
    std::thread::scope(|s| {
        for (chunk, slot) in batch.chunks(chunk_size).zip(out.iter_mut()) {
            s.spawn(move || {
                *slot = chunk
                    .iter()
                    .map(|c| {
                        let g = ann.and_then(|m| m.get(&c.id)).map(|v| v.as_slice());
                        detect_islands_on_contig(
                            &c.id,
                            &c.seq,
                            g,
                            cfg.window,
                            cfg.step,
                            cfg.min_island_len,
                            cfg.z_thresh,
                            cfg.min_delta,
                            cfg.require_mobility,
                        )
                    })
                    .collect();
            });
        }
    });
    out.into_iter().flatten().collect()
}
