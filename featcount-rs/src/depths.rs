use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};

use crate::annotation::Annotation;
use crate::bam::{AlignReader, AlignRecord, CigarMode, DecodeOptions};
use crate::count::sample_name_from_path;

/// Configuration for per-gene depth, breadth, and read-count calculation (`gene-depths` mode).
#[derive(Debug, Clone)]
pub struct GeneDepthConfig {
    /// SAM flag mask excluded from depth computation (default `0x704` matches `samtools bedcov`).
    pub exclude_flags: u16,
    /// Minimum MAPQ threshold (default `0` matches `samtools bedcov`).
    pub min_mapq: u8,
    /// When true, exclude deletions (`D`) and reference skips (`N`), matching `samtools bedcov -j`.
    pub skip_del: bool,
    /// Depth threshold for covered-breadth base counting (default `1`).
    pub min_depth: u32,
    /// Emit exact 5-column `danaSeq` (`locus_tag\tcontig\tstart\tend\tmean_depth`) format only.
    pub compat_danaseq: bool,
    pub threads: usize,
}

impl Default for GeneDepthConfig {
    fn default() -> Self {
        Self {
            exclude_flags: 0x704,
            min_mapq: 0,
            skip_del: false,
            min_depth: 1,
            compat_danaseq: false,
            threads: 2,
        }
    }
}

/// Per-sample per-gene depth, covered bases, and overlapping read counts.
#[derive(Debug, Clone)]
pub struct SampleGeneDepths {
    pub sample_name: String,
    pub depth_sums: Vec<u64>,
    pub covered_bases: Vec<u32>,
    pub read_counts: Vec<u64>,
}

/// Computes per-gene depth, breadth, and read counts across one or more BAM/SAM files in parallel.
pub fn compute_gene_depths(
    ann: &Annotation,
    bam_paths: &[PathBuf],
    sample_names: Option<&[String]>,
    cfg: &GeneDepthConfig,
) -> io::Result<Vec<SampleGeneDepths>> {
    let n_bams = bam_paths.len();
    if n_bams == 0 {
        return Ok(Vec::new());
    }

    let names: Vec<String> = match sample_names {
        Some(custom) if custom.len() == n_bams => custom.to_vec(),
        _ => bam_paths.iter().map(|p| sample_name_from_path(p)).collect(),
    };

    // Precompute per-annotation-contig gene lists for fast contig finalization.
    let mut contig_genes: Vec<Vec<usize>> = vec![Vec::new(); ann.contig_names.len()];
    for (gi, g) in ann.genes.iter().enumerate() {
        for &(cid, _) in &g.contig_intervals {
            contig_genes[cid].push(gi);
        }
    }

    let jobs = cfg.threads.max(1).min(n_bams);
    let bgzf_threads = (cfg.threads.max(1) / jobs).max(1);

    if jobs == 1 {
        let mut out = Vec::with_capacity(n_bams);
        for (i, path) in bam_paths.iter().enumerate() {
            out.push(compute_single_bam_gene_depths(
                ann,
                &contig_genes,
                path,
                &names[i],
                cfg,
                bgzf_threads,
            )?);
        }
        return Ok(out);
    }

    let next_idx = AtomicUsize::new(0);
    let mut slots: Vec<Option<io::Result<SampleGeneDepths>>> = (0..n_bams).map(|_| None).collect();

    std::thread::scope(|s| {
        let mut handles = Vec::with_capacity(jobs);
        for _ in 0..jobs {
            let next_ref = &next_idx;
            let names_ref = &names;
            let cg_ref = &contig_genes;
            handles.push(s.spawn(move || {
                let mut local = Vec::new();
                loop {
                    let idx = next_ref.fetch_add(1, Ordering::Relaxed);
                    if idx >= n_bams {
                        break;
                    }
                    let res = compute_single_bam_gene_depths(
                        ann,
                        cg_ref,
                        &bam_paths[idx],
                        &names_ref[idx],
                        cfg,
                        bgzf_threads,
                    );
                    local.push((idx, res));
                }
                local
            }));
        }
        for h in handles {
            let local = h.join().expect("worker thread panicked");
            for (idx, res) in local {
                slots[idx] = Some(res);
            }
        }
    });

    let mut out = Vec::with_capacity(n_bams);
    for slot in slots {
        out.push(slot.expect("missing sample gene depth result")?);
    }
    Ok(out)
}

/// Streams a single BAM/SAM file, using O(max_contig_len) active-contig diff arrays for sorted input
/// and falling back automatically to per-gene interval accumulation if contigs appear out of order.
fn compute_single_bam_gene_depths(
    ann: &Annotation,
    contig_genes: &[Vec<usize>],
    bam_path: &Path,
    sample_name: &str,
    cfg: &GeneDepthConfig,
    bgzf_threads: usize,
) -> io::Result<SampleGeneDepths> {
    compute_single_bam_gene_depths_inner(
        ann,
        contig_genes,
        bam_path,
        sample_name,
        cfg,
        bgzf_threads,
        false,
    )
}

fn compute_single_bam_gene_depths_inner(
    ann: &Annotation,
    contig_genes: &[Vec<usize>],
    bam_path: &Path,
    sample_name: &str,
    cfg: &GeneDepthConfig,
    bgzf_threads: usize,
    force_unsorted: bool,
) -> io::Result<SampleGeneDepths> {
    let mut reader = AlignReader::open(bam_path, bgzf_threads)?;
    let bam_contigs = reader.header().contigs.clone();
    let n_genes = ann.genes.len();

    let ref_to_ann: Vec<Option<usize>> = bam_contigs
        .iter()
        .map(|c| ann.contig_name_to_id.get(&c.name).copied())
        .collect();

    let mut depth_sums = vec![0u64; n_genes];
    let mut covered_bases = vec![0u32; n_genes];
    let mut read_counts = vec![0u64; n_genes];

    let decode_opts = DecodeOptions {
        need_qname: false,
        need_nh: false,
        cigar_mode: if cfg.skip_del {
            CigarMode::MatchOnly
        } else {
            CigarMode::FullRefSpan
        },
    };

    let mut rec = AlignRecord::default();

    // Active contig difference-array state (used for coordinate-sorted BAMs).
    let mut visited_ann_contigs = vec![false; ann.contig_names.len()];
    let mut cur_ref: i32 = -2;
    let mut cur_ann_cid: Option<usize> = None;
    let mut cur_contig_len: usize = 0;
    let mut diff: Vec<i32> = Vec::new();
    let mut cov_buf: Vec<u32> = Vec::new();
    let mut sweep_cursor: usize = 0;
    let mut sweep_last_start: u32 = 0;

    // Fallback storage when a BAM is not coordinate-sorted (or contigs appear out of order).
    let mut unsorted_mode = force_unsorted || !reader.header().coordinate_sorted;
    let mut unsorted_events: HashMap<(usize, usize), Vec<(u32, u32)>> = HashMap::new();
    let mut hit_genes: Vec<u32> = Vec::with_capacity(8);
    let mut block_genes: Vec<u32> = Vec::with_capacity(8);

    while reader.next_record(decode_opts, &mut rec)? {
        if rec.is_unmapped() || (rec.flag & cfg.exclude_flags) != 0 || rec.mapq < cfg.min_mapq {
            continue;
        }
        let rid = rec.ref_id;
        if rid < 0 || (rid as usize) >= ref_to_ann.len() {
            continue;
        }
        let ann_cid = match ref_to_ann[rid as usize] {
            Some(cid) => cid,
            None => continue,
        };
        if contig_genes[ann_cid].is_empty() {
            continue;
        }

        if !unsorted_mode && rid != cur_ref {
            if let Some(prev_cid) = cur_ann_cid.take() {
                finalize_contig_diff(
                    ann,
                    prev_cid,
                    &contig_genes[prev_cid],
                    &diff,
                    &mut cov_buf,
                    cfg.min_depth,
                    &mut depth_sums,
                    &mut covered_bases,
                );
                visited_ann_contigs[prev_cid] = true;
            }

            if visited_ann_contigs[ann_cid] {
                // Re-entered contig in a file tagged SO:coordinate: re-stream in unsorted mode
                // from the start when reading a seekable file so breadth is an exact union.
                if bam_path != Path::new("-") {
                    drop(reader);
                    return compute_single_bam_gene_depths_inner(
                        ann,
                        contig_genes,
                        bam_path,
                        sample_name,
                        cfg,
                        bgzf_threads,
                        true,
                    );
                }
                unsorted_mode = true;
            } else {
                cur_ref = rid;
                cur_ann_cid = Some(ann_cid);
                let clen = bam_contigs[rid as usize].len as usize;
                let max_gene_end = contig_genes[ann_cid]
                    .iter()
                    .filter_map(|&gi| ann.genes[gi].intervals_on(ann_cid).last().map(|&(_, e)| e as usize))
                    .max()
                    .unwrap_or(0);
                cur_contig_len = clen.max(max_gene_end);
                diff.clear();
                diff.resize(cur_contig_len + 1, 0);
                sweep_cursor = 0;
                sweep_last_start = 0;
            }
        }

        let cidx = &ann.contig_indices[ann_cid];

        if !unsorted_mode {
            // Apply alignment blocks to contig difference array.
            for &(bs, be) in &rec.blocks {
                let s = (bs as usize).min(cur_contig_len);
                let e = (be as usize).min(cur_contig_len);
                if s < e {
                    diff[s] += 1;
                    diff[e] -= 1;
                }
            }

            // Count distinct overlapping genes for this read using the sweep cursor.
            hit_genes.clear();
            for &(bs, be) in &rec.blocks {
                cidx.for_each_overlapping_sweep(
                    &mut sweep_cursor,
                    &mut sweep_last_start,
                    bs,
                    be,
                    |gi| hit_genes.push(gi),
                );
            }
            if hit_genes.len() == 1 {
                read_counts[hit_genes[0] as usize] += 1;
            } else if hit_genes.len() > 1 {
                hit_genes.sort_unstable();
                hit_genes.dedup();
                for &gi in &hit_genes {
                    read_counts[gi as usize] += 1;
                }
            }
        } else {
            // Unsorted fallback: emit each block at most once per overlapping gene so multi-interval
            // genes spanned by a single alignment block are never double-counted.
            hit_genes.clear();
            let mut local_cursor = 0usize;
            let mut local_last = u32::MAX;
            for &(bs, be) in &rec.blocks {
                block_genes.clear();
                cidx.for_each_overlapping_sweep(
                    &mut local_cursor,
                    &mut local_last,
                    bs,
                    be,
                    |gi| block_genes.push(gi),
                );
                if block_genes.len() > 1 {
                    block_genes.sort_unstable();
                    block_genes.dedup();
                }
                for &gi in &block_genes {
                    hit_genes.push(gi);
                    unsorted_events
                        .entry((gi as usize, ann_cid))
                        .or_default()
                        .push((bs, be));
                }
            }
            if hit_genes.len() == 1 {
                read_counts[hit_genes[0] as usize] += 1;
            } else if hit_genes.len() > 1 {
                hit_genes.sort_unstable();
                hit_genes.dedup();
                for &gi in &hit_genes {
                    read_counts[gi as usize] += 1;
                }
            }
        }
    }

    if let Some(prev_cid) = cur_ann_cid.take() {
        finalize_contig_diff(
            ann,
            prev_cid,
            &contig_genes[prev_cid],
            &diff,
            &mut cov_buf,
            cfg.min_depth,
            &mut depth_sums,
            &mut covered_bases,
        );
    }

    if !unsorted_events.is_empty() {
        let mut local_diff: Vec<i32> = Vec::new();
        for ((gi, cid), blocks) in unsorted_events {
            let g = &ann.genes[gi];
            let ivs = g.intervals_on(cid);
            if ivs.is_empty() {
                continue;
            }
            let g_start = ivs[0].0;
            let g_end = ivs[ivs.len() - 1].1;
            let span = (g_end.saturating_sub(g_start)) as usize;
            if span == 0 {
                continue;
            }
            local_diff.clear();
            local_diff.resize(span + 1, 0);
            for (bs, be) in blocks {
                let s = bs.max(g_start);
                let e = be.min(g_end);
                if s < e {
                    local_diff[(s - g_start) as usize] += 1;
                    local_diff[(e - g_start) as usize] -= 1;
                }
            }
            let mut cur = 0i32;
            let mut dsum = 0u64;
            let mut cov_cnt = 0u32;
            let mut iv_idx = 0usize;
            for offset in 0..span {
                cur += local_diff[offset];
                let pos = g_start + offset as u32;
                while iv_idx < ivs.len() && ivs[iv_idx].1 <= pos {
                    iv_idx += 1;
                }
                if iv_idx < ivs.len() && pos >= ivs[iv_idx].0 {
                    let c = cur.max(0) as u32;
                    dsum += c as u64;
                    if c >= cfg.min_depth {
                        cov_cnt += 1;
                    }
                }
            }
            depth_sums[gi] += dsum;
            covered_bases[gi] = covered_bases[gi].saturating_add(cov_cnt).min(g.length);
        }
    }

    Ok(SampleGeneDepths {
        sample_name: sample_name.to_string(),
        depth_sums,
        covered_bases,
        read_counts,
    })
}

/// Converts a contig difference array into exact per-gene depth sums and covered base counts.
#[allow(clippy::too_many_arguments)]
fn finalize_contig_diff(
    ann: &Annotation,
    cid: usize,
    gene_indices: &[usize],
    diff: &[i32],
    cov_buf: &mut Vec<u32>,
    min_depth: u32,
    depth_sums: &mut [u64],
    covered_bases: &mut [u32],
) {
    if gene_indices.is_empty() || diff.len() <= 1 {
        return;
    }
    let contig_len = diff.len() - 1;
    let mut min_start = contig_len;
    let mut max_end = 0usize;
    for &gi in gene_indices {
        let g = &ann.genes[gi];
        for &(s, e) in g.intervals_on(cid) {
            let su = (s as usize).min(contig_len);
            let eu = (e as usize).min(contig_len);
            if su < min_start {
                min_start = su;
            }
            if eu > max_end {
                max_end = eu;
            }
        }
    }
    if min_start >= max_end {
        return;
    }

    // Prefix-sum up to `max_end` and store `cov_buf[0..max_end - min_start]`.
    let span = max_end - min_start;
    cov_buf.resize(span, 0);
    let mut running = 0i32;
    for pos in 0..min_start {
        running += diff[pos];
    }
    for offset in 0..span {
        running += diff[min_start + offset];
        cov_buf[offset] = running.max(0) as u32;
    }

    for &gi in gene_indices {
        let g = &ann.genes[gi];
        let mut dsum = 0u64;
        let mut cov_cnt = 0u32;
        for &(s, e) in g.intervals_on(cid) {
            let su = (s as usize).min(max_end);
            let eu = (e as usize).min(max_end);
            if su < eu {
                for &c in &cov_buf[su - min_start..eu - min_start] {
                    dsum += c as u64;
                    if c >= min_depth {
                        cov_cnt += 1;
                    }
                }
            }
        }
        depth_sums[gi] += dsum;
        covered_bases[gi] = covered_bases[gi].saturating_add(cov_cnt).min(g.length);
    }
}

/// Writes the per-gene depths table (`gene_depths.tsv`).
///
/// Columns 1..=5 always match `danaSeq`'s `CALCULATE_GENE_DEPTHS`:
/// `locus_tag`, `contig`, `start`, `end`, `mean_depth`.
pub fn write_gene_depths(
    out_path: &Path,
    ann: &Annotation,
    samples: &[SampleGeneDepths],
    compat_danaseq: bool,
) -> io::Result<()> {
    let mut w = BufWriter::with_capacity(262144, File::create(out_path)?);
    let n_samples = samples.len();

    if compat_danaseq {
        writeln!(w, "locus_tag\tcontig\tstart\tend\tmean_depth")?;
    } else if n_samples <= 1 {
        writeln!(
            w,
            "locus_tag\tcontig\tstart\tend\tmean_depth\tbreadth\tread_count"
        )?;
    } else {
        write!(
            w,
            "locus_tag\tcontig\tstart\tend\tmean_depth\tbreadth\tread_count"
        )?;
        for s in samples {
            write!(
                w,
                "\t{}_depth\t{}_breadth\t{}_reads",
                s.sample_name, s.sample_name, s.sample_name
            )?;
        }
        writeln!(w)?;
    }

    for (gi, g) in ann.genes.iter().enumerate() {
        let len = g.length.max(1) as f64;
        if n_samples == 0 {
            if compat_danaseq {
                writeln!(w, "{}\t{}\t{}\t{}\t0.00", g.id, g.contig, g.start, g.end)?;
            } else {
                writeln!(
                    w,
                    "{}\t{}\t{}\t{}\t0.00\t0.0000\t0",
                    g.id, g.contig, g.start, g.end
                )?;
            }
            continue;
        }

        let mut mean_depth_acc = 0.0f64;
        let mut mean_breadth_acc = 0.0f64;
        let mut total_reads = 0u64;
        for s in samples {
            mean_depth_acc += (s.depth_sums[gi] as f64) / len;
            mean_breadth_acc += (s.covered_bases[gi] as f64) / len;
            total_reads += s.read_counts[gi];
        }
        let mean_depth = mean_depth_acc / (n_samples as f64);
        let mean_breadth = mean_breadth_acc / (n_samples as f64);

        if compat_danaseq {
            writeln!(
                w,
                "{}\t{}\t{}\t{}\t{:.2}",
                g.id, g.contig, g.start, g.end, mean_depth
            )?;
        } else if n_samples == 1 {
            writeln!(
                w,
                "{}\t{}\t{}\t{}\t{:.2}\t{:.4}\t{}",
                g.id, g.contig, g.start, g.end, mean_depth, mean_breadth, total_reads
            )?;
        } else {
            write!(
                w,
                "{}\t{}\t{}\t{}\t{:.2}\t{:.4}\t{}",
                g.id, g.contig, g.start, g.end, mean_depth, mean_breadth, total_reads
            )?;
            for s in samples {
                let d = (s.depth_sums[gi] as f64) / len;
                let b = (s.covered_bases[gi] as f64) / len;
                write!(w, "\t{:.2}\t{:.4}\t{}", d, b, s.read_counts[gi])?;
            }
            writeln!(w)?;
        }
    }

    w.flush()
}
