//! Pure-Rust long-read and contig minimizer seed-and-chain mapper (`lr-map-rs`).

pub mod align;
pub mod chain;
pub mod cli;
pub mod gz;
pub mod index;
pub mod minimizer;
pub mod output;
pub mod seq;

use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::Instant;

use align::{
    align_chain_cigar, refine_chain_ends, split_chain_on_large_gaps, AlignScratch, Alignment,
};
use chain::{chain_anchors, collect_anchors, ChainScratch};
use cli::MapConfig;
use gz::{open_buf_read, validate_no_path_collisions};
use index::{is_lridx_file, MinimizerIndex};
use minimizer::extract_minimizers;
use output::{format_paf_record, format_sam_alignments, format_sam_unmapped, write_sam_header};
use seq::{SeqReader, SeqRecord};

/// Summary counters returned by a mapping run.
#[derive(Clone, Debug, Default)]
pub struct RunStats {
    pub index_secs: f64,
    pub map_secs: f64,
    pub n_queries: u64,
    pub n_mapped_queries: u64,
    pub n_alignments: u64,
}

/// Maps a single sequence record against `index`, returning selected alignments.
pub fn map_record(
    index: &MinimizerIndex,
    rec: &SeqRecord,
    cfg: &MapConfig,
    scratch: &mut ChainScratch,
) -> Vec<Alignment> {
    let mut aln_scratch = AlignScratch::default();
    map_record_with_scratch(index, rec, cfg, scratch, &mut aln_scratch)
}

/// Maps a single sequence record reusing both chaining and alignment DP scratch buffers.
pub fn map_record_with_scratch(
    index: &MinimizerIndex,
    rec: &SeqRecord,
    cfg: &MapConfig,
    scratch: &mut ChainScratch,
    aln_scratch: &mut AlignScratch,
) -> Vec<Alignment> {
    let qlen = rec.seq.len();
    if qlen < index.k {
        return Vec::new();
    }
    extract_minimizers(&rec.seq, index.k, index.w, &mut scratch.q_mins);
    if scratch.q_mins.len() < cfg.chain.min_cnt {
        return Vec::new();
    }
    collect_anchors(index, &scratch.q_mins, qlen as u32, &mut scratch.anchors);
    let mut chain_params = cfg.chain.clone();
    chain_params.k = index.k;
    let raw_chains = chain_anchors(index, qlen as u32, &chain_params, scratch);
    if raw_chains.is_empty() {
        return Vec::new();
    }

    let mut chains = Vec::with_capacity(raw_chains.len());
    for ch in raw_chains {
        chains.extend(split_chain_on_large_gaps(
            ch,
            index,
            qlen as u32,
            &cfg.align,
            chain_params.min_cnt,
        ));
    }

    if let Some(best_pri_idx) = chains
        .iter()
        .enumerate()
        .filter(|(_, c)| c.is_primary)
        .max_by_key(|(_, c)| (c.score, c.seed_mlen))
        .map(|(i, _)| i)
    {
        for (i, ch) in chains.iter_mut().enumerate() {
            if ch.is_primary {
                ch.is_supplementary = i != best_pri_idx;
            }
        }
    }

    let need_cigar = cfg.output_sam || cfg.output_cigar;
    chains
        .iter()
        .map(|ch| {
            if need_cigar {
                align_chain_cigar(index, &rec.seq, ch, &cfg.align, aln_scratch)
            } else {
                refine_chain_ends(index, &rec.seq, ch, &cfg.align, aln_scratch)
            }
        })
        .collect()
}

/// Executes index building/loading and multi-threaded streaming mapping.
pub fn run(cfg: &MapConfig) -> io::Result<RunStats> {
    let mut input_paths: Vec<&std::path::Path> = vec![cfg.target.as_path()];
    for q in &cfg.queries {
        input_paths.push(q.as_path());
    }
    let mut output_paths: Vec<&std::path::Path> = Vec::new();
    if let Some(ref p) = cfg.dump_index {
        output_paths.push(p.as_path());
    }
    if let Some(ref p) = cfg.output {
        output_paths.push(p.as_path());
    }
    validate_no_path_collisions(&input_paths, &output_paths)?;

    let mut stats = RunStats::default();
    let t_idx = Instant::now();

    let index = if is_lridx_file(&cfg.target)? {
        let idx = MinimizerIndex::load(&cfg.target)?;
        eprintln!(
            "[INFO] Loaded .lridx ({} refs, {} bp, k={}, w={}, keys={}, postings={}, mid_occ={}) in {:.3}s",
            idx.refs.len(),
            idx.total_ref_bp,
            idx.k,
            idx.w,
            idx.keys.len(),
            idx.postings.len(),
            idx.mid_occ,
            t_idx.elapsed().as_secs_f64()
        );
        idx
    } else {
        let idx = MinimizerIndex::build_from_fasta(
            &cfg.target,
            cfg.k,
            cfg.w,
            cfg.max_occ_frac,
            cfg.threads,
        )?;
        eprintln!(
            "[INFO] Built index ({} refs, {} bp, k={}, w={}, keys={}, postings={}, mid_occ={}) in {:.3}s",
            idx.refs.len(),
            idx.total_ref_bp,
            idx.k,
            idx.w,
            idx.keys.len(),
            idx.postings.len(),
            idx.mid_occ,
            t_idx.elapsed().as_secs_f64()
        );
        idx
    };

    if let Some(ref dump_path) = cfg.dump_index {
        index.save(dump_path)?;
        eprintln!(
            "[INFO] Saved index to {} in {:.3}s",
            dump_path.display(),
            t_idx.elapsed().as_secs_f64()
        );
    }
    stats.index_secs = t_idx.elapsed().as_secs_f64();

    if cfg.index_only || cfg.queries.is_empty() {
        return Ok(stats);
    }

    let t_map = Instant::now();
    let mut out_writer: Box<dyn Write> = match cfg.output {
        Some(ref p) => Box::new(BufWriter::with_capacity(512 * 1024, File::create(p)?)),
        None => Box::new(BufWriter::with_capacity(512 * 1024, io::stdout().lock())),
    };

    if cfg.output_sam {
        write_sam_header(&mut out_writer, &index, &cfg.cmdline)?;
    }

    let batch_max_records = 1024usize;
    let batch_max_bases = 8 * 1024 * 1024usize;
    let threads = cfg.threads.max(1);

    for qpath in &cfg.queries {
        let reader = open_buf_read(qpath)?;
        let mut seq_reader = SeqReader::new(reader);

        loop {
            let batch = seq_reader.read_batch(batch_max_records, batch_max_bases)?;
            if batch.is_empty() {
                break;
            }
            let n_batch = batch.len();
            stats.n_queries += n_batch as u64;

            let mut out_slots: Vec<(String, bool, u64)> =
                (0..n_batch).map(|_| (String::new(), false, 0)).collect();

            if threads == 1 || n_batch == 1 {
                let mut scratch = ChainScratch::default();
                let mut aln_scratch = AlignScratch::default();
                for (i, rec) in batch.iter().enumerate() {
                    let (buf, mapped, n_alns) =
                        map_and_format(&index, rec, cfg, &mut scratch, &mut aln_scratch);
                    out_slots[i] = (buf, mapped, n_alns);
                }
            } else {
                let next_idx = AtomicUsize::new(0);
                let out_ptr: usize = out_slots.as_mut_ptr() as usize;
                let next_ref = &next_idx;
                let batch_ref = &batch;
                let idx_ref = &index;
                std::thread::scope(|scope| {
                    let mut handles = Vec::with_capacity(threads);
                    for _ in 0..threads {
                        handles.push(scope.spawn(move || {
                            let mut scratch = ChainScratch::default();
                            let mut aln_scratch = AlignScratch::default();
                            loop {
                                let i = next_ref.fetch_add(1, Ordering::Relaxed);
                                if i >= n_batch {
                                    break;
                                }
                                let res = map_and_format(
                                    idx_ref,
                                    &batch_ref[i],
                                    cfg,
                                    &mut scratch,
                                    &mut aln_scratch,
                                );
                                // Each slot index is claimed exclusively by one worker thread.
                                unsafe {
                                    *(out_ptr as *mut (String, bool, u64)).add(i) = res;
                                }
                            }
                        }));
                    }
                    for h in handles {
                        h.join().expect("mapping worker panicked");
                    }
                });
            }

            for (buf, mapped, n_alns) in out_slots {
                if mapped {
                    stats.n_mapped_queries += 1;
                }
                stats.n_alignments += n_alns;
                if !buf.is_empty() {
                    out_writer.write_all(buf.as_bytes())?;
                }
            }
        }
    }

    out_writer.flush()?;
    stats.map_secs = t_map.elapsed().as_secs_f64();
    eprintln!(
        "[INFO] Mapped {}/{} queries ({} alignments) in {:.3}s",
        stats.n_mapped_queries, stats.n_queries, stats.n_alignments, stats.map_secs
    );
    Ok(stats)
}

fn map_and_format(
    index: &MinimizerIndex,
    rec: &SeqRecord,
    cfg: &MapConfig,
    scratch: &mut ChainScratch,
    aln_scratch: &mut AlignScratch,
) -> (String, bool, u64) {
    let alns = map_record_with_scratch(index, rec, cfg, scratch, aln_scratch);
    let mut buf = String::new();
    if alns.is_empty() {
        if cfg.output_sam {
            format_sam_unmapped(rec, &mut buf);
        }
        return (buf, false, 0);
    }

    let n_alns = alns.len() as u64;
    if cfg.output_sam {
        format_sam_alignments(rec, &alns, index, &mut buf);
    } else {
        for aln in &alns {
            format_paf_record(rec, aln, index, cfg.output_cigar, &mut buf);
        }
    }
    (buf, true, n_alns)
}
