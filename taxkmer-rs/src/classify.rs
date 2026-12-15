//! Exact Kraken2 root-to-leaf weighted LCA path scoring, `--confidence` rank
//! climbing, and multi-threaded streaming single/paired-end classification.

use std::collections::{BTreeMap, HashMap};
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::PathBuf;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{mpsc, Arc};
use std::thread;

use crate::db::Database;
use crate::minimizer::{
    scan_aa_sequence, scan_dna6_protein_sequence, scan_dna_sequence, DbMode, MinimizerScratch,
};
use crate::seqio::{SeqReader, SeqRecord};
use crate::taxonomy::Taxonomy;

/// Exact Kraken2 root-to-leaf weighted LCA path scoring with `--confidence` climbing.
///
/// 1. For every hit taxon `t`, compute `path_score(t) = sum_{a in ancestors(t)} hits[a]`.
/// 2. Pick the taxon maximizing `path_score`, taking the LCA across all ties.
/// 3. If `confidence > 0`, climb from the winning taxon toward root until
///    `clade_hits(node) / total_kmers >= confidence`; return `0` (unclassified) if
///    even the root fails to satisfy the threshold.
pub fn score_and_climb(
    hit_map: &HashMap<u32, u32>,
    total_kmers: u32,
    hit_groups: u32,
    confidence: f64,
    min_hit_groups: u32,
    tax: &Taxonomy,
) -> u32 {
    if hit_map.is_empty() || hit_groups < min_hit_groups {
        return 0;
    }

    let mut max_score: u32 = 0;
    let mut best_node: u32 = 0;

    for &node in hit_map.keys() {
        let mut score: u32 = 0;
        let mut curr = node;
        let mut guard = 0usize;
        while curr != 0 && guard < 256 {
            guard += 1;
            if let Some(&c) = hit_map.get(&curr) {
                score += c;
            }
            let p = tax.parent_of(curr);
            if p == curr {
                break;
            }
            curr = p;
        }
        if score > max_score {
            max_score = score;
            best_node = node;
        } else if score == max_score {
            best_node = tax.lca(best_node, node);
        }
    }

    if best_node == 0 || confidence <= 0.0 {
        return best_node;
    }
    if total_kmers == 0 {
        return 0;
    }

    let min_hits = (confidence * (total_kmers as f64)).ceil() as u32;
    let min_hits = min_hits.max(1);

    let mut curr = best_node;
    let mut guard = 0usize;
    while curr != 0 && guard < 256 {
        guard += 1;
        let mut clade_hits: u32 = 0;
        for (&hit_node, &cnt) in hit_map.iter() {
            if tax.is_ancestor(curr, hit_node) {
                clade_hits += cnt;
            }
        }
        if clade_hits >= min_hits {
            return curr;
        }
        let p = tax.parent_of(curr);
        if p == curr {
            return 0;
        }
        curr = p;
    }
    0
}

pub struct ClassifyOptions {
    pub db_path: PathBuf,
    pub inputs: Vec<PathBuf>,
    pub paired: bool,
    pub query_protein: bool,
    pub threads: usize,
    pub confidence: f64,
    pub min_hit_groups: u32,
    pub use_names: bool,
    pub output: Option<PathBuf>,
    pub report: Option<PathBuf>,
    pub report_zero_counts: bool,
    pub contig_tsv: Option<PathBuf>,
    pub max_reads: Option<u64>,
}

#[derive(Debug, Default)]
pub struct ClassifyStats {
    pub total_items: u64,
    pub classified_items: u64,
    pub unclassified_items: u64,
    pub total_bp: u64,
}

enum WorkItem {
    Single(SeqRecord),
    Pair(SeqRecord, SeqRecord),
}

struct WorkBatch {
    batch_id: u64,
    items: Vec<WorkItem>,
}

struct ClassifiedLine {
    seq_id: String,
    dense_id: u32,
    len_str: String,
    rle_str: String,
}

struct BatchOutput {
    batch_id: u64,
    lines: Vec<ClassifiedLine>,
    local_counts: HashMap<u32, u64>,
    total_bp: u64,
}

fn classify_one(
    item: &WorkItem,
    db: &Database,
    query_protein: bool,
    confidence: f64,
    min_hit_groups: u32,
    emit_rle: bool,
    scratch: &mut MinimizerScratch,
    hit_map: &mut HashMap<u32, u32>,
) -> (ClassifiedLine, u64) {
    hit_map.clear();
    let cfg = &db.config;
    let table = &db.table;
    let tax = &db.taxonomy;

    let scan_seq = |seq: &[u8],
                    scratch: &mut MinimizerScratch,
                    hit_map: &mut HashMap<u32, u32>,
                    rle: &mut String| {
        match cfg.mode {
            DbMode::Dna => scan_dna_sequence(seq, cfg, table, tax, scratch, hit_map, rle, emit_rle),
            DbMode::Protein => {
                if query_protein {
                    scan_aa_sequence(seq, cfg, table, tax, scratch, hit_map, rle, emit_rle)
                } else {
                    scan_dna6_protein_sequence(seq, cfg, table, tax, scratch, hit_map, rle, emit_rle)
                }
            }
        }
    };

    match item {
        WorkItem::Single(rec) => {
            let mut rle = String::new();
            let stats = scan_seq(&rec.seq, scratch, hit_map, &mut rle);
            let dense_id = score_and_climb(
                hit_map,
                stats.total_kmers,
                stats.hit_groups,
                confidence,
                min_hit_groups,
                tax,
            );
            let line = ClassifiedLine {
                seq_id: rec.id.clone(),
                dense_id,
                len_str: rec.seq.len().to_string(),
                rle_str: rle,
            };
            (line, rec.seq.len() as u64)
        }
        WorkItem::Pair(r1, r2) => {
            let mut rle = String::new();
            let s1 = scan_seq(&r1.seq, scratch, hit_map, &mut rle);
            if emit_rle {
                rle.push_str(" |:| ");
            }
            let s2 = scan_seq(&r2.seq, scratch, hit_map, &mut rle);
            let dense_id = score_and_climb(
                hit_map,
                s1.total_kmers + s2.total_kmers,
                s1.hit_groups + s2.hit_groups,
                confidence,
                min_hit_groups,
                tax,
            );
            let clean_id = strip_mate_suffix(&r1.id).to_string();
            let line = ClassifiedLine {
                seq_id: clean_id,
                dense_id,
                len_str: format!("{}|{}", r1.seq.len(), r2.seq.len()),
                rle_str: rle,
            };
            (line, (r1.seq.len() + r2.seq.len()) as u64)
        }
    }
}

fn strip_mate_suffix(id: &str) -> &str {
    id.strip_suffix("/1")
        .or_else(|| id.strip_suffix("/2"))
        .unwrap_or(id)
}

fn write_classified_line<W: Write>(
    w: &mut W,
    line: &ClassifiedLine,
    tax: &Taxonomy,
    use_names: bool,
) -> io::Result<()> {
    let status = if line.dense_id != 0 { 'C' } else { 'U' };
    let ext_tid = tax.ext_of(line.dense_id);
    if use_names {
        let name = tax.name_of(line.dense_id);
        writeln!(
            w,
            "{status}\t{}\t{name} (taxid {ext_tid})\t{}\t{}",
            line.seq_id, line.len_str, line.rle_str
        )
    } else {
        writeln!(
            w,
            "{status}\t{}\t{ext_tid}\t{}\t{}",
            line.seq_id, line.len_str, line.rle_str
        )
    }
}

fn write_contig_tsv_line<W: Write>(
    w: &mut W,
    line: &ClassifiedLine,
    tax: &Taxonomy,
) -> io::Result<()> {
    if line.dense_id != 0 {
        let ext_tid = tax.ext_of(line.dense_id);
        let name = tax.name_of(line.dense_id);
        let lineage = tax.build_gtdb_lineage(line.dense_id);
        writeln!(w, "{}\tC\t{ext_tid}\t{name}\t{lineage}", line.seq_id)
    } else {
        writeln!(w, "{}\tU\t0\tUnclassified\tUnclassified", line.seq_id)
    }
}

pub fn run_classify(opts: &ClassifyOptions) -> io::Result<ClassifyStats> {
    if opts.inputs.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "no input FASTA/FASTQ files provided",
        ));
    }
    if opts.paired && opts.inputs.len() != 2 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "--paired requires exactly two input files (R1 and R2)",
        ));
    }

    let db = Arc::new(Database::load(&opts.db_path)?);
    let threads = opts.threads.max(1);
    let emit_output = opts.output.is_some()
        || (opts.report.is_none() && opts.contig_tsv.is_none());
    let emit_contig_tsv = opts.contig_tsv.is_some();
    let emit_lines = emit_output || emit_contig_tsv;

    let mut out_writer: Option<Box<dyn Write>> = if let Some(ref path) = opts.output {
        if path.to_string_lossy() == "-" {
            Some(Box::new(BufWriter::with_capacity(512 * 1024, io::stdout())))
        } else {
            Some(Box::new(BufWriter::with_capacity(512 * 1024, File::create(path)?)))
        }
    } else if opts.report.is_none() && opts.contig_tsv.is_none() {
        Some(Box::new(BufWriter::with_capacity(512 * 1024, io::stdout())))
    } else {
        None
    };

    let mut contig_writer: Option<BufWriter<File>> = if let Some(ref path) = opts.contig_tsv {
        let mut w = BufWriter::with_capacity(256 * 1024, File::create(path)?);
        writeln!(w, "contig_id\tstatus\ttaxon_id\tname\tlineage")?;
        Some(w)
    } else {
        None
    };

    let mut direct_counts = vec![0u64; db.taxonomy.nodes.len()];
    let mut stats = ClassifyStats::default();

    const BATCH_MAX_ITEMS: usize = 2048;
    const BATCH_MAX_BP: usize = 2 * 1024 * 1024;

    let window = (db.config.k - db.config.l + 1) as usize;
    let query_protein = opts.query_protein;
    let confidence = opts.confidence;
    let min_hit_groups = opts.min_hit_groups;
    let use_names = opts.use_names;

    let io_result: io::Result<()> = thread::scope(|s| {
        let (work_tx, work_rx) = mpsc::sync_channel::<WorkBatch>(threads * 2);
        let (res_tx, res_rx) = mpsc::sync_channel::<BatchOutput>(threads * 2);
        let work_rx = Arc::new(std::sync::Mutex::new(work_rx));
        let cancelled = Arc::new(AtomicBool::new(false));

        // Producer thread: stream single or paired-end sequences in bounded batches.
        let inputs = opts.inputs.clone();
        let paired = opts.paired;
        let max_reads = opts.max_reads;
        let cancel_prod = Arc::clone(&cancelled);
        let producer = s.spawn(move || -> io::Result<()> {
            let mut batch_id: u64 = 0;
            let mut items: Vec<WorkItem> = Vec::with_capacity(BATCH_MAX_ITEMS);
            let mut batch_bp: usize = 0;
            let mut emitted: u64 = 0;

            let flush_batch = |batch_id: &mut u64,
                               items: &mut Vec<WorkItem>,
                               batch_bp: &mut usize|
             -> bool {
                if !items.is_empty() {
                    let send_items = std::mem::replace(items, Vec::with_capacity(BATCH_MAX_ITEMS));
                    if work_tx
                        .send(WorkBatch {
                            batch_id: *batch_id,
                            items: send_items,
                        })
                        .is_err()
                    {
                        return false;
                    }
                    *batch_id += 1;
                    *batch_bp = 0;
                }
                true
            };

            if paired {
                let mut r1 = SeqReader::open(&inputs[0])?;
                let mut r2 = SeqReader::open(&inputs[1])?;
                while !cancel_prod.load(Ordering::Relaxed) {
                    let (Some(rec1), Some(rec2)) = (r1.next_record()?, r2.next_record()?) else {
                        break;
                    };
                    batch_bp += rec1.seq.len() + rec2.seq.len();
                    items.push(WorkItem::Pair(rec1, rec2));
                    emitted += 1;
                    if items.len() >= BATCH_MAX_ITEMS || batch_bp >= BATCH_MAX_BP {
                        if !flush_batch(&mut batch_id, &mut items, &mut batch_bp) {
                            return Ok(());
                        }
                    }
                    if let Some(lim) = max_reads {
                        if emitted >= lim {
                            break;
                        }
                    }
                }
            } else {
                'outer: for path in &inputs {
                    if cancel_prod.load(Ordering::Relaxed) {
                        break;
                    }
                    let mut reader = SeqReader::open(path)?;
                    while !cancel_prod.load(Ordering::Relaxed) {
                        let Some(rec) = reader.next_record()? else {
                            break;
                        };
                        batch_bp += rec.seq.len();
                        items.push(WorkItem::Single(rec));
                        emitted += 1;
                        if items.len() >= BATCH_MAX_ITEMS || batch_bp >= BATCH_MAX_BP {
                            if !flush_batch(&mut batch_id, &mut items, &mut batch_bp) {
                                return Ok(());
                            }
                        }
                        if let Some(lim) = max_reads {
                            if emitted >= lim {
                                break 'outer;
                            }
                        }
                    }
                }
            }
            if !cancel_prod.load(Ordering::Relaxed) {
                let _ = flush_batch(&mut batch_id, &mut items, &mut batch_bp);
            }
            drop(work_tx);
            Ok(())
        });

        // Worker threads: classify batches in parallel against shared read-only Database.
        let mut workers = Vec::with_capacity(threads);
        for _ in 0..threads {
            let rx_w = Arc::clone(&work_rx);
            let tx_w = res_tx.clone();
            let db_w = Arc::clone(&db);
            let cancel_w = Arc::clone(&cancelled);
            workers.push(s.spawn(move || {
                let mut scratch = MinimizerScratch::new(window);
                let mut hit_map: HashMap<u32, u32> = HashMap::with_capacity(64);
                loop {
                    if cancel_w.load(Ordering::Relaxed) {
                        break;
                    }
                    let batch = {
                        let guard = rx_w.lock().unwrap();
                        guard.recv()
                    };
                    let batch = match batch {
                        Ok(b) => b,
                        Err(_) => break,
                    };
                    if cancel_w.load(Ordering::Relaxed) {
                        break;
                    }
                    let mut lines = if emit_lines {
                        Vec::with_capacity(batch.items.len())
                    } else {
                        Vec::new()
                    };
                    let mut local_counts: HashMap<u32, u64> = HashMap::new();
                    let mut total_bp: u64 = 0;

                    for item in &batch.items {
                        let (line, bp) = classify_one(
                            item,
                            &db_w,
                            query_protein,
                            confidence,
                            min_hit_groups,
                            emit_output,
                            &mut scratch,
                            &mut hit_map,
                        );
                        *local_counts.entry(line.dense_id).or_insert(0) += 1;
                        total_bp += bp;
                        if emit_lines {
                            lines.push(line);
                        }
                    }

                    if tx_w
                        .send(BatchOutput {
                            batch_id: batch.batch_id,
                            lines,
                            local_counts,
                            total_bp,
                        })
                        .is_err()
                    {
                        break;
                    }
                }
            }));
        }
        // Drop main-thread copies so closing `res_rx` allows workers to drop `work_rx`
        // and unblock the producer immediately on downstream write errors.
        drop(work_rx);
        drop(res_tx);

        // Collector on main thread: preserve exact input order and accumulate report counts.
        let mut next_batch_id: u64 = 0;
        let mut pending: BTreeMap<u64, BatchOutput> = BTreeMap::new();
        let mut write_err: Option<io::Error> = None;

        'collect: while let Ok(bout) = res_rx.recv() {
            pending.insert(bout.batch_id, bout);
            while let Some(ready) = pending.remove(&next_batch_id) {
                stats.total_bp += ready.total_bp;
                for (dense_id, cnt) in ready.local_counts {
                    direct_counts[dense_id as usize] += cnt;
                    stats.total_items += cnt;
                    if dense_id == 0 {
                        stats.unclassified_items += cnt;
                    } else {
                        stats.classified_items += cnt;
                    }
                }
                if let Some(ref mut w) = out_writer {
                    for line in &ready.lines {
                        if let Err(e) = write_classified_line(w, line, &db.taxonomy, use_names) {
                            write_err = Some(e);
                            cancelled.store(true, Ordering::Relaxed);
                            break 'collect;
                        }
                    }
                }
                if let Some(ref mut cw) = contig_writer {
                    for line in &ready.lines {
                        if let Err(e) = write_contig_tsv_line(cw, line, &db.taxonomy) {
                            write_err = Some(e);
                            cancelled.store(true, Ordering::Relaxed);
                            break 'collect;
                        }
                    }
                }
                next_batch_id += 1;
            }
        }

        // Drop `res_rx` before joining so workers blocked in `tx_w.send` wake immediately.
        drop(res_rx);

        for w in workers {
            w.join().unwrap();
        }
        let prod_res = producer.join().unwrap();
        if let Some(e) = write_err {
            Err(e)
        } else {
            prod_res
        }
    });

    io_result?;

    if let Some(mut w) = out_writer {
        w.flush()?;
    }
    if let Some(mut cw) = contig_writer {
        cw.flush()?;
    }

    if let Some(ref report_path) = opts.report {
        let mut rw = BufWriter::with_capacity(256 * 1024, File::create(report_path)?);
        db.taxonomy
            .write_kraken_report(&mut rw, &direct_counts, opts.report_zero_counts)?;
        rw.flush()?;
    }

    Ok(stats)
}
