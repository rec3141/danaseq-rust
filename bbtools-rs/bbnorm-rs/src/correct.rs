use std::io;
use std::thread;

use crate::cli::Config;
use crate::io::{FastqRecord, PairedOutput, ReadStream, ReadUnit};
use crate::kmer::{encode_canonical_at, for_each_canonical_kmer, KmerWord, BASE_TO_BITS, BITS_TO_BASE};
use crate::sketch::CountMinSketch;

const BATCH_UNITS: usize = 4096;

#[derive(Debug, Default, Clone, Copy)]
pub struct CorrectStats {
    pub reads_total: u64,
    pub reads_corrected: u64,
    pub bases_total: u64,
    pub bases_corrected: u64,
}

impl CorrectStats {
    pub fn add(&mut self, other: &CorrectStats) {
        self.reads_total += other.reads_total;
        self.reads_corrected += other.reads_corrected;
        self.bases_total += other.bases_total;
        self.bases_corrected += other.bases_corrected;
    }
}

#[inline]
fn query_kmer_at<K: KmerWord>(seq: &[u8], start: usize, k: usize, sketch: &CountMinSketch) -> u16 {
    match encode_canonical_at::<K>(seq, start, k) {
        Some(ck) => sketch.query(ck),
        None => 0,
    }
}

#[inline]
fn query_kmer_with_sub<K: KmerWord>(
    seq: &[u8],
    start: usize,
    k: usize,
    sub_pos: usize,
    sub_base: u8,
    sketch: &CountMinSketch,
) -> u16 {
    if start + k > seq.len() {
        return 0;
    }
    let mask = K::mask(k);
    let mut fwd = K::ZERO;
    for idx in start..start + k {
        let b = if idx == sub_pos { sub_base } else { seq[idx] };
        let bits = BASE_TO_BITS[b as usize];
        if bits > 3 {
            return 0;
        }
        fwd = fwd.push_right(bits, mask);
    }
    sketch.query(fwd.to_canonical(k))
}

#[inline]
fn count_solid_kmers<K: KmerWord>(
    seq: &[u8],
    k: usize,
    min_solid: u16,
    sketch: &CountMinSketch,
) -> usize {
    let mut solid = 0usize;
    for_each_canonical_kmer::<K, _>(seq, &[], k, 0, |_, ck| {
        if sketch.query(ck) >= min_solid {
            solid += 1;
        }
    });
    solid
}

#[inline]
fn evaluate_candidate<K: KmerWord>(
    seq: &[u8],
    kstart: usize,
    pos: usize,
    cand_base: u8,
    dir_right: bool,
    k: usize,
    min_solid: u16,
    sketch: &CountMinSketch,
) -> (u16, usize, u64) {
    let d_imm = query_kmer_with_sub::<K>(seq, kstart, k, pos, cand_base, sketch);
    if d_imm < min_solid {
        return (d_imm, 0, 0);
    }
    let mut run = 1usize;
    let mut sum = d_imm as u64;
    let max_look = (k - 1).min(8);

    if dir_right {
        let max_step = max_look.min(seq.len() - k - kstart);
        for step in 1..=max_step {
            let d = query_kmer_with_sub::<K>(seq, kstart + step, k, pos, cand_base, sketch);
            if d >= min_solid {
                run += 1;
                sum += d as u64;
            } else {
                break;
            }
        }
    } else {
        let max_step = max_look.min(kstart);
        for step in 1..=max_step {
            let d = query_kmer_with_sub::<K>(seq, kstart - step, k, pos, cand_base, sketch);
            if d >= min_solid {
                run += 1;
                sum += d as u64;
            } else {
                break;
            }
        }
    }

    (d_imm, run, sum)
}

#[inline]
fn try_fix_position<K: KmerWord>(
    seq: &mut [u8],
    qual: &mut [u8],
    kstart: usize,
    pos: usize,
    anchor_d: u16,
    dir_right: bool,
    k: usize,
    min_solid: u16,
    err_ratio: f64,
    sketch: &CountMinSketch,
) -> bool {
    let orig = seq[pos];
    let orig_upper = orig.to_ascii_uppercase();
    let curr_d = query_kmer_at::<K>(seq, kstart, k, sketch);
    if curr_d >= min_solid {
        return false;
    }

    let remaining = if dir_right {
        seq.len() - 1 - pos
    } else {
        pos
    };

    let mut best_base = 0u8;
    let mut best_d = 0u16;
    let mut best_run = 0usize;
    let mut best_sum = 0u64;

    let mut second_d = 0u16;
    let mut second_run = 0usize;

    for &cand in &BITS_TO_BASE {
        if cand == orig_upper {
            continue;
        }
        let (d_imm, run, sum) =
            evaluate_candidate::<K>(seq, kstart, pos, cand, dir_right, k, min_solid, sketch);
        if (run, d_imm, sum) > (best_run, best_d, best_sum) {
            second_d = best_d;
            second_run = best_run;
            best_base = cand;
            best_d = d_imm;
            best_run = run;
            best_sum = sum;
        } else if (run, d_imm) > (second_run, second_d) {
            second_d = d_imm;
            second_run = run;
        }
    }

    if best_d < min_solid {
        return false;
    }
    let ratio_floor = (curr_d.max(1) as f64) * err_ratio;
    if (best_d as f64) < ratio_floor {
        return false;
    }

    // Ambiguous branch / SNP / repeat guard
    if second_d >= min_solid {
        let dominant = best_run >= second_run + 3 && best_d >= second_d.saturating_mul(2);
        if !dominant {
            return false;
        }
    }

    // Read-tip guard when only 1 k-mer covers this base
    if remaining == 0 {
        let low_q = qual.get(pos).copied().unwrap_or(b'I') < b'5';
        let strong_depth = best_d >= (anchor_d / 4).max(min_solid);
        if second_d >= min_solid || (!low_q && !strong_depth) {
            return false;
        }
    } else if remaining >= 2 && best_run == 1 {
        // Only allow an unconfirmed 1-kmer interior step (e.g. adjacent double error)
        // when the candidate branch is strictly unique and strongly supported.
        if second_d >= min_solid || best_d < (anchor_d / 3).max(min_solid) {
            return false;
        }
    }

    seq[pos] = best_base;
    if let Some(q) = qual.get_mut(pos) {
        if *q < b'5' {
            *q = b'5';
        }
    }
    true
}

/// Perform bidirectional anchor-extended k-mer spectrum error correction on a single read.
pub fn correct_read<K: KmerWord>(
    rec: &mut FastqRecord,
    sketch: &CountMinSketch,
    k: usize,
    min_solid: u32,
    err_ratio: f64,
) -> usize {
    let len = rec.seq.len();
    if len < k {
        return 0;
    }
    let min_s = min_solid.clamp(2, u16::MAX as u32) as u16;
    let n_kmers = len - k + 1;

    let initial_solid = count_solid_kmers::<K>(&rec.seq, k, min_s, sketch);
    if initial_solid == 0 || initial_solid == n_kmers {
        return 0;
    }

    let orig_seq = rec.seq.clone();
    let orig_qual = rec.qual.clone();
    let max_edits = (len / 15).max(6);
    let mut edits = 0usize;

    // Rightward sweep from every solid anchor k-mer
    for i in 0..n_kmers.saturating_sub(1) {
        if edits >= max_edits {
            break;
        }
        let anchor_d = query_kmer_at::<K>(&rec.seq, i, k, sketch);
        if anchor_d >= min_s {
            let next_start = i + 1;
            let next_d = query_kmer_at::<K>(&rec.seq, next_start, k, sketch);
            if next_d < min_s {
                let pos = i + k;
                if try_fix_position::<K>(
                    &mut rec.seq,
                    &mut rec.qual,
                    next_start,
                    pos,
                    anchor_d,
                    true,
                    k,
                    min_s,
                    err_ratio,
                    sketch,
                ) {
                    edits += 1;
                }
            }
        }
    }

    // Leftward sweep from every solid anchor k-mer
    for i in (1..n_kmers).rev() {
        if edits >= max_edits {
            break;
        }
        let anchor_d = query_kmer_at::<K>(&rec.seq, i, k, sketch);
        if anchor_d >= min_s {
            let prev_start = i - 1;
            let prev_d = query_kmer_at::<K>(&rec.seq, prev_start, k, sketch);
            if prev_d < min_s {
                let pos = i - 1;
                if try_fix_position::<K>(
                    &mut rec.seq,
                    &mut rec.qual,
                    prev_start,
                    pos,
                    anchor_d,
                    false,
                    k,
                    min_s,
                    err_ratio,
                    sketch,
                ) {
                    edits += 1;
                }
            }
        }
    }

    if edits == 0 {
        return 0;
    }

    // Zero-regression verification: only commit edits that strictly increase solid k-mers.
    let final_solid = count_solid_kmers::<K>(&rec.seq, k, min_s, sketch);
    if final_solid <= initial_solid {
        rec.seq = orig_seq;
        rec.qual = orig_qual;
        return 0;
    }

    // Count actual net base differences from original sequence.
    let net_edits = rec
        .seq
        .iter()
        .zip(orig_seq.iter())
        .filter(|(&a, &b)| a.to_ascii_uppercase() != b.to_ascii_uppercase())
        .count();
    net_edits
}

pub fn build_sketch<K: KmerWord>(cfg: &Config) -> io::Result<(CountMinSketch, u64, u64)> {
    let sketch = CountMinSketch::with_mem_mb(cfg.mem_mb);
    let mut stream = ReadStream::open(&cfg.in1, &cfg.in2, cfg.interleaved)?;
    let mut total_reads = 0u64;
    let mut total_kmers = 0u64;

    loop {
        let batch = stream.read_batch(BATCH_UNITS)?;
        if batch.is_empty() {
            break;
        }
        let chunk_size = (batch.len() + cfg.threads - 1) / cfg.threads;
        let k = cfg.k;
        let min_qual = cfg.min_qual;
        let rdk = cfg.remove_dup_kmers;
        let sketch_ref = &sketch;

        let (batch_reads, batch_kmers) = thread::scope(|s| {
            let mut handles = Vec::with_capacity(cfg.threads);
            for chunk in batch.chunks(chunk_size.max(1)) {
                handles.push(s.spawn(move || {
                    let mut r = 0u64;
                    let mut km = 0u64;
                    let mut unit_kmers: Vec<K> = if rdk {
                        Vec::with_capacity(512)
                    } else {
                        Vec::new()
                    };
                    for unit in chunk {
                        if rdk {
                            unit_kmers.clear();
                            match unit {
                                ReadUnit::Single(rec) => {
                                    r += 1;
                                    for_each_canonical_kmer::<K, _>(
                                        &rec.seq,
                                        &rec.qual,
                                        k,
                                        min_qual,
                                        |_, ck| {
                                            unit_kmers.push(ck);
                                            km += 1;
                                        },
                                    );
                                }
                                ReadUnit::Pair(r1, r2) => {
                                    r += 2;
                                    for_each_canonical_kmer::<K, _>(
                                        &r1.seq,
                                        &r1.qual,
                                        k,
                                        min_qual,
                                        |_, ck| {
                                            unit_kmers.push(ck);
                                            km += 1;
                                        },
                                    );
                                    for_each_canonical_kmer::<K, _>(
                                        &r2.seq,
                                        &r2.qual,
                                        k,
                                        min_qual,
                                        |_, ck| {
                                            unit_kmers.push(ck);
                                            km += 1;
                                        },
                                    );
                                }
                            }
                            unit_kmers.sort_unstable();
                            unit_kmers.dedup();
                            for &ck in &unit_kmers {
                                sketch_ref.insert(ck);
                            }
                        } else {
                            match unit {
                                ReadUnit::Single(rec) => {
                                    r += 1;
                                    for_each_canonical_kmer::<K, _>(
                                        &rec.seq,
                                        &rec.qual,
                                        k,
                                        min_qual,
                                        |_, ck| {
                                            sketch_ref.insert(ck);
                                            km += 1;
                                        },
                                    );
                                }
                                ReadUnit::Pair(r1, r2) => {
                                    r += 2;
                                    for_each_canonical_kmer::<K, _>(
                                        &r1.seq,
                                        &r1.qual,
                                        k,
                                        min_qual,
                                        |_, ck| {
                                            sketch_ref.insert(ck);
                                            km += 1;
                                        },
                                    );
                                    for_each_canonical_kmer::<K, _>(
                                        &r2.seq,
                                        &r2.qual,
                                        k,
                                        min_qual,
                                        |_, ck| {
                                            sketch_ref.insert(ck);
                                            km += 1;
                                        },
                                    );
                                }
                            }
                        }
                    }
                    (r, km)
                }));
            }
            let mut br = 0u64;
            let mut bkm = 0u64;
            for h in handles {
                let (r, km) = h.join().expect("sketch worker panicked");
                br += r;
                bkm += km;
            }
            (br, bkm)
        });
        total_reads += batch_reads;
        total_kmers += batch_kmers;
    }

    Ok((sketch, total_reads, total_kmers))
}

pub fn run_correct<K: KmerWord>(cfg: &Config) -> io::Result<CorrectStats> {
    let (sketch, _, _) = build_sketch::<K>(cfg)?;

    let out_path = cfg.out1.as_deref().ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            "Output path (out=) is required for correct mode",
        )
    })?;
    let mut output = PairedOutput::create(
        out_path,
        cfg.out2.as_deref(),
        cfg.overwrite,
        cfg.compress_level,
    )?;

    let mut stream = ReadStream::open(&cfg.in1, &cfg.in2, cfg.interleaved)?;
    let mut totals = CorrectStats::default();
    let k = cfg.k;
    let min_solid = cfg.min_solid;
    let err_ratio = cfg.err_ratio;
    let sketch_ref = &sketch;

    loop {
        let mut batch = stream.read_batch(BATCH_UNITS)?;
        if batch.is_empty() {
            break;
        }
        let chunk_size = (batch.len() + cfg.threads - 1) / cfg.threads;

        let batch_stats = thread::scope(|s| {
            let mut handles = Vec::with_capacity(cfg.threads);
            for chunk in batch.chunks_mut(chunk_size.max(1)) {
                handles.push(s.spawn(move || {
                    let mut st = CorrectStats::default();
                    for unit in chunk.iter_mut() {
                        match unit {
                            ReadUnit::Single(r) => {
                                st.reads_total += 1;
                                st.bases_total += r.seq.len() as u64;
                                let n = correct_read::<K>(r, sketch_ref, k, min_solid, err_ratio);
                                if n > 0 {
                                    st.reads_corrected += 1;
                                    st.bases_corrected += n as u64;
                                }
                            }
                            ReadUnit::Pair(r1, r2) => {
                                st.reads_total += 2;
                                st.bases_total += (r1.seq.len() + r2.seq.len()) as u64;
                                let n1 = correct_read::<K>(r1, sketch_ref, k, min_solid, err_ratio);
                                if n1 > 0 {
                                    st.reads_corrected += 1;
                                    st.bases_corrected += n1 as u64;
                                }
                                let n2 = correct_read::<K>(r2, sketch_ref, k, min_solid, err_ratio);
                                if n2 > 0 {
                                    st.reads_corrected += 1;
                                    st.bases_corrected += n2 as u64;
                                }
                            }
                        }
                    }
                    st
                }));
            }
            let mut merged = CorrectStats::default();
            for h in handles {
                merged.add(&h.join().expect("correct worker panicked"));
            }
            merged
        });

        totals.add(&batch_stats);
        for unit in &batch {
            output.write_unit(unit)?;
        }
    }

    output.finish()?;
    Ok(totals)
}
