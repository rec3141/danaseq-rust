use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::Path;
use std::thread;

use crate::cli::Config;
use crate::correct::{build_sketch, correct_read};
use crate::io::{PairedOutput, ReadStream, ReadUnit};
use crate::kmer::{for_each_canonical_kmer, mix64, KmerWord};

const BATCH_UNITS: usize = 4096;
const HIST_LEN: usize = (u16::MAX as usize) + 1;

#[derive(Debug, Default, Clone, Copy)]
pub struct NormStats {
    pub units_in: u64,
    pub units_out: u64,
    pub reads_in: u64,
    pub reads_out: u64,
    pub bases_in: u64,
    pub bases_out: u64,
    pub dropped_low_depth: u64,
    pub dropped_high_depth: u64,
    pub reads_corrected: u64,
    pub bases_corrected: u64,
    pub total_kmers: u64,
}

impl NormStats {
    fn add(&mut self, other: &NormStats) {
        self.units_in += other.units_in;
        self.units_out += other.units_out;
        self.reads_in += other.reads_in;
        self.reads_out += other.reads_out;
        self.bases_in += other.bases_in;
        self.bases_out += other.bases_out;
        self.dropped_low_depth += other.dropped_low_depth;
        self.dropped_high_depth += other.dropped_high_depth;
        self.reads_corrected += other.reads_corrected;
        self.bases_corrected += other.bases_corrected;
        self.total_kmers += other.total_kmers;
    }
}

const ERROR_DETECT_RATIO: u32 = 125;
const HIGH_PERCENTILE: f64 = 0.90;

/// Compute `(depth_above_limit, true_depth)` for a single read's k-mer depth array.
/// Matches BBNorm's descending-order percentile convention (`dp`, default 54%) and
/// excludes k-mers below `max(min_depth, high_90 / 125)` when estimating `depth_above_limit`.
#[inline]
fn estimate_read_depth(
    depths: &mut [u16],
    min_depth: u32,
    min_kmers: usize,
    dp_frac: f64,
) -> (Option<u32>, u32) {
    if depths.is_empty() {
        return (None, 0);
    }
    depths.sort_unstable();
    let len = depths.len();
    let last = len - 1;
    // BBNorm sorts descending and indexes `(int)(last * (1 - p))`, which maps to
    // `last - ((last as f64) * (1.0 - p)) as usize` in ascending order.
    let high_idx = last - (((last as f64) * (1.0 - HIGH_PERCENTILE)) as usize);
    let high = depths[high_idx] as u32;
    let true_idx = last - (((last as f64) * (1.0 - dp_frac)) as usize);
    let true_depth = depths[true_idx] as u32;

    let eff_min = min_depth.max(high / ERROR_DETECT_RATIO);
    let first_ge = depths.partition_point(|&d| (d as u32) < eff_min);
    let n_good = len - first_ge;
    let depth_al = if n_good >= min_kmers || (n_good > 0 && min_kmers > len) {
        let glast = n_good - 1;
        let al_off = glast - (((glast as f64) * (1.0 - dp_frac)) as usize);
        Some(depths[first_ge + al_off] as u32)
    } else {
        None
    };
    (depth_al, true_depth)
}

#[inline]
fn deterministic_unit_f64(seed: u64, unit_idx: u64) -> f64 {
    let h = mix64(seed ^ unit_idx.wrapping_mul(0x9E37_79B9_7F4A_7C15));
    // Map upper 53 bits uniformly into [0.0, 1.0)
    ((h >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
}

fn write_hist_and_peaks(
    raw_hist: &[u64],
    hist_path: Option<&str>,
    peaks_path: Option<&str>,
    overwrite: bool,
) -> io::Result<()> {
    let mut unique_by_depth = vec![0u64; raw_hist.len()];
    let mut total_unique = 0u64;
    let mut max_nonzero_depth = 0usize;

    for depth in 1..raw_hist.len() {
        let raw = raw_hist[depth];
        if raw > 0 {
            let uniq = ((raw as f64) / (depth as f64)).round().max(1.0) as u64;
            unique_by_depth[depth] = uniq;
            total_unique += uniq;
            max_nonzero_depth = depth;
        }
    }

    if let Some(path) = hist_path {
        if !overwrite && Path::new(path).exists() {
            return Err(io::Error::new(
                io::ErrorKind::AlreadyExists,
                format!("Histogram file exists and ow=f: {path}"),
            ));
        }
        if let Some(parent) = Path::new(path).parent() {
            if !parent.as_os_str().is_empty() {
                std::fs::create_dir_all(parent)?;
            }
        }
        let mut w = BufWriter::new(File::create(path)?);
        writeln!(w, "#Depth\tRaw_Count\tUnique_Kmers")?;
        for depth in 1..=max_nonzero_depth {
            if raw_hist[depth] > 0 {
                writeln!(
                    w,
                    "{depth}\t{}\t{}",
                    raw_hist[depth], unique_by_depth[depth]
                )?;
            }
        }
        w.flush()?;
    }

    if let Some(path) = peaks_path {
        if !overwrite && Path::new(path).exists() {
            return Err(io::Error::new(
                io::ErrorKind::AlreadyExists,
                format!("Peaks file exists and ow=f: {path}"),
            ));
        }
        if let Some(parent) = Path::new(path).parent() {
            if !parent.as_os_str().is_empty() {
                std::fs::create_dir_all(parent)?;
            }
        }
        let mut w = BufWriter::new(File::create(path)?);

        // Identify local peaks in unique k-mer spectrum (depth >= 2)
        let mut peaks: Vec<(usize, usize, usize, u64, u64)> = Vec::new();
        let mut d = 2usize;
        while d <= max_nonzero_depth {
            let cur = unique_by_depth[d];
            if cur == 0 {
                d += 1;
                continue;
            }
            let prev = unique_by_depth[d - 1];
            let next = if d + 1 <= max_nonzero_depth {
                unique_by_depth[d + 1]
            } else {
                0
            };
            if cur >= prev && cur > next {
                let mut start = d;
                while start > 2 && unique_by_depth[start - 1] <= unique_by_depth[start]
                    && unique_by_depth[start - 1] > 0
                {
                    start -= 1;
                }
                let mut stop = d;
                while stop < max_nonzero_depth
                    && unique_by_depth[stop + 1] <= unique_by_depth[stop]
                    && unique_by_depth[stop + 1] > 0
                {
                    stop += 1;
                }
                let volume: u64 = unique_by_depth[start..=stop].iter().sum();
                peaks.push((start, d, stop, cur, volume));
                d = stop + 1;
            } else {
                d += 1;
            }
        }

        let main_peak = peaks
            .iter()
            .max_by_key(|p| p.4)
            .map(|p| p.1)
            .unwrap_or(0);
        writeln!(w, "#unique_kmers\t{total_unique}")?;
        writeln!(w, "#main_peak\t{main_peak}")?;
        writeln!(w, "#start\tcenter\tstop\tmax\tvolume")?;
        for (start, center, stop, max_h, vol) in peaks {
            writeln!(w, "{start}\t{center}\t{stop}\t{max_h}\t{vol}")?;
        }
        w.flush()?;
    }

    Ok(())
}

pub fn run_norm<K: KmerWord>(cfg: &Config) -> io::Result<NormStats> {
    let (sketch, _, pass1_kmers) = build_sketch::<K>(cfg)?;

    let mut output = match cfg.out1.as_deref() {
        Some(p1) => Some(PairedOutput::create(
            p1,
            cfg.out2.as_deref(),
            cfg.overwrite,
            cfg.compress_level,
        )?),
        None => None,
    };

    let want_hist = cfg.hist.is_some() || cfg.peaks.is_some();
    let mut global_hist = if want_hist {
        vec![0u64; HIST_LEN]
    } else {
        Vec::new()
    };

    let mut stream = ReadStream::open(&cfg.in1, &cfg.in2, cfg.interleaved)?;
    let mut totals = NormStats {
        total_kmers: pass1_kmers,
        ..Default::default()
    };

    let k = cfg.k;
    let min_qual = cfg.min_qual;
    let target = cfg.target;
    let min_depth = cfg.min_depth;
    let min_kmers = cfg.min_kmers;
    let dp_frac = (cfg.percentile / 100.0).clamp(0.0, 1.0);
    let use_lower_depth = cfg.use_lower_depth;
    let seed = cfg.seed;
    let do_ecc = cfg.ecc;
    let min_solid = cfg.min_solid;
    let err_ratio = cfg.err_ratio;
    let sketch_ref = &sketch;

    let mut unit_offset = 0u64;

    loop {
        let mut batch = stream.read_batch(BATCH_UNITS)?;
        if batch.is_empty() {
            break;
        }
        let batch_len = batch.len();
        let chunk_size = (batch_len + cfg.threads - 1) / cfg.threads;

        let (keep_chunks, batch_stats, hist_chunks) = thread::scope(|s| {
            let mut handles = Vec::with_capacity(cfg.threads);
            let mut start_idx = 0usize;
            for chunk in batch.chunks_mut(chunk_size.max(1)) {
                let chunk_base = unit_offset + start_idx as u64;
                start_idx += chunk.len();
                handles.push(s.spawn(move || {
                    let mut keeps = Vec::with_capacity(chunk.len());
                    let mut depths1 = Vec::with_capacity(256);
                    let mut depths2 = Vec::with_capacity(256);
                    let mut local_hist = if want_hist {
                        vec![0u64; HIST_LEN]
                    } else {
                        Vec::new()
                    };
                    let mut st = NormStats::default();

                    for (local_i, unit) in chunk.iter_mut().enumerate() {
                        let global_idx = chunk_base + local_i as u64;
                        st.units_in += 1;

                        // Query input k-mer depths for histogram and read/pair coverage estimate
                        depths1.clear();
                        depths2.clear();
                        let (n_reads, n_bases, depth_proxy, max_true_depth) = match unit {
                            ReadUnit::Single(r) => {
                                for_each_canonical_kmer::<K, _>(
                                    &r.seq,
                                    &r.qual,
                                    k,
                                    min_qual,
                                    |_, ck| {
                                        let d = sketch_ref.query(ck);
                                        depths1.push(d);
                                        if want_hist {
                                            local_hist[d as usize] += 1;
                                        }
                                    },
                                );
                                let (d1, td1) =
                                    estimate_read_depth(&mut depths1, min_depth, min_kmers, dp_frac);
                                (1u64, r.seq.len() as u64, d1, td1)
                            }
                            ReadUnit::Pair(r1, r2) => {
                                for_each_canonical_kmer::<K, _>(
                                    &r1.seq,
                                    &r1.qual,
                                    k,
                                    min_qual,
                                    |_, ck| {
                                        let d = sketch_ref.query(ck);
                                        depths1.push(d);
                                        if want_hist {
                                            local_hist[d as usize] += 1;
                                        }
                                    },
                                );
                                for_each_canonical_kmer::<K, _>(
                                    &r2.seq,
                                    &r2.qual,
                                    k,
                                    min_qual,
                                    |_, ck| {
                                        let d = sketch_ref.query(ck);
                                        depths2.push(d);
                                        if want_hist {
                                            local_hist[d as usize] += 1;
                                        }
                                    },
                                );
                                let (d1, td1) =
                                    estimate_read_depth(&mut depths1, min_depth, min_kmers, dp_frac);
                                let (d2, td2) =
                                    estimate_read_depth(&mut depths2, min_depth, min_kmers, dp_frac);
                                let proxy = match (d1, d2) {
                                    (Some(a), Some(b)) => {
                                        Some(if use_lower_depth { a.min(b) } else { a.max(b) })
                                    }
                                    (Some(a), None) => Some(a),
                                    (None, Some(b)) => Some(b),
                                    (None, None) => None,
                                };
                                (
                                    2u64,
                                    (r1.seq.len() + r2.seq.len()) as u64,
                                    proxy,
                                    td1.max(td2),
                                )
                            }
                        };
                        st.reads_in += n_reads;
                        st.bases_in += n_bases;

                        let keep = match depth_proxy {
                            None => {
                                st.dropped_low_depth += 1;
                                false
                            }
                            Some(_) if max_true_depth < min_depth => {
                                st.dropped_low_depth += 1;
                                false
                            }
                            Some(depth) if target == 0 || depth <= target => true,
                            Some(depth) => {
                                let prob = (target as f64) / (depth as f64);
                                let draw = deterministic_unit_f64(seed, global_idx);
                                if draw < prob {
                                    true
                                } else {
                                    st.dropped_high_depth += 1;
                                    false
                                }
                            }
                        };

                        if keep {
                            if do_ecc {
                                match unit {
                                    ReadUnit::Single(r) => {
                                        let n = correct_read::<K>(
                                            r, sketch_ref, k, min_solid, err_ratio,
                                        );
                                        if n > 0 {
                                            st.reads_corrected += 1;
                                            st.bases_corrected += n as u64;
                                        }
                                    }
                                    ReadUnit::Pair(r1, r2) => {
                                        let n1 = correct_read::<K>(
                                            r1, sketch_ref, k, min_solid, err_ratio,
                                        );
                                        if n1 > 0 {
                                            st.reads_corrected += 1;
                                            st.bases_corrected += n1 as u64;
                                        }
                                        let n2 = correct_read::<K>(
                                            r2, sketch_ref, k, min_solid, err_ratio,
                                        );
                                        if n2 > 0 {
                                            st.reads_corrected += 1;
                                            st.bases_corrected += n2 as u64;
                                        }
                                    }
                                }
                            }
                            st.units_out += 1;
                            st.reads_out += n_reads;
                            st.bases_out += n_bases;
                        }
                        keeps.push(keep);
                    }
                    (keeps, st, local_hist)
                }));
            }

            let mut all_keeps = Vec::with_capacity(batch_len);
            let mut merged_stats = NormStats::default();
            let mut hists = Vec::new();
            for h in handles {
                let (ks, st, lh) = h.join().expect("norm worker panicked");
                all_keeps.extend(ks);
                merged_stats.add(&st);
                if want_hist {
                    hists.push(lh);
                }
            }
            (all_keeps, merged_stats, hists)
        });

        totals.add(&batch_stats);
        if want_hist {
            for lh in hist_chunks {
                for (dst, src) in global_hist.iter_mut().zip(lh.iter()) {
                    *dst += *src;
                }
            }
        }
        if let Some(ref mut out) = output {
            for (unit, keep) in batch.iter().zip(keep_chunks.iter()) {
                if *keep {
                    out.write_unit(unit)?;
                }
            }
        }
        unit_offset += batch_len as u64;
    }

    if let Some(out) = output {
        out.finish()?;
    }
    if want_hist {
        write_hist_and_peaks(
            &global_hist,
            cfg.hist.as_deref(),
            cfg.peaks.as_deref(),
            cfg.overwrite,
        )?;
    }

    Ok(totals)
}
