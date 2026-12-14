//! Deterministic metagenomic synthetic read generator (`randomreads.sh`).
//!
//! Supports Illumina paired-end and single-end reads, PacBio and ONT long-read
//! length/error profiles, per-contig log-normal or custom metagenome abundances,
//! quality-derived sequencing errors, and deterministic chunked multithreading.

use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufRead, BufReader, Write};
use std::sync::Arc;
use std::thread;
use std::time::{Instant, SystemTime, UNIX_EPOCH};

use crate::fastx::{infer_format_from_name, load_reference_contigs, SeqFormat};
use crate::gzip::AutoWriter;
use crate::kmer::{hash64, COMP_BASE, DEC_BASE, Rng};

const CHUNK_READS: u64 = 8_192;

#[derive(Debug, Clone)]
pub struct RandomReadsConfig {
    pub reference: String,
    pub out1: String,
    pub out2: Option<String>,
    pub reads: Option<u64>,
    pub coverage: Option<f64>,
    pub paired: bool,
    pub paired_explicit: bool,
    pub length: usize,
    pub length_explicit: bool,
    pub min_length: Option<usize>,
    pub max_length: Option<usize>,
    pub min_insert: usize,
    pub max_insert: usize,
    pub snp_rate: f64,
    pub ins_rate: f64,
    pub del_rate: f64,
    pub add_errors: bool,
    pub quality: u8,
    pub quality_explicit: bool,
    pub pacbio: bool,
    pub ont: bool,
    pub metagenome: bool,
    pub cov_file: Option<String>,
    pub seed: i64,
    pub prefix: Option<String>,
    pub threads: usize,
    pub overwrite: bool,
    pub ziplevel: i32,
}

impl Default for RandomReadsConfig {
    fn default() -> Self {
        Self {
            reference: String::new(),
            out1: String::new(),
            out2: None,
            reads: None,
            coverage: None,
            paired: false,
            paired_explicit: false,
            length: 150,
            length_explicit: false,
            min_length: None,
            max_length: None,
            min_insert: 200,
            max_insert: 500,
            snp_rate: 0.0,
            ins_rate: 0.0,
            del_rate: 0.0,
            add_errors: true,
            quality: 35,
            quality_explicit: false,
            pacbio: false,
            ont: false,
            metagenome: false,
            cov_file: None,
            seed: 42,
            prefix: None,
            threads: thread::available_parallelism()
                .map(|n| n.get())
                .unwrap_or(2),
            overwrite: true,
            ziplevel: 2,
        }
    }
}

#[derive(Debug, Clone)]
pub struct RandomReadsSummary {
    pub templates_generated: u64,
    pub reads_generated: u64,
    pub bases_generated: u64,
    pub paired: bool,
    pub ref_contigs: usize,
    pub ref_bases: u64,
    pub elapsed_secs: f64,
}

#[derive(Clone)]
struct SharedSimState {
    contigs: Vec<(String, Vec<u8>)>,
    cum_weights: Vec<f64>,
    total_weight: f64,
    paired: bool,
    mean_len: usize,
    min_len: usize,
    max_len: usize,
    min_insert: usize,
    max_insert: usize,
    snp_thresh: u64,
    ins_thresh: u64,
    del_thresh: u64,
    add_errors: bool,
    base_q: u8,
    pacbio: bool,
    ont: bool,
    is_fasta_out: bool,
    prefix: String,
    err_thresh_by_q: [u64; 42],
    seed: u64,
}

fn rate_to_u64_thresh(rate: f64) -> u64 {
    if rate <= 0.0 {
        0
    } else if rate >= 1.0 {
        u64::MAX
    } else {
        (rate * (u64::MAX as f64)) as u64
    }
}

fn load_cov_map(path: &str) -> io::Result<HashMap<String, f64>> {
    let f = File::open(path)?;
    let reader = BufReader::new(f);
    let mut map = HashMap::new();
    for line in reader.lines() {
        let line = line?;
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let mut parts = trimmed.split_whitespace();
        if let (Some(name), Some(val_s)) = (parts.next(), parts.next()) {
            if let Ok(val) = val_s.parse::<f64>() {
                if val >= 0.0 {
                    map.insert(name.to_string(), val);
                }
            }
        }
    }
    Ok(map)
}

#[inline]
fn mutate_base(b: u8, rng: &mut Rng) -> u8 {
    let idx = match b {
        b'A' | b'a' => 0usize,
        b'C' | b'c' => 1usize,
        b'G' | b'g' => 2usize,
        b'T' | b't' => 3usize,
        _ => return b'N',
    };
    let shift = 1 + (rng.next_u64() as usize % 3);
    DEC_BASE[(idx + shift) & 3]
}

fn sample_read_length(st: &SharedSimState, contig_len: usize, rng: &mut Rng) -> usize {
    let raw = if st.pacbio {
        // Log-normal length profile centered around `mean_len`.
        let sigma = 0.45;
        let mu = (st.mean_len as f64).ln() - 0.5 * sigma * sigma;
        (mu + sigma * rng.next_normal()).exp().round() as usize
    } else if st.ont {
        // Heavier-tailed log-normal length profile for ONT reads.
        let sigma = 0.65;
        let mu = (st.mean_len as f64).ln() - 0.5 * sigma * sigma;
        (mu + sigma * rng.next_normal()).exp().round() as usize
    } else if st.min_len < st.max_len {
        st.min_len + rng.gen_range_usize(st.max_len - st.min_len + 1)
    } else {
        st.mean_len
    };
    raw.clamp(st.min_len.min(contig_len), st.max_len.min(contig_len))
        .max(1)
}

fn sample_insert_size(st: &SharedSimState, contig_len: usize, read_len: usize, rng: &mut Rng) -> usize {
    let lo = st.min_insert.max(read_len).min(contig_len);
    let hi = st.max_insert.max(lo).min(contig_len);
    if lo >= hi {
        return lo;
    }
    // Truncated Gaussian centered at midpoint with std = (hi - lo) / 6.
    let mean = 0.5 * ((lo + hi) as f64);
    let std = ((hi - lo) as f64) / 6.0;
    let val = (mean + std * rng.next_normal()).round() as isize;
    (val.clamp(lo as isize, hi as isize)) as usize
}

/// Extracts a read slice from `contig`, optionally reverse-complementing, applying quality profile
/// and sequencing/variant errors.
fn synthesize_read(
    contig: &[u8],
    start: usize,
    len: usize,
    is_rc: bool,
    st: &SharedSimState,
    rng: &mut Rng,
    seq_out: &mut Vec<u8>,
    qual_out: &mut Vec<u8>,
) {
    seq_out.clear();
    qual_out.clear();
    let end = (start + len).min(contig.len());
    let actual_len = end - start;
    seq_out.reserve(actual_len + 16);
    qual_out.reserve(actual_len + 16);

    let has_indels = st.ins_thresh > 0 || st.del_thresh > 0;
    let base_q_f = st.base_q as f64;
    let inv_len = if actual_len > 1 {
        1.0 / ((actual_len - 1) as f64)
    } else {
        0.0
    };

    for i in 0..actual_len {
        let mut base = if is_rc {
            COMP_BASE[contig[end - 1 - i] as usize]
        } else {
            contig[start + i]
        };

        // Compute realistic per-position Phred quality score.
        let q = if st.pacbio || st.ont {
            let jitter = (rng.next_u64() % 7) as i32 - 3;
            (st.base_q as i32 + jitter).clamp(2, 41) as u8
        } else {
            // Mild 5' ramp and 3' quality taper typical of Illumina SBS chemistry.
            let frac = (i as f64) * inv_len;
            let taper = if frac < 0.05 {
                -2.0 * (1.0 - frac / 0.05)
            } else if frac > 0.70 {
                -6.0 * ((frac - 0.70) / 0.30)
            } else {
                0.0
            };
            let jitter = (rng.next_u64() % 5) as i32 - 2;
            (base_q_f + taper + jitter as f64).round().clamp(2.0, 41.0) as u8
        };

        if has_indels {
            if st.del_thresh > 0 && rng.next_u64() < st.del_thresh {
                continue;
            }
            if st.ins_thresh > 0 && rng.next_u64() < st.ins_thresh {
                let ins_b = DEC_BASE[(rng.next_u64() & 3) as usize];
                seq_out.push(ins_b);
                qual_out.push(q + 33);
            }
        }

        if base != b'N' {
            let mut mutated = false;
            if st.snp_thresh > 0 && rng.next_u64() < st.snp_thresh {
                base = mutate_base(base, rng);
                mutated = true;
            }
            if !mutated && st.add_errors && rng.next_u64() < st.err_thresh_by_q[q as usize] {
                base = mutate_base(base, rng);
            }
        }

        seq_out.push(base);
        qual_out.push(q + 33);
    }
}

fn pick_contig(st: &SharedSimState, rng: &mut Rng) -> usize {
    if st.contigs.len() == 1 {
        return 0;
    }
    let target = rng.next_f64() * st.total_weight;
    match st
        .cum_weights
        .binary_search_by(|w| w.partial_cmp(&target).unwrap_or(std::cmp::Ordering::Less))
    {
        Ok(i) => i.min(st.contigs.len() - 1),
        Err(i) => i.min(st.contigs.len() - 1),
    }
}

fn generate_chunk(
    st: &SharedSimState,
    chunk_idx: u64,
    start_id: u64,
    count: u64,
) -> (Vec<u8>, Vec<u8>, u64) {
    let chunk_seed = hash64(st.seed ^ chunk_idx.wrapping_mul(0x9e37_79b9_7f4a_7c15));
    let mut rng = Rng::from_seed(chunk_seed);

    let est_rec_bytes = st.mean_len * 2 + 80;
    let mut buf1 = Vec::with_capacity((count as usize) * est_rec_bytes);
    let mut buf2 = if st.paired {
        Vec::with_capacity((count as usize) * est_rec_bytes)
    } else {
        Vec::new()
    };

    let mut seq1 = Vec::with_capacity(st.max_len + 32);
    let mut qual1 = Vec::with_capacity(st.max_len + 32);
    let mut seq2 = Vec::with_capacity(st.max_len + 32);
    let mut qual2 = Vec::with_capacity(st.max_len + 32);
    let mut bases_total = 0u64;

    for offset in 0..count {
        let rid = start_id + offset;
        let cidx = pick_contig(st, &mut rng);
        let (ref cname, ref cseq) = st.contigs[cidx];
        let clen = cseq.len();

        if st.paired {
            let rlen = sample_read_length(st, clen, &mut rng);
            let ins = sample_insert_size(st, clen, rlen, &mut rng);
            let max_start = clen.saturating_sub(ins);
            let start = rng.gen_range_usize(max_start + 1);
            let r2_start = (start + ins).saturating_sub(rlen);
            let flip = (rng.next_u64() & 1) == 1;

            if !flip {
                synthesize_read(cseq, start, rlen, false, st, &mut rng, &mut seq1, &mut qual1);
                synthesize_read(cseq, r2_start, rlen, true, st, &mut rng, &mut seq2, &mut qual2);
            } else {
                synthesize_read(cseq, r2_start, rlen, true, st, &mut rng, &mut seq1, &mut qual1);
                synthesize_read(cseq, start, rlen, false, st, &mut rng, &mut seq2, &mut qual2);
            }
            bases_total += (seq1.len() + seq2.len()) as u64;

            let strand1 = if flip { '-' } else { '+' };
            let strand2 = if flip { '+' } else { '-' };
            if st.is_fasta_out {
                let _ = write!(
                    &mut buf1,
                    ">{}_{}_{}_{}_{}_{} 1:\n",
                    st.prefix, rid, cname, start, ins, strand1
                );
                buf1.extend_from_slice(&seq1);
                buf1.push(b'\n');

                let _ = write!(
                    &mut buf2,
                    ">{}_{}_{}_{}_{}_{} 2:\n",
                    st.prefix, rid, cname, start, ins, strand2
                );
                buf2.extend_from_slice(&seq2);
                buf2.push(b'\n');
            } else {
                let _ = write!(
                    &mut buf1,
                    "@{}_{}_{}_{}_{}_{} 1:\n",
                    st.prefix, rid, cname, start, ins, strand1
                );
                buf1.extend_from_slice(&seq1);
                buf1.extend_from_slice(b"\n+\n");
                buf1.extend_from_slice(&qual1);
                buf1.push(b'\n');

                let _ = write!(
                    &mut buf2,
                    "@{}_{}_{}_{}_{}_{} 2:\n",
                    st.prefix, rid, cname, start, ins, strand2
                );
                buf2.extend_from_slice(&seq2);
                buf2.extend_from_slice(b"\n+\n");
                buf2.extend_from_slice(&qual2);
                buf2.push(b'\n');
            }
        } else {
            let rlen = sample_read_length(st, clen, &mut rng);
            let max_start = clen.saturating_sub(rlen);
            let start = rng.gen_range_usize(max_start + 1);
            let is_rc = (rng.next_u64() & 1) == 1;
            synthesize_read(cseq, start, rlen, is_rc, st, &mut rng, &mut seq1, &mut qual1);
            bases_total += seq1.len() as u64;

            let strand = if is_rc { '-' } else { '+' };
            if st.is_fasta_out {
                let _ = write!(
                    &mut buf1,
                    ">{}_{}_{}_{}_{}_{}\n",
                    st.prefix, rid, cname, start, seq1.len(), strand
                );
                buf1.extend_from_slice(&seq1);
                buf1.push(b'\n');
            } else {
                let _ = write!(
                    &mut buf1,
                    "@{}_{}_{}_{}_{}_{}\n",
                    st.prefix, rid, cname, start, seq1.len(), strand
                );
                buf1.extend_from_slice(&seq1);
                buf1.extend_from_slice(b"\n+\n");
                buf1.extend_from_slice(&qual1);
                buf1.push(b'\n');
            }
        }
    }

    (buf1, buf2, bases_total)
}

/// Generates synthetic reads from a reference FASTA according to `cfg`.
pub fn run_randomreads(cfg: &RandomReadsConfig) -> io::Result<RandomReadsSummary> {
    let t0 = Instant::now();
    if cfg.reference.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "randomreads requires ref=<file>",
        ));
    }
    if cfg.out1.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "randomreads requires out=<file>",
        ));
    }

    let contigs = load_reference_contigs(&cfg.reference)?;
    if contigs.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("no reference sequences found in '{}'", cfg.reference),
        ));
    }
    let ref_bases: u64 = contigs.iter().map(|(_, s)| s.len() as u64).sum();

    let seed = if cfg.seed < 0 {
        SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .map(|d| d.as_nanos() as u64)
            .unwrap_or(42)
    } else {
        cfg.seed as u64
    };

    let paired = if cfg.paired_explicit {
        cfg.paired
    } else if cfg.out2.is_some() {
        true
    } else if cfg.pacbio || cfg.ont {
        false
    } else {
        cfg.paired
    };

    // Configure platform defaults for PacBio and ONT profiles when not explicitly overridden.
    let (mean_len, min_len, max_len, snp_rate, ins_rate, del_rate, base_q) = if cfg.pacbio {
        let ml = if cfg.length_explicit { cfg.length } else { 10_000 };
        let minl = cfg.min_length.unwrap_or((ml / 10).max(500));
        let maxl = cfg.max_length.unwrap_or(ml * 3);
        let q = if cfg.quality_explicit { cfg.quality } else { 20 };
        let sr = if cfg.snp_rate > 0.0 { cfg.snp_rate } else { 0.005 };
        let ir = if cfg.ins_rate > 0.0 { cfg.ins_rate } else { 0.015 };
        let dr = if cfg.del_rate > 0.0 { cfg.del_rate } else { 0.010 };
        (ml, minl, maxl, sr, ir, dr, q)
    } else if cfg.ont {
        let ml = if cfg.length_explicit { cfg.length } else { 12_000 };
        let minl = cfg.min_length.unwrap_or((ml / 20).max(500));
        let maxl = cfg.max_length.unwrap_or(ml * 5);
        let q = if cfg.quality_explicit { cfg.quality } else { 15 };
        let sr = if cfg.snp_rate > 0.0 { cfg.snp_rate } else { 0.015 };
        let ir = if cfg.ins_rate > 0.0 { cfg.ins_rate } else { 0.015 };
        let dr = if cfg.del_rate > 0.0 { cfg.del_rate } else { 0.020 };
        (ml, minl, maxl, sr, ir, dr, q)
    } else {
        let ml = cfg.length.max(1);
        let minl = cfg.min_length.unwrap_or(ml);
        let maxl = cfg.max_length.unwrap_or(ml).max(minl);
        (
            ml,
            minl,
            maxl,
            cfg.snp_rate,
            cfg.ins_rate,
            cfg.del_rate,
            cfg.quality.clamp(2, 41),
        )
    };

    let templates_to_gen = if let Some(r) = cfg.reads {
        r
    } else if let Some(cov) = cfg.coverage {
        if cov <= 0.0 {
            0
        } else {
            let bp_per_template = (mean_len as f64) * if paired { 2.0 } else { 1.0 };
            ((cov * (ref_bases as f64)) / bp_per_template).ceil() as u64
        }
    } else {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "randomreads requires reads=<int> or coverage=<float>",
        ));
    };

    // Build contig sampling weights (uniform by length, custom covfile, or log-normal metagenome).
    let custom_cov = match &cfg.cov_file {
        Some(p) => Some(load_cov_map(p)?),
        None => None,
    };
    let mut weight_rng = Rng::from_seed(hash64(seed ^ 0x517c_c1b7_2722_0a95));
    let mut cum_weights = Vec::with_capacity(contigs.len());
    let mut total_weight = 0.0f64;
    for (name, seq) in &contigs {
        let abund = if let Some(ref map) = custom_cov {
            map.get(name).copied().unwrap_or(1.0)
        } else if cfg.metagenome {
            // Log-normal abundance (sigma = 1.5) spanning ~2-3 orders of magnitude.
            (1.5 * weight_rng.next_normal()).exp()
        } else {
            1.0
        };
        let w = (seq.len() as f64) * abund.max(0.0);
        total_weight += w;
        cum_weights.push(total_weight);
    }
    if total_weight <= 0.0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "total contig sampling weight is zero",
        ));
    }

    let mut err_thresh_by_q = [0u64; 42];
    for q in 0usize..42 {
        let p_err = 10.0f64.powf(-(q as f64) / 10.0);
        err_thresh_by_q[q] = rate_to_u64_thresh(p_err);
    }

    let is_fasta_out = matches!(infer_format_from_name(&cfg.out1), Some(SeqFormat::Fasta));
    let state = Arc::new(SharedSimState {
        contigs,
        cum_weights,
        total_weight,
        paired,
        mean_len,
        min_len,
        max_len,
        min_insert: cfg.min_insert,
        max_insert: cfg.max_insert.max(cfg.min_insert),
        snp_thresh: rate_to_u64_thresh(snp_rate),
        ins_thresh: rate_to_u64_thresh(ins_rate),
        del_thresh: rate_to_u64_thresh(del_rate),
        add_errors: cfg.add_errors,
        base_q,
        pacbio: cfg.pacbio,
        ont: cfg.ont,
        is_fasta_out,
        prefix: cfg.prefix.clone().unwrap_or_else(|| "SYN".to_string()),
        err_thresh_by_q,
        seed,
    });

    let mut w1 = AutoWriter::create(&cfg.out1, cfg.overwrite, cfg.ziplevel)?;
    let mut w2 = match &cfg.out2 {
        Some(p2) => Some(AutoWriter::create(p2, cfg.overwrite, cfg.ziplevel)?),
        None => None,
    };

    let threads = cfg.threads.max(1);
    let num_chunks = (templates_to_gen + CHUNK_READS - 1) / CHUNK_READS;
    let mut bases_generated = 0u64;

    if threads == 1 || num_chunks <= 1 {
        for c in 0..num_chunks {
            let start_id = c * CHUNK_READS;
            let cnt = (templates_to_gen - start_id).min(CHUNK_READS);
            let (b1, b2, bases) = generate_chunk(&state, c, start_id, cnt);
            bases_generated += bases;
            write_chunk_outputs(&mut w1, &mut w2, paired, &b1, &b2)?;
        }
    } else {
        // Bounded parallel waves keep peak memory low while preserving exact deterministic chunk order.
        let wave_size = (threads * 2) as u64;
        let mut c = 0u64;
        while c < num_chunks {
            let wave_end = (c + wave_size).min(num_chunks);
            let mut handles = Vec::with_capacity((wave_end - c) as usize);
            for chunk_idx in c..wave_end {
                let start_id = chunk_idx * CHUNK_READS;
                let cnt = (templates_to_gen - start_id).min(CHUNK_READS);
                let st_c = state.clone();
                handles.push(thread::spawn(move || {
                    generate_chunk(&st_c, chunk_idx, start_id, cnt)
                }));
            }
            for h in handles {
                let (b1, b2, bases) = h
                    .join()
                    .map_err(|_| io::Error::new(io::ErrorKind::Other, "randomreads worker panicked"))?;
                bases_generated += bases;
                write_chunk_outputs(&mut w1, &mut w2, paired, &b1, &b2)?;
            }
            c = wave_end;
        }
    }

    w1.finish()?;
    if let Some(w) = w2 {
        w.finish()?;
    }

    let reads_generated = if paired {
        templates_to_gen * 2
    } else {
        templates_to_gen
    };

    Ok(RandomReadsSummary {
        templates_generated: templates_to_gen,
        reads_generated,
        bases_generated,
        paired,
        ref_contigs: state.contigs.len(),
        ref_bases,
        elapsed_secs: t0.elapsed().as_secs_f64(),
    })
}

fn write_chunk_outputs(
    w1: &mut AutoWriter,
    w2: &mut Option<AutoWriter>,
    paired: bool,
    b1: &[u8],
    b2: &[u8],
) -> io::Result<()> {
    if !paired {
        w1.write_all(b1)?;
    } else if let Some(ref mut out2) = w2 {
        w1.write_all(b1)?;
        out2.write_all(b2)?;
    } else {
        // Interleave R1 and R2 records into single output stream.
        let mut i1 = 0usize;
        let mut i2 = 0usize;
        let lines_per_rec = if b1.first() == Some(&b'>') { 2 } else { 4 };
        while i1 < b1.len() && i2 < b2.len() {
            let next1 = advance_n_lines(b1, i1, lines_per_rec);
            let next2 = advance_n_lines(b2, i2, lines_per_rec);
            w1.write_all(&b1[i1..next1])?;
            w1.write_all(&b2[i2..next2])?;
            i1 = next1;
            i2 = next2;
        }
    }
    Ok(())
}

fn advance_n_lines(buf: &[u8], mut pos: usize, lines: usize) -> usize {
    let mut seen = 0;
    while pos < buf.len() && seen < lines {
        if buf[pos] == b'\n' {
            seen += 1;
        }
        pos += 1;
    }
    pos
}
