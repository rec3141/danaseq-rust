//! Library complexity and sequencing saturation curve analyzer (`bbcountunique.sh`).
//!
//! Streams single-end or paired-end reads in fixed intervals and tracks exact unique
//! k-mer discovery rates for first k-mers, random k-mers, and R1+R2 pair k-mers.

use std::collections::VecDeque;
use std::io::{self, Write};
use std::time::Instant;

use crate::fastx::{FastxReader, FastxRecord};
use crate::gzip::{open_auto_reader, AutoWriter};
use crate::kmer::{
    build_phred33_log_prob_table, encode_kmer_at, hash64, CompactU64Set, Rng,
};

#[derive(Debug, Clone)]
pub struct CountUniqueConfig {
    pub in1: String,
    pub in2: Option<String>,
    pub out: String,
    pub k: usize,
    pub interval: u64,
    pub percent: bool,
    pub count: bool,
    pub cumulative: bool,
    pub print_last_bin: bool,
    pub max_reads: Option<u64>,
    pub min_prob: f64,
    pub interleaved: Option<bool>,
    pub rcomp: bool,
    pub seed: u64,
    pub overwrite: bool,
    pub ziplevel: i32,
}

impl Default for CountUniqueConfig {
    fn default() -> Self {
        Self {
            in1: String::new(),
            in2: None,
            out: "stdout".to_string(),
            k: 25,
            interval: 25_000,
            percent: true,
            count: false,
            cumulative: false,
            print_last_bin: false,
            max_reads: None,
            min_prob: 0.0,
            interleaved: None,
            rcomp: false,
            seed: 42,
            overwrite: true,
            ziplevel: 2,
        }
    }
}

#[derive(Debug, Clone)]
pub struct CountUniqueRow {
    pub count: u64,
    pub first_pct: f64,
    pub rand_pct: f64,
    pub r1_first_pct: f64,
    pub r1_rand_pct: f64,
    pub r2_first_pct: f64,
    pub r2_rand_pct: f64,
    pub pair_pct: f64,
}

#[derive(Debug, Clone)]
pub struct CountUniqueSummary {
    pub reads_processed: u64,
    pub pairs_processed: u64,
    pub bases_processed: u64,
    #[cfg_attr(not(test), allow(dead_code))]
    pub rows: Vec<CountUniqueRow>,
    pub elapsed_secs: f64,
}

#[derive(Default, Clone, Copy)]
struct BinCounters {
    both_first_tot: u64,
    both_first_uniq: u64,
    both_rand_tot: u64,
    both_rand_uniq: u64,
    r1_first_tot: u64,
    r1_first_uniq: u64,
    r1_rand_tot: u64,
    r1_rand_uniq: u64,
    r2_first_tot: u64,
    r2_first_uniq: u64,
    r2_rand_tot: u64,
    r2_rand_uniq: u64,
    pair_tot: u64,
    pair_uniq: u64,
}

impl BinCounters {
    fn reset(&mut self) {
        *self = Self::default();
    }

    fn pct(num: u64, den: u64) -> f64 {
        if den == 0 {
            0.0
        } else {
            100.0 * (num as f64) / (den as f64)
        }
    }

    fn to_row(&self, count: u64) -> CountUniqueRow {
        CountUniqueRow {
            count,
            first_pct: Self::pct(self.both_first_uniq, self.both_first_tot),
            rand_pct: Self::pct(self.both_rand_uniq, self.both_rand_tot),
            r1_first_pct: Self::pct(self.r1_first_uniq, self.r1_first_tot),
            r1_rand_pct: Self::pct(self.r1_rand_uniq, self.r1_rand_tot),
            r2_first_pct: Self::pct(self.r2_first_uniq, self.r2_first_tot),
            r2_rand_pct: Self::pct(self.r2_rand_uniq, self.r2_rand_tot),
            pair_pct: Self::pct(self.pair_uniq, self.pair_tot),
        }
    }
}

/// Strips trailing `/1` or `/2` mate suffix from a read ID token for interleaved detection.
fn base_read_id(id: &[u8]) -> &[u8] {
    if id.len() >= 2 && id[id.len() - 2] == b'/' && (id[id.len() - 1] == b'1' || id[id.len() - 1] == b'2') {
        &id[..id.len() - 2]
    } else {
        id
    }
}

/// Peeks up to two records from `fx1` into `prefetched` and returns whether they form an
/// interleaved pair. Replaying `prefetched` avoids reopening pipes, FIFOs, or stdin.
fn peek_detect_interleaved<R: io::BufRead>(
    fx: &mut FastxReader<R>,
    prefetched: &mut VecDeque<FastxRecord>,
) -> io::Result<bool> {
    let mut r1 = FastxRecord::default();
    if !fx.next_record(&mut r1)? {
        return Ok(false);
    }
    let mut r2 = FastxRecord::default();
    if !fx.next_record(&mut r2)? {
        prefetched.push_back(r1);
        return Ok(false);
    }
    let id1 = base_read_id(r1.id());
    let id2 = base_read_id(r2.id());
    let is_paired = !id1.is_empty() && id1 == id2;
    prefetched.push_back(r1);
    prefetched.push_back(r2);
    Ok(is_paired)
}

fn next_record_with_prefetch<R: io::BufRead>(
    fx: &mut FastxReader<R>,
    prefetched: &mut VecDeque<FastxRecord>,
    rec: &mut FastxRecord,
) -> io::Result<bool> {
    if let Some(front) = prefetched.pop_front() {
        *rec = front;
        return Ok(true);
    }
    fx.next_record(rec)
}

fn kmer_passes_minprob(
    qual: &[u8],
    pos: usize,
    k: usize,
    min_log_prob: f64,
    log_table: &[f64; 256],
) -> bool {
    if qual.len() < pos + k {
        return true;
    }
    let mut sum = 0.0f64;
    for &q in &qual[pos..pos + k] {
        sum += log_table[q as usize];
    }
    sum >= min_log_prob
}

fn extract_first_and_rand_kmer(
    rec: &FastxRecord,
    k: usize,
    rcomp: bool,
    use_min_prob: bool,
    min_log_prob: f64,
    log_table: &[f64; 256],
    rng: &mut Rng,
) -> (Option<u64>, Option<u64>) {
    let len = rec.seq.len();
    if len < k {
        return (None, None);
    }
    let max_start = len - k;

    // First valid k-mer from the start of the read.
    let mut first = None;
    for pos in 0..=max_start {
        if let Some(km) = encode_kmer_at(&rec.seq, pos, k, rcomp) {
            if !use_min_prob
                || !rec.is_fastq
                || kmer_passes_minprob(&rec.qual, pos, k, min_log_prob, log_table)
            {
                first = Some(km);
                break;
            }
        }
    }

    // Random valid k-mer inside the read.
    let rpos = rng.gen_range_usize(max_start + 1);
    let mut rand_km = None;
    if let Some(km) = encode_kmer_at(&rec.seq, rpos, k, rcomp) {
        if !use_min_prob
            || !rec.is_fastq
            || kmer_passes_minprob(&rec.qual, rpos, k, min_log_prob, log_table)
        {
            rand_km = Some(km);
        }
    }
    if rand_km.is_none() {
        // Fallback probe around rpos if the random offset overlapped an N or low-Q base.
        for delta in 1..=max_start.min(16) {
            if rpos + delta <= max_start {
                if let Some(km) = encode_kmer_at(&rec.seq, rpos + delta, k, rcomp) {
                    if !use_min_prob
                        || !rec.is_fastq
                        || kmer_passes_minprob(&rec.qual, rpos + delta, k, min_log_prob, log_table)
                    {
                        rand_km = Some(km);
                        break;
                    }
                }
            }
            if rpos >= delta {
                let p = rpos - delta;
                if let Some(km) = encode_kmer_at(&rec.seq, p, k, rcomp) {
                    if !use_min_prob
                        || !rec.is_fastq
                        || kmer_passes_minprob(&rec.qual, p, k, min_log_prob, log_table)
                    {
                        rand_km = Some(km);
                        break;
                    }
                }
            }
        }
    }
    if rand_km.is_none() {
        rand_km = first;
    }

    (first, rand_km)
}

/// Runs `bbcountunique` library complexity & saturation curve analysis.
pub fn run_bbcountunique(cfg: &CountUniqueConfig) -> io::Result<CountUniqueSummary> {
    let t0 = Instant::now();
    if cfg.in1.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "bbcountunique requires in=<file>",
        ));
    }
    if !(1..=31).contains(&cfg.k) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("k must be in 1..=31, got {}", cfg.k),
        ));
    }
    let interval = cfg.interval.max(1);
    let mut fx1 = FastxReader::new(open_auto_reader(&cfg.in1)?);
    let mut prefetched: VecDeque<FastxRecord> = VecDeque::with_capacity(2);
    let mut fx2 = match &cfg.in2 {
        Some(p2) => Some(FastxReader::new(open_auto_reader(p2)?)),
        None => None,
    };

    let paired = if fx2.is_some() {
        true
    } else {
        match cfg.interleaved {
            Some(v) => v,
            None => peek_detect_interleaved(&mut fx1, &mut prefetched)?,
        }
    };

    let mut out = AutoWriter::create(&cfg.out, cfg.overwrite, cfg.ziplevel)?;
    writeln!(out, "#count\tfirst\trand\tr1_first\tr1_rand\tr2_first\tr2_rand\tpair")?;

    // Separate sets per category match BBTools CalcUniqueness bitmask isolation:
    // r1_first/r2_first track each mate independently while both_first tracks combined reads.
    let mut seen_both_first = CompactU64Set::with_capacity(65_536);
    let mut seen_both_rand = CompactU64Set::with_capacity(65_536);
    let mut seen_r1_first = CompactU64Set::with_capacity(65_536);
    let mut seen_r1_rand = CompactU64Set::with_capacity(65_536);
    let mut seen_r2_first = CompactU64Set::with_capacity(if paired { 65_536 } else { 16 });
    let mut seen_r2_rand = CompactU64Set::with_capacity(if paired { 65_536 } else { 16 });
    let mut seen_pair = CompactU64Set::with_capacity(if paired { 65_536 } else { 16 });

    let log_table = build_phred33_log_prob_table();
    let use_min_prob = cfg.min_prob > 0.0;
    let min_log_prob = if use_min_prob {
        cfg.min_prob.ln()
    } else {
        f64::NEG_INFINITY
    };

    let mut rng = Rng::from_seed(cfg.seed);
    let mut rec1 = FastxRecord::default();
    let mut rec2 = FastxRecord::default();

    let mut bin = BinCounters::default();
    let mut items_processed = 0u64;
    let mut reads_processed = 0u64;
    let mut bases_processed = 0u64;
    let mut rows: Vec<CountUniqueRow> = Vec::new();

    let emit_bin = |w: &mut AutoWriter,
                    bin: &BinCounters,
                    count: u64,
                    rows: &mut Vec<CountUniqueRow>|
     -> io::Result<()> {
        let row = bin.to_row(count);
        if cfg.count && !cfg.percent {
            writeln!(
                w,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                count,
                bin.both_first_uniq,
                bin.both_rand_uniq,
                bin.r1_first_uniq,
                bin.r1_rand_uniq,
                bin.r2_first_uniq,
                bin.r2_rand_uniq,
                bin.pair_uniq
            )?;
        } else {
            writeln!(
                w,
                "{}\t{:.3}\t{:.3}\t{:.3}\t{:.3}\t{:.3}\t{:.3}\t{:.3}",
                row.count,
                row.first_pct,
                row.rand_pct,
                row.r1_first_pct,
                row.r1_rand_pct,
                row.r2_first_pct,
                row.r2_rand_pct,
                row.pair_pct
            )?;
        }
        rows.push(row);
        Ok(())
    };

    loop {
        if let Some(limit) = cfg.max_reads {
            if items_processed >= limit {
                break;
            }
        }
        if !next_record_with_prefetch(&mut fx1, &mut prefetched, &mut rec1)? {
            if let Some(ref mut r2_reader) = fx2 {
                if r2_reader.next_record(&mut rec2)? {
                    return Err(io::Error::new(
                        io::ErrorKind::UnexpectedEof,
                        format!(
                            "paired input in1 ended before in2 at pair {}",
                            items_processed + 1
                        ),
                    ));
                }
            }
            break;
        }
        reads_processed += 1;
        bases_processed += rec1.seq.len() as u64;

        let (r1_first, r1_rand) = extract_first_and_rand_kmer(
            &rec1,
            cfg.k,
            cfg.rcomp,
            use_min_prob,
            min_log_prob,
            &log_table,
            &mut rng,
        );
        if let Some(km) = r1_first {
            bin.r1_first_tot += 1;
            if seen_r1_first.insert(km) {
                bin.r1_first_uniq += 1;
            }
            bin.both_first_tot += 1;
            if seen_both_first.insert(km) {
                bin.both_first_uniq += 1;
            }
        }
        if let Some(km) = r1_rand {
            bin.r1_rand_tot += 1;
            if seen_r1_rand.insert(km) {
                bin.r1_rand_uniq += 1;
            }
            bin.both_rand_tot += 1;
            if seen_both_rand.insert(km) {
                bin.both_rand_uniq += 1;
            }
        }

        if paired {
            let got_r2 = if let Some(ref mut r2_reader) = fx2 {
                r2_reader.next_record(&mut rec2)?
            } else {
                next_record_with_prefetch(&mut fx1, &mut prefetched, &mut rec2)?
            };
            if !got_r2 {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    format!("paired input ended unexpectedly at pair {}", items_processed + 1),
                ));
            }
            reads_processed += 1;
            bases_processed += rec2.seq.len() as u64;

            let (r2_first, r2_rand) = extract_first_and_rand_kmer(
                &rec2,
                cfg.k,
                cfg.rcomp,
                use_min_prob,
                min_log_prob,
                &log_table,
                &mut rng,
            );
            if let Some(km) = r2_first {
                bin.r2_first_tot += 1;
                if seen_r2_first.insert(km) {
                    bin.r2_first_uniq += 1;
                }
                bin.both_first_tot += 1;
                if seen_both_first.insert(km) {
                    bin.both_first_uniq += 1;
                }
            }
            if let Some(km) = r2_rand {
                bin.r2_rand_tot += 1;
                if seen_r2_rand.insert(km) {
                    bin.r2_rand_uniq += 1;
                }
                bin.both_rand_tot += 1;
                if seen_both_rand.insert(km) {
                    bin.both_rand_uniq += 1;
                }
            }
            if let (Some(k1), Some(k2)) = (r1_first, r2_first) {
                bin.pair_tot += 1;
                let pair_key = hash64(k1 ^ hash64(k2.wrapping_add(0x9e37_79b9_7f4a_7c15)));
                if seen_pair.insert(pair_key) {
                    bin.pair_uniq += 1;
                }
            }
        }

        items_processed += 1;
        if items_processed % interval == 0 {
            emit_bin(&mut out, &bin, items_processed, &mut rows)?;
            if !cfg.cumulative {
                bin.reset();
            }
        }
    }

    if items_processed > 0 && (items_processed % interval != 0) && (cfg.print_last_bin || rows.is_empty()) {
        emit_bin(&mut out, &bin, items_processed, &mut rows)?;
    }

    out.finish()?;
    Ok(CountUniqueSummary {
        reads_processed,
        pairs_processed: if paired { items_processed } else { 0 },
        bases_processed,
        rows,
        elapsed_secs: t0.elapsed().as_secs_f64(),
    })
}
