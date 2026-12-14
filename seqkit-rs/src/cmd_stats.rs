//! Multi-file and chunk-parallel FASTA/FASTQ summary statistics (`stats`).

use std::fs::File;
use std::io::{self, Read, Seek, SeekFrom, Write};
use std::path::Path;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::thread;

use crate::fastx::{FastxReader, Format, Record};
use crate::io_util::{is_gzip_file, AutoReader, AutoWriter};
use crate::seq_ops::build_byte_table;

#[derive(Clone, Debug)]
pub struct StatsArgs {
    pub files: Vec<String>,
    pub out_file: String,
    pub threads: usize,
    pub tabular: bool,
    pub basename: bool,
    pub phred_offset: u8,
    pub gap_letters: Vec<u8>,
    pub stdin_label: String,
}

impl Default for StatsArgs {
    fn default() -> Self {
        Self {
            files: Vec::new(),
            out_file: "-".to_string(),
            threads: 2,
            tabular: true,
            basename: false,
            phred_offset: 33,
            gap_letters: b"- .".to_vec(),
            stdin_label: "-".to_string(),
        }
    }
}

#[derive(Clone, Debug)]
pub struct FileStats {
    pub file: String,
    pub format: &'static str,
    pub seq_type: &'static str,
    pub num_seqs: u64,
    pub sum_len: u64,
    pub min_len: u64,
    pub avg_len: f64,
    pub max_len: u64,
    pub q1: f64,
    pub q2: f64,
    pub q3: f64,
    pub sum_gap: u64,
    pub n50: u64,
    pub n90: u64,
    pub gc_pct: f64,
    pub q20_pct: f64,
    pub q30_pct: f64,
}

#[derive(Default)]
struct Accum {
    lengths: Vec<u64>,
    sum_len: u64,
    gc_count: u64,
    gap_count: u64,
    q20_count: u64,
    q30_count: u64,
    qual_total: u64,
    saw_u: bool,
    saw_protein: bool,
    sample_checked: usize,
}

impl Accum {
    fn merge(&mut self, other: Accum) {
        self.lengths.extend_from_slice(&other.lengths);
        self.sum_len += other.sum_len;
        self.gc_count += other.gc_count;
        self.gap_count += other.gap_count;
        self.q20_count += other.q20_count;
        self.q30_count += other.q30_count;
        self.qual_total += other.qual_total;
        self.saw_u |= other.saw_u;
        self.saw_protein |= other.saw_protein;
    }

    #[inline]
    fn classify_type(&self) -> &'static str {
        if self.saw_protein {
            "Protein"
        } else if self.saw_u {
            "RNA"
        } else {
            "DNA"
        }
    }
}

/// Byte class table for fast nucleotide/gap/type scanning.
struct ByteClasses {
    is_gc: [u8; 256],
    is_gap: [u8; 256],
    is_prot_only: [u8; 256],
}

impl ByteClasses {
    fn new(gap_letters: &[u8]) -> Self {
        let mut is_gc = [0u8; 256];
        for &b in b"GCgc" {
            is_gc[b as usize] = 1;
        }
        let gap_bool = build_byte_table(gap_letters);
        let mut is_gap = [0u8; 256];
        for i in 0..256 {
            is_gap[i] = u8::from(gap_bool[i]);
        }
        let mut is_prot_only = [0u8; 256];
        for &b in b"EFILPQefilpq*" {
            is_prot_only[b as usize] = 1;
        }
        Self {
            is_gc,
            is_gap,
            is_prot_only,
        }
    }
}

/// Compute exact median of a non-empty sorted slice.
#[inline]
fn median_sorted(s: &[u64]) -> f64 {
    let n = s.len();
    if n == 0 {
        return 0.0;
    }
    if n % 2 == 1 {
        s[n / 2] as f64
    } else {
        (s[n / 2 - 1] as f64 + s[n / 2] as f64) * 0.5
    }
}

/// Compute Tukey inclusive-half quartiles (Q1, Q2, Q3) matching `seqkit stats -a`.
pub fn quartiles_sorted(sorted_asc: &[u64]) -> (f64, f64, f64) {
    let n = sorted_asc.len();
    if n == 0 {
        return (0.0, 0.0, 0.0);
    }
    if n == 1 {
        let v = sorted_asc[0] as f64;
        return (v, v, v);
    }
    let mid = n / 2;
    let q2 = median_sorted(sorted_asc);
    let (lower, upper) = if n % 2 == 0 {
        (&sorted_asc[..mid], &sorted_asc[mid..])
    } else {
        (&sorted_asc[..=mid], &sorted_asc[mid..])
    };
    (median_sorted(lower), q2, median_sorted(upper))
}

/// Compute NX statistic (e.g., N50 for pct=50, N90 for pct=90) from ascending sorted lengths.
pub fn nx_from_sorted(sorted_asc: &[u64], sum_len: u64, pct: u64) -> u64 {
    if sorted_asc.is_empty() || sum_len == 0 {
        return 0;
    }
    let threshold = (sum_len as u128) * (pct as u128);
    let mut cum: u128 = 0;
    for &len in sorted_asc.iter().rev() {
        cum += len as u128;
        if cum * 100 >= threshold {
            return len;
        }
    }
    sorted_asc[0]
}

fn finalize_stats(label: String, format: &'static str, mut acc: Accum) -> FileStats {
    let num_seqs = acc.lengths.len() as u64;
    if num_seqs == 0 {
        return FileStats {
            file: label,
            format,
            seq_type: "DNA",
            num_seqs: 0,
            sum_len: 0,
            min_len: 0,
            avg_len: 0.0,
            max_len: 0,
            q1: 0.0,
            q2: 0.0,
            q3: 0.0,
            sum_gap: 0,
            n50: 0,
            n90: 0,
            gc_pct: 0.0,
            q20_pct: 0.0,
            q30_pct: 0.0,
        };
    }

    acc.lengths.sort_unstable();
    let min_len = acc.lengths[0];
    let max_len = *acc.lengths.last().unwrap();
    let avg_len = acc.sum_len as f64 / num_seqs as f64;
    let (q1, q2, q3) = quartiles_sorted(&acc.lengths);
    let n50 = nx_from_sorted(&acc.lengths, acc.sum_len, 50);
    let n90 = nx_from_sorted(&acc.lengths, acc.sum_len, 90);
    let gc_pct = if acc.sum_len > 0 {
        100.0 * (acc.gc_count as f64) / (acc.sum_len as f64)
    } else {
        0.0
    };
    let (q20_pct, q30_pct) = if acc.qual_total > 0 {
        (
            100.0 * (acc.q20_count as f64) / (acc.qual_total as f64),
            100.0 * (acc.q30_count as f64) / (acc.qual_total as f64),
        )
    } else {
        (0.0, 0.0)
    };

    FileStats {
        file: label,
        format,
        seq_type: acc.classify_type(),
        num_seqs,
        sum_len: acc.sum_len,
        min_len,
        avg_len,
        max_len,
        q1,
        q2,
        q3,
        sum_gap: acc.gap_count,
        n50,
        n90,
        gc_pct,
        q20_pct,
        q30_pct,
    }
}

/// Find the byte offset of the first `>` starting a line at or after `approx_offset`.
fn find_next_fasta_record_start(path: &Path, approx_offset: u64, file_len: u64) -> io::Result<u64> {
    if approx_offset == 0 {
        return Ok(0);
    }
    if approx_offset >= file_len {
        return Ok(file_len);
    }
    let mut f = File::open(path)?;
    f.seek(SeekFrom::Start(approx_offset))?;
    let mut buf = vec![0u8; 64 * 1024];
    let mut offset = approx_offset;
    let mut prev_was_nl = false;
    loop {
        let n = f.read(&mut buf)?;
        if n == 0 {
            return Ok(file_len);
        }
        for i in 0..n {
            let b = buf[i];
            if prev_was_nl && b == b'>' {
                return Ok(offset + i as u64);
            }
            prev_was_nl = b == b'\n';
        }
        offset += n as u64;
    }
}

/// Scan a byte range `[start, end)` of an uncompressed FASTA file without copying sequence data.
fn scan_plain_fasta_range(
    path: &Path,
    start: u64,
    end: u64,
    cls: &ByteClasses,
) -> io::Result<Accum> {
    let mut f = File::open(path)?;
    f.seek(SeekFrom::Start(start))?;
    let mut remaining = (end - start) as usize;
    let mut buf = vec![0u8; 1024 * 1024];
    let mut acc = Accum::default();

    let mut at_line_start = true;
    let mut in_header = false;
    let mut in_record = false;
    let mut cur_len: u64 = 0;

    while remaining > 0 {
        let to_read = remaining.min(buf.len());
        let n = f.read(&mut buf[..to_read])?;
        if n == 0 {
            break;
        }
        remaining -= n;
        let data = &buf[..n];
        let mut i = 0usize;
        while i < n {
            if in_header {
                if let Some(rel) = crate::fastx::find_newline(&data[i..]) {
                    i += rel + 1;
                    in_header = false;
                    at_line_start = true;
                } else {
                    break;
                }
            } else if at_line_start {
                let b = data[i];
                if b == b'>' {
                    if in_record {
                        acc.lengths.push(cur_len);
                        acc.sum_len += cur_len;
                        cur_len = 0;
                    }
                    in_record = true;
                    in_header = true;
                    at_line_start = false;
                    i += 1;
                } else if b == b'\n' || b == b'\r' {
                    i += 1;
                    at_line_start = b == b'\n';
                } else {
                    at_line_start = false;
                }
            } else {
                let line_end = match crate::fastx::find_newline(&data[i..]) {
                    Some(rel) => i + rel,
                    None => n,
                };
                let mut seq_end = line_end;
                if seq_end > i && data[seq_end - 1] == b'\r' {
                    seq_end -= 1;
                }
                let seg = &data[i..seq_end];
                cur_len += seg.len() as u64;
                let mut gc = 0u64;
                let mut gap = 0u64;
                for &b in seg {
                    gc += cls.is_gc[b as usize] as u64;
                    gap += cls.is_gap[b as usize] as u64;
                }
                acc.gc_count += gc;
                acc.gap_count += gap;
                if acc.sample_checked < 10_000 {
                    let take = seg.len().min(10_000 - acc.sample_checked);
                    for &b in &seg[..take] {
                        if b == b'U' || b == b'u' {
                            acc.saw_u = true;
                        } else if cls.is_prot_only[b as usize] != 0 {
                            acc.saw_protein = true;
                        }
                    }
                    acc.sample_checked += take;
                }
                if line_end < n {
                    i = line_end + 1;
                    at_line_start = true;
                } else {
                    break;
                }
            }
        }
    }
    if in_record {
        acc.lengths.push(cur_len);
        acc.sum_len += cur_len;
    }
    Ok(acc)
}

/// Detect first non-whitespace byte of an uncompressed file (`b'>'` for FASTA, `b'@'` for FASTQ).
fn peek_plain_first_byte(path: &Path) -> io::Result<Option<u8>> {
    let mut f = File::open(path)?;
    let mut buf = [0u8; 4096];
    let n = f.read(&mut buf)?;
    for &b in &buf[..n] {
        if b != b'\r' && b != b'\n' && b != b' ' && b != b'\t' {
            return Ok(Some(b));
        }
    }
    Ok(None)
}

pub fn compute_file_stats(path_str: &str, args: &StatsArgs, chunk_threads: usize) -> io::Result<FileStats> {
    let cls = ByteClasses::new(&args.gap_letters);
    let label = if path_str == "-" {
        args.stdin_label.clone()
    } else if args.basename {
        Path::new(path_str)
            .file_name()
            .map(|s| s.to_string_lossy().into_owned())
            .unwrap_or_else(|| path_str.to_string())
    } else {
        path_str.to_string()
    };

    // Fast path: plain uncompressed FASTA uses zero-copy scanning and optional intra-file chunk parallelism.
    if path_str != "-" {
        let p = Path::new(path_str);
        if !is_gzip_file(p)? {
            let file_len = std::fs::metadata(p)?.len();
            if peek_plain_first_byte(p)? == Some(b'>') {
                let n_chunks = if file_len >= 2 * 1024 * 1024 && chunk_threads > 1 {
                    chunk_threads
                } else {
                    1
                };
                if n_chunks == 1 {
                    let acc = scan_plain_fasta_range(p, 0, file_len, &cls)?;
                    return Ok(finalize_stats(label, "FASTA", acc));
                }
                let mut bounds = Vec::with_capacity(n_chunks + 1);
                bounds.push(0u64);
                for c in 1..n_chunks {
                    let approx = (file_len * c as u64) / n_chunks as u64;
                    let aligned = find_next_fasta_record_start(p, approx, file_len)?;
                    if aligned > *bounds.last().unwrap() && aligned < file_len {
                        bounds.push(aligned);
                    }
                }
                bounds.push(file_len);

                let partials: Vec<io::Result<Accum>> = thread::scope(|s| {
                    let mut handles = Vec::with_capacity(bounds.len() - 1);
                    for win in bounds.windows(2) {
                        let (st, en) = (win[0], win[1]);
                        let cls_ref = &cls;
                        handles.push(s.spawn(move || scan_plain_fasta_range(p, st, en, cls_ref)));
                    }
                    handles.into_iter().map(|h| h.join().unwrap()).collect()
                });
                let mut merged = Accum::default();
                for res in partials {
                    merged.merge(res?);
                }
                return Ok(finalize_stats(label, "FASTA", merged));
            }
        }
    }

    // Streaming path for FASTQ, gzip, and stdin.
    let reader = AutoReader::open(path_str)?;
    let mut fx = FastxReader::new(reader);
    let mut rec = Record::default();
    let mut acc = Accum::default();
    let q20_thresh = args.phred_offset.saturating_add(20);
    let q30_thresh = args.phred_offset.saturating_add(30);

    while fx.next_record(&mut rec)? {
        let len = rec.seq.len() as u64;
        acc.lengths.push(len);
        acc.sum_len += len;
        let mut gc = 0u64;
        let mut gap = 0u64;
        for &b in &rec.seq {
            gc += cls.is_gc[b as usize] as u64;
            gap += cls.is_gap[b as usize] as u64;
        }
        acc.gc_count += gc;
        acc.gap_count += gap;
        if acc.sample_checked < 10_000 {
            let take = rec.seq.len().min(10_000 - acc.sample_checked);
            for &b in &rec.seq[..take] {
                if b == b'U' || b == b'u' {
                    acc.saw_u = true;
                } else if cls.is_prot_only[b as usize] != 0 {
                    acc.saw_protein = true;
                }
            }
            acc.sample_checked += take;
        }
        if rec.is_fastq {
            acc.qual_total += rec.qual.len() as u64;
            let mut q20 = 0u64;
            let mut q30 = 0u64;
            for &q in &rec.qual {
                if q >= q20_thresh {
                    q20 += 1;
                    if q >= q30_thresh {
                        q30 += 1;
                    }
                }
            }
            acc.q20_count += q20;
            acc.q30_count += q30;
        }
    }

    let fmt = match fx.format() {
        Format::Fasta => "FASTA",
        Format::Fastq => "FASTQ",
        Format::Unknown => "FASTA",
    };
    Ok(finalize_stats(label, fmt, acc))
}

pub fn run_stats(args: &StatsArgs) -> io::Result<()> {
    let inputs: Vec<String> = if args.files.is_empty() {
        vec!["-".to_string()]
    } else {
        args.files.clone()
    };

    let threads = args.threads.max(1);
    let results: Vec<FileStats> = if inputs.len() == 1 {
        vec![compute_file_stats(&inputs[0], args, threads)?]
    } else {
        let workers = threads.min(inputs.len());
        let next_idx = AtomicUsize::new(0);
        let slots: Vec<std::sync::Mutex<Option<io::Result<FileStats>>>> = (0..inputs.len())
            .map(|_| std::sync::Mutex::new(None))
            .collect();
        let chunk_threads = (threads / workers).max(1);

        thread::scope(|s| {
            for _ in 0..workers {
                let inputs_ref = &inputs;
                let next_ref = &next_idx;
                let slots_ref = &slots;
                s.spawn(move || loop {
                    let i = next_ref.fetch_add(1, Ordering::Relaxed);
                    if i >= inputs_ref.len() {
                        break;
                    }
                    let res = compute_file_stats(&inputs_ref[i], args, chunk_threads);
                    *slots_ref[i].lock().unwrap() = Some(res);
                });
            }
        });

        let mut out = Vec::with_capacity(inputs.len());
        for slot in slots {
            out.push(slot.into_inner().unwrap().unwrap()?);
        }
        out
    };

    let mut out = AutoWriter::create(&args.out_file)?;
    writeln!(
        out,
        "file\tformat\ttype\tnum_seqs\tsum_len\tmin_len\tavg_len\tmax_len\tQ1\tQ2\tQ3\tsum_gap\tN50\tN90\tGC(%)\tQ20(%)\tQ30(%)"
    )?;
    for st in &results {
        writeln!(
            out,
            "{}\t{}\t{}\t{}\t{}\t{}\t{:.1}\t{}\t{:.1}\t{:.1}\t{:.1}\t{}\t{}\t{}\t{:.2}\t{:.2}\t{:.2}",
            st.file,
            st.format,
            st.seq_type,
            st.num_seqs,
            st.sum_len,
            st.min_len,
            st.avg_len,
            st.max_len,
            st.q1,
            st.q2,
            st.q3,
            st.sum_gap,
            st.n50,
            st.n90,
            st.gc_pct,
            st.q20_pct,
            st.q30_pct,
        )?;
    }
    out.finish()
}
