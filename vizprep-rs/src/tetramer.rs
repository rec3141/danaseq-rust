//! `tetramer`: multi-threaded streaming canonical 4-mer (136) / 5-mer (512)
//! frequency extractor (`nanopore_live/modules/tetramer.nf`) with exact CLR,
//! deterministic PCA-2D, and Barnes-Hut 2D t-SNE projection.

use std::cmp::Ordering;
use std::collections::HashMap;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::thread;
use std::time::Instant;

use crate::io::{
    open_reader, open_writer, trim_line_end, validate_non_aliasing_outputs, write_json_file,
    OutputWriter,
};
use crate::json::{JsonBuf, SplitMix64};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ProjectionMode {
    None,
    Pca,
    Tsne,
}

impl ProjectionMode {
    pub fn as_str(&self) -> &'static str {
        match self {
            ProjectionMode::None => "none",
            ProjectionMode::Pca => "pca",
            ProjectionMode::Tsne => "tsne",
        }
    }
}

#[derive(Clone, Debug)]
pub struct TetramerConfig {
    pub fasta: PathBuf,
    pub k: usize,
    pub min_len: usize,
    pub max_len: usize,
    pub mask_ambig: usize,
    pub output_lrn: Option<PathBuf>,
    pub header: bool,
    pub lengths_out: Option<PathBuf>,
    pub project: ProjectionMode,
    pub coords_tsv: Option<PathBuf>,
    pub coords_json: Option<PathBuf>,
    pub gzip: bool,
    pub seed: u64,
    pub perplexity: f64,
    pub tsne_iters: usize,
    pub theta: f64,
    pub threads: usize,
}

pub fn print_tetramer_help() {
    eprintln!(
        "Usage: vizprep-rs tetramer -f <FASTA> [OPTIONS]\n\
         \n\
         Streams canonical RC-collapsed 4-mer (136) or 5-mer (512) frequencies\n\
         and optionally computes CLR + PCA-2D or Barnes-Hut 2D t-SNE coordinates.\n\
         \n\
         Options:\n\
           -f, --fasta <FILE>          Input FASTA (.fa/.fasta, plain or .gz) (required)\n\
           -k, --kmer <4|5>            K-mer size: 4 (136 canonical) or 5 (512 canonical) [4]\n\
           -min, --min-len <N>         Minimum contig/read length [1000]\n\
           -max, --max-len <N>         Window size for splitting (>=2*max splits) [10000000]\n\
               --mask-ambig <N>        Mask spans <N between ambiguous bases (0 disables) [50]\n\
           -o, --output <FILE>         Write .lrn / TSV frequency table (supports .gz)\n\
               --header                Include seqid + canonical k-mer header in -o output\n\
               --lengths <FILE>        Write <id>\\t<len> table (tetramer.nf compatible)\n\
               --project <none|pca|tsne> 2D projection mode [none, or pca if --coords-* set]\n\
               --coords-tsv <FILE>     Write 2D coordinates TSV (id, length, gc_pct, x, y)\n\
               --coords-json <FILE>    Write 2D coordinates JSON for live visualization\n\
               --gzip                  Also write .json.gz sidecar for --coords-json\n\
               --seed <U64>            Deterministic PRNG seed [42]\n\
               --perplexity <F64>      t-SNE perplexity [30.0]\n\
               --tsne-iters <N>        t-SNE optimization iterations [250]\n\
               --theta <F64>           Barnes-Hut Quadtree opening angle [0.5]\n\
           -t, --threads <N>           Worker threads [2]\n\
           -h, --help                  Show this help"
    );
}

pub fn parse_tetramer_args(args: &[String]) -> Result<TetramerConfig, String> {
    let mut fasta: Option<PathBuf> = None;
    let mut k: usize = 4;
    let mut min_len: usize = 1000;
    let mut max_len: usize = 10_000_000;
    let mut mask_ambig: usize = 50;
    let mut output_lrn: Option<PathBuf> = None;
    let mut header = false;
    let mut lengths_out: Option<PathBuf> = None;
    let mut project_opt: Option<ProjectionMode> = None;
    let mut coords_tsv: Option<PathBuf> = None;
    let mut coords_json: Option<PathBuf> = None;
    let mut gzip = false;
    let mut seed: u64 = 42;
    let mut perplexity: f64 = 30.0;
    let mut tsne_iters: usize = 250;
    let mut theta: f64 = 0.5;
    let mut threads: usize = 2;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => {
                print_tetramer_help();
                std::process::exit(0);
            }
            "-f" | "--fasta" => {
                i += 1;
                fasta = Some(PathBuf::from(req_arg(args, i, "--fasta")?));
            }
            "-k" | "--kmer" => {
                i += 1;
                k = req_arg(args, i, "--kmer")?
                    .parse()
                    .map_err(|_| "invalid --kmer".to_string())?;
                if k != 4 && k != 5 {
                    return Err(format!("--kmer must be 4 or 5, got {k}"));
                }
            }
            "-min" | "--min-len" => {
                i += 1;
                min_len = req_arg(args, i, "--min-len")?
                    .parse()
                    .map_err(|_| "invalid --min-len".to_string())?;
            }
            "-max" | "--max-len" => {
                i += 1;
                max_len = req_arg(args, i, "--max-len")?
                    .parse()
                    .map_err(|_| "invalid --max-len".to_string())?;
            }
            "--mask-ambig" => {
                i += 1;
                mask_ambig = req_arg(args, i, "--mask-ambig")?
                    .parse()
                    .map_err(|_| "invalid --mask-ambig".to_string())?;
            }
            "-o" | "--output" => {
                i += 1;
                output_lrn = Some(PathBuf::from(req_arg(args, i, "--output")?));
            }
            "--header" => header = true,
            "--lengths" => {
                i += 1;
                lengths_out = Some(PathBuf::from(req_arg(args, i, "--lengths")?));
            }
            "--project" => {
                i += 1;
                project_opt = Some(match req_arg(args, i, "--project")? {
                    "none" => ProjectionMode::None,
                    "pca" => ProjectionMode::Pca,
                    "tsne" => ProjectionMode::Tsne,
                    other => return Err(format!("invalid --project '{other}' (expected none|pca|tsne)")),
                });
            }
            "--coords-tsv" => {
                i += 1;
                coords_tsv = Some(PathBuf::from(req_arg(args, i, "--coords-tsv")?));
            }
            "--coords-json" => {
                i += 1;
                coords_json = Some(PathBuf::from(req_arg(args, i, "--coords-json")?));
            }
            "--gzip" => gzip = true,
            "--seed" => {
                i += 1;
                seed = req_arg(args, i, "--seed")?
                    .parse()
                    .map_err(|_| "invalid --seed".to_string())?;
            }
            "--perplexity" => {
                i += 1;
                perplexity = req_arg(args, i, "--perplexity")?
                    .parse()
                    .map_err(|_| "invalid --perplexity".to_string())?;
            }
            "--tsne-iters" => {
                i += 1;
                tsne_iters = req_arg(args, i, "--tsne-iters")?
                    .parse()
                    .map_err(|_| "invalid --tsne-iters".to_string())?;
            }
            "--theta" => {
                i += 1;
                theta = req_arg(args, i, "--theta")?
                    .parse()
                    .map_err(|_| "invalid --theta".to_string())?;
            }
            "-t" | "--threads" => {
                i += 1;
                threads = req_arg(args, i, "--threads")?
                    .parse::<usize>()
                    .map_err(|_| "invalid --threads".to_string())?
                    .max(1);
            }
            other => return Err(format!("unknown tetramer option: {other}")),
        }
        i += 1;
    }

    let project = match project_opt {
        Some(p) => p,
        None => {
            if coords_tsv.is_some() || coords_json.is_some() {
                ProjectionMode::Pca
            } else {
                ProjectionMode::None
            }
        }
    };

    Ok(TetramerConfig {
        fasta: fasta.ok_or_else(|| "-f/--fasta is required".to_string())?,
        k,
        min_len,
        max_len,
        mask_ambig,
        output_lrn,
        header,
        lengths_out,
        project,
        coords_tsv,
        coords_json,
        gzip,
        seed,
        perplexity,
        tsne_iters,
        theta,
        threads,
    })
}

fn req_arg<'a>(args: &'a [String], idx: usize, flag: &str) -> Result<&'a str, String> {
    args.get(idx)
        .map(|s| s.as_str())
        .ok_or_else(|| format!("missing value for {flag}"))
}

/// Canonical reverse-complement-collapsed k-mer lookup table.
pub struct CanonicalTable {
    pub k: usize,
    pub mask: usize,
    pub n_canonical: usize,
    pub map: Vec<u16>,
    pub names: Vec<String>,
}

impl CanonicalTable {
    /// Builds canonical table in exact lexicographical order (`A=0,C=1,G=2,T=3`),
    /// matching `tetramer_freqs.c` and `db_integration.nf: TETRA_COLS` for `k=4`.
    pub fn build(k: usize) -> Self {
        let total = 1usize << (2 * k);
        let mask = total - 1;
        let mut map = vec![u16::MAX; total];
        let mut names = Vec::new();
        let bases = [b'A', b'C', b'G', b'T'];

        for idx in 0..total {
            if map[idx] != u16::MAX {
                continue;
            }
            let rc = kmer_revcomp(idx, k);
            let cid = names.len() as u16;
            map[idx] = cid;
            map[rc] = cid;
            let mut s = vec![0u8; k];
            let mut tmp = idx;
            for pos in (0..k).rev() {
                s[pos] = bases[tmp & 3];
                tmp >>= 2;
            }
            names.push(String::from_utf8(s).unwrap());
        }

        Self {
            k,
            mask,
            n_canonical: names.len(),
            map,
            names,
        }
    }
}

#[inline]
fn kmer_revcomp(mut idx: usize, k: usize) -> usize {
    let mut rc = 0usize;
    for _ in 0..k {
        rc = (rc << 2) | (3 - (idx & 3));
        idx >>= 2;
    }
    rc
}

const BASE_LUT: [i8; 256] = {
    let mut lut = [-1i8; 256];
    lut[b'A' as usize] = 0;
    lut[b'a' as usize] = 0;
    lut[b'C' as usize] = 1;
    lut[b'c' as usize] = 1;
    lut[b'G' as usize] = 2;
    lut[b'g' as usize] = 2;
    lut[b'T' as usize] = 3;
    lut[b't' as usize] = 3;
    lut
};

/// Masks short regions (`< min_region`) between ambiguous bases with `N`.
fn mask_ambiguous(seq: &mut [u8], min_region: usize) {
    if min_region == 0 || seq.is_empty() {
        return;
    }
    // Fast path: check if any ambiguous base exists before allocating.
    let has_ambig = seq.iter().any(|&b| BASE_LUT[b as usize] < 0);
    if !has_ambig {
        return;
    }
    let len = seq.len();
    let mut ambig = Vec::with_capacity(64);
    ambig.push(0usize);
    for (i, &b) in seq.iter().enumerate().skip(1) {
        if BASE_LUT[b as usize] < 0 {
            ambig.push(i);
        }
    }
    ambig.push(len);
    for w in ambig.windows(2) {
        let span = w[1] - w[0] + 1;
        if span < min_region {
            for b in &mut seq[w[0]..w[1]] {
                *b = b'N';
            }
        }
    }
}

/// Counts canonical k-mers, returns `(counts, total_kmers, gc_pct)`.
pub fn count_canonical_kmers(seq: &[u8], table: &CanonicalTable) -> (Vec<u32>, u64, f64) {
    let mut counts = vec![0u32; table.n_canonical];
    let mut total = 0u64;
    let mut gc = 0u64;
    let mut acgt = 0u64;
    let mut val = 0usize;
    let mut valid = 0usize;
    let k = table.k;
    let mask = table.mask;

    for &byte in seq {
        let b = BASE_LUT[byte as usize];
        if b < 0 {
            valid = 0;
            val = 0;
            continue;
        }
        acgt += 1;
        if b == 1 || b == 2 {
            gc += 1;
        }
        val = ((val << 2) | (b as usize)) & mask;
        valid += 1;
        if valid >= k {
            counts[table.map[val] as usize] += 1;
            total += 1;
        }
    }
    let gc_pct = if acgt > 0 {
        (gc as f64) * 100.0 / (acgt as f64)
    } else {
        0.0
    };
    (counts, total, gc_pct)
}

/// Computes exact Aitchison CLR (`ln(count + 1) - mean(ln(count + 1))`).
pub fn counts_to_clr(counts: &[u32]) -> Vec<f32> {
    let d = counts.len();
    let mut logs = Vec::with_capacity(d);
    let mut sum = 0.0f64;
    for &c in counts {
        let lv = ((c as f64) + 1.0).ln();
        sum += lv;
        logs.push(lv);
    }
    let mean = sum / (d as f64);
    logs.into_iter().map(|v| (v - mean) as f32).collect()
}

/// Splits sequence into windows matching `tetramer_freqs.c`.
fn split_windows(id: &str, len: usize, max_len: usize) -> Vec<(String, usize, usize)> {
    if max_len == 0 || len < 2 * max_len {
        return vec![(id.to_string(), 0, len)];
    }
    let mut spans: Vec<(usize, usize)> = Vec::new();
    let mut pos = 0usize;
    while pos < len {
        let flen = (pos + max_len).min(len) - pos;
        spans.push((pos, flen));
        pos += max_len;
    }
    if spans.len() > 1 && spans.last().unwrap().1 < max_len {
        let tail = spans.pop().unwrap().1;
        spans.last_mut().unwrap().1 += tail;
    }
    if spans.len() == 1 {
        vec![(id.to_string(), spans[0].0, spans[0].1)]
    } else {
        spans
            .into_iter()
            .enumerate()
            .map(|(i, (s, l))| (format!("{id}_{}", i + 1), s, l))
            .collect()
    }
}

struct WindowResult {
    id: String,
    length: usize,
    gc_pct: f64,
    freqs: Option<Vec<f64>>,
    clr: Option<Vec<f32>>,
}

fn process_batch(
    batch: Vec<(String, Vec<u8>)>,
    table: &CanonicalTable,
    max_len: usize,
    mask_ambig_span: usize,
    need_freqs: bool,
    need_clr: bool,
    threads: usize,
) -> Vec<WindowResult> {
    let n = batch.len();
    if n == 0 {
        return Vec::new();
    }
    let workers = threads.min(n).max(1);
    if workers == 1 {
        return process_slice(&batch, table, max_len, mask_ambig_span, need_freqs, need_clr);
    }
    let chunk = (n + workers - 1) / workers;
    let mut parts: Vec<Vec<WindowResult>> = thread::scope(|s| {
        let mut handles = Vec::with_capacity(workers);
        for slice in batch.chunks(chunk) {
            handles.push(s.spawn(move || {
                process_slice(slice, table, max_len, mask_ambig_span, need_freqs, need_clr)
            }));
        }
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });
    let total_out: usize = parts.iter().map(|p| p.len()).sum();
    let mut merged = Vec::with_capacity(total_out);
    for p in parts.drain(..) {
        merged.extend(p);
    }
    merged
}

fn process_slice(
    slice: &[(String, Vec<u8>)],
    table: &CanonicalTable,
    max_len: usize,
    mask_ambig_span: usize,
    need_freqs: bool,
    need_clr: bool,
) -> Vec<WindowResult> {
    let mut out = Vec::with_capacity(slice.len());
    let mut scratch = Vec::new();
    for (id, seq) in slice {
        let seq_ref: &[u8] = if mask_ambig_span > 0 && seq.iter().any(|&b| BASE_LUT[b as usize] < 0)
        {
            scratch.clear();
            scratch.extend_from_slice(seq);
            mask_ambiguous(&mut scratch, mask_ambig_span);
            &scratch
        } else {
            seq.as_slice()
        };
        let wins = split_windows(id, seq_ref.len(), max_len);
        for (wid, start, flen) in wins {
            let sub = &seq_ref[start..start + flen];
            let (counts, total, gc_pct) = count_canonical_kmers(sub, table);
            let freqs = if need_freqs {
                let inv = if total > 0 { 1.0 / (total as f64) } else { 0.0 };
                Some(counts.iter().map(|&c| (c as f64) * inv).collect())
            } else {
                None
            };
            let clr = if need_clr {
                Some(counts_to_clr(&counts))
            } else {
                None
            };
            out.push(WindowResult {
                id: wid,
                length: flen,
                gc_pct,
                freqs,
                clr,
            });
        }
    }
    out
}

/// Computes exact top-`n_components` PCA on row-major `N x D` matrix (`clr_flat`).
/// Returns `(scores [N * n_components], eigenvalues, variance_explained_ratios)`.
pub fn compute_pca(
    clr_flat: &[f32],
    n: usize,
    d: usize,
    n_components: usize,
    seed: u64,
    threads: usize,
) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
    let m = n_components.min(d).min(n.saturating_sub(1).max(1));
    if n == 0 || d == 0 || m == 0 {
        return (Vec::new(), Vec::new(), Vec::new());
    }

    // 1. Compute column means.
    let mut mean = vec![0.0f64; d];
    for row in clr_flat.chunks_exact(d) {
        for (j, &v) in row.iter().enumerate() {
            mean[j] += v as f64;
        }
    }
    let inv_n = 1.0 / (n as f64);
    for v in &mut mean {
        *v *= inv_n;
    }

    // 2. Compute exact symmetric D x D covariance matrix C = (1/N) X_c^T X_c in parallel.
    // Transpose centered rows into column-major layout so each output entry `C[i, j]` sums over
    // `0..n` in the exact same order regardless of thread count, guaranteeing bitwise determinism.
    let mut cols = vec![0.0f64; d * n];
    for (r, row) in clr_flat.chunks_exact(d).enumerate() {
        for j in 0..d {
            cols[j * n + r] = (row[j] as f64) - mean[j];
        }
    }

    let workers = threads.min(d).max(1);
    let next_i = std::sync::atomic::AtomicUsize::new(0);
    let row_parts: Vec<Vec<(usize, Vec<f64>)>> = thread::scope(|s| {
        let mut handles = Vec::with_capacity(workers);
        for _ in 0..workers {
            let cols_ref = &cols;
            let next_ref = &next_i;
            handles.push(s.spawn(move || {
                let mut my_rows = Vec::new();
                loop {
                    let i = next_ref.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                    if i >= d {
                        break;
                    }
                    let ci = &cols_ref[i * n..(i + 1) * n];
                    let mut upper = Vec::with_capacity(d - i);
                    for j in i..d {
                        let cj = &cols_ref[j * n..(j + 1) * n];
                        upper.push(dot(ci, cj) * inv_n);
                    }
                    my_rows.push((i, upper));
                }
                my_rows
            }));
        }
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });

    let mut cov = vec![0.0f64; d * d];
    for batch in row_parts {
        for (i, upper) in batch {
            for (off, &v) in upper.iter().enumerate() {
                let j = i + off;
                cov[i * d + j] = v;
                cov[j * d + i] = v;
            }
        }
    }

    let mut trace = 0.0f64;
    for i in 0..d {
        trace += cov[i * d + i].max(0.0);
    }

    // 3. Deterministic deflated power iteration with Gram-Schmidt re-orthogonalization.
    let mut rng = SplitMix64::new(seed ^ 0x517c_c1b7_2722_0a95);
    let mut residual = cov;
    let mut eigvecs: Vec<Vec<f64>> = Vec::with_capacity(m);
    let mut eigvals: Vec<f64> = Vec::with_capacity(m);

    for _comp in 0..m {
        let mut v: Vec<f64> = (0..d).map(|_| rng.next_normal()).collect();
        orthogonalize(&mut v, &eigvecs);
        normalize(&mut v);

        let mut next = vec![0.0f64; d];
        let mut lambda = 0.0f64;
        for _iter in 0..300 {
            matvec(&residual, &v, &mut next, d);
            orthogonalize(&mut next, &eigvecs);
            let norm = l2_norm(&next);
            if norm < 1e-15 {
                lambda = 0.0;
                break;
            }
            let inv_norm = 1.0 / norm;
            let mut diff = 0.0f64;
            for j in 0..d {
                let nv = next[j] * inv_norm;
                let dd = nv - v[j];
                diff += dd * dd;
                v[j] = nv;
            }
            // Rayleigh quotient
            lambda = dot(&v, &next);
            if diff < 1e-20 {
                break;
            }
        }

        // Canonical deterministic sign convention: largest-magnitude entry is positive.
        if let Some((max_i, _)) = v
            .iter()
            .enumerate()
            .max_by(|a, b| a.1.abs().partial_cmp(&b.1.abs()).unwrap_or(Ordering::Equal))
        {
            if v[max_i] < 0.0 {
                for x in &mut v {
                    *x = -*x;
                }
            }
        }

        let lam = lambda.max(0.0);
        // Deflate: residual -= lam * v * v^T
        for i in 0..d {
            let lvi = lam * v[i];
            let row = &mut residual[i * d..i * d + d];
            for j in 0..d {
                row[j] -= lvi * v[j];
            }
        }
        eigvals.push(lam);
        eigvecs.push(v);
    }

    // 4. Project centered points onto top m eigenvectors in parallel.
    let proj_workers = threads.min(n).max(1);
    let chunk_rows = (n + proj_workers - 1) / proj_workers;
    let scores: Vec<f64> = thread::scope(|s| {
        let mut handles = Vec::with_capacity(proj_workers);
        for t in 0..proj_workers {
            let r0 = t * chunk_rows;
            let r1 = ((t + 1) * chunk_rows).min(n);
            if r0 >= r1 {
                continue;
            }
            let sub = &clr_flat[r0 * d..r1 * d];
            let mean_ref = &mean;
            let ev_ref = &eigvecs;
            handles.push(s.spawn(move || {
                let mut out = vec![0.0f64; (r1 - r0) * m];
                for (ri, row) in sub.chunks_exact(d).enumerate() {
                    for (ci, ev) in ev_ref.iter().enumerate() {
                        let mut acc = 0.0f64;
                        for j in 0..d {
                            acc += ((row[j] as f64) - mean_ref[j]) * ev[j];
                        }
                        out[ri * m + ci] = acc;
                    }
                }
                out
            }));
        }
        let mut all = Vec::with_capacity(n * m);
        for h in handles {
            all.extend(h.join().unwrap());
        }
        all
    });

    let var_ratio: Vec<f64> = if trace > 0.0 {
        eigvals.iter().map(|&l| (l / trace).clamp(0.0, 1.0)).collect()
    } else {
        vec![0.0; m]
    };

    (scores, eigvals, var_ratio)
}

#[inline]
fn matvec(a: &[f64], x: &[f64], y: &mut [f64], d: usize) {
    for i in 0..d {
        let row = &a[i * d..i * d + d];
        let mut sum = 0.0f64;
        for j in 0..d {
            sum += row[j] * x[j];
        }
        y[i] = sum;
    }
}

#[inline]
fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b.iter()).map(|(&x, &y)| x * y).sum()
}

#[inline]
fn l2_norm(a: &[f64]) -> f64 {
    dot(a, a).sqrt()
}

fn normalize(a: &mut [f64]) {
    let n = l2_norm(a);
    if n > 1e-15 {
        let inv = 1.0 / n;
        for x in a.iter_mut() {
            *x *= inv;
        }
    }
}

fn orthogonalize(v: &mut [f64], basis: &[Vec<f64>]) {
    for b in basis {
        let proj = dot(v, b);
        for (vi, &bi) in v.iter_mut().zip(b.iter()) {
            *vi -= proj * bi;
        }
    }
}

// ---------------------------------------------------------------------------
// Fast deterministic Barnes-Hut 2D t-SNE
// ---------------------------------------------------------------------------

#[inline]
fn sq_dist(a: &[f64], b: &[f64]) -> f64 {
    let mut s = 0.0f64;
    for (&x, &y) in a.iter().zip(b.iter()) {
        let d = x - y;
        s += d * d;
    }
    s
}

/// Builds deterministic Random Projection forest leaves to generate candidate neighbors.
fn build_rp_candidates(
    x: &[f64],
    n: usize,
    d: usize,
    k: usize,
    seed: u64,
) -> Vec<Vec<usize>> {
    let n_trees = 6usize;
    let leaf_max = (k * 4).max(96).min(n);
    let mut rng = SplitMix64::new(seed ^ 0xa5a5_5a5a_dead_beef);
    let mut cands: Vec<Vec<usize>> = (0..n).map(|_| Vec::with_capacity(k * 6)).collect();

    for _tree in 0..n_trees {
        let mut leaves: Vec<Vec<usize>> = Vec::new();
        let all: Vec<usize> = (0..n).collect();
        let mut stack: Vec<(Vec<usize>, usize)> = vec![(all, 0)];
        while let Some((mut indices, depth)) = stack.pop() {
            if indices.len() <= leaf_max || depth >= 18 {
                leaves.push(indices);
                continue;
            }
            // Random hyperplane direction
            let dir: Vec<f64> = (0..d).map(|_| rng.next_normal()).collect();
            let mut projs: Vec<(f64, usize)> = indices
                .iter()
                .map(|&idx| {
                    let row = &x[idx * d..idx * d + d];
                    (dot(row, &dir), idx)
                })
                .collect();
            let mid = projs.len() / 2;
            projs.select_nth_unstable_by(mid, |a, b| {
                a.0.partial_cmp(&b.0).unwrap_or(Ordering::Equal)
            });
            let right: Vec<usize> = projs[mid..].iter().map(|&(_, idx)| idx).collect();
            indices.clear();
            indices.extend(projs[..mid].iter().map(|&(_, idx)| idx));
            stack.push((indices, depth + 1));
            stack.push((right, depth + 1));
        }

        for leaf in leaves {
            for &i in &leaf {
                let ci = &mut cands[i];
                for &j in &leaf {
                    if j != i {
                        ci.push(j);
                    }
                }
            }
        }
    }
    cands
}

/// Computes symmetric sparse affinities `P_ij` via KNN + perplexity binary search.
fn compute_affinities(
    x: &[f64],
    n: usize,
    d: usize,
    perplexity: f64,
    seed: u64,
    threads: usize,
) -> Vec<Vec<(usize, f64)>> {
    let k = ((perplexity * 3.0).ceil() as usize).clamp(5, n.saturating_sub(1).max(1));
    let target_h = perplexity.min((n.saturating_sub(1)) as f64 / 3.0).max(2.0).ln();

    let use_approx = n > 1500;
    let approx_cands = if use_approx {
        Some(build_rp_candidates(x, n, d, k, seed))
    } else {
        None
    };

    let workers = threads.min(n).max(1);
    let chunk = (n + workers - 1) / workers;
    let directed: Vec<Vec<(usize, f64)>> = thread::scope(|s| {
        let mut handles = Vec::with_capacity(workers);
        for t in 0..workers {
            let r0 = t * chunk;
            let r1 = ((t + 1) * chunk).min(n);
            if r0 >= r1 {
                continue;
            }
            let ac_ref = approx_cands.as_deref();
            handles.push(s.spawn(move || {
                let mut rows = Vec::with_capacity(r1 - r0);
                let mut dists: Vec<(f64, usize)> = Vec::new();
                for i in r0..r1 {
                    let xi = &x[i * d..i * d + d];
                    dists.clear();
                    if let Some(cands) = ac_ref {
                        let mut uniq = cands[i].clone();
                        uniq.sort_unstable();
                        uniq.dedup();
                        for j in uniq {
                            dists.push((sq_dist(xi, &x[j * d..j * d + d]), j));
                        }
                    } else {
                        for j in 0..n {
                            if j != i {
                                dists.push((sq_dist(xi, &x[j * d..j * d + d]), j));
                            }
                        }
                    }
                    if dists.len() > k {
                        dists.select_nth_unstable_by(k, |a, b| {
                            a.0.partial_cmp(&b.0).unwrap_or(Ordering::Equal)
                        });
                        dists.truncate(k);
                    }
                    dists.sort_unstable_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(Ordering::Equal));

                    // Binary search precision beta = 1/(2*sigma^2) for target entropy.
                    let mut beta = 1.0f64;
                    let mut beta_min = f64::NEG_INFINITY;
                    let mut beta_max = f64::INFINITY;
                    let mut probs = vec![0.0f64; dists.len()];
                    for _ in 0..40 {
                        let d_min = dists.first().map(|x| x.0).unwrap_or(0.0);
                        let mut sum_p = 0.0f64;
                        let mut sum_dp = 0.0f64;
                        for (idx, &(dist, _)) in dists.iter().enumerate() {
                            let p = (-beta * (dist - d_min)).exp();
                            probs[idx] = p;
                            sum_p += p;
                            sum_dp += (dist - d_min) * p;
                        }
                        if sum_p <= 1e-30 {
                            beta *= 0.5;
                            continue;
                        }
                        let h = sum_p.ln() + beta * (sum_dp / sum_p);
                        let diff = h - target_h;
                        if diff.abs() < 1e-4 {
                            break;
                        }
                        if diff > 0.0 {
                            beta_min = beta;
                            beta = if beta_max.is_infinite() {
                                beta * 2.0
                            } else {
                                0.5 * (beta + beta_max)
                            };
                        } else {
                            beta_max = beta;
                            beta = if beta_min.is_infinite() {
                                beta * 0.5
                            } else {
                                0.5 * (beta + beta_min)
                            };
                        }
                    }
                    let sum_p: f64 = probs.iter().sum();
                    let inv = if sum_p > 0.0 { 1.0 / sum_p } else { 0.0 };
                    let row: Vec<(usize, f64)> = dists
                        .iter()
                        .zip(probs.iter())
                        .map(|(&(_, j), &p)| (j, p * inv))
                        .collect();
                    rows.push(row);
                }
                rows
            }));
        }
        let mut all = Vec::with_capacity(n);
        for h in handles {
            all.extend(h.join().unwrap());
        }
        all
    });

    // Symmetrize: P_ij = (P_{j|i} + P_{i|j}) / (2N)
    let mut sym_maps: Vec<HashMap<usize, f64>> = (0..n).map(|_| HashMap::new()).collect();
    let denom = 2.0 * (n as f64);
    for (i, nbrs) in directed.into_iter().enumerate() {
        for (j, p) in nbrs {
            let v = (p / denom).max(1e-12);
            *sym_maps[i].entry(j).or_insert(0.0) += v;
            *sym_maps[j].entry(i).or_insert(0.0) += v;
        }
    }
    sym_maps
        .into_iter()
        .map(|m| {
            let mut v: Vec<(usize, f64)> = m.into_iter().collect();
            v.sort_unstable_by_key(|&(j, _)| j);
            v
        })
        .collect()
}

/// 2D Barnes-Hut Quadtree node for O(N log N) t-SNE repulsive forces.
struct QuadNode {
    cx: f64,
    cy: f64,
    half: f64,
    mass: f64,
    com_x: f64,
    com_y: f64,
    children: [u32; 4], // 0 = empty
    point: Option<(f64, f64)>,
    is_leaf: bool,
}

struct QuadTree {
    nodes: Vec<QuadNode>,
}

impl QuadTree {
    fn build(ys: &[(f64, f64)]) -> Self {
        let mut min_x = f64::INFINITY;
        let mut max_x = f64::NEG_INFINITY;
        let mut min_y = f64::INFINITY;
        let mut max_y = f64::NEG_INFINITY;
        for &(x, y) in ys {
            if x < min_x { min_x = x; }
            if x > max_x { max_x = x; }
            if y < min_y { min_y = y; }
            if y > max_y { max_y = y; }
        }
        let cx = 0.5 * (min_x + max_x);
        let cy = 0.5 * (min_y + max_y);
        let half = (0.5 * (max_x - min_x).max(max_y - min_y)).max(1e-6) * 1.001;
        let mut qt = Self {
            nodes: Vec::with_capacity(ys.len() * 2 + 16),
        };
        qt.nodes.push(QuadNode {
            cx,
            cy,
            half,
            mass: 0.0,
            com_x: 0.0,
            com_y: 0.0,
            children: [0; 4],
            point: None,
            is_leaf: true,
        });
        for &(px, py) in ys {
            qt.insert(0, px, py, 0);
        }
        qt.finalize(0);
        qt
    }

    fn quadrant(cx: f64, cy: f64, px: f64, py: f64) -> usize {
        let east = if px >= cx { 1 } else { 0 };
        let north = if py >= cy { 2 } else { 0 };
        east | north
    }

    fn insert(&mut self, node_idx: usize, px: f64, py: f64, depth: usize) {
        if self.nodes[node_idx].is_leaf {
            match self.nodes[node_idx].point {
                None => {
                    self.nodes[node_idx].point = Some((px, py));
                    self.nodes[node_idx].mass = 1.0;
                    self.nodes[node_idx].com_x = px;
                    self.nodes[node_idx].com_y = py;
                    return;
                }
                Some((ox, oy)) => {
                    if ((ox - px).abs() < 1e-12 && (oy - py).abs() < 1e-12) || depth >= 28 {
                        self.nodes[node_idx].mass += 1.0;
                        self.nodes[node_idx].com_x += px;
                        self.nodes[node_idx].com_y += py;
                        return;
                    }
                    let prev_mass = self.nodes[node_idx].mass;
                    self.nodes[node_idx].is_leaf = false;
                    self.nodes[node_idx].point = None;
                    self.nodes[node_idx].mass = 0.0;
                    self.nodes[node_idx].com_x = 0.0;
                    self.nodes[node_idx].com_y = 0.0;
                    for _ in 0..(prev_mass as usize) {
                        self.insert_child(node_idx, ox, oy, depth + 1);
                    }
                }
            }
        }
        self.insert_child(node_idx, px, py, depth + 1);
    }

    fn insert_child(&mut self, node_idx: usize, px: f64, py: f64, depth: usize) {
        let cx = self.nodes[node_idx].cx;
        let cy = self.nodes[node_idx].cy;
        let half = self.nodes[node_idx].half;
        let q = Self::quadrant(cx, cy, px, py);
        let mut child_idx = self.nodes[node_idx].children[q] as usize;
        if child_idx == 0 {
            let n_half = half * 0.5;
            let n_cx = if (q & 1) != 0 { cx + n_half } else { cx - n_half };
            let n_cy = if (q & 2) != 0 { cy + n_half } else { cy - n_half };
            child_idx = self.nodes.len();
            self.nodes.push(QuadNode {
                cx: n_cx,
                cy: n_cy,
                half: n_half,
                mass: 0.0,
                com_x: 0.0,
                com_y: 0.0,
                children: [0; 4],
                point: None,
                is_leaf: true,
            });
            self.nodes[node_idx].children[q] = child_idx as u32;
        }
        self.insert(child_idx, px, py, depth);
    }

    fn finalize(&mut self, node_idx: usize) {
        if self.nodes[node_idx].is_leaf {
            let m = self.nodes[node_idx].mass;
            if m > 0.0 {
                self.nodes[node_idx].com_x /= m;
                self.nodes[node_idx].com_y /= m;
            }
            return;
        }
        let children = self.nodes[node_idx].children;
        let mut mass = 0.0f64;
        let mut wx = 0.0f64;
        let mut wy = 0.0f64;
        for &c in &children {
            if c != 0 {
                let ci = c as usize;
                self.finalize(ci);
                let cm = self.nodes[ci].mass;
                mass += cm;
                wx += cm * self.nodes[ci].com_x;
                wy += cm * self.nodes[ci].com_y;
            }
        }
        self.nodes[node_idx].mass = mass;
        if mass > 0.0 {
            self.nodes[node_idx].com_x = wx / mass;
            self.nodes[node_idx].com_y = wy / mass;
        }
    }

    /// Accumulates unnormalized repulsive force `(fx, fy)` and `sum_q` on `(px, py)`.
    fn repulsive_force(&self, px: f64, py: f64, theta_sq: f64) -> (f64, f64, f64) {
        let mut fx = 0.0f64;
        let mut fy = 0.0f64;
        let mut sum_q = 0.0f64;
        let mut stack = [0usize; 128];
        let mut sp = 1usize;
        stack[0] = 0;

        while sp > 0 {
            sp -= 1;
            let idx = stack[sp];
            let node = &self.nodes[idx];
            if node.mass == 0.0 {
                continue;
            }
            let dx = px - node.com_x;
            let dy = py - node.com_y;
            let d2 = dx * dx + dy * dy;
            let width = node.half * 2.0;
            if node.is_leaf || (width * width < theta_sq * d2) {
                if d2 > 1e-18 {
                    let q = 1.0 / (1.0 + d2);
                    let mult = node.mass * q;
                    sum_q += mult;
                    let f = mult * q;
                    fx += f * dx;
                    fy += f * dy;
                }
            } else {
                for &c in &node.children {
                    if c != 0 && sp < stack.len() {
                        stack[sp] = c as usize;
                        sp += 1;
                    }
                }
            }
        }
        (fx, fy, sum_q)
    }
}

/// Runs deterministic Barnes-Hut 2D t-SNE initialized from PCA.
pub fn compute_tsne(
    clr_flat: &[f32],
    n: usize,
    d: usize,
    perplexity: f64,
    iters: usize,
    theta: f64,
    seed: u64,
    threads: usize,
) -> (Vec<(f64, f64)>, Vec<f64>) {
    if n <= 2 {
        return ((0..n).map(|i| (i as f64, 0.0)).collect(), vec![1.0, 0.0]);
    }
    let pca_dim = 20.min(d).min(n - 1).max(2);
    let (pca_scores, _, var_ratio) = compute_pca(clr_flat, n, d, pca_dim, seed, threads);

    // Deterministic PCA initialization scaled to std = 1e-4.
    let mut ys: Vec<(f64, f64)> = Vec::with_capacity(n);
    let mut sx = 0.0f64;
    let mut sy = 0.0f64;
    for i in 0..n {
        let x0 = pca_scores[i * pca_dim];
        let y0 = if pca_dim > 1 { pca_scores[i * pca_dim + 1] } else { 0.0 };
        sx += x0 * x0;
        sy += y0 * y0;
        ys.push((x0, y0));
    }
    let scale_x = if sx > 0.0 { 1e-4 / (sx / n as f64).sqrt() } else { 1.0 };
    let scale_y = if sy > 0.0 { 1e-4 / (sy / n as f64).sqrt() } else { 1.0 };
    for p in &mut ys {
        p.0 *= scale_x;
        p.1 *= scale_y;
    }

    let p_sym = compute_affinities(&pca_scores, n, pca_dim, perplexity, seed, threads);
    let theta_sq = theta * theta;
    let lr = ((n as f64) / 12.0).clamp(50.0, 200.0);
    let exag_iters = (iters / 4).min(50);

    let mut vel = vec![(0.0f64, 0.0f64); n];
    let mut gains = vec![(1.0f64, 1.0f64); n];
    let workers = threads.min(n).max(1);
    let chunk = (n + workers - 1) / workers;

    for iter in 0..iters {
        let exag = if iter < exag_iters { 4.0 } else { 1.0 };
        let mom = if iter < exag_iters { 0.5 } else { 0.8 };
        let qt = QuadTree::build(&ys);

        // Compute attractive & repulsive forces in parallel.
        let (pos_f, neg_f, z_total): (Vec<(f64, f64)>, Vec<(f64, f64)>, f64) = thread::scope(|s| {
            let mut handles = Vec::with_capacity(workers);
            for t in 0..workers {
                let r0 = t * chunk;
                let r1 = ((t + 1) * chunk).min(n);
                if r0 >= r1 {
                    continue;
                }
                let ys_ref = &ys;
                let p_ref = &p_sym;
                let qt_ref = &qt;
                handles.push(s.spawn(move || {
                    let mut pf = Vec::with_capacity(r1 - r0);
                    let mut nf = Vec::with_capacity(r1 - r0);
                    let mut sqs = Vec::with_capacity(r1 - r0);
                    for i in r0..r1 {
                        let (xi, yi) = ys_ref[i];
                        let mut afx = 0.0f64;
                        let mut afy = 0.0f64;
                        for &(j, pij) in &p_ref[i] {
                            let dx = xi - ys_ref[j].0;
                            let dy = yi - ys_ref[j].1;
                            let q = 1.0 / (1.0 + dx * dx + dy * dy);
                            let mult = exag * pij * q;
                            afx += mult * dx;
                            afy += mult * dy;
                        }
                        pf.push((afx, afy));
                        let (rfx, rfy, sq) = qt_ref.repulsive_force(xi, yi, theta_sq);
                        nf.push((rfx, rfy));
                        sqs.push(sq);
                    }
                    (pf, nf, sqs)
                }));
            }
            let mut all_pf = Vec::with_capacity(n);
            let mut all_nf = Vec::with_capacity(n);
            let mut z = 0.0f64;
            for h in handles {
                let (pf, nf, sqs) = h.join().unwrap();
                all_pf.extend(pf);
                all_nf.extend(nf);
                for sq in sqs {
                    z += sq;
                }
            }
            (all_pf, all_nf, z.max(1e-12))
        });

        let inv_z = 1.0 / z_total;
        let mut mx = 0.0f64;
        let mut my = 0.0f64;
        for i in 0..n {
            let gx = 4.0 * (pos_f[i].0 - neg_f[i].0 * inv_z);
            let gy = 4.0 * (pos_f[i].1 - neg_f[i].1 * inv_z);

            let same_x = (gx > 0.0) == (vel[i].0 > 0.0);
            let same_y = (gy > 0.0) == (vel[i].1 > 0.0);
            gains[i].0 = if same_x { gains[i].0 * 0.8 } else { gains[i].0 + 0.2 }.clamp(0.01, 100.0);
            gains[i].1 = if same_y { gains[i].1 * 0.8 } else { gains[i].1 + 0.2 }.clamp(0.01, 100.0);

            vel[i].0 = mom * vel[i].0 - lr * gains[i].0 * gx;
            vel[i].1 = mom * vel[i].1 - lr * gains[i].1 * gy;
            ys[i].0 += vel[i].0;
            ys[i].1 += vel[i].1;
            mx += ys[i].0;
            my += ys[i].1;
        }
        mx /= n as f64;
        my /= n as f64;
        for p in &mut ys {
            p.0 -= mx;
            p.1 -= my;
        }
    }

    let vr2 = var_ratio.into_iter().take(2).collect();
    (ys, vr2)
}

pub fn run_tetramer(cfg: &TetramerConfig) -> Result<(), String> {
    let t0 = Instant::now();
    let table = CanonicalTable::build(cfg.k);
    let d = table.n_canonical;
    let need_project = cfg.project != ProjectionMode::None;
    let need_freqs = cfg.output_lrn.is_some();

    let mut owned_outputs: Vec<(&str, PathBuf)> = Vec::new();
    if let Some(ref p) = cfg.output_lrn {
        owned_outputs.push(("--output", p.clone()));
    }
    if let Some(ref p) = cfg.lengths_out {
        owned_outputs.push(("--lengths-out", p.clone()));
    }
    if need_project {
        if let Some(ref p) = cfg.coords_tsv {
            owned_outputs.push(("--coords-tsv", p.clone()));
        }
        if let Some(ref p) = cfg.coords_json {
            owned_outputs.push(("--coords-json", p.clone()));
            if cfg.gzip {
                owned_outputs.push(("--coords-json.gz", PathBuf::from(format!("{}.gz", p.display()))));
            }
        }
    }
    let output_refs: Vec<(&str, &Path)> = owned_outputs
        .iter()
        .map(|(lbl, p)| (*lbl, p.as_path()))
        .collect();
    validate_non_aliasing_outputs(&[("--fasta", cfg.fasta.as_path())], &output_refs)?;

    let mut lrn_writer = match &cfg.output_lrn {
        Some(p) => {
            let mut w = open_writer(p)?;
            if cfg.header {
                w.write_all(b"seqid").map_err(|e| e.to_string())?;
                for name in &table.names {
                    w.write_all(b"\t").map_err(|e| e.to_string())?;
                    w.write_all(name.as_bytes()).map_err(|e| e.to_string())?;
                }
                w.write_all(b"\n").map_err(|e| e.to_string())?;
            }
            Some(w)
        }
        None => None,
    };
    let mut len_writer = match &cfg.lengths_out {
        Some(p) => Some(open_writer(p)?),
        None => None,
    };

    let mut rdr = open_reader(&cfg.fasta)?;
    let mut line = String::new();
    let mut cur_id = String::new();
    let mut cur_seq: Vec<u8> = Vec::with_capacity(65536);
    let mut batch: Vec<(String, Vec<u8>)> = Vec::with_capacity(512);
    let mut batch_bytes = 0usize;

    let mut n_read = 0u64;
    let mut n_written = 0u64;

    // Retained only when 2D projection is requested.
    let mut ids: Vec<String> = Vec::new();
    let mut lengths: Vec<u64> = Vec::new();
    let mut gcs: Vec<f64> = Vec::new();
    let mut clr_flat: Vec<f32> = Vec::new();

    let flush_batch = |batch: &mut Vec<(String, Vec<u8>)>,
                       batch_bytes: &mut usize,
                       lrn_writer: &mut Option<OutputWriter>,
                       len_writer: &mut Option<OutputWriter>,
                       ids: &mut Vec<String>,
                       lengths: &mut Vec<u64>,
                       gcs: &mut Vec<f64>,
                       clr_flat: &mut Vec<f32>,
                       n_written: &mut u64|
     -> Result<(), String> {
        if batch.is_empty() {
            return Ok(());
        }
        let taken = std::mem::take(batch);
        *batch_bytes = 0;
        let results = process_batch(
            taken,
            &table,
            cfg.max_len,
            cfg.mask_ambig,
            need_freqs,
            need_project,
            cfg.threads,
        );
        for res in results {
            *n_written += 1;
            if let (Some(w), Some(freqs)) = (lrn_writer.as_mut(), res.freqs.as_ref()) {
                write!(w, "{}", res.id).map_err(|e| e.to_string())?;
                for &f in freqs {
                    write!(w, "\t{:.8}", f).map_err(|e| e.to_string())?;
                }
                w.write_all(b"\n").map_err(|e| e.to_string())?;
            }
            if let Some(lw) = len_writer.as_mut() {
                writeln!(lw, "{}\t{}", res.id, res.length).map_err(|e| e.to_string())?;
            }
            if let Some(clr) = res.clr {
                ids.push(res.id);
                lengths.push(res.length as u64);
                gcs.push(res.gc_pct);
                clr_flat.extend_from_slice(&clr);
            }
        }
        Ok(())
    };

    while rdr.read_line(&mut line).map_err(|e| e.to_string())? > 0 {
        trim_line_end(&mut line);
        if let Some(rest) = line.strip_prefix('>') {
            if !cur_id.is_empty() {
                n_read += 1;
                if cur_seq.len() >= cfg.min_len {
                    batch_bytes += cur_seq.len();
                    batch.push((std::mem::take(&mut cur_id), std::mem::take(&mut cur_seq)));
                    if batch.len() >= 1024 || batch_bytes >= 8 * 1024 * 1024 {
                        flush_batch(
                            &mut batch,
                            &mut batch_bytes,
                            &mut lrn_writer,
                            &mut len_writer,
                            &mut ids,
                            &mut lengths,
                            &mut gcs,
                            &mut clr_flat,
                            &mut n_written,
                        )?;
                    }
                } else {
                    cur_seq.clear();
                }
            }
            let id = rest.split_whitespace().next().unwrap_or("");
            cur_id.clear();
            cur_id.push_str(id);
            cur_seq.clear();
        } else if !line.is_empty() {
            cur_seq.extend_from_slice(line.as_bytes());
        }
        line.clear();
    }
    if !cur_id.is_empty() {
        n_read += 1;
        if cur_seq.len() >= cfg.min_len {
            batch.push((cur_id, cur_seq));
        }
    }
    flush_batch(
        &mut batch,
        &mut batch_bytes,
        &mut lrn_writer,
        &mut len_writer,
        &mut ids,
        &mut lengths,
        &mut gcs,
        &mut clr_flat,
        &mut n_written,
    )?;

    if let Some(w) = lrn_writer {
        w.finish().map_err(|e| e.to_string())?;
    }
    if let Some(w) = len_writer {
        w.finish().map_err(|e| e.to_string())?;
    }

    let t_extract = t0.elapsed().as_secs_f64();

    if need_project {
        let n = ids.len();
        let (coords, var_exp): (Vec<(f64, f64)>, Vec<f64>) = match cfg.project {
            ProjectionMode::Pca => {
                let (scores, _, vr) = compute_pca(&clr_flat, n, d, 2, cfg.seed, cfg.threads);
                let m = vr.len();
                let pts = (0..n)
                    .map(|i| {
                        let x = if m >= 1 { scores[i * m] } else { 0.0 };
                        let y = if m >= 2 { scores[i * m + 1] } else { 0.0 };
                        (x, y)
                    })
                    .collect();
                (pts, vr)
            }
            ProjectionMode::Tsne => compute_tsne(
                &clr_flat,
                n,
                d,
                cfg.perplexity,
                cfg.tsne_iters,
                cfg.theta,
                cfg.seed,
                cfg.threads,
            ),
            ProjectionMode::None => (Vec::new(), Vec::new()),
        };

        if let Some(ref p) = cfg.coords_tsv {
            let mut w = open_writer(p)?;
            writeln!(w, "id\tlength\tgc_pct\tx\ty").map_err(|e| e.to_string())?;
            for i in 0..n {
                writeln!(
                    w,
                    "{}\t{}\t{:.2}\t{:.5}\t{:.5}",
                    ids[i], lengths[i], gcs[i], coords[i].0, coords[i].1
                )
                .map_err(|e| e.to_string())?;
            }
            w.finish().map_err(|e| e.to_string())?;
        }

        if let Some(ref p) = cfg.coords_json {
            let mut jb = JsonBuf::with_capacity(n * 48 + 512);
            jb.push_raw("{\"schema_version\":\"1.0\",\"k\":");
            jb.push_usize(cfg.k);
            jb.push_raw(",\"n_features\":");
            jb.push_usize(d);
            jb.push_raw(",\"projection\":");
            jb.push_str(cfg.project.as_str());
            jb.push_raw(",\"seed\":");
            jb.push_u64(cfg.seed);
            jb.push_raw(",\"n_points\":");
            jb.push_usize(n);
            jb.push_raw(",\"variance_explained\":");
            jb.push_f64_slice(&var_exp, 6);
            jb.push_raw(",\"id\":");
            jb.push_str_slice(&ids);
            jb.push_raw(",\"length\":");
            jb.push_u64_slice(&lengths);
            jb.push_raw(",\"gc_pct\":");
            jb.push_f64_slice(&gcs, 2);
            let xs: Vec<f64> = coords.iter().map(|c| c.0).collect();
            let ys: Vec<f64> = coords.iter().map(|c| c.1).collect();
            jb.push_raw(",\"x\":");
            jb.push_f64_slice(&xs, 4);
            jb.push_raw(",\"y\":");
            jb.push_f64_slice(&ys, 4);
            jb.push_char('}');
            write_json_file(p, &jb.into_string(), cfg.gzip)?;
        }
    }

    eprintln!(
        "[vizprep-rs] tetramer (k={}, D={}, proj={}): {} read, {} kept (extract {:.3}s, total {:.3}s)",
        cfg.k,
        d,
        cfg.project.as_str(),
        n_read,
        n_written,
        t_extract,
        t0.elapsed().as_secs_f64()
    );
    Ok(())
}
