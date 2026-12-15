//! Alignment-free whole-genome phylogenomic distance engine using dual canonical DNA 21-mer
//! FracMinHash + 6-frame Murphy-10 reduced-alphabet protein k-mer AAI sketching.

use crate::io::{for_each_fasta_record, open_maybe_gz, taxon_name_from_path, DistanceMatrix};
use std::collections::HashMap;
use std::io::BufRead;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::thread;

/// Configuration for dual DNA + 6-frame reduced-protein genome sketching.
#[derive(Clone, Debug)]
pub struct GenomeConfig {
    pub dna_k: usize,
    pub dna_scale: u64,
    pub aa_k: usize,
    pub aa_scale: u64,
    pub min_orf_aa: usize,
    pub threads: usize,
}

impl Default for GenomeConfig {
    fn default() -> Self {
        Self {
            dna_k: 21,
            dna_scale: 1000,
            aa_k: 12,
            aa_scale: 25,
            min_orf_aa: 60,
            threads: 1,
        }
    }
}

/// Dual DNA + reduced-alphabet protein FracMinHash sketch for one genome or MAG.
#[derive(Clone, Debug)]
pub struct GenomeSketch {
    pub name: String,
    pub bp: u64,
    pub dna_hashes: Vec<u64>,
    pub aa_hashes: Vec<u64>,
}

/// Fast 64-bit SplitMix64 mixing function for uniform FracMinHash sampling.
#[inline]
fn mix64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9E37_79B9_7F4A_7C15);
    x = (x ^ (x >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    x ^ (x >> 31)
}

/// Encodes ASCII DNA base to 2-bit code (`A=0, C=1, G=2, T/U=3`) or `255` for ambiguous.
/// Complement is `3 - code`.
#[inline]
fn base_to_2bit(b: u8) -> u8 {
    match b {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' | b'U' | b'u' => 3,
        _ => 255,
    }
}

/// Standard genetic code mapped directly to Murphy-10 reduced amino acid alphabet:
/// `0=A, 1=C, 2=DENQ, 3=FWY, 4=G, 5=H, 6=ILMV, 7=KR, 8=P, 9=ST, 254=STOP`.
/// Indexed by `(b0 << 4) | (b1 << 2) | b2` with `A=0, C=1, G=2, T=3`.
const CODON_TO_MURPHY10: [u8; 64] = [
    // AAx: AAA=K, AAC=N, AAG=K, AAT=N
    7, 2, 7, 2,
    // ACx: ACA=T, ACC=T, ACG=T, ACT=T
    9, 9, 9, 9,
    // AGx: AGA=R, AGC=S, AGG=R, AGT=S
    7, 9, 7, 9,
    // ATx: ATA=I, ATC=I, ATG=M, ATT=I
    6, 6, 6, 6,
    // CAx: CAA=Q, CAC=H, CAG=Q, CAT=H
    2, 5, 2, 5,
    // CCx: CCA=P, CCC=P, CCG=P, CCT=P
    8, 8, 8, 8,
    // CGx: CGA=R, CGC=R, CGG=R, CGT=R
    7, 7, 7, 7,
    // CTx: CTA=L, CTC=L, CTG=L, CTT=L
    6, 6, 6, 6,
    // GAx: GAA=E, GAC=D, GAG=E, GAT=D
    2, 2, 2, 2,
    // GCx: GCA=A, GCC=A, GCG=A, GCT=A
    0, 0, 0, 0,
    // GGx: GGA=G, GGC=G, GGG=G, GGT=G
    4, 4, 4, 4,
    // GTx: GTA=V, GTC=V, GTG=V, GTT=V
    6, 6, 6, 6,
    // TAx: TAA=*, TAC=Y, TAG=*, TAT=Y
    254, 3, 254, 3,
    // TCx: TCA=S, TCC=S, TCG=S, TCT=S
    9, 9, 9, 9,
    // TGx: TGA=*, TGC=C, TGG=W, TGT=C
    254, 1, 3, 1,
    // TTx: TTA=L, TTC=F, TTG=L, TTT=F
    6, 3, 6, 3,
];

/// Accumulates canonical DNA k-mer hashes and 6-frame Murphy-10 protein k-mer hashes from one contig.
pub fn sketch_contig(
    seq: &[u8],
    cfg: &GenomeConfig,
    dna_out: &mut Vec<u64>,
    aa_out: &mut Vec<u64>,
    orf_buf: &mut Vec<u8>,
) {
    let dna_k = cfg.dna_k.clamp(7, 31);
    let dna_thresh = u64::MAX / cfg.dna_scale.max(1);
    let dna_mask: u64 = if dna_k == 32 {
        u64::MAX
    } else {
        (1u64 << (2 * dna_k)) - 1
    };
    let rev_shift = 2 * (dna_k - 1);

    // 1. Canonical DNA k-mer FracMinHash.
    let mut fwd = 0u64;
    let mut rev = 0u64;
    let mut valid_run = 0usize;
    for &b in seq {
        let code = base_to_2bit(b);
        if code == 255 {
            fwd = 0;
            rev = 0;
            valid_run = 0;
            continue;
        }
        fwd = ((fwd << 2) | (code as u64)) & dna_mask;
        rev = (rev >> 2) | (((3 - code) as u64) << rev_shift);
        valid_run += 1;
        if valid_run >= dna_k {
            let canon = fwd.min(rev);
            let h = mix64(canon);
            if h <= dna_thresh {
                dna_out.push(h);
            }
        }
    }

    // 2. 6-frame stop-free ORF Murphy-10 protein k-mer FracMinHash.
    let aa_k = cfg.aa_k.clamp(4, 15);
    let aa_thresh = u64::MAX / cfg.aa_scale.max(1);
    let min_orf = cfg.min_orf_aa.max(aa_k);
    let aa_mask: u64 = (1u64 << (4 * aa_k)) - 1;

    if seq.len() < 3 * min_orf {
        return;
    }

    let emit_orf = |buf: &[u8], out: &mut Vec<u64>| {
        if buf.len() < min_orf {
            return;
        }
        let min_distinct = aa_k.min(4) as u32;
        let mut kmer = 0u64;
        for (idx, &aa) in buf.iter().enumerate() {
            kmer = ((kmer << 4) | (aa as u64)) & aa_mask;
            if idx + 1 >= aa_k {
                let h = mix64(kmer ^ 0xA5A5_5A5A_F0F0_0F0F);
                if h <= aa_thresh {
                    // Reject low-complexity homopolymer/repeat protein k-mers that inflate GC-matched background.
                    let mut seen_mask = 0u16;
                    let mut tmp = kmer;
                    for _ in 0..aa_k {
                        seen_mask |= 1u16 << (tmp & 0xF);
                        tmp >>= 4;
                    }
                    if seen_mask.count_ones() >= min_distinct {
                        out.push(h);
                    }
                }
            }
        }
    };

    // Forward frames 0, 1, 2.
    let len = seq.len();
    for frame in 0..3 {
        orf_buf.clear();
        let mut pos = frame;
        while pos + 2 < len {
            let b0 = base_to_2bit(seq[pos]);
            let b1 = base_to_2bit(seq[pos + 1]);
            let b2 = base_to_2bit(seq[pos + 2]);
            pos += 3;
            if (b0 | b1 | b2) >= 4 {
                emit_orf(orf_buf, aa_out);
                orf_buf.clear();
                continue;
            }
            let aa = CODON_TO_MURPHY10[((b0 as usize) << 4) | ((b1 as usize) << 2) | (b2 as usize)];
            if aa == 254 {
                emit_orf(orf_buf, aa_out);
                orf_buf.clear();
            } else {
                orf_buf.push(aa);
            }
        }
        emit_orf(orf_buf, aa_out);
    }

    // Reverse-complement frames 0, 1, 2 (walking backward without copying `seq`).
    for frame in 0..3 {
        orf_buf.clear();
        if len < frame + 3 {
            continue;
        }
        let mut pos = len - 1 - frame;
        loop {
            let b0 = base_to_2bit(seq[pos]);
            let b1 = base_to_2bit(seq[pos - 1]);
            let b2 = base_to_2bit(seq[pos - 2]);
            if (b0 | b1 | b2) >= 4 {
                emit_orf(orf_buf, aa_out);
                orf_buf.clear();
            } else {
                let c0 = 3 - b0;
                let c1 = 3 - b1;
                let c2 = 3 - b2;
                let aa =
                    CODON_TO_MURPHY10[((c0 as usize) << 4) | ((c1 as usize) << 2) | (c2 as usize)];
                if aa == 254 {
                    emit_orf(orf_buf, aa_out);
                    orf_buf.clear();
                } else {
                    orf_buf.push(aa);
                }
            }
            if pos < 5 {
                break;
            }
            pos -= 3;
        }
        emit_orf(orf_buf, aa_out);
    }
}

/// Builds a dual DNA + reduced-AA sketch from a single genome FASTA file (plain or `.gz`).
pub fn sketch_genome_file(path: &Path, cfg: &GenomeConfig) -> Result<GenomeSketch, String> {
    let name = taxon_name_from_path(path);
    let mut dna_hashes = Vec::with_capacity(4096);
    let mut aa_hashes = Vec::with_capacity(16384);
    let mut orf_buf = Vec::with_capacity(2048);
    let mut bp = 0u64;

    for_each_fasta_record(path, |_hdr, seq| {
        bp += seq.len() as u64;
        sketch_contig(seq, cfg, &mut dna_hashes, &mut aa_hashes, &mut orf_buf);
    })?;

    dna_hashes.sort_unstable();
    dna_hashes.dedup();
    aa_hashes.sort_unstable();
    aa_hashes.dedup();

    Ok(GenomeSketch {
        name,
        bp,
        dna_hashes,
        aa_hashes,
    })
}

/// Disambiguates duplicate taxon stems across multiple directories by appending parent directory
/// tag or numeric suffix when needed.
fn disambiguate_names(paths: &[PathBuf], sketches: &mut [GenomeSketch]) {
    let mut counts: HashMap<String, usize> = HashMap::new();
    for sk in sketches.iter() {
        *counts.entry(sk.name.clone()).or_insert(0) += 1;
    }
    let mut seen: HashMap<String, usize> = HashMap::new();
    for (idx, sk) in sketches.iter_mut().enumerate() {
        if counts.get(&sk.name).copied().unwrap_or(0) > 1 {
            let parent_tag = paths[idx]
                .parent()
                .and_then(|p| p.file_name())
                .and_then(|s| s.to_str())
                .unwrap_or("dir");
            let candidate = format!("{}_{}", sk.name, parent_tag);
            let n = seen.entry(candidate.clone()).or_insert(0);
            *n += 1;
            if *n == 1 {
                sk.name = candidate;
            } else {
                sk.name = format!("{}_{}", candidate, *n);
            }
        }
    }
}

/// Sketches a collection of genome FASTA files in parallel using `cfg.threads`.
pub fn sketch_genome_files(
    paths: &[PathBuf],
    cfg: &GenomeConfig,
) -> Result<Vec<GenomeSketch>, String> {
    let n = paths.len();
    let n_threads = cfg.threads.max(1).min(n.max(1));
    let mut out: Vec<Option<GenomeSketch>> = vec![None; n];

    if n_threads <= 1 {
        for (i, p) in paths.iter().enumerate() {
            out[i] = Some(sketch_genome_file(p, cfg)?);
        }
    } else {
        let next_idx = AtomicUsize::new(0);
        let mut results: Vec<Result<Vec<(usize, GenomeSketch)>, String>> = Vec::new();
        thread::scope(|s| {
            let mut handles = Vec::with_capacity(n_threads);
            for _ in 0..n_threads {
                let next_ref = &next_idx;
                handles.push(s.spawn(move || -> Result<Vec<(usize, GenomeSketch)>, String> {
                    let mut local = Vec::new();
                    loop {
                        let idx = next_ref.fetch_add(1, Ordering::Relaxed);
                        if idx >= n {
                            break;
                        }
                        let sk = sketch_genome_file(&paths[idx], cfg)?;
                        local.push((idx, sk));
                    }
                    Ok(local)
                }));
            }
            for h in handles {
                results.push(h.join().expect("genome sketch worker panicked"));
            }
        });
        for res in results {
            for (idx, sk) in res? {
                out[idx] = Some(sk);
            }
        }
    }

    let mut sketches: Vec<GenomeSketch> = out.into_iter().map(|o| o.unwrap()).collect();
    disambiguate_names(paths, &mut sketches);
    Ok(sketches)
}

/// Streams a pooled assembly FASTA (plain or `.gz`) together with a `contig\tbin` TSV to sketch
/// all MAG bins in a single low-memory pass (parallelized across batches of contigs).
pub fn sketch_from_assembly_and_bins(
    assembly_path: &Path,
    bins_tsv_path: &Path,
    cfg: &GenomeConfig,
) -> Result<Vec<GenomeSketch>, String> {
    // Load contig -> bin_idx mapping.
    let reader = open_maybe_gz(bins_tsv_path)?;
    let mut bin_name_to_idx: HashMap<String, usize> = HashMap::new();
    let mut bin_names: Vec<String> = Vec::new();
    let mut contig_to_bin: HashMap<String, usize> = HashMap::new();

    for (line_no, line) in reader.lines().enumerate() {
        let l = line.map_err(|e| format!("read error in {}: {}", bins_tsv_path.display(), e))?;
        let trimmed = l.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let mut parts = trimmed.split('\t');
        let contig = match parts.next() {
            Some(c) => c.trim(),
            None => continue,
        };
        let bin = match parts.next() {
            Some(b) => b.trim(),
            None => continue,
        };
        if line_no == 0
            && (contig.eq_ignore_ascii_case("contig")
                || contig.eq_ignore_ascii_case("contig_id")
                || bin.eq_ignore_ascii_case("bin")
                || bin.eq_ignore_ascii_case("bin_id"))
        {
            continue;
        }
        let bidx = *bin_name_to_idx.entry(bin.to_string()).or_insert_with(|| {
            let id = bin_names.len();
            bin_names.push(bin.to_string());
            id
        });
        contig_to_bin.insert(contig.to_string(), bidx);
    }

    let n_bins = bin_names.len();
    if n_bins < 2 {
        return Err(format!(
            "bins TSV {} contains fewer than 2 bins ({})",
            bins_tsv_path.display(),
            n_bins
        ));
    }

    // Sort bin order deterministically by name.
    let mut order: Vec<usize> = (0..n_bins).collect();
    order.sort_by(|&a, &b| bin_names[a].cmp(&bin_names[b]));
    let mut remap = vec![0usize; n_bins];
    let mut sorted_names = Vec::with_capacity(n_bins);
    for (new_idx, &old_idx) in order.iter().enumerate() {
        remap[old_idx] = new_idx;
        sorted_names.push(bin_names[old_idx].clone());
    }
    for v in contig_to_bin.values_mut() {
        *v = remap[*v];
    }

    let mut dna_bins: Vec<Vec<u64>> = (0..n_bins).map(|_| Vec::new()).collect();
    let mut aa_bins: Vec<Vec<u64>> = (0..n_bins).map(|_| Vec::new()).collect();
    let mut bp_bins: Vec<u64> = vec![0; n_bins];

    // Process contigs in bounded-memory batches (~32 MB of sequence per batch) in parallel.
    const BATCH_MAX_BYTES: usize = 32 * 1024 * 1024;
    let mut batch: Vec<(usize, Vec<u8>)> = Vec::new();
    let mut batch_bytes = 0usize;
    let n_threads = cfg.threads.max(1);

    let flush_batch = |batch: &mut Vec<(usize, Vec<u8>)>,
                       dna_bins: &mut [Vec<u64>],
                       aa_bins: &mut [Vec<u64>]| {
        if batch.is_empty() {
            return;
        }
        if n_threads <= 1 || batch.len() < 4 {
            let mut orf_buf = Vec::with_capacity(2048);
            for (bidx, seq) in batch.iter() {
                sketch_contig(seq, cfg, &mut dna_bins[*bidx], &mut aa_bins[*bidx], &mut orf_buf);
            }
        } else {
            let next = AtomicUsize::new(0);
            let items: &[(usize, Vec<u8>)] = batch;
            let mut partial: Vec<Vec<(usize, Vec<u64>, Vec<u64>)>> = Vec::new();
            thread::scope(|s| {
                let mut handles = Vec::with_capacity(n_threads);
                for _ in 0..n_threads {
                    let next_ref = &next;
                    handles.push(s.spawn(move || {
                        let mut orf_buf = Vec::with_capacity(2048);
                        let mut local = Vec::new();
                        loop {
                            let idx = next_ref.fetch_add(1, Ordering::Relaxed);
                            if idx >= items.len() {
                                break;
                            }
                            let (bidx, ref seq) = items[idx];
                            let mut d = Vec::new();
                            let mut a = Vec::new();
                            sketch_contig(seq, cfg, &mut d, &mut a, &mut orf_buf);
                            local.push((bidx, d, a));
                        }
                        local
                    }));
                }
                for h in handles {
                    partial.push(h.join().expect("assembly batch worker panicked"));
                }
            });
            for chunk in partial {
                for (bidx, d, a) in chunk {
                    dna_bins[bidx].extend_from_slice(&d);
                    aa_bins[bidx].extend_from_slice(&a);
                }
            }
        }
        batch.clear();
    };

    for_each_fasta_record(assembly_path, |hdr, seq| {
        if let Some(&bidx) = contig_to_bin.get(hdr) {
            bp_bins[bidx] += seq.len() as u64;
            batch_bytes += seq.len();
            batch.push((bidx, seq.to_vec()));
            if batch_bytes >= BATCH_MAX_BYTES {
                flush_batch(&mut batch, &mut dna_bins, &mut aa_bins);
                batch_bytes = 0;
            }
        }
    })?;
    flush_batch(&mut batch, &mut dna_bins, &mut aa_bins);

    let mut sketches = Vec::with_capacity(n_bins);
    for (i, name) in sorted_names.into_iter().enumerate() {
        let mut dna = std::mem::take(&mut dna_bins[i]);
        let mut aa = std::mem::take(&mut aa_bins[i]);
        dna.sort_unstable();
        dna.dedup();
        aa.sort_unstable();
        aa.dedup();
        sketches.push(GenomeSketch {
            name,
            bp: bp_bins[i],
            dna_hashes: dna,
            aa_hashes: aa,
        });
    }
    Ok(sketches)
}

/// Counts exact pairwise set intersections across all `N` sketches via a flat sorted posting list.
fn count_pairwise_intersections(sets: &[&[u64]]) -> Vec<u32> {
    let n = sets.len();
    let total_entries: usize = sets.iter().map(|s| s.len()).sum();
    let mut postings: Vec<(u64, u32)> = Vec::with_capacity(total_entries);
    for (gid, hashes) in sets.iter().enumerate() {
        let g = gid as u32;
        for &h in *hashes {
            postings.push((h, g));
        }
    }
    postings.sort_unstable_by_key(|&(h, _)| h);

    let mut inter = vec![0u32; n * n];
    let mut idx = 0usize;
    let len = postings.len();
    while idx < len {
        let h = postings[idx].0;
        let start = idx;
        idx += 1;
        while idx < len && postings[idx].0 == h {
            idx += 1;
        }
        let run = idx - start;
        if run >= 2 {
            for a in start..idx {
                let ga = postings[a].1 as usize;
                let row = ga * n;
                for b in (a + 1)..idx {
                    let gb = postings[b].1 as usize;
                    inter[row + gb] += 1;
                }
            }
        }
    }
    inter
}

/// Computes the dual DNA Mash + 6-frame reduced-alphabet protein AAI pairwise distance matrix.
///
/// Distance units are Mash nucleotide substitutions per site at close divergence (`d_dna <= 0.15`),
/// smoothly transitioning across `0.15..0.25` into 6-frame Murphy-10 protein AAI distance at deep
/// divergence where canonical DNA k-mers saturate.
pub fn pairwise_genome_distances(sketches: &[GenomeSketch], cfg: &GenomeConfig) -> DistanceMatrix {
    let n = sketches.len();
    let names: Vec<String> = sketches.iter().map(|s| s.name.clone()).collect();
    let mut dm = DistanceMatrix::new(names);
    if n < 2 {
        return dm;
    }

    let dna_refs: Vec<&[u64]> = sketches.iter().map(|s| s.dna_hashes.as_slice()).collect();
    let aa_refs: Vec<&[u64]> = sketches.iter().map(|s| s.aa_hashes.as_slice()).collect();

    let inter_dna = count_pairwise_intersections(&dna_refs);
    let inter_aa = count_pairwise_intersections(&aa_refs);

    let dna_k = cfg.dna_k as f64;
    let aa_k = cfg.aa_k as f64;
    const MAX_DIST: f64 = 1.5;

    for i in 0..n {
        let sa_dna = sketches[i].dna_hashes.len() as f64;
        let sa_aa = sketches[i].aa_hashes.len() as f64;
        for j in (i + 1)..n {
            let sb_dna = sketches[j].dna_hashes.len() as f64;
            let sb_aa = sketches[j].aa_hashes.len() as f64;

            // Symmetrized intersection count (upper + lower triangle in case posting order varied).
            let idna = (inter_dna[i * n + j] + inter_dna[j * n + i]) as f64;
            let iaa = (inter_aa[i * n + j] + inter_aa[j * n + i]) as f64;

            // 1. Protein reduced-AAI distance: d_aai = -(1/k_aa) * ln(Ochiai_aa).
            let geom_aa = (sa_aa * sb_aa).sqrt();
            let d_aai = if geom_aa <= 0.0 {
                MAX_DIST
            } else if iaa >= geom_aa {
                0.0
            } else if iaa > 0.0 {
                let ochiai = (iaa / geom_aa).clamp(1e-12, 1.0);
                (-(ochiai.ln()) / aa_k).clamp(0.0, MAX_DIST)
            } else {
                // Smooth Laplace pseudocount when no protein k-mers are shared.
                let pseudo = (0.25 / (geom_aa + 1.0)).clamp(1e-12, 1.0);
                (-(pseudo.ln()) / aa_k).clamp(0.0, MAX_DIST)
            };

            // 2. Canonical DNA k-mer Mash distance (substitutions per nucleotide site).
            // Use Mash directly at close divergence and transition smoothly to AAI as DNA k-mers saturate.
            let d_combined = if idna >= 3.0 && sa_dna > 0.0 && sb_dna > 0.0 {
                let union = (sa_dna + sb_dna - idna).max(1.0);
                let jaccard = (idna / union).clamp(1e-12, 1.0);
                let mash_term = (2.0 * jaccard) / (1.0 + jaccard);
                let d_dna = (-(mash_term.ln()) / dna_k).clamp(0.0, MAX_DIST);
                if d_dna < 0.25 {
                    let fade = ((0.25 - d_dna) / 0.10).clamp(0.0, 1.0);
                    let conf = idna / (idna + 10.0);
                    let w_dna = fade * conf;
                    let d_deep = d_aai.max(d_dna);
                    w_dna * d_dna + (1.0 - w_dna) * d_deep
                } else {
                    d_aai.max(d_dna)
                }
            } else {
                d_aai
            };

            dm.set_sym(i, j, d_combined);
        }
    }

    dm
}
