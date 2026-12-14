use std::collections::{BTreeMap, HashMap};
use std::fs::{self, File};
use std::io::{self, BufWriter, Write};
use std::path::Path;
use std::sync::{Arc, Mutex};
use std::thread;

use crate::bam::{AlignHeader, AlignRecord, AlignSource, BaiIndex, BamReader, ReadRecordStatus};
use crate::fasta::FastaContig;
use crate::pileup::{accumulate_record, ProfileConfig};

/// Compact 1-byte-per-base site encoding for exact conANI and popANI comparison.
/// Bit layout: bits `0..4` = present allele mask (A,C,G,T), bits `4..6` = consensus base `0..4`,
/// bit `6` = covered (`depth >= min_depth`), bit `7` = biallelic SNV present.
const SITE_COVERED: u8 = 1 << 6;
const SITE_IS_SNV: u8 = 1 << 7;

/// Per-contig popANI and conANI comparison metrics.
#[derive(Clone, Debug)]
pub struct ContigCompare {
    pub contig: String,
    pub bin: String,
    pub length: usize,
    pub compared_bases: u64,
    pub percent_compared: f64,
    pub con_diffs: u64,
    pub con_ani: f64,
    pub pop_diffs: u64,
    pub pop_ani: f64,
    pub shared_snvs: u64,
    pub same_strain: bool,
}

/// Per-bin aggregated popANI and conANI comparison metrics.
#[derive(Clone, Debug)]
pub struct BinCompare {
    pub bin: String,
    pub n_contigs: usize,
    pub total_bp: u64,
    pub compared_bases: u64,
    pub percent_compared: f64,
    pub con_diffs: u64,
    pub con_ani: f64,
    pub pop_diffs: u64,
    pub pop_ani: f64,
    pub shared_snvs: u64,
    pub same_strain: bool,
}

/// Complete pairwise BAM comparison result.
#[derive(Clone, Debug)]
pub struct CompareResult {
    pub contigs: Vec<ContigCompare>,
    pub bins: Vec<BinCompare>,
}

/// Encodes one contig's `[A, C, G, T]` pileup into compact 1-byte/bp allele summaries.
fn encode_contig_sites(counts: &[[u32; 4]], cfg: &ProfileConfig) -> Vec<u8> {
    let mut out = vec![0u8; counts.len()];
    for (i, c) in counts.iter().enumerate() {
        let d = (c[0] as u64) + (c[1] as u64) + (c[2] as u64) + (c[3] as u64);
        if (d as usize) < cfg.min_depth {
            continue;
        }
        let df = d as f64;
        // Deterministic consensus allele (ties break A < C < G < T).
        let mut best_b = 0usize;
        let mut best_c = c[0];
        for b in 1..4 {
            if c[b] > best_c {
                best_c = c[b];
                best_b = b;
            }
        }

        let mut mask: u8 = 1 << best_b;
        let mut present_cnt = 0usize;
        for b in 0..4 {
            let cnt = c[b] as usize;
            if cnt >= cfg.min_minor_count && (cnt as f64 / df) >= cfg.min_vaf {
                mask |= 1 << b;
                present_cnt += 1;
            }
        }

        let mut code = SITE_COVERED | ((best_b as u8) << 4) | mask;
        if present_cnt == 2 {
            code |= SITE_IS_SNV;
        }
        out[i] = code;
    }
    out
}

/// Compares two encoded site vectors for one contig, returning exact `conANI` and `popANI`.
fn compare_encoded_sites(
    contig: &str,
    bin: &str,
    length: usize,
    s1: &[u8],
    s2: &[u8],
) -> ContigCompare {
    let n = s1.len().min(s2.len()).min(length);
    let mut compared_bases = 0u64;
    let mut con_diffs = 0u64;
    let mut pop_diffs = 0u64;
    let mut shared_snvs = 0u64;

    for i in 0..n {
        let a = s1[i];
        let b = s2[i];
        if (a & SITE_COVERED) == 0 || (b & SITE_COVERED) == 0 {
            continue;
        }
        compared_bases += 1;
        let cons1 = (a >> 4) & 0x3;
        let cons2 = (b >> 4) & 0x3;
        if cons1 != cons2 {
            con_diffs += 1;
        }
        let mask1 = a & 0x0F;
        let mask2 = b & 0x0F;
        if (mask1 & mask2) == 0 {
            pop_diffs += 1;
        }
        if (a & SITE_IS_SNV) != 0 && (b & SITE_IS_SNV) != 0 {
            shared_snvs += 1;
        }
    }

    let percent_compared = if length > 0 {
        compared_bases as f64 / length as f64
    } else {
        0.0
    };
    let con_ani = if compared_bases > 0 {
        (compared_bases - con_diffs) as f64 / compared_bases as f64
    } else {
        0.0
    };
    let pop_ani = if compared_bases > 0 {
        (compared_bases - pop_diffs) as f64 / compared_bases as f64
    } else {
        0.0
    };
    let same_strain = compared_bases >= 500 && pop_ani >= 0.99999;

    ContigCompare {
        contig: contig.to_string(),
        bin: bin.to_string(),
        length,
        compared_bases,
        percent_compared,
        con_diffs,
        con_ani,
        pop_diffs,
        pop_ani,
        shared_snvs,
        same_strain,
    }
}

/// Streams a single BAM/SAM into 1-byte/bp encoded site maps keyed by FASTA contig index.
fn build_encoded_map_streaming(
    bam_path: &Path,
    fasta_contigs: &[FastaContig],
    active_fasta: &[bool],
    cfg: &ProfileConfig,
) -> io::Result<HashMap<usize, Vec<u8>>> {
    let mut source = AlignSource::open(bam_path, cfg.threads)?;
    let header = source.header().clone();
    let n_refs = header.refs.len();
    let coord_sorted = header.coordinate_sorted;

    let mut ref_to_fasta: Vec<Option<usize>> = vec![None; n_refs];
    let mut target_mask = vec![false; n_refs];
    for (fi, fc) in fasta_contigs.iter().enumerate() {
        if !active_fasta[fi] {
            continue;
        }
        if let Some(&rid) = header.name_to_id.get(&fc.name) {
            ref_to_fasta[rid] = Some(fi);
            target_mask[rid] = true;
        }
    }

    let mut rec = AlignRecord::default();
    let mut encoded: HashMap<usize, Vec<u8>> = HashMap::new();

    if coord_sorted {
        let mut active_rid: Option<usize> = None;
        let mut counts: Vec<[u32; 4]> = Vec::new();
        loop {
            match source.read_next(cfg.min_mapq, &target_mask, &mut rec)? {
                ReadRecordStatus::Record => {
                    let rid = rec.ref_id;
                    if active_rid != Some(rid) {
                        if let Some(prev_rid) = active_rid {
                            if let Some(fi) = ref_to_fasta[prev_rid] {
                                encoded.insert(fi, encode_contig_sites(&counts, cfg));
                            }
                        }
                        if let Some(fi) = ref_to_fasta[rid] {
                            counts.clear();
                            counts.resize(fasta_contigs[fi].seq.len(), [0u32; 4]);
                            active_rid = Some(rid);
                        }
                    }
                    if let Some(fi) = ref_to_fasta[rid] {
                        accumulate_record(&rec, &fasta_contigs[fi].seq, cfg.min_baseq, &mut counts);
                    }
                }
                ReadRecordStatus::Filtered { .. } => {}
                ReadRecordStatus::Eof => break,
            }
        }
        if let Some(prev_rid) = active_rid {
            if let Some(fi) = ref_to_fasta[prev_rid] {
                encoded.insert(fi, encode_contig_sites(&counts, cfg));
            }
        }
    } else {
        let mut pileups: HashMap<usize, Vec<[u32; 4]>> = HashMap::new();
        loop {
            match source.read_next(cfg.min_mapq, &target_mask, &mut rec)? {
                ReadRecordStatus::Record => {
                    let rid = rec.ref_id;
                    if let Some(fi) = ref_to_fasta[rid] {
                        let seq = &fasta_contigs[fi].seq;
                        let buf = pileups
                            .entry(fi)
                            .or_insert_with(|| vec![[0u32; 4]; seq.len()]);
                        accumulate_record(&rec, seq, cfg.min_baseq, buf);
                    }
                }
                ReadRecordStatus::Filtered { .. } => {}
                ReadRecordStatus::Eof => break,
            }
        }
        for (fi, buf) in pileups {
            encoded.insert(fi, encode_contig_sites(&buf, cfg));
        }
    }

    Ok(encoded)
}

/// Reads and encodes a single contig from an indexed BAM via BAI virtual-offset seeking.
fn encode_single_contig_bai(
    bam_path: &Path,
    header: &AlignHeader,
    bai: &BaiIndex,
    rid: usize,
    ref_seq: &[u8],
    cfg: &ProfileConfig,
    mask: &mut [bool],
    counts: &mut Vec<[u32; 4]>,
    rec: &mut AlignRecord,
) -> io::Result<Vec<u8>> {
    let voff = match bai.ref_min_voffset[rid] {
        Some(v) => v,
        None => return Ok(Vec::new()),
    };
    counts.clear();
    counts.resize(ref_seq.len(), [0u32; 4]);
    mask[rid] = true;
    let mut reader = BamReader::open_at_voffset(bam_path, header.clone(), voff)?;
    let mut seen_target = false;
    loop {
        match reader.read_next(cfg.min_mapq, mask, rec)? {
            ReadRecordStatus::Record => {
                seen_target = true;
                accumulate_record(rec, ref_seq, cfg.min_baseq, counts);
            }
            ReadRecordStatus::Filtered { ref_id } => {
                if ref_id < 0 || (ref_id as usize) > rid {
                    break;
                }
                if seen_target && (ref_id as usize) != rid {
                    break;
                }
            }
            ReadRecordStatus::Eof => break,
        }
    }
    mask[rid] = false;
    Ok(encode_contig_sites(counts, cfg))
}

/// Compares two BAM/SAM files against a shared assembly, computing exact `conANI` and `popANI`.
pub fn run_compare(
    bam1_path: &Path,
    bam2_path: &Path,
    fasta_contigs: &[FastaContig],
    bins_map: &HashMap<String, String>,
    cfg: &ProfileConfig,
) -> io::Result<CompareResult> {
    let active_fasta: Vec<bool> = fasta_contigs
        .iter()
        .map(|fc| !cfg.only_binned || bins_map.is_empty() || bins_map.contains_key(&fc.name))
        .collect();
    let active_indices: Vec<usize> = active_fasta
        .iter()
        .enumerate()
        .filter_map(|(i, &ok)| ok.then_some(i))
        .collect();

    let src1 = AlignSource::open(bam1_path, 1)?;
    let src2 = AlignSource::open(bam2_path, 1)?;
    let hdr1 = src1.header().clone();
    let hdr2 = src2.header().clone();
    let bai1 = if src1.is_bam() {
        BaiIndex::load_for_bam(bam1_path)
    } else {
        None
    };
    let bai2 = if src2.is_bam() {
        BaiIndex::load_for_bam(bam2_path)
    } else {
        None
    };
    drop(src1);
    drop(src2);

    let use_bai = bai1.as_ref().is_some_and(|b1| {
        bai2.as_ref().is_some_and(|b2| {
            hdr1.coordinate_sorted
                && hdr2.coordinate_sorted
                && b1.ref_min_voffset.len() == hdr1.refs.len()
                && b2.ref_min_voffset.len() == hdr2.refs.len()
                && (active_indices.len() * 2 < hdr1.refs.len()
                    || (cfg.threads > 1 && active_indices.len() >= 2))
        })
    });

    let mut contig_results = if use_bai {
        let b1 = bai1.as_ref().unwrap();
        let b2 = bai2.as_ref().unwrap();
        let n_workers = cfg.threads.max(1).min(active_indices.len().max(1));
        let queue = Arc::new(Mutex::new(active_indices.clone()));
        let results: Arc<Mutex<Vec<(usize, ContigCompare)>>> =
            Arc::new(Mutex::new(Vec::with_capacity(active_indices.len())));
        let first_err: Arc<Mutex<Option<io::Error>>> = Arc::new(Mutex::new(None));

        let hdr1_ref = &hdr1;
        let hdr2_ref = &hdr2;
        thread::scope(|scope| {
            for _ in 0..n_workers {
                let queue = Arc::clone(&queue);
                let results = Arc::clone(&results);
                let first_err = Arc::clone(&first_err);
                scope.spawn(move || {
                    let mut mask1 = vec![false; hdr1_ref.refs.len()];
                    let mut mask2 = vec![false; hdr2_ref.refs.len()];
                    let mut counts: Vec<[u32; 4]> = Vec::new();
                    let mut rec = AlignRecord::default();
                    loop {
                        let fi = {
                            let mut q = queue.lock().unwrap();
                            match q.pop() {
                                Some(v) => v,
                                None => break,
                            }
                        };
                        if first_err.lock().unwrap().is_some() {
                            break;
                        }
                        let fc = &fasta_contigs[fi];
                        let bin = bins_map
                            .get(&fc.name)
                            .map(|s| s.as_str())
                            .unwrap_or("unbinned");
                        let s1 = match hdr1_ref.name_to_id.get(&fc.name) {
                            Some(&rid) => match encode_single_contig_bai(
                                bam1_path,
                                hdr1_ref,
                                b1,
                                rid,
                                &fc.seq,
                                cfg,
                                &mut mask1,
                                &mut counts,
                                &mut rec,
                            ) {
                                Ok(v) => v,
                                Err(e) => {
                                    *first_err.lock().unwrap() = Some(e);
                                    break;
                                }
                            },
                            None => Vec::new(),
                        };
                        let s2 = match hdr2_ref.name_to_id.get(&fc.name) {
                            Some(&rid) => match encode_single_contig_bai(
                                bam2_path,
                                hdr2_ref,
                                b2,
                                rid,
                                &fc.seq,
                                cfg,
                                &mut mask2,
                                &mut counts,
                                &mut rec,
                            ) {
                                Ok(v) => v,
                                Err(e) => {
                                    *first_err.lock().unwrap() = Some(e);
                                    break;
                                }
                            },
                            None => Vec::new(),
                        };
                        let cmp = compare_encoded_sites(&fc.name, bin, fc.seq.len(), &s1, &s2);
                        results.lock().unwrap().push((fi, cmp));
                    }
                });
            }
        });

        if let Some(e) = first_err.lock().unwrap().take() {
            return Err(e);
        }
        let mut pairs = Arc::try_unwrap(results).unwrap().into_inner().unwrap();
        pairs.sort_by_key(|(fi, _)| *fi);
        pairs.into_iter().map(|(_, c)| c).collect::<Vec<_>>()
    } else {
        // Encode BAM1 and BAM2 in parallel when threads >= 2.
        let (map1, map2) = if cfg.threads >= 2 {
            let mut cfg_half = cfg.clone();
            cfg_half.threads = (cfg.threads / 2).max(1);
            thread::scope(|scope| {
                let h1 = scope.spawn(|| {
                    build_encoded_map_streaming(bam1_path, fasta_contigs, &active_fasta, &cfg_half)
                });
                let h2 = scope.spawn(|| {
                    build_encoded_map_streaming(bam2_path, fasta_contigs, &active_fasta, &cfg_half)
                });
                let r1 = h1.join().unwrap()?;
                let r2 = h2.join().unwrap()?;
                Ok::<_, io::Error>((r1, r2))
            })?
        } else {
            let r1 = build_encoded_map_streaming(bam1_path, fasta_contigs, &active_fasta, cfg)?;
            let r2 = build_encoded_map_streaming(bam2_path, fasta_contigs, &active_fasta, cfg)?;
            (r1, r2)
        };

        let empty: Vec<u8> = Vec::new();
        active_indices
            .iter()
            .map(|&fi| {
                let fc = &fasta_contigs[fi];
                let bin = bins_map
                    .get(&fc.name)
                    .map(|s| s.as_str())
                    .unwrap_or("unbinned");
                let s1 = map1.get(&fi).unwrap_or(&empty);
                let s2 = map2.get(&fi).unwrap_or(&empty);
                compare_encoded_sites(&fc.name, bin, fc.seq.len(), s1, s2)
            })
            .collect()
    };

    // Aggregate per-bin comparisons.
    struct Acc {
        n_contigs: usize,
        total_bp: u64,
        compared_bases: u64,
        con_diffs: u64,
        pop_diffs: u64,
        shared_snvs: u64,
    }
    let mut by_bin: BTreeMap<String, Acc> = BTreeMap::new();
    for c in &contig_results {
        if c.bin.is_empty() || c.bin == "unbinned" {
            continue;
        }
        let e = by_bin.entry(c.bin.clone()).or_insert(Acc {
            n_contigs: 0,
            total_bp: 0,
            compared_bases: 0,
            con_diffs: 0,
            pop_diffs: 0,
            shared_snvs: 0,
        });
        e.n_contigs += 1;
        e.total_bp += c.length as u64;
        e.compared_bases += c.compared_bases;
        e.con_diffs += c.con_diffs;
        e.pop_diffs += c.pop_diffs;
        e.shared_snvs += c.shared_snvs;
    }

    let mut bins = Vec::with_capacity(by_bin.len());
    for (bin, a) in by_bin {
        let percent_compared = if a.total_bp > 0 {
            a.compared_bases as f64 / a.total_bp as f64
        } else {
            0.0
        };
        let con_ani = if a.compared_bases > 0 {
            (a.compared_bases - a.con_diffs) as f64 / a.compared_bases as f64
        } else {
            0.0
        };
        let pop_ani = if a.compared_bases > 0 {
            (a.compared_bases - a.pop_diffs) as f64 / a.compared_bases as f64
        } else {
            0.0
        };
        let same_strain = a.compared_bases >= 500 && pop_ani >= 0.99999;
        bins.push(BinCompare {
            bin,
            n_contigs: a.n_contigs,
            total_bp: a.total_bp,
            compared_bases: a.compared_bases,
            percent_compared,
            con_diffs: a.con_diffs,
            con_ani,
            pop_diffs: a.pop_diffs,
            pop_ani,
            shared_snvs: a.shared_snvs,
            same_strain,
        });
    }

    contig_results.shrink_to_fit();
    Ok(CompareResult {
        contigs: contig_results,
        bins,
    })
}

/// Writes `contig_compare.tsv` and `bin_compare.tsv` to `outdir`.
pub fn write_compare_outputs(outdir: &Path, result: &CompareResult) -> io::Result<()> {
    fs::create_dir_all(outdir)?;

    {
        let mut w = BufWriter::new(File::create(outdir.join("contig_compare.tsv"))?);
        writeln!(
            w,
            "contig\tbin\tlength\tcompared_bases\tpercent_compared\tcon_diffs\tconANI\tpop_diffs\tpopANI\tshared_snvs\tsame_strain"
        )?;
        for c in &result.contigs {
            writeln!(
                w,
                "{}\t{}\t{}\t{}\t{:.4}\t{}\t{:.6}\t{}\t{:.6}\t{}\t{}",
                c.contig,
                c.bin,
                c.length,
                c.compared_bases,
                c.percent_compared,
                c.con_diffs,
                c.con_ani,
                c.pop_diffs,
                c.pop_ani,
                c.shared_snvs,
                c.same_strain,
            )?;
        }
    }

    {
        let mut w = BufWriter::new(File::create(outdir.join("bin_compare.tsv"))?);
        writeln!(
            w,
            "bin\tn_contigs\ttotal_bp\tcompared_bases\tpercent_compared\tcon_diffs\tconANI\tpop_diffs\tpopANI\tshared_snvs\tsame_strain"
        )?;
        for b in &result.bins {
            writeln!(
                w,
                "{}\t{}\t{}\t{}\t{:.4}\t{}\t{:.6}\t{}\t{:.6}\t{}\t{}",
                b.bin,
                b.n_contigs,
                b.total_bp,
                b.compared_bases,
                b.percent_compared,
                b.con_diffs,
                b.con_ani,
                b.pop_diffs,
                b.pop_ani,
                b.shared_snvs,
                b.same_strain,
            )?;
        }
    }

    Ok(())
}
