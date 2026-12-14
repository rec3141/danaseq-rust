use std::collections::HashMap;
use std::io::{self, BufRead, BufReader};
use std::path::Path;

use crate::bam::compute_identity;
use crate::depth::{
    AutoIdDecision, AutoIdProbe, ContigMeta, DepthAccumulator, DepthConfig, MinIdPolicy,
    SampleDepthResult,
};
use crate::zlib::open_maybe_gz;

/// Parses a SAM text CIGAR string (`100M2D50M`) into `(aligned_len, eq_len, x_len, indels, query_total)`.
fn parse_text_cigar_metrics(cigar: &str) -> (usize, usize, usize, usize, usize) {
    let mut aligned_len = 0usize;
    let mut eq_len = 0usize;
    let mut x_len = 0usize;
    let mut indels = 0usize;
    let mut query_total = 0usize;
    let mut num = 0usize;

    for b in cigar.bytes() {
        if b.is_ascii_digit() {
            num = num * 10 + (b - b'0') as usize;
        } else {
            match b {
                b'M' => {
                    aligned_len += num;
                    query_total += num;
                }
                b'I' => {
                    aligned_len += num;
                    indels += num;
                    query_total += num;
                }
                b'D' => {
                    aligned_len += num;
                    indels += num;
                }
                b'S' | b'H' => {
                    query_total += num;
                }
                b'=' => {
                    aligned_len += num;
                    eq_len += num;
                    query_total += num;
                }
                b'X' => {
                    aligned_len += num;
                    x_len += num;
                    query_total += num;
                }
                _ => {}
            }
            num = 0;
        }
    }
    (aligned_len, eq_len, x_len, indels, query_total)
}

/// Applies a text CIGAR string (`M/=/X` coalesced across `I`) to a contig difference array.
fn apply_text_cigar_to_diff(cigar: &str, start_pos: usize, contig_len: usize, diff: &mut [i32]) {
    let mut ref_pos = start_pos;
    let mut seg_start = start_pos;
    let mut in_seg = false;
    let mut num = 0usize;

    for b in cigar.bytes() {
        if b.is_ascii_digit() {
            num = num * 10 + (b - b'0') as usize;
        } else {
            match b {
                b'M' | b'=' | b'X' => {
                    if !in_seg {
                        seg_start = ref_pos;
                        in_seg = true;
                    }
                    ref_pos += num;
                }
                b'D' | b'N' => {
                    if in_seg {
                        emit_interval(seg_start, ref_pos, contig_len, diff);
                        in_seg = false;
                    }
                    ref_pos += num;
                }
                _ => {}
            }
            num = 0;
        }
    }
    if in_seg {
        emit_interval(seg_start, ref_pos, contig_len, diff);
    }
}

#[inline]
fn emit_interval(start: usize, end: usize, contig_len: usize, diff: &mut [i32]) {
    if start < contig_len && end > start {
        let clamped_end = end.min(contig_len);
        diff[start] += 1;
        diff[clamped_end] -= 1;
    }
}

fn parse_sam_tags<'a, I: Iterator<Item = &'a str>>(tags: I) -> (Option<u32>, Option<f32>) {
    let mut nm: Option<u32> = None;
    let mut de: Option<f32> = None;
    for tok in tags {
        if let Some(rest) = tok.strip_prefix("NM:i:") {
            if let Ok(v) = rest.parse::<i64>() {
                nm = Some(v.max(0) as u32);
            }
        } else if let Some(rest) = tok.strip_prefix("de:f:") {
            if let Ok(v) = rest.parse::<f32>() {
                de = Some(v);
            }
        }
        if nm.is_some() {
            break;
        }
    }
    (nm, de)
}

fn probe_sam_auto_id(
    path: &Path,
    cfg: DepthConfig,
    max_samples: usize,
) -> io::Result<AutoIdDecision> {
    let reader = BufReader::with_capacity(262144, open_maybe_gz(path)?);
    let flag_mask: u16 = if cfg.exclude_supplementary {
        0x4 | 0x100 | 0x200 | 0x400 | 0x800
    } else {
        0x4 | 0x100 | 0x200 | 0x400
    };
    let mut probe = AutoIdProbe::new(max_samples);

    for line_res in reader.lines() {
        if probe.is_full() {
            break;
        }
        let line = line_res?;
        if line.is_empty() || line.starts_with('@') {
            continue;
        }
        let mut fields = line.split('\t');
        let _qname = fields.next();
        let flag: u16 = match fields.next().and_then(|s| s.parse().ok()) {
            Some(v) => v,
            None => continue,
        };
        let rname = match fields.next() {
            Some(s) if s != "*" => s,
            _ => continue,
        };
        let _ = rname;
        let pos: usize = match fields.next().and_then(|s| s.parse().ok()) {
            Some(v) if v > 0 => v,
            _ => continue,
        };
        let _ = pos;
        let mapq: u8 = match fields.next().and_then(|s| s.parse().ok()) {
            Some(v) => v,
            None => continue,
        };
        if (flag & flag_mask) != 0 || mapq < cfg.min_mapq {
            continue;
        }
        let cigar = match fields.next() {
            Some(s) if s != "*" => s,
            _ => continue,
        };
        let _rnext = fields.next();
        let _pnext = fields.next();
        let _tlen = fields.next();
        let seq = fields.next().unwrap_or("*");
        let _qual = fields.next();
        let (nm, de) = parse_sam_tags(fields);

        let (aligned_len, eq_len, x_len, indels, query_total) = parse_text_cigar_metrics(cigar);
        if aligned_len == 0 {
            continue;
        }
        let id = compute_identity(aligned_len, eq_len, x_len, indels, nm, de);
        let read_len = if seq != "*" { seq.len() } else { query_total };
        probe.push(read_len, id);
    }

    Ok(probe.decide())
}

/// Processes a SAM (or `.sam.gz`) alignment file into per-contig depth, variance, and breadth.
pub fn process_sam(path: &Path, cfg: DepthConfig) -> io::Result<SampleDepthResult> {
    let label = path
        .file_name()
        .map(|s| s.to_string_lossy().into_owned())
        .unwrap_or_else(|| path.to_string_lossy().into_owned());

    let min_id = match cfg.min_id {
        MinIdPolicy::Fixed(v) => v,
        MinIdPolicy::Auto => {
            let dec = probe_sam_auto_id(path, cfg, 2000)?;
            eprintln!(
                "[covdepth-rs] auto --min-id for {}: sampled {} reads (median_len={} bp, median_id={:.4}) -> min_id={:.2}",
                label, dec.sampled_reads, dec.median_read_len, dec.median_identity, dec.chosen_min_id
            );
            dec.chosen_min_id
        }
    };

    let mut reader = BufReader::with_capacity(262144, open_maybe_gz(path)?);
    let mut contigs: Vec<ContigMeta> = Vec::new();
    let mut name_to_tid: HashMap<String, usize> = HashMap::new();
    let mut coordinate_sorted = false;
    let mut first_align_line: Option<String> = None;

    let mut line = String::new();
    loop {
        line.clear();
        if reader.read_line(&mut line)? == 0 {
            break;
        }
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        if trimmed.is_empty() {
            continue;
        }
        if let Some(rest) = trimmed.strip_prefix('@') {
            if rest.starts_with("HD\t") {
                if rest.split('\t').any(|tok| tok == "SO:coordinate") {
                    coordinate_sorted = true;
                }
            } else if rest.starts_with("SQ\t") {
                let mut sn: Option<String> = None;
                let mut ln: Option<usize> = None;
                for tok in rest.split('\t').skip(1) {
                    if let Some(v) = tok.strip_prefix("SN:") {
                        sn = Some(v.to_string());
                    } else if let Some(v) = tok.strip_prefix("LN:") {
                        ln = v.parse().ok();
                    }
                }
                if let (Some(name), Some(len)) = (sn, ln) {
                    let tid = contigs.len();
                    name_to_tid.insert(name.clone(), tid);
                    contigs.push(ContigMeta { name, len });
                }
            }
        } else {
            first_align_line = Some(trimmed.to_string());
            break;
        }
    }

    let contig_lens: Vec<usize> = contigs.iter().map(|c| c.len).collect();
    let mut acc = DepthAccumulator::new(contigs, cfg.end_trim, coordinate_sorted);

    let flag_mask: u16 = if cfg.exclude_supplementary {
        0x4 | 0x100 | 0x200 | 0x400 | 0x800
    } else {
        0x4 | 0x100 | 0x200 | 0x400
    };

    let mut reads_total: u64 = 0;
    let mut reads_passed: u64 = 0;

    let mut process_line = |rec_line: &str| -> io::Result<()> {
        if rec_line.is_empty() || rec_line.starts_with('@') {
            return Ok(());
        }
        reads_total += 1;
        let mut fields = rec_line.split('\t');
        let _qname = fields.next();
        let flag: u16 = match fields.next().and_then(|s| s.parse().ok()) {
            Some(v) => v,
            None => return Ok(()),
        };
        let rname = match fields.next() {
            Some(s) if s != "*" => s,
            _ => return Ok(()),
        };
        let pos1: usize = match fields.next().and_then(|s| s.parse().ok()) {
            Some(v) if v > 0 => v,
            _ => return Ok(()),
        };
        let mapq: u8 = match fields.next().and_then(|s| s.parse().ok()) {
            Some(v) => v,
            None => return Ok(()),
        };
        if (flag & flag_mask) != 0 || mapq < cfg.min_mapq {
            return Ok(());
        }
        let tid = match name_to_tid.get(rname) {
            Some(&t) => t,
            None => return Ok(()),
        };
        let cigar = match fields.next() {
            Some(s) if s != "*" => s,
            _ => return Ok(()),
        };
        let _rnext = fields.next();
        let _pnext = fields.next();
        let _tlen = fields.next();
        let _seq = fields.next();
        let _qual = fields.next();
        let (nm, de) = parse_sam_tags(fields);

        let (aligned_len, eq_len, x_len, indels, _) = parse_text_cigar_metrics(cigar);
        if aligned_len == 0 {
            return Ok(());
        }
        let identity = compute_identity(aligned_len, eq_len, x_len, indels, nm, de);
        if identity + 1e-12 < min_id {
            return Ok(());
        }

        reads_passed += 1;
        let diff = acc.diff_for_contig(tid)?;
        apply_text_cigar_to_diff(cigar, pos1 - 1, contig_lens[tid], diff);
        Ok(())
    };

    if let Some(first) = first_align_line {
        process_line(&first)?;
    }
    loop {
        line.clear();
        if reader.read_line(&mut line)? == 0 {
            break;
        }
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        process_line(trimmed)?;
    }

    let (contigs, stats) = acc.finish();
    Ok(SampleDepthResult {
        label,
        contigs,
        stats,
        has_complete_header: true,
        chosen_min_id: min_id,
        reads_total,
        reads_passed,
    })
}

fn parse_paf_tags<'a, I: Iterator<Item = &'a str>>(
    tags: I,
) -> (Option<u8>, Option<u32>, Option<&'a str>) {
    let mut tp: Option<u8> = None;
    let mut nm: Option<u32> = None;
    let mut cg: Option<&'a str> = None;

    for tok in tags {
        if let Some(rest) = tok.strip_prefix("tp:A:") {
            tp = rest.as_bytes().first().copied();
        } else if let Some(rest) = tok.strip_prefix("NM:i:") {
            if let Ok(v) = rest.parse::<i64>() {
                nm = Some(v.max(0) as u32);
            }
        } else if let Some(rest) = tok.strip_prefix("cg:Z:") {
            cg = Some(rest);
        }
    }
    (tp, nm, cg)
}

fn probe_paf_auto_id(
    path: &Path,
    cfg: DepthConfig,
    max_samples: usize,
) -> io::Result<AutoIdDecision> {
    let reader = BufReader::with_capacity(262144, open_maybe_gz(path)?);
    let mut probe = AutoIdProbe::new(max_samples);

    for line_res in reader.lines() {
        if probe.is_full() {
            break;
        }
        let line = line_res?;
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let mut fields = line.split('\t');
        let _qname = fields.next();
        let qlen: usize = match fields.next().and_then(|s| s.parse().ok()) {
            Some(v) => v,
            None => continue,
        };
        let _qstart = fields.next();
        let _qend = fields.next();
        let _strand = fields.next();
        let _tname = fields.next();
        let _tlen = fields.next();
        let _tstart = fields.next();
        let _tend = fields.next();
        let nmatch: usize = match fields.next().and_then(|s| s.parse().ok()) {
            Some(v) => v,
            None => continue,
        };
        let alnlen: usize = match fields.next().and_then(|s| s.parse().ok()) {
            Some(v) if v > 0 => v,
            _ => continue,
        };
        let mapq: u8 = match fields.next().and_then(|s| s.parse().ok()) {
            Some(v) => v,
            None => continue,
        };
        if mapq < cfg.min_mapq {
            continue;
        }
        let (tp, nm, _cg) = parse_paf_tags(fields);
        if tp == Some(b'S') {
            continue;
        }
        if cfg.exclude_supplementary && tp == Some(b'I') {
            continue;
        }
        let id = match nm {
            Some(nm_val) => (1.0 - (nm_val as f64) / (alnlen as f64)).clamp(0.0, 1.0),
            None => ((nmatch as f64) / (alnlen as f64)).clamp(0.0, 1.0),
        };
        probe.push(qlen, id);
    }

    Ok(probe.decide())
}

/// Processes a PAF (or `.paf.gz`) alignment file into per-contig depth, variance, and breadth.
/// When `ref_contigs` is supplied (e.g. from `--fasta`), contig ordering and zero-depth contigs are preserved.
pub fn process_paf(
    path: &Path,
    cfg: DepthConfig,
    ref_contigs: Option<&[ContigMeta]>,
) -> io::Result<SampleDepthResult> {
    let label = path
        .file_name()
        .map(|s| s.to_string_lossy().into_owned())
        .unwrap_or_else(|| path.to_string_lossy().into_owned());

    let min_id = match cfg.min_id {
        MinIdPolicy::Fixed(v) => v,
        MinIdPolicy::Auto => {
            let dec = probe_paf_auto_id(path, cfg, 2000)?;
            eprintln!(
                "[covdepth-rs] auto --min-id for {}: sampled {} reads (median_len={} bp, median_id={:.4}) -> min_id={:.2}",
                label, dec.sampled_reads, dec.median_read_len, dec.median_identity, dec.chosen_min_id
            );
            dec.chosen_min_id
        }
    };

    let mut contigs: Vec<ContigMeta> = Vec::new();
    let mut name_to_tid: HashMap<String, usize> = HashMap::new();
    let mut diffs: Vec<Vec<i32>> = Vec::new();

    if let Some(rc) = ref_contigs {
        contigs.reserve(rc.len());
        diffs.reserve(rc.len());
        for c in rc {
            let tid = contigs.len();
            name_to_tid.insert(c.name.clone(), tid);
            contigs.push(c.clone());
            diffs.push(Vec::new());
        }
    }

    let mut reader = BufReader::with_capacity(262144, open_maybe_gz(path)?);
    let mut line = String::new();
    let mut reads_total: u64 = 0;
    let mut reads_passed: u64 = 0;

    loop {
        line.clear();
        if reader.read_line(&mut line)? == 0 {
            break;
        }
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        reads_total += 1;

        let mut fields = trimmed.split('\t');
        let _qname = fields.next();
        let _qlen = fields.next();
        let _qstart = fields.next();
        let _qend = fields.next();
        let _strand = fields.next();
        let tname = match fields.next() {
            Some(s) => s,
            None => continue,
        };
        let tlen: usize = match fields.next().and_then(|s| s.parse().ok()) {
            Some(v) => v,
            None => continue,
        };
        let tstart: usize = match fields.next().and_then(|s| s.parse().ok()) {
            Some(v) => v,
            None => continue,
        };
        let tend: usize = match fields.next().and_then(|s| s.parse().ok()) {
            Some(v) => v,
            None => continue,
        };
        let nmatch: usize = match fields.next().and_then(|s| s.parse().ok()) {
            Some(v) => v,
            None => continue,
        };
        let alnlen: usize = match fields.next().and_then(|s| s.parse().ok()) {
            Some(v) if v > 0 => v,
            _ => continue,
        };
        let mapq: u8 = match fields.next().and_then(|s| s.parse().ok()) {
            Some(v) => v,
            None => continue,
        };
        if mapq < cfg.min_mapq {
            continue;
        }

        let (tp, nm, cg) = parse_paf_tags(fields);
        if tp == Some(b'S') {
            continue;
        }
        if cfg.exclude_supplementary && tp == Some(b'I') {
            continue;
        }

        let identity = match nm {
            Some(nm_val) => (1.0 - (nm_val as f64) / (alnlen as f64)).clamp(0.0, 1.0),
            None => ((nmatch as f64) / (alnlen as f64)).clamp(0.0, 1.0),
        };
        if identity + 1e-12 < min_id {
            continue;
        }

        let tid = match name_to_tid.get(tname) {
            Some(&t) => {
                if contigs[t].len != tlen {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "PAF target '{}' length mismatch: {} vs {}",
                            tname, contigs[t].len, tlen
                        ),
                    ));
                }
                t
            }
            None => {
                let t = contigs.len();
                name_to_tid.insert(tname.to_string(), t);
                contigs.push(ContigMeta {
                    name: tname.to_string(),
                    len: tlen,
                });
                diffs.push(Vec::new());
                t
            }
        };

        let clen = contigs[tid].len;
        let diff = &mut diffs[tid];
        if diff.is_empty() {
            diff.resize(clen + 1, 0);
        }

        reads_passed += 1;
        if let Some(cigar) = cg {
            apply_text_cigar_to_diff(cigar, tstart, clen, diff);
        } else {
            emit_interval(tstart, tend, clen, diff);
        }
    }

    let stats = diffs
        .iter()
        .enumerate()
        .map(|(tid, diff)| {
            if diff.is_empty() {
                Default::default()
            } else {
                crate::depth::finalize_diff_array(diff, contigs[tid].len, cfg.end_trim)
            }
        })
        .collect();

    Ok(SampleDepthResult {
        label,
        contigs,
        stats,
        has_complete_header: ref_contigs.is_some(),
        chosen_min_id: min_id,
        reads_total,
        reads_passed,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;
    use std::time::{SystemTime, UNIX_EPOCH};

    #[test]
    fn sam_and_paf_depth_extraction() {
        let ts = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let sam_path = std::env::temp_dir().join(format!("covdepth_test_{}.sam", ts));
        let paf_path = std::env::temp_dir().join(format!("covdepth_test_{}.paf", ts));

        let sam = concat!(
            "@HD\tVN:1.6\tSO:coordinate\n",
            "@SQ\tSN:ctg1\tLN:500\n",
            "@SQ\tSN:ctg2\tLN:500\n",
            "r1\t0\tctg1\t151\t60\t100M\t*\t0\t0\t",
            "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\t",
            "IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\tNM:i:1\n",
            "r2\t0\tctg1\t151\t60\t100M\t*\t0\t0\t",
            "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\t",
            "IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\tNM:i:15\n",
        );
        fs::write(&sam_path, sam).unwrap();

        let cfg97 = DepthConfig {
            min_id: MinIdPolicy::Fixed(0.97),
            end_trim: 75,
            ..Default::default()
        };
        let sam_res = process_sam(&sam_path, cfg97).unwrap();
        assert_eq!(sam_res.reads_passed, 1);
        assert!((sam_res.stats[0].mean - (100.0 / 350.0)).abs() < 1e-9);
        assert_eq!(sam_res.stats[1].mean, 0.0);

        let paf = concat!(
            "r1\t2000\t0\t2000\t+\tctg1\t500\t150\t250\t88\t100\t60\ttp:A:P\tcg:Z:50M10D40M\n",
            "r2\t2000\t0\t2000\t+\tctg1\t500\t150\t250\t95\t100\t60\ttp:A:S\n",
        );
        fs::write(&paf_path, paf).unwrap();
        let ref_contigs = vec![
            ContigMeta {
                name: "ctg1".into(),
                len: 500,
            },
            ContigMeta {
                name: "ctg2".into(),
                len: 500,
            },
        ];
        let cfg_auto = DepthConfig {
            min_id: MinIdPolicy::Auto,
            end_trim: 75,
            ..Default::default()
        };
        let paf_res = process_paf(&paf_path, cfg_auto, Some(&ref_contigs)).unwrap();
        assert!((paf_res.chosen_min_id - 0.80).abs() < 1e-9);
        assert_eq!(paf_res.reads_passed, 1);
        // 50M10D40M covers 90 bases inside [75, 425) -> 90/350
        assert!((paf_res.stats[0].mean - (90.0 / 350.0)).abs() < 1e-9);
        assert_eq!(paf_res.stats[1].mean, 0.0);

        let _ = fs::remove_file(&sam_path);
        let _ = fs::remove_file(&paf_path);
    }

    #[test]
    fn swapped_order_multi_paf_without_fasta_aligns_by_contig_name() {
        use crate::depth::{write_breadth_tsv, write_jgi_depths};

        let ts = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let paf1_path = std::env::temp_dir().join(format!("covdepth_swap_paf1_{}.paf", ts));
        let paf2_path = std::env::temp_dir().join(format!("covdepth_swap_paf2_{}.paf", ts));
        let depth_path = std::env::temp_dir().join(format!("covdepth_swap_paf_d_{}.tsv", ts));
        let breadth_path = std::env::temp_dir().join(format!("covdepth_swap_paf_b_{}.tsv", ts));

        // PAF 1 encounters ctgA first (1 read), then ctgB (2 reads).
        let paf1 = concat!(
            "r1\t100\t0\t100\t+\tctgA\t500\t150\t250\t99\t100\t60\ttp:A:P\n",
            "r2\t100\t0\t100\t+\tctgB\t500\t150\t250\t99\t100\t60\ttp:A:P\n",
            "r3\t100\t0\t100\t+\tctgB\t500\t150\t250\t99\t100\t60\ttp:A:P\n",
        );
        // PAF 2 encounters ctgB first (4 reads), then ctgA (3 reads) — swapped order!
        let paf2 = concat!(
            "r1\t100\t0\t100\t+\tctgB\t500\t150\t250\t99\t100\t60\ttp:A:P\n",
            "r2\t100\t0\t100\t+\tctgB\t500\t150\t250\t99\t100\t60\ttp:A:P\n",
            "r3\t100\t0\t100\t+\tctgB\t500\t150\t250\t99\t100\t60\ttp:A:P\n",
            "r4\t100\t0\t100\t+\tctgB\t500\t150\t250\t99\t100\t60\ttp:A:P\n",
            "r5\t100\t0\t100\t+\tctgA\t500\t150\t250\t99\t100\t60\ttp:A:P\n",
            "r6\t100\t0\t100\t+\tctgA\t500\t150\t250\t99\t100\t60\ttp:A:P\n",
            "r7\t100\t0\t100\t+\tctgA\t500\t150\t250\t99\t100\t60\ttp:A:P\n",
        );
        fs::write(&paf1_path, paf1).unwrap();
        fs::write(&paf2_path, paf2).unwrap();

        let cfg = DepthConfig::default();
        let res1 = process_paf(&paf1_path, cfg, None).unwrap();
        let res2 = process_paf(&paf2_path, cfg, None).unwrap();

        write_jgi_depths(&[res1.clone(), res2.clone()], 0, Some(&depth_path)).unwrap();
        write_breadth_tsv(&[res1, res2], 0, &breadth_path).unwrap();

        // Interior window [75, 425) = 350 bp; each read covers 100 bp.
        // ctgA: paf1 = 100/350, paf2 = 300/350, total = 400/350
        // ctgB: paf1 = 200/350, paf2 = 400/350, total = 600/350
        let dtxt = fs::read_to_string(&depth_path).unwrap();
        let dlines: Vec<&str> = dtxt.lines().collect();
        assert_eq!(dlines.len(), 3);
        let a_cols: Vec<&str> = dlines[1].split('\t').collect();
        let b_cols: Vec<&str> = dlines[2].split('\t').collect();
        assert_eq!(a_cols[0], "ctgA");
        assert_eq!(b_cols[0], "ctgB");
        assert!((a_cols[3].parse::<f64>().unwrap() - 100.0 / 350.0).abs() < 1e-5);
        assert!((a_cols[5].parse::<f64>().unwrap() - 300.0 / 350.0).abs() < 1e-5);
        assert!((a_cols[2].parse::<f64>().unwrap() - 400.0 / 350.0).abs() < 1e-5);
        assert!((b_cols[3].parse::<f64>().unwrap() - 200.0 / 350.0).abs() < 1e-5);
        assert!((b_cols[5].parse::<f64>().unwrap() - 400.0 / 350.0).abs() < 1e-5);
        assert!((b_cols[2].parse::<f64>().unwrap() - 600.0 / 350.0).abs() < 1e-5);

        let btxt = fs::read_to_string(&breadth_path).unwrap();
        let blines: Vec<&str> = btxt.lines().collect();
        assert_eq!(blines.len(), 3);
        assert!(blines[1].starts_with("ctgA\t500\t0.200000\t0.000000\t0.000000\t0.200000\t0.000000\t0.000000"));
        assert!(blines[2].starts_with("ctgB\t500\t0.200000\t0.000000\t0.000000\t0.200000\t0.000000\t0.000000"));

        let _ = fs::remove_file(&paf1_path);
        let _ = fs::remove_file(&paf2_path);
        let _ = fs::remove_file(&depth_path);
        let _ = fs::remove_file(&breadth_path);
    }
}
