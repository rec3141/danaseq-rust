use std::io::{self, Read};
use std::path::Path;

use crate::depth::{
    AutoIdDecision, AutoIdProbe, ContigMeta, DepthAccumulator, DepthConfig, MinIdPolicy,
    SampleDepthResult,
};
use crate::zlib::open_bam_stream;

/// Parsed BAM header metadata.
pub struct BamHeader {
    pub contigs: Vec<ContigMeta>,
    pub coordinate_sorted: bool,
}

fn read_u32_le<R: Read>(r: &mut R) -> io::Result<u32> {
    let mut b = [0u8; 4];
    r.read_exact(&mut b)?;
    Ok(u32::from_le_bytes(b))
}

fn read_u32_le_or_eof<R: Read>(r: &mut R) -> io::Result<Option<u32>> {
    let mut b = [0u8; 4];
    let mut filled = 0usize;
    while filled < 4 {
        let n = r.read(&mut b[filled..])?;
        if n == 0 {
            if filled == 0 {
                return Ok(None);
            }
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "truncated BAM record size",
            ));
        }
        filled += n;
    }
    Ok(Some(u32::from_le_bytes(b)))
}

/// Parses the BAM binary header (`BAM\x01`, SAM header text, reference dictionary).
pub fn read_bam_header<R: Read>(r: &mut R) -> io::Result<BamHeader> {
    let mut magic = [0u8; 4];
    r.read_exact(&mut magic)?;
    if &magic != b"BAM\x01" {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid BAM magic header",
        ));
    }

    let l_text = read_u32_le(r)? as usize;
    let mut text = vec![0u8; l_text];
    if l_text > 0 {
        r.read_exact(&mut text)?;
    }

    let header_str = String::from_utf8_lossy(&text);
    let mut coordinate_sorted = false;
    for line in header_str.lines() {
        if line.starts_with("@HD\t") {
            if line.split('\t').any(|tok| tok == "SO:coordinate") {
                coordinate_sorted = true;
            }
            break;
        }
    }

    let n_ref = read_u32_le(r)? as usize;
    let mut contigs = Vec::with_capacity(n_ref);
    let mut name_buf = Vec::with_capacity(128);

    for _ in 0..n_ref {
        let l_name = read_u32_le(r)? as usize;
        name_buf.resize(l_name, 0);
        r.read_exact(&mut name_buf)?;
        let clean_len = name_buf
            .iter()
            .position(|&b| b == 0)
            .unwrap_or(name_buf.len());
        let name = String::from_utf8_lossy(&name_buf[..clean_len]).into_owned();
        let l_ref = read_u32_le(r)? as usize;
        contigs.push(ContigMeta { name, len: l_ref });
    }

    Ok(BamHeader {
        contigs,
        coordinate_sorted,
    })
}

/// Extracted auxiliary tags relevant to alignment identity and long-CIGAR decoding.
struct AuxExtract<'a> {
    nm: Option<u32>,
    de: Option<f32>,
    cg_bytes: Option<&'a [u8]>,
}

/// Scans BAM auxiliary tags for `NM` (edit distance), `de` (divergence), and optional `CG` long CIGAR.
#[inline]
fn scan_aux_tags<'a>(aux: &'a [u8], need_cg: bool) -> AuxExtract<'a> {
    let mut nm: Option<u32> = None;
    let mut de: Option<f32> = None;
    let mut cg_bytes: Option<&'a [u8]> = None;

    let mut p = 0usize;
    let len = aux.len();
    while p + 3 <= len {
        let t0 = aux[p];
        let t1 = aux[p + 1];
        let val_type = aux[p + 2];
        p += 3;

        let is_nm = t0 == b'N' && t1 == b'M';
        let is_de = t0 == b'd' && t1 == b'e';
        let is_cg = need_cg && t0 == b'C' && t1 == b'G';

        match val_type {
            b'A' => {
                p += 1;
            }
            b'c' => {
                if p + 1 > len {
                    break;
                }
                if is_nm {
                    nm = Some((aux[p] as i8).max(0) as u32);
                }
                p += 1;
            }
            b'C' => {
                if p + 1 > len {
                    break;
                }
                if is_nm {
                    nm = Some(aux[p] as u32);
                }
                p += 1;
            }
            b's' => {
                if p + 2 > len {
                    break;
                }
                if is_nm {
                    nm = Some(i16::from_le_bytes([aux[p], aux[p + 1]]).max(0) as u32);
                }
                p += 2;
            }
            b'S' => {
                if p + 2 > len {
                    break;
                }
                if is_nm {
                    nm = Some(u16::from_le_bytes([aux[p], aux[p + 1]]) as u32);
                }
                p += 2;
            }
            b'i' => {
                if p + 4 > len {
                    break;
                }
                if is_nm {
                    nm = Some(
                        i32::from_le_bytes([aux[p], aux[p + 1], aux[p + 2], aux[p + 3]]).max(0)
                            as u32,
                    );
                }
                p += 4;
            }
            b'I' => {
                if p + 4 > len {
                    break;
                }
                if is_nm {
                    nm = Some(u32::from_le_bytes([
                        aux[p],
                        aux[p + 1],
                        aux[p + 2],
                        aux[p + 3],
                    ]));
                }
                p += 4;
            }
            b'f' => {
                if p + 4 > len {
                    break;
                }
                if is_de {
                    de = Some(f32::from_le_bytes([
                        aux[p],
                        aux[p + 1],
                        aux[p + 2],
                        aux[p + 3],
                    ]));
                }
                p += 4;
            }
            b'Z' | b'H' => {
                while p < len && aux[p] != 0 {
                    p += 1;
                }
                if p < len {
                    p += 1;
                }
            }
            b'B' => {
                if p + 5 > len {
                    break;
                }
                let sub = aux[p];
                let count =
                    u32::from_le_bytes([aux[p + 1], aux[p + 2], aux[p + 3], aux[p + 4]]) as usize;
                p += 5;
                let elem_size = match sub {
                    b'c' | b'C' => 1usize,
                    b's' | b'S' => 2usize,
                    b'i' | b'I' | b'f' => 4usize,
                    _ => break,
                };
                let byte_len = count.saturating_mul(elem_size);
                if p + byte_len > len {
                    break;
                }
                if is_cg && sub == b'I' {
                    cg_bytes = Some(&aux[p..p + byte_len]);
                }
                p += byte_len;
            }
            _ => break,
        }

        if nm.is_some() && (!need_cg || cg_bytes.is_some()) {
            break;
        }
    }

    AuxExtract { nm, de, cg_bytes }
}

/// Computes `(aligned_len, eq_len, x_len, indels, total_query_with_clips)` from raw LE u32 CIGAR bytes.
#[inline]
fn cigar_metrics(cigar_bytes: &[u8]) -> (usize, usize, usize, usize, usize) {
    let mut aligned_len = 0usize;
    let mut eq_len = 0usize;
    let mut x_len = 0usize;
    let mut indels = 0usize;
    let mut query_total = 0usize;

    let mut i = 0usize;
    while i + 4 <= cigar_bytes.len() {
        let word = u32::from_le_bytes([
            cigar_bytes[i],
            cigar_bytes[i + 1],
            cigar_bytes[i + 2],
            cigar_bytes[i + 3],
        ]);
        i += 4;
        let op = word & 0xF;
        let len = (word >> 4) as usize;
        match op {
            0 => {
                aligned_len += len;
                query_total += len;
            }
            1 => {
                aligned_len += len;
                indels += len;
                query_total += len;
            }
            2 => {
                aligned_len += len;
                indels += len;
            }
            4 | 5 => {
                query_total += len;
            }
            7 => {
                aligned_len += len;
                eq_len += len;
                query_total += len;
            }
            8 => {
                aligned_len += len;
                x_len += len;
                query_total += len;
            }
            _ => {}
        }
    }
    (aligned_len, eq_len, x_len, indels, query_total)
}

/// Computes alignment identity (`0.0..=1.0`) from `NM`, CIGAR `=`/`X`, or minimap2 `de:f`.
#[inline]
pub fn compute_identity(
    aligned_len: usize,
    eq_len: usize,
    x_len: usize,
    indels: usize,
    nm: Option<u32>,
    de: Option<f32>,
) -> f64 {
    if aligned_len == 0 {
        return 0.0;
    }
    if let Some(nm_val) = nm {
        return (1.0 - (nm_val as f64) / (aligned_len as f64)).clamp(0.0, 1.0);
    }
    if eq_len > 0 || x_len > 0 {
        let edits = x_len + indels;
        return (1.0 - (edits as f64) / (aligned_len as f64)).clamp(0.0, 1.0);
    }
    if let Some(de_val) = de {
        return (1.0 - (de_val as f64)).clamp(0.0, 1.0);
    }
    1.0
}

/// Applies coalesced `M/=/X` CIGAR intervals to a contig difference array (length `contig_len + 1`).
#[inline]
fn apply_cigar_to_diff(cigar_bytes: &[u8], start_pos: usize, contig_len: usize, diff: &mut [i32]) {
    let mut ref_pos = start_pos;
    let mut seg_start = start_pos;
    let mut in_seg = false;

    let mut i = 0usize;
    while i + 4 <= cigar_bytes.len() {
        let word = u32::from_le_bytes([
            cigar_bytes[i],
            cigar_bytes[i + 1],
            cigar_bytes[i + 2],
            cigar_bytes[i + 3],
        ]);
        i += 4;
        let op = word & 0xF;
        let len = (word >> 4) as usize;
        match op {
            0 | 7 | 8 => {
                if !in_seg {
                    seg_start = ref_pos;
                    in_seg = true;
                }
                ref_pos += len;
            }
            2 | 3 => {
                if in_seg {
                    emit_interval(seg_start, ref_pos, contig_len, diff);
                    in_seg = false;
                }
                ref_pos += len;
            }
            _ => {}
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

/// Checks whether a BAM record uses the SAMv1 `CG` long-CIGAR placeholder (`<l_seq>S<ref_len>N`).
#[inline]
fn is_long_cigar_placeholder(n_cigar_op: usize, l_seq: usize, cigar_bytes: &[u8]) -> bool {
    if n_cigar_op != 2 || cigar_bytes.len() < 8 {
        return false;
    }
    let w0 = u32::from_le_bytes([cigar_bytes[0], cigar_bytes[1], cigar_bytes[2], cigar_bytes[3]]);
    let w1 = u32::from_le_bytes([cigar_bytes[4], cigar_bytes[5], cigar_bytes[6], cigar_bytes[7]]);
    (w0 & 0xF) == 4 && ((w0 >> 4) as usize) == l_seq && (w1 & 0xF) == 3
}

/// Probes up to `max_samples` qualifying aligned BAM records to resolve `--min-id auto`.
pub fn probe_bam_auto_id(
    path: &Path,
    cfg: DepthConfig,
    max_samples: usize,
) -> io::Result<AutoIdDecision> {
    let mut stream = open_bam_stream(path, 1)?;
    let _header = read_bam_header(&mut stream)?;

    let flag_mask: u16 = if cfg.exclude_supplementary {
        0x4 | 0x100 | 0x200 | 0x400 | 0x800
    } else {
        0x4 | 0x100 | 0x200 | 0x400
    };

    let mut probe = AutoIdProbe::new(max_samples);
    let mut rec = Vec::with_capacity(4096);

    while !probe.is_full() {
        let block_size = match read_u32_le_or_eof(&mut stream)? {
            Some(sz) => sz as usize,
            None => break,
        };
        if block_size < 32 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "BAM record shorter than 32-byte core header",
            ));
        }
        rec.resize(block_size, 0);
        stream.read_exact(&mut rec)?;

        let ref_id = i32::from_le_bytes([rec[0], rec[1], rec[2], rec[3]]);
        let pos = i32::from_le_bytes([rec[4], rec[5], rec[6], rec[7]]);
        let l_read_name = rec[8] as usize;
        let mapq = rec[9];
        let n_cigar_op = u16::from_le_bytes([rec[12], rec[13]]) as usize;
        let flag = u16::from_le_bytes([rec[14], rec[15]]);
        let l_seq = i32::from_le_bytes([rec[16], rec[17], rec[18], rec[19]]).max(0) as usize;

        if ref_id < 0 || pos < 0 || (flag & flag_mask) != 0 || mapq < cfg.min_mapq || n_cigar_op == 0
        {
            continue;
        }

        let cigar_off = 32 + l_read_name;
        let cigar_end = cigar_off + n_cigar_op * 4;
        let seq_bytes = (l_seq + 1) >> 1;
        let aux_off = cigar_end + seq_bytes + l_seq;
        if aux_off > block_size {
            continue;
        }

        let raw_cigar = &rec[cigar_off..cigar_end];
        let need_cg = is_long_cigar_placeholder(n_cigar_op, l_seq, raw_cigar);
        let aux = scan_aux_tags(&rec[aux_off..block_size], need_cg);
        let cigar = aux.cg_bytes.unwrap_or(raw_cigar);

        let (aligned_len, eq_len, x_len, indels, query_total) = cigar_metrics(cigar);
        if aligned_len == 0 {
            continue;
        }
        let id = compute_identity(aligned_len, eq_len, x_len, indels, aux.nm, aux.de);
        let read_len = if l_seq > 0 { l_seq } else { query_total };
        probe.push(read_len, id);
    }

    Ok(probe.decide())
}

/// Processes a single BAM file and returns per-contig depth, variance, and breadth statistics.
pub fn process_bam(
    path: &Path,
    cfg: DepthConfig,
    bgzf_threads: usize,
) -> io::Result<SampleDepthResult> {
    let label = path
        .file_name()
        .map(|s| s.to_string_lossy().into_owned())
        .unwrap_or_else(|| path.to_string_lossy().into_owned());

    let min_id = match cfg.min_id {
        MinIdPolicy::Fixed(v) => v,
        MinIdPolicy::Auto => {
            let dec = probe_bam_auto_id(path, cfg, 2000)?;
            eprintln!(
                "[covdepth-rs] auto --min-id for {}: sampled {} reads (median_len={} bp, median_id={:.4}) -> min_id={:.2}",
                label, dec.sampled_reads, dec.median_read_len, dec.median_identity, dec.chosen_min_id
            );
            dec.chosen_min_id
        }
    };

    let mut stream = open_bam_stream(path, bgzf_threads)?;
    let header = read_bam_header(&mut stream)?;
    let n_contigs = header.contigs.len();
    let contig_lens: Vec<usize> = header.contigs.iter().map(|c| c.len).collect();
    let mut acc = DepthAccumulator::new(header.contigs, cfg.end_trim, header.coordinate_sorted);

    let flag_mask: u16 = if cfg.exclude_supplementary {
        0x4 | 0x100 | 0x200 | 0x400 | 0x800
    } else {
        0x4 | 0x100 | 0x200 | 0x400
    };

    let mut rec = Vec::with_capacity(8192);
    let mut reads_total: u64 = 0;
    let mut reads_passed: u64 = 0;

    while let Some(block_size_u32) = read_u32_le_or_eof(&mut stream)? {
        let block_size = block_size_u32 as usize;
        if block_size < 32 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "BAM record shorter than 32-byte core header",
            ));
        }
        rec.resize(block_size, 0);
        stream.read_exact(&mut rec)?;
        reads_total += 1;

        let ref_id = i32::from_le_bytes([rec[0], rec[1], rec[2], rec[3]]);
        let pos = i32::from_le_bytes([rec[4], rec[5], rec[6], rec[7]]);
        let l_read_name = rec[8] as usize;
        let mapq = rec[9];
        let n_cigar_op = u16::from_le_bytes([rec[12], rec[13]]) as usize;
        let flag = u16::from_le_bytes([rec[14], rec[15]]);
        let l_seq = i32::from_le_bytes([rec[16], rec[17], rec[18], rec[19]]).max(0) as usize;

        if ref_id < 0 || pos < 0 || (flag & flag_mask) != 0 || mapq < cfg.min_mapq || n_cigar_op == 0
        {
            continue;
        }
        let tid = ref_id as usize;
        if tid >= n_contigs {
            continue;
        }

        let cigar_off = 32 + l_read_name;
        let cigar_end = cigar_off + n_cigar_op * 4;
        let seq_bytes = (l_seq + 1) >> 1;
        let aux_off = cigar_end + seq_bytes + l_seq;
        if aux_off > block_size {
            continue;
        }

        let raw_cigar = &rec[cigar_off..cigar_end];
        let need_cg = is_long_cigar_placeholder(n_cigar_op, l_seq, raw_cigar);
        let aux = scan_aux_tags(&rec[aux_off..block_size], need_cg);
        let cigar = aux.cg_bytes.unwrap_or(raw_cigar);

        let (aligned_len, eq_len, x_len, indels, _) = cigar_metrics(cigar);
        if aligned_len == 0 {
            continue;
        }
        let identity = compute_identity(aligned_len, eq_len, x_len, indels, aux.nm, aux.de);
        if identity + 1e-12 < min_id {
            continue;
        }

        reads_passed += 1;
        let diff = acc.diff_for_contig(tid)?;
        apply_cigar_to_diff(cigar, pos as usize, contig_lens[tid], diff);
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::zlib::compress_bgzf;
    use std::fs;
    use std::time::{SystemTime, UNIX_EPOCH};

    fn encode_bam_record(
        ref_id: i32,
        pos: i32,
        flag: u16,
        mapq: u8,
        cigar: &[(u32, u32)],
        l_seq: usize,
        nm: u32,
    ) -> Vec<u8> {
        let qname = b"r1\0";
        let mut body = Vec::new();
        body.extend_from_slice(&ref_id.to_le_bytes());
        body.extend_from_slice(&pos.to_le_bytes());
        body.push(qname.len() as u8);
        body.push(mapq);
        body.extend_from_slice(&0u16.to_le_bytes()); // bin
        body.extend_from_slice(&(cigar.len() as u16).to_le_bytes());
        body.extend_from_slice(&flag.to_le_bytes());
        body.extend_from_slice(&(l_seq as i32).to_le_bytes());
        body.extend_from_slice(&(-1i32).to_le_bytes()); // next_ref_id
        body.extend_from_slice(&(-1i32).to_le_bytes()); // next_pos
        body.extend_from_slice(&0i32.to_le_bytes()); // tlen
        body.extend_from_slice(qname);
        for &(op_len, op) in cigar {
            body.extend_from_slice(&((op_len << 4) | op).to_le_bytes());
        }
        body.resize(body.len() + ((l_seq + 1) >> 1), 0x11); // seq
        body.resize(body.len() + l_seq, 30); // qual
        // NM:i:<nm>
        body.extend_from_slice(b"NMi");
        body.extend_from_slice(&(nm as i32).to_le_bytes());

        let mut rec = Vec::with_capacity(4 + body.len());
        rec.extend_from_slice(&(body.len() as u32).to_le_bytes());
        rec.extend_from_slice(&body);
        rec
    }

    fn build_synthetic_bam(contigs: &[(&str, u32)], records: &[Vec<u8>]) -> Vec<u8> {
        let mut raw = Vec::new();
        raw.extend_from_slice(b"BAM\x01");
        let hdr = b"@HD\tVN:1.6\tSO:coordinate\n";
        raw.extend_from_slice(&(hdr.len() as u32).to_le_bytes());
        raw.extend_from_slice(hdr);
        raw.extend_from_slice(&(contigs.len() as u32).to_le_bytes());
        for &(name, len) in contigs {
            let mut n = name.as_bytes().to_vec();
            n.push(0);
            raw.extend_from_slice(&(n.len() as u32).to_le_bytes());
            raw.extend_from_slice(&n);
            raw.extend_from_slice(&len.to_le_bytes());
        }
        for r in records {
            raw.extend_from_slice(r);
        }
        compress_bgzf(&raw).expect("compress_bgzf")
    }

    #[test]
    fn synthetic_bam_identity_and_cigar_depth() {
        let ts = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let path = std::env::temp_dir().join(format!("covdepth_test_{}.bam", ts));

        // Contig c1 len 500:
        // - read 1: 100M at pos 150, NM=2 (98% -> passes 0.97)
        // - read 2: 100M at pos 150, NM=10 (90% -> fails 0.97, passes 0.80)
        // - read 3: 50M10D50M at pos 150, NM=10 (100/110 = 90.9% -> fails 0.97, passes 0.80, covers 100bp not 110bp)
        // - read 4: secondary (0x100) 100M at pos 150, NM=0 -> always excluded
        let records = vec![
            encode_bam_record(0, 150, 0, 60, &[(100, 0)], 100, 2),
            encode_bam_record(0, 150, 0, 60, &[(100, 0)], 100, 10),
            encode_bam_record(0, 150, 0, 60, &[(50, 0), (10, 2), (50, 0)], 100, 10),
            encode_bam_record(0, 150, 0x100, 60, &[(100, 0)], 100, 0),
        ];
        let bam_bytes = build_synthetic_bam(&[("c1", 500), ("empty", 500)], &records);
        fs::write(&path, &bam_bytes).unwrap();

        let cfg97 = DepthConfig {
            min_id: MinIdPolicy::Fixed(0.97),
            end_trim: 75,
            ..Default::default()
        };
        let res97 = process_bam(&path, cfg97, 2).unwrap();
        assert_eq!(res97.reads_passed, 1);
        assert!((res97.stats[0].mean - (100.0 / 350.0)).abs() < 1e-9);
        assert_eq!(res97.stats[1].mean, 0.0);

        let cfg80 = DepthConfig {
            min_id: MinIdPolicy::Fixed(0.80),
            end_trim: 75,
            ..Default::default()
        };
        let res80 = process_bam(&path, cfg80, 2).unwrap();
        assert_eq!(res80.reads_passed, 3);
        // 100 + 100 + 100 = 300 covered base-hits over 350 trimmed bases
        assert!((res80.stats[0].mean - (300.0 / 350.0)).abs() < 1e-9);

        // Auto mode sees median identity ~0.909 < 0.95 -> selects 0.80
        let cfg_auto = DepthConfig {
            min_id: MinIdPolicy::Auto,
            end_trim: 75,
            ..Default::default()
        };
        let res_auto = process_bam(&path, cfg_auto, 1).unwrap();
        assert!((res_auto.chosen_min_id - 0.80).abs() < 1e-9);
        assert_eq!(res_auto.reads_passed, 3);

        let _ = fs::remove_file(&path);
    }

    #[test]
    fn permuted_bam_headers_align_by_contig_name() {
        use crate::depth::{write_breadth_tsv, write_jgi_depths};

        let ts = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let bam1_path = std::env::temp_dir().join(format!("covdepth_perm1_{}.bam", ts));
        let bam2_path = std::env::temp_dir().join(format!("covdepth_perm2_{}.bam", ts));
        let depth_path = std::env::temp_dir().join(format!("covdepth_perm_depths_{}.tsv", ts));
        let breadth_path = std::env::temp_dir().join(format!("covdepth_perm_breadth_{}.tsv", ts));

        // BAM 1 header order: [c1 (500), c2 (500)]
        // 1 read on c1 (tid 0), 0 reads on c2 (tid 1).
        let bam1_bytes = build_synthetic_bam(
            &[("c1", 500), ("c2", 500)],
            &[encode_bam_record(0, 150, 0, 60, &[(100, 0)], 100, 0)],
        );
        // BAM 2 header order: [c2 (500), c1 (500)] (permuted!)
        // 3 reads on c2 (tid 0), 2 reads on c1 (tid 1).
        let bam2_bytes = build_synthetic_bam(
            &[("c2", 500), ("c1", 500)],
            &[
                encode_bam_record(0, 150, 0, 60, &[(100, 0)], 100, 0),
                encode_bam_record(0, 150, 0, 60, &[(100, 0)], 100, 0),
                encode_bam_record(0, 150, 0, 60, &[(100, 0)], 100, 0),
                encode_bam_record(1, 150, 0, 60, &[(100, 0)], 100, 0),
                encode_bam_record(1, 150, 0, 60, &[(100, 0)], 100, 0),
            ],
        );
        fs::write(&bam1_path, &bam1_bytes).unwrap();
        fs::write(&bam2_path, &bam2_bytes).unwrap();

        let cfg = DepthConfig {
            min_id: MinIdPolicy::Fixed(0.97),
            end_trim: 75,
            ..Default::default()
        };
        let r1 = process_bam(&bam1_path, cfg, 2).unwrap();
        let r2 = process_bam(&bam2_path, cfg, 2).unwrap();

        write_jgi_depths(&[r1.clone(), r2.clone()], 0, Some(&depth_path)).unwrap();
        write_breadth_tsv(&[r1, r2], 0, &breadth_path).unwrap();

        // Trimmed interior is [75, 425) = 350 bp; 100 bp per read.
        // c1: bam1 = 100/350, bam2 = 200/350, total = 300/350
        // c2: bam1 = 0,       bam2 = 300/350, total = 300/350
        let depth_txt = fs::read_to_string(&depth_path).unwrap();
        let dlines: Vec<&str> = depth_txt.lines().collect();
        assert_eq!(dlines.len(), 3);
        let c1_cols: Vec<&str> = dlines[1].split('\t').collect();
        let c2_cols: Vec<&str> = dlines[2].split('\t').collect();
        assert_eq!(c1_cols[0], "c1");
        assert_eq!(c2_cols[0], "c2");
        let c1_b1: f64 = c1_cols[3].parse().unwrap();
        let c1_b2: f64 = c1_cols[5].parse().unwrap();
        let c1_tot: f64 = c1_cols[2].parse().unwrap();
        let c2_b1: f64 = c2_cols[3].parse().unwrap();
        let c2_b2: f64 = c2_cols[5].parse().unwrap();
        let c2_tot: f64 = c2_cols[2].parse().unwrap();
        assert!((c1_b1 - 100.0 / 350.0).abs() < 1e-5);
        assert!((c1_b2 - 200.0 / 350.0).abs() < 1e-5);
        assert!((c1_tot - 300.0 / 350.0).abs() < 1e-5);
        assert!(c2_b1.abs() < 1e-9);
        assert!((c2_b2 - 300.0 / 350.0).abs() < 1e-5);
        assert!((c2_tot - 300.0 / 350.0).abs() < 1e-5);

        let breadth_txt = fs::read_to_string(&breadth_path).unwrap();
        let blines: Vec<&str> = breadth_txt.lines().collect();
        assert_eq!(blines.len(), 3);
        let b1_cols: Vec<&str> = blines[1].split('\t').collect();
        let b2_cols: Vec<&str> = blines[2].split('\t').collect();
        assert_eq!(b1_cols[0], "c1");
        assert_eq!(b2_cols[0], "c2");
        // c1: bam1 ge1x = 0.2, bam2 ge1x = 0.2
        assert!((b1_cols[2].parse::<f64>().unwrap() - 0.2).abs() < 1e-5);
        assert!((b1_cols[5].parse::<f64>().unwrap() - 0.2).abs() < 1e-5);
        // c2: bam1 ge1x = 0.0, bam2 ge1x = 0.2
        assert!(b2_cols[2].parse::<f64>().unwrap().abs() < 1e-9);
        assert!((b2_cols[5].parse::<f64>().unwrap() - 0.2).abs() < 1e-5);

        let _ = fs::remove_file(&bam1_path);
        let _ = fs::remove_file(&bam2_path);
        let _ = fs::remove_file(&depth_path);
        let _ = fs::remove_file(&breadth_path);
    }

    #[test]
    fn truncated_bam_returns_error_under_parallel_threads() {
        let ts = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let path = std::env::temp_dir().join(format!("covdepth_trunc_par_{}.bam", ts));

        let records: Vec<Vec<u8>> = (0..200)
            .map(|i| encode_bam_record(0, 100 + (i % 100), 0, 60, &[(100, 0)], 100, 0))
            .collect();
        let bam_bytes = build_synthetic_bam(&[("c1", 500)], &records);
        fs::write(&path, &bam_bytes[..bam_bytes.len() - 40]).unwrap();

        let cfg = DepthConfig {
            min_id: MinIdPolicy::Fixed(0.97),
            end_trim: 75,
            ..Default::default()
        };
        let res = process_bam(&path, cfg, 4);
        let _ = fs::remove_file(&path);
        assert!(res.is_err(), "truncated BAM must return Err under -t 4");
    }

    #[test]
    fn default_min_id_is_fixed_97_independent_of_read_order() {
        assert_eq!(DepthConfig::default().min_id, MinIdPolicy::Fixed(0.97));

        let ts = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let path_a = std::env::temp_dir().join(format!("covdepth_default97_a_{}.bam", ts));
        let path_b = std::env::temp_dir().join(format!("covdepth_default97_b_{}.bam", ts));

        // 1 high-identity read (99%) and 2 divergent reads (90%):
        // auto mode drops to 0.80, whereas default 97% retains only the 99% read regardless of order.
        let r_hi = encode_bam_record(0, 150, 0, 60, &[(100, 0)], 100, 1);
        let r_lo1 = encode_bam_record(0, 150, 0, 60, &[(100, 0)], 100, 10);
        let r_lo2 = encode_bam_record(0, 150, 0, 60, &[(100, 0)], 100, 10);

        fs::write(
            &path_a,
            build_synthetic_bam(&[("c1", 500)], &[r_hi.clone(), r_lo1.clone(), r_lo2.clone()]),
        )
        .unwrap();
        fs::write(
            &path_b,
            build_synthetic_bam(&[("c1", 500)], &[r_lo1, r_lo2, r_hi]),
        )
        .unwrap();

        let res_a = process_bam(&path_a, DepthConfig::default(), 1).unwrap();
        let res_b = process_bam(&path_b, DepthConfig::default(), 1).unwrap();

        assert!((res_a.chosen_min_id - 0.97).abs() < 1e-12);
        assert!((res_b.chosen_min_id - 0.97).abs() < 1e-12);
        assert_eq!(res_a.reads_passed, 1);
        assert_eq!(res_b.reads_passed, 1);
        assert!((res_a.stats[0].mean - res_b.stats[0].mean).abs() < 1e-12);
        assert!((res_a.stats[0].mean - (100.0 / 350.0)).abs() < 1e-9);

        let _ = fs::remove_file(&path_a);
        let _ = fs::remove_file(&path_b);
    }
}
