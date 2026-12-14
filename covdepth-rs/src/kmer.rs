use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::path::Path;
use std::thread;

use crate::depth::ContigMeta;
use crate::zlib::open_maybe_gz;

pub const NUM_CANON_4MERS: usize = 136;
pub const NUM_CANON_5MERS: usize = 512;

/// Precomputed lookup tables mapping raw 4-mer/5-mer codes to canonical indices and strings.
pub struct KmerTables {
    pub canon4: [u8; 256],
    pub names4: Vec<String>,
    pub canon5: [u16; 1024],
    pub names5: Vec<String>,
}

impl KmerTables {
    pub fn build() -> Self {
        let mut canon4 = [0u8; 256];
        let mut names4 = Vec::with_capacity(NUM_CANON_4MERS);
        let mut map4 = [u8::MAX; 256];
        for code in 0u16..256 {
            let rc = revcomp_code(code, 4);
            let c = code.min(rc) as usize;
            if map4[c] == u8::MAX {
                let idx = names4.len() as u8;
                map4[c] = idx;
                names4.push(decode_kmer(c as u16, 4));
            }
            canon4[code as usize] = map4[c];
        }
        debug_assert_eq!(names4.len(), NUM_CANON_4MERS);

        let mut canon5 = [0u16; 1024];
        let mut names5 = Vec::with_capacity(NUM_CANON_5MERS);
        let mut map5 = [u16::MAX; 1024];
        for code in 0u16..1024 {
            let rc = revcomp_code(code, 5);
            let c = code.min(rc) as usize;
            if map5[c] == u16::MAX {
                let idx = names5.len() as u16;
                map5[c] = idx;
                names5.push(decode_kmer(c as u16, 5));
            }
            canon5[code as usize] = map5[c];
        }
        debug_assert_eq!(names5.len(), NUM_CANON_5MERS);

        Self {
            canon4,
            names4,
            canon5,
            names5,
        }
    }
}

#[inline]
fn revcomp_code(code: u16, k: usize) -> u16 {
    let mut x = code;
    let mut rc = 0u16;
    for _ in 0..k {
        let base = x & 3;
        rc = (rc << 2) | (3 - base);
        x >>= 2;
    }
    rc
}

fn decode_kmer(code: u16, k: usize) -> String {
    const BASES: [char; 4] = ['A', 'C', 'G', 'T'];
    let mut s = String::with_capacity(k);
    for shift in (0..k).rev() {
        let b = ((code >> (2 * shift)) & 3) as usize;
        s.push(BASES[b]);
    }
    s
}

const fn build_base_lut() -> [u8; 256] {
    let mut lut = [255u8; 256];
    lut[b'A' as usize] = 0;
    lut[b'a' as usize] = 0;
    lut[b'C' as usize] = 1;
    lut[b'c' as usize] = 1;
    lut[b'G' as usize] = 2;
    lut[b'g' as usize] = 2;
    lut[b'T' as usize] = 3;
    lut[b't' as usize] = 3;
    lut
}

static BASE_LUT: [u8; 256] = build_base_lut();

/// Extracted FASTA sequence features for one contig.
pub struct ContigFeatures {
    pub name: String,
    pub len: usize,
    pub gc: f32,
    pub tnf: Option<[f32; NUM_CANON_4MERS]>,
    pub k5: Option<[f32; NUM_CANON_5MERS]>,
}

fn compute_contig_features(
    name: String,
    seq: &[u8],
    tables: &KmerTables,
    want_k4: bool,
    want_k5: bool,
) -> ContigFeatures {
    let mut valid_acgt: usize = 0;
    let mut gc_bases: usize = 0;
    let mut run_len: usize = 0;
    let mut k4_code: usize = 0;
    let mut k5_code: usize = 0;

    let mut c4 = [0u32; NUM_CANON_4MERS];
    let mut total4: u64 = 0;
    let mut c5 = [0u32; NUM_CANON_5MERS];
    let mut total5: u64 = 0;

    for &b in seq {
        let v = BASE_LUT[b as usize];
        if v < 4 {
            valid_acgt += 1;
            if v == 1 || v == 2 {
                gc_bases += 1;
            }
            let vu = v as usize;
            k4_code = ((k4_code << 2) | vu) & 0xFF;
            k5_code = ((k5_code << 2) | vu) & 0x3FF;
            run_len += 1;
            if want_k4 && run_len >= 4 {
                c4[tables.canon4[k4_code] as usize] += 1;
                total4 += 1;
            }
            if want_k5 && run_len >= 5 {
                c5[tables.canon5[k5_code] as usize] += 1;
                total5 += 1;
            }
        } else {
            run_len = 0;
        }
    }

    let gc = if valid_acgt > 0 {
        (gc_bases as f64 / valid_acgt as f64) as f32
    } else {
        0.0
    };

    let tnf = if want_k4 {
        let mut freq = [0f32; NUM_CANON_4MERS];
        if total4 > 0 {
            let inv = 1.0 / (total4 as f64);
            for i in 0..NUM_CANON_4MERS {
                freq[i] = (c4[i] as f64 * inv) as f32;
            }
        }
        Some(freq)
    } else {
        None
    };

    let k5 = if want_k5 {
        let mut freq = [0f32; NUM_CANON_5MERS];
        if total5 > 0 {
            let inv = 1.0 / (total5 as f64);
            for i in 0..NUM_CANON_5MERS {
                freq[i] = (c5[i] as f64 * inv) as f32;
            }
        }
        Some(freq)
    } else {
        None
    };

    ContigFeatures {
        name,
        len: seq.len(),
        gc,
        tnf,
        k5,
    }
}

/// Reads a plain or gzipped FASTA file, extracts canonical 4-mer/5-mer features in parallel,
/// writes requested outputs (`.tsv` or `.bin`), and returns the ordered contig metadata.
pub fn extract_fasta_features(
    fasta_path: &Path,
    tnf_out: Option<&Path>,
    k5_out: Option<&Path>,
    min_contig_len: usize,
    threads: usize,
) -> io::Result<Vec<ContigMeta>> {
    let want_k4 = tnf_out.is_some();
    let want_k5 = k5_out.is_some();
    let tables = KmerTables::build();

    let mut reader = BufReader::with_capacity(512 * 1024, open_maybe_gz(fasta_path)?);
    let mut raw_contigs: Vec<(String, Vec<u8>)> = Vec::new();
    let mut line_buf: Vec<u8> = Vec::with_capacity(4096);
    let mut cur_name: Option<String> = None;
    let mut cur_seq: Vec<u8> = Vec::new();

    loop {
        line_buf.clear();
        let n = reader.read_until(b'\n', &mut line_buf)?;
        if n == 0 {
            break;
        }
        while matches!(line_buf.last(), Some(b'\n' | b'\r')) {
            line_buf.pop();
        }
        if line_buf.is_empty() {
            continue;
        }
        if line_buf[0] == b'>' {
            if let Some(name) = cur_name.take() {
                raw_contigs.push((name, std::mem::take(&mut cur_seq)));
            }
            let header = &line_buf[1..];
            let end = header
                .iter()
                .position(|&b| b == b' ' || b == b'\t')
                .unwrap_or(header.len());
            cur_name = Some(String::from_utf8_lossy(&header[..end]).into_owned());
        } else {
            cur_seq.extend_from_slice(&line_buf);
        }
    }
    if let Some(name) = cur_name.take() {
        raw_contigs.push((name, cur_seq));
    }

    let metas: Vec<ContigMeta> = raw_contigs
        .iter()
        .map(|(name, seq)| ContigMeta {
            name: name.clone(),
            len: seq.len(),
        })
        .collect();

    if !want_k4 && !want_k5 {
        return Ok(metas);
    }

    // Filter contigs meeting `min_contig_len` before k-mer computation.
    let filtered: Vec<(String, Vec<u8>)> = if min_contig_len > 0 {
        raw_contigs
            .into_iter()
            .filter(|(_, s)| s.len() >= min_contig_len)
            .collect()
    } else {
        raw_contigs
    };

    let n_threads = threads.max(1).min(filtered.len().max(1));
    let features: Vec<ContigFeatures> = if n_threads == 1 {
        filtered
            .into_iter()
            .map(|(name, seq)| compute_contig_features(name, &seq, &tables, want_k4, want_k5))
            .collect()
    } else {
        // Partition contigs into balanced byte-weight chunks so long chromosomes do not skew threads.
        let total_bp: usize = filtered.iter().map(|(_, s)| s.len()).sum();
        let target_chunk_bp = (total_bp / n_threads).max(1);
        let mut ranges: Vec<(usize, usize)> = Vec::with_capacity(n_threads);
        let mut start = 0usize;
        let mut acc_bp = 0usize;
        for (i, (_, s)) in filtered.iter().enumerate() {
            acc_bp += s.len();
            if acc_bp >= target_chunk_bp && ranges.len() + 1 < n_threads {
                ranges.push((start, i + 1));
                start = i + 1;
                acc_bp = 0;
            }
        }
        if start < filtered.len() {
            ranges.push((start, filtered.len()));
        }

        let slice = &filtered[..];
        let tables_ref = &tables;
        let mut chunks_out: Vec<Vec<ContigFeatures>> = thread::scope(|scope| {
            let handles: Vec<_> = ranges
                .into_iter()
                .map(|(lo, hi)| {
                    scope.spawn(move || {
                        let mut out = Vec::with_capacity(hi - lo);
                        for (name, seq) in &slice[lo..hi] {
                            out.push(compute_contig_features(
                                name.clone(),
                                seq,
                                tables_ref,
                                want_k4,
                                want_k5,
                            ));
                        }
                        out
                    })
                })
                .collect();
            handles.into_iter().map(|h| h.join().unwrap()).collect()
        });

        let mut merged = Vec::with_capacity(filtered.len());
        for mut c in chunks_out.drain(..) {
            merged.append(&mut c);
        }
        merged
    };

    if let Some(path) = tnf_out {
        write_kmer_output(path, 4, &tables.names4, &features)?;
    }
    if let Some(path) = k5_out {
        write_kmer_output(path, 5, &tables.names5, &features)?;
    }

    Ok(metas)
}

fn is_bin_path(path: &Path) -> bool {
    path.extension()
        .and_then(|e| e.to_str())
        .map(|e| e.eq_ignore_ascii_case("bin"))
        .unwrap_or(false)
}

fn write_kmer_output(
    path: &Path,
    k: u32,
    kmer_names: &[String],
    features: &[ContigFeatures],
) -> io::Result<()> {
    let mut writer = BufWriter::with_capacity(512 * 1024, File::create(path)?);
    if is_bin_path(path) {
        // Binary layout: magic(8) | k(u32) | n_feat(u32) | n_contigs(u64)
        //   | lengths(u32 * n) | gc(f32 * n) | matrix(f32 * n * n_feat) | names_len(u64) | names(\n-sep)
        writer.write_all(b"CDTNF001")?;
        writer.write_all(&k.to_le_bytes())?;
        writer.write_all(&(kmer_names.len() as u32).to_le_bytes())?;
        writer.write_all(&(features.len() as u64).to_le_bytes())?;
        for f in features {
            writer.write_all(&(f.len as u32).to_le_bytes())?;
        }
        for f in features {
            writer.write_all(&f.gc.to_le_bytes())?;
        }
        for f in features {
            if k == 4 {
                let arr = f.tnf.as_ref().unwrap();
                for &v in arr.iter() {
                    writer.write_all(&v.to_le_bytes())?;
                }
            } else {
                let arr = f.k5.as_ref().unwrap();
                for &v in arr.iter() {
                    writer.write_all(&v.to_le_bytes())?;
                }
            }
        }
        let mut names_blob = Vec::new();
        for f in features {
            names_blob.extend_from_slice(f.name.as_bytes());
            names_blob.push(b'\n');
        }
        writer.write_all(&(names_blob.len() as u64).to_le_bytes())?;
        writer.write_all(&names_blob)?;
    } else {
        write!(writer, "contigName\tcontigLen\tgc")?;
        for name in kmer_names {
            write!(writer, "\t{}", name)?;
        }
        writeln!(writer)?;
        for f in features {
            write!(writer, "{}\t{}\t{:.6}", f.name, f.len, f.gc)?;
            if k == 4 {
                for &v in f.tnf.as_ref().unwrap().iter() {
                    write!(writer, "\t{:.6}", v)?;
                }
            } else {
                for &v in f.k5.as_ref().unwrap().iter() {
                    write!(writer, "\t{:.6}", v)?;
                }
            }
            writeln!(writer)?;
        }
    }
    writer.flush()
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;
    use std::time::{SystemTime, UNIX_EPOCH};

    #[test]
    fn canonical_kmer_counts_and_symmetry() {
        let tables = KmerTables::build();
        assert_eq!(tables.names4.len(), 136);
        assert_eq!(tables.names5.len(), 512);
        assert_eq!(tables.names4[0], "AAAA");
        assert_eq!(tables.names5[0], "AAAAA");

        // A sequence and its reverse complement produce identical canonical 4-mer and 5-mer profiles.
        let seq = b"ACGTACGTAAATTTCCCGGGACGTTGCAT";
        let rc: Vec<u8> = seq
            .iter()
            .rev()
            .map(|&b| match b {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                b'T' => b'A',
                _ => b'N',
            })
            .collect();

        let f1 = compute_contig_features("s1".into(), seq, &tables, true, true);
        let f2 = compute_contig_features("s2".into(), &rc, &tables, true, true);
        assert!((f1.gc - f2.gc).abs() < 1e-6);
        assert_eq!(f1.tnf.unwrap(), f2.tnf.unwrap());
        assert_eq!(f1.k5.unwrap(), f2.k5.unwrap());

        let sum4: f32 = f1.tnf.unwrap().iter().sum();
        let sum5: f32 = f1.k5.unwrap().iter().sum();
        assert!((sum4 - 1.0).abs() < 1e-5);
        assert!((sum5 - 1.0).abs() < 1e-5);
    }

    #[test]
    fn fasta_tsv_and_bin_outputs() {
        let ts = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let fa = std::env::temp_dir().join(format!("covdepth_fa_{}.fa", ts));
        let tnf_tsv = std::env::temp_dir().join(format!("covdepth_tnf_{}.tsv", ts));
        let k5_bin = std::env::temp_dir().join(format!("covdepth_k5_{}.bin", ts));

        fs::write(&fa, ">c1 desc\nAAAACCCCGGGGTTTT\n>c2\nGCGCGCGCGC\n").unwrap();
        let metas = extract_fasta_features(&fa, Some(&tnf_tsv), Some(&k5_bin), 0, 2).unwrap();
        assert_eq!(metas.len(), 2);
        assert_eq!(metas[0].name, "c1");
        assert_eq!(metas[0].len, 16);
        assert_eq!(metas[1].len, 10);

        let tsv_text = fs::read_to_string(&tnf_tsv).unwrap();
        let lines: Vec<&str> = tsv_text.lines().collect();
        assert_eq!(lines.len(), 3);
        assert_eq!(lines[0].split('\t').count(), 3 + 136);

        let bin = fs::read(&k5_bin).unwrap();
        assert_eq!(&bin[0..8], b"CDTNF001");
        assert_eq!(u32::from_le_bytes(bin[8..12].try_into().unwrap()), 5);
        assert_eq!(u32::from_le_bytes(bin[12..16].try_into().unwrap()), 512);
        assert_eq!(u64::from_le_bytes(bin[16..24].try_into().unwrap()), 2);

        let _ = fs::remove_file(&fa);
        let _ = fs::remove_file(&tnf_tsv);
        let _ = fs::remove_file(&k5_bin);
    }
}
