/// Canonical 136-dimensional tetranucleotide frequency (TNF) lookup table, GC computation,
/// and L2-normalized / CLR feature transforms matching NCLB `MetagenomeWorkspace`.

pub const TNF_DIM: usize = 136;

/// Precomputed lookup tables mapping 4-mer 8-bit codes (`0..256`) to canonical index (`0..136`)
/// in exact lexicographic order of canonical 4-mers (`AAAA`, `AAAC`, ..., `TTAA`).
pub struct TnfTables {
    pub base_lut: [i8; 256],
    pub kmer_lut: [u8; 256],
}

impl TnfTables {
    pub fn new() -> Self {
        let mut base_lut = [-1i8; 256];
        base_lut[b'A' as usize] = 0;
        base_lut[b'a' as usize] = 0;
        base_lut[b'C' as usize] = 1;
        base_lut[b'c' as usize] = 1;
        base_lut[b'G' as usize] = 2;
        base_lut[b'g' as usize] = 2;
        base_lut[b'T' as usize] = 3;
        base_lut[b't' as usize] = 3;

        let rc_code = |code: usize| -> usize {
            let b0 = (code >> 6) & 3;
            let b1 = (code >> 4) & 3;
            let b2 = (code >> 2) & 3;
            let b3 = code & 3;
            ((3 - b3) << 6) | ((3 - b2) << 4) | ((3 - b1) << 2) | (3 - b0)
        };

        // Lexicographic order on 4-mers with A=0, C=1, G=2, T=3 matches numeric order on 8-bit codes.
        let mut canonical_codes: Vec<usize> = Vec::with_capacity(TNF_DIM);
        for code in 0..256usize {
            let c = code.min(rc_code(code));
            if !canonical_codes.contains(&c) {
                canonical_codes.push(c);
            }
        }
        canonical_codes.sort_unstable();
        debug_assert_eq!(canonical_codes.len(), TNF_DIM);

        let mut code_to_canon = [0u8; 256];
        for (idx, &c) in canonical_codes.iter().enumerate() {
            code_to_canon[c] = idx as u8;
        }
        let mut kmer_lut = [0u8; 256];
        for code in 0..256usize {
            let c = code.min(rc_code(code));
            kmer_lut[code] = code_to_canon[c];
        }

        Self { base_lut, kmer_lut }
    }

    /// Computes GC fraction and normalized canonical 4-mer frequency vector (with +1.0 pseudocount).
    pub fn compute_gc_and_tnf(&self, seq: &[u8]) -> (f32, [f32; TNF_DIM]) {
        let mut counts = [1.0f32; TNF_DIM];
        let mut valid_bases = 0u64;
        let mut gc_bases = 0u64;
        let mut run = 0u32;
        let mut code = 0usize;

        for &b in seq {
            let v = self.base_lut[b as usize];
            if v >= 0 {
                valid_bases += 1;
                if v == 1 || v == 2 {
                    gc_bases += 1;
                }
                code = ((code << 2) | (v as usize)) & 0xFF;
                run += 1;
                if run >= 4 {
                    counts[self.kmer_lut[code] as usize] += 1.0;
                }
            } else {
                run = 0;
                code = 0;
            }
        }

        let gc = (gc_bases as f64 / (valid_bases.max(1) as f64)) as f32;
        let sum: f32 = counts.iter().sum();
        let inv = if sum > 0.0 { 1.0 / sum } else { 1.0 };
        for c in &mut counts {
            *c *= inv;
        }
        (gc, counts)
    }
}

/// Computes flat `tnf_norm` (L2 unit vectors) and `tnf_clr` (centered log-ratio with 1e-6 floor)
/// from raw normalized `tnf` (`n_contigs * 136`).
pub fn derive_tnf_norm_and_clr(
    tnf: &[f32],
    n_contigs: usize,
    threads: usize,
) -> (Vec<f32>, Vec<f32>) {
    let total = n_contigs * TNF_DIM;
    let mut tnf_norm = vec![0.0f32; total];
    let mut tnf_clr = vec![0.0f32; total];

    let n_threads = threads.max(1).min(n_contigs.max(1));
    let chunk_contigs = (n_contigs + n_threads - 1) / n_threads;

    std::thread::scope(|s| {
        let mut norm_rest = tnf_norm.as_mut_slice();
        let mut clr_rest = tnf_clr.as_mut_slice();
        for t in 0..n_threads {
            let start_c = t * chunk_contigs;
            if start_c >= n_contigs {
                break;
            }
            let end_c = (start_c + chunk_contigs).min(n_contigs);
            let len_elems = (end_c - start_c) * TNF_DIM;
            let (norm_chunk, nr) = norm_rest.split_at_mut(len_elems);
            let (clr_chunk, cr) = clr_rest.split_at_mut(len_elems);
            norm_rest = nr;
            clr_rest = cr;
            let src_chunk = &tnf[start_c * TNF_DIM..end_c * TNF_DIM];

            s.spawn(move || {
                let count = end_c - start_c;
                for i in 0..count {
                    let off = i * TNF_DIM;
                    let src = &src_chunk[off..off + TNF_DIM];
                    let dst_n = &mut norm_chunk[off..off + TNF_DIM];
                    let dst_c = &mut clr_chunk[off..off + TNF_DIM];

                    let mut norm2 = 0.0f32;
                    let mut log_sum = 0.0f32;
                    for j in 0..TNF_DIM {
                        let v = src[j];
                        norm2 += v * v;
                        let lv = v.max(1e-6f32).ln();
                        dst_c[j] = lv;
                        log_sum += lv;
                    }
                    let inv_norm = if norm2 > 0.0 { 1.0 / norm2.sqrt() } else { 1.0 };
                    let mean_log = log_sum / (TNF_DIM as f32);
                    for j in 0..TNF_DIM {
                        dst_n[j] = src[j] * inv_norm;
                        dst_c[j] -= mean_log;
                    }
                }
            });
        }
    });

    (tnf_norm, tnf_clr)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_tnf_tables_and_clr() {
        let tbl = TnfTables::new();
        let seq = b"ACGTACGTACGTACGTGGGGCCCC";
        let (gc, tnf) = tbl.compute_gc_and_tnf(seq);
        assert!((gc - (16.0 / 24.0)).abs() < 1e-5);
        let sum: f32 = tnf.iter().sum();
        assert!((sum - 1.0).abs() < 1e-5);

        let (norm, clr) = derive_tnf_norm_and_clr(&tnf, 1, 1);
        let l2: f32 = norm.iter().map(|x| x * x).sum::<f32>().sqrt();
        assert!((l2 - 1.0).abs() < 1e-5);
        let mean_clr: f32 = clr.iter().sum::<f32>() / (TNF_DIM as f32);
        assert!(mean_clr.abs() < 1e-5);
    }
}
