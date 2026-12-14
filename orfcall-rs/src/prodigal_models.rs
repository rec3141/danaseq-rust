//! Loader and precomputed lookup tables for Prodigal 2.6.3's 50 metagenomic training models.
//!
//! Derived from PRODIGAL (PROkaryotic DynamIc Programming Genefinding ALgorithm) v2.6.3
//! Copyright (C) 2007-2016 University of Tennessee / UT-Battelle
//! Code Author: Doug Hyatt
//! License: GPL-3.0-only

use std::io::{Cursor, Read};
use std::sync::OnceLock;

use crate::zlib::GzReader;

const PACKED_MODELS_GZ: &[u8] = include_bytes!("../data/prodigal_meta50.bin.gz");

pub const NUM_META: usize = 50;

/// Active motif weight tables for non-Shine-Dalgarno models (`uses_sd == false`).
/// Indexed as `[spacer_idx * width + motif_ndx]` where `spacer_idx` is in `0..4`.
#[derive(Debug, Clone)]
pub struct MotifWeights {
    /// Length-3 motifs: `4 * 64` entries.
    pub len3: Vec<f64>,
    /// Length-4 motifs: `4 * 256` entries.
    pub len4: Vec<f64>,
    /// Length-5 motifs: `4 * 1024` entries.
    pub len5: Vec<f64>,
    /// Length-6 motifs: `4 * 4096` entries.
    pub len6: Vec<f64>,
}

/// Precomputed Prodigal 2.6.3 training model with exact lookup tables.
#[derive(Debug, Clone)]
pub struct ProdigalModel {
    pub index: usize,
    pub desc: String,
    pub gc: f64,
    pub trans_table: i32,
    pub uses_sd: bool,
    pub st_wt: f64,
    pub bias: [f64; 3],
    pub type_wt: [f64; 3],
    pub rbs_wt: [f64; 28],
    pub ups_comp: [[f64; 4]; 32],
    pub no_mot: f64,
    pub gene_dc: Vec<f64>,
    pub mot_wt: Option<MotifWeights>,
    /// Precomputed exact Shine-Dalgarno best bin index for `(d - 6) * 64 + mask` (`d = start - pos` in `6..=20`).
    pub sd_exact_lut: [u8; 15 * 64],
    /// Precomputed 1-mismatch Shine-Dalgarno best bin index for `(d - 6) * 64 + mask`.
    pub sd_mm_lut: [u8; 15 * 64],
    /// Precomputed length factor `lfac` for integer codon counts `0..=1000`.
    pub lfac_lut: Vec<f64>,
    /// Value of `lfac` at 1000 codons (used for linear extrapolation above 1000 codons).
    pub lfac_1000: f64,
}

static META_MODELS: OnceLock<Vec<ProdigalModel>> = OnceLock::new();

/// Return the 50 preloaded Prodigal 2.6.3 metagenomic models (decompressed once per process).
pub fn prodigal_meta_models() -> &'static [ProdigalModel] {
    META_MODELS.get_or_init(|| {
        load_packed_models(PACKED_MODELS_GZ)
            .expect("embedded prodigal_meta50.bin.gz must decompress cleanly")
    })
}

struct BinReader<'a> {
    data: &'a [u8],
    pos: usize,
}

impl<'a> BinReader<'a> {
    fn new(data: &'a [u8]) -> Self {
        Self { data, pos: 0 }
    }

    fn read_bytes(&mut self, n: usize) -> Result<&'a [u8], String> {
        if self.pos + n > self.data.len() {
            return Err("unexpected EOF while reading packed Prodigal models".to_string());
        }
        let s = &self.data[self.pos..self.pos + n];
        self.pos += n;
        Ok(s)
    }

    fn read_u8(&mut self) -> Result<u8, String> {
        Ok(self.read_bytes(1)?[0])
    }

    fn read_u16(&mut self) -> Result<u16, String> {
        let b = self.read_bytes(2)?;
        Ok(u16::from_le_bytes([b[0], b[1]]))
    }

    fn read_u32(&mut self) -> Result<u32, String> {
        let b = self.read_bytes(4)?;
        Ok(u32::from_le_bytes([b[0], b[1], b[2], b[3]]))
    }

    fn read_i32(&mut self) -> Result<i32, String> {
        let b = self.read_bytes(4)?;
        Ok(i32::from_le_bytes([b[0], b[1], b[2], b[3]]))
    }

    fn read_f64(&mut self) -> Result<f64, String> {
        let b = self.read_bytes(8)?;
        Ok(f64::from_le_bytes([
            b[0], b[1], b[2], b[3], b[4], b[5], b[6], b[7],
        ]))
    }

    fn read_f64_vec(&mut self, n: usize) -> Result<Vec<f64>, String> {
        let bytes = self.read_bytes(n * 8)?;
        let mut out = Vec::with_capacity(n);
        for chunk in bytes.chunks_exact(8) {
            out.push(f64::from_le_bytes([
                chunk[0], chunk[1], chunk[2], chunk[3], chunk[4], chunk[5], chunk[6], chunk[7],
            ]));
        }
        Ok(out)
    }
}

/// Evaluate Prodigal's `shine_dalgarno_exact` for a given `d = start - pos` (`6..=20`)
/// and 6-bit `AGGAGG` match mask.
fn eval_sd_exact(d: i32, mask: u8, rwt: &[f64; 28]) -> u8 {
    let limit = 6.min(d - 4).max(0) as usize;
    let mut m = [-10.0f64; 6];
    for i in 0..limit {
        if (mask >> i) & 1 != 0 {
            m[i] = if i % 3 == 0 { 2.0 } else { 3.0 };
        }
    }

    let mut max_val: usize = 0;
    let mut i = limit;
    while i >= 3 {
        for j in 0..=(limit - i) {
            let mut cur_ctr = -2.0f64;
            let mut mism = 0usize;
            for k in j..(j + i) {
                cur_ctr += m[k];
                if m[k] < 0.0 {
                    mism += 1;
                }
            }
            if mism > 0 {
                continue;
            }
            let rdis = d - (j + i) as i32;
            let dis_flag = if rdis < 5 && i < 5 {
                2
            } else if rdis < 5 && i >= 5 {
                1
            } else if rdis > 10 && rdis <= 12 && i < 5 {
                1
            } else if rdis > 10 && rdis <= 12 && i >= 5 {
                2
            } else if rdis >= 13 {
                3
            } else {
                0
            };
            if rdis > 15 || cur_ctr < 6.0 {
                continue;
            }

            let cur_val: usize = if cur_ctr == 6.0 && dis_flag == 2 {
                1
            } else if cur_ctr == 6.0 && dis_flag == 3 {
                2
            } else if (cur_ctr == 8.0 || cur_ctr == 9.0) && dis_flag == 3 {
                3
            } else if cur_ctr == 6.0 && dis_flag == 1 {
                6
            } else if (cur_ctr == 11.0 || cur_ctr == 12.0 || cur_ctr == 14.0) && dis_flag == 3 {
                10
            } else if (cur_ctr == 8.0 || cur_ctr == 9.0) && dis_flag == 2 {
                11
            } else if (cur_ctr == 8.0 || cur_ctr == 9.0) && dis_flag == 1 {
                12
            } else if cur_ctr == 6.0 && dis_flag == 0 {
                13
            } else if cur_ctr == 8.0 && dis_flag == 0 {
                15
            } else if cur_ctr == 9.0 && dis_flag == 0 {
                16
            } else if cur_ctr == 11.0 && dis_flag == 2 {
                20
            } else if cur_ctr == 11.0 && dis_flag == 1 {
                21
            } else if cur_ctr == 11.0 && dis_flag == 0 {
                22
            } else if cur_ctr == 12.0 && dis_flag == 2 {
                20
            } else if cur_ctr == 12.0 && dis_flag == 1 {
                23
            } else if cur_ctr == 12.0 && dis_flag == 0 {
                24
            } else if cur_ctr == 14.0 && dis_flag == 2 {
                25
            } else if cur_ctr == 14.0 && dis_flag == 1 {
                26
            } else if cur_ctr == 14.0 && dis_flag == 0 {
                27
            } else {
                0
            };

            if rwt[cur_val] < rwt[max_val] {
                continue;
            }
            if rwt[cur_val] == rwt[max_val] && cur_val < max_val {
                continue;
            }
            max_val = cur_val;
        }
        i -= 1;
    }

    max_val as u8
}

/// Evaluate Prodigal's `shine_dalgarno_mm` (1-mismatch 5/6-mers) for `d = start - pos`
/// and 6-bit `AGGAGG` match mask.
fn eval_sd_mm(d: i32, mask: u8, rwt: &[f64; 28]) -> u8 {
    let limit = 6.min(d - 4).max(0) as usize;
    let mut m = [-10.0f64; 6];
    for i in 0..limit {
        let hit = (mask >> i) & 1 != 0;
        if i % 3 == 0 {
            m[i] = if hit { 2.0 } else { -3.0 };
        } else {
            m[i] = if hit { 3.0 } else { -2.0 };
        }
    }

    let mut max_val: usize = 0;
    let mut i = limit;
    while i >= 5 {
        for j in 0..=(limit - i) {
            let mut cur_ctr = -2.0f64;
            let mut mism = 0usize;
            for k in j..(j + i) {
                cur_ctr += m[k];
                if m[k] < 0.0 {
                    mism += 1;
                    if k <= j + 1 || k >= j + i - 2 {
                        cur_ctr -= 10.0;
                    }
                }
            }
            if mism != 1 {
                continue;
            }
            let rdis = d - (j + i) as i32;
            let dis_flag = if rdis < 5 {
                1
            } else if rdis > 10 && rdis <= 12 {
                2
            } else if rdis >= 13 {
                3
            } else {
                0
            };
            if rdis > 15 || cur_ctr < 6.0 {
                continue;
            }

            let cur_val: usize = if (cur_ctr == 6.0 || cur_ctr == 7.0) && dis_flag == 3 {
                2
            } else if cur_ctr == 9.0 && dis_flag == 3 {
                3
            } else if cur_ctr == 6.0 && dis_flag == 2 {
                4
            } else if cur_ctr == 6.0 && dis_flag == 1 {
                5
            } else if cur_ctr == 6.0 && dis_flag == 0 {
                9
            } else if cur_ctr == 7.0 && dis_flag == 2 {
                7
            } else if cur_ctr == 7.0 && dis_flag == 1 {
                8
            } else if cur_ctr == 7.0 && dis_flag == 0 {
                14
            } else if cur_ctr == 9.0 && dis_flag == 2 {
                17
            } else if cur_ctr == 9.0 && dis_flag == 1 {
                18
            } else if cur_ctr == 9.0 && dis_flag == 0 {
                19
            } else {
                0
            };

            if rwt[cur_val] < rwt[max_val] {
                continue;
            }
            if rwt[cur_val] == rwt[max_val] && cur_val < max_val {
                continue;
            }
            max_val = cur_val;
        }
        i -= 1;
    }

    max_val as u8
}

fn build_sd_luts(rwt: &[f64; 28]) -> ([u8; 15 * 64], [u8; 15 * 64]) {
    let mut exact = [0u8; 15 * 64];
    let mut mm = [0u8; 15 * 64];
    for d in 6..=20 {
        let base = ((d - 6) as usize) * 64;
        for mask in 0..64u8 {
            exact[base + mask as usize] = eval_sd_exact(d, mask, rwt);
            mm[base + mask as usize] = eval_sd_mm(d, mask, rwt);
        }
    }
    (exact, mm)
}

fn build_lfac_lut(gc: f64, trans_table: i32) -> (Vec<f64>, f64) {
    let no_stop = if trans_table != 11 {
        let mut s = ((1.0 - gc) * (1.0 - gc) * gc) / 8.0;
        s += ((1.0 - gc) * (1.0 - gc) * (1.0 - gc)) / 8.0;
        1.0 - s
    } else {
        let mut s = ((1.0 - gc) * (1.0 - gc) * gc) / 4.0;
        s += ((1.0 - gc) * (1.0 - gc) * (1.0 - gc)) / 8.0;
        1.0 - s
    };

    let p80 = no_stop.powf(80.0);
    let log80 = ((1.0 - p80) / p80).ln();

    let mut lut = vec![0.0f64; 1001];
    for k in 1..=1000usize {
        // Match Prodigal's `gsize = ((float)(abs(stop-ndx) + 3.0)) / 3.0` (exact for integer k <= 1000).
        let gsize = ((k * 3) as f32 as f64) / 3.0;
        let pk = no_stop.powf(gsize);
        lut[k] = ((1.0 - pk) / pk).ln() - log80;
    }
    let p1000 = no_stop.powf(1000.0);
    let lfac_1000 = ((1.0 - p1000) / p1000).ln() - log80;
    (lut, lfac_1000)
}

fn load_packed_models(gz_bytes: &[u8]) -> Result<Vec<ProdigalModel>, String> {
    let mut gz = GzReader::new(Cursor::new(gz_bytes))
        .map_err(|e| format!("failed to initialize gzip reader: {}", e))?;
    let mut raw = Vec::with_capacity(5 * 1024 * 1024);
    gz.read_to_end(&mut raw)
        .map_err(|e| format!("failed to decompress packed models: {}", e))?;

    let mut r = BinReader::new(&raw);
    let magic = r.read_bytes(4)?;
    if magic != b"PM50" {
        return Err("invalid magic in packed Prodigal model archive".to_string());
    }
    let version = r.read_u32()?;
    if version != 1 {
        return Err(format!("unsupported packed model version {}", version));
    }
    let num_meta = r.read_u32()? as usize;
    if num_meta != NUM_META {
        return Err(format!("expected {} models, found {}", NUM_META, num_meta));
    }

    let mut models = Vec::with_capacity(num_meta);
    for idx in 0..num_meta {
        let dlen = r.read_u16()? as usize;
        let desc = String::from_utf8(r.read_bytes(dlen)?.to_vec())
            .map_err(|e| format!("invalid UTF-8 in model description: {}", e))?;
        let gc = r.read_f64()?;
        let trans_table = r.read_i32()?;
        let uses_sd = r.read_u8()? != 0;
        let st_wt = r.read_f64()?;

        let mut bias = [0.0f64; 3];
        for v in &mut bias {
            *v = r.read_f64()?;
        }
        let mut type_wt = [0.0f64; 3];
        for v in &mut type_wt {
            *v = r.read_f64()?;
        }
        let mut rbs_wt = [0.0f64; 28];
        for v in &mut rbs_wt {
            *v = r.read_f64()?;
        }
        let mut ups_comp = [[0.0f64; 4]; 32];
        for row in &mut ups_comp {
            for v in row.iter_mut() {
                *v = r.read_f64()?;
            }
        }
        let no_mot = r.read_f64()?;
        let gene_dc = r.read_f64_vec(4096)?;

        let mot_wt = if !uses_sd {
            let len3 = r.read_f64_vec(4 * 64)?;
            let len4 = r.read_f64_vec(4 * 256)?;
            let len5 = r.read_f64_vec(4 * 1024)?;
            let len6 = r.read_f64_vec(4 * 4096)?;
            Some(MotifWeights {
                len3,
                len4,
                len5,
                len6,
            })
        } else {
            None
        };

        let (sd_exact_lut, sd_mm_lut) = if uses_sd {
            build_sd_luts(&rbs_wt)
        } else {
            ([0u8; 15 * 64], [0u8; 15 * 64])
        };
        let (lfac_lut, lfac_1000) = build_lfac_lut(gc, trans_table);

        models.push(ProdigalModel {
            index: idx,
            desc,
            gc,
            trans_table,
            uses_sd,
            st_wt,
            bias,
            type_wt,
            rbs_wt,
            ups_comp,
            no_mot,
            gene_dc,
            mot_wt,
            sd_exact_lut,
            sd_mm_lut,
            lfac_lut,
            lfac_1000,
        });
    }

    Ok(models)
}
