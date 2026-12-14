//! `clumpify` optical and exact/1-mismatch deduplication (safe on SRA headers)
//! plus lightweight k-mer error correction (`ecc`).

use std::collections::{HashMap, HashSet};
use std::time::Instant;

use crate::cli::{IoConfig, ParsedArgs};
use crate::io::{
    header_first_token_colons, parse_illumina_coord, IlluminaCoord, PairReader, PairWriter,
    ReadUnit,
};
use crate::kmer::BASE_TO_2BIT;

const MAX_BUCKET_SCAN: usize = 32;

#[derive(Debug, Clone)]
pub struct ClumpifyConfig {
    pub io: IoConfig,
    pub dedupe: bool,
    pub optical: bool,
    pub dupedist: f64,
    pub subs: usize,
    pub ecc: bool,
    pub passes: usize,
}

impl ClumpifyConfig {
    pub fn from_args(args: &ParsedArgs) -> Result<Self, String> {
        let io = IoConfig::from_args(args)?;
        let optical = args.get_bool(&["optical"], false)?;
        let dedupe = args.get_bool(&["dedupe"], optical)?;
        let ecc = args.get_bool(&["ecc"], false)?;
        // Default subs=1 when dedupe is active so both exact and 1-mismatch duplicates are caught.
        let subs = args.get_usize(&["subs", "dupesubs"], 1)?;
        let dupedist = args.get_f64(&["dupedist"], 40.0)?;
        let passes = args.get_usize(&["passes"], 1)?.clamp(1, 4);

        Ok(Self {
            io,
            dedupe,
            optical,
            dupedist,
            subs,
            ecc,
            passes,
        })
    }
}

pub fn run_clumpify(args: &ParsedArgs) -> Result<(), String> {
    if args.kv.contains_key("help") {
        eprintln!(
            "bbduk-rs clumpify - Pure-Rust drop-in replacement for BBTools clumpify.sh\n\
             Usage: bbduk-rs clumpify in=<fq> [in2=<fq>] out=<fq> [out2=<fq>]\n\
             Flags: dedupe optical dupedist=40 subs=1 ecc passes=1 reorder interleaved=t|f t=N"
        );
        return Ok(());
    }
    let t0 = Instant::now();
    let cfg = ClumpifyConfig::from_args(args)?;

    let mut reader = PairReader::open(&cfg.io, false).map_err(|e| e.to_string())?;
    let mut writer = PairWriter::open(
        cfg.io.out1.as_deref(),
        cfg.io.out2.as_deref(),
        cfg.io.zip_level,
    )
    .map_err(|e| e.to_string())?;

    // Inspect first header to check whether native Illumina coordinates exist (>= 6 colons).
    let first_header = reader.peek_first_header().map_err(|e| e.to_string())?;
    let native_headers = first_header
        .as_deref()
        .map(|h| header_first_token_colons(h) >= 6 && parse_illumina_coord(h).is_some())
        .unwrap_or(false);

    let optical_active = if cfg.optical && !native_headers {
        eprintln!(
            "[INFO] Non-native/SRA headers detected (<6 colons) — skipping optical coordinates, using safe sequence deduplication"
        );
        false
    } else {
        cfg.optical
    };

    // Fast streaming path: exact non-optical dedupe (subs == 0) without buffering all reads.
    if cfg.dedupe && !optical_active && cfg.subs == 0 && !cfg.ecc {
        let mut seen: HashSet<u128> = HashSet::new();
        let mut in_units = 0u64;
        let mut kept_units = 0u64;
        while let Some(unit) = reader.next_unit().map_err(|e| e.to_string())? {
            in_units += 1;
            let h = hash_unit_128(&unit);
            if seen.insert(h) {
                kept_units += 1;
                writer
                    .write_unit(&unit.r1, unit.r2.as_ref())
                    .map_err(|e| e.to_string())?;
            }
        }
        writer.flush().map_err(|e| e.to_string())?;
        print_clumpify_summary(
            in_units,
            kept_units,
            reader.paired,
            optical_active,
            t0.elapsed().as_secs_f64(),
        );
        return Ok(());
    }

    // Load all units for optical dedup, 1-mismatch dedup, or ECC.
    let mut units: Vec<ReadUnit> = Vec::new();
    while let Some(u) = reader.next_unit().map_err(|e| e.to_string())? {
        units.push(u);
    }
    let in_units = units.len() as u64;

    if cfg.ecc && !units.is_empty() {
        apply_lightweight_ecc(&mut units, cfg.io.qin, cfg.passes);
    }

    let keep_mask = if cfg.dedupe && !units.is_empty() {
        deduplicate_units(&units, optical_active, cfg.dupedist, cfg.subs, cfg.io.qin)
    } else {
        vec![true; units.len()]
    };

    let mut kept_units = 0u64;
    for (u, &keep) in units.iter().zip(keep_mask.iter()) {
        if keep {
            kept_units += 1;
            writer
                .write_unit(&u.r1, u.r2.as_ref())
                .map_err(|e| e.to_string())?;
        }
    }
    writer.flush().map_err(|e| e.to_string())?;
    print_clumpify_summary(
        in_units,
        kept_units,
        reader.paired,
        optical_active,
        t0.elapsed().as_secs_f64(),
    );
    Ok(())
}

/// Deduplicate `units` using exact + optional 1-mismatch pigeonhole hashing.
/// When `optical` is true, duplicates are only removed if on the same `(lane, tile)`
/// within Euclidean distance `<= dupedist`. Keeps the highest-quality representative.
pub fn deduplicate_units(
    units: &[ReadUnit],
    optical: bool,
    dupedist: f64,
    subs: usize,
    qin: u8,
) -> Vec<bool> {
    let n = units.len();
    let mut keep = vec![true; n];
    let dist_sq_max = dupedist * dupedist;

    let quals: Vec<u32> = units.iter().map(|u| unit_qual_sum(u, qin)).collect();
    let coords: Vec<Option<IlluminaCoord>> = if optical {
        units.iter().map(|u| parse_illumina_coord(&u.r1.header)).collect()
    } else {
        Vec::new()
    };

    // Exact match buckets keyed by 128-bit sequence hash.
    let mut exact_map: HashMap<u128, Vec<usize>> = HashMap::with_capacity(n);
    // Pigeonhole half-key buckets for 1-mismatch detection when `subs >= 1`.
    let mut left_map: HashMap<(u32, u32, u64), Vec<usize>> = if subs >= 1 {
        HashMap::with_capacity(n)
    } else {
        HashMap::new()
    };
    let mut right_map: HashMap<(u32, u32, u64), Vec<usize>> = if subs >= 1 {
        HashMap::with_capacity(n)
    } else {
        HashMap::new()
    };

    for i in 0..n {
        let u = &units[i];
        let h128 = hash_unit_128(u);
        let l1 = u.r1.seq.len() as u32;
        let l2 = u.r2.as_ref().map_or(0, |r| r.seq.len() as u32);

        let mut dup_of: Option<usize> = None;

        // 1. Check exact matches first.
        if let Some(bucket) = exact_map.get(&h128) {
            for &j in bucket.iter().take(MAX_BUCKET_SCAN) {
                if !keep[j] {
                    continue;
                }
                if units_within_hamming(u, &units[j], 0)
                    && (!optical || coords_within_dist(coords[i], coords[j], dist_sq_max))
                {
                    dup_of = Some(j);
                    break;
                }
            }
        }

        // 2. Check 1-mismatch candidates via pigeonhole left/right half hashes.
        let (lh, rh) = if subs >= 1 {
            half_hashes(u)
        } else {
            (0, 0)
        };
        if dup_of.is_none() && subs >= 1 {
            let max_mm = subs.min(1);
            'search: for (map, key) in [(&left_map, (l1, l2, lh)), (&right_map, (l1, l2, rh))] {
                if let Some(bucket) = map.get(&key) {
                    for &j in bucket.iter().take(MAX_BUCKET_SCAN) {
                        if !keep[j] {
                            continue;
                        }
                        if units_within_hamming(u, &units[j], max_mm)
                            && (!optical || coords_within_dist(coords[i], coords[j], dist_sq_max))
                        {
                            dup_of = Some(j);
                            break 'search;
                        }
                    }
                }
            }
        }

        if let Some(j) = dup_of {
            // Keep the higher-quality representative.
            if quals[i] > quals[j] {
                keep[j] = false;
                keep[i] = true;
                exact_map.entry(h128).or_default().push(i);
                if subs >= 1 {
                    left_map.entry((l1, l2, lh)).or_default().push(i);
                    right_map.entry((l1, l2, rh)).or_default().push(i);
                }
            } else {
                keep[i] = false;
            }
        } else {
            exact_map.entry(h128).or_default().push(i);
            if subs >= 1 {
                left_map.entry((l1, l2, lh)).or_default().push(i);
                right_map.entry((l1, l2, rh)).or_default().push(i);
            }
        }
    }

    keep
}

fn coords_within_dist(a: Option<IlluminaCoord>, b: Option<IlluminaCoord>, dist_sq_max: f64) -> bool {
    match (a, b) {
        (Some(ca), Some(cb)) => {
            if ca.lane != cb.lane || ca.tile != cb.tile {
                return false;
            }
            let dx = (ca.x - cb.x) as f64;
            let dy = (ca.y - cb.y) as f64;
            dx * dx + dy * dy <= dist_sq_max
        }
        _ => false,
    }
}

fn unit_qual_sum(u: &ReadUnit, qin: u8) -> u32 {
    let s1: u32 = u.r1.qual.iter().map(|&q| q.saturating_sub(qin) as u32).sum();
    let s2: u32 = u
        .r2
        .as_ref()
        .map_or(0, |r| r.qual.iter().map(|&q| q.saturating_sub(qin) as u32).sum());
    s1 + s2
}

fn units_within_hamming(a: &ReadUnit, b: &ReadUnit, max_mm: usize) -> bool {
    if a.r1.seq.len() != b.r1.seq.len() {
        return false;
    }
    let mut mm = 0usize;
    for (&x, &y) in a.r1.seq.iter().zip(b.r1.seq.iter()) {
        if !x.eq_ignore_ascii_case(&y) {
            mm += 1;
            if mm > max_mm {
                return false;
            }
        }
    }
    match (&a.r2, &b.r2) {
        (Some(r2a), Some(r2b)) => {
            if r2a.seq.len() != r2b.seq.len() {
                return false;
            }
            for (&x, &y) in r2a.seq.iter().zip(r2b.seq.iter()) {
                if !x.eq_ignore_ascii_case(&y) {
                    mm += 1;
                    if mm > max_mm {
                        return false;
                    }
                }
            }
            true
        }
        (None, None) => true,
        _ => false,
    }
}

fn hash_slice_64(mut h: u64, seq: &[u8]) -> u64 {
    for &b in seq {
        h ^= b.to_ascii_uppercase() as u64;
        h = h.wrapping_mul(0x1000_0000_01b3);
    }
    h
}

fn hash_slice_alt64(mut h: u64, seq: &[u8]) -> u64 {
    for &b in seq {
        h = h.rotate_left(7) ^ (b.to_ascii_uppercase() as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15);
    }
    h ^ (h >> 33)
}

fn hash_unit_128(u: &ReadUnit) -> u128 {
    let mut h1 = hash_slice_64(0xcbf2_9ce4_8422_2325, &u.r1.seq);
    let mut h2 = hash_slice_alt64(0x243f_6a88_85a3_08d3, &u.r1.seq);
    if let Some(ref r2) = u.r2 {
        h1 = hash_slice_64(h1 ^ 0xff, &r2.seq);
        h2 = hash_slice_alt64(h2 ^ 0x55, &r2.seq);
    }
    ((h1 as u128) << 64) | (h2 as u128)
}

/// Split total sequence `(r1 || r2)` into two halves for pigeonhole 1-mismatch indexing.
fn half_hashes(u: &ReadUnit) -> (u64, u64) {
    let l1 = u.r1.seq.len();
    let l2 = u.r2.as_ref().map_or(0, |r| r.seq.len());
    let total = l1 + l2;
    let mid = total / 2;

    let mut lh = 0xcbf2_9ce4_8422_2325u64;
    let mut rh = 0xcbf2_9ce4_8422_2325u64;

    if mid <= l1 {
        lh = hash_slice_64(lh, &u.r1.seq[..mid]);
        rh = hash_slice_64(rh, &u.r1.seq[mid..]);
        if let Some(ref r2) = u.r2 {
            rh = hash_slice_64(rh ^ 0xff, &r2.seq);
        }
    } else {
        lh = hash_slice_64(lh, &u.r1.seq);
        if let Some(ref r2) = u.r2 {
            let cut = mid - l1;
            lh = hash_slice_64(lh ^ 0xff, &r2.seq[..cut]);
            rh = hash_slice_64(rh, &r2.seq[cut..]);
        }
    }
    (lh, rh)
}

/// Lightweight k-mer abundance error correction for `clumpify ecc` mode.
/// Corrects low-quality singleton 21-mer bases when an alternative single-base substitution
/// has high k-mer support across the dataset.
fn apply_lightweight_ecc(units: &mut [ReadUnit], qin: u8, passes: usize) {
    const K: usize = 21;
    const MASK: u64 = (1u64 << (2 * K)) - 1;
    const RC_SHIFT: usize = 2 * (K - 1);
    const BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];

    for _ in 0..passes {
        let mut counts: HashMap<u64, u16> = HashMap::new();
        for u in units.iter() {
            count_kmers(&u.r1.seq, K, MASK, RC_SHIFT, &mut counts);
            if let Some(ref r2) = u.r2 {
                count_kmers(&r2.seq, K, MASK, RC_SHIFT, &mut counts);
            }
        }
        let mut any_fix = false;
        for u in units.iter_mut() {
            if ecc_read(&mut u.r1.seq, &mut u.r1.qual, qin, K, MASK, &BASES, &counts) {
                any_fix = true;
            }
            if let Some(ref mut r2) = u.r2 {
                if ecc_read(&mut r2.seq, &mut r2.qual, qin, K, MASK, &BASES, &counts) {
                    any_fix = true;
                }
            }
        }
        if !any_fix {
            break;
        }
    }
}

fn count_kmers(seq: &[u8], k: usize, mask: u64, rc_shift: usize, counts: &mut HashMap<u64, u16>) {
    let mut fwd = 0u64;
    let mut rev = 0u64;
    let mut valid = 0usize;
    for &b in seq {
        let c = BASE_TO_2BIT[b as usize];
        if c < 4 {
            fwd = ((fwd << 2) | c as u64) & mask;
            rev = (rev >> 2) | (((c ^ 3) as u64) << rc_shift);
            valid += 1;
            if valid >= k {
                let key = fwd.min(rev);
                let e = counts.entry(key).or_insert(0);
                *e = e.saturating_add(1);
            }
        } else {
            fwd = 0;
            rev = 0;
            valid = 0;
        }
    }
}

fn ecc_read(
    seq: &mut [u8],
    qual: &mut [u8],
    qin: u8,
    k: usize,
    _mask: u64,
    bases: &[u8; 4],
    counts: &HashMap<u64, u16>,
) -> bool {
    if seq.len() < k {
        return false;
    }
    let mut changed = false;
    for i in 0..seq.len() {
        let q = qual[i].saturating_sub(qin);
        if q > 20 {
            continue;
        }
        let win_start = i.saturating_sub(k / 2).min(seq.len() - k);
        let pos_in_k = i - win_start;
        let orig = BASE_TO_2BIT[seq[i] as usize];
        if orig >= 4 {
            continue;
        }
        let cur_key = match encode_canon(&seq[win_start..win_start + k]) {
            Some(v) => v,
            None => continue,
        };
        let cur_cnt = counts.get(&cur_key).copied().unwrap_or(0);
        if cur_cnt >= 3 {
            continue;
        }
        let mut best_base = orig;
        let mut best_cnt = cur_cnt;
        let mut alt_hits = 0usize;
        for alt in 0..4u8 {
            if alt == orig {
                continue;
            }
            let saved = seq[win_start + pos_in_k];
            seq[win_start + pos_in_k] = bases[alt as usize];
            if let Some(k2) = encode_canon(&seq[win_start..win_start + k]) {
                let c2 = counts.get(&k2).copied().unwrap_or(0);
                if c2 >= 4 && c2 >= cur_cnt.saturating_mul(3) {
                    alt_hits += 1;
                    if c2 > best_cnt {
                        best_cnt = c2;
                        best_base = alt;
                    }
                }
            }
            seq[win_start + pos_in_k] = saved;
        }
        if alt_hits == 1 && best_base != orig {
            seq[i] = bases[best_base as usize];
            qual[i] = qin.saturating_add(25);
            changed = true;
        }
    }
    changed
}

fn encode_canon(slice: &[u8]) -> Option<u64> {
    let k = slice.len();
    let mut fwd = 0u64;
    let mut rev = 0u64;
    let rc_shift = 2 * (k - 1);
    for &b in slice {
        let c = BASE_TO_2BIT[b as usize];
        if c >= 4 {
            return None;
        }
        fwd = (fwd << 2) | c as u64;
        rev = (rev >> 2) | (((c ^ 3) as u64) << rc_shift);
    }
    Some(fwd.min(rev))
}

fn print_clumpify_summary(
    in_units: u64,
    kept_units: u64,
    paired: bool,
    optical: bool,
    secs: f64,
) {
    let mult = if paired { 2 } else { 1 };
    let in_reads = in_units * mult;
    let kept_reads = kept_units * mult;
    let dupes = in_reads.saturating_sub(kept_reads);
    let pct = if in_reads == 0 {
        0.0
    } else {
        100.0 * (dupes as f64) / (in_reads as f64)
    };
    eprintln!("Reads In:               \t{in_reads}");
    eprintln!(
        "Duplicates Found:       \t{dupes} \t({pct:.2}%){}",
        if optical { " [optical]" } else { "" }
    );
    eprintln!("Reads Out:              \t{kept_reads}");
    eprintln!("Time:                   \t{secs:.3} seconds.");
}
