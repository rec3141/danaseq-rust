//! `clumpify` optical and exact/substitution deduplication
//! plus lightweight k-mer error correction (`ecc`).

use std::collections::{HashMap, HashSet};
use std::time::Instant;

use crate::cli::{IoConfig, ParsedArgs};
use crate::io::{
    header_first_token_colons, parse_illumina_coord, validate_output_paths, IlluminaCoord,
    PairReader, PairWriter, ReadUnit,
};
use crate::kmer::BASE_TO_2BIT;

const MAX_BUCKET_SCAN: usize = 32;
const FNV_OFFSET_64: u64 = 0xcbf2_9ce4_8422_2325;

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
        // Default subs=2 matches BBTools clumpify dupesubs=2.
        let raw_subs = args.get_usize(&["subs", "dupesubs"], 2)?;
        let subs = if raw_subs > 2 {
            eprintln!(
                "[WARNING] clumpify dupesubs={raw_subs} exceeds supported maximum 2; clamping to 2"
            );
            2
        } else {
            raw_subs
        };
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
             Flags: dedupe optical dupedist=40 dupesubs=2 ecc passes=1 reorder qin=auto|33|64 interleaved=t|f t=N\n\
             Note: optical mode requires native Illumina tile coordinates (>=6 colons); on\n\
                   non-native/unparseable headers a warning is emitted and all reads are kept."
        );
        return Ok(());
    }
    let t0 = Instant::now();
    let cfg = ClumpifyConfig::from_args(args)?;

    let input_paths: Vec<&str> = [cfg.io.in1.as_deref(), cfg.io.in2.as_deref()]
        .into_iter()
        .flatten()
        .collect();
    let output_paths: Vec<&str> = [cfg.io.out1.as_deref(), cfg.io.out2.as_deref()]
        .into_iter()
        .flatten()
        .collect();
    validate_output_paths(&input_paths, &output_paths, cfg.io.overwrite)
        .map_err(|e| e.to_string())?;

    let mut reader = PairReader::open(&cfg.io, false).map_err(|e| e.to_string())?;
    let mut writer = PairWriter::open(
        cfg.io.out1.as_deref(),
        cfg.io.out2.as_deref(),
        cfg.io.zip_level,
        cfg.io.overwrite,
    )
    .map_err(|e| e.to_string())?;

    // Inspect first header to check whether native Illumina coordinates exist (>= 6 colons).
    let first_header = reader.peek_first_header().map_err(|e| e.to_string())?;
    let native_headers = first_header
        .as_deref()
        .map(|h| header_first_token_colons(h) >= 6 && parse_illumina_coord(h).is_some())
        .unwrap_or(false);

    let (dedupe_active, optical_active) = if cfg.optical && !native_headers {
        if first_header.is_some() {
            eprintln!(
                "[WARNING] clumpify optical mode requires native Illumina tile coordinates (>=6 colons); non-native/unparseable headers detected — skipping optical deduplication and keeping all reads (omit 'optical' for full PCR/sequence deduplication)"
            );
        }
        (false, false)
    } else {
        (cfg.dedupe, cfg.optical)
    };

    // Fast streaming path: passthrough (no dedupe, no ecc) or exact non-optical dedupe (subs == 0).
    if !dedupe_active && !cfg.ecc {
        let mut in_units = 0u64;
        while let Some(unit) = reader.next_unit().map_err(|e| e.to_string())? {
            in_units += 1;
            writer
                .write_unit(&unit.r1, unit.r2.as_ref())
                .map_err(|e| e.to_string())?;
        }
        writer.finish().map_err(|e| e.to_string())?;
        print_clumpify_summary(
            in_units,
            in_units,
            reader.paired,
            false,
            t0.elapsed().as_secs_f64(),
        );
        return Ok(());
    }

    if dedupe_active && !optical_active && cfg.subs == 0 && !cfg.ecc {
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
        writer.finish().map_err(|e| e.to_string())?;
        print_clumpify_summary(
            in_units,
            kept_units,
            reader.paired,
            optical_active,
            t0.elapsed().as_secs_f64(),
        );
        return Ok(());
    }

    // Load all units for optical dedup, mismatch dedup, or ECC.
    let mut units: Vec<ReadUnit> = Vec::new();
    while let Some(u) = reader.next_unit().map_err(|e| e.to_string())? {
        units.push(u);
    }
    let in_units = units.len() as u64;

    if cfg.ecc && !units.is_empty() {
        apply_lightweight_ecc(&mut units, 33, cfg.passes);
    }

    let keep_mask = if dedupe_active && !units.is_empty() {
        deduplicate_units(&units, optical_active, cfg.dupedist, cfg.subs, 33)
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
    writer.finish().map_err(|e| e.to_string())?;
    print_clumpify_summary(
        in_units,
        kept_units,
        reader.paired,
        optical_active,
        t0.elapsed().as_secs_f64(),
    );
    Ok(())
}

/// Deduplicate `units` using exact + optional pigeonhole mismatch hashing (`subs <= 2`).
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
    let max_mm = subs.min(2);
    let num_slices = if max_mm >= 1 { max_mm + 1 } else { 0 };

    let quals: Vec<u32> = units.iter().map(|u| unit_qual_sum(u, qin)).collect();
    let coords: Vec<Option<IlluminaCoord>> = if optical {
        units.iter().map(|u| parse_illumina_coord(&u.r1.header)).collect()
    } else {
        Vec::new()
    };

    // Exact match buckets keyed by `(lane, tile, h128)` (lane/tile = 0 in non-optical mode).
    let mut exact_map: HashMap<(u32, u32, u128), Vec<usize>> = HashMap::with_capacity(n);
    // Pigeonhole slice buckets (`max_mm + 1` equal slices across `r1 || r2`) for `max_mm` in 1..=2.
    let mut slice_maps: Vec<HashMap<(u32, u32, u32, u32, u64), Vec<usize>>> = (0..num_slices)
        .map(|_| HashMap::with_capacity(n))
        .collect();

    for i in 0..n {
        let (lane, tile) = if optical {
            match coords[i] {
                Some(c) => (c.lane, c.tile),
                None => continue,
            }
        } else {
            (0, 0)
        };

        let u = &units[i];
        let h128 = hash_unit_128(u);
        let l1 = u.r1.seq.len() as u32;
        let l2 = u.r2.as_ref().map_or(0, |r| r.seq.len() as u32);

        let mut dup_of: Option<usize> = None;

        // 1. Check exact matches first.
        if let Some(bucket) = exact_map.get_mut(&(lane, tile, h128)) {
            dup_of = scan_bucket_for_dup(
                bucket,
                &keep,
                units,
                u,
                0,
                optical,
                if optical { coords[i] } else { None },
                &coords,
                dist_sq_max,
            );
        }

        // 2. Check mismatch candidates via `(max_mm + 1)` pigeonhole slice hashes.
        let sh = if num_slices > 0 {
            slice_hashes(u, num_slices)
        } else {
            [0u64; 3]
        };
        if dup_of.is_none() && num_slices > 0 {
            for s in 0..num_slices {
                if let Some(bucket) = slice_maps[s].get_mut(&(lane, tile, l1, l2, sh[s])) {
                    dup_of = scan_bucket_for_dup(
                        bucket,
                        &keep,
                        units,
                        u,
                        max_mm,
                        optical,
                        if optical { coords[i] } else { None },
                        &coords,
                        dist_sq_max,
                    );
                    if dup_of.is_some() {
                        break;
                    }
                }
            }
        }

        let insert_i = if let Some(j) = dup_of {
            // Keep the higher-quality representative.
            if quals[i] > quals[j] {
                keep[j] = false;
                keep[i] = true;
                true
            } else {
                keep[i] = false;
                false
            }
        } else {
            true
        };

        if insert_i {
            push_live(exact_map.entry((lane, tile, h128)).or_default(), i, &keep);
            for s in 0..num_slices {
                push_live(
                    slice_maps[s]
                        .entry((lane, tile, l1, l2, sh[s]))
                        .or_default(),
                    i,
                    &keep,
                );
            }
        }
    }

    keep
}

/// Scan up to `MAX_BUCKET_SCAN` live entries in `bucket`, skipping replaced entries
/// and compacting dead entries when they accumulate.
#[allow(clippy::too_many_arguments)]
fn scan_bucket_for_dup(
    bucket: &mut Vec<usize>,
    keep: &[bool],
    units: &[ReadUnit],
    query: &ReadUnit,
    max_mm: usize,
    optical: bool,
    query_coord: Option<IlluminaCoord>,
    coords: &[Option<IlluminaCoord>],
    dist_sq_max: f64,
) -> Option<usize> {
    let mut live_checked = 0usize;
    let mut dead_seen = 0usize;
    let mut found = None;

    for &j in bucket.iter().rev() {
        if !keep[j] {
            dead_seen += 1;
            continue;
        }
        if units_within_hamming(query, &units[j], max_mm)
            && (!optical || coords_within_dist(query_coord, coords[j], dist_sq_max))
        {
            found = Some(j);
            break;
        }
        live_checked += 1;
        if live_checked >= MAX_BUCKET_SCAN {
            break;
        }
    }

    if dead_seen >= 8 {
        bucket.retain(|&idx| keep[idx]);
    }
    found
}

#[inline]
fn push_live(bucket: &mut Vec<usize>, idx: usize, keep: &[bool]) {
    while bucket.last().is_some_and(|&j| !keep[j]) {
        bucket.pop();
    }
    bucket.push(idx);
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

/// Split total sequence `(r1 || r2)` into `num_slices` (`2` or `3`) equal disjoint slices
/// for pigeonhole mismatch indexing (`subs = num_slices - 1`).
fn slice_hashes(u: &ReadUnit, num_slices: usize) -> [u64; 3] {
    let l1 = u.r1.seq.len();
    let l2 = u.r2.as_ref().map_or(0, |r| r.seq.len());
    let total = l1 + l2;
    let mut out = [0u64; 3];

    for s in 0..num_slices {
        let start = s * total / num_slices;
        let end = (s + 1) * total / num_slices;
        let mut h = FNV_OFFSET_64;
        if end <= l1 {
            h = hash_slice_64(h, &u.r1.seq[start..end]);
        } else if start >= l1 {
            if let Some(ref r2) = u.r2 {
                h = hash_slice_64(h, &r2.seq[start - l1..end - l1]);
            }
        } else {
            h = hash_slice_64(h, &u.r1.seq[start..l1]);
            if let Some(ref r2) = u.r2 {
                h = hash_slice_64(h ^ 0xff, &r2.seq[..end - l1]);
            }
        }
        out[s] = h;
    }
    out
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
