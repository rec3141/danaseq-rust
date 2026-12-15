//! `filterbytile` tile-level quality outlier filter with instant SRA-header passthrough.

use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{self, Write};
use std::time::Instant;

use crate::cli::{
    is_stdin_spec, is_stdout_spec, wants_fasta_output, wants_gzip_output, IoConfig, ParsedArgs,
};
use crate::io::{
    create_output_file, header_first_token_colons, parse_illumina_coord, validate_output_paths,
    PairReader, PairWriter, ReadUnit,
};

#[derive(Debug, Clone)]
pub struct FilterByTileConfig {
    pub io: IoConfig,
    pub xsize: i32,
    pub ysize: i32,
    pub qd: f64,
    pub min_tile_reads: usize,
}

impl FilterByTileConfig {
    pub fn from_args(args: &ParsedArgs) -> Result<Self, String> {
        let io = IoConfig::from_args(args)?;
        Ok(Self {
            io,
            xsize: args.get_i64(&["xsize"], 500)?.max(1) as i32,
            ysize: args.get_i64(&["ysize"], 500)?.max(1) as i32,
            qd: args.get_f64(&["qd", "qdeviations"], 1.0)?.max(0.1),
            min_tile_reads: args.get_usize(&["minreads", "target"], 10)?.max(1),
        })
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct MicroTileKey {
    pub lane: u32,
    pub tile: u32,
    pub xbin: i32,
    pub ybin: i32,
}

#[derive(Debug, Default, Clone)]
struct TileAccum {
    reads: usize,
    qual_sum: u64,
    base_count: u64,
}

impl TileAccum {
    fn mean_q(&self) -> f64 {
        if self.base_count == 0 {
            0.0
        } else {
            (self.qual_sum as f64) / (self.base_count as f64)
        }
    }
}

pub fn run_filterbytile(args: &ParsedArgs) -> Result<(), String> {
    if args.kv.contains_key("help") {
        eprintln!(
            "bbduk-rs filterbytile - Pure-Rust drop-in replacement for BBTools filterbytile.sh\n\
             Usage: bbduk-rs filterbytile in=<fq> [in2=<fq>] out=<fq> [out2=<fq>]\n\
             Flags: xsize=500 ysize=500 qd=1.0 minreads=10 interleaved=t|f t=N\n\
             Note: Non-native/SRA headers (<6 colons) trigger instant passthrough."
        );
        return Ok(());
    }
    let t0 = Instant::now();
    let cfg = FilterByTileConfig::from_args(args)?;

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
    let first_header = reader.peek_first_header().map_err(|e| e.to_string())?;
    let native_headers = first_header
        .as_deref()
        .map(|h| header_first_token_colons(h) >= 6 && parse_illumina_coord(h).is_some())
        .unwrap_or(false);

    if !native_headers {
        eprintln!(
            "[INFO] Non-native/SRA headers (<6 colons) — filterbytile instant passthrough"
        );
        // Raw byte-copy fast path when input and output are single files with matching compression and format.
        if can_raw_copy(&cfg.io, reader.detected_qin()) {
            let in_p = cfg.io.in1.as_deref().unwrap();
            let out_p = cfg.io.out1.as_deref().unwrap();
            drop(reader);
            let mut src = File::open(in_p).map_err(|e| e.to_string())?;
            let mut dst = create_output_file(out_p, cfg.io.overwrite).map_err(|e| e.to_string())?;
            let bytes = io::copy(&mut src, &mut dst).map_err(|e| e.to_string())?;
            dst.flush().map_err(|e| e.to_string())?;
            eprintln!(
                "Passthrough:            \t{bytes} bytes copied in {:.3} seconds.",
                t0.elapsed().as_secs_f64()
            );
            return Ok(());
        }

        // Stream records directly (handles `in1`/`in2` -> interleaved `out=` or gzip conversion).
        let mut writer = PairWriter::open(
            cfg.io.out1.as_deref(),
            cfg.io.out2.as_deref(),
            cfg.io.zip_level,
            cfg.io.overwrite,
        )
        .map_err(|e| e.to_string())?;
        let mut total_reads = 0u64;
        while let Some(u) = reader.next_unit().map_err(|e| e.to_string())? {
            total_reads += if u.r2.is_some() { 2 } else { 1 };
            writer
                .write_unit(&u.r1, u.r2.as_ref())
                .map_err(|e| e.to_string())?;
        }
        writer.finish().map_err(|e| e.to_string())?;
        eprintln!("Input:                  \t{total_reads} reads");
        eprintln!("Result:                 \t{total_reads} reads (100.00%)");
        eprintln!(
            "Time:                   \t{:.3} seconds.",
            t0.elapsed().as_secs_f64()
        );
        return Ok(());
    }

    // Native Illumina headers: collect per-microtile quality stats, flag outliers, emit clean reads.
    let seekable_files = cfg
        .io
        .in1
        .as_deref()
        .map(|p| !is_stdin_spec(p))
        .unwrap_or(false)
        && cfg
            .io
            .in2
            .as_deref()
            .map(|p| !is_stdin_spec(p))
            .unwrap_or(true);

    let (bad_micro, bad_coarse, buffered_units, in_reads) = if seekable_files {
        let mut micro_stats: HashMap<MicroTileKey, TileAccum> = HashMap::new();
        let mut coarse_stats: HashMap<(u32, u32), TileAccum> = HashMap::new();
        let mut in_reads = 0u64;
        while let Some(u) = reader.next_unit().map_err(|e| e.to_string())? {
            in_reads += if u.r2.is_some() { 2 } else { 1 };
            accumulate_unit(&u, &cfg, &mut micro_stats, &mut coarse_stats);
        }
        let (bm, bc) = identify_bad_tiles(&micro_stats, &coarse_stats, cfg.qd, cfg.min_tile_reads);
        (bm, bc, None, in_reads)
    } else {
        let mut units = Vec::new();
        let mut micro_stats: HashMap<MicroTileKey, TileAccum> = HashMap::new();
        let mut coarse_stats: HashMap<(u32, u32), TileAccum> = HashMap::new();
        let mut in_reads = 0u64;
        while let Some(u) = reader.next_unit().map_err(|e| e.to_string())? {
            in_reads += if u.r2.is_some() { 2 } else { 1 };
            accumulate_unit(&u, &cfg, &mut micro_stats, &mut coarse_stats);
            units.push(u);
        }
        let (bm, bc) = identify_bad_tiles(&micro_stats, &coarse_stats, cfg.qd, cfg.min_tile_reads);
        (bm, bc, Some(units), in_reads)
    };

    let mut writer = PairWriter::open(
        cfg.io.out1.as_deref(),
        cfg.io.out2.as_deref(),
        cfg.io.zip_level,
        cfg.io.overwrite,
    )
    .map_err(|e| e.to_string())?;
    let mut out_reads = 0u64;

    if let Some(units) = buffered_units {
        for u in units {
            if !unit_in_bad_tile(&u, &cfg, &bad_micro, &bad_coarse) {
                out_reads += if u.r2.is_some() { 2 } else { 1 };
                writer
                    .write_unit(&u.r1, u.r2.as_ref())
                    .map_err(|e| e.to_string())?;
            }
        }
    } else {
        // Second streaming pass over input files to keep peak RSS minimal.
        let mut reader2 = PairReader::open(&cfg.io, reader.paired).map_err(|e| e.to_string())?;
        while let Some(u) = reader2.next_unit().map_err(|e| e.to_string())? {
            if !unit_in_bad_tile(&u, &cfg, &bad_micro, &bad_coarse) {
                out_reads += if u.r2.is_some() { 2 } else { 1 };
                writer
                    .write_unit(&u.r1, u.r2.as_ref())
                    .map_err(|e| e.to_string())?;
            }
        }
    }

    writer.finish().map_err(|e| e.to_string())?;
    let pct = if in_reads == 0 {
        0.0
    } else {
        100.0 * (out_reads as f64) / (in_reads as f64)
    };
    eprintln!(
        "Bad Tiles Flagged:      \t{} micro-tiles, {} coarse tiles",
        bad_micro.len(),
        bad_coarse.len()
    );
    eprintln!("Input:                  \t{in_reads} reads");
    eprintln!("Result:                 \t{out_reads} reads ({pct:.2}%)");
    eprintln!(
        "Time:                   \t{:.3} seconds.",
        t0.elapsed().as_secs_f64()
    );
    Ok(())
}

fn can_raw_copy(io_cfg: &IoConfig, detected_qin: u8) -> bool {
    if io_cfg.in2.is_some()
        || io_cfg.out2.is_some()
        || io_cfg.max_reads.is_some()
        || detected_qin != 33
    {
        return false;
    }
    match (io_cfg.in1.as_deref(), io_cfg.out1.as_deref()) {
        (Some(in_p), Some(out_p)) => {
            !is_stdin_spec(in_p)
                && !is_stdout_spec(out_p)
                && in_p != out_p
                && wants_gzip_output(in_p) == wants_gzip_output(out_p)
                && wants_fasta_output(in_p) == wants_fasta_output(out_p)
        }
        _ => false,
    }
}

fn accumulate_unit(
    u: &ReadUnit,
    cfg: &FilterByTileConfig,
    micro: &mut HashMap<MicroTileKey, TileAccum>,
    coarse: &mut HashMap<(u32, u32), TileAccum>,
) {
    accumulate_read(&u.r1.header, &u.r1.qual, cfg, micro, coarse);
    if let Some(ref r2) = u.r2 {
        accumulate_read(&r2.header, &r2.qual, cfg, micro, coarse);
    }
}

fn accumulate_read(
    header: &[u8],
    qual: &[u8],
    cfg: &FilterByTileConfig,
    micro: &mut HashMap<MicroTileKey, TileAccum>,
    coarse: &mut HashMap<(u32, u32), TileAccum>,
) {
    let coord = match parse_illumina_coord(header) {
        Some(c) => c,
        None => return,
    };
    let qsum: u64 = qual.iter().map(|&b| b.saturating_sub(33) as u64).sum();
    let bases = qual.len() as u64;

    let mkey = MicroTileKey {
        lane: coord.lane,
        tile: coord.tile,
        xbin: coord.x.div_euclid(cfg.xsize),
        ybin: coord.y.div_euclid(cfg.ysize),
    };
    let m = micro.entry(mkey).or_default();
    m.reads += 1;
    m.qual_sum += qsum;
    m.base_count += bases;

    let c = coarse.entry((coord.lane, coord.tile)).or_default();
    c.reads += 1;
    c.qual_sum += qsum;
    c.base_count += bases;
}

fn identify_bad_tiles(
    micro: &HashMap<MicroTileKey, TileAccum>,
    coarse: &HashMap<(u32, u32), TileAccum>,
    qd: f64,
    min_reads: usize,
) -> (HashSet<MicroTileKey>, HashSet<(u32, u32)>) {
    let mut bad_micro = HashSet::new();
    let mut bad_coarse = HashSet::new();

    // Use micro-tiles when at least 3 micro-tiles meet `min_reads`; otherwise evaluate coarse tiles.
    let qualified_micro: Vec<(MicroTileKey, f64)> = micro
        .iter()
        .filter(|(_, a)| a.reads >= min_reads)
        .map(|(&k, a)| (k, a.mean_q()))
        .collect();

    if qualified_micro.len() >= 3 {
        let vals: Vec<f64> = qualified_micro.iter().map(|&(_, q)| q).collect();
        let thresh = robust_low_threshold(&vals, qd);
        for (k, q) in qualified_micro {
            if q < thresh {
                bad_micro.insert(k);
            }
        }
    } else {
        let qualified_coarse: Vec<((u32, u32), f64)> = coarse
            .iter()
            .filter(|(_, a)| a.reads >= min_reads.min(2))
            .map(|(&k, a)| (k, a.mean_q()))
            .collect();
        if qualified_coarse.len() >= 3 {
            let vals: Vec<f64> = qualified_coarse.iter().map(|&(_, q)| q).collect();
            let thresh = robust_low_threshold(&vals, qd);
            for (k, q) in qualified_coarse {
                if q < thresh {
                    bad_coarse.insert(k);
                }
            }
        }
    }

    (bad_micro, bad_coarse)
}

/// Robust median/MAD outlier threshold so a handful of badly degraded tiles cannot mask themselves.
fn robust_low_threshold(values: &[f64], qd: f64) -> f64 {
    let mut sorted = values.to_vec();
    sorted.sort_by(|a, b| a.total_cmp(b));
    let med = median_sorted(&sorted);
    let mut devs: Vec<f64> = sorted.iter().map(|&v| (v - med).abs()).collect();
    devs.sort_by(|a, b| a.total_cmp(b));
    let mad = median_sorted(&devs);
    let robust_sigma = (1.4826 * mad).max(1.0);
    // Require both relative deviation (`3 * qd * robust_sigma`) and at least `3.0 * qd` Phred drop.
    let drop = (3.0 * qd * robust_sigma).max(3.0 * qd);
    med - drop
}

fn median_sorted(sorted: &[f64]) -> f64 {
    let n = sorted.len();
    if n == 0 {
        return 0.0;
    }
    if n % 2 == 1 {
        sorted[n / 2]
    } else {
        0.5 * (sorted[n / 2 - 1] + sorted[n / 2])
    }
}

fn unit_in_bad_tile(
    u: &ReadUnit,
    cfg: &FilterByTileConfig,
    bad_micro: &HashSet<MicroTileKey>,
    bad_coarse: &HashSet<(u32, u32)>,
) -> bool {
    if read_in_bad_tile(&u.r1.header, cfg, bad_micro, bad_coarse) {
        return true;
    }
    if let Some(ref r2) = u.r2 {
        if read_in_bad_tile(&r2.header, cfg, bad_micro, bad_coarse) {
            return true;
        }
    }
    false
}

fn read_in_bad_tile(
    header: &[u8],
    cfg: &FilterByTileConfig,
    bad_micro: &HashSet<MicroTileKey>,
    bad_coarse: &HashSet<(u32, u32)>,
) -> bool {
    let coord = match parse_illumina_coord(header) {
        Some(c) => c,
        None => return false,
    };
    if bad_coarse.contains(&(coord.lane, coord.tile)) {
        return true;
    }
    let mkey = MicroTileKey {
        lane: coord.lane,
        tile: coord.tile,
        xbin: coord.x.div_euclid(cfg.xsize),
        ybin: coord.y.div_euclid(cfg.ysize),
    };
    bad_micro.contains(&mkey)
}
