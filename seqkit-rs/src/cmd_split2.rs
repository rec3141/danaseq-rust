//! Zero-RAM streaming FASTA/FASTQ chunk splitter (`split2`).

use std::fs;
use std::io;
use std::path::{Path, PathBuf};

use crate::fastx::{write_record, FastxReader, Format, Record};
use crate::io_util::{validate_no_path_collisions, AutoReader, AutoWriter};

#[derive(Clone, Debug)]
pub struct Split2Args {
    pub file: Option<String>,
    pub read1: Option<String>,
    pub read2: Option<String>,
    pub out_dir: Option<String>,
    pub by_part: Option<usize>,
    pub by_size: Option<usize>,
    pub by_length: Option<u64>,
    pub extension: Option<String>,
    pub prefix: Option<String>,
    pub force: bool,
    pub line_width: usize,
    pub quiet: bool,
}

impl Default for Split2Args {
    fn default() -> Self {
        Self {
            file: None,
            read1: None,
            read2: None,
            out_dir: None,
            by_part: None,
            by_size: None,
            by_length: None,
            extension: None,
            prefix: None,
            force: false,
            line_width: 60,
            quiet: false,
        }
    }
}

/// Parse a base-count string with optional `K`/`M`/`G` suffix (base 1000).
pub fn parse_length_spec(s: &str) -> io::Result<u64> {
    let trimmed = s.trim();
    if trimmed.is_empty() {
        return Err(io::Error::new(io::ErrorKind::InvalidInput, "empty length specification"));
    }
    let (num_str, mult) = match trimmed.as_bytes().last().copied().unwrap() {
        b'k' | b'K' => (&trimmed[..trimmed.len() - 1], 1_000u64),
        b'm' | b'M' => (&trimmed[..trimmed.len() - 1], 1_000_000u64),
        b'g' | b'G' => (&trimmed[..trimmed.len() - 1], 1_000_000_000u64),
        _ => (trimmed, 1u64),
    };
    let val: f64 = num_str.parse().map_err(|_| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("invalid length specification: {s}"),
        )
    })?;
    if val <= 0.0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "length specification must be positive",
        ));
    }
    Ok((val * mult as f64).round() as u64)
}

/// Derive `(stem, ext)` from an input path, stripping `.gz` before the sequence extension.
fn split_stem_ext(path: &str, default_ext: &str) -> (String, String) {
    if path == "-" {
        return ("stdin".to_string(), default_ext.to_string());
    }
    let name = Path::new(path)
        .file_name()
        .map(|s| s.to_string_lossy().into_owned())
        .unwrap_or_else(|| "split".to_string());
    let (base, gz_suffix) = if let Some(stripped) = name.strip_suffix(".gz") {
        (stripped, ".gz")
    } else {
        (name.as_str(), "")
    };
    if let Some(dot) = base.rfind('.') {
        (
            base[..dot].to_string(),
            format!("{}{}", &base[dot..], gz_suffix),
        )
    } else {
        (base.to_string(), format!("{default_ext}{gz_suffix}"))
    }
}

fn format_part_path(
    out_dir: &Path,
    stem: &str,
    ext: &str,
    extra_ext: Option<&str>,
    part_idx_1based: usize,
    pad: usize,
) -> PathBuf {
    let mut final_ext = ext.to_string();
    if let Some(ee) = extra_ext {
        if !ee.is_empty() && !final_ext.ends_with(ee) {
            final_ext.push_str(ee);
        }
    }
    out_dir.join(format!("{stem}.part_{part_idx_1based:0pad$}{final_ext}"))
}

fn ensure_out_dir(path: &Path, force: bool) -> io::Result<()> {
    if path.exists() {
        if !path.is_dir() {
            return Err(io::Error::new(
                io::ErrorKind::AlreadyExists,
                format!("output path {} exists and is not a directory", path.display()),
            ));
        }
        if !force {
            // Allow writing into an existing empty directory; require --force otherwise.
            if fs::read_dir(path)?.next().is_some() {
                return Err(io::Error::new(
                    io::ErrorKind::AlreadyExists,
                    format!(
                        "output directory {} is not empty (pass -f/--force to overwrite)",
                        path.display()
                    ),
                ));
            }
        }
    } else {
        fs::create_dir_all(path)?;
    }
    Ok(())
}

pub fn run_split2(args: &Split2Args) -> io::Result<()> {
    let modes = usize::from(args.by_part.is_some())
        + usize::from(args.by_size.is_some())
        + usize::from(args.by_length.is_some());
    if modes != 1 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "split2 requires exactly one of -p/--by-part, -s/--by-size, or -l/--by-length",
        ));
    }
    if args.by_part == Some(0) {
        return Err(io::Error::new(io::ErrorKind::InvalidInput, "-p must be >= 1"));
    }
    if args.by_size == Some(0) {
        return Err(io::Error::new(io::ErrorKind::InvalidInput, "-s must be >= 1"));
    }
    if args.by_length == Some(0) {
        return Err(io::Error::new(io::ErrorKind::InvalidInput, "-l must be >= 1"));
    }

    let is_paired = args.read1.is_some() || args.read2.is_some();
    if is_paired {
        let r1 = args.read1.as_deref().ok_or_else(|| {
            io::Error::new(io::ErrorKind::InvalidInput, "paired split2 requires both -1 and -2")
        })?;
        let r2 = args.read2.as_deref().ok_or_else(|| {
            io::Error::new(io::ErrorKind::InvalidInput, "paired split2 requires both -1 and -2")
        })?;
        let out_dir = PathBuf::from(
            args.out_dir
                .clone()
                .unwrap_or_else(|| format!("{r1}.split")),
        );
        ensure_out_dir(&out_dir, args.force)?;
        return run_split2_paired(r1, r2, &out_dir, args);
    }

    let input = args.file.as_deref().unwrap_or("-");
    let out_dir = PathBuf::from(args.out_dir.clone().unwrap_or_else(|| {
        if input == "-" {
            "stdin.split".to_string()
        } else {
            format!("{input}.split")
        }
    }));
    ensure_out_dir(&out_dir, args.force)?;
    run_split2_single(input, &out_dir, args)
}

fn run_split2_single(input: &str, out_dir: &Path, args: &Split2Args) -> io::Result<()> {
    let reader = AutoReader::open(input)?;
    let mut fx = FastxReader::new(reader);
    let mut rec = Record::default();

    let mut first_record = fx.next_record(&mut rec)?;
    if !first_record {
        return Ok(());
    }
    let default_ext = if fx.format() == Format::Fastq {
        ".fastq"
    } else {
        ".fasta"
    };
    let (base_stem, ext) = split_stem_ext(input, default_ext);
    let stem = args.prefix.as_deref().unwrap_or(&base_stem);
    let extra_ext = args.extension.as_deref();

    if let Some(n_parts) = args.by_part {
        if n_parts == 0 {
            return Err(io::Error::new(io::ErrorKind::InvalidInput, "-p must be >= 1"));
        }
        let pad = n_parts.to_string().len().max(3);
        let mut writers: Vec<Option<AutoWriter>> = (0..n_parts).map(|_| None).collect();
        let mut idx: usize = 0;

        while first_record {
            let slot = idx % n_parts;
            if writers[slot].is_none() {
                let p = format_part_path(out_dir, stem, &ext, extra_ext, slot + 1, pad);
                validate_no_path_collisions(&[input], &[&p])?;
                writers[slot] = Some(AutoWriter::create(p)?);
            }
            write_record(writers[slot].as_mut().unwrap(), &rec, args.line_width)?;
            idx += 1;
            first_record = fx.next_record(&mut rec)?;
        }

        for w in writers.into_iter().flatten() {
            w.finish()?;
        }
        return Ok(());
    }

    if let Some(chunk_size) = args.by_size {
        if chunk_size == 0 {
            return Err(io::Error::new(io::ErrorKind::InvalidInput, "-s must be >= 1"));
        }
        let pad = 3usize;
        let mut part = 1usize;
        let mut in_part = 0usize;
        let p = format_part_path(out_dir, stem, &ext, extra_ext, part, pad);
        validate_no_path_collisions(&[input], &[&p])?;
        let mut writer = AutoWriter::create(p)?;

        while first_record {
            if in_part >= chunk_size {
                writer.finish()?;
                part += 1;
                in_part = 0;
                let p = format_part_path(out_dir, stem, &ext, extra_ext, part, pad);
                validate_no_path_collisions(&[input], &[&p])?;
                writer = AutoWriter::create(p)?;
            }
            write_record(&mut writer, &rec, args.line_width)?;
            in_part += 1;
            first_record = fx.next_record(&mut rec)?;
        }
        writer.finish()?;
        return Ok(());
    }

    if let Some(chunk_bases) = args.by_length {
        let pad = 3usize;
        let mut part = 1usize;
        let mut bases_in_part: u64 = 0;
        let p = format_part_path(out_dir, stem, &ext, extra_ext, part, pad);
        validate_no_path_collisions(&[input], &[&p])?;
        let mut writer = AutoWriter::create(p)?;

        while first_record {
            if bases_in_part >= chunk_bases {
                writer.finish()?;
                part += 1;
                bases_in_part = 0;
                let p = format_part_path(out_dir, stem, &ext, extra_ext, part, pad);
                validate_no_path_collisions(&[input], &[&p])?;
                writer = AutoWriter::create(p)?;
            }
            write_record(&mut writer, &rec, args.line_width)?;
            bases_in_part += rec.seq.len() as u64;
            first_record = fx.next_record(&mut rec)?;
        }
        writer.finish()?;
    }

    Ok(())
}

fn run_split2_paired(
    r1_path: &str,
    r2_path: &str,
    out_dir: &Path,
    args: &Split2Args,
) -> io::Result<()> {
    let mut fx1 = FastxReader::new(AutoReader::open(r1_path)?);
    let mut fx2 = FastxReader::new(AutoReader::open(r2_path)?);
    let mut rec1 = Record::default();
    let mut rec2 = Record::default();

    let mut has1 = fx1.next_record(&mut rec1)?;
    let mut has2 = fx2.next_record(&mut rec2)?;
    if has1 != has2 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "paired-end inputs have mismatched record counts",
        ));
    }
    if !has1 {
        return Ok(());
    }

    let def_ext = if fx1.format() == Format::Fastq {
        ".fastq"
    } else {
        ".fasta"
    };
    let (mut stem1, ext1) = split_stem_ext(r1_path, def_ext);
    let (mut stem2, ext2) = split_stem_ext(r2_path, def_ext);
    let extra_ext = args.extension.as_deref();
    if let Some(ref prefix) = args.prefix {
        stem1 = format!("{prefix}_1");
        stem2 = format!("{prefix}_2");
    } else if format_part_path(out_dir, &stem1, &ext1, extra_ext, 1, 3)
        == format_part_path(out_dir, &stem2, &ext2, extra_ext, 1, 3)
    {
        // Disambiguate colliding mate output names after applying the final extension.
        stem1.push_str("_1");
        stem2.push_str("_2");
    }

    if let Some(n_parts) = args.by_part {
        if n_parts == 0 {
            return Err(io::Error::new(io::ErrorKind::InvalidInput, "-p must be >= 1"));
        }
        let pad = n_parts.to_string().len().max(3);
        let mut w1s: Vec<Option<AutoWriter>> = (0..n_parts).map(|_| None).collect();
        let mut w2s: Vec<Option<AutoWriter>> = (0..n_parts).map(|_| None).collect();
        let mut idx = 0usize;

        while has1 {
            let slot = idx % n_parts;
            if w1s[slot].is_none() {
                let p1 = format_part_path(out_dir, &stem1, &ext1, extra_ext, slot + 1, pad);
                let p2 = format_part_path(out_dir, &stem2, &ext2, extra_ext, slot + 1, pad);
                validate_no_path_collisions(&[r1_path, r2_path], &[&p1, &p2])?;
                w1s[slot] = Some(AutoWriter::create(p1)?);
                w2s[slot] = Some(AutoWriter::create(p2)?);
            }
            write_record(w1s[slot].as_mut().unwrap(), &rec1, args.line_width)?;
            write_record(w2s[slot].as_mut().unwrap(), &rec2, args.line_width)?;
            idx += 1;

            has1 = fx1.next_record(&mut rec1)?;
            has2 = fx2.next_record(&mut rec2)?;
            if has1 != has2 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "paired-end inputs have mismatched record counts",
                ));
            }
        }
        for w in w1s.into_iter().flatten() {
            w.finish()?;
        }
        for w in w2s.into_iter().flatten() {
            w.finish()?;
        }
        return Ok(());
    }

    let pad = 3usize;
    let mut part = 1usize;
    let mut in_part_recs = 0usize;
    let mut in_part_bases = 0u64;
    let p1 = format_part_path(out_dir, &stem1, &ext1, extra_ext, part, pad);
    let p2 = format_part_path(out_dir, &stem2, &ext2, extra_ext, part, pad);
    validate_no_path_collisions(&[r1_path, r2_path], &[&p1, &p2])?;
    let mut w1 = AutoWriter::create(p1)?;
    let mut w2 = AutoWriter::create(p2)?;

    while has1 {
        let roll = match (args.by_size, args.by_length) {
            (Some(sz), _) => in_part_recs >= sz,
            (_, Some(bl)) => in_part_bases >= bl,
            _ => false,
        };
        if roll {
            w1.finish()?;
            w2.finish()?;
            part += 1;
            in_part_recs = 0;
            in_part_bases = 0;
            let p1 = format_part_path(out_dir, &stem1, &ext1, extra_ext, part, pad);
            let p2 = format_part_path(out_dir, &stem2, &ext2, extra_ext, part, pad);
            validate_no_path_collisions(&[r1_path, r2_path], &[&p1, &p2])?;
            w1 = AutoWriter::create(p1)?;
            w2 = AutoWriter::create(p2)?;
        }
        write_record(&mut w1, &rec1, args.line_width)?;
        write_record(&mut w2, &rec2, args.line_width)?;
        in_part_recs += 1;
        in_part_bases += (rec1.seq.len() + rec2.seq.len()) as u64;

        has1 = fx1.next_record(&mut rec1)?;
        has2 = fx2.next_record(&mut rec2)?;
        if has1 != has2 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "paired-end inputs have mismatched record counts",
            ));
        }
    }
    w1.finish()?;
    w2.finish()?;
    Ok(())
}
