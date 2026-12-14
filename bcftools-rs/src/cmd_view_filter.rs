//! `view` and `filter` subcommands: streaming VCF/VCF.GZ filtering, subsetting, and soft-filtering.

use std::collections::HashSet;
use std::io::{self, BufRead, Write};

use crate::expr::FilterExpr;
use crate::vcf::{
    parse_type_mask, resolve_sample_indices, Region, VcfHeader, VcfRecordRef,
};
use crate::zlib::{open_input, open_output, OutputMode};

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum Mode {
    View,
    Filter,
}

#[derive(Default)]
struct ViewFilterOpts {
    input: String,
    output: Option<String>,
    out_type: Option<String>,
    threads: usize,
    no_header: bool,
    header_only: bool,
    apply_filters: Option<HashSet<String>>,
    include_types: Option<u8>,
    exclude_types: Option<u8>,
    min_alleles: Option<usize>,
    max_alleles: Option<usize>,
    samples_spec: Option<String>,
    regions: Option<Vec<Region>>,
    include_expr: Option<FilterExpr>,
    exclude_expr: Option<FilterExpr>,
    soft_filter: Option<String>,
    soft_mode_append: bool,
}

fn parse_args(args: &[String], mode: Mode) -> io::Result<ViewFilterOpts> {
    let mut opts = ViewFilterOpts {
        input: "-".to_string(),
        threads: 1,
        ..Default::default()
    };
    let mut positional = Vec::new();
    let mut i = 0usize;
    while i < args.len() {
        let a = args[i].as_str();
        match a {
            "-o" | "--output" | "--output-file" => {
                i += 1;
                opts.output = Some(next_arg(args, i, a)?);
            }
            "-O" | "--output-type" => {
                i += 1;
                opts.out_type = Some(next_arg(args, i, a)?);
            }
            "--threads" | "-@" => {
                i += 1;
                opts.threads = next_arg(args, i, a)?.parse::<usize>().map_err(|_| {
                    io::Error::new(io::ErrorKind::InvalidInput, "invalid --threads value")
                })?;
            }
            "-H" | "--no-header" => opts.no_header = true,
            "-h" | "--header-only" => opts.header_only = true,
            "--no-version" => {}
            "-f" | "--apply-filters" => {
                i += 1;
                let spec = next_arg(args, i, a)?;
                let set: HashSet<String> = spec
                    .split(',')
                    .map(|s| s.trim().to_string())
                    .filter(|s| !s.is_empty())
                    .collect();
                opts.apply_filters = Some(set);
            }
            "-v" | "--types" => {
                i += 1;
                opts.include_types = Some(parse_type_mask(&next_arg(args, i, a)?)?);
            }
            "-V" | "--exclude-types" => {
                i += 1;
                opts.exclude_types = Some(parse_type_mask(&next_arg(args, i, a)?)?);
            }
            "-m" => {
                i += 1;
                let v = next_arg(args, i, a)?;
                if mode == Mode::Filter {
                    opts.soft_mode_append = v.contains('+');
                } else {
                    opts.min_alleles = Some(v.parse::<usize>().map_err(|_| {
                        io::Error::new(io::ErrorKind::InvalidInput, "invalid -m value")
                    })?);
                }
            }
            "--min-alleles" => {
                i += 1;
                opts.min_alleles = Some(next_arg(args, i, a)?.parse::<usize>().map_err(|_| {
                    io::Error::new(io::ErrorKind::InvalidInput, "invalid --min-alleles value")
                })?);
            }
            "-M" | "--max-alleles" => {
                i += 1;
                opts.max_alleles = Some(next_arg(args, i, a)?.parse::<usize>().map_err(|_| {
                    io::Error::new(io::ErrorKind::InvalidInput, "invalid --max-alleles value")
                })?);
            }
            "--mode" => {
                i += 1;
                let v = next_arg(args, i, a)?;
                opts.soft_mode_append = v.contains('+');
            }
            "-s" => {
                i += 1;
                let v = next_arg(args, i, a)?;
                if mode == Mode::Filter {
                    opts.soft_filter = Some(v);
                } else {
                    opts.samples_spec = Some(v);
                }
            }
            "--samples" => {
                i += 1;
                opts.samples_spec = Some(next_arg(args, i, a)?);
            }
            "--soft-filter" => {
                i += 1;
                opts.soft_filter = Some(next_arg(args, i, a)?);
            }
            "-r" | "--regions" => {
                i += 1;
                opts.regions = Some(Region::parse_list(&next_arg(args, i, a)?)?);
            }
            "-i" | "--include" => {
                i += 1;
                opts.include_expr = Some(FilterExpr::parse(&next_arg(args, i, a)?)?);
            }
            "-e" | "--exclude" => {
                i += 1;
                opts.exclude_expr = Some(FilterExpr::parse(&next_arg(args, i, a)?)?);
            }
            s if s.starts_with("-O") && s.len() > 2 => {
                opts.out_type = Some(s[2..].to_string());
            }
            s if s.starts_with("-o") && s.len() > 2 => {
                opts.output = Some(s[2..].to_string());
            }
            s if s.starts_with("-@") && s.len() > 2 => {
                opts.threads = s[2..].parse::<usize>().map_err(|_| {
                    io::Error::new(io::ErrorKind::InvalidInput, "invalid -@ threads value")
                })?;
            }
            s if s.starts_with('-') && s != "-" => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("unknown option '{s}'"),
                ));
            }
            _ => positional.push(a.to_string()),
        }
        i += 1;
    }

    if let Some(p) = positional.first() {
        opts.input = p.clone();
    }
    Ok(opts)
}

fn next_arg(args: &[String], idx: usize, flag: &str) -> io::Result<String> {
    args.get(idx).cloned().ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("missing argument for {flag}"),
        )
    })
}

#[inline]
fn passes_record(rec: &VcfRecordRef<'_>, opts: &ViewFilterOpts) -> bool {
    if let Some(regs) = &opts.regions {
        let end = rec.end_pos();
        if !regs.iter().any(|r| r.overlaps(rec.chrom, rec.pos, end)) {
            return false;
        }
    }
    if let Some(allowed) = &opts.apply_filters {
        let ok = rec
            .filter
            .split(';')
            .any(|tok| allowed.contains(tok) || (tok == "." && allowed.contains(".")));
        if !ok {
            return false;
        }
    }
    if opts.min_alleles.is_some() || opts.max_alleles.is_some() {
        let total_alleles = 1 + rec.n_alt();
        if let Some(m) = opts.min_alleles {
            if total_alleles < m {
                return false;
            }
        }
        if let Some(max_a) = opts.max_alleles {
            if total_alleles > max_a {
                return false;
            }
        }
    }
    if opts.include_types.is_some() || opts.exclude_types.is_some() {
        let st = rec.site_types();
        if let Some(inc) = opts.include_types {
            if !st.has(inc) {
                return false;
            }
        }
        if let Some(exc) = opts.exclude_types {
            if st.has(exc) {
                return false;
            }
        }
    }
    if let Some(expr) = &opts.include_expr {
        if !expr.eval(rec) {
            return false;
        }
    }
    if let Some(expr) = &opts.exclude_expr {
        if expr.eval(rec) {
            return false;
        }
    }
    true
}

fn write_subset_or_rewritten<W: Write + ?Sized>(
    writer: &mut W,
    rec: &VcfRecordRef<'_>,
    new_filter: Option<&str>,
    sample_indices: Option<&[usize]>,
) -> io::Result<()> {
    let filt = new_filter.unwrap_or(rec.filter);
    write!(
        writer,
        "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
        rec.chrom, rec.pos, rec.id, rec.ref_allele, rec.alt_raw, rec.qual_raw, filt, rec.info
    )?;
    if let Some(fmt) = rec.format {
        match sample_indices {
            Some(idxs) => {
                if !idxs.is_empty() {
                    writer.write_all(b"\t")?;
                    writer.write_all(fmt.as_bytes())?;
                    let all_samples: Vec<&str> = rec.samples_iter().collect();
                    for &si in idxs {
                        writer.write_all(b"\t")?;
                        if let Some(s) = all_samples.get(si) {
                            writer.write_all(s.as_bytes())?;
                        } else {
                            writer.write_all(b".")?;
                        }
                    }
                }
            }
            None => {
                writer.write_all(b"\t")?;
                writer.write_all(fmt.as_bytes())?;
                if let Some(sr) = rec.samples_raw {
                    writer.write_all(b"\t")?;
                    writer.write_all(sr.as_bytes())?;
                }
            }
        }
    }
    writer.write_all(b"\n")
}

/// Runs `bcftools-rs view` or `bcftools-rs filter`.
pub fn run(args: &[String], mode: Mode) -> io::Result<()> {
    let opts = parse_args(args, mode)?;
    let out_mode = OutputMode::from_flag_and_path(opts.out_type.as_deref(), opts.output.as_deref())?;
    let mut reader = open_input(&opts.input, opts.threads)?;
    let (mut header, first_line) = VcfHeader::read_from(&mut reader)?;

    let sample_indices = match &opts.samples_spec {
        Some(spec) => Some(resolve_sample_indices(&header.samples, spec)?),
        None => None,
    };

    if let Some(sf) = &opts.soft_filter {
        let meta = format!(
            "##FILTER=<ID={sf},Description=\"Set if not passing bcftools-rs filter\">"
        );
        header.add_meta_if_missing(&meta);
    }

    let mut writer = open_output(opts.output.as_deref(), out_mode, opts.threads)?;
    if !opts.no_header {
        header.write_to(&mut *writer, sample_indices.as_deref())?;
    }
    if opts.header_only {
        writer.flush()?;
        return Ok(());
    }

    let process_line = |trimmed: &str, writer: &mut Box<dyn Write>| -> io::Result<()> {
        if trimmed.is_empty() || trimmed.starts_with('#') {
            return Ok(());
        }
        let rec = VcfRecordRef::parse(trimmed)?;
        let passed = passes_record(&rec, &opts);
        if passed {
            if let Some(idxs) = &sample_indices {
                write_subset_or_rewritten(&mut **writer, &rec, None, Some(idxs))?;
            } else {
                writer.write_all(trimmed.as_bytes())?;
                writer.write_all(b"\n")?;
            }
        } else if let Some(sf) = &opts.soft_filter {
            let new_filt = if opts.soft_mode_append && rec.filter != "." && rec.filter != "PASS" {
                if rec.filter.split(';').any(|x| x == sf) {
                    rec.filter.to_string()
                } else {
                    format!("{};{sf}", rec.filter)
                }
            } else {
                sf.clone()
            };
            write_subset_or_rewritten(
                &mut **writer,
                &rec,
                Some(&new_filt),
                sample_indices.as_deref(),
            )?;
        }
        Ok(())
    };

    if let Some(fl) = first_line {
        process_line(&fl, &mut writer)?;
    }

    let mut line = String::new();
    loop {
        line.clear();
        let n = reader.read_line(&mut line)?;
        if n == 0 {
            break;
        }
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        process_line(trimmed, &mut writer)?;
    }

    writer.flush()?;
    Ok(())
}
