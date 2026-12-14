//! `query` subcommand: compiled `bcftools query -f` format string evaluator for fast
//! tabular extraction of site-level and per-sample VCF fields.

use std::fs::File;
use std::io::{self, BufRead, BufWriter, Write};

use crate::expr::FilterExpr;
use crate::vcf::{
    info_get_str, resolve_sample_indices, sample_sub, SiteTypes, Region, VcfHeader, VcfRecordRef,
};
use crate::zlib::open_input;

#[derive(Clone, Debug)]
enum FmtOp {
    Literal(String),
    Chrom,
    Pos,
    Pos0,
    End,
    Id,
    Ref,
    Alt,
    FirstAlt,
    Qual,
    Filter,
    Type,
    Line,
    InfoTag(String),
    SampleLoop(Vec<SampleOp>),
}

#[derive(Clone, Debug)]
enum SampleOp {
    Literal(String),
    SampleName,
    Gt,
    Tgt,
    FmtTag(String),
}

fn compile_format(fmt: &str) -> io::Result<Vec<FmtOp>> {
    let bytes = fmt.as_bytes();
    let mut ops = Vec::new();
    let mut lit = String::new();
    let mut i = 0usize;

    let flush_lit = |lit: &mut String, ops: &mut Vec<FmtOp>| {
        if !lit.is_empty() {
            ops.push(FmtOp::Literal(std::mem::take(lit)));
        }
    };

    while i < bytes.len() {
        match bytes[i] {
            b'\\' if i + 1 < bytes.len() => {
                match bytes[i + 1] {
                    b't' => lit.push('\t'),
                    b'n' => lit.push('\n'),
                    b'\\' => lit.push('\\'),
                    other => {
                        lit.push('\\');
                        lit.push(other as char);
                    }
                }
                i += 2;
            }
            b'[' => {
                flush_lit(&mut lit, &mut ops);
                i += 1;
                let start = i;
                while i < bytes.len() && bytes[i] != b']' {
                    if bytes[i] == b'\\' && i + 1 < bytes.len() {
                        i += 2;
                    } else {
                        i += 1;
                    }
                }
                if i >= bytes.len() {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!("unclosed '[' in query format '{fmt}'"),
                    ));
                }
                let inner = &fmt[start..i];
                i += 1; // skip ']'
                ops.push(FmtOp::SampleLoop(compile_sample_format(inner)?));
            }
            b'%' => {
                flush_lit(&mut lit, &mut ops);
                i += 1;
                if i < bytes.len() && bytes[i] == b'%' {
                    lit.push('%');
                    i += 1;
                    continue;
                }
                let start = i;
                while i < bytes.len()
                    && (bytes[i].is_ascii_alphanumeric() || matches!(bytes[i], b'_' | b'/'))
                {
                    i += 1;
                }
                let tag = &fmt[start..i];
                let op = if let Some(rest) = tag
                    .strip_prefix("INFO/")
                    .or_else(|| tag.strip_prefix("info/"))
                {
                    FmtOp::InfoTag(rest.to_string())
                } else {
                    match tag {
                        "CHROM" => FmtOp::Chrom,
                        "POS" => FmtOp::Pos,
                        "POS0" => FmtOp::Pos0,
                        "END" => FmtOp::End,
                        "ID" => FmtOp::Id,
                        "REF" => FmtOp::Ref,
                        "ALT" => FmtOp::Alt,
                        "FIRST_ALT" => FmtOp::FirstAlt,
                        "QUAL" => FmtOp::Qual,
                        "FILTER" => FmtOp::Filter,
                        "TYPE" => FmtOp::Type,
                        "LINE" => FmtOp::Line,
                        other => FmtOp::InfoTag(other.to_string()),
                    }
                };
                ops.push(op);
            }
            c => {
                lit.push(c as char);
                i += 1;
            }
        }
    }
    flush_lit(&mut lit, &mut ops);
    Ok(ops)
}

fn compile_sample_format(fmt: &str) -> io::Result<Vec<SampleOp>> {
    let bytes = fmt.as_bytes();
    let mut ops = Vec::new();
    let mut lit = String::new();
    let mut i = 0usize;

    let flush_lit = |lit: &mut String, ops: &mut Vec<SampleOp>| {
        if !lit.is_empty() {
            ops.push(SampleOp::Literal(std::mem::take(lit)));
        }
    };

    while i < bytes.len() {
        match bytes[i] {
            b'\\' if i + 1 < bytes.len() => {
                match bytes[i + 1] {
                    b't' => lit.push('\t'),
                    b'n' => lit.push('\n'),
                    b'\\' => lit.push('\\'),
                    other => {
                        lit.push('\\');
                        lit.push(other as char);
                    }
                }
                i += 2;
            }
            b'%' => {
                flush_lit(&mut lit, &mut ops);
                i += 1;
                let start = i;
                while i < bytes.len()
                    && (bytes[i].is_ascii_alphanumeric() || matches!(bytes[i], b'_' | b'/'))
                {
                    i += 1;
                }
                let tag = &fmt[start..i];
                let clean = tag
                    .strip_prefix("FMT/")
                    .or_else(|| tag.strip_prefix("FORMAT/"))
                    .unwrap_or(tag);
                let op = match clean {
                    "SAMPLE" => SampleOp::SampleName,
                    "GT" => SampleOp::Gt,
                    "TGT" => SampleOp::Tgt,
                    other => SampleOp::FmtTag(other.to_string()),
                };
                ops.push(op);
            }
            c => {
                lit.push(c as char);
                i += 1;
            }
        }
    }
    flush_lit(&mut lit, &mut ops);
    Ok(ops)
}

fn format_translated_gt(gt: &str, ref_a: &str, alt_raw: &str, out: &mut String) {
    let alts: Vec<&str> = if alt_raw == "." {
        Vec::new()
    } else {
        alt_raw.split(',').collect()
    };
    let bytes = gt.as_bytes();
    let mut start = 0usize;
    for i in 0..=bytes.len() {
        if i == bytes.len() || bytes[i] == b'/' || bytes[i] == b'|' {
            let tok = &gt[start..i];
            if tok == "." || tok.is_empty() {
                out.push('.');
            } else if let Ok(a) = tok.parse::<usize>() {
                if a == 0 {
                    out.push_str(ref_a);
                } else if let Some(&alt_s) = alts.get(a - 1) {
                    out.push_str(alt_s);
                } else {
                    out.push('.');
                }
            } else {
                out.push_str(tok);
            }
            if i < bytes.len() {
                out.push(bytes[i] as char);
            }
            start = i + 1;
        }
    }
}

fn format_site_type(rec: &VcfRecordRef<'_>) -> String {
    let st = rec.site_types();
    let mut parts = Vec::new();
    if st.has(SiteTypes::SNP) {
        parts.push("SNP");
    }
    if st.has(SiteTypes::MNP) {
        parts.push("MNP");
    }
    if st.has(SiteTypes::INDEL) {
        parts.push("INDEL");
    }
    if st.has(SiteTypes::OTHER) {
        parts.push("OTHER");
    }
    if parts.is_empty() {
        "REF".to_string()
    } else {
        parts.join(",")
    }
}

struct QueryOpts {
    input: String,
    format: Option<String>,
    output: Option<String>,
    samples_spec: Option<String>,
    regions: Option<Vec<Region>>,
    include_expr: Option<FilterExpr>,
    exclude_expr: Option<FilterExpr>,
    print_header: bool,
    list_samples: bool,
    threads: usize,
}

impl Default for QueryOpts {
    fn default() -> Self {
        Self {
            input: "-".to_string(),
            format: None,
            output: None,
            samples_spec: None,
            regions: None,
            include_expr: None,
            exclude_expr: None,
            print_header: false,
            list_samples: false,
            threads: 1,
        }
    }
}

fn next_arg(args: &[String], idx: usize, flag: &str) -> io::Result<String> {
    args.get(idx).cloned().ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("missing argument for {flag}"),
        )
    })
}

fn parse_args(args: &[String]) -> io::Result<QueryOpts> {
    let mut opts = QueryOpts::default();
    let mut positional = Vec::new();
    let mut i = 0usize;
    while i < args.len() {
        let a = args[i].as_str();
        match a {
            "-f" | "--format" => {
                i += 1;
                opts.format = Some(next_arg(args, i, a)?);
            }
            "-o" | "--output" => {
                i += 1;
                opts.output = Some(next_arg(args, i, a)?);
            }
            "-s" | "--samples" => {
                i += 1;
                opts.samples_spec = Some(next_arg(args, i, a)?);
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
            "-H" | "--print-header" => opts.print_header = true,
            "-l" | "--list-samples" => opts.list_samples = true,
            "--threads" | "-@" => {
                i += 1;
                opts.threads = next_arg(args, i, a)?.parse::<usize>().map_err(|_| {
                    io::Error::new(io::ErrorKind::InvalidInput, "invalid --threads value")
                })?;
            }
            s if s.starts_with('-') && s != "-" => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("unknown query option '{s}'"),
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

fn render_header(ops: &[FmtOp], sample_names: &[String]) -> String {
    let mut out = String::from("#");
    let mut col = 1usize;
    for op in ops {
        match op {
            FmtOp::Literal(s) => out.push_str(s),
            FmtOp::Chrom => {
                out.push_str(&format!("[{col}]CHROM"));
                col += 1;
            }
            FmtOp::Pos => {
                out.push_str(&format!("[{col}]POS"));
                col += 1;
            }
            FmtOp::Pos0 => {
                out.push_str(&format!("[{col}]POS0"));
                col += 1;
            }
            FmtOp::End => {
                out.push_str(&format!("[{col}]END"));
                col += 1;
            }
            FmtOp::Id => {
                out.push_str(&format!("[{col}]ID"));
                col += 1;
            }
            FmtOp::Ref => {
                out.push_str(&format!("[{col}]REF"));
                col += 1;
            }
            FmtOp::Alt => {
                out.push_str(&format!("[{col}]ALT"));
                col += 1;
            }
            FmtOp::FirstAlt => {
                out.push_str(&format!("[{col}]FIRST_ALT"));
                col += 1;
            }
            FmtOp::Qual => {
                out.push_str(&format!("[{col}]QUAL"));
                col += 1;
            }
            FmtOp::Filter => {
                out.push_str(&format!("[{col}]FILTER"));
                col += 1;
            }
            FmtOp::Type => {
                out.push_str(&format!("[{col}]TYPE"));
                col += 1;
            }
            FmtOp::Line => {
                out.push_str(&format!("[{col}]LINE"));
                col += 1;
            }
            FmtOp::InfoTag(t) => {
                out.push_str(&format!("[{col}]{t}"));
                col += 1;
            }
            FmtOp::SampleLoop(sops) => {
                for sname in sample_names {
                    for sop in sops {
                        match sop {
                            SampleOp::Literal(l) => out.push_str(l),
                            SampleOp::SampleName => {
                                out.push_str(&format!("[{col}]{sname}:SAMPLE"));
                                col += 1;
                            }
                            SampleOp::Gt => {
                                out.push_str(&format!("[{col}]{sname}:GT"));
                                col += 1;
                            }
                            SampleOp::Tgt => {
                                out.push_str(&format!("[{col}]{sname}:TGT"));
                                col += 1;
                            }
                            SampleOp::FmtTag(t) => {
                                out.push_str(&format!("[{col}]{sname}:{t}"));
                                col += 1;
                            }
                        }
                    }
                }
            }
        }
    }
    out
}

/// Runs `bcftools-rs query`.
pub fn run(args: &[String]) -> io::Result<()> {
    let opts = parse_args(args)?;
    let mut reader = open_input(&opts.input, opts.threads)?;
    let (header, first_line) = VcfHeader::read_from(&mut reader)?;

    let mut out: Box<dyn Write> = match opts.output.as_deref() {
        Some(p) if p != "-" => Box::new(BufWriter::new(File::create(p)?)),
        _ => Box::new(BufWriter::new(io::stdout())),
    };

    if opts.list_samples {
        for s in &header.samples {
            writeln!(out, "{s}")?;
        }
        out.flush()?;
        return Ok(());
    }

    let fmt_str = opts.format.as_deref().ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            "query requires -f/--format <format> or -l/--list-samples",
        )
    })?;
    let ops = compile_format(fmt_str)?;

    let sample_indices: Vec<usize> = match &opts.samples_spec {
        Some(spec) => resolve_sample_indices(&header.samples, spec)?,
        None => (0..header.samples.len()).collect(),
    };
    let sample_names: Vec<String> = sample_indices
        .iter()
        .map(|&i| header.samples[i].clone())
        .collect();

    if opts.print_header {
        let hdr_line = render_header(&ops, &sample_names);
        out.write_all(hdr_line.as_bytes())?;
        if !hdr_line.ends_with('\n') {
            out.write_all(b"\n")?;
        }
    }

    let mut buf = String::with_capacity(512);
    let mut render_line = |trimmed: &str, out: &mut Box<dyn Write>| -> io::Result<()> {
        if trimmed.is_empty() || trimmed.starts_with('#') {
            return Ok(());
        }
        let rec = VcfRecordRef::parse(trimmed)?;
        if let Some(regs) = &opts.regions {
            let end = rec.end_pos();
            if !regs.iter().any(|r| r.overlaps(rec.chrom, rec.pos, end)) {
                return Ok(());
            }
        }
        if let Some(expr) = &opts.include_expr {
            if !expr.eval(&rec) {
                return Ok(());
            }
        }
        if let Some(expr) = &opts.exclude_expr {
            if expr.eval(&rec) {
                return Ok(());
            }
        }

        buf.clear();
        let mut cached_samples: Option<Vec<&str>> = None;
        for op in &ops {
            match op {
                FmtOp::Literal(s) => buf.push_str(s),
                FmtOp::Chrom => buf.push_str(rec.chrom),
                FmtOp::Pos => buf.push_str(&rec.pos.to_string()),
                FmtOp::Pos0 => buf.push_str(&rec.pos.saturating_sub(1).to_string()),
                FmtOp::End => buf.push_str(&rec.end_pos().to_string()),
                FmtOp::Id => buf.push_str(rec.id),
                FmtOp::Ref => buf.push_str(rec.ref_allele),
                FmtOp::Alt => buf.push_str(rec.alt_raw),
                FmtOp::FirstAlt => {
                    buf.push_str(rec.alt_raw.split(',').next().unwrap_or("."));
                }
                FmtOp::Qual => buf.push_str(rec.qual_raw),
                FmtOp::Filter => buf.push_str(rec.filter),
                FmtOp::Type => buf.push_str(&format_site_type(&rec)),
                FmtOp::Line => buf.push_str(rec.raw_line),
                FmtOp::InfoTag(tag) => match info_get_str(rec.info, tag) {
                    Some("") => buf.push('1'),
                    Some(v) => buf.push_str(v),
                    None => buf.push('.'),
                },
                FmtOp::SampleLoop(sops) => {
                    let all_s = cached_samples
                        .get_or_insert_with(|| rec.samples_iter().collect());
                    let fmt_keys: Vec<&str> = rec
                        .format
                        .map(|f| f.split(':').collect())
                        .unwrap_or_default();
                    for (out_i, &si) in sample_indices.iter().enumerate() {
                        let s_raw = all_s.get(si).copied().unwrap_or(".");
                        for sop in sops {
                            match sop {
                                SampleOp::Literal(l) => buf.push_str(l),
                                SampleOp::SampleName => buf.push_str(&sample_names[out_i]),
                                SampleOp::Gt => {
                                    let val = fmt_keys
                                        .iter()
                                        .position(|&k| k == "GT")
                                        .and_then(|idx| sample_sub(s_raw, idx))
                                        .unwrap_or(".");
                                    buf.push_str(val);
                                }
                                SampleOp::Tgt => {
                                    let gt = fmt_keys
                                        .iter()
                                        .position(|&k| k == "GT")
                                        .and_then(|idx| sample_sub(s_raw, idx))
                                        .unwrap_or(".");
                                    format_translated_gt(gt, rec.ref_allele, rec.alt_raw, &mut buf);
                                }
                                SampleOp::FmtTag(tag) => {
                                    let val = fmt_keys
                                        .iter()
                                        .position(|&k| k == tag)
                                        .and_then(|idx| sample_sub(s_raw, idx))
                                        .unwrap_or(".");
                                    buf.push_str(val);
                                }
                            }
                        }
                    }
                }
            }
        }
        out.write_all(buf.as_bytes())?;
        Ok(())
    };

    if let Some(fl) = first_line {
        render_line(&fl, &mut out)?;
    }
    let mut line = String::new();
    loop {
        line.clear();
        let n = reader.read_line(&mut line)?;
        if n == 0 {
            break;
        }
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        render_line(trimmed, &mut out)?;
    }

    out.flush()?;
    Ok(())
}
