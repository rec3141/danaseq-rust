//! `isec` subcommand: streaming k-way multi-VCF set intersections (`0000..0003.vcf`, `sites.txt`)
//! and precision/recall/F1 evaluation summary (`--eval-summary`).

use std::cmp::Reverse;
use std::collections::{BinaryHeap, HashMap};
use std::fs::{self, File};
use std::io::{self, BufRead, BufWriter, Write};
use std::path::Path;

use crate::vcf::{classify_allele, VariantType, VcfHeader, VcfRecordRef};
use crate::zlib::{open_input, open_output, OutputMode};

#[derive(Clone, Copy, PartialEq, Eq)]
enum CollapseMode {
    None,
    Some,
    All,
    Snps,
    Indels,
    Both,
}

#[derive(Clone, Debug)]
enum NFilesCond {
    Exact(usize),
    AtLeast(usize),
    AtMost(usize),
    Mask(Vec<bool>),
}

impl NFilesCond {
    fn matches(&self, present: &[bool]) -> bool {
        let cnt = present.iter().filter(|&&b| b).count();
        match self {
            NFilesCond::Exact(n) => cnt == *n,
            NFilesCond::AtLeast(n) => cnt >= *n,
            NFilesCond::AtMost(n) => cnt <= *n,
            NFilesCond::Mask(m) => {
                m.len() == present.len() && m.iter().zip(present).all(|(a, b)| a == b)
            }
        }
    }
}

struct IsecOpts {
    inputs: Vec<String>,
    prefix_dir: Option<String>,
    output: Option<String>,
    out_type: Option<String>,
    collapse: CollapseMode,
    nfiles: Option<NFilesCond>,
    eval_summary: Option<String>,
    eval_summary_default: bool,
    threads: usize,
}

impl Default for IsecOpts {
    fn default() -> Self {
        Self {
            inputs: Vec::new(),
            prefix_dir: None,
            output: None,
            out_type: None,
            collapse: CollapseMode::None,
            nfiles: None,
            eval_summary: None,
            eval_summary_default: false,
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

fn parse_nfiles(spec: &str) -> io::Result<NFilesCond> {
    if let Some(rest) = spec.strip_prefix('=') {
        let n = rest.parse::<usize>().map_err(|_| {
            io::Error::new(io::ErrorKind::InvalidInput, format!("invalid -n '{spec}'"))
        })?;
        Ok(NFilesCond::Exact(n))
    } else if let Some(rest) = spec.strip_prefix('+') {
        let n = rest.parse::<usize>().map_err(|_| {
            io::Error::new(io::ErrorKind::InvalidInput, format!("invalid -n '{spec}'"))
        })?;
        Ok(NFilesCond::AtLeast(n))
    } else if let Some(rest) = spec.strip_prefix('-') {
        let n = rest.parse::<usize>().map_err(|_| {
            io::Error::new(io::ErrorKind::InvalidInput, format!("invalid -n '{spec}'"))
        })?;
        Ok(NFilesCond::AtMost(n))
    } else if let Some(rest) = spec.strip_prefix('~') {
        let mask: Vec<bool> = rest.chars().map(|c| c == '1').collect();
        Ok(NFilesCond::Mask(mask))
    } else {
        let n = spec.parse::<usize>().map_err(|_| {
            io::Error::new(io::ErrorKind::InvalidInput, format!("invalid -n '{spec}'"))
        })?;
        Ok(NFilesCond::Exact(n))
    }
}

fn parse_args(args: &[String]) -> io::Result<IsecOpts> {
    let mut opts = IsecOpts::default();
    let mut i = 0usize;
    while i < args.len() {
        let a = args[i].as_str();
        match a {
            "-p" | "--prefix" => {
                i += 1;
                opts.prefix_dir = Some(next_arg(args, i, a)?);
            }
            "-o" | "--output" => {
                i += 1;
                opts.output = Some(next_arg(args, i, a)?);
            }
            "-O" | "--output-type" => {
                i += 1;
                opts.out_type = Some(next_arg(args, i, a)?);
            }
            "-c" | "--collapse" => {
                i += 1;
                let v = next_arg(args, i, a)?;
                opts.collapse = match v.to_ascii_lowercase().as_str() {
                    "none" => CollapseMode::None,
                    "some" => CollapseMode::Some,
                    "all" | "any" => CollapseMode::All,
                    "snps" => CollapseMode::Snps,
                    "indels" => CollapseMode::Indels,
                    "both" => CollapseMode::Both,
                    other => {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidInput,
                            format!("unknown -c collapse mode '{other}'"),
                        ));
                    }
                };
            }
            "-n" | "--nfiles" => {
                i += 1;
                opts.nfiles = Some(parse_nfiles(&next_arg(args, i, a)?)?);
            }
            "--eval-summary" => {
                if let Some(nxt) = args.get(i + 1) {
                    if !nxt.starts_with('-') && nxt.ends_with(".json") {
                        opts.eval_summary = Some(nxt.clone());
                        i += 1;
                    } else {
                        opts.eval_summary_default = true;
                    }
                } else {
                    opts.eval_summary_default = true;
                }
            }
            "--threads" | "-@" => {
                i += 1;
                opts.threads = next_arg(args, i, a)?.parse::<usize>().map_err(|_| {
                    io::Error::new(io::ErrorKind::InvalidInput, "invalid --threads value")
                })?;
            }
            "--no-version" => {}
            s if s.starts_with("-n") && s.len() > 2 => {
                opts.nfiles = Some(parse_nfiles(&s[2..])?);
            }
            s if s.starts_with("-O") && s.len() > 2 => {
                opts.out_type = Some(s[2..].to_string());
            }
            s if s.starts_with('-') && s != "-" => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("unknown isec option '{s}'"),
                ));
            }
            _ => opts.inputs.push(a.to_string()),
        }
        i += 1;
    }
    if opts.inputs.len() < 2 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "isec requires at least 2 input VCF files",
        ));
    }
    Ok(opts)
}

/// Trims identical trailing anchor bases down to length 1 so padded and unpadded alleles at the
/// same POS compare identically (matching htslib `bcf_sr_regions` allele normalization).
fn normalize_allele_pair(ref_a: &str, alt_a: &str) -> (String, String) {
    let mut rb = ref_a.to_ascii_uppercase().into_bytes();
    let mut ab = alt_a.to_ascii_uppercase().into_bytes();
    while rb.len() > 1 && ab.len() > 1 && rb.last() == ab.last() {
        rb.pop();
        ab.pop();
    }
    (
        String::from_utf8(rb).unwrap_or_default(),
        String::from_utf8(ab).unwrap_or_default(),
    )
}

/// Lightweight parsed head of a single VCF record line for low-memory streaming k-way merge.
struct RawSite {
    chrom: String,
    pos: u64,
    ref_allele: String,
    alt_raw: String,
    raw_line: String,
    /// Sorted unique normalized `(REF, ALT)` allele pairs for set-based matching.
    norm_alleles: Vec<(String, String)>,
    has_snp: bool,
    has_indel: bool,
}

impl RawSite {
    fn from_line(line: String) -> io::Result<Self> {
        let rec = VcfRecordRef::parse(&line)?;
        let chrom = rec.chrom.to_string();
        let pos = rec.pos;
        let ref_allele = rec.ref_allele.to_string();
        let alt_raw = rec.alt_raw.to_string();
        let mut norm_alleles = Vec::new();
        let mut has_snp = false;
        let mut has_indel = false;
        if alt_raw != "." && !alt_raw.is_empty() {
            for alt in alt_raw.split(',') {
                if alt.is_empty() || alt == "." {
                    continue;
                }
                match classify_allele(ref_allele.as_bytes(), alt.as_bytes()) {
                    VariantType::Snp => has_snp = true,
                    VariantType::Indel => has_indel = true,
                    _ => {}
                }
                norm_alleles.push(normalize_allele_pair(&ref_allele, alt));
            }
            norm_alleles.sort_unstable();
            norm_alleles.dedup();
        }
        Ok(Self {
            chrom,
            pos,
            ref_allele,
            alt_raw,
            raw_line: line,
            norm_alleles,
            has_snp,
            has_indel,
        })
    }

    fn has_shared_alt(&self, other: &Self) -> bool {
        if self.norm_alleles.is_empty() && other.norm_alleles.is_empty() {
            return self.ref_allele.eq_ignore_ascii_case(&other.ref_allele);
        }
        self.norm_alleles
            .iter()
            .any(|a| other.norm_alleles.binary_search(a).is_ok())
    }

    fn matches(&self, other: &Self, collapse: CollapseMode) -> bool {
        match collapse {
            CollapseMode::All => true,
            CollapseMode::None => {
                if self.norm_alleles.is_empty() && other.norm_alleles.is_empty() {
                    self.ref_allele.eq_ignore_ascii_case(&other.ref_allele)
                } else {
                    self.norm_alleles == other.norm_alleles
                }
            }
            CollapseMode::Some => self.has_shared_alt(other),
            CollapseMode::Snps => (self.has_snp && other.has_snp) || self.has_shared_alt(other),
            CollapseMode::Indels => {
                (self.has_indel && other.has_indel) || self.has_shared_alt(other)
            }
            CollapseMode::Both => {
                (self.has_snp && other.has_snp)
                    || (self.has_indel && other.has_indel)
                    || self.has_shared_alt(other)
            }
        }
    }

    fn eval_bucket(&self) -> &'static str {
        if self.has_indel {
            "indel"
        } else if self.has_snp {
            "snp"
        } else {
            "other"
        }
    }
}

struct IsecStream {
    reader: Box<dyn BufRead>,
    pending_first: Option<String>,
    line_buf: String,
}

impl IsecStream {
    fn next_site(&mut self) -> io::Result<Option<RawSite>> {
        if let Some(fl) = self.pending_first.take() {
            if !fl.is_empty() && !fl.starts_with('#') {
                return Ok(Some(RawSite::from_line(fl)?));
            }
        }
        loop {
            self.line_buf.clear();
            let n = self.reader.read_line(&mut self.line_buf)?;
            if n == 0 {
                return Ok(None);
            }
            let trimmed = self.line_buf.trim_end_matches(&['\r', '\n'][..]);
            if trimmed.is_empty() || trimmed.starts_with('#') {
                continue;
            }
            return Ok(Some(RawSite::from_line(trimmed.to_string())?));
        }
    }
}

#[derive(Default)]
struct EvalCounts {
    tp: u64,
    fp: u64,
    fn_cnt: u64,
}

impl EvalCounts {
    fn precision(&self) -> f64 {
        let d = self.tp + self.fp;
        if d == 0 {
            0.0
        } else {
            self.tp as f64 / d as f64
        }
    }

    fn recall(&self) -> f64 {
        let d = self.tp + self.fn_cnt;
        if d == 0 {
            0.0
        } else {
            self.tp as f64 / d as f64
        }
    }

    fn f1(&self) -> f64 {
        let p = self.precision();
        let r = self.recall();
        if p + r == 0.0 {
            0.0
        } else {
            2.0 * p * r / (p + r)
        }
    }
}

enum IsecSink {
    TwoFilePrefix {
        sites_w: BufWriter<File>,
        w0: Box<dyn Write>,
        w1: Box<dyn Write>,
        w2: Box<dyn Write>,
        w3: Box<dyn Write>,
    },
    MultiFilePrefix {
        sites_w: BufWriter<File>,
        writers: Vec<Box<dyn Write>>,
    },
    SitesOnly {
        out: Box<dyn Write>,
    },
}

impl IsecSink {
    fn emit(&mut self, recs: &[Option<RawSite>], cond: &Option<NFilesCond>) -> io::Result<()> {
        let present: Vec<bool> = recs.iter().map(|r| r.is_some()).collect();
        if let Some(c) = cond {
            if !c.matches(&present) {
                return Ok(());
            }
        }
        let rep = recs.iter().find_map(|r| r.as_ref()).unwrap();
        let mask: String = present.iter().map(|&b| if b { '1' } else { '0' }).collect();

        match self {
            IsecSink::TwoFilePrefix {
                sites_w,
                w0,
                w1,
                w2,
                w3,
            } => {
                writeln!(
                    sites_w,
                    "{}\t{}\t{}\t{}\t{mask}",
                    rep.chrom, rep.pos, rep.ref_allele, rep.alt_raw
                )?;
                match (&recs[0], &recs[1]) {
                    (Some(ra), None) => {
                        w0.write_all(ra.raw_line.as_bytes())?;
                        w0.write_all(b"\n")?;
                    }
                    (None, Some(rb)) => {
                        w1.write_all(rb.raw_line.as_bytes())?;
                        w1.write_all(b"\n")?;
                    }
                    (Some(ra), Some(rb)) => {
                        w2.write_all(ra.raw_line.as_bytes())?;
                        w2.write_all(b"\n")?;
                        w3.write_all(rb.raw_line.as_bytes())?;
                        w3.write_all(b"\n")?;
                    }
                    (None, None) => {}
                }
            }
            IsecSink::MultiFilePrefix { sites_w, writers } => {
                writeln!(
                    sites_w,
                    "{}\t{}\t{}\t{}\t{mask}",
                    rep.chrom, rep.pos, rep.ref_allele, rep.alt_raw
                )?;
                for (fi, opt_r) in recs.iter().enumerate() {
                    if let Some(r) = opt_r {
                        writers[fi].write_all(r.raw_line.as_bytes())?;
                        writers[fi].write_all(b"\n")?;
                    }
                }
            }
            IsecSink::SitesOnly { out } => {
                writeln!(
                    out,
                    "{}\t{}\t{}\t{}\t{mask}",
                    rep.chrom, rep.pos, rep.ref_allele, rep.alt_raw
                )?;
            }
        }
        Ok(())
    }

    fn flush(&mut self) -> io::Result<()> {
        match self {
            IsecSink::TwoFilePrefix {
                sites_w,
                w0,
                w1,
                w2,
                w3,
            } => {
                sites_w.flush()?;
                w0.flush()?;
                w1.flush()?;
                w2.flush()?;
                w3.flush()?;
            }
            IsecSink::MultiFilePrefix { sites_w, writers } => {
                sites_w.flush()?;
                for w in writers {
                    w.flush()?;
                }
            }
            IsecSink::SitesOnly { out } => out.flush()?,
        }
        Ok(())
    }
}

/// Runs `bcftools-rs isec` via O(N_files) streaming k-way merge.
pub fn run(args: &[String]) -> io::Result<()> {
    let opts = parse_args(args)?;
    let n_files = opts.inputs.len();
    let out_mode = OutputMode::from_flag_and_path(opts.out_type.as_deref(), None)?;
    let ext = match out_mode {
        OutputMode::Vcf => "vcf",
        OutputMode::VcfGz => "vcf.gz",
    };

    // Open all input streams and read headers.
    let reader_threads = if n_files <= 2 { opts.threads } else { 1 };
    let mut contig_order: HashMap<String, usize> = HashMap::new();
    let mut headers: Vec<VcfHeader> = Vec::with_capacity(n_files);
    let mut streams: Vec<IsecStream> = Vec::with_capacity(n_files);

    for path in &opts.inputs {
        let mut reader = open_input(path, reader_threads)?;
        let (hdr, first_line) = VcfHeader::read_from(&mut reader)?;
        for (cid, _) in &hdr.contigs {
            let next_id = contig_order.len();
            contig_order.entry(cid.clone()).or_insert(next_id);
        }
        headers.push(hdr);
        streams.push(IsecStream {
            reader,
            pending_first: first_line,
            line_buf: String::with_capacity(512),
        });
    }

    // Open output sink(s).
    let mut sink = if let Some(dir) = &opts.prefix_dir {
        fs::create_dir_all(dir)?;
        let sites_w = BufWriter::with_capacity(256 * 1024, File::create(Path::new(dir).join("sites.txt"))?);
        if n_files == 2 && opts.nfiles.is_none() {
            let p0 = Path::new(dir).join(format!("0000.{ext}"));
            let p1 = Path::new(dir).join(format!("0001.{ext}"));
            let p2 = Path::new(dir).join(format!("0002.{ext}"));
            let p3 = Path::new(dir).join(format!("0003.{ext}"));
            let mut w0 = open_output(Some(p0.to_str().unwrap()), out_mode, opts.threads)?;
            let mut w1 = open_output(Some(p1.to_str().unwrap()), out_mode, opts.threads)?;
            let mut w2 = open_output(Some(p2.to_str().unwrap()), out_mode, opts.threads)?;
            let mut w3 = open_output(Some(p3.to_str().unwrap()), out_mode, opts.threads)?;
            headers[0].write_to(&mut *w0, None)?;
            headers[1].write_to(&mut *w1, None)?;
            headers[0].write_to(&mut *w2, None)?;
            headers[1].write_to(&mut *w3, None)?;

            let mut rw = File::create(Path::new(dir).join("README.txt"))?;
            writeln!(rw, "This file was produced by bcftools-rs isec.")?;
            writeln!(rw, "0000.{ext}\tfor records private to\t{}", opts.inputs[0])?;
            writeln!(rw, "0001.{ext}\tfor records private to\t{}", opts.inputs[1])?;
            writeln!(
                rw,
                "0002.{ext}\tfor records from {} shared by both\t{} {}",
                opts.inputs[0], opts.inputs[0], opts.inputs[1]
            )?;
            writeln!(
                rw,
                "0003.{ext}\tfor records from {} shared by both\t{} {}",
                opts.inputs[1], opts.inputs[0], opts.inputs[1]
            )?;

            IsecSink::TwoFilePrefix {
                sites_w,
                w0,
                w1,
                w2,
                w3,
            }
        } else {
            let mut writers = Vec::with_capacity(n_files);
            for fi in 0..n_files {
                let pf = Path::new(dir).join(format!("{fi:04}.{ext}"));
                let mut w = open_output(Some(pf.to_str().unwrap()), out_mode, opts.threads)?;
                headers[fi].write_to(&mut *w, None)?;
                writers.push(w);
            }
            IsecSink::MultiFilePrefix { sites_w, writers }
        }
    } else {
        let out: Box<dyn Write> = match opts.output.as_deref() {
            Some(p) if p != "-" => Box::new(BufWriter::with_capacity(256 * 1024, File::create(p)?)),
            _ => Box::new(BufWriter::with_capacity(256 * 1024, io::stdout())),
        };
        IsecSink::SitesOnly { out }
    };

    // Initialize k-way min-heap keyed by `(contig_ord, pos, file_idx)`.
    let mut head: Vec<Option<RawSite>> = (0..n_files).map(|_| None).collect();
    let mut heap: BinaryHeap<Reverse<(usize, u64, usize)>> = BinaryHeap::new();
    for fi in 0..n_files {
        if let Some(site) = streams[fi].next_site()? {
            let next_id = contig_order.len();
            let c_ord = *contig_order.entry(site.chrom.clone()).or_insert(next_id);
            let pos = site.pos;
            head[fi] = Some(site);
            heap.push(Reverse((c_ord, pos, fi)));
        }
    }

    let mut eval_snp = EvalCounts::default();
    let mut eval_indel = EvalCounts::default();
    let mut eval_other = EvalCounts::default();
    let mut eval_all = EvalCounts::default();

    // Process one `(contig_ord, pos)` coordinate at a time in file-index order (matching bcftools isec).
    while let Some(&Reverse((cur_c, cur_p, _))) = heap.peek() {
        // Group compatible records at `(cur_c, cur_p)` in order of first appearance across files 0..n_files.
        let mut groups: Vec<Vec<Option<RawSite>>> = Vec::with_capacity(2);

        while let Some(&Reverse((c_ord, pos, fi))) = heap.peek() {
            if c_ord != cur_c || pos != cur_p {
                break;
            }
            heap.pop();
            let site = head[fi].take().unwrap();

            if let Some(slots) = groups.iter_mut().find(|slots| {
                slots[fi].is_none()
                    && slots
                        .iter()
                        .flatten()
                        .any(|rep| rep.matches(&site, opts.collapse))
            }) {
                slots[fi] = Some(site);
            } else {
                let mut slots: Vec<Option<RawSite>> = (0..n_files).map(|_| None).collect();
                slots[fi] = Some(site);
                groups.push(slots);
            }

            if let Some(nxt) = streams[fi].next_site()? {
                let next_id = contig_order.len();
                let n_ord = *contig_order.entry(nxt.chrom.clone()).or_insert(next_id);
                let n_pos = nxt.pos;
                head[fi] = Some(nxt);
                heap.push(Reverse((n_ord, n_pos, fi)));
            }
        }

        for slots in groups {
            if n_files == 2 {
                let in_a = slots[0].is_some();
                let in_b = slots[1].is_some();
                let rep = slots[0].as_ref().or(slots[1].as_ref()).unwrap();
                let target = match rep.eval_bucket() {
                    "snp" => &mut eval_snp,
                    "indel" => &mut eval_indel,
                    _ => &mut eval_other,
                };
                match (in_a, in_b) {
                    (true, true) => {
                        target.tp += 1;
                        eval_all.tp += 1;
                    }
                    (true, false) => {
                        target.fn_cnt += 1;
                        eval_all.fn_cnt += 1;
                    }
                    (false, true) => {
                        target.fp += 1;
                        eval_all.fp += 1;
                    }
                    (false, false) => {}
                }
            }
            sink.emit(&slots, &opts.nfiles)?;
        }
    }

    sink.flush()?;

    // Write optional `--eval-summary` JSON.
    let eval_path = if let Some(p) = &opts.eval_summary {
        Some(p.clone())
    } else if opts.eval_summary_default {
        opts.prefix_dir
            .as_ref()
            .map(|d| Path::new(d).join("eval_summary.json").to_string_lossy().to_string())
            .or_else(|| Some("-".to_string()))
    } else {
        None
    };

    if let Some(ep) = eval_path {
        let mut ew: Box<dyn Write> = if ep == "-" {
            Box::new(BufWriter::new(io::stdout()))
        } else {
            Box::new(BufWriter::new(File::create(&ep)?))
        };
        writeln!(ew, "{{")?;
        writeln!(ew, "  \"truth_vcf\": \"{}\",", opts.inputs[0])?;
        writeln!(ew, "  \"query_vcf\": \"{}\",", opts.inputs[1])?;
        write_eval_block(&mut *ew, "overall", &eval_all, true)?;
        write_eval_block(&mut *ew, "snp", &eval_snp, true)?;
        write_eval_block(&mut *ew, "indel", &eval_indel, true)?;
        write_eval_block(&mut *ew, "other", &eval_other, false)?;
        writeln!(ew, "}}")?;
        ew.flush()?;
    }

    Ok(())
}

fn write_eval_block<W: Write + ?Sized>(
    w: &mut W,
    name: &str,
    c: &EvalCounts,
    trailing_comma: bool,
) -> io::Result<()> {
    let comma = if trailing_comma { "," } else { "" };
    writeln!(w, "  \"{name}\": {{")?;
    writeln!(w, "    \"tp\": {},", c.tp)?;
    writeln!(w, "    \"fp\": {},", c.fp)?;
    writeln!(w, "    \"fn\": {},", c.fn_cnt)?;
    writeln!(w, "    \"precision\": {:.6},", c.precision())?;
    writeln!(w, "    \"recall\": {:.6},", c.recall())?;
    writeln!(w, "    \"f1\": {:.6}", c.f1())?;
    writeln!(w, "  }}{comma}")
}
