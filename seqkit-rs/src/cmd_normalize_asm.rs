//! Drop-in Rust replacement for `danaSeq/nanopore_assembly/bin/normalize_assembly.py` (`normalize-asm`).

use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::os::unix::fs::FileExt;
use std::path::Path;

use crate::fastx::{find_newline, write_wrapped, FastxReader, Record};
use crate::io_util::{is_gzip_file, AutoReader, AutoWriter, IO_BUF_SIZE};

#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub enum HeaderFormat {
    Flye,
    MetaMdbg,
    Myloasm,
    MetaSpades,
    Megahit,
    Auto,
}

impl HeaderFormat {
    pub fn parse(s: &str) -> io::Result<Self> {
        match s.to_ascii_lowercase().as_str() {
            "flye" => Ok(HeaderFormat::Flye),
            "metamdbg" => Ok(HeaderFormat::MetaMdbg),
            "myloasm" => Ok(HeaderFormat::Myloasm),
            "metaspades" | "spades" => Ok(HeaderFormat::MetaSpades),
            "megahit" => Ok(HeaderFormat::Megahit),
            "auto" => Ok(HeaderFormat::Auto),
            other => Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "unsupported --header-format '{other}' (expected flye|metamdbg|myloasm|metaspades|megahit|auto)"
                ),
            )),
        }
    }
}

#[derive(Clone, Debug)]
pub struct NormalizeAsmArgs {
    pub input: String,
    pub output: String,
    pub output_info: String,
    pub output_map: String,
    pub header_format: HeaderFormat,
    pub source_info: Option<String>,
    pub gfa_in: Option<String>,
    pub gfa_out: Option<String>,
    pub prune_dropped_gfa: bool,
    pub min_len: usize,
    pub wrap: usize,
    pub quiet: bool,
}

impl Default for NormalizeAsmArgs {
    fn default() -> Self {
        Self {
            input: String::new(),
            output: String::new(),
            output_info: String::new(),
            output_map: String::new(),
            header_format: HeaderFormat::Auto,
            source_info: None,
            gfa_in: None,
            gfa_out: None,
            prune_dropped_gfa: false,
            min_len: 1000,
            wrap: 80,
            quiet: false,
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct ParsedHeader {
    pub old_name: String,
    pub len: Option<usize>,
    pub cov: Option<f64>,
    pub circ: Option<&'static str>,
}

#[inline]
fn first_token(header: &str) -> &str {
    header.split_whitespace().next().unwrap_or("")
}

pub fn parse_header_flye(header: &str) -> ParsedHeader {
    ParsedHeader {
        old_name: first_token(header).to_string(),
        len: None,
        cov: None,
        circ: None,
    }
}

/// metaMDBG: `>ctgN length=LEN circular={yes,no} coverage=N`
pub fn parse_header_metamdbg(header: &str) -> ParsedHeader {
    let mut parts = header.split_whitespace();
    let old_name = parts.next().unwrap_or("").to_string();
    let mut info = ParsedHeader {
        old_name,
        len: None,
        cov: None,
        circ: Some("N"),
    };
    for p in parts {
        if let Some((k, v)) = p.split_once('=') {
            match k {
                "length" => {
                    if let Ok(n) = v.parse::<usize>() {
                        info.len = Some(n);
                    }
                }
                "coverage" => {
                    if let Ok(c) = v.parse::<f64>() {
                        info.cov = Some(c);
                    }
                }
                "circular" => {
                    info.circ = if v.eq_ignore_ascii_case("yes") {
                        Some("Y")
                    } else {
                        Some("N")
                    };
                }
                _ => {}
            }
        }
    }
    info
}

/// myloasm: `>NAME_len-LEN_circular-{yes,no,possibly}_depth-D1-D2-D3_duplicated-{yes,no} mult=M`
pub fn parse_header_myloasm(header: &str) -> ParsedHeader {
    let mut parts = header.split_whitespace();
    let name = parts.next().unwrap_or("");
    let mut info = ParsedHeader {
        old_name: name.to_string(),
        len: None,
        cov: None,
        circ: Some("N"),
    };
    for field in name.split('_') {
        if let Some(v) = field.strip_prefix("len-") {
            if let Ok(n) = v.parse::<usize>() {
                info.len = Some(n);
            }
        } else if let Some(v) = field.strip_prefix("circular-") {
            info.circ = if v == "yes" || v == "possibly" {
                Some("Y")
            } else {
                Some("N")
            };
        } else if let Some(v) = field.strip_prefix("depth-") {
            if let Some(first_d) = v.split('-').next() {
                if let Ok(c) = first_d.parse::<f64>() {
                    info.cov = Some(c);
                }
            }
        }
    }
    if info.cov.is_none() {
        for p in parts {
            if let Some(v) = p.strip_prefix("mult=") {
                if let Ok(c) = v.parse::<f64>() {
                    info.cov = Some(c);
                }
                break;
            }
        }
    }
    info
}

/// metaSPAdes / SPAdes: `>NODE_1_length_181057_cov_3.367707`
pub fn parse_header_metaspades(header: &str) -> ParsedHeader {
    let name = first_token(header);
    let mut info = ParsedHeader {
        old_name: name.to_string(),
        len: None,
        cov: None,
        circ: Some("N"),
    };
    let toks: Vec<&str> = name.split('_').collect();
    let mut i = 0usize;
    while i + 1 < toks.len() {
        if toks[i] == "length" {
            if let Ok(n) = toks[i + 1].parse::<usize>() {
                info.len = Some(n);
            }
            i += 2;
        } else if toks[i] == "cov" {
            if let Ok(c) = toks[i + 1].parse::<f64>() {
                info.cov = Some(c);
            }
            i += 2;
        } else {
            i += 1;
        }
    }
    info
}

/// MEGAHIT: `>k225_6009 flag=0 multi=1.0000 len=249`
pub fn parse_header_megahit(header: &str) -> ParsedHeader {
    let mut parts = header.split_whitespace();
    let old_name = parts.next().unwrap_or("").to_string();
    let mut info = ParsedHeader {
        old_name,
        len: None,
        cov: None,
        circ: Some("N"),
    };
    for p in parts {
        if let Some((k, v)) = p.split_once('=') {
            match k {
                "len" => {
                    if let Ok(n) = v.parse::<usize>() {
                        info.len = Some(n);
                    }
                }
                "multi" => {
                    if let Ok(c) = v.parse::<f64>() {
                        info.cov = Some(c);
                    }
                }
                _ => {}
            }
        }
    }
    info
}

pub fn parse_header(header: &str, fmt: HeaderFormat) -> ParsedHeader {
    match fmt {
        HeaderFormat::Flye => parse_header_flye(header),
        HeaderFormat::MetaMdbg => parse_header_metamdbg(header),
        HeaderFormat::Myloasm => parse_header_myloasm(header),
        HeaderFormat::MetaSpades => parse_header_metaspades(header),
        HeaderFormat::Megahit => parse_header_megahit(header),
        HeaderFormat::Auto => {
            let tok0 = first_token(header);
            if tok0.contains("_len-") && tok0.contains("_circular-") {
                parse_header_myloasm(header)
            } else if header.contains("coverage=") && header.contains("circular=") {
                parse_header_metamdbg(header)
            } else if tok0.starts_with("NODE_") && tok0.contains("_length_") && tok0.contains("_cov_") {
                parse_header_metaspades(header)
            } else if header.contains("multi=") && header.contains("len=") {
                parse_header_megahit(header)
            } else {
                parse_header_flye(header)
            }
        }
    }
}

struct FastaIndexEntry {
    header: String,
    seq_offset: u64,
    seq_byte_span: u64,
    seq_len: usize,
}

/// Pass 1 for uncompressed FASTA: index `(header, seq_offset, seq_byte_span, seq_len)` in O(n_contigs) RAM.
fn index_plain_fasta(path: &Path) -> io::Result<Vec<FastaIndexEntry>> {
    let mut f = File::open(path)?;
    let mut buf = vec![0u8; 1024 * 1024];
    let mut entries: Vec<FastaIndexEntry> = Vec::new();

    let mut cur_header: Option<String> = None;
    let mut cur_seq_offset: u64 = 0;
    let mut cur_seq_len: usize = 0;
    let mut line_buf: Vec<u8> = Vec::with_capacity(512);
    let mut line_start_offset: u64 = 0;
    let mut file_pos: u64 = 0;

    loop {
        let n = f.read(&mut buf)?;
        if n == 0 {
            break;
        }
        let slice = &buf[..n];
        let mut i = 0usize;
        while i < n {
            if let Some(rel) = find_newline(&slice[i..]) {
                let end = i + rel;
                let nl_after_offset = file_pos + end as u64 + 1;
                if line_buf.is_empty() {
                    // Fast path: full line lies within `slice[i..end]`.
                    let mut line = &slice[i..end];
                    if line.last() == Some(&b'\r') {
                        line = &line[..line.len() - 1];
                    }
                    if line.first() == Some(&b'>') {
                        if let Some(hdr) = cur_header.take() {
                            let span = (file_pos + i as u64).saturating_sub(cur_seq_offset);
                            entries.push(FastaIndexEntry {
                                header: hdr,
                                seq_offset: cur_seq_offset,
                                seq_byte_span: span,
                                seq_len: cur_seq_len,
                            });
                        }
                        cur_header = Some(String::from_utf8_lossy(&line[1..]).into_owned());
                        cur_seq_offset = nl_after_offset;
                        cur_seq_len = 0;
                    } else if cur_header.is_some() {
                        cur_seq_len += line.len();
                    }
                } else {
                    line_buf.extend_from_slice(&slice[i..end]);
                    while line_buf.last() == Some(&b'\r') {
                        line_buf.pop();
                    }
                    if line_buf.first() == Some(&b'>') {
                        if let Some(hdr) = cur_header.take() {
                            let span = line_start_offset.saturating_sub(cur_seq_offset);
                            entries.push(FastaIndexEntry {
                                header: hdr,
                                seq_offset: cur_seq_offset,
                                seq_byte_span: span,
                                seq_len: cur_seq_len,
                            });
                        }
                        cur_header = Some(String::from_utf8_lossy(&line_buf[1..]).into_owned());
                        cur_seq_offset = nl_after_offset;
                        cur_seq_len = 0;
                    } else if cur_header.is_some() {
                        cur_seq_len += line_buf.len();
                    }
                    line_buf.clear();
                }
                i = end + 1;
            } else {
                if line_buf.is_empty() {
                    line_start_offset = file_pos + i as u64;
                }
                line_buf.extend_from_slice(&slice[i..]);
                break;
            }
        }
        file_pos += n as u64;
    }

    if !line_buf.is_empty() {
        while line_buf.last() == Some(&b'\r') {
            line_buf.pop();
        }
        if line_buf.first() == Some(&b'>') {
            if let Some(hdr) = cur_header.take() {
                let span = line_start_offset.saturating_sub(cur_seq_offset);
                entries.push(FastaIndexEntry {
                    header: hdr,
                    seq_offset: cur_seq_offset,
                    seq_byte_span: span,
                    seq_len: cur_seq_len,
                });
            }
            cur_header = Some(String::from_utf8_lossy(&line_buf[1..]).into_owned());
            cur_seq_offset = file_pos;
            cur_seq_len = 0;
        } else if cur_header.is_some() {
            cur_seq_len += line_buf.len();
        }
    }

    if let Some(hdr) = cur_header.take() {
        let span = file_pos.saturating_sub(cur_seq_offset);
        entries.push(FastaIndexEntry {
            header: hdr,
            seq_offset: cur_seq_offset,
            seq_byte_span: span,
            seq_len: cur_seq_len,
        });
    }

    Ok(entries)
}

/// Read sequence bytes at `[offset, offset + span)` via `pread64` and strip `\r`/`\n` into `out`.
fn read_seq_at(f: &File, offset: u64, span: usize, raw_buf: &mut Vec<u8>, seq_out: &mut Vec<u8>) -> io::Result<()> {
    raw_buf.resize(span, 0);
    f.read_exact_at(raw_buf, offset)?;
    seq_out.clear();
    seq_out.reserve(span);
    let mut i = 0usize;
    while i < span {
        match find_newline(&raw_buf[i..span]) {
            Some(rel) => {
                let mut end = i + rel;
                if end > i && raw_buf[end - 1] == b'\r' {
                    end -= 1;
                }
                seq_out.extend_from_slice(&raw_buf[i..end]);
                i += rel + 1;
            }
            None => {
                let mut end = span;
                if end > i && raw_buf[end - 1] == b'\r' {
                    end -= 1;
                }
                seq_out.extend_from_slice(&raw_buf[i..end]);
                break;
            }
        }
    }
    Ok(())
}

/// Rewrite S/L/C/P lines in a GFA with standardized contig names.
pub fn remap_gfa(
    in_path: &Path,
    out_path: &Path,
    name_map: &HashMap<String, String>,
    dropped_names: Option<&HashSet<String>>,
) -> io::Result<usize> {
    let fin = BufReader::with_capacity(IO_BUF_SIZE, File::open(in_path)?);
    let mut fout = BufWriter::with_capacity(IO_BUF_SIZE, File::create(out_path)?);
    let mut n_renamed = 0usize;

    let mut raw = Vec::with_capacity(1024);
    let mut br = fin;
    loop {
        raw.clear();
        let n = br.read_until(b'\n', &mut raw)?;
        if n == 0 {
            break;
        }
        let first = raw.first().copied().unwrap_or(0);
        if !matches!(first, b'S' | b'L' | b'P' | b'H' | b'C') {
            fout.write_all(&raw)?;
            continue;
        }
        let mut trimmed_end = raw.len();
        while trimmed_end > 0 && matches!(raw[trimmed_end - 1], b'\n' | b'\r') {
            trimmed_end -= 1;
        }
        let line = &raw[..trimmed_end];
        if line.is_empty() {
            fout.write_all(&raw)?;
            continue;
        }

        let mut fields: Vec<Vec<u8>> = line.split(|&b| b == b'\t').map(|s| s.to_vec()).collect();
        if fields.is_empty() {
            fout.write_all(&raw)?;
            continue;
        }
        let rec = fields[0].as_slice();
        if rec == b"S" && fields.len() >= 2 {
            let old = String::from_utf8_lossy(&fields[1]).into_owned();
            if let Some(dr) = dropped_names {
                if dr.contains(&old) {
                    continue;
                }
            }
            if let Some(new_name) = name_map.get(&old) {
                fields[1] = new_name.as_bytes().to_vec();
                n_renamed += 1;
            }
        } else if (rec == b"L" || rec == b"C") && fields.len() >= 5 {
            let u = String::from_utf8_lossy(&fields[1]).into_owned();
            let v = String::from_utf8_lossy(&fields[3]).into_owned();
            if let Some(dr) = dropped_names {
                if dr.contains(&u) || dr.contains(&v) {
                    continue;
                }
            }
            if let Some(nu) = name_map.get(&u) {
                fields[1] = nu.as_bytes().to_vec();
            }
            if let Some(nv) = name_map.get(&v) {
                fields[3] = nv.as_bytes().to_vec();
            }
        } else if rec == b"P" && fields.len() >= 3 {
            if let Some(dr) = dropped_names {
                let pname = String::from_utf8_lossy(&fields[1]).into_owned();
                if dr.contains(&pname) {
                    continue;
                }
                if let Some(np) = name_map.get(&pname) {
                    fields[1] = np.as_bytes().to_vec();
                }
            }
            if fields[2].as_slice() != b"*" {
                let mut new_segs: Vec<Vec<u8>> = Vec::new();
                let mut drop_path = false;
                for seg in fields[2].split(|&b| b == b',') {
                    if seg.is_empty() {
                        new_segs.push(Vec::new());
                        continue;
                    }
                    let (old_bytes, orient) = match seg.last().copied() {
                        Some(b'+') => (&seg[..seg.len() - 1], &b"+"[..]),
                        Some(b'-') => (&seg[..seg.len() - 1], &b"-"[..]),
                        _ => (seg, &b""[..]),
                    };
                    let old = String::from_utf8_lossy(old_bytes).into_owned();
                    if let Some(dr) = dropped_names {
                        if dr.contains(&old) {
                            drop_path = true;
                            break;
                        }
                    }
                    let mapped = name_map.get(&old).map(|s| s.as_str()).unwrap_or(&old);
                    let mut item = Vec::with_capacity(mapped.len() + orient.len());
                    item.extend_from_slice(mapped.as_bytes());
                    item.extend_from_slice(orient);
                    new_segs.push(item);
                }
                if drop_path {
                    continue;
                }
                let mut joined = Vec::new();
                for (idx, s) in new_segs.iter().enumerate() {
                    if idx > 0 {
                        joined.push(b',');
                    }
                    joined.extend_from_slice(s);
                }
                fields[2] = joined;
            }
        }

        for (idx, f) in fields.iter().enumerate() {
            if idx > 0 {
                fout.write_all(b"\t")?;
            }
            fout.write_all(f)?;
        }
        fout.write_all(b"\n")?;
    }
    fout.flush()?;
    Ok(n_renamed)
}

fn load_source_info(path: &str) -> io::Result<(String, HashMap<String, Vec<String>>)> {
    let f = File::open(path)?;
    let mut br = BufReader::new(f);
    let mut header = String::new();
    br.read_line(&mut header)?;
    while header.ends_with('\n') || header.ends_with('\r') {
        header.pop();
    }
    let mut map = HashMap::new();
    let mut line = String::new();
    loop {
        line.clear();
        let n = br.read_line(&mut line)?;
        if n == 0 {
            break;
        }
        if line.trim().is_empty() {
            continue;
        }
        let trimmed = line.trim_end_matches(|c| c == '\n' || c == '\r');
        let mut cols = trimmed.split('\t');
        if let Some(k) = cols.next() {
            map.insert(k.to_string(), cols.map(|s| s.to_string()).collect());
        }
    }
    Ok((header, map))
}

pub fn run_normalize_asm(args: &NormalizeAsmArgs) -> io::Result<()> {
    if args.input.is_empty() || args.output.is_empty() || args.output_info.is_empty() || args.output_map.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "normalize-asm requires --input, --output, --output-info, and --output-map",
        ));
    }
    if args.gfa_in.is_some() && args.gfa_out.is_none() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "--gfa-out is required when --gfa-in is given",
        ));
    }

    let source_info = match args.source_info {
        Some(ref p) => Some(load_source_info(p)?),
        None => None,
    };

    let input_path = Path::new(&args.input);
    let is_gz = args.input != "-" && is_gzip_file(input_path)?;

    let mut name_map: HashMap<String, String> = HashMap::new();
    let mut all_old_names: Vec<String> = Vec::new();
    let mut info_rows: Vec<Vec<String>> = Vec::new();

    if !is_gz && args.input != "-" {
        if !args.quiet {
            eprintln!("[normalize_assembly] indexing {}", args.input);
        }
        let entries = index_plain_fasta(input_path)?;
        if !args.quiet {
            eprintln!("[normalize_assembly] found {} contigs", entries.len());
        }
        if entries.is_empty() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "no contigs in input FASTA",
            ));
        }
        if args.prune_dropped_gfa {
            all_old_names = entries
                .iter()
                .map(|e| first_token(&e.header).to_string())
                .collect();
        }
        let max_len = entries.iter().map(|e| e.seq_len).max().unwrap_or(0);
        let mut filtered: Vec<FastaIndexEntry> = entries
            .into_iter()
            .filter(|e| e.seq_len >= args.min_len)
            .collect();
        if filtered.is_empty() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("no contigs >= {}bp (max: {}bp)", args.min_len, max_len),
            ));
        }
        filtered.sort_by(|a, b| {
            b.seq_len
                .cmp(&a.seq_len)
                .then_with(|| a.header.cmp(&b.header))
        });

        let n_total = filtered.len();
        let pad = n_total.to_string().len();

        let fin = File::open(input_path)?;
        let mut fout = AutoWriter::create(&args.output)?;
        let mut fmap = BufWriter::with_capacity(IO_BUF_SIZE, File::create(&args.output_map)?);
        let mut raw_buf: Vec<u8> = Vec::new();
        let mut seq_buf: Vec<u8> = Vec::new();

        for (idx, entry) in filtered.iter().enumerate() {
            let new_name = format!("contig_{:0width$}", idx + 1, width = pad);
            let old_name = first_token(&entry.header).to_string();
            writeln!(fmap, "{old_name}\t{new_name}")?;

            writeln!(fout, ">{new_name}")?;
            read_seq_at(
                &fin,
                entry.seq_offset,
                entry.seq_byte_span as usize,
                &mut raw_buf,
                &mut seq_buf,
            )?;
            if seq_buf.len() != entry.seq_len {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "sequence length mismatch for {}: expected {}, got {}",
                        old_name,
                        entry.seq_len,
                        seq_buf.len()
                    ),
                ));
            }
            write_wrapped(&mut fout, &seq_buf, args.wrap)?;

            build_info_row(
                &new_name,
                &old_name,
                &entry.header,
                entry.seq_len,
                args.header_format,
                source_info.as_ref().map(|(_, m)| m),
                &mut info_rows,
            );
            name_map.insert(old_name, new_name);
        }
        fout.finish()?;
        fmap.flush()?;
    } else {
        // Compressed or stdin fallback: load filtered records into memory, sort, and emit.
        let mut fx = FastxReader::new(AutoReader::open(&args.input)?);
        let mut rec = Record::default();
        let mut all_count = 0usize;
        let mut max_len = 0usize;
        let mut kept: Vec<(String, Vec<u8>)> = Vec::new();
        while fx.next_record(&mut rec)? {
            all_count += 1;
            let hdr = String::from_utf8_lossy(&rec.header).into_owned();
            if args.prune_dropped_gfa {
                all_old_names.push(first_token(&hdr).to_string());
            }
            if rec.seq.len() > max_len {
                max_len = rec.seq.len();
            }
            if rec.seq.len() >= args.min_len {
                kept.push((hdr, rec.seq.clone()));
            }
        }
        if all_count == 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "no contigs in input FASTA",
            ));
        }
        if kept.is_empty() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("no contigs >= {}bp (max: {}bp)", args.min_len, max_len),
            ));
        }
        kept.sort_by(|a, b| b.1.len().cmp(&a.1.len()).then_with(|| a.0.cmp(&b.0)));

        let n_total = kept.len();
        let pad = n_total.to_string().len();
        let mut fout = AutoWriter::create(&args.output)?;
        let mut fmap = BufWriter::with_capacity(IO_BUF_SIZE, File::create(&args.output_map)?);

        for (idx, (hdr, seq)) in kept.iter().enumerate() {
            let new_name = format!("contig_{:0width$}", idx + 1, width = pad);
            let old_name = first_token(hdr).to_string();
            writeln!(fmap, "{old_name}\t{new_name}")?;
            writeln!(fout, ">{new_name}")?;
            write_wrapped(&mut fout, seq, args.wrap)?;

            build_info_row(
                &new_name,
                &old_name,
                hdr,
                seq.len(),
                args.header_format,
                source_info.as_ref().map(|(_, m)| m),
                &mut info_rows,
            );
            name_map.insert(old_name, new_name);
        }
        fout.finish()?;
        fmap.flush()?;
    }

    // Write assembly_info.txt / assembly_info.tsv.
    let mut finfo = BufWriter::with_capacity(IO_BUF_SIZE, File::create(&args.output_info)?);
    if let Some((ref src_hdr, _)) = source_info {
        writeln!(finfo, "{src_hdr}")?;
    } else {
        writeln!(finfo, "#seq_name\tlength\tcov.\tcirc.")?;
    }
    for row in &info_rows {
        writeln!(finfo, "{}", row.join("\t"))?;
    }
    finfo.flush()?;

    if args.output != "-" {
        let out_size = std::fs::metadata(&args.output)?.len();
        if out_size == 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "output FASTA is empty",
            ));
        }
        if !args.quiet {
            eprintln!(
                "[normalize_assembly] wrote {} contigs to {} ({} bytes)",
                info_rows.len(),
                args.output,
                out_size
            );
        }
    }

    if let (Some(ref gfa_in), Some(ref gfa_out)) = (&args.gfa_in, &args.gfa_out) {
        let in_p = Path::new(gfa_in);
        let out_p = Path::new(gfa_out);
        if !in_p.exists() {
            if !args.quiet {
                eprintln!("[normalize_assembly] gfa-in {gfa_in} missing; writing stub");
            }
            std::fs::write(out_p, b"H\tVN:Z:1.0\n")?;
        } else {
            if !args.quiet {
                eprintln!("[normalize_assembly] remapping GFA {gfa_in} -> {gfa_out}");
            }
            let dropped: Option<HashSet<String>> = if args.prune_dropped_gfa {
                Some(
                    all_old_names
                        .into_iter()
                        .filter(|n| !name_map.contains_key(n))
                        .collect(),
                )
            } else {
                None
            };
            let n_renamed = remap_gfa(in_p, out_p, &name_map, dropped.as_ref())?;
            if !args.quiet {
                eprintln!("[normalize_assembly] remapped {n_renamed} GFA S-lines");
            }
        }
    }

    Ok(())
}

fn build_info_row(
    new_name: &str,
    old_name: &str,
    header: &str,
    actual_len: usize,
    fmt: HeaderFormat,
    source_map: Option<&HashMap<String, Vec<String>>>,
    info_rows: &mut Vec<Vec<String>>,
) {
    if let Some(smap) = source_map {
        if let Some(src) = smap.get(old_name) {
            let mut row = Vec::with_capacity(1 + src.len());
            row.push(new_name.to_string());
            row.extend(src.iter().cloned());
            info_rows.push(row);
        } else {
            info_rows.push(vec![
                new_name.to_string(),
                actual_len.to_string(),
                "0".to_string(),
                "N".to_string(),
            ]);
        }
    } else {
        let parsed = parse_header(header, fmt);
        let len_v = parsed.len.filter(|&v| v > 0).unwrap_or(actual_len);
        let cov_v = match parsed.cov {
            Some(c) => format!("{c:.2}"),
            None => "0".to_string(),
        };
        let circ_v = parsed.circ.unwrap_or("N").to_string();
        info_rows.push(vec![
            new_name.to_string(),
            len_v.to_string(),
            cov_v,
            circ_v,
        ]);
    }
}
