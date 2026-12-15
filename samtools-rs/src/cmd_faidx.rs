use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};

/// Parses a `faidx` region string against the `.fai` map, rejecting `start == 0`
/// (or negative) and `end < start` with `io::ErrorKind::InvalidInput`.
fn parse_faidx_region<F>(reg: &str, has_contig: F) -> io::Result<(String, Option<u64>, Option<u64>)>
where
    F: Fn(&str) -> bool,
{
    if has_contig(reg) {
        return Ok((reg.to_string(), None, None));
    }
    if let Some(colon) = reg.rfind(':') {
        let rname = &reg[..colon];
        let coords = &reg[colon + 1..];
        if coords.is_empty() {
            return Ok((rname.to_string(), None, None));
        }
        if let Some(dash) = coords.find('-') {
            let s_str = coords[..dash].replace(',', "");
            let e_str = coords[dash + 1..].replace(',', "");
            let start: i64 = if s_str.is_empty() {
                1
            } else {
                s_str.parse::<i64>().map_err(|_| {
                    io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!("invalid faidx region '{}'", reg),
                    )
                })?
            };
            if start <= 0 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!(
                        "invalid faidx region '{}': 1-based start must be >= 1",
                        reg
                    ),
                ));
            }
            let end = if e_str.is_empty() {
                None
            } else {
                let e = e_str.parse::<i64>().map_err(|_| {
                    io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!("invalid faidx region '{}'", reg),
                    )
                })?;
                if e < start {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!(
                            "invalid faidx region '{}': end ({}) < start ({})",
                            reg, e, start
                        ),
                    ));
                }
                Some(e as u64)
            };
            Ok((rname.to_string(), Some((start - 1) as u64), end))
        } else {
            let s_str = coords.replace(',', "");
            let pos: i64 = s_str.parse::<i64>().map_err(|_| {
                io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("invalid faidx region '{}'", reg),
                )
            })?;
            if pos <= 0 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!(
                        "invalid faidx region '{}': 1-based start must be >= 1",
                        reg
                    ),
                ));
            }
            Ok((rname.to_string(), Some((pos - 1) as u64), None))
        }
    } else {
        Ok((reg.to_string(), None, None))
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FaiEntry {
    pub name: String,
    pub length: u64,
    pub offset: u64,
    pub linebases: u64,
    pub linewidth: u64,
}

/// Builds a `.fai` index for `fasta_path` and writes it to `fai_path`.
pub fn build_fai(fasta_path: &Path, fai_path: &Path) -> io::Result<Vec<FaiEntry>> {
    let f = File::open(fasta_path)?;
    let mut r = BufReader::with_capacity(256 * 1024, f);
    let mut entries: Vec<FaiEntry> = Vec::new();

    let mut cur_name: Option<String> = None;
    let mut cur_length = 0u64;
    let mut cur_offset = 0u64;
    let mut cur_linebases = 0u64;
    let mut cur_linewidth = 0u64;
    let mut prev_short = false;
    let mut saw_blank_after_seq = false;

    let mut file_pos = 0u64;
    let mut line = Vec::with_capacity(256);

    loop {
        line.clear();
        let n = r.read_until(b'\n', &mut line)?;
        if n == 0 {
            break;
        }
        let line_start = file_pos;
        file_pos += n as u64;

        if line.starts_with(b">") {
            if let Some(name) = cur_name.take() {
                entries.push(FaiEntry {
                    name,
                    length: cur_length,
                    offset: cur_offset,
                    linebases: cur_linebases,
                    linewidth: cur_linewidth,
                });
            }
            let header = &line[1..];
            let trimmed = header
                .iter()
                .position(|&b| b == b' ' || b == b'\t' || b == b'\r' || b == b'\n')
                .map(|p| &header[..p])
                .unwrap_or(header);
            cur_name = Some(String::from_utf8_lossy(trimmed).into_owned());
            cur_length = 0;
            cur_offset = file_pos;
            cur_linebases = 0;
            cur_linewidth = 0;
            prev_short = false;
            saw_blank_after_seq = false;
            continue;
        }

        if cur_name.is_none() {
            continue;
        }

        let mut base_len = line.len();
        while base_len > 0 && (line[base_len - 1] == b'\n' || line[base_len - 1] == b'\r') {
            base_len -= 1;
        }
        if base_len == 0 {
            if cur_length > 0 {
                saw_blank_after_seq = true;
            }
            continue;
        }

        if saw_blank_after_seq {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "internal blank line in FASTA sequence '{}' cannot be indexed",
                    cur_name.as_deref().unwrap_or("")
                ),
            ));
        }

        let blen = base_len as u64;
        let wlen = n as u64;
        if cur_length == 0 {
            cur_offset = line_start;
            cur_linebases = blen;
            cur_linewidth = wlen;
        } else {
            if prev_short {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "inconsistent FASTA line lengths in sequence '{}'",
                        cur_name.as_deref().unwrap_or("")
                    ),
                ));
            }
            if blen != cur_linebases || wlen != cur_linewidth {
                if blen > cur_linebases {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "FASTA line longer than initial line in sequence '{}'",
                            cur_name.as_deref().unwrap_or("")
                        ),
                    ));
                }
                prev_short = true;
            }
        }
        cur_length += blen;
    }

    if let Some(name) = cur_name.take() {
        entries.push(FaiEntry {
            name,
            length: cur_length,
            offset: cur_offset,
            linebases: cur_linebases,
            linewidth: cur_linewidth,
        });
    }

    let out_f = File::create(fai_path)?;
    let mut w = BufWriter::with_capacity(128 * 1024, out_f);
    for e in &entries {
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}",
            e.name, e.length, e.offset, e.linebases, e.linewidth
        )?;
    }
    w.flush()?;
    Ok(entries)
}

/// Loads an existing `.fai` index file.
pub fn load_fai(fai_path: &Path) -> io::Result<Vec<FaiEntry>> {
    let f = File::open(fai_path)?;
    let br = BufReader::new(f);
    let mut entries = Vec::new();
    for line in br.lines() {
        let l = line?;
        if l.trim().is_empty() {
            continue;
        }
        let parts: Vec<&str> = l.split('\t').collect();
        if parts.len() < 5 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "malformed .fai line (expected 5 columns)",
            ));
        }
        entries.push(FaiEntry {
            name: parts[0].to_string(),
            length: parts[1]
                .parse()
                .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "bad fai length"))?,
            offset: parts[2]
                .parse()
                .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "bad fai offset"))?,
            linebases: parts[3]
                .parse()
                .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "bad fai linebases"))?,
            linewidth: parts[4]
                .parse()
                .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "bad fai linewidth"))?,
        });
    }
    Ok(entries)
}

/// Extracts a 0-based half-open slice `[beg, end)` from an indexed FASTA in O(1) seek time.
pub fn fetch_fasta_slice(
    file: &mut File,
    entry: &FaiEntry,
    beg: u64,
    end: u64,
) -> io::Result<Vec<u8>> {
    if beg >= end || beg >= entry.length || entry.linebases == 0 {
        return Ok(Vec::new());
    }
    if entry.linewidth < entry.linebases {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "invalid .fai entry for '{}': linewidth ({}) < linebases ({})",
                entry.name, entry.linewidth, entry.linebases
            ),
        ));
    }
    let end = end.min(entry.length);
    let want = (end - beg) as usize;
    let start_line = beg / entry.linebases;
    let start_col = beg % entry.linebases;
    let end_last = end - 1;
    let end_line = end_last / entry.linebases;
    let end_col = end_last % entry.linebases;

    let byte_start = entry.offset + start_line * entry.linewidth + start_col;
    let byte_end = entry.offset + end_line * entry.linewidth + end_col + 1;
    let raw_len = (byte_end - byte_start) as usize;

    file.seek(SeekFrom::Start(byte_start))?;
    let mut raw = vec![0u8; raw_len];
    file.read_exact(&mut raw)?;

    let mut seq = Vec::with_capacity(want);
    for b in raw {
        if b != b'\n' && b != b'\r' {
            seq.push(b);
        }
    }
    if seq.len() != want {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "FASTA fetch length mismatch for '{}': expected {} bases, got {}",
                entry.name,
                want,
                seq.len()
            ),
        ));
    }
    Ok(seq)
}

#[inline]
pub fn complement_base(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'T' => b'A',
        b'C' => b'G',
        b'G' => b'C',
        b'a' => b't',
        b't' => b'a',
        b'c' => b'g',
        b'g' => b'c',
        b'M' => b'K',
        b'K' => b'M',
        b'R' => b'Y',
        b'Y' => b'R',
        b'W' => b'W',
        b'S' => b'S',
        b'B' => b'V',
        b'V' => b'B',
        b'H' => b'D',
        b'D' => b'H',
        b'm' => b'k',
        b'k' => b'm',
        b'r' => b'y',
        b'y' => b'r',
        b'w' => b'w',
        b's' => b's',
        b'b' => b'v',
        b'v' => b'b',
        b'h' => b'd',
        b'd' => b'h',
        other => other,
    }
}

pub fn reverse_complement_in_place(seq: &mut [u8]) {
    seq.reverse();
    for b in seq.iter_mut() {
        *b = complement_base(*b);
    }
}

pub fn run_faidx_cli(args: &[String]) -> io::Result<()> {
    let mut fasta: Option<String> = None;
    let mut fai_override: Option<String> = None;
    let mut output: Option<String> = None;
    let mut line_len: usize = 60;
    let mut revcomp = false;
    let mut regions: Vec<String> = Vec::new();

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-o" | "--output" => {
                i += 1;
                output = Some(
                    args.get(i)
                        .ok_or_else(|| {
                            io::Error::new(io::ErrorKind::InvalidInput, "-o requires arg")
                        })?
                        .clone(),
                );
            }
            "-n" | "--length" => {
                i += 1;
                line_len = args
                    .get(i)
                    .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-n requires arg"))?
                    .parse()
                    .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "invalid -n"))?;
            }
            "-i" | "--reverse-complement" => revcomp = true,
            "--fai-idx" => {
                i += 1;
                fai_override = Some(
                    args.get(i)
                        .ok_or_else(|| {
                            io::Error::new(io::ErrorKind::InvalidInput, "--fai-idx requires arg")
                        })?
                        .clone(),
                );
            }
            s if s.starts_with('-') && s.len() > 1 => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("unrecognized faidx option '{}'", s),
                ));
            }
            s => {
                if fasta.is_none() {
                    fasta = Some(s.to_string());
                } else {
                    regions.push(s.to_string());
                }
            }
        }
        i += 1;
    }

    let fasta_str = fasta.ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            "faidx requires a FASTA path: samtools-rs faidx <ref.fa> [region ...]",
        )
    })?;
    let fasta_path = Path::new(&fasta_str);
    let fai_path = match fai_override {
        Some(p) => PathBuf::from(p),
        None => {
            let mut s = fasta_path.as_os_str().to_os_string();
            s.push(".fai");
            PathBuf::from(s)
        }
    };

    if regions.is_empty() {
        build_fai(fasta_path, &fai_path)?;
        return Ok(());
    }

    let entries = if fai_path.exists() {
        load_fai(&fai_path)?
    } else {
        build_fai(fasta_path, &fai_path)?
    };
    let map: HashMap<String, &FaiEntry> = entries.iter().map(|e| (e.name.clone(), e)).collect();

    let mut file = File::open(fasta_path)?;
    let raw_w: Box<dyn Write> = match output.as_deref() {
        None | Some("-") => Box::new(io::stdout()),
        Some(p) => Box::new(File::create(p)?),
    };
    let mut w = BufWriter::with_capacity(256 * 1024, raw_w);

    for reg in &regions {
        let (rname, beg_opt, end_opt) = parse_faidx_region(reg, |name| map.contains_key(name))?;
        let entry = map.get(&rname).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("sequence '{}' not found in .fai", rname),
            )
        })?;
        let beg = beg_opt.unwrap_or(0);
        let end = end_opt.unwrap_or(entry.length);
        let mut seq = fetch_fasta_slice(&mut file, entry, beg, end)?;
        if revcomp {
            reverse_complement_in_place(&mut seq);
        }

        if revcomp {
            writeln!(w, ">{}/rc", reg)?;
        } else {
            writeln!(w, ">{}", reg)?;
        }
        if line_len == 0 {
            w.write_all(&seq)?;
            w.write_all(b"\n")?;
        } else {
            for chunk in seq.chunks(line_len) {
                w.write_all(chunk)?;
                w.write_all(b"\n")?;
            }
        }
    }
    w.flush()
}
