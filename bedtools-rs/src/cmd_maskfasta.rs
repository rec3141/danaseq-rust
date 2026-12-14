//! `bedtools-rs maskfasta`: streaming soft (lowercase) or hard (`N`/`-mc`) FASTA masking.

use std::collections::HashMap;
use std::io::{self, BufRead, Write};

use crate::io_util::{open_input, open_output};
use crate::record::{effective_span, stream_feature_file};

pub fn run(args: &[String]) -> io::Result<()> {
    let mut fi_path: Option<String> = None;
    let mut bed_path: Option<String> = None;
    let mut fo_path: Option<String> = None;
    let mut soft = false;
    let mut mask_char: u8 = b'N';
    let mut full_header = false;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-fi" => {
                i += 1;
                fi_path = Some(
                    args.get(i)
                        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-fi requires path"))?
                        .clone(),
                );
            }
            "-bed" => {
                i += 1;
                bed_path = Some(
                    args.get(i)
                        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-bed requires path"))?
                        .clone(),
                );
            }
            "-fo" => {
                i += 1;
                fo_path = Some(
                    args.get(i)
                        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-fo requires path"))?
                        .clone(),
                );
            }
            "-soft" => soft = true,
            "-mc" => {
                i += 1;
                let s = args
                    .get(i)
                    .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-mc requires char"))?;
                let bytes = s.as_bytes();
                if bytes.len() != 1 {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!("maskfasta: -mc expects single ASCII character, got '{s}'"),
                    ));
                }
                mask_char = bytes[0];
            }
            "-fullHeader" => full_header = true,
            "--threads" => {
                i += 1;
            }
            "-h" | "--help" => {
                print_help();
                return Ok(());
            }
            other => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("maskfasta: unrecognized option '{other}'"),
                ));
            }
        }
        i += 1;
    }

    let fasta_file = fi_path.ok_or_else(|| {
        io::Error::new(io::ErrorKind::InvalidInput, "maskfasta: -fi <fasta> is required")
    })?;
    let bed_file = bed_path.ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            "maskfasta: -bed <bed|gff|vcf> is required",
        )
    })?;

    // Group and merge mask intervals per chromosome.
    let mut raw_masks: HashMap<String, Vec<(u64, u64)>> = HashMap::new();
    stream_feature_file(&bed_file, None, |_fmt, _line, chrom, start, end, _strand| {
        let (es, ee) = effective_span(start, end);
        if es < ee {
            raw_masks
                .entry(chrom.to_owned())
                .or_default()
                .push((es, ee));
        }
        Ok(())
    })?;

    for ivs in raw_masks.values_mut() {
        ivs.sort_unstable_by_key(|&(s, e)| (s, e));
        let mut write_idx = 0usize;
        for read_idx in 1..ivs.len() {
            if ivs[read_idx].0 <= ivs[write_idx].1 {
                if ivs[read_idx].1 > ivs[write_idx].1 {
                    ivs[write_idx].1 = ivs[read_idx].1;
                }
            } else {
                write_idx += 1;
                ivs[write_idx] = ivs[read_idx];
            }
        }
        if !ivs.is_empty() {
            ivs.truncate(write_idx + 1);
        }
    }

    let mut reader = open_input(&fasta_file)?;
    let mut out = open_output(fo_path.as_deref())?;
    let mut buf = Vec::with_capacity(1024);

    let mut cur_intervals: Option<&[(u64, u64)]> = None;
    let mut iv_idx = 0usize;
    let mut seq_pos = 0u64;

    loop {
        buf.clear();
        let n = reader.read_until(b'\n', &mut buf)?;
        if n == 0 {
            break;
        }
        if buf[0] == b'>' {
            let hdr = &buf[1..];
            let mut full_end = hdr.len();
            while full_end > 0 && (hdr[full_end - 1] == b'\n' || hdr[full_end - 1] == b'\r') {
                full_end -= 1;
            }
            let end_idx = hdr[..full_end]
                .iter()
                .position(|&b| b == b' ' || b == b'\t')
                .unwrap_or(full_end);
            let name = std::str::from_utf8(&hdr[..end_idx]).unwrap_or("");
            let full_name = std::str::from_utf8(&hdr[..full_end]).unwrap_or("");
            cur_intervals = if full_header {
                raw_masks
                    .get(full_name)
                    .or_else(|| raw_masks.get(name))
                    .map(|v| v.as_slice())
            } else {
                raw_masks.get(name).map(|v| v.as_slice())
            };
            iv_idx = 0;
            seq_pos = 0;
            if full_header {
                out.write_all(&buf)?;
            } else {
                out.write_all(b">")?;
                out.write_all(&hdr[..end_idx])?;
                out.write_all(b"\n")?;
            }
            continue;
        }

        let mut base_len = n;
        while base_len > 0 && (buf[base_len - 1] == b'\n' || buf[base_len - 1] == b'\r') {
            base_len -= 1;
        }
        if base_len == 0 {
            out.write_all(&buf)?;
            continue;
        }

        let line_start = seq_pos;
        let line_end = seq_pos + base_len as u64;
        seq_pos = line_end;

        if let Some(ivs) = cur_intervals {
            while iv_idx < ivs.len() && ivs[iv_idx].1 <= line_start {
                iv_idx += 1;
            }
            let mut k = iv_idx;
            while k < ivs.len() && ivs[k].0 < line_end {
                let ms = (ivs[k].0.max(line_start) - line_start) as usize;
                let me = (ivs[k].1.min(line_end) - line_start) as usize;
                if soft {
                    for b in &mut buf[ms..me] {
                        *b = b.to_ascii_lowercase();
                    }
                } else {
                    for b in &mut buf[ms..me] {
                        *b = mask_char;
                    }
                }
                if ivs[k].1 <= line_end {
                    k += 1;
                } else {
                    break;
                }
            }
        }
        out.write_all(&buf)?;
    }

    out.flush()
}

fn print_help() {
    eprintln!(
        "Usage: bedtools-rs maskfasta [OPTIONS] -fi <fasta> -bed <bed|gff|vcf> [-fo <out.fa>]\n\
         Options:\n\
         \t-fi <fasta>   Input FASTA file\n\
         \t-bed <file>   Input BED/GFF/VCF mask intervals\n\
         \t-fo <file>    Output masked FASTA (default: stdout)\n\
         \t-soft         Soft-mask (lowercase) instead of hard-masking\n\
         \t-mc <char>    Hard-mask replacement character (default: 'N')"
    );
}
