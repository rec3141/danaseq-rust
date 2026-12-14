pub mod bai;
pub mod bam;
pub mod bgzf;
pub mod cmd_coverage;
pub mod cmd_faidx;
pub mod cmd_fastq;
pub mod cmd_flagstat;
pub mod cmd_quickcheck;
pub mod cmd_sort;
pub mod cmd_view;
pub mod sam;

use std::io;

/// Parses a SAM flag bitmask given as decimal, `0x` hex, or comma-separated symbolic names.
pub fn parse_flag_spec(s: &str) -> io::Result<u16> {
    let trimmed = s.trim();
    if trimmed.is_empty() {
        return Ok(0);
    }
    if let Some(hex) = trimmed.strip_prefix("0x").or_else(|| trimmed.strip_prefix("0X")) {
        return u16::from_str_radix(hex, 16)
            .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, format!("invalid flag '{}'", s)));
    }
    if let Ok(v) = trimmed.parse::<u16>() {
        return Ok(v);
    }
    let mut mask = 0u16;
    for tok in trimmed.split(',') {
        let name = tok.trim().to_ascii_uppercase();
        if name.is_empty() {
            continue;
        }
        let bit = match name.as_str() {
            "PAIRED" => 0x1,
            "PROPER_PAIR" => 0x2,
            "UNMAP" => 0x4,
            "MUNMAP" => 0x8,
            "REVERSE" => 0x10,
            "MREVERSE" => 0x20,
            "READ1" => 0x40,
            "READ2" => 0x80,
            "SECONDARY" => 0x100,
            "QCFAIL" => 0x200,
            "DUP" => 0x400,
            "SUPPLEMENTARY" => 0x800,
            _ => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("unknown SAM flag name '{}'", tok),
                ))
            }
        };
        mask |= bit;
    }
    Ok(mask)
}

/// Parses a region string `rname`, `rname:start`, or `rname:start-end` (1-based inclusive)
/// into `(rname, beg_0based, end_0based_excl)` using optional contig length.
/// `rname:start` spans from `start` through the end of the contig (`end = None`).
pub fn parse_region(reg: &str) -> io::Result<(String, Option<i32>, Option<i32>)> {
    if let Some(colon) = reg.rfind(':') {
        let rname = &reg[..colon];
        let coords = &reg[colon + 1..];
        if coords.is_empty() {
            return Ok((rname.to_string(), None, None));
        }
        if let Some(dash) = coords.find('-') {
            let s_str = coords[..dash].replace(',', "");
            let e_str = coords[dash + 1..].replace(',', "");
            let start = if s_str.is_empty() {
                1i32
            } else {
                s_str.parse::<i32>().map_err(|_| {
                    io::Error::new(io::ErrorKind::InvalidInput, format!("invalid region '{}'", reg))
                })?
            };
            let end = if e_str.is_empty() {
                None
            } else {
                Some(e_str.parse::<i32>().map_err(|_| {
                    io::Error::new(io::ErrorKind::InvalidInput, format!("invalid region '{}'", reg))
                })?)
            };
            Ok((rname.to_string(), Some((start - 1).max(0)), end))
        } else {
            let s_str = coords.replace(',', "");
            let pos = s_str.parse::<i32>().map_err(|_| {
                io::Error::new(io::ErrorKind::InvalidInput, format!("invalid region '{}'", reg))
            })?;
            let beg = (pos - 1).max(0);
            Ok((rname.to_string(), Some(beg), None))
        }
    } else {
        Ok((reg.to_string(), None, None))
    }
}

/// Parses a region string against a contig table so exact contig names containing `:` resolve
/// to the entire contig before splitting on the last colon.
pub fn parse_region_with_lookup<F>(
    reg: &str,
    has_contig: F,
) -> io::Result<(String, Option<i32>, Option<i32>)>
where
    F: Fn(&str) -> bool,
{
    if has_contig(reg) {
        return Ok((reg.to_string(), None, None));
    }
    parse_region(reg)
}

/// Formats a floating-point value matching C `printf("%.*g", precision, val)` (used by `samtools coverage`).
pub fn format_c_g(val: f64, precision: usize) -> String {
    if val == 0.0 {
        return "0".to_string();
    }
    if val.is_nan() {
        return "nan".to_string();
    }
    if val.is_infinite() {
        return if val.is_sign_negative() {
            "-inf".to_string()
        } else {
            "inf".to_string()
        };
    }
    let prec = precision.max(1);
    let neg = val.is_sign_negative();
    let abs = val.abs();
    // Determine decimal exponent after rounding to `prec` significant digits.
    let exp_str = format!("{:.*e}", prec - 1, abs);
    let (mantissa_str, exp_part) = exp_str.split_once('e').unwrap();
    let exp: i32 = exp_part.parse().unwrap();

    if exp < -4 || exp >= prec as i32 {
        // Scientific notation: strip trailing fractional zeros.
        let trimmed = trim_trailing_zeros(mantissa_str);
        let sign = if neg { "-" } else { "" };
        let exp_sign = if exp < 0 { '-' } else { '+' };
        format!("{}{}e{}{:02}", sign, trimmed, exp_sign, exp.unsigned_abs())
    } else {
        // Fixed notation with `(prec - 1 - exp)` decimal places.
        let frac_digits = (prec as i32 - 1 - exp).max(0) as usize;
        let fixed = format!("{:.*}", frac_digits, abs);
        let trimmed = trim_trailing_zeros(&fixed);
        if neg {
            format!("-{}", trimmed)
        } else {
            trimmed
        }
    }
}

fn trim_trailing_zeros(s: &str) -> String {
    if !s.contains('.') {
        return s.to_string();
    }
    let trimmed = s.trim_end_matches('0').trim_end_matches('.');
    trimmed.to_string()
}

/// Parses a memory budget string like `768M`, `2G`, `512K`, or plain integer MB (e.g. `256` -> 256 MiB if `default_mb`, or bytes if suffix present).
pub fn parse_mem_bytes(s: &str) -> io::Result<usize> {
    let trimmed = s.trim();
    if trimmed.is_empty() {
        return Err(io::Error::new(io::ErrorKind::InvalidInput, "empty memory value"));
    }
    let (num_str, mult): (&str, usize) = if let Some(p) = trimmed.strip_suffix(['G', 'g']) {
        (p, 1024 * 1024 * 1024)
    } else if let Some(p) = trimmed.strip_suffix(['M', 'm']) {
        (p, 1024 * 1024)
    } else if let Some(p) = trimmed.strip_suffix(['K', 'k']) {
        (p, 1024)
    } else {
        // Plain number without suffix: treat <= 65536 as MiB (matches `-m <mem_mb>`), larger as bytes.
        let v: usize = trimmed.parse().map_err(|_| {
            io::Error::new(io::ErrorKind::InvalidInput, format!("invalid memory '{}'", s))
        })?;
        if v <= 65536 {
            return Ok(v.saturating_mul(1024 * 1024));
        }
        return Ok(v);
    };
    let v: usize = num_str.parse().map_err(|_| {
        io::Error::new(io::ErrorKind::InvalidInput, format!("invalid memory '{}'", s))
    })?;
    Ok(v.saturating_mul(mult))
}
