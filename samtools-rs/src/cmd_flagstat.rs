use std::io::{self, Write};

use crate::bam::{
    BamRecordRef, BAM_FDUP, BAM_FMUNMAP, BAM_FPAIRED, BAM_FPROPER_PAIR, BAM_FQCFAIL, BAM_FREAD1,
    BAM_FREAD2, BAM_FSECONDARY, BAM_FSUPPLEMENTARY, BAM_FUNMAP,
};
use crate::sam::AlignmentReader;

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct FlagstatCounts {
    pub n_reads: u64,
    pub n_primary: u64,
    pub n_secondary: u64,
    pub n_supp: u64,
    pub n_dup: u64,
    pub n_primary_dup: u64,
    pub n_mapped: u64,
    pub n_primary_mapped: u64,
    pub n_pair_all: u64,
    pub n_read1: u64,
    pub n_read2: u64,
    pub n_pair_good: u64,
    pub n_pair_map: u64,
    pub n_sgltn: u64,
    pub n_diffchr: u64,
    pub n_diffhigh: u64,
}

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct FlagstatReport {
    pub pass: FlagstatCounts,
    pub fail: FlagstatCounts,
}

impl FlagstatReport {
    #[inline]
    pub fn update(&mut self, rec: BamRecordRef<'_>) {
        let flag = rec.flag();
        let s = if (flag & BAM_FQCFAIL) != 0 {
            &mut self.fail
        } else {
            &mut self.pass
        };
        s.n_reads += 1;
        if (flag & BAM_FSECONDARY) != 0 {
            s.n_secondary += 1;
        } else if (flag & BAM_FSUPPLEMENTARY) != 0 {
            s.n_supp += 1;
        } else {
            s.n_primary += 1;
            if (flag & BAM_FPAIRED) != 0 {
                s.n_pair_all += 1;
                if (flag & BAM_FPROPER_PAIR) != 0 && (flag & BAM_FUNMAP) == 0 {
                    s.n_pair_good += 1;
                }
                if (flag & BAM_FREAD1) != 0 {
                    s.n_read1 += 1;
                }
                if (flag & BAM_FREAD2) != 0 {
                    s.n_read2 += 1;
                }
                if (flag & BAM_FUNMAP) == 0 && (flag & BAM_FMUNMAP) != 0 {
                    s.n_sgltn += 1;
                }
                if (flag & BAM_FUNMAP) == 0 && (flag & BAM_FMUNMAP) == 0 {
                    s.n_pair_map += 1;
                    if rec.next_ref_id() != rec.ref_id() {
                        s.n_diffchr += 1;
                        if rec.mapq() >= 5 {
                            s.n_diffhigh += 1;
                        }
                    }
                }
            }
            if (flag & BAM_FUNMAP) == 0 {
                s.n_primary_mapped += 1;
            }
            if (flag & BAM_FDUP) != 0 {
                s.n_primary_dup += 1;
            }
        }
        if (flag & BAM_FUNMAP) == 0 {
            s.n_mapped += 1;
        }
        if (flag & BAM_FDUP) != 0 {
            s.n_dup += 1;
        }
    }

    pub fn format_text(&self) -> String {
        let p = &self.pass;
        let f = &self.fail;
        let mut out = String::with_capacity(1024);
        use std::fmt::Write;
        let _ = writeln!(
            out,
            "{} + {} in total (QC-passed reads + QC-failed reads)",
            p.n_reads, f.n_reads
        );
        let _ = writeln!(out, "{} + {} primary", p.n_primary, f.n_primary);
        let _ = writeln!(out, "{} + {} secondary", p.n_secondary, f.n_secondary);
        let _ = writeln!(out, "{} + {} supplementary", p.n_supp, f.n_supp);
        let _ = writeln!(out, "{} + {} duplicates", p.n_dup, f.n_dup);
        let _ = writeln!(
            out,
            "{} + {} primary duplicates",
            p.n_primary_dup, f.n_primary_dup
        );
        let _ = writeln!(
            out,
            "{} + {} mapped ({} : {})",
            p.n_mapped,
            f.n_mapped,
            fmt_pct(p.n_mapped, p.n_reads),
            fmt_pct(f.n_mapped, f.n_reads)
        );
        let _ = writeln!(
            out,
            "{} + {} primary mapped ({} : {})",
            p.n_primary_mapped,
            f.n_primary_mapped,
            fmt_pct(p.n_primary_mapped, p.n_primary),
            fmt_pct(f.n_primary_mapped, f.n_primary)
        );
        let _ = writeln!(
            out,
            "{} + {} paired in sequencing",
            p.n_pair_all, f.n_pair_all
        );
        let _ = writeln!(out, "{} + {} read1", p.n_read1, f.n_read1);
        let _ = writeln!(out, "{} + {} read2", p.n_read2, f.n_read2);
        let _ = writeln!(
            out,
            "{} + {} properly paired ({} : {})",
            p.n_pair_good,
            f.n_pair_good,
            fmt_pct(p.n_pair_good, p.n_pair_all),
            fmt_pct(f.n_pair_good, f.n_pair_all)
        );
        let _ = writeln!(
            out,
            "{} + {} with itself and mate mapped",
            p.n_pair_map, f.n_pair_map
        );
        let _ = writeln!(
            out,
            "{} + {} singletons ({} : {})",
            p.n_sgltn,
            f.n_sgltn,
            fmt_pct(p.n_sgltn, p.n_pair_all),
            fmt_pct(f.n_sgltn, f.n_pair_all)
        );
        let _ = writeln!(
            out,
            "{} + {} with mate mapped to a different chr",
            p.n_diffchr, f.n_diffchr
        );
        let _ = writeln!(
            out,
            "{} + {} with mate mapped to a different chr (mapQ>=5)",
            p.n_diffhigh, f.n_diffhigh
        );
        out
    }
}

fn fmt_pct(num: u64, denom: u64) -> String {
    if denom == 0 {
        "N/A".to_string()
    } else {
        format!("{:.2}%", (num as f64) * 100.0 / (denom as f64))
    }
}

pub fn compute_flagstat(input: Option<&str>, threads: usize) -> io::Result<FlagstatReport> {
    let mut reader = AlignmentReader::open_skip_bam_header(input, threads, None)?;
    let mut report = FlagstatReport::default();
    while let Some(rec) = reader.next_record()? {
        report.update(rec);
    }
    Ok(report)
}

pub fn run_flagstat_cli(args: &[String]) -> io::Result<()> {
    let mut input: Option<String> = None;
    let mut threads: usize = 1;
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-@" | "--threads" => {
                i += 1;
                threads = args
                    .get(i)
                    .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-@ requires arg"))?
                    .parse::<usize>()
                    .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "invalid -@"))?
                    .saturating_add(1);
            }
            s if s.starts_with("-@") => {
                threads = s[2..]
                    .parse::<usize>()
                    .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "invalid -@"))?
                    .saturating_add(1);
            }
            "-O" => {
                i += 1; // accept default format flag cleanly
            }
            s if s.starts_with('-') && s.len() > 1 => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("unrecognized flagstat option '{}'", s),
                ));
            }
            s => input = Some(s.to_string()),
        }
        i += 1;
    }
    let report = compute_flagstat(input.as_deref(), threads)?;
    let mut stdout = io::stdout().lock();
    stdout.write_all(report.format_text().as_bytes())?;
    stdout.flush()
}
