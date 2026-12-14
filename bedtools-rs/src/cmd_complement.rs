//! `bedtools-rs complement`: exact intergenic/uncovered interval generator.

use std::io::{self, Write};

use crate::io_util::open_output;
use crate::record::{stream_feature_file, ChromTable};

pub fn run(args: &[String]) -> io::Result<()> {
    let mut input: Option<String> = None;
    let mut genome: Option<String> = None;
    let mut limit_to_present = false;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-i" => {
                i += 1;
                input = Some(
                    args.get(i)
                        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-i requires path"))?
                        .clone(),
                );
            }
            "-g" => {
                i += 1;
                genome = Some(
                    args.get(i)
                        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-g requires path"))?
                        .clone(),
                );
            }
            "-L" => limit_to_present = true,
            "-h" | "--help" => {
                print_help();
                return Ok(());
            }
            "--threads" => {
                i += 1;
            }
            s if !s.starts_with('-') && input.is_none() => {
                input = Some(s.to_owned());
            }
            other => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("complement: unrecognized option '{other}'"),
                ));
            }
        }
        i += 1;
    }

    let genome_path = genome.ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            "complement: -g <genome.fai> is required",
        )
    })?;
    let in_path = input.unwrap_or_else(|| "-".to_owned());

    let mut chroms = ChromTable::new();
    let genome_order = chroms.load_genome_file(&genome_path)?;
    let mut per_chrom: Vec<Vec<(u64, u64)>> = (0..genome_order.len()).map(|_| Vec::new()).collect();

    stream_feature_file(&in_path, None, |_fmt, _line, chrom, start, end, _strand| {
        if let Some(cid) = chroms.get_id(chrom) {
            let idx = cid as usize;
            if idx < per_chrom.len() && start < end {
                per_chrom[idx].push((start, end));
            }
        }
        Ok(())
    })?;

    let mut out = open_output(None)?;
    for &(cid, chrom_len) in &genome_order {
        let ivs = &mut per_chrom[cid as usize];
        if ivs.is_empty() {
            if !limit_to_present && chrom_len > 0 {
                writeln!(out, "{}\t0\t{chrom_len}", chroms.name(cid))?;
            }
            continue;
        }
        if !ivs.windows(2).all(|w| w[0].0 <= w[1].0) {
            ivs.sort_unstable_by_key(|&(s, e)| (s, e));
        }
        let cname = chroms.name(cid);
        let mut cursor = 0u64;
        for &(s, e) in ivs.iter() {
            let cs = s.min(chrom_len);
            let ce = e.min(chrom_len);
            if cs > cursor {
                writeln!(out, "{cname}\t{cursor}\t{cs}")?;
            }
            if ce > cursor {
                cursor = ce;
            }
            if cursor >= chrom_len {
                break;
            }
        }
        if cursor < chrom_len {
            writeln!(out, "{cname}\t{cursor}\t{chrom_len}")?;
        }
    }
    out.flush()
}

fn print_help() {
    eprintln!(
        "Usage: bedtools-rs complement [OPTIONS] -i <bed|gff|vcf> -g <genome.fai>\n\
         Options:\n\
         \t-i <file>   Input BED/GFF/VCF file (default: stdin)\n\
         \t-g <file>   Genome/.fai file defining chromosome lengths\n\
         \t-L          Limit output to chromosomes present in input"
    );
}
