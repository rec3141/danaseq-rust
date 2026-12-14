//! `bedtools-rs sort`: stable sweep-ready coordinate sort `(chrom, start, end)`.

use std::io::{self, Write};

use crate::io_util::open_output;
use crate::record::{load_feature_table, ChromTable};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum SortMode {
    ChromStartEnd,
    SizeAsc,
    SizeDesc,
    ChromThenSizeAsc,
    ChromThenSizeDesc,
}

pub fn run(args: &[String]) -> io::Result<()> {
    let mut input: Option<String> = None;
    let mut genome: Option<String> = None;
    let mut mode = SortMode::ChromStartEnd;
    let mut reverse = false;
    let mut header = false;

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
            "-g" | "-faidx" => {
                i += 1;
                genome = Some(
                    args.get(i)
                        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "-g requires path"))?
                        .clone(),
                );
            }
            "-sizeA" => mode = SortMode::SizeAsc,
            "-sizeD" => mode = SortMode::SizeDesc,
            "-chrThenSizeA" => mode = SortMode::ChromThenSizeAsc,
            "-chrThenSizeD" => mode = SortMode::ChromThenSizeDesc,
            "-reverse" => reverse = true,
            "-header" => header = true,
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
                    format!("sort: unrecognized option '{other}'"),
                ));
            }
        }
        i += 1;
    }

    let in_path = input.unwrap_or_else(|| "-".to_owned());
    let mut chroms = ChromTable::new();
    let genome_count = if let Some(ref g) = genome {
        let ord = chroms.load_genome_file(g)?;
        Some(ord.len() as u32)
    } else {
        None
    };

    let table = load_feature_table(&in_path, &mut chroms, header)?;

    // Build chromosome rank lookup: genome order when `-g` is supplied, lexicographic otherwise.
    let n_chroms = chroms.len();
    let mut chrom_rank = vec![0u32; n_chroms];
    if let Some(g_len) = genome_count {
        let mut extra: Vec<usize> = Vec::new();
        for cid in 0..n_chroms {
            if (cid as u32) < g_len {
                chrom_rank[cid] = cid as u32;
            } else {
                extra.push(cid);
            }
        }
        extra.sort_by(|&a, &b| chroms.names[a].cmp(&chroms.names[b]));
        for (offset, cid) in extra.into_iter().enumerate() {
            chrom_rank[cid] = g_len + offset as u32;
        }
    } else {
        let mut order: Vec<usize> = (0..n_chroms).collect();
        order.sort_by(|&a, &b| chroms.names[a].cmp(&chroms.names[b]));
        for (rank, cid) in order.into_iter().enumerate() {
            chrom_rank[cid] = rank as u32;
        }
    }

    let mut indices: Vec<usize> = (0..table.records.len()).collect();
    indices.sort_by(|&ia, &ib| {
        let a = &table.records[ia];
        let b = &table.records[ib];
        let len_a = a.end.saturating_sub(a.start);
        let len_b = b.end.saturating_sub(b.start);
        let ord = match mode {
            SortMode::ChromStartEnd => chrom_rank[a.chrom_id as usize]
                .cmp(&chrom_rank[b.chrom_id as usize])
                .then_with(|| a.start.cmp(&b.start))
                .then_with(|| a.end.cmp(&b.end)),
            SortMode::SizeAsc => len_a.cmp(&len_b),
            SortMode::SizeDesc => len_b.cmp(&len_a),
            SortMode::ChromThenSizeAsc => chrom_rank[a.chrom_id as usize]
                .cmp(&chrom_rank[b.chrom_id as usize])
                .then_with(|| len_a.cmp(&len_b)),
            SortMode::ChromThenSizeDesc => chrom_rank[a.chrom_id as usize]
                .cmp(&chrom_rank[b.chrom_id as usize])
                .then_with(|| len_b.cmp(&len_a)),
        };
        if reverse {
            ord.reverse()
        } else {
            ord
        }
    });

    let mut out = open_output(None)?;
    if header {
        for h in &table.headers {
            out.write_all(h)?;
            out.write_all(b"\n")?;
        }
    }
    for idx in indices {
        out.write_all(table.line_bytes(&table.records[idx]))?;
        out.write_all(b"\n")?;
    }
    out.flush()
}

fn print_help() {
    eprintln!(
        "Usage: bedtools-rs sort [OPTIONS] -i <bed|gff|vcf>\n\
         Options:\n\
         \t-i <file>       Input BED/GFF/VCF file (default: stdin)\n\
         \t-g <genome>     Chromosome sort order from genome/.fai file\n\
         \t-faidx <fai>    Alias for -g\n\
         \t-sizeA / -sizeD Sort by feature size ascending / descending\n\
         \t-chrThenSizeA   Sort by chrom then size ascending\n\
         \t-chrThenSizeD   Sort by chrom then size descending\n\
         \t-reverse        Reverse sort order\n\
         \t-header         Preserve header lines"
    );
}
