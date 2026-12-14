//! Concatenate sequences sharing the same ID across multiple files (`concat`).

use std::collections::HashMap;
use std::io;

use crate::fastx::{write_record, FastxReader, Record};
use crate::io_util::{AutoReader, AutoWriter};

#[derive(Clone, Debug)]
pub struct ConcatArgs {
    pub files: Vec<String>,
    pub out_file: String,
    pub full: bool,
    pub separator: String,
    pub line_width: usize,
}

impl Default for ConcatArgs {
    fn default() -> Self {
        Self {
            files: Vec::new(),
            out_file: "-".to_string(),
            full: false,
            separator: "|".to_string(),
            line_width: 60,
        }
    }
}

#[derive(Clone)]
struct Entry {
    desc: Vec<u8>,
    seq: Vec<u8>,
    qual: Vec<u8>,
    is_fastq: bool,
}

pub fn run_concat(args: &ConcatArgs) -> io::Result<()> {
    if args.files.len() < 2 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "concat requires at least two input files",
        ));
    }

    let n_files = args.files.len();
    let mut id_order: Vec<Vec<u8>> = Vec::new();
    let mut id_seen: HashMap<Vec<u8>, usize> = HashMap::new();
    let mut per_file: Vec<HashMap<Vec<u8>, Vec<Entry>>> =
        (0..n_files).map(|_| HashMap::new()).collect();

    let mut rec = Record::default();
    for (file_idx, path) in args.files.iter().enumerate() {
        let mut fx = FastxReader::new(AutoReader::open(path)?);
        while fx.next_record(&mut rec)? {
            let id = rec.id().to_vec();
            if !id_seen.contains_key(&id) {
                id_seen.insert(id.clone(), id_order.len());
                id_order.push(id.clone());
            }
            per_file[file_idx].entry(id).or_default().push(Entry {
                desc: rec.desc().to_vec(),
                seq: rec.seq.clone(),
                qual: rec.qual.clone(),
                is_fastq: rec.is_fastq,
            });
        }
    }

    let mut out = AutoWriter::create(&args.out_file)?;
    let sep = args.separator.as_bytes();

    for id in &id_order {
        let mut slots: Vec<Vec<Entry>> = Vec::with_capacity(n_files);
        let mut present_in_all = true;
        for f in 0..n_files {
            if let Some(v) = per_file[f].get(id) {
                slots.push(v.clone());
            } else {
                present_in_all = false;
                if args.full {
                    slots.push(vec![Entry {
                        desc: Vec::new(),
                        seq: Vec::new(),
                        qual: Vec::new(),
                        is_fastq: false,
                    }]);
                } else {
                    break;
                }
            }
        }
        if !present_in_all && !args.full {
            continue;
        }

        // Cartesian product across files when an ID occurs multiple times in a file.
        let mut combos: Vec<Record> = vec![Record {
            header: id.clone(),
            seq: Vec::new(),
            qual: Vec::new(),
            is_fastq: false,
        }];
        let mut combo_descs: Vec<Vec<Vec<u8>>> = vec![Vec::new()];

        for slot in &slots {
            let mut next_combos = Vec::with_capacity(combos.len() * slot.len());
            let mut next_descs = Vec::with_capacity(combos.len() * slot.len());
            for (base, base_descs) in combos.iter().zip(combo_descs.iter()) {
                for entry in slot {
                    let mut nr = base.clone();
                    nr.seq.extend_from_slice(&entry.seq);
                    if entry.is_fastq {
                        nr.is_fastq = true;
                        nr.qual.extend_from_slice(&entry.qual);
                    }
                    let mut nd = base_descs.clone();
                    if !entry.desc.is_empty() {
                        nd.push(entry.desc.clone());
                    }
                    next_combos.push(nr);
                    next_descs.push(nd);
                }
            }
            combos = next_combos;
            combo_descs = next_descs;
        }

        for (mut r, descs) in combos.into_iter().zip(combo_descs.into_iter()) {
            if !descs.is_empty() {
                r.header.push(b' ');
                for (i, d) in descs.iter().enumerate() {
                    if i > 0 {
                        r.header.extend_from_slice(sep);
                    }
                    r.header.extend_from_slice(d);
                }
            }
            // Only emit FASTQ if quality length matches full concatenated sequence length.
            if r.is_fastq && r.qual.len() != r.seq.len() {
                r.is_fastq = false;
                r.qual.clear();
            }
            write_record(&mut out, &r, args.line_width)?;
        }
    }

    out.finish()
}
