//! Streaming exact sequence or ID/name deduplication using 128-bit hashing (`rmdup`).

use std::collections::HashMap;
use std::io::{self, Write};

use crate::fastx::{write_record, FastxReader, Record};
use crate::io_util::{AutoReader, AutoWriter};
use crate::seq_ops::{hash128_bytes, hash128_canonical, Hash128};

#[derive(Clone, Debug)]
pub struct RmdupArgs {
    pub files: Vec<String>,
    pub out_file: String,
    pub by_seq: bool,
    pub by_name: bool,
    pub only_positive_strand: bool,
    pub ignore_case: bool,
    pub dup_num_file: Option<String>,
    pub dup_seqs_file: Option<String>,
    pub line_width: usize,
    pub quiet: bool,
}

impl Default for RmdupArgs {
    fn default() -> Self {
        Self {
            files: Vec::new(),
            out_file: "-".to_string(),
            by_seq: false,
            by_name: false,
            only_positive_strand: false,
            ignore_case: false,
            dup_num_file: None,
            dup_seqs_file: None,
            line_width: 60,
            quiet: false,
        }
    }
}

#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash)]
struct Key {
    hash: Hash128,
    len: u64,
}

struct DupGroup {
    first_id: Vec<u8>,
    dup_ids: Vec<Vec<u8>>,
}

pub fn run_rmdup(args: &RmdupArgs) -> io::Result<()> {
    let inputs: Vec<String> = if args.files.is_empty() {
        vec!["-".to_string()]
    } else {
        args.files.clone()
    };

    let track_groups = args.dup_num_file.is_some();
    let mut seen_only: HashMap<Key, ()> = HashMap::new();
    let mut seen_groups: HashMap<Key, DupGroup> = HashMap::new();

    let mut out = AutoWriter::create(&args.out_file)?;
    let mut dup_out = match args.dup_seqs_file {
        Some(ref p) => Some(AutoWriter::create(p)?),
        None => None,
    };

    let mut rec = Record::default();
    let mut removed: u64 = 0;

    for path in &inputs {
        let reader = AutoReader::open(path)?;
        let mut fx = FastxReader::new(reader);
        while fx.next_record(&mut rec)? {
            let key = if args.by_seq {
                let h = if args.only_positive_strand {
                    hash128_bytes(&rec.seq, args.ignore_case)
                } else {
                    hash128_canonical(&rec.seq, args.ignore_case)
                };
                Key {
                    hash: h,
                    len: rec.seq.len() as u64,
                }
            } else {
                let target = if args.by_name {
                    &rec.header[..]
                } else {
                    rec.id()
                };
                Key {
                    hash: hash128_bytes(target, args.ignore_case),
                    len: target.len() as u64,
                }
            };

            let is_dup = if track_groups {
                if let Some(grp) = seen_groups.get_mut(&key) {
                    grp.dup_ids.push(rec.id().to_vec());
                    true
                } else {
                    seen_groups.insert(
                        key,
                        DupGroup {
                            first_id: rec.id().to_vec(),
                            dup_ids: Vec::new(),
                        },
                    );
                    false
                }
            } else {
                seen_only.insert(key, ()).is_some()
            };

            if is_dup {
                removed += 1;
                if let Some(ref mut dw) = dup_out {
                    write_record(dw, &rec, args.line_width)?;
                }
            } else {
                write_record(&mut out, &rec, args.line_width)?;
            }
        }
    }

    out.finish()?;
    if let Some(dw) = dup_out {
        dw.finish()?;
    }

    if let Some(ref dup_file) = args.dup_num_file {
        let mut groups: Vec<(usize, Vec<Vec<u8>>)> = seen_groups
            .into_values()
            .filter(|g| !g.dup_ids.is_empty())
            .map(|g| {
                let mut ids = Vec::with_capacity(1 + g.dup_ids.len());
                ids.push(g.first_id);
                ids.extend(g.dup_ids);
                (ids.len(), ids)
            })
            .collect();
        groups.sort_by(|a, b| b.0.cmp(&a.0).then_with(|| a.1[0].cmp(&b.1[0])));

        let mut df = AutoWriter::create(dup_file)?;
        for (count, ids) in groups {
            write!(df, "{count}\t")?;
            for (idx, id) in ids.iter().enumerate() {
                if idx > 0 {
                    df.write_all(b", ")?;
                }
                df.write_all(id)?;
            }
            df.write_all(b"\n")?;
        }
        df.finish()?;
    }

    if !args.quiet {
        eprintln!("[INFO] {removed} duplicated records removed");
    }
    Ok(())
}
