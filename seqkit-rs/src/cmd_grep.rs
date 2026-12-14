//! Streaming sequence and header filtering (`grep`).

use std::collections::HashSet;
use std::io::{self, BufRead, BufReader};

use crate::fastx::{write_record, FastxReader, Record};
use crate::io_util::{AutoReader, AutoWriter};
use crate::seq_ops::reverse_complement_vec;

#[derive(Clone, Debug)]
pub struct GrepArgs {
    pub files: Vec<String>,
    pub out_file: String,
    pub pattern_file: Option<String>,
    pub patterns: Vec<String>,
    pub invert_match: bool,
    pub by_name: bool,
    pub by_seq: bool,
    pub only_positive_strand: bool,
    pub use_substring: bool,
    pub exact_cli_patterns: bool,
    pub ignore_case: bool,
    pub line_width: usize,
}

impl Default for GrepArgs {
    fn default() -> Self {
        Self {
            files: Vec::new(),
            out_file: "-".to_string(),
            pattern_file: None,
            patterns: Vec::new(),
            invert_match: false,
            by_name: false,
            by_seq: false,
            only_positive_strand: false,
            use_substring: false,
            exact_cli_patterns: false,
            ignore_case: false,
            line_width: 60,
        }
    }
}

/// Fast single-pattern substring searcher using Boyer-Moore-Horspool bad-character shifts.
struct BmhSearcher {
    needle: Vec<u8>,
    shift: [usize; 256],
    ignore_case: bool,
}

impl BmhSearcher {
    fn new(raw_needle: &[u8], ignore_case: bool) -> Self {
        let needle: Vec<u8> = if ignore_case {
            raw_needle.iter().map(|b| b.to_ascii_uppercase()).collect()
        } else {
            raw_needle.to_vec()
        };
        let m = needle.len();
        let mut shift = [m.max(1); 256];
        if m > 1 {
            for (i, &b) in needle[..m - 1].iter().enumerate() {
                let d = m - 1 - i;
                shift[b as usize] = d;
                if ignore_case {
                    shift[b.to_ascii_lowercase() as usize] = d;
                }
            }
        }
        Self {
            needle,
            shift,
            ignore_case,
        }
    }

    #[inline]
    fn contains(&self, haystack: &[u8]) -> bool {
        let m = self.needle.len();
        if m == 0 {
            return true;
        }
        let n = haystack.len();
        if m > n {
            return false;
        }
        if m == 1 {
            let target = self.needle[0];
            if !self.ignore_case {
                return haystack.contains(&target);
            }
            return haystack.iter().any(|&b| b.to_ascii_uppercase() == target);
        }

        let last = m - 1;
        let last_byte = self.needle[last];
        let mut i = 0usize;
        if !self.ignore_case {
            while i <= n - m {
                let hb = haystack[i + last];
                if hb == last_byte && &haystack[i..i + last] == &self.needle[..last] {
                    return true;
                }
                i += self.shift[hb as usize];
            }
        } else {
            while i <= n - m {
                let hb = haystack[i + last];
                if hb.to_ascii_uppercase() == last_byte {
                    let mut ok = true;
                    for j in 0..last {
                        if haystack[i + j].to_ascii_uppercase() != self.needle[j] {
                            ok = false;
                            break;
                        }
                    }
                    if ok {
                        return true;
                    }
                }
                i += self.shift[hb as usize];
            }
        }
        false
    }
}

fn load_pattern_file(path: &str) -> io::Result<Vec<Vec<u8>>> {
    let reader = AutoReader::open(path)?;
    let mut br = BufReader::with_capacity(256 * 1024, reader);
    let mut out = Vec::new();
    let mut line = Vec::new();
    loop {
        line.clear();
        let n = br.read_until(b'\n', &mut line)?;
        if n == 0 {
            break;
        }
        while matches!(line.last(), Some(b'\n' | b'\r')) {
            line.pop();
        }
        if !line.is_empty() {
            out.push(line.clone());
        }
    }
    Ok(out)
}

#[inline]
fn normalize_bytes(src: &[u8], ignore_case: bool, scratch: &mut Vec<u8>) {
    scratch.clear();
    if ignore_case {
        scratch.extend(src.iter().map(|b| b.to_ascii_uppercase()));
    } else {
        scratch.extend_from_slice(src);
    }
}

pub fn run_grep(args: &GrepArgs) -> io::Result<()> {
    let inputs: Vec<String> = if args.files.is_empty() {
        vec!["-".to_string()]
    } else {
        args.files.clone()
    };

    let mut file_patterns: Vec<Vec<u8>> = Vec::new();
    if let Some(ref pf) = args.pattern_file {
        file_patterns = load_pattern_file(pf)?;
    }
    let cli_patterns: Vec<Vec<u8>> = args
        .patterns
        .iter()
        .filter(|s| !s.is_empty())
        .map(|s| s.as_bytes().to_vec())
        .collect();

    if file_patterns.is_empty() && cli_patterns.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "grep requires at least one pattern via -f or -p",
        ));
    }

    // Build exact HashSet and/or substring searchers depending on mode.
    let mut exact_set: HashSet<Vec<u8>> = HashSet::new();
    let mut searchers: Vec<BmhSearcher> = Vec::new();

    if args.by_seq {
        let all_pats = file_patterns.iter().chain(cli_patterns.iter());
        for pat in all_pats {
            searchers.push(BmhSearcher::new(pat, args.ignore_case));
            if !args.only_positive_strand {
                let rc = reverse_complement_vec(pat);
                if rc != *pat {
                    searchers.push(BmhSearcher::new(&rc, args.ignore_case));
                }
            }
        }
    } else {
        if args.use_substring {
            for pat in file_patterns.iter().chain(cli_patterns.iter()) {
                searchers.push(BmhSearcher::new(pat, args.ignore_case));
            }
        } else {
            // File patterns (`-f`) use exact O(1) HashSet lookup.
            for pat in &file_patterns {
                let mut key = Vec::new();
                normalize_bytes(pat, args.ignore_case, &mut key);
                exact_set.insert(key);
            }
            // CLI patterns (`-p`) perform substring matching unless `--exact` is set.
            if args.exact_cli_patterns {
                for pat in &cli_patterns {
                    let mut key = Vec::new();
                    normalize_bytes(pat, args.ignore_case, &mut key);
                    exact_set.insert(key);
                }
            } else {
                for pat in &cli_patterns {
                    searchers.push(BmhSearcher::new(pat, args.ignore_case));
                }
            }
        }
    }

    let mut out = AutoWriter::create(&args.out_file)?;
    let mut rec = Record::default();
    let mut scratch = Vec::with_capacity(256);

    for path in &inputs {
        let reader = AutoReader::open(path)?;
        let mut fx = FastxReader::new(reader);
        while fx.next_record(&mut rec)? {
            let matched = if args.by_seq {
                searchers.iter().any(|s| s.contains(&rec.seq))
            } else {
                let target = if args.by_name {
                    &rec.header[..]
                } else {
                    rec.id()
                };
                let mut hit = false;
                if !exact_set.is_empty() {
                    if !args.ignore_case {
                        hit = exact_set.contains(target);
                    } else {
                        normalize_bytes(target, true, &mut scratch);
                        hit = exact_set.contains(&scratch);
                    }
                }
                if !hit && !searchers.is_empty() {
                    hit = searchers.iter().any(|s| s.contains(target));
                }
                hit
            };

            if matched != args.invert_match {
                write_record(&mut out, &rec, args.line_width)?;
            }
        }
    }

    out.finish()
}
