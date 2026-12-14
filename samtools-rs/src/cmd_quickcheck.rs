use std::fs::File;
use std::io::{self, BufRead, BufReader, Read, Seek, SeekFrom};
use std::path::Path;

use crate::bam::{BamHeader, BAM_MAGIC};
use crate::bgzf::{check_bgzf_eof, BgzfReader};

#[derive(Clone, Debug, Default)]
pub struct QuickcheckResult {
    pub ok: bool,
    pub reason: Option<String>,
}

/// Verifies BGZF EOF block and BAM/SAM header integrity for a single alignment file.
pub fn quickcheck_file(path: &Path, allow_unmapped: bool) -> QuickcheckResult {
    let mut file = match File::open(path) {
        Ok(f) => f,
        Err(e) => {
            return QuickcheckResult {
                ok: false,
                reason: Some(format!("cannot open file: {}", e)),
            }
        }
    };

    let len = match file.seek(SeekFrom::End(0)) {
        Ok(n) => n,
        Err(e) => {
            return QuickcheckResult {
                ok: false,
                reason: Some(format!("seek failed: {}", e)),
            }
        }
    };
    if len == 0 {
        return QuickcheckResult {
            ok: false,
            reason: Some("empty file".to_string()),
        };
    }

    if let Err(e) = file.seek(SeekFrom::Start(0)) {
        return QuickcheckResult {
            ok: false,
            reason: Some(format!("seek failed: {}", e)),
        };
    }
    let mut magic = [0u8; 4];
    let n_read = match file.read(&mut magic) {
        Ok(n) => n,
        Err(e) => {
            return QuickcheckResult {
                ok: false,
                reason: Some(format!("read failed: {}", e)),
            }
        }
    };

    if n_read >= 2 && magic[0] == 0x1f && magic[1] == 0x8b {
        // BGZF BAM check: verify 28-byte EOF block first, then validate BAM header.
        match check_bgzf_eof(&mut file) {
            Ok(true) => {}
            Ok(false) => {
                return QuickcheckResult {
                    ok: false,
                    reason: Some("missing or invalid BGZF EOF block".to_string()),
                }
            }
            Err(e) => {
                return QuickcheckResult {
                    ok: false,
                    reason: Some(format!("EOF check failed: {}", e)),
                }
            }
        }
        if let Err(e) = file.seek(SeekFrom::Start(0)) {
            return QuickcheckResult {
                ok: false,
                reason: Some(format!("seek failed: {}", e)),
            };
        }
        let mut bgzf = match BgzfReader::new(file, 1) {
            Ok(r) => r,
            Err(e) => {
                return QuickcheckResult {
                    ok: false,
                    reason: Some(format!("BGZF init failed: {}", e)),
                }
            }
        };
        let n_ref = match BamHeader::skip_bgzf_header_and_count_targets(&mut bgzf) {
            Ok(n) => n,
            Err(e) => {
                return QuickcheckResult {
                    ok: false,
                    reason: Some(format!("invalid BAM header: {}", e)),
                }
            }
        };
        if !allow_unmapped && n_ref == 0 {
            return QuickcheckResult {
                ok: false,
                reason: Some("BAM header has zero target sequences".to_string()),
            };
        }
        QuickcheckResult {
            ok: true,
            reason: None,
        }
    } else if n_read == 4 && &magic == BAM_MAGIC {
        if let Err(e) = file.seek(SeekFrom::Start(0)) {
            return QuickcheckResult {
                ok: false,
                reason: Some(format!("seek failed: {}", e)),
            };
        }
        let mut br = BufReader::new(file);
        let n_ref = match BamHeader::skip_header_and_count_targets(&mut br) {
            Ok(n) => n,
            Err(e) => {
                return QuickcheckResult {
                    ok: false,
                    reason: Some(format!("invalid uncompressed BAM header: {}", e)),
                }
            }
        };
        if !allow_unmapped && n_ref == 0 {
            return QuickcheckResult {
                ok: false,
                reason: Some("BAM header has zero target sequences".to_string()),
            };
        }
        QuickcheckResult {
            ok: true,
            reason: None,
        }
    } else {
        // SAM text header check.
        if let Err(e) = file.seek(SeekFrom::Start(0)) {
            return QuickcheckResult {
                ok: false,
                reason: Some(format!("seek failed: {}", e)),
            };
        }
        let br = BufReader::new(file);
        let mut has_sq = false;
        let mut has_header = false;
        for line in br.lines() {
            let l = match line {
                Ok(s) => s,
                Err(e) => {
                    return QuickcheckResult {
                        ok: false,
                        reason: Some(format!("SAM read error: {}", e)),
                    }
                }
            };
            if l.starts_with('@') {
                has_header = true;
                if l.starts_with("@SQ\t") {
                    has_sq = true;
                }
            } else {
                break;
            }
        }
        if !has_header || (!allow_unmapped && !has_sq) {
            return QuickcheckResult {
                ok: false,
                reason: Some("SAM file missing required header / @SQ lines".to_string()),
            };
        }
        QuickcheckResult {
            ok: true,
            reason: None,
        }
    }
}

pub fn run_quickcheck_cli(args: &[String]) -> io::Result<i32> {
    let mut verbose = false;
    let mut allow_unmapped = false;
    let mut files: Vec<String> = Vec::new();
    for arg in args {
        match arg.as_str() {
            "-v" => verbose = true,
            "-q" => verbose = false,
            "-u" => allow_unmapped = true,
            s if s.starts_with('-') && s.len() > 1 => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("unrecognized quickcheck option '{}'", s),
                ));
            }
            s => files.push(s.to_string()),
        }
    }
    if files.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "quickcheck requires at least one file",
        ));
    }

    let mut failed = 0i32;
    for f in &files {
        let res = quickcheck_file(Path::new(f), allow_unmapped);
        if !res.ok {
            failed += 1;
            if verbose {
                eprintln!(
                    "{}: {}",
                    f,
                    res.reason.as_deref().unwrap_or("failed quickcheck")
                );
            }
        }
    }
    Ok(if failed == 0 { 0 } else { failed.min(255) })
}
