//! FASTA reader (plain and gzip-compressed) and domain-split FASTA writer.

use std::collections::HashMap;
use std::fs::{self, File};
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::Path;
use std::process::{Command, Stdio};

#[derive(Debug, Clone)]
pub struct Contig {
    pub id: String,
    pub seq: Vec<u8>,
}

/// High-level screening class compatible with danaSeq eukaryotic.nf.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[allow(dead_code)]
pub enum ClassLabel {
    Prokarya,
    Eukarya,
    Organelle,
    Unknown,
}

impl ClassLabel {
    pub fn as_str(&self) -> &'static str {
        match self {
            ClassLabel::Prokarya => "prokarya",
            ClassLabel::Eukarya => "eukarya",
            ClassLabel::Organelle => "organelle",
            ClassLabel::Unknown => "unknown",
        }
    }

    pub fn is_non_prok(&self) -> bool {
        !matches!(self, ClassLabel::Prokarya)
    }
}

fn open_fasta_reader(path: &Path) -> Result<(Box<dyn BufRead>, Option<std::process::Child>), String> {
    let is_gz = path
        .extension()
        .and_then(|e| e.to_str())
        .map(|e| e.eq_ignore_ascii_case("gz"))
        .unwrap_or(false);

    if is_gz {
        let mut child = Command::new("gzip")
            .arg("-dc")
            .arg(path)
            .stdout(Stdio::piped())
            .stderr(Stdio::null())
            .spawn()
            .map_err(|e| format!("failed to launch gzip -dc for {}: {}", path.display(), e))?;
        let stdout = child
            .stdout
            .take()
            .ok_or_else(|| "failed to capture gzip stdout".to_string())?;
        Ok((Box::new(BufReader::with_capacity(1 << 20, stdout)), Some(child)))
    } else {
        let file = File::open(path)
            .map_err(|e| format!("failed to open {}: {}", path.display(), e))?;
        Ok((Box::new(BufReader::with_capacity(1 << 20, file)), None))
    }
}

/// Reads all contigs with length >= `min_len` from a FASTA or `.fa.gz` file.
/// Optionally restricts loading to IDs present in `allowed_ids` to keep RAM low on huge archives.
pub fn read_fasta(
    path: &Path,
    min_len: usize,
    allowed_ids: Option<&HashMap<String, usize>>,
) -> Result<(Vec<Contig>, usize), String> {
    let (mut reader, mut child) = open_fasta_reader(path)?;
    let mut contigs = Vec::new();
    let mut total_seen = 0usize;

    let mut cur_id: Option<String> = None;
    let mut cur_keep = false;
    let mut cur_seq: Vec<u8> = Vec::with_capacity(8192);
    let mut line = String::new();

    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| format!("read error in {}: {}", path.display(), e))?;
        if n == 0 {
            break;
        }
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        if let Some(rest) = trimmed.strip_prefix('>') {
            if let Some(id) = cur_id.take() {
                total_seen += 1;
                if cur_keep && cur_seq.len() >= min_len {
                    contigs.push(Contig {
                        id,
                        seq: std::mem::take(&mut cur_seq),
                    });
                } else {
                    cur_seq.clear();
                }
            }
            let id = rest.split_whitespace().next().unwrap_or("").to_string();
            cur_keep = match allowed_ids {
                Some(map) => map.contains_key(&id),
                None => true,
            };
            cur_id = Some(id);
        } else if cur_keep && !trimmed.is_empty() {
            cur_seq.extend(trimmed.bytes().map(|b| b.to_ascii_uppercase()));
        }
    }

    if let Some(id) = cur_id.take() {
        total_seen += 1;
        if cur_keep && cur_seq.len() >= min_len {
            contigs.push(Contig { id, seq: cur_seq });
        }
    }

    if let Some(mut c) = child.take() {
        let _ = c.wait();
    }

    Ok((contigs, total_seen))
}

/// Streams the input FASTA into `<out_dir>/prok.fa` and `<out_dir>/euk_org.fa`.
/// Contigs shorter than `min_len` (absent from `labels`) are routed to `prok.fa` so
/// downstream prokaryotic binning does not drop unclassified short contigs unexpectedly,
/// while every classified `eukarya`, `organelle`, or `unknown` contig goes to `euk_org.fa`.
pub fn write_split_fasta(
    input_path: &Path,
    out_dir: &Path,
    labels: &HashMap<String, ClassLabel>,
) -> Result<(usize, usize), String> {
    fs::create_dir_all(out_dir)
        .map_err(|e| format!("failed to create {}: {}", out_dir.display(), e))?;

    let prok_path = out_dir.join("prok.fa");
    let euk_path = out_dir.join("euk_org.fa");

    let mut prok_out = BufWriter::with_capacity(
        1 << 18,
        File::create(&prok_path)
            .map_err(|e| format!("failed to create {}: {}", prok_path.display(), e))?,
    );
    let mut euk_out = BufWriter::with_capacity(
        1 << 18,
        File::create(&euk_path)
            .map_err(|e| format!("failed to create {}: {}", euk_path.display(), e))?,
    );

    let (mut reader, mut child) = open_fasta_reader(input_path)?;
    let mut line = String::new();
    let mut to_euk = false;
    let mut n_prok = 0usize;
    let mut n_euk = 0usize;

    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| format!("read error in {}: {}", input_path.display(), e))?;
        if n == 0 {
            break;
        }
        if let Some(rest) = line.strip_prefix('>') {
            let id = rest.trim().split_whitespace().next().unwrap_or("");
            to_euk = labels
                .get(id)
                .map(|c| c.is_non_prok())
                .unwrap_or(false);
            if to_euk {
                n_euk += 1;
            } else {
                n_prok += 1;
            }
        }
        if to_euk {
            euk_out
                .write_all(line.as_bytes())
                .map_err(|e| format!("write error: {}", e))?;
        } else {
            prok_out
                .write_all(line.as_bytes())
                .map_err(|e| format!("write error: {}", e))?;
        }
    }

    prok_out.flush().map_err(|e| format!("flush error: {}", e))?;
    euk_out.flush().map_err(|e| format!("flush error: {}", e))?;
    if let Some(mut c) = child.take() {
        let _ = c.wait();
    }

    Ok((n_prok, n_euk))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn read_and_split_fasta_roundtrip() {
        let dir = std::env::temp_dir().join("eukscreen_test_split");
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        let in_fa = dir.join("in.fa");
        fs::write(&in_fa, ">c_prok desc\nACGTACGTAC\n>c_euk\nTTTTTTTTTT\n>c_short\nACGT\n").unwrap();

        let (contigs, total) = read_fasta(&in_fa, 8, None).unwrap();
        assert_eq!(total, 3);
        assert_eq!(contigs.len(), 2);
        assert_eq!(contigs[0].id, "c_prok");
        assert_eq!(contigs[1].id, "c_euk");

        let mut labels = HashMap::new();
        labels.insert("c_prok".to_string(), ClassLabel::Prokarya);
        labels.insert("c_euk".to_string(), ClassLabel::Eukarya);
        let out_dir = dir.join("split");
        let (np, ne) = write_split_fasta(&in_fa, &out_dir, &labels).unwrap();
        assert_eq!(np, 2); // c_prok + unclassified short contig
        assert_eq!(ne, 1); // c_euk

        let prok_txt = fs::read_to_string(out_dir.join("prok.fa")).unwrap();
        let euk_txt = fs::read_to_string(out_dir.join("euk_org.fa")).unwrap();
        assert!(prok_txt.contains(">c_prok"));
        assert!(prok_txt.contains(">c_short"));
        assert!(euk_txt.contains(">c_euk"));

        let _ = fs::remove_dir_all(&dir);
    }
}
