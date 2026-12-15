//! FASTA reader (plain and gzip-compressed) and domain-split FASTA writer.

use std::collections::HashMap;
use std::fs::{self, File};
use std::io::{BufRead, BufReader, BufWriter, Read, Write};
use std::path::Path;
use std::process::{Child, Command, Stdio};

#[derive(Debug, Clone)]
pub struct Contig {
    pub id: String,
    pub seq: Vec<u8>,
    pub record_index: usize,
}

/// High-level screening class compatible with danaSeq eukaryotic.nf.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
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
        matches!(self, ClassLabel::Eukarya | ClassLabel::Organelle)
    }
}

fn open_fasta_reader(path: &Path) -> Result<(Box<dyn BufRead>, Option<Child>), String> {
    let mut probe = File::open(path)
        .map_err(|e| format!("failed to open {}: {}", path.display(), e))?;
    let mut magic = [0u8; 2];
    let n = probe
        .read(&mut magic)
        .map_err(|e| format!("failed to read {}: {}", path.display(), e))?;
    drop(probe);

    let has_gz_ext = path
        .extension()
        .and_then(|e| e.to_str())
        .map(|e| e.eq_ignore_ascii_case("gz"))
        .unwrap_or(false);
    let is_gz = has_gz_ext || (n == 2 && magic == [0x1f, 0x8b]);

    if is_gz {
        let mut child = Command::new("gzip")
            .arg("-dc")
            .arg(path)
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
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

fn finish_gzip_child(child: Option<Child>, path: &Path) -> Result<(), String> {
    if let Some(c) = child {
        let output = c
            .wait_with_output()
            .map_err(|e| format!("failed to wait for gzip -dc on {}: {}", path.display(), e))?;
        if !output.status.success() {
            let err_msg = String::from_utf8_lossy(&output.stderr).trim().to_string();
            return Err(format!(
                "gzip decompression failed for {} ({}): {}",
                path.display(),
                output.status,
                if err_msg.is_empty() {
                    "corrupt or truncated gzip stream"
                } else {
                    &err_msg
                }
            ));
        }
    }
    Ok(())
}

fn abort_gzip_child(child: Option<Child>) {
    if let Some(mut c) = child {
        let _ = c.kill();
        let _ = c.wait();
    }
}

/// Reads all contigs with length >= `min_len` from a FASTA or `.fa.gz` file.
/// Optionally restricts loading to IDs present in `allowed_ids` to keep RAM low on huge archives.
pub fn read_fasta(
    path: &Path,
    min_len: usize,
    allowed_ids: Option<&HashMap<String, usize>>,
) -> Result<(Vec<Contig>, usize), String> {
    let (mut reader, child) = open_fasta_reader(path)?;
    let mut contigs = Vec::new();
    let mut total_seen = 0usize;

    let mut cur_id: Option<String> = None;
    let mut cur_record_index = 0usize;
    let mut cur_keep = false;
    let mut cur_seq: Vec<u8> = Vec::with_capacity(8192);
    let mut line = String::new();

    loop {
        line.clear();
        let n = match reader.read_line(&mut line) {
            Ok(n) => n,
            Err(e) => {
                drop(reader);
                abort_gzip_child(child);
                return Err(format!("read error in {}: {}", path.display(), e));
            }
        };
        if n == 0 {
            break;
        }
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        if let Some(rest) = trimmed.strip_prefix('>') {
            if let Some(id) = cur_id.take() {
                if cur_keep && cur_seq.len() >= min_len {
                    contigs.push(Contig {
                        id,
                        seq: std::mem::take(&mut cur_seq),
                        record_index: cur_record_index,
                    });
                } else {
                    cur_seq.clear();
                }
                total_seen += 1;
            }
            cur_record_index = total_seen;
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
        if cur_keep && cur_seq.len() >= min_len {
            contigs.push(Contig {
                id,
                seq: cur_seq,
                record_index: cur_record_index,
            });
        }
        total_seen += 1;
    }

    drop(reader);
    finish_gzip_child(child, path)?;

    Ok((contigs, total_seen))
}

/// Streams the input FASTA into `<out_dir>/prok.fa` and `<out_dir>/euk_org.fa`.
/// Contigs shorter than `min_len` (absent from `labels`) and `unknown` contigs are routed to
/// `prok.fa` so downstream prokaryotic binning preserves unclassified records, while every
/// classified `eukarya` or `organelle` contig goes to `euk_org.fa`.
#[cfg(test)]
pub fn write_split_fasta(
    input_path: &Path,
    out_dir: &Path,
    labels: &HashMap<String, ClassLabel>,
) -> Result<(usize, usize), String> {
    write_split_fasta_with(input_path, out_dir, |_rec_idx, id| {
        labels.get(id).map(|c| c.is_non_prok()).unwrap_or(false)
    })
}

/// Streams the input FASTA into `<out_dir>/prok.fa` and `<out_dir>/euk_org.fa`, routing each
/// record by its 0-based record index so duplicate contig IDs follow their own classifications.
pub fn write_split_fasta_by_index(
    input_path: &Path,
    out_dir: &Path,
    record_labels: &HashMap<usize, ClassLabel>,
) -> Result<(usize, usize), String> {
    write_split_fasta_with(input_path, out_dir, |rec_idx, _id| {
        record_labels
            .get(&rec_idx)
            .map(|c| c.is_non_prok())
            .unwrap_or(false)
    })
}

fn write_split_fasta_with<F>(
    input_path: &Path,
    out_dir: &Path,
    mut route_to_euk: F,
) -> Result<(usize, usize), String>
where
    F: FnMut(usize, &str) -> bool,
{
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

    let (mut reader, child) = open_fasta_reader(input_path)?;
    let mut line = String::new();
    let mut to_euk = false;
    let mut n_prok = 0usize;
    let mut n_euk = 0usize;
    let mut rec_idx = 0usize;

    loop {
        line.clear();
        let n = match reader.read_line(&mut line) {
            Ok(n) => n,
            Err(e) => {
                drop(reader);
                abort_gzip_child(child);
                return Err(format!("read error in {}: {}", input_path.display(), e));
            }
        };
        if n == 0 {
            break;
        }
        if let Some(rest) = line.strip_prefix('>') {
            let id = rest.trim().split_whitespace().next().unwrap_or("");
            to_euk = route_to_euk(rec_idx, id);
            rec_idx += 1;
            if to_euk {
                n_euk += 1;
            } else {
                n_prok += 1;
            }
        }
        let write_res = if to_euk {
            euk_out.write_all(line.as_bytes())
        } else {
            prok_out.write_all(line.as_bytes())
        };
        if let Err(e) = write_res {
            drop(reader);
            abort_gzip_child(child);
            return Err(format!("write error: {}", e));
        }
    }

    drop(reader);
    if let Err(e) = finish_gzip_child(child, input_path) {
        drop(prok_out);
        drop(euk_out);
        let _ = fs::remove_file(&prok_path);
        let _ = fs::remove_file(&euk_path);
        return Err(e);
    }

    prok_out.flush().map_err(|e| format!("flush error: {}", e))?;
    euk_out.flush().map_err(|e| format!("flush error: {}", e))?;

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

    #[test]
    fn rejects_truncated_and_corrupt_gzip_inputs() {
        let dir = std::env::temp_dir().join(format!("eukscreen_test_gz_{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();

        let plain = dir.join("full.fa");
        let mut content = String::new();
        for i in 0..40 {
            content.push_str(&format!(">c{i}\n{}\n", "ACGTACGTAC".repeat(40)));
        }
        fs::write(&plain, &content).unwrap();

        let gz_full = dir.join("full.fa.gz");
        let gz_out = Command::new("gzip")
            .arg("-c")
            .arg(&plain)
            .output()
            .expect("gzip must be available");
        assert!(gz_out.status.success());
        fs::write(&gz_full, &gz_out.stdout).unwrap();

        let (ok_contigs, ok_total) = read_fasta(&gz_full, 100, None).unwrap();
        assert_eq!(ok_total, 40);
        assert_eq!(ok_contigs.len(), 40);

        // Truncated gzip stream must return an error.
        let gz_trunc = dir.join("trunc.fa.gz");
        fs::write(&gz_trunc, &gz_out.stdout[..gz_out.stdout.len() / 2]).unwrap();
        assert!(read_fasta(&gz_trunc, 100, None).is_err());

        let split_dir = dir.join("split_trunc");
        let empty_labels: HashMap<usize, ClassLabel> = HashMap::new();
        assert!(write_split_fasta_by_index(&gz_trunc, &split_dir, &empty_labels).is_err());

        // Plain text misnamed .gz must return an error.
        let fake_gz = dir.join("not_gzip.fa.gz");
        fs::write(&fake_gz, ">c0\nACGTACGT\n").unwrap();
        assert!(read_fasta(&fake_gz, 1, None).is_err());

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn split_fasta_by_index_preserves_distinct_classes_for_duplicate_ids() {
        let dir = std::env::temp_dir().join(format!("eukscreen_test_dupid_{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        let in_fa = dir.join("dup.fa");
        fs::write(&in_fa, ">dup\nAAAAAAAAAA\n>dup\nCCCCCCCCCC\n").unwrap();

        let (contigs, total) = read_fasta(&in_fa, 8, None).unwrap();
        assert_eq!(total, 2);
        assert_eq!(contigs.len(), 2);
        assert_eq!(contigs[0].record_index, 0);
        assert_eq!(contigs[1].record_index, 1);

        let mut rec_labels = HashMap::new();
        rec_labels.insert(0, ClassLabel::Eukarya);
        rec_labels.insert(1, ClassLabel::Prokarya);

        let split_dir = dir.join("split");
        let (np, ne) = write_split_fasta_by_index(&in_fa, &split_dir, &rec_labels).unwrap();
        assert_eq!(np, 1);
        assert_eq!(ne, 1);
        let prok_txt = fs::read_to_string(split_dir.join("prok.fa")).unwrap();
        let euk_txt = fs::read_to_string(split_dir.join("euk_org.fa")).unwrap();
        assert!(euk_txt.contains("AAAAAAAAAA"));
        assert!(!euk_txt.contains("CCCCCCCCCC"));
        assert!(prok_txt.contains("CCCCCCCCCC"));
        assert!(!prok_txt.contains("AAAAAAAAAA"));

        let _ = fs::remove_dir_all(&dir);
    }
}
