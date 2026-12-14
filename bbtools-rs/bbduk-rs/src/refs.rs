//! Embedded BBTools reference databases (`adapters`, `artifacts`, `phix`, `lambda`, ...)
//! and external FASTA/FASTQ/literal reference loading.

use std::io;

use crate::io::{load_reference_file, parse_reference_bytes, RefSequence};

const ADAPTERS_FA: &[u8] = include_bytes!("../resources/adapters.fa");
const ARTIFACTS_FA_GZ: &[u8] = include_bytes!("../resources/sequencing_artifacts.fa.gz");
const PHIX_FA_GZ: &[u8] = include_bytes!("../resources/phix174_ill.ref.fa.gz");
const LAMBDA_FA_GZ: &[u8] = include_bytes!("../resources/lambda.fa.gz");
const TRUSEQ_FA_GZ: &[u8] = include_bytes!("../resources/truseq.fa.gz");
const TRUSEQ_RNA_FA_GZ: &[u8] = include_bytes!("../resources/truseq_rna.fa.gz");
const NEXTERA_FA_GZ: &[u8] = include_bytes!("../resources/nextera.fa.gz");
const POLYA_FA_GZ: &[u8] = include_bytes!("../resources/polyA.fa.gz");

/// Resolve a comma-separated `ref=` specification and optional `literal=` sequences.
pub fn load_references(
    ref_spec: Option<&str>,
    literal_spec: Option<&str>,
) -> io::Result<Vec<RefSequence>> {
    let mut all = Vec::new();

    if let Some(spec) = ref_spec {
        for raw_token in spec.split(',') {
            let token = raw_token.trim();
            if token.is_empty() || token.eq_ignore_ascii_case("null") {
                continue;
            }
            if let Some(bytes) = builtin_ref_bytes(token) {
                let mut seqs = parse_reference_bytes(bytes)?;
                all.append(&mut seqs);
            } else {
                let mut seqs = load_reference_file(token).map_err(|e| {
                    io::Error::new(
                        e.kind(),
                        format!("failed to load reference '{token}': {e}"),
                    )
                })?;
                all.append(&mut seqs);
            }
        }
    }

    if let Some(lit) = literal_spec {
        for (idx, seq_str) in lit.split(',').enumerate() {
            let s = seq_str.trim();
            if !s.is_empty() {
                all.push(RefSequence {
                    name: format!("literal_{}", idx + 1),
                    seq: s.as_bytes().to_vec(),
                });
            }
        }
    }

    Ok(all)
}

fn builtin_ref_bytes(token: &str) -> Option<&'static [u8]> {
    match token.to_ascii_lowercase().as_str() {
        "adapters" | "adapters.fa" => Some(ADAPTERS_FA),
        "artifacts" | "sequencing_artifacts" | "sequencing_artifacts.fa.gz" => {
            Some(ARTIFACTS_FA_GZ)
        }
        "phix" | "phix174" | "phix174_ill.ref.fa.gz" => Some(PHIX_FA_GZ),
        "lambda" | "lambda.fa.gz" => Some(LAMBDA_FA_GZ),
        "truseq" | "truseq.fa.gz" => Some(TRUSEQ_FA_GZ),
        "truseq_rna" | "truseq_rna.fa.gz" => Some(TRUSEQ_RNA_FA_GZ),
        "nextera" | "nextera.fa.gz" => Some(NEXTERA_FA_GZ),
        "polya" | "polya.fa.gz" => Some(POLYA_FA_GZ),
        _ => None,
    }
}
