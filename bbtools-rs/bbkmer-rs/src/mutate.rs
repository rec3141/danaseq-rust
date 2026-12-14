//! Genome mutator (`mutate.sh`) targeting exact ANI (`id=`) or explicit
//! substitution/indel rates, with optional VCF v4.2 ground-truth variant output.

use std::io::{self, Write};
use std::time::{Instant, SystemTime, UNIX_EPOCH};

use crate::fastx::{write_fasta, FastxReader, FastxRecord};
use crate::gzip::{open_auto_reader, AutoWriter};
use crate::kmer::{DEC_BASE, Rng};

#[derive(Debug, Clone)]
pub struct MutateConfig {
    pub in1: String,
    pub out: String,
    pub vcf: Option<String>,
    pub sub_rate: f64,
    pub indel_rate: f64,
    pub max_indel: usize,
    pub indel_spacing: usize,
    pub target_id: Option<f64>,
    pub seed: i64,
    pub prefix: Option<String>,
    pub wrap: usize,
    pub overwrite: bool,
    pub ziplevel: i32,
}

impl Default for MutateConfig {
    fn default() -> Self {
        Self {
            in1: String::new(),
            out: "stdout.fa".to_string(),
            vcf: None,
            sub_rate: 0.0,
            indel_rate: 0.0,
            max_indel: 5,
            indel_spacing: 10,
            target_id: None,
            seed: 42,
            prefix: None,
            wrap: 70,
            overwrite: true,
            ziplevel: 2,
        }
    }
}

#[derive(Debug, Clone)]
pub struct MutateSummary {
    pub contigs_processed: u64,
    pub bases_in: u64,
    pub bases_out: u64,
    pub subs_added: u64,
    pub ins_events: u64,
    pub ins_bases: u64,
    pub del_events: u64,
    pub del_bases: u64,
    pub empirical_identity: f64,
    pub elapsed_secs: f64,
}

struct VcfRecord {
    chrom: String,
    pos_1based: usize,
    ref_allele: Vec<u8>,
    alt_allele: Vec<u8>,
    vtype: &'static str,
}

#[inline]
fn random_sub(b: u8, rng: &mut Rng) -> u8 {
    let upper = b.to_ascii_uppercase();
    let idx = match upper {
        b'A' => 0usize,
        b'C' => 1usize,
        b'G' => 2usize,
        b'T' => 3usize,
        _ => return b,
    };
    let shift = 1 + (rng.next_u64() as usize % 3);
    let mut out = DEC_BASE[(idx + shift) & 3];
    if b.is_ascii_lowercase() {
        out = out.to_ascii_lowercase();
    }
    out
}

/// Mutates input sequences to exact target ANI or explicit substitution/indel rates.
pub fn run_mutate(cfg: &MutateConfig) -> io::Result<MutateSummary> {
    let t0 = Instant::now();
    if cfg.in1.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "mutate requires in=<file>",
        ));
    }

    let max_indel = cfg.max_indel.max(1);
    let mean_indel_len = 0.5 * ((1 + max_indel) as f64);

    // Derive exact substitution and indel event rates when target ANI (`id=`) is given.
    // Following BBTools `mutate.sh`, 99% of base divergence is substitutions and 1% is indels.
    let (sub_rate, indel_event_rate) = if let Some(mut id) = cfg.target_id {
        if id > 1.0 {
            id /= 100.0;
        }
        id = id.clamp(0.0, 1.0);
        let div = 1.0 - id;
        let base_indel_rate = 0.01 * div;
        let event_rate = base_indel_rate / mean_indel_len;
        let sr = (0.99 * div).clamp(0.0, 1.0);
        (sr, event_rate.clamp(0.0, 1.0))
    } else {
        (cfg.sub_rate.clamp(0.0, 1.0), cfg.indel_rate.clamp(0.0, 1.0))
    };

    let seed = if cfg.seed < 0 {
        SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .map(|d| d.as_nanos() as u64)
            .unwrap_or(42)
    } else {
        cfg.seed as u64
    };
    let mut rng = Rng::from_seed(seed);

    let mut fx = FastxReader::new(open_auto_reader(&cfg.in1)?);
    let mut rec = FastxRecord::default();
    let mut out = AutoWriter::create(&cfg.out, cfg.overwrite, cfg.ziplevel)?;

    let emit_vcf = cfg.vcf.is_some();
    let mut contig_lengths: Vec<(String, usize)> = Vec::new();
    let mut vcf_records: Vec<VcfRecord> = Vec::new();

    let mut contigs_processed = 0u64;
    let mut bases_in = 0u64;
    let mut bases_out = 0u64;
    let mut subs_added = 0u64;
    let mut ins_events = 0u64;
    let mut ins_bases = 0u64;
    let mut del_events = 0u64;
    let mut del_bases = 0u64;
    let mut matching_bases = 0u64;
    let mut alignment_cols = 0u64;

    let mut mut_seq = Vec::new();
    let mut out_header = Vec::new();

    while fx.next_record(&mut rec)? {
        contigs_processed += 1;
        let orig_name = String::from_utf8_lossy(rec.id()).into_owned();
        let seq = &rec.seq;
        let slen = seq.len();
        bases_in += slen as u64;

        if emit_vcf {
            contig_lengths.push((orig_name.clone(), slen));
        }

        mut_seq.clear();
        mut_seq.reserve(slen + (slen / 50).max(64));

        let mut i = 0usize;
        let mut since_indel = cfg.indel_spacing;

        while i < slen {
            let b = seq[i];
            let is_acgt = matches!(
                b,
                b'A' | b'C' | b'G' | b'T' | b'a' | b'c' | b'g' | b't'
            );

            if !is_acgt {
                mut_seq.push(b);
                matching_bases += 1;
                alignment_cols += 1;
                since_indel += 1;
                i += 1;
                continue;
            }

            // Check indel event (requires at least one anchor base emitted and spacing satisfied).
            if indel_event_rate > 0.0
                && i > 0
                && since_indel >= cfg.indel_spacing
                && rng.next_f64() < indel_event_rate
            {
                let ilen = 1 + rng.gen_range_usize(max_indel);
                let is_ins = (rng.next_u64() & 1) == 0;
                if is_ins {
                    let mut inserted = Vec::with_capacity(ilen);
                    for _ in 0..ilen {
                        let nb = DEC_BASE[(rng.next_u64() & 3) as usize];
                        inserted.push(nb);
                        mut_seq.push(nb);
                    }
                    ins_events += 1;
                    ins_bases += ilen as u64;
                    alignment_cols += ilen as u64;
                    if emit_vcf {
                        let anchor = seq[i - 1].to_ascii_uppercase();
                        let mut alt = Vec::with_capacity(1 + ilen);
                        alt.push(anchor);
                        alt.extend_from_slice(&inserted);
                        vcf_records.push(VcfRecord {
                            chrom: orig_name.clone(),
                            pos_1based: i,
                            ref_allele: vec![anchor],
                            alt_allele: alt,
                            vtype: "INS",
                        });
                    }
                    // Also emit current base `seq[i]` untouched after insertion.
                    mut_seq.push(b);
                    matching_bases += 1;
                    alignment_cols += 1;
                    since_indel = 0;
                    i += 1;
                    continue;
                } else if i + ilen <= slen {
                    del_events += 1;
                    del_bases += ilen as u64;
                    alignment_cols += ilen as u64;
                    if emit_vcf {
                        let anchor = seq[i - 1].to_ascii_uppercase();
                        let mut ref_al = Vec::with_capacity(1 + ilen);
                        ref_al.push(anchor);
                        for &db in &seq[i..i + ilen] {
                            ref_al.push(db.to_ascii_uppercase());
                        }
                        vcf_records.push(VcfRecord {
                            chrom: orig_name.clone(),
                            pos_1based: i,
                            ref_allele: ref_al,
                            alt_allele: vec![anchor],
                            vtype: "DEL",
                        });
                    }
                    since_indel = 0;
                    i += ilen;
                    continue;
                }
            }

            // Check point substitution.
            if sub_rate > 0.0 && rng.next_f64() < sub_rate {
                let nb = random_sub(b, &mut rng);
                mut_seq.push(nb);
                subs_added += 1;
                alignment_cols += 1;
                if emit_vcf {
                    vcf_records.push(VcfRecord {
                        chrom: orig_name.clone(),
                        pos_1based: i + 1,
                        ref_allele: vec![b.to_ascii_uppercase()],
                        alt_allele: vec![nb.to_ascii_uppercase()],
                        vtype: "SUB",
                    });
                }
            } else {
                mut_seq.push(b);
                matching_bases += 1;
                alignment_cols += 1;
            }
            since_indel += 1;
            i += 1;
        }

        bases_out += mut_seq.len() as u64;
        out_header.clear();
        if let Some(ref pfx) = cfg.prefix {
            let _ = write!(&mut out_header, "{}{}", pfx, contigs_processed);
        } else {
            out_header.extend_from_slice(&rec.header);
        }
        write_fasta(&mut out, &out_header, &mut_seq, cfg.wrap)?;
    }

    out.finish()?;

    if let Some(ref vcf_path) = cfg.vcf {
        let mut vw = AutoWriter::create(vcf_path, cfg.overwrite, cfg.ziplevel)?;
        writeln!(vw, "##fileformat=VCFv4.2")?;
        writeln!(vw, "##source=bbkmer-rs_mutate")?;
        for (name, len) in &contig_lengths {
            writeln!(vw, "##contig=<ID={},length={}>", name, len)?;
        }
        writeln!(
            vw,
            "##INFO=<ID=TYPE,Number=1,Type=String,Description=\"Mutation class (SUB, INS, DEL)\">"
        )?;
        writeln!(vw, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO")?;
        for vr in &vcf_records {
            writeln!(
                vw,
                "{}\t{}\t.\t{}\t{}\t60\tPASS\tTYPE={}",
                vr.chrom,
                vr.pos_1based,
                String::from_utf8_lossy(&vr.ref_allele),
                String::from_utf8_lossy(&vr.alt_allele),
                vr.vtype
            )?;
        }
        vw.finish()?;
    }

    let empirical_identity = if alignment_cols > 0 {
        (matching_bases as f64) / (alignment_cols as f64)
    } else {
        1.0
    };

    Ok(MutateSummary {
        contigs_processed,
        bases_in,
        bases_out,
        subs_added,
        ins_events,
        ins_bases,
        del_events,
        del_bases,
        empirical_identity,
        elapsed_secs: t0.elapsed().as_secs_f64(),
    })
}
