//! Built-in 12-mer adapter scanner with L1-cache bitmask prefilter and contaminant identifier.

pub const NUM_ADAPTERS: usize = 6;
pub const ADAPTER_K: usize = 12;
pub const KMER_MASK: u32 = (1u32 << (ADAPTER_K * 2)) - 1;

pub struct AdapterDef {
    pub name: &'static str,
    pub seq: &'static str,
    pub code: u32,
}

const fn encode_12mer(s: &[u8]) -> u32 {
    let mut code = 0u32;
    let mut i = 0;
    while i < ADAPTER_K {
        let bits = match s[i] {
            b'A' | b'a' => 0u32,
            b'C' | b'c' => 1u32,
            b'G' | b'g' => 2u32,
            b'T' | b't' => 3u32,
            _ => panic!("invalid base in adapter 12-mer"),
        };
        code = (code << 2) | bits;
        i += 1;
    }
    code
}

/// Standard FastQC 0.12 adapter 12-mers (Illumina Universal, Small RNA 3'/5', Nextera, PolyA, PolyG).
pub const ADAPTERS: [AdapterDef; NUM_ADAPTERS] = [
    AdapterDef {
        name: "Illumina Universal Adapter",
        seq: "AGATCGGAAGAG",
        code: encode_12mer(b"AGATCGGAAGAG"),
    },
    AdapterDef {
        name: "Illumina Small RNA 3' Adapter",
        seq: "TGGAATTCTCGG",
        code: encode_12mer(b"TGGAATTCTCGG"),
    },
    AdapterDef {
        name: "Illumina Small RNA 5' Adapter",
        seq: "GATCGTCGGACT",
        code: encode_12mer(b"GATCGTCGGACT"),
    },
    AdapterDef {
        name: "Nextera Transposase Sequence",
        seq: "CTGTCTCTTATA",
        code: encode_12mer(b"CTGTCTCTTATA"),
    },
    AdapterDef {
        name: "PolyA",
        seq: "AAAAAAAAAAAA",
        code: encode_12mer(b"AAAAAAAAAAAA"),
    },
    AdapterDef {
        name: "PolyG",
        seq: "GGGGGGGGGGGG",
        code: encode_12mer(b"GGGGGGGGGGGG"),
    },
];

/// 2048-bit (256-byte) L1-resident bitset keyed by `(kmer ^ (kmer >> 11)) & 2047`.
/// Eliminates >99.7% of adapter comparisons in the per-base hot loop with zero false negatives.
const fn build_prefilter() -> [u64; 32] {
    let mut table = [0u64; 32];
    let mut i = 0;
    while i < NUM_ADAPTERS {
        let c = ADAPTERS[i].code;
        let h = ((c ^ (c >> 11)) & 2047) as usize;
        table[h >> 6] |= 1u64 << (h & 63);
        i += 1;
    }
    table
}

pub const ADAPTER_PREFILTER: [u64; 32] = build_prefilter();

/// Fast check returning the matching adapter index (`0..NUM_ADAPTERS`), if any.
#[inline(always)]
pub fn match_adapter_12mer(kmer: u32) -> Option<usize> {
    let h = ((kmer ^ (kmer >> 11)) & 2047) as usize;
    if (ADAPTER_PREFILTER[h >> 6] & (1u64 << (h & 63))) == 0 {
        return None;
    }
    let mut i = 0;
    while i < NUM_ADAPTERS {
        if ADAPTERS[i].code == kmer {
            return Some(i);
        }
        i += 1;
    }
    None
}

/// Built-in contaminant sequences used to label Overrepresented Sequences.
struct ContaminantEntry {
    name: &'static str,
    seq: &'static str,
}

const CONTAMINANTS: &[ContaminantEntry] = &[
    ContaminantEntry {
        name: "Illumina TruSeq Universal Adapter",
        seq: "AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT",
    },
    ContaminantEntry {
        name: "Illumina TruSeq Adapter (Read 1 / Universal)",
        seq: "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC",
    },
    ContaminantEntry {
        name: "Illumina TruSeq Adapter (Read 2)",
        seq: "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATT",
    },
    ContaminantEntry {
        name: "Illumina Single End Adapter 1",
        seq: "GATCGGAAGAGCTCGTATGCCGTCTTCTGCTTG",
    },
    ContaminantEntry {
        name: "Illumina Single End Adapter 2",
        seq: "ACACTCTTTCCCTACACGACGCTCTTCCGATCT",
    },
    ContaminantEntry {
        name: "Illumina Paired End PCR Primer 2",
        seq: "CAAGCAGAAGACGGCATACGAGATCGGTCTCGGCATTCCTGCTGAACCGCTCTTCCGATCT",
    },
    ContaminantEntry {
        name: "Nextera Transposase Sequence (Read 1)",
        seq: "TCGTCGGCAGCGTCAGATGTGTATAAGAGACAG",
    },
    ContaminantEntry {
        name: "Nextera Transposase Sequence (Read 2)",
        seq: "GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG",
    },
    ContaminantEntry {
        name: "Nextera Transposase Adapter (CTGTCTCTTATA)",
        seq: "CTGTCTCTTATACACATCTCCGAGCCCACGAGAC",
    },
    ContaminantEntry {
        name: "Nextera Transposase Adapter (Reverse)",
        seq: "CTGTCTCTTATACACATCTGACGCTGCCGACGA",
    },
    ContaminantEntry {
        name: "Illumina Small RNA 3' Adapter",
        seq: "TGGAATTCTCGGGTGCCAAGG",
    },
    ContaminantEntry {
        name: "Illumina Small RNA 5' Adapter",
        seq: "GATCGTCGGACTGTAGAACTCTGAAC",
    },
    ContaminantEntry {
        name: "Illumina Multiplexing Adapter",
        seq: "GATCGGAAGAGCACACGTCT",
    },
    ContaminantEntry {
        name: "Illumina RNA PCR Primer",
        seq: "CAAGCAGAAGACGGCATACGAGAT",
    },
    ContaminantEntry {
        name: "Illumina PCR Primer Index",
        seq: "GATCGGAAGAGCACACGTCTGAACTCCAGTCAC",
    },
];

/// Identify likely biological or technical source of an overrepresented sequence.
pub fn identify_contaminant(seq: &[u8]) -> String {
    if seq.is_empty() {
        return "No Hit".to_string();
    }

    // Homopolymer detection (PolyA / PolyG / PolyT / PolyC / PolyN).
    let mut counts = [0usize; 5];
    for &b in seq {
        match b {
            b'A' | b'a' => counts[0] += 1,
            b'C' | b'c' => counts[1] += 1,
            b'G' | b'g' => counts[2] += 1,
            b'T' | b't' => counts[3] += 1,
            _ => counts[4] += 1,
        }
    }
    let len = seq.len();
    if counts[0] * 100 >= len * 80 {
        return format!("PolyA Homopolymer ({}% A)", (counts[0] * 100) / len);
    }
    if counts[2] * 100 >= len * 80 {
        return format!("PolyG Homopolymer / Dark-Cycle Artifact ({}% G)", (counts[2] * 100) / len);
    }
    if counts[3] * 100 >= len * 80 {
        return format!("PolyT Homopolymer ({}% T)", (counts[3] * 100) / len);
    }
    if counts[1] * 100 >= len * 80 {
        return format!("PolyC Homopolymer ({}% C)", (counts[1] * 100) / len);
    }
    if counts[4] * 100 >= len * 50 {
        return format!("Low-Quality PolyN ({}% N)", (counts[4] * 100) / len);
    }

    let upper: Vec<u8> = seq.iter().map(|b| b.to_ascii_uppercase()).collect();
    let revcomp = reverse_complement(&upper);

    // Search for strongest ungapped alignment (>= 12 bp match, >= 85% identity) on both strands.
    let mut best: Option<(&'static str, usize, usize)> = None; // (name, pct_id, overlap)

    for entry in CONTAMINANTS {
        let target = entry.seq.as_bytes();
        for query in [&upper, &revcomp] {
            if let Some((pct, ov)) = best_ungapped_hit(query, target) {
                let better = match best {
                    None => true,
                    Some((_, bp, bo)) => ov > bo || (ov == bo && pct > bp),
                };
                if better {
                    best = Some((entry.name, pct, ov));
                }
            }
        }
    }

    if let Some((name, pct, ov)) = best {
        return format!("{name} ({pct}% over {ov}bp)");
    }

    // Fallback check for shorter PolyA/PolyG runs (>= 14 contiguous bases).
    if contains_run(&upper, b'G', 14) {
        return "PolyG Run (>=14bp G)".to_string();
    }
    if contains_run(&upper, b'A', 14) {
        return "PolyA Run (>=14bp A)".to_string();
    }

    "No Hit".to_string()
}

fn contains_run(seq: &[u8], base: u8, min_run: usize) -> bool {
    let mut run = 0usize;
    for &b in seq {
        if b == base {
            run += 1;
            if run >= min_run {
                return true;
            }
        } else {
            run = 0;
        }
    }
    false
}

fn reverse_complement(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'T' => b'A',
            b'C' => b'G',
            b'G' => b'C',
            _ => b'N',
        })
        .collect()
}

/// Find longest ungapped overlap between `query` and `target` with >= 12 bp overlap and >= 85% identity.
fn best_ungapped_hit(query: &[u8], target: &[u8]) -> Option<(usize, usize)> {
    let qlen = query.len() as isize;
    let tlen = target.len() as isize;
    let min_ov = 12isize;
    if qlen < min_ov || tlen < min_ov {
        return None;
    }

    let mut best: Option<(usize, usize)> = None;
    for offset in -(qlen - min_ov)..=(tlen - min_ov) {
        let q_start = (-offset).max(0) as usize;
        let t_start = offset.max(0) as usize;
        let ov = (query.len() - q_start).min(target.len() - t_start);
        if ov < min_ov as usize {
            continue;
        }
        let mut matches = 0usize;
        for i in 0..ov {
            if query[q_start + i] == target[t_start + i] {
                matches += 1;
            }
        }
        let pct = (matches * 100) / ov;
        if pct >= 85 && matches >= 12 {
            let better = match best {
                None => true,
                Some((bp, bo)) => ov > bo || (ov == bo && pct > bp),
            };
            if better {
                best = Some((pct, ov));
            }
        }
    }
    best
}
