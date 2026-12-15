//! Sequence topology (DTR/ITR), Karlin dinucleotide bias, gene architecture,
//! restriction-site palindrome avoidance, repeat/iteron density, and hallmark annotation matching.

use crate::fasta::{base_to_idx, comp_base};
use crate::gff::GeneRecord;
use crate::orf::call_orfs_auto;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Topology {
    Dtr,
    Itr,
    NoTerminalRepeats,
}

impl Topology {
    pub fn as_str(&self) -> &'static str {
        match self {
            Topology::Dtr => "DTR",
            Topology::Itr => "ITR",
            Topology::NoTerminalRepeats => "No terminal repeats",
        }
    }
}

/// Detects exact terminal direct repeats (DTR) or inverted terminal repeats (ITR)
/// of length `>= 20 bp` up to `seq.len() / 2`.
pub fn detect_terminal_repeats(seq: &[u8]) -> (Topology, usize) {
    let n = seq.len();
    if n < 200 {
        return (Topology::NoTerminalRepeats, 0);
    }
    let min_k = 20usize;
    let max_k = n / 2;

    // Exact DTR: prefix[0..k] == suffix[n-k..n], scanning largest k (lowest start `pos = n - k`) first.
    let anchor = &seq[..min_k];
    let tail = &seq[n - min_k..];
    let mut full_checks = 0usize;
    for pos in (n - max_k)..=(n - min_k) {
        let k = n - pos;
        if seq[pos] == anchor[0]
            && seq[k - 1] == tail[min_k - 1]
            && &seq[pos..pos + min_k] == anchor
            && &seq[k - min_k..k] == tail
        {
            full_checks += 1;
            if seq[..k] == seq[pos..] && is_complex_repeat(&seq[..k]) {
                return (Topology::Dtr, k);
            }
            if full_checks >= 64 {
                break;
            }
        }
    }

    // Exact ITR: prefix[0..k] == revcomp(suffix[n-k..n]).
    // Because revcomp matches inward from both ends, the longest exact ITR is the maximal matching prefix.
    let mut itr_k = 0usize;
    while itr_k < max_k {
        let ba = seq[itr_k];
        if base_to_idx(ba) == 4 || comp_base(ba) != seq[n - 1 - itr_k] {
            break;
        }
        itr_k += 1;
    }
    if itr_k >= min_k && is_complex_repeat(&seq[..itr_k]) {
        return (Topology::Itr, itr_k);
    }

    (Topology::NoTerminalRepeats, 0)
}

/// Rejects homopolymers, N-runs, and low-complexity dinucleotide tandem repeats.
pub fn is_complex_repeat(s: &[u8]) -> bool {
    if s.len() < 20 {
        return false;
    }
    let mut mono = [0usize; 4];
    let mut di = [0usize; 16];
    let mut ambig = 0usize;
    let mut prev = 4usize;
    let mut total_di = 0usize;

    for &b in s {
        let idx = base_to_idx(b);
        if idx < 4 {
            mono[idx] += 1;
            if prev < 4 {
                di[prev * 4 + idx] += 1;
                total_di += 1;
            }
        } else {
            ambig += 1;
        }
        prev = idx;
    }
    if ambig * 10 > s.len() || total_di < 10 {
        return false;
    }
    let distinct_bases = mono.iter().filter(|&&c| c > 0).count();
    if distinct_bases < 3 {
        return false;
    }
    let max_di = di.iter().copied().max().unwrap_or(0);
    if max_di * 100 > total_di * 45 {
        return false;
    }
    let total_f = total_di as f64;
    let mut ent = 0.0;
    for &c in &di {
        if c > 0 {
            let p = c as f64 / total_f;
            ent -= p * p.log2();
        }
    }
    ent >= 1.5
}

/// Symmetric double-stranded Karlin dinucleotide relative abundance `rho*(XY)` for 16 dinucleotides.
pub fn calc_karlin_rho(seq: &[u8]) -> [f64; 16] {
    let mut mono = [0u64; 4];
    let mut di = [0u64; 16];
    let mut prev = 4usize;

    for &b in seq {
        let idx = base_to_idx(b);
        if idx < 4 {
            mono[idx] += 1;
            mono[3 - idx] += 1;
            if prev < 4 {
                di[prev * 4 + idx] += 1;
                di[(3 - idx) * 4 + (3 - prev)] += 1;
            }
        }
        prev = idx;
    }
    rho_from_counts(&mono, &di)
}

pub fn rho_from_counts(mono: &[u64; 4], di: &[u64; 16]) -> [f64; 16] {
    let total_m: u64 = mono.iter().sum();
    let total_d: u64 = di.iter().sum();
    if total_m == 0 || total_d == 0 {
        return [1.0; 16];
    }
    let tm = total_m as f64;
    let td = total_d as f64;
    let mut rho = [1.0f64; 16];
    for a in 0..4 {
        let fa = mono[a] as f64 / tm;
        for b in 0..4 {
            let fb = mono[b] as f64 / tm;
            let denom = fa * fb;
            if denom > 1e-12 {
                rho[a * 4 + b] = (di[a * 4 + b] as f64 / td) / denom;
            }
        }
    }
    rho
}

/// Karlin dinucleotide dissimilarity `delta* = (1/16) * sum |rho_a - rho_b| * 1000`.
#[inline]
pub fn karlin_delta(a: &[f64; 16], b: &[f64; 16]) -> f64 {
    let mut s = 0.0;
    for i in 0..16 {
        s += (a[i] - b[i]).abs();
    }
    (s / 16.0) * 1000.0
}

/// Curated hallmark counts extracted from GFF3/Bakta annotations.
#[derive(Debug, Clone, Default)]
pub struct HallmarkCounts {
    pub plasmid: usize,
    pub virus: usize,
    pub chromosome: usize,
    pub mobility: usize,
    pub integron_integrase: usize,
    pub integron_cassette: usize,
    pub plasmid_strong: usize,
    pub virus_strong: usize,
}

/// Classifies a single gene's `gene` symbol, `product`, and `ftype` against curated hallmark sets.
pub fn classify_gene_hallmark(g: &GeneRecord) -> GeneHallmarkClass {
    let ftype_l = g.ftype.to_ascii_lowercase();
    if ftype_l == "trna" || ftype_l == "rrna" {
        return GeneHallmarkClass::Chromosome;
    }

    let prod = g.product.to_ascii_lowercase();
    let gene_sym = g.gene.to_ascii_lowercase();
    let tokens: Vec<&str> = prod
        .split(|c: char| !c.is_ascii_alphanumeric())
        .filter(|t| !t.is_empty())
        .collect();
    let gene_tokens: Vec<&str> = gene_sym
        .split(|c: char| !c.is_ascii_alphanumeric())
        .filter(|t| !t.is_empty())
        .collect();

    let has_tok = |target: &str| tokens.contains(&target) || gene_tokens.contains(&target);

    // Integron-specific markers.
    if prod.contains("integron integrase")
        || has_tok("inti")
        || has_tok("inti1")
        || has_tok("inti2")
        || has_tok("inti3")
    {
        return GeneHallmarkClass::IntegronIntegrase;
    }
    if prod.contains("integron gene cassette") || prod.contains("integron cassette") {
        return GeneHallmarkClass::IntegronCassette;
    }

    // Explicit chromosomal partitioning / housekeeping takes priority over generic ParA/ParB.
    if prod.contains("chromosome-partitioning")
        || prod.contains("chromosome partitioning")
        || prod.contains("chromosome partition")
    {
        return GeneHallmarkClass::Chromosome;
    }

    // Strong phage / viral structural and lysis hallmarks.
    let virus_phrases = [
        "capsid",
        "terminase",
        "portal protein",
        "phage portal",
        "phage tail",
        "tail fiber",
        "tail fibre",
        "tail sheath",
        "tail tube",
        "tail tubular",
        "tail tape",
        "tape measure",
        "tail assembly",
        "tail spike",
        "tail protein",
        "baseplate",
        "endolysin",
        "phage lysin",
        "phage holin",
        "holin",
        "spanin",
        "bacteriophage",
        "prophage",
        "phage head",
        "major head",
        "minor head",
        "head-tail",
        "head maturation",
        "phage protein",
        "phage-like",
        "phage-related",
        "phage integrase",
        "phage antirepressor",
        "phage repressor",
        "virion",
        "prohead",
        "scaffolding protein",
        "collar protein",
        "neck protein",
        "excisionase",
    ];
    if virus_phrases.iter().any(|p| prod.contains(p))
        || has_tok("capsid")
        || has_tok("terminase")
        || has_tok("holin")
        || has_tok("endolysin")
        || has_tok("prophage")
    {
        return GeneHallmarkClass::VirusStrong;
    }

    // Strong plasmid replication, conjugation, mobilization, and stabilization hallmarks.
    let plasmid_strong_phrases = [
        "plasmid replication",
        "plasmid stabilization",
        "plasmid segregation",
        "plasmid partition",
        "plasmid maintenance",
        "plasmid transfer",
        "plasmid mobilization",
        "plasmid-related",
        "plasmid ",
        "relaxase",
        "relaxosome",
        "mobilization protein",
        "mobilisation protein",
        "conjugative",
        "conjugal",
        "conjugation",
        "type iv secretion",
        "replication initiation",
        "replication initiator",
    ];
    let plasmid_gene_toks = [
        "repa", "repb", "repc", "repe", "repf", "repl", "moba", "mobb", "mobc", "mobq", "mobs",
        "traa", "trab", "trac", "trad", "trae", "traf", "trag", "trah", "trai", "traj", "trak",
        "tral", "tram", "tran", "trao", "trap", "traq", "trar", "tras", "trat", "trau", "trav",
        "traw", "trax", "tray", "traz", "trba", "trbb", "trbc", "trbd", "trbe", "trbf", "trbg",
        "trbh", "trbi", "trbj", "trbl", "virb4", "virb11", "vird4", "stba", "stbb", "sopa",
        "sopb", "parm", "parr",
    ];
    if plasmid_strong_phrases.iter().any(|p| prod.contains(p))
        || plasmid_gene_toks.iter().any(|t| has_tok(t))
    {
        return GeneHallmarkClass::PlasmidStrong;
    }

    // Moderate plasmid / addiction / toxin-antitoxin / generic ParA/ParB markers.
    let plasmid_mod_phrases = [
        "toxin-antitoxin",
        "addiction module",
        "antitoxin of",
        "partitioning protein",
    ];
    let plasmid_mod_toks = [
        "para", "parb", "ccda", "ccdb", "pemk", "pemi", "rele", "relb", "mazf", "maze", "higa",
        "higb", "hica", "hicb", "vapb", "vapc",
    ];
    if plasmid_mod_phrases.iter().any(|p| prod.contains(p))
        || plasmid_mod_toks.iter().any(|t| has_tok(t))
    {
        return GeneHallmarkClass::PlasmidModerate;
    }

    // Mobility genes (transposases, IS elements, integrases, recombinases, resolvases).
    if is_mobility_annotation(&prod, &tokens, &gene_tokens) {
        return GeneHallmarkClass::Mobility;
    }

    // Chromosomal housekeeping markers.
    let chrom_phrases = [
        "ribosomal protein",
        "30s ribosomal",
        "50s ribosomal",
        "rna polymerase",
        "dna gyrase",
        "dna topoisomerase",
        "elongation factor",
        "translation initiation factor",
        "trna ligase",
        "trna synthetase",
        "aminoacyl-trna",
        "atp synthase",
        "cell division protein",
        "chaperonin",
        "peptidoglycan",
        "preprotein translocase",
        "chromosomal replication initiator",
    ];
    let chrom_toks = [
        "rpob", "rpoc", "rpoa", "gyra", "gyrb", "reca", "dnaa", "dnag", "dnak", "groel", "groes",
        "fusa", "tuf", "tufa", "infb", "secy", "seca", "ftsz", "mreb", "atpa", "atpd", "nusa",
        "nusg", "rpla", "rplb", "rplc", "rpld", "rple", "rplf", "rpsa", "rpsb", "rpsc", "rpsd",
        "rpse", "rpsf", "lepa",
    ];
    if chrom_phrases.iter().any(|p| prod.contains(p))
        || chrom_toks.iter().any(|t| has_tok(t))
    {
        return GeneHallmarkClass::Chromosome;
    }

    GeneHallmarkClass::Neutral
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GeneHallmarkClass {
    VirusStrong,
    PlasmidStrong,
    PlasmidModerate,
    Mobility,
    IntegronIntegrase,
    IntegronCassette,
    Chromosome,
    Neutral,
}

/// Returns true if a gene annotation represents a mobility element (IslandPath-DIMOB + IS keywords).
pub fn is_mobility_gene(g: &GeneRecord) -> bool {
    let prod = g.product.to_ascii_lowercase();
    let gene_sym = g.gene.to_ascii_lowercase();
    let tokens: Vec<&str> = prod
        .split(|c: char| !c.is_ascii_alphanumeric())
        .filter(|t| !t.is_empty())
        .collect();
    let gene_tokens: Vec<&str> = gene_sym
        .split(|c: char| !c.is_ascii_alphanumeric())
        .filter(|t| !t.is_empty())
        .collect();
    is_mobility_annotation(&prod, &tokens, &gene_tokens)
}

fn is_mobility_annotation(prod: &str, tokens: &[&str], gene_tokens: &[&str]) -> bool {
    let phrases = [
        "transposase",
        "insertion element",
        "insertion sequence",
        "recombinase",
        "resolvase",
        "integrase",
        "transposon",
        "transposable element",
        "excisionase",
        "mobile element",
        "phage",
        "bacteriophage",
        "prophage",
        "relaxase",
        "conjugative",
        "istb",
    ];
    if phrases.iter().any(|p| prod.contains(p)) {
        return true;
    }
    for &t in tokens.iter().chain(gene_tokens.iter()) {
        if t.len() >= 3 && t.starts_with("is") && t[2..].bytes().all(|b| b.is_ascii_digit()) {
            return true;
        }
    }
    false
}

/// Complete extracted feature vector for a single contig.
#[derive(Debug, Clone)]
pub struct ContigFeatures {
    pub id: String,
    pub len: usize,
    pub topology: Topology,
    pub repeat_len: usize,
    #[allow(dead_code)]
    pub gc: f64,
    pub rho: [f64; 16],
    pub karlin_delta_neutral: f64,
    pub local_gc_std: f64,
    pub local_delta_mean: f64,
    pub pal4_oe: f64,
    pub iteron_density: f64,
    pub distant_repeat_density: f64,
    pub n_genes: usize,
    pub coding_density: f64,
    pub gene_density: f64,
    pub mean_gene_len: f64,
    pub short_gene_frac: f64,
    pub strand_switch_rate: f64,
    pub max_same_strand_frac: f64,
    pub overlap_same_strand_frac: f64,
    pub atg_start_frac: f64,
    pub mean_intergenic: f64,
    pub depth_ratio: Option<f64>,
    pub hallmarks: HallmarkCounts,
    pub has_annotations: bool,
    pub genetic_code: u8,
    pub genes: Vec<GeneRecord>,
}

/// Extracts all sequence, structural, ORF/GFF, and hallmark features for one contig.
pub fn extract_contig_features(
    id: &str,
    seq: &[u8],
    annotated_genes: Option<&[GeneRecord]>,
    depth_ratio: Option<f64>,
) -> ContigFeatures {
    let n = seq.len();
    let (topology, repeat_len) = detect_terminal_repeats(seq);

    // Base composition, Karlin rho*, palindromic 4-mer O/E, and repeat/iteron density in one pass.
    let mut mono = [0u64; 4];
    let mut di = [0u64; 16];
    let mut tet = [0u64; 256];
    let mut total_tet = 0u64;
    let mut prev1 = 4usize;
    let mut k4: usize = 0;
    let mut valid_run = 0usize;

    // Direct-mapped L1-cache table for fast short-range iteron (15..=220 bp) and tandem-repeat detection.
    const HT_SIZE: usize = 4096;
    const HT_MASK: usize = HT_SIZE - 1;
    let mut k14: u32 = 0;
    let mut valid14 = 0usize;
    let mut ht_key = [u32::MAX; HT_SIZE];
    let mut ht_pos = [0u32; HT_SIZE];
    let mut iteron_hits = 0usize;
    let mut distant_hits = 0usize;

    for (pos, &b) in seq.iter().enumerate() {
        let idx = base_to_idx(b);
        if idx < 4 {
            mono[idx] += 1;
            mono[3 - idx] += 1;
            if prev1 < 4 {
                di[prev1 * 4 + idx] += 1;
                di[(3 - idx) * 4 + (3 - prev1)] += 1;
            }
            k4 = ((k4 << 2) | idx) & 0xff;
            valid_run += 1;
            if valid_run >= 4 {
                tet[k4] += 1;
                total_tet += 1;
            }

            k14 = ((k14 << 2) | (idx as u32)) & 0x0fff_ffff;
            valid14 += 1;
            if valid14 >= 14 {
                // Skip homopolymer/dinucleotide 14-mers (2-bit period <= 2).
                let is_trivial = (k14 ^ (k14 >> 4)) & 0x00ff_ffff == 0;
                if !is_trivial {
                    let slot = (k14.wrapping_mul(0x9E37_79B1) >> 20) as usize & HT_MASK;
                    if ht_key[slot] == k14 {
                        let dist = pos.saturating_sub(ht_pos[slot] as usize);
                        if (15..=220).contains(&dist) {
                            iteron_hits += 1;
                        } else if (221..=2000).contains(&dist) {
                            distant_hits += 1;
                        }
                    }
                    ht_key[slot] = k14;
                    ht_pos[slot] = pos as u32;
                }
            }
        } else {
            valid_run = 0;
            valid14 = 0;
        }
        prev1 = idx;
    }

    let total_m: u64 = mono.iter().sum();
    let gc = if total_m > 0 {
        (mono[1] + mono[2]) as f64 / total_m as f64
    } else {
        0.5
    };
    let rho = rho_from_counts(&mono, &di);
    let karlin_delta_neutral = karlin_delta(&rho, &[1.0; 16]);
    let pal4_oe = calc_palindrome4_oe(&mono, &di, &tet, total_tet);
    let len_kb = (n as f64 / 1000.0).max(0.1);
    let iteron_density = iteron_hits as f64 / len_kb;
    let distant_repeat_density = distant_hits as f64 / len_kb;

    // Local 1 kb chunk mosaicism (GC std and internal Karlin delta* vs whole contig).
    let (local_gc_std, local_delta_mean) = calc_local_mosaicism(seq, &rho);

    // Gene architecture: use supplied GFF/Bakta annotations when present, otherwise built-in ORF caller.
    let (genes, has_annotations, atg_start_frac, genetic_code) = match annotated_genes {
        Some(glist) if !glist.is_empty() => {
            let mut atg_n = 0usize;
            let mut cds_n = 0usize;
            for g in glist {
                if g.is_cds() && g.start >= 1 && g.end <= n && g.end >= g.start + 2 {
                    cds_n += 1;
                    let is_atg = if g.strand == 1 {
                        &seq[g.start - 1..g.start + 2] == b"ATG"
                    } else {
                        &seq[g.end - 3..g.end] == b"CAT"
                    };
                    if is_atg {
                        atg_n += 1;
                    }
                }
            }
            let frac = if cds_n > 0 {
                atg_n as f64 / cds_n as f64
            } else {
                0.75
            };
            (glist.to_vec(), true, frac, 11u8)
        }
        _ => {
            let (orfs, gcode) = call_orfs_auto(seq);
            let mut atg_n = 0usize;
            let mut complete_n = 0usize;
            let mut recs = Vec::with_capacity(orfs.len());
            for (idx, o) in orfs.iter().enumerate() {
                if !o.is_partial {
                    complete_n += 1;
                    if o.start_is_atg {
                        atg_n += 1;
                    }
                }
                recs.push(o.to_gene_record(idx));
            }
            let frac = if complete_n > 0 {
                atg_n as f64 / complete_n as f64
            } else {
                0.75
            };
            (recs, false, frac, gcode)
        }
    };

    // Hallmark counts (when annotations present).
    let mut hallmarks = HallmarkCounts::default();
    if has_annotations {
        for g in &genes {
            match classify_gene_hallmark(g) {
                GeneHallmarkClass::VirusStrong => {
                    hallmarks.virus += 1;
                    hallmarks.virus_strong += 1;
                }
                GeneHallmarkClass::PlasmidStrong => {
                    hallmarks.plasmid += 1;
                    hallmarks.plasmid_strong += 1;
                }
                GeneHallmarkClass::PlasmidModerate => {
                    hallmarks.plasmid += 1;
                }
                GeneHallmarkClass::Mobility => {
                    hallmarks.mobility += 1;
                }
                GeneHallmarkClass::IntegronIntegrase => {
                    hallmarks.integron_integrase += 1;
                    hallmarks.mobility += 1;
                }
                GeneHallmarkClass::IntegronCassette => {
                    hallmarks.integron_cassette += 1;
                }
                GeneHallmarkClass::Chromosome => {
                    hallmarks.chromosome += 1;
                }
                GeneHallmarkClass::Neutral => {}
            }
        }
    }

    // Gene architecture summary statistics (over CDS features).
    let cds_genes: Vec<&GeneRecord> = genes.iter().filter(|g| g.is_cds()).collect();
    let n_genes = cds_genes.len();
    let (
        coding_density,
        mean_gene_len,
        short_gene_frac,
        strand_switch_rate,
        max_same_strand_frac,
        overlap_same_strand_frac,
        mean_intergenic,
    ) = if n_genes == 0 {
        (0.0, 0.0, 0.0, 0.5, 0.0, 0.0, n as f64)
    } else {
        // Compute merged CDS coverage on [1..=n] for exact coding density.
        let mut covered_bp = 0usize;
        let mut cur_s = cds_genes[0].start;
        let mut cur_e = cds_genes[0].end.min(n);
        let mut sum_len = 0usize;
        let mut short_n = 0usize;

        for (i, g) in cds_genes.iter().enumerate() {
            let gl = g.len();
            sum_len += gl;
            if gl < 450 {
                short_n += 1;
            }
            if i > 0 {
                let gs = g.start;
                let ge = g.end.min(n);
                if gs <= cur_e + 1 {
                    if ge > cur_e {
                        cur_e = ge;
                    }
                } else {
                    covered_bp += cur_e.saturating_sub(cur_s) + 1;
                    cur_s = gs;
                    cur_e = ge;
                }
            }
        }
        covered_bp += cur_e.saturating_sub(cur_s) + 1;

        let mut switches = 0usize;
        let mut cur_run = 1usize;
        let mut max_run = 1usize;
        let mut tight_same = 0usize;
        let mut sum_ig = 0.0f64;

        for i in 1..n_genes {
            let prev = cds_genes[i - 1];
            let curr = cds_genes[i];
            let gap = curr.start as isize - prev.end as isize - 1;
            sum_ig += gap.max(0) as f64;
            if curr.strand != prev.strand {
                switches += 1;
                cur_run = 1;
            } else {
                cur_run += 1;
                if cur_run > max_run {
                    max_run = cur_run;
                }
                if gap <= 15 {
                    tight_same += 1;
                }
            }
        }

        let pairs = (n_genes - 1) as f64;
        let ssr = if n_genes >= 2 {
            switches as f64 / pairs
        } else {
            0.5
        };
        let tight_frac = if n_genes >= 2 {
            tight_same as f64 / pairs
        } else {
            0.0
        };
        let mean_ig = if n_genes >= 2 {
            sum_ig / pairs
        } else {
            (n.saturating_sub(covered_bp)) as f64
        };

        (
            (covered_bp as f64 / n as f64).clamp(0.0, 1.0),
            sum_len as f64 / n_genes as f64,
            short_n as f64 / n_genes as f64,
            ssr,
            max_run as f64 / n_genes as f64,
            tight_frac,
            mean_ig,
        )
    };

    let gene_density = n_genes as f64 / len_kb;

    ContigFeatures {
        id: id.to_string(),
        len: n,
        topology,
        repeat_len,
        gc,
        rho,
        karlin_delta_neutral,
        local_gc_std,
        local_delta_mean,
        pal4_oe,
        iteron_density,
        distant_repeat_density,
        n_genes,
        coding_density,
        gene_density,
        mean_gene_len,
        short_gene_frac,
        strand_switch_rate,
        max_same_strand_frac,
        overlap_same_strand_frac,
        atg_start_frac,
        mean_intergenic,
        depth_ratio,
        hallmarks,
        has_annotations,
        genetic_code,
        genes,
    }
}

/// Markov-1 observed/expected ratio across the 16 palindromic 4-mers (restriction-site avoidance).
fn calc_palindrome4_oe(mono: &[u64; 4], di: &[u64; 16], tet: &[u64; 256], total_tet: u64) -> f64 {
    if total_tet < 200 {
        return 1.0;
    }
    let total_d: u64 = di.iter().sum();
    if total_d == 0 {
        return 1.0;
    }
    // Symmetric transition probabilities P(y|x) from double-stranded dinucleotide counts.
    let mut row_sum = [0.0f64; 4];
    for a in 0..4 {
        let mut s = 0u64;
        for b in 0..4 {
            s += di[a * 4 + b];
        }
        row_sum[a] = s as f64;
    }
    let td = total_d as f64;
    let tf = total_tet as f64;

    let mut sum_obs = 0.0f64;
    let mut sum_exp = 0.0f64;
    for a in 0..4 {
        for b in 0..4 {
            let c = 3 - b;
            let d = 3 - a;
            if row_sum[b] < 1.0 || row_sum[c] < 1.0 || mono[a] == 0 {
                continue;
            }
            let p_ab = di[a * 4 + b] as f64 / td;
            let p_c_given_b = di[b * 4 + c] as f64 / row_sum[b];
            let p_d_given_c = di[c * 4 + d] as f64 / row_sum[c];
            let exp_count = tf * p_ab * p_c_given_b * p_d_given_c;
            let idx = (a << 6) | (b << 4) | (c << 2) | d;
            sum_obs += tet[idx] as f64;
            sum_exp += exp_count;
        }
    }
    if sum_exp > 5.0 {
        (sum_obs / sum_exp).clamp(0.1, 2.5)
    } else {
        1.0
    }
}

/// Computes std-dev of 1 kb window GC and mean 1 kb window Karlin `delta*` vs the whole contig.
fn calc_local_mosaicism(seq: &[u8], contig_rho: &[f64; 16]) -> (f64, f64) {
    let chunk_size = 1000usize;
    let n_chunks = seq.len() / chunk_size;
    if n_chunks < 3 {
        return (0.0, 0.0);
    }
    let mut gcs = Vec::with_capacity(n_chunks);
    let mut delta_sum = 0.0;
    for c in 0..n_chunks {
        let sub = &seq[c * chunk_size..(c + 1) * chunk_size];
        let mut mono = [0u64; 4];
        let mut di = [0u64; 16];
        let mut prev = 4usize;
        for &b in sub {
            let idx = base_to_idx(b);
            if idx < 4 {
                mono[idx] += 1;
                mono[3 - idx] += 1;
                if prev < 4 {
                    di[prev * 4 + idx] += 1;
                    di[(3 - idx) * 4 + (3 - prev)] += 1;
                }
            }
            prev = idx;
        }
        let tm: u64 = mono.iter().sum();
        let gc = if tm > 0 {
            (mono[1] + mono[2]) as f64 / tm as f64
        } else {
            0.5
        };
        gcs.push(gc);
        let sub_rho = rho_from_counts(&mono, &di);
        delta_sum += karlin_delta(&sub_rho, contig_rho);
    }
    let mean_gc = gcs.iter().sum::<f64>() / gcs.len() as f64;
    let var_gc = gcs
        .iter()
        .map(|&g| {
            let d = g - mean_gc;
            d * d
        })
        .sum::<f64>()
        / gcs.len() as f64;
    (var_gc.sqrt(), delta_sum / n_chunks as f64)
}
