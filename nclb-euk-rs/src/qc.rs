//! Fast eukaryotic universal single-copy marker completeness & contamination estimator
//! (`nclb-euk-rs qc` — EukCC / BUSCO-lite essence).
//!
//! Supports two complementary marker modes:
//! 1. External hits (`--hits`): parses HMMER `--tblout` / `--domtblout`, DIAMOND/BLAST tabular,
//!    Bakta `.tsv`, or simple `contig\tmarker` TSV against the embedded 60-family eukaryotic
//!    universal single-copy marker catalog (or custom `--euk-markers <tsv>`).
//! 2. Built-in zero-dependency sequence mode (when `--hits` is omitted): translates all 6 reading
//!    frames on the input FASTA and scans conserved eukaryotic active-site protein motifs across
//!    the 60 universal families alongside assembly and eukaryotic genomic structure statistics.

use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs::{self, File};
use std::io::{BufRead, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::time::Instant;

use crate::features::{base_to_bits, extract_all_features};
use crate::gz::open_maybe_gz;
use crate::io::{
    json_escape, peak_rss_mb, read_contig2bin, read_fasta_filtered_with_all_ids, ContigRecord,
};

#[derive(Debug, Clone)]
pub struct QcArgs {
    pub fasta: Option<PathBuf>,
    pub bins: Option<PathBuf>,
    pub bins_dir: Option<PathBuf>,
    pub hits: Option<PathBuf>,
    pub euk_markers: Option<PathBuf>,
    pub out: PathBuf,
    pub report: Option<PathBuf>,
    pub min_contig_len: usize,
    pub max_evalue: f64,
    pub min_bitscore: f64,
    pub threads: usize,
}

impl Default for QcArgs {
    fn default() -> Self {
        Self {
            fasta: None,
            bins: None,
            bins_dir: None,
            hits: None,
            euk_markers: None,
            out: PathBuf::new(),
            report: None,
            min_contig_len: 500,
            max_evalue: 1e-5,
            min_bitscore: 30.0,
            threads: 2,
        }
    }
}

/// One eukaryotic universal single-copy marker family.
#[derive(Debug, Clone)]
pub struct EukMarkerFamily {
    pub id: String,
    pub symbol: String,
    #[allow(dead_code)]
    pub category: String,
    pub aliases: Vec<String>,
    pub motifs: Vec<String>,
}

/// Curated 60-family eukaryotic universal single-copy marker catalog covering ribosomal proteins,
/// translation elongation/initiation factors, RNA polymerases I/II/III, tubulins, actin, histones,
/// chaperonins, proteasome, DNA replication, spliceosome, tRNA synthetases, and V-ATPase/ATP synthase.
/// Built-in 6-frame motif scanning pairs conserved 7–8 aa motifs with a stop-free ORF length and
/// GC-calibrated random expectation filter (`E <= 1e-3`, or `>= 2` distinct family motifs within
/// 3.5 kb) to bound spurious hits across 10–50 Mb genomes. For highest recall and specificity on
/// large assemblies, supply external HMMER/DIAMOND annotations via `--hits`.
pub fn builtin_euk60_catalog() -> Vec<EukMarkerFamily> {
    let raw: &[(&str, &str, &str, &[&str], &[&str])] = &[
        // --- RNA Polymerases & Transcription (6) ---
        ("EUK01", "RPB1", "transcription", &["KOG0261", "PF00623", "PF04997", "POLR2A", "RPO21", "RPB1"], &["YNADFDGD", "NADFDGDE", "GDEMNMH"]),
        ("EUK02", "RPB2", "transcription", &["KOG0214", "PF00562", "PF04563", "POLR2B", "RPB2"], &["GYNQEDSI", "DGPGGYF", "QEDSIIM"]),
        ("EUK03", "RPB3", "transcription", &["KOG3144", "PF01193", "POLR2C", "RPB3"], &["DPLKIAK", "LDEELAR", "FCTVEEG"]),
        ("EUK04", "RPC1", "transcription", &["KOG0262", "PF04998", "POLR3A", "RPO31", "RPC1"], &["KPPLRGF", "QGGDFGD", "YNADFDGE"]),
        ("EUK05", "RPA1", "transcription", &["KOG0260", "PF04983", "POLR1A", "RPA190", "RPA1"], &["PGEMVGV", "GDGLVHR", "NADFDGDM"]),
        ("EUK06", "TBP", "transcription", &["KOG0461", "PF00352", "SPT15", "TBP"], &["MVTGAKS", "KPKIVLL", "AALRIFA"]),
        // --- Translation Elongation & Initiation Factors (8) ---
        ("EUK07", "EF1A", "translation", &["KOG0052", "PF00009", "PF03143", "EEF1A", "TEF1", "EF1A"], &["GHVDSGK", "DKNMITG", "IGGIGTV"]),
        ("EUK08", "EF2", "translation", &["KOG0467", "PF00679", "PF03764", "EEF2", "EFT1", "EF2"], &["AHVDHGK", "DTPGHVD", "KSTLTDS"]),
        ("EUK09", "EIF2G", "translation", &["KOG0460", "PF00009", "EIF2S3", "GCD11", "EIF2G"], &["GHVDHGKS", "DCPGHAD", "VNKMDLV"]),
        ("EUK10", "EIF4A", "translation", &["KOG0331", "PF00270", "PF00271", "EIF4A1", "TIF1", "EIF4A"], &["AQSGTGK", "VLDEADE", "HRIGRGGR"]),
        ("EUK11", "EIF5B", "translation", &["KOG1144", "PF03144", "EIF5B", "FUN12"], &["DTPGHES", "VNKIDRL", "GHVDHGKT"]),
        ("EUK12", "EIF6", "translation", &["KOG2992", "PF01912", "EIF6", "TIF6"], &["TNDALVH", "GVLLVGT", "PPLGTSI"]),
        ("EUK13", "ERF1", "translation", &["KOG1093", "PF03463", "ETF1", "SUP45", "ERF1"], &["GGQSALR", "NIKSDRV", "TGHYLGI"]),
        ("EUK14", "EIF3I", "translation", &["KOG0273", "PF00400", "EIF3I", "TIF34"], &["GHQGTVT", "WDVRSGK", "GHTGAVW"]),
        // --- Cytoskeleton: Tubulins & Actin (4) ---
        ("EUK15", "TUBA", "cytoskeleton", &["KOG1376", "PF00091", "PF03953", "TUBA1A", "TUB1", "TUBA"], &["FPGQLNA", "VPYPRIH", "FDLMYAK"]),
        ("EUK16", "TUBB", "cytoskeleton", &["KOG1375", "PF00091", "PF03953", "TUBB", "TUB2"], &["FPGQLNS", "MVPFPRL", "VPYPRLH"]),
        ("EUK17", "TUBG", "cytoskeleton", &["KOG1374", "PF00091", "TUBG1", "TUB4", "TUBG"], &["VVQPYNS", "LDFLEKK", "GGGTGSGL"]),
        ("EUK18", "ACT1", "cytoskeleton", &["KOG0676", "PF00022", "ACTB", "ACT1", "ACTIN"], &["VAPEEHP", "DLAGRDL", "SYELPDG", "GDEAQSK"]),
        // --- Chromatin: Histones (4) ---
        ("EUK19", "H2A", "chromatin", &["KOG1757", "PF00125", "HTA1", "H2A"], &["AGLQFPV", "VGRVHRL", "NKKTRII"]),
        ("EUK20", "H2B", "chromatin", &["KOG1756", "PF00125", "HTB1", "H2B"], &["KAMGIMN", "EIQTAVR", "HAVSEGT"]),
        ("EUK21", "H3", "chromatin", &["KOG1746", "PF00125", "HHT1", "H3"], &["APATGGV", "KSTGGKA", "RFQSAAI", "DIQLARR"]),
        ("EUK22", "H4", "chromatin", &["KOG1758", "PF00125", "HHF1", "H4"], &["DNIQGIT", "KPAIRRL", "KRHRKVL", "ISGLIYE"]),
        // --- Universal Eukaryotic Ribosomal Proteins (16) ---
        ("EUK23", "RPL2", "ribosome", &["KOG0898", "PF00181", "RPL8", "RPL2A", "RPL2"], &["GGRNGKG", "VRGTAMN", "GRVIRGQ"]),
        ("EUK24", "RPL3", "ribosome", &["KOG0831", "PF00297", "RPL3"], &["HGHRVGW", "IGWHPAG", "KGYGSVV"]),
        ("EUK25", "RPL4", "ribosome", &["KOG1541", "PF00573", "RPL4A", "RPL4"], &["GGKGRFG", "APVVRGG", "KGTGRAR"]),
        ("EUK26", "RPL5", "ribosome", &["KOG0884", "PF00861", "RPL5"], &["FGINMDE", "GYGNHQH", "VFLGAKG"]),
        ("EUK27", "RPL10", "ribosome", &["KOG0859", "PF00826", "RPL10"], &["RPKCYRF", "VAFSVAR", "RGRIGRH"]),
        ("EUK28", "RPL11", "ribosome", &["KOG1749", "PF00281", "RPL11A", "RPL11"], &["VKLGAKG", "IRVRELE", "GYGKKGN"]),
        ("EUK29", "RPL15", "ribosome", &["KOG1697", "PF00827", "RPL15A", "RPL15"], &["GAYKYLE", "HGFLARM", "RPYGKKV"]),
        ("EUK30", "RPL18", "ribosome", &["KOG1699", "PF00828", "RPL18A", "RPL18"], &["MGIDLID", "VRYLNPD", "TVVGVKG"]),
        ("EUK31", "RPL23", "ribosome", &["KOG1750", "PF00276", "RPL23A", "RPL23"], &["RGVAMNP", "VGKGHKF", "TGGKMGK"]),
        ("EUK32", "RPS2", "ribosome", &["KOG0897", "PF00164", "RPS2"], &["GKTNVGV", "MPVGTKK", "VGRVFEV"]),
        ("EUK33", "RPS3", "ribosome", &["KOG0889", "PF00189", "RPS3"], &["GLKIGRI", "ADGYEGV", "TPYGEKK"]),
        ("EUK34", "RPS4", "ribosome", &["KOG1628", "PF00900", "RPS4A", "RPS4"], &["GPKKHLK", "RMGNVGD", "VVDVPGH"]),
        ("EUK35", "RPS5", "ribosome", &["KOG0409", "PF00177", "RPS5"], &["TGRKGAV", "VAIKGRK", "GGKTFGA"]),
        ("EUK36", "RPS8", "ribosome", &["KOG1669", "PF01201", "RPS8A", "RPS8"], &["MGISRDS", "KTRKKGA", "GGKRVGK"]),
        ("EUK37", "RPS11", "ribosome", &["KOG1751", "PF00411", "RPS11A", "RPS11"], &["VRDVTGP", "KCPFTGN", "GRVKRGV"]),
        ("EUK38", "RPS15", "ribosome", &["KOG1755", "PF00312", "RPS15"], &["GKTKRRK", "RGLKFGK", "HSRKAGV"]),
        // --- Chaperonins & Protein Folding (5) ---
        ("EUK39", "HSP70", "chaperone", &["KOG0101", "PF00012", "HSPA1", "SSA1", "HSP70"], &["DLGGGTFD", "GIDLGTTY", "IVLVGGST", "TVPAYFND"]),
        ("EUK40", "HSP90", "chaperone", &["KOG0019", "PF00183", "HSP90AA", "HSC82", "HSP90"], &["IGQFGVGF", "GVGFYSAY", "LGTIAKSG", "IKLYVRRV"]),
        ("EUK41", "CCT2", "chaperone", &["KOG0357", "PF00118", "CCT2"], &["TITNDGAT", "LGPKGMDK", "GDGTTTSV"]),
        ("EUK42", "CCT4", "chaperone", &["KOG0359", "PF00118", "CCT4"], &["VTNDGATI", "KIGGDDK", "GDGTTTSL"]),
        ("EUK43", "CCT8", "chaperone", &["KOG0363", "PF00118", "CCT8"], &["PGGGATEI", "KVGADGV", "GDGTTTSA"]),
        // --- Proteasome & Ubiquitin (4) ---
        ("EUK44", "UBA1", "ubiquitin", &["KOG2013", "PF00899", "PF10585", "UBA1"], &["GVGGIGC", "CTVTLLG", "GAAIGTG"]),
        ("EUK45", "RPT1", "proteasome", &["KOG0728", "PF00004", "PSMC2", "RPT1"], &["IIDEIDSI", "RPGRLDRK", "GPPGTGKT"]),
        ("EUK46", "RPT2", "proteasome", &["KOG0729", "PF00004", "PSMC1", "RPT2"], &["LIDEIDSI", "RPGRLDRI", "GPPGTGKS"]),
        ("EUK47", "PRE6", "proteasome", &["KOG0173", "PF00227", "PSMA4", "PRE6"], &["FSPDGRL", "TTFSPEG", "GTTVLGI"]),
        // --- DNA Replication & Spliceosome (6) ---
        ("EUK48", "MCM2", "replication", &["KOG0477", "PF00493", "MCM2"], &["IDEFDKMN", "GDPGTGK", "TSRFDVLC"]),
        ("EUK49", "MCM4", "replication", &["KOG0479", "PF00493", "MCM4"], &["IDEFDKMS", "GDPGTSKS", "TSRFDILC"]),
        ("EUK50", "MCM6", "replication", &["KOG0481", "PF00493", "MCM6"], &["IDEFDKMD", "GDPGTSKA", "TSRFDVLA"]),
        ("EUK51", "PCNA", "replication", &["KOG1908", "PF00705", "POL30", "PCNA"], &["DSSHVSL", "KFDASFE", "LAPKIED"]),
        ("EUK52", "PRP8", "spliceosome", &["KOG1795", "PF08082", "PF10599", "PRPF8", "PRP8"], &["KPLVFLG", "RPPGGKI", "GHPGRKI", "FVDGVLV"]),
        ("EUK53", "SF3B1", "spliceosome", &["KOG1098", "PF02985", "SF3B1", "HSH155"], &["VRQAAAL", "KLLPLLN", "DEVRQAA"]),
        // --- Core Metabolism, Energy & tRNA Synthetases (7) ---
        ("EUK54", "ATP1", "energy", &["KOG1351", "PF00006", "ATP5F1A", "ATP1"], &["GDRQTGKT", "PAINVGLS", "GGAGVGKT"]),
        ("EUK55", "ATP2", "energy", &["KOG1350", "PF00006", "ATP5F1B", "ATP2"], &["FTQAGSE", "VGKTVLIM", "GGAGVGKV"]),
        ("EUK56", "VMA1", "energy", &["KOG1352", "PF00006", "ATP6V1A", "VMA1"], &["GAFGCGK", "PGPFGSG", "YPPINVL"]),
        ("EUK57", "VMA2", "energy", &["KOG1353", "PF00006", "ATP6V1B", "VMA2"], &["PHNAAIF", "TDVSSIY", "GYVPGYK"]),
        ("EUK58", "PGK1", "metabolism", &["KOG1367", "PF00162", "PGK1"], &["RVDFNVP", "IGGGDSV", "WNGPMGV"]),
        ("EUK59", "ENO1", "metabolism", &["KOG2670", "PF00113", "PF03952", "ENO1"], &["SGETEDT", "LDDLLVT", "SHRSGET"]),
        ("EUK60", "VARS", "trna_synth", &["KOG0436", "PF00133", "VARS1", "VAS1", "VARS"], &["PPPNVTG", "KMSKSKG", "HIGHLVR"]),
    ];

    raw.iter()
        .map(|(id, sym, cat, aliases, motifs)| EukMarkerFamily {
            id: (*id).to_string(),
            symbol: (*sym).to_string(),
            category: (*cat).to_string(),
            aliases: aliases.iter().map(|s| s.to_ascii_uppercase()).collect(),
            motifs: motifs.iter().map(|s| s.to_ascii_uppercase()).collect(),
        })
        .collect()
}

/// Loads custom eukaryotic marker definitions from a TSV file:
/// `family_id\tgene_symbol\tcategory\tcomma_aliases\tcomma_motifs` (columns 3..5 optional).
pub fn load_custom_markers(path: &Path) -> Result<Vec<EukMarkerFamily>, String> {
    let mut reader = open_maybe_gz(path)?;
    let mut out = Vec::new();
    let mut line = String::new();
    let mut first = true;

    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| format!("error reading markers {}: {}", path.display(), e))?;
        if n == 0 {
            break;
        }
        let t = line.trim();
        if t.is_empty() || t.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = t.split('\t').collect();
        if first {
            first = false;
            if cols[0].eq_ignore_ascii_case("family_id") || cols[0].eq_ignore_ascii_case("marker_id")
            {
                continue;
            }
        }
        let id = cols[0].trim().to_string();
        let sym = cols
            .get(1)
            .map(|s| s.trim())
            .filter(|s| !s.is_empty())
            .unwrap_or(&id)
            .to_string();
        let cat = cols
            .get(2)
            .map(|s| s.trim())
            .filter(|s| !s.is_empty())
            .unwrap_or("universal")
            .to_string();
        let mut aliases: Vec<String> = cols
            .get(3)
            .map(|s| {
                s.split(',')
                    .map(|x| x.trim().to_ascii_uppercase())
                    .filter(|x| !x.is_empty())
                    .collect()
            })
            .unwrap_or_default();
        aliases.push(id.to_ascii_uppercase());
        aliases.push(sym.to_ascii_uppercase());
        aliases.sort();
        aliases.dedup();
        let motifs: Vec<String> = cols
            .get(4)
            .map(|s| {
                s.split(',')
                    .map(|x| x.trim().to_ascii_uppercase())
                    .filter(|x| x.len() >= 5)
                    .collect()
            })
            .unwrap_or_default();
        out.push(EukMarkerFamily {
            id,
            symbol: sym,
            category: cat,
            aliases,
            motifs,
        });
    }

    if out.is_empty() {
        return Err(format!("no marker families found in {}", path.display()));
    }
    Ok(out)
}

/// Quality metrics for one eukaryotic MAG / bin.
#[derive(Debug, Clone)]
pub struct BinQcRow {
    pub bin_id: String,
    pub n_contigs: usize,
    pub size_bp: u64,
    pub n50: u32,
    pub l50: usize,
    pub max_contig: u32,
    pub gc_pct: f64,
    pub cpg_oe: f64,
    pub coding_density: f64,
    pub codon_periodicity: f64,
    pub intron_proxy: f64,
    pub markers_total: usize,
    pub markers_found: usize,
    pub markers_single: usize,
    pub markers_dup: usize,
    pub completeness_pct: f64,
    pub contamination_pct: f64,
    pub quality_tier: &'static str,
    pub marker_source: String,
}

pub fn run_qc(args: &QcArgs) -> Result<(), String> {
    let t0 = Instant::now();
    let catalog = match &args.euk_markers {
        Some(p) => load_custom_markers(p)?,
        None => builtin_euk60_catalog(),
    };

    // Assemble per-bin contig groups from either `--bins-dir`, `--fasta + --bins`, or single `--fasta`.
    // Record every unfiltered input contig ID so exact hit attribution stays independent of min_contig_len.
    let mut bin_records: BTreeMap<String, Vec<ContigRecord>> = BTreeMap::new();
    let mut all_known_contigs: HashSet<String> = HashSet::new();
    if let Some(ref bdir) = args.bins_dir {
        let mut entries: Vec<PathBuf> = fs::read_dir(bdir)
            .map_err(|e| format!("failed to read {}: {}", bdir.display(), e))?
            .filter_map(|e| e.ok().map(|x| x.path()))
            .filter(|p| {
                let s = p.to_string_lossy().to_ascii_lowercase();
                s.ends_with(".fa")
                    || s.ends_with(".fna")
                    || s.ends_with(".fasta")
                    || s.ends_with(".fa.gz")
                    || s.ends_with(".fna.gz")
                    || s.ends_with(".fasta.gz")
            })
            .collect();
        entries.sort();
        for p in entries {
            let fname = p
                .file_name()
                .and_then(|s| s.to_str())
                .unwrap_or("bin")
                .to_string();
            let bid = fname
                .trim_end_matches(".gz")
                .trim_end_matches(".fasta")
                .trim_end_matches(".fna")
                .trim_end_matches(".fa")
                .to_string();
            let (recs, _) = read_fasta_filtered_with_all_ids(
                &p,
                args.min_contig_len,
                None,
                Some(&mut all_known_contigs),
            )?;
            if !recs.is_empty() {
                bin_records.insert(bid, recs);
            }
        }
    } else if let Some(ref fasta_path) = args.fasta {
        if let Some(ref bins_path) = args.bins {
            let pairs = read_contig2bin(bins_path)?;
            let mut c2b: HashMap<String, String> = HashMap::with_capacity(pairs.len());
            let mut allow: HashSet<String> = HashSet::with_capacity(pairs.len());
            for (c, b) in pairs {
                all_known_contigs.insert(c.clone());
                allow.insert(c.clone());
                c2b.insert(c, b);
            }
            let (recs, _) = read_fasta_filtered_with_all_ids(
                fasta_path,
                args.min_contig_len,
                Some(&allow),
                Some(&mut all_known_contigs),
            )?;
            for r in recs {
                if let Some(b) = c2b.get(&r.id) {
                    bin_records.entry(b.clone()).or_default().push(r);
                }
            }
        } else {
            let bid = fasta_path
                .file_stem()
                .and_then(|s| s.to_str())
                .unwrap_or("genome")
                .to_string();
            let (recs, _) = read_fasta_filtered_with_all_ids(
                fasta_path,
                args.min_contig_len,
                None,
                Some(&mut all_known_contigs),
            )?;
            bin_records.insert(bid, recs);
        }
    } else {
        return Err("qc requires either --fasta or --bins-dir".to_string());
    }

    // Parse optional external hits (`--hits`) preserving multi-family aliases and raw target IDs.
    let external_hits: Option<ExternalHits> = match &args.hits {
        Some(p) => Some(parse_external_hits_with_thresholds(
            p,
            &catalog,
            args.max_evalue,
            args.min_bitscore,
        )?),
        None => None,
    };

    let marker_source = if external_hits.is_some() {
        "external_hits".to_string()
    } else {
        format!("builtin_{}", catalog.len())
    };

    let mut rows: Vec<BinQcRow> = Vec::with_capacity(bin_records.len());
    for (bid, recs) in &bin_records {
        let row = score_bin_qc_with_known(
            bid,
            recs,
            &catalog,
            external_hits.as_ref(),
            Some(&all_known_contigs),
            &marker_source,
            args.threads,
        );
        rows.push(row);
    }

    write_qc_tsv(&args.out, &rows)?;
    let elapsed = t0.elapsed().as_secs_f64();
    let rss = peak_rss_mb();

    if let Some(ref rpath) = args.report {
        write_qc_report(rpath, &rows, catalog.len(), &marker_source, elapsed, rss)?;
    }

    let n_hq = rows.iter().filter(|r| r.quality_tier == "HQ").count();
    let n_mq = rows
        .iter()
        .filter(|r| r.quality_tier == "HQ" || r.quality_tier == "MQ")
        .count();
    eprintln!(
        "[nclb-euk-rs qc] bins={} markers={} ({}) | HQ={} MQ+HQ={} | wall={:.3}s | peak_rss={:.1} MB",
        rows.len(),
        catalog.len(),
        marker_source,
        n_hq,
        n_mq,
        elapsed,
        rss,
    );

    Ok(())
}

/// One deduplicated external gene hit mapping to one or more candidate marker families.
#[derive(Debug, Clone)]
pub struct ExternalGeneHit {
    pub raw_target: String,
    pub gene_key: String,
    /// Sorted, deduplicated candidate marker family indices matched by this gene.
    pub candidates: Vec<usize>,
}

/// Parsed external marker hits indexed by candidate contig IDs for unambiguous contig matching.
#[derive(Debug, Clone)]
pub struct ExternalHits {
    pub hits: Vec<ExternalGeneHit>,
    by_key: HashMap<String, Vec<usize>>,
}

impl ExternalHits {
    fn from_hits(hits: Vec<ExternalGeneHit>) -> Self {
        let mut by_key: HashMap<String, Vec<usize>> = HashMap::new();
        for (hi, h) in hits.iter().enumerate() {
            for key in candidate_contig_ids(&h.raw_target) {
                by_key.entry(key).or_default().push(hi);
            }
        }
        Self { hits, by_key }
    }

    fn hits_for_bin<'a>(
        &'a self,
        recs: &[ContigRecord],
        all_known: Option<&HashSet<String>>,
    ) -> Vec<&'a ExternalGeneHit> {
        let bin_ids: HashSet<&str> = recs.iter().map(|r| r.id.as_str()).collect();
        let mut cand_idxs: Vec<usize> = Vec::new();
        for r in recs {
            if let Some(idxs) = self.by_key.get(&r.id) {
                cand_idxs.extend_from_slice(idxs);
            }
        }
        cand_idxs.sort_unstable();
        cand_idxs.dedup();

        let mut matched = Vec::with_capacity(cand_idxs.len());
        for hi in cand_idxs {
            let h = &self.hits[hi];
            for key in candidate_contig_ids(&h.raw_target) {
                let is_known = match all_known {
                    Some(known) => known.contains(&key),
                    None => bin_ids.contains(key.as_str()),
                };
                if is_known {
                    if bin_ids.contains(key.as_str()) {
                        matched.push(h);
                    }
                    break;
                }
            }
        }
        matched
    }
}

/// Scores one bin's eukaryotic genomic statistics and universal marker completeness/contamination.
#[cfg(test)]
pub fn score_bin_qc(
    bid: &str,
    recs: &[ContigRecord],
    catalog: &[EukMarkerFamily],
    external_hits: Option<&ExternalHits>,
    marker_source: &str,
    threads: usize,
) -> BinQcRow {
    score_bin_qc_with_known(bid, recs, catalog, external_hits, None, marker_source, threads)
}

fn score_bin_qc_with_known(
    bid: &str,
    recs: &[ContigRecord],
    catalog: &[EukMarkerFamily],
    external_hits: Option<&ExternalHits>,
    all_known: Option<&HashSet<String>>,
    marker_source: &str,
    threads: usize,
) -> BinQcRow {
    let feats = extract_all_features(recs, threads);
    let mut lens: Vec<u32> = feats.iter().map(|f| f.len).collect();
    lens.sort_unstable_by(|a, b| b.cmp(a));
    let size_bp: u64 = lens.iter().map(|&l| l as u64).sum();
    let max_contig = lens.first().copied().unwrap_or(0);

    let half = (size_bp + 1) / 2;
    let mut acc = 0u64;
    let mut n50 = 0u32;
    let mut l50 = 0usize;
    for (i, &l) in lens.iter().enumerate() {
        acc += l as u64;
        if acc >= half {
            n50 = l;
            l50 = i + 1;
            break;
        }
    }

    let w_sum = size_bp.max(1) as f64;
    let mut gc = 0.0;
    let mut cpg = 0.0;
    let mut cd = 0.0;
    let mut per = 0.0;
    let mut intr = 0.0;
    for f in &feats {
        let w = f.len as f64;
        gc += w * f.gc as f64;
        cpg += w * f.cpg_oe as f64;
        cd += w * f.coding_density as f64;
        per += w * f.codon_periodicity as f64;
        intr += w * f.intron_proxy as f64;
    }

    // Count hits per marker family across contigs in this bin.
    let mut fam_counts = vec![0usize; catalog.len()];
    if let Some(hit_table) = external_hits {
        let bin_hits = hit_table.hits_for_bin(recs, all_known);
        let mut shared_hits: Vec<&ExternalGeneHit> = Vec::new();
        for h in bin_hits {
            if h.candidates.len() == 1 {
                fam_counts[h.candidates[0]] += 1;
            } else if h.candidates.len() > 1 {
                shared_hits.push(h);
            }
        }
        // Assign shared-alias hits (e.g. Pfam accessions shared across paralogous families)
        // narrowest candidate sets first, filling the least-represented family in each group
        // so distinct genes carrying a shared Pfam do not collapse into one family.
        shared_hits.sort_by(|a, b| {
            a.candidates
                .len()
                .cmp(&b.candidates.len())
                .then_with(|| a.candidates.cmp(&b.candidates))
                .then_with(|| a.gene_key.cmp(&b.gene_key))
        });
        for h in shared_hits {
            if let Some(&best_fi) = h
                .candidates
                .iter()
                .min_by_key(|&&fi| (fam_counts[fi], fi))
            {
                fam_counts[best_fi] += 1;
            }
        }
    } else {
        // Built-in 6-frame translated motif scan across contigs with GC/ORF expectation guard.
        let bin_gc = (gc / w_sum).clamp(0.15, 0.85);
        let motif_counts = scan_motifs_parallel(recs, catalog, size_bp, bin_gc, threads);
        for (fi, &c) in motif_counts.iter().enumerate() {
            fam_counts[fi] = c;
        }
    }

    let markers_total = catalog.len().max(1);
    let mut markers_found = 0usize;
    let mut markers_single = 0usize;
    let mut markers_dup = 0usize;
    let mut extra_copies = 0usize;
    for &c in &fam_counts {
        if c >= 1 {
            markers_found += 1;
            if c == 1 {
                markers_single += 1;
            } else {
                markers_dup += 1;
                extra_copies += c - 1;
            }
        }
    }

    let completeness_pct = (markers_found as f64 / markers_total as f64) * 100.0;
    let contamination_pct = (extra_copies as f64 / markers_total as f64) * 100.0;
    let quality_tier = if completeness_pct >= 90.0 && contamination_pct <= 5.0 {
        "HQ"
    } else if completeness_pct >= 50.0 && contamination_pct <= 10.0 {
        "MQ"
    } else {
        "LQ"
    };

    BinQcRow {
        bin_id: bid.to_string(),
        n_contigs: recs.len(),
        size_bp,
        n50,
        l50,
        max_contig,
        gc_pct: (gc / w_sum) * 100.0,
        cpg_oe: cpg / w_sum,
        coding_density: cd / w_sum,
        codon_periodicity: per / w_sum,
        intron_proxy: intr / w_sum,
        markers_total,
        markers_found,
        markers_single,
        markers_dup,
        completeness_pct,
        contamination_pct,
        quality_tier,
        marker_source: marker_source.to_string(),
    }
}

/// Parses external HMMER (`tblout`/`domtblout`), DIAMOND/BLAST tabular, Bakta TSV, or 2-col TSV hits
/// with default significance thresholds (`max_evalue = 1e-5`, `min_bitscore = 30.0`).
#[cfg(test)]
pub fn parse_external_hits(
    path: &Path,
    catalog: &[EukMarkerFamily],
) -> Result<ExternalHits, String> {
    parse_external_hits_with_thresholds(path, catalog, 1e-5, 30.0)
}

/// Parses external HMMER (`tblout`/`domtblout`), DIAMOND/BLAST tabular, Bakta TSV, or 2-col TSV hits,
/// filtering rows by `max_evalue` and `min_bitscore` when those columns are present.
pub fn parse_external_hits_with_thresholds(
    path: &Path,
    catalog: &[EukMarkerFamily],
    max_evalue: f64,
    min_bitscore: f64,
) -> Result<ExternalHits, String> {
    if !max_evalue.is_finite() || max_evalue < 0.0 {
        return Err(format!(
            "invalid max_evalue '{}': must be finite and >= 0",
            max_evalue
        ));
    }
    if !min_bitscore.is_finite() {
        return Err(format!(
            "invalid min_bitscore '{}': must be finite",
            min_bitscore
        ));
    }

    // Build multi-family alias lookup table (case-insensitive, stripping Pfam `.version` suffixes).
    let mut alias_map: HashMap<String, Vec<usize>> = HashMap::new();
    for (idx, fam) in catalog.iter().enumerate() {
        for key in std::iter::once(fam.id.as_str())
            .chain(std::iter::once(fam.symbol.as_str()))
            .chain(fam.aliases.iter().map(|s| s.as_str()))
        {
            let norm = normalize_marker_token(key);
            let entry = alias_map.entry(norm).or_default();
            if !entry.contains(&idx) {
                entry.push(idx);
            }
        }
    }
    for v in alias_map.values_mut() {
        v.sort_unstable();
        v.dedup();
    }

    let mut reader = open_maybe_gz(path)?;
    let mut line = String::new();
    // Deduplicate and narrow overlapping family candidate sets per `(raw_target, gene_key)`.
    let mut per_gene: HashMap<(String, String), Vec<Vec<usize>>> = HashMap::new();
    let mut gene_order: Vec<(String, String)> = Vec::new();
    let mut format_hint: Option<ExternalHitFormat> = None;
    let mut line_no: usize = 0;

    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| format!("error reading hits {}: {}", path.display(), e))?;
        if n == 0 {
            break;
        }
        line_no += 1;
        let t = line.trim();
        if t.is_empty() {
            continue;
        }
        if t.starts_with('#') {
            if t.contains("hmm coord") || (t.contains("tlen") && t.contains("qlen")) {
                format_hint = Some(ExternalHitFormat::HmmerDomtblout);
            } else if t.contains("target name") && t.contains("full sequence") {
                format_hint = Some(ExternalHitFormat::HmmerTblout);
            }
            continue;
        }

        // Support both tab-delimited (DIAMOND/Bakta/2-col TSV) and whitespace-delimited (HMMER tblout/domtblout).
        let is_tab = t.contains('\t');
        let cols: Vec<&str> = if is_tab {
            t.split('\t').collect()
        } else {
            t.split_whitespace().collect()
        };
        if cols.len() < 2 {
            return Err(format!(
                "{} line {}: expected at least 2 columns, found {}",
                path.display(),
                line_no,
                cols.len()
            ));
        }
        // Skip header rows.
        if cols[0].eq_ignore_ascii_case("contig")
            || cols[0].eq_ignore_ascii_case("contig_id")
            || cols[0].eq_ignore_ascii_case("#sequence")
            || cols[0].eq_ignore_ascii_case("sequence_id")
        {
            continue;
        }

        let raw_target = cols[0].to_string();
        let mut gene_key = raw_target.clone();
        let mut line_matches: Vec<&Vec<usize>> = Vec::new();

        if is_tab && cols.len() >= 7 && cols[1].eq_ignore_ascii_case("cds") {
            // Bakta TSV row: check Gene (col 6) and DbXrefs (col 8).
            gene_key = cols.get(5).copied().unwrap_or(cols[0]).to_string();
            for &ci in &[6usize, 8usize] {
                if let Some(toks) = cols.get(ci) {
                    for tok in toks.split(|c: char| c == ',' || c == ':' || c == ' ' || c == ';') {
                        if let Some(fams) = alias_map.get(&normalize_marker_token(tok)) {
                            line_matches.push(fams);
                        }
                    }
                }
            }
        } else if cols.len() <= 4 && format_hint.is_none() {
            // Generic 2–4 column TSV (`contig_or_gene \t marker`).
            for &ci in &[1usize, 2usize, 3usize] {
                if let Some(&raw_tok) = cols.get(ci) {
                    collect_token_matches(raw_tok, &alias_map, &mut line_matches);
                }
            }
        } else if matches!(format_hint, Some(ExternalHitFormat::HmmerDomtblout))
            || is_hmmer_domtblout_schema(&cols)
        {
            // HMMER3 domtblout: query_name col 3, query_acc col 4, full E-value col 6, full score col 7.
            if cols.len() < 21 {
                return Err(format!(
                    "{} line {}: expected at least 21 columns for HMMER domtblout row, found {}",
                    path.display(),
                    line_no,
                    cols.len()
                ));
            }
            let tlen = parse_hit_pos_usize(cols[2], "tlen", path, line_no)?;
            let qlen = parse_hit_pos_usize(cols[5], "qlen", path, line_no)?;
            let evalue = parse_hit_nonneg_f64(cols[6], "full E-value", path, line_no)?;
            let bitscore = parse_hit_finite_f64(cols[7], "full score", path, line_no)?;
            let _bias = parse_hit_finite_f64(cols[8], "full bias", path, line_no)?;
            let dom_num = parse_hit_pos_usize(cols[9], "domain index", path, line_no)?;
            let dom_of = parse_hit_pos_usize(cols[10], "domain count", path, line_no)?;
            if dom_num > dom_of {
                return Err(format!(
                    "{} line {}: domain index {} exceeds domain count {}",
                    path.display(),
                    line_no,
                    dom_num,
                    dom_of
                ));
            }
            let hmm_from = parse_hit_pos_usize(cols[15], "hmm_from", path, line_no)?;
            let hmm_to = parse_hit_pos_usize(cols[16], "hmm_to", path, line_no)?;
            let ali_from = parse_hit_pos_usize(cols[17], "ali_from", path, line_no)?;
            let ali_to = parse_hit_pos_usize(cols[18], "ali_to", path, line_no)?;
            let env_from = parse_hit_pos_usize(cols[19], "env_from", path, line_no)?;
            let env_to = parse_hit_pos_usize(cols[20], "env_to", path, line_no)?;
            if hmm_to < hmm_from || hmm_to > qlen {
                return Err(format!(
                    "{} line {}: hmm coordinates {}..{} out of qlen bounds 1..={}",
                    path.display(),
                    line_no,
                    hmm_from,
                    hmm_to,
                    qlen
                ));
            }
            if ali_to < ali_from || ali_to > tlen || env_to < env_from || env_to > tlen {
                return Err(format!(
                    "{} line {}: alignment/envelope coordinates out of tlen bounds 1..={}",
                    path.display(),
                    line_no,
                    tlen
                ));
            }
            if evalue > max_evalue || bitscore < min_bitscore {
                continue;
            }
            for &ci in &[3usize, 4usize] {
                collect_token_matches(cols[ci], &alias_map, &mut line_matches);
            }
        } else if !matches!(format_hint, Some(ExternalHitFormat::HmmerTblout))
            && is_blast_m8_schema(&cols)
        {
            // DIAMOND / BLAST tabular (outfmt 6): E-value col 10, bitscore col 11, subject col 1.
            let _pident = parse_hit_finite_f64(cols[2], "pident", path, line_no)?;
            let evalue = parse_hit_nonneg_f64(cols[10], "E-value", path, line_no)?;
            let bitscore = parse_hit_finite_f64(cols[11], "bitscore", path, line_no)?;
            if evalue > max_evalue || bitscore < min_bitscore {
                continue;
            }
            collect_token_matches(cols[1], &alias_map, &mut line_matches);
        } else if matches!(format_hint, Some(ExternalHitFormat::HmmerTblout))
            || is_hmmer_tblout_schema(&cols)
        {
            // HMMER3 tblout: query_name col 2, query_acc col 3, full E-value col 4, optional full score col 5.
            if cols.len() < 5 {
                return Err(format!(
                    "{} line {}: expected at least 5 columns for HMMER tblout row, found {}",
                    path.display(),
                    line_no,
                    cols.len()
                ));
            }
            let evalue = parse_hit_nonneg_f64(cols[4], "E-value", path, line_no)?;
            let bitscore = if let Some(&sc_str) = cols.get(5) {
                Some(parse_hit_finite_f64(sc_str, "bitscore", path, line_no)?)
            } else {
                None
            };
            if evalue > max_evalue || bitscore.map(|sc| sc < min_bitscore).unwrap_or(false) {
                continue;
            }
            for &ci in &[2usize, 3usize] {
                if let Some(&raw_tok) = cols.get(ci) {
                    collect_token_matches(raw_tok, &alias_map, &mut line_matches);
                }
            }
        } else {
            return Err(format!(
                "{} line {}: malformed or unrecognized external hits row ({} columns)",
                path.display(),
                line_no,
                cols.len()
            ));
        }

        if let Some(cands) = resolve_line_candidates(&line_matches) {
            let key = (raw_target, gene_key);
            if !per_gene.contains_key(&key) {
                gene_order.push(key.clone());
            }
            let groups = per_gene.entry(key).or_default();
            merge_candidate_group(groups, cands);
        }
    }

    let mut hits = Vec::new();
    for key in gene_order {
        if let Some(groups) = per_gene.remove(&key) {
            for cands in groups {
                hits.push(ExternalGeneHit {
                    raw_target: key.0.clone(),
                    gene_key: key.1.clone(),
                    candidates: cands,
                });
            }
        }
    }

    Ok(ExternalHits::from_hits(hits))
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum ExternalHitFormat {
    HmmerDomtblout,
    HmmerTblout,
}

fn parse_hit_finite_f64(tok: &str, field: &str, path: &Path, line_no: usize) -> Result<f64, String> {
    let v = tok.parse::<f64>().map_err(|_| {
        format!(
            "{} line {}: invalid {} '{}'",
            path.display(),
            line_no,
            field,
            tok
        )
    })?;
    if !v.is_finite() {
        return Err(format!(
            "{} line {}: {} must be finite (got '{}')",
            path.display(),
            line_no,
            field,
            tok
        ));
    }
    Ok(v)
}

fn parse_hit_nonneg_f64(tok: &str, field: &str, path: &Path, line_no: usize) -> Result<f64, String> {
    let v = parse_hit_finite_f64(tok, field, path, line_no)?;
    if v < 0.0 {
        return Err(format!(
            "{} line {}: {} must be >= 0 (got '{}')",
            path.display(),
            line_no,
            field,
            tok
        ));
    }
    Ok(v)
}

fn parse_hit_pos_usize(tok: &str, field: &str, path: &Path, line_no: usize) -> Result<usize, String> {
    let v = tok.parse::<usize>().map_err(|_| {
        format!(
            "{} line {}: invalid {} '{}'",
            path.display(),
            line_no,
            field,
            tok
        )
    })?;
    if v == 0 {
        return Err(format!(
            "{} line {}: {} must be >= 1 (got 0)",
            path.display(),
            line_no,
            field
        ));
    }
    Ok(v)
}

fn is_hmmer_domtblout_schema(cols: &[&str]) -> bool {
    cols.len() >= 21
        && cols[2].parse::<usize>().is_ok()
        && cols[5].parse::<usize>().is_ok()
        && cols[9].parse::<usize>().is_ok()
        && cols[10].parse::<usize>().is_ok()
}

fn is_blast_m8_schema(cols: &[&str]) -> bool {
    cols.len() == 12 && (3..=9).all(|k| cols[k].parse::<u64>().is_ok())
}

fn is_hmmer_tblout_schema(cols: &[&str]) -> bool {
    cols.len() == 5
        || cols.len() == 6
        || (cols.len() >= 18 && (11..=17).all(|k| cols[k].parse::<u64>().is_ok()))
}

fn collect_token_matches<'a>(
    raw_tok: &str,
    alias_map: &'a HashMap<String, Vec<usize>>,
    out: &mut Vec<&'a Vec<usize>>,
) {
    for sub in raw_tok.split(|c: char| c == '|' || c == ':' || c == ',') {
        if let Some(fams) = alias_map.get(&normalize_marker_token(sub)) {
            out.push(fams);
        }
    }
}

fn resolve_line_candidates(matches: &[&Vec<usize>]) -> Option<Vec<usize>> {
    if matches.is_empty() {
        return None;
    }
    // Prefer any specific single-family match over broader shared-domain aliases on the same row.
    if let Some(spec) = matches.iter().find(|m| m.len() == 1) {
        return Some((*spec).clone());
    }
    // Otherwise intersect overlapping shared-alias candidate sets to narrow to the most specific subset.
    let mut cur = matches[0].clone();
    for m in &matches[1..] {
        let inter: Vec<usize> = cur.iter().copied().filter(|x| m.contains(x)).collect();
        if !inter.is_empty() {
            cur = inter;
        } else if m.len() < cur.len() {
            cur = (*m).clone();
        }
    }
    Some(cur)
}

fn merge_candidate_group(groups: &mut Vec<Vec<usize>>, cands: Vec<usize>) {
    for existing in groups.iter_mut() {
        let inter: Vec<usize> = existing
            .iter()
            .copied()
            .filter(|x| cands.contains(x))
            .collect();
        if !inter.is_empty() {
            *existing = inter;
            return;
        }
    }
    groups.push(cands);
}

fn normalize_marker_token(raw: &str) -> String {
    let up = raw.trim().to_ascii_uppercase();
    // Strip Pfam version suffix (e.g., `PF00623.22` -> `PF00623`).
    if up.starts_with("PF") {
        if let Some(dot) = up.find('.') {
            return up[..dot].to_string();
        }
    }
    up
}

/// Generates candidate contig IDs for a gene/protein identifier in priority order:
/// 1. Exact identifier (preserves contig IDs that themselves end in `_<digits>`).
/// 2. Pipe-delimited fields (`MetaEuk` `T_acc|C_acc|strand|...` checks field 1 first, then field 0).
/// 3. Trailing `_<digits>` ORF suffix removal (Prodigal/Pyrodigal/MetaGeneMark, with or without `_` in contig name).
/// 4. Trailing `_g<digits>` or `.g<digits>.t<digits>` / `.t<digits>` transcript suffix removal.
fn candidate_contig_ids(id: &str) -> Vec<String> {
    let mut out: Vec<String> = Vec::with_capacity(4);
    let mut push_unique = |s: &str| {
        if !s.is_empty() && !out.iter().any(|x| x == s) {
            out.push(s.to_string());
        }
    };

    push_unique(id);

    if id.contains('|') {
        let parts: Vec<&str> = id.split('|').collect();
        // MetaEuk headers place contig accession in field 1 (`T_acc|C_acc|strand|...`).
        if let Some(&c_acc) = parts.get(1) {
            push_unique(c_acc);
            if let Some(stripped) = strip_trailing_underscore_digits(c_acc) {
                push_unique(stripped);
            }
        }
        // Generic `contig|orf` headers place contig in field 0.
        if let Some(&first) = parts.first() {
            push_unique(first);
            if let Some(stripped) = strip_trailing_underscore_digits(first) {
                push_unique(stripped);
            }
        }
        for &part in parts.iter().skip(2) {
            if part != "+"
                && part != "-"
                && !part.bytes().all(|b| b.is_ascii_digit() || b == b'.' || b == b'e' || b == b'E')
            {
                push_unique(part);
            }
        }
    }

    if let Some(stripped) = strip_trailing_underscore_digits(id) {
        push_unique(stripped);
    }

    if let Some((left, right)) = id.rsplit_once("_g") {
        if !right.is_empty() && right.bytes().all(|b| b.is_ascii_digit()) {
            push_unique(left);
        }
    }

    if let Some(dot) = id.rfind('.') {
        let suf = &id[dot + 1..];
        if (suf.starts_with('t') || suf.starts_with('g'))
            && suf.len() >= 2
            && suf[1..].bytes().all(|b| b.is_ascii_digit())
        {
            let prefix = &id[..dot];
            push_unique(prefix);
            if let Some(dot2) = prefix.rfind('.') {
                let suf2 = &prefix[dot2 + 1..];
                if suf2.starts_with('g')
                    && suf2.len() >= 2
                    && suf2[1..].bytes().all(|b| b.is_ascii_digit())
                {
                    push_unique(&prefix[..dot2]);
                }
            }
        }
    }

    out
}

fn strip_trailing_underscore_digits(id: &str) -> Option<&str> {
    let pos = id.rfind('_')?;
    let prefix = &id[..pos];
    let suffix = &id[pos + 1..];
    if !prefix.is_empty() && !suffix.is_empty() && suffix.bytes().all(|b| b.is_ascii_digit()) {
        Some(prefix)
    } else {
        None
    }
}

/// Scans all 6 translated reading frames of `recs` for conserved amino-acid motifs of `catalog`,
/// requiring either a GC- and ORF-length-calibrated single hit (`orf_len >= 60 aa` and random
/// expectation `E <= 1e-3`) or `>= 2` distinct family motifs within 3,500 bp (`orf_len >= 30 aa`).
fn scan_motifs_parallel(
    recs: &[ContigRecord],
    catalog: &[EukMarkerFamily],
    bin_bp: u64,
    bin_gc: f64,
    threads: usize,
) -> Vec<usize> {
    let n_fam = catalog.len();
    if recs.is_empty() || n_fam == 0 {
        return vec![0; n_fam];
    }

    // Compute per-AA and stop-codon random background probabilities at `bin_gc`.
    let (aa_prob, p_stop) = codon_background_probs(bin_gc);
    let mut motif_probs: Vec<Vec<(usize, f64)>> = Vec::with_capacity(n_fam);
    // Index motifs by their 5-aa prefix for O(1) lookup while scanning translated frames.
    let mut prefix_index: HashMap<[u8; 5], Vec<(usize, usize, Vec<u8>)>> = HashMap::new();
    for (fi, fam) in catalog.iter().enumerate() {
        let mut mp = Vec::with_capacity(fam.motifs.len());
        for (mi, m) in fam.motifs.iter().enumerate() {
            let mb = m.as_bytes();
            let mut p = 1.0f64;
            for &ch in mb {
                let idx = ch.wrapping_sub(b'A') as usize;
                p *= if idx < 26 && aa_prob[idx] > 0.0 {
                    aa_prob[idx]
                } else {
                    0.05
                };
            }
            mp.push((mb.len(), p));
            if mb.len() >= 5 {
                let mut key = [0u8; 5];
                key.copy_from_slice(&mb[..5]);
                prefix_index
                    .entry(key)
                    .or_default()
                    .push((fi, mi, mb.to_vec()));
            }
        }
        motif_probs.push(mp);
    }

    let n_windows = (2.0 * (bin_bp.max(1) as f64)).max(1.0);
    let workers = threads.max(1).min(recs.len());
    let chunk_size = (recs.len() + workers - 1) / workers;
    let mut partials: Vec<Vec<usize>> = Vec::with_capacity(workers);

    std::thread::scope(|s| {
        let mut handles = Vec::with_capacity(workers);
        for chunk in recs.chunks(chunk_size) {
            let pmap = &prefix_index;
            let mprobs = &motif_probs;
            handles.push(s.spawn(move || {
                let mut counts = vec![0usize; n_fam];
                for rec in chunk {
                    let mut hit_positions: Vec<Vec<(usize, usize, usize)>> = vec![Vec::new(); n_fam];
                    scan_contig_6frame(&rec.seq, pmap, &mut hit_positions);
                    // Cluster hits within 3,500 bp per family as one gene locus and verify significance.
                    for fi in 0..n_fam {
                        let pos = &mut hit_positions[fi];
                        if pos.is_empty() {
                            continue;
                        }
                        pos.sort_unstable_by_key(|&(bp, mi, orf)| (bp, mi, orf));
                        let mut cluster_start = 0usize;
                        for idx in 1..=pos.len() {
                            let end_cluster = idx == pos.len()
                                || pos[idx].0.saturating_sub(pos[idx - 1].0) > 3500;
                            if end_cluster {
                                if cluster_passes_motif_guard(
                                    &pos[cluster_start..idx],
                                    &mprobs[fi],
                                    n_windows,
                                    p_stop,
                                    rec.seq.len(),
                                ) {
                                    counts[fi] += 1;
                                }
                                cluster_start = idx;
                            }
                        }
                    }
                }
                counts
            }));
        }
        for h in handles {
            partials.push(h.join().expect("qc motif worker panicked"));
        }
    });

    let mut total = vec![0usize; n_fam];
    for p in partials {
        for i in 0..n_fam {
            total[i] += p[i];
        }
    }
    total
}

fn codon_background_probs(gc: f64) -> ([f64; 26], f64) {
    let pb = [(1.0 - gc) * 0.5, gc * 0.5, gc * 0.5, (1.0 - gc) * 0.5]; // A, C, G, T
    let mut aa_prob = [0.0f64; 26];
    let mut p_stop = 0.0f64;
    for code in 0..64usize {
        let p = pb[(code >> 4) & 3] * pb[(code >> 2) & 3] * pb[code & 3];
        let aa = CODON_TABLE[code];
        if aa == b'*' {
            p_stop += p;
        } else {
            let idx = aa.wrapping_sub(b'A') as usize;
            if idx < 26 {
                aa_prob[idx] += p;
            }
        }
    }
    (aa_prob, p_stop.clamp(1e-4, 0.25))
}

#[inline]
fn random_orf_prob(p_stop: f64, orf_len_aa: usize, motif_len: usize) -> f64 {
    let rem = orf_len_aa.saturating_sub(motif_len) as f64;
    let q = 1.0 - p_stop;
    q.powf(rem) * (1.0 + rem * p_stop)
}

fn cluster_passes_motif_guard(
    cluster: &[(usize, usize, usize)],
    motif_probs: &[(usize, f64)],
    n_windows: f64,
    p_stop: f64,
    contig_len: usize,
) -> bool {
    let min_multi_orf = if contig_len < 180 { 10 } else { 30 };
    let min_single_orf = if contig_len < 180 { 15 } else { 60 };

    // Accept if >= 2 distinct family motifs co-occur in the same 3.5 kb locus with ORF support.
    let mut distinct_motifs: Vec<usize> = Vec::new();
    for &(_, mi, orf_len) in cluster {
        if orf_len >= min_multi_orf && !distinct_motifs.contains(&mi) {
            distinct_motifs.push(mi);
        }
    }
    if distinct_motifs.len() >= 2 {
        return true;
    }

    // Otherwise require a single motif hit inside a >= 60 aa stop-free ORF with E <= 1e-3.
    for &(_, mi, orf_len) in cluster {
        if orf_len >= min_single_orf {
            let (mlen, pm) = motif_probs[mi];
            let e_hit = n_windows * pm * random_orf_prob(p_stop, orf_len, mlen);
            if e_hit <= 1e-3 {
                return true;
            }
        }
    }
    false
}

fn scan_contig_6frame(
    seq: &[u8],
    pmap: &HashMap<[u8; 5], Vec<(usize, usize, Vec<u8>)>>,
    hit_positions: &mut [Vec<(usize, usize, usize)>],
) {
    let n = seq.len();
    if n < 24 {
        return;
    }
    let mut prot = Vec::with_capacity(n / 3 + 1);

    // Forward frames 0, 1, 2.
    for frame in 0..3 {
        prot.clear();
        let mut i = frame;
        while i + 2 < n {
            prot.push(translate_codon(seq[i], seq[i + 1], seq[i + 2]));
            i += 3;
        }
        match_protein_motifs(&prot, pmap, |aa_idx, fi, mi, orf_len| {
            hit_positions[fi].push((frame + aa_idx * 3, mi, orf_len));
        });
    }

    // Reverse-complement frames 0, 1, 2.
    for frame in 0..3 {
        prot.clear();
        let mut i = n.saturating_sub(frame);
        while i >= 3 {
            let aa = translate_codon_rc(seq[i - 1], seq[i - 2], seq[i - 3]);
            prot.push(aa);
            i -= 3;
        }
        match_protein_motifs(&prot, pmap, |aa_idx, fi, mi, orf_len| {
            let bp_pos = n.saturating_sub(frame + aa_idx * 3);
            hit_positions[fi].push((bp_pos, mi, orf_len));
        });
    }
}

fn match_protein_motifs<F>(
    prot: &[u8],
    pmap: &HashMap<[u8; 5], Vec<(usize, usize, Vec<u8>)>>,
    mut on_hit: F,
) where
    F: FnMut(usize, usize, usize, usize),
{
    if prot.len() < 5 {
        return;
    }
    for i in 0..=prot.len() - 5 {
        let key: [u8; 5] = [prot[i], prot[i + 1], prot[i + 2], prot[i + 3], prot[i + 4]];
        if let Some(cands) = pmap.get(&key) {
            for (fi, mi, motif) in cands {
                let ml = motif.len();
                if i + ml <= prot.len() && &prot[i..i + ml] == motif.as_slice() {
                    let orf_len = stop_free_orf_len(prot, i, ml);
                    on_hit(i, *fi, *mi, orf_len);
                }
            }
        }
    }
}

/// Computes the length (in amino acids) of the uninterrupted stop-codon-free reading frame
/// containing `prot[pos..pos + mlen]`.
fn stop_free_orf_len(prot: &[u8], pos: usize, mlen: usize) -> usize {
    let mut left = pos;
    while left > 0 && prot[left - 1] != b'*' {
        left -= 1;
    }
    let mut right = (pos + mlen).min(prot.len());
    while right < prot.len() && prot[right] != b'*' {
        right += 1;
    }
    right.saturating_sub(left)
}

// Standard eukaryotic genetic code (table 1), indexed by 6-bit codon `(b0<<4)|(b1<<2)|b2` (A=0,C=1,G=2,T=3).
const CODON_TABLE: &[u8; 64] = b"KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF";

#[inline]
fn translate_codon(c0: u8, c1: u8, c2: u8) -> u8 {
    let b0 = base_to_bits(c0);
    let b1 = base_to_bits(c1);
    let b2 = base_to_bits(c2);
    if b0 < 4 && b1 < 4 && b2 < 4 {
        CODON_TABLE[((b0 as usize) << 4) | ((b1 as usize) << 2) | (b2 as usize)]
    } else {
        b'X'
    }
}

#[inline]
fn translate_codon_rc(c0: u8, c1: u8, c2: u8) -> u8 {
    let b0 = base_to_bits(c0);
    let b1 = base_to_bits(c1);
    let b2 = base_to_bits(c2);
    if b0 < 4 && b1 < 4 && b2 < 4 {
        let r0 = 3 - b0;
        let r1 = 3 - b1;
        let r2 = 3 - b2;
        CODON_TABLE[((r0 as usize) << 4) | ((r1 as usize) << 2) | (r2 as usize)]
    } else {
        b'X'
    }
}

fn write_qc_tsv(path: &Path, rows: &[BinQcRow]) -> Result<(), String> {
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).map_err(|e| e.to_string())?;
        }
    }
    let f = File::create(path).map_err(|e| format!("failed to create {}: {}", path.display(), e))?;
    let mut w = BufWriter::new(f);
    writeln!(
        w,
        "bin_id\tn_contigs\tsize_bp\tsize_mb\tn50\tl50\tmax_contig_bp\tgc_pct\tcpg_oe\tcoding_density\tcodon_periodicity\tintron_density_proxy\tmarkers_found\tmarkers_total\tmarkers_single\tmarkers_dup\tcompleteness_pct\tcontamination_pct\tquality_tier\tmarker_source"
    )
    .map_err(|e| e.to_string())?;
    for r in rows {
        writeln!(
            w,
            "{}\t{}\t{}\t{:.3}\t{}\t{}\t{}\t{:.2}\t{:.3}\t{:.4}\t{:.4}\t{:.4}\t{}\t{}\t{}\t{}\t{:.2}\t{:.2}\t{}\t{}",
            r.bin_id,
            r.n_contigs,
            r.size_bp,
            r.size_bp as f64 / 1e6,
            r.n50,
            r.l50,
            r.max_contig,
            r.gc_pct,
            r.cpg_oe,
            r.coding_density,
            r.codon_periodicity,
            r.intron_proxy,
            r.markers_found,
            r.markers_total,
            r.markers_single,
            r.markers_dup,
            r.completeness_pct,
            r.contamination_pct,
            r.quality_tier,
            r.marker_source,
        )
        .map_err(|e| e.to_string())?;
    }
    w.flush().map_err(|e| e.to_string())?;
    Ok(())
}

fn write_qc_report(
    path: &Path,
    rows: &[BinQcRow],
    n_markers: usize,
    marker_source: &str,
    wall_s: f64,
    rss_mb: f64,
) -> Result<(), String> {
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).map_err(|e| e.to_string())?;
        }
    }
    let mut f = File::create(path).map_err(|e| e.to_string())?;
    writeln!(f, "{{").map_err(|e| e.to_string())?;
    writeln!(f, "  \"command\": \"qc\",").map_err(|e| e.to_string())?;
    writeln!(f, "  \"markers_catalog_size\": {},", n_markers).map_err(|e| e.to_string())?;
    writeln!(f, "  \"marker_source\": {},", json_escape(marker_source)).map_err(|e| e.to_string())?;
    writeln!(f, "  \"n_bins\": {},", rows.len()).map_err(|e| e.to_string())?;
    writeln!(f, "  \"wall_s\": {:.4},", wall_s).map_err(|e| e.to_string())?;
    writeln!(f, "  \"peak_rss_mb\": {:.2},", rss_mb).map_err(|e| e.to_string())?;
    writeln!(f, "  \"bins\": [").map_err(|e| e.to_string())?;
    for (i, r) in rows.iter().enumerate() {
        let comma = if i + 1 < rows.len() { "," } else { "" };
        writeln!(
            f,
            "    {{\"bin_id\": {}, \"n_contigs\": {}, \"size_mb\": {:.3}, \"n50\": {}, \"gc_pct\": {:.2}, \"cpg_oe\": {:.3}, \"coding_density\": {:.4}, \"intron_density_proxy\": {:.4}, \"markers_found\": {}, \"markers_total\": {}, \"markers_dup\": {}, \"completeness_pct\": {:.2}, \"contamination_pct\": {:.2}, \"quality_tier\": {}}}{}",
            json_escape(&r.bin_id),
            r.n_contigs,
            r.size_bp as f64 / 1e6,
            r.n50,
            r.gc_pct,
            r.cpg_oe,
            r.coding_density,
            r.intron_proxy,
            r.markers_found,
            r.markers_total,
            r.markers_dup,
            r.completeness_pct,
            r.contamination_pct,
            json_escape(r.quality_tier),
            comma
        )
        .map_err(|e| e.to_string())?;
    }
    writeln!(f, "  ]").map_err(|e| e.to_string())?;
    writeln!(f, "}}").map_err(|e| e.to_string())?;
    Ok(())
}
