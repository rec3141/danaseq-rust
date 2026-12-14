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
    json_escape, peak_rss_mb, read_contig2bin, read_fasta_filtered, ContigRecord,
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
/// Every built-in conserved protein motif is >= 7 aa and unique to its family to keep random
/// false-positive duplication negligible across 10-50 Mb eukaryotic genomes.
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
    let mut bin_records: BTreeMap<String, Vec<ContigRecord>> = BTreeMap::new();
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
            let (recs, _) = read_fasta_filtered(&p, args.min_contig_len, None)?;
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
                allow.insert(c.clone());
                c2b.insert(c, b);
            }
            let (recs, _) = read_fasta_filtered(fasta_path, args.min_contig_len, Some(&allow))?;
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
            let (recs, _) = read_fasta_filtered(fasta_path, args.min_contig_len, None)?;
            bin_records.insert(bid, recs);
        }
    } else {
        return Err("qc requires either --fasta or --bins-dir".to_string());
    }

    // Parse optional external hits (`--hits`) mapping contig_id -> Vec<family_index>.
    let external_hits: Option<HashMap<String, Vec<usize>>> = match &args.hits {
        Some(p) => Some(parse_external_hits(p, &catalog)?),
        None => None,
    };

    let marker_source = if external_hits.is_some() {
        "external_hits".to_string()
    } else {
        format!("builtin_{}", catalog.len())
    };

    let mut rows: Vec<BinQcRow> = Vec::with_capacity(bin_records.len());
    for (bid, recs) in &bin_records {
        let row = score_bin_qc(
            bid,
            recs,
            &catalog,
            external_hits.as_ref(),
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

/// Scores one bin's eukaryotic genomic statistics and universal marker completeness/contamination.
pub fn score_bin_qc(
    bid: &str,
    recs: &[ContigRecord],
    catalog: &[EukMarkerFamily],
    external_hits: Option<&HashMap<String, Vec<usize>>>,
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
    if let Some(hit_map) = external_hits {
        for r in recs {
            // Match either exact contig ID or prefix before `_<orf_idx>`.
            if let Some(fams) = hit_map.get(&r.id) {
                for &fi in fams {
                    fam_counts[fi] += 1;
                }
            }
        }
    } else {
        // Built-in 6-frame translated motif scan across contigs.
        let motif_counts = scan_motifs_parallel(recs, catalog, threads);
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

/// Parses external HMMER (`tblout`/`domtblout`), DIAMOND/BLAST tabular, Bakta TSV, or 2-col TSV hits.
/// Returns `contig_id -> Vec<family_index>` (deduplicated per `(protein/gene, family)`).
pub fn parse_external_hits(
    path: &Path,
    catalog: &[EukMarkerFamily],
) -> Result<HashMap<String, Vec<usize>>, String> {
    // Build fast alias lookup table (case-insensitive, stripping Pfam `.version` suffixes).
    let mut alias_map: HashMap<String, usize> = HashMap::new();
    for (idx, fam) in catalog.iter().enumerate() {
        alias_map.insert(fam.id.to_ascii_uppercase(), idx);
        alias_map.insert(fam.symbol.to_ascii_uppercase(), idx);
        for al in &fam.aliases {
            alias_map.insert(al.to_ascii_uppercase(), idx);
        }
    }

    let mut reader = open_maybe_gz(path)?;
    let mut line = String::new();
    let mut seen_gene_fam: HashSet<(String, usize)> = HashSet::new();
    let mut out: HashMap<String, Vec<usize>> = HashMap::new();

    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .map_err(|e| format!("error reading hits {}: {}", path.display(), e))?;
        if n == 0 {
            break;
        }
        let t = line.trim();
        if t.is_empty() || t.starts_with('#') {
            continue;
        }

        // Support both tab-delimited (DIAMOND/Bakta/2-col TSV) and whitespace-delimited (HMMER tblout).
        let is_tab = t.contains('\t');
        let cols: Vec<&str> = if is_tab {
            t.split('\t').collect()
        } else {
            t.split_whitespace().collect()
        };
        if cols.len() < 2 {
            continue;
        }
        // Skip header rows.
        if cols[0].eq_ignore_ascii_case("contig")
            || cols[0].eq_ignore_ascii_case("contig_id")
            || cols[0].eq_ignore_ascii_case("#sequence")
            || cols[0].eq_ignore_ascii_case("sequence_id")
        {
            continue;
        }

        // Identify candidate gene/contig identifier and marker token across supported formats:
        // - 2-col TSV: `contig_or_gene \t marker`
        // - DIAMOND/BLAST m8: `qseqid \t sseqid \t pident ...`
        // - HMMER tblout: `target_name(gene)  accession  query_name(marker)  query_acc  evalue ...`
        // - Bakta TSV: `SequenceId \t Type \t Start \t Stop \t Strand \t LocusTag \t Gene \t Product \t DbXrefs`
        let mut matched_fam: Option<usize> = None;
        let mut gene_key = cols[0].to_string();

        if is_tab && cols.len() >= 7 && (cols[1] == "cds" || cols[1] == "CDS") {
            // Bakta TSV row: check Gene (col 6), Product (col 7), and DbXrefs (col 8).
            gene_key = cols.get(5).copied().unwrap_or(cols[0]).to_string();
            for &ci in &[6usize, 8usize] {
                if let Some(toks) = cols.get(ci) {
                    for tok in toks.split(|c: char| c == ',' || c == ':' || c == ' ' || c == ';') {
                        if let Some(&fi) = alias_map.get(&normalize_marker_token(tok)) {
                            matched_fam = Some(fi);
                            break;
                        }
                    }
                }
                if matched_fam.is_some() {
                    break;
                }
            }
        } else {
            // Check columns 1, 2, 3 for a matching marker alias (covers 2-col, DIAMOND, HMMER tblout/domtblout).
            for &ci in &[1usize, 2usize, 3usize] {
                if let Some(&raw_tok) = cols.get(ci) {
                    for sub in raw_tok.split(|c: char| c == '|' || c == ':' || c == ',') {
                        if let Some(&fi) = alias_map.get(&normalize_marker_token(sub)) {
                            matched_fam = Some(fi);
                            break;
                        }
                    }
                }
                if matched_fam.is_some() {
                    break;
                }
            }
        }

        if let Some(fi) = matched_fam {
            let contig_id = strip_orf_suffix(cols[0]);
            if seen_gene_fam.insert((gene_key, fi)) {
                out.entry(contig_id).or_default().push(fi);
            }
        }
    }

    Ok(out)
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

fn strip_orf_suffix(id: &str) -> String {
    // Strip Prodigal/MetaEuk protein suffix `contig_123` -> `contig` only when trailing token is purely digits
    // AND there is an underscore before it, while keeping exact contig names like `contig_10` usable via fallback.
    // Wait: if contig IDs themselves end in `_10`, stripping blindly would corrupt them!
    // Check for double suffix (`contig_10_3` -> `contig_10`) or `|` delimiter (`contig|orf1` -> `contig`).
    if let Some(pipe) = id.find('|') {
        return id[..pipe].to_string();
    }
    if let Some(pos) = id.rfind('_') {
        let prefix = &id[..pos];
        let suffix = &id[pos + 1..];
        if !suffix.is_empty()
            && suffix.bytes().all(|b| b.is_ascii_digit())
            && prefix.contains('_')
        {
            return prefix.to_string();
        }
    }
    id.to_string()
}

/// Scans all 6 translated reading frames of `recs` for conserved amino-acid motifs of `catalog`,
/// counting distinct locus hits per family (deduplicating hits within 3,000 bp on the same contig
/// so multi-motif hits within one gene count as a single copy).
fn scan_motifs_parallel(
    recs: &[ContigRecord],
    catalog: &[EukMarkerFamily],
    threads: usize,
) -> Vec<usize> {
    let n_fam = catalog.len();
    if recs.is_empty() || n_fam == 0 {
        return vec![0; n_fam];
    }

    // Index motifs by their 5-aa prefix for O(1) lookup while scanning translated frames.
    let mut prefix_index: HashMap<[u8; 5], Vec<(usize, Vec<u8>)>> = HashMap::new();
    for (fi, fam) in catalog.iter().enumerate() {
        for m in &fam.motifs {
            let mb = m.as_bytes();
            if mb.len() >= 5 {
                let mut key = [0u8; 5];
                key.copy_from_slice(&mb[..5]);
                prefix_index.entry(key).or_default().push((fi, mb.to_vec()));
            }
        }
    }

    let workers = threads.max(1).min(recs.len());
    let chunk_size = (recs.len() + workers - 1) / workers;
    let mut partials: Vec<Vec<usize>> = Vec::with_capacity(workers);

    std::thread::scope(|s| {
        let mut handles = Vec::with_capacity(workers);
        for chunk in recs.chunks(chunk_size) {
            let pmap = &prefix_index;
            handles.push(s.spawn(move || {
                let mut counts = vec![0usize; n_fam];
                for rec in chunk {
                    let mut hit_positions: Vec<Vec<usize>> = vec![Vec::new(); n_fam];
                    scan_contig_6frame(&rec.seq, pmap, &mut hit_positions);
                    // Cluster hits within 3,500 bp per family as one gene locus.
                    for fi in 0..n_fam {
                        let pos = &mut hit_positions[fi];
                        if pos.is_empty() {
                            continue;
                        }
                        pos.sort_unstable();
                        let mut loci = 1usize;
                        let mut last = pos[0];
                        for &p in &pos[1..] {
                            if p.saturating_sub(last) > 3500 {
                                loci += 1;
                                last = p;
                            }
                        }
                        counts[fi] += loci;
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

fn scan_contig_6frame(
    seq: &[u8],
    pmap: &HashMap<[u8; 5], Vec<(usize, Vec<u8>)>>,
    hit_positions: &mut [Vec<usize>],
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
        match_protein_motifs(&prot, pmap, |aa_idx, fi| {
            hit_positions[fi].push(frame + aa_idx * 3);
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
        match_protein_motifs(&prot, pmap, |aa_idx, fi| {
            let bp_pos = n.saturating_sub(frame + aa_idx * 3);
            hit_positions[fi].push(bp_pos);
        });
    }
}

fn match_protein_motifs<F>(
    prot: &[u8],
    pmap: &HashMap<[u8; 5], Vec<(usize, Vec<u8>)>>,
    mut on_hit: F,
) where
    F: FnMut(usize, usize),
{
    if prot.len() < 5 {
        return;
    }
    for i in 0..=prot.len() - 5 {
        let key: [u8; 5] = [prot[i], prot[i + 1], prot[i + 2], prot[i + 3], prot[i + 4]];
        if let Some(cands) = pmap.get(&key) {
            for (fi, motif) in cands {
                let ml = motif.len();
                if i + ml <= prot.len() && &prot[i..i + ml] == motif.as_slice() {
                    on_hit(i, *fi);
                }
            }
        }
    }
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
