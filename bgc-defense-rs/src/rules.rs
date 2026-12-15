//! MacSyFinder-grammar syntenic rule definitions, custom TSV rule loader, and built-in DefenseFinder, MacSyFinder, and antiSMASH BGC rule catalogs.

use std::io::{self, BufRead};
use std::path::Path;

use crate::io::{open_reader, FxHashMap};
use crate::model::{Gene, HmmHit};

/// High-level functional scan domain.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum SystemDomain {
    Defense,
    MacSy,
    Bgc,
}

impl SystemDomain {
    pub fn as_str(&self) -> &'static str {
        match self {
            SystemDomain::Defense => "defense",
            SystemDomain::MacSy => "macsy",
            SystemDomain::Bgc => "bgc",
        }
    }

    pub fn from_str_ci(s: &str) -> Option<Self> {
        match s.trim().to_ascii_lowercase().as_str() {
            "defense" | "defensefinder" | "def" => Some(SystemDomain::Defense),
            "macsy" | "macsyfinder" | "txsscan" | "conjscan" | "mge" => Some(SystemDomain::MacSy),
            "bgc" | "antismash" | "metabolism" => Some(SystemDomain::Bgc),
            _ => None,
        }
    }
}

/// MacSyFinder v2 gene role within a system definition.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum GeneRole {
    Mandatory,
    Accessory,
    Neutral,
    Forbidden,
}

impl GeneRole {
    pub fn as_str(&self) -> &'static str {
        match self {
            GeneRole::Mandatory => "mandatory",
            GeneRole::Accessory => "accessory",
            GeneRole::Neutral => "neutral",
            GeneRole::Forbidden => "forbidden",
        }
    }

    pub fn from_str_ci(s: &str) -> Option<Self> {
        match s.trim().to_ascii_lowercase().as_str() {
            "mandatory" | "core" | "m" => Some(GeneRole::Mandatory),
            "accessory" | "additional" | "a" => Some(GeneRole::Accessory),
            "neutral" | "n" => Some(GeneRole::Neutral),
            "forbidden" | "f" => Some(GeneRole::Forbidden),
            _ => None,
        }
    }
}

/// Spacing policy between consecutive matched genes in a cluster.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SpaceMode {
    /// Genes link when gene-step gap <= inter_gene_max_space.
    GeneSteps,
    /// Genes link when gene-step gap <= inter_gene_max_space OR nucleotide gap <= max_bp_space.
    GeneOrBp,
}

/// Matching criteria for a single functional gene slot.
#[derive(Debug, Clone, Default)]
pub struct GeneMatcher {
    pub pfams: Vec<String>,
    pub hmms: Vec<String>,
    pub hmm_min_aa: Vec<u32>,
    pub symbols: Vec<String>,
    pub products: Vec<String>,
    pub exclude_products: Vec<String>,
    pub exact_hmm_only: bool,
}

/// Evidence returned when a gene matches a rule slot.
#[derive(Debug, Clone)]
pub struct SlotMatch {
    pub slot_idx: usize,
    pub evidence: String,
    pub evidence_tier: u8, // 4 = HMM, 3 = PFAM, 2 = Symbol, 1 = Product
    pub hmm_score: f64,
    pub hmm_evalue: f64,
    pub hmm_profile_cov: f64,
    pub hmm_seq_cov: f64,
    pub hmm_begin: u32,
    pub hmm_end: u32,
}

/// A single component slot inside a syntenic system rule.
#[derive(Debug, Clone)]
pub struct RuleGeneSlot {
    pub name: String,
    pub role: GeneRole,
    pub weight: f64,
    pub inter_gene_max_space: Option<usize>,
    pub multi_model: bool,
    pub matcher: GeneMatcher,
}

/// Complete MacSyFinder/DefenseFinder/antiSMASH syntenic system definition.
#[derive(Debug, Clone)]
pub struct SystemRule {
    pub domain: SystemDomain,
    pub system_type: String,
    pub subtype: String,
    pub activity: String,
    pub min_mandatory_genes_required: usize,
    pub min_genes_required: usize,
    pub inter_gene_max_space: usize,
    pub max_bp_space: Option<u64>,
    pub space_mode: SpaceMode,
    pub flank_bp: u64,
    pub max_nb_genes: Option<usize>,
    pub arbitration_group: String,
    pub max_evalue: Option<f64>,
    pub min_profile_cov: Option<f64>,
    pub single_slot_per_gene: bool,
    pub slots: Vec<RuleGeneSlot>,
}

impl SystemRule {
    pub fn total_non_forbidden_slots(&self) -> usize {
        self.slots
            .iter()
            .filter(|s| matches!(s.role, GeneRole::Mandatory | GeneRole::Accessory))
            .count()
            .max(1)
    }

    /// Evaluates all slots of this rule against a single gene.
    pub fn match_gene(&self, gene: &Gene) -> Vec<SlotMatch> {
        let mut matches = Vec::new();
        for (slot_idx, slot) in self.slots.iter().enumerate() {
            if let Some(m) = slot.matcher.eval_filtered(
                gene,
                slot_idx,
                self.max_evalue,
                self.min_profile_cov,
            ) {
                matches.push(m);
            }
        }
        if self.single_slot_per_gene && matches.len() > 1 {
            // MacSyFinder assigns each protein to its single highest-scoring gene hit per model.
            let mut best_idx = 0usize;
            for i in 1..matches.len() {
                let a = &matches[best_idx];
                let b = &matches[i];
                let better = b.hmm_score > a.hmm_score
                    || (b.hmm_score == a.hmm_score && b.hmm_evalue < a.hmm_evalue)
                    || (b.hmm_score == a.hmm_score
                        && b.hmm_evalue == a.hmm_evalue
                        && b.evidence_tier > a.evidence_tier);
                if better {
                    best_idx = i;
                }
            }
            let winner = matches.swap_remove(best_idx);
            matches.clear();
            matches.push(winner);
        }
        matches
    }
}

#[inline]
fn strip_copy_suffix(sym_lc: &str) -> &str {
    if let Some((base, suffix)) = sym_lc.rsplit_once('_') {
        if !base.is_empty() && !suffix.is_empty() && suffix.bytes().all(|b| b.is_ascii_digit()) {
            return base;
        }
    }
    sym_lc
}

#[inline]
fn matches_compound_pattern(haystack_lc: &str, pat_lc: &str) -> bool {
    if !pat_lc.contains('+') {
        haystack_lc.contains(pat_lc)
    } else {
        pat_lc.split('+').all(|part| haystack_lc.contains(part))
    }
}

#[inline]
fn hmm_matches(hit: &HmmHit, pat_lc: &str, exact_only: bool) -> bool {
    if hit.profile_name_lc == pat_lc {
        return true;
    }
    if !hit.profile_acc.is_empty() && hit.profile_acc.eq_ignore_ascii_case(pat_lc) {
        return true;
    }
    if exact_only {
        return false;
    }
    // Match tokenized HMM profile names like `RM_Type_I__HsdR` or `T4SS_virb4`.
    hit.profile_name_lc
        .split(|c: char| !c.is_ascii_alphanumeric())
        .any(|tok| tok == pat_lc)
}

impl GeneMatcher {
    pub fn eval_filtered(
        &self,
        gene: &Gene,
        slot_idx: usize,
        max_evalue: Option<f64>,
        min_profile_cov: Option<f64>,
    ) -> Option<SlotMatch> {
        // Apply product/symbol exclusions across all evidence tiers (HMM, PFAM, gene symbol, product).
        if !self.exclude_products.is_empty()
            && self.exclude_products.iter().any(|ex| {
                (!gene.product_lc.is_empty() && matches_compound_pattern(&gene.product_lc, ex))
                    || (!gene.gene_symbol_lc.is_empty()
                        && matches_compound_pattern(&gene.gene_symbol_lc, ex))
            })
        {
            return None;
        }

        // 1. HMMER profile hit (highest priority).
        if !gene.hmms.is_empty() && (!self.hmms.is_empty() || !self.pfams.is_empty()) {
            let mut best: Option<&HmmHit> = None;
            for hit in &gene.hmms {
                if let Some(max_ev) = max_evalue {
                    if hit.evalue > max_ev {
                        continue;
                    }
                }
                if let Some(min_cov) = min_profile_cov {
                    if hit.profile_cov > 0.0 && hit.profile_cov < min_cov {
                        continue;
                    }
                }
                let matched = self
                    .hmms
                    .iter()
                    .enumerate()
                    .any(|(hi, p)| {
                        if !hmm_matches(hit, p, self.exact_hmm_only) {
                            return false;
                        }
                        if hit.profile_cov == 0.0 {
                            if let Some(&min_aa) = self.hmm_min_aa.get(hi) {
                                if min_aa > 0 && gene.aa_len() < min_aa {
                                    return false;
                                }
                            }
                        }
                        true
                    })
                    || (!hit.profile_acc.is_empty()
                        && self.pfams.iter().any(|pf| {
                            hit.profile_acc
                                .split('.')
                                .next()
                                .unwrap_or("")
                                .eq_ignore_ascii_case(pf)
                        }));
                if matched {
                    if best.map_or(true, |b| hit.score > b.score) {
                        best = Some(hit);
                    }
                }
            }
            if let Some(hit) = best {
                return Some(SlotMatch {
                    slot_idx,
                    evidence: format!("HMM:{}", hit.profile_name),
                    evidence_tier: 4,
                    hmm_score: hit.score,
                    hmm_evalue: hit.evalue,
                    hmm_profile_cov: hit.profile_cov,
                    hmm_seq_cov: hit.seq_cov,
                    hmm_begin: hit.begin_match,
                    hmm_end: hit.end_match,
                });
            }
        }

        // 2. PFAM domain accession match.
        if !gene.pfams.is_empty() && !self.pfams.is_empty() {
            for pf in &self.pfams {
                if gene.pfams.iter().any(|gp| gp == pf) {
                    return Some(SlotMatch {
                        slot_idx,
                        evidence: format!("PFAM:{}", pf),
                        evidence_tier: 3,
                        hmm_score: 0.0,
                        hmm_evalue: 0.0,
                        hmm_profile_cov: 0.0,
                        hmm_seq_cov: 0.0,
                        hmm_begin: 0,
                        hmm_end: 0,
                    });
                }
            }
        }

        // 3. Gene symbol exact match (stripping `_1`, `_2` copy suffixes).
        if !gene.gene_symbol_lc.is_empty() && !self.symbols.is_empty() {
            let base = strip_copy_suffix(&gene.gene_symbol_lc);
            for sym in &self.symbols {
                if base == sym || gene.gene_symbol_lc == *sym {
                    return Some(SlotMatch {
                        slot_idx,
                        evidence: format!("GENE:{}", gene.gene_symbol),
                        evidence_tier: 2,
                        hmm_score: 0.0,
                        hmm_evalue: 0.0,
                        hmm_profile_cov: 0.0,
                        hmm_seq_cov: 0.0,
                        hmm_begin: 0,
                        hmm_end: 0,
                    });
                }
            }
        }

        // 4. Curated product keyword/compound-phrase match.
        if !gene.product_lc.is_empty() && !self.products.is_empty() {
            for pat in &self.products {
                if matches_compound_pattern(&gene.product_lc, pat) {
                    return Some(SlotMatch {
                        slot_idx,
                        evidence: format!("PROD:{}", pat),
                        evidence_tier: 1,
                        hmm_score: 0.0,
                        hmm_evalue: 0.0,
                        hmm_profile_cov: 0.0,
                        hmm_seq_cov: 0.0,
                        hmm_begin: 0,
                        hmm_end: 0,
                    });
                }
            }
        }

        None
    }
}

fn slot(
    name: &str,
    role: GeneRole,
    pfams: &[&str],
    hmms: &[&str],
    symbols: &[&str],
    products: &[&str],
    exclude_products: &[&str],
) -> RuleGeneSlot {
    let weight = match role {
        GeneRole::Mandatory => 1.0,
        GeneRole::Accessory => 0.5,
        GeneRole::Neutral | GeneRole::Forbidden => 0.0,
    };
    RuleGeneSlot {
        name: name.to_string(),
        role,
        weight,
        inter_gene_max_space: None,
        multi_model: false,
        matcher: GeneMatcher {
            pfams: pfams.iter().map(|s| s.to_ascii_uppercase()).collect(),
            hmms: hmms.iter().map(|s| s.to_ascii_lowercase()).collect(),
            hmm_min_aa: Vec::new(),
            symbols: symbols.iter().map(|s| s.to_ascii_lowercase()).collect(),
            products: products.iter().map(|s| s.to_ascii_lowercase()).collect(),
            exclude_products: exclude_products.iter().map(|s| s.to_ascii_lowercase()).collect(),
            exact_hmm_only: false,
        },
    }
}

/// Loads custom MacSyFinder-style rules from a 16-column TSV file.
/// Columns:
/// `domain\tsystem_type\tsubtype\tactivity\tmin_mandatory\tmin_genes\tinter_gene_max_space\tmax_bp_space\tflank_bp\tslot_name\trole\tpfams\thmms\tsymbols\tproducts\texclude_products`
pub fn load_custom_rules_tsv<P: AsRef<Path>>(path: P) -> io::Result<Vec<SystemRule>> {
    let mut reader = open_reader(path)?;
    let mut line = String::new();
    let mut rules: Vec<SystemRule> = Vec::new();
    let mut index: FxHashMap<(SystemDomain, String, String), usize> = FxHashMap::default();

    let parse_csv = |s: &str, upper: bool| -> Vec<String> {
        s.split(',')
            .map(|t| t.trim())
            .filter(|t| !t.is_empty() && *t != "-" && *t != "NA")
            .map(|t| if upper { t.to_ascii_uppercase() } else { t.to_ascii_lowercase() })
            .collect()
    };

    loop {
        line.clear();
        if reader.read_line(&mut line)? == 0 {
            break;
        }
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        if cols.len() < 11 {
            continue;
        }
        let domain = match SystemDomain::from_str_ci(cols[0]) {
            Some(d) => d,
            None => continue,
        };
        let system_type = cols[1].trim().to_string();
        let subtype = cols[2].trim().to_string();
        let activity = cols[3].trim().to_string();
        let min_mand = cols[4].trim().parse::<usize>().unwrap_or(1);
        let min_genes = cols[5].trim().parse::<usize>().unwrap_or(1);
        let max_space = cols[6].trim().parse::<usize>().unwrap_or(5);
        let max_bp = cols[7].trim().parse::<u64>().ok().filter(|&v| v > 0);
        let flank_bp = cols[8].trim().parse::<u64>().unwrap_or(0);
        let slot_name = cols[9].trim().to_string();
        let role = match GeneRole::from_str_ci(cols[10]) {
            Some(r) => r,
            None => continue,
        };
        let pfams = parse_csv(cols.get(11).copied().unwrap_or(""), true);
        let hmms = parse_csv(cols.get(12).copied().unwrap_or(""), false);
        let symbols = parse_csv(cols.get(13).copied().unwrap_or(""), false);
        let products = parse_csv(cols.get(14).copied().unwrap_or(""), false);
        let exclude_products = parse_csv(cols.get(15).copied().unwrap_or(""), false);

        let key = (domain, system_type.clone(), subtype.clone());
        let r_idx = if let Some(&idx) = index.get(&key) {
            idx
        } else {
            let idx = rules.len();
            index.insert(key, idx);
            rules.push(SystemRule {
                domain,
                system_type,
                subtype,
                activity,
                min_mandatory_genes_required: min_mand,
                min_genes_required: min_genes,
                inter_gene_max_space: max_space,
                max_bp_space: max_bp,
                space_mode: if max_bp.is_some() {
                    SpaceMode::GeneOrBp
                } else {
                    SpaceMode::GeneSteps
                },
                flank_bp,
                max_nb_genes: None,
                arbitration_group: String::new(),
                max_evalue: None,
                min_profile_cov: None,
                single_slot_per_gene: false,
                slots: Vec::new(),
            });
            idx
        };

        rules[r_idx].slots.push(RuleGeneSlot {
            name: slot_name,
            role,
            weight: match role {
                GeneRole::Mandatory => 1.0,
                GeneRole::Accessory => 0.5,
                GeneRole::Neutral | GeneRole::Forbidden => 0.0,
            },
            inter_gene_max_space: None,
            multi_model: false,
            matcher: GeneMatcher {
                pfams,
                hmms,
                hmm_min_aa: Vec::new(),
                symbols,
                products,
                exclude_products,
                exact_hmm_only: false,
            },
        });
    }

    Ok(rules)
}

/// Returns the complete built-in catalog: 25 DefenseFinder-essence + 9 MacSyFinder-essence + 14 antiSMASH-essence rules.
pub fn builtin_rules() -> Vec<SystemRule> {
    let mut rules = Vec::with_capacity(48);
    rules.extend(builtin_defense_rules());
    rules.extend(builtin_macsy_rules());
    rules.extend(builtin_bgc_rules());
    rules
}

/// 25 DefenseFinder-essence prokaryotic anti-phage defense system rules.
pub fn builtin_defense_rules() -> Vec<SystemRule> {
    use GeneRole::{Accessory, Forbidden, Mandatory};
    let def_rule = |stype: &str, sub: &str, min_m: usize, min_g: usize, space: usize, slots: Vec<RuleGeneSlot>| SystemRule {
        domain: SystemDomain::Defense,
        system_type: stype.to_string(),
        subtype: sub.to_string(),
        activity: "Defense".to_string(),
        min_mandatory_genes_required: min_m,
        min_genes_required: min_g,
        inter_gene_max_space: space,
        max_bp_space: None,
        space_mode: SpaceMode::GeneSteps,
        flank_bp: 0,
        max_nb_genes: None,
        arbitration_group: String::new(),
        max_evalue: None,
        min_profile_cov: None,
        single_slot_per_gene: false,
        slots,
    };

    // Shared CRISPR slots
    let cas1 = |r| slot("Cas1", r, &["PF01867"], &["cas1"], &["cas1"], &["crispr-associated endonuclease cas1", "crispr-associated protein cas1", "crispr-associated+cas1"], &[]);
    let cas2 = |r| slot("Cas2", r, &["PF09827"], &["cas2"], &["cas2"], &["crispr-associated endoribonuclease cas2", "crispr-associated protein cas2", "crispr-associated+cas2"], &[]);
    let cas3 = |r| slot("Cas3", r, &[], &["cas3", "cas3_hd", "cas3_core"], &["cas3", "cas3a", "cas3b"], &["crispr-associated helicase cas3", "crispr-associated+cas3", "cas3 helicase"], &[]);
    let cas4 = |r| slot("Cas4", r, &["PF01930"], &["cas4"], &["cas4"], &["crispr-associated exonuclease cas4", "crispr-associated+cas4"], &[]);
    let cas5 = |r| slot("Cas5", r, &["PF09704"], &["cas5", "cas5d", "cas5e", "cas5h", "csy2"], &["cas5", "cas5d", "cas5e", "cas5h", "csy2"], &["crispr-associated+cas5", "crispr-associated+csy2"], &[]);
    let cas6 = |r| slot("Cas6", r, &["PF01881", "PF09618"], &["cas6", "cas6e", "cas6f", "csy4"], &["cas6", "cas6e", "cas6f", "csy4"], &["crispr-associated+cas6", "crispr-associated+csy4"], &[]);
    let cas7 = |r| slot("Cas7", r, &["PF05107", "PF09615", "PF09622"], &["cas7", "cse4", "csy3", "csh2", "csd2"], &["cas7", "cse4", "csy3", "csh2", "csd2"], &["crispr-associated+cas7", "crispr-associated+cse4", "crispr-associated+csy3"], &[]);
    let cas8 = |r| slot("Cas8", r, &["PF09481", "PF09485"], &["cas8", "cas8a", "cas8b", "cas8c", "cas8e", "cas8f", "cse1", "csy1"], &["cas8", "cas8a", "cas8b", "cas8c", "cas8e", "cas8f", "cse1", "csy1"], &["crispr-associated+cas8", "crispr-associated+cse1", "crispr-associated+csy1"], &[]);
    let cas9 = |r| slot("Cas9", r, &["PF16592", "PF16593", "PF16595"], &["cas9", "csn1"], &["cas9", "csn1"], &["crispr-associated endonuclease cas9", "crispr-associated+cas9"], &[]);
    let cas10 = |r| slot("Cas10", r, &["PF03750", "PF09706"], &["cas10", "csm1", "cmr2"], &["cas10", "csm1", "cmr2"], &["crispr-associated+cas10", "crispr-associated+csm1", "crispr-associated+cmr2"], &[]);
    let cas12 = |r| slot("Cas12", r, &["PF19306"], &["cas12", "cas12a", "cpf1", "c2c1", "cas12b"], &["cas12", "cas12a", "cpf1", "c2c1", "cas12b"], &["crispr-associated+cas12", "cpf1", "cas12a"], &[]);

    vec![
        // 1-5: CRISPR-Cas (Type I, II, III, V, Adaptation)
        def_rule("CRISPR-Cas", "CAS_Class1-Subtype-I", 1, 2, 5, vec![
            cas3(Mandatory),
            cas1(Accessory),
            cas2(Accessory),
            cas4(Accessory),
            cas5(Accessory),
            cas6(Accessory),
            cas7(Accessory),
            cas8(Accessory),
            cas9(Forbidden),
            cas10(Forbidden),
            cas12(Forbidden),
        ]),
        def_rule("CRISPR-Cas", "CAS_Class2-Subtype-II", 1, 1, 5, vec![
            cas9(Mandatory),
            cas1(Accessory),
            cas2(Accessory),
            slot("Csn2", Accessory, &["PF09659"], &["csn2"], &["csn2"], &["crispr-associated+csn2"], &[]),
            cas4(Accessory),
            cas3(Forbidden),
            cas10(Forbidden),
        ]),
        def_rule("CRISPR-Cas", "CAS_Class1-Subtype-III", 1, 2, 5, vec![
            cas10(Mandatory),
            slot("Csm_Cmr", Accessory, &["PF03787", "PF09670", "PF09700"], &["csm2", "csm3", "csm4", "csm5", "csm6", "cmr1", "cmr3", "cmr4", "cmr5", "cmr6"], &["csm2", "csm3", "csm4", "csm5", "csm6", "cmr1", "cmr3", "cmr4", "cmr5", "cmr6"], &["crispr-associated+csm", "crispr-associated+cmr"], &[]),
            cas1(Accessory),
            cas2(Accessory),
            cas6(Accessory),
            cas3(Forbidden),
            cas9(Forbidden),
        ]),
        def_rule("CRISPR-Cas", "CAS_Class2-Subtype-V", 1, 1, 5, vec![
            cas12(Mandatory),
            cas1(Accessory),
            cas2(Accessory),
            cas4(Accessory),
            cas3(Forbidden),
            cas9(Forbidden),
            cas10(Forbidden),
        ]),
        def_rule("CRISPR-Cas", "CAS_Cluster", 1, 2, 4, vec![
            cas1(Mandatory),
            cas2(Accessory),
            cas4(Accessory),
            cas6(Accessory),
            slot("Cas_generic", Accessory, &[], &["cas"], &[], &["crispr-associated"], &[]),
            cas3(Forbidden),
            cas9(Forbidden),
            cas10(Forbidden),
            cas12(Forbidden),
        ]),

        // 6-9: Restriction-Modification (Type I, II, III, IV)
        def_rule("RM", "RM_Type_I", 2, 2, 5, vec![
            slot("RM_Type_I__REase", Mandatory, &["PF04313"], &["rm_type_i__rease", "hsdr"], &["hsdr"], &["type i restriction+subunit r", "type i restriction enzyme r", "type i restriction+endonuclease", "type i restriction-modification+subunit r", "hsdr"], &["type ii", "type iii", "type iv", "methyltransferase", "specificity"]),
            slot("RM_Type_I__MTase", Mandatory, &["PF02384", "PF12161"], &["rm_type_i__mtase", "hsdm"], &["hsdm"], &["type i restriction+methyltransferase", "type i restriction+subunit m", "type i restriction enzyme m", "type i restriction-modification+subunit m", "hsdm"], &["type ii", "type iii", "type iv", "trna", "rrna", "ribosomal", "specificity"]),
            slot("RM_Type_I__S", Mandatory, &["PF01420"], &["rm_type_i__s", "hsds"], &["hsds"], &["type i restriction+specificity", "type i restriction+subunit s", "type i restriction-modification+subunit s", "restriction-modification+specificity", "hsds"], &["type ii", "type iii", "type iv", "methyltransferase"]),
        ]),
        def_rule("RM", "RM_Type_II", 2, 2, 4, vec![
            slot("RM_Type_II__REase", Mandatory, &["PF02945", "PF09491", "PF09556", "PF09562", "PF09588", "PF13588"], &["rm_type_ii__rease", "type_ii_rease"], &["ecor", "bamhi", "hindiii", "sau3ai", "dpnii"], &["type ii restriction endonuclease", "type-2 restriction enzyme", "site-specific restriction endonuclease", "restriction endonuclease"], &["type i ", "type iii", "type iv", "mrr", "mcr", "hsdr", "methyltransferase", "regulator"]),
            slot("RM_Type_II__MTase", Mandatory, &["PF00145", "PF01555", "PF02086", "PF13659"], &["rm_type_ii__mtase", "type_ii_mtase"], &["dcm", "dam"], &["site-specific dna-methyltransferase", "modification methylase", "adenine-specific dna-methyltransferase", "cytosine-specific dna-methyltransferase", "dna (cytosine-5-)-methyltransferase", "n-6 dna methylase", "type ii+methyltransferase", "restriction-modification+methyltransferase"], &["type i ", "type iii", "trna", "rrna", "ribosomal", "protein methyltransferase", "o-methyltransferase", "glutamine", "isoaspartate", "ubiquinone", "uroporphyrinogen"]),
        ]),
        def_rule("RM", "RM_Type_III", 2, 2, 3, vec![
            slot("RM_Type_III__REase", Mandatory, &["PF04851"], &["rm_type_iii__rease", "res"], &["res"], &["type iii restriction+res", "type iii restriction endonuclease", "type iii restriction-modification+res"], &["type i ", "type ii", "type iv"]),
            slot("RM_Type_III__MTase", Mandatory, &[], &["rm_type_iii__mtase", "mod"], &["mod"], &["type iii restriction+mod", "type iii restriction+methyltransferase", "type iii+modification methylase"], &["type i ", "type ii", "type iv", "trna", "rrna"]),
        ]),
        def_rule("RM", "RM_Type_IV", 1, 1, 3, vec![
            slot("RM_Type_IV__Mrr_McrBC", Mandatory, &["PF10117"], &["rm_type_iv", "mrr", "mcrb", "mcrc", "mcra", "gmrs", "gmrd"], &["mrr", "mcra", "mcrb", "mcrc", "gmrs", "gmrd"], &["type iv+restriction", "mrr restriction", "restriction endonuclease type iv", "mrr domain-containing", "5-methylcytosine-specific restriction", "methylated dna+endonuclease", "mcrb", "mcrc"], &["methyl-coenzyme m reductase"]),
        ]),

        // 10-14: Toxin-Antitoxin systems (MazEF, RelBE, VapBC, HigBA, HicAB)
        def_rule("TA", "TA_MazEF", 2, 2, 2, vec![
            slot("MazF", Mandatory, &["PF02452"], &["mazf", "pemk", "chpa", "kid"], &["mazf", "pemk", "chpa", "kid"], &["mrna interferase mazf", "pemk/mazf", "toxin mazf", "mazf family toxin"], &["antitoxin", "mazg"]),
            slot("MazE", Mandatory, &["PF04014", "PF04013"], &["maze", "pemi", "chpb", "kis"], &["maze", "pemi", "chpb", "kis"], &["antitoxin maze", "maze/pemi", "mazef+antitoxin", "antitoxin"], &["toxin+mazf", "hicb", "relb", "vapb", "higa"]),
        ]),
        def_rule("TA", "TA_RelBE", 2, 2, 2, vec![
            slot("RelE", Mandatory, &["PF05016", "PF06296"], &["rele", "yoeb", "pare"], &["rele", "yoeb", "pare"], &["toxin rele", "rele/pare", "mrna interferase rele", "rele family toxin", "toxin pare", "toxin yoeb"], &["antitoxin"]),
            slot("RelB", Mandatory, &["PF04221", "PF06154"], &["relb", "yefm", "pard", "dinj"], &["relb", "yefm", "pard", "dinj"], &["antitoxin relb", "relb/dinj", "phd/yefm", "antitoxin pard", "antitoxin yefm", "antitoxin"], &["toxin+rele", "hicb", "maze", "vapb", "higa"]),
        ]),
        def_rule("TA", "TA_VapBC", 2, 2, 2, vec![
            slot("VapC", Mandatory, &["PF01850"], &["vapc"], &["vapc"], &["ribonuclease vapc", "toxin vapc", "vapc family toxin", "pin domain+toxin"], &["antitoxin"]),
            slot("VapB", Mandatory, &["PF09957", "PF02604", "PF04014"], &["vapb"], &["vapb"], &["antitoxin vapb", "vapb family antitoxin", "abrb/maze/spovt", "antitoxin"], &["toxin+vapc", "hicb", "relb", "higa"]),
        ]),
        def_rule("TA", "TA_HigBA", 2, 2, 2, vec![
            slot("HigB", Mandatory, &["PF09907"], &["higb"], &["higb"], &["toxin higb", "mrna interferase higb", "higb family toxin"], &["antitoxin"]),
            slot("HigA", Mandatory, &[], &["higa"], &["higa"], &["antitoxin higa", "higa family antitoxin", "antitoxin"], &["toxin+higb", "hicb", "relb", "vapb", "maze"]),
        ]),
        def_rule("TA", "TA_HicAB", 2, 2, 2, vec![
            slot("HicA", Mandatory, &["PF07927"], &["hica"], &["hica"], &["toxin hica", "hica family toxin", "hica-like toxin"], &["antitoxin"]),
            slot("HicB", Mandatory, &["PF05534", "PF15919"], &["hicb"], &["hicb"], &["antitoxin hicb", "hicb-like antitoxin", "hicb family antitoxin"], &["toxin+hica"]),
        ]),

        // 15: CBASS
        def_rule("CBASS", "CBASS", 2, 2, 4, vec![
            slot("CD-NTase", Mandatory, &["PF18144"], &["cd_ntase", "cdntase", "cgas", "dncv", "cbass__cyclase"], &["dncv", "cgas"], &["cgas/dncv-like nucleotidyltransferase", "cd-ntase", "cyclic oligonucleotide-based antiphage", "cbass+cyclase"], &[]),
            slot("CBASS_Effector", Mandatory, &["PF09509", "PF01844"], &["capv", "cap2", "cap3", "cap4", "cap5", "saved", "horma", "cbass__effector"], &["capv", "cap2", "cap3", "cap4", "cap5"], &["cbass+effector", "saved domain", "cap4", "cap5", "capv", "patatin-like phospholipase", "horma domain"], &[]),
            slot("CBASS_Ancillary", Accessory, &[], &["cap2", "cap3", "e1_e2", "jAB"], &[], &["cbass", "ubiquitin-like+cbass"], &[]),
        ]),

        // 16: Thoeris
        def_rule("Thoeris", "Thoeris", 2, 2, 3, vec![
            slot("ThsB", Mandatory, &["PF01582", "PF13676"], &["thsb", "thoeris__thsb"], &["thsb"], &["thoeris+thsb", "tir domain"], &[]),
            slot("ThsA", Mandatory, &["PF02146", "PF13289"], &["thsa", "thoeris__thsa"], &["thsa"], &["thoeris+thsa", "sir2+nad", "sir2-like domain", "sirtuin+defense"], &[]),
        ]),

        // 17: Gabija
        def_rule("Gabija", "Gabija", 2, 2, 2, vec![
            slot("GajA", Mandatory, &["PF13175"], &["gaja", "gabija__gaja"], &["gaja"], &["gabija+gaja", "gabija crispr-associated", "gaja"], &[]),
            slot("GajB", Mandatory, &[], &["gajb", "gabija__gajb"], &["gajb"], &["gabija+gajb", "gajb", "uvrd-like helicase", "uvrd/rep family helicase"], &[]),
        ]),

        // 18: Retron
        def_rule("Retron", "Retron", 2, 2, 3, vec![
            slot("RT_Retron", Mandatory, &["PF00078"], &["retron__rt", "rt_retron", "retron"], &["ret"], &["retron-type reverse transcriptase", "retron reverse transcriptase", "reverse transcriptase"], &["group ii intron", "intron maturase", "ltr", "telomerase"]),
            slot("Retron_Effector", Mandatory, &["PF09509"], &["retron__effector", "retron_effector"], &[], &["retron+effector", "retron-associated", "nucleoside deoxyribosyltransferase", "toprim+retron", "tir domain", "hnh endonuclease"], &[]),
        ]),

        // 19: Wadjet
        def_rule("Wadjet", "Wadjet", 3, 3, 4, vec![
            slot("JetA", Mandatory, &[], &["jeta", "mkta", "wadjet__jeta"], &["jeta", "mkta"], &["wadjet+jeta", "wadjet system protein a"], &[]),
            slot("JetB", Mandatory, &[], &["jetb", "mktb", "wadjet__jetb"], &["jetb", "mktb"], &["wadjet+jetb", "wadjet system protein b"], &[]),
            slot("JetC", Mandatory, &[], &["jetc", "mktc", "wadjet__jetc"], &["jetc", "mktc"], &["wadjet+jetc", "wadjet system protein c"], &[]),
            slot("JetD", Mandatory, &[], &["jetd", "wadjet__jetd"], &["jetd"], &["wadjet+jetd", "wadjet system protein d"], &[]),
        ]),

        // 20: BREX
        def_rule("BREX", "BREX", 2, 2, 5, vec![
            slot("PglZ", Mandatory, &["PF08665"], &["pglz", "brxz", "brex__pglz"], &["pglz", "brxz"], &["pglz", "brex+pglz", "bacteriophage exclusion+pglz"], &[]),
            slot("BrxC", Mandatory, &[], &["brxc", "pgly", "brex__brxc"], &["brxc", "pgly"], &["brxc", "pgly", "brex+brxc", "bacteriophage exclusion+brxc"], &[]),
            slot("PglX", Mandatory, &[], &["pglx", "brxx", "brex__pglx"], &["pglx", "brxx"], &["pglx", "brxx", "brex+methyltransferase", "bacteriophage exclusion+methyltransferase"], &[]),
            slot("BrxA", Accessory, &[], &["brxa", "brex__brxa"], &["brxa"], &["brxa", "brex+brxa"], &[]),
            slot("BrxB", Accessory, &[], &["brxb", "brex__brxb"], &["brxb"], &["brxb", "brex+brxb"], &[]),
            slot("BrxL", Accessory, &[], &["brxl", "brex__brxl"], &["brxl"], &["brxl", "brex+brxl"], &[]),
        ]),

        // 21: DISARM
        def_rule("DISARM", "DISARM", 2, 3, 5, vec![
            slot("DrmA", Mandatory, &[], &["drma", "disarm__drma"], &["drma"], &["disarm+drma", "drma"], &[]),
            slot("DrmB", Mandatory, &["PF09369"], &["drmb", "disarm__drmb"], &["drmb"], &["disarm+drmb", "drmb", "duf1998"], &[]),
            slot("DrmC", Mandatory, &["PF13091"], &["drmc", "disarm__drmc"], &["drmc"], &["disarm+drmc", "drmc"], &[]),
            slot("DrmM", Accessory, &["PF01555", "PF00145"], &["drmm", "drmmi", "drmmii", "disarm__drmm"], &["drmm", "drmmi", "drmmii"], &["disarm+methyltransferase", "dna+methyltransferase"], &["trna", "rrna"]),
            slot("DrmD", Accessory, &[], &["drmd", "disarm__drmd"], &["drmd"], &["disarm+drmd", "drmd"], &[]),
        ]),

        // 22: Abi (Abortive infection)
        def_rule("Abi", "Abi", 1, 1, 3, vec![
            slot("Abi_core", Mandatory, &["PF07751", "PF08843", "PF10906", "PF14253", "PF14355"], &["abi", "abia", "abib", "abic", "abid", "abie", "abiei", "abieii", "abif", "abig", "abih", "abii", "abij", "abik", "abil", "abin", "abio", "abip", "abiq", "abit", "abiu", "abiv", "abiz"], &["abia", "abib", "abic", "abid", "abie", "abiei", "abieii", "abif", "abig", "abih", "abii", "abij", "abik", "abil", "abin", "abio", "abip", "abiq", "abit", "abiu", "abiv", "abiz"], &["abortive infection", "phage abortive infection", "abieii", "abi family"], &["caax protease", "rce1"]),
        ]),

        // 23: Lamassu
        def_rule("Lamassu", "Lamassu", 2, 2, 3, vec![
            slot("LmuB", Mandatory, &[], &["lmub", "ddmc", "lamassu__lmub"], &["lmub", "ddmc"], &["lamassu+lmub", "lmub", "ddmc"], &[]),
            slot("LmuA", Mandatory, &[], &["lmua", "ddma", "lamassu__lmua"], &["lmua", "ddma"], &["lamassu+lmua", "lmua", "ddma"], &[]),
            slot("LmuC", Accessory, &[], &["lmuc", "ddmb", "lamassu__lmuc"], &["lmuc", "ddmb"], &["lamassu+lmuc", "lmuc", "ddmb"], &[]),
        ]),

        // 24: Hachiman
        def_rule("Hachiman", "Hachiman", 2, 2, 2, vec![
            slot("HamA", Mandatory, &["PF08878"], &["hama", "hachiman__hama"], &["hama"], &["hachiman+hama", "hama", "duf1837"], &[]),
            slot("HamB", Mandatory, &[], &["hamb", "hachiman__hamb"], &["hamb"], &["hachiman+hamb", "hamb", "superfamily ii helicase", "sf2 helicase", "dead/deah box helicase", "atp-dependent helicase"], &[]),
        ]),

        // 25: Zorya
        def_rule("Zorya", "Zorya", 2, 2, 4, vec![
            slot("ZorA", Mandatory, &[], &["zora", "zorya__zora"], &["zora"], &["zorya+zora", "zora"], &[]),
            slot("ZorB", Mandatory, &[], &["zorb", "zorya__zorb"], &["zorb"], &["zorya+zorb", "zorb"], &[]),
            slot("ZorC", Mandatory, &[], &["zorc", "zorya__zorc"], &["zorc"], &["zorya+zorc", "zorc"], &[]),
            slot("ZorD", Mandatory, &[], &["zord", "zorya__zord"], &["zord"], &["zorya+zord", "zord"], &[]),
        ]),
    ]
}

/// 9 MacSyFinder-essence macromolecular secretion, motility, and conjugation systems.
pub fn builtin_macsy_rules() -> Vec<SystemRule> {
    use GeneRole::{Accessory, Forbidden, Mandatory};
    let msf_rule = |stype: &str, sub: &str, act: &str, min_m: usize, min_g: usize, space: usize, slots: Vec<RuleGeneSlot>| SystemRule {
        domain: SystemDomain::MacSy,
        system_type: stype.to_string(),
        subtype: sub.to_string(),
        activity: act.to_string(),
        min_mandatory_genes_required: min_m,
        min_genes_required: min_g,
        inter_gene_max_space: space,
        max_bp_space: None,
        space_mode: SpaceMode::GeneSteps,
        flank_bp: 0,
        max_nb_genes: None,
        arbitration_group: String::new(),
        max_evalue: None,
        min_profile_cov: None,
        single_slot_per_gene: false,
        slots,
    };

    let relaxase_slot = |r| slot(
        "MOB_Relaxase",
        r,
        &["PF03432", "PF03389", "PF01076", "PF05713", "PF07514"],
        &["mob_relaxase", "moba", "mobb", "mobc", "mobf", "mobh", "mobp", "mobq", "mobt", "mobv", "trai", "vird2"],
        &["moba", "mobf", "mobh", "mobp", "mobq", "mobt", "mobv", "trai", "vird2"],
        &["relaxase", "mobilization protein mob", "conjugal transfer+trai", "conjugative relaxase"],
        &["molybdopterin"],
    );
    let virb4_slot = |r| slot(
        "VirB4",
        r,
        &["PF12846", "PF03135"],
        &["virb4", "t4ss_virb4", "trac", "trau", "trbe"],
        &["virb4", "trbe", "trau"],
        &["type iv secretion+virb4", "virb4", "conjugal transfer+trbe", "conjugative+virb4", "type iv secretory+virb4"],
        &[],
    );
    let vird4_slot = |r| slot(
        "T4CP_VirD4",
        r,
        &["PF02534", "PF12696"],
        &["t4cp", "vird4", "trad", "trag", "trbc"],
        &["vird4", "trad", "trag"],
        &["type iv+coupling protein", "vird4", "conjugal transfer+trad", "conjugal transfer+trag", "coupling protein+tra"],
        &[],
    );

    vec![
        // 1. T1SS
        msf_rule("T1SS", "TXSScan/T1SS", "Secretion", 2, 2, 5, vec![
            slot("T1SS_ABC", Mandatory, &["PF03412"], &["t1ss_abc", "hlyb", "aprd", "prtd", "lktb", "rtxb"], &["hlyb", "aprd", "prtd", "lktb", "rtxb", "lapb"], &["type i secretion+atp", "type i secretion+permease", "type i secretion+abc", "hlyb", "hemolysin secretion atp-binding"], &[]),
            slot("T1SS_MFP", Mandatory, &["PF00529", "PF12700", "PF13437"], &["t1ss_mfp", "hlyd", "apre", "prte", "lktd"], &["hlyd", "apre", "prte", "lktd", "lapc"], &["type i secretion+adaptor", "type i secretion+hlyd", "hlyd family secretion", "membrane fusion protein+secretion"], &["multidrug", "efflux", "rnd"]),
            slot("T1SS_OMF", Mandatory, &["PF02321"], &["t1ss_omf", "tolc", "aprf", "prtf"], &["tolc", "aprf", "prtf"], &["type i secretion outer membrane", "tolc family type i secretion", "outer membrane channel tolc"], &[]),
        ]),

        // 2. T2SS
        msf_rule("T2SS", "TXSScan/T2SS", "Secretion", 2, 3, 8, vec![
            slot("T2SS_GspD", Mandatory, &["PF00263"], &["t2ss_gspd", "gspd", "puld", "xcpq", "epsd", "outd"], &["gspd", "puld", "xcpq", "epsd", "outd"], &["type ii secretion+protein d", "type ii secretion+secretin", "gspd"], &["type iii", "pilq", "pilus"]),
            slot("T2SS_GspE", Mandatory, &["PF00437"], &["t2ss_gspe", "gspe", "pule", "xcpr", "epse", "oute", "hxcr"], &["gspe", "pule", "xcpr", "epse", "oute", "hxcr"], &["type ii secretion+protein e", "type ii secretion+e domain", "type ii secretion+atpase", "gspe", "hxcr"], &["pilb", "pilt", "pilu", "pilus", "tad"]),
            slot("T2SS_GspF", Mandatory, &["PF00482"], &["t2ss_gspf", "gspf", "pulf", "xcps", "epsf", "outf"], &["gspf", "pulf", "xcps", "epsf", "outf"], &["type ii secretion+protein f", "type ii secretion+f family", "type ii secretion+gspf", "gspf"], &["pilc", "pilus", "tad"]),
            slot("T2SS_GspG", Mandatory, &["PF08334"], &["t2ss_gspg", "gspg", "pulg", "xcpt", "epsg", "outg"], &["gspg", "pulg", "xcpt", "epsg", "outg"], &["type ii secretion+protein g", "type ii secretion+core protein g", "gspg"], &[]),
            slot("T2SS_GspC", Accessory, &[], &["t2ss_gspc", "gspc", "pulc"], &["gspc", "pulc", "epsc", "outc"], &["type ii secretion+protein c", "gspc"], &[]),
            slot("T2SS_GspH_K", Accessory, &["PF12019", "PF05134", "PF04612", "PF01478"], &["gsph", "gspi", "gspj", "gspk", "gspl", "gspm", "gspn", "gspo"], &["gsph", "gspi", "gspj", "gspk", "gspl", "gspm", "gspn", "gspo"], &["type ii secretion+protein h", "type ii secretion+protein i", "type ii secretion+protein j", "type ii secretion+protein k", "type ii secretion+protein l", "type ii secretion+protein m", "type ii secretion+protein n", "type ii secretion+protein o"], &[]),
            slot("T4P_PilQ_Forb", Forbidden, &[], &["t4p_pilq", "pilq", "rcpa"], &["pilq", "pilt", "pilu", "rcpa", "tada"], &["type iv pilus+pilq", "pilus+pilq", "tad+rcpa"], &[]),
        ]),

        // 3. T3SS
        msf_rule("T3SS", "TXSScan/T3SS", "Secretion", 2, 3, 8, vec![
            slot("T3SS_SctV", Mandatory, &["PF00771"], &["t3ss_sctv", "sctv", "yscv", "inva", "hrcv", "escv", "lcrd", "mxia"], &["sctv", "yscv", "inva", "hrcv", "escv", "lcrd", "mxia"], &["type iii secretion+sctv", "type iii secretion+hrcv", "type iii secretion+yscv", "type iii secretion+inva", "type iii secretion+escv"], &["flagell", "flha"]),
            slot("T3SS_SctN", Mandatory, &[], &["t3ss_sctn", "sctn", "yscn", "invc", "hrcn", "escn"], &["sctn", "yscn", "invc", "hrcn", "escn"], &["type iii secretion+atpase", "type iii secretion+sctn", "type iii secretion+hrcn", "type iii secretion+yscn"], &["flagell", "flii"]),
            slot("T3SS_SctR", Mandatory, &["PF00813"], &["t3ss_sctr", "sctr", "yscr", "spap", "hrcr", "escr"], &["sctr", "yscr", "spap", "hrcr", "escr"], &["type iii secretion+yscr", "type iii secretion+hrcr", "type iii secretion+sctr"], &["flagell", "flip"]),
            slot("T3SS_SctU", Mandatory, &["PF01312"], &["t3ss_sctu", "sctu", "yscu", "spas", "hrcu", "escu"], &["sctu", "yscu", "spas", "hrcu", "escu"], &["type iii secretion+yscu", "type iii secretion+hrcu", "escu/yscu/hrcu"], &["flagell", "flhb"]),
            slot("T3SS_SctC", Mandatory, &[], &["t3ss_sctc", "sctc", "yscc", "invg", "hrcc", "escc"], &["sctc", "yscc", "invg", "hrcc", "escc"], &["type iii secretion+secretin", "type iii secretion+sctc", "type iii secretion+hrcc"], &["flagell"]),
            slot("T3SS_Acc", Accessory, &[], &["sctd", "sctf", "sctj", "sctq", "scts", "sctt", "yscf", "mxih", "prgi", "hprx"], &["sctd", "sctf", "sctj", "sctq", "scts", "sctt", "yscf", "mxih", "prgi", "hprx", "yscq", "hrcq", "hrcs", "hrct"], &["type iii secretion+needle", "type iii secretion+hprx", "type iii secretion+yscf", "type iii secretion+apparatus", "type iii secretion system"], &["flagell"]),
            slot("Flagellum_Forb", Forbidden, &[], &["flg_mota", "flg_motb", "flg_flic", "flg_flge", "flg_flgg"], &["mota", "motb", "flic", "flge", "flgg", "flim", "flin", "flha", "flip", "fliq", "flir"], &["flagellar motor", "flagellin", "flagellar hook", "flagellar basal-body", "flagellar biosynthetic"], &[]),
        ]),

        // 4. T4SS / CONJ (Conjugation machinery — flags conjugative plasmids & ICEs)
        msf_rule("T4SS_CONJ", "CONJScan/T4SS", "Conjugation", 2, 2, 10, vec![
            virb4_slot(Mandatory),
            vird4_slot(Mandatory),
            relaxase_slot(Mandatory),
            slot("VirB6", Accessory, &["PF04610"], &["virb6", "trbl"], &["virb6", "trbl"], &["type iv secretion+virb6", "conjugal transfer+trbl", "trbl/virb6"], &[]),
            slot("VirB8", Accessory, &["PF04335"], &["virb8", "trbf"], &["virb8", "trbf"], &["type iv secretion+virb8", "virb8"], &[]),
            slot("VirB9", Accessory, &["PF03524"], &["virb9", "trbg"], &["virb9", "trbg"], &["type iv secretion+virb9", "virb9"], &[]),
            slot("VirB10", Accessory, &["PF03743"], &["virb10", "trbi"], &["virb10", "trbi"], &["type iv secretion+virb10", "virb10", "trbi"], &[]),
            slot("VirB_Tra_Acc", Accessory, &["PF05101"], &["virb1", "virb2", "virb3", "virb5", "virb11", "trae", "traf", "trah", "trak", "tral", "tran", "trav", "traw"], &["virb1", "virb2", "virb3", "virb5", "virb11", "trae", "traf", "trah", "trak", "tral", "tran", "trav", "traw", "trbb", "trbc", "trbd", "trbj"], &["conjugal transfer protein", "conjugative transfer protein", "type iv secretion+virb"], &[]),
        ]),

        // 5. T4SS (Non-conjugative secretion)
        msf_rule("T4SS", "TXSScan/T4SS", "Secretion", 2, 3, 8, vec![
            virb4_slot(Mandatory),
            slot("VirB6", Mandatory, &["PF04610"], &["virb6"], &["virb6"], &["type iv secretion+virb6", "virb6"], &[]),
            slot("VirB8", Mandatory, &["PF04335"], &["virb8"], &["virb8"], &["type iv secretion+virb8", "virb8"], &[]),
            slot("VirB9", Mandatory, &["PF03524"], &["virb9"], &["virb9"], &["type iv secretion+virb9", "virb9"], &[]),
            slot("VirB10", Mandatory, &["PF03743"], &["virb10"], &["virb10"], &["type iv secretion+virb10", "virb10"], &[]),
            vird4_slot(Accessory),
            slot("VirB_Acc", Accessory, &["PF05101"], &["virb1", "virb2", "virb3", "virb5", "virb11"], &["virb1", "virb2", "virb3", "virb5", "virb11"], &["type iv secretion+virb"], &[]),
            relaxase_slot(Forbidden),
        ]),

        // 6. T6SS
        msf_rule("T6SS", "TXSScan/T6SS", "Secretion", 2, 3, 8, vec![
            slot("TssB", Mandatory, &["PF05591"], &["tssb", "vipa", "impb"], &["tssb", "vipa", "impb"], &["type vi secretion+tssb", "type vi secretion+vipa", "type vi secretion+sheath"], &[]),
            slot("TssC", Mandatory, &["PF05943"], &["tssc", "vipb", "impc"], &["tssc", "vipb", "impc"], &["type vi secretion+tssc", "type vi secretion+vipb"], &[]),
            slot("TssM", Mandatory, &["PF12790"], &["tssm", "icmf", "vask"], &["tssm", "icmf", "vask"], &["type vi secretion+tssm", "type vi secretion+icmf", "icmf-related"], &[]),
            slot("TssL", Mandatory, &["PF05947"], &["tssl", "dotu", "impk"], &["tssl", "dotu", "impk"], &["type vi secretion+tssl", "type vi secretion+dotu", "ompA/motb+type vi"], &[]),
            slot("TssH_ClpV", Mandatory, &[], &["tssh", "clpv"], &["tssh", "clpv"], &["type vi secretion+clpv", "type vi secretion+tssh", "clpv"], &[]),
            slot("T6SS_Acc", Accessory, &["PF05638", "PF04717", "PF04965", "PF05942", "PF05936", "PF05932", "PF05946"], &["tssa", "tssd", "hcp", "tsse", "tssf", "tssg", "tssi", "vgrg", "tssj", "tssk"], &["tssa", "tssd", "hcp", "tsse", "tssf", "tssg", "tssi", "vgrg", "tssj", "tssk"], &["type vi secretion", "vgrg", "hcp family type vi"], &[]),
        ]),

        // 7. T7SS (ESX / Type VII)
        msf_rule("T7SS", "TXSScan/T7SS", "Secretion", 2, 2, 8, vec![
            slot("EccC", Mandatory, &[], &["eccc", "eccca", "ecccb", "yukb", "essc"], &["eccc", "eccca", "ecccb", "yukb", "essc"], &["type vii secretion+eccc", "type vii secretion+essc", "type vii secretion+yukb", "eccca", "ecccb", "essc"], &[]),
            slot("EccB", Mandatory, &["PF05108"], &["eccb", "essb"], &["eccb", "essb"], &["type vii secretion+eccb", "type vii secretion+essb", "eccb"], &[]),
            slot("EccD", Mandatory, &["PF08817"], &["eccd", "yukd"], &["eccd", "yukd"], &["type vii secretion+eccd", "type vii secretion+yukd", "eccd"], &[]),
            slot("WXG100", Mandatory, &["PF06013"], &["wxg100", "esxa", "esxb", "esxc"], &["esxa", "esxb", "esxc", "esxd"], &["wxg100", "esat-6-like", "type vii secretion target"], &[]),
            slot("T7SS_Acc", Accessory, &[], &["ecca", "ecce", "mycp", "essa"], &["ecca", "ecce", "mycp", "essa"], &["type vii secretion", "mycp"], &[]),
        ]),

        // 8. Flagellum
        msf_rule("Flagellum", "TXSScan/Flagellum", "Motility", 2, 4, 8, vec![
            slot("FlhA", Mandatory, &[], &["flha"], &["flha"], &["flagellar biosynthesis protein flha", "flha"], &[]),
            slot("FliP", Mandatory, &[], &["flip"], &["flip"], &["flagellar biosynthetic protein flip", "flagellar+flip"], &[]),
            slot("FliQ", Mandatory, &[], &["fliq"], &["fliq"], &["flagellar biosynthetic protein fliq", "flagellar+fliq"], &[]),
            slot("FliR", Mandatory, &[], &["flir"], &["flir"], &["flagellar biosynthetic protein flir", "flagellar+flir"], &[]),
            slot("FliF", Mandatory, &["PF01514"], &["flif"], &["flif"], &["flagellar m-ring", "flagellar+flif"], &["type iii"]),
            slot("FliI", Mandatory, &[], &["flii"], &["flii"], &["flagellum-specific atp synthase", "flagellar+flii"], &[]),
            slot("FliM_N_G", Mandatory, &["PF01052"], &["flim", "flin", "flig"], &["flim", "flin", "flig"], &["flagellar motor switch"], &["type iii"]),
            slot("FlgE_Hook", Mandatory, &[], &["flge", "flgd", "flgk", "flgl"], &["flge", "flgd", "flgk", "flgl"], &["flagellar hook"], &[]),
            slot("Flg_Rod_Ring", Accessory, &["PF00460", "PF02107", "PF02119"], &["flgb", "flgc", "flgf", "flgg", "flgh", "flgi", "flhb", "flhf", "flic", "flid", "flie", "flih", "flil", "flio", "mota", "motb", "motd"], &["flgb", "flgc", "flgf", "flgg", "flgh", "flgi", "flhb", "flhf", "flic", "flid", "flie", "flih", "flil", "flio", "mota", "motb", "motd"], &["flagellar basal-body", "flagellar p-ring", "flagellar l-ring", "flagellar motor protein", "flagellin", "flagellar biosynthesis", "flagellar assembly"], &["negative regulator of flagellin"]),
        ]),

        // 9. Tad / Type IV Pilus
        msf_rule("T4P_Tad", "TXSScan/T4P_Tad", "Motility", 2, 3, 8, vec![
            slot("PilQ_RcpA", Mandatory, &[], &["pilq", "rcpa", "cpac"], &["pilq", "rcpa", "cpac"], &["type iv pilus+pilq", "pilus+secretin", "tad+secretin", "rcpa", "cpac"], &[]),
            slot("PilB_TadA", Mandatory, &[], &["pilb", "pilt", "pilu", "tada", "cpaf"], &["pilb", "pilt", "pilu", "tada", "cpaf"], &["type iv pilus+pilb", "type iv pilus+pilt", "twitching motility+pilt", "tad+atpase", "tada", "cpaf"], &[]),
            slot("PilC_TadBC", Mandatory, &[], &["pilc", "tadb", "tadc", "cpag", "cpah"], &["pilc", "tadb", "tadc", "cpag", "cpah"], &["type iv pilus+pilc", "tad+tadb", "tad+tadc", "tadb", "tadc"], &[]),
            slot("PilA_Flp", Mandatory, &["PF07963", "PF04964"], &["pila", "pile", "flp", "tade", "tadf"], &["pila", "pile", "flp", "tade", "tadf"], &["type iv pilin", "flp family type ivb pilin", "type iv pilus+pila"], &["atpase", "tada", "secretin"]),
            slot("T4P_Tad_Acc", Accessory, &["PF11104", "PF05137", "PF04350", "PF04351"], &["pilm", "piln", "pilo", "pilp", "pild", "pilf", "pilw", "tadd", "tadg", "tadz", "rcpb", "rcpc"], &["pilm", "piln", "pilo", "pilp", "pild", "pilf", "pilw", "tadd", "tadg", "tadz", "rcpb", "rcpc"], &["type iv pilus+pilm", "type iv pilus+piln", "type iv pilus+pilo", "type iv pilus+pilp", "prepilin peptidase", "flp pilus assembly+tad"], &["tada", "pilq", "pilb", "pilc", "pilt"]),
        ]),
    ]
}

/// 14 antiSMASH-essence biosynthetic gene cluster (BGC) rules.
pub fn builtin_bgc_rules() -> Vec<SystemRule> {
    use GeneRole::{Accessory, Mandatory};
    let bgc_rule = |stype: &str, sub: &str, min_m: usize, min_g: usize, space: usize, max_bp: u64, flank: u64, slots: Vec<RuleGeneSlot>| SystemRule {
        domain: SystemDomain::Bgc,
        system_type: stype.to_string(),
        subtype: sub.to_string(),
        activity: "Biosynthesis".to_string(),
        min_mandatory_genes_required: min_m,
        min_genes_required: min_g,
        inter_gene_max_space: space,
        max_bp_space: Some(max_bp),
        space_mode: SpaceMode::GeneOrBp,
        flank_bp: flank,
        max_nb_genes: None,
        arbitration_group: String::new(),
        max_evalue: None,
        min_profile_cov: None,
        single_slot_per_gene: false,
        slots,
    };

    vec![
        // 1. NRPS (Condensation + AMP-binding)
        bgc_rule("NRPS", "NRPS", 2, 2, 10, 20_000, 10_000, vec![
            slot("Condensation", Mandatory, &["PF00668"], &["condensation", "nrps_c", "condensation_lcl", "condensation_dcl", "condensation_starter"], &["nrps"], &["non-ribosomal peptide", "nonribosomal peptide", "nrps", "condensation domain"], &["ribosomal protein"]),
            slot("AMP_binding", Mandatory, &["PF00501"], &["amp-binding", "amp_binding", "nrps_a"], &["nrps"], &["non-ribosomal peptide", "nonribosomal peptide", "nrps", "adenylation domain", "amp-binding"], &["ribosomal protein"]),
            slot("PP_binding", Accessory, &["PF00550"], &["pp-binding", "pp_binding", "pcp"], &[], &["peptidyl carrier", "phosphopantetheine attachment"], &[]),
            slot("Thioesterase", Accessory, &["PF00975"], &["thioesterase"], &[], &["thioesterase"], &[]),
            slot("MbtH", Accessory, &["PF03621"], &["mbth"], &["mbth"], &["mbth"], &[]),
        ]),

        // 2. T1PKS (PKS_KS + PKS_AT)
        bgc_rule("T1PKS", "T1PKS", 2, 2, 10, 20_000, 10_000, vec![
            slot("PKS_KS", Mandatory, &["PF00109", "PF02801"], &["pks_ks", "ketoacyl-synt", "ketoacyl-synt_c"], &["pks", "pksa", "pksb", "pksc", "pksd", "pkse", "pksj", "pksl", "pksm", "pksn", "pksr"], &["type i polyketide synthase", "polyketide synthase", "beta-ketoacyl synthase+polyketide", "pks+ketosynthase"], &["type iii", "chalcone", "stilbene", "3-oxoacyl-[acyl-carrier-protein] synthase", "3-oxoacyl-acp synthase", "fabb", "fabf", "fabh", "aryl polyene", "mitomycin"]),
            slot("PKS_AT", Mandatory, &["PF00698"], &["pks_at", "acyl_transf_1"], &["pks", "pksa", "pksj", "pksl", "pksm", "pksn", "pksr"], &["type i polyketide synthase", "polyketide synthase", "malonyl-coa+polyketide", "acyltransferase+polyketide"], &["type iii", "chalcone", "fabd", "malonyl coa-acyl carrier protein transacylase", "mitomycin"]),
            slot("PKS_KR_DH_ER", Accessory, &["PF08659", "PF14765", "PF08240", "PF00550", "PF00975"], &["pks_kr", "pks_dh", "pks_er", "pp-binding"], &[], &["polyketide+ketoreductase", "polyketide+dehydratase", "polyketide+enoylreductase"], &[]),
        ]),

        // 3. T3PKS (Chalcone/stilbene synthase N + C)
        bgc_rule("T3PKS", "T3PKS", 2, 2, 8, 20_000, 10_000, vec![
            slot("Chal_sti_synt_N", Mandatory, &["PF00195"], &["chal_sti_synt_n", "t3pks"], &["rppa", "phld"], &["type iii polyketide synthase", "chalcone/stilbene synthase", "chalcone synthase", "stilbene synthase", "polyketide synthase type iii", "1,3,6,8-tetrahydroxynaphthalene synthase"], &[]),
            slot("Chal_sti_synt_C", Mandatory, &["PF02797"], &["chal_sti_synt_c", "t3pks"], &["rppa", "phld"], &["type iii polyketide synthase", "chalcone/stilbene synthase", "chalcone synthase", "stilbene synthase", "polyketide synthase type iii", "1,3,6,8-tetrahydroxynaphthalene synthase"], &[]),
            slot("T3PKS_Acc", Accessory, &["PF00067"], &["p450"], &[], &["cytochrome p450", "o-methyltransferase"], &[]),
        ]),

        // 4. Terpene (Phytoene/squalene/terpene/lycopene synthases & cyclases)
        bgc_rule("terpene", "terpene", 1, 1, 8, 15_000, 10_000, vec![
            slot("Terpene_synth", Mandatory, &["PF00494", "PF03936", "PF06330", "PF19086", "PF13243", "PF13249", "PF05834"], &["sqs_psy", "terpene_synth_c", "tri5", "terpene_syn_c_2", "sqhop_cyclase_c", "sqhop_cyclase_n", "lycopene_cycl", "phytoene_synt"], &["crtb", "crty", "crtyb", "hpnc", "hpnd", "hpne", "shc", "sqs"], &["phytoene synthase", "phytoene/squalene synthetase", "squalene synthase", "squalene-hopene cyclase", "lycopene cyclase", "lycopene elongase", "terpene synthase", "terpene cyclase", "geosmin synthase", "2-methylisoborneol synthase", "hopene cyclase", "carotenoid cyclase"], &["regulator"]),
            slot("Phytoene_desat", Accessory, &["PF01593"], &["amino_oxidase", "crti"], &["crti", "crtd", "crtn"], &["phytoene desaturase", "phytoene dehydrogenase", "carotenoid", "zeta-carotene"], &[]),
            slot("Prenyltrans_acc", Accessory, &["PF00348"], &["polyprenyl_synt", "crte"], &["crte", "crtf", "crtz", "crto", "crtw"], &["geranylgeranyl", "prenyltransferase", "farnesyl pyrophosphate synthase", "beta-carotene", "zeaxanthin"], &[]),
        ]),

        // 5. RiPP / Bacteriocin
        bgc_rule("RiPP", "RiPP-bacteriocin", 1, 1, 6, 10_000, 5_000, vec![
            slot("Bacteriocin_core", Mandatory, &["PF02674", "PF05114", "PF10439", "PF01721", "PF08130", "PF09221", "PF04454"], &["colicin_v", "duf692", "bacteriocin_iic", "bacteriocin_ii", "bacteriocin_iii", "bacteriocin_iid", "linocin_m18", "bacteriocin"], &["lin", "mcca", "mccb"], &["bacteriocin", "linocin", "encapsulin", "microcin", "duf692"], &["bacteriocin immunity", "regulator"]),
            slot("RiPP_Acc", Accessory, &["PF02624", "PF05402", "PF04055", "PF03412"], &["ycao", "pqqd", "radical_sam", "peptidase_c39"], &[], &["bacteriocin+transporter", "ripp", "ycao", "pqqd"], &[]),
        ]),

        // 6. Lassopeptide (Asn_synthase + Transglut_core3 / lasso cyclase + B2 peptidase)
        bgc_rule("RiPP", "lassopeptide", 2, 2, 6, 10_000, 5_000, vec![
            slot("Lasso_cyclase", Mandatory, &["PF00733"], &["asn_synthase", "lasso_cyclase", "mcjc"], &["mcjc", "lasc", "larb"], &["lasso peptide+cyclase", "lassopeptide", "asparagine synthase+lasso"], &[]),
            slot("Lasso_B", Mandatory, &["PF13471", "PF05402"], &["transglut_core3", "pqqd", "lasso_b", "mcjb"], &["mcjb", "lasb"], &["lasso peptide+peptidase", "lasso peptide biosynthesis", "lassopeptide"], &[]),
        ]),

        // 7. Lanthipeptide
        bgc_rule("RiPP", "lanthipeptide", 1, 1, 8, 15_000, 10_000, vec![
            slot("LanC_LanM", Mandatory, &["PF05147", "PF04738", "PF14028", "PF13575"], &["lanc_like", "lant_dehydr_n", "lant_dehydr_c", "duf4135", "lanm", "lanc", "lanb"], &["lanc", "lanm", "lanb", "nisc", "nisb", "spac", "ramc"], &["lanthionine synthetase", "lanthipeptide", "lantibiotic dehydratase", "lantibiotic biosynthesis"], &[]),
            slot("Lan_Acc", Accessory, &["PF03412", "PF00082"], &["lanp", "lant"], &["lanp", "lant"], &["lantibiotic", "lanthipeptide"], &[]),
        ]),

        // 8. Siderophore (NI-siderophore IucA/IucC)
        bgc_rule("siderophore", "NI-siderophore", 1, 1, 6, 12_000, 5_000, vec![
            slot("IucA_IucC", Mandatory, &["PF04183"], &["iuca_iucc", "iuca", "iucc", "siderophore"], &["iuca", "iucc", "sbnc", "sbne", "desd", "alcc", "asba", "asbb"], &["aerobactin synthase", "iuca/iucc", "siderophore biosynthesis protein", "siderophore synthetase", "rhizobactin", "staphyloferrin", "desferrioxamine"], &["transporter", "receptor", "permease", "binding protein", "regulator", "exporter"]),
            slot("Siderophore_Acc", Accessory, &["PF13434", "PF06276"], &["k_oxygenase", "iucb", "iucd", "fhuf"], &["iucb", "iucd", "desb", "desc"], &["lysine+monooxygenase", "ornithine+monooxygenase", "siderophore+acetyltransferase", "aerobactin"], &[]),
        ]),

        // 9. Ectoine
        bgc_rule("ectoine", "ectoine", 1, 1, 5, 10_000, 5_000, vec![
            slot("EctC", Mandatory, &["PF06339"], &["ectoine_synth", "ectc"], &["ectc"], &["l-ectoine synthase", "ectoine synthase"], &["transporter", "permease", "binding", "regulator"]),
            slot("EctA_B_D", Accessory, &[], &["ecta", "ectb", "ectd"], &["ecta", "ectb", "ectd"], &["diaminobutyrate acetyltransferase", "diaminobutyrate--2-oxoglutarate", "ectoine hydroxylase", "ectoine dioxygenase"], &["transporter", "permease"]),
        ]),

        // 10. Arylpolyene
        bgc_rule("arylpolyene", "arylpolyene", 2, 2, 10, 20_000, 10_000, vec![
            slot("APE_KS", Mandatory, &[], &["ape_ks1", "ape_ks2", "apeo", "aper"], &["apeo", "aper"], &["aryl polyene", "arylpolyene", "beta-ketoacyl+aryl polyene"], &[]),
            slot("APE_Acc", Mandatory, &[], &["ape_ks", "apea", "apeb", "apec", "aped", "apee", "apef", "apeg", "apeh", "apei", "apej", "apek"], &["apea", "apeb", "apec", "aped", "apee", "apef", "apeg", "apeh", "apei", "apej", "apek"], &["aryl polyene", "arylpolyene", "3-hydroxyacyl-acp dehydratase+aryl"], &[]),
        ]),

        // 11. Betalactone (antiSMASH rule: HMGL-like + AMP-binding)
        bgc_rule("betalactone", "betalactone", 2, 2, 8, 15_000, 10_000, vec![
            slot("HMGL_like", Mandatory, &["PF00682"], &["hmgl-like", "hmgl_like", "betalactone"], &[], &["hydroxymethylglutaryl-coa lyase", "hmgl-like", "beta-lactone", "betalactone"], &["2-isopropylmalate synthase"]),
            slot("AMP_binding_BL", Mandatory, &["PF00501"], &["amp-binding", "amp_binding", "betalactone"], &[], &["amp-binding", "acyl-coa synthetase", "acyl-coa ligase", "beta-lactone", "betalactone"], &[]),
        ]),

        // 12. Phosphonate (PEP mutase)
        bgc_rule("phosphonate", "phosphonate", 1, 1, 8, 15_000, 10_000, vec![
            slot("PepM", Mandatory, &["PF13714"], &["pep_mutase", "pepm", "fom1", "frbd"], &["pepm", "fom1", "frbd"], &["phosphoenolpyruvate mutase", "phosphoenolpyruvate phosphomutase", "pep mutase"], &["transport", "permease", "c-p lyase", "isocitrate lyase"]),
            slot("PPD_Acc", Accessory, &["PF02775"], &["ppd", "aepy"], &["ppd", "aepy"], &["phosphonopyruvate decarboxylase", "phosphonoacetaldehyde"], &[]),
        ]),

        // 13. Phenazine
        bgc_rule("phenazine", "phenazine", 1, 1, 8, 15_000, 10_000, vec![
            slot("PhzB_F", Mandatory, &["PF03284", "PF02567"], &["phzc-phzf", "phenazine_biosynth", "phzb", "phzf"], &["phza", "phzb", "phzf"], &["phenazine biosynthesis", "trans-2,3-dihydro-3-hydroxyanthranilate isomerase"], &[]),
            slot("Phz_Acc", Accessory, &[], &["phzd", "phze", "phzg", "phzc"], &["phzc", "phzd", "phze", "phzg"], &["2-amino-4-deoxychorismate", "phenazine+isochorismatase", "phenazine+oxidase"], &[]),
        ]),

        // 14. Indole (secondary metabolite indole — excludes primary trpA/B/C/D/E and tailoring methyltransferases)
        bgc_rule("indole", "indole", 1, 1, 8, 15_000, 10_000, vec![
            slot("Indole_core", Mandatory, &["PF11991", "PF04820"], &["trp_dmat", "trp_halogenase", "viob", "vioa", "rebo", "rebd", "stao", "stad", "prna", "dmat"], &["vioa", "viob", "vioc", "viod", "vioe", "rebo", "rebd", "stao", "stad", "prna", "dmat"], &["tryptophan halogenase", "violacein biosynthesis", "dimethylallyltryptophan", "chromopyrrolic acid", "indole prenyltransferase", "rebeccamycin+oxidase", "rebeccamycin+synthase", "staurosporine+synthase"], &["indole-3-glycerol-phosphate", "tryptophan synthase", "methyltransferase"]),
            slot("Indole_Acc", Accessory, &["PF01494"], &["fad_binding_3"], &[], &["violacein", "tryptophan+monooxygenase"], &[]),
        ]),
    ]
}
