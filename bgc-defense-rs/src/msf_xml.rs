//! Zero-dependency MacSyFinder v2 / DefenseFinder / CasFinder XML model loader.
//!
//! Recursively loads `<model>` XML definitions, optional `model_conf.xml` weights/filtering,
//! and profile `.hmm` internal `NAME` aliases (mapping filename stems to internal HMMER names).

use std::fs::{self, File};
use std::io::{self, BufRead, BufReader};
use std::path::{Path, PathBuf};

use crate::io::FxHashMap;
use crate::rules::{GeneMatcher, GeneRole, RuleGeneSlot, SpaceMode, SystemDomain, SystemRule};

#[derive(Debug, Clone)]
struct ModelConf {
    mandatory_weight: f64,
    accessory_weight: f64,
    neutral_weight: f64,
    exchangeable_weight: f64,
    i_evalue_sel: Option<f64>,
    coverage_profile: Option<f64>,
}

impl Default for ModelConf {
    fn default() -> Self {
        Self {
            mandatory_weight: 1.0,
            accessory_weight: 0.5,
            neutral_weight: 0.0,
            exchangeable_weight: 1.0,
            i_evalue_sel: None,
            coverage_profile: None,
        }
    }
}

/// Strips XML comments (`<!-- ... -->`) from a source string.
fn strip_xml_comments(src: &str) -> String {
    let mut out = String::with_capacity(src.len());
    let mut rest = src;
    while let Some(start) = rest.find("<!--") {
        out.push_str(&rest[..start]);
        let after = &rest[start + 4..];
        if let Some(end) = after.find("-->") {
            rest = &after[end + 3..];
        } else {
            return out;
        }
    }
    out.push_str(rest);
    out
}

/// Parses XML attributes from inside an opening tag (after the tag name).
fn parse_xml_attrs(attr_str: &str) -> Vec<(String, String)> {
    let mut out = Vec::new();
    let bytes = attr_str.as_bytes();
    let mut i = 0;
    while i < bytes.len() {
        while i < bytes.len() && (bytes[i].is_ascii_whitespace() || bytes[i] == b'/') {
            i += 1;
        }
        if i >= bytes.len() {
            break;
        }
        let k_start = i;
        while i < bytes.len() && bytes[i] != b'=' && !bytes[i].is_ascii_whitespace() {
            i += 1;
        }
        let key = attr_str[k_start..i].trim();
        while i < bytes.len() && bytes[i].is_ascii_whitespace() {
            i += 1;
        }
        if i >= bytes.len() || bytes[i] != b'=' {
            continue;
        }
        i += 1; // skip '='
        while i < bytes.len() && bytes[i].is_ascii_whitespace() {
            i += 1;
        }
        if i >= bytes.len() {
            break;
        }
        let quote = bytes[i];
        if quote == b'"' || quote == b'\'' {
            i += 1;
            let v_start = i;
            while i < bytes.len() && bytes[i] != quote {
                i += 1;
            }
            let val = &attr_str[v_start..i];
            if i < bytes.len() {
                i += 1;
            }
            out.push((key.to_string(), val.to_string()));
        } else {
            let v_start = i;
            while i < bytes.len() && !bytes[i].is_ascii_whitespace() && bytes[i] != b'/' {
                i += 1;
            }
            out.push((key.to_string(), attr_str[v_start..i].to_string()));
        }
    }
    out
}

fn attr_val<'a>(attrs: &'a [(String, String)], key: &str) -> Option<&'a str> {
    attrs
        .iter()
        .find(|(k, _)| k.eq_ignore_ascii_case(key))
        .map(|(_, v)| v.as_str())
}

fn parse_bool_attr(s: &str) -> bool {
    matches!(
        s.trim().to_ascii_lowercase().as_str(),
        "1" | "true" | "yes"
    )
}

#[derive(Debug)]
enum XmlToken {
    Start {
        name: String,
        attrs: Vec<(String, String)>,
        self_closing: bool,
    },
    End(String),
    Text(String),
}

fn tokenize_xml(src: &str) -> Vec<XmlToken> {
    let clean = strip_xml_comments(src);
    let mut tokens = Vec::new();
    let bytes = clean.as_bytes();
    let mut i = 0;
    while i < bytes.len() {
        if bytes[i] == b'<' {
            // Find matching '>' outside quotes.
            let mut j = i + 1;
            let mut quote: u8 = 0;
            while j < bytes.len() {
                let b = bytes[j];
                if quote != 0 {
                    if b == quote {
                        quote = 0;
                    }
                } else if b == b'"' || b == b'\'' {
                    quote = b;
                } else if b == b'>' {
                    break;
                }
                j += 1;
            }
            if j >= bytes.len() {
                break;
            }
            let inner = clean[i + 1..j].trim();
            i = j + 1;
            if inner.is_empty() || inner.starts_with('?') || inner.starts_with('!') {
                continue;
            }
            if let Some(rest) = inner.strip_prefix('/') {
                let name = rest.split_whitespace().next().unwrap_or("").to_string();
                tokens.push(XmlToken::End(name));
            } else {
                let self_closing = inner.ends_with('/');
                let body = if self_closing {
                    inner[..inner.len() - 1].trim_end()
                } else {
                    inner
                };
                let split_pos = body
                    .find(|c: char| c.is_ascii_whitespace())
                    .unwrap_or(body.len());
                let name = body[..split_pos].to_string();
                let attrs = parse_xml_attrs(&body[split_pos..]);
                tokens.push(XmlToken::Start {
                    name,
                    attrs,
                    self_closing,
                });
            }
        } else {
            let start = i;
            while i < bytes.len() && bytes[i] != b'<' {
                i += 1;
            }
            let txt = clean[start..i].trim();
            if !txt.is_empty() {
                tokens.push(XmlToken::Text(txt.to_string()));
            }
        }
    }
    tokens
}

fn parse_model_conf(path: &Path) -> Option<ModelConf> {
    let raw = fs::read_to_string(path).ok()?;
    let tokens = tokenize_xml(&raw);
    let mut conf = ModelConf::default();
    let mut cur_tag = String::new();
    for tok in tokens {
        match tok {
            XmlToken::Start {
                name,
                self_closing: false,
                ..
            } => {
                cur_tag = name.to_ascii_lowercase();
            }
            XmlToken::End(_) => {
                cur_tag.clear();
            }
            XmlToken::Text(t) => match cur_tag.as_str() {
                "mandatory" => {
                    if let Ok(v) = t.parse::<f64>() {
                        conf.mandatory_weight = v;
                    }
                }
                "accessory" => {
                    if let Ok(v) = t.parse::<f64>() {
                        conf.accessory_weight = v;
                    }
                }
                "neutral" => {
                    if let Ok(v) = t.parse::<f64>() {
                        conf.neutral_weight = v;
                    }
                }
                "exchangeable" => {
                    if let Ok(v) = t.parse::<f64>() {
                        conf.exchangeable_weight = v;
                    }
                }
                "i_evalue_sel" => {
                    if let Ok(v) = t.parse::<f64>() {
                        conf.i_evalue_sel = Some(v);
                    }
                }
                "coverage_profile" => {
                    if let Ok(v) = t.parse::<f64>() {
                        conf.coverage_profile = Some(v);
                    }
                }
                _ => {}
            },
            _ => {}
        }
    }
    Some(conf)
}

/// Scans `*.hmm` files under `root` (skipping `Profiles_removed`) and records
/// lowercase `file_stem -> internal NAME` aliases plus profile lengths (`LENG`)
/// so HMMER3 `--tblout` profile `NAME` values match MacSyFinder XML `<gene name="file_stem">` entries
/// and impossible short-protein hits can be filtered when `--domtblout` coverage is absent.
fn collect_hmm_metadata(
    root: &Path,
    aliases: &mut FxHashMap<String, Vec<String>>,
    lengths: &mut FxHashMap<String, u32>,
) {
    let mut stack = vec![root.to_path_buf()];
    while let Some(dir) = stack.pop() {
        let entries = match fs::read_dir(&dir) {
            Ok(e) => e,
            Err(_) => continue,
        };
        for entry in entries.flatten() {
            let p = entry.path();
            if p.is_dir() {
                let fname = p.file_name().and_then(|s| s.to_str()).unwrap_or("");
                if fname.starts_with('.') || fname == "Profiles_removed" {
                    continue;
                }
                stack.push(p);
            } else if p.extension().and_then(|s| s.to_str()) == Some("hmm") {
                let stem = match p.file_stem().and_then(|s| s.to_str()) {
                    Some(s) => s.to_ascii_lowercase(),
                    None => continue,
                };
                if let Ok(file) = File::open(&p) {
                    let mut reader = BufReader::with_capacity(512, file);
                    let mut line = String::new();
                    let mut internal_name: Option<String> = None;
                    let mut prof_len: Option<u32> = None;
                    for _ in 0..12 {
                        line.clear();
                        match reader.read_line(&mut line) {
                            Ok(0) | Err(_) => break,
                            Ok(_) => {
                                if let Some(rest) = line.strip_prefix("NAME") {
                                    let internal = rest.trim().to_ascii_lowercase();
                                    if !internal.is_empty() {
                                        internal_name = Some(internal);
                                    }
                                } else if let Some(rest) = line.strip_prefix("LENG") {
                                    if let Ok(l) = rest.trim().parse::<u32>() {
                                        prof_len = Some(l);
                                    }
                                } else if line.starts_with("HMM ") {
                                    break;
                                }
                                if internal_name.is_some() && prof_len.is_some() {
                                    break;
                                }
                            }
                        }
                    }
                    if let Some(l) = prof_len {
                        lengths.insert(stem.clone(), l);
                    }
                    if let Some(internal) = internal_name {
                        if let Some(l) = prof_len {
                            lengths.insert(internal.clone(), l);
                        }
                        if internal != stem {
                            let list = aliases.entry(stem).or_default();
                            if !list.contains(&internal) {
                                list.push(internal);
                            }
                        }
                    }
                }
            }
        }
    }
}

fn find_nearest_model_conf(xml_path: &Path, stop_root: &Path) -> Option<ModelConf> {
    let mut cur = xml_path.parent();
    while let Some(dir) = cur {
        let candidate = dir.join("model_conf.xml");
        if candidate.is_file() {
            if let Some(conf) = parse_model_conf(&candidate) {
                return Some(conf);
            }
        }
        if dir == stop_root {
            break;
        }
        cur = dir.parent();
    }
    None
}

fn path_has_component(path: &Path, comp: &str) -> bool {
    path.components()
        .any(|c| c.as_os_str().to_str() == Some(comp))
}

fn classify_xml_metadata(
    xml_path: &Path,
    base_root: &Path,
    conf_opt: Option<&ModelConf>,
) -> (SystemDomain, String, String, String, String, ModelConf) {
    let subtype = xml_path
        .file_stem()
        .and_then(|s| s.to_str())
        .unwrap_or("Unknown")
        .to_string();
    let parent_name = xml_path
        .parent()
        .and_then(|p| p.file_name())
        .and_then(|s| s.to_str())
        .unwrap_or(&subtype)
        .to_string();

    if path_has_component(xml_path, "CasFinder") {
        let mut conf = conf_opt.cloned().unwrap_or(ModelConf {
            mandatory_weight: 1.0,
            accessory_weight: 1.0,
            neutral_weight: 0.0,
            exchangeable_weight: 1.0,
            i_evalue_sel: Some(0.01),
            coverage_profile: Some(0.4),
        });
        if conf.i_evalue_sel.is_none() {
            conf.i_evalue_sel = Some(0.01);
        }
        if conf.coverage_profile.is_none() {
            conf.coverage_profile = Some(0.4);
        }
        return (
            SystemDomain::Defense,
            "Cas".to_string(),
            subtype,
            "Defense".to_string(),
            "Cas".to_string(),
            conf,
        );
    }

    let is_df = path_has_component(xml_path, "defense-finder-models")
        || path_has_component(xml_path, "DefenseFinder")
        || path_has_component(xml_path, "RM")
        || path_has_component(xml_path, "ADF");

    if is_df {
        let is_adf = path_has_component(xml_path, "ADF");
        let is_rm = path_has_component(xml_path, "RM");
        let activity = if is_adf { "Antidefense" } else { "Defense" }.to_string();
        let group = if is_adf {
            "ADF"
        } else if is_rm {
            "RM"
        } else {
            "DefenseFinder"
        }
        .to_string();
        let sys_type = if parent_name.eq_ignore_ascii_case("definitions") {
            subtype.clone()
        } else {
            parent_name
        };
        let mut conf = conf_opt.cloned().unwrap_or(ModelConf {
            mandatory_weight: 1.0,
            accessory_weight: 0.5,
            neutral_weight: 0.0,
            exchangeable_weight: 1.0,
            i_evalue_sel: Some(0.001),
            coverage_profile: Some(0.4),
        });
        if conf.i_evalue_sel.is_none() {
            conf.i_evalue_sel = Some(0.001);
        }
        if conf.coverage_profile.is_none() {
            conf.coverage_profile = Some(0.4);
        }
        return (
            SystemDomain::Defense,
            sys_type,
            subtype,
            activity,
            group,
            conf,
        );
    }

    // Generic MacSyFinder package (TXSScan, CONJScan, TFFscan, etc.)
    let rel = xml_path.strip_prefix(base_root).unwrap_or(xml_path);
    let pkg = rel
        .components()
        .next()
        .and_then(|c| c.as_os_str().to_str())
        .unwrap_or("MacSy")
        .to_string();
    let fqn = if parent_name.eq_ignore_ascii_case("definitions") {
        format!("{}/{}", pkg, subtype)
    } else {
        format!("{}/{}", parent_name, subtype)
    };
    let mut conf = conf_opt.cloned().unwrap_or(ModelConf {
        mandatory_weight: 1.0,
        accessory_weight: 0.5,
        neutral_weight: 0.0,
        exchangeable_weight: 0.8,
        i_evalue_sel: Some(0.001),
        coverage_profile: Some(0.5),
    });
    if conf.i_evalue_sel.is_none() {
        conf.i_evalue_sel = Some(0.001);
    }
    if conf.coverage_profile.is_none() {
        conf.coverage_profile = Some(0.5);
    }
    (
        SystemDomain::MacSy,
        subtype,
        fqn,
        pkg.clone(),
        pkg,
        conf,
    )
}

fn push_hmm_with_aliases(
    target: &mut Vec<String>,
    min_aa_target: &mut Vec<u32>,
    gene_name: &str,
    aliases: &FxHashMap<String, Vec<String>>,
    lengths: &FxHashMap<String, u32>,
    min_cov: Option<f64>,
) {
    let lc = gene_name.trim().to_ascii_lowercase();
    if lc.is_empty() {
        return;
    }
    let calc_min = |name: &str| -> u32 {
        match (lengths.get(name), min_cov) {
            (Some(&l), Some(cov)) if l > 0 && cov > 0.0 => (l as f64 * cov * 0.9).floor() as u32,
            _ => 0,
        }
    };
    if !target.contains(&lc) {
        min_aa_target.push(calc_min(&lc));
        target.push(lc.clone());
    }
    if let Some(alt_list) = aliases.get(&lc) {
        for alt in alt_list {
            if !target.contains(alt) {
                min_aa_target.push(calc_min(alt));
                target.push(alt.clone());
            }
        }
    }
}

/// Parses a single MacSyFinder v2 `<model>` XML file into a `SystemRule`.
fn parse_model_xml(
    xml_path: &Path,
    base_root: &Path,
    aliases: &FxHashMap<String, Vec<String>>,
    lengths: &FxHashMap<String, u32>,
) -> io::Result<Option<SystemRule>> {
    let raw = fs::read_to_string(xml_path)?;
    let tokens = tokenize_xml(&raw);

    let conf_opt = find_nearest_model_conf(xml_path, base_root);
    let (domain, system_type, subtype, activity, arbitration_group, conf) =
        classify_xml_metadata(xml_path, base_root, conf_opt.as_ref());

    let mut in_model = false;
    let mut inter_gene_max_space = 5usize;
    let mut min_mandatory = 1usize;
    let mut min_genes = 1usize;
    let mut max_nb_genes: Option<usize> = None;

    let mut slots: Vec<RuleGeneSlot> = Vec::new();
    let mut in_exchangeables = false;
    let mut current_slot: Option<RuleGeneSlot> = None;

    for tok in tokens {
        match tok {
            XmlToken::Start {
                name,
                attrs,
                self_closing,
            } => {
                let tag = name.to_ascii_lowercase();
                if tag == "model" {
                    in_model = true;
                    if let Some(v) = attr_val(&attrs, "inter_gene_max_space") {
                        if let Ok(n) = v.parse::<usize>() {
                            inter_gene_max_space = n;
                        }
                    }
                    if let Some(v) = attr_val(&attrs, "min_mandatory_genes_required") {
                        if let Ok(n) = v.parse::<usize>() {
                            min_mandatory = n;
                        }
                    }
                    if let Some(v) = attr_val(&attrs, "min_genes_required") {
                        if let Ok(n) = v.parse::<usize>() {
                            min_genes = n;
                        }
                    }
                    if let Some(v) = attr_val(&attrs, "max_nb_genes") {
                        if let Ok(n) = v.parse::<usize>() {
                            max_nb_genes = Some(n);
                        }
                    }
                } else if in_model && tag == "exchangeables" {
                    if !self_closing {
                        in_exchangeables = true;
                    }
                } else if in_model && tag == "gene" {
                    if in_exchangeables {
                        if let (Some(slot), Some(ex_name)) =
                            (current_slot.as_mut(), attr_val(&attrs, "name"))
                        {
                            push_hmm_with_aliases(
                                &mut slot.matcher.hmms,
                                &mut slot.matcher.hmm_min_aa,
                                ex_name,
                                aliases,
                                lengths,
                                conf.coverage_profile,
                            );
                            if attr_val(&attrs, "multi_model").map_or(false, parse_bool_attr) {
                                slot.multi_model = true;
                            }
                        }
                    } else {
                        // Flush any unclosed top-level slot (defensive).
                        if let Some(prev) = current_slot.take() {
                            slots.push(prev);
                        }
                        let gene_name = attr_val(&attrs, "name").unwrap_or("").trim().to_string();
                        let role = attr_val(&attrs, "presence")
                            .and_then(GeneRole::from_str_ci)
                            .unwrap_or(GeneRole::Accessory);
                        let weight = match role {
                            GeneRole::Mandatory => conf.mandatory_weight,
                            GeneRole::Accessory => conf.accessory_weight,
                            GeneRole::Neutral => conf.neutral_weight,
                            GeneRole::Forbidden => 0.0,
                        };
                        let multi_model = attr_val(&attrs, "multi_model")
                            .map_or(false, parse_bool_attr);
                        let slot_space = attr_val(&attrs, "inter_gene_max_space")
                            .and_then(|v| v.parse::<usize>().ok());

                        let mut hmms = Vec::new();
                        let mut hmm_min_aa = Vec::new();
                        push_hmm_with_aliases(
                            &mut hmms,
                            &mut hmm_min_aa,
                            &gene_name,
                            aliases,
                            lengths,
                            conf.coverage_profile,
                        );

                        let slot = RuleGeneSlot {
                            name: gene_name,
                            role,
                            weight,
                            inter_gene_max_space: slot_space,
                            multi_model,
                            matcher: GeneMatcher {
                                pfams: Vec::new(),
                                hmms,
                                hmm_min_aa,
                                symbols: Vec::new(),
                                products: Vec::new(),
                                exclude_products: Vec::new(),
                                exact_hmm_only: true,
                            },
                        };
                        if self_closing {
                            slots.push(slot);
                        } else {
                            current_slot = Some(slot);
                        }
                    }
                }
            }
            XmlToken::End(name) => {
                let tag = name.to_ascii_lowercase();
                if tag == "exchangeables" {
                    in_exchangeables = false;
                } else if tag == "gene" && !in_exchangeables {
                    if let Some(slot) = current_slot.take() {
                        slots.push(slot);
                    }
                } else if tag == "model" {
                    if let Some(slot) = current_slot.take() {
                        slots.push(slot);
                    }
                    break;
                }
            }
            XmlToken::Text(_) => {}
        }
    }

    if !in_model || slots.is_empty() {
        return Ok(None);
    }

    // Clamp min_mandatory/min_genes consistently with MacSyFinder defaults when omitted.
    let n_mand_defined = slots.iter().filter(|s| s.role == GeneRole::Mandatory).count();
    let _ = conf.exchangeable_weight;
    if min_mandatory > n_mand_defined && n_mand_defined > 0 {
        min_mandatory = n_mand_defined;
    }

    Ok(Some(SystemRule {
        domain,
        system_type,
        subtype,
        activity,
        min_mandatory_genes_required: min_mandatory,
        min_genes_required: min_genes,
        inter_gene_max_space,
        max_bp_space: None,
        space_mode: SpaceMode::GeneSteps,
        flank_bp: 0,
        max_nb_genes,
        arbitration_group,
        max_evalue: conf.i_evalue_sel,
        min_profile_cov: conf.coverage_profile,
        single_slot_per_gene: true,
        slots,
    }))
}

/// Recursively loads all MacSyFinder v2 / DefenseFinder / CasFinder XML models from a directory.
pub fn load_macsyfinder_models<P: AsRef<Path>>(
    dir: P,
    include_antidefense: bool,
) -> io::Result<Vec<SystemRule>> {
    let root = dir.as_ref();
    if !root.exists() {
        return Err(io::Error::new(
            io::ErrorKind::NotFound,
            format!("models directory not found: {}", root.display()),
        ));
    }

    let mut aliases: FxHashMap<String, Vec<String>> = FxHashMap::default();
    let mut lengths: FxHashMap<String, u32> = FxHashMap::default();
    collect_hmm_metadata(root, &mut aliases, &mut lengths);

    let root_targets_adf = path_has_component(root, "ADF");
    let mut xml_paths: Vec<PathBuf> = Vec::new();
    let mut stack = vec![root.to_path_buf()];
    while let Some(d) = stack.pop() {
        for entry in fs::read_dir(&d)?.flatten() {
            let p = entry.path();
            if p.is_dir() {
                let fname = p.file_name().and_then(|s| s.to_str()).unwrap_or("");
                if fname.starts_with('.') || fname == "Profiles_removed" {
                    continue;
                }
                if fname == "ADF" && !include_antidefense && !root_targets_adf {
                    continue;
                }
                stack.push(p);
            } else if p.extension().and_then(|s| s.to_str()) == Some("xml") {
                let fname = p.file_name().and_then(|s| s.to_str()).unwrap_or("");
                if fname.eq_ignore_ascii_case("model_conf.xml") {
                    continue;
                }
                xml_paths.push(p);
            }
        }
    }
    xml_paths.sort();

    let mut rules = Vec::with_capacity(xml_paths.len());
    for xp in xml_paths {
        if let Some(rule) = parse_model_xml(&xp, root, &aliases, &lengths)? {
            rules.push(rule);
        }
    }

    Ok(rules)
}
