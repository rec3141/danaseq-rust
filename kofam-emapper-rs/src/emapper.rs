//! eggNOG-mapper v2 (`emapper.py`) drop-in orthology transfer and annotation table generator.
//!
//! Accepts pre-computed DIAMOND/BLAST/`protalign-rs` tabular hits (`--hits`), or performs
//! built-in Murphy-11 spaced-seed protein search (`--faa` + `--db`), or annotates Bakta/FASTA
//! proteins using `--annot-tsv` and the built-in curated bacterial core COG/KO/EC/GO/PFAM
//! dictionary. Emits the exact 21-column eggNOG-mapper v2 `.emapper.annotations` schema.

use std::collections::{BTreeMap, HashMap};
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::time::Instant;

use crate::fasta::ProteinDb;
use crate::protsearch::{search_best_hits, ProtSearchConfig};
use crate::zlib::open_maybe_gzip;

/// Annotation payload transferred onto a query protein for the 17 annotation columns
/// following `#query`, `seed_ortholog`, `evalue`, and `score`.
#[derive(Debug, Clone, Default)]
pub struct EggnogAnnot {
    pub eggnog_ogs: String,
    pub max_annot_lvl: String,
    pub cog_category: String,
    pub description: String,
    pub preferred_name: String,
    pub gos: String,
    pub ec: String,
    pub kegg_ko: String,
    pub kegg_pathway: String,
    pub kegg_module: String,
    pub kegg_reaction: String,
    pub kegg_rclass: String,
    pub brite: String,
    pub kegg_tc: String,
    pub cazy: String,
    pub bigg_reaction: String,
    pub pfams: String,
}

impl EggnogAnnot {
    fn or_dash(s: &str) -> &str {
        let t = s.trim();
        if t.is_empty() {
            "-"
        } else {
            t
        }
    }

    fn is_empty(&self) -> bool {
        self.cog_category.is_empty()
            && self.description.is_empty()
            && self.preferred_name.is_empty()
            && self.kegg_ko.is_empty()
            && self.ec.is_empty()
            && self.gos.is_empty()
            && self.pfams.is_empty()
            && self.eggnog_ogs.is_empty()
    }
}

/// Best seed-ortholog hit selected for a single query protein.
#[derive(Debug, Clone)]
pub struct SeedHit {
    pub query: String,
    pub seed_ortholog: String,
    pub evalue: f64,
    pub score: f64,
    pub pident: f64,
    pub qcov: f64,
    pub stitle: String,
}

/// Configuration for the `emapper` subcommand.
#[derive(Debug, Clone)]
pub struct EmapperConfig {
    pub hits: Option<PathBuf>,
    pub faa: Option<PathBuf>,
    pub db: Option<PathBuf>,
    pub annot_tsv: Option<PathBuf>,
    pub output: Option<PathBuf>,
    pub seed_orthologs_out: Option<PathBuf>,
    pub json_out: Option<PathBuf>,
    pub max_evalue: f64,
    pub min_pident: f64,
    pub min_qcov: f64,
    pub min_score: f64,
    pub threads: usize,
}

impl Default for EmapperConfig {
    fn default() -> Self {
        Self {
            hits: None,
            faa: None,
            db: None,
            annot_tsv: None,
            output: None,
            seed_orthologs_out: None,
            json_out: None,
            max_evalue: 1e-3,
            min_pident: 0.0,
            min_qcov: 0.0,
            min_score: 0.0,
            threads: 2,
        }
    }
}

/// Telemetry summary for an `emapper` run.
#[derive(Debug, Clone, Default)]
pub struct EmapperStats {
    pub mode: String,
    pub total_queries_input: usize,
    pub raw_hits_read: usize,
    pub seed_orthologs_selected: usize,
    pub annotated_from_tsv: usize,
    pub annotated_from_builtin: usize,
    pub annotated_with_ko: usize,
    pub annotated_with_cog: usize,
    pub annotated_with_ec: usize,
    pub annotated_with_go: usize,
    pub annotated_with_pfam: usize,
    pub elapsed_sec: f64,
}

/// Curated bacterial core annotation entry used for zero-DB fallback and enrichment.
struct CoreEntry {
    gene: &'static str,
    keywords: &'static [&'static str],
    og: &'static str,
    cog: &'static str,
    desc: &'static str,
    gos: &'static str,
    ec: &'static str,
    ko: &'static str,
    pathway: &'static str,
    module: &'static str,
    pfams: &'static str,
}

/// Curated bacterial core COG/KO/EC/GO/PFAM dictionary (~95 canonical enzymes & stress/metabolic markers).
const BUILTIN_CORE: &[CoreEntry] = &[
    // Central carbon & glycolysis
    CoreEntry { gene: "glk", keywords: &["glucokinase", "hexokinase"], og: "COG0837@1|root,COG0837@2|Bacteria", cog: "G", desc: "Glucokinase", gos: "GO:0004340,GO:0006096", ec: "2.7.1.2", ko: "ko:K00845", pathway: "ko00010,map00010", module: "M00001", pfams: "Glucokinase" },
    CoreEntry { gene: "pgi", keywords: &["glucose-6-phosphate isomerase"], og: "COG0166@1|root,COG0166@2|Bacteria", cog: "G", desc: "Glucose-6-phosphate isomerase", gos: "GO:0004347,GO:0006096", ec: "5.3.1.9", ko: "ko:K01810", pathway: "ko00010,map00010", module: "M00001", pfams: "PGI" },
    CoreEntry { gene: "pfkA", keywords: &["6-phosphofructokinase", "phosphofructokinase"], og: "COG0205@1|root,COG0205@2|Bacteria", cog: "G", desc: "6-phosphofructokinase", gos: "GO:0003872,GO:0006096", ec: "2.7.1.11", ko: "ko:K00850", pathway: "ko00010,map00010", module: "M00001", pfams: "PFK" },
    CoreEntry { gene: "fba", keywords: &["fructose-bisphosphate aldolase"], og: "COG0191@1|root,COG0191@2|Bacteria", cog: "G", desc: "Fructose-bisphosphate aldolase", gos: "GO:0004332,GO:0006096", ec: "4.1.2.13", ko: "ko:K01624", pathway: "ko00010,map00010", module: "M00001", pfams: "F_bP_aldolase" },
    CoreEntry { gene: "tpiA", keywords: &["triosephosphate isomerase", "triose-phosphate isomerase"], og: "COG0149@1|root,COG0149@2|Bacteria", cog: "G", desc: "Triosephosphate isomerase", gos: "GO:0004807,GO:0006096", ec: "5.3.1.1", ko: "ko:K01803", pathway: "ko00010,map00010", module: "M00001,M00002", pfams: "TIM" },
    CoreEntry { gene: "gapA", keywords: &["glyceraldehyde-3-phosphate dehydrogenase"], og: "COG0057@1|root,COG0057@2|Bacteria", cog: "G", desc: "Glyceraldehyde-3-phosphate dehydrogenase", gos: "GO:0004365,GO:0006096", ec: "1.2.1.12", ko: "ko:K00134", pathway: "ko00010,map00010", module: "M00001,M00002", pfams: "Gp_dh_N,Gp_dh_C" },
    CoreEntry { gene: "pgk", keywords: &["phosphoglycerate kinase"], og: "COG0126@1|root,COG0126@2|Bacteria", cog: "G", desc: "Phosphoglycerate kinase", gos: "GO:0004618,GO:0006096", ec: "2.7.2.3", ko: "ko:K00927", pathway: "ko00010,map00010", module: "M00001,M00002", pfams: "PGK" },
    CoreEntry { gene: "gpmA", keywords: &["phosphoglycerate mutase"], og: "COG0588@1|root,COG0588@2|Bacteria", cog: "G", desc: "2,3-bisphosphoglycerate-dependent phosphoglycerate mutase", gos: "GO:0004619,GO:0006096", ec: "5.4.2.11", ko: "ko:K01834", pathway: "ko00010,map00010", module: "M00001,M00002", pfams: "His_Phos_1" },
    CoreEntry { gene: "eno", keywords: &["enolase", "phosphopyruvate hydratase"], og: "COG0148@1|root,COG0148@2|Bacteria", cog: "G", desc: "Enolase", gos: "GO:0004634,GO:0006096", ec: "4.2.1.11", ko: "ko:K01689", pathway: "ko00010,map00010", module: "M00001,M00002", pfams: "Enolase_N,Enolase_C" },
    CoreEntry { gene: "pyk", keywords: &["pyruvate kinase"], og: "COG0469@1|root,COG0469@2|Bacteria", cog: "G", desc: "Pyruvate kinase", gos: "GO:0004743,GO:0006096", ec: "2.7.1.40", ko: "ko:K00873", pathway: "ko00010,map00010", module: "M00001,M00002", pfams: "PK,PK_C" },
    CoreEntry { gene: "pckA", keywords: &["phosphoenolpyruvate carboxykinase"], og: "COG1866@1|root,COG1866@2|Bacteria", cog: "C", desc: "Phosphoenolpyruvate carboxykinase", gos: "GO:0004612,GO:0006094", ec: "4.1.1.49", ko: "ko:K01610", pathway: "ko00010,map00010", module: "M00003", pfams: "PEPCK_ATP" },
    CoreEntry { gene: "fbp", keywords: &["fructose-1,6-bisphosphatase"], og: "COG0158@1|root,COG0158@2|Bacteria", cog: "G", desc: "Fructose-1,6-bisphosphatase", gos: "GO:0042132,GO:0006094", ec: "3.1.3.11", ko: "ko:K03841", pathway: "ko00010,map00010", module: "M00003", pfams: "FBPase" },
    // TCA & pentose phosphate
    CoreEntry { gene: "gltA", keywords: &["citrate synthase"], og: "COG0372@1|root,COG0372@2|Bacteria", cog: "C", desc: "Citrate synthase", gos: "GO:0004108,GO:0006099", ec: "2.3.3.16", ko: "ko:K01647", pathway: "ko00020,map00020", module: "M00009,M00011", pfams: "Citrate_synt" },
    CoreEntry { gene: "acnA", keywords: &["aconitate hydratase", "aconitase"], og: "COG1048@1|root,COG1048@2|Bacteria", cog: "C", desc: "Aconitate hydratase", gos: "GO:0003994,GO:0006099", ec: "4.2.1.3", ko: "ko:K01681", pathway: "ko00020,map00020", module: "M00009,M00011", pfams: "Aconitase" },
    CoreEntry { gene: "icd", keywords: &["isocitrate dehydrogenase"], og: "COG0538@1|root,COG0538@2|Bacteria", cog: "C", desc: "Isocitrate dehydrogenase", gos: "GO:0004450,GO:0006099", ec: "1.1.1.42", ko: "ko:K00031", pathway: "ko00020,map00020", module: "M00009,M00011", pfams: "Iso_dh" },
    CoreEntry { gene: "sucA", keywords: &["2-oxoglutarate dehydrogenase", "alpha-ketoglutarate dehydrogenase"], og: "COG0567@1|root,COG0567@2|Bacteria", cog: "C", desc: "2-oxoglutarate dehydrogenase E1 component", gos: "GO:0004591,GO:0006099", ec: "1.2.4.2", ko: "ko:K00164", pathway: "ko00020,map00020", module: "M00009,M00011", pfams: "E1_dh" },
    CoreEntry { gene: "sucC", keywords: &["succinyl-coa ligase", "succinyl-coa synthetase"], og: "COG0045@1|root,COG0045@2|Bacteria", cog: "C", desc: "Succinyl-CoA synthetase", gos: "GO:0004775,GO:0006099", ec: "6.2.1.5", ko: "ko:K01903", pathway: "ko00020,map00020", module: "M00010,M00011", pfams: "Ligase_CoA" },
    CoreEntry { gene: "sdhA", keywords: &["succinate dehydrogenase"], og: "COG1053@1|root,COG1053@2|Bacteria", cog: "C", desc: "Succinate dehydrogenase flavoprotein subunit", gos: "GO:0000104,GO:0006099", ec: "1.3.5.1", ko: "ko:K00239", pathway: "ko00020,ko00190", module: "M00010,M00011", pfams: "FAD_binding_2" },
    CoreEntry { gene: "fumC", keywords: &["fumarate hydratase", "fumarase"], og: "COG0114@1|root,COG0114@2|Bacteria", cog: "C", desc: "Fumarate hydratase", gos: "GO:0004333,GO:0006099", ec: "4.2.1.2", ko: "ko:K01679", pathway: "ko00020,map00020", module: "M00010,M00011", pfams: "Lyase_1" },
    CoreEntry { gene: "mdh", keywords: &["malate dehydrogenase"], og: "COG0039@1|root,COG0039@2|Bacteria", cog: "C", desc: "Malate dehydrogenase", gos: "GO:0030060,GO:0006099", ec: "1.1.1.37", ko: "ko:K00024", pathway: "ko00020,map00020", module: "M00010,M00011", pfams: "Ldh_1_N,Ldh_1_C" },
    CoreEntry { gene: "zwf", keywords: &["glucose-6-phosphate 1-dehydrogenase", "glucose-6-phosphate dehydrogenase"], og: "COG0364@1|root,COG0364@2|Bacteria", cog: "G", desc: "Glucose-6-phosphate 1-dehydrogenase", gos: "GO:0004345,GO:0006098", ec: "1.1.1.49", ko: "ko:K00036", pathway: "ko00030,map00030", module: "M00006", pfams: "G6PD_N,G6PD_C" },
    CoreEntry { gene: "gnd", keywords: &["6-phosphogluconate dehydrogenase"], og: "COG0362@1|root,COG0362@2|Bacteria", cog: "G", desc: "6-phosphogluconate dehydrogenase", gos: "GO:0004616,GO:0006098", ec: "1.1.1.44", ko: "ko:K00033", pathway: "ko00030,map00030", module: "M00006", pfams: "6PGD" },
    CoreEntry { gene: "tktA", keywords: &["transketolase"], og: "COG0021@1|root,COG0021@2|Bacteria", cog: "G", desc: "Transketolase", gos: "GO:0004802,GO:0006098", ec: "2.2.1.1", ko: "ko:K00615", pathway: "ko00030,map00030", module: "M00004", pfams: "Transketolase_N" },
    CoreEntry { gene: "talA", keywords: &["transaldolase"], og: "COG0176@1|root,COG0176@2|Bacteria", cog: "G", desc: "Transaldolase", gos: "GO:0004801,GO:0006098", ec: "2.2.1.2", ko: "ko:K00616", pathway: "ko00030,map00030", module: "M00004", pfams: "Transaldolase" },
    CoreEntry { gene: "aceA", keywords: &["isocitrate lyase"], og: "COG2224@1|root,COG2224@2|Bacteria", cog: "C", desc: "Isocitrate lyase", gos: "GO:0004451,GO:0006097", ec: "4.1.3.1", ko: "ko:K01637", pathway: "ko00630,map00630", module: "M00012", pfams: "ICL" },
    CoreEntry { gene: "aceB", keywords: &["malate synthase"], og: "COG2225@1|root,COG2225@2|Bacteria", cog: "C", desc: "Malate synthase", gos: "GO:0004474,GO:0006097", ec: "2.3.3.9", ko: "ko:K01638", pathway: "ko00630,map00630", module: "M00012", pfams: "Malate_synthase" },
    CoreEntry { gene: "pdhA", keywords: &["pyruvate dehydrogenase"], og: "COG0022@1|root,COG0022@2|Bacteria", cog: "C", desc: "Pyruvate dehydrogenase E1 component", gos: "GO:0004739,GO:0006086", ec: "1.2.4.1", ko: "ko:K00161", pathway: "ko00010,ko00620", module: "M00307", pfams: "E1_dh" },
    // Respiration & oxidative phosphorylation
    CoreEntry { gene: "nuoD", keywords: &["nadh-quinone oxidoreductase", "nadh dehydrogenase"], og: "COG0649@1|root,COG0649@2|Bacteria", cog: "C", desc: "NADH-quinone oxidoreductase", gos: "GO:0008137,GO:0006120", ec: "7.1.1.2", ko: "ko:K00333", pathway: "ko00190,map00190", module: "M00144", pfams: "Complex1_49kDa" },
    CoreEntry { gene: "atpA", keywords: &["atp synthase subunit alpha", "f0f1 atp synthase subunit alpha"], og: "COG0056@1|root,COG0056@2|Bacteria", cog: "C", desc: "ATP synthase subunit alpha", gos: "GO:0046933,GO:0015986", ec: "7.1.2.2", ko: "ko:K02111", pathway: "ko00190,map00190", module: "M00157", pfams: "ATP-synt_ab" },
    CoreEntry { gene: "atpD", keywords: &["atp synthase subunit beta", "f0f1 atp synthase subunit beta"], og: "COG0055@1|root,COG0055@2|Bacteria", cog: "C", desc: "ATP synthase subunit beta", gos: "GO:0046933,GO:0015986", ec: "7.1.2.2", ko: "ko:K02112", pathway: "ko00190,map00190", module: "M00157", pfams: "ATP-synt_ab" },
    CoreEntry { gene: "ctaD", keywords: &["cytochrome c oxidase subunit i", "cytochrome c oxidase subunit 1"], og: "COG0843@1|root,COG0843@2|Bacteria", cog: "C", desc: "Cytochrome c oxidase subunit I", gos: "GO:0004129,GO:0006123", ec: "7.1.1.9", ko: "ko:K02274", pathway: "ko00190,map00190", module: "M00155", pfams: "COX1" },
    CoreEntry { gene: "ccoN", keywords: &["cbb3-type cytochrome c oxidase"], og: "COG3278@1|root,COG3278@2|Bacteria", cog: "C", desc: "Cytochrome c oxidase cbb3-type subunit I", gos: "GO:0004129,GO:0006123", ec: "7.1.1.9", ko: "ko:K00404", pathway: "ko00190,map00190", module: "M00156", pfams: "COX1" },
    CoreEntry { gene: "cydA", keywords: &["cytochrome bd ubiquinol oxidase", "cytochrome d ubiquinol oxidase"], og: "COG1271@1|root,COG1271@2|Bacteria", cog: "C", desc: "Cytochrome bd ubiquinol oxidase subunit I", gos: "GO:0009055,GO:0006123", ec: "7.1.1.7", ko: "ko:K00425", pathway: "ko00190,map00190", module: "M00153", pfams: "Cyt_bd_oxida_I" },
    // Biogeochemical cycles: Carbon fixation, Nitrogen, Sulfur, Methane
    CoreEntry { gene: "rbcL", keywords: &["ribulose bisphosphate carboxylase", "rubisco"], og: "COG1850@1|root,COG1850@2|Bacteria", cog: "G", desc: "Ribulose-bisphosphate carboxylase large chain", gos: "GO:0016984,GO:0015977", ec: "4.1.1.39", ko: "ko:K01601", pathway: "ko00710,map00710", module: "M00165", pfams: "RuBisCO_large" },
    CoreEntry { gene: "prkB", keywords: &["phosphoribulokinase"], og: "COG3954@1|root,COG3954@2|Bacteria", cog: "G", desc: "Phosphoribulokinase", gos: "GO:0008974,GO:0019253", ec: "2.7.1.19", ko: "ko:K00855", pathway: "ko00710,map00710", module: "M00165", pfams: "PRK" },
    CoreEntry { gene: "nifH", keywords: &["nitrogenase iron protein"], og: "COG1348@1|root,COG1348@2|Bacteria", cog: "P", desc: "Nitrogenase iron protein NifH", gos: "GO:0016163,GO:0009399", ec: "1.18.6.1", ko: "ko:K02588", pathway: "ko00910,map00910", module: "M00175", pfams: "Fer4_NifH" },
    CoreEntry { gene: "narG", keywords: &["nitrate reductase"], og: "COG5013@1|root,COG5013@2|Bacteria", cog: "C", desc: "Respiratory nitrate reductase alpha subunit", gos: "GO:0008940,GO:0042128", ec: "1.7.5.1", ko: "ko:K00370", pathway: "ko00910,map00910", module: "M00530", pfams: "Molybdopterin" },
    CoreEntry { gene: "nirK", keywords: &["copper-containing nitrite reductase"], og: "COG2132@1|root,COG2132@2|Bacteria", cog: "P", desc: "Nitrite reductase (NO-forming)", gos: "GO:0050421,GO:0019331", ec: "1.7.2.1", ko: "ko:K00368", pathway: "ko00910,map00910", module: "M00529", pfams: "Cu-oxidase" },
    CoreEntry { gene: "nosZ", keywords: &["nitrous-oxide reductase", "nitrous oxide reductase"], og: "COG4263@1|root,COG4263@2|Bacteria", cog: "P", desc: "Nitrous-oxide reductase", gos: "GO:0050304,GO:0019333", ec: "1.7.2.4", ko: "ko:K00376", pathway: "ko00910,map00910", module: "M00529", pfams: "NosZ" },
    CoreEntry { gene: "ureC", keywords: &["urease subunit alpha"], og: "COG0804@1|root,COG0804@2|Bacteria", cog: "E", desc: "Urease subunit alpha", gos: "GO:0009039,GO:0019627", ec: "3.5.1.5", ko: "ko:K01428", pathway: "ko00220,ko00791", module: "-", pfams: "Amidohydro_1" },
    CoreEntry { gene: "sat", keywords: &["sulfate adenylyltransferase"], og: "COG2046@1|root,COG2046@2|Bacteria", cog: "P", desc: "Sulfate adenylyltransferase", gos: "GO:0004781,GO:0000103", ec: "2.7.7.4", ko: "ko:K00958", pathway: "ko00920,map00920", module: "M00176,M00596", pfams: "ATP_sulfurylase" },
    CoreEntry { gene: "dsrA", keywords: &["dissimilatory sulfite reductase"], og: "COG2221@1|root,COG2221@2|Bacteria", cog: "C", desc: "Dissimilatory sulfite reductase alpha subunit", gos: "GO:0004783,GO:0019419", ec: "1.8.99.5", ko: "ko:K11180", pathway: "ko00920,map00920", module: "M00596", pfams: "NIR_SIR" },
    CoreEntry { gene: "soxB", keywords: &["sulfur oxidation protein soxb", "thiosulfohydrolase"], og: "COG0737@1|root,COG0737@2|Bacteria", cog: "P", desc: "S-sulfosulfanyl-L-cysteine sulfohydrolase SoxB", gos: "GO:0019417", ec: "3.1.6.20", ko: "ko:K17224", pathway: "ko00920,map00920", module: "M00595", pfams: "Metallophos" },
    CoreEntry { gene: "sqr", keywords: &["sulfide:quinone oxidoreductase", "sulfide-quinone reductase"], og: "COG0446@1|root,COG0446@2|Bacteria", cog: "C", desc: "Sulfide:quinone oxidoreductase", gos: "GO:0052855,GO:0019417", ec: "1.8.5.4", ko: "ko:K17218", pathway: "ko00920,map00920", module: "-", pfams: "Pyr_redox_2" },
    CoreEntry { gene: "pmoA", keywords: &["particulate methane monooxygenase", "ammonia monooxygenase"], og: "COG1895@1|root,COG1895@2|Bacteria", cog: "C", desc: "Methane/ammonia monooxygenase subunit A", gos: "GO:0018597,GO:0015948", ec: "1.14.18.3", ko: "ko:K10944", pathway: "ko00680,ko00910", module: "M00174,M00528", pfams: "AMO" },
    // Cold-shock, oxidative stress & cryomics adaptation
    CoreEntry { gene: "katG", keywords: &["catalase-peroxidase", "catalase/peroxidase"], og: "COG0376@1|root,COG0376@2|Bacteria", cog: "P", desc: "Catalase-peroxidase", gos: "GO:0004096,GO:0004601,GO:0006979", ec: "1.11.1.21", ko: "ko:K03782", pathway: "ko00380,ko00630", module: "-", pfams: "peroxidase" },
    CoreEntry { gene: "katE", keywords: &["catalase"], og: "COG0753@1|root,COG0753@2|Bacteria", cog: "P", desc: "Catalase", gos: "GO:0004096,GO:0006979", ec: "1.11.1.6", ko: "ko:K03781", pathway: "ko00630,ko04146", module: "-", pfams: "Catalase" },
    CoreEntry { gene: "sodA", keywords: &["superoxide dismutase"], og: "COG0605@1|root,COG0605@2|Bacteria", cog: "P", desc: "Superoxide dismutase", gos: "GO:0004784,GO:0006801", ec: "1.15.1.1", ko: "ko:K04564", pathway: "ko04146", module: "-", pfams: "Sod_Fe_N,Sod_Fe_C" },
    CoreEntry { gene: "ahpC", keywords: &["peroxiredoxin", "alkyl hydroperoxide reductase"], og: "COG0450@1|root,COG0450@2|Bacteria", cog: "O", desc: "Peroxiredoxin / alkyl hydroperoxide reductase", gos: "GO:0051920,GO:0006979", ec: "1.11.1.24", ko: "ko:K03386", pathway: "ko04146", module: "-", pfams: "AhpC-TSA" },
    CoreEntry { gene: "cspA", keywords: &["cold-shock protein", "cold shock protein", "cold-shock dna-binding"], og: "COG1278@1|root,COG1278@2|Bacteria", cog: "K", desc: "Cold-shock protein CspA", gos: "GO:0003723,GO:0009409", ec: "-", ko: "ko:K03704", pathway: "-", module: "-", pfams: "CSD" },
    CoreEntry { gene: "otsA", keywords: &["trehalose-6-phosphate synthase"], og: "COG0380@1|root,COG0380@2|Bacteria", cog: "G", desc: "Trehalose-6-phosphate synthase", gos: "GO:0003825,GO:0005992", ec: "2.4.1.15", ko: "ko:K00697", pathway: "ko00500,map00500", module: "M00565", pfams: "Glyco_transf_20" },
    CoreEntry { gene: "otsB", keywords: &["trehalose-6-phosphate phosphatase"], og: "COG1877@1|root,COG1877@2|Bacteria", cog: "G", desc: "Trehalose-6-phosphate phosphatase", gos: "GO:0004805,GO:0005992", ec: "3.1.3.12", ko: "ko:K01087", pathway: "ko00500,map00500", module: "M00565", pfams: "Trehalose_PPase" },
    CoreEntry { gene: "betA", keywords: &["choline dehydrogenase"], og: "COG2303@1|root,COG2303@2|Bacteria", cog: "E", desc: "Choline dehydrogenase", gos: "GO:0008812,GO:0019285", ec: "1.1.99.1", ko: "ko:K00108", pathway: "ko00260,map00260", module: "M00555", pfams: "GMC_oxred_N" },
    CoreEntry { gene: "betB", keywords: &["betaine-aldehyde dehydrogenase", "betaine aldehyde dehydrogenase"], og: "COG1012@1|root,COG1012@2|Bacteria", cog: "C", desc: "Betaine-aldehyde dehydrogenase", gos: "GO:0008802,GO:0019285", ec: "1.2.1.8", ko: "ko:K00130", pathway: "ko00260,map00260", module: "M00555", pfams: "Aldedh" },
    CoreEntry { gene: "proV", keywords: &["glycine betaine/proline transport", "osmoprotectant abc"], og: "COG4175@1|root,COG4175@2|Bacteria", cog: "E", desc: "Glycine betaine/proline transport system ATP-binding protein", gos: "GO:0015605,GO:0006970", ec: "7.6.2.9", ko: "ko:K02000", pathway: "ko02010,map02010", module: "M00208", pfams: "ABC_tran" },
    CoreEntry { gene: "dnaK", keywords: &["chaperone protein dnak", "hsp70"], og: "COG0443@1|root,COG0443@2|Bacteria", cog: "O", desc: "Molecular chaperone DnaK", gos: "GO:0005524,GO:0006457", ec: "-", ko: "ko:K04043", pathway: "ko03018", module: "-", pfams: "HSP70" },
    CoreEntry { gene: "groL", keywords: &["chaperonin groel", "60 kda chaperonin"], og: "COG0459@1|root,COG0459@2|Bacteria", cog: "O", desc: "Chaperonin GroEL", gos: "GO:0005524,GO:0006457", ec: "-", ko: "ko:K04077", pathway: "ko03018", module: "-", pfams: "Cpn60_TCP1" },
    // Replication, transcription, translation & core housekeeping
    CoreEntry { gene: "dnaA", keywords: &["chromosomal replication initiator protein dnaa"], og: "COG0593@1|root,COG0593@2|Bacteria", cog: "L", desc: "Chromosomal replication initiator protein DnaA", gos: "GO:0003688,GO:0006270", ec: "-", ko: "ko:K02313", pathway: "ko04112", module: "-", pfams: "Bac_DnaA" },
    CoreEntry { gene: "gyrA", keywords: &["dna gyrase subunit a"], og: "COG0188@1|root,COG0188@2|Bacteria", cog: "L", desc: "DNA gyrase subunit A", gos: "GO:0003918,GO:0006265", ec: "5.6.2.2", ko: "ko:K02469", pathway: "-", module: "-", pfams: "DNA_topoisoIV" },
    CoreEntry { gene: "gyrB", keywords: &["dna gyrase subunit b"], og: "COG0187@1|root,COG0187@2|Bacteria", cog: "L", desc: "DNA gyrase subunit B", gos: "GO:0003918,GO:0006265", ec: "5.6.2.2", ko: "ko:K02470", pathway: "-", module: "-", pfams: "DNA_gyraseB" },
    CoreEntry { gene: "recA", keywords: &["protein reca", "recombinase reca"], og: "COG0468@1|root,COG0468@2|Bacteria", cog: "L", desc: "Recombinase RecA", gos: "GO:0003697,GO:0006310", ec: "-", ko: "ko:K03553", pathway: "ko03440", module: "-", pfams: "RecA" },
    CoreEntry { gene: "rpoB", keywords: &["dna-directed rna polymerase subunit beta"], og: "COG0085@1|root,COG0085@2|Bacteria", cog: "K", desc: "DNA-directed RNA polymerase subunit beta", gos: "GO:0003899,GO:0006351", ec: "2.7.7.6", ko: "ko:K03043", pathway: "ko03020", module: "M00183", pfams: "RNA_pol_Rpb2_1" },
    CoreEntry { gene: "rpoC", keywords: &["dna-directed rna polymerase subunit beta'"], og: "COG0086@1|root,COG0086@2|Bacteria", cog: "K", desc: "DNA-directed RNA polymerase subunit beta'", gos: "GO:0003899,GO:0006351", ec: "2.7.7.6", ko: "ko:K03046", pathway: "ko03020", module: "M00183", pfams: "RNA_pol_Rpb1_1" },
    CoreEntry { gene: "rpoD", keywords: &["rna polymerase sigma factor rpod"], og: "COG0568@1|root,COG0568@2|Bacteria", cog: "K", desc: "RNA polymerase primary sigma factor", gos: "GO:0016987,GO:0006352", ec: "-", ko: "ko:K03086", pathway: "-", module: "-", pfams: "Sigma70_r2,Sigma70_r4" },
    CoreEntry { gene: "tuf", keywords: &["elongation factor tu"], og: "COG0050@1|root,COG0050@2|Bacteria", cog: "J", desc: "Elongation factor Tu", gos: "GO:0003746,GO:0006414", ec: "-", ko: "ko:K02358", pathway: "-", module: "-", pfams: "GTP_EFTU" },
    CoreEntry { gene: "fusA", keywords: &["elongation factor g"], og: "COG0480@1|root,COG0480@2|Bacteria", cog: "J", desc: "Elongation factor G", gos: "GO:0003746,GO:0006414", ec: "-", ko: "ko:K02355", pathway: "-", module: "-", pfams: "GTP_EFTU,EFG_C" },
    CoreEntry { gene: "rpsB", keywords: &["30s ribosomal protein s2"], og: "COG0052@1|root,COG0052@2|Bacteria", cog: "J", desc: "30S ribosomal protein S2", gos: "GO:0003735,GO:0006412", ec: "-", ko: "ko:K02967", pathway: "ko03010", module: "M00178", pfams: "Ribosomal_S2" },
    CoreEntry { gene: "rpsC", keywords: &["30s ribosomal protein s3"], og: "COG0092@1|root,COG0092@2|Bacteria", cog: "J", desc: "30S ribosomal protein S3", gos: "GO:0003735,GO:0006412", ec: "-", ko: "ko:K02982", pathway: "ko03010", module: "M00178", pfams: "Ribosomal_S3_C" },
    CoreEntry { gene: "rplB", keywords: &["50s ribosomal protein l2"], og: "COG0090@1|root,COG0090@2|Bacteria", cog: "J", desc: "50S ribosomal protein L2", gos: "GO:0003735,GO:0006412", ec: "-", ko: "ko:K02886", pathway: "ko03010", module: "M00178", pfams: "Ribosomal_L2" },
    CoreEntry { gene: "rplC", keywords: &["50s ribosomal protein l3"], og: "COG0087@1|root,COG0087@2|Bacteria", cog: "J", desc: "50S ribosomal protein L3", gos: "GO:0003735,GO:0006412", ec: "-", ko: "ko:K02906", pathway: "ko03010", module: "M00178", pfams: "Ribosomal_L3" },
    // Secretion, motility, transporters, cell wall & vitamins
    CoreEntry { gene: "secY", keywords: &["protein translocase subunit secy", "preprotein translocase subunit secy"], og: "COG0201@1|root,COG0201@2|Bacteria", cog: "U", desc: "Preprotein translocase subunit SecY", gos: "GO:0015450,GO:0006605", ec: "-", ko: "ko:K03076", pathway: "ko03060,ko03070", module: "M00335", pfams: "SecY" },
    CoreEntry { gene: "secA", keywords: &["protein translocase subunit seca"], og: "COG0653@1|root,COG0653@2|Bacteria", cog: "U", desc: "Preprotein translocase subunit SecA", gos: "GO:0008565,GO:0006605", ec: "-", ko: "ko:K03070", pathway: "ko03060,ko03070", module: "M00335", pfams: "SecA_DEAD" },
    CoreEntry { gene: "tatC", keywords: &["sec-independent protein translocase protein tatc"], og: "COG0805@1|root,COG0805@2|Bacteria", cog: "U", desc: "Sec-independent protein translocase protein TatC", gos: "GO:0008320,GO:0009306", ec: "-", ko: "ko:K03118", pathway: "ko03060,ko03070", module: "M00336", pfams: "TatC" },
    CoreEntry { gene: "fliC", keywords: &["flagellin"], og: "COG1344@1|root,COG1344@2|Bacteria", cog: "N", desc: "Flagellin", gos: "GO:0005198,GO:0071973", ec: "-", ko: "ko:K02406", pathway: "ko02040", module: "-", pfams: "Flagellin_N,Flagellin_C" },
    CoreEntry { gene: "cheA", keywords: &["chemotaxis protein chea"], og: "COG0643@1|root,COG0643@2|Bacteria", cog: "NT", desc: "Two-component system chemotaxis sensor kinase CheA", gos: "GO:0000155,GO:0006935", ec: "2.7.13.3", ko: "ko:K03407", pathway: "ko02030", module: "-", pfams: "HPT,HATPase_c" },
    CoreEntry { gene: "pstS", keywords: &["phosphate-binding protein psts", "phosphate abc transporter"], og: "COG0226@1|root,COG0226@2|Bacteria", cog: "P", desc: "Phosphate transport system substrate-binding protein", gos: "GO:0015415,GO:0006817", ec: "-", ko: "ko:K02040", pathway: "ko02010", module: "M00222", pfams: "PBP_like_2" },
    CoreEntry { gene: "glnA", keywords: &["glutamine synthetase"], og: "COG0174@1|root,COG0174@2|Bacteria", cog: "E", desc: "Glutamine synthetase", gos: "GO:0004356,GO:0006542", ec: "6.3.1.2", ko: "ko:K01915", pathway: "ko00220,ko00250,ko00910", module: "-", pfams: "Gln-synt_C" },
    CoreEntry { gene: "ribB", keywords: &["3,4-dihydroxy-2-butanone 4-phosphate synthase"], og: "COG0108@1|root,COG0108@2|Bacteria", cog: "H", desc: "3,4-dihydroxy-2-butanone 4-phosphate synthase", gos: "GO:0008686,GO:0009231", ec: "4.1.99.12", ko: "ko:K02858", pathway: "ko00740", module: "M00125", pfams: "DHBP_synthase" },
    CoreEntry { gene: "folP", keywords: &["dihydropteroate synthase"], og: "COG0294@1|root,COG0294@2|Bacteria", cog: "H", desc: "Dihydropteroate synthase", gos: "GO:0004156,GO:0046656", ec: "2.5.1.15", ko: "ko:K00796", pathway: "ko00790", module: "M00126", pfams: "Pterin_bind" },
    CoreEntry { gene: "bioB", keywords: &["biotin synthase"], og: "COG0502@1|root,COG0502@2|Bacteria", cog: "H", desc: "Biotin synthase", gos: "GO:0004076,GO:0009102", ec: "2.8.1.6", ko: "ko:K01012", pathway: "ko00780", module: "M00123", pfams: "Radical_SAM" },
    CoreEntry { gene: "fabF", keywords: &["3-oxoacyl-[acyl-carrier-protein] synthase"], og: "COG0304@1|root,COG0304@2|Bacteria", cog: "IQ", desc: "3-oxoacyl-[acyl-carrier-protein] synthase II", gos: "GO:0004315,GO:0006633", ec: "2.3.1.179", ko: "ko:K09458", pathway: "ko00061", module: "M00083", pfams: "ketoacyl-synt" },
    CoreEntry { gene: "ftsZ", keywords: &["cell division protein ftsz"], og: "COG0206@1|root,COG0206@2|Bacteria", cog: "D", desc: "Cell division protein FtsZ", gos: "GO:0005525,GO:0051301", ec: "-", ko: "ko:K03531", pathway: "-", module: "-", pfams: "Tubulin,FtsZ_C" },
    CoreEntry { gene: "murA", keywords: &["udp-n-acetylglucosamine 1-carboxyvinyltransferase"], og: "COG0766@1|root,COG0766@2|Bacteria", cog: "M", desc: "UDP-N-acetylglucosamine 1-carboxyvinyltransferase", gos: "GO:0008760,GO:0009252", ec: "2.5.1.7", ko: "ko:K00790", pathway: "ko00550", module: "-", pfams: "EPSP_synthase" },
    CoreEntry { gene: "gnat", keywords: &["gnat family n-acetyltransferase", "n-acetyltransferase"], og: "COG0456@1|root,COG0456@2|Bacteria", cog: "K", desc: "GNAT family N-acetyltransferase", gos: "GO:0008080", ec: "2.3.1.-", ko: "-", pathway: "-", module: "-", pfams: "Acetyltransf_1" },
    CoreEntry { gene: "abc", keywords: &["abc transporter atp-binding", "amino acid transporter"], og: "COG1131@1|root,COG1131@2|Bacteria", cog: "E", desc: "ABC transporter ATP-binding protein", gos: "GO:0005524,GO:0042626", ec: "-", ko: "ko:K02003", pathway: "ko02010", module: "-", pfams: "ABC_tran" },
    CoreEntry { gene: "mfs", keywords: &["mfs transporter", "major facilitator"], og: "COG0477@1|root,COG0477@2|Bacteria", cog: "G", desc: "Major facilitator superfamily (MFS) transporter", gos: "GO:0055085", ec: "-", ko: "-", pathway: "-", module: "-", pfams: "MFS_1" },
    CoreEntry { gene: "tetR", keywords: &["tetr/acrr family transcriptional regulator", "transcriptional regulator"], og: "COG1309@1|root,COG1309@2|Bacteria", cog: "K", desc: "TetR/AcrR family transcriptional regulator", gos: "GO:0003700,GO:0006355", ec: "-", ko: "-", pathway: "-", module: "-", pfams: "TetR_N" },
    CoreEntry { gene: "adh", keywords: &["alcohol dehydrogenase"], og: "COG1064@1|root,COG1064@2|Bacteria", cog: "C", desc: "Alcohol dehydrogenase", gos: "GO:0004022,GO:0006066", ec: "1.1.1.1", ko: "ko:K00001", pathway: "ko00010,ko00620", module: "-", pfams: "ADH_N,ADH_zinc_N" },
    CoreEntry { gene: "ldh", keywords: &["l-lactate dehydrogenase", "lactate dehydrogenase"], og: "COG0039@1|root,COG0039@2|Bacteria", cog: "C", desc: "L-lactate dehydrogenase", gos: "GO:0004459,GO:0019752", ec: "1.1.1.27", ko: "ko:K00016", pathway: "ko00010,ko00620", module: "M00909", pfams: "Ldh_1_N,Ldh_1_C" },
    CoreEntry { gene: "ackA", keywords: &["acetate kinase"], og: "COG0282@1|root,COG0282@2|Bacteria", cog: "C", desc: "Acetate kinase", gos: "GO:0008776,GO:0019679", ec: "2.7.2.1", ko: "ko:K00925", pathway: "ko00620,ko00680", module: "M00579", pfams: "Acetate_kinase" },
    CoreEntry { gene: "pta", keywords: &["phosphate acetyltransferase"], og: "COG0280@1|root,COG0280@2|Bacteria", cog: "C", desc: "Phosphate acetyltransferase", gos: "GO:0008959,GO:0019679", ec: "2.3.1.8", ko: "ko:K00625", pathway: "ko00620,ko00680", module: "M00579", pfams: "PTA_PTB" },
    CoreEntry { gene: "fdhA", keywords: &["formate dehydrogenase"], og: "COG0243@1|root,COG0243@2|Bacteria", cog: "C", desc: "Formate dehydrogenase", gos: "GO:0008863,GO:0015942", ec: "1.17.1.9", ko: "ko:K00123", pathway: "ko00630,ko00680", module: "-", pfams: "Molybdopterin" },
];

/// Strips UniProt/UniRef metadata tails (` OS=`, ` OX=`, ` GN=`, ` n=`, ` Tax=`, `[...`)
/// from a header description for exact product-name matching.
fn clean_product_description(hint: &str) -> String {
    let mut s = hint.trim().to_string();
    for marker in [
        " OS=",
        " OX=",
        " GN=",
        " PE=",
        " SV=",
        " n=",
        " Tax=",
        " TaxID=",
        " RepID=",
        " [",
    ] {
        if let Some(pos) = s.find(marker) {
            s.truncate(pos);
        }
    }
    s.trim().to_ascii_lowercase()
}

/// Extracts an explicit gene symbol only from structured metadata (`GN=<sym>` or `[gene=<sym>]`).
fn extract_explicit_gene(hint: &str) -> Option<String> {
    for tok in hint.split_whitespace() {
        if let Some(g) = tok.strip_prefix("GN=") {
            let g = g.trim_end_matches(';');
            if !g.is_empty() {
                return Some(g.to_ascii_lowercase());
            }
        }
        if let Some(g) = tok.strip_prefix("[gene=").and_then(|s| s.strip_suffix(']')) {
            if !g.is_empty() {
                return Some(g.to_ascii_lowercase());
            }
        }
    }
    None
}

/// Returns true if `hint` contains the exact KO accession token (e.g. `K00024` or `ko:K00024`)
/// on word boundaries.
fn contains_exact_ko(hint: &str, ko_bare: &str) -> bool {
    if ko_bare.len() != 6 || !ko_bare.starts_with('K') {
        return false;
    }
    hint.split(|c: char| !c.is_ascii_alphanumeric())
        .any(|tok| tok == ko_bare)
}

fn lookup_builtin(hint_text: &str) -> Option<EggnogAnnot> {
    let norm_desc = clean_product_description(hint_text);
    let explicit_gene = extract_explicit_gene(hint_text);
    if norm_desc.is_empty() || norm_desc == "hypothetical protein" {
        if explicit_gene.is_none() {
            return None;
        }
    }
    for entry in BUILTIN_CORE {
        let gene_l = entry.gene.to_ascii_lowercase();
        let gene_match = explicit_gene.as_deref() == Some(gene_l.as_str());
        let kw_match = !norm_desc.is_empty()
            && entry.keywords.iter().any(|&kw| norm_desc == kw);
        let ko_bare = entry.ko.strip_prefix("ko:").unwrap_or(entry.ko);
        let ko_match = contains_exact_ko(hint_text, ko_bare);
        if gene_match || kw_match || ko_match {
            return Some(EggnogAnnot {
                eggnog_ogs: entry.og.to_string(),
                max_annot_lvl: "2|Bacteria".to_string(),
                cog_category: entry.cog.to_string(),
                description: entry.desc.to_string(),
                preferred_name: entry.gene.to_string(),
                gos: entry.gos.to_string(),
                ec: entry.ec.to_string(),
                kegg_ko: entry.ko.to_string(),
                kegg_pathway: entry.pathway.to_string(),
                kegg_module: entry.module.to_string(),
                kegg_reaction: "-".to_string(),
                kegg_rclass: "-".to_string(),
                brite: "-".to_string(),
                kegg_tc: "-".to_string(),
                cazy: "-".to_string(),
                bigg_reaction: "-".to_string(),
                pfams: entry.pfams.to_string(),
            });
        }
    }
    None
}

/// Loads an annotation lookup table from `--annot-tsv` (supports eggNOG-mapper 21-col,
/// Bakta `annotation.tsv`, and general headered eggNOG/UniRef TSVs).
pub fn load_annot_tsv(path: &Path) -> io::Result<HashMap<String, EggnogAnnot>> {
    let reader = open_maybe_gzip(path)?;
    let br = BufReader::with_capacity(256 * 1024, reader);
    let mut map: HashMap<String, EggnogAnnot> = HashMap::new();

    let mut header_cols: Vec<String> = Vec::new();
    let mut is_bakta = false;
    let mut is_emapper21 = false;

    for line_res in br.lines() {
        let line = line_res?;
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        if trimmed.is_empty() || trimmed.starts_with("##") {
            continue;
        }
        if trimmed.starts_with('#') {
            let h = trimmed.trim_start_matches('#');
            if h.contains('\t') {
                header_cols = h.split('\t').map(|s| s.trim().to_ascii_lowercase()).collect();
                if header_cols.len() >= 9 && header_cols[0] == "sequence id" && header_cols[5] == "locus tag" {
                    is_bakta = true;
                } else if header_cols.len() >= 21 && header_cols[0] == "query" {
                    is_emapper21 = true;
                }
            }
            continue;
        }

        let cols: Vec<&str> = trimmed.split('\t').collect();
        if header_cols.is_empty() {
            let c0 = cols[0].trim().to_ascii_lowercase();
            if matches!(
                c0.as_str(),
                "seed_ortholog" | "id" | "name" | "protein_id" | "query" | "locus tag" | "sequence id"
            ) {
                header_cols = cols.iter().map(|s| s.trim().to_ascii_lowercase()).collect();
                if header_cols.len() >= 9 && header_cols[0] == "sequence id" && header_cols[5] == "locus tag" {
                    is_bakta = true;
                } else if header_cols.len() >= 21 && header_cols[0] == "query" {
                    is_emapper21 = true;
                }
                continue;
            }
        }

        if is_bakta && cols.len() >= 9 {
            let locus = cols[5].trim();
            if locus.is_empty() {
                continue;
            }
            let gene = cols[6].trim();
            let product = cols[7].trim();
            let dbxrefs = cols[8].trim();
            let (annot, extra_keys) = parse_bakta_row(gene, product, dbxrefs);
            map.insert(locus.to_string(), annot.clone());
            for k in extra_keys {
                map.entry(k).or_insert_with(|| annot.clone());
            }
            continue;
        }

        if (is_emapper21 || header_cols.is_empty()) && cols.len() >= 21 {
            let annot = EggnogAnnot {
                eggnog_ogs: clean_field(cols[4]),
                max_annot_lvl: clean_field(cols[5]),
                cog_category: clean_field(cols[6]),
                description: clean_field(cols[7]),
                preferred_name: clean_field(cols[8]),
                gos: clean_field(cols[9]),
                ec: clean_field(cols[10]),
                kegg_ko: normalize_ko_list(cols[11]),
                kegg_pathway: clean_field(cols[12]),
                kegg_module: clean_field(cols[13]),
                kegg_reaction: clean_field(cols[14]),
                kegg_rclass: clean_field(cols[15]),
                brite: clean_field(cols[16]),
                kegg_tc: clean_field(cols[17]),
                cazy: clean_field(cols[18]),
                bigg_reaction: clean_field(cols[19]),
                pfams: clean_field(cols[20]),
            };
            let q = cols[0].trim();
            let seed = cols[1].trim();
            if !q.is_empty() {
                map.insert(q.to_string(), annot.clone());
            }
            if !seed.is_empty() && seed != "-" {
                map.entry(seed.to_string()).or_insert(annot);
            }
            continue;
        }

        // Generic headered TSV lookup.
        if !header_cols.is_empty() && !cols.is_empty() {
            let key = cols[0].trim();
            if key.is_empty() {
                continue;
            }
            let mut annot = EggnogAnnot::default();
            for (ci, hname) in header_cols.iter().enumerate() {
                let Some(&val) = cols.get(ci) else { break };
                let cleaned = clean_field(val);
                if cleaned.is_empty() {
                    continue;
                }
                match hname.as_str() {
                    "eggnog_ogs" | "ogs" => annot.eggnog_ogs = cleaned,
                    "max_annot_lvl" => annot.max_annot_lvl = cleaned,
                    "cog_category" | "cog" | "kegg_cog" => annot.cog_category = cleaned,
                    "description" | "product" | "desc" => annot.description = cleaned,
                    "preferred_name" | "pname" | "gene" => annot.preferred_name = cleaned,
                    "gos" | "go" | "kegg_go" => annot.gos = cleaned,
                    "ec" | "kegg_ec" | "enzyme" => annot.ec = cleaned,
                    "kegg_ko" | "ko" | "kos" => annot.kegg_ko = normalize_ko_list(&cleaned),
                    "kegg_pathway" | "pathway" => annot.kegg_pathway = cleaned,
                    "kegg_module" | "module" => annot.kegg_module = cleaned,
                    "kegg_reaction" | "reaction" => annot.kegg_reaction = cleaned,
                    "kegg_rclass" | "rclass" => annot.kegg_rclass = cleaned,
                    "brite" | "kegg_brite" => annot.brite = cleaned,
                    "kegg_tc" | "tc" => annot.kegg_tc = cleaned,
                    "cazy" | "kegg_cazy" => annot.cazy = cleaned,
                    "bigg_reaction" => annot.bigg_reaction = cleaned,
                    "pfams" | "pfam" => annot.pfams = cleaned,
                    _ => {}
                }
            }
            map.insert(key.to_string(), annot);
        }
    }

    Ok(map)
}

fn parse_bakta_row(gene: &str, product: &str, dbxrefs: &str) -> (EggnogAnnot, Vec<String>) {
    let mut annot = EggnogAnnot {
        description: product.to_string(),
        preferred_name: gene.to_string(),
        ..Default::default()
    };
    let mut extra_keys = Vec::new();
    let mut cogs = Vec::new();
    let mut ecs = Vec::new();
    let mut gos = Vec::new();
    let mut kos = Vec::new();
    let mut pfams = Vec::new();

    for raw_tok in dbxrefs.split(',') {
        let tok = raw_tok.trim();
        if tok.is_empty() {
            continue;
        }
        if let Some(rest) = tok.strip_prefix("COG:") {
            if rest.len() == 1 && rest.chars().all(|c| c.is_ascii_uppercase()) {
                cogs.push(rest.to_string());
            } else if rest.starts_with("COG") {
                if !annot.eggnog_ogs.is_empty() {
                    annot.eggnog_ogs.push(',');
                }
                annot.eggnog_ogs.push_str(rest);
                annot.eggnog_ogs.push_str("@2|Bacteria");
            }
        } else if let Some(rest) = tok.strip_prefix("EC:") {
            ecs.push(rest.to_string());
        } else if let Some(rest) = tok.strip_prefix("GO:") {
            gos.push(format!("GO:{}", rest));
        } else if let Some(rest) = tok.strip_prefix("KEGG:") {
            let ko_clean = rest.strip_prefix("ko:").unwrap_or(rest);
            if ko_clean.starts_with('K') && ko_clean.len() == 6 {
                kos.push(format!("ko:{}", ko_clean));
            }
        } else if let Some(rest) = tok.strip_prefix("PFAM:") {
            pfams.push(rest.split('.').next().unwrap_or(rest).to_string());
        } else if let Some(rest) = tok.strip_prefix("UniRef:") {
            extra_keys.push(rest.to_string());
        }
    }

    if !cogs.is_empty() {
        annot.cog_category = cogs.join("");
    }
    if !ecs.is_empty() {
        annot.ec = ecs.join(",");
    }
    if !gos.is_empty() {
        annot.gos = gos.join(",");
    }
    if !kos.is_empty() {
        annot.kegg_ko = kos.join(",");
    }
    if !pfams.is_empty() {
        annot.pfams = pfams.join(",");
    }
    if !annot.eggnog_ogs.is_empty() {
        annot.max_annot_lvl = "2|Bacteria".to_string();
    }

    // Enrich missing COG/KO/EC/GO from built-in core dictionary when Bakta gene/product matches.
    let hint = format!("{} {}", gene, product);
    if let Some(core) = lookup_builtin(&hint) {
        if annot.eggnog_ogs.is_empty() {
            annot.eggnog_ogs = core.eggnog_ogs;
            annot.max_annot_lvl = core.max_annot_lvl;
        }
        if annot.cog_category.is_empty() {
            annot.cog_category = core.cog_category;
        }
        if annot.preferred_name.is_empty() {
            annot.preferred_name = core.preferred_name;
        }
        if annot.gos.is_empty() {
            annot.gos = core.gos;
        }
        if annot.ec.is_empty() {
            annot.ec = core.ec;
        }
        if annot.kegg_ko.is_empty() {
            annot.kegg_ko = core.kegg_ko;
        }
        if annot.kegg_pathway.is_empty() {
            annot.kegg_pathway = core.kegg_pathway;
        }
        if annot.kegg_module.is_empty() {
            annot.kegg_module = core.kegg_module;
        }
        if annot.pfams.is_empty() {
            annot.pfams = core.pfams;
        }
    }

    (annot, extra_keys)
}

#[inline]
fn clean_field(s: &str) -> String {
    let t = s.trim();
    if t.is_empty() || t == "-" {
        String::new()
    } else {
        t.to_string()
    }
}

fn normalize_ko_list(raw: &str) -> String {
    let mut out = Vec::new();
    for tok in raw.split(',') {
        let t = tok.trim();
        if t.is_empty() || t == "-" {
            continue;
        }
        let bare = t.strip_prefix("ko:").unwrap_or(t);
        if bare.starts_with('K') && bare.len() == 6 {
            out.push(format!("ko:{}", bare));
        } else {
            out.push(t.to_string());
        }
    }
    out.join(",")
}

/// Parses DIAMOND / BLAST m8, `protalign-rs` 7-column, or 4-column `.seed_orthologs` files
/// and selects the best hit per query passing cutoffs.
pub fn parse_hits_best(
    path: &Path,
    query_lens: &HashMap<String, usize>,
    cfg: &EmapperConfig,
) -> io::Result<(Vec<SeedHit>, usize)> {
    let reader = open_maybe_gzip(path)?;
    let br = BufReader::with_capacity(256 * 1024, reader);
    let mut best_by_query: HashMap<String, SeedHit> = HashMap::new();
    let mut raw_count = 0usize;

    for line_res in br.lines() {
        let line = line_res?;
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        if cols.len() < 4 {
            continue;
        }
        if cols[0] == "qseqid" || cols[0] == "query" {
            continue;
        }
        raw_count += 1;

        let query = cols[0].trim();
        let seed_ortholog = cols[1].trim();
        let (pident, qcov, evalue, score, stitle) = if cols.len() >= 12 {
            // Standard 12+ col BLAST/DIAMOND tabular format.
            let pident = cols[2].parse::<f64>().unwrap_or(0.0);
            let qstart = cols[6].parse::<usize>().unwrap_or(1);
            let qend = cols[7].parse::<usize>().unwrap_or(1);
            let evalue = match cols[10].parse::<f64>() {
                Ok(v) => v,
                Err(_) => continue,
            };
            let score = match cols[11].parse::<f64>() {
                Ok(v) => v,
                Err(_) => continue,
            };
            let qcov = if cols.len() >= 15 {
                cols[14]
                    .parse::<f64>()
                    .ok()
                    .filter(|v| *v >= 0.0 && *v <= 100.0)
                    .unwrap_or_else(|| compute_qcov(query, qstart, qend, cols.get(12).copied(), query_lens))
            } else {
                compute_qcov(query, qstart, qend, cols.get(12).copied(), query_lens)
            };
            let stitle = if cols.len() >= 13 && cols[12].parse::<f64>().is_err() {
                cols[12].trim().to_string()
            } else {
                String::new()
            };
            (pident, qcov, evalue, score, stitle)
        } else if cols.len() >= 6 {
            // 6- or 7-col protalign-rs / MarFERReT format: qseqid sseqid pident length evalue bitscore [stitle]
            let pident = cols[2].parse::<f64>().unwrap_or(0.0);
            let aln_len = cols[3].parse::<usize>().unwrap_or(0);
            let evalue = match cols[4].parse::<f64>() {
                Ok(v) => v,
                Err(_) => continue,
            };
            let score = match cols[5].parse::<f64>() {
                Ok(v) => v,
                Err(_) => continue,
            };
            let qcov = query_lens
                .get(query)
                .map(|&ql| if ql > 0 { 100.0 * (aln_len.min(ql) as f64) / (ql as f64) } else { 100.0 })
                .unwrap_or(100.0);
            let stitle = cols.get(6).map(|s| s.trim().to_string()).unwrap_or_default();
            (pident, qcov, evalue, score, stitle)
        } else {
            // 4-col eggNOG-mapper .seed_orthologs: query seed_ortholog evalue score
            let evalue = match cols[2].parse::<f64>() {
                Ok(v) => v,
                Err(_) => continue,
            };
            let score = match cols[3].parse::<f64>() {
                Ok(v) => v,
                Err(_) => continue,
            };
            (100.0, 100.0, evalue, score, String::new())
        };

        if evalue > cfg.max_evalue
            || pident < cfg.min_pident
            || qcov < cfg.min_qcov
            || score < cfg.min_score
        {
            continue;
        }

        let cand = SeedHit {
            query: query.to_string(),
            seed_ortholog: seed_ortholog.to_string(),
            evalue,
            score,
            pident,
            qcov,
            stitle,
        };

        match best_by_query.get_mut(query) {
            Some(cur) => {
                let better = cand.score > cur.score
                    || (cand.score == cur.score
                        && (cand.evalue < cur.evalue
                            || (cand.evalue == cur.evalue
                                && (cand.pident > cur.pident
                                    || (cand.pident == cur.pident
                                        && cand.seed_ortholog < cur.seed_ortholog)))));
                if better {
                    *cur = cand;
                }
            }
            None => {
                best_by_query.insert(query.to_string(), cand);
            }
        }
    }

    let mut out: Vec<SeedHit> = best_by_query.into_values().collect();
    out.sort_by(|a, b| a.query.cmp(&b.query));
    Ok((out, raw_count))
}

fn compute_qcov(
    query: &str,
    qstart: usize,
    qend: usize,
    qlen_col: Option<&str>,
    query_lens: &HashMap<String, usize>,
) -> f64 {
    let span = qend.abs_diff(qstart) + 1;
    let qlen = qlen_col
        .and_then(|s| s.parse::<usize>().ok())
        .or_else(|| query_lens.get(query).copied());
    match qlen {
        Some(ql) if ql > 0 => (100.0 * (span as f64) / (ql as f64)).min(100.0),
        _ => 100.0,
    }
}

fn format_eval_emapper(e: f64) -> String {
    if e == 0.0 {
        "0.0".to_string()
    } else if e < 1e-3 || e >= 1e4 {
        format!("{:.2e}", e)
    } else {
        format!("{:.4}", e)
    }
}

/// Writes the exact 21-column eggNOG-mapper v2 `.emapper.annotations` header and rows.
pub fn write_emapper_annotations<W: Write>(
    writer: &mut W,
    rows: &[(SeedHit, EggnogAnnot)],
) -> io::Result<()> {
    let mut w = BufWriter::with_capacity(256 * 1024, writer);
    writeln!(w, "## eggNOG-mapper (kofam-emapper-rs)")?;
    writeln!(
        w,
        "#query\tseed_ortholog\tevalue\tscore\teggNOG_OGs\tmax_annot_lvl\tCOG_category\tDescription\tPreferred_name\tGOs\tEC\tKEGG_ko\tKEGG_Pathway\tKEGG_Module\tKEGG_Reaction\tKEGG_rclass\tBRITE\tKEGG_TC\tCAZy\tBiGG_Reaction\tPFAMs"
    )?;
    for (hit, ann) in rows {
        writeln!(
            w,
            "{}\t{}\t{}\t{:.1}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            hit.query,
            hit.seed_ortholog,
            format_eval_emapper(hit.evalue),
            hit.score,
            EggnogAnnot::or_dash(&ann.eggnog_ogs),
            EggnogAnnot::or_dash(&ann.max_annot_lvl),
            EggnogAnnot::or_dash(&ann.cog_category),
            EggnogAnnot::or_dash(&ann.description),
            EggnogAnnot::or_dash(&ann.preferred_name),
            EggnogAnnot::or_dash(&ann.gos),
            EggnogAnnot::or_dash(&ann.ec),
            EggnogAnnot::or_dash(&ann.kegg_ko),
            EggnogAnnot::or_dash(&ann.kegg_pathway),
            EggnogAnnot::or_dash(&ann.kegg_module),
            EggnogAnnot::or_dash(&ann.kegg_reaction),
            EggnogAnnot::or_dash(&ann.kegg_rclass),
            EggnogAnnot::or_dash(&ann.brite),
            EggnogAnnot::or_dash(&ann.kegg_tc),
            EggnogAnnot::or_dash(&ann.cazy),
            EggnogAnnot::or_dash(&ann.bigg_reaction),
            EggnogAnnot::or_dash(&ann.pfams),
        )?;
    }
    w.flush()
}

/// Writes optional 4-column `.emapper.seed_orthologs` table.
fn write_seed_orthologs(path: &Path, hits: &[SeedHit]) -> io::Result<()> {
    let mut w = BufWriter::with_capacity(256 * 1024, File::create(path)?);
    writeln!(w, "#query\tseed_ortholog\tevalue\tscore")?;
    for h in hits {
        writeln!(
            w,
            "{}\t{}\t{}\t{:.1}",
            h.query,
            h.seed_ortholog,
            format_eval_emapper(h.evalue),
            h.score
        )?;
    }
    w.flush()
}

/// Writes `emapper` telemetry JSON.
pub fn write_emapper_json(path: &Path, stats: &EmapperStats) -> io::Result<()> {
    let mut w = BufWriter::new(File::create(path)?);
    writeln!(
        w,
        "{{\n  \"subcommand\": \"emapper\",\n  \"mode\": \"{}\",\n  \"total_queries_input\": {},\n  \"raw_hits_read\": {},\n  \"seed_orthologs_selected\": {},\n  \"annotated_from_tsv\": {},\n  \"annotated_from_builtin\": {},\n  \"annotated_with_ko\": {},\n  \"annotated_with_cog\": {},\n  \"annotated_with_ec\": {},\n  \"annotated_with_go\": {},\n  \"annotated_with_pfam\": {},\n  \"elapsed_sec\": {:.6}\n}}",
        stats.mode,
        stats.total_queries_input,
        stats.raw_hits_read,
        stats.seed_orthologs_selected,
        stats.annotated_from_tsv,
        stats.annotated_from_builtin,
        stats.annotated_with_ko,
        stats.annotated_with_cog,
        stats.annotated_with_ec,
        stats.annotated_with_go,
        stats.annotated_with_pfam,
        stats.elapsed_sec
    )?;
    w.flush()
}

/// Executes the `emapper` subcommand end-to-end.
pub fn execute_emapper(cfg: &EmapperConfig) -> Result<EmapperStats, String> {
    let t0 = Instant::now();
    let mut stats = EmapperStats::default();

    let annot_map: HashMap<String, EggnogAnnot> = match &cfg.annot_tsv {
        Some(p) => load_annot_tsv(p)
            .map_err(|e| format!("failed reading --annot-tsv '{}': {}", p.display(), e))?,
        None => HashMap::new(),
    };

    let mut query_lens: HashMap<String, usize> = HashMap::new();
    let mut query_descs: HashMap<String, String> = HashMap::new();
    let mut queries_db_opt: Option<ProteinDb> = None;

    if let Some(ref faa_path) = cfg.faa {
        let qdb = ProteinDb::from_path(faa_path)
            .map_err(|e| format!("failed reading --faa '{}': {}", faa_path.display(), e))?;
        stats.total_queries_input = qdb.len();
        for i in 0..qdb.len() {
            let id = qdb.id(i).to_string();
            query_lens.insert(id.clone(), qdb.seq(i).len());
            let d = qdb.desc(i);
            if !d.is_empty() {
                query_descs.insert(id, d.to_string());
            }
        }
        queries_db_opt = Some(qdb);
    }

    let seed_hits: Vec<SeedHit> = if let Some(ref hits_path) = cfg.hits {
        stats.mode = "hits_orthology_transfer".to_string();
        let (hits, raw_n) = parse_hits_best(hits_path, &query_lens, cfg)
            .map_err(|e| format!("failed reading --hits '{}': {}", hits_path.display(), e))?;
        stats.raw_hits_read = raw_n;
        hits
    } else if let (Some(qdb), Some(ref db_path)) = (&queries_db_opt, &cfg.db) {
        stats.mode = "native_spaced_seed_search".to_string();
        let sdb = ProteinDb::from_path(db_path)
            .map_err(|e| format!("failed reading --db '{}': {}", db_path.display(), e))?;
        let search_cfg = ProtSearchConfig {
            max_evalue: cfg.max_evalue,
            min_pident: cfg.min_pident,
            min_qcov: cfg.min_qcov,
            min_score: cfg.min_score,
            threads: cfg.threads,
        };
        let phits = search_best_hits(qdb, &sdb, &search_cfg);
        stats.raw_hits_read = phits.len();
        let mut out: Vec<SeedHit> = phits
            .into_iter()
            .map(|h| SeedHit {
                query: qdb.id(h.query_idx).to_string(),
                seed_ortholog: sdb.id(h.subject_idx).to_string(),
                evalue: h.evalue,
                score: h.bitscore,
                pident: h.pident,
                qcov: h.qcov,
                stitle: sdb.desc(h.subject_idx).to_string(),
            })
            .collect();
        out.sort_by(|a, b| a.query.cmp(&b.query));
        out
    } else if let Some(qdb) = &queries_db_opt {
        // Direct dictionary / --annot-tsv transfer keyed by query protein ID or header description.
        stats.mode = "direct_annotation_transfer".to_string();
        let mut out = Vec::new();
        for i in 0..qdb.len() {
            let qid = qdb.id(i);
            let qdesc = qdb.desc(i);
            if annot_map.contains_key(qid) || lookup_builtin(qdesc).is_some() {
                out.push(SeedHit {
                    query: qid.to_string(),
                    seed_ortholog: qid.to_string(),
                    evalue: 0.0,
                    score: 100.0,
                    pident: 100.0,
                    qcov: 100.0,
                    stitle: qdesc.to_string(),
                });
            }
        }
        out.sort_by(|a, b| a.query.cmp(&b.query));
        out
    } else {
        return Err(
            "emapper requires --hits <m8.tsv> OR --faa <proteins.faa> (optionally with --db <ref.faa>)"
                .to_string(),
        );
    };

    if let Some(ref sp) = cfg.seed_orthologs_out {
        write_seed_orthologs(sp, &seed_hits)
            .map_err(|e| format!("failed writing --seed-orthologs '{}': {}", sp.display(), e))?;
    }

    // Transfer annotations from --annot-tsv with curated core dictionary fallback.
    let mut rows: Vec<(SeedHit, EggnogAnnot)> = Vec::with_capacity(seed_hits.len());
    let mut by_query_dedup: BTreeMap<String, (SeedHit, EggnogAnnot)> = BTreeMap::new();

    for hit in seed_hits {
        let ann = if let Some(found) = annot_map.get(&hit.seed_ortholog) {
            // Transfer strictly what the eggNOG/reference annotation table holds without
            // fabricating missing KOs from heuristics.
            stats.annotated_from_tsv += 1;
            found.clone()
        } else if let Some(found) = annot_map.get(&hit.query) {
            stats.annotated_from_tsv += 1;
            found.clone()
        } else {
            let hint = if !hit.stitle.is_empty() {
                hit.stitle.as_str()
            } else {
                query_descs
                    .get(&hit.query)
                    .map(|s| s.as_str())
                    .unwrap_or("")
            };
            if let Some(core) = lookup_builtin(hint) {
                stats.annotated_from_builtin += 1;
                core
            } else {
                let mut bare = EggnogAnnot::default();
                if !hint.is_empty() {
                    bare.description = hint.to_string();
                }
                bare
            }
        };

        if !ann.is_empty() || cfg.hits.is_some() || cfg.db.is_some() {
            if !ann.kegg_ko.is_empty() && ann.kegg_ko != "-" {
                stats.annotated_with_ko += 1;
            }
            if !ann.cog_category.is_empty() && ann.cog_category != "-" {
                stats.annotated_with_cog += 1;
            }
            if !ann.ec.is_empty() && ann.ec != "-" {
                stats.annotated_with_ec += 1;
            }
            if !ann.gos.is_empty() && ann.gos != "-" {
                stats.annotated_with_go += 1;
            }
            if !ann.pfams.is_empty() && ann.pfams != "-" {
                stats.annotated_with_pfam += 1;
            }
            by_query_dedup.insert(hit.query.clone(), (hit, ann));
        }
    }

    for (_, pair) in by_query_dedup {
        rows.push(pair);
    }
    stats.seed_orthologs_selected = rows.len();

    match &cfg.output {
        Some(path) if path.as_os_str() != "-" => {
            let mut f = File::create(path)
                .map_err(|e| format!("failed creating '{}': {}", path.display(), e))?;
            write_emapper_annotations(&mut f, &rows)
                .map_err(|e| format!("failed writing output: {}", e))?;
        }
        _ => {
            let stdout = io::stdout();
            let mut lock = stdout.lock();
            write_emapper_annotations(&mut lock, &rows)
                .map_err(|e| format!("failed writing stdout: {}", e))?;
        }
    }

    stats.elapsed_sec = t0.elapsed().as_secs_f64();
    if let Some(ref jp) = cfg.json_out {
        write_emapper_json(jp, &stats)
            .map_err(|e| format!("failed writing JSON '{}': {}", jp.display(), e))?;
    }
    Ok(stats)
}
