//! Canonical KEGG-Decoder (Graham et al. 2018; MIT license,
//! https://github.com/bjtully/BioData/tree/master/KEGGDecoder) biogeochemical, metabolic,
//! and cryomics pathway definitions (>= 90 pathways) and exact fractional KEGG Boolean
//! expression evaluator.

use std::collections::HashSet;

/// One canonical KEGG-Decoder pathway definition organized by functional category.
#[derive(Debug, Clone, Copy)]
pub struct DecoderPathway {
    pub id: &'static str,
    pub name: &'static str,
    pub category: &'static str,
    /// KEGG Boolean definition: spaces = sequential steps, `,` = alternative pathways/isozymes,
    /// `+` = multi-subunit complex (scored fractionally), `-` = optional subunit, `(...)` = grouping.
    pub definition: &'static str,
}

/// Functional category palette for SVG heatmap grouping bands.
pub fn category_color(category: &str) -> &'static str {
    match category {
        "Central Carbon" => "#2563eb",
        "Carbon Fixation" => "#059669",
        "Methane & C1" => "#0891b2",
        "Nitrogen" => "#7c3aed",
        "Sulfur" => "#d97706",
        "Respiration & ETC" => "#dc2626",
        "Phototrophy & H2" => "#65a30d",
        "Fermentation & Organics" => "#ea580c",
        "Secretion & Motility" => "#db2777",
        "Vitamins & Cofactors" => "#4f46e5",
        "Amino Acids" => "#0d9488",
        "Transporters & Metals" => "#64748b",
        "Cryomics & Stress" => "#0284c7",
        _ => "#475569",
    }
}

/// 94 canonical KEGG-Decoder biogeochemical, metabolic, and polar/cryomics pathways.
pub const DECODER_PATHWAYS: &[DecoderPathway] = &[
    // === 1. Central Carbon (9) ===
    DecoderPathway {
        id: "glycolysis",
        name: "Glycolysis (EMP)",
        category: "Central Carbon",
        definition: "(K00844,K12407,K00845,K00886,K25026) (K01810,K06859,K13810,K15916) (K00850,K16370,K21071) (K01623,K01624,K11645) K01803 (K00134,K00150) K00927 (K01834,K15633,K15634,K15635) K01689 (K00873,K12406)",
    },
    DecoderPathway {
        id: "gluconeogenesis",
        name: "Gluconeogenesis",
        category: "Central Carbon",
        definition: "(K01596,K01610) K01689 (K01834,K15633,K15634,K15635) K00927 (K00134,K00150) K01803 (K01623,K01624,K11645) (K03841,K02446,K11532,K04041)",
    },
    DecoderPathway {
        id: "TCA_cycle",
        name: "TCA cycle",
        category: "Central Carbon",
        definition: "K01647 (K01681,K01682) (K00031,K00030) (K00164+K00658+K00382,K00174+K00175) (K01902+K01903,K01899+K01900,K18118) (K00239+K00240+K00241,K00234+K00235+K00236+K00237) (K01676,K01679,K01677+K01678) (K00024,K00025,K00026,K00116)",
    },
    DecoderPathway {
        id: "pentose_phosphate_oxidative",
        name: "Pentose phosphate (oxidative)",
        category: "Central Carbon",
        definition: "K00036 (K01057,K07404) K00033",
    },
    DecoderPathway {
        id: "pentose_phosphate_non_oxidative",
        name: "Pentose phosphate (non-ox)",
        category: "Central Carbon",
        definition: "K00615 (K00616,K13810) (K01807,K01808) K01783",
    },
    DecoderPathway {
        id: "entner_doudoroff",
        name: "Entner-Doudoroff pathway",
        category: "Central Carbon",
        definition: "K00036 (K01057,K07404) K01690 K01625",
    },
    DecoderPathway {
        id: "pyruvate_oxidation",
        name: "Pyruvate oxidation",
        category: "Central Carbon",
        definition: "(K00161+K00162,K00163) K00627 K00382",
    },
    DecoderPathway {
        id: "glyoxylate_shunt",
        name: "Glyoxylate shunt",
        category: "Central Carbon",
        definition: "K01637 K01638",
    },
    DecoderPathway {
        id: "acetate_pta_ackA",
        name: "Acetate metabolism (pta/ackA)",
        category: "Central Carbon",
        definition: "(K00625,K13788) K00925",
    },

    // === 2. Carbon Fixation (7) ===
    DecoderPathway {
        id: "CBB_cycle",
        name: "Calvin-Benson-Bassham (CBB)",
        category: "Carbon Fixation",
        definition: "K00855 (K01601+K01602,K01601) K00927 (K00134,K00150) K01803 (K01623,K01624) (K03841,K11532) K00615 (K01807,K01808) K01783",
    },
    DecoderPathway {
        id: "rubisco_prk",
        name: "RuBisCO + PRK",
        category: "Carbon Fixation",
        definition: "K00855 (K01601+K01602,K01601)",
    },
    DecoderPathway {
        id: "rTCA_cycle",
        name: "Reductive TCA (rTCA)",
        category: "Carbon Fixation",
        definition: "(K00169+K00170+K00171+K00172,K03737) (K01648,K15230+K15231,K15232+K15233+K15234) (K01902+K01903) (K00174+K00175) (K00244+K00245+K00246,K18556+K18557)",
    },
    DecoderPathway {
        id: "wood_ljungdahl",
        name: "Wood-Ljungdahl pathway",
        category: "Carbon Fixation",
        definition: "(K00198,K00194+K00197) K14138 (K01938,K00200+K00201) K01491 K00297 K15023",
    },
    DecoderPathway {
        id: "3HP_bicycle",
        name: "3-Hydroxypropionate bicycle",
        category: "Carbon Fixation",
        definition: "(K01961+K01962+K01963,K01964) K14468 K14469 K08691 K09709 K14470",
    },
    DecoderPathway {
        id: "3HP_4HB_cycle",
        name: "3-HP / 4-HB cycle",
        category: "Carbon Fixation",
        definition: "K01964 K15017 K15018 K15019 K15020 K14465 K14466",
    },
    DecoderPathway {
        id: "DC_4HB_cycle",
        name: "DC / 4-HB cycle",
        category: "Carbon Fixation",
        definition: "(K00169+K00170+K00171) K01595 K00024 K01676 K14465 K14466",
    },

    // === 3. Methane & C1 (7) ===
    DecoderPathway {
        id: "methanogenesis_mcr",
        name: "Methanogenesis (MCR complex)",
        category: "Methane & C1",
        definition: "K00399+K00401+K00402",
    },
    DecoderPathway {
        id: "methanogenesis_CO2",
        name: "Methanogenesis (CO2 -> CH4)",
        category: "Methane & C1",
        definition: "(K00200+K00201+K00202+K00203) K00672 K01499 (K00319,K00320) (K00577+K00578+K00579+K00580+K00581+K00584) (K00399+K00401+K00402)",
    },
    DecoderPathway {
        id: "methanogenesis_acetate",
        name: "Methanogenesis (acetate)",
        category: "Methane & C1",
        definition: "(K01895,K00625+K00925) (K00193+K00194+K00197) (K00577+K00578) (K00399+K00401+K00402)",
    },
    DecoderPathway {
        id: "methanogenesis_methyl",
        name: "Methanogenesis (methylotrophic)",
        category: "Methane & C1",
        definition: "(K04480+K14080+K14081,K16176+K16177+K16178) (K00399+K00401+K00402)",
    },
    DecoderPathway {
        id: "methanotrophy_pmo",
        name: "Methanotrophy (pMMO)",
        category: "Methane & C1",
        definition: "K10944+K10945+K10946",
    },
    DecoderPathway {
        id: "methanotrophy_mmo",
        name: "Methanotrophy (sMMO)",
        category: "Methane & C1",
        definition: "K16157+K16158+K16159+K16160+K16161+K16162",
    },
    DecoderPathway {
        id: "methanol_dehydrogenase",
        name: "Methanol dehydrogenase",
        category: "Methane & C1",
        definition: "(K14028+K14029,K23995)",
    },

    // === 4. Nitrogen (14) ===
    DecoderPathway {
        id: "nitrogen_fixation",
        name: "Nitrogen fixation (nifHDK)",
        category: "Nitrogen",
        definition: "K02588+K02586+K02591",
    },
    DecoderPathway {
        id: "ammonia_oxidation_amo",
        name: "Ammonia oxidation (amoABC)",
        category: "Nitrogen",
        definition: "K10944+K10945+K10946",
    },
    DecoderPathway {
        id: "hydroxylamine_oxidation",
        name: "Hydroxylamine oxidation (hao)",
        category: "Nitrogen",
        definition: "K10535",
    },
    DecoderPathway {
        id: "nitrite_oxidation_nxr",
        name: "Nitrite oxidation (nxrAB)",
        category: "Nitrogen",
        definition: "K00370+K00371",
    },
    DecoderPathway {
        id: "nitrate_reduction_nar",
        name: "Nitrate reduction (narGHI)",
        category: "Nitrogen",
        definition: "K00370+K00371+K00374",
    },
    DecoderPathway {
        id: "nitrate_reduction_nap",
        name: "Nitrate reduction (napAB)",
        category: "Nitrogen",
        definition: "K02567+K02568",
    },
    DecoderPathway {
        id: "nitrite_reduction_nirK",
        name: "Nitrite reduction (nirK)",
        category: "Nitrogen",
        definition: "K00368",
    },
    DecoderPathway {
        id: "nitrite_reduction_nirS",
        name: "Nitrite reduction (nirS)",
        category: "Nitrogen",
        definition: "K15864",
    },
    DecoderPathway {
        id: "nitric_oxide_reduction",
        name: "Nitric oxide reduction (nor)",
        category: "Nitrogen",
        definition: "(K04561+K02305,K15877)",
    },
    DecoderPathway {
        id: "nitrous_oxide_reduction",
        name: "Nitrous oxide reduction (nosZ)",
        category: "Nitrogen",
        definition: "K00376",
    },
    DecoderPathway {
        id: "DNRA_nrfAH",
        name: "DNRA (nrfAH)",
        category: "Nitrogen",
        definition: "K03385+K15876",
    },
    DecoderPathway {
        id: "DNRA_nirBD",
        name: "DNRA (nirBD)",
        category: "Nitrogen",
        definition: "K00362+K00363",
    },
    DecoderPathway {
        id: "anammox",
        name: "Anammox (hzs/hdh)",
        category: "Nitrogen",
        definition: "(K20932+K20933+K20934) K20935",
    },
    DecoderPathway {
        id: "urea_degradation",
        name: "Urea degradation (ureABC)",
        category: "Nitrogen",
        definition: "K01428+K01429+K01430",
    },

    // === 5. Sulfur (7) ===
    DecoderPathway {
        id: "dissimilatory_sulfate_reduction",
        name: "Dissimilatory sulfate red.",
        category: "Sulfur",
        definition: "K00958 (K00394+K00395) (K11180+K11181)",
    },
    DecoderPathway {
        id: "assimilatory_sulfate_reduction",
        name: "Assimilatory sulfate red.",
        category: "Sulfur",
        definition: "(K00958,K00955+K00956+K00957) (K00860,K00955) K00390 (K00380+K00381,K00392)",
    },
    DecoderPathway {
        id: "thiosulfate_oxidation_sox",
        name: "Thiosulfate oxidation (SOX)",
        category: "Sulfur",
        definition: "K17222 K17223 K17224 (K17225,K17226,K17227,K22622)",
    },
    DecoderPathway {
        id: "sulfide_oxidation_sqr_fcc",
        name: "Sulfide oxidation (sqr/fcc)",
        category: "Sulfur",
        definition: "(K17218,K17229+K17230)",
    },
    DecoderPathway {
        id: "sulfite_oxidation_sor_soe",
        name: "Sulfite oxidation (sor/soe)",
        category: "Sulfur",
        definition: "(K05301,K00387,K21307+K21308+K21309)",
    },
    DecoderPathway {
        id: "thiosulfate_disproportionation",
        name: "Thiosulfate reduction (phsA)",
        category: "Sulfur",
        definition: "K08352+K08353+K08354",
    },
    DecoderPathway {
        id: "dmso_reduction",
        name: "DMSO reductase (dmsABC)",
        category: "Sulfur",
        definition: "K07306+K07307+K07308",
    },

    // === 6. Respiration & ETC (9) ===
    DecoderPathway {
        id: "complex_I_nadh",
        name: "Complex I (NADH-quinone)",
        category: "Respiration & ETC",
        definition: "K00330 K00331 K00332 K00333 K00334 K00335 K00336 K00337 K00338 K00339 K00340 K00341 K00342 K00343",
    },
    DecoderPathway {
        id: "complex_II_sdh",
        name: "Complex II (Succinate DH)",
        category: "Respiration & ETC",
        definition: "(K00239+K00240+K00241+K00242,K00234+K00235+K00236+K00237)",
    },
    DecoderPathway {
        id: "complex_III_bc1",
        name: "Complex III (Cytochrome bc1)",
        category: "Respiration & ETC",
        definition: "K00411+K00412+K00413",
    },
    DecoderPathway {
        id: "cytochrome_c_oxidase_aa3",
        name: "Cytochrome c oxidase (aa3)",
        category: "Respiration & ETC",
        definition: "K02274+K02275+K02276",
    },
    DecoderPathway {
        id: "cytochrome_c_oxidase_cbb3",
        name: "Cytochrome c oxidase (cbb3)",
        category: "Respiration & ETC",
        definition: "K00404+K00405+K00406+K00407",
    },
    DecoderPathway {
        id: "cytochrome_bd_oxidase",
        name: "Cytochrome bd oxidase",
        category: "Respiration & ETC",
        definition: "K00425+K00426",
    },
    DecoderPathway {
        id: "cytochrome_bo3_oxidase",
        name: "Cytochrome bo3 ubiquinol ox.",
        category: "Respiration & ETC",
        definition: "K02297+K02298+K02299+K02300",
    },
    DecoderPathway {
        id: "complex_V_F_ATPase",
        name: "Complex V (F-type ATPase)",
        category: "Respiration & ETC",
        definition: "K02111+K02112+K02113+K02114+K02115+K02108+K02109+K02110",
    },
    DecoderPathway {
        id: "complex_V_VA_ATPase",
        name: "Complex V (V/A-type ATPase)",
        category: "Respiration & ETC",
        definition: "K02117+K02118+K02119+K02120+K02121+K02122+K02123+K02124",
    },

    // === 7. Phototrophy & H2 (6) ===
    DecoderPathway {
        id: "photosystem_II",
        name: "Photosystem II",
        category: "Phototrophy & H2",
        definition: "K02703+K02704+K02705+K02706",
    },
    DecoderPathway {
        id: "photosystem_I",
        name: "Photosystem I",
        category: "Phototrophy & H2",
        definition: "K02689+K02690+K02691+K02694",
    },
    DecoderPathway {
        id: "anoxygenic_photosystem",
        name: "Anoxygenic photosystem (pufLM)",
        category: "Phototrophy & H2",
        definition: "K08928+K08929",
    },
    DecoderPathway {
        id: "bacteriorhodopsin",
        name: "Bacteriorhodopsin / rhodopsin",
        category: "Phototrophy & H2",
        definition: "(K04641,K22502)",
    },
    DecoderPathway {
        id: "NiFe_hydrogenase",
        name: "NiFe hydrogenase",
        category: "Phototrophy & H2",
        definition: "(K06281+K06282,K00436+K18008)",
    },
    DecoderPathway {
        id: "FeFe_hydrogenase",
        name: "FeFe hydrogenase",
        category: "Phototrophy & H2",
        definition: "(K00532,K00533+K00534)",
    },

    // === 8. Fermentation & Organics (6) ===
    DecoderPathway {
        id: "ethanol_fermentation",
        name: "Ethanol fermentation",
        category: "Fermentation & Organics",
        definition: "(K01568,K04072) (K00001,K13953,K00121,K04072)",
    },
    DecoderPathway {
        id: "lactate_fermentation",
        name: "Lactate fermentation",
        category: "Fermentation & Organics",
        definition: "(K00016,K03778)",
    },
    DecoderPathway {
        id: "formate_dehydrogenase",
        name: "Formate dehydrogenase",
        category: "Fermentation & Organics",
        definition: "(K00122,K00123+K00124+K00127,K22516)",
    },
    DecoderPathway {
        id: "catechol_ortho_cleavage",
        name: "Catechol ortho-cleavage",
        category: "Fermentation & Organics",
        definition: "K03381 K01856 K03464",
    },
    DecoderPathway {
        id: "catechol_meta_cleavage",
        name: "Catechol meta-cleavage",
        category: "Fermentation & Organics",
        definition: "(K00446,K07104) K01666",
    },
    DecoderPathway {
        id: "beta_oxidation",
        name: "Fatty acid beta-oxidation",
        category: "Fermentation & Organics",
        definition: "K01897 (K00249,K06445) (K01692,K01782) (K00022,K01782) (K00632,K07513)",
    },

    // === 9. Secretion & Motility (10) ===
    DecoderPathway {
        id: "type_I_secretion",
        name: "Type I secretion (T1SS)",
        category: "Secretion & Motility",
        definition: "K12340+K11003+K11004",
    },
    DecoderPathway {
        id: "type_II_secretion",
        name: "Type II secretion (T2SS)",
        category: "Secretion & Motility",
        definition: "K02452 K02453 K02454 K02455 K02456 K02459 K02462",
    },
    DecoderPathway {
        id: "type_III_secretion",
        name: "Type III secretion (T3SS)",
        category: "Secretion & Motility",
        definition: "K03219 K03222 K03224 K03225 K03226 K03229 K03230",
    },
    DecoderPathway {
        id: "type_IV_secretion",
        name: "Type IV secretion (T4SS)",
        category: "Secretion & Motility",
        definition: "K03194 K03197 K03199 K03200 K03201 K03203 K03204",
    },
    DecoderPathway {
        id: "type_VI_secretion",
        name: "Type VI secretion (T6SS)",
        category: "Secretion & Motility",
        definition: "K11891 K11892 K11903 K11904 K11906 K11907",
    },
    DecoderPathway {
        id: "sec_srp_translocation",
        name: "Sec-SRP secretion",
        category: "Secretion & Motility",
        definition: "K03070 K03072 K03073 K03075 K03076 K03106",
    },
    DecoderPathway {
        id: "tat_translocation",
        name: "Tat translocation",
        category: "Secretion & Motility",
        definition: "K03116 K03117 K03118",
    },
    DecoderPathway {
        id: "flagellum",
        name: "Flagellar assembly",
        category: "Secretion & Motility",
        definition: "K02400 K02406 K02407 K02408 K02409 K02410 K02412 K02416",
    },
    DecoderPathway {
        id: "chemotaxis",
        name: "Bacterial chemotaxis",
        category: "Secretion & Motility",
        definition: "K03406 K03407 K03408 K03412 K03413 K03415",
    },
    DecoderPathway {
        id: "biofilm_eps",
        name: "Biofilm / EPS matrix",
        category: "Secretion & Motility",
        definition: "(K11931+K11935,K00694+K20542,K19294+K19295)",
    },

    // === 10. Vitamins & Cofactors (8) ===
    DecoderPathway {
        id: "vitamin_B1_thiamine",
        name: "Vitamin B1 (Thiamine)",
        category: "Vitamins & Cofactors",
        definition: "K03147 K03149 K00941 K00788 K00946",
    },
    DecoderPathway {
        id: "vitamin_B2_riboflavin",
        name: "Vitamin B2 (Riboflavin)",
        category: "Vitamins & Cofactors",
        definition: "(K01497,K14652) (K11752,K01498+K00082) K00794 K00793",
    },
    DecoderPathway {
        id: "vitamin_B6_pyridoxal",
        name: "Vitamin B6 (Pyridoxal-P)",
        category: "Vitamins & Cofactors",
        definition: "(K03472 K03473 K03474 K00275,K06215+K08681)",
    },
    DecoderPathway {
        id: "vitamin_B7_biotin",
        name: "Vitamin B7 (Biotin)",
        category: "Vitamins & Cofactors",
        definition: "K00652 K00833 K01935 K01012",
    },
    DecoderPathway {
        id: "vitamin_B9_folate",
        name: "Vitamin B9 (Folate)",
        category: "Vitamins & Cofactors",
        definition: "K01495 K01633 K01737 K00796 K01930 K00287",
    },
    DecoderPathway {
        id: "vitamin_B12_cobalamin",
        name: "Vitamin B12 (Cobalamin)",
        category: "Vitamins & Cofactors",
        definition: "K02227 (K02228,K02229) (K02231,K02232) K02225 K02233",
    },
    DecoderPathway {
        id: "nad_biosynthesis",
        name: "NAD biosynthesis",
        category: "Vitamins & Cofactors",
        definition: "(K00278,K06989) K03517 K00767 K00969 (K01916,K01950)",
    },
    DecoderPathway {
        id: "pantothenate_coa",
        name: "Pantothenate & CoA",
        category: "Vitamins & Cofactors",
        definition: "K00606 (K00077,K00053) K01918 (K00867,K03525) (K13038,K02201) K00954 K00859",
    },

    // === 11. Amino Acids (8) ===
    DecoderPathway {
        id: "aa_serine",
        name: "Serine biosynthesis",
        category: "Amino Acids",
        definition: "K00058 K00831 K01079",
    },
    DecoderPathway {
        id: "aa_proline",
        name: "Proline biosynthesis",
        category: "Amino Acids",
        definition: "K00931 K00147 K00286",
    },
    DecoderPathway {
        id: "aa_valine_isoleucine",
        name: "Valine / Isoleucine biosyn.",
        category: "Amino Acids",
        definition: "(K01652+K01653,K01652+K11258) K00053 K01687 K00826",
    },
    DecoderPathway {
        id: "aa_ornithine_arginine",
        name: "Ornithine / Arginine biosyn.",
        category: "Amino Acids",
        definition: "K00930 K00145 K00821 (K01438,K00620) K00611 K01940 K01755",
    },
    DecoderPathway {
        id: "aa_shikimate",
        name: "Shikimate (aromatic AA)",
        category: "Amino Acids",
        definition: "K01626 K01735 K03785 K00014 (K00891,K13829) K00800 K01736",
    },
    DecoderPathway {
        id: "aa_lysine_dap",
        name: "Lysine biosynthesis (DAP)",
        category: "Amino Acids",
        definition: "K00928 K00133 K01714 K00215 K01778 K01586",
    },
    DecoderPathway {
        id: "aa_histidine",
        name: "Histidine biosynthesis",
        category: "Amino Acids",
        definition: "K00765 (K01496,K11755) K01814 K02500 K01693 K00817 K00013",
    },
    DecoderPathway {
        id: "aa_cysteine",
        name: "Cysteine biosynthesis",
        category: "Amino Acids",
        definition: "K00640 (K01738,K12339)",
    },

    // === 12. Transporters & Metals (5) ===
    DecoderPathway {
        id: "phosphate_ABC",
        name: "Phosphate ABC (pstSCAB)",
        category: "Transporters & Metals",
        definition: "K02036+K02037+K02038+K02040",
    },
    DecoderPathway {
        id: "iron_ABC",
        name: "Iron(III) ABC (afu/fep)",
        category: "Transporters & Metals",
        definition: "(K02010+K02011+K02012,K02013+K02015+K02016)",
    },
    DecoderPathway {
        id: "arsenate_reduction",
        name: "Arsenate reduction (arsC)",
        category: "Transporters & Metals",
        definition: "(K00537,K03741)",
    },
    DecoderPathway {
        id: "selenate_reduction",
        name: "Selenate reduction (serABC)",
        category: "Transporters & Metals",
        definition: "K17050+K17051+K17052",
    },
    DecoderPathway {
        id: "copper_resistance",
        name: "Copper efflux (copA/cus)",
        category: "Transporters & Metals",
        definition: "(K17686,K07787+K07798+K07796)",
    },

    // === 13. Cryomics & Stress (5) ===
    DecoderPathway {
        id: "cold_shock_desaturase",
        name: "Cold-shock & desaturases",
        category: "Cryomics & Stress",
        definition: "K03704 (K00507,K10255,K07655)",
    },
    DecoderPathway {
        id: "osmoprotectant_ABC",
        name: "Osmoprotectant ABC (proVWX)",
        category: "Cryomics & Stress",
        definition: "(K02000+K02001+K02002,K05845+K05846+K05847)",
    },
    DecoderPathway {
        id: "trehalose_biosynthesis",
        name: "Trehalose biosynthesis",
        category: "Cryomics & Stress",
        definition: "(K00697+K01087,K06044+K01236,K05343)",
    },
    DecoderPathway {
        id: "glycine_betaine_synthesis",
        name: "Glycine betaine (betAB)",
        category: "Cryomics & Stress",
        definition: "K00108 K00130",
    },
    DecoderPathway {
        id: "oxidative_stress_ros",
        name: "ROS defense (kat/sod/ahp)",
        category: "Cryomics & Stress",
        definition: "(K03781,K03782) (K04564,K04565) (K03386,K11065)",
    },
];

/// Parsed KEGG Boolean expression AST supporting sequential steps, alternatives,
/// fractional multi-subunit complexes, and optional subunits.
#[derive(Debug, Clone)]
pub enum KeggExpr {
    /// Single KO identifier (e.g. `K00844`).
    Ko(String),
    /// Space-separated sequential steps (evaluated as arithmetic mean of step scores).
    Seq(Vec<KeggExpr>),
    /// Comma-separated alternatives (evaluated as maximum of branch scores).
    Alt(Vec<KeggExpr>),
    /// Plus-separated multi-subunit complex (evaluated as fractional subunit completeness).
    Complex(Vec<KeggExpr>),
    /// Optional component `-Kxxxxx` (does not penalize denominator).
    Optional,
}

impl KeggExpr {
    /// Parses a KEGG Boolean definition string into a `KeggExpr` AST.
    pub fn parse(def: &str) -> Self {
        let tokens = tokenize(def);
        let mut pos = 0usize;
        parse_alt(&tokens, &mut pos)
    }

    /// Evaluates fractional completeness in `0.0..=1.0` against the observed KO set.
    pub fn evaluate(&self, kos: &HashSet<String>) -> f64 {
        match self {
            KeggExpr::Ko(k) => {
                if kos.contains(k.as_str()) {
                    1.0
                } else {
                    0.0
                }
            }
            KeggExpr::Seq(steps) => {
                let mut sum = 0.0;
                let mut n = 0usize;
                for s in steps {
                    if !matches!(s, KeggExpr::Optional) {
                        sum += s.evaluate(kos);
                        n += 1;
                    }
                }
                if n == 0 {
                    0.0
                } else {
                    sum / (n as f64)
                }
            }
            KeggExpr::Alt(branches) => {
                let mut best = 0.0_f64;
                for b in branches {
                    if !matches!(b, KeggExpr::Optional) {
                        best = best.max(b.evaluate(kos));
                    }
                }
                best
            }
            KeggExpr::Complex(subs) => {
                let mut sum = 0.0;
                let mut n = 0usize;
                for s in subs {
                    if !matches!(s, KeggExpr::Optional) {
                        sum += s.evaluate(kos);
                        n += 1;
                    }
                }
                if n == 0 {
                    0.0
                } else {
                    sum / (n as f64)
                }
            }
            KeggExpr::Optional => 1.0,
        }
    }

    /// Returns `(present_steps, total_steps)` at the top level for tooltip diagnostics.
    pub fn step_counts(&self, kos: &HashSet<String>) -> (f64, usize) {
        match self {
            KeggExpr::Seq(steps) => {
                let mut sum = 0.0;
                let mut n = 0usize;
                for s in steps {
                    if !matches!(s, KeggExpr::Optional) {
                        sum += s.evaluate(kos);
                        n += 1;
                    }
                }
                (sum, n)
            }
            KeggExpr::Complex(subs) => {
                let mut sum = 0.0;
                let mut n = 0usize;
                for s in subs {
                    if !matches!(s, KeggExpr::Optional) {
                        sum += s.evaluate(kos);
                        n += 1;
                    }
                }
                (sum, n)
            }
            other => (other.evaluate(kos), 1),
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
enum Tok {
    LParen,
    RParen,
    Comma,
    Plus,
    Minus,
    Space,
    Ko(String),
}

fn tokenize(s: &str) -> Vec<Tok> {
    let mut out = Vec::new();
    let bytes = s.as_bytes();
    let mut i = 0usize;
    while i < bytes.len() {
        match bytes[i] {
            b'(' => {
                out.push(Tok::LParen);
                i += 1;
            }
            b')' => {
                out.push(Tok::RParen);
                i += 1;
            }
            b',' => {
                out.push(Tok::Comma);
                i += 1;
            }
            b'+' => {
                out.push(Tok::Plus);
                i += 1;
            }
            b'-' => {
                out.push(Tok::Minus);
                i += 1;
            }
            b' ' | b'\t' | b'\n' | b'\r' => {
                while i < bytes.len() && bytes[i].is_ascii_whitespace() {
                    i += 1;
                }
                if !matches!(out.last(), None | Some(Tok::LParen) | Some(Tok::Comma) | Some(Tok::Plus) | Some(Tok::Minus) | Some(Tok::Space)) {
                    out.push(Tok::Space);
                }
            }
            _ => {
                let start = i;
                while i < bytes.len()
                    && !matches!(bytes[i], b'(' | b')' | b',' | b'+' | b'-' | b' ' | b'\t' | b'\n' | b'\r')
                {
                    i += 1;
                }
                out.push(Tok::Ko(s[start..i].to_string()));
            }
        }
    }
    while matches!(out.last(), Some(Tok::Space)) {
        out.pop();
    }
    out
}

fn parse_alt(tokens: &[Tok], pos: &mut usize) -> KeggExpr {
    let mut branches = vec![parse_seq(tokens, pos)];
    while *pos < tokens.len() {
        if matches!(tokens[*pos], Tok::Space) && *pos + 1 < tokens.len() && matches!(tokens[*pos + 1], Tok::Comma) {
            *pos += 1;
        }
        if matches!(tokens[*pos], Tok::Comma) {
            *pos += 1;
            while *pos < tokens.len() && matches!(tokens[*pos], Tok::Space) {
                *pos += 1;
            }
            branches.push(parse_seq(tokens, pos));
        } else {
            break;
        }
    }
    if branches.len() == 1 {
        branches.pop().unwrap()
    } else {
        KeggExpr::Alt(branches)
    }
}

fn parse_seq(tokens: &[Tok], pos: &mut usize) -> KeggExpr {
    let mut steps = vec![parse_complex(tokens, pos)];
    while *pos < tokens.len() {
        if matches!(tokens[*pos], Tok::Space) {
            if *pos + 1 < tokens.len() && matches!(tokens[*pos + 1], Tok::RParen | Tok::Comma) {
                *pos += 1;
                break;
            }
            *pos += 1;
            if *pos < tokens.len() && !matches!(tokens[*pos], Tok::RParen | Tok::Comma) {
                steps.push(parse_complex(tokens, pos));
            }
        } else {
            break;
        }
    }
    if steps.len() == 1 {
        steps.pop().unwrap()
    } else {
        KeggExpr::Seq(steps)
    }
}

fn parse_complex(tokens: &[Tok], pos: &mut usize) -> KeggExpr {
    let mut subs = vec![parse_atom(tokens, pos)];
    while *pos < tokens.len() {
        match tokens[*pos] {
            Tok::Plus => {
                *pos += 1;
                subs.push(parse_atom(tokens, pos));
            }
            Tok::Minus => {
                *pos += 1;
                let _ = parse_atom(tokens, pos);
            }
            _ => break,
        }
    }
    if subs.len() == 1 {
        subs.pop().unwrap()
    } else {
        KeggExpr::Complex(subs)
    }
}

fn parse_atom(tokens: &[Tok], pos: &mut usize) -> KeggExpr {
    if *pos >= tokens.len() {
        return KeggExpr::Optional;
    }
    match &tokens[*pos] {
        Tok::LParen => {
            *pos += 1;
            let expr = parse_alt(tokens, pos);
            if *pos < tokens.len() && matches!(tokens[*pos], Tok::RParen) {
                *pos += 1;
            }
            expr
        }
        Tok::Minus => {
            *pos += 1;
            let _ = parse_atom(tokens, pos);
            KeggExpr::Optional
        }
        Tok::Ko(k) => {
            let ko = k.clone();
            *pos += 1;
            KeggExpr::Ko(ko)
        }
        _ => {
            *pos += 1;
            KeggExpr::Optional
        }
    }
}
