//! Single-copy marker completeness, contamination, strain heterogeneity, and domain scoring.
//! Embeds the CheckM1 207-marker Bacteria (58 collocated sets, 104 markers) and Archaea
//! (108 collocated sets, 150 markers) domain profiles and supports custom JSON/TSV marker sets
//! (such as GTDB-Tk bac120/ar53 or CheckM2 KO lists).

use std::collections::{BTreeMap, HashMap};

use crate::json::parse_marker_sets_json;

/// Embedded CheckM1 207-marker collocated Bacteria & Archaea marker sets.
pub const EMBEDDED_CHECKM1_MARKER_SETS_JSON: &str = r#"{
  "Archaea": [
    ["PF00900", "PF08071", "TIGR01080"],
    ["PF00312", "PF08069"],
    ["PF00562", "PF00623", "PF01191", "PF04560", "PF04561", "PF04563", "PF04565", "PF04566", "PF04567", "PF04983", "PF04997", "PF05000", "TIGR02389"],
    ["PF00276", "PF00297", "PF00573"],
    ["PF00189", "PF00237", "PF00831", "PF01868"],
    ["PF00752", "PF00867"],
    ["PF00861", "PF01280", "PF01655"],
    ["PF00380", "PF00572", "PF01194"],
    ["PF08068", "TIGR00425"],
    ["PF01157", "PF03874"],
    ["PF00416", "TIGR01018"],
    ["PF00679", "PF03764"],
    ["TIGR00344", "TIGR03683"],
    ["PF00327", "PF00333", "PF03719"],
    ["PF01000", "PF01193"],
    ["PF00750", "PF05746"],
    ["PF00935", "PF01667"],
    ["PF01172", "PF09377"],
    ["PF00749", "PF03950"],
    ["PF00181", "PF03947"],
    ["PF00466", "PF00687"],
    ["TIGR00289", "TIGR03679"],
    ["PF01198", "PF01912"],
    ["PF00281", "PF00673"],
    ["TIGR00134"],
    ["PF00410"],
    ["PF00411"],
    ["PF01090"],
    ["PF01092"],
    ["PF04919"],
    ["TIGR00336"],
    ["PF01864"],
    ["TIGR00442"],
    ["PF01866"],
    ["PF01780"],
    ["TIGR01046"],
    ["PF00318"],
    ["PF00252"],
    ["PF09173"],
    ["PF00238"],
    ["PF01798"],
    ["PF01246"],
    ["PF07541"],
    ["PF00736"],
    ["TIGR00522"],
    ["PF01269"],
    ["TIGR00329"],
    ["PF01015"],
    ["TIGR00392"],
    ["PF00203"],
    ["TIGR00398"],
    ["PF01725"],
    ["PF02005"],
    ["TIGR00422"],
    ["PF03439"],
    ["PF01351"],
    ["PF01922"],
    ["PF11987"],
    ["PF04127"],
    ["TIGR00064"],
    ["TIGR00389"],
    ["PF13656"],
    ["PF00298"],
    ["TIGR00432"],
    ["TIGR03677"],
    ["PF00958"],
    ["PF05221"],
    ["PF00347"],
    ["TIGR03685"],
    ["PF03876"],
    ["PF01192"],
    ["PF01984"],
    ["PF00827"],
    ["PF01982"],
    ["PF01981"],
    ["TIGR00408"],
    ["TIGR00270"],
    ["TIGR03665"],
    ["PF02978"],
    ["PF03484"],
    ["PF01201"],
    ["TIGR02076"],
    ["PF00832"],
    ["PF00833"],
    ["TIGR00419"],
    ["PF00177"],
    ["PF06418"],
    ["TIGR00057"],
    ["TIGR00549"],
    ["PF13685"],
    ["PF05670"],
    ["PF01849"],
    ["TIGR02338"],
    ["TIGR00468"],
    ["PF09249"],
    ["PF01287"],
    ["PF00164"],
    ["PF01282"],
    ["TIGR03724"],
    ["PF01200"],
    ["TIGR02153"],
    ["TIGR00670"],
    ["PF00398"],
    ["TIGR01213"],
    ["PF06026"],
    ["PF04019"],
    ["PF04010"],
    ["PF00366"]
  ],
  "Bacteria": [
    ["PF00411", "PF00416", "PF01000", "PF01193", "PF01196"],
    ["PF00238", "PF00281", "PF00333", "PF00347", "PF00410", "PF00673", "PF00828", "PF00861", "PF03719", "TIGR00967", "TIGR01079"],
    ["PF00181", "PF00189", "PF00203", "PF00237", "PF00252", "PF00276", "PF00297", "PF00366", "PF00573", "PF00831", "PF03947"],
    ["PF00562", "PF00623", "PF04560", "PF04561", "PF04563", "PF04565", "PF04983", "PF04997", "PF04998", "PF05000", "PF10385"],
    ["PF00380", "PF00572"],
    ["PF00298", "PF00687", "PF03946"],
    ["PF01281", "PF03948"],
    ["PF08529", "PF13184"],
    ["PF00453", "PF01632"],
    ["PF00164", "PF00177"],
    ["PF00466", "TIGR00855"],
    ["PF01409", "PF02912"],
    ["PF00318", "PF00889"],
    ["PF00829", "PF01016"],
    ["TIGR00329", "TIGR03723"],
    ["PF01668"],
    ["PF01250"],
    ["PF00312"],
    ["PF01121"],
    ["TIGR00459"],
    ["PF01245"],
    ["TIGR00755"],
    ["PF02130"],
    ["PF02367"],
    ["TIGR03594"],
    ["PF02033"],
    ["TIGR00615"],
    ["TIGR00084"],
    ["PF01018"],
    ["PF01195"],
    ["TIGR00019"],
    ["PF01649"],
    ["PF01795"],
    ["TIGR00250"],
    ["PF00886"],
    ["PF06421"],
    ["PF11987"],
    ["PF00338"],
    ["TIGR00392"],
    ["PF01509"],
    ["PF01746"],
    ["PF06071"],
    ["PF05697"],
    ["TIGR00922"],
    ["PF02978"],
    ["PF03484"],
    ["TIGR02075"],
    ["TIGR00810"],
    ["PF13603"],
    ["PF01765"],
    ["PF00162"],
    ["PF12344"],
    ["TIGR02432"],
    ["TIGR00460"],
    ["PF05491"],
    ["TIGR03263"],
    ["PF08459"],
    ["TIGR00344"]
  ]
}"#;

/// Embedded CheckM1 207-marker HMM bit-score cutoffs sorted by accession:
/// `(acc, ga_seq, ga_dom, tc_seq, tc_dom, nc_seq, nc_dom)`.
pub const CHECKM1_MODEL_CUTOFFS: &[(&str, f32, f32, f32, f32, f32, f32)] = &[
    ("PF00162", 19.90, 19.90, 21.80, 21.70, 19.50, 18.70),
    ("PF00164", 19.90, 19.90, 20.00, 20.00, 18.80, 18.70),
    ("PF00177", 20.20, 20.20, 20.20, 20.20, 20.10, 20.10),
    ("PF00181", 27.10, 27.10, 27.10, 27.30, 27.00, 27.00),
    ("PF00189", 21.30, 21.30, 22.30, 21.80, 20.90, 21.10),
    ("PF00203", 21.00, 21.00, 21.00, 21.00, 20.70, 20.60),
    ("PF00237", 20.10, 20.10, 20.30, 20.40, 19.70, 19.60),
    ("PF00238", 23.60, 23.60, 24.00, 23.60, 22.70, 23.50),
    ("PF00252", 20.70, 20.70, 20.70, 20.70, 20.50, 20.50),
    ("PF00276", 21.10, 21.10, 21.20, 21.10, 20.90, 20.80),
    ("PF00281", 20.80, 20.80, 20.90, 20.90, 20.70, 20.70),
    ("PF00297", 26.50, 26.50, 26.80, 26.80, 26.40, 25.20),
    ("PF00298", 21.40, 21.40, 21.40, 21.70, 21.30, 20.90),
    ("PF00312", 20.90, 20.90, 21.10, 21.90, 20.60, 19.80),
    ("PF00318", 23.80, 23.80, 24.00, 23.90, 22.30, 23.70),
    ("PF00327", 22.40, 22.40, 22.40, 22.50, 22.30, 22.30),
    ("PF00333", 27.00, 27.00, 27.00, 27.20, 26.80, 26.90),
    ("PF00338", 21.20, 21.20, 21.90, 21.30, 20.40, 20.20),
    ("PF00347", 21.30, 21.30, 21.40, 21.30, 21.10, 21.10),
    ("PF00366", 20.90, 20.90, 20.90, 20.90, 20.70, 20.20),
    ("PF00380", 21.80, 21.80, 21.90, 21.80, 21.70, 21.70),
    ("PF00398", 21.60, 21.60, 21.60, 21.60, 21.50, 21.50),
    ("PF00410", 24.00, 24.00, 24.50, 24.50, 21.10, 23.90),
    ("PF00411", 21.70, 21.70, 21.70, 21.70, 21.60, 21.60),
    ("PF00416", 24.60, 24.60, 24.70, 24.70, 24.40, 24.50),
    ("PF00453", 24.10, 24.10, 25.20, 25.00, 23.10, 22.90),
    ("PF00466", 22.00, 22.00, 22.20, 22.00, 21.90, 21.90),
    ("PF00562", 23.40, 23.40, 23.50, 23.50, 23.30, 23.30),
    ("PF00572", 21.10, 21.10, 21.30, 21.70, 20.30, 21.00),
    ("PF00573", 20.80, 20.80, 21.20, 20.80, 19.80, 20.60),
    ("PF00623", 23.40, 23.40, 24.50, 23.60, 22.90, 23.20),
    ("PF00673", 23.20, 23.20, 23.20, 23.20, 23.10, 23.10),
    ("PF00679", 24.00, 24.00, 24.00, 24.00, 23.60, 23.90),
    ("PF00687", 21.70, 21.70, 21.80, 21.80, 21.40, 21.60),
    ("PF00736", 20.80, 20.80, 21.40, 21.00, 20.50, 18.10),
    ("PF00749", 19.80, 19.80, 19.80, 19.80, 19.70, 19.20),
    ("PF00750", 22.30, 22.30, 22.30, 22.30, 22.20, 22.20),
    ("PF00752", 21.10, 21.10, 21.10, 21.10, 21.00, 21.00),
    ("PF00827", 21.70, 21.70, 21.90, 22.50, 21.60, 21.60),
    ("PF00828", 21.20, 21.20, 21.20, 21.20, 21.10, 21.10),
    ("PF00829", 21.10, 21.10, 21.10, 21.10, 20.80, 20.90),
    ("PF00831", 24.50, 24.50, 24.50, 24.60, 24.30, 24.20),
    ("PF00832", 21.60, 21.60, 21.80, 24.60, 20.60, 21.10),
    ("PF00833", 22.80, 22.80, 23.30, 24.70, 22.50, 22.70),
    ("PF00861", 27.80, 27.80, 27.90, 27.90, 27.70, 27.70),
    ("PF00867", 22.50, 22.50, 22.50, 22.60, 22.40, 22.40),
    ("PF00886", 21.20, 21.20, 21.40, 21.60, 21.10, 20.70),
    ("PF00889", 21.00, 21.00, 22.50, 21.00, 20.80, 20.70),
    ("PF00900", 25.00, 25.00, 25.00, 25.50, 24.50, 24.90),
    ("PF00935", 25.00, 25.00, 26.30, 28.60, 23.70, 22.00),
    ("PF00958", 21.10, 21.10, 21.10, 21.40, 20.90, 20.70),
    ("PF01000", 21.30, 21.30, 21.40, 21.70, 21.10, 20.80),
    ("PF01015", 25.00, 25.00, 27.20, 27.10, 22.10, 18.80),
    ("PF01016", 20.50, 20.50, 20.80, 21.10, 20.00, 20.10),
    ("PF01018", 21.50, 21.50, 21.50, 21.70, 20.70, 21.30),
    ("PF01090", 24.20, 24.20, 24.50, 25.30, 24.10, 23.70),
    ("PF01092", 25.00, 25.00, 25.20, 25.20, 24.10, 24.60),
    ("PF01121", 20.80, 20.80, 20.80, 20.80, 20.70, 20.70),
    ("PF01157", 21.60, 21.60, 22.00, 23.90, 21.10, 21.50),
    ("PF01172", 24.40, 24.40, 25.50, 27.00, 20.00, 24.30),
    ("PF01191", 21.30, 21.30, 21.70, 22.10, 21.10, 21.10),
    ("PF01192", 20.60, 20.60, 20.80, 20.60, 20.50, 20.50),
    ("PF01193", 18.90, 18.90, 18.90, 18.90, 18.80, 18.80),
    ("PF01194", 24.70, 24.70, 24.70, 26.90, 24.40, 24.60),
    ("PF01195", 20.70, 20.70, 21.70, 20.70, 19.70, 20.60),
    ("PF01196", 20.20, 20.20, 20.50, 20.50, 20.10, 20.00),
    ("PF01198", 25.00, 25.00, 26.10, 25.60, 20.30, 20.20),
    ("PF01200", 25.00, 25.00, 25.70, 25.70, 20.80, 19.70),
    ("PF01201", 21.30, 21.30, 21.60, 21.80, 20.80, 21.20),
    ("PF01245", 21.40, 21.40, 22.80, 22.30, 21.10, 21.00),
    ("PF01246", 20.80, 20.80, 20.80, 20.90, 20.50, 20.30),
    ("PF01250", 21.00, 21.00, 21.10, 21.00, 20.90, 20.40),
    ("PF01269", 19.90, 19.90, 19.90, 19.90, 19.80, 19.70),
    ("PF01280", 25.00, 25.00, 29.00, 29.00, 19.40, 19.00),
    ("PF01281", 20.70, 20.70, 20.70, 20.70, 20.50, 20.60),
    ("PF01282", 25.00, 25.00, 25.30, 25.00, 24.30, 22.20),
    ("PF01287", 21.50, 21.50, 21.60, 21.50, 21.40, 21.20),
    ("PF01351", 20.60, 20.60, 21.20, 21.00, 19.90, 20.40),
    ("PF01409", 19.80, 19.80, 19.80, 19.80, 19.70, 19.70),
    ("PF01509", 25.60, 25.60, 25.80, 25.60, 25.30, 25.50),
    ("PF01632", 22.20, 22.20, 22.30, 22.20, 22.00, 22.00),
    ("PF01649", 20.60, 20.60, 21.40, 21.40, 19.40, 18.80),
    ("PF01655", 25.00, 25.00, 26.20, 25.80, 24.60, 24.40),
    ("PF01667", 24.50, 24.50, 24.50, 25.30, 24.40, 24.40),
    ("PF01668", 20.20, 20.20, 23.20, 25.90, 19.70, 18.30),
    ("PF01725", 19.60, 19.60, 19.90, 19.70, 19.40, 19.20),
    ("PF01746", 21.50, 21.50, 22.40, 21.50, 21.30, 21.40),
    ("PF01765", 22.80, 22.80, 23.00, 25.70, 21.70, 22.70),
    ("PF01780", 21.90, 21.90, 21.90, 22.10, 21.80, 21.80),
    ("PF01795", 19.80, 19.80, 19.80, 19.80, 19.70, 19.70),
    ("PF01798", 25.00, 25.00, 27.70, 26.40, 23.90, 22.90),
    ("PF01849", 21.30, 21.30, 21.40, 21.40, 20.50, 20.90),
    ("PF01864", 20.60, 20.60, 20.60, 20.60, 20.50, 20.50),
    ("PF01866", 28.70, 28.70, 29.50, 29.10, 27.90, 28.10),
    ("PF01868", 21.00, 21.00, 21.00, 21.10, 20.70, 20.90),
    ("PF01912", 25.00, 25.00, 26.20, 26.10, 24.60, 24.50),
    ("PF01922", 21.70, 21.70, 21.70, 21.90, 21.60, 21.60),
    ("PF01981", 21.10, 21.10, 21.90, 21.20, 20.80, 19.70),
    ("PF01982", 25.00, 25.00, 66.80, 66.10, 22.80, 20.10),
    ("PF01984", 26.00, 26.00, 26.60, 29.70, 25.60, 25.90),
    ("PF02005", 19.60, 19.60, 19.60, 19.60, 19.50, 19.50),
    ("PF02033", 25.00, 25.00, 26.10, 25.40, 24.90, 23.70),
    ("PF02130", 25.00, 25.00, 27.50, 26.30, 23.70, 24.80),
    ("PF02367", 20.50, 20.50, 20.50, 20.50, 20.40, 20.40),
    ("PF02912", 21.00, 21.00, 21.10, 21.00, 20.90, 20.80),
    ("PF02978", 20.10, 20.10, 20.10, 20.10, 19.40, 19.70),
    ("PF03439", 20.20, 20.10, 20.20, 20.10, 20.00, 20.00),
    ("PF03484", 24.10, 24.10, 24.10, 24.10, 23.20, 24.00),
    ("PF03719", 20.10, 20.10, 20.40, 20.10, 20.00, 19.90),
    ("PF03764", 20.70, 20.70, 20.70, 20.70, 20.60, 20.60),
    ("PF03874", 21.60, 21.60, 21.90, 22.40, 21.40, 20.70),
    ("PF03876", 20.90, 20.90, 20.90, 21.00, 20.50, 20.70),
    ("PF03946", 19.60, 19.60, 19.60, 20.10, 18.90, 18.30),
    ("PF03947", 21.50, 21.50, 21.70, 21.90, 21.10, 21.40),
    ("PF03948", 21.00, 21.00, 21.00, 21.00, 20.90, 20.80),
    ("PF03950", 21.00, 21.00, 23.00, 21.50, 20.00, 20.60),
    ("PF04010", 24.00, 24.00, 24.00, 35.20, 23.80, 23.90),
    ("PF04019", 25.00, 25.00, 52.30, 51.60, 22.80, 18.60),
    ("PF04127", 20.30, 20.30, 20.30, 20.30, 20.20, 20.20),
    ("PF04560", 23.00, 23.00, 23.00, 23.00, 22.90, 22.90),
    ("PF04561", 21.30, 21.30, 21.40, 21.30, 21.20, 21.20),
    ("PF04563", 20.70, 20.70, 20.70, 20.70, 20.60, 20.60),
    ("PF04565", 21.00, 10.30, 21.10, 10.40, 20.90, 10.10),
    ("PF04566", 21.60, 21.60, 22.30, 21.60, 21.50, 21.00),
    ("PF04567", 20.40, 18.00, 20.40, 19.00, 20.30, 17.90),
    ("PF04919", 22.20, 22.20, 22.20, 22.30, 22.10, 22.00),
    ("PF04983", 21.20, 21.20, 21.20, 21.20, 21.10, 21.10),
    ("PF04997", 20.30, 20.30, 20.30, 20.30, 20.20, 20.20),
    ("PF04998", 20.70, 20.70, 20.80, 20.70, 20.60, 20.60),
    ("PF05000", 24.80, 24.80, 24.80, 24.90, 24.70, 24.70),
    ("PF05221", 25.00, 25.00, 25.20, 27.90, 24.40, 24.20),
    ("PF05491", 24.70, 24.70, 24.70, 25.80, 24.60, 24.60),
    ("PF05670", 21.70, 21.70, 21.70, 21.70, 21.60, 21.60),
    ("PF05697", 21.30, 21.30, 21.50, 22.20, 21.20, 21.20),
    ("PF05746", 22.30, 22.30, 22.30, 22.30, 22.20, 22.20),
    ("PF06026", 26.00, 26.00, 26.20, 28.80, 25.70, 25.90),
    ("PF06071", 20.10, 20.10, 20.70, 20.50, 19.70, 19.90),
    ("PF06418", 22.30, 22.30, 24.40, 23.50, 21.80, 21.10),
    ("PF06421", 22.00, 22.00, 23.00, 23.70, 21.70, 21.40),
    ("PF07541", 21.70, 21.70, 24.20, 23.60, 21.30, 20.60),
    ("PF08068", 20.90, 20.90, 20.90, 20.90, 20.40, 20.60),
    ("PF08069", 25.00, 25.00, 27.60, 26.50, 22.80, 21.20),
    ("PF08071", 20.40, 20.40, 20.60, 20.60, 20.30, 20.20),
    ("PF08459", 21.30, 21.30, 22.80, 24.40, 20.50, 19.40),
    ("PF08529", 20.80, 20.80, 20.90, 20.80, 20.60, 20.00),
    ("PF09173", 22.00, 22.00, 23.10, 23.40, 21.90, 20.40),
    ("PF09249", 21.90, 21.90, 21.90, 22.10, 21.60, 21.80),
    ("PF09377", 21.20, 21.20, 22.80, 21.20, 20.90, 20.00),
    ("PF10385", 21.50, 21.50, 21.50, 21.50, 21.40, 21.40),
    ("PF11987", 20.20, 20.20, 21.20, 20.30, 19.20, 20.00),
    ("PF12344", 21.20, 21.20, 21.30, 26.80, 20.90, 18.50),
    ("PF13184", 27.00, 27.00, 27.00, 27.10, 26.90, 26.70),
    ("PF13603", 25.00, 25.00, 25.00, 25.00, 24.90, 24.90),
    ("PF13656", 27.00, 27.00, 27.00, 28.00, 26.90, 26.80),
    ("PF13685", 25.00, 25.00, 25.00, 25.00, 24.90, 24.90),
    ("TIGR00019", 423.25, 423.25, 423.25, 423.25, 310.40, 310.40),
    ("TIGR00057", 123.20, 123.20, 123.20, 123.20, 75.45, 75.45),
    ("TIGR00064", 260.70, 260.70, 260.70, 260.70, 246.30, 246.30),
    ("TIGR00084", 116.45, 116.45, 116.45, 116.45, 81.50, 81.50),
    ("TIGR00134", 319.55, 319.55, 319.55, 319.55, 223.40, 223.40),
    ("TIGR00250", 43.25, 43.25, 43.25, 43.25, 38.45, 38.45),
    ("TIGR00270", 60.35, 60.35, 60.35, 60.35, 46.50, 46.50),
    ("TIGR00289", 249.50, 249.50, 249.50, 249.50, 126.35, 126.35),
    ("TIGR00329", 207.80, 207.80, 207.80, 207.80, 124.95, 124.95),
    ("TIGR00336", 106.80, 106.80, 106.80, 106.80, 69.65, 69.65),
    ("TIGR00344", 457.05, 457.05, 457.05, 457.05, 420.00, 420.00),
    ("TIGR00389", 243.30, 243.30, 243.30, 243.30, 190.90, 190.90),
    ("TIGR00392", 621.40, 621.40, 621.40, 621.40, 560.00, 560.00),
    ("TIGR00398", 336.35, 336.35, 336.35, 336.35, 216.40, 216.40),
    ("TIGR00408", 437.00, 437.00, 437.00, 437.00, 251.35, 251.35),
    ("TIGR00419", 130.60, 130.60, 130.60, 130.60, 113.50, 113.50),
    ("TIGR00422", 612.10, 612.10, 612.10, 612.10, 581.35, 581.35),
    ("TIGR00425", 238.15, 238.15, 238.15, 238.15, 169.60, 169.60),
    ("TIGR00432", 538.45, 538.45, 538.45, 538.45, 347.20, 347.20),
    ("TIGR00442", 286.75, 286.75, 286.75, 286.75, 246.90, 246.90),
    ("TIGR00459", 373.85, 373.85, 373.85, 373.85, 317.50, 317.50),
    ("TIGR00460", 201.50, 201.50, 201.50, 201.50, 178.75, 178.75),
    ("TIGR00468", 237.45, 237.45, 237.45, 237.45, 190.65, 190.65),
    ("TIGR00522", 114.30, 114.30, 114.30, 114.30, 113.75, 113.75),
    ("TIGR00549", 163.05, 163.05, 163.05, 163.05, 139.40, 139.40),
    ("TIGR00615", 162.55, 162.55, 162.55, 162.55, 113.30, 113.30),
    ("TIGR00670", 236.95, 236.95, 236.95, 236.95, 186.45, 186.45),
    ("TIGR00755", 196.90, 196.90, 196.90, 196.90, 168.60, 168.60),
    ("TIGR00810", 30.85, 30.85, 30.85, 30.85, 27.80, 27.80),
    ("TIGR00855", 84.40, 84.40, 84.40, 84.40, 55.00, 55.00),
    ("TIGR00922", 135.70, 135.70, 135.70, 135.70, 125.85, 125.85),
    ("TIGR00967", 253.60, 253.60, 253.60, 253.60, 233.30, 233.30),
    ("TIGR01018", 82.25, 82.25, 82.25, 82.25, 78.10, 78.10),
    ("TIGR01046", 96.25, 96.25, 96.25, 96.25, 81.10, 81.10),
    ("TIGR01079", 53.70, 53.70, 53.70, 53.70, 41.10, 41.10),
    ("TIGR01080", 47.65, 47.65, 47.65, 47.65, 37.55, 37.55),
    ("TIGR01213", 239.55, 239.55, 239.55, 239.55, 81.20, 81.20),
    ("TIGR02075", 243.90, 243.90, 243.90, 243.90, 124.70, 124.70),
    ("TIGR02076", 158.05, 158.05, 158.05, 158.05, 114.50, 114.50),
    ("TIGR02153", 324.00, 324.00, 324.00, 324.00, 258.35, 258.35),
    ("TIGR02338", 73.00, 73.00, 73.00, 73.00, 49.65, 49.65),
    ("TIGR02389", 420.65, 420.65, 420.65, 420.65, 310.25, 310.25),
    ("TIGR02432", 93.60, 93.60, 93.60, 93.60, 85.80, 85.80),
    ("TIGR03263", 160.45, 160.45, 160.45, 160.45, 132.60, 132.60),
    ("TIGR03594", 306.70, 306.70, 306.70, 306.70, 230.20, 230.20),
    ("TIGR03665", 114.20, 114.20, 114.20, 114.20, 98.80, 98.80),
    ("TIGR03677", 134.60, 134.60, 134.60, 134.60, 134.35, 134.35),
    ("TIGR03679", 197.30, 197.30, 197.30, 197.30, 193.45, 193.45),
    ("TIGR03683", 744.70, 744.70, 744.70, 744.70, 741.70, 741.70),
    ("TIGR03685", 100.00, 100.00, 100.00, 100.00, 99.85, 99.85),
    ("TIGR03723", 296.10, 296.10, 296.10, 296.10, 287.85, 287.85),
    ("TIGR03724", 64.40, 64.40, 64.40, 64.40, 61.20, 61.20),
];

/// Per-model HMMER bit-score thresholds (`GA`, `TC`, `NC`) for CheckM1 `vetHit`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ModelCutoffs {
    pub is_tigrfam: bool,
    pub ga: Option<(f64, f64)>,
    pub tc: Option<(f64, f64)>,
    pub nc: Option<(f64, f64)>,
}

impl ModelCutoffs {
    /// Returns the CheckM1 `vetHit` `(seq_min, dom_min)` threshold pair:
    /// `NC` for TIGRFAM models, and `GA -> TC -> NC` preference order for Pfam models.
    pub fn checkm1_pair(&self) -> Option<(f64, f64)> {
        if self.is_tigrfam {
            self.nc.or(self.ga).or(self.tc)
        } else {
            self.ga.or(self.tc).or(self.nc)
        }
    }
}

/// Looks up embedded CheckM1 207-marker bit-score cutoffs for a normalized or raw accession.
pub fn checkm1_model_cutoffs(raw_acc: &str) -> Option<ModelCutoffs> {
    let norm = normalize_marker_name(raw_acc);
    let idx = CHECKM1_MODEL_CUTOFFS
        .binary_search_by(|entry| entry.0.cmp(norm.as_str()))
        .ok()?;
    let (acc, ga_s, ga_d, tc_s, tc_d, nc_s, nc_d) = CHECKM1_MODEL_CUTOFFS[idx];
    Some(ModelCutoffs {
        is_tigrfam: acc.starts_with("TIGR"),
        ga: Some((ga_s as f64, ga_d as f64)),
        tc: Some((tc_s as f64, tc_d as f64)),
        nc: Some((nc_s as f64, nc_d as f64)),
    })
}

/// Single-copy marker hit attached to a contig, with optional HMMER/DIAMOND metadata
/// for strain heterogeneity estimation.
#[derive(Debug, Clone, Copy)]
pub struct MarkerHit {
    pub marker_id: u16,
    /// HMMER bit-score (0.0 when unavailable).
    pub bitscore: f32,
    /// DIAMOND percent identity (0.0 when unavailable).
    pub pident: f32,
}

/// Static Pfam accession -> clan ID mapping for the embedded CheckM1 207 marker set,
/// sorted by Pfam accession for binary search (from CheckM1 `Pfam-A.hmm.dat`).
static CHECKM1_PFAM_CLANS: &[(&str, &str)] = &[
    ("PF00164", "CL0021"),
    ("PF00181", "CL0021"),
    ("PF00276", "CL0221"),
    ("PF00333", "CL0196"),
    ("PF00366", "CL0021"),
    ("PF00398", "CL0063"),
    ("PF00411", "CL0267"),
    ("PF00416", "CL0303"),
    ("PF00562", "CL0410"),
    ("PF00679", "CL0437"),
    ("PF00687", "CL0480"),
    ("PF00749", "CL0039"),
    ("PF00750", "CL0039"),
    ("PF00752", "CL0280"),
    ("PF00831", "CL0346"),
    ("PF00861", "CL0267"),
    ("PF00867", "CL0464"),
    ("PF01121", "CL0023"),
    ("PF01157", "CL0107"),
    ("PF01193", "CL0509"),
    ("PF01246", "CL0175"),
    ("PF01269", "CL0063"),
    ("PF01287", "CL0021"),
    ("PF01351", "CL0219"),
    ("PF01409", "CL0040"),
    ("PF01667", "CL0167"),
    ("PF01746", "CL0098"),
    ("PF01780", "CL0167"),
    ("PF01795", "CL0063"),
    ("PF01864", "CL0234"),
    ("PF01981", "CL0305"),
    ("PF02005", "CL0063"),
    ("PF02367", "CL0023"),
    ("PF02912", "CL0298"),
    ("PF03439", "CL0439"),
    ("PF03719", "CL0329"),
    ("PF03764", "CL0329"),
    ("PF03874", "CL0426"),
    ("PF03876", "CL0319"),
    ("PF03947", "CL0107"),
    ("PF04127", "CL0063"),
    ("PF04919", "CL0198"),
    ("PF05221", "CL0325"),
    ("PF05746", "CL0258"),
    ("PF06026", "CL0246"),
    ("PF06071", "CL0072"),
    ("PF06418", "CL0023"),
    ("PF08459", "CL0189"),
    ("PF09377", "CL0437"),
    ("PF13184", "CL0007"),
    ("PF13603", "CL0039"),
    ("PF13656", "CL0509"),
    ("PF13685", "CL0224"),
];

/// Looks up the Pfam clan ID for a normalized marker accession (e.g. `"PF00181" -> Some("CL0021")`).
pub fn checkm1_pfam_clan(norm_acc: &str) -> Option<&'static str> {
    CHECKM1_PFAM_CLANS
        .binary_search_by_key(&norm_acc, |&(acc, _)| acc)
        .ok()
        .map(|idx| CHECKM1_PFAM_CLANS[idx].1)
}

/// Weighted domain marker model supporting CheckM1 collocated sets and flat profiles.
#[derive(Debug, Clone)]
pub struct MarkerModel {
    pub marker_to_id: HashMap<String, u16>,
    pub num_markers: usize,
    pub domain_names: Vec<String>,
    /// Per-domain marker percentage weights summing to 100.0 per domain.
    pub domain_weights: Vec<Vec<f64>>,
    /// Optional per-marker HMM bit-score cutoffs indexed by `marker_id`.
    pub marker_cutoffs: Vec<Option<ModelCutoffs>>,
    /// Optional Pfam clan ID indexed by `marker_id`.
    pub marker_clans: Vec<Option<&'static str>>,
    pub bacteria_idx: Option<usize>,
    pub archaea_idx: Option<usize>,
    pub model_label: String,
}

/// Marker scoring summary for one MAG across domains.
#[derive(Debug, Clone)]
pub struct MarkerScore {
    pub best_domain: String,
    pub completeness: f64,
    pub contamination: f64,
    pub strain_heterogeneity: f64,
    pub q5: f64,
    pub bacteria_completeness: f64,
    pub archaea_completeness: f64,
    #[allow(dead_code)]
    pub unique_markers: u16,
    #[allow(dead_code)]
    pub total_markers: u16,
    pub duplicated_markers: u16,
}

impl Default for MarkerScore {
    fn default() -> Self {
        Self {
            best_domain: "Unknown".to_string(),
            completeness: 0.0,
            contamination: 0.0,
            strain_heterogeneity: 0.0,
            q5: 0.0,
            bacteria_completeness: 0.0,
            archaea_completeness: 0.0,
            unique_markers: 0,
            total_markers: 0,
            duplicated_markers: 0,
        }
    }
}

impl MarkerModel {
    /// Builds the embedded CheckM1 207-marker Bacteria/Archaea collocated model.
    pub fn embedded_checkm1() -> Self {
        let sets = parse_marker_sets_json(EMBEDDED_CHECKM1_MARKER_SETS_JSON)
            .expect("embedded CheckM1 marker sets JSON must be valid");
        Self::from_marker_sets(&sets, "CheckM1-207 Collocated (checkm-rs)")
    }

    /// Builds a marker model from `domain -> Vec<collocated_set>`.
    /// Each collocated set contributes `100.0 / n_sets` divided equally across its members.
    pub fn from_marker_sets(
        sets_by_domain: &BTreeMap<String, Vec<Vec<String>>>,
        label: &str,
    ) -> Self {
        let mut marker_to_id: HashMap<String, u16> = HashMap::new();
        let mut all_markers: Vec<String> = Vec::new();
        for sets in sets_by_domain.values() {
            for set in sets {
                for raw_m in set {
                    let m = normalize_marker_name(raw_m);
                    if !marker_to_id.contains_key(&m) {
                        let id = all_markers.len() as u16;
                        marker_to_id.insert(m.clone(), id);
                        all_markers.push(m);
                    }
                }
            }
        }

        let num_markers = all_markers.len();
        let marker_cutoffs: Vec<Option<ModelCutoffs>> = all_markers
            .iter()
            .map(|m| checkm1_model_cutoffs(m))
            .collect();
        let marker_clans: Vec<Option<&'static str>> = all_markers
            .iter()
            .map(|m| checkm1_pfam_clan(m))
            .collect();
        let mut domain_names = Vec::with_capacity(sets_by_domain.len());
        let mut domain_weights = Vec::with_capacity(sets_by_domain.len());
        let mut bacteria_idx = None;
        let mut archaea_idx = None;

        for (dom, sets) in sets_by_domain {
            let low = dom.to_ascii_lowercase();
            if low == "bacteria" || low == "bac120" || low.starts_with("bac") {
                bacteria_idx = Some(domain_names.len());
            } else if low == "archaea" || low == "ar53" || low.starts_with("arc") {
                archaea_idx = Some(domain_names.len());
            }
            domain_names.push(dom.clone());
            let mut weights = vec![0.0f64; num_markers];
            let n_sets = sets.len().max(1) as f64;
            for set in sets {
                let w = 100.0 / (n_sets * set.len().max(1) as f64);
                for raw_m in set {
                    let m = normalize_marker_name(raw_m);
                    if let Some(&id) = marker_to_id.get(&m) {
                        weights[id as usize] += w;
                    }
                }
            }
            domain_weights.push(weights);
        }

        Self {
            marker_to_id,
            num_markers,
            domain_names,
            domain_weights,
            marker_cutoffs,
            marker_clans,
            bacteria_idx,
            archaea_idx,
            model_label: label.to_string(),
        }
    }

    /// Returns the Pfam clan ID for `marker_id`, if it belongs to a known Pfam clan.
    pub fn pfam_clan(&self, marker_id: u16) -> Option<&'static str> {
        self.marker_clans.get(marker_id as usize).copied().flatten()
    }

    /// Resolves a raw marker accession (handling `.hmm`/`.HMM` and Pfam `.version` suffixes).
    pub fn lookup_marker(&self, raw: &str) -> Option<u16> {
        if let Some(&id) = self.marker_to_id.get(raw) {
            return Some(id);
        }
        let norm = normalize_marker_name(raw);
        self.marker_to_id.get(&norm).copied()
    }

    /// Evaluates whether a HMMER hit passes CheckM1 `vetHit` thresholds (pseudogene alignment
    /// coverage `>= 0.3` when domain coordinates are present, plus per-model `NC` for TIGRFAM or
    /// `GA`/`TC`/`NC` for Pfam). Falls back to `evalue <= max_evalue && full_score >= min_score`
    /// when `use_model_cutoffs` is false or when the marker lacks embedded cutoffs.
    pub fn vet_hmmer_hit(
        &self,
        marker_id: u16,
        evalue: f64,
        full_score: f64,
        dom_score: f64,
        ali_cov: Option<f64>,
        use_model_cutoffs: bool,
        max_evalue: f64,
        min_score: f64,
    ) -> bool {
        if use_model_cutoffs {
            if let Some(cov) = ali_cov {
                if cov < 0.3 {
                    return false;
                }
            }
            if let Some(cut) = self
                .marker_cutoffs
                .get(marker_id as usize)
                .and_then(|c| c.as_ref())
            {
                if let Some((seq_min, dom_min)) = cut.checkm1_pair() {
                    return full_score >= seq_min && dom_score >= dom_min;
                }
            }
        }
        evalue <= max_evalue && full_score >= min_score
    }

    /// Scores a bin from its marker hits (and optional per-hit contig GC fraction in `[0, 1]`, or `< 0` if unknown).
    pub fn score_hits(&self, hits: &[(MarkerHit, f32)]) -> MarkerScore {
        if self.domain_weights.is_empty() || hits.is_empty() {
            return MarkerScore::default();
        }

        let mut counts = vec![0u16; self.num_markers];
        let mut touched: Vec<u16> = Vec::new();
        for &(hit, _) in hits {
            let idx = hit.marker_id as usize;
            if idx < self.num_markers {
                if counts[idx] == 0 {
                    touched.push(hit.marker_id);
                }
                counts[idx] = counts[idx].saturating_add(1);
            }
        }

        let mut best_dom: usize = self.bacteria_idx.unwrap_or(0);
        let mut best_comp = -1.0f64;
        let mut best_cont = 0.0f64;
        let mut best_uniq: u16 = 0;
        let mut best_tot: u16 = 0;
        let mut best_dup: u16 = 0;
        let mut bac_comp = 0.0f64;
        let mut arc_comp = 0.0f64;

        for (d_idx, wmap) in self.domain_weights.iter().enumerate() {
            let mut comp = 0.0f64;
            let mut cont = 0.0f64;
            let mut uniq: u16 = 0;
            let mut tot: u16 = 0;
            let mut dup: u16 = 0;

            for &mid in &touched {
                let w = wmap[mid as usize];
                if w > 0.0 {
                    let c = counts[mid as usize];
                    comp += w;
                    uniq = uniq.saturating_add(1);
                    tot = tot.saturating_add(c);
                    if c > 1 {
                        dup = dup.saturating_add(1);
                        cont += w * ((c - 1) as f64);
                    }
                }
            }

            if self.bacteria_idx == Some(d_idx) {
                bac_comp = comp;
            }
            if self.archaea_idx == Some(d_idx) {
                arc_comp = comp;
            }

            let is_bacteria = self.bacteria_idx == Some(d_idx);
            // Select domain by highest completeness; tie-break within 0.5% to Bacteria.
            if comp > best_comp + 0.5 || ((comp - best_comp).abs() <= 0.5 && is_bacteria) {
                best_dom = d_idx;
                best_comp = comp;
                best_cont = cont;
                best_uniq = uniq;
                best_tot = tot;
                best_dup = dup;
            }
        }

        if best_comp <= 0.0 {
            return MarkerScore::default();
        }

        // Estimate strain heterogeneity across duplicated markers in the winning domain.
        let strain_het = if best_dup > 0 {
            let wmap = &self.domain_weights[best_dom];
            let mut by_marker: HashMap<u16, Vec<(MarkerHit, f32)>> = HashMap::new();
            for &(hit, gc) in hits {
                let mid = hit.marker_id;
                if (mid as usize) < self.num_markers
                    && wmap[mid as usize] > 0.0
                    && counts[mid as usize] > 1
                {
                    by_marker.entry(mid).or_default().push((hit, gc));
                }
            }
            let mut total_pairs = 0u64;
            let mut strain_pairs = 0u64;
            for list in by_marker.values() {
                for i in 0..list.len() {
                    for j in (i + 1)..list.len() {
                        total_pairs += 1;
                        let (ha, gca) = list[i];
                        let (hb, gcb) = list[j];
                        let is_strain = if ha.pident > 0.0 && hb.pident > 0.0 {
                            ha.pident.min(hb.pident) >= 90.0 && (ha.pident - hb.pident).abs() <= 10.0
                        } else if ha.bitscore > 0.0 && hb.bitscore > 0.0 {
                            let max_s = ha.bitscore.max(hb.bitscore);
                            let score_close = (ha.bitscore - hb.bitscore).abs() / max_s <= 0.05;
                            let gc_ok = gca < 0.0 || gcb < 0.0 || (gca - gcb).abs() <= 0.03;
                            score_close && gc_ok
                        } else if gca >= 0.0 && gcb >= 0.0 {
                            (gca - gcb).abs() <= 0.02
                        } else {
                            false
                        };
                        if is_strain {
                            strain_pairs += 1;
                        }
                    }
                }
            }
            if total_pairs > 0 {
                100.0 * (strain_pairs as f64) / (total_pairs as f64)
            } else {
                0.0
            }
        } else {
            0.0
        };

        let raw_dom = &self.domain_names[best_dom];
        let canonical_dom = if self.bacteria_idx == Some(best_dom) {
            "Bacteria".to_string()
        } else if self.archaea_idx == Some(best_dom) {
            "Archaea".to_string()
        } else {
            raw_dom.clone()
        };

        MarkerScore {
            best_domain: canonical_dom,
            completeness: best_comp,
            contamination: best_cont,
            strain_heterogeneity: strain_het,
            q5: best_comp - 5.0 * best_cont,
            bacteria_completeness: bac_comp,
            archaea_completeness: arc_comp,
            unique_markers: best_uniq,
            total_markers: best_tot,
            duplicated_markers: best_dup,
        }
    }
}

/// Normalizes marker accessions by stripping `.hmm`/`.HMM` and Pfam `.version` suffixes.
pub fn normalize_marker_name(raw: &str) -> String {
    let trimmed = raw.trim();
    let stripped = trimmed
        .strip_suffix(".HMM")
        .or_else(|| trimmed.strip_suffix(".hmm"))
        .unwrap_or(trimmed);
    if stripped.starts_with("PF") {
        if let Some(dot) = stripped.find('.') {
            return stripped[..dot].to_owned();
        }
    }
    stripped.to_owned()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_embedded_checkm1_counts() {
        let model = MarkerModel::embedded_checkm1();
        assert_eq!(model.num_markers, 207);
        assert_eq!(CHECKM1_MODEL_CUTOFFS.len(), 207);
        assert!(
            model.marker_cutoffs.iter().all(|c| c.is_some()),
            "all 207 CheckM1 markers must have embedded GA/TC/NC cutoffs"
        );
        assert!(model.bacteria_idx.is_some());
        assert!(model.archaea_idx.is_some());
        let bac_sum: f64 = model.domain_weights[model.bacteria_idx.unwrap()].iter().sum();
        let arc_sum: f64 = model.domain_weights[model.archaea_idx.unwrap()].iter().sum();
        assert!((bac_sum - 100.0).abs() < 1e-6);
        assert!((arc_sum - 100.0).abs() < 1e-6);
    }

    #[test]
    fn test_collocated_scoring_and_strain_heterogeneity() {
        let mut sets = BTreeMap::new();
        sets.insert(
            "Bacteria".to_string(),
            vec![
                vec!["PF00181.18".to_string(), "M2".to_string()],
                vec!["M3".to_string()],
            ],
        );
        sets.insert("Archaea".to_string(), vec![vec!["M4.hmm".to_string()]]);
        let model = MarkerModel::from_marker_sets(&sets, "test");

        let m1 = model.lookup_marker("PF00181.18").unwrap();
        let m2 = model.lookup_marker("M2").unwrap();
        let m3 = model.lookup_marker("M3").unwrap();
        let m4 = model.lookup_marker("M4").unwrap();

        // Duplicated M1 with near-identical HMMER bitscores -> 100% strain heterogeneity.
        let hits = vec![
            (MarkerHit { marker_id: m1, bitscore: 125.0, pident: 0.0 }, 0.50),
            (MarkerHit { marker_id: m1, bitscore: 123.5, pident: 0.0 }, 0.51),
            (MarkerHit { marker_id: m2, bitscore: 90.0, pident: 0.0 }, 0.50),
            (MarkerHit { marker_id: m3, bitscore: 150.0, pident: 0.0 }, 0.50),
        ];
        let sc = model.score_hits(&hits);
        assert_eq!(sc.best_domain, "Bacteria");
        assert!((sc.completeness - 100.0).abs() < 1e-6);
        assert!((sc.contamination - 25.0).abs() < 1e-6);
        assert!((sc.q5 - (-25.0)).abs() < 1e-6);
        assert!((sc.strain_heterogeneity - 100.0).abs() < 1e-6);

        // Single archaeal marker -> Archaea 100%, 0% contamination.
        let arc_hits = vec![(MarkerHit { marker_id: m4, bitscore: 100.0, pident: 0.0 }, 0.31)];
        let sc_arc = model.score_hits(&arc_hits);
        assert_eq!(sc_arc.best_domain, "Archaea");
        assert!((sc_arc.completeness - 100.0).abs() < 1e-6);
        assert!((sc_arc.contamination - 0.0).abs() < 1e-6);
    }
}
