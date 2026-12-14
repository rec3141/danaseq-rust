//! Embedded universal Bacteria (`bac120`) vs Archaea (`ar53`) domain marker 6-mer signatures
//! derived from GTDB r232 reference alignments.

use crate::orf::aa_to_idx;
use crate::taxonomy::Domain;

/// Sorted base-20 encoded bacterial-specific 6-mer motifs (`bac120` frequency >= 65%, `ar53` <= 0.5%).
pub const BAC120_MOTIFS: &[u32] = &[
    914322, 938176, 1016925, 1192802, 2316313, 2659054, 2782752, 3952862,
    6419265, 6422845, 6720103, 6885932, 6938689, 6986684, 7082077, 7201522,
    7272909, 8560346, 8936009, 9565343, 9597443, 9647945, 10966175, 10996193,
    11893734, 11973665, 12179649, 12220794, 12433146, 12661034, 13161070, 13275882,
    13363711, 13640117, 14283786, 15148589, 16481648, 16523711, 16527073, 16561558,
    16584183, 16610005, 16755855, 16846482, 16909685, 16915332, 16930325, 16934902,
    16943043, 16960885, 17113484, 17126910, 17139716, 17148795, 17406584, 17409540,
    17414580, 17490345, 17544289, 17730320, 18240291, 18290228, 18589723, 18645785,
    18761496, 18769706, 18773797, 19118694, 19149129, 19242164, 21000692, 21357714,
    21581497, 21673254, 22454846, 23012865, 23522985, 23884102, 25914102, 26121794,
    26474070, 27113373, 27658694, 28229133, 28232013, 28233272, 29194139, 29262649,
    29315702, 29496867, 29634094, 29698109, 29734635, 30659717, 31305802, 34245700,
    34504194, 35599894, 35782400, 36717665, 37443805, 38537049, 38920282, 38925027,
    39006108, 39169455, 39274176, 40162175, 40218187, 40237427, 40298175, 40806919,
    41066717, 41506165, 42618019, 42838397, 43594108, 44368869, 44902586, 45001785,
    45163772, 45262103, 45718914, 45790294, 45980472, 46921045, 46999965, 47097033,
    47459747, 48006093, 48042300, 48396449, 48681184, 48762188, 48846855, 48918347,
    49253657, 50632054, 51193199, 52026176, 52115915, 52122176, 52693785, 53040114,
    53162742, 53252105, 54009189, 54016384, 54921100, 55277037, 55280331, 55317037,
    56445811, 56842186, 60294658, 61422295, 61582399, 61858502, 63561257, 63616042,
];

/// Sorted base-20 encoded archaeal-specific 6-mer motifs (`ar53` frequency >= 35%, `bac120` <= 0.5%).
pub const AR53_MOTIFS: &[u32] = &[
    1879049, 2041303, 2080154, 2293905, 2514513, 5229076, 6425263, 6909046,
    6928877, 7179430, 7217411, 7985389, 8393300, 8988724, 9939926, 10424260,
    10636009, 10773469, 11291737, 11566670, 11955876, 12379942, 12396719, 13481056,
    13920117, 15205937, 16040054, 16101387, 16206363, 16380917, 16385615, 16561482,
    16735085, 16762389, 16898945, 16994127, 17243687, 17259668, 17541787, 17572293,
    17955303, 18266197, 18494705, 18621862, 18777045, 19125494, 20107317, 21765540,
    22724906, 22962523, 24714380, 25901953, 26606008, 27563325, 27780700, 27980495,
    29497132, 29533872, 29701708, 29755208, 30351737, 30406609, 31074070, 31243497,
    31477456, 35818352, 37168152, 37603088, 38954048, 39220545, 39249529, 39253644,
    39275687, 39298013, 39331931, 39625159, 40611266, 40675663, 40916337, 41165943,
    41528044, 42618016, 43099425, 43649314, 43915308, 45443082, 45674327, 45709307,
    45742542, 46013489, 46556876, 46795529, 46843129, 46982186, 46987391, 47115020,
    47232951, 47499112, 47546965, 47795745, 48776812, 49493815, 49821147, 50072010,
    51895605, 51956874, 52227942, 52878100, 53180922, 53651905, 53701084, 54661191,
    55254846, 55538311, 55943052, 56571342, 57053550, 60826659, 60835389, 63462886,
];

/// Domain marker scan result across a genome proteome.
#[derive(Debug, Clone, Copy)]
pub struct DomainMarkerScore {
    pub bac_hits: u32,
    pub bac_total: u32,
    pub arc_hits: u32,
    pub arc_total: u32,
    pub bac_frac: f64,
    pub arc_frac: f64,
    /// Estimated marker presence percentage (`0.0..=100.0`) for the winning prokaryotic domain.
    pub msa_percent: f64,
    /// Domain inferred solely from embedded universal marker signatures.
    pub inferred_domain: Domain,
    /// Confidence margin `|bac_frac - arc_frac|` in `[0.0, 1.0]`.
    pub margin: f64,
}

/// Scans a proteome's amino-acid sequences for embedded GTDB r232 `bac120` and `ar53`
/// domain-diagnostic 6-mer signatures.
pub fn score_domain_markers<S: AsRef<[u8]>>(proteins: &[S]) -> DomainMarkerScore {
    const MOD_AA6: u32 = 64_000_000;
    let mut bac_seen = vec![false; BAC120_MOTIFS.len()];
    let mut arc_seen = vec![false; AR53_MOTIFS.len()];

    for prot in proteins {
        let mut code: u32 = 0;
        let mut valid: usize = 0;
        for &b in prot.as_ref() {
            if let Some(a) = aa_to_idx(b.to_ascii_uppercase()) {
                code = (code * 20 + a as u32) % MOD_AA6;
                valid += 1;
                if valid >= 6 {
                    if let Ok(idx) = BAC120_MOTIFS.binary_search(&code) {
                        bac_seen[idx] = true;
                    }
                    if let Ok(idx) = AR53_MOTIFS.binary_search(&code) {
                        arc_seen[idx] = true;
                    }
                }
            } else {
                code = 0;
                valid = 0;
            }
        }
    }

    let bac_hits = bac_seen.iter().filter(|&&x| x).count() as u32;
    let arc_hits = arc_seen.iter().filter(|&&x| x).count() as u32;
    let bac_total = BAC120_MOTIFS.len() as u32;
    let arc_total = AR53_MOTIFS.len() as u32;

    let bac_frac = bac_hits as f64 / bac_total.max(1) as f64;
    let arc_frac = arc_hits as f64 / arc_total.max(1) as f64;
    let margin = (bac_frac - arc_frac).abs();

    // Require clear dominance and minimum hit support to call Bacteria or Archaea.
    // Eukaryotic nuclear + mitochondrial proteomes show mixed/low fractional support for both.
    let (inferred_domain, msa_percent) = if bac_hits >= 5 && bac_frac >= arc_frac * 1.6 {
        // Typical complete bacterial genome hits ~85% of the 160 motifs.
        (Domain::Bacteria, ((bac_frac / 0.85) * 100.0).clamp(0.0, 100.0))
    } else if arc_hits >= 5 && arc_frac >= bac_frac * 1.6 {
        // Typical complete archaeal genome hits ~75% of the 120 motifs.
        (Domain::Archaea, ((arc_frac / 0.75) * 100.0).clamp(0.0, 100.0))
    } else if bac_hits >= 3 && bac_frac > arc_frac + 0.05 {
        (Domain::Bacteria, ((bac_frac / 0.85) * 100.0).clamp(0.0, 100.0))
    } else if arc_hits >= 3 && arc_frac > bac_frac + 0.05 {
        (Domain::Archaea, ((arc_frac / 0.75) * 100.0).clamp(0.0, 100.0))
    } else {
        (Domain::Unknown, (bac_frac.max(arc_frac) * 100.0).clamp(0.0, 100.0))
    };

    DomainMarkerScore {
        bac_hits,
        bac_total,
        arc_hits,
        arc_total,
        bac_frac,
        arc_frac,
        msa_percent,
        inferred_domain,
        margin,
    }
}
