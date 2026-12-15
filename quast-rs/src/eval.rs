//! QUAST and metaQUAST reference-based alignment evaluation and misassembly classification.

use crate::align::{AlignParams, AlignmentBlock, ContigAlignment};
use crate::index::RefIndex;
use crate::stats::{compute_nx_lx, RefFreeStats};

/// Classification of a breakpoint between two consecutive alignment blocks on a contig.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MisassemblyKind {
    Relocation,
    Inversion,
    Translocation,
    InterspeciesTranslocation,
    LocalMisassembly,
}

impl MisassemblyKind {
    pub fn as_str(&self) -> &'static str {
        match self {
            MisassemblyKind::Relocation => "relocation",
            MisassemblyKind::Inversion => "inversion",
            MisassemblyKind::Translocation => "translocation",
            MisassemblyKind::InterspeciesTranslocation => "interspecies_translocation",
            MisassemblyKind::LocalMisassembly => "local_misassembly",
        }
    }

    pub fn is_extensive(&self) -> bool {
        !matches!(self, MisassemblyKind::LocalMisassembly)
    }
}

/// Detailed breakpoint record written to `misassemblies.tsv`.
#[derive(Clone, Debug)]
pub struct MisassemblyEvent {
    pub assembly: String,
    pub contig: String,
    pub contig_len: usize,
    pub breakpoint_qpos: usize,
    pub kind: MisassemblyKind,
    pub ref1: String,
    pub r1_start: usize,
    pub r1_end: usize,
    pub strand1: char,
    pub ref2: String,
    pub r2_start: usize,
    pub r2_end: usize,
    pub strand2: char,
    pub ref_gap: i64,
    pub query_gap: i64,
    pub inconsistency: i64,
    pub species1: String,
    pub species2: String,
}

/// Per-species evaluation metrics for metaQUAST mode.
#[derive(Clone, Debug)]
pub struct SpeciesEvalStats {
    pub species_id: u32,
    pub species_name: String,
    pub ref_length: u64,
    pub covered_ref_bases: u64,
    pub genome_fraction: f64,
    pub total_aligned_length: u64,
    pub duplication_ratio: f64,
    pub largest_alignment: usize,
    pub na50: usize,
    pub la50: usize,
    pub nga50: usize,
    pub lga50: usize,
    pub extensive_misassemblies: usize,
    pub relocations: usize,
    pub inversions: usize,
    pub translocations: usize,
    pub interspecies_translocations: usize,
    pub local_misassemblies: usize,
    pub mismatches_per_100kbp: f64,
    pub indels_per_100kbp: f64,
}

/// Combined reference-based QUAST / metaQUAST evaluation metrics for one assembly.
#[derive(Clone, Debug)]
pub struct RefEvalStats {
    pub reference_length: u64,
    pub reference_gc_percent: f64,
    pub covered_ref_bases: u64,
    pub genome_fraction: f64,
    pub total_aligned_length: u64,
    pub duplication_ratio: f64,
    pub largest_alignment: usize,
    pub ng50: usize,
    pub ng75: usize,
    pub lg50: usize,
    pub lg75: usize,
    pub na50: usize,
    pub na75: usize,
    pub na90: usize,
    pub la50: usize,
    pub la75: usize,
    pub la90: usize,
    pub nga50: usize,
    pub nga75: usize,
    pub lga50: usize,
    pub lga75: usize,
    pub extensive_misassemblies: usize,
    pub relocations: usize,
    pub inversions: usize,
    pub translocations: usize,
    pub interspecies_translocations: usize,
    pub misassembled_contigs: usize,
    pub misassembled_contigs_length: u64,
    pub local_misassemblies: usize,
    pub fully_unaligned_contigs: usize,
    pub partially_unaligned_contigs: usize,
    pub unaligned_length: u64,
    pub total_mismatches: u64,
    pub mismatches_per_100kbp: f64,
    pub total_indels: u64,
    pub short_indels: u64,
    pub long_indels: u64,
    pub indel_bases: u64,
    pub indels_per_100kbp: f64,
    pub avg_identity: f64,
    pub events: Vec<MisassemblyEvent>,
    pub per_species: Vec<SpeciesEvalStats>,
}

/// Evaluates all contig alignments for one assembly against the reference index.
pub fn evaluate_assembly(
    label: &str,
    ref_free: &RefFreeStats,
    alignments: &[ContigAlignment],
    index: &RefIndex,
    params: AlignParams,
) -> RefEvalStats {
    let n_refs = index.refs.len();
    let n_species = index.species.len();
    let is_meta = index.is_metaquast();

    let mut ref_intervals: Vec<Vec<(usize, usize)>> = vec![Vec::new(); n_refs];
    let mut all_aligned_blocks: Vec<usize> = Vec::new();
    let mut sp_aligned_blocks: Vec<Vec<usize>> = vec![Vec::new(); n_species];
    let mut sp_aligned_q_bases: Vec<u64> = vec![0; n_species];
    let mut sp_mismatches: Vec<f64> = vec![0.0; n_species];
    let mut sp_indels: Vec<f64> = vec![0.0; n_species];
    let mut sp_aln_bases: Vec<f64> = vec![0.0; n_species];
    let mut sp_reloc: Vec<usize> = vec![0; n_species];
    let mut sp_inv: Vec<usize> = vec![0; n_species];
    let mut sp_trans: Vec<usize> = vec![0; n_species];
    let mut sp_inter: Vec<usize> = vec![0; n_species];
    let mut sp_local: Vec<usize> = vec![0; n_species];

    let mut total_aligned_length: u64 = 0;
    let mut relocations: usize = 0;
    let mut inversions: usize = 0;
    let mut translocations: usize = 0;
    let mut interspecies_translocations: usize = 0;
    let mut local_misassemblies: usize = 0;
    let mut misassembled_contigs: usize = 0;
    let mut misassembled_contigs_length: u64 = 0;

    let mut fully_unaligned_contigs: usize = 0;
    let mut partially_unaligned_contigs: usize = 0;
    let mut unaligned_length: u64 = 0;
    let partial_unaligned_thr = ref_free.min_contig.min(500);

    let mut total_mismatches_f: f64 = 0.0;
    let mut total_short_indels_f: f64 = 0.0;
    let mut total_long_indels_f: f64 = 0.0;
    let mut total_indel_bases_f: f64 = 0.0;
    let mut total_aln_bases_f: f64 = 0.0;
    let mut weighted_id_sum: f64 = 0.0;

    let mut events: Vec<MisassemblyEvent> = Vec::new();

    for ca in alignments {
        if ca.blocks.is_empty() {
            fully_unaligned_contigs += 1;
            unaligned_length += ca.contig_len as u64;
            continue;
        }

        // Compute aligned query bases via interval union across selected blocks.
        let mut q_ivs: Vec<(usize, usize)> = ca.blocks.iter().map(|b| (b.q_start, b.q_end)).collect();
        let q_aligned = union_length(&mut q_ivs);
        total_aligned_length += q_aligned as u64;

        let unaligned_q = ca.contig_len.saturating_sub(q_aligned);
        if unaligned_q >= partial_unaligned_thr {
            partially_unaligned_contigs += 1;
            unaligned_length += unaligned_q as u64;
        }

        // Record covered reference intervals and error rates per block (scaling overlap).
        let mut prev_q_end = 0usize;
        let mut contig_sp_ivs: Vec<(usize, usize, usize)> = Vec::with_capacity(ca.blocks.len());
        for blk in &ca.blocks {
            ref_intervals[blk.ref_id as usize].push((blk.r_start, blk.r_end));
            let ov = prev_q_end.saturating_sub(blk.q_start);
            let q_len = blk.q_len().max(1);
            let keep_q = q_len.saturating_sub(ov);
            let scale = (keep_q as f64) / (q_len as f64);

            let sp = blk.species_id as usize;
            contig_sp_ivs.push((sp, blk.q_start, blk.q_end));

            let mm = (blk.mismatches as f64) * scale;
            let si = (blk.short_indels as f64) * scale;
            let li = (blk.long_indels as f64) * scale;
            let ib = (blk.indel_bases as f64) * scale;
            let ab = (blk.aligned_bases() as f64) * scale;

            total_mismatches_f += mm;
            total_short_indels_f += si;
            total_long_indels_f += li;
            total_indel_bases_f += ib;
            total_aln_bases_f += ab;
            weighted_id_sum += blk.identity * ab;

            sp_mismatches[sp] += mm;
            sp_indels[sp] += si + li;
            sp_aln_bases[sp] += ab;

            if blk.q_end > prev_q_end {
                prev_q_end = blk.q_end;
            }
        }
        // Compute exact per-species aligned query bases via interval union per contig.
        contig_sp_ivs.sort_unstable_by_key(|x| x.0);
        let mut gi = 0usize;
        while gi < contig_sp_ivs.len() {
            let sp = contig_sp_ivs[gi].0;
            let mut gj = gi + 1;
            while gj < contig_sp_ivs.len() && contig_sp_ivs[gj].0 == sp {
                gj += 1;
            }
            let mut ivs: Vec<(usize, usize)> = contig_sp_ivs[gi..gj]
                .iter()
                .map(|&(_, s, e)| (s, e))
                .collect();
            sp_aligned_q_bases[sp] += union_length(&mut ivs) as u64;
            gi = gj;
        }

        // Walk adjacent blocks to classify breakpoints and split contigs into aligned segments.
        let mut contig_has_extensive = false;
        let mut seg_ivs: Vec<(usize, usize)> = vec![(ca.blocks[0].q_start, ca.blocks[0].q_end)];
        let mut seg_species = ca.blocks[0].species_id as usize;

        for pair in ca.blocks.windows(2) {
            let a = &pair[0];
            let b = &pair[1];
            let ref_len = index.refs[a.ref_id as usize].len as usize;
            let (kind_opt, r_gap, q_gap, incon) = classify_pair(a, b, ref_len, params, is_meta);

            let mut break_segment = false;
            if let Some(kind) = kind_opt {
                let sp1 = a.species_id as usize;
                let sp2 = b.species_id as usize;
                match kind {
                    MisassemblyKind::Relocation => {
                        relocations += 1;
                        sp_reloc[sp1] += 1;
                        contig_has_extensive = true;
                        break_segment = true;
                    }
                    MisassemblyKind::Inversion => {
                        inversions += 1;
                        sp_inv[sp1] += 1;
                        contig_has_extensive = true;
                        break_segment = true;
                    }
                    MisassemblyKind::Translocation => {
                        translocations += 1;
                        sp_trans[sp1] += 1;
                        contig_has_extensive = true;
                        break_segment = true;
                    }
                    MisassemblyKind::InterspeciesTranslocation => {
                        interspecies_translocations += 1;
                        sp_inter[sp1] += 1;
                        if sp2 != sp1 {
                            sp_inter[sp2] += 1;
                        }
                        contig_has_extensive = true;
                        break_segment = true;
                    }
                    MisassemblyKind::LocalMisassembly => {
                        local_misassemblies += 1;
                        sp_local[sp1] += 1;
                    }
                }

                events.push(MisassemblyEvent {
                    assembly: label.to_string(),
                    contig: ca.contig_name.clone(),
                    contig_len: ca.contig_len,
                    breakpoint_qpos: a.q_end.min(b.q_start),
                    kind,
                    ref1: index.refs[a.ref_id as usize].name.clone(),
                    r1_start: a.r_start,
                    r1_end: a.r_end,
                    strand1: if a.strand == 0 { '+' } else { '-' },
                    ref2: index.refs[b.ref_id as usize].name.clone(),
                    r2_start: b.r_start,
                    r2_end: b.r_end,
                    strand2: if b.strand == 0 { '+' } else { '-' },
                    ref_gap: r_gap,
                    query_gap: q_gap,
                    inconsistency: incon,
                    species1: index.species[sp1].name.clone(),
                    species2: index.species[sp2].name.clone(),
                });
            }

            if break_segment {
                let seg_len = union_length(&mut seg_ivs);
                if seg_len > 0 {
                    all_aligned_blocks.push(seg_len);
                    sp_aligned_blocks[seg_species].push(seg_len);
                }
                seg_ivs.clear();
                seg_ivs.push((b.q_start, b.q_end));
                seg_species = b.species_id as usize;
            } else {
                seg_ivs.push((b.q_start, b.q_end));
            }
        }

        let seg_len = union_length(&mut seg_ivs);
        if seg_len > 0 {
            all_aligned_blocks.push(seg_len);
            sp_aligned_blocks[seg_species].push(seg_len);
        }

        if contig_has_extensive {
            misassembled_contigs += 1;
            misassembled_contigs_length += ca.contig_len as u64;
        }
    }

    // Compute exact covered reference bases per reference sequence and per species.
    let mut ref_covered = vec![0u64; n_refs];
    for (rid, ivs) in ref_intervals.iter_mut().enumerate() {
        ref_covered[rid] = union_length(ivs) as u64;
    }

    let mut total_covered_ref: u64 = 0;
    let mut per_species = Vec::with_capacity(n_species);
    for sp in &index.species {
        let s = sp.id as usize;
        let sp_cov: u64 = sp.ref_ids.iter().map(|&rid| ref_covered[rid as usize]).sum();
        total_covered_ref += sp_cov;

        let sp_gf = if sp.total_len > 0 {
            100.0 * (sp_cov as f64) / (sp.total_len as f64)
        } else {
            0.0
        };
        let sp_dup = if sp_cov > 0 {
            (sp_aligned_q_bases[s] as f64) / (sp_cov as f64)
        } else {
            0.0
        };

        sp_aligned_blocks[s].sort_unstable_by(|a, b| b.cmp(a));
        let sp_largest = sp_aligned_blocks[s].first().copied().unwrap_or(0);
        let (sp_na50, sp_la50) =
            compute_nx_lx(&sp_aligned_blocks[s], sp_aligned_q_bases[s], 50);
        let (sp_nga50, sp_lga50) = compute_nx_lx(&sp_aligned_blocks[s], sp.total_len, 50);

        let sp_mm_rate = if sp_aln_bases[s] > 0.0 {
            100_000.0 * sp_mismatches[s] / sp_aln_bases[s]
        } else {
            0.0
        };
        let sp_ind_rate = if sp_aln_bases[s] > 0.0 {
            100_000.0 * sp_indels[s] / sp_aln_bases[s]
        } else {
            0.0
        };
        let sp_ext = sp_reloc[s] + sp_inv[s] + sp_trans[s] + sp_inter[s];

        per_species.push(SpeciesEvalStats {
            species_id: sp.id,
            species_name: sp.name.clone(),
            ref_length: sp.total_len,
            covered_ref_bases: sp_cov,
            genome_fraction: sp_gf,
            total_aligned_length: sp_aligned_q_bases[s],
            duplication_ratio: sp_dup,
            largest_alignment: sp_largest,
            na50: sp_na50,
            la50: sp_la50,
            nga50: sp_nga50,
            lga50: sp_lga50,
            extensive_misassemblies: sp_ext,
            relocations: sp_reloc[s],
            inversions: sp_inv[s],
            translocations: sp_trans[s],
            interspecies_translocations: sp_inter[s],
            local_misassemblies: sp_local[s],
            mismatches_per_100kbp: sp_mm_rate,
            indels_per_100kbp: sp_ind_rate,
        });
    }

    all_aligned_blocks.sort_unstable_by(|a, b| b.cmp(a));
    let largest_alignment = all_aligned_blocks.first().copied().unwrap_or(0);

    let ref_len = index.total_ref_bp;
    let genome_fraction = if ref_len > 0 {
        100.0 * (total_covered_ref as f64) / (ref_len as f64)
    } else {
        0.0
    };
    let duplication_ratio = if total_covered_ref > 0 {
        (total_aligned_length as f64) / (total_covered_ref as f64)
    } else {
        0.0
    };

    let (ng50, lg50) = compute_nx_lx(&ref_free.sorted_lengths, ref_len, 50);
    let (ng75, lg75) = compute_nx_lx(&ref_free.sorted_lengths, ref_len, 75);

    let (na50, la50) = compute_nx_lx(&all_aligned_blocks, ref_free.total_length, 50);
    let (na75, la75) = compute_nx_lx(&all_aligned_blocks, ref_free.total_length, 75);
    let (na90, la90) = compute_nx_lx(&all_aligned_blocks, ref_free.total_length, 90);

    let (nga50, lga50) = compute_nx_lx(&all_aligned_blocks, ref_len, 50);
    let (nga75, lga75) = compute_nx_lx(&all_aligned_blocks, ref_len, 75);

    let total_mismatches = total_mismatches_f.round() as u64;
    let short_indels = total_short_indels_f.round() as u64;
    let long_indels = total_long_indels_f.round() as u64;
    let total_indels = short_indels + long_indels;
    let indel_bases = total_indel_bases_f.round() as u64;

    let mismatches_per_100kbp = if total_aln_bases_f > 0.0 {
        100_000.0 * total_mismatches_f / total_aln_bases_f
    } else {
        0.0
    };
    let indels_per_100kbp = if total_aln_bases_f > 0.0 {
        100_000.0 * (total_short_indels_f + total_long_indels_f) / total_aln_bases_f
    } else {
        0.0
    };
    let avg_identity = if total_aln_bases_f > 0.0 {
        weighted_id_sum / total_aln_bases_f
    } else {
        0.0
    };

    let extensive_misassemblies =
        relocations + inversions + translocations + interspecies_translocations;

    RefEvalStats {
        reference_length: ref_len,
        reference_gc_percent: index.ref_gc_percent(),
        covered_ref_bases: total_covered_ref,
        genome_fraction,
        total_aligned_length,
        duplication_ratio,
        largest_alignment,
        ng50,
        ng75,
        lg50,
        lg75,
        na50,
        na75,
        na90,
        la50,
        la75,
        la90,
        nga50,
        nga75,
        lga50,
        lga75,
        extensive_misassemblies,
        relocations,
        inversions,
        translocations,
        interspecies_translocations,
        misassembled_contigs,
        misassembled_contigs_length,
        local_misassemblies,
        fully_unaligned_contigs,
        partially_unaligned_contigs,
        unaligned_length,
        total_mismatches,
        mismatches_per_100kbp,
        total_indels,
        short_indels,
        long_indels,
        indel_bases,
        indels_per_100kbp,
        avg_identity,
        events,
        per_species,
    }
}

/// Classifies the breakpoint between two adjacent blocks on a contig.
fn classify_pair(
    a: &AlignmentBlock,
    b: &AlignmentBlock,
    ref_len: usize,
    params: AlignParams,
    is_meta: bool,
) -> (Option<MisassemblyKind>, i64, i64, i64) {
    let q_gap = (b.q_start as i64) - (a.q_end as i64);

    if a.ref_id != b.ref_id {
        let kind = if is_meta && a.species_id != b.species_id {
            MisassemblyKind::InterspeciesTranslocation
        } else {
            MisassemblyKind::Translocation
        };
        return (Some(kind), 0, q_gap, 0);
    }

    if a.strand != b.strand {
        return (Some(MisassemblyKind::Inversion), 0, q_gap, 0);
    }

    let r_gap = if a.strand == 0 {
        (b.r_start as i64) - (a.r_end as i64)
    } else {
        (a.r_start as i64) - (b.r_end as i64)
    };
    let mut best_r_gap = r_gap;
    let mut incon = (r_gap - q_gap).abs();

    // In circular (prokaryotic) mode, a contig spanning the origin of a cyclic reference
    // shifts `r_gap` by `-ref_len` on both strands.
    if params.circular
        && ref_len > 0
        && r_gap < 0
        && q_gap.abs() <= params.extensive_mis_size as i64
    {
        let r_gap_circ = r_gap + (ref_len as i64);
        let incon_circ = (r_gap_circ - q_gap).abs();
        if incon_circ < incon && incon_circ <= params.extensive_mis_size as i64 {
            best_r_gap = r_gap_circ;
            incon = incon_circ;
        }
    }

    let incon_u = incon as usize;

    if incon_u > params.extensive_mis_size {
        (Some(MisassemblyKind::Relocation), best_r_gap, q_gap, incon)
    } else if incon_u > params.local_mis_size {
        (Some(MisassemblyKind::LocalMisassembly), best_r_gap, q_gap, incon)
    } else {
        (None, best_r_gap, q_gap, incon)
    }
}

/// Computes the exact total length of a union of half-open intervals `[start, end)`.
pub fn union_length(intervals: &mut [(usize, usize)]) -> usize {
    if intervals.is_empty() {
        return 0;
    }
    intervals.sort_unstable_by(|a, b| a.0.cmp(&b.0).then_with(|| a.1.cmp(&b.1)));
    let mut total = 0usize;
    let mut cur_s = intervals[0].0;
    let mut cur_e = intervals[0].1;
    for &(s, e) in &intervals[1..] {
        if s <= cur_e {
            if e > cur_e {
                cur_e = e;
            }
        } else {
            total += cur_e.saturating_sub(cur_s);
            cur_s = s;
            cur_e = e;
        }
    }
    total += cur_e.saturating_sub(cur_s);
    total
}
