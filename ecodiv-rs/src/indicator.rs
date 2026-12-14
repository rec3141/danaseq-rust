//! Dufrene-Legendre (1997) Indicator Species (`IndVal`) and CLR Kruskal-Wallis / Mann-Whitney U
//! differential abundance testing with exact Benjamini-Hochberg FDR.

use std::collections::BTreeMap;
use std::io::{self, Write};
use std::path::Path;
use std::thread;

use crate::beta::{compute_clr_matrix, ZeroMethod};
use crate::io::{json_escape, json_f64, open_writer, CountTable};
use crate::math::{bh_fdr, kruskal_wallis, mann_whitney_u, Rng};

/// Per-taxon indicator species and CLR differential abundance result.
#[derive(Clone, Debug)]
pub struct IndicatorTaxonResult {
    pub taxon: String,
    pub best_group: String,
    pub indval: f64,
    pub sqrt_indval: f64,
    pub specificity_a: f64,
    pub fidelity_b: f64,
    pub indval_p: f64,
    pub indval_padj: f64,
    pub clr_test: String,
    pub clr_stat: f64,
    pub clr_p: f64,
    pub clr_padj: f64,
    pub mean_abund_best: f64,
    pub mean_abund_other: f64,
    pub prevalence_total: usize,
}

/// Complete indicator analysis output.
#[derive(Clone, Debug)]
pub struct IndicatorResult {
    pub n_samples: usize,
    pub n_taxa: usize,
    pub n_groups: usize,
    pub groups: Vec<String>,
    pub n_perms: usize,
    pub seed: u64,
    pub taxa: Vec<IndicatorTaxonResult>,
}

/// Compute `(best_group, indval, A, B)` for a single taxon given its `(sample_idx, val)` non-zeros.
#[inline]
fn indval_from_nonzeros(
    nonzeros: &[(usize, f64)],
    group_ids: &[usize],
    inv_group_counts: &[f64],
    g_sums: &mut [f64],
    g_pres: &mut [usize],
) -> (usize, f64, f64, f64) {
    let n_groups = inv_group_counts.len();
    g_sums.fill(0.0);
    g_pres.fill(0);
    for &(s, v) in nonzeros {
        let g = group_ids[s];
        g_sums[g] += v;
        g_pres[g] += 1;
    }
    let mut sum_means = 0.0_f64;
    for g in 0..n_groups {
        g_sums[g] *= inv_group_counts[g];
        sum_means += g_sums[g];
    }
    if sum_means <= 0.0 {
        return (0, 0.0, 0.0, 0.0);
    }
    let inv_sum_means = 1.0 / sum_means;
    let mut best_g = 0usize;
    let mut best_iv = -1.0_f64;
    let mut best_a = 0.0_f64;
    let mut best_b = 0.0_f64;
    for g in 0..n_groups {
        let a = g_sums[g] * inv_sum_means;
        let b = (g_pres[g] as f64) * inv_group_counts[g];
        let iv = a * b;
        if iv > best_iv {
            best_iv = iv;
            best_g = g;
            best_a = a;
            best_b = b;
        }
    }
    (best_g, best_iv.max(0.0), best_a, best_b)
}

/// Run Dufrene-Legendre `IndVal` + CLR Kruskal-Wallis / Mann-Whitney U with exact BH-FDR.
pub fn run_indicator(
    table: &CountTable,
    group_labels: &[String],
    n_perms: usize,
    seed: u64,
    pseudocount: f64,
    zero_method: ZeroMethod,
    threads: usize,
) -> io::Result<IndicatorResult> {
    let n_samples = table.n_samples();
    let n_taxa = table.n_taxa();
    if group_labels.len() != n_samples {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "group label count does not match table sample count",
        ));
    }

    let mut group_map: BTreeMap<String, usize> = BTreeMap::new();
    for g in group_labels {
        group_map.entry(g.clone()).or_insert(0);
    }
    let groups: Vec<String> = group_map.keys().cloned().collect();
    for (idx, name) in groups.iter().enumerate() {
        group_map.insert(name.clone(), idx);
    }
    let n_groups = groups.len();
    if n_groups < 2 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "indicator analysis requires at least 2 distinct groups",
        ));
    }

    let group_ids: Vec<usize> = group_labels.iter().map(|g| group_map[g]).collect();
    let mut group_counts = vec![0usize; n_groups];
    for &g in &group_ids {
        group_counts[g] += 1;
    }
    let inv_group_counts: Vec<f64> = group_counts
        .iter()
        .map(|&c| if c > 0 { 1.0 / (c as f64) } else { 0.0 })
        .collect();

    // Precompute deterministic permutations once so every taxon uses identical label shuffles.
    let mut perms: Vec<Vec<usize>> = Vec::with_capacity(n_perms);
    for p in 0..n_perms {
        let mut perm_g = group_ids.clone();
        let mut rng = Rng::derive(seed, p as u64);
        rng.shuffle(&mut perm_g);
        perms.push(perm_g);
    }

    // Compute sample-major CLR matrix once for Kruskal-Wallis / Mann-Whitney tests.
    let clr_mat = compute_clr_matrix(table, pseudocount, zero_method);
    let clr_test_name = if n_groups == 2 {
        "mann_whitney_u"
    } else {
        "kruskal_wallis"
    };

    let process_taxon = |t: usize| -> IndicatorTaxonResult {
        let mut nonzeros: Vec<(usize, f64)> = Vec::new();
        let mut clr_vals = vec![0.0_f64; n_samples];
        for s in 0..n_samples {
            let v = table.data[s * n_taxa + t];
            if v > 0.0 && v.is_finite() {
                nonzeros.push((s, v));
            }
            clr_vals[s] = clr_mat[s * n_taxa + t];
        }

        let mut g_sums = vec![0.0_f64; n_groups];
        let mut g_pres = vec![0usize; n_groups];
        let (best_g, indval, spec_a, fid_b) =
            indval_from_nonzeros(&nonzeros, &group_ids, &inv_group_counts, &mut g_sums, &mut g_pres);

        let mean_abund_best = g_sums[best_g];
        let mut other_sum = 0.0_f64;
        let mut other_n = 0usize;
        for &(s, v) in &nonzeros {
            if group_ids[s] != best_g {
                other_sum += v;
            }
        }
        for (g, &cnt) in group_counts.iter().enumerate() {
            if g != best_g {
                other_n += cnt;
            }
        }
        let mean_abund_other = if other_n > 0 {
            other_sum / (other_n as f64)
        } else {
            0.0
        };

        let indval_p = if nonzeros.is_empty() || n_perms == 0 {
            1.0
        } else {
            let tol = indval - 1e-12;
            let mut ge = 0usize;
            for perm_g in &perms {
                let (_, iv_p, _, _) = indval_from_nonzeros(
                    &nonzeros,
                    perm_g,
                    &inv_group_counts,
                    &mut g_sums,
                    &mut g_pres,
                );
                if iv_p >= tol {
                    ge += 1;
                }
            }
            ((1 + ge) as f64) / ((1 + n_perms) as f64)
        };

        let (clr_stat, clr_p) = if n_groups == 2 {
            mann_whitney_u(&clr_vals, &group_ids)
        } else {
            kruskal_wallis(&clr_vals, &group_ids, n_groups)
        };

        IndicatorTaxonResult {
            taxon: table.taxa[t].clone(),
            best_group: groups[best_g].clone(),
            indval,
            sqrt_indval: indval.sqrt(),
            specificity_a: spec_a,
            fidelity_b: fid_b,
            indval_p,
            indval_padj: 1.0,
            clr_test: clr_test_name.to_string(),
            clr_stat,
            clr_p,
            clr_padj: 1.0,
            mean_abund_best,
            mean_abund_other,
            prevalence_total: nonzeros.len(),
        }
    };

    let n_threads = threads.max(1).min(n_taxa.max(1));
    let mut results: Vec<IndicatorTaxonResult> = if n_threads <= 1 || n_taxa < 16 {
        (0..n_taxa).map(process_taxon).collect()
    } else {
        let chunk = (n_taxa + n_threads - 1) / n_threads;
        let mut slots: Vec<Option<IndicatorTaxonResult>> = vec![None; n_taxa];
        thread::scope(|scope| {
            let mut handles = Vec::new();
            for tid in 0..n_threads {
                let start = tid * chunk;
                if start >= n_taxa {
                    break;
                }
                let end = (start + chunk).min(n_taxa);
                let proc_ref = &process_taxon;
                handles.push(scope.spawn(move || {
                    let mut local = Vec::with_capacity(end - start);
                    for t in start..end {
                        local.push((t, proc_ref(t)));
                    }
                    local
                }));
            }
            for h in handles {
                for (t, r) in h.join().expect("indicator worker panicked") {
                    slots[t] = Some(r);
                }
            }
        });
        slots.into_iter().map(|r| r.unwrap()).collect()
    };

    // Apply exact Benjamini-Hochberg FDR separately to IndVal and CLR p-values.
    let iv_pvals: Vec<f64> = results.iter().map(|r| r.indval_p).collect();
    let clr_pvals: Vec<f64> = results.iter().map(|r| r.clr_p).collect();
    let iv_padj = bh_fdr(&iv_pvals);
    let clr_padj = bh_fdr(&clr_pvals);
    for i in 0..results.len() {
        results[i].indval_padj = iv_padj[i];
        results[i].clr_padj = clr_padj[i];
    }

    // Sort by adjusted IndVal p-value ascending, then IndVal descending, then taxon name.
    results.sort_by(|a, b| {
        a.indval_padj
            .total_cmp(&b.indval_padj)
            .then_with(|| b.indval.total_cmp(&a.indval))
            .then_with(|| a.clr_padj.total_cmp(&b.clr_padj))
            .then_with(|| a.taxon.cmp(&b.taxon))
    });

    Ok(IndicatorResult {
        n_samples,
        n_taxa,
        n_groups,
        groups,
        n_perms,
        seed,
        taxa: results,
    })
}

/// Write indicator species + CLR differential abundance table to TSV.
pub fn write_indicator_tsv<P: AsRef<Path>>(path: P, res: &IndicatorResult) -> io::Result<()> {
    let mut w = open_writer(path)?;
    writeln!(
        w,
        "taxon\tbest_group\tindval\tsqrt_indval\tspecificity_A\tfidelity_B\tindval_p\tindval_padj\tclr_test\tclr_stat\tclr_p\tclr_padj\tmean_abund_best\tmean_abund_other\tprevalence_total"
    )?;
    for t in &res.taxa {
        writeln!(
            w,
            "{}\t{}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{}\t{:.6}\t{:.6e}\t{:.6e}\t{:.6}\t{:.6}\t{}",
            t.taxon,
            t.best_group,
            t.indval,
            t.sqrt_indval,
            t.specificity_a,
            t.fidelity_b,
            t.indval_p,
            t.indval_padj,
            t.clr_test,
            t.clr_stat,
            t.clr_p,
            t.clr_padj,
            t.mean_abund_best,
            t.mean_abund_other,
            t.prevalence_total
        )?;
    }
    w.flush()
}

/// Write indicator analysis summary JSON.
pub fn write_indicator_json<P: AsRef<Path>>(path: P, res: &IndicatorResult) -> io::Result<()> {
    let mut w = open_writer(path)?;
    let n_sig_iv = res.taxa.iter().filter(|t| t.indval_padj < 0.05).count();
    let n_sig_clr = res.taxa.iter().filter(|t| t.clr_padj < 0.05).count();
    writeln!(w, "{{")?;
    writeln!(w, "  \"n_samples\": {},", res.n_samples)?;
    writeln!(w, "  \"n_taxa\": {},", res.n_taxa)?;
    writeln!(w, "  \"n_groups\": {},", res.n_groups)?;
    writeln!(w, "  \"n_perms\": {},", res.n_perms)?;
    writeln!(w, "  \"seed\": {},", res.seed)?;
    writeln!(w, "  \"n_sig_indval_fdr05\": {n_sig_iv},")?;
    writeln!(w, "  \"n_sig_clr_fdr05\": {n_sig_clr},")?;
    writeln!(w, "  \"top_indicators\": [")?;
    let top_k = res.taxa.len().min(20);
    for i in 0..top_k {
        let t = &res.taxa[i];
        let comma = if i + 1 < top_k { "," } else { "" };
        writeln!(
            w,
            "    {{\"taxon\": {}, \"best_group\": {}, \"indval\": {}, \"specificity_A\": {}, \"fidelity_B\": {}, \"indval_p\": {}, \"indval_padj\": {}, \"clr_p\": {}, \"clr_padj\": {}}}{}",
            json_escape(&t.taxon),
            json_escape(&t.best_group),
            json_f64(t.indval),
            json_f64(t.specificity_a),
            json_f64(t.fidelity_b),
            json_f64(t.indval_p),
            json_f64(t.indval_padj),
            json_f64(t.clr_p),
            json_f64(t.clr_padj),
            comma
        )?;
    }
    writeln!(w, "  ]")?;
    writeln!(w, "}}")?;
    w.flush()
}
