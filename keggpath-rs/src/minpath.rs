//! `minpath` subcommand (`MINPATH`): parsimony pathway reconstruction (Ye & Doak 2009)
//! using exact reduction rules, connected-component decomposition, LP-relaxation dual
//! lower bounds, and branch-and-bound minimum set cover.

use std::collections::{BTreeMap, BTreeSet, HashMap, VecDeque};
use std::fs;
use std::io::Write;
use std::path::Path;

use crate::io::{open_reader, open_writer, trim_line_end};
use crate::kegg_expr::KoSet;
use crate::modules::{load_mag_ko_sets_with_mode, parse_pair_input_mode, PairInputMode};

/// Environment variable checked when `--pathway-map` is not passed.
pub const ENV_KEGG_PATHWAYS_PATH: &str = "KEGG_PATHWAYS_PATH";

#[derive(Debug, Clone)]
pub struct MinPathArgs {
    pub input: String,
    pub input_format: PairInputMode,
    pub output: String,
    pub details: Option<String>,
    pub pathway_map: Option<String>,
    pub threads: usize,
    pub max_nodes: usize,
}

impl Default for MinPathArgs {
    fn default() -> Self {
        Self {
            input: String::new(),
            input_format: PairInputMode::MagKo,
            output: "minpath_pathways.tsv".to_string(),
            details: None,
            pathway_map: None,
            threads: 2,
            max_nodes: 50_000,
        }
    }
}

/// Pathway definition in the pathway -> KO bipartite graph.
#[derive(Debug, Clone)]
pub struct PathwayDef {
    pub id: String,
    pub name: String,
    pub families: Vec<String>,
}

/// Evaluated pathway row for one MAG.
#[derive(Debug, Clone)]
pub struct PathwayResult {
    pub pathway_id: String,
    pub pathway_name: String,
    pub naive: bool,
    pub minpath: bool,
    pub total_families: usize,
    pub found_families: usize,
}

pub fn parse_minpath_args(args: &[String]) -> Result<MinPathArgs, String> {
    let mut cfg = MinPathArgs::default();
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--input" | "-i" => {
                i += 1;
                cfg.input = require_arg(args, i, "--input")?;
            }
            "--input-format" => {
                i += 1;
                let s = require_arg(args, i, "--input-format")?;
                cfg.input_format = parse_pair_input_mode(&s)?;
            }
            "--decoder-input" => {
                cfg.input_format = PairInputMode::Decoder;
            }
            "--output" | "-o" => {
                i += 1;
                cfg.output = require_arg(args, i, "--output")?;
            }
            "--details" => {
                i += 1;
                cfg.details = Some(require_arg(args, i, "--details")?);
            }
            "--pathway-map" | "--map" => {
                i += 1;
                cfg.pathway_map = Some(require_arg(args, i, "--pathway-map")?);
            }
            "--threads" | "-t" => {
                i += 1;
                let s = require_arg(args, i, "--threads")?;
                cfg.threads = s
                    .parse::<usize>()
                    .map_err(|_| format!("Invalid --threads: {s}"))?
                    .max(1);
            }
            "--max-nodes" => {
                i += 1;
                let s = require_arg(args, i, "--max-nodes")?;
                cfg.max_nodes = s
                    .parse::<usize>()
                    .map_err(|_| format!("Invalid --max-nodes: {s}"))?
                    .max(100);
            }
            "-h" | "--help" => {
                print_minpath_help();
                std::process::exit(0);
            }
            other => return Err(format!("Unknown argument for minpath: {other}")),
        }
        i += 1;
    }

    if cfg.input.is_empty() {
        return Err(
            "Missing required --input <per_mag_dir | community.tsv | mag_ko.tsv>".to_string(),
        );
    }
    Ok(cfg)
}

pub fn print_minpath_help() {
    eprintln!(
        "Usage: keggpath-rs minpath [OPTIONS]\n\
         \n\
         MinPath parsimony pathway reconstruction via exact set-cover branch-and-bound.\n\
         \n\
         Options:\n\
           --input <PATH>          Directory of per-MAG TSVs, community TSV, or mag\\tKO TSV\n\
           --input-format <MODE>   Headerless 2-column mode: mag-ko (default) or decoder (<mag>_<protein>)\n\
           --decoder-input         Shorthand for --input-format decoder\n\
           --output <FILE>         Output summary TSV (default: minpath_pathways.tsv)\n\
           --details <DIR>         Optional directory for per-MAG MinPath report files\n\
           --pathway-map <FILE>    User-supplied TSV (pathway_id\\tko_id[\\tpathway_name];\n\
                                   also read from KEGG_PATHWAYS_PATH env var)\n\
           --threads <INT>         Worker threads (default: 2)\n\
           --max-nodes <INT>       Branch-and-bound node budget per component (default: 50000)\n\
           -h, --help              Show help"
    );
}

fn require_arg(args: &[String], idx: usize, flag: &str) -> Result<String, String> {
    args.get(idx)
        .cloned()
        .ok_or_else(|| format!("Missing value for {flag}"))
}

/// Loads pathway -> KO bipartite graph from an explicit `--pathway-map` TSV or
/// the `KEGG_PATHWAYS_PATH` environment variable.
pub fn load_pathway_graph(path: Option<&str>) -> Result<Vec<PathwayDef>, String> {
    let resolved = if let Some(p) = path {
        p.to_owned()
    } else if let Ok(env_val) = std::env::var(ENV_KEGG_PATHWAYS_PATH) {
        let trimmed = env_val.trim();
        if trimmed.is_empty() {
            return Err(missing_pathways_message());
        }
        trimmed.to_owned()
    } else {
        return Err(missing_pathways_message());
    };
    let p = resolved.as_str();
    {
        let mut reader = open_reader(p)?;
        let mut line = String::with_capacity(256);
        let mut by_id: BTreeMap<String, (String, BTreeSet<String>)> = BTreeMap::new();
        let mut first = true;

        loop {
            line.clear();
            let n = reader
                .read_line(&mut line)
                .map_err(|e| format!("Read error in {p}: {e}"))?;
            if n == 0 {
                break;
            }
            trim_line_end(&mut line);
            let trimmed = line.trim();
            if trimmed.is_empty() || trimmed.starts_with('#') {
                continue;
            }
            let parts: Vec<&str> = line.split('\t').collect();
            if parts.len() < 2 {
                continue;
            }
            if first {
                first = false;
                let h0 = parts[0].trim().to_ascii_lowercase();
                if h0 == "pathway_id" || h0 == "pathway" || h0 == "map_id" {
                    continue;
                }
            }
            let pid = parts[0].trim().strip_prefix("path:").unwrap_or(parts[0].trim());
            let fam = parts[1].trim().strip_prefix("ko:").unwrap_or(parts[1].trim());
            let name = parts.get(2).map(|s| s.trim()).unwrap_or("");
            if pid.is_empty() || fam.is_empty() {
                continue;
            }
            let entry = by_id
                .entry(pid.to_owned())
                .or_insert_with(|| (name.to_owned(), BTreeSet::new()));
            if entry.0.is_empty() && !name.is_empty() {
                entry.0 = name.to_owned();
            }
            entry.1.insert(fam.to_owned());
        }

        let mut out = Vec::with_capacity(by_id.len());
        for (id, (name, fams)) in by_id {
            out.push(PathwayDef {
                name: if name.is_empty() { id.clone() } else { name },
                id,
                families: fams.into_iter().collect(),
            });
        }
        out.sort_by(|a, b| a.id.cmp(&b.id));
        Ok(out)
    }
}

fn missing_pathways_message() -> String {
    format!(
        "No pathway->KO mapping supplied. KEGG pathway mappings are not bundled in \
         keggpath-rs (see https://www.kegg.jp/kegg/legal.html). Supply a user-downloaded \
         pathway->KO TSV via --pathway-map <tsv> or set {}=<file>.",
        ENV_KEGG_PATHWAYS_PATH
    )
}

/// Solves MinPath parsimony for a single observed KO set against `pathways`, returning
/// `(rows, optimality_proven)` where `optimality_proven` is false if `--max-nodes` was exhausted.
pub fn solve_minpath_for_kos_checked(
    kos: &KoSet,
    pathways: &[PathwayDef],
    max_nodes: usize,
) -> (Vec<PathwayResult>, bool) {
    if kos.is_empty() || pathways.is_empty() {
        return (Vec::new(), true);
    }

    // 1. Identify naive pathways (found_families >= 1) and observed families covered by them.
    let mut fam_to_idx: HashMap<&str, usize> = HashMap::new();
    let mut cand_pw_orig: Vec<usize> = Vec::new();
    let mut cand_pw_fams: Vec<Vec<usize>> = Vec::new();
    let mut cand_completeness: Vec<f64> = Vec::new();

    for (pi, pw) in pathways.iter().enumerate() {
        let mut hit_fams: Vec<usize> = Vec::new();
        for f in &pw.families {
            if kos.contains(f) {
                let next_id = fam_to_idx.len();
                let fid = *fam_to_idx.entry(f.as_str()).or_insert(next_id);
                hit_fams.push(fid);
            }
        }
        if !hit_fams.is_empty() {
            hit_fams.sort_unstable();
            hit_fams.dedup();
            let comp = hit_fams.len() as f64 / pw.families.len().max(1) as f64;
            cand_pw_orig.push(pi);
            cand_completeness.push(comp);
            cand_pw_fams.push(hit_fams);
        }
    }

    let n_cand = cand_pw_orig.len();
    let n_fam = fam_to_idx.len();
    if n_cand == 0 {
        return (Vec::new(), true);
    }

    // 2. Run exact minimum-set-cover reduction + connected components + BnB.
    let mut truncated = false;
    let selected_flags = solve_min_set_cover(
        n_fam,
        &cand_pw_fams,
        &cand_completeness,
        max_nodes,
        &mut truncated,
    );

    // 3. Emit report for all naive pathways (matching MinPath.py output).
    let mut results = Vec::with_capacity(n_cand);
    for (ci, &orig_pi) in cand_pw_orig.iter().enumerate() {
        let pw = &pathways[orig_pi];
        results.push(PathwayResult {
            pathway_id: pw.id.clone(),
            pathway_name: pw.name.clone(),
            naive: true,
            minpath: selected_flags[ci],
            total_families: pw.families.len(),
            found_families: cand_pw_fams[ci].len(),
        });
    }
    (results, !truncated)
}

/// Solves MinPath for a single KO set, discarding the optimality flag for test callers.
#[cfg(test)]
pub fn solve_minpath_for_kos(
    kos: &KoSet,
    pathways: &[PathwayDef],
    max_nodes: usize,
) -> Vec<PathwayResult> {
    solve_minpath_for_kos_checked(kos, pathways, max_nodes).0
}

/// Solves minimum set cover over `n_fam` universe elements and `pw_fams` candidate sets,
/// maximizing `completeness` sum on equal-cardinality ties. Sets `*truncated = true` when
/// branch-and-bound hits `max_nodes`.
fn solve_min_set_cover(
    n_fam: usize,
    pw_fams: &[Vec<usize>],
    completeness: &[f64],
    max_nodes: usize,
    truncated: &mut bool,
) -> Vec<bool> {
    let n_pw = pw_fams.len();
    let mut selected = vec![false; n_pw];
    let mut pw_active = vec![true; n_pw];
    let mut fam_covered = vec![false; n_fam];

    // Exact preprocessing reduction rules iterated to fixed point.
    loop {
        let mut changed = false;

        // Build current family -> active pathways incidence.
        let mut fam_pws: Vec<Vec<usize>> = vec![Vec::new(); n_fam];
        for p in 0..n_pw {
            if !pw_active[p] {
                continue;
            }
            let mut has_uncov = false;
            for &f in &pw_fams[p] {
                if !fam_covered[f] {
                    fam_pws[f].push(p);
                    has_uncov = true;
                }
            }
            if !has_uncov {
                pw_active[p] = false;
                changed = true;
            }
        }

        // Rule 1: Forced pathways (unique coverage for an uncovered family).
        for f in 0..n_fam {
            if fam_covered[f] {
                continue;
            }
            if fam_pws[f].len() == 1 {
                let p = fam_pws[f][0];
                if pw_active[p] {
                    selected[p] = true;
                    pw_active[p] = false;
                    for &cf in &pw_fams[p] {
                        fam_covered[cf] = true;
                    }
                    changed = true;
                }
            }
        }
        if changed {
            continue;
        }

        // Rule 2: Pathway dominance (if rem(p1) <= rem(p2), drop p1).
        let active_pws: Vec<usize> = (0..n_pw).filter(|&p| pw_active[p]).collect();
        let rem_sets: Vec<Vec<usize>> = active_pws
            .iter()
            .map(|&p| {
                pw_fams[p]
                    .iter()
                    .copied()
                    .filter(|&f| !fam_covered[f])
                    .collect()
            })
            .collect();

        for i in 0..active_pws.len() {
            let p1 = active_pws[i];
            if !pw_active[p1] {
                continue;
            }
            let s1 = &rem_sets[i];
            if s1.is_empty() {
                pw_active[p1] = false;
                changed = true;
                continue;
            }
            for j in 0..active_pws.len() {
                if i == j {
                    continue;
                }
                let p2 = active_pws[j];
                if !pw_active[p2] {
                    continue;
                }
                let s2 = &rem_sets[j];
                if s1.len() > s2.len() {
                    continue;
                }
                if is_sorted_subset(s1, s2) {
                    let dominated = if s1.len() < s2.len() {
                        true
                    } else {
                        // Equal remaining coverage: keep higher completeness (tie: smaller index).
                        completeness[p1] < completeness[p2] - 1e-12
                            || ((completeness[p1] - completeness[p2]).abs() <= 1e-12 && p1 > p2)
                    };
                    if dominated {
                        pw_active[p1] = false;
                        changed = true;
                        break;
                    }
                }
            }
        }
        if changed {
            continue;
        }

        // Rule 3: Family dominance (if P(f1) <= P(f2), covering f1 guarantees f2).
        let active_fams: Vec<usize> = (0..n_fam).filter(|&f| !fam_covered[f]).collect();
        for &f2 in &active_fams {
            if fam_covered[f2] {
                continue;
            }
            let p2 = &fam_pws[f2];
            for &f1 in &active_fams {
                if f1 == f2 || fam_covered[f1] {
                    continue;
                }
                let p1 = &fam_pws[f1];
                if p1.len() <= p2.len() && is_sorted_subset(p1, p2) {
                    if p1.len() < p2.len() || f2 > f1 {
                        fam_covered[f2] = true;
                        changed = true;
                        break;
                    }
                }
            }
        }

        if !changed {
            break;
        }
    }

    // Collect remaining uncovered families and active pathways, decompose into connected components.
    let rem_fams: Vec<usize> = (0..n_fam).filter(|&f| !fam_covered[f]).collect();
    if rem_fams.is_empty() {
        return selected;
    }

    let mut fam_visited = vec![false; n_fam];
    let mut pw_visited = vec![false; n_pw];
    let mut fam_pws: Vec<Vec<usize>> = vec![Vec::new(); n_fam];
    for p in 0..n_pw {
        if !pw_active[p] {
            continue;
        }
        for &f in &pw_fams[p] {
            if !fam_covered[f] {
                fam_pws[f].push(p);
            }
        }
    }

    for &start_f in &rem_fams {
        if fam_visited[start_f] {
            continue;
        }
        let mut comp_fams = Vec::new();
        let mut comp_pws = Vec::new();
        let mut q: VecDeque<usize> = VecDeque::new();
        fam_visited[start_f] = true;
        q.push_back(start_f);

        while let Some(f) = q.pop_front() {
            comp_fams.push(f);
            for &p in &fam_pws[f] {
                if !pw_visited[p] {
                    pw_visited[p] = true;
                    comp_pws.push(p);
                    for &nf in &pw_fams[p] {
                        if !fam_covered[nf] && !fam_visited[nf] {
                            fam_visited[nf] = true;
                            q.push_back(nf);
                        }
                    }
                }
            }
        }

        let (comp_chosen, comp_trunc) = solve_component_bnb(
            &comp_fams,
            &comp_pws,
            pw_fams,
            completeness,
            max_nodes,
        );
        if comp_trunc {
            *truncated = true;
        }
        for p in comp_chosen {
            selected[p] = true;
        }
    }

    selected
}

#[inline]
fn is_sorted_subset(a: &[usize], b: &[usize]) -> bool {
    let (mut i, mut j) = (0, 0);
    while i < a.len() && j < b.len() {
        if a[i] == b[j] {
            i += 1;
            j += 1;
        } else if a[i] > b[j] {
            j += 1;
        } else {
            return false;
        }
    }
    i == a.len()
}

/// Solves one connected component with greedy upper bound, LP-relaxation dual
/// packing lower bound, and exact MRV branch-and-bound.
fn solve_component_bnb(
    comp_fams: &[usize],
    comp_pws: &[usize],
    global_pw_fams: &[Vec<usize>],
    global_comp: &[f64],
    max_nodes: usize,
) -> (Vec<usize>, bool) {
    let nf = comp_fams.len();
    let np = comp_pws.len();
    let mut f_remap: HashMap<usize, usize> = HashMap::with_capacity(nf);
    for (i, &gf) in comp_fams.iter().enumerate() {
        f_remap.insert(gf, i);
    }

    let mut local_pw_fams: Vec<Vec<usize>> = Vec::with_capacity(np);
    let mut local_fam_pws: Vec<Vec<usize>> = vec![Vec::new(); nf];
    let mut local_comp: Vec<f64> = Vec::with_capacity(np);

    for (pi, &gp) in comp_pws.iter().enumerate() {
        let mut lf: Vec<usize> = global_pw_fams[gp]
            .iter()
            .filter_map(|gf| f_remap.get(gf).copied())
            .collect();
        lf.sort_unstable();
        for &f in &lf {
            local_fam_pws[f].push(pi);
        }
        local_pw_fams.push(lf);
        local_comp.push(global_comp[gp]);
    }

    // 1. Greedy upper bound.
    let (mut best_sol, best_tie) = greedy_cover(nf, &local_pw_fams, &local_comp);
    let best_card = best_sol.len();

    // 2. Exact branch-and-bound with LP-dual lower bound.
    let mut covered_cnt = vec![0u16; nf];
    let mut forbidden = vec![false; np];
    let mut cur_sol: Vec<usize> = Vec::with_capacity(best_card);
    let mut nodes_visited = 0usize;

    struct BnbCtx<'a> {
        nf: usize,
        np: usize,
        pw_fams: &'a [Vec<usize>],
        fam_pws: &'a [Vec<usize>],
        comp: &'a [f64],
        max_nodes: usize,
        nodes: usize,
        truncated: bool,
        best_card: usize,
        best_tie: f64,
        best_sol: Vec<usize>,
    }

    fn dual_lower_bound(
        ctx: &BnbCtx,
        covered_cnt: &[u16],
        forbidden: &[bool],
        uncov_total: usize,
    ) -> usize {
        if uncov_total == 0 {
            return 0;
        }
        // Bound 1: max single-pathway remaining coverage bound.
        let mut max_cov = 0usize;
        for p in 0..ctx.np {
            if forbidden[p] {
                continue;
            }
            let c = ctx.pw_fams[p]
                .iter()
                .filter(|&&f| covered_cnt[f] == 0)
                .count();
            if c > max_cov {
                max_cov = c;
            }
        }
        if max_cov == 0 {
            return usize::MAX / 2;
        }
        let lb_deg = uncov_total.div_ceil(max_cov);

        // Bound 2: valid LP-relaxation dual packing lower bound.
        // Assign y_f >= 0 such that for every active pathway p, sum_{f in S_p} y_f <= 1.
        // Then ceil(sum_f y_f) is a provable lower bound on the integer optimum.
        let mut uncov_fams: Vec<(usize, usize)> = Vec::with_capacity(uncov_total);
        for f in 0..ctx.nf {
            if covered_cnt[f] == 0 {
                let deg = ctx.fam_pws[f].iter().filter(|&&p| !forbidden[p]).count();
                if deg == 0 {
                    return usize::MAX / 2;
                }
                uncov_fams.push((deg, f));
            }
        }
        uncov_fams.sort_unstable();

        let mut slack = vec![1.0f64; ctx.np];
        let mut dual_sum = 0.0f64;
        for &(_, f) in &uncov_fams {
            let mut min_s = f64::INFINITY;
            for &p in &ctx.fam_pws[f] {
                if !forbidden[p] && slack[p] < min_s {
                    min_s = slack[p];
                }
            }
            if min_s > 1e-12 && min_s.is_finite() {
                dual_sum += min_s;
                for &p in &ctx.fam_pws[f] {
                    if !forbidden[p] {
                        slack[p] -= min_s;
                    }
                }
            }
        }
        let lb_dual = (dual_sum - 1e-9).ceil().max(0.0) as usize;
        lb_deg.max(lb_dual)
    }

    fn dfs(
        ctx: &mut BnbCtx,
        covered_cnt: &mut [u16],
        forbidden: &mut [bool],
        cur_sol: &mut Vec<usize>,
        cur_tie: f64,
        uncov_total: usize,
    ) {
        if ctx.nodes >= ctx.max_nodes {
            ctx.truncated = true;
            return;
        }
        ctx.nodes += 1;

        if uncov_total == 0 {
            let card = cur_sol.len();
            if card < ctx.best_card || (card == ctx.best_card && cur_tie > ctx.best_tie + 1e-12) {
                ctx.best_card = card;
                ctx.best_tie = cur_tie;
                ctx.best_sol = cur_sol.clone();
            }
            return;
        }

        if cur_sol.len() >= ctx.best_card {
            return;
        }

        let lb = dual_lower_bound(ctx, covered_cnt, forbidden, uncov_total);
        let min_possible_card = cur_sol.len().saturating_add(lb);
        if min_possible_card > ctx.best_card {
            return;
        }
        if min_possible_card == ctx.best_card && cur_tie + (lb as f64) <= ctx.best_tie + 1e-12 {
            return;
        }

        // MRV: pick uncovered family covered by fewest active pathways.
        let mut best_f = usize::MAX;
        let mut best_deg = usize::MAX;
        for f in 0..ctx.nf {
            if covered_cnt[f] == 0 {
                let deg = ctx.fam_pws[f].iter().filter(|&&p| !forbidden[p]).count();
                if deg == 0 {
                    return; // infeasible branch
                }
                if deg < best_deg {
                    best_deg = deg;
                    best_f = f;
                    if deg == 1 {
                        break;
                    }
                }
            }
        }
        if best_f == usize::MAX {
            return;
        }

        let mut candidates: Vec<(usize, f64, usize)> = ctx.fam_pws[best_f]
            .iter()
            .copied()
            .filter(|&p| !forbidden[p])
            .map(|p| {
                let gain = ctx.pw_fams[p]
                    .iter()
                    .filter(|&&f| covered_cnt[f] == 0)
                    .count();
                (gain, ctx.comp[p], p)
            })
            .collect();
        candidates.sort_by(|a, b| {
            b.0.cmp(&a.0)
                .then_with(|| b.1.partial_cmp(&a.1).unwrap_or(std::cmp::Ordering::Equal))
                .then_with(|| a.2.cmp(&b.2))
        });

        let mut newly_forbidden = Vec::with_capacity(candidates.len());
        for &(_, _, p) in &candidates {
            // Branch: include p.
            let mut newly_cov = 0usize;
            for &f in &ctx.pw_fams[p] {
                if covered_cnt[f] == 0 {
                    newly_cov += 1;
                }
                covered_cnt[f] += 1;
            }
            cur_sol.push(p);
            forbidden[p] = true;

            dfs(
                ctx,
                covered_cnt,
                forbidden,
                cur_sol,
                cur_tie + ctx.comp[p],
                uncov_total - newly_cov,
            );

            cur_sol.pop();
            for &f in &ctx.pw_fams[p] {
                covered_cnt[f] -= 1;
            }
            // Keep p forbidden for remaining sibling branches to avoid duplicate subsets.
            newly_forbidden.push(p);
        }

        for p in newly_forbidden {
            forbidden[p] = false;
        }
    }

    let mut ctx = BnbCtx {
        nf,
        np,
        pw_fams: &local_pw_fams,
        fam_pws: &local_fam_pws,
        comp: &local_comp,
        max_nodes,
        nodes: nodes_visited,
        truncated: false,
        best_card,
        best_tie,
        best_sol: std::mem::take(&mut best_sol),
    };

    dfs(&mut ctx, &mut covered_cnt, &mut forbidden, &mut cur_sol, 0.0, nf);
    let _ = &mut nodes_visited;

    (
        ctx.best_sol.into_iter().map(|lp| comp_pws[lp]).collect(),
        ctx.truncated,
    )
}

fn greedy_cover(nf: usize, pw_fams: &[Vec<usize>], comp: &[f64]) -> (Vec<usize>, f64) {
    let mut covered = vec![false; nf];
    let mut uncov = nf;
    let mut used = vec![false; pw_fams.len()];
    let mut sol = Vec::new();
    let mut tie = 0.0f64;

    while uncov > 0 {
        let mut best_p = None;
        let mut best_gain = 0usize;
        let mut best_c = -1.0f64;

        for (p, fams) in pw_fams.iter().enumerate() {
            if used[p] {
                continue;
            }
            let gain = fams.iter().filter(|&&f| !covered[f]).count();
            if gain > best_gain
                || (gain == best_gain && gain > 0 && comp[p] > best_c + 1e-12)
            {
                best_gain = gain;
                best_c = comp[p];
                best_p = Some(p);
            }
        }

        let Some(p) = best_p else { break };
        used[p] = true;
        sol.push(p);
        tie += comp[p];
        for &f in &pw_fams[p] {
            if !covered[f] {
                covered[f] = true;
                uncov -= 1;
            }
        }
    }
    (sol, tie)
}

/// Runs the `minpath` subcommand across all MAGs.
pub fn run_minpath(cfg: &MinPathArgs) -> Result<(usize, usize, usize), String> {
    let mag_kos = load_mag_ko_sets_with_mode(&cfg.input, cfg.input_format)?;
    let pathways = load_pathway_graph(cfg.pathway_map.as_deref())?;
    eprintln!(
        "[INFO] Running MinPath on {} MAGs against {} KEGG pathways",
        mag_kos.len(),
        pathways.len()
    );

    if let Some(ref d) = cfg.details {
        fs::create_dir_all(d).map_err(|e| format!("Failed to create {d}: {e}"))?;
    }

    let mag_list: Vec<(&String, &KoSet)> = mag_kos.iter().collect();
    let n_mags = mag_list.len();
    let n_threads = cfg.threads.min(n_mags.max(1)).max(1);

    let per_mag_results: Vec<(Vec<PathwayResult>, bool)> = if n_threads <= 1 || n_mags < 4 {
        mag_list
            .iter()
            .map(|(_, kos)| solve_minpath_for_kos_checked(kos, &pathways, cfg.max_nodes))
            .collect()
    } else {
        let chunk_size = n_mags.div_ceil(n_threads);
        let mut out_chunks: Vec<Vec<(Vec<PathwayResult>, bool)>> = Vec::with_capacity(n_threads);
        std::thread::scope(|s| {
            let mut handles = Vec::new();
            for chunk in mag_list.chunks(chunk_size) {
                let pws_ref = &pathways;
                let max_nodes = cfg.max_nodes;
                handles.push(s.spawn(move || {
                    chunk
                        .iter()
                        .map(|(_, kos)| solve_minpath_for_kos_checked(kos, pws_ref, max_nodes))
                        .collect::<Vec<_>>()
                }));
            }
            for h in handles {
                out_chunks.push(h.join().expect("minpath worker panicked"));
            }
        });
        out_chunks.into_iter().flatten().collect()
    };

    let mut out = open_writer(&cfg.output)?;
    out.write_all(
        b"mag_id\tpathway_id\tpathway_name\tnaive\tminpath\ttotal_families\tfound_families\n",
    )
    .map_err(|e| format!("Write error: {e}"))?;

    let mut total_naive = 0usize;
    let mut total_parsimonious = 0usize;

    for ((mag_id, _), (rows, is_optimal)) in mag_list.iter().zip(per_mag_results.iter()) {
        if !*is_optimal {
            eprintln!(
                "[WARN] MinPath branch-and-bound hit --max-nodes ({}) for MAG '{}'; returning best cover found (optimality not proven)",
                cfg.max_nodes, mag_id
            );
        }
        if let Some(ref det_dir) = cfg.details {
            let rpath = Path::new(det_dir).join(format!("{mag_id}.report.txt"));
            let mut rf = fs::File::create(&rpath)
                .map_err(|e| format!("Failed to create {}: {e}", rpath.display()))?;
            for r in rows {
                writeln!(
                    rf,
                    "path {} kegg n/a  naive {}  minpath {}  fam0  {}  fam-found  {}  name  {}",
                    r.pathway_id,
                    if r.naive { 1 } else { 0 },
                    if r.minpath { 1 } else { 0 },
                    r.total_families,
                    r.found_families,
                    r.pathway_name,
                )
                .map_err(|e| format!("Write error: {e}"))?;
            }
        }
        for r in rows {
            if r.naive {
                total_naive += 1;
            }
            if r.minpath {
                total_parsimonious += 1;
            }
            writeln!(
                out,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}",
                mag_id,
                r.pathway_id,
                r.pathway_name,
                if r.naive { 1 } else { 0 },
                if r.minpath { 1 } else { 0 },
                r.total_families,
                r.found_families,
            )
            .map_err(|e| format!("Write error: {e}"))?;
        }
    }
    out.finish().map_err(|e| format!("Finalize error: {e}"))?;

    eprintln!(
        "[INFO] MinPath complete: {} parsimonious / {} naive pathway calls across {} MAGs",
        total_parsimonious, total_naive, n_mags
    );
    Ok((n_mags, total_naive, total_parsimonious))
}
