//! Classification metrics (AUROC, F1, sensitivity, specificity) and GroupKFold splitting.

use std::collections::HashMap;

#[derive(Debug, Clone)]
#[allow(dead_code)]
pub struct BinaryMetrics {
    pub n: usize,
    pub tp: usize,
    pub fp: usize,
    pub tn: usize,
    pub fn_: usize,
    pub auroc: f64,
    pub sensitivity: f64,
    pub specificity: f64,
    pub precision: f64,
    pub f1: f64,
    pub accuracy: f64,
}

/// Binary evaluation summary that tracks abstained (`unknown`) predictions separately from
/// classified calls while penalizing recall, specificity, F1, and accuracy for abstentions.
#[derive(Debug, Clone)]
#[allow(dead_code)]
pub struct AbstentionAwareMetrics {
    pub n: usize,
    pub classified: usize,
    pub abstained: usize,
    pub abstained_pos: usize,
    pub abstained_neg: usize,
    pub tp: usize,
    pub fp: usize,
    pub tn: usize,
    pub fn_: usize,
    pub auroc: f64,
    pub sensitivity: f64,
    pub specificity: f64,
    pub precision: f64,
    pub f1: f64,
    pub accuracy: f64,
}

/// Computes abstention-aware classification metrics from true labels, non-prokaryotic scores,
/// emitted binary positive calls, and abstention flags.
pub fn compute_metrics_with_abstentions(
    labels: &[bool],
    probs: &[f64],
    pred_pos: &[bool],
    abstained: &[bool],
) -> AbstentionAwareMetrics {
    assert_eq!(labels.len(), probs.len());
    assert_eq!(labels.len(), pred_pos.len());
    assert_eq!(labels.len(), abstained.len());

    let n = labels.len();
    let mut tp = 0usize;
    let mut fp = 0usize;
    let mut tn = 0usize;
    let mut fn_ = 0usize;
    let mut abstained_pos = 0usize;
    let mut abstained_neg = 0usize;
    let mut cls_labels = Vec::with_capacity(n);
    let mut cls_probs = Vec::with_capacity(n);

    for i in 0..n {
        let y = labels[i];
        if abstained[i] {
            if y {
                abstained_pos += 1;
            } else {
                abstained_neg += 1;
            }
            continue;
        }
        cls_labels.push(y);
        cls_probs.push(probs[i]);
        match (y, pred_pos[i]) {
            (true, true) => tp += 1,
            (false, true) => fp += 1,
            (false, false) => tn += 1,
            (true, false) => fn_ += 1,
        }
    }

    let classified = tp + fp + tn + fn_;
    let n_abstained = abstained_pos + abstained_neg;
    let total_pos = tp + fn_ + abstained_pos;
    let total_neg = tn + fp + abstained_neg;

    let sensitivity = if total_pos > 0 {
        tp as f64 / total_pos as f64
    } else {
        0.0
    };
    let specificity = if total_neg > 0 {
        tn as f64 / total_neg as f64
    } else {
        0.0
    };
    let precision = if tp + fp > 0 {
        tp as f64 / (tp + fp) as f64
    } else {
        0.0
    };
    let f1_denom = 2 * tp + fp + fn_ + abstained_pos;
    let f1 = if f1_denom > 0 {
        (2 * tp) as f64 / f1_denom as f64
    } else {
        0.0
    };
    let accuracy = if n > 0 {
        (tp + tn) as f64 / n as f64
    } else {
        0.0
    };
    let auroc = compute_auroc(&cls_labels, &cls_probs);

    AbstentionAwareMetrics {
        n,
        classified,
        abstained: n_abstained,
        abstained_pos,
        abstained_neg,
        tp,
        fp,
        tn,
        fn_,
        auroc,
        sensitivity,
        specificity,
        precision,
        f1,
        accuracy,
    }
}

/// Computes exact trapezoidal AUROC and thresholded classification metrics for positive class (`label == true`).
pub fn compute_binary_metrics(labels: &[bool], probs: &[f64], threshold: f64) -> BinaryMetrics {
    assert_eq!(labels.len(), probs.len());
    let n = labels.len();
    let mut tp = 0usize;
    let mut fp = 0usize;
    let mut tn = 0usize;
    let mut fn_ = 0usize;

    for (&y, &p) in labels.iter().zip(probs.iter()) {
        let pred = p >= threshold;
        match (y, pred) {
            (true, true) => tp += 1,
            (false, true) => fp += 1,
            (false, false) => tn += 1,
            (true, false) => fn_ += 1,
        }
    }

    let sensitivity = if tp + fn_ > 0 {
        tp as f64 / (tp + fn_) as f64
    } else {
        0.0
    };
    let specificity = if tn + fp > 0 {
        tn as f64 / (tn + fp) as f64
    } else {
        0.0
    };
    let precision = if tp + fp > 0 {
        tp as f64 / (tp + fp) as f64
    } else {
        0.0
    };
    let f1 = if 2 * tp + fp + fn_ > 0 {
        (2 * tp) as f64 / (2 * tp + fp + fn_) as f64
    } else {
        0.0
    };
    let accuracy = if n > 0 {
        (tp + tn) as f64 / n as f64
    } else {
        0.0
    };
    let auroc = compute_auroc(labels, probs);

    BinaryMetrics {
        n,
        tp,
        fp,
        tn,
        fn_,
        auroc,
        sensitivity,
        specificity,
        precision,
        f1,
        accuracy,
    }
}

/// Exact tie-aware AUROC via rank-sum / trapezoidal integration.
pub fn compute_auroc(labels: &[bool], scores: &[f64]) -> f64 {
    let n_pos = labels.iter().filter(|&&y| y).count();
    let n_neg = labels.len().saturating_sub(n_pos);
    if n_pos == 0 || n_neg == 0 {
        return 0.0;
    }

    let mut pairs: Vec<(f64, bool)> = scores.iter().copied().zip(labels.iter().copied()).collect();
    pairs.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap_or(std::cmp::Ordering::Equal));

    let mut tp = 0.0f64;
    let mut fp = 0.0f64;
    let mut prev_tp = 0.0f64;
    let mut prev_fp = 0.0f64;
    let mut area = 0.0f64;
    let mut i = 0usize;

    while i < pairs.len() {
        let score = pairs[i].0;
        while i < pairs.len() && pairs[i].0 == score {
            if pairs[i].1 {
                tp += 1.0;
            } else {
                fp += 1.0;
            }
            i += 1;
        }
        area += (fp - prev_fp) * (tp + prev_tp) * 0.5;
        prev_tp = tp;
        prev_fp = fp;
    }

    area / (n_pos as f64 * n_neg as f64)
}

/// Assigns each sample to a fold in `0..k` so that samples sharing a group ID stay in the same fold,
/// greedily balancing class counts across folds.
pub fn stratified_group_kfold(labels: &[bool], groups: &[String], k: usize) -> Vec<usize> {
    let k = k.max(2);
    let mut group_stats: HashMap<&str, (usize, usize)> = HashMap::new();
    for (&y, g) in labels.iter().zip(groups.iter()) {
        let entry = group_stats.entry(g.as_str()).or_insert((0, 0));
        if y {
            entry.1 += 1;
        } else {
            entry.0 += 1;
        }
    }

    // Separate positive-dominant and negative-dominant groups, sort largest first.
    let mut pos_groups: Vec<(&str, usize, usize)> = Vec::new();
    let mut neg_groups: Vec<(&str, usize, usize)> = Vec::new();
    for (g, (neg, pos)) in group_stats {
        if pos >= neg {
            pos_groups.push((g, neg, pos));
        } else {
            neg_groups.push((g, neg, pos));
        }
    }
    pos_groups.sort_by(|a, b| (b.1 + b.2).cmp(&(a.1 + a.2)).then(a.0.cmp(b.0)));
    neg_groups.sort_by(|a, b| (b.1 + b.2).cmp(&(a.1 + a.2)).then(a.0.cmp(b.0)));

    let mut fold_pos = vec![0usize; k];
    let mut fold_neg = vec![0usize; k];
    let mut group_fold: HashMap<&str, usize> = HashMap::new();

    for (g, neg, pos) in pos_groups {
        let best = (0..k)
            .min_by_key(|&f| (fold_pos[f], fold_pos[f] + fold_neg[f]))
            .unwrap_or(0);
        fold_pos[best] += pos;
        fold_neg[best] += neg;
        group_fold.insert(g, best);
    }
    for (g, neg, pos) in neg_groups {
        let best = (0..k)
            .min_by_key(|&f| (fold_neg[f], fold_pos[f] + fold_neg[f]))
            .unwrap_or(0);
        fold_pos[best] += pos;
        fold_neg[best] += neg;
        group_fold.insert(g, best);
    }

    groups
        .iter()
        .map(|g| *group_fold.get(g.as_str()).unwrap_or(&0))
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn auroc_perfect_and_random() {
        let y = vec![true, true, false, false];
        let p_perf = vec![0.9, 0.8, 0.2, 0.1];
        assert!((compute_auroc(&y, &p_perf) - 1.0).abs() < 1e-12);
        let p_tie = vec![0.5, 0.5, 0.5, 0.5];
        assert!((compute_auroc(&y, &p_tie) - 0.5).abs() < 1e-12);
    }

    #[test]
    fn group_kfold_keeps_groups_intact() {
        let labels = vec![true, true, true, false, false, false, true, false];
        let groups: Vec<String> = vec!["g1", "g1", "g2", "g3", "g3", "g4", "g2", "g4"]
            .into_iter()
            .map(String::from)
            .collect();
        let folds = stratified_group_kfold(&labels, &groups, 2);
        assert_eq!(folds[0], folds[1]);
        assert_eq!(folds[2], folds[6]);
        assert_eq!(folds[3], folds[4]);
        assert_eq!(folds[5], folds[7]);
    }

    #[test]
    fn abstentions_do_not_inflate_tp_f1_or_specificity() {
        // Single positive abstention must yield TP=0, F1=0, classified=0, abstained=1.
        let m_pos = compute_metrics_with_abstentions(&[true], &[2.0 / 3.0], &[false], &[true]);
        assert_eq!(m_pos.n, 1);
        assert_eq!(m_pos.classified, 0);
        assert_eq!(m_pos.abstained, 1);
        assert_eq!(m_pos.abstained_pos, 1);
        assert_eq!(m_pos.tp, 0);
        assert_eq!(m_pos.fn_, 0);
        assert_eq!(m_pos.fp, 0);
        assert_eq!(m_pos.tn, 0);
        assert_eq!(m_pos.f1, 0.0);
        assert_eq!(m_pos.sensitivity, 0.0);
        assert_eq!(m_pos.precision, 0.0);

        // Single negative abstention must not count as TN or inflate specificity.
        let m_neg = compute_metrics_with_abstentions(&[false], &[2.0 / 3.0], &[false], &[true]);
        assert_eq!(m_neg.classified, 0);
        assert_eq!(m_neg.abstained, 1);
        assert_eq!(m_neg.tn, 0);
        assert_eq!(m_neg.specificity, 0.0);

        // Mixed classified + abstained counts penalize recall, specificity, F1, and accuracy.
        let m_mix = compute_metrics_with_abstentions(
            &[true, true, false, false],
            &[0.9, 2.0 / 3.0, 0.1, 2.0 / 3.0],
            &[true, false, false, false],
            &[false, true, false, true],
        );
        assert_eq!(m_mix.n, 4);
        assert_eq!(m_mix.classified, 2);
        assert_eq!(m_mix.abstained, 2);
        assert_eq!(m_mix.tp, 1);
        assert_eq!(m_mix.tn, 1);
        assert_eq!(m_mix.fp, 0);
        assert_eq!(m_mix.fn_, 0);
        assert!((m_mix.precision - 1.0).abs() < 1e-12);
        assert!((m_mix.sensitivity - 0.5).abs() < 1e-12);
        assert!((m_mix.specificity - 0.5).abs() < 1e-12);
        assert!((m_mix.f1 - (2.0 / 3.0)).abs() < 1e-12);
        assert!((m_mix.accuracy - 0.5).abs() < 1e-12);
        assert!((m_mix.auroc - 1.0).abs() < 1e-12);
    }
}
