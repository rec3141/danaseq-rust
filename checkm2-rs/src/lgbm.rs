//! Pure-Rust LightGBM v2/v3 text model parser and evaluator.
//!
//! Matches LightGBM C++ numerical split semantics (`Tree::NumericalDecision`),
//! missing-value bitflags, multi-tree summation, and objective post-transforms
//! (including `regression sqrt` used by CheckM2's completeness and contamination models).

use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Objective {
    Identity,
    RegressionSqrt,
    Binary,
    Exp,
}

#[derive(Clone, Debug)]
pub struct LgbmTree {
    pub num_leaves: usize,
    pub split_feature: Vec<usize>,
    pub threshold: Vec<f64>,
    pub decision_type: Vec<u8>,
    pub left_child: Vec<i32>,
    pub right_child: Vec<i32>,
    pub leaf_value: Vec<f64>,
    #[cfg_attr(not(test), allow(dead_code))]
    pub shrinkage: f64,
}

impl LgbmTree {
    /// Traverses a single decision tree using LightGBM's exact decision_type bitflags.
    #[inline]
    pub fn eval(&self, features: &[f64]) -> f64 {
        if self.num_leaves <= 1 || self.split_feature.is_empty() {
            return self.leaf_value.first().copied().unwrap_or(0.0);
        }
        let mut node: i32 = 0;
        while node >= 0 {
            let idx = node as usize;
            let fidx = self.split_feature[idx];
            let mut fval = features.get(fidx).copied().unwrap_or(0.0);
            let dt = self.decision_type[idx];
            let default_left = (dt & 2) != 0;
            let missing_type = (dt >> 2) & 3;

            let go_left = match missing_type {
                // MissingType::None: NaN is mapped to 0.0 before numeric comparison.
                0 => {
                    if fval.is_nan() {
                        fval = 0.0;
                    }
                    fval <= self.threshold[idx]
                }
                // MissingType::Zero: near-zero and NaN follow default_left.
                1 => {
                    if fval.is_nan() || fval.abs() < 1e-35 {
                        default_left
                    } else {
                        fval <= self.threshold[idx]
                    }
                }
                // MissingType::NaN: NaN follows default_left.
                _ => {
                    if fval.is_nan() {
                        default_left
                    } else {
                        fval <= self.threshold[idx]
                    }
                }
            };

            node = if go_left {
                self.left_child[idx]
            } else {
                self.right_child[idx]
            };
        }
        let leaf_idx = (!node) as usize;
        self.leaf_value[leaf_idx]
    }
}

#[derive(Clone, Debug)]
pub struct LgbmModel {
    pub objective: Objective,
    pub average_output: bool,
    pub init_score: f64,
    pub trees: Vec<LgbmTree>,
}

impl LgbmModel {
    pub fn from_file(path: &Path) -> Result<Self, String> {
        let file = File::open(path)
            .map_err(|e| format!("Failed to open LightGBM model '{}': {}", path.display(), e))?;
        let reader = BufReader::with_capacity(256 * 1024, file);
        Self::from_reader(reader)
    }

    #[cfg(test)]
    pub fn from_str(text: &str) -> Result<Self, String> {
        Self::from_reader(text.as_bytes())
    }

    pub fn from_reader<R: BufRead>(reader: R) -> Result<Self, String> {
        let mut objective = Objective::Identity;
        let mut average_output = false;
        let mut init_score: f64 = 0.0;
        let mut trees: Vec<LgbmTree> = Vec::new();

        let mut in_tree = false;
        let mut cur_num_leaves: usize = 0;
        let mut cur_split_feature: Vec<usize> = Vec::new();
        let mut cur_threshold: Vec<f64> = Vec::new();
        let mut cur_decision_type: Vec<u8> = Vec::new();
        let mut cur_left_child: Vec<i32> = Vec::new();
        let mut cur_right_child: Vec<i32> = Vec::new();
        let mut cur_leaf_value: Vec<f64> = Vec::new();
        let mut cur_shrinkage: f64 = 1.0;

        let flush_tree = |in_tree: &mut bool,
                          trees: &mut Vec<LgbmTree>,
                          num_leaves: &mut usize,
                          split_feature: &mut Vec<usize>,
                          threshold: &mut Vec<f64>,
                          decision_type: &mut Vec<u8>,
                          left_child: &mut Vec<i32>,
                          right_child: &mut Vec<i32>,
                          leaf_value: &mut Vec<f64>,
                          shrinkage: &mut f64|
         -> Result<(), String> {
            if !*in_tree {
                return Ok(());
            }
            if *num_leaves == 0 {
                *num_leaves = leaf_value.len();
            }
            let expected_internal = num_leaves.saturating_sub(1);
            if expected_internal > 0 {
                if split_feature.len() != expected_internal
                    || threshold.len() != expected_internal
                    || left_child.len() != expected_internal
                    || right_child.len() != expected_internal
                {
                    return Err(format!(
                        "Tree {} internal node array mismatch: num_leaves={}, split={}, thresh={}, left={}, right={}",
                        trees.len(),
                        *num_leaves,
                        split_feature.len(),
                        threshold.len(),
                        left_child.len(),
                        right_child.len()
                    ));
                }
                if decision_type.is_empty() {
                    decision_type.resize(expected_internal, 2);
                }
            }
            if leaf_value.len() != *num_leaves {
                return Err(format!(
                    "Tree {} leaf_value count {} != num_leaves {}",
                    trees.len(),
                    leaf_value.len(),
                    *num_leaves
                ));
            }
            trees.push(LgbmTree {
                num_leaves: *num_leaves,
                split_feature: std::mem::take(split_feature),
                threshold: std::mem::take(threshold),
                decision_type: std::mem::take(decision_type),
                left_child: std::mem::take(left_child),
                right_child: std::mem::take(right_child),
                leaf_value: std::mem::take(leaf_value),
                shrinkage: *shrinkage,
            });
            *num_leaves = 0;
            *shrinkage = 1.0;
            *in_tree = false;
            Ok(())
        };

        let mut line = String::new();
        let mut r = reader;
        loop {
            line.clear();
            let n = r
                .read_line(&mut line)
                .map_err(|e| format!("Error reading LightGBM model: {}", e))?;
            if n == 0 {
                break;
            }
            let trimmed = line.trim();
            if trimmed.is_empty() {
                continue;
            }
            if trimmed == "end of trees"
                || trimmed.starts_with("feature_importances:")
                || trimmed.starts_with("parameters:")
            {
                flush_tree(
                    &mut in_tree,
                    &mut trees,
                    &mut cur_num_leaves,
                    &mut cur_split_feature,
                    &mut cur_threshold,
                    &mut cur_decision_type,
                    &mut cur_left_child,
                    &mut cur_right_child,
                    &mut cur_leaf_value,
                    &mut cur_shrinkage,
                )?;
                break;
            }

            if let Some(rest) = trimmed.strip_prefix("Tree=") {
                let _ = rest;
                flush_tree(
                    &mut in_tree,
                    &mut trees,
                    &mut cur_num_leaves,
                    &mut cur_split_feature,
                    &mut cur_threshold,
                    &mut cur_decision_type,
                    &mut cur_left_child,
                    &mut cur_right_child,
                    &mut cur_leaf_value,
                    &mut cur_shrinkage,
                )?;
                in_tree = true;
                continue;
            }

            if !in_tree {
                if let Some(v) = trimmed.strip_prefix("objective=") {
                    let v = v.trim();
                    if v.contains("sqrt") {
                        objective = Objective::RegressionSqrt;
                    } else if v.starts_with("binary") || v.starts_with("xentropy") {
                        objective = Objective::Binary;
                    } else if v.starts_with("poisson")
                        || v.starts_with("gamma")
                        || v.starts_with("tweedie")
                    {
                        objective = Objective::Exp;
                    } else {
                        objective = Objective::Identity;
                    }
                } else if trimmed == "average_output" {
                    average_output = true;
                } else if let Some(v) = trimmed.strip_prefix("init_score=") {
                    init_score = v.trim().parse::<f64>().unwrap_or(0.0);
                }
            } else if let Some(v) = trimmed.strip_prefix("num_leaves=") {
                cur_num_leaves = v
                    .trim()
                    .parse::<usize>()
                    .map_err(|e| format!("Invalid num_leaves: {}", e))?;
            } else if let Some(v) = trimmed.strip_prefix("split_feature=") {
                cur_split_feature = parse_vec_usize(v)?;
            } else if let Some(v) = trimmed.strip_prefix("threshold=") {
                cur_threshold = parse_vec_f64(v)?;
            } else if let Some(v) = trimmed.strip_prefix("decision_type=") {
                cur_decision_type = parse_vec_u8(v)?;
            } else if let Some(v) = trimmed.strip_prefix("left_child=") {
                cur_left_child = parse_vec_i32(v)?;
            } else if let Some(v) = trimmed.strip_prefix("right_child=") {
                cur_right_child = parse_vec_i32(v)?;
            } else if let Some(v) = trimmed.strip_prefix("leaf_value=") {
                cur_leaf_value = parse_vec_f64(v)?;
            } else if let Some(v) = trimmed.strip_prefix("shrinkage=") {
                cur_shrinkage = v.trim().parse::<f64>().unwrap_or(1.0);
            }
        }

        flush_tree(
            &mut in_tree,
            &mut trees,
            &mut cur_num_leaves,
            &mut cur_split_feature,
            &mut cur_threshold,
            &mut cur_decision_type,
            &mut cur_left_child,
            &mut cur_right_child,
            &mut cur_leaf_value,
            &mut cur_shrinkage,
        )?;

        if trees.is_empty() {
            return Err("LightGBM model contains zero trees".to_string());
        }

        Ok(Self {
            objective,
            average_output,
            init_score,
            trees,
        })
    }

    #[inline]
    pub fn predict_raw(&self, features: &[f64]) -> f64 {
        let mut sum = self.init_score;
        for tree in &self.trees {
            sum += tree.eval(features);
        }
        if self.average_output && !self.trees.is_empty() {
            sum /= self.trees.len() as f64;
        }
        sum
    }

    #[inline]
    pub fn predict_one(&self, features: &[f64]) -> f64 {
        let raw = self.predict_raw(features);
        match self.objective {
            Objective::Identity => raw,
            // LightGBM regression_sqrt inverse link: sign(raw) * raw^2.
            Objective::RegressionSqrt => raw.signum() * raw * raw,
            Objective::Binary => 1.0 / (1.0 + (-raw).exp()),
            Objective::Exp => raw.exp(),
        }
    }

    pub fn predict_batch(&self, rows: &[Vec<f64>], threads: usize) -> Vec<f64> {
        let n = rows.len();
        if n == 0 {
            return Vec::new();
        }
        let n_threads = threads.max(1).min(n);
        if n_threads <= 1 || n < 4 {
            return rows.iter().map(|r| self.predict_one(r)).collect();
        }

        let mut out = vec![0.0f64; n];
        let chunk_size = (n + n_threads - 1) / n_threads;
        std::thread::scope(|s| {
            for (ci, out_chunk) in out.chunks_mut(chunk_size).enumerate() {
                let start = ci * chunk_size;
                let in_chunk = &rows[start..start + out_chunk.len()];
                s.spawn(move || {
                    for (dst, row) in out_chunk.iter_mut().zip(in_chunk.iter()) {
                        *dst = self.predict_one(row);
                    }
                });
            }
        });
        out
    }
}

fn parse_vec_usize(s: &str) -> Result<Vec<usize>, String> {
    s.split_whitespace()
        .map(|tok| {
            tok.parse::<usize>()
                .map_err(|e| format!("Invalid usize '{}': {}", tok, e))
        })
        .collect()
}

fn parse_vec_u8(s: &str) -> Result<Vec<u8>, String> {
    s.split_whitespace()
        .map(|tok| {
            tok.parse::<u8>()
                .map_err(|e| format!("Invalid u8 '{}': {}", tok, e))
        })
        .collect()
}

fn parse_vec_i32(s: &str) -> Result<Vec<i32>, String> {
    s.split_whitespace()
        .map(|tok| {
            tok.parse::<i32>()
                .map_err(|e| format!("Invalid i32 '{}': {}", tok, e))
        })
        .collect()
}

fn parse_vec_f64(s: &str) -> Result<Vec<f64>, String> {
    s.split_whitespace()
        .map(|tok| {
            tok.parse::<f64>()
                .map_err(|e| format!("Invalid f64 '{}': {}", tok, e))
        })
        .collect()
}
