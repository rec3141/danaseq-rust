//! Recursive-descent Boolean expression parser and exact step-wise evaluator
//! for KEGG MODULE definitions (` `, `,`, `+`, `-`, nested `(...)`, `--`, multi-line).

use std::collections::HashSet;

/// Compact KO presence set supporting O(1) bit-test for `K\d{5}` and fallback
/// hash lookup for arbitrary gene/family identifiers.
#[derive(Debug, Default, Clone)]
pub struct KoSet {
    bits: Vec<u64>,
    other: HashSet<String>,
    count: usize,
}

impl KoSet {
    pub fn new() -> Self {
        Self::default()
    }

    /// Parses `K00001`..`K99999` into its numeric suffix.
    #[inline]
    pub fn parse_ko_num(s: &str) -> Option<u32> {
        let b = s.as_bytes();
        if b.len() == 6 && b[0] == b'K' && b[1..].iter().all(|c| c.is_ascii_digit()) {
            let v = (b[1] - b'0') as u32 * 10000
                + (b[2] - b'0') as u32 * 1000
                + (b[3] - b'0') as u32 * 100
                + (b[4] - b'0') as u32 * 10
                + (b[5] - b'0') as u32;
            Some(v)
        } else {
            None
        }
    }

    pub fn insert(&mut self, raw: &str) {
        let s = raw.trim();
        let s = s.strip_prefix("ko:").unwrap_or(s);
        if s.is_empty() {
            return;
        }
        if let Some(num) = Self::parse_ko_num(s) {
            let word = (num as usize) >> 6;
            let mask = 1u64 << (num & 63);
            if word >= self.bits.len() {
                self.bits.resize(word + 1, 0);
            }
            if (self.bits[word] & mask) == 0 {
                self.bits[word] |= mask;
                self.count += 1;
            }
        } else if self.other.insert(s.to_owned()) {
            self.count += 1;
        }
    }

    #[inline]
    pub fn contains_num(&self, num: u32) -> bool {
        let word = (num as usize) >> 6;
        if word < self.bits.len() {
            (self.bits[word] & (1u64 << (num & 63))) != 0
        } else {
            false
        }
    }

    #[inline]
    pub fn contains(&self, raw: &str) -> bool {
        if let Some(num) = Self::parse_ko_num(raw) {
            self.contains_num(num)
        } else {
            self.other.contains(raw)
        }
    }

    pub fn is_empty(&self) -> bool {
        self.count == 0
    }
}

/// Complex subunit evaluation strategy for `+` obligate complexes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ComplexMode {
    /// Strict obligate AND: a complex step is satisfied (1/1) iff all required (`+`) subunits are satisfied.
    Strict,
    /// Fractional credit: a complex step scores `present_required / total_required` subunits.
    Fractional,
}

/// Abstract syntax tree for KEGG module Boolean definitions.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum KeggExpr {
    /// Standard KEGG Orthology identifier (`K\d{5}`).
    Ko(u32),
    /// Non-standard identifier fallback.
    Symbol(String),
    /// Unassigned reaction gap (`--`); cannot be satisfied by any KO.
    Gap,
    /// Optional / non-essential subunit or step (`-expr`).
    Optional(Box<KeggExpr>),
    /// Obligate multi-subunit enzyme complex (`A+B+C-D`).
    Complex {
        required: Vec<KeggExpr>,
        optional: Vec<KeggExpr>,
    },
    /// Sequential pathway steps (`S1 S2 ... Sn`, AND across steps).
    Seq(Vec<KeggExpr>),
    /// Alternative routes or isoenzymes (`A,B,...`, OR maximizing completeness).
    Or(Vec<KeggExpr>),
}

/// Exact evaluation summary for a KEGG module definition against a KO set.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ModuleEval {
    pub steps_present: f64,
    pub total_steps: u32,
    pub completeness: f64,
}

impl KeggExpr {
    /// Parses a KEGG module definition string (single-line or multi-line).
    pub fn parse(def: &str) -> Result<Self, String> {
        let lines: Vec<&str> = def
            .lines()
            .map(|l| l.trim())
            .filter(|l| !l.is_empty())
            .collect();
        if lines.is_empty() {
            return Err("Empty KEGG module definition".to_string());
        }
        if lines.len() == 1 {
            let mut p = Parser::new(lines[0]);
            let expr = p.parse_or()?;
            p.skip_ws();
            if !p.is_eof() {
                return Err(format!(
                    "Unexpected trailing token at byte {} in '{}'",
                    p.pos, lines[0]
                ));
            }
            Ok(expr)
        } else {
            let mut blocks = Vec::with_capacity(lines.len());
            for line in lines {
                let mut p = Parser::new(line);
                let expr = p.parse_or()?;
                p.skip_ws();
                if !p.is_eof() {
                    return Err(format!(
                        "Unexpected trailing token at byte {} in '{}'",
                        p.pos, line
                    ));
                }
                blocks.push(expr);
            }
            Ok(KeggExpr::Seq(blocks))
        }
    }

    /// Evaluates exact step-wise completeness (`steps_present / total_steps`),
    /// maximizing globally over all alternative paths via Pareto-frontier DP.
    pub fn evaluate(&self, kos: &KoSet, mode: ComplexMode) -> ModuleEval {
        let frontier = self.eval_frontier(kos, mode);
        if frontier.is_empty() {
            return ModuleEval {
                steps_present: 0.0,
                total_steps: 0,
                completeness: 0.0,
            };
        }
        let mut best_p = 0.0f64;
        let mut best_t = 0u32;
        let mut best_ratio = -1.0f64;
        for (p, t) in frontier {
            let ratio = if t == 0 { 0.0 } else { p / t as f64 };
            let better = if (ratio - best_ratio).abs() > 1e-12 {
                ratio > best_ratio
            } else if (p - best_p).abs() > 1e-12 {
                p > best_p
            } else {
                t < best_t
            };
            if better {
                best_ratio = ratio;
                best_p = p;
                best_t = t;
            }
        }
        ModuleEval {
            steps_present: best_p,
            total_steps: best_t,
            completeness: if best_t == 0 { 0.0 } else { best_ratio.clamp(0.0, 1.0) },
        }
    }

    /// Returns true iff there exists a completely satisfied path (`completeness == 1.0`).
    pub fn is_satisfied(&self, kos: &KoSet) -> bool {
        match self {
            KeggExpr::Ko(n) => kos.contains_num(*n),
            KeggExpr::Symbol(s) => kos.contains(s),
            KeggExpr::Gap => false,
            KeggExpr::Optional(_) => true,
            KeggExpr::Complex { required, .. } => {
                !required.is_empty() && required.iter().all(|r| r.is_satisfied(kos))
            }
            KeggExpr::Seq(steps) => {
                let mut any_req = false;
                for s in steps {
                    if matches!(s, KeggExpr::Optional(_)) {
                        continue;
                    }
                    any_req = true;
                    if !s.is_satisfied(kos) {
                        return false;
                    }
                }
                any_req
            }
            KeggExpr::Or(alts) => alts.iter().any(|a| a.is_satisfied(kos)),
        }
    }

    /// Computes Pareto frontier of `(max_steps_present, total_steps)` pairs across all
    /// alternative path lengths `total_steps`.
    fn eval_frontier(&self, kos: &KoSet, mode: ComplexMode) -> Vec<(f64, u32)> {
        match self {
            KeggExpr::Ko(n) => {
                let p = if kos.contains_num(*n) { 1.0 } else { 0.0 };
                vec![(p, 1)]
            }
            KeggExpr::Symbol(s) => {
                let p = if kos.contains(s) { 1.0 } else { 0.0 };
                vec![(p, 1)]
            }
            KeggExpr::Gap => vec![(0.0, 1)],
            KeggExpr::Optional(_) => vec![(0.0, 0)],
            KeggExpr::Complex { required, .. } => {
                if required.is_empty() {
                    return vec![(0.0, 0)];
                }
                match mode {
                    ComplexMode::Strict => {
                        let ok = required.iter().all(|r| r.is_satisfied(kos));
                        vec![(if ok { 1.0 } else { 0.0 }, 1)]
                    }
                    ComplexMode::Fractional => {
                        let mut sum_comp = 0.0;
                        for r in required {
                            let ev = r.evaluate(kos, mode);
                            sum_comp += ev.completeness;
                        }
                        vec![(sum_comp / required.len() as f64, 1)]
                    }
                }
            }
            KeggExpr::Seq(steps) => {
                let mut acc: Vec<(f64, u32)> = vec![(0.0, 0)];
                for step in steps {
                    if matches!(step, KeggExpr::Optional(_)) {
                        continue;
                    }
                    let sub = step.eval_frontier(kos, mode);
                    let mut next: Vec<(f64, u32)> = Vec::with_capacity(acc.len() * sub.len());
                    for &(p1, t1) in &acc {
                        for &(p2, t2) in &sub {
                            merge_frontier_entry(&mut next, p1 + p2, t1 + t2);
                        }
                    }
                    acc = next;
                }
                acc
            }
            KeggExpr::Or(alts) => {
                let mut acc: Vec<(f64, u32)> = Vec::new();
                for alt in alts {
                    let sub = alt.eval_frontier(kos, mode);
                    for (p, t) in sub {
                        merge_frontier_entry(&mut acc, p, t);
                    }
                }
                acc
            }
        }
    }

    /// Collects all KO identifiers referenced anywhere in this AST.
    #[cfg(test)]
    pub fn collect_kos(&self, out: &mut HashSet<String>) {
        match self {
            KeggExpr::Ko(n) => {
                out.insert(format!("K{n:05}"));
            }
            KeggExpr::Symbol(s) => {
                out.insert(s.clone());
            }
            KeggExpr::Gap => {}
            KeggExpr::Optional(inner) => inner.collect_kos(out),
            KeggExpr::Complex { required, optional } => {
                for r in required {
                    r.collect_kos(out);
                }
                for o in optional {
                    o.collect_kos(out);
                }
            }
            KeggExpr::Seq(items) | KeggExpr::Or(items) => {
                for it in items {
                    it.collect_kos(out);
                }
            }
        }
    }
}

#[inline]
fn merge_frontier_entry(vec: &mut Vec<(f64, u32)>, p: f64, t: u32) {
    for entry in vec.iter_mut() {
        if entry.1 == t {
            if p > entry.0 {
                entry.0 = p;
            }
            return;
        }
    }
    vec.push((p, t));
}

struct Parser<'a> {
    src: &'a [u8],
    pos: usize,
}

impl<'a> Parser<'a> {
    fn new(input: &'a str) -> Self {
        Self {
            src: input.as_bytes(),
            pos: 0,
        }
    }

    #[inline]
    fn is_eof(&self) -> bool {
        self.pos >= self.src.len()
    }

    #[inline]
    fn peek(&self) -> Option<u8> {
        self.src.get(self.pos).copied()
    }

    #[inline]
    fn skip_ws(&mut self) {
        while let Some(b) = self.peek() {
            if b.is_ascii_whitespace() {
                self.pos += 1;
            } else {
                break;
            }
        }
    }

    /// `OrExpr := SeqExpr (',' SeqExpr)*`
    fn parse_or(&mut self) -> Result<KeggExpr, String> {
        let first = self.parse_seq()?;
        let mut alts = Vec::new();
        loop {
            self.skip_ws();
            if self.peek() == Some(b',') {
                self.pos += 1;
                if alts.is_empty() {
                    alts.push(first.clone());
                }
                alts.push(self.parse_seq()?);
            } else {
                break;
            }
        }
        if alts.is_empty() {
            Ok(first)
        } else {
            Ok(KeggExpr::Or(alts))
        }
    }

    /// `SeqExpr := ComplexExpr (WS ComplexExpr)*`
    fn parse_seq(&mut self) -> Result<KeggExpr, String> {
        self.skip_ws();
        let mut steps = Vec::new();
        while !self.is_eof() {
            match self.peek() {
                Some(b')') | Some(b',') | None => break,
                _ => {
                    steps.push(self.parse_complex()?);
                    self.skip_ws();
                }
            }
        }
        match steps.len() {
            0 => Err(format!("Expected expression at byte {}", self.pos)),
            1 => Ok(steps.pop().unwrap()),
            _ => Ok(KeggExpr::Seq(steps)),
        }
    }

    /// `ComplexExpr := Primary (('+' Primary) | ('-' Primary))*`
    fn parse_complex(&mut self) -> Result<KeggExpr, String> {
        self.skip_ws();
        // Leading `-` marks a standalone optional subunit/step.
        if self.peek() == Some(b'-') {
            if self.src.get(self.pos + 1) == Some(&b'-')
                && !self
                    .src
                    .get(self.pos + 2)
                    .map(|b| b.is_ascii_alphanumeric() || *b == b'_')
                    .unwrap_or(false)
            {
                self.pos += 2;
                return Ok(KeggExpr::Gap);
            }
            self.pos += 1;
            let inner = self.parse_primary()?;
            return Ok(KeggExpr::Optional(Box::new(inner)));
        }

        let first = self.parse_primary()?;
        let mut required = Vec::new();
        let mut optional = Vec::new();
        let mut is_complex = false;

        loop {
            // `+` and `-` bind tightly within a complex (also tolerate spaces around `+`).
            let saved = self.pos;
            self.skip_ws();
            match self.peek() {
                Some(b'+') => {
                    self.pos += 1;
                    self.skip_ws();
                    if !is_complex {
                        required.push(first.clone());
                        is_complex = true;
                    }
                    required.push(self.parse_primary()?);
                }
                Some(b'-') if self.pos == saved => {
                    // Tightly attached `-subunit` inside complex (no leading space).
                    self.pos += 1;
                    if !is_complex {
                        required.push(first.clone());
                        is_complex = true;
                    }
                    optional.push(self.parse_primary()?);
                }
                _ => {
                    self.pos = saved;
                    break;
                }
            }
        }

        if is_complex {
            Ok(KeggExpr::Complex { required, optional })
        } else {
            Ok(first)
        }
    }

    /// `Primary := '(' OrExpr ')' | '--' | IDENT`
    fn parse_primary(&mut self) -> Result<KeggExpr, String> {
        self.skip_ws();
        match self.peek() {
            Some(b'(') => {
                self.pos += 1;
                let expr = self.parse_or()?;
                self.skip_ws();
                if self.peek() != Some(b')') {
                    return Err(format!("Expected ')' at byte {}", self.pos));
                }
                self.pos += 1;
                Ok(expr)
            }
            Some(b'-') => {
                if self.src.get(self.pos + 1) == Some(&b'-') {
                    self.pos += 2;
                    Ok(KeggExpr::Gap)
                } else {
                    self.pos += 1;
                    let inner = self.parse_primary()?;
                    Ok(KeggExpr::Optional(Box::new(inner)))
                }
            }
            Some(_) => {
                let start = self.pos;
                while let Some(b) = self.peek() {
                    if b.is_ascii_alphanumeric() || b == b'_' || b == b'.' || b == b':' {
                        self.pos += 1;
                    } else {
                        break;
                    }
                }
                if self.pos == start {
                    return Err(format!(
                        "Unexpected character '{}' at byte {}",
                        self.src[self.pos] as char, self.pos
                    ));
                }
                let tok = std::str::from_utf8(&self.src[start..self.pos])
                    .map_err(|_| "Invalid UTF-8 in KEGG definition".to_string())?;
                let tok = tok.strip_prefix("ko:").unwrap_or(tok);
                if let Some(num) = KoSet::parse_ko_num(tok) {
                    Ok(KeggExpr::Ko(num))
                } else {
                    Ok(KeggExpr::Symbol(tok.to_owned()))
                }
            }
            None => Err(format!("Unexpected end of input at byte {}", self.pos)),
        }
    }
}
