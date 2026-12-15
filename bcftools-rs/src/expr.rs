//! Recursive-descent boolean filter expression parser and evaluator for `-i` and `-e`.

use std::io;

use crate::vcf::{
    classify_allele, info_get_str, parse_gt_alleles, sample_sub, SiteTypes, VcfRecordRef,
};

#[derive(Clone, Debug, PartialEq)]
enum Token {
    LParen,
    RParen,
    And,
    Or,
    SameAnd,
    SameOr,
    Not,
    Eq,
    Ne,
    Lt,
    Le,
    Gt,
    Ge,
    Match,
    NotMatch,
    Plus,
    Minus,
    Star,
    Slash,
    Comma,
    Number(f64),
    Str(String),
    Ident(String),
}

fn tokenize(input: &str) -> io::Result<Vec<Token>> {
    let bytes = input.as_bytes();
    let mut i = 0usize;
    let mut out = Vec::new();
    while i < bytes.len() {
        let b = bytes[i];
        if b.is_ascii_whitespace() {
            i += 1;
            continue;
        }
        match b {
            b'(' => {
                out.push(Token::LParen);
                i += 1;
            }
            b')' => {
                out.push(Token::RParen);
                i += 1;
            }
            b',' => {
                out.push(Token::Comma);
                i += 1;
            }
            b'+' => {
                out.push(Token::Plus);
                i += 1;
            }
            b'*' => {
                out.push(Token::Star);
                i += 1;
            }
            b'/' => {
                out.push(Token::Slash);
                i += 1;
            }
            b'&' => {
                if i + 1 < bytes.len() && bytes[i + 1] == b'&' {
                    out.push(Token::And);
                    i += 2;
                } else {
                    out.push(Token::SameAnd);
                    i += 1;
                }
            }
            b'|' => {
                if i + 1 < bytes.len() && bytes[i + 1] == b'|' {
                    out.push(Token::Or);
                    i += 2;
                } else {
                    out.push(Token::SameOr);
                    i += 1;
                }
            }
            b'!' => {
                if i + 1 < bytes.len() && bytes[i + 1] == b'=' {
                    out.push(Token::Ne);
                    i += 2;
                } else if i + 1 < bytes.len() && bytes[i + 1] == b'~' {
                    out.push(Token::NotMatch);
                    i += 2;
                } else {
                    out.push(Token::Not);
                    i += 1;
                }
            }
            b'=' => {
                if i + 1 < bytes.len() && bytes[i + 1] == b'=' {
                    out.push(Token::Eq);
                    i += 2;
                } else {
                    out.push(Token::Eq);
                    i += 1;
                }
            }
            b'~' => {
                out.push(Token::Match);
                i += 1;
            }
            b'<' => {
                if i + 1 < bytes.len() && bytes[i + 1] == b'=' {
                    out.push(Token::Le);
                    i += 2;
                } else {
                    out.push(Token::Lt);
                    i += 1;
                }
            }
            b'>' => {
                if i + 1 < bytes.len() && bytes[i + 1] == b'=' {
                    out.push(Token::Ge);
                    i += 2;
                } else {
                    out.push(Token::Gt);
                    i += 1;
                }
            }
            b'"' | b'\'' => {
                let quote = b;
                i += 1;
                let mut s = String::new();
                while i < bytes.len() && bytes[i] != quote {
                    if bytes[i] == b'\\' && i + 1 < bytes.len() {
                        i += 1;
                    }
                    s.push(bytes[i] as char);
                    i += 1;
                }
                if i >= bytes.len() {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!("unterminated string literal in expression: {input}"),
                    ));
                }
                i += 1;
                out.push(Token::Str(s));
            }
            b'-' => {
                // Distinguish unary negative number from binary subtraction.
                let unary = out.is_empty()
                    || matches!(
                        out.last(),
                        Some(
                            Token::LParen
                                | Token::And
                                | Token::Or
                                | Token::SameAnd
                                | Token::SameOr
                                | Token::Not
                                | Token::Eq
                                | Token::Ne
                                | Token::Lt
                                | Token::Le
                                | Token::Gt
                                | Token::Ge
                                | Token::Plus
                                | Token::Minus
                                | Token::Star
                                | Token::Slash
                                | Token::Comma
                        )
                    );
                if unary && i + 1 < bytes.len() && (bytes[i + 1].is_ascii_digit() || bytes[i + 1] == b'.') {
                    let start = i;
                    i += 1;
                    while i < bytes.len()
                        && (bytes[i].is_ascii_digit()
                            || bytes[i] == b'.'
                            || bytes[i] == b'e'
                            || bytes[i] == b'E'
                            || ((bytes[i] == b'+' || bytes[i] == b'-')
                                && i > start + 1
                                && matches!(bytes[i - 1], b'e' | b'E')))
                    {
                        i += 1;
                    }
                    let num_s = &input[start..i];
                    let val = num_s.parse::<f64>().map_err(|_| {
                        io::Error::new(
                            io::ErrorKind::InvalidInput,
                            format!("invalid number '{num_s}' in expression"),
                        )
                    })?;
                    out.push(Token::Number(val));
                } else {
                    out.push(Token::Minus);
                    i += 1;
                }
            }
            b'0'..=b'9' => {
                let start = i;
                while i < bytes.len()
                    && (bytes[i].is_ascii_digit()
                        || bytes[i] == b'.'
                        || bytes[i] == b'e'
                        || bytes[i] == b'E'
                        || ((bytes[i] == b'+' || bytes[i] == b'-')
                            && i > start
                            && matches!(bytes[i - 1], b'e' | b'E')))
                {
                    i += 1;
                }
                let num_s = &input[start..i];
                let val = num_s.parse::<f64>().map_err(|_| {
                    io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!("invalid number '{num_s}' in expression"),
                    )
                })?;
                out.push(Token::Number(val));
            }
            b'A'..=b'Z' | b'a'..=b'z' | b'_' | b'%' | b'.' => {
                let start = i;
                let mut in_bracket = false;
                while i < bytes.len() {
                    let c = bytes[i];
                    if c == b'[' {
                        in_bracket = true;
                        i += 1;
                    } else if c == b']' && in_bracket {
                        in_bracket = false;
                        i += 1;
                    } else if in_bracket
                        && (c.is_ascii_alphanumeric() || matches!(c, b':' | b'*' | b'-' | b','))
                    {
                        i += 1;
                    } else if c.is_ascii_alphanumeric() || matches!(c, b'_' | b'.' | b':') {
                        i += 1;
                    } else if c == b'/' {
                        // Keep `INFO/TAG` and `FMT/TAG` as single field identifiers.
                        let prefix = &input[start..i];
                        if prefix.eq_ignore_ascii_case("INFO")
                            || prefix.eq_ignore_ascii_case("FMT")
                            || prefix.eq_ignore_ascii_case("FORMAT")
                        {
                            i += 1;
                        } else {
                            break;
                        }
                    } else {
                        break;
                    }
                }
                let ident = &input[start..i];
                if ident.eq_ignore_ascii_case("and") {
                    out.push(Token::And);
                } else if ident.eq_ignore_ascii_case("or") {
                    out.push(Token::Or);
                } else {
                    out.push(Token::Ident(ident.to_string()));
                }
            }
            other => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("unexpected character '{}' in expression: {input}", other as char),
                ));
            }
        }
    }
    Ok(out)
}

#[derive(Clone, Copy, Debug)]
enum CmpOp {
    Eq,
    Ne,
    Lt,
    Le,
    Gt,
    Ge,
    Match,
    NotMatch,
}

#[derive(Clone, Copy, Debug)]
enum ArithOp {
    Add,
    Sub,
    Mul,
    Div,
}

#[derive(Clone, Copy, Debug)]
enum AggFn {
    Min,
    Max,
    Avg,
    Sum,
    Strlen,
}

#[derive(Clone, Debug)]
enum FieldRef {
    Qual,
    Pos,
    Chrom,
    Id,
    Ref,
    Alt,
    Filter,
    Type,
    NAlt,
    Ilen,
    Info {
        tag: String,
        idx: Option<usize>,
    },
    Fmt {
        tag: String,
        sample_idx: Option<usize>,
        val_idx: Option<usize>,
    },
    Auto {
        tag: String,
        sample_idx: Option<usize>,
        val_idx: Option<usize>,
    },
}

#[derive(Clone, Debug)]
enum ValExpr {
    Num(f64),
    Str(String),
    Field(FieldRef),
    Func(AggFn, Box<ValExpr>),
    Arith(ArithOp, Box<ValExpr>, Box<ValExpr>),
}

#[derive(Clone, Debug)]
enum BoolExpr {
    Or(Box<BoolExpr>, Box<BoolExpr>),
    SameOr(Box<BoolExpr>, Box<BoolExpr>),
    And(Box<BoolExpr>, Box<BoolExpr>),
    SameAnd(Box<BoolExpr>, Box<BoolExpr>),
    Not(Box<BoolExpr>),
    Cmp(CmpOp, ValExpr, ValExpr),
    Truthy(ValExpr),
}

/// Compiled boolean filter expression for `-i` / `-e`.
#[derive(Clone, Debug)]
pub struct FilterExpr {
    root: BoolExpr,
}

impl FilterExpr {
    /// Parses a bcftools-style filter expression into a reusable AST.
    pub fn parse(input: &str) -> io::Result<Self> {
        let tokens = tokenize(input)?;
        if tokens.is_empty() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "empty filter expression",
            ));
        }
        let mut p = Parser { tokens, pos: 0 };
        let root = p.parse_or()?;
        if p.pos < p.tokens.len() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("unexpected trailing token {:?} in expression '{input}'", p.tokens[p.pos]),
            ));
        }
        Ok(Self { root })
    }

    /// Evaluates the expression against a parsed VCF record.
    #[inline]
    pub fn eval(&self, rec: &VcfRecordRef<'_>) -> bool {
        eval_bool(&self.root, rec, None)
    }
}

struct Parser {
    tokens: Vec<Token>,
    pos: usize,
}

impl Parser {
    fn peek(&self) -> Option<&Token> {
        self.tokens.get(self.pos)
    }

    fn next(&mut self) -> Option<Token> {
        if self.pos < self.tokens.len() {
            let t = self.tokens[self.pos].clone();
            self.pos += 1;
            Some(t)
        } else {
            None
        }
    }

    fn parse_or(&mut self) -> io::Result<BoolExpr> {
        let mut left = self.parse_same_or()?;
        while matches!(self.peek(), Some(Token::Or)) {
            self.next();
            let right = self.parse_same_or()?;
            left = BoolExpr::Or(Box::new(left), Box::new(right));
        }
        Ok(left)
    }

    fn parse_same_or(&mut self) -> io::Result<BoolExpr> {
        let mut left = self.parse_and()?;
        while matches!(self.peek(), Some(Token::SameOr)) {
            self.next();
            let right = self.parse_and()?;
            left = BoolExpr::SameOr(Box::new(left), Box::new(right));
        }
        Ok(left)
    }

    fn parse_and(&mut self) -> io::Result<BoolExpr> {
        let mut left = self.parse_same_and()?;
        while matches!(self.peek(), Some(Token::And)) {
            self.next();
            let right = self.parse_same_and()?;
            left = BoolExpr::And(Box::new(left), Box::new(right));
        }
        Ok(left)
    }

    fn parse_same_and(&mut self) -> io::Result<BoolExpr> {
        let mut left = self.parse_not()?;
        while matches!(self.peek(), Some(Token::SameAnd)) {
            self.next();
            let right = self.parse_not()?;
            left = BoolExpr::SameAnd(Box::new(left), Box::new(right));
        }
        Ok(left)
    }

    fn parse_not(&mut self) -> io::Result<BoolExpr> {
        if matches!(self.peek(), Some(Token::Not)) {
            self.next();
            let inner = self.parse_not()?;
            return Ok(BoolExpr::Not(Box::new(inner)));
        }
        self.parse_atom()
    }

    fn parse_atom(&mut self) -> io::Result<BoolExpr> {
        if matches!(self.peek(), Some(Token::LParen)) {
            // Disambiguate parenthesized boolean expression `(A && B)` vs arithmetic `(DP+1)>5`.
            let saved = self.pos;
            self.next();
            if let Ok(inner) = self.parse_or() {
                if matches!(self.peek(), Some(Token::RParen)) {
                    self.next();
                    // If followed by comparison or arithmetic operator, backtrack to parse as value.
                    if !matches!(
                        self.peek(),
                        Some(
                            Token::Eq
                                | Token::Ne
                                | Token::Lt
                                | Token::Le
                                | Token::Gt
                                | Token::Ge
                                | Token::Match
                                | Token::NotMatch
                                | Token::Plus
                                | Token::Minus
                                | Token::Star
                                | Token::Slash
                        )
                    ) {
                        return Ok(inner);
                    }
                }
            }
            self.pos = saved;
        }

        let lhs = self.parse_add()?;
        let op = match self.peek() {
            Some(Token::Eq) => Some(CmpOp::Eq),
            Some(Token::Ne) => Some(CmpOp::Ne),
            Some(Token::Lt) => Some(CmpOp::Lt),
            Some(Token::Le) => Some(CmpOp::Le),
            Some(Token::Gt) => Some(CmpOp::Gt),
            Some(Token::Ge) => Some(CmpOp::Ge),
            Some(Token::Match) => Some(CmpOp::Match),
            Some(Token::NotMatch) => Some(CmpOp::NotMatch),
            _ => None,
        };
        if let Some(cmp_op) = op {
            self.next();
            let rhs = self.parse_add()?;
            Ok(BoolExpr::Cmp(cmp_op, lhs, rhs))
        } else {
            Ok(BoolExpr::Truthy(lhs))
        }
    }

    fn parse_add(&mut self) -> io::Result<ValExpr> {
        let mut left = self.parse_mul()?;
        loop {
            let op = match self.peek() {
                Some(Token::Plus) => ArithOp::Add,
                Some(Token::Minus) => ArithOp::Sub,
                _ => break,
            };
            self.next();
            let right = self.parse_mul()?;
            left = ValExpr::Arith(op, Box::new(left), Box::new(right));
        }
        Ok(left)
    }

    fn parse_mul(&mut self) -> io::Result<ValExpr> {
        let mut left = self.parse_primary()?;
        loop {
            let op = match self.peek() {
                Some(Token::Star) => ArithOp::Mul,
                Some(Token::Slash) => ArithOp::Div,
                _ => break,
            };
            self.next();
            let right = self.parse_primary()?;
            left = ValExpr::Arith(op, Box::new(left), Box::new(right));
        }
        Ok(left)
    }

    fn parse_primary(&mut self) -> io::Result<ValExpr> {
        match self.next() {
            Some(Token::Number(n)) => Ok(ValExpr::Num(n)),
            Some(Token::Str(s)) => Ok(ValExpr::Str(s)),
            Some(Token::LParen) => {
                let inner = self.parse_add()?;
                if !matches!(self.next(), Some(Token::RParen)) {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "expected ')' in expression",
                    ));
                }
                Ok(inner)
            }
            Some(Token::Ident(name)) => {
                if matches!(self.peek(), Some(Token::LParen)) {
                    self.next();
                    let arg = self.parse_add()?;
                    if !matches!(self.next(), Some(Token::RParen)) {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidInput,
                            format!("expected ')' after function {name}(...)"),
                        ));
                    }
                    let f = match name.to_ascii_uppercase().as_str() {
                        "MIN" => AggFn::Min,
                        "MAX" => AggFn::Max,
                        "AVG" | "MEAN" => AggFn::Avg,
                        "SUM" => AggFn::Sum,
                        "STRLEN" => AggFn::Strlen,
                        _ => {
                            return Err(io::Error::new(
                                io::ErrorKind::InvalidInput,
                                format!("unsupported function '{name}' in filter expression"),
                            ));
                        }
                    };
                    return Ok(ValExpr::Func(f, Box::new(arg)));
                }
                Ok(ValExpr::Field(parse_field_ref(&name)?))
            }
            other => Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("unexpected token {other:?} in expression"),
            )),
        }
    }
}

fn parse_opt_index(s: &str) -> io::Result<Option<usize>> {
    let t = s.trim();
    if t.is_empty() || t == "*" {
        Ok(None)
    } else {
        t.parse::<usize>().map(Some).map_err(|_| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("invalid subscript index '{t}'"),
            )
        })
    }
}

/// Parses `TAG`, `TAG[i]`, or `TAG[i:j]` into `(tag, first_idx, second_idx, has_colon)`.
fn split_tag_subscripts(raw: &str) -> io::Result<(String, Option<usize>, Option<usize>, bool)> {
    if let Some(lb) = raw.find('[') {
        let rb = raw[lb..].find(']').ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("unclosed '[' subscript in '{raw}'"),
            )
        })?;
        let tag = raw[..lb].to_string();
        let inside = &raw[lb + 1..lb + rb];
        if let Some((left, right)) = inside.split_once(':') {
            let a = parse_opt_index(left)?;
            let b = parse_opt_index(right)?;
            return Ok((tag, a, b, true));
        }
        let a = parse_opt_index(inside)?;
        return Ok((tag, a, None, false));
    }
    Ok((raw.to_string(), None, None, false))
}

fn parse_field_ref(name: &str) -> io::Result<FieldRef> {
    let trimmed = name.trim_start_matches('%');
    if let Some(rest) = trimmed
        .strip_prefix("INFO/")
        .or_else(|| trimmed.strip_prefix("info/"))
    {
        let (tag, a, b, has_colon) = split_tag_subscripts(rest)?;
        let idx = if has_colon { b } else { a };
        return Ok(FieldRef::Info { tag, idx });
    }
    if let Some(rest) = trimmed
        .strip_prefix("FMT/")
        .or_else(|| trimmed.strip_prefix("fmt/"))
        .or_else(|| trimmed.strip_prefix("FORMAT/"))
        .or_else(|| trimmed.strip_prefix("format/"))
    {
        let (tag, sample_idx, val_idx, _) = split_tag_subscripts(rest)?;
        return Ok(FieldRef::Fmt {
            tag,
            sample_idx,
            val_idx,
        });
    }
    Ok(match trimmed.to_ascii_uppercase().as_str() {
        "QUAL" => FieldRef::Qual,
        "POS" => FieldRef::Pos,
        "CHROM" => FieldRef::Chrom,
        "ID" => FieldRef::Id,
        "REF" => FieldRef::Ref,
        "ALT" => FieldRef::Alt,
        "FILTER" => FieldRef::Filter,
        "TYPE" => FieldRef::Type,
        "N_ALT" => FieldRef::NAlt,
        "ILEN" => FieldRef::Ilen,
        _ => {
            let (tag, sample_idx, val_idx, _) = split_tag_subscripts(trimmed)?;
            FieldRef::Auto {
                tag,
                sample_idx,
                val_idx,
            }
        }
    })
}

#[derive(Clone, Debug)]
enum Value {
    Missing,
    Flag(bool),
    Num(f64),
    Nums(Vec<f64>),
    Str(String),
    Strs(Vec<String>),
}

impl Value {
    fn as_nums(&self) -> Vec<f64> {
        match self {
            Value::Num(x) => vec![*x],
            Value::Nums(v) => v.clone(),
            Value::Str(s) => s.parse::<f64>().ok().into_iter().collect(),
            Value::Strs(vs) => vs.iter().filter_map(|s| s.parse::<f64>().ok()).collect(),
            _ => Vec::new(),
        }
    }

    fn as_strs(&self) -> Vec<String> {
        match self {
            Value::Str(s) => vec![s.clone()],
            Value::Strs(v) => v.clone(),
            Value::Num(x) => vec![format!("{x}")],
            Value::Nums(vs) => vs.iter().map(|x| format!("{x}")).collect(),
            _ => Vec::new(),
        }
    }
}

fn parse_csv_value(raw: &str, idx: Option<usize>) -> Value {
    if raw == "." || raw.is_empty() {
        return Value::Missing;
    }
    if let Some(i) = idx {
        match raw.split(',').nth(i) {
            Some(tok) if tok != "." && !tok.is_empty() => {
                if let Ok(n) = tok.parse::<f64>() {
                    Value::Num(n)
                } else {
                    Value::Str(tok.to_string())
                }
            }
            _ => Value::Missing,
        }
    } else if raw.contains(',') {
        let mut nums = Vec::new();
        let mut all_num = true;
        let mut strs = Vec::new();
        for tok in raw.split(',') {
            if tok == "." || tok.is_empty() {
                continue;
            }
            if let Ok(n) = tok.parse::<f64>() {
                nums.push(n);
            } else {
                all_num = false;
            }
            strs.push(tok.to_string());
        }
        if strs.is_empty() {
            Value::Missing
        } else if all_num {
            Value::Nums(nums)
        } else {
            Value::Strs(strs)
        }
    } else if let Ok(n) = raw.parse::<f64>() {
        Value::Num(n)
    } else {
        Value::Str(raw.to_string())
    }
}

fn eval_fmt_tag(
    rec: &VcfRecordRef<'_>,
    tag: &str,
    sample_sub_idx: Option<usize>,
    val_idx: Option<usize>,
    active_sample: Option<usize>,
) -> Value {
    let fidx = match rec.format_idx(tag) {
        Some(i) => i,
        None => return Value::Missing,
    };
    let target_sample = sample_sub_idx.or(active_sample);
    let mut nums = Vec::new();
    let mut strs = Vec::new();
    let mut all_num = true;

    let mut push_sample = |s: &str| {
        let Some(field) = sample_sub(s, fidx) else {
            return;
        };
        if field == "." || field.is_empty() {
            return;
        }
        if let Some(sub_i) = val_idx {
            if let Some(tok) = field.split(',').nth(sub_i) {
                if tok != "." && !tok.is_empty() {
                    if let Ok(n) = tok.parse::<f64>() {
                        nums.push(n);
                    } else {
                        all_num = false;
                    }
                    strs.push(tok.to_string());
                }
            }
        } else {
            for tok in field.split(',') {
                if tok == "." || tok.is_empty() {
                    continue;
                }
                if let Ok(n) = tok.parse::<f64>() {
                    nums.push(n);
                } else {
                    all_num = false;
                }
                strs.push(tok.to_string());
            }
        }
    };

    if let Some(si) = target_sample {
        if let Some(s) = rec.samples_iter().nth(si) {
            push_sample(s);
        }
    } else {
        for s in rec.samples_iter() {
            push_sample(s);
        }
    }

    if strs.is_empty() {
        Value::Missing
    } else if all_num {
        Value::Nums(nums)
    } else {
        Value::Strs(strs)
    }
}

fn eval_field(f: &FieldRef, rec: &VcfRecordRef<'_>, active_sample: Option<usize>) -> Value {
    match f {
        FieldRef::Qual => match rec.qual {
            Some(q) => Value::Num(q),
            None => Value::Missing,
        },
        FieldRef::Pos => Value::Num(rec.pos as f64),
        FieldRef::Chrom => Value::Str(rec.chrom.to_string()),
        FieldRef::Id => {
            if rec.id == "." {
                Value::Missing
            } else {
                Value::Str(rec.id.to_string())
            }
        }
        FieldRef::Ref => Value::Str(rec.ref_allele.to_string()),
        FieldRef::Alt => {
            if rec.alt_raw == "." {
                Value::Missing
            } else if rec.alt_raw.contains(',') {
                Value::Strs(rec.alt_raw.split(',').map(|s| s.to_string()).collect())
            } else {
                Value::Str(rec.alt_raw.to_string())
            }
        }
        FieldRef::Filter => {
            if rec.filter.contains(';') {
                Value::Strs(rec.filter.split(';').map(|s| s.to_string()).collect())
            } else {
                Value::Str(rec.filter.to_string())
            }
        }
        FieldRef::Type => {
            let st = rec.site_types();
            let mut v = Vec::new();
            if st.has(SiteTypes::SNP) {
                v.push("snp".to_string());
            }
            if st.has(SiteTypes::INDEL) {
                v.push("indel".to_string());
            }
            if st.has(SiteTypes::MNP) {
                v.push("mnp".to_string());
            }
            if st.has(SiteTypes::OTHER) {
                v.push("other".to_string());
            }
            if st.has(SiteTypes::REF) && v.is_empty() {
                v.push("ref".to_string());
            }
            Value::Strs(v)
        }
        FieldRef::NAlt => Value::Num(rec.n_alt() as f64),
        FieldRef::Ilen => {
            if rec.alt_raw == "." {
                return Value::Missing;
            }
            let rlen = rec.ref_allele.len() as isize;
            let lens: Vec<f64> = rec
                .alt_raw
                .split(',')
                .filter(|a| classify_allele(rec.ref_allele.as_bytes(), a.as_bytes()) != crate::vcf::VariantType::Other)
                .map(|a| (a.len() as isize - rlen) as f64)
                .collect();
            if lens.is_empty() {
                Value::Missing
            } else {
                Value::Nums(lens)
            }
        }
        FieldRef::Info { tag, idx } => match info_get_str(rec.info, tag) {
            None => Value::Missing,
            Some("") => Value::Flag(true),
            Some(v) => parse_csv_value(v, *idx),
        },
        FieldRef::Fmt {
            tag,
            sample_idx,
            val_idx,
        } => eval_fmt_tag(rec, tag, *sample_idx, *val_idx, active_sample),
        FieldRef::Auto {
            tag,
            sample_idx,
            val_idx,
        } => {
            if tag == "GT" {
                return eval_fmt_tag(rec, "GT", *sample_idx, *val_idx, active_sample);
            }
            match info_get_str(rec.info, tag) {
                Some("") => Value::Flag(true),
                Some(v) => parse_csv_value(v, val_idx.or(*sample_idx)),
                None => eval_fmt_tag(rec, tag, *sample_idx, *val_idx, active_sample),
            }
        }
    }
}

fn eval_val(expr: &ValExpr, rec: &VcfRecordRef<'_>, active_sample: Option<usize>) -> Value {
    match expr {
        ValExpr::Num(n) => Value::Num(*n),
        ValExpr::Str(s) => Value::Str(s.clone()),
        ValExpr::Field(f) => eval_field(f, rec, active_sample),
        ValExpr::Func(func, inner) => {
            // Site-wide aggregates always operate over the full site vector regardless of same-sample `&`/`|` scope.
            let arg_sample = match func {
                AggFn::Strlen => active_sample,
                AggFn::Min | AggFn::Max | AggFn::Sum | AggFn::Avg => None,
            };
            let v = eval_val(inner, rec, arg_sample);
            match func {
                AggFn::Strlen => {
                    let ss = v.as_strs();
                    if ss.is_empty() {
                        Value::Missing
                    } else if ss.len() == 1 {
                        Value::Num(ss[0].len() as f64)
                    } else {
                        Value::Nums(ss.iter().map(|s| s.len() as f64).collect())
                    }
                }
                AggFn::Min => v
                    .as_nums()
                    .into_iter()
                    .reduce(f64::min)
                    .map(Value::Num)
                    .unwrap_or(Value::Missing),
                AggFn::Max => v
                    .as_nums()
                    .into_iter()
                    .reduce(f64::max)
                    .map(Value::Num)
                    .unwrap_or(Value::Missing),
                AggFn::Sum => {
                    let ns = v.as_nums();
                    if ns.is_empty() {
                        Value::Missing
                    } else {
                        Value::Num(ns.iter().sum())
                    }
                }
                AggFn::Avg => {
                    let ns = v.as_nums();
                    if ns.is_empty() {
                        Value::Missing
                    } else {
                        Value::Num(ns.iter().sum::<f64>() / ns.len() as f64)
                    }
                }
            }
        }
        ValExpr::Arith(op, a, b) => {
            let av = eval_val(a, rec, active_sample).as_nums();
            let bv = eval_val(b, rec, active_sample).as_nums();
            if av.is_empty() || bv.is_empty() {
                return Value::Missing;
            }
            let n = av.len().max(bv.len());
            let mut out = Vec::with_capacity(n);
            for i in 0..n {
                let x = av[i % av.len()];
                let y = bv[i % bv.len()];
                let r = match op {
                    ArithOp::Add => x + y,
                    ArithOp::Sub => x - y,
                    ArithOp::Mul => x * y,
                    ArithOp::Div => {
                        if y == 0.0 {
                            continue;
                        }
                        x / y
                    }
                };
                out.push(r);
            }
            if out.is_empty() {
                Value::Missing
            } else if out.len() == 1 {
                Value::Num(out[0])
            } else {
                Value::Nums(out)
            }
        }
    }
}

fn gt_matches_keyword(gt: &str, kw: &str) -> bool {
    if gt == kw {
        return true;
    }
    let alleles = parse_gt_alleles(gt);
    let has_missing = alleles.iter().any(|a| a.is_none());
    let called: Vec<usize> = alleles.iter().filter_map(|&a| a).collect();
    match kw {
        "mis" | "missing" => alleles.is_empty() || alleles.iter().all(|a| a.is_none()),
        "ref" | "RR" => !called.is_empty() && !has_missing && called.iter().all(|&a| a == 0),
        "alt" => called.iter().any(|&a| a > 0),
        "hom" => !called.is_empty() && !has_missing && called.iter().all(|&a| a == called[0]),
        "AA" => {
            !called.is_empty()
                && !has_missing
                && called[0] > 0
                && called.iter().all(|&a| a == called[0])
        }
        "het" => called.len() >= 2 && called.iter().any(|&a| a != called[0]),
        "RA" | "AR" => {
            called.len() >= 2 && called.contains(&0) && called.iter().any(|&a| a > 0)
        }
        _ => false,
    }
}

fn is_gt_field(expr: &ValExpr) -> bool {
    matches!(
        expr,
        ValExpr::Field(FieldRef::Fmt { tag, .. } | FieldRef::Auto { tag, .. }) if tag == "GT"
    )
}

fn eval_cmp(
    op: CmpOp,
    lhs: &ValExpr,
    rhs: &ValExpr,
    rec: &VcfRecordRef<'_>,
    active_sample: Option<usize>,
) -> bool {
    let lv = eval_val(lhs, rec, active_sample);
    let rv = eval_val(rhs, rec, active_sample);

    // Special semantic genotype matching for `GT="het"`, `GT="hom"`, etc.
    if is_gt_field(lhs) {
        if let Value::Str(kw) = &rv {
            let gts = lv.as_strs();
            if gts.is_empty() {
                return kw == "mis" || kw == ".";
            }
            return match op {
                CmpOp::Eq => gts.iter().any(|g| gt_matches_keyword(g, kw)),
                CmpOp::Ne => gts.iter().all(|g| !gt_matches_keyword(g, kw)),
                CmpOp::Match => gts.iter().any(|g| g.contains(kw.as_str())),
                CmpOp::NotMatch => gts.iter().all(|g| !g.contains(kw.as_str())),
                _ => false,
            };
        }
    }

    // Handle explicit comparison against missing literal `"."`.
    if matches!(lv, Value::Missing) {
        if let Value::Str(s) = &rv {
            if s == "." {
                return matches!(op, CmpOp::Eq);
            }
        }
        return false;
    }
    if matches!(rv, Value::Missing) {
        return false;
    }

    // Numeric comparison when both sides parse as numbers.
    let lnums = lv.as_nums();
    let rnums = rv.as_nums();
    if !lnums.is_empty() && !rnums.is_empty() && !matches!(op, CmpOp::Match | CmpOp::NotMatch) {
        let check = |x: f64, y: f64| match op {
            CmpOp::Eq => (x - y).abs() <= 1e-12,
            CmpOp::Ne => (x - y).abs() > 1e-12,
            CmpOp::Lt => x < y,
            CmpOp::Le => x <= y,
            CmpOp::Gt => x > y,
            CmpOp::Ge => x >= y,
            _ => false,
        };
        return match op {
            CmpOp::Ne => lnums
                .iter()
                .all(|&x| rnums.iter().all(|&y| check(x, y))),
            _ => lnums
                .iter()
                .any(|&x| rnums.iter().any(|&y| check(x, y))),
        };
    }

    // String comparison.
    let lstrs = lv.as_strs();
    let rstrs = rv.as_strs();
    if lstrs.is_empty() || rstrs.is_empty() {
        return false;
    }
    match op {
        CmpOp::Eq => lstrs
            .iter()
            .any(|a| rstrs.iter().any(|b| a.eq_ignore_ascii_case(b))),
        CmpOp::Ne => lstrs
            .iter()
            .all(|a| rstrs.iter().all(|b| !a.eq_ignore_ascii_case(b))),
        CmpOp::Match => lstrs
            .iter()
            .any(|a| rstrs.iter().any(|b| a.contains(b.as_str()))),
        CmpOp::NotMatch => lstrs
            .iter()
            .all(|a| rstrs.iter().all(|b| !a.contains(b.as_str()))),
        CmpOp::Lt => lstrs[0] < rstrs[0],
        CmpOp::Le => lstrs[0] <= rstrs[0],
        CmpOp::Gt => lstrs[0] > rstrs[0],
        CmpOp::Ge => lstrs[0] >= rstrs[0],
    }
}

fn eval_bool(expr: &BoolExpr, rec: &VcfRecordRef<'_>, active_sample: Option<usize>) -> bool {
    match expr {
        BoolExpr::Or(a, b) => eval_bool(a, rec, active_sample) || eval_bool(b, rec, active_sample),
        BoolExpr::And(a, b) => eval_bool(a, rec, active_sample) && eval_bool(b, rec, active_sample),
        BoolExpr::SameAnd(a, b) => {
            if active_sample.is_some() {
                eval_bool(a, rec, active_sample) && eval_bool(b, rec, active_sample)
            } else {
                let n_samples = rec.samples_iter().count();
                if n_samples == 0 {
                    eval_bool(a, rec, None) && eval_bool(b, rec, None)
                } else {
                    (0..n_samples)
                        .any(|si| eval_bool(a, rec, Some(si)) && eval_bool(b, rec, Some(si)))
                }
            }
        }
        BoolExpr::SameOr(a, b) => {
            if active_sample.is_some() {
                eval_bool(a, rec, active_sample) || eval_bool(b, rec, active_sample)
            } else {
                let n_samples = rec.samples_iter().count();
                if n_samples == 0 {
                    eval_bool(a, rec, None) || eval_bool(b, rec, None)
                } else {
                    (0..n_samples)
                        .any(|si| eval_bool(a, rec, Some(si)) || eval_bool(b, rec, Some(si)))
                }
            }
        }
        BoolExpr::Not(a) => !eval_bool(a, rec, active_sample),
        BoolExpr::Cmp(op, lhs, rhs) => eval_cmp(*op, lhs, rhs, rec, active_sample),
        BoolExpr::Truthy(v) => match eval_val(v, rec, active_sample) {
            Value::Missing => false,
            Value::Flag(b) => b,
            Value::Num(n) => n != 0.0,
            Value::Nums(ns) => ns.iter().any(|&n| n != 0.0),
            Value::Str(s) => !s.is_empty() && s != "." && s != "0",
            Value::Strs(ss) => ss.iter().any(|s| !s.is_empty() && s != "." && s != "0"),
        },
    }
}
