//! Zero-dependency RFC 8259 JSON builder and serializer.
//!
//! Escapes all control characters (`U+0000`–`U+001F`), quotes, and backslashes,
//! converts non-finite floats (`NaN`, `±Inf`) to `null`, and emits deterministic,
//! compact JSON.

use std::fmt::Write as _;

/// Streaming RFC 8259 JSON string builder.
pub struct JsonBuf {
    out: String,
}

impl JsonBuf {
    pub fn with_capacity(cap: usize) -> Self {
        Self {
            out: String::with_capacity(cap),
        }
    }

    pub fn into_string(self) -> String {
        self.out
    }

    #[inline]
    pub fn push_raw(&mut self, s: &str) {
        self.out.push_str(s);
    }

    #[inline]
    pub fn push_char(&mut self, c: char) {
        self.out.push(c);
    }

    #[inline]
    pub fn push_comma_if(&mut self, need: &mut bool) {
        if *need {
            self.out.push(',');
        } else {
            *need = true;
        }
    }

    /// Writes an RFC 8259 escaped JSON string literal including enclosing quotes.
    pub fn push_str(&mut self, s: &str) {
        self.out.push('"');
        let bytes = s.as_bytes();
        let mut last = 0usize;
        for (i, &b) in bytes.iter().enumerate() {
            let esc = match b {
                b'"' => Some("\\\""),
                b'\\' => Some("\\\\"),
                0x08 => Some("\\b"),
                0x0c => Some("\\f"),
                b'\n' => Some("\\n"),
                b'\r' => Some("\\r"),
                b'\t' => Some("\\t"),
                0x00..=0x1f => None, // handled with \u00XX below
                _ => continue,
            };
            if i > last {
                self.out.push_str(&s[last..i]);
            }
            if let Some(e) = esc {
                self.out.push_str(e);
            } else {
                let _ = write!(self.out, "\\u{:04x}", b);
            }
            last = i + 1;
        }
        if last < bytes.len() {
            self.out.push_str(&s[last..]);
        }
        self.out.push('"');
    }

    /// Writes `"key":` prefix.
    #[inline]
    pub fn push_key(&mut self, key: &str) {
        self.push_str(key);
        self.out.push(':');
    }

    #[inline]
    pub fn push_bool(&mut self, v: bool) {
        self.out.push_str(if v { "true" } else { "false" });
    }

    #[inline]
    pub fn push_null(&mut self) {
        self.out.push_str("null");
    }

    #[inline]
    pub fn push_u64(&mut self, v: u64) {
        let _ = write!(self.out, "{v}");
    }

    #[inline]
    pub fn push_usize(&mut self, v: usize) {
        let _ = write!(self.out, "{v}");
    }

    /// Writes a finite `f64` rounded to `decimals` decimal places, stripping
    /// redundant trailing zeros, or `null` for NaN/Inf.
    pub fn push_f64_round(&mut self, v: f64, decimals: usize) {
        if !v.is_finite() {
            self.out.push_str("null");
            return;
        }
        let scale = 10f64.powi(decimals as i32);
        let mut r = (v * scale).round() / scale;
        if r == 0.0 {
            r = 0.0; // avoid "-0"
        }
        if decimals == 0 {
            let _ = write!(self.out, "{:.0}", r);
            return;
        }
        let start = self.out.len();
        let _ = write!(self.out, "{:.prec$}", r, prec = decimals);
        if self.out[start..].contains('.') {
            while self.out.ends_with('0') {
                self.out.pop();
            }
            if self.out.ends_with('.') {
                self.out.pop();
            }
        }
    }

    /// Writes `Option<f64>` rounded to `decimals` places, or `null`.
    pub fn push_opt_f64(&mut self, v: Option<f64>, decimals: usize) {
        match v {
            Some(x) => self.push_f64_round(x, decimals),
            None => self.push_null(),
        }
    }

    /// Writes `Option<&str>` as string or `null`.
    pub fn push_opt_str(&mut self, v: Option<&str>) {
        match v {
            Some(s) => self.push_str(s),
            None => self.push_null(),
        }
    }

    /// Writes a JSON array of strings.
    pub fn push_str_slice(&mut self, items: &[String]) {
        self.out.push('[');
        for (i, s) in items.iter().enumerate() {
            if i > 0 {
                self.out.push(',');
            }
            self.push_str(s);
        }
        self.out.push(']');
    }

    /// Writes a JSON array of `u64`.
    pub fn push_u64_slice(&mut self, items: &[u64]) {
        self.out.push('[');
        for (i, &v) in items.iter().enumerate() {
            if i > 0 {
                self.out.push(',');
            }
            let _ = write!(self.out, "{v}");
        }
        self.out.push(']');
    }

    /// Writes a JSON array of `u32`.
    pub fn push_u32_slice(&mut self, items: &[u32]) {
        self.out.push('[');
        for (i, &v) in items.iter().enumerate() {
            if i > 0 {
                self.out.push(',');
            }
            let _ = write!(self.out, "{v}");
        }
        self.out.push(']');
    }

    /// Writes a JSON array of `f64` rounded to `decimals`.
    pub fn push_f64_slice(&mut self, items: &[f64], decimals: usize) {
        self.out.push('[');
        for (i, &v) in items.iter().enumerate() {
            if i > 0 {
                self.out.push(',');
            }
            self.push_f64_round(v, decimals);
        }
        self.out.push(']');
    }
}

/// Deterministic SplitMix64 PRNG for seeded projections and sampling.
#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    /// Uniform float in `(0, 1)`.
    #[inline]
    pub fn next_f64(&mut self) -> f64 {
        let v = (self.next_u64() >> 11) as f64 / ((1u64 << 53) as f64);
        v.clamp(1e-12, 1.0 - 1e-12)
    }

    /// Standard normal variate via Box-Muller transform.
    #[inline]
    pub fn next_normal(&mut self) -> f64 {
        let u1 = self.next_f64();
        let u2 = self.next_f64();
        (-2.0 * u1.ln()).sqrt() * (std::f64::consts::TAU * u2).cos()
    }
}
