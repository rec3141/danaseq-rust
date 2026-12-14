use std::collections::BTreeMap;

/// Minimal zero-dependency byte-slice JSON parser for marker sets and per-contig markers.
struct JsonReader<'a> {
    data: &'a [u8],
    pos: usize,
}

impl<'a> JsonReader<'a> {
    fn new(data: &'a [u8]) -> Self {
        Self { data, pos: 0 }
    }

    fn skip_ws(&mut self) {
        while self.pos < self.data.len() {
            match self.data[self.pos] {
                b' ' | b'\t' | b'\n' | b'\r' => self.pos += 1,
                _ => break,
            }
        }
    }

    fn peek(&mut self) -> Option<u8> {
        self.skip_ws();
        self.data.get(self.pos).copied()
    }

    fn expect(&mut self, byte: u8) -> Result<(), String> {
        self.skip_ws();
        if self.pos < self.data.len() && self.data[self.pos] == byte {
            self.pos += 1;
            Ok(())
        } else {
            Err(format!(
                "JSON parse error at byte {}: expected '{}'",
                self.pos, byte as char
            ))
        }
    }

    fn parse_string(&mut self) -> Result<String, String> {
        self.expect(b'"')?;
        let start = self.pos;
        while self.pos < self.data.len() {
            let b = self.data[self.pos];
            if b == b'"' {
                let s = std::str::from_utf8(&self.data[start..self.pos])
                    .map_err(|e| format!("Invalid UTF-8 in JSON string: {}", e))?;
                self.pos += 1;
                return Ok(s.to_owned());
            }
            if b == b'\\' {
                break;
            }
            self.pos += 1;
        }

        let mut out = String::from(
            std::str::from_utf8(&self.data[start..self.pos])
                .map_err(|e| format!("Invalid UTF-8 in JSON string: {}", e))?,
        );
        while self.pos < self.data.len() {
            let b = self.data[self.pos];
            self.pos += 1;
            if b == b'"' {
                return Ok(out);
            }
            if b == b'\\' {
                if self.pos >= self.data.len() {
                    return Err("Unexpected EOF in JSON string escape".to_string());
                }
                let esc = self.data[self.pos];
                self.pos += 1;
                match esc {
                    b'"' => out.push('"'),
                    b'\\' => out.push('\\'),
                    b'/' => out.push('/'),
                    b'b' => out.push('\u{0008}'),
                    b'f' => out.push('\u{000C}'),
                    b'n' => out.push('\n'),
                    b'r' => out.push('\r'),
                    b't' => out.push('\t'),
                    b'u' => {
                        if self.pos + 4 > self.data.len() {
                            return Err("Truncated \\u escape in JSON string".to_string());
                        }
                        let hex = std::str::from_utf8(&self.data[self.pos..self.pos + 4])
                            .map_err(|e| format!("Invalid \\u escape: {}", e))?;
                        let code = u32::from_str_radix(hex, 16)
                            .map_err(|e| format!("Invalid hex in \\u escape: {}", e))?;
                        self.pos += 4;
                        if let Some(ch) = char::from_u32(code) {
                            out.push(ch);
                        }
                    }
                    other => {
                        return Err(format!("Unsupported JSON escape '\\{}'", other as char));
                    }
                }
            } else {
                out.push(b as char);
            }
        }
        Err("Unterminated JSON string".to_string())
    }

    fn parse_string_array(&mut self) -> Result<Vec<String>, String> {
        self.expect(b'[')?;
        let mut items = Vec::new();
        if self.peek() == Some(b']') {
            self.pos += 1;
            return Ok(items);
        }
        loop {
            items.push(self.parse_string()?);
            match self.peek() {
                Some(b',') => self.pos += 1,
                Some(b']') => {
                    self.pos += 1;
                    break;
                }
                _ => {
                    return Err(format!(
                        "JSON parse error at byte {}: expected ',' or ']'",
                        self.pos
                    ))
                }
            }
        }
        Ok(items)
    }

    fn parse_nested_string_arrays(&mut self) -> Result<Vec<Vec<String>>, String> {
        self.expect(b'[')?;
        let mut groups = Vec::new();
        if self.peek() == Some(b']') {
            self.pos += 1;
            return Ok(groups);
        }
        loop {
            groups.push(self.parse_string_array()?);
            match self.peek() {
                Some(b',') => self.pos += 1,
                Some(b']') => {
                    self.pos += 1;
                    break;
                }
                _ => {
                    return Err(format!(
                        "JSON parse error at byte {}: expected ',' or ']'",
                        self.pos
                    ))
                }
            }
        }
        Ok(groups)
    }
}

/// Parses marker_sets.json: `{ "Domain": [["M1", "M2"], ...], ... }`.
pub fn parse_marker_sets_json(data: &[u8]) -> Result<BTreeMap<String, Vec<Vec<String>>>, String> {
    let mut r = JsonReader::new(data);
    r.expect(b'{')?;
    let mut map = BTreeMap::new();
    if r.peek() == Some(b'}') {
        return Ok(map);
    }
    loop {
        let key = r.parse_string()?;
        r.expect(b':')?;
        let val = r.parse_nested_string_arrays()?;
        map.insert(key, val);
        match r.peek() {
            Some(b',') => r.pos += 1,
            Some(b'}') => break,
            _ => {
                return Err(format!(
                    "JSON parse error at byte {}: expected ',' or '}}'",
                    r.pos
                ))
            }
        }
    }
    Ok(map)
}

/// Streams markers.json: `{ "contig_id": ["M1", ...], ... }`, calling `cb` for each entry.
pub fn stream_contig_markers_json<F>(data: &[u8], mut cb: F) -> Result<(), String>
where
    F: FnMut(&str, &[String]),
{
    let mut r = JsonReader::new(data);
    r.expect(b'{')?;
    if r.peek() == Some(b'}') {
        return Ok(());
    }
    loop {
        let contig = r.parse_string()?;
        r.expect(b':')?;
        let markers = r.parse_string_array()?;
        cb(&contig, &markers);
        match r.peek() {
            Some(b',') => r.pos += 1,
            Some(b'}') => break,
            _ => {
                return Err(format!(
                    "JSON parse error at byte {}: expected ',' or '}}'",
                    r.pos
                ))
            }
        }
    }
    Ok(())
}

/// Escapes a string literal for JSON output, wrapped in double quotes.
pub fn json_str(s: &str) -> String {
    let mut out = String::with_capacity(s.len() + 2);
    out.push('"');
    for ch in s.chars() {
        match ch {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if (c as u32) < 0x20 => {
                out.push_str(&format!("\\u{:04x}", c as u32));
            }
            c => out.push(c),
        }
    }
    out.push('"');
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_parse_marker_sets_and_stream() {
        let raw = br#"{ "Archaea": [["PF01", "PF02"], ["PF03"]], "Bacteria": [["PF01"]] }"#;
        let parsed = parse_marker_sets_json(raw).unwrap();
        assert_eq!(parsed.len(), 2);
        assert_eq!(parsed["Archaea"][0], vec!["PF01", "PF02"]);

        let mraw = br#"{"c1": ["PF01", "PF01", "PF02"], "c2": []}"#;
        let mut seen = Vec::new();
        stream_contig_markers_json(mraw, |cid, ms| {
            seen.push((cid.to_string(), ms.to_vec()));
        })
        .unwrap();
        assert_eq!(seen.len(), 2);
        assert_eq!(seen[0].1, vec!["PF01", "PF01", "PF02"]);
        assert!(seen[1].1.is_empty());
    }
}
