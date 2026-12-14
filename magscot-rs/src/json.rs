use std::collections::BTreeMap;

/// Minimal streaming JSON cursor over UTF-8 bytes for marker set and contig marker files.
struct Cursor<'a> {
    bytes: &'a [u8],
    pos: usize,
}

impl<'a> Cursor<'a> {
    fn new(bytes: &'a [u8]) -> Self {
        Self { bytes, pos: 0 }
    }

    fn skip_ws(&mut self) {
        while self.pos < self.bytes.len() {
            match self.bytes[self.pos] {
                b' ' | b'\t' | b'\n' | b'\r' => self.pos += 1,
                _ => break,
            }
        }
    }

    fn peek(&mut self) -> Option<u8> {
        self.skip_ws();
        self.bytes.get(self.pos).copied()
    }

    fn expect(&mut self, ch: u8) -> Result<(), String> {
        self.skip_ws();
        match self.bytes.get(self.pos).copied() {
            Some(b) if b == ch => {
                self.pos += 1;
                Ok(())
            }
            Some(b) => Err(format!(
                "JSON syntax error at byte {}: expected '{}', found '{}'",
                self.pos, ch as char, b as char
            )),
            None => Err(format!(
                "JSON unexpected EOF at byte {}: expected '{}'",
                self.pos, ch as char
            )),
        }
    }

    fn parse_string(&mut self) -> Result<String, String> {
        self.expect(b'"')?;
        let start = self.pos;
        let mut has_escape = false;
        while self.pos < self.bytes.len() {
            match self.bytes[self.pos] {
                b'"' => {
                    let end = self.pos;
                    self.pos += 1;
                    if !has_escape {
                        let s = std::str::from_utf8(&self.bytes[start..end])
                            .map_err(|e| format!("Invalid UTF-8 in JSON string: {}", e))?;
                        return Ok(s.to_owned());
                    }
                    return unescape_json_str(&self.bytes[start..end]);
                }
                b'\\' => {
                    has_escape = true;
                    self.pos += 2;
                }
                _ => self.pos += 1,
            }
        }
        Err("JSON unterminated string".to_string())
    }

    fn parse_string_array(&mut self) -> Result<Vec<String>, String> {
        self.expect(b'[')?;
        let mut out = Vec::new();
        if self.peek() == Some(b']') {
            self.pos += 1;
            return Ok(out);
        }
        loop {
            out.push(self.parse_string()?);
            match self.peek() {
                Some(b',') => {
                    self.pos += 1;
                }
                Some(b']') => {
                    self.pos += 1;
                    return Ok(out);
                }
                other => {
                    return Err(format!(
                        "JSON syntax error at byte {}: expected ',' or ']', found {:?}",
                        self.pos, other
                    ));
                }
            }
        }
    }

    fn skip_value(&mut self) -> Result<(), String> {
        match self.peek() {
            Some(b'"') => {
                let _ = self.parse_string()?;
                Ok(())
            }
            Some(b'[') => {
                self.pos += 1;
                if self.peek() == Some(b']') {
                    self.pos += 1;
                    return Ok(());
                }
                loop {
                    self.skip_value()?;
                    match self.peek() {
                        Some(b',') => self.pos += 1,
                        Some(b']') => {
                            self.pos += 1;
                            return Ok(());
                        }
                        other => {
                            return Err(format!(
                                "JSON array error at byte {}: found {:?}",
                                self.pos, other
                            ));
                        }
                    }
                }
            }
            Some(b'{') => {
                self.pos += 1;
                if self.peek() == Some(b'}') {
                    self.pos += 1;
                    return Ok(());
                }
                loop {
                    let _ = self.parse_string()?;
                    self.expect(b':')?;
                    self.skip_value()?;
                    match self.peek() {
                        Some(b',') => self.pos += 1,
                        Some(b'}') => {
                            self.pos += 1;
                            return Ok(());
                        }
                        other => {
                            return Err(format!(
                                "JSON object error at byte {}: found {:?}",
                                self.pos, other
                            ));
                        }
                    }
                }
            }
            Some(_) => {
                while self.pos < self.bytes.len() {
                    if matches!(
                        self.bytes[self.pos],
                        b',' | b']' | b'}' | b' ' | b'\t' | b'\n' | b'\r'
                    ) {
                        break;
                    }
                    self.pos += 1;
                }
                Ok(())
            }
            None => Err("JSON unexpected EOF while skipping value".to_string()),
        }
    }
}

fn unescape_json_str(raw: &[u8]) -> Result<String, String> {
    let mut out = String::with_capacity(raw.len());
    let mut i = 0;
    while i < raw.len() {
        if raw[i] == b'\\' && i + 1 < raw.len() {
            i += 1;
            match raw[i] {
                b'"' => out.push('"'),
                b'\\' => out.push('\\'),
                b'/' => out.push('/'),
                b'b' => out.push('\u{0008}'),
                b'f' => out.push('\u{000C}'),
                b'n' => out.push('\n'),
                b'r' => out.push('\r'),
                b't' => out.push('\t'),
                b'u' if i + 4 < raw.len() => {
                    let hex = std::str::from_utf8(&raw[i + 1..i + 5])
                        .map_err(|_| "Invalid unicode escape in JSON".to_string())?;
                    let code = u32::from_str_radix(hex, 16)
                        .map_err(|_| format!("Invalid hex escape \\u{}", hex))?;
                    if let Some(ch) = char::from_u32(code) {
                        out.push(ch);
                    }
                    i += 4;
                }
                other => out.push(other as char),
            }
            i += 1;
        } else {
            let start = i;
            while i < raw.len() && raw[i] != b'\\' {
                i += 1;
            }
            let chunk = std::str::from_utf8(&raw[start..i])
                .map_err(|e| format!("Invalid UTF-8 in JSON string: {}", e))?;
            out.push_str(chunk);
        }
    }
    Ok(out)
}

/// Parses `marker_sets.json` with schema `{"Domain": [["M1", "M2"], ["M3"], ...]}`.
pub fn parse_marker_sets_json(bytes: &[u8]) -> Result<BTreeMap<String, Vec<Vec<String>>>, String> {
    let mut cur = Cursor::new(bytes);
    cur.expect(b'{')?;
    let mut out = BTreeMap::new();
    if cur.peek() == Some(b'}') {
        return Ok(out);
    }
    loop {
        let domain = cur.parse_string()?;
        cur.expect(b':')?;
        cur.expect(b'[')?;
        let mut sets = Vec::new();
        if cur.peek() == Some(b']') {
            cur.pos += 1;
        } else {
            loop {
                sets.push(cur.parse_string_array()?);
                match cur.peek() {
                    Some(b',') => cur.pos += 1,
                    Some(b']') => {
                        cur.pos += 1;
                        break;
                    }
                    other => {
                        return Err(format!(
                            "JSON error in marker_sets at byte {}: {:?}",
                            cur.pos, other
                        ));
                    }
                }
            }
        }
        out.insert(domain, sets);
        match cur.peek() {
            Some(b',') => cur.pos += 1,
            Some(b'}') => {
                return Ok(out);
            }
            other => {
                return Err(format!(
                    "JSON error at top-level marker_sets byte {}: {:?}",
                    cur.pos, other
                ));
            }
        }
    }
}

/// Streams `{"contig_id": ["M1", "M2", ...], ...}` without building an intermediate DOM.
pub fn stream_contig_markers_json<F>(bytes: &[u8], mut on_entry: F) -> Result<(), String>
where
    F: FnMut(&str, &[String]),
{
    let mut cur = Cursor::new(bytes);
    cur.expect(b'{')?;
    if cur.peek() == Some(b'}') {
        return Ok(());
    }
    loop {
        let key = cur.parse_string()?;
        cur.expect(b':')?;
        if cur.peek() == Some(b'[') {
            let markers = cur.parse_string_array()?;
            on_entry(&key, &markers);
        } else {
            cur.skip_value()?;
        }
        match cur.peek() {
            Some(b',') => cur.pos += 1,
            Some(b'}') => {
                return Ok(());
            }
            other => {
                return Err(format!(
                    "JSON error in contig markers at byte {}: {:?}",
                    cur.pos, other
                ));
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_parse_marker_sets_and_stream_markers() {
        let ms_json = br#"{"Bacteria": [["PF00181", "PF00297"], ["TIGR00001"]], "Archaea": [["PF00900"]]}"#;
        let parsed = parse_marker_sets_json(ms_json).unwrap();
        assert_eq!(parsed["Bacteria"].len(), 2);
        assert_eq!(parsed["Bacteria"][0], vec!["PF00181", "PF00297"]);
        assert_eq!(parsed["Archaea"][0], vec!["PF00900"]);

        let cm_json = br#"{"ctg_1": ["PF00181", "PF00181"], "ctg_2": ["PF00900"]}"#;
        let mut rows = Vec::new();
        stream_contig_markers_json(cm_json, |k, v| {
            rows.push((k.to_owned(), v.to_vec()));
        })
        .unwrap();
        assert_eq!(rows.len(), 2);
        assert_eq!(rows[0].0, "ctg_1");
        assert_eq!(rows[0].1, vec!["PF00181", "PF00181"]);
    }
}
