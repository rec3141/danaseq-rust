//! Minimal zero-dependency JSON parsers for CheckM marker sets and per-contig marker maps.

use std::collections::BTreeMap;

/// Parses a marker sets JSON supporting both collocated format
/// (`{"Bacteria": [["M1", "M2"], ["M3"]]}`) and flat list format
/// (`{"bac120": ["M1", "M2"], "ar53": ["M3"]}`).
pub fn parse_marker_sets_json(text: &str) -> Result<BTreeMap<String, Vec<Vec<String>>>, String> {
    let mut p = Parser::new(text.as_bytes());
    p.skip_ws();
    p.expect(b'{')?;
    let mut out: BTreeMap<String, Vec<Vec<String>>> = BTreeMap::new();
    p.skip_ws();
    if p.peek() == Some(b'}') {
        return Ok(out);
    }
    loop {
        p.skip_ws();
        let domain = p.parse_string()?;
        p.skip_ws();
        p.expect(b':')?;
        p.skip_ws();
        p.expect(b'[')?;
        let mut sets: Vec<Vec<String>> = Vec::new();
        p.skip_ws();
        if p.peek() != Some(b']') {
            loop {
                p.skip_ws();
                if p.peek() == Some(b'[') {
                    p.pos += 1;
                    let mut group = Vec::new();
                    p.skip_ws();
                    if p.peek() != Some(b']') {
                        loop {
                            p.skip_ws();
                            group.push(p.parse_string()?);
                            p.skip_ws();
                            match p.peek() {
                                Some(b',') => p.pos += 1,
                                Some(b']') => break,
                                _ => return Err(format!("expected ',' or ']' at byte {}", p.pos)),
                            }
                        }
                    }
                    p.expect(b']')?;
                    if !group.is_empty() {
                        sets.push(group);
                    }
                } else if p.peek() == Some(b'"') {
                    // Flat marker list: each marker forms a singleton set.
                    let m = p.parse_string()?;
                    sets.push(vec![m]);
                } else {
                    return Err(format!("unexpected token in marker set at byte {}", p.pos));
                }
                p.skip_ws();
                match p.peek() {
                    Some(b',') => p.pos += 1,
                    Some(b']') => break,
                    _ => return Err(format!("expected ',' or ']' at byte {}", p.pos)),
                }
            }
        }
        p.expect(b']')?;
        out.insert(domain, sets);
        p.skip_ws();
        match p.peek() {
            Some(b',') => p.pos += 1,
            Some(b'}') => {
                break;
            }
            _ => return Err(format!("expected ',' or '}}' at byte {}", p.pos)),
        }
    }
    Ok(out)
}

/// Streams a flat `{"contig_id": ["M1", "M2", ...], ...}` JSON map, calling `on_entry` per contig.
pub fn stream_contig_markers_json<F>(bytes: &[u8], mut on_entry: F) -> Result<(), String>
where
    F: FnMut(&str, &[String]),
{
    let mut p = Parser::new(bytes);
    p.skip_ws();
    p.expect(b'{')?;
    p.skip_ws();
    if p.peek() == Some(b'}') {
        return Ok(());
    }
    let mut markers: Vec<String> = Vec::with_capacity(16);
    loop {
        p.skip_ws();
        let contig = p.parse_string()?;
        p.skip_ws();
        p.expect(b':')?;
        p.skip_ws();
        p.expect(b'[')?;
        markers.clear();
        p.skip_ws();
        if p.peek() != Some(b']') {
            loop {
                p.skip_ws();
                markers.push(p.parse_string()?);
                p.skip_ws();
                match p.peek() {
                    Some(b',') => p.pos += 1,
                    Some(b']') => break,
                    _ => return Err(format!("expected ',' or ']' at byte {}", p.pos)),
                }
            }
        }
        p.expect(b']')?;
        on_entry(&contig, &markers);
        p.skip_ws();
        match p.peek() {
            Some(b',') => p.pos += 1,
            Some(b'}') => {
                break;
            }
            _ => return Err(format!("expected ',' or '}}' at byte {}", p.pos)),
        }
    }
    Ok(())
}

struct Parser<'a> {
    data: &'a [u8],
    pos: usize,
}

impl<'a> Parser<'a> {
    fn new(data: &'a [u8]) -> Self {
        Self { data, pos: 0 }
    }

    #[inline]
    fn peek(&self) -> Option<u8> {
        self.data.get(self.pos).copied()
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

    #[inline]
    fn expect(&mut self, expected: u8) -> Result<(), String> {
        match self.peek() {
            Some(b) if b == expected => {
                self.pos += 1;
                Ok(())
            }
            other => Err(format!(
                "expected '{}' at byte {}, got {:?}",
                expected as char, self.pos, other
            )),
        }
    }

    fn parse_string(&mut self) -> Result<String, String> {
        self.expect(b'"')?;
        let start = self.pos;
        let mut has_escape = false;
        while let Some(b) = self.peek() {
            if b == b'"' {
                let slice = &self.data[start..self.pos];
                self.pos += 1;
                if !has_escape {
                    return std::str::from_utf8(slice)
                        .map(|s| s.to_owned())
                        .map_err(|e| format!("invalid UTF-8 string: {}", e));
                }
                return unescape_json_string(slice);
            }
            if b == b'\\' {
                has_escape = true;
                self.pos += 2;
            } else {
                self.pos += 1;
            }
        }
        Err("unterminated JSON string".to_string())
    }
}

fn unescape_json_string(slice: &[u8]) -> Result<String, String> {
    let mut out = Vec::with_capacity(slice.len());
    let mut i = 0;
    while i < slice.len() {
        if slice[i] == b'\\' && i + 1 < slice.len() {
            i += 1;
            match slice[i] {
                b'"' => out.push(b'"'),
                b'\\' => out.push(b'\\'),
                b'/' => out.push(b'/'),
                b'n' => out.push(b'\n'),
                b'r' => out.push(b'\r'),
                b't' => out.push(b'\t'),
                other => out.push(other),
            }
        } else {
            out.push(slice[i]);
        }
        i += 1;
    }
    String::from_utf8(out).map_err(|e| format!("invalid UTF-8 after unescape: {}", e))
}
