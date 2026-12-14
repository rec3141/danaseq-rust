//! Standard Newick parser, writer, and CLI ASCII tree renderer.

use crate::tree::Tree;
use std::fmt::Write as _;

/// Formats a taxon label according to Newick quoting rules.
fn format_newick_label(name: &str) -> String {
    let needs_quote = name.is_empty()
        || name.chars().any(|c| {
            c.is_whitespace()
                || matches!(c, '(' | ')' | ':' | ',' | ';' | '[' | ']' | '\'' | '"')
        });
    if needs_quote {
        let escaped = name.replace('\'', "''");
        format!("'{}'", escaped)
    } else {
        name.to_string()
    }
}

/// Serializes a tree to standard Newick format (`.nwk`) with branch lengths and optional support values.
pub fn to_newick(tree: &Tree) -> String {
    if tree.nodes.is_empty() {
        return ";".to_string();
    }
    let mut out = String::new();
    write_subtree(tree, tree.root, usize::MAX, &mut out);
    out.push(';');
    out
}

fn write_subtree(tree: &Tree, u: usize, parent: usize, out: &mut String) {
    let children: Vec<_> = tree.nodes[u]
        .neighbors
        .iter()
        .filter(|e| e.to != parent)
        .collect();

    if children.is_empty() {
        if let Some(name) = &tree.nodes[u].name {
            out.push_str(&format_newick_label(name));
        }
        return;
    }

    out.push('(');
    for (idx, edge) in children.iter().enumerate() {
        if idx > 0 {
            out.push(',');
        }
        write_subtree(tree, edge.to, u, out);
        // Emit bootstrap support on internal child nodes (when present).
        if !tree.is_leaf(edge.to) {
            if let Some(sup) = edge.support {
                let _ = write!(out, "{:.2}", sup);
            }
        }
        let _ = write!(out, ":{:.8}", edge.len);
    }
    out.push(')');
}

/// Parses a standard Newick string into a `Tree`.
/// Supports rooted/unrooted trees, multifurcations, quoted labels, internal node support values,
/// branch lengths (including scientific notation), and `[...]` comments.
pub fn parse_newick(input: &str) -> Result<Tree, String> {
    let mut parser = NewickParser::new(input);
    let mut tree = Tree::new();
    parser.skip_ws_and_comments()?;
    if parser.peek().is_none() {
        return Err("empty Newick string".to_string());
    }
    let (root, _label, _len) = parser.parse_node(&mut tree)?;
    parser.skip_ws_and_comments()?;
    if parser.peek() == Some(';') {
        parser.advance();
    } else {
        return Err(format!(
            "expected ';' at end of Newick string near byte {}",
            parser.pos
        ));
    }
    tree.root = root;
    tree.is_rooted = tree.nodes[root].neighbors.len() == 2;
    Ok(tree)
}

struct NewickParser<'a> {
    bytes: &'a [u8],
    pos: usize,
}

impl<'a> NewickParser<'a> {
    fn new(s: &'a str) -> Self {
        Self {
            bytes: s.as_bytes(),
            pos: 0,
        }
    }

    fn peek(&self) -> Option<char> {
        self.bytes.get(self.pos).map(|&b| b as char)
    }

    fn advance(&mut self) -> Option<char> {
        let c = self.peek()?;
        self.pos += 1;
        Some(c)
    }

    fn skip_ws_and_comments(&mut self) -> Result<(), String> {
        loop {
            while let Some(c) = self.peek() {
                if c.is_ascii_whitespace() {
                    self.advance();
                } else {
                    break;
                }
            }
            if self.peek() == Some('[') {
                self.advance();
                let mut depth = 1usize;
                while depth > 0 {
                    match self.advance() {
                        Some('[') => depth += 1,
                        Some(']') => depth -= 1,
                        Some(_) => {}
                        None => return Err("unterminated '[' comment in Newick".to_string()),
                    }
                }
            } else {
                break;
            }
        }
        Ok(())
    }

    fn parse_node(&mut self, tree: &mut Tree) -> Result<(usize, Option<String>, Option<f64>), String> {
        self.skip_ws_and_comments()?;
        let node_id = if self.peek() == Some('(') {
            self.advance(); // consume '('
            let internal_id = tree.add_node(None);
            loop {
                let (child_id, child_label, child_len) = self.parse_node(tree)?;
                let support = if !tree.is_leaf(child_id) {
                    child_label.as_deref().and_then(parse_support_value)
                } else {
                    None
                };
                tree.add_edge(internal_id, child_id, child_len.unwrap_or(0.0), support);
                self.skip_ws_and_comments()?;
                match self.peek() {
                    Some(',') => {
                        self.advance();
                    }
                    Some(')') => {
                        self.advance();
                        break;
                    }
                    other => {
                        return Err(format!(
                            "expected ',' or ')' in Newick near byte {}, got {:?}",
                            self.pos, other
                        ));
                    }
                }
            }
            internal_id
        } else {
            // Leaf node
            tree.add_node(None)
        };

        self.skip_ws_and_comments()?;
        let label = self.parse_label()?;
        if tree.nodes[node_id].neighbors.is_empty() {
            // Leaf stores label as its taxon name.
            if let Some(ref lbl) = label {
                tree.nodes[node_id].name = Some(lbl.clone());
            }
        }

        self.skip_ws_and_comments()?;
        let len = if self.peek() == Some(':') {
            self.advance();
            self.skip_ws_and_comments()?;
            Some(self.parse_number()?)
        } else {
            None
        };

        Ok((node_id, label, len))
    }

    fn parse_label(&mut self) -> Result<Option<String>, String> {
        match self.peek() {
            None | Some(',') | Some(')') | Some(':') | Some(';') => Ok(None),
            Some('\'') => {
                self.advance();
                let mut s = String::new();
                loop {
                    match self.advance() {
                        Some('\'') => {
                            if self.peek() == Some('\'') {
                                self.advance();
                                s.push('\'');
                            } else {
                                break;
                            }
                        }
                        Some(c) => s.push(c),
                        None => return Err("unterminated single-quoted Newick label".to_string()),
                    }
                }
                Ok(Some(s))
            }
            Some(_) => {
                let start = self.pos;
                while let Some(c) = self.peek() {
                    if matches!(c, ',' | ')' | '(' | ':' | ';' | '[' | ']')
                        || c.is_ascii_whitespace()
                    {
                        break;
                    }
                    self.advance();
                }
                let raw = std::str::from_utf8(&self.bytes[start..self.pos])
                    .map_err(|_| "invalid UTF-8 in Newick label".to_string())?;
                if raw.is_empty() {
                    Ok(None)
                } else {
                    Ok(Some(raw.to_string()))
                }
            }
        }
    }

    fn parse_number(&mut self) -> Result<f64, String> {
        let start = self.pos;
        while let Some(c) = self.peek() {
            if matches!(c, ',' | ')' | ';' | '[') || c.is_ascii_whitespace() {
                break;
            }
            self.advance();
        }
        let raw = std::str::from_utf8(&self.bytes[start..self.pos])
            .map_err(|_| "invalid UTF-8 in Newick branch length".to_string())?
            .trim();
        raw.parse::<f64>()
            .map_err(|_| format!("invalid Newick branch length '{}'", raw))
    }
}

fn parse_support_value(label: &str) -> Option<f64> {
    let v = label.trim().parse::<f64>().ok()?;
    if v.is_finite() && v >= 0.0 {
        Some(if v > 1.0 && v <= 100.0 { v / 100.0 } else { v })
    } else {
        None
    }
}

/// Renders a readable ASCII/Unicode tree with branch lengths and bootstrap support for CLI inspection.
pub fn render_ascii(tree: &Tree) -> String {
    if tree.nodes.is_empty() {
        return String::new();
    }
    let mut out = String::new();
    let root_label = if tree.is_rooted { "ROOT" } else { "UNROOTED" };
    let _ = writeln!(out, "{}", root_label);

    let children: Vec<_> = tree.nodes[tree.root].neighbors.iter().collect();
    for (idx, edge) in children.iter().enumerate() {
        let is_last = idx + 1 == children.len();
        render_ascii_rec(tree, edge.to, tree.root, edge.len, edge.support, "", is_last, &mut out);
    }
    out
}

fn render_ascii_rec(
    tree: &Tree,
    u: usize,
    parent: usize,
    len: f64,
    support: Option<f64>,
    prefix: &str,
    is_last: bool,
    out: &mut String,
) {
    let connector = if is_last { "└── " } else { "├── " };
    let children: Vec<_> = tree.nodes[u]
        .neighbors
        .iter()
        .filter(|e| e.to != parent)
        .collect();

    if children.is_empty() {
        let name = tree.nodes[u].name.as_deref().unwrap_or("?");
        let _ = writeln!(out, "{}{}{} ({:.4})", prefix, connector, name, len);
    } else {
        match support {
            Some(s) => {
                let _ = writeln!(out, "{}{}[{:.2}] ({:.4})", prefix, connector, s, len);
            }
            None => {
                let _ = writeln!(out, "{}{}* ({:.4})", prefix, connector, len);
            }
        }
        let next_prefix = format!("{}{}", prefix, if is_last { "    " } else { "│   " });
        for (idx, edge) in children.iter().enumerate() {
            let child_last = idx + 1 == children.len();
            render_ascii_rec(
                tree,
                edge.to,
                u,
                edge.len,
                edge.support,
                &next_prefix,
                child_last,
                out,
            );
        }
    }
}
