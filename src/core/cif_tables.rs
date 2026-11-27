use anyhow::{Context, Result, ensure};

pub(crate) fn starts_with_ascii(value: &str, prefix: &str) -> bool {
    value
        .get(..prefix.len())
        .is_some_and(|part| part.eq_ignore_ascii_case(prefix))
}

/// Visit rows of a CIF category, including categories encoded as singleton items.
pub(crate) fn visit_category<'a>(
    input: &'a str,
    category: &str,
    mut visit: impl FnMut(&[&'a str], &[&'a str]) -> Result<()>,
) -> Result<()> {
    let mut tokens = Tokens(input).peekable();
    let mut singleton_columns = Vec::new();
    let mut singleton_values = Vec::new();
    let mut columns = Vec::new();
    let mut row = Vec::new();
    while let Some(token) = tokens.next() {
        if token.is_keyword("loop_") {
            columns.clear();
            while tokens.peek().is_some_and(Token::is_tag) {
                columns.push(tokens.next().expect("column").value);
            }
            ensure!(!columns.is_empty(), "CIF loop missing columns");
            let matching = starts_with_ascii(columns[0], category);
            row.clear();
            while tokens.peek().is_some_and(|token| !token.is_control()) {
                row.push(tokens.next().expect("row value").value);
                if row.len() == columns.len() {
                    if matching {
                        visit(&columns, &row)?;
                    }
                    row.clear();
                }
            }
            ensure!(row.is_empty(), "incomplete CIF loop row");
        } else if token.is_tag() {
            let value = tokens
                .next()
                .filter(|t| !t.is_control())
                .context("CIF tag without value")?;
            if starts_with_ascii(token.value, category) {
                singleton_columns.push(token.value);
                singleton_values.push(value.value);
            }
        }
    }
    if !singleton_columns.is_empty() {
        visit(&singleton_columns, &singleton_values)?;
    }
    Ok(())
}

struct Token<'a> {
    value: &'a str,
    quoted: bool,
}

impl Token<'_> {
    fn is_tag(&self) -> bool {
        !self.quoted && self.value.starts_with('_')
    }

    fn is_keyword(&self, keyword: &str) -> bool {
        !self.quoted && self.value.eq_ignore_ascii_case(keyword)
    }

    fn is_control(&self) -> bool {
        self.is_tag()
            || self.is_keyword("loop_")
            || self.is_keyword("stop_")
            || self.is_keyword("global_")
            || (!self.quoted
                && self.value.get(..5).is_some_and(|value| {
                    value.eq_ignore_ascii_case("data_") || value.eq_ignore_ascii_case("save_")
                }))
    }
}

struct Tokens<'a>(&'a str);

impl<'a> Iterator for Tokens<'a> {
    type Item = Token<'a>;

    fn next(&mut self) -> Option<Self::Item> {
        let mut line_start = true;
        loop {
            let whitespace = self.0.len() - self.0.trim_ascii_start().len();
            if whitespace > 0 {
                line_start = self.0.as_bytes()[whitespace - 1] == b'\n';
                self.0 = &self.0[whitespace..];
            }
            if !self.0.starts_with('#') {
                break;
            }
            self.0 = self.0.find('\n').map_or("", |index| &self.0[index..]);
        }
        let first = *self.0.as_bytes().first()?;
        if first == b';' && line_start {
            let start = 1;
            let end = self.0.find("\n;").unwrap_or(self.0.len());
            let value = &self.0[start..end];
            self.0 = &self.0[(end + 2).min(self.0.len())..];
            return Some(Token {
                value,
                quoted: true,
            });
        }
        if matches!(first, b'\'' | b'"') {
            let end = self
                .0
                .as_bytes()
                .iter()
                .enumerate()
                .skip(1)
                .find(|&(index, &byte)| {
                    byte == first
                        && self
                            .0
                            .as_bytes()
                            .get(index + 1)
                            .is_none_or(u8::is_ascii_whitespace)
                })
                .map_or(self.0.len(), |(index, _)| index);
            let value = &self.0[1..end];
            self.0 = &self.0[(end + 1).min(self.0.len())..];
            return Some(Token {
                value,
                quoted: true,
            });
        }

        let end = self
            .0
            .as_bytes()
            .iter()
            .position(u8::is_ascii_whitespace)
            .unwrap_or(self.0.len());
        let (value, rest) = self.0.split_at(end);
        self.0 = rest;
        Some(Token {
            value,
            quoted: false,
        })
    }
}
