//! The sections and entries of a model file, also of one with mistakes.

use weakform_model::{split_comment, unquoted};
use weakform_render::Color;

use crate::theme::Theme;

/// A line like `source = 5`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Item {
    pub line: usize,
    pub key: String,
    pub value: String,
}

/// A section with the lines up to the next one.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Part {
    pub path: Vec<String>,
    pub line: usize,
    /// The line after its last entry.
    pub end: usize,
    pub items: Vec<Item>,
}

impl Part {
    pub fn name(&self) -> String {
        self.path.join(".")
    }

    /// A section that is not in the file, but would only have default values.
    pub fn implied(name: &str) -> Self {
        Part {
            path: name.split('.').map(str::to_owned).collect(),
            line: usize::MAX,
            end: usize::MAX,
            items: Vec::new(),
        }
    }

    pub fn is_implied(&self) -> bool {
        self.line == usize::MAX
    }
}

/// The text before a comment.
fn content(line: &str) -> &str {
    split_comment(line).0.trim()
}

pub fn read(lines: &[String]) -> Vec<Part> {
    let mut parts: Vec<Part> = Vec::new();
    for (line, text) in lines.iter().enumerate() {
        let text = content(text);
        if let Some(name) = text.strip_prefix('[') {
            let name = name.trim_end_matches(']');
            parts.push(Part {
                path: name.split('.').map(|part| part.trim().to_owned()).collect(),
                line,
                end: line + 1,
                items: Vec::new(),
            });
            continue;
        }
        let Some(part) = parts.last_mut().filter(|_| !text.is_empty()) else {
            continue;
        };
        let (key, value) = text.split_once('=').unwrap_or((text, ""));
        part.items.push(Item {
            line,
            key: key.trim().to_owned(),
            value: unquoted(value.trim()).to_owned(),
        });
        part.end = line + 1;
    }
    parts
}

/// A line with another value, which keeps its indentation and comment.
pub fn with_value(line: &str, value: &str) -> String {
    let (before, comment) = split_comment(line);
    let key = before.split('=').next().unwrap_or("").trim_end();
    let text = if value.is_empty() {
        key.to_owned()
    } else if value.contains('#') && !value.starts_with('"') {
        format!("{key} = \"{value}\"")
    } else {
        format!("{key} = {value}")
    };
    if comment.is_empty() {
        return text;
    }
    // Comments that stand below each other remain there if there is room.
    let width = before.chars().count().max(text.chars().count() + 1);
    format!("{text:width$}{comment}")
}

/// Parts of a line with their lengths in bytes and colors.
pub fn styles(line: &str, theme: &Theme) -> Vec<(usize, Color)> {
    let (before, comment) = split_comment(line);
    let mut parts = Vec::new();
    if before.trim_start().starts_with('[') {
        parts.push((before.len(), theme.section));
    } else if let Some(place) = before.find('=') {
        parts.push((place, theme.accent));
        parts.push((before.len() - place, theme.ink));
    } else {
        parts.push((before.len(), theme.accent));
    }
    parts.push((comment.len(), theme.comment));
    parts
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn values_change_without_the_rest() {
        let line = "  source = 5     # W/m^3";
        assert_eq!(with_value(line, "7"), "  source = 7     # W/m^3");
        let quoted = with_value("step = a.step # Part", "a #2.step");
        assert_eq!(quoted, "step = \"a #2.step\" # Part");
        let parts = read(&["[geometry]".to_owned(), quoted]);
        assert_eq!(parts[0].items[0].value, "a #2.step");
        assert_eq!(with_value(line, "2*power"), "  source = 2*power # W/m^3");
        assert_eq!(with_value("fixed", ""), "fixed");
        let text = "a = 1\n[heat] # hot\nsource = 5\n\n# old\n[heat.left";
        let lines: Vec<String> = text.lines().map(str::to_owned).collect();
        let parts = read(&lines);
        assert_eq!(parts.len(), 2);
        assert_eq!((parts[0].end, parts[0].items[0].value.as_str()), (3, "5"));
        assert_eq!(parts[1].path, ["heat", "left"]);
    }
}
