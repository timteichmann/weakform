//! Syntax of model files: sections with entries, one per line.

use std::cell::Cell;

use weakform_symbolic::Expr;

use crate::formula::Names;

/// An error in a model file, with its line if it is known.
#[derive(Clone, Debug, PartialEq)]
pub struct ModelError {
    pub line: Option<usize>,
    pub message: String,
}

impl ModelError {
    pub(crate) fn new(line: usize, message: impl Into<String>) -> Self {
        ModelError {
            line: Some(line),
            message: message.into(),
        }
    }

    pub(crate) fn general(message: impl Into<String>) -> Self {
        ModelError {
            line: None,
            message: message.into(),
        }
    }
}

impl std::fmt::Display for ModelError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self.line {
            Some(line) => write!(f, "line {line}: {}", self.message),
            None => write!(f, "{}", self.message),
        }
    }
}

impl std::error::Error for ModelError {}

pub(crate) struct Entry {
    pub line: usize,
    pub key: String,
    pub value: String,
    /// Whether the entry was looked up, to find misspelled ones.
    pub(crate) used: Cell<bool>,
}

pub(crate) struct Section {
    pub line: usize,
    /// Name in brackets, such as `heat` or `heat.left`, split at dots.
    pub path: Vec<String>,
    pub entries: Vec<Entry>,
    pub(crate) used: Cell<bool>,
}

impl Entry {
    pub fn new(line: usize, key: String, value: String) -> Self {
        Entry {
            line,
            key,
            value,
            used: Cell::new(false),
        }
    }
}

impl Section {
    pub fn new(line: usize, path: Vec<String>) -> Self {
        Section {
            line,
            path,
            entries: Vec::new(),
            used: Cell::new(false),
        }
    }

    pub fn name(&self) -> String {
        self.path.join(".")
    }

    /// Looks up an entry, which must not be repeated.
    pub fn get(&self, key: &str) -> Option<&Entry> {
        let entry = self.entries.iter().find(|entry| entry.key == key)?;
        entry.used.set(true);
        Some(entry)
    }

    pub fn require(&self, key: &str) -> Result<&Entry, ModelError> {
        self.get(key).ok_or_else(|| {
            ModelError::new(self.line, format!("[{}]: \"{key}\" missing", self.name()))
        })
    }

    /// The temperature without thermal strain, at room temperature by default.
    pub fn reference_temperature(&self, names: &Names) -> Result<Expr, ModelError> {
        match self.get("reference_temperature") {
            Some(entry) => entry.formula(names),
            None => Ok(Expr::constant(293.15)),
        }
    }

    /// An entry, without counting it as looked up.
    pub fn peek(&self, key: &str) -> Option<&Entry> {
        self.entries.iter().find(|entry| entry.key == key)
    }

    /// All entries, for sections in which every key is allowed.
    pub fn all(&self) -> impl Iterator<Item = &Entry> {
        self.entries.iter().inspect(|entry| entry.used.set(true))
    }

    /// The first entry that has not been looked up.
    pub fn unused(&self) -> Option<&Entry> {
        self.entries.iter().find(|entry| !entry.used.get())
    }
}

/// Splits a line into its content and its comment, which starts with `#` outside of quotes.
pub fn split_comment(line: &str) -> (&str, &str) {
    let mut start = 0;
    while let Some(place) = line[start..].find(['#', '"']) {
        let place = start + place;
        if line[place..].starts_with('#') {
            return line.split_at(place);
        }
        // A single quote has no meaning.
        let end = line[place + 1..].find('"').map_or(0, |length| length + 1);
        start = place + 1 + end;
    }
    (line, "")
}

/// A value without the quotes around it, which file names with `#` need.
pub fn unquoted(value: &str) -> &str {
    let inner = value.strip_prefix('"').and_then(|v| v.strip_suffix('"'));
    inner.filter(|v| !v.contains('"')).unwrap_or(value)
}

pub(crate) struct Document {
    pub(crate) sections: Vec<Section>,
}

impl Document {
    pub fn parse(text: &str) -> Result<Self, ModelError> {
        let mut sections: Vec<Section> = Vec::new();
        for (index, line) in text.lines().enumerate() {
            let number = index + 1;
            let line = split_comment(line).0.trim();
            if line.is_empty() {
                continue;
            }
            if let Some(name) = line.strip_prefix('[') {
                let name = name
                    .strip_suffix(']')
                    .ok_or_else(|| ModelError::new(number, "\"]\" missing"))?;
                let path: Vec<String> = name.split('.').map(|p| p.trim().to_owned()).collect();
                if path.iter().any(String::is_empty) {
                    return Err(ModelError::new(number, "Section name missing"));
                }
                if let Some(other) = sections.iter().find(|s| s.path == path) {
                    let message =
                        format!("Duplicate section [{name}], first in line {}", other.line);
                    return Err(ModelError::new(number, message));
                }
                sections.push(Section {
                    line: number,
                    path,
                    entries: Vec::new(),
                    used: Cell::new(false),
                });
                continue;
            }
            let section = sections.last_mut().ok_or_else(|| {
                ModelError::new(number, "Section header missing, e.g. [geometry]")
            })?;
            // Entries without a value are switches, such as "fixed".
            let (key, value) = line.split_once('=').unwrap_or((line, ""));
            let key = key.trim().to_owned();
            if key.is_empty() {
                return Err(ModelError::new(number, "Name missing before \"=\""));
            }
            if section.entries.iter().any(|entry| entry.key == key) {
                return Err(ModelError::new(
                    number,
                    format!("Duplicate entry \"{key}\""),
                ));
            }
            let value = unquoted(value.trim()).to_owned();
            section.entries.push(Entry::new(number, key, value));
        }
        Ok(Document { sections })
    }

    /// The same sections, of which nothing has been looked up.
    pub fn copy(&self) -> Self {
        let copy = |section: &Section| {
            let mut copy = Section::new(section.line, section.path.clone());
            let entries = section.entries.iter();
            let entries = entries.map(|e| Entry::new(e.line, e.key.clone(), e.value.clone()));
            copy.entries = entries.collect();
            copy
        };
        Document {
            sections: self.sections.iter().map(copy).collect(),
        }
    }

    /// Counts everything as looked up that was so in a copy.
    pub fn mark_used(&self, copy: &Document) {
        for section in &self.sections {
            let same = copy
                .sections
                .iter()
                .filter(|other| other.line == section.line);
            for other in same.filter(|other| other.path == section.path) {
                section.used.set(section.used.get() || other.used.get());
                for entry in &section.entries {
                    let mut others = other.entries.iter();
                    let is_used = others.any(|e| e.line == entry.line && e.used.get());
                    entry.used.set(entry.used.get() || is_used);
                }
            }
        }
    }

    pub fn section(&self, name: &str) -> Option<&Section> {
        let section = self.sections.iter().find(|s| s.path == [name])?;
        section.used.set(true);
        Some(section)
    }

    /// Sections below a name: `heat.left` and `heat.right` for `heat`.
    pub fn subsections(&self, name: &str) -> impl Iterator<Item = &Section> {
        self.sections
            .iter()
            .filter(move |s| s.path.len() == 2 && s.path[0] == name)
            .inspect(|section| section.used.set(true))
    }

    /// A section and those below it.
    pub fn sections_of(&mut self, name: &str) -> impl Iterator<Item = &mut Section> {
        let sections = self.sections.iter_mut();
        sections.filter(move |s| s.path.len() <= 2 && s.path[0] == name)
    }

    pub fn names(&self) -> impl Iterator<Item = String> {
        self.sections.iter().map(Section::name)
    }

    /// Sections one level below a path: `equation.u.left` for `equation.u`.
    pub fn sections_below(&self, path: &[String]) -> impl Iterator<Item = &Section> {
        self.sections
            .iter()
            .filter(move |s| s.path.len() == path.len() + 1 && s.path.starts_with(path))
            .inspect(|section| section.used.set(true))
    }

    /// Reports the first section or entry that has not been looked up.
    pub fn check_unused(&self) -> Result<(), ModelError> {
        for section in &self.sections {
            if !section.used.get() {
                let message = format!("Unknown or unused section [{}]", section.name());
                return Err(ModelError::new(section.line, message));
            }
            if let Some(entry) = section.unused() {
                let message = format!(
                    "Unknown or unused entry \"{}\" in [{}]",
                    entry.key,
                    section.name()
                );
                return Err(ModelError::new(entry.line, message));
            }
        }
        Ok(())
    }
}
