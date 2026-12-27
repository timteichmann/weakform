//! Text that is being edited.

use crate::input::{Event, Key, Modifiers};

/// A place between two characters.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord)]
pub struct Place {
    pub line: usize,
    /// Number of characters before it in the line.
    pub column: usize,
}

/// Text to be exchanged with other programs.
#[derive(Clone, Debug, Default)]
pub struct Clipboard {
    /// What was copied last and has to be handed to the platform.
    pub copied: Option<String>,
    /// Whether the content is needed, which arrives as an event.
    pub is_requested: bool,
}

/// How many earlier versions can be restored.
const MOST_VERSIONS: usize = 200;

#[derive(Clone, Debug, PartialEq, Eq)]
struct Version {
    lines: Vec<String>,
    cursor: Place,
}

/// Lines of text with a cursor and a selection.
#[derive(Clone, Debug)]
pub struct Editor {
    lines: Vec<String>,
    pub cursor: Place,
    /// The other end of the selection, or the place of the cursor.
    pub anchor: Place,
    earlier: Vec<Version>,
    later: Vec<Version>,
    /// Whether the last change was a typed letter, which are undone together.
    is_typing: bool,
    has_one_line: bool,
}

/// The number of bytes before a character.
fn offset(line: &str, column: usize) -> usize {
    line.char_indices()
        .nth(column)
        .map_or(line.len(), |(index, _)| index)
}

fn length(line: &str) -> usize {
    line.chars().count()
}

impl Editor {
    pub fn new(text: &str) -> Self {
        Editor {
            lines: split(text),
            cursor: Place::default(),
            anchor: Place::default(),
            earlier: Vec::new(),
            later: Vec::new(),
            is_typing: false,
            has_one_line: false,
        }
    }

    /// An editor for a single line, all of which is selected.
    pub fn field(text: &str) -> Self {
        let mut editor = Editor::new(text);
        editor.has_one_line = true;
        editor.select_all();
        editor
    }

    pub fn lines(&self) -> &[String] {
        &self.lines
    }

    /// All lines, each with its end.
    pub fn text(&self) -> String {
        if self.has_one_line {
            return self.lines[0].clone();
        }
        let mut text = self.lines.join("\n");
        if !text.is_empty() && !text.ends_with('\n') {
            text.push('\n');
        }
        text
    }

    pub fn select_all(&mut self) {
        self.anchor = Place::default();
        let line = self.lines.len() - 1;
        self.cursor = Place {
            line,
            column: length(&self.lines[line]),
        };
    }

    /// The start and end of the selection.
    pub fn selection(&self) -> [Place; 2] {
        [self.anchor.min(self.cursor), self.anchor.max(self.cursor)]
    }

    pub fn selected(&self) -> String {
        let [start, end] = self.selection();
        let mut parts = Vec::new();
        for (line, text) in (start.line..).zip(&self.lines[start.line..=end.line]) {
            let first = if line == start.line {
                offset(text, start.column)
            } else {
                0
            };
            let last = if line == end.line {
                offset(text, end.column)
            } else {
                text.len()
            };
            parts.push(&text[first..last]);
        }
        parts.join("\n")
    }

    /// Remembers the current version before a change.
    fn remember(&mut self, is_typing: bool) {
        if !(is_typing && self.is_typing) {
            self.earlier.push(Version {
                lines: self.lines.clone(),
                cursor: self.cursor,
            });
            if self.earlier.len() > MOST_VERSIONS {
                self.earlier.remove(0);
            }
        }
        self.later.clear();
        self.is_typing = is_typing;
    }

    fn exchange(&mut self, is_back: bool) -> bool {
        let source = if is_back {
            &mut self.earlier
        } else {
            &mut self.later
        };
        let Some(version) = source.pop() else {
            return false;
        };
        let current = Version {
            lines: std::mem::replace(&mut self.lines, version.lines),
            cursor: self.cursor,
        };
        let target = if is_back {
            &mut self.later
        } else {
            &mut self.earlier
        };
        target.push(current);
        self.cursor = version.cursor;
        self.anchor = self.cursor;
        self.is_typing = false;
        true
    }

    pub fn undo(&mut self) -> bool {
        self.exchange(true)
    }

    pub fn redo(&mut self) -> bool {
        self.exchange(false)
    }

    pub fn can_undo(&self) -> bool {
        !self.earlier.is_empty()
    }

    pub fn can_redo(&self) -> bool {
        !self.later.is_empty()
    }

    fn remove_selection(&mut self) {
        let [start, end] = self.selection();
        let rest = self.lines[end.line][offset(&self.lines[end.line], end.column)..].to_owned();
        let first = &mut self.lines[start.line];
        first.truncate(offset(first, start.column));
        first.push_str(&rest);
        self.lines.drain(start.line + 1..=end.line);
        self.cursor = start;
        self.anchor = start;
    }

    /// Replaces the selection.
    pub fn insert(&mut self, text: &str) {
        let is_letter = length(text) == 1 && text != "\n" && self.cursor == self.anchor;
        self.remember(is_letter);
        self.remove_selection();
        let mut parts = split_exactly(text);
        if self.has_one_line {
            parts = vec![parts.join(" ")];
        }
        let Place { line, column } = self.cursor;
        let place = offset(&self.lines[line], column);
        let rest = self.lines[line].split_off(place);
        let count = parts.len();
        let last = length(&parts[count - 1]);
        self.lines[line].push_str(&parts[0]);
        self.lines
            .splice(line + 1..line + 1, parts.into_iter().skip(1));
        self.lines[line + count - 1].push_str(&rest);
        self.cursor = Place {
            line: line + count - 1,
            column: if count == 1 { column + last } else { last },
        };
        self.anchor = self.cursor;
    }

    /// Replaces some lines by others and shows the first of them.
    pub fn replace_lines(&mut self, range: std::ops::Range<usize>, lines: Vec<String>) {
        self.remember(false);
        let line = range.start;
        self.lines.splice(range, lines);
        if self.lines.is_empty() {
            self.lines.push(String::new());
        }
        self.go_to(line);
    }

    /// Replaces everything by lines that a change made of it.
    pub fn set_lines(&mut self, lines: Vec<String>) {
        if lines == self.lines {
            return;
        }
        let same = self.lines.iter().zip(&lines).take_while(|(a, b)| a == b);
        let line = same.count();
        let end = self.lines.len();
        self.replace_lines(0..end, lines);
        self.go_to(line);
    }

    /// Moves the cursor to the beginning of a line.
    pub fn go_to(&mut self, line: usize) {
        self.cursor = Place {
            line: line.min(self.lines.len() - 1),
            column: 0,
        };
        self.anchor = self.cursor;
    }

    /// The closest place that exists.
    pub fn bounded(&self, line: usize, column: usize) -> Place {
        let line = line.min(self.lines.len() - 1);
        Place {
            line,
            column: column.min(length(&self.lines[line])),
        }
    }

    /// The place before or after another one, or the beginning or end of a word.
    fn neighbor(&self, place: Place, is_forward: bool, by_word: bool) -> Place {
        let line = &self.lines[place.line];
        let mut column = place.column;
        if is_forward {
            if column == length(line) {
                return if place.line + 1 < self.lines.len() {
                    Place {
                        line: place.line + 1,
                        column: 0,
                    }
                } else {
                    place
                };
            }
            column += 1;
        } else {
            if column == 0 {
                return match place.line.checked_sub(1) {
                    Some(line) => Place {
                        line,
                        column: length(&self.lines[line]),
                    },
                    None => place,
                };
            }
            column -= 1;
        }
        if by_word {
            let characters: Vec<char> = line.chars().collect();
            let is_word =
                |index: usize| characters[index].is_alphanumeric() || characters[index] == '_';
            if is_forward {
                while column < characters.len() && (is_word(column) || !is_word(column - 1)) {
                    column += 1;
                }
            } else {
                while column > 0 && (is_word(column - 1) || !is_word(column)) {
                    column -= 1;
                }
            }
        }
        Place {
            line: place.line,
            column,
        }
    }

    fn move_to(&mut self, place: Place, keeps_anchor: bool) {
        self.cursor = place;
        if !keeps_anchor {
            self.anchor = place;
        }
        self.is_typing = false;
    }

    /// Selects the word around the cursor.
    pub fn select_word(&mut self) {
        let start = Place {
            column: self.cursor.column + 1,
            ..self.cursor
        };
        let start = self.bounded(start.line, start.column);
        self.anchor = self.neighbor(start, false, true);
        self.cursor = self.neighbor(self.anchor, true, true);
        while self.cursor.column > self.anchor.column + 1 && self.selected().ends_with(' ') {
            self.cursor.column -= 1;
        }
    }

    /// Handles what was typed and returns whether the text changed. `page` is the number
    /// of lines that are visible.
    pub fn handle(&mut self, event: &Event, page: usize, clipboard: &mut Clipboard) -> bool {
        let (key, modifiers) = match event {
            Event::Text(text) | Event::Pasted(text) => {
                self.insert(text);
                return true;
            }
            Event::Key(key, modifiers) => (*key, *modifiers),
            _ => return false,
        };
        let Modifiers { shift, control } = modifiers;
        let Place { line, column } = self.cursor;
        let has_selection = self.cursor != self.anchor;
        match key {
            Key::Left | Key::Right if has_selection && !shift && !control => {
                let [start, end] = self.selection();
                self.move_to(if key == Key::Left { start } else { end }, false);
            }
            Key::Left => self.move_to(self.neighbor(self.cursor, false, control), shift),
            Key::Right => self.move_to(self.neighbor(self.cursor, true, control), shift),
            Key::Up => self.move_to(self.bounded(line.saturating_sub(1), column), shift),
            Key::Down => self.move_to(self.bounded(line + 1, column), shift),
            Key::PageUp => self.move_to(self.bounded(line.saturating_sub(page), column), shift),
            Key::PageDown => self.move_to(self.bounded(line + page, column), shift),
            Key::Home if control => self.move_to(Place::default(), shift),
            Key::End if control => self.move_to(self.bounded(usize::MAX, usize::MAX), shift),
            Key::Home => self.move_to(Place { line, column: 0 }, shift),
            Key::End => self.move_to(self.bounded(line, usize::MAX), shift),
            Key::Backspace | Key::Delete => {
                self.remember(false);
                if !has_selection {
                    self.anchor = self.neighbor(self.cursor, key == Key::Delete, control);
                }
                self.remove_selection();
                return true;
            }
            Key::Enter if !self.has_one_line => {
                self.insert("\n");
                return true;
            }
            Key::Letter('a') if control => self.select_all(),
            Key::Letter('c' | 'x') if control && has_selection => {
                clipboard.copied = Some(self.selected());
                if key == Key::Letter('x') {
                    self.remember(false);
                    self.remove_selection();
                    return true;
                }
            }
            Key::Letter('v') if control => clipboard.is_requested = true,
            Key::Letter('z') if control => return if shift { self.redo() } else { self.undo() },
            Key::Letter('y') if control => return self.redo(),
            _ => {}
        }
        false
    }
}

/// Parts between line breaks, of which there is at least one.
fn split_exactly(text: &str) -> Vec<String> {
    let lines = text.split('\n');
    lines
        .map(|line| line.trim_end_matches('\r').replace('\t', "    "))
        .collect()
}

/// The lines of a text, without an empty one after the last end of a line.
fn split(text: &str) -> Vec<String> {
    let mut lines = split_exactly(text);
    if lines.len() > 1 && lines.last().is_some_and(String::is_empty) {
        lines.pop();
    }
    lines
}

#[cfg(test)]
mod tests {
    use super::*;

    fn press(editor: &mut Editor, key: Key, shift: bool, control: bool) -> Clipboard {
        let mut clipboard = Clipboard::default();
        let modifiers = Modifiers { shift, control };
        editor.handle(&Event::Key(key, modifiers), 10, &mut clipboard);
        clipboard
    }

    #[test]
    fn text_is_edited_and_restored() {
        let mut editor = Editor::new("[heat]\nsource = größe\n");
        press(&mut editor, Key::Down, false, false);
        press(&mut editor, Key::End, false, false);
        press(&mut editor, Key::Left, true, true);
        assert_eq!(editor.selected(), "größe");
        for letter in ["1", "2"] {
            editor.insert(letter);
        }
        assert_eq!(editor.text(), "[heat]\nsource = 12\n");
        press(&mut editor, Key::Enter, false, false);
        editor.insert("a = 1\nb");
        assert_eq!(editor.lines(), ["[heat]", "source = 12", "a = 1", "b"]);
        press(&mut editor, Key::Home, false, false);
        press(&mut editor, Key::Backspace, false, false);
        assert_eq!(editor.lines()[2], "a = 1b");
        press(&mut editor, Key::Letter('a'), false, true);
        let copied = press(&mut editor, Key::Letter('x'), false, true).copied;
        assert_eq!(copied.unwrap(), "[heat]\nsource = 12\na = 1b");
        assert_eq!(editor.text(), "");
        while editor.undo() {}
        assert_eq!(editor.text(), "[heat]\nsource = größe\n");
        while editor.redo() {}
        assert_eq!(editor.text(), "");
    }

    #[test]
    fn fields_have_one_line() {
        let mut editor = Editor::field("old");
        editor.insert("1,\n2");
        press(&mut editor, Key::Enter, false, false);
        assert_eq!(editor.text(), "1, 2");
    }
}
