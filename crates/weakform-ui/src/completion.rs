//! Suggestions for fields that refer to something by its name.

use std::ops::Range;

use crate::controls::{CORNER, Id, Ui, id, width};
use crate::editor::{Clipboard, Editor};
use crate::input::Event;
use crate::list::{ROW, Row, list, matching};
use crate::paint::Rect;

/// How a field refers to names.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Refers {
    /// A formula, in which names are completed while they are typed.
    Formula,
    /// A formula that is a single name most of the time.
    Quantity,
    Name,
    /// Names with commas in between.
    List,
}

/// The names that a field can refer to.
#[derive(Clone, Copy, Debug)]
pub struct Names<'a> {
    pub rows: &'a [Row],
    pub refers: Refers,
}

/// How a suggestion was accepted.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Way {
    Pointer,
    Enter,
    Tab,
}

/// What happens to a field after a suggestion was accepted.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Outcome {
    /// More can be typed.
    Open,
    /// The new text is valid already, but more names can be chosen.
    Changed,
    Complete,
}

/// Suggestions that are drawn above everything else.
struct Menu {
    id: Id,
    /// The field to which they belong.
    field: Rect,
    rows: Vec<Row>,
    position: Option<usize>,
    chosen: Option<Vec<String>>,
}

/// The state of the suggestions for the field that is being edited.
#[derive(Default)]
pub struct Completion {
    /// Whether they are visible, if this is not the usual state.
    is_open: Option<bool>,
    /// Whether something was typed since all names were shown.
    is_typed: bool,
    /// The row that was reached with the keys.
    position: Option<usize>,
    /// Whether it has to become visible.
    is_moved: bool,
    /// The value of a row that was clicked.
    taken: Option<(Id, String)>,
    menu: Option<Menu>,
    /// The place of the suggestions, below which nothing reacts to the pointer.
    pub cover: Option<Rect>,
}

/// The characters that a suggestion replaces if the cursor is behind some of them.
fn token(text: &str, column: usize, names: Names) -> Range<usize> {
    let letters: Vec<char> = text.chars().collect();
    let column = column.min(letters.len());
    let all = 0..letters.len();
    match names.refers {
        Refers::Name => all,
        Refers::List => {
            let is_end = |letter: &char| *letter == ',';
            let start = letters[..column].iter().rposition(is_end);
            let mut start = start.map_or(0, |index| index + 1);
            let end = letters[column..].iter().position(is_end);
            let mut end = end.map_or(letters.len(), |index| column + index);
            while start < end && letters[start] == ' ' {
                start += 1;
            }
            while start < end && letters[end - 1] == ' ' {
                end -= 1;
            }
            start..end
        }
        Refers::Formula | Refers::Quantity => {
            // Names of results may contain spaces, as do descriptions.
            let lower = text.to_lowercase();
            let is_begun = |row: &Row| {
                let mut texts = [&row.title, &row.remark].into_iter();
                texts.any(|text| text.to_lowercase().starts_with(&lower))
            };
            if names.refers == Refers::Quantity
                && column == letters.len()
                && names.rows.iter().any(is_begun)
            {
                return all;
            }
            let is_other = |letter: &char| !letter.is_alphanumeric() && *letter != '_';
            let start = letters[..column].iter().rposition(is_other);
            let start = start.map_or(0, |index| index + 1);
            let end = letters[column..].iter().position(is_other);
            let end = end.map_or(letters.len(), |index| column + index);
            // The exponent of a number is no name.
            if start == column || letters[start].is_ascii_digit() {
                return column..column;
            }
            start..end
        }
    }
}

fn part(text: &str, range: Range<usize>) -> String {
    text.chars().skip(range.start).take(range.len()).collect()
}

fn items(text: &str) -> Vec<String> {
    let items = text.split(',').map(str::trim);
    let items = items.filter(|item| !item.is_empty());
    items.map(str::to_owned).collect()
}

/// Replaces characters of the only line.
fn replace(editor: &mut Editor, range: Range<usize>, text: &str) {
    editor.anchor.column = range.start;
    editor.cursor.column = range.end;
    let event = Event::Text(text.to_owned());
    editor.handle(&event, 1, &mut Clipboard::default());
}

impl Completion {
    /// Begins with another field.
    pub fn begin(&mut self) {
        *self = Completion {
            cover: self.cover,
            ..Completion::default()
        };
    }

    /// The text of the field was changed by the user.
    pub fn typed(&mut self) {
        self.is_open = Some(true);
        self.is_typed = true;
        self.position = None;
        self.is_moved = true;
    }

    fn is_open(&self, names: Names) -> bool {
        self.is_open.unwrap_or(names.refers != Refers::Formula)
    }

    /// Shows all names, or none.
    pub fn toggle(&mut self, names: Names) {
        let is_open = self.is_open(names);
        self.is_open = Some(!is_open);
        self.is_typed = false;
        self.position = None;
        self.is_moved = true;
    }

    pub fn close(&mut self) {
        self.is_open = Some(false);
        self.position = None;
    }

    /// The rows that are visible, and the text for which they were found.
    fn rows(&self, editor: &Editor, names: Names) -> (Vec<Row>, String) {
        let text = editor.text();
        let word = part(&text, token(&text, editor.cursor.column, names));
        if !self.is_open(names) {
            return (Vec::new(), word);
        }
        if !self.is_typed {
            return (names.rows.to_vec(), String::new());
        }
        let is_formula = matches!(names.refers, Refers::Formula | Refers::Quantity);
        if word.is_empty() && is_formula {
            return (Vec::new(), word);
        }
        let mut rows = matching(names.rows, &word);
        if names.refers != Refers::List && rows.len() == 1 && rows[0].value == word {
            rows.clear();
        }
        (rows, word)
    }

    /// Whether suggestions are visible.
    pub fn has_rows(&self, editor: &Editor, names: Names) -> bool {
        !self.rows(editor, names).0.is_empty()
    }

    /// The row that a key accepts, out of those that are visible.
    fn accepted(&self, (rows, word): &(Vec<Row>, String), refers: Refers) -> Option<usize> {
        if self.position.is_some() {
            return self.position.filter(|index| *index < rows.len());
        }
        let first = rows.first().filter(|_| self.is_typed)?;
        if word.is_empty() || rows.iter().any(|row| row.value == *word) {
            return None;
        }
        let word = word.to_lowercase();
        let is_begun = |text: &str| text.to_lowercase().starts_with(&word);
        // A single letter may be a name that is defined later.
        let is_clear =
            word.chars().count() > 1 && (is_begun(&first.title) || is_begun(&first.remark));
        (matches!(refers, Refers::Name | Refers::List) || is_clear).then_some(0)
    }

    /// Goes to another row, or shows all names.
    pub fn step(&mut self, editor: &Editor, names: Names, is_down: bool) {
        let shown = self.rows(editor, names);
        if shown.0.is_empty() {
            if is_down && !self.is_open(names) {
                self.toggle(names);
            }
            return;
        }
        let last = shown.0.len() - 1;
        let present = self.position.or(match names.refers {
            Refers::Formula => None,
            refers => self.accepted(&shown, refers),
        });
        self.position = match (present, is_down) {
            (None, true) => Some(0),
            (None, false) => Some(last),
            (Some(index), true) => Some((index + 1).min(last)),
            (Some(index), false) => Some(index.saturating_sub(1)),
        };
        self.is_moved = true;
    }

    /// Takes the row that a key accepts, if there is one.
    pub fn accept_key(&mut self, editor: &mut Editor, names: Names, way: Way) -> Option<Outcome> {
        let shown = self.rows(editor, names);
        // Formulas remain as they were typed unless a name is asked for.
        if names.refers == Refers::Formula && way == Way::Enter && self.position.is_none() {
            return None;
        }
        let index = self.accepted(&shown, names.refers)?;
        Some(self.accept(editor, names, &shown.0[index].value, way))
    }

    /// Adds or removes a name that was chosen somewhere else.
    pub fn choose(&mut self, id: Id, value: &str) {
        self.taken = Some((id, value.to_owned()));
    }

    /// Takes the row that was clicked, if there is one.
    pub fn accept_click(&mut self, id: Id, editor: &mut Editor, names: Names) -> Option<Outcome> {
        let (_, value) = self.taken.take_if(|(owner, _)| *owner == id)?;
        Some(self.accept(editor, names, &value, Way::Pointer))
    }

    fn accept(&mut self, editor: &mut Editor, names: Names, value: &str, way: Way) -> Outcome {
        let text = editor.text();
        let range = token(&text, editor.cursor.column, names);
        let length = text.chars().count();
        let is_typed = std::mem::take(&mut self.is_typed);
        match names.refers {
            Refers::Name => {
                replace(editor, 0..length, value);
                Outcome::Complete
            }
            Refers::List => {
                let word = part(&text, range.clone());
                let is_name = names.rows.iter().any(|row| row.value == word);
                let mut chosen = items(&text);
                // What was typed is only the beginning of a name.
                if is_typed && !word.is_empty() && !is_name {
                    let index = items(&part(&text, 0..range.start)).len();
                    chosen.remove(index);
                    if !chosen.iter().any(|name| name == value) {
                        chosen.insert(index, value.to_owned());
                    }
                } else if let Some(index) = chosen.iter().position(|name| name == value) {
                    chosen.remove(index);
                } else {
                    chosen.push(value.to_owned());
                }
                replace(editor, 0..length, &chosen.join(", "));
                Outcome::Changed
            }
            Refers::Formula | Refers::Quantity => {
                // All names are shown while the whole text is selected.
                let is_all = names.refers == Refers::Quantity && !is_typed;
                let range = if is_all { 0..length } else { range };
                let rest = part(&text, range.end..length);
                let name = value.strip_suffix('(').filter(|_| rest.starts_with('('));
                replace(editor, range, name.unwrap_or(value));
                self.close();
                let is_name = editor.text() == value;
                let is_complete = match way {
                    Way::Pointer => is_name && names.refers == Refers::Quantity,
                    Way::Enter => rest.is_empty(),
                    Way::Tab => false,
                };
                match is_complete && !value.ends_with('(') {
                    true => Outcome::Complete,
                    false => Outcome::Open,
                }
            }
        }
    }

    /// Prepares the suggestions below a field.
    pub fn show(&mut self, id: Id, field: Rect, editor: &Editor, names: Names) {
        let shown = self.rows(editor, names);
        let position = match names.refers {
            Refers::Formula => self.position,
            refers => self.accepted(&shown, refers),
        };
        let (rows, _) = shown;
        let is_missing = names.rows.is_empty() && self.is_open(names) && !self.is_typed;
        if rows.is_empty() && !is_missing {
            return;
        }
        self.menu = Some(Menu {
            id,
            field,
            rows,
            position,
            chosen: (names.refers == Refers::List).then(|| items(&editor.text())),
        });
    }
}

impl Ui<'_> {
    /// Draws the suggestions for the field that is being edited.
    pub fn show_suggestions(&mut self) {
        const MOST: f64 = 9.5;
        let completion = &mut self.memory.completion;
        completion.cover = None;
        let is_moved = std::mem::take(&mut completion.is_moved);
        let Some(menu) = completion.menu.take() else {
            return;
        };
        let screen = self.paint.area();
        let count = menu.rows.len().max(1) as f64;
        let widest = |text: fn(&Row) -> &str| {
            let widths = menu.rows.iter().map(|row| width(text(row)));
            widths.fold(0.0, f64::max)
        };
        let marks = if menu.chosen.is_some() { 24.0 } else { 0.0 };
        let needed = widest(|row| &row.title).max(60.0) + widest(|row| &row.remark) + marks + 56.0;
        let size = [
            needed.clamp(menu.field.width(), 480.0_f64.max(menu.field.width())),
            count.min(MOST) * ROW + 10.0,
        ];
        let left = menu.field.left.min(screen.right - size[0] - 8.0).max(8.0);
        let below = menu.field.bottom + 3.0;
        let top = match below + size[1] > screen.bottom - 4.0 {
            true => (menu.field.top - 3.0 - size[1]).max(4.0),
            false => below,
        };
        let frame = Rect::new(left, top, size[0], size[1]);
        let theme = self.theme;
        self.paint.fronts.push(frame);
        self.paint
            .shadow(frame, CORNER + 2.0, 20.0, 1.4 * theme.shadow);
        self.paint
            .frame(frame, CORNER + 2.0, theme.edge, theme.panel);
        let control = id((menu.id, "suggestions"));
        // The field stays in use during clicks on its suggestions.
        let focus = self.memory.focus;
        self.touch(control, frame);
        let area = frame.inset(5.0);
        if is_moved {
            let row = menu.position.unwrap_or(0) as f64 * ROW;
            self.show(control, area, [row, row + ROW]);
        }
        let place = (menu.rows.as_slice(), menu.position);
        let clicked = list(self, control, area, place, menu.chosen.as_deref());
        if menu.rows.is_empty() {
            let middle = area.top + ROW / 2.0;
            self.label("None", area.left + 8.0, middle, theme.faint);
        }
        self.memory.focus = focus;
        let completion = &mut self.memory.completion;
        if let Some(index) = clicked {
            completion.taken = Some((menu.id, menu.rows[index].value.clone()));
        }
        completion.cover = Some(frame);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The text after typing at the end and a key, with what happens then.
    fn complete(refers: Refers, text: &str, way: Way) -> (String, Option<Outcome>) {
        let rows = [
            Row::new("T", "Temperature [K]"),
            Row::new("T_x", "∂T/∂x [K/m]"),
            Row::new("von_mises", "Von Mises stress [Pa]"),
            Row::titled("sin(", "sin(x)", "Function"),
            Row::new("k_t", "Turbulent kinetic energy [m²/s²]"),
            Row::new("peak value", "Derived value"),
        ];
        let names = Names {
            rows: &rows,
            refers,
        };
        let mut editor = Editor::field("");
        replace(&mut editor, 0..0, text);
        let mut completion = Completion::default();
        completion.typed();
        let outcome = completion.accept_key(&mut editor, names, way);
        (editor.text(), outcome)
    }

    #[test]
    fn names_are_completed_where_the_cursor_is() {
        let complete = |refers, text: &str, way, expected: &str, outcome: Option<Outcome>| {
            let result = complete(refers, text, way);
            assert_eq!(result, (expected.to_owned(), outcome), "{text}");
        };
        let (open, done) = (Some(Outcome::Open), Some(Outcome::Complete));
        complete(Refers::Quantity, "von", Way::Enter, "von_mises", done);
        // The meaning is as good as the name.
        complete(Refers::Quantity, "temp", Way::Enter, "T", done);
        complete(Refers::Quantity, "peak v", Way::Enter, "peak value", done);
        complete(Refers::Quantity, "T", Way::Enter, "T", None);
        complete(Refers::Formula, "2*von", Way::Tab, "2*von_mises", open);
        complete(Refers::Formula, "1 + si", Way::Tab, "1 + sin(", open);
        // Formulas are not changed without being asked, nor are numbers and new names.
        complete(Refers::Formula, "2*von", Way::Enter, "2*von", None);
        complete(Refers::Formula, "2e", Way::Tab, "2e", None);
        complete(Refers::Quantity, "k", Way::Enter, "k", None);
        let changed = Some(Outcome::Changed);
        complete(
            Refers::List,
            "T_x, mis",
            Way::Enter,
            "T_x, von_mises",
            changed,
        );
        complete(Refers::List, "T_x, T", Way::Enter, "T_x, T", None);
    }
}
