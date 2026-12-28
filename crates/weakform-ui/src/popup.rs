//! Lists and questions that open above everything else.

use std::path::{Path, PathBuf};
use std::rc::Rc;

use weakform_model::MATERIAL_LIBRARY;

use crate::app::{Model, Next};
use crate::change::Draft;
use crate::controls::{Style, Ui, id, is_text};
use crate::export::Content;
use crate::input::{Event, Key};
use crate::list::{ROW, Row, list, matching};
use crate::paint::Rect;

/// What a file is chosen for.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Purpose {
    Open,
    Save,
    /// Write what is visible to a file.
    Export(Content),
    Value(Target),
}

/// An entry whose value is the name of a file.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Target {
    pub section: String,
    pub key: &'static str,
    /// The kind that the section gets, if it has several ones.
    pub kind: Option<&'static str>,
    /// Endings of files that are possible.
    pub endings: Vec<&'static str>,
}

type Take = Rc<dyn Fn(&mut Model, &str)>;

/// A file in a list, or a directory.
#[derive(Clone, Debug, PartialEq, Eq)]
struct Entry {
    name: String,
    path: PathBuf,
    is_directory: bool,
}

#[derive(Clone)]
enum Kind {
    /// One row is chosen.
    Menu {
        rows: Vec<Row>,
        at: [f64; 2],
        take: Take,
    },
    Files {
        directory: PathBuf,
        entries: Vec<Entry>,
        purpose: Purpose,
    },
    Question(Next),
}

#[derive(Clone)]
pub struct Popup {
    kind: Kind,
    /// What was typed: a part of a name, or the name of a file.
    text: String,
    /// Whether typing replaces the text, which is only a suggestion.
    is_selected: bool,
    /// The entry of the list that the key Enter takes.
    position: usize,
    is_new: bool,
}

impl Purpose {
    /// Endings of the files that can be chosen.
    fn endings(&self) -> Vec<&'static str> {
        match self {
            Purpose::Open => vec![".model", ".step", ".stp", ".stl", ".dxf", ".msh", "points"],
            Purpose::Save => vec![".model"],
            Purpose::Export(content) => vec![content.ending()],
            Purpose::Value(target) => target.endings.clone(),
        }
    }
}

fn list_files(directory: &Path, purpose: &Purpose) -> Vec<Entry> {
    let endings = purpose.endings();
    let is_suitable = |name: &str| {
        let name = name.to_lowercase();
        endings.iter().any(|ending| name.ends_with(ending))
    };
    let mut entries = Vec::new();
    if let Some(parent) = directory.parent() {
        entries.push(Entry {
            name: "..".to_owned(),
            path: parent.to_owned(),
            is_directory: true,
        });
    }
    let Ok(files) = std::fs::read_dir(directory) else {
        return entries;
    };
    let mut found: Vec<Entry> = files
        .flatten()
        .map(|file| Entry {
            name: file.file_name().to_string_lossy().into_owned(),
            is_directory: file.path().is_dir(),
            path: file.path(),
        })
        .filter(|entry| !entry.name.starts_with('.'))
        .filter(|entry| entry.is_directory || is_suitable(&entry.name))
        .collect();
    found.sort_by_key(|entry| (!entry.is_directory, entry.name.to_lowercase()));
    entries.extend(found);
    entries
}

impl Popup {
    fn new(kind: Kind, text: &str) -> Self {
        Popup {
            kind,
            text: text.to_owned(),
            is_selected: false,
            position: 0,
            is_new: true,
        }
    }

    /// A list at a place, of which one row can be chosen.
    pub fn menu(rows: Vec<Row>, at: [f64; 2], take: impl Fn(&mut Model, &str) + 'static) -> Self {
        let take = Rc::new(take);
        Popup::new(Kind::Menu { rows, at, take }, "")
    }

    pub fn files(directory: &Path, purpose: Purpose, name: &str) -> Self {
        let kind = Kind::Files {
            directory: directory.to_owned(),
            entries: list_files(directory, &purpose),
            purpose,
        };
        Popup::new(kind, name)
    }

    /// Asks where to save, with a suggestion for the name.
    pub fn save(directory: &Path, purpose: Purpose, name: &str) -> Self {
        Popup {
            is_selected: true,
            ..Popup::files(directory, purpose, name)
        }
    }

    pub fn question(next: Next) -> Self {
        Popup::new(Kind::Question(next), "")
    }
}

/// How a file is reached from a directory, if both have something in common.
fn relative(path: &Path, directory: &Path) -> String {
    let common = path
        .components()
        .zip(directory.components())
        .take_while(|(a, b)| a == b)
        .count();
    let up = directory.components().count() - common;
    // The root alone is not worth it, and other drives have not even that.
    if common < 2 {
        return path.display().to_string();
    }
    let steps = std::iter::repeat_n("..".to_owned(), up);
    let rest = path.components().skip(common);
    let rest = rest.map(|part| part.as_os_str().to_string_lossy().into_owned());
    steps.chain(rest).collect::<Vec<_>>().join("/")
}

/// Names of known materials, with their kind and density.
pub fn library() -> Vec<Row> {
    let mut rows: Vec<Row> = Vec::new();
    let mut is_material = false;
    for line in MATERIAL_LIBRARY.lines() {
        let (text, comment) = line.split_once('#').unwrap_or((line, ""));
        let text = text.trim();
        if let Some(name) = text.strip_prefix('[') {
            // Tables and curves have a dot in their names.
            is_material = !name.contains('.');
            if is_material {
                rows.push(Row::new(name.trim_end_matches(']'), comment.trim()));
            }
        } else if is_material
            && let Some(density) = text.strip_prefix("density = ")
            && let Some(row) = rows.last_mut()
        {
            let comma = if row.remark.is_empty() { "" } else { ", " };
            row.remark += &format!("{comma}{density} kg/m³");
        }
    }
    rows
}

/// What the keys do in a list with a number of rows. Returns whether Enter was pressed.
fn control(ui: &mut Ui, popup: &mut Popup, count: usize) -> bool {
    let last = count.saturating_sub(1);
    if ui.input.take_key(Key::Down, false) {
        popup.position += 1;
    }
    if ui.input.take_key(Key::Up, false) {
        popup.position = popup.position.saturating_sub(1);
    }
    popup.position = popup.position.min(last);
    if ui.input.take_key(Key::Backspace, false) {
        if std::mem::take(&mut popup.is_selected) {
            popup.text.clear();
        }
        popup.text.pop();
        popup.position = 0;
    }
    for event in std::mem::take(&mut ui.input.typed) {
        if is_text(&event)
            && let Event::Text(text) | Event::Pasted(text) = event
        {
            if std::mem::take(&mut popup.is_selected) {
                popup.text.clear();
            }
            popup.text += text.lines().next().unwrap_or("");
            popup.position = 0;
        } else {
            ui.input.typed.push(event);
        }
    }
    ui.input.take_key(Key::Enter, false)
}

impl Model {
    pub(crate) fn show_popup(&mut self, ui: &mut Ui) {
        let Some(mut popup) = self.popup.take() else {
            return;
        };
        // The click that opened the popup is not one for it.
        if std::mem::take(&mut popup.is_new) {
            ui.memory.focus = None;
            ui.memory.active = None;
            self.popup = Some(popup);
            return;
        }
        ui.is_enabled = true;
        if ui.input.take_key(Key::Escape, false) {
            return;
        }
        let kind = popup.kind.clone();
        let is_open = match kind {
            Kind::Menu { rows, at, take } => {
                let (is_open, taken) = show_list(ui, &mut popup, &rows, at);
                if let Some(value) = taken {
                    take(self, &value);
                }
                is_open
            }
            Kind::Files { purpose, .. } => self.show_files(ui, &mut popup, &purpose),
            Kind::Question(next) => self.show_question(ui, &next),
        };
        // An answer may have opened another popup.
        if is_open && self.popup.is_none() {
            self.popup = Some(popup);
        }
    }

    fn show_files(&mut self, ui: &mut Ui, popup: &mut Popup, purpose: &Purpose) -> bool {
        let is_saving = matches!(purpose, Purpose::Save | Purpose::Export(_));
        let Kind::Files {
            directory, entries, ..
        } = &popup.kind
        else {
            return false;
        };
        let (directory, entries) = (directory.clone(), entries.clone());
        let is_shown = |entry: &&Entry| {
            let is_parent = entry.name == "..";
            is_saving
                || popup.text.is_empty()
                || !is_parent
                    && entry
                        .name
                        .to_lowercase()
                        .contains(&popup.text.to_lowercase())
        };
        let shown: Vec<Entry> = entries.iter().filter(is_shown).cloned().collect();
        let is_entered = control(ui, popup, shown.len());
        // The part of a path before the last slash
        if let Some((start, name)) = popup.text.rsplit_once('/') {
            let home = start.strip_prefix('~').zip(std::env::home_dir());
            let folder = match home {
                Some((rest, home)) => home.join(rest.trim_start_matches('/')),
                None => directory.join(format!("{start}/")),
            };
            if folder.is_dir() {
                let name = name.to_owned();
                *popup = Popup::files(&folder, purpose.clone(), &name);
                return true;
            }
        }
        let screen = ui.paint.area();
        let width = 520.0_f64.min(screen.width() - 20.0);
        let height = 460.0_f64.min(screen.height() - 20.0);
        let [x, y] = screen.middle();
        let frame = Rect::new(x - width / 2.0, y - height / 2.0, width, height);
        dialog(ui, frame);
        let mut area = frame.inset(14.0);
        let title = match purpose {
            Purpose::Open => "Open File",
            Purpose::Save => "Save As",
            Purpose::Export(_) => "Export",
            Purpose::Value(..) => "Select File",
        };
        let head = area.take_top(22.0);
        ui.title(title, head, ui.theme.ink);
        let place = area.take_top(22.0);
        ui.short_label(&directory.display().to_string(), place, ui.theme.faint);
        let mut buttons = area.take_bottom(28.0);
        area.take_bottom(8.0);
        let field = area.take_bottom(28.0);
        area.take_bottom(8.0);
        ui.paint
            .frame(field, 4.0, ui.theme.accent, ui.theme.surface);
        let inner = field.inset(6.0);
        if popup.text.is_empty() {
            let hint = if is_saving { "File name" } else { "Filter" };
            ui.short_label(hint, inner, ui.theme.faint);
        } else {
            if popup.is_selected {
                let width = crate::controls::width(&popup.text).min(inner.width());
                let ground = Rect::new(inner.left, inner.top, width, inner.height());
                ui.paint.fill(ground, ui.theme.selected);
            }
            ui.short_label(&popup.text, inner, ui.theme.ink);
        }
        if is_saving {
            let x = inner.left + crate::controls::width(&popup.text) + 1.0;
            ui.paint
                .fill(Rect::new(x, inner.top, 1.0, inner.height()), ui.theme.ink);
        }
        let rows: Vec<Row> = shown
            .iter()
            .map(|entry| match entry.is_directory {
                true => Row::new(&format!("{}/", entry.name), ""),
                false => Row::new(&entry.name, ""),
            })
            .collect();
        let position = (!is_saving).then_some(popup.position);
        let clicked = list(ui, control_of(area), area, (&rows, position), None);
        if !is_saving && entries.iter().all(|entry| entry.is_directory) {
            let endings = purpose.endings().join(", ");
            let text = format!("No matching files ({endings})");
            ui.short_label(&text, area.take_bottom(22.0), ui.theme.faint);
        }
        let action = buttons.take_right(84.0);
        buttons.take_right(8.0);
        let cancel = buttons.take_right(84.0);
        if ui.button(id("cancel"), cancel, "Cancel", Style::Normal) {
            return false;
        }
        let label = if is_saving { "Save" } else { "Open" };
        let is_done = ui.button(id("take"), action, label, Style::Primary) || is_entered;
        if is_saving && is_done && !popup.text.trim().is_empty() {
            let mut name = popup.text.trim().to_owned();
            let ending = purpose.endings()[0];
            if !name.to_lowercase().ends_with(ending) {
                name += ending;
            }
            let path = directory.join(name);
            if let Purpose::Export(content) = purpose {
                if path.exists() {
                    *popup = Popup::question(Next::Export(*content, path));
                    return true;
                }
                self.export(*content, &path);
                return false;
            }
            // Another file with this name would be lost, so a second click is needed.
            if path.exists() && self.path.as_ref() != Some(&path) {
                *popup = Popup::question(Next::Replace(path));
                return true;
            }
            return !self.save(Some(path));
        }
        let taken = clicked.or((is_done && !is_saving).then_some(popup.position));
        let Some(entry) = taken.and_then(|index| shown.get(index)) else {
            return true;
        };
        if entry.is_directory {
            let name = if is_saving {
                popup.text.clone()
            } else {
                String::new()
            };
            let is_selected = popup.is_selected;
            *popup = Popup::files(&entry.path, purpose.clone(), &name);
            popup.is_selected = is_selected;
        } else if is_saving {
            popup.text.clone_from(&entry.name);
            popup.is_selected = true;
        } else if let Purpose::Value(target) = purpose {
            let value = relative(&entry.path, self.directory());
            let target = target.clone();
            self.edit(move |draft| set_file(draft, &target, &value));
            return false;
        } else {
            self.load(&entry.path);
            return false;
        }
        true
    }

    fn show_question(&mut self, ui: &mut Ui, next: &Next) -> bool {
        let [x, y] = ui.paint.area().middle();
        let frame = Rect::new(x - 190.0, y - 60.0, 380.0, 120.0);
        dialog(ui, frame);
        let mut area = frame.inset(16.0);
        let mut row = area.take_bottom(28.0);
        let is_replacing = matches!(next, Next::Replace(_) | Next::Export(..));
        let text = match next {
            Next::Replace(path) | Next::Export(_, path) => {
                let name = path.file_name().unwrap_or_default().to_string_lossy();
                format!("File exists: {name}. Overwrite?")
            }
            _ => format!("Unsaved changes: {}", self.name()),
        };
        ui.paragraph(&text, area, ui.theme.ink);
        let main = row.take_right(84.0);
        row.take_right(8.0);
        let label = if is_replacing { "Overwrite" } else { "Save" };
        if ui.button(id("main"), main, label, Style::Primary) {
            // What replaces a file does not save the model first.
            if is_replacing || self.save(None) {
                self.proceed(next.clone());
            }
            return false;
        }
        if !is_replacing {
            let lose = row.take_right(84.0);
            row.take_right(8.0);
            if ui.button(id("lose"), lose, "Discard", Style::Normal) {
                self.proceed(next.clone());
                return false;
            }
        }
        let cancel = row.take_right(84.0);
        !ui.button(id("cancel question"), cancel, "Cancel", Style::Normal)
    }
}

/// Lets an entry name a file.
fn set_file(draft: &mut Draft, target: &Target, value: &str) {
    if let Some(kind) = target.kind {
        draft.set_kind(&target.section, kind);
    }
    draft.set(&target.section, target.key, Some(value));
    // These files do not tell their unit.
    if matches!(target.key, "stl" | "msh") && draft.value(&target.section, "unit").is_none() {
        draft.set(&target.section, "unit", Some("0.001"));
    }
}

/// The number of the list in an area.
fn control_of(area: Rect) -> u64 {
    id(("list", area.top as i64))
}

/// Shows a list with a filter. Returns whether it remains open and the value of the row
/// that was clicked.
fn show_list(ui: &mut Ui, popup: &mut Popup, rows: &[Row], at: [f64; 2]) -> (bool, Option<String>) {
    let shown = matching(rows, &popup.text);
    let is_entered = control(ui, popup, shown.len());
    let screen = ui.paint.area();
    let width = |text: &str| crate::controls::width(text);
    let titles = rows.iter().map(|row| width(&row.title)).fold(0.0, f64::max);
    let remarks = rows
        .iter()
        .map(|row| width(&row.remark))
        .fold(0.0, f64::max);
    let width = (titles + remarks + 100.0).clamp(240.0, 520.0);
    // The place does not change while rows are filtered.
    let largest = (ROW * rows.len().max(1) as f64 + 46.0).min(440.0);
    let height = (ROW * shown.len().max(1) as f64 + 46.0).min(440.0);
    let left = at[0].min(screen.right - width - 8.0).max(8.0);
    let top = at[1].min(screen.bottom - largest - 8.0).max(8.0);
    let frame = Rect::new(left, top, width, height);
    if ui.input.pressed[0] && !frame.contains(ui.input.pointer) {
        return (false, None);
    }
    window(ui, frame);
    let mut area = frame.inset(7.0);
    let head = area.take_top(26.0);
    let (text, color) = match popup.text.as_str() {
        "" => ("Filter", ui.theme.faint),
        text => (text, ui.theme.ink),
    };
    ui.short_label(text, head.inset(6.0), color);
    let line = Rect::new(head.left, head.bottom, head.width(), 1.0);
    ui.paint.fill(line, ui.theme.edge);
    area.take_top(5.0);
    let clicked = list(
        ui,
        control_of(area),
        area,
        (&shown, Some(popup.position)),
        None,
    );
    if shown.is_empty() {
        let text = if rows.is_empty() {
            "None"
        } else {
            "No matches"
        };
        ui.label(text, area.left + 8.0, area.top + 12.0, ui.theme.faint);
    }
    let taken = clicked.or(is_entered.then_some(popup.position));
    let value = taken
        .and_then(|index| shown.get(index))
        .map(|row| row.value.clone());
    (value.is_none(), value)
}

/// The background of a popup.
fn window(ui: &mut Ui, frame: Rect) {
    const CORNER: f64 = 12.0;
    let theme = ui.theme;
    ui.paint.fronts.push(frame);
    ui.paint.shadow(frame, CORNER, 32.0, 1.6 * theme.shadow);
    ui.paint.frame(frame, CORNER, theme.edge, theme.panel);
}

/// The background of a question, which has to be answered before anything else.
fn dialog(ui: &mut Ui, frame: Rect) {
    ui.paint.dim([0; 3], 0.35);
    window(ui, frame);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn materials_are_listed_with_their_density() {
        let rows = library();
        assert_eq!(rows[0], Row::new("steel", "structural, 7850 kg/m³"));
        // Not all of them have one.
        let invar = Row::new("invar", "36 % nickel");
        assert!(rows.contains(&invar));
        let dense = rows.iter().filter(|row| row.remark.ends_with("kg/m³"));
        assert_eq!(
            dense.count(),
            MATERIAL_LIBRARY.matches("\ndensity = ").count() - 2
        );
    }

    #[test]
    fn files_are_found_from_the_directory_of_the_model() {
        let from = |path: &str| relative(Path::new(path), Path::new("/home/me/models"));
        assert_eq!(from("/home/me/models/part.step"), "part.step");
        assert_eq!(from("/home/me/parts/a.step"), "../parts/a.step");
        assert_eq!(from("/mnt/a.step"), "/mnt/a.step");
    }
}
