//! Forms and tables for the settings of a section.

use weakform_model::{MATERIAL_LIBRARY, parameter_values};

use crate::app::{Model, Tab, is_permanent};
use crate::catalog::{self, Form, Input, Kind, Place, Setting, Space, Table, Topic};
use crate::change::{Draft, split_accuracy, split_list};
use crate::completion::{Names, Refers};
use crate::controls::{Entry, Id, Style, Ui, id, width};
use crate::icons::{Icon, section_icon};
use crate::library::Wanted;
use crate::list::Row;
use crate::outline::{Item, Part, with_value};
use crate::paint::Rect;
use crate::popup::{Popup, Purpose, Target, library};
use crate::worker::number;

/// Height of a row with a field.
pub(crate) const LINE: f64 = 34.0;
pub(crate) const MARGIN: f64 = 12.0;
/// The part of a row that its label gets.
const LABEL: f64 = 0.48;

/// What a setting means.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Hint {
    title: String,
    lines: Vec<String>,
}

impl Hint {
    fn of(setting: &Setting) -> Self {
        let mut lines = vec![format!("Key: {}", setting.key)];
        let units: Vec<&str> = (0..setting.units.len()).map(|i| setting.unit(i)).collect();
        if units.iter().any(|unit| !unit.is_empty()) {
            let units = units
                .iter()
                .map(|unit| if unit.is_empty() { "1" } else { unit });
            lines.push(format!("Unit: {}", units.collect::<Vec<_>>().join(", ")));
        }
        if !setting.default.is_empty() {
            let default = match setting.input {
                Input::OneOf(_) => readable(setting.default),
                _ => setting.default.to_owned(),
            };
            lines.push(format!("Default: {default}"));
        }
        if !setting.note.is_empty() {
            lines.push(setting.note.to_owned());
        }
        Hint {
            title: setting.label.to_owned(),
            lines,
        }
    }
}

/// Operations of results with their titles.
pub(crate) const OPERATIONS: [(&str, &str); 12] = [
    ("max", "Maximum"),
    ("min", "Minimum"),
    ("integral", "Integral"),
    ("average", "Average"),
    ("at", "Point Value"),
    ("reaction", "Reaction"),
    ("arriving", "Arriving Particles"),
    ("force", "Field Force"),
    ("torque", "Field Torque"),
    ("port", "Port Output"),
    ("far_field", "Far Field"),
    ("mean", "Mean over Time"),
];

/// What can be asked about the waves at a port or far away.
pub(crate) fn wave_values(kind: &str) -> Option<&'static [(&'static str, &'static str)]> {
    match kind {
        "port" => Some(&[
            ("decibel", "S-parameter [dB]"),
            ("amplitude", "S-parameter, magnitude"),
            ("phase", "Phase [°]"),
            ("power", "Output power [W]"),
        ]),
        "far_field" => Some(&[
            ("decibel", "Directivity [dB]"),
            ("directivity", "Directivity"),
            ("intensity", "Radiation intensity [W/sr]"),
        ]),
        _ => None,
    }
}

/// A word of the file format as a label.
pub(crate) fn readable(word: &str) -> String {
    let known = [
        ("strain", "Plane strain"),
        ("stress", "Plane stress"),
        ("spalart_allmaras", "Spalart-Allmaras"),
        ("k_epsilon", "k-ε"),
        ("sst", "SST k-ω"),
        ("elements", "Finite elements"),
        ("volumes", "Finite volumes"),
        ("currents", "Electric currents"),
        ("static", "Electrostatics"),
        ("butler_volmer", "Butler-Volmer"),
        ("out_of_plane", "Out-of-plane"),
        ("in_plane", "In-plane"),
        ("points", "Integration points"),
        ("cell", "Constant per cell"),
        ("0", "Constant (0)"),
        ("1", "Linear (1)"),
        ("2", "Quadratic (2)"),
        ("3", "Cubic (3)"),
    ];
    if let Some((_, title)) = known.iter().find(|(name, _)| *name == word) {
        return (*title).to_owned();
    }
    let mut letters = word.chars();
    let first = letters
        .next()
        .map(|first| first.to_uppercase().collect::<String>());
    first.unwrap_or_default() + &letters.as_str().replace('_', " ")
}

/// Properties of a material of the library.
fn library_values(name: &str) -> Vec<(&'static str, &'static str)> {
    let lines = MATERIAL_LIBRARY.lines();
    let lines = lines.map(|line| line.split('#').next().unwrap_or("").trim());
    let head = format!("[{name}]");
    let values = lines.skip_while(move |line| *line != head).skip(1);
    let values = values.take_while(|line| !line.starts_with('['));
    values
        .filter_map(|line| line.split_once('='))
        .map(|(key, value)| (key.trim(), value.trim()))
        .collect()
}

/// The place of a field in its row.
pub(crate) fn inner(area: Rect) -> Rect {
    Rect {
        top: area.top + 3.0,
        bottom: area.bottom - 3.0,
        ..area
    }
}

pub(crate) fn plain(value: &str) -> Entry<'_> {
    Entry {
        value,
        ..Entry::default()
    }
}

/// The parts of a result: operation, places and formula. Some are only a formula.
pub(crate) fn result_parts(value: &str) -> (String, String, String) {
    let (head, formula) = value.rsplit_once(':').unwrap_or(("", value));
    let (kind, places) = head.split_once('(').unwrap_or((head, ""));
    let places = places.trim().trim_end_matches(')');
    [kind, places, formula]
        .map(|text| text.trim().to_owned())
        .into()
}

pub(crate) fn result_text(kind: &str, places: &str, formula: &str) -> String {
    match (kind, places) {
        ("", _) => formula.to_owned(),
        (_, "") => format!("{kind}: {formula}"),
        _ => format!("{kind}({places}): {formula}"),
    }
}

impl Model {
    /// The number of dimensions, also of a model without a mesh.
    pub fn dimension(&self) -> usize {
        if let Some(mesh) = &self.mesh {
            return mesh.dimension;
        }
        let parts = self.parts();
        let has = |key: &str| {
            let geometry = parts.iter().filter(|part| part.name() == "geometry");
            geometry
                .flat_map(|part| &part.items)
                .any(|item| item.key == key)
        };
        let is_solid = ["box", "step", "stl", "shapes", "extrude", "revolve"]
            .iter()
            .any(|key| has(key));
        match () {
            () if has("interval") => 1,
            () if is_solid || parts.iter().any(|part| part.path[0] == "layer") => 3,
            () => 2,
        }
    }

    pub fn is_axisymmetric(&self) -> bool {
        let parts = self.parts();
        let geometry = parts.iter().find(|part| part.name() == "geometry");
        let mut items = geometry.into_iter().flat_map(|part| &part.items);
        self.dimension() == 2 && items.any(|item| item.key == "axisymmetric")
    }

    /// Whether a setting or section is of use for the geometry.
    fn suits(&self, space: Space) -> bool {
        space.suits(self.dimension(), self.is_axisymmetric())
    }

    pub fn axes(&self) -> &'static [&'static str] {
        let axes: &[&str] = match self.is_axisymmetric() {
            true => &["r", "z"],
            false => &["x", "y", "z"],
        };
        &axes[..self.dimension().min(axes.len())]
    }

    /// Names that formulas can use. While the model has mistakes, they are those from before.
    pub fn quantities(&self) -> Vec<String> {
        self.known.clone()
    }

    /// What a condition belongs to, or nothing for other sections.
    pub fn place_of(&self, part: &Part) -> Option<Place> {
        let places = catalog::places(&part.path[..part.path.len() - 1]);
        if catalog::topic(&part.path, None).is_some() || places.is_empty() {
            return None;
        }
        let has = |key: &str| part.items.iter().any(|item| item.key == key);
        let name = part.path.last().cloned().unwrap_or_default();
        let is_domain = self
            .mesh
            .as_ref()
            .is_some_and(|mesh| mesh.domains.contains(&name) && !mesh.boundaries.contains(&name));
        let place = match (has("boundaries"), has("domains") || is_domain) {
            (false, true) => Place::Domain,
            _ => Place::Boundary,
        };
        let is_possible = places.contains(&place);
        Some(if is_possible { place } else { places[0] })
    }

    pub fn topic_of(&self, part: &Part) -> Option<&'static Topic> {
        catalog::topic(&part.path, self.place_of(part))
    }

    /// Changes, adds or removes a setting. Only in lists, it stays without a value.
    pub(crate) fn assign(&mut self, section: &str, key: &str, value: String, is_listed: bool) {
        let (section, key) = (section.to_owned(), key.to_owned());
        self.edit(move |draft| {
            let value = Some(value.trim()).filter(|value| is_listed || !value.is_empty());
            if section == "refinement" {
                draft.split_goal();
            }
            draft.set(&section, &key, value);
            draft.take_operands(&section, &key);
        });
    }

    /// The settings of a section.
    pub(crate) fn section_panel(&mut self, ui: &mut Ui, mut area: Rect, part: &Part) {
        let section = part.name();
        let topic = self.topic_of(part);
        let title = match topic {
            Some(topic) => topic.title.to_owned(),
            None => section.clone(),
        };
        let icon = section_icon(&part.path[0]);
        let mut head = Self::heading(ui, &mut area, icon, &title);
        if !is_permanent(&section) {
            let trash = head.take_right(28.0);
            if ui.tool_button(id("remove section"), trash, Icon::Trash, "Delete", true) {
                self.remove_section(&section);
                return;
            }
        }
        self.show_help(ui, &mut area);
        let clip = ui.paint.set_clip(area);
        let scroll = id(("settings", &section));
        let offset = ui.scroll(scroll, area, self.form_height);
        let start = area.top - offset;
        let mut rows = Rect {
            left: area.left + MARGIN,
            right: area.right - MARGIN,
            top: start,
            bottom: f64::INFINITY,
        };
        self.section_form(ui, &mut rows, part, topic);
        if section == "optimization" {
            self.optimization_tables(ui, &mut rows);
        }
        self.form_height = rows.top - start + 16.0;
        ui.paint.set_clip(clip);
    }

    /// What an optimization varies and what it has to meet.
    fn optimization_tables(&mut self, ui: &mut Ui, rows: &mut Rect) {
        let parts = self.parts();
        let topics = catalog::topics().iter();
        let topics = topics.filter(|topic| topic.path[0] == "optimization" && topic.path.len() > 1);
        for topic in topics {
            let line = Rect::new(rows.left, rows.top + 4.0, rows.width(), 1.0);
            ui.paint.fill(line, ui.theme.edge);
            rows.take_top(9.0);
            let head = rows.take_top(LINE);
            ui.title(topic.title, head, ui.theme.ink);
            let name = topic.path.join(".");
            let known = parts.iter().find(|part| part.name() == name).cloned();
            let part = known.unwrap_or_else(|| Part::implied(&name));
            self.section_form(ui, rows, &part, Some(topic));
        }
    }

    /// The rows with the settings of a section.
    pub(crate) fn section_form(
        &mut self,
        ui: &mut Ui,
        rows: &mut Rect,
        part: &Part,
        topic: Option<&'static Topic>,
    ) {
        let section = part.name();
        let has_name = topic.is_none_or(Topic::has_name) && part.path.len() > 1;
        let mut renamed = None;
        if has_name {
            let place = rows.take_top(LINE);
            let name = part.path.last().map_or("", String::as_str);
            let field = self.labelled(ui, place, "Name");
            renamed = ui.field(id(("name", &section)), inner(field), plain(name));
        }
        if let Some(place) = topic.and_then(|topic| topic.place) {
            self.selection_row(ui, rows, part, place);
        }
        match topic {
            Some(topic) => match topic.form {
                Form::Table(table) => self.table(ui, rows, &section, &part.items, table),
                _ => self.settings(ui, rows, part, topic),
            },
            None => {
                for item in &part.items {
                    self.unknown_row(ui, rows, &section, item);
                }
            }
        }
        if let Some(name) = renamed {
            self.rename_section(part, &name);
        }
    }

    /// Explains the setting below the pointer.
    pub(crate) fn show_help(&mut self, ui: &mut Ui, area: &mut Rect) {
        const TEXT: f64 = 17.0;
        let theme = ui.theme;
        let Some(hint) = self.hint.take() else { return };
        let room = area.width() - 2.0 * MARGIN;
        let lines = hint.lines.iter();
        let lines: Vec<String> = lines
            .flat_map(|line| crate::controls::wrapped(line, room))
            .collect();
        let mut place = area.take_bottom(TEXT * lines.len() as f64 + 48.0);
        let line = Rect::new(place.left, place.top, place.width(), 1.0);
        ui.paint.fill(line, theme.edge);
        place = place.inset(MARGIN);
        let head = place.take_top(20.0);
        ui.title(&hint.title, head, theme.ink);
        for line in lines {
            ui.short_label(&line, place.take_top(TEXT), theme.soft);
        }
    }

    /// What the mesh is refined for: a derived value, or a quantity with its evaluation.
    fn goal_rows(&mut self, ui: &mut Ui, rows: &mut Rect, item: &Item, setting: &'static Setting) {
        const SECTION: &str = "refinement";
        /// Without an operation, a quantity counts everywhere.
        const WHOLE: (&str, &str) = ("", "Whole Field");
        let key = setting.key;
        let start = rows.top;
        let is_wrong = self.is_wrong(Some(item));
        let (kind, places, formula) = result_parts(&item.value);
        let field = {
            let row = rows.take_top(LINE);
            self.labelled(ui, row, setting.label)
        };
        let entry = Entry {
            is_wrong: is_wrong || formula.is_empty(),
            ..plain(&formula)
        };
        let is_number = |model: &Model, name: &str| {
            let is_known = |row: &Row| row.value == name;
            model.names(Wanted::Outcome).iter().any(is_known)
                || name.starts_with("frequency_")
                || name.starts_with("load_factor_")
        };
        let wanted = Some(Wanted::Goal);
        if let Some(new) = self.value_field(ui, field, (SECTION, key, 0), entry, wanted) {
            // Derived values and natural frequencies are numbers already.
            let value = match is_number(self, new.trim()) {
                true => new,
                false => result_text(&kind, &places, &new),
            };
            self.assign(SECTION, key, value, true);
        }
        if ui.is_over(Rect {
            top: start,
            bottom: rows.top,
            ..*rows
        }) && self.hint.is_none()
        {
            self.hint = Some(Hint::of(setting));
        }
        if kind.is_empty() && is_number(self, &formula) {
            return;
        }
        let row = rows.take_top(LINE);
        let field = self.labelled(ui, row, "Evaluation");
        let mut known = [WHOLE].into_iter().chain(OPERATIONS);
        let shown = known.find(|(name, _)| *name == kind);
        let entry = Entry {
            is_wrong: is_wrong || shown.is_none(),
            ..plain(shown.map_or(kind.as_str(), |(_, title)| title))
        };
        if let Some(at) = ui.drop_down(id(("evaluation", key)), inner(field), entry) {
            // The others are for derived values.
            let offered = ["max", "min", "average", "integral", "at"];
            let operations = OPERATIONS.into_iter();
            let operations = operations.filter(|(name, _)| offered.contains(name));
            let options = [WHOLE].into_iter().chain(operations);
            let options = options.map(|(name, title)| Row::titled(name, title, ""));
            let origin = vec!["0"; self.axes().len()].join(", ");
            let (old, places, formula) = (kind.clone(), places.clone(), formula.clone());
            self.popup = Some(Popup::menu(options.collect(), at, move |model, kind| {
                // Positions are no places.
                let places = match (kind == "at", old == "at") {
                    (true, false) => &origin,
                    (false, true) => "",
                    _ => places.as_str(),
                };
                model.assign(SECTION, key, result_text(kind, places, &formula), true);
            }));
        }
        let entry = Entry {
            is_wrong,
            ..plain(&places)
        };
        let new = match kind.as_str() {
            "" => None,
            "at" => {
                let place = ("refinement at", key);
                let filling = ("0", Some(Wanted::Constant));
                self.components(ui, rows, place, (self.axes(), &[]), entry, filling)
            }
            _ => {
                let row = rows.take_top(LINE);
                let field = self.labelled(ui, row, "Selection");
                let entry = Entry {
                    placeholder: "All domains",
                    ..entry
                };
                let control = id(("goal places", key));
                let new = self.reference(ui, control, field, entry, Wanted::AnyPlaces);
                new.map(|new| names_of(&new).join(", "))
            }
        };
        if let Some(places) = new {
            self.assign(SECTION, key, result_text(&kind, &places, &formula), true);
        }
    }

    /// A label on the left of a row. Returns the rest.
    pub(crate) fn labelled(&self, ui: &mut Ui, mut place: Rect, label: &str) -> Rect {
        let mut text = place.take_left(LABEL * place.width());
        text.right -= 8.0;
        ui.short_label(label, text, ui.theme.soft);
        place
    }

    fn is_wrong(&self, item: Option<&Item>) -> bool {
        item.is_some_and(|item| self.trouble().and_then(|p| p.line) == Some(item.line))
    }

    /// Whether an entry is required that a section does not have.
    fn is_lacking(&self, section: &str, key: &str) -> bool {
        let missing = format!("[{section}]: \"{key}\" missing");
        self.trouble().is_some_and(|p| p.message.contains(&missing))
    }

    fn settings(&mut self, ui: &mut Ui, rows: &mut Rect, part: &Part, topic: &'static Topic) {
        let section = part.name();
        let mut part = part.clone();
        // The accuracy of a goal has a field of its own, also if it has no entry.
        let has_accuracy = part.items.iter().any(|item| item.key == "accuracy");
        let goal = part.items.iter_mut().find(|item| item.key == "goal");
        if let Some(goal) = goal.filter(|_| section == "refinement" && !has_accuracy) {
            let text = goal.value.clone();
            let (value, accuracy) = split_accuracy(&text);
            let accuracy = accuracy.unwrap_or("1 %");
            value.clone_into(&mut goal.value);
            let accuracy = Item {
                line: goal.line,
                key: "accuracy".to_owned(),
                value: accuracy.to_owned(),
            };
            part.items.push(accuracy);
        }
        let part = &part;
        let keys: Vec<&str> = part.items.iter().map(|item| item.key.as_str()).collect();
        let mut shown: Vec<&'static Setting> = Vec::new();
        let kind = topic.kind_of(&keys);
        if let Some(kind) = kind {
            self.kind_row(ui, rows, &section, topic, kind);
            shown.extend(kind.key.and_then(|key| topic.setting(key)));
            shown.extend(kind.settings.iter().filter_map(|key| topic.setting(key)));
        } else if topic.form == Form::All {
            shown.extend(&topic.settings);
        } else if topic.place.is_none() {
            let is_selection = |s: &&Setting| matches!(s.input, Input::Domains | Input::Boundaries);
            shown.extend(topic.settings.iter().filter(is_selection));
        }
        for key in &keys {
            if let Some(setting) = topic.setting(key)
                && shown.iter().all(|other| other.key != *key)
            {
                shown.push(setting);
            }
        }
        // Without a mesh for a gas, there is no choice.
        let has_meshes = self.has_gas_mesh();
        let is_choice = |setting: &Setting| section != "refinement" || setting.key != "meshes";
        shown.retain(|setting| {
            keys.contains(&setting.key)
                || self.suits(setting.space) && (has_meshes || is_choice(setting))
        });
        let is_listed = topic.form == Form::List;
        for setting in shown {
            let item = part.items.iter().find(|item| item.key == setting.key);
            let can_remove = is_listed && item.is_some();
            if let (Input::Goal, Some(item)) = (&setting.input, item) {
                self.goal_rows(ui, rows, item, setting);
                continue;
            }
            let wanted = Wanted::by(topic, setting, &section);
            let how = (wanted, can_remove);
            self.setting_row(ui, rows, &section, item, (setting, None), how);
            if item.is_none() {
                self.suggestion_rows(ui, rows, &section, setting);
            }
        }
        // Values of the library can be replaced.
        let like = part.items.iter().find(|item| item.key == "like");
        let values = like.map_or(Vec::new(), |item| library_values(&item.value));
        for (key, value) in values {
            if let Some(setting) = topic.setting(key).filter(|_| !keys.contains(&key)) {
                let known = (setting, Some(value));
                let wanted = Wanted::by(topic, setting, &section);
                self.setting_row(ui, rows, &section, None, known, (wanted, false));
            }
        }
        let selection = ["boundaries", "domains"];
        for item in &part.items {
            let is_selection = topic.place.is_some() && selection.contains(&item.key.as_str());
            if topic.setting(&item.key).is_none() && !is_selection {
                self.unknown_row(ui, rows, &section, item);
            }
        }
        if section == "gas" {
            self.gas_mesh_rows(ui, rows);
        }
        rows.take_top(8.0);
        self.add_buttons(ui, rows, part, topic);
        if part.path[0] == "material" {
            self.need_rows(ui, rows, part, topic);
        }
    }

    /// A value that would suit the model better, which a click accepts.
    fn suggestion_rows(&mut self, ui: &mut Ui, rows: &mut Rect, section: &str, setting: &Setting) {
        let solved = self.solved.as_ref();
        let outcome = solved.and_then(|solved| solved.outcomes.get(self.outcome));
        let of_solution = outcome.map_or(&[][..], |outcome| &outcome.suggestions);
        let of_mesh = self.mesh.as_ref().map_or(&[][..], |mesh| &mesh.suggestions);
        let mut all = of_solution.iter().chain(of_mesh);
        let found = all.find(|other| (other.section, other.key) == (section, setting.key));
        let Some(suggestion) = found.cloned() else {
            return;
        };
        let place = rows.take_top(LINE);
        let mut field = self.labelled(ui, place, "Suggestion");
        let text = readable(suggestion.value);
        let field = inner(field.take_left((width(&text) + 24.0).min(field.width())));
        let control = id(("suggestion", section, setting.key));
        let is_accepted = ui.button(control, field, &text, Style::Normal);
        let row = rows.take_top(LINE);
        let reason = self.labelled(ui, row, "");
        ui.short_label(&suggestion.reason, reason, ui.theme.faint);
        if is_accepted {
            self.assign(section, setting.key, suggestion.value.to_owned(), false);
        }
    }

    /// Adds a setting where only those are listed that a section has.
    fn add_buttons(&mut self, ui: &mut Ui, rows: &mut Rect, part: &Part, topic: &'static Topic) {
        if topic.form != Form::List {
            return;
        }
        let label = match topic.place {
            Some(_) => "Condition Type",
            None => "Property",
        };
        if let Some(at) = Self::add_button(ui, rows, (&part.name(), label)) {
            self.popup = Some(self.setting_menu(part, topic, at));
        }
    }

    /// A button that adds something. Returns the place for a list after a click.
    pub(crate) fn add_button(
        ui: &mut Ui,
        rows: &mut Rect,
        (owner, label): (&str, &str),
    ) -> Option<[f64; 2]> {
        let mut place = rows.take_top(LINE);
        let place = inner(place.take_left(width(label) + 44.0));
        let control = id(("add", owner, label));
        let is_clicked = ui.sign_button(control, place, Some(Icon::Add), label, Style::Normal);
        is_clicked.then_some([place.left, place.bottom + 4.0])
    }

    /// Settings that a section does not have yet.
    fn setting_menu(&self, part: &Part, topic: &'static Topic, at: [f64; 2]) -> Popup {
        let has = |key: &str| part.items.iter().any(|item| item.key == key);
        let is_selection = |setting: &Setting| {
            topic.place.is_none() && matches!(setting.input, Input::Domains | Input::Boundaries)
        };
        let is_offered = |setting: &&Setting| {
            !has(setting.key) && self.suits(setting.space) && !is_selection(setting)
        };
        let missing = topic.settings.iter().filter(is_offered);
        let rows = missing.map(|setting| {
            let units: Vec<&str> = (0..setting.units.len()).map(|i| setting.unit(i)).collect();
            let units: Vec<&str> = units.into_iter().filter(|unit| !unit.is_empty()).collect();
            let row = Row::titled(setting.key, setting.label, &units.join(", "));
            (setting, row)
        });
        let section = part.name();
        let mut rows: Vec<(&Setting, Row)> = rows.collect();
        self.sort_by_need(&section, &mut rows);
        let rows = rows.into_iter().map(|(_, row)| row);
        Popup::menu(rows.collect(), at, move |model, key| {
            let Some(setting) = topic.setting(key) else {
                return;
            };
            if setting.input == Input::Material {
                let section = section.clone();
                model.popup = Some(Popup::menu(library(), at, move |model, name| {
                    model.assign(&section, "like", name.to_owned(), true);
                }));
                return;
            }
            model.add_setting(&section, setting);
        })
    }

    /// Adds a setting to a section and asks for its value.
    pub(crate) fn add_setting(&mut self, section: &str, setting: &Setting) {
        let key = setting.key;
        let draft = self.draft();
        let is_free = |key: &str| draft.value(section, key).is_none();
        if matches!(key, "power" | "axis") && section.starts_with("waves.") && is_free("port") {
            self.assign(section, "port", "TE10".to_owned(), true);
        }
        // A wave only enters where waves can also leave.
        if key == "incoming" {
            let exits: &[&str] = if section.starts_with("sound.") {
                &["exterior"]
            } else {
                &["open", "impedance"]
            };
            if exits.iter().all(|key| is_free(key)) {
                self.assign(section, exits[0], String::new(), true);
            }
        }
        if is_free(key) {
            let value = setting.initial.unwrap_or("").to_owned();
            self.assign(section, key, value, true);
        }
        self.wanted = Some((section.to_owned(), key.to_owned()));
    }

    /// Whether something in the model can have conditions.
    pub(crate) fn has_conditions(&self, place: Place) -> bool {
        let parts = self.parts();
        parts
            .iter()
            .any(|part| self.condition_places(part).contains(&place))
    }

    /// What the conditions of a section can belong to.
    pub(crate) fn condition_places(&self, part: &Part) -> Vec<Place> {
        match self.place_of(part) {
            Some(_) => Vec::new(),
            None => catalog::places(&part.path),
        }
    }

    /// Opens a list of all conditions of the model, or only of those for one section. If
    /// nothing is picked, another list asks for the place.
    pub(crate) fn offer_conditions(
        &mut self,
        picked: Option<(Place, Vec<String>)>,
        section: Option<&str>,
        at: [f64; 2],
    ) {
        let mut rows = Vec::new();
        let mut parts = self.parts();
        parts.retain(|part| section.is_none_or(|section| part.name() == section));
        for part in parts {
            let mut path = part.path.clone();
            path.push(String::new());
            for place in self.condition_places(&part) {
                let Some(topic) = catalog::topic(&path, Some(place)) else {
                    continue;
                };
                if picked.as_ref().is_some_and(|(kind, _)| *kind != place) {
                    continue;
                }
                let title = self.physics_title(&part.path);
                let remark = match (place, section) {
                    (Place::Boundary, None) => title,
                    (Place::Domain, None) => format!("{title}, domain"),
                    (Place::Boundary, Some(_)) => "Boundary".to_owned(),
                    (Place::Domain, Some(_)) => "Domain".to_owned(),
                };
                let settings = topic.settings.iter();
                rows.extend(settings.filter(|s| self.suits(s.space)).map(|setting| Row {
                    icon: Some(section_icon(&part.path[0])),
                    ..Row::titled(
                        &format!("{}/{}/{}", part.name(), key_of(place), setting.key),
                        setting.label,
                        &remark,
                    )
                }));
            }
        }
        self.popup = Some(Popup::menu(rows, at, move |model, choice| {
            let mut choice = choice.split('/').map(str::to_owned);
            let (Some(section), Some(place), Some(key)) =
                (choice.next(), choice.next(), choice.next())
            else {
                return;
            };
            let place = match place == key_of(Place::Domain) {
                true => Place::Domain,
                false => Place::Boundary,
            };
            if let Some((_, names)) = &picked {
                model.add_condition(&section, place, names, &key);
                return;
            }
            let mut rows = model.place_rows(place);
            // What was clicked comes first.
            let picked = model.picked();
            let is_picked = |row: &Row| {
                let mut picked = picked.iter().filter(|picked| picked.place == place);
                picked.any(|picked| picked.name == row.value)
            };
            rows.sort_by_key(|row| !is_picked(row));
            model.popup = Some(Popup::menu(rows, at, move |model, name| {
                model.add_condition(&section, place, &[name.to_owned()], &key);
            }));
        }));
    }

    /// Adds a condition for boundaries or domains and asks for its value.
    fn add_condition(&mut self, section: &str, place: Place, names: &[String], key: &str) {
        let mut draft = self.draft();
        let mut wanted = names.to_vec();
        wanted.sort_unstable();
        let depth = section.split('.').count() + 1;
        let known = self.parts().into_iter().find(|part| {
            let mut known = self.places_of(part, place);
            known.sort_unstable();
            part.path.len() == depth
                && part.path[..depth - 1].join(".") == section
                && self.place_of(part) == Some(place)
                && known == wanted
        });
        let new = match known {
            Some(part) => part.name(),
            None => {
                let new = self.condition_name(&draft, section, names);
                draft.add_section(&new);
                self.list_places(&mut draft, &new, place, names);
                new
            }
        };
        self.accept_draft(draft);
        let mut picked = self.picked().into_iter();
        if picked.any(|picked| picked.place == place && names.contains(&picked.name)) {
            self.follow(new.clone());
        } else {
            self.select(new.clone());
        }
        let path: Vec<String> = new.split('.').map(str::to_owned).collect();
        let topic = catalog::topic(&path, Some(place));
        if let Some(setting) = topic.and_then(|topic| topic.setting(key)) {
            self.add_setting(&new, setting);
        }
    }

    pub(crate) fn add_shape(&mut self) {
        let mut draft = self.draft();
        let section = draft.add_shape();
        self.accept_draft(draft);
        self.select(section);
    }

    fn rename_section(&mut self, part: &Part, name: &str) {
        let mut draft = self.draft();
        let section = part.name();
        // The name may be the only thing that tells the boundary.
        if let Some(place) = self.place_of(part) {
            let has_selection = ["boundaries", "domains"]
                .iter()
                .any(|key| part.items.iter().any(|item| item.key == *key));
            let old = part.path.last().cloned().unwrap_or_default();
            if !has_selection {
                draft.set(&section, key_of(place), Some(&old));
            }
        }
        if let Some(new) = draft.rename_section(&section, name) {
            self.accept_draft(draft);
            self.follow(new);
        }
    }

    /// Boundaries or domains of a condition.
    fn selection_row(&mut self, ui: &mut Ui, rows: &mut Rect, part: &Part, place: Place) {
        let key = key_of(place);
        let item = part.items.iter().find(|item| item.key == key);
        let own = part.path.last().map_or("", String::as_str);
        let chosen = match item {
            Some(item) => split_list(&item.value),
            None => vec![own.to_owned()],
        };
        let row = rows.take_top(LINE);
        let label = match place {
            Place::Boundary => "Boundaries",
            Place::Domain => "Domains",
        };
        let field = self.labelled(ui, row, label);
        let text = chosen.join(", ");
        let entry = Entry {
            placeholder: "None",
            is_wrong: self.is_wrong(item) || chosen.is_empty(),
            ..plain(&text)
        };
        // Its name may change with every choice, but not its line.
        let control = id(("selection", part.line));
        if let Some(text) = self.reference(ui, control, field, entry, Wanted::Places(place)) {
            let mut draft = self.draft();
            let new = self.set_places(&mut draft, part, place, &names_of(&text));
            self.accept_draft(draft);
            self.follow(new);
        }
    }

    /// Chooses what a section applies to. The names of conditions follow their places. Returns
    /// the present name.
    pub(crate) fn set_places(
        &self,
        draft: &mut Draft,
        part: &Part,
        place: Place,
        names: &[String],
    ) -> String {
        let mut section = part.name();
        let list = names.join(", ");
        if self.place_of(part).is_none() {
            draft.set(&section, key_of(place), Some(&list));
            return section;
        }
        let own = part.path.last().cloned().unwrap_or_default();
        let family = section[..section.len() - own.len()].to_owned();
        let is_place = self.place_rows(place).iter().any(|row| row.value == own);
        let is_numbered = own
            .strip_prefix("group")
            .is_some_and(|n| n.parse::<u32>().is_ok());
        if is_place || is_numbered {
            let name = match names {
                [name] if !name.contains('.') => name.clone(),
                _ if is_numbered => own.clone(),
                _ => draft.free_section(&format!("{family}group"))[family.len()..].to_owned(),
            };
            if let Some(new) = draft.rename_section(&section, &name) {
                section = new;
            }
        }
        let is_named = names.len() == 1 && section == format!("{family}{}", names[0]);
        draft.set(
            &section,
            key_of(place),
            (!is_named).then_some(list.as_str()),
        );
        section
    }

    fn kind_row(
        &mut self,
        ui: &mut Ui,
        rows: &mut Rect,
        section: &str,
        topic: &'static Topic,
        kind: &Kind,
    ) {
        let row = rows.take_top(LINE);
        let field = self.labelled(ui, row, "Type");
        let control = id(("kind", section));
        let Some(at) = ui.drop_down(control, inner(field), plain(kind.title)) else {
            return;
        };
        let kinds = topic.kinds.iter().map(|kind| Row::new(kind.title, ""));
        let section = section.to_owned();
        self.popup = Some(Popup::menu(kinds.collect(), at, move |model, title| {
            let Some(kind) = topic.kinds.iter().find(|kind| kind.title == title) else {
                return;
            };
            let setting = kind.key.and_then(|key| topic.setting(key));
            // A file has to be chosen before anything changes.
            if let Some(setting) = setting
                && let Input::File(endings) = &setting.input
            {
                let target = Target {
                    section: section.clone(),
                    key: setting.key,
                    kind: Some(kind.title),
                    endings: endings.clone(),
                };
                model.choose_file(target);
                return;
            }
            if kind.title == "Sketch" {
                model.tab = Tab::Sketch;
                model.select("sketch".to_owned());
            }
            let section = section.clone();
            model.edit(move |draft| draft.set_kind(&section, kind.title));
        }));
    }

    fn choose_file(&mut self, target: Target) {
        // Next to the current file, if there is one.
        let value = self.draft().value(&target.section, target.key);
        let file = self.directory().join(value.unwrap_or_default());
        let file = file.canonicalize().unwrap_or(file);
        let directory = match file.parent() {
            Some(parent) if file.is_file() => parent.to_owned(),
            _ => self.directory().to_owned(),
        };
        self.popup = Some(Popup::files(&directory, Purpose::Value(target), ""));
    }

    /// An entry that the interface does not know.
    fn unknown_row(&mut self, ui: &mut Ui, rows: &mut Rect, section: &str, item: &Item) {
        let mut place = rows.take_top(LINE);
        let cross = place.take_right(26.0);
        self.remove_button(ui, cross, section, &item.key);
        let field = self.labelled(ui, place, &item.key);
        let entry = Entry {
            is_wrong: self.is_wrong(Some(item)),
            ..plain(&item.value)
        };
        if let Some(value) = self.value_field(ui, field, (section, &item.key, 0), entry, None) {
            self.assign(section, &item.key, value, true);
        }
    }

    fn remove_button(&mut self, ui: &mut Ui, area: Rect, section: &str, key: &str) {
        let button = Rect {
            left: area.left + 3.0,
            top: area.top + 5.0,
            bottom: area.bottom - 5.0,
            ..area
        };
        let control = id(("cut", section, key));
        if ui.tool_button(control, button, Icon::Cross, "Delete", true) {
            let (section, key) = (section.to_owned(), key.to_owned());
            self.edit(move |draft| draft.set(&section, &key, None));
        }
    }

    /// The number of a field. Rows of tables keep it when their names change.
    fn field_id(&self, section: &str, key: &str, index: usize) -> u64 {
        // Positions of results have fields of their own.
        let owner = section.split(' ').next().unwrap_or(section);
        let parts = self.parts();
        let part = parts.iter().find(|part| part.name() == owner);
        let is_table = part
            .and_then(|part| self.topic_of(part))
            .is_some_and(|topic| matches!(topic.form, Form::Table(_)));
        let item = part.and_then(|part| part.items.iter().find(|item| item.key == key));
        match item.filter(|_| is_table) {
            Some(item) => id(("row value", section, item.line, index)),
            None => id(("value", section, key, index)),
        }
    }

    /// A field for a value or a part of it. Returns a new text.
    fn value_field(
        &mut self,
        ui: &mut Ui,
        area: Rect,
        (section, key, index): (&str, &str, usize),
        entry: Entry,
        wanted: Option<Wanted>,
    ) -> Option<String> {
        let control = self.field_id(section, key, index);
        let is_wanted = |wanted: &mut (String, String)| wanted.0 == section && wanted.1 == key;
        if ui.is_enabled && self.wanted.take_if(is_wanted).is_some() {
            ui.edit(control, entry.value);
        }
        match wanted {
            Some(wanted) => self.reference(ui, control, area, entry, wanted),
            None => ui.field(control, inner(area), entry),
        }
    }

    /// A field whose value refers to something that has a name. This is the only control for
    /// such values, so that all of them suggest names in the same way.
    fn reference(
        &self,
        ui: &mut Ui,
        control: Id,
        area: Rect,
        entry: Entry,
        wanted: Wanted,
    ) -> Option<String> {
        match wanted {
            Wanted::Places(place) => ui.offer_places(control, Some(place), entry.value),
            Wanted::AnyPlaces => ui.offer_places(control, None, entry.value),
            _ => {}
        }
        // Only the field in use needs them.
        let rows = match ui.is_editing(control) {
            true => self.names(wanted),
            false => Vec::new(),
        };
        let names = Some(Names {
            rows: &rows,
            refers: wanted.refers(),
        });
        ui.field(control, inner(area), Entry { names, ..entry })
    }

    /// Fields for the parts of a list. Returns the whole new value.
    fn components(
        &mut self,
        ui: &mut Ui,
        rows: &mut Rect,
        place: (&str, &str),
        (names, units): (&[&str], &[&str]),
        entry: Entry,
        (filling, wanted): (&str, Option<Wanted>),
    ) -> Option<String> {
        let values = split_list(entry.value);
        let count = names.len();
        if !values.is_empty() && values.len() != count {
            // It is something else, such as a single value for all.
            let row = rows.take_top(LINE);
            return self.value_field(ui, row, (place.0, place.1, 0), entry, wanted);
        }
        let has_gap = values.iter().any(String::is_empty);
        let defaults = split_list(entry.placeholder);
        let columns = match count {
            1 | 2 | 4 => count.min(2),
            _ => 3,
        };
        let mut result = None;
        for start in (0..count).step_by(columns) {
            let mut row = rows.take_top(LINE);
            let part = (row.width() + 6.0) / columns as f64;
            for index in start..(start + columns).min(count) {
                let mut field = row.take_left(part);
                field.right -= 6.0;
                let value = values.get(index).map_or("", String::as_str);
                let default = defaults
                    .get(index)
                    .or(defaults.first().filter(|_| defaults.len() == 1));
                let entry = Entry {
                    columns: None,
                    value,
                    prefix: names[index],
                    unit: units
                        .get(index)
                        .copied()
                        .filter(|unit| *unit != "-")
                        .unwrap_or(""),
                    placeholder: default.map_or("", String::as_str),
                    // Among empty components, only those are to blame.
                    is_wrong: entry.is_wrong && (value.is_empty() || !has_gap),
                    names: None,
                };
                let place = (place.0, place.1, index);
                let new = self.value_field(ui, field, place, entry, wanted);
                if let Some(new) = new {
                    let mut values = values.clone();
                    values.resize(count, String::new());
                    values[index] = new.trim().to_owned();
                    let is_empty = values.iter().all(String::is_empty);
                    for value in &mut values {
                        if value.is_empty() && !is_empty {
                            filling.clone_into(value);
                        }
                    }
                    result = Some(if is_empty {
                        String::new()
                    } else {
                        values.join(", ")
                    });
                }
            }
        }
        result
    }

    fn setting_row(
        &mut self,
        ui: &mut Ui,
        rows: &mut Rect,
        section: &str,
        item: Option<&Item>,
        (setting, known): (&'static Setting, Option<&'static str>),
        (wanted, is_listed): (Option<Wanted>, bool),
    ) {
        let start = rows.top;
        let key = setting.key;
        let value = item.map_or("", |item| item.value.as_str());
        let is_empty = value.is_empty() && setting.input != Input::Switch;
        let default = readable(setting.default);
        let entry = Entry {
            columns: None,
            value,
            placeholder: match setting.input {
                Input::OneOf(_) => &default,
                _ => known.unwrap_or(setting.default),
            },
            prefix: "",
            unit: setting.unit(0),
            is_wrong: self.is_wrong(item)
                || item.is_some() && is_empty
                || item.is_none() && self.is_lacking(section, key),
            names: None,
        };
        let mut place = rows.take_top(LINE);
        if is_listed {
            let cross = place.take_right(26.0);
            self.remove_button(ui, cross, section, key);
        }
        let mut new: Option<String> = None;
        let axes = self.axes();
        let names: &[&str] = match &setting.input {
            Input::Vector => axes,
            Input::Components(names) => names,
            _ => &[],
        };
        // Long values get a row of their own.
        let room = (1.0 - LABEL) * place.width() - 20.0 - width(entry.unit);
        let is_text = !matches!(
            setting.input,
            Input::OneOf(_) | Input::Switch | Input::File(_)
        );
        let is_long = is_text && width(value) > room;
        if names.len() > 1 || is_long {
            let unit = match setting.units[..] {
                [unit] if !is_long => format!(" [{unit}]"),
                _ => String::new(),
            };
            let label = format!("{}{unit}", setting.label);
            ui.short_label(&label, place, ui.theme.soft);
            if is_long {
                let place = rows.take_top(LINE);
                new = self.value_field(ui, place, (section, key, 0), entry, wanted);
            } else {
                let units: &[&str] = match setting.units.len() {
                    0 | 1 => &[],
                    _ => &setting.units,
                };
                // The word for a component without a value, if there is one.
                let mut words = ["free", "auto"].into_iter();
                let filling = words.find(|word| setting.note.contains(word));
                let filling = filling.unwrap_or("0");
                let place = (section, key);
                let known = (filling, wanted);
                new = self.components(ui, rows, place, (names, units), entry, known);
            }
        } else if setting.input == Input::Switch {
            if is_listed {
                ui.short_label(setting.label, place, ui.theme.ink);
            } else if ui.check_box(
                id(("switch", section, key)),
                place,
                setting.label,
                item.is_some(),
            ) {
                let (section, is_on) = (section.to_owned(), item.is_none());
                self.edit(move |draft| draft.set(&section, key, is_on.then_some("")));
            }
        } else {
            let field = self.labelled(ui, place, setting.label);
            new = self.input(ui, field, section, (setting, wanted), entry);
        }
        if let Some(value) = new {
            self.assign(section, key, value, is_listed);
        }
        let area = Rect {
            top: start,
            bottom: rows.top,
            ..*rows
        };
        if ui.is_over(area) && self.hint.is_none() {
            self.hint = Some(Hint::of(setting));
        }
    }

    /// An input on the right of its label.
    fn input(
        &mut self,
        ui: &mut Ui,
        mut field: Rect,
        section: &str,
        (setting, wanted): (&'static Setting, Option<Wanted>),
        entry: Entry,
    ) -> Option<String> {
        const BUTTON: f64 = 28.0;
        let key = setting.key;
        let control = id(("choose", section, key));
        let owner = section.to_owned();
        let take = move |model: &mut Model, value: &str| {
            model.assign(&owner, key, value.to_owned(), false);
        };
        match &setting.input {
            Input::OneOf(words) => {
                let shown = readable(entry.value);
                let entry = Entry {
                    value: &shown,
                    ..entry
                };
                if let Some(at) = ui.drop_down(control, inner(field), entry) {
                    let mut rows = Vec::new();
                    if setting.initial.is_none() && !words.contains(&setting.default) {
                        let title = match setting.default {
                            "" => "None".to_owned(),
                            default => readable(default),
                        };
                        rows.push(Row::titled("", &title, "Default"));
                    }
                    rows.extend(words.iter().map(|word| {
                        let remark = if *word == setting.default {
                            "Default"
                        } else {
                            ""
                        };
                        Row::titled(word, &readable(word), remark)
                    }));
                    self.popup = Some(Popup::menu(rows, at, take));
                }
                None
            }
            Input::File(endings) => {
                let button = inner(field.take_right(BUTTON));
                if ui.tool_button(control, button, Icon::Open, "Select File", true) {
                    self.choose_file(Target {
                        section: section.to_owned(),
                        key,
                        kind: None,
                        endings: endings.clone(),
                    });
                }
                self.value_field(ui, field, (section, key, 0), entry, None)
            }
            _ => {
                // Without a choice, a list says so.
                let is_list = wanted.is_some_and(|wanted| wanted.refers() == Refers::List);
                let entry = Entry {
                    placeholder: match entry.placeholder {
                        "" if is_list => "None",
                        text => text,
                    },
                    ..entry
                };
                self.value_field(ui, field, (section, key, 0), entry, wanted)
            }
        }
    }

    // Tables

    /// The name of a row of a table with a button to remove it. Returns the rest.
    fn name_row(&mut self, ui: &mut Ui, rows: &mut Rect, section: &str, item: &Item) -> Rect {
        let mut place = rows.take_top(LINE);
        let cross = place.take_right(26.0);
        self.remove_button(ui, cross, section, &item.key);
        let mut field = place.take_left(0.4 * place.width());
        field.right -= 6.0;
        let control = id(("row", section, item.line));
        let entry = Entry {
            is_wrong: self.is_wrong(Some(item)),
            ..plain(&item.key)
        };
        let is_wanted = |wanted: &mut (String, String)| wanted.0 == section && wanted.1 == item.key;
        if ui.is_enabled && self.wanted.take_if(is_wanted).is_some() {
            ui.edit(control, &item.key);
        }
        if let Some(name) = ui.field(control, inner(field), entry) {
            let (section, old) = (section.to_owned(), item.key.clone());
            self.edit(move |draft| draft.rename_item(&section, &old, &name));
        }
        place
    }

    /// The same with a name that something else has.
    fn choice_row(
        &mut self,
        ui: &mut Ui,
        rows: &mut Rect,
        section: &str,
        item: &Item,
        wanted: Wanted,
    ) -> Rect {
        let mut place = rows.take_top(LINE);
        let cross = place.take_right(26.0);
        self.remove_button(ui, cross, section, &item.key);
        let mut field = place.take_left(0.4 * place.width());
        field.right -= 6.0;
        let control = id(("row", section, item.line));
        let entry = Entry {
            is_wrong: self.is_wrong(Some(item)),
            ..plain(&item.key)
        };
        if let Some(name) = self.reference(ui, control, field, entry, wanted) {
            let (section, old) = (section.to_owned(), item.key.clone());
            self.edit(move |draft| draft.rename_item(&section, &old, &name));
        }
        place
    }

    /// A field for the whole value of a row.
    fn row_value(
        &mut self,
        ui: &mut Ui,
        area: Rect,
        (section, item): (&str, &Item),
        entry: Entry,
        wanted: Wanted,
    ) {
        let entry = Entry {
            is_wrong: item.value.is_empty() || self.is_wrong(Some(item)),
            ..entry
        };
        let place = (section, item.key.as_str(), 0);
        if let Some(value) = self.value_field(ui, area, place, entry, Some(wanted)) {
            self.assign(section, &item.key, value, true);
        }
    }

    fn row_components(
        &mut self,
        ui: &mut Ui,
        rows: &mut Rect,
        section: &str,
        item: &Item,
        names: &[&str],
    ) {
        let entry = Entry {
            is_wrong: item.value.is_empty() || self.is_wrong(Some(item)),
            ..plain(&item.value)
        };
        let place = (section, item.key.as_str());
        let filling = ("0", Some(Wanted::Constant));
        let value = self.components(ui, rows, place, (names, &[]), entry, filling);
        if let Some(value) = value {
            self.assign(section, &item.key, value, true);
        }
    }

    fn column_titles(ui: &mut Ui, rows: &mut Rect, titles: [&str; 2]) {
        let mut row = rows.take_top(24.0);
        let first = row.take_left(0.4 * (row.width() - 26.0));
        ui.short_label(titles[0], first, ui.theme.faint);
        ui.short_label(titles[1], row, ui.theme.faint);
    }

    fn table(&mut self, ui: &mut Ui, rows: &mut Rect, section: &str, items: &[Item], table: Table) {
        if table == Table::Sketch {
            self.sketch_table(ui, rows, items);
            return;
        }
        let axes: Vec<&str> = self.axes().to_vec();
        let titles = match table {
            Table::Parameters | Table::Functions | Table::Fields => ["Name", "Expression"],
            Table::Points => ["Name", "Position [m]"],
            Table::Sizes => ["Curve", "Element size"],
            Table::Ranges => ["Parameter", "Range"],
            Table::Limits => ["Derived value", "Upper limit"],
            Table::Targets => ["Derived value", "Target"],
            Table::Sweep => ["Parameter", ""],
            Table::Blocks | Table::Groups => ["Name", ""],
            Table::Results => ["Name", "Operation"],
            Table::Sketch => return,
        };
        if !items.is_empty() {
            Self::column_titles(ui, rows, titles);
        }
        let values = match table {
            Table::Parameters => parameter_values(&self.editor.text()),
            _ => Vec::new(),
        };
        for item in items {
            let entry = plain(&item.value);
            let top = rows.top;
            match table {
                Table::Parameters => {
                    let place = self.name_row(ui, rows, section, item);
                    let known = values.iter().find(|(name, _)| *name == item.key);
                    let is_plain = item.value.parse::<f64>().is_ok();
                    let known = known.filter(|_| !is_plain);
                    let unit = known.map_or(String::new(), |(_, v)| format!("= {}", number(*v)));
                    let entry = Entry {
                        unit: &unit,
                        ..entry
                    };
                    self.row_value(ui, place, (section, item), entry, Wanted::Given);
                }
                Table::Functions | Table::Fields => {
                    let wanted = match table {
                        Table::Functions => Wanted::Body(&item.key),
                        _ => Wanted::Quantity(None),
                    };
                    let place = self.name_row(ui, rows, section, item);
                    let is_long = width(&item.value) > place.width() - 20.0;
                    let place = if is_long { rows.take_top(LINE) } else { place };
                    self.row_value(ui, place, (section, item), entry, wanted);
                }
                Table::Blocks => {
                    self.name_row(ui, rows, section, item);
                    let names: Vec<String> = ["0", "1"]
                        .iter()
                        .flat_map(|end| axes.iter().map(move |axis| format!("{axis}{end}")))
                        .collect();
                    let names: Vec<&str> = names.iter().map(String::as_str).collect();
                    self.row_components(ui, rows, section, item, &names);
                }
                Table::Points => {
                    let mut place = self.name_row(ui, rows, section, item);
                    self.pair(ui, &mut place, section, item, ["x", "y"]);
                }
                Table::Ranges => {
                    let mut place = self.choice_row(ui, rows, section, item, Wanted::Parameter);
                    self.pair(ui, &mut place, section, item, ["min", "max"]);
                }
                Table::Sizes => {
                    let place = self.choice_row(ui, rows, section, item, Wanted::Curve);
                    let entry = Entry { unit: "m", ..entry };
                    self.row_value(ui, place, (section, item), entry, Wanted::Constant);
                }
                Table::Limits | Table::Targets => {
                    let place = self.choice_row(ui, rows, section, item, Wanted::Outcome);
                    self.row_value(ui, place, (section, item), entry, Wanted::Constant);
                }
                Table::Sweep => {
                    self.choice_row(ui, rows, section, item, Wanted::Parameter);
                    let place = rows.take_top(LINE);
                    let prefix = "Values";
                    let entry = Entry { prefix, ..entry };
                    self.row_value(ui, place, (section, item), entry, Wanted::Constant);
                }
                Table::Groups => self.group_row(ui, rows, section, item),
                Table::Results => self.result_row(ui, rows, item),
                Table::Sketch => {}
            }
            let is_place = matches!(
                table,
                Table::Blocks | Table::Points | Table::Groups | Table::Sizes
            );
            let all = Rect {
                top,
                bottom: rows.top,
                ..*rows
            };
            if is_place && ui.is_over(all) {
                let place = match (table, section) {
                    (Table::Blocks, _) | (_, "drawing.domains") => Place::Domain,
                    _ => Place::Boundary,
                };
                self.point_at(ui, self.named(Some(place), std::slice::from_ref(&item.key)));
            }
        }
        rows.take_top(8.0);
        self.add_row_button(ui, rows, section, items, table);
    }

    /// Two short fields next to each other.
    fn pair(&mut self, ui: &mut Ui, area: &mut Rect, section: &str, item: &Item, names: [&str; 2]) {
        let mut place = Rect {
            bottom: f64::INFINITY,
            ..*area
        };
        self.row_components(ui, &mut place, section, item, &names);
    }

    /// A part of boundaries next to domains, such as `top of chip`.
    fn group_row(&mut self, ui: &mut Ui, rows: &mut Rect, section: &str, item: &Item) {
        self.name_row(ui, rows, section, item);
        let (boundaries, domains) = item.value.split_once(" of ").unwrap_or((&item.value, ""));
        let mut texts = [boundaries.trim().to_owned(), domains.trim().to_owned()];
        if texts[0] == "all" {
            texts[0].clear();
        }
        let labels = [
            ("Boundaries", Place::Boundary),
            ("Adjacent domains", Place::Domain),
        ];
        for (index, (label, place)) in labels.into_iter().enumerate() {
            let row = rows.take_top(LINE);
            let field = self.labelled(ui, row, label);
            let entry = Entry {
                placeholder: ["All outer", "None"][index],
                is_wrong: index == 1 && texts[1].is_empty(),
                ..plain(&texts[index])
            };
            let control = id(("group", section, item.line, index));
            if let Some(text) = self.reference(ui, control, field, entry, Wanted::Places(place)) {
                let mut texts = texts.clone();
                texts[index] = names_of(&text).join(", ");
                if texts[0].is_empty() {
                    texts[0] = "all".to_owned();
                }
                let text = match texts[1].as_str() {
                    "" => texts[0].clone(),
                    _ => texts.join(" of "),
                };
                self.assign(section, &item.key, text, true);
            }
        }
        rows.take_top(6.0);
    }

    pub(crate) fn result_row(&mut self, ui: &mut Ui, rows: &mut Rect, item: &Item) {
        const SECTION: &str = "results";
        /// Without an operation, a result is a formula of those above.
        const COMBINED: (&str, &str) = ("", "Formula of Results");
        let key = item.key.clone();
        let top = rows.top;
        let place = self.name_row(ui, rows, SECTION, item);
        let (kind, places, formula) = result_parts(&item.value);
        let mut known = OPERATIONS.into_iter().chain([COMBINED]);
        let shown = known.find(|(name, _)| *name == kind);
        let shown = shown.map_or(kind.as_str(), |(_, title)| title);
        let is_wrong = self.is_wrong(Some(item));
        let entry = Entry {
            is_wrong,
            ..plain(shown)
        };
        let control = id(("operation", &key));
        if let Some(at) = ui.drop_down(control, inner(place), entry) {
            let rows = OPERATIONS.into_iter().chain([COMBINED]);
            let rows = rows.map(|(name, title)| Row::titled(name, title, ""));
            let (key, old, places, formula) =
                (key.clone(), kind.clone(), places.clone(), formula.clone());
            let axes = self.axes();
            self.popup = Some(Popup::menu(rows.collect(), at, move |model, kind| {
                // Positions are no places, and forces have an axis.
                let is_point = |kind: &str| kind == "at";
                let is_force = |kind: &str| matches!(kind, "force" | "torque");
                // Without places, but with results.
                let is_mean = |kind: &str| kind == "mean";
                let is_wave = |kind: &str| wave_values(kind).is_some();
                let origin = vec!["0"; axes.len()].join(", ");
                let places = match (is_point(kind), is_point(&old)) {
                    _ if kind == old => places.clone(),
                    _ if is_mean(kind) => "1".to_owned(),
                    (false, false) if is_mean(&old) => String::new(),
                    (true, false) => origin,
                    (false, true) => String::new(),
                    _ if kind == "far_field" => "max".to_owned(),
                    _ if kind == "port" => {
                        let ports = model.names(Wanted::Port);
                        ports.first().map_or(String::new(), |row| row.value.clone())
                    }
                    _ if is_wave(&old) || kind.is_empty() => String::new(),
                    _ => places.clone(),
                };
                let formula = match (is_force(kind), is_force(&old)) {
                    _ if kind == old => formula.clone(),
                    _ if is_wave(kind) => "decibel".to_owned(),
                    _ if is_mean(kind) && old.is_empty() || kind.is_empty() && is_mean(&old) => {
                        formula.clone()
                    }
                    _ if kind.is_empty() || is_mean(kind) => {
                        let others = model.results_above(&key);
                        others
                            .first()
                            .map_or(String::new(), |row| row.value.clone())
                    }
                    (true, _) => model.force_axis(kind),
                    _ if kind == "reaction" => model.supplied_quantity(&formula),
                    _ if kind == "arriving" => model.particle_name(),
                    _ if old == "arriving" => model.main_quantity(),
                    (false, true) => model.main_quantity(),
                    _ if is_wave(&old) => model.main_quantity(),
                    _ if old.is_empty() || is_mean(&old) => model.main_quantity(),
                    _ => formula.clone(),
                };
                let text = result_text(kind, &places, &formula);
                model.assign(SECTION, &key, text, true);
            }));
        }
        if kind == "at" {
            let axes = self.axes();
            let filling = ("0", Some(Wanted::Constant));
            let owner = format!("{SECTION} at");
            let place = (owner.as_str(), key.as_str());
            let entry = Entry {
                is_wrong,
                ..plain(&places)
            };
            if let Some(places) = self.components(ui, rows, place, (axes, &[]), entry, filling) {
                self.assign(SECTION, &key, result_text(&kind, &places, &formula), true);
            }
        } else if kind == "mean" {
            let row = rows.take_top(LINE);
            let field = self.labelled(ui, row, "Period [s]");
            let entry = Entry {
                is_wrong: is_wrong || places.is_empty(),
                ..plain(&places)
            };
            let place = (SECTION, key.as_str(), 1);
            if let Some(period) = self.value_field(ui, field, place, entry, Some(Wanted::Constant))
            {
                self.assign(SECTION, &key, result_text(&kind, &period, &formula), true);
            }
        } else if wave_values(&kind).is_some() {
            let row = rows.take_top(LINE);
            let (label, wanted) = match kind.as_str() {
                "port" => ("Port", Some(Wanted::Port)),
                _ => ("Direction", None),
            };
            let field = self.labelled(ui, row, label);
            let entry = Entry {
                is_wrong: is_wrong || places.is_empty(),
                ..plain(&places)
            };
            let place = (SECTION, key.as_str(), 1);
            if let Some(places) = self.value_field(ui, field, place, entry, wanted) {
                self.assign(SECTION, &key, result_text(&kind, &places, &formula), true);
            }
        } else if !kind.is_empty() {
            let row = rows.take_top(LINE);
            let field = self.labelled(ui, row, "Selection");
            let is_needed = matches!(kind.as_str(), "reaction" | "arriving" | "force" | "torque");
            let entry = Entry {
                placeholder: if is_needed { "None" } else { "All domains" },
                is_wrong: is_wrong || is_needed && places.is_empty(),
                ..plain(&places)
            };
            let wanted = match kind.as_str() {
                "force" | "torque" => Wanted::Places(Place::Domain),
                "reaction" | "arriving" => Wanted::Places(Place::Boundary),
                _ => Wanted::AnyPlaces,
            };
            let control = id(("places", item.line));
            if let Some(text) = self.reference(ui, control, field, entry, wanted) {
                let text = result_text(&kind, &names_of(&text).join(", "), &formula);
                self.assign(SECTION, &key, text, true);
            }
        }
        let row = rows.take_top(LINE);
        let label = match kind.as_str() {
            "reaction" => "Unknown",
            "force" => "Direction",
            "torque" => "Axis",
            "port" | "far_field" => "Quantity",
            _ => "Expression",
        };
        let field = self.labelled(ui, row, label);
        let wanted = match kind.as_str() {
            "force" | "torque" => Wanted::Axis,
            "port" | "far_field" => Wanted::Words(wave_values(&kind).unwrap_or_default()),
            "" | "mean" => Wanted::ResultsAbove(&key),
            _ => {
                // Surfaces have a normal.
                let boundaries = self.names(Wanted::Places(Place::Boundary));
                let mut places = split_list(&places).into_iter();
                let has_normal = places.any(|name| boundaries.iter().any(|row| row.value == name));
                Wanted::Quantity(has_normal.then_some(Place::Boundary))
            }
        };
        let entry = Entry {
            is_wrong: is_wrong || formula.is_empty(),
            ..plain(&formula)
        };
        let new = self.value_field(ui, field, (SECTION, &key, 0), entry, Some(wanted));
        if let Some(formula) = new {
            self.assign(SECTION, &key, result_text(&kind, &places, &formula), true);
        }
        let all = Rect {
            top,
            bottom: rows.top,
            ..*rows
        };
        if ui.is_over(all) {
            self.point_at(ui, self.places_of_values(std::slice::from_ref(item)));
        }
        let line = rows.take_top(9.0);
        let line = Rect::new(line.left, line.top + 4.0, line.width(), 1.0);
        ui.paint.fill(line, ui.theme.edge);
    }

    fn add_row_button(
        &mut self,
        ui: &mut Ui,
        rows: &mut Rect,
        section: &str,
        items: &[Item],
        table: Table,
    ) {
        let label = match table {
            Table::Parameters | Table::Sweep | Table::Ranges => "Parameter",
            Table::Functions => "Function",
            Table::Blocks => "Domain",
            Table::Points => match section {
                "drawing.domains" => "Domain",
                _ => "Boundary",
            },
            Table::Groups => "Group",
            Table::Sizes => "Curve",
            Table::Limits => "Constraint",
            Table::Targets => "Target",
            Table::Results => "Derived Value",
            Table::Fields => "Variable",
            Table::Sketch => return,
        };
        // Only one parameter varies.
        if table == Table::Sweep && !items.is_empty() {
            return;
        }
        let Some(at) = Self::add_button(ui, rows, (section, label)) else {
            return;
        };
        let options = match table {
            Table::Sweep | Table::Ranges => Some(self.names(Wanted::Parameter)),
            Table::Sizes => Some(self.names(Wanted::Curve)),
            Table::Limits | Table::Targets => Some(self.names(Wanted::Outcome)),
            _ => None,
        };
        if let Some(mut options) = options {
            options.retain(|row| items.iter().all(|item| item.key != row.value));
            let section = section.to_owned();
            self.popup = Some(Popup::menu(options, at, move |model, name| {
                model.assign(&section, name, String::new(), true);
                model.wanted = Some((section.clone(), name.to_owned()));
            }));
            return;
        }
        self.add_row(section, table);
    }

    /// Adds a row with a free name.
    pub(crate) fn add_row(&mut self, section: &str, table: Table) {
        let count = self.dimension();
        let (prefix, value) = match table {
            Table::Parameters => ("p", "1".to_owned()),
            Table::Functions => ("f", "x".to_owned()),
            Table::Blocks => (
                "domain",
                [vec!["0"; count], vec!["1"; count]].concat().join(", "),
            ),
            Table::Points if section == "drawing.domains" => ("domain", "0, 0".to_owned()),
            Table::Points => ("boundary", "0, 0".to_owned()),
            Table::Groups => ("group", String::new()),
            Table::Results => {
                let quantity = self.main_quantity();
                // What belongs to a shell on boundaries is only known there.
                let places = self.draft().value("shell", "boundaries");
                let places = places.filter(|_| quantity.starts_with("shell_"));
                let places = places.map_or(String::new(), |places| format!("({places})"));
                ("result", format!("max{places}: {quantity}"))
            }
            Table::Fields => ("field", self.main_quantity()),
            _ => return,
        };
        let mut draft = self.draft();
        let mut key = draft.free_key(&[section, "functions"], prefix);
        if table == Table::Functions {
            key += "(x)";
        }
        draft.set(section, &key, Some(&value));
        self.accept_draft(draft);
        self.wanted = Some((section.to_owned(), key));
    }

    fn sketch_table(&mut self, ui: &mut Ui, rows: &mut Rect, items: &[Item]) {
        const SECTION: &str = "sketch";
        let kind_of = |item: &Item| -> (String, String) {
            let (kind, rest) = item.value.split_once(' ').unwrap_or((&item.value, ""));
            (kind.to_owned(), rest.trim().to_owned())
        };
        for (title, kinds) in [
            ("Points", &["point"][..]),
            ("Curves", &["line", "arc", "circle"]),
            ("Domains", &["domain"]),
        ] {
            let mut head = rows.take_top(30.0);
            let button = head.take_right(26.0);
            ui.title(title, head, ui.theme.ink);
            let control = id(("add to sketch", title));
            if ui.tool_button(control, button.inset(2.0), Icon::Add, "Add", true) {
                let at = [button.left - 200.0, button.bottom + 2.0];
                self.add_to_sketch(title, at);
            }
            let is_shown = |item: &&Item| kinds.contains(&kind_of(item).0.as_str());
            for item in items.iter().filter(is_shown) {
                let (kind, rest) = kind_of(item);
                let mut place = self.name_row(ui, rows, SECTION, item);
                let mut wrapped = item.clone();
                wrapped.value.clone_from(&rest);
                let is_wrong = rest.is_empty() || self.is_wrong(Some(item));
                let entry = Entry {
                    is_wrong,
                    ..plain(&rest)
                };
                let key = (SECTION, item.key.as_str());
                let filling = ("0", Some(Wanted::Constant));
                let new = match kind.as_str() {
                    "point" => {
                        let mut place = Rect {
                            bottom: f64::INFINITY,
                            ..place
                        };
                        let axes = self.sketch_axes();
                        self.components(ui, &mut place, key, (&axes, &[]), entry, filling)
                    }
                    "circle" => {
                        ui.short_label("Circle", place, ui.theme.soft);
                        let [x, y] = self.sketch_axes();
                        self.components(ui, rows, key, (&[x, y, "R"], &[]), entry, filling)
                    }
                    "domain" => {
                        ui.short_label("Outline; holes", place, ui.theme.soft);
                        let row = rows.take_top(LINE);
                        self.value_field(ui, row, (key.0, key.1, 0), entry, Some(Wanted::Outline))
                    }
                    _ => {
                        let title = match kind.as_str() {
                            "arc" => "Arc: center, start, end",
                            _ => "Line",
                        };
                        ui.short_label(title, place, ui.theme.soft);
                        place = rows.take_top(LINE);
                        let wanted = Some(Wanted::Points);
                        self.value_field(ui, place, (key.0, key.1, 0), entry, wanted)
                    }
                };
                if let Some(value) = new {
                    self.assign(SECTION, &item.key, format!("{kind} {value}"), true);
                }
            }
            rows.take_top(6.0);
        }
    }

    fn add_to_sketch(&mut self, title: &str, at: [f64; 2]) {
        const SECTION: &str = "sketch";
        let mut draft = self.draft();
        let add = |model: &mut Model, prefix: &str, entry: &str| {
            let mut draft = model.draft();
            let key = draft.free_key(&[SECTION], prefix);
            draft.set(SECTION, &key, Some(entry));
            model.accept_draft(draft);
            model.wanted = Some((SECTION.to_owned(), key));
        };
        match title {
            "Points" => add(self, "p", "point 0, 0"),
            "Curves" => {
                let rows = ["Line", "Arc", "Circle"].map(|name| Row::new(name, ""));
                self.popup = Some(Popup::menu(rows.to_vec(), at, move |model, kind| {
                    let points = model.draft().drawing().points;
                    let count = if kind == "Arc" { 3 } else { 2 };
                    let last = points.iter().skip(points.len().saturating_sub(count));
                    let last: Vec<&str> = last.map(|(name, _)| name.as_str()).collect();
                    let last = last.join(", ");
                    match kind {
                        "Line" => add(model, "line", &format!("line {last}")),
                        "Arc" => add(model, "arc", &format!("arc {last}")),
                        _ => add(model, "circle", "circle 0, 0, 1"),
                    }
                }));
            }
            _ => {
                // The largest area that is no domain yet
                let drawing = draft.drawing();
                let is_free = |region: &crate::sketch::Region| {
                    let is_same = |loops: &Vec<Vec<String>>| {
                        let shape = drawing.shape(loops);
                        crate::sketch::is_inside(&shape, region.middle())
                    };
                    !drawing.domains.iter().any(|(_, loops)| is_same(loops))
                };
                let regions = drawing.regions();
                let entry = regions.iter().rev().find(|region| is_free(region));
                let entry = entry.map_or("domain ".to_owned(), |region| region.entry());
                let key = draft.free_key(&[SECTION], "domain");
                draft.set(SECTION, &key, Some(&entry));
                self.accept_draft(draft);
            }
        }
    }

    pub(crate) fn sketch_axes(&self) -> [&'static str; 2] {
        let parts = self.parts();
        let mut items = parts
            .iter()
            .filter(|p| p.name() == "geometry")
            .flat_map(|p| &p.items);
        match items.any(|item| item.key == "axisymmetric") {
            true => ["r", "z"],
            false => ["x", "y"],
        }
    }

    // New sections

    /// The quantity that matters most for the physics of the model.
    pub(crate) fn main_quantity(&self) -> String {
        const MAIN: [(&str, &str); 17] = [
            ("solid", "von_mises"),
            ("shell", "von_mises"),
            ("shell", "shell_von_mises"),
            ("plate", "w"),
            ("beam", "w"),
            ("flow", "speed"),
            ("gas", "speed"),
            ("phases", "phase"),
            ("magnetic", "B"),
            ("waves", "E"),
            ("sound", "p"),
            ("electrolyte", "Ve"),
            ("semiconductor", "V"),
            ("electric", "V"),
            ("heat", "T"),
            ("porous", "pp"),
            ("species", "c"),
        ];
        let known = self.quantities();
        let parts = self.parts();
        let has = |root: &str| parts.iter().any(|part| part.path[0] == root);
        let is_known = |name: &str| known.is_empty() || known.iter().any(|other| other == name);
        let main = MAIN.iter().find(|(root, name)| has(root) && is_known(name));
        if let Some((_, name)) = main {
            return (*name).to_owned();
        }
        let equation = parts
            .iter()
            .find(|part| part.path[0] == "equation" && part.path.len() > 1);
        match equation {
            // Something that also varies along an inner coordinate has a mean value.
            Some(part) if part.items.iter().any(|item| item.key == "inner") => {
                format!("mean_{}", part.path[1])
            }
            Some(part) => part.path[1].clone(),
            None => known.first().cloned().unwrap_or("T".to_owned()),
        }
    }

    /// Values that depend on the rest of the model.
    fn initial_value(&self, value: &str, name: &str) -> String {
        let axes = self.axes();
        match value {
            "$main" => self.main_quantity(),
            "$goal" => {
                let has = |key| self.draft().value("study", key).is_some();
                let mode = [("modes", "frequency_1"), ("buckling", "load_factor_1")];
                let mode = mode.into_iter().find(|(key, _)| has(key));
                match (self.names(Wanted::Outcome).first(), mode) {
                    (_, Some((_, name))) => name.to_owned(),
                    (Some(result), _) => result.value.clone(),
                    _ => self.main_quantity(),
                }
            }
            "$bolt" => {
                let mut axis = vec!["0"; axes.len()];
                axis[axes.len() - 1] = "1";
                axis.join(", ")
            }
            "$gas" => format!("1.2, {}101325", "0, ".repeat(axes.len())),
            "$gradient" => {
                let parts = axes.iter().map(|axis| format!("-{name}_{axis}"));
                parts.collect::<Vec<_>>().join(", ")
            }
            "$line" => {
                let count = axes.len();
                let ends = self.mesh.as_ref().map(|mesh| mesh.limits);
                let [low, high] = ends.unwrap_or([[0.0; 3], [1.0; 3]]);
                // From side to side through the middle
                let middle = |axis: usize| low[axis].midpoint(high[axis]);
                let start = (0..count).map(|axis| if axis == 0 { low[0] } else { middle(axis) });
                let end = (0..count).map(|axis| if axis == 0 { high[0] } else { middle(axis) });
                let texts: Vec<String> = start.chain(end).map(number).collect();
                texts.join(", ")
            }
            "$plane" => match axes {
                ["r", ..] => "z, r".to_owned(),
                [x, _, z] => format!("{z}, {x}"),
                _ => axes.join(", "),
            },
            "$result" => {
                let results = self.names(Wanted::Outcome);
                results
                    .first()
                    .map_or(String::new(), |row| row.value.clone())
            }
            _ => value.to_owned(),
        }
    }

    /// Opens a list of the sections that can be added to a part of the model.
    pub(crate) fn offer_sections(&mut self, group: &str, at: [f64; 2]) {
        let parts = self.parts();
        let draft = self.draft();
        let keys: Vec<&str> = parts
            .iter()
            .filter(|part| part.name() == "geometry")
            .flat_map(|part| part.items.iter().map(|item| item.key.as_str()))
            .collect();
        let has_key = |names: &[&str]| names.iter().any(|name| keys.contains(name));
        let has_sketch = draft.part("sketch").is_some();
        let is_possible = |topic: &&Topic| {
            let name = topic.path.join(".");
            match name.as_str() {
                // Tables on the form of the optimization
                _ if topic.path[0] == "optimization" && topic.path.len() > 1 => false,
                "geometry" | "sketch" | "mesh" | "study" | "parameters" => false,
                "domains" => has_key(&["interval", "rectangle", "box"]),
                "drawing" | "drawing.domains" | "drawing.boundaries" => has_key(&["dxf"]),
                "mesh.curves" => has_sketch || has_key(&["dxf"]),
                "mesh.gas" => draft.part("gas").is_some(),
                "mesh.gas.curves" => {
                    draft.part("mesh.gas").is_some() && (has_sketch || has_key(&["dxf"]))
                }
                "mesh.gas.layers" => draft.part("mesh.gas").is_some(),
                "layer.*" => has_sketch || has_key(&["dxf", "msh", "foam"]),
                "shape.*" => has_key(&["shapes"]),
                _ => true,
            }
        };
        let is_missing = |topic: &&Topic| {
            topic.has_name() || parts.iter().all(|part| part.name() != topic.path.join("."))
        };
        let topics = catalog::topics().iter();
        let topics = topics.filter(|topic| topic.group == group && topic.place.is_none());
        let topics = topics.filter(|topic| self.suits(topic.space));
        let topics = topics.filter(is_possible).filter(is_missing);
        let rows = topics.map(|topic| Row {
            icon: Some(section_icon(topic.path[0])),
            ..Row::titled(&topic.path.join("."), topic.title, "")
        });
        let rows: Vec<Row> = rows.collect();
        let menu = Popup::menu(rows, at, move |model, path| model.add_section(path, at));
        self.popup = Some(menu);
    }

    /// Adds a section with what it needs at least.
    pub(crate) fn add_section(&mut self, path: &str, at: [f64; 2]) {
        let topics = catalog::topics().iter();
        let mut topics = topics.filter(|topic| topic.place.is_none());
        let Some(topic) = topics.find(|topic| topic.path.join(".") == path) else {
            return;
        };
        match path {
            "material.*" => {
                let mut rows = vec![Row::titled("", "Blank Material", "User-defined")];
                rows.extend(library());
                self.popup = Some(Popup::menu(rows, at, Model::add_material));
                return;
            }
            "shape.*" => {
                self.add_shape();
                return;
            }
            _ => {}
        }
        let mut draft = self.draft();
        let root = topic.path[0];
        let section = match path {
            "equation.*" => {
                let names = ["u", "v", "w"].map(|name| format!("equation.{name}"));
                let free = names.into_iter().find(|name| draft.part(name).is_none());
                free.unwrap_or_else(|| draft.free_section("equation.u"))
            }
            _ if topic.has_name() => draft.free_section(&format!("{root}.{root}")),
            _ => path.to_owned(),
        };
        draft.add_section(&section);
        // Curves over time or a parameter are of most interest if there are any.
        let has = |section: &str, key: &str| {
            let part = draft.part(section);
            part.is_some_and(|part| part.items.iter().any(|item| item.key == key))
        };
        let is_history = path == "graph.*"
            && draft.part("results").is_some()
            && (draft.part("sweep").is_some() || has("study", "end") || has("study", "period"));
        // Meshes that change in time follow the errors of gradients.
        let is_transient = path == "refinement" && has("study", "end");
        if let Some(kind) = topic.kinds.get(usize::from(is_history || is_transient)) {
            draft.set_kind(&section, kind.title);
        }
        for setting in topic.settings.iter().filter(|_| topic.kinds.is_empty()) {
            if let Some(value) = setting.initial {
                draft.set(&section, setting.key, Some(value));
            }
        }
        draft.fit_frequency();
        self.accept_draft(draft);
        self.select(section.clone());
        if root == "layer" && self.tab == Tab::Sketch {
            self.tab = Tab::Mesh;
        }
        if root == "drawing" && self.drawing.is_some() {
            self.tab = Tab::Drawing;
        } else if let Form::Table(table) = topic.form {
            self.add_row(&section, table);
        }
    }

    fn add_material(&mut self, name: &str) {
        let mut draft = self.draft();
        let section = Self::new_material(&mut draft, name);
        self.accept_draft(draft);
        self.select(section);
    }

    /// Adds a blank material or one of the library.
    pub(crate) fn new_material(draft: &mut Draft, name: &str) -> String {
        let section = match name {
            "" => draft.free_section("material.material"),
            _ if draft.part(&format!("material.{name}")).is_none() => format!("material.{name}"),
            _ => draft.free_section(&format!("material.{name}_")),
        };
        draft.add_section(&section);
        if !name.is_empty() {
            draft.set(&section, "like", Some(name));
        }
        section
    }

    pub(crate) fn remove_section(&mut self, section: &str) {
        let section = section.to_owned();
        self.edit(move |draft| draft.remove_section(&section));
    }

    /// The text of the model for a change that takes effect with `accept_draft`.
    pub(crate) fn draft(&self) -> Draft {
        Draft {
            lines: self.editor.lines().to_vec(),
        }
    }

    pub(crate) fn accept_draft(&mut self, mut draft: Draft) {
        // New sections begin with values that depend on the model.
        for part in draft.parts() {
            let name = part.path.last().map_or("", String::as_str);
            for item in part.items.iter().filter(|item| item.value.starts_with('$')) {
                let value = self.initial_value(&item.value, name);
                draft.lines[item.line] = with_value(&item.key, &value);
            }
        }
        self.editor.set_lines(draft.lines);
    }
}

/// The names in a list.
fn names_of(text: &str) -> Vec<String> {
    let names = split_list(text).into_iter();
    names.filter(|name| !name.is_empty()).collect()
}

/// The entry that lists places.
pub(crate) fn key_of(place: Place) -> &'static str {
    match place {
        Place::Boundary => "boundaries",
        Place::Domain => "domains",
    }
}
