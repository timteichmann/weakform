//! Results at the places that were picked: derived values and plots.

use weakform_render::{Face, Picture};

use crate::app::{Model, Page, Tab};
use crate::catalog::Place;
use crate::change::{clean_name, split_list};
use crate::controls::{Pointer, Ui, id, width};
use crate::forms::{LINE, OPERATIONS, result_parts, result_text};
use crate::icons::Icon;
use crate::library::Wanted;
use crate::list::{ROW, Row};
use crate::outline::{Item, Part};
use crate::paint::Rect;
use crate::popup::Popup;
use crate::steady::Columns;
use crate::worker::number;

pub(crate) const VALUES: &str = "results";

/// The parts of a derived value: its operation, the names of places and the formula.
pub(crate) fn evaluation(value: &str) -> (String, Vec<String>, String) {
    let (kind, places, formula) = result_parts(value);
    // Those of a point are numbers, like the period of a mean.
    let mut names = match kind.as_str() {
        "at" | "mean" | "far_field" => Vec::new(),
        _ => split_list(&places),
    };
    names.retain(|name| !name.is_empty());
    (kind, names, formula)
}

/// The name of the card of a derived value, which remains while its own name changes.
pub(crate) fn value_control(item: &Item) -> String {
    format!("{VALUES}:{}", item.line)
}

impl Model {
    /// Shows the derived values and plots of the picked places.
    pub(crate) fn evaluations(
        &mut self,
        ui: &mut Ui,
        rows: &mut Rect,
        parts: &[Part],
        (place, picked): (Place, &[String]),
    ) {
        let mut values = self.values();
        values.retain(|item| self.referring_values.contains(&item.key));
        let plots = self.referring_sections(parts, Page::Results);
        if !values.is_empty() || !plots.is_empty() {
            ui.title("Referenced By", rows.take_top(32.0), ui.theme.soft);
        }
        for item in &values {
            self.value_card(ui, rows, item, picked);
        }
        for part in plots {
            self.card(ui, rows, part, (place, picked));
        }
        let line = Rect::new(rows.left, rows.top, rows.width(), 1.0);
        ui.paint.fill(line, ui.theme.edge);
        rows.take_top(8.0);
        let mut line = rows.take_top(LINE);
        let label = "Derived Value";
        let mut left = line.take_left(width(label) + 60.0);
        if let Some(at) = Self::add_button(ui, &mut left, ("picked", label)) {
            self.offer_values(place, picked, at);
        }
        // Boundaries of planar models have no area.
        let can_plot = place == Place::Domain && self.mesh_dimension() > 1
            || place == Place::Boundary && self.mesh_dimension() == 3;
        if can_plot
            && self.has_tab(Tab::Quantity)
            && Self::add_button(ui, &mut line, ("picked", "Field Plot")).is_some()
        {
            self.add_display(Some((place, picked)));
        }
    }

    /// A derived value that can be unfolded to change it.
    fn value_card(&mut self, ui: &mut Ui, rows: &mut Rect, item: &Item, picked: &[String]) {
        let theme = ui.theme;
        let control = value_control(item);
        let is_open = self.unfolded.get(&control).copied().unwrap_or(false);
        let (kind, names, formula) = evaluation(&item.value);
        let line = Rect::new(rows.left, rows.top, rows.width(), 1.0);
        ui.paint.fill(line, theme.edge);
        rows.take_top(4.0);
        let top = rows.top;
        let mut head = rows.take_top(ROW);
        let button = head.take_right(ROW).inset(2.0);
        let hint = "Delete";
        if ui.tool_button(id((hint, &control)), button, Icon::Cross, hint, true) {
            let key = item.key.clone();
            self.edit(move |draft| draft.set(VALUES, &key, None));
            // Others move to its line.
            self.unfolded.retain(|name, _| !name.starts_with(VALUES));
        }
        let response = ui.touch(id(("card", &control)), head);
        if response.is_hovered {
            ui.memory.pointer = Pointer::Hand;
        }
        if response.is_clicked {
            self.unfolded.insert(control, !is_open);
        }
        Self::card_signs(ui, &mut head, VALUES, is_open);
        if let Some((value, columns)) = self.result_text_of(&item.key) {
            // The number matters more than a long name.
            let room = columns.width(Face::Strong).min(0.65 * head.width()) + 8.0;
            let place = head.take_right(room);
            ui.steady_label(value, columns, place, (theme.ink, Face::Strong));
        }
        ui.short_label(&item.key, head, theme.soft);
        if is_open {
            rows.take_top(2.0);
            self.result_row(ui, rows, item);
        } else {
            let mut row = rows.take_top(22.0);
            row.take_left(48.0);
            let known = OPERATIONS.iter().find(|(name, _)| *name == kind);
            let title = known.map_or(kind.as_str(), |(_, title)| title);
            let is_same = names.len() == picked.len() && names.iter().all(|n| picked.contains(n));
            let text = match is_same {
                _ if kind.is_empty() => format!("Formula: {formula}"),
                true => format!("{title}: {formula}"),
                false => format!("{title} ({}): {formula}", names.join(", ")),
            };
            ui.short_label(&text, row, theme.faint);
            if ui.is_over(row) && width(&text) > row.width() {
                ui.memory.hint = Some((row, text));
            }
        }
        let all = Rect {
            top,
            bottom: rows.top,
            ..*rows
        };
        if ui.is_over(all) {
            self.point_at(ui, self.places_of_values(std::slice::from_ref(item)));
        }
        rows.take_top(4.0);
    }

    /// The result of a derived value with its unit and its room, if there is a solution.
    pub(crate) fn result_text_of(&self, name: &str) -> Option<(&str, &Columns)> {
        let solved = self.solved.as_ref()?;
        let results = &solved.outcomes[self.outcome].results;
        let index = results.iter().position(|(known, _)| known == name)?;
        Some((&results[index].1, solved.value_columns.get(index)?))
    }

    /// Opens a list of what can be evaluated at some places.
    fn offer_values(&mut self, place: Place, picked: &[String], at: [f64; 2]) {
        let parts = self.parts();
        let has_fields = parts
            .iter()
            .any(|part| matches!(part.path[0].as_str(), "magnetic" | "electric"));
        let marker = self.marker();
        let is_possible = |kind: &str| match kind {
            // Of other results, not of places.
            "mean" | "far_field" => false,
            "port" => self
                .names(Wanted::Port)
                .iter()
                .any(|row| [&row.value] == picked.iter().collect::<Vec<_>>()[..]),
            "at" => marker.is_some(),
            "reaction" => place == Place::Boundary,
            "arriving" => place == Place::Boundary && !self.particle_name().is_empty(),
            // Nothing turns around the axis of a model that is the same all around it.
            "torque" if self.is_axisymmetric() => false,
            "force" | "torque" => place == Place::Domain && has_fields,
            _ => true,
        };
        let formula = self.visible_quantity();
        let kinds = OPERATIONS.iter().filter(|(kind, _)| is_possible(kind));
        let rows = kinds.map(|(kind, title)| {
            let formula = match *kind {
                "reaction" => self.supplied_quantity(&formula),
                "arriving" => self.particle_name(),
                "force" | "torque" => self.force_axis(kind),
                "port" => "decibel".to_owned(),
                _ => formula.clone(),
            };
            let remark = match *kind {
                "at" => format!("{formula}, at marker"),
                _ => formula.clone(),
            };
            let names = match (*kind, &marker) {
                ("at", Some(marker)) => marker.clone(),
                _ => picked.join(", "),
            };
            Row::titled(&result_text(kind, &names, &formula), title, &remark)
        });
        let name = match picked {
            [name] => format!("_{name}"),
            _ => String::new(),
        };
        self.popup = Some(Popup::menu(rows.collect(), at, move |model, value| {
            let (kind, ..) = result_parts(value);
            let kind = if kind == "at" { "point" } else { &kind };
            let name = clean_name(&format!("{kind}{name}"));
            let mut draft = model.draft();
            let key = match draft.value(VALUES, &name) {
                None if !name.is_empty() => name,
                _ => draft.free_key(&[VALUES], &format!("{name}_")),
            };
            draft.set(VALUES, &key, Some(value));
            model.accept_draft(draft);
        }));
    }

    /// The coordinates of the last place in the picture that was marked.
    fn marker(&self) -> Option<String> {
        let Some(Picture::Scene(scene)) = self.visible_picture() else {
            return None;
        };
        let position = self.pins.last(scene)?;
        let count = self.axes().len();
        let texts = position.iter().take(count).map(|x| number(*x));
        Some(texts.collect::<Vec<_>>().join(", "))
    }

    /// The quantity in the picture, or the one that matters most.
    fn visible_quantity(&self) -> String {
        if let Tab::Plot(_) = self.tab
            && let Some(section) = self.section_of(self.tab)
            && let Some(color) = self.draft().value(&section, "color")
        {
            return color;
        }
        match &self.solved {
            Some(solved) if solved.quantities.contains(&self.quantity) => self.quantity.clone(),
            _ => self.main_quantity(),
        }
    }

    /// An unknown whose supply can be evaluated: the present one, or that of the physics.
    pub(crate) fn supplied_quantity(&self, present: &str) -> String {
        let axis = self.axes().first().map_or("", |axis| axis);
        let mut unknowns: Vec<String> = Vec::new();
        for part in self.parts() {
            let name = match part.path[0].as_str() {
                "heat" => "T".to_owned(),
                "solid" | "shell" => format!("u{axis}"),
                "electric" => "V".to_owned(),
                "semiconductor" => "current".to_owned(),
                "flow" => format!("v{axis}"),
                "plate" | "beam" => "w".to_owned(),
                "sound" => "p".to_owned(),
                "equation" | "species" if part.path.len() > 1 => part.path[1].clone(),
                _ => continue,
            };
            unknowns.push(name);
        }
        let is_component = |name: &String| {
            let start = name.strip_suffix(axis).filter(|start| start.len() == 1);
            let mut axes = self.axes().iter();
            start.is_some_and(|start| axes.any(|axis| present == format!("{start}{axis}")))
        };
        if unknowns
            .iter()
            .any(|name| name == present || is_component(name))
        {
            return present.to_owned();
        }
        unknowns.into_iter().next().unwrap_or(present.to_owned())
    }

    /// The first particles or rays, if there are any.
    pub(crate) fn particle_name(&self) -> String {
        let parts = self.parts();
        let mut parts = parts
            .iter()
            .filter(|part| ["particles", "rays"].contains(&part.path[0].as_str()));
        let name = parts.find_map(|part| part.path.get(1).cloned());
        name.unwrap_or_default()
    }

    /// The direction of a force, or the axis of a torque.
    pub(crate) fn force_axis(&self, kind: &str) -> String {
        match (kind, self.dimension()) {
            ("torque", 2) => "z".to_owned(),
            _ => self.axes().last().map_or("", |axis| axis).to_owned(),
        }
    }
}
