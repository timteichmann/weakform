//! The lists on the left: one page for each stage of a model, with what belongs together
//! below each other.

use weakform_render::MARK;

use crate::app::{Model, Page, Tab, is_permanent};
use crate::catalog::{
    COUPLINGS, DEFINITIONS, GEOMETRY, MATERIALS, MESH, MOTION, PHYSICS, RESULTS, STUDY,
};
use crate::controls::{CORNER, ROW, Ui, id, width};
use crate::forms::readable;
use crate::icons::{Icon, section_icon};
use crate::outline::{Item, Part};
use crate::paint::Rect;
use crate::references::{OWN_NAME, has_places};

/// How far something moves to the right that belongs to what is above.
const STEP: f64 = 16.0;

impl Page {
    /// The groups of sections on a page.
    fn groups(self) -> &'static [(&'static str, &'static str)] {
        match self {
            Page::Geometry => &[(GEOMETRY, "Geometry")],
            Page::Physics => &[
                (MATERIALS, "Materials"),
                (PHYSICS, "Physics"),
                (COUPLINGS, "Couplings"),
                (MOTION, "Motion and Periodicity"),
            ],
            Page::Mesh => &[(MESH, "Mesh")],
            Page::Study => &[(STUDY, "Variation")],
            Page::Results => &[(RESULTS, "Evaluations")],
            Page::Definitions => &[(DEFINITIONS, "Definitions")],
        }
    }
}

/// The number of the section above another one, by their names.
fn parent(parts: &[Part], part: &Part) -> Option<usize> {
    let mut lengths = (1..part.path.len()).rev();
    lengths.find_map(|length| {
        // Both meshes stand next to each other.
        if part.path[0] == "mesh" && length == 1 && part.path[1] == "gas" {
            return None;
        }
        let above = &part.path[..length];
        parts.iter().position(|other| other.path == above)
    })
}

impl Model {
    /// The group in which a section is listed.
    pub(crate) fn group_of(&self, part: &Part) -> &'static str {
        // What nobody knows is shown among the physics.
        self.topic_of(part).map_or(PHYSICS, |topic| topic.group)
    }

    /// The page on which a section can be changed.
    pub fn page_of(&self, part: &Part) -> Page {
        match self.group_of(part) {
            DEFINITIONS => Page::Definitions,
            GEOMETRY => Page::Geometry,
            MESH => Page::Mesh,
            STUDY => Page::Study,
            RESULTS => Page::Results,
            _ => Page::Physics,
        }
    }

    /// The list of a page. Some pages have a row that is always there, and all have groups to
    /// which sections can be added.
    pub(crate) fn section_list(&mut self, ui: &mut Ui, area: Rect) {
        let mut parts = self.parts();
        for name in ["mesh", "study", "parameters"] {
            if parts.iter().all(|part| part.name() != name) {
                parts.splice(0..0, self.implied(name));
            }
        }
        // The tables of an optimization are on its form.
        parts.retain(|part| part.path[0] != "optimization" || part.path.len() == 1);
        let clip = ui.paint.set_clip(area);
        let offset = ui.scroll(id(("list", self.page().index())), area, self.list_height);
        let start = area.top + 2.0 - offset;
        let mut rows = Rect {
            left: area.left + 6.0,
            right: area.right - 10.0,
            top: start,
            bottom: f64::INFINITY,
        };
        self.first_row(ui, &mut rows, &parts);
        (self.referring, self.referring_values) = self.referring(&parts);
        for (group, title) in self.page().groups() {
            let mut head = rows.take_top(ROW);
            let button = head.take_right(ROW);
            self.offer_button(ui, button, group);
            head.take_left(6.0);
            ui.title(title, head, ui.theme.soft);
            if *group == COUPLINGS {
                self.coupling_rows(ui, &mut rows);
                self.inactive_rows(ui, &mut rows);
            }
            for (index, part) in parts.iter().enumerate() {
                let is_first = parent(&parts, part).is_none();
                if self.group_of(part) == *group && part.name() != "study" && is_first {
                    self.branch(ui, &mut rows, &parts, (index, 0));
                }
            }
            rows.take_top(4.0);
        }
        self.list_height = rows.top - start + 12.0;
        ui.paint.set_clip(clip);
    }

    /// The entry above all pages with the names that they can use.
    pub(crate) fn definitions_row(&mut self, ui: &mut Ui, area: Rect) {
        let row = Rect {
            left: area.left + 6.0,
            right: area.right - 10.0,
            top: area.top + 7.0,
            bottom: area.bottom - 1.0,
        };
        let is_selected = self.page() == Page::Definitions;
        let (icon, kind) = section_icon("parameters");
        if Self::root_row(ui, row, icon, kind, "Definitions", is_selected) {
            self.show_page(Page::Definitions);
        }
        let mistake = self
            .trouble()
            .filter(|problem| !self.is_incomplete(problem));
        let line = mistake.and_then(|problem| problem.line);
        let parts = self.parts();
        let is_wrong = |part: &&Part| {
            line.is_some_and(|line| (part.line..part.end).contains(&line))
                && self.group_of(part) == DEFINITIONS
        };
        if parts.iter().any(|part| is_wrong(&part)) {
            let dot = Rect::new(row.right - 14.0, row.middle()[1] - 3.0, 6.0, 6.0);
            ui.paint.fill_round(dot, 3.0, ui.theme.error);
        }
    }

    /// The row of a page that is always there.
    fn first_row(&mut self, ui: &mut Ui, rows: &mut Rect, parts: &[Part]) {
        let is_selected = self.selected_section.is_none() && self.picked.is_empty();
        let (icon, kind, title) = match self.page() {
            Page::Geometry => (Icon::Cube, 0, "Overview"),
            Page::Results => (Icon::Picture, 3, "Solution"),
            Page::Study => {
                if let Some(part) = parts.iter().find(|part| part.name() == "study") {
                    self.section_row(ui, rows.take_top(ROW), part, false);
                }
                return;
            }
            Page::Physics | Page::Mesh | Page::Definitions => return,
        };
        if Self::root_row(ui, rows.take_top(ROW), icon, kind, title, is_selected) {
            self.selected_section = None;
            self.picked.clear();
            if self.page() == Page::Results && self.has_tab(Tab::Quantity) {
                self.tab = Tab::Quantity;
            }
        }
    }

    /// The row of a section, and those of the sections that belong to it.
    fn branch(
        &mut self,
        ui: &mut Ui,
        rows: &mut Rect,
        parts: &[Part],
        (index, depth): (usize, usize),
    ) {
        let part = &parts[index];
        let below = |(_, other): &(usize, &Part)| parent(parts, other) == Some(index);
        let below: Vec<usize> = parts
            .iter()
            .enumerate()
            .filter(below)
            .map(|(index, _)| index)
            .collect();
        let name = part.name();
        let mut row = rows.take_top(ROW);
        row.left += STEP * depth as f64;
        let is_marked = |index: &usize| self.referring.contains(&parts[*index].name());
        let is_open = !self.folded.contains(&name);
        // What is not visible still has to be found.
        let has_hidden = !is_open && below.iter().any(is_marked);
        self.section_row(ui, row, part, has_hidden);
        if below.is_empty() {
            return;
        }
        let sign = Rect {
            right: row.left + STEP + 2.0,
            ..row
        };
        let icon = if is_open { Icon::Down } else { Icon::Right };
        let at = [sign.left + 8.0, sign.middle()[1]];
        ui.paint.icon(icon, at, 13.0, ui.theme.soft);
        if ui.touch(id(("fold", &name)), sign).is_clicked {
            match is_open {
                true => self.folded.insert(name),
                false => self.folded.remove(&name),
            };
        }
        if is_open {
            for index in below {
                self.branch(ui, rows, parts, (index, depth + 1));
            }
        }
    }

    /// A button with a list of what can be added to a group.
    fn offer_button(&mut self, ui: &mut Ui, place: Rect, group: &str) {
        let hint = format!("Add: {group}");
        let control = id(("add", group));
        let is_possible = group != COUPLINGS || !self.contacts_of_gas().is_empty();
        if ui.tool_button(control, place.inset(2.0), Icon::Add, &hint, is_possible) {
            let at = [place.left, place.bottom + 2.0];
            match group {
                COUPLINGS => self.offer_contacts(at),
                _ => self.offer_sections(group, at),
            }
        }
    }

    /// A row for a section.
    fn section_row(&mut self, ui: &mut Ui, place: Rect, part: &Part, has_hidden: bool) {
        let theme = ui.theme;
        let name = part.name();
        let is_selected = self.shown_section() == Some(name.as_str());
        let is_referring = self.referring.contains(&name) || has_hidden;
        let is_over = ui.is_over(place);
        if is_over {
            self.point_at(ui, self.references(part));
        }
        Self::row_ground(ui, place, is_selected, is_referring);
        let mut head = place;
        let has_conditions = !self.condition_places(part).is_empty();
        if has_conditions {
            let button = head.take_right(ROW);
            let hint = format!("Add Condition: {}", self.physics_title(&part.path));
            let control = id(("add condition", &name));
            if ui.tool_button(control, button.inset(3.0), Icon::Add, &hint, true) {
                let at = [button.left, button.bottom + 2.0];
                self.offer_conditions(None, Some(&name), at);
            }
        }
        let cross = head.take_right(ROW);
        if is_over && !is_permanent(&name) {
            let control = id(("remove", &name));
            if ui.tool_button(control, cross.inset(3.0), Icon::Cross, "Delete", true) {
                self.remove_section(&name);
            }
        }
        if ui.touch(id(("section", &name)), head).is_clicked {
            if name == "sketch" {
                self.tab = Tab::Sketch;
            } else if part.path[0] == "drawing" && self.has_tab(Tab::Drawing) {
                self.tab = Tab::Drawing;
            } else if let Some(tab) = self.tab_of(&name).filter(|tab| self.has_tab(*tab)) {
                self.tab = tab;
            }
            self.show_mesh_of(&name);
            self.selected_section = Some(name);
            self.left_section = None;
            if self.page().has_places() {
                self.picked.clear();
            }
        }
        head.take_left(STEP + 2.0);
        let (icon, kind) = section_icon(&part.path[0]);
        let at = [head.left + 10.0, head.middle()[1]];
        let mistake = self
            .trouble()
            .filter(|problem| !self.is_incomplete(problem));
        let line = mistake.and_then(|problem| problem.line);
        if line.is_some_and(|line| (part.line..part.end).contains(&line)) {
            ui.paint.icon(Icon::Warning, at, 16.0, theme.error);
        } else {
            ui.paint.icon(icon, at, 17.0, theme.kinds[kind]);
        }
        head.take_left(26.0);
        let title = self.row_title(part);
        ui.short_label(&title, head, theme.ink);
        head.take_left(width(&title) + 12.0);
        if head.width() < 30.0 {
            return;
        }
        ui.short_label(&self.row_remark(part), head, theme.faint);
    }

    /// The ground of a row, with a bar if it refers to what is selected.
    pub(crate) fn row_ground(ui: &mut Ui, place: Rect, is_selected: bool, is_referring: bool) {
        let ground = Rect {
            top: place.top + 1.0,
            bottom: place.bottom - 1.0,
            ..place
        };
        if is_selected {
            ui.paint.fill_round(ground, CORNER, ui.theme.selected);
        } else if ui.is_over(place) || is_referring {
            ui.paint.fill_round(ground, CORNER, ui.theme.hover);
        }
        if is_referring {
            let bar = Rect {
                right: ground.left + 3.0,
                ..ground
            };
            ui.paint.fill_round(bar, 1.5, MARK);
        }
    }

    fn row_title(&self, part: &Part) -> String {
        match self.topic_of(part) {
            Some(topic) if !topic.has_name() => topic.title.to_owned(),
            Some(topic) if topic.place.is_some() => {
                let list = part.items.iter().find(|item| has_list(item));
                let own = || part.path[topic.path.len()..].join(".");
                list.map_or_else(own, |item| item.value.clone())
            }
            Some(_) => part.path[1..].join("."),
            None => part.name(),
        }
    }

    /// What a section is, and where it applies.
    fn row_remark(&self, part: &Part) -> String {
        let Some(topic) = self.topic_of(part) else {
            return String::new();
        };
        if part.path[0] == "coupling" {
            let kind = part.items.iter().find(|item| item.key == "contact");
            return kind.map_or(String::new(), |item| {
                format!("{} contact", readable(&item.value))
            });
        }
        if topic.place.is_some() {
            let label = |item: &Item| topic.setting(&item.key).map(|setting| setting.label);
            let labels: Vec<&str> = part.items.iter().filter_map(label).collect();
            return labels.join(", ");
        }
        if part.path[0] == "mesh" {
            let has_size = |item: &Item| matches!(item.key.as_str(), "size" | "divisions");
            let has_gas = self.has_gas_mesh();
            let user = match part.name().as_str() {
                "mesh" if has_gas => "Shared",
                "mesh" | "mesh.gas" => "",
                _ => return self.places_text(part),
            };
            let size = match part.items.iter().any(has_size) {
                true => "",
                false => "Automatic",
            };
            let adaptive = match self.is_adaptive(part.name() == "mesh.gas") {
                true => "Adaptive",
                false => "",
            };
            return joined(&[user, size, adaptive]);
        }
        let kind = if !topic.kinds.is_empty() {
            let keys: Vec<&str> = part.items.iter().map(|item| item.key.as_str()).collect();
            topic.kind_of(&keys).map_or("", |kind| kind.title)
        } else if topic.has_name() && part.path[0] != "material" {
            topic.title
        } else {
            ""
        };
        joined(&[kind, &self.places_text(part)])
    }

    /// The names of the domains or boundaries to which a section applies.
    fn places_text(&self, part: &Part) -> String {
        if let Some(item) = part.items.iter().find(|item| has_list(item)) {
            return match item.value.is_empty() {
                true => "Not used".to_owned(),
                false => item.value.clone(),
            };
        }
        let settings = self.topic_of(part).map_or(&[][..], |topic| &topic.settings);
        let setting = settings.iter().find(|setting| setting.key == "domains");
        match setting.map(|setting| setting.default) {
            Some("all") if !matches!(self.group_of(part), RESULTS | GEOMETRY) => {
                "All domains".to_owned()
            }
            Some(OWN_NAME) if !has_places(part) => {
                let own = part.path.last().cloned().unwrap_or_default();
                let is_known = self
                    .visible_mesh()
                    .is_some_and(|mesh| mesh.domains.contains(&own));
                match is_known {
                    true => own,
                    false => String::new(),
                }
            }
            _ => String::new(),
        }
    }
}

fn has_list(item: &Item) -> bool {
    matches!(item.key.as_str(), "domains" | "boundaries")
}

fn joined(texts: &[&str]) -> String {
    let texts = texts.iter().copied().filter(|text| !text.is_empty());
    texts.collect::<Vec<_>>().join(" · ")
}
