//! What applies to the places that were picked, with all settings.

use weakform_render::{Face, MARK};

use crate::app::{Model, Page};
use crate::catalog::{MATERIALS, Place};
use crate::change::{Draft, split_list};
use crate::controls::{Pointer, Ui, id, width};
use crate::evaluations::{VALUES, value_control};
use crate::forms::{LINE, MARGIN, key_of};
use crate::icons::{Icon, section_icon};
use crate::list::{ROW, Row};
use crate::outline::Part;
use crate::paint::Rect;
use crate::popup::{Popup, library};
use crate::references::{OWN_NAME, Picked, Target, has_places};

/// What marks a material of the model in a list that also has those of the library.
const OWN: char = '=';

impl Model {
    /// Shows the sections that refer to the picked places.
    pub(crate) fn picked_panel(
        &mut self,
        ui: &mut Ui,
        mut area: Rect,
        parts: &[Part],
        picked: &[Picked],
    ) {
        let theme = ui.theme;
        let place = picked[0].place;
        let names: Vec<String> = picked.iter().map(|picked| picked.name.clone()).collect();
        let (icon, title) = match place {
            Place::Boundary => (Icon::Boundary, ["Boundary", "Boundaries"]),
            Place::Domain => (Icon::Cube, ["Domain", "Domains"]),
        };
        let title = match &names[..] {
            [name] if name.is_empty() => format!("{}: Unnamed", title[0]),
            [name] => format!("{}: {name}", title[0]),
            _ => format!("{} {}", names.len(), title[1]),
        };
        Self::heading(ui, &mut area, (icon, 0), &title);
        self.show_help(ui, &mut area);
        let clip = ui.paint.set_clip(area);
        let offset = ui.scroll(id(("picked", &names)), area, self.form_height);
        let start = area.top - offset;
        let mut rows = Rect {
            left: area.left + MARGIN,
            right: area.right - MARGIN,
            top: start,
            bottom: f64::INFINITY,
        };
        if names.len() > 1 {
            let text = names.join(", ");
            let height = ui.paragraph(&text, rows, theme.soft);
            rows.take_top(height + 8.0);
        }
        if place == Place::Boundary {
            self.adjacent_domains(ui, &mut rows, &names);
        }
        // Nothing can refer to a place without a name.
        let has_names = names.iter().all(|name| !name.is_empty());
        if has_names && self.page() == Page::Results {
            self.evaluations(ui, &mut rows, parts, (place, &names));
        } else if has_names {
            let head = rows.take_top(32.0);
            ui.title("Referenced By", head, theme.soft);
            let mut referring: Vec<&Part> = Page::ALL
                .into_iter()
                .filter(|page| page.is_setup())
                .flat_map(|page| self.referring_sections(parts, page))
                .collect();
            // What was given for the places matters most.
            referring.sort_by_key(|part| !self.is_applied(part));
            for part in referring {
                self.card(ui, &mut rows, part, (place, &names));
            }
            let chosen = self.marked();
            for coupling in self.couplings().to_vec() {
                if self.is_coupled_at(&coupling, &chosen) {
                    let line = Rect::new(rows.left, rows.top, rows.width(), 1.0);
                    ui.paint.fill(line, theme.edge);
                    rows.take_top(4.0);
                    self.coupling_row(ui, &mut rows, &coupling, 0.0);
                    rows.take_top(4.0);
                }
            }
            let line = Rect::new(rows.left, rows.top, rows.width(), 1.0);
            ui.paint.fill(line, theme.edge);
            rows.take_top(8.0);
            let mut line = rows.take_top(LINE);
            let mut left = line.take_left(if place == Place::Domain { 112.0 } else { 0.0 });
            if place == Place::Domain
                && let Some(at) = Self::add_button(ui, &mut left, ("picked", "Material"))
            {
                self.offer_materials(names.clone(), at);
            }
            if self.has_conditions(place)
                && let Some(at) = Self::add_button(ui, &mut line, ("picked", "Condition"))
            {
                self.offer_conditions(Some((place, names)), None, at);
            }
        }
        self.other_pages(ui, &mut rows, parts);
        self.form_height = rows.top - start + 16.0;
        ui.paint.set_clip(clip);
    }

    /// Lists what refers to the picked places on the other pages, and leads there.
    fn other_pages(&mut self, ui: &mut Ui, rows: &mut Rect, parts: &[Part]) {
        let theme = ui.theme;
        let present = self.page();
        for page in Page::ALL {
            // Those of the model are listed together.
            if page == present || page.is_setup() && present.is_setup() {
                continue;
            }
            let mut sections = self.referring_sections(parts, page);
            sections.sort_by_key(|part| !self.is_applied(part));
            let mut values = self.values();
            values
                .retain(|item| page == Page::Results && self.referring_values.contains(&item.key));
            if sections.is_empty() && values.is_empty() {
                continue;
            }
            rows.take_top(4.0);
            let title = format!("Other Pages: {}", Page::NAMES[page.index()]);
            ui.title(&title, rows.take_top(32.0), theme.soft);
            for item in &values {
                let mut row = rows.take_top(ROW);
                if ui.is_over(row) {
                    self.point_at(ui, self.places_of_values(std::slice::from_ref(item)));
                }
                if Self::link_row(ui, &mut row, (VALUES, &item.key)) {
                    self.show_page(page);
                    self.unfolded.insert(value_control(item), true);
                }
                if let Some((value, columns)) = self.result_text_of(&item.key) {
                    let room = columns.width(Face::Strong).min(0.65 * row.width()) + 8.0;
                    let place = row.take_right(room);
                    ui.steady_label(value, columns, place, (theme.ink, Face::Strong));
                }
                ui.short_label(&item.key, row, theme.soft);
            }
            for part in sections {
                let name = part.name();
                let mut row = rows.take_top(ROW);
                if ui.is_over(row) {
                    self.point_at(ui, self.references(part));
                }
                if Self::link_row(ui, &mut row, (&part.path[0], &name)) {
                    self.show_page(page);
                    let tab = self.tab_of(&name).filter(|tab| self.has_tab(*tab));
                    self.tab = tab.unwrap_or(self.tab);
                    match page {
                        Page::Study => self.selected_section = Some(name),
                        _ => {
                            self.unfolded.insert(name, true);
                        }
                    }
                }
                let (title, remark) = self.card_title(part, false);
                ui.short_label(&title, row, theme.ink);
                row.take_left(width(&title) + 12.0);
                if row.width() > 40.0 {
                    ui.short_label(&remark, row, theme.faint);
                }
            }
        }
    }

    /// The ground and the sign of a row that leads somewhere. Returns whether it was clicked.
    fn link_row(ui: &mut Ui, row: &mut Rect, (root, name): (&str, &str)) -> bool {
        let ground = Rect {
            left: row.left - 6.0,
            right: row.right + 6.0,
            ..*row
        };
        let is_clicked = Self::plain_row(ui, id(("link", root, name)), ground, false);
        if ui.is_over(ground) {
            ui.memory.pointer = Pointer::Hand;
        }
        let (icon, kind) = section_icon(root);
        let sign = row.take_left(26.0);
        let at = [sign.left + 8.0, sign.middle()[1]];
        ui.paint.icon(icon, at, 17.0, ui.theme.kinds[kind]);
        is_clicked
    }

    fn adjacent_domains(&mut self, ui: &mut Ui, rows: &mut Rect, names: &[String]) {
        let mut domains: Vec<String> = Vec::new();
        for name in names {
            let next = self.visible_mesh().map(|mesh| mesh.domains_at(name));
            domains.extend(next.unwrap_or_default());
        }
        domains.sort_unstable();
        domains.dedup();
        if !domains.is_empty() {
            ui.title("Adjacent Domains", rows.take_top(32.0), ui.theme.soft);
        }
        for name in domains {
            let mut row = rows.take_top(ROW);
            let ground = Rect {
                left: row.left - 6.0,
                right: row.right + 6.0,
                ..row
            };
            if ui.is_over(ground) {
                self.point_at(
                    ui,
                    self.named(Some(Place::Domain), std::slice::from_ref(&name)),
                );
            }
            if Self::plain_row(ui, id(("adjacent", &name)), ground, false) {
                self.places.owner = Some(name.clone());
                self.picked = vec![Picked {
                    place: Place::Domain,
                    name: name.clone(),
                }];
            }
            let sign = row.take_left(26.0);
            let at = [sign.left + 8.0, sign.middle()[1]];
            ui.paint.icon(Icon::Cube, at, 17.0, ui.theme.kinds[0]);
            ui.short_label(&name, row, ui.theme.ink);
        }
    }

    /// Whether a section is a material or a condition. Others are only about what a place
    /// belongs to.
    fn is_applied(&self, part: &Part) -> bool {
        let topic = self.topic_of(part);
        topic.is_some_and(|topic| topic.group == MATERIALS || topic.place.is_some())
    }

    /// A section that can be unfolded to change its settings.
    pub(crate) fn card(
        &mut self,
        ui: &mut Ui,
        rows: &mut Rect,
        part: &Part,
        (place, picked): (Place, &[String]),
    ) {
        let theme = ui.theme;
        let section = part.name();
        let topic = self.topic_of(part);
        let is_applied = self.is_applied(part);
        let is_open = self.unfolded.get(&section).copied().unwrap_or(is_applied);
        let all = self.places_of(part, place);
        let others: Vec<&str> = all
            .iter()
            .filter(|name| !picked.contains(name))
            .map(String::as_str)
            .collect();
        let count = picked.iter().filter(|name| all.contains(name)).count();
        let can_change = is_applied && count > 0;

        let line = Rect::new(rows.left, rows.top, rows.width(), 1.0);
        ui.paint.fill(line, theme.edge);
        rows.take_top(4.0);
        let mut head = rows.take_top(ROW);
        if ui.is_over(head) {
            self.point_at(ui, self.references(part));
        }
        if can_change {
            let mut tool = |ui: &mut Ui, icon: Icon, hint: &str| {
                let button = head.take_right(ROW).inset(2.0);
                ui.tool_button(id((hint, &section)), button, icon, hint, true)
            };
            let hint = match others.is_empty() {
                true => "Delete",
                false => "Remove from Selection",
            };
            if tool(ui, Icon::Cross, hint) {
                match others.is_empty() {
                    true => self.remove_section(&section),
                    false => self.withdraw(part, place, picked),
                }
            }
            if !others.is_empty() && tool(ui, Icon::Copy, "Separate Settings for Selection") {
                self.separate(part, place, picked);
            }
        }
        let response = ui.touch(id(("card", &section)), head);
        if response.is_hovered {
            ui.memory.pointer = Pointer::Hand;
        }
        if response.is_clicked {
            self.unfolded.insert(section.clone(), !is_open);
        }
        Self::card_signs(ui, &mut head, &part.path[0], is_open);
        let (title, remark) = self.card_title(part, is_open);
        ui.title(&title, head, theme.ink);
        head.take_left(width(&title) + 16.0);
        if head.width() > 40.0 {
            ui.short_label(&remark, head, theme.faint);
        }
        // Changes also count where nobody looks right now.
        if can_change && !others.is_empty() {
            self.card_note(ui, rows, &format!("Shared with: {}", others.join(", ")));
        }
        if can_change && count < picked.len() {
            let text = format!("Applies to {count} of {} selected", picked.len());
            self.card_note(ui, rows, &text);
        }
        if is_open {
            rows.take_top(2.0);
            self.section_form(ui, rows, part, topic);
        }
        rows.take_top(4.0);
    }

    /// Whether a card is open, and to what its settings belong.
    pub(crate) fn card_signs(ui: &mut Ui, head: &mut Rect, root: &str, is_open: bool) {
        let arrow = if is_open { Icon::Down } else { Icon::Right };
        let sign = head.take_left(18.0);
        let at = [sign.left + 6.0, sign.middle()[1]];
        ui.paint.icon(arrow, at, 15.0, ui.theme.soft);
        let (icon, kind) = section_icon(root);
        let sign = head.take_left(26.0);
        ui.paint
            .icon(icon, sign.middle(), 17.0, ui.theme.kinds[kind]);
        head.take_left(4.0);
    }

    fn card_note(&self, ui: &mut Ui, rows: &mut Rect, text: &str) {
        let mut row = rows.take_top(22.0);
        let sign = row.take_left(18.0);
        let bar = Rect::new(sign.left + 5.0, sign.top + 3.0, 3.0, 16.0);
        ui.paint.fill_round(bar, 1.5, MARK);
        ui.short_label(text, row, ui.theme.soft);
        if ui.is_over(row) && width(text) > row.width() {
            ui.memory.hint = Some((row, text.to_owned()));
        }
    }

    /// The title of a section among others, and a remark on it. Without its form, the values
    /// of conditions are a part of it.
    fn card_title(&self, part: &Part, is_open: bool) -> (String, String) {
        let Some(topic) = self.topic_of(part) else {
            return (part.name(), String::new());
        };
        if topic.place.is_none() {
            return match topic.has_name() {
                true => (part.path[1..].join("."), topic.title.to_owned()),
                false => (topic.title.to_owned(), String::new()),
            };
        }
        let texts = part.items.iter().filter_map(|item| {
            let label = topic.setting(&item.key)?.label;
            Some(match item.value.as_str() {
                value if !is_open && !value.is_empty() => format!("{label}: {value}"),
                _ => label.to_owned(),
            })
        });
        let texts: Vec<String> = texts.collect();
        let physics = self.physics_title(&part.path[..part.path.len() - 1]);
        match texts.is_empty() {
            true => (physics, String::new()),
            false => (texts.join("; "), physics),
        }
    }

    /// The names of the domains or boundaries to which a material or condition applies.
    pub(crate) fn places_of(&self, part: &Part, place: Place) -> Vec<String> {
        let key = key_of(place);
        if let Some(item) = part.items.iter().find(|item| item.key == key) {
            let mut names = split_list(&item.value);
            names.retain(|name| !name.is_empty());
            return names;
        }
        // Some sections stand for the place with their name.
        let setting = self.topic_of(part).and_then(|topic| topic.setting(key));
        if setting.is_some_and(|setting| setting.default == OWN_NAME) {
            let own = part.path.last();
            let own = own.filter(|name| {
                !has_places(part)
                    && self.visible_mesh().is_some_and(|mesh| match place {
                        Place::Domain => mesh.domains.contains(name),
                        Place::Boundary => mesh.boundaries.contains(name),
                    })
            });
            return own.cloned().into_iter().collect();
        }
        match self.place_of(part) {
            Some(own) if own == place => part.path.last().cloned().into_iter().collect(),
            Some(_) => Vec::new(),
            // Without a list, it applies to all domains.
            None if place == Place::Domain => self.visible_mesh().map_or(Vec::new(), |mesh| {
                let names = mesh.domains.iter().filter(|name| !name.is_empty());
                names.cloned().collect()
            }),
            None => Vec::new(),
        }
    }

    /// Takes places away from a section that also applies elsewhere.
    fn withdraw(&mut self, part: &Part, place: Place, picked: &[String]) {
        let mut names = self.places_of(part, place);
        names.retain(|name| !picked.contains(name));
        let mut draft = self.draft();
        self.set_places(&mut draft, part, place, &names);
        self.accept_draft(draft);
    }

    /// Gives places a copy of a section, so that changes no longer count elsewhere.
    fn separate(&mut self, part: &Part, place: Place, picked: &[String]) {
        let names = self.places_of(part, place);
        let (own, others): (Vec<String>, Vec<String>) =
            names.into_iter().partition(|name| picked.contains(name));
        let mut draft = self.draft();
        self.set_places(&mut draft, part, place, &others);
        let family = part.path[..part.path.len() - 1].join(".");
        let new = match self.place_of(part) {
            Some(_) => self.condition_name(&draft, &family, &own),
            None => draft.free_section(&format!("{}_", part.name())),
        };
        draft.add_section(&new);
        for item in part.items.iter().filter(|item| item.key != key_of(place)) {
            draft.set(&new, &item.key, Some(&item.value));
        }
        self.list_places(&mut draft, &new, place, &own);
        self.accept_draft(draft);
        self.unfolded.insert(new, true);
    }

    /// The name of a new condition: that of its only place if it is free.
    pub(crate) fn condition_name(&self, draft: &Draft, family: &str, names: &[String]) -> String {
        if let [name] = names
            && !name.contains('.')
            && draft.part(&format!("{family}.{name}")).is_none()
        {
            return format!("{family}.{name}");
        }
        draft.free_section(&format!("{family}.group"))
    }

    /// Writes down to what a new section applies, unless its name says so.
    pub(crate) fn list_places(
        &self,
        draft: &mut Draft,
        section: &str,
        place: Place,
        names: &[String],
    ) {
        let has_both = |name: &String| {
            let mesh = self.mesh.as_ref();
            mesh.is_some_and(|mesh| mesh.boundaries.contains(name) && mesh.domains.contains(name))
        };
        let is_condition = !section.starts_with("material.");
        let is_named = match names {
            [name] => {
                is_condition
                    && section.ends_with(&format!(".{name}"))
                    && !(place == Place::Domain && has_both(name))
            }
            _ => false,
        };
        if !is_named {
            draft.set(section, key_of(place), Some(&names.join(", ")));
        }
    }

    /// Opens a list of materials for some domains.
    fn offer_materials(&mut self, names: Vec<String>, at: [f64; 2]) {
        let parts = self.parts();
        let own = parts.iter().filter(|part| is_material(part));
        let own = own.map(|part| Row {
            icon: Some((Icon::Layers, 1)),
            target: Some(Target::Section(part.name())),
            ..Row::titled(&format!("{OWN}{}", part.path[1]), &part.path[1], "In Model")
        });
        let mut rows: Vec<Row> = own.collect();
        rows.push(Row::titled("", "Blank Material", "User-defined"));
        rows.extend(library());
        self.popup = Some(Popup::menu(rows, at, move |model, choice| {
            model.give_material(choice, &names);
        }));
    }

    /// Gives domains a material of the model or a new one instead of those that they have.
    pub(crate) fn give_material(&mut self, choice: &str, names: &[String]) {
        let mut draft = self.draft();
        let section = match choice.strip_prefix(OWN) {
            Some(name) => format!("material.{name}"),
            None => Self::new_material(&mut draft, choice),
        };
        for part in self.parts().iter().filter(|part| is_material(part)) {
            let mut known = self.places_of(part, Place::Domain);
            if part.name() == section {
                let new = names.iter().filter(|name| !known.contains(name));
                let new: Vec<String> = new.cloned().collect();
                if !new.is_empty() {
                    known.extend(new);
                    draft.set(&section, "domains", Some(&known.join(", ")));
                }
            } else if known.iter().any(|name| names.contains(name)) {
                known.retain(|name| !names.contains(name));
                draft.set(&part.name(), "domains", Some(&known.join(", ")));
            }
        }
        if !choice.starts_with(OWN) {
            draft.set(&section, "domains", Some(&names.join(", ")));
        }
        self.accept_draft(draft);
        self.unfolded.insert(section, true);
    }

    /// Goes on with a section that was changed: in the panel of the picked places, or alone.
    pub(crate) fn follow(&mut self, section: String) {
        match self.picked().is_empty() || self.page() == Page::Study {
            true => self.select(section),
            false => {
                self.unfolded.insert(section, true);
            }
        }
    }
}

fn is_material(part: &Part) -> bool {
    part.path.len() == 2 && part.path[0] == "material"
}
