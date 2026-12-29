//! The list of domains and boundaries next to the mesh, and what choosing one of them does.

use weakform_render::MARK;

use crate::app::{Model, Page, Tab};
use crate::catalog::Place;
use crate::controls::{CORNER, Entry, Pointer, Ui, id, width};
use crate::icons::Icon;
use crate::list::ROW;
use crate::paint::Rect;
use crate::references::{Picked, References};
use crate::view::style;

/// What the list remembers.
#[derive(Default)]
pub struct Places {
    pub is_hidden: bool,
    filter: String,
    /// Whether domains and boundaries are left out.
    is_folded: [bool; 2],
    /// Only boundaries of this domain are listed.
    pub owner: Option<String>,
    /// What is below the pointer in the list and in the picture.
    pub pointed: Option<Picked>,
    pub seen: Option<Picked>,
    /// Whether what was picked has to become visible.
    is_moved: bool,
}

/// A row of the list with its top.
enum Line {
    Head(Place, usize),
    Item(Picked, usize),
}

/// The width that a picture keeps next to the list.
const PICTURE: f64 = 320.0;
/// Longer lists can be filtered.
const SHORT: usize = 10;

impl Model {
    /// Takes the list from the right of an area. `marked` stands out in it.
    pub(crate) fn place_list(&mut self, ui: &mut Ui, view: &mut Rect, marked: &References) {
        const MARGIN: f64 = 8.0;
        self.places.pointed = None;
        let Some(mesh) = self.visible_mesh() else {
            return;
        };
        if self.places.is_hidden {
            return;
        }
        let owner = self.places.owner.clone();
        let owner = owner.filter(|name| mesh.domains.contains(name));
        let filter = self.places.filter.trim().to_lowercase();
        let boundaries = (0..mesh.boundaries.len()).filter(|&i| mesh.has_boundary(i, None));
        let has_filter = mesh.domains.len() + boundaries.count() > SHORT;
        let is_found =
            |name: &str| !has_filter || filter.is_empty() || name.to_lowercase().contains(&filter);
        let mut lines = Vec::new();
        for place in [Place::Domain, Place::Boundary] {
            let names = match place {
                Place::Domain => &mesh.domains,
                Place::Boundary => &mesh.boundaries,
            };
            let is_listed = |index: usize| match place {
                Place::Domain => true,
                Place::Boundary => mesh.has_boundary(index, owner.as_deref()),
            };
            let found = names.iter().enumerate();
            let found = found.filter(|(index, name)| is_listed(*index) && is_found(name));
            let items = found.map(|(index, name)| {
                let name = name.clone();
                Line::Item(Picked { place, name }, index)
            });
            let items: Vec<Line> = items.collect();
            lines.push(Line::Head(place, items.len()));
            if !self.places.is_folded[place as usize] {
                lines.extend(items);
            }
        }
        let names = mesh.domains.iter().chain(&mesh.boundaries);
        let widest = names.map(|name| width(name)).fold(0.0, f64::max);
        let size = (widest + 66.0).clamp(180.0, 240.0);
        if view.width() < size + PICTURE {
            return;
        }
        let mut area = view.take_right(size);
        area.top += MARGIN;
        area.bottom -= MARGIN;
        if has_filter {
            self.place_filter(ui, area.take_top(34.0));
        }
        // Choosing places for a field goes on.
        let focus = ui.memory.focus;
        let clip = ui.paint.set_clip(area);
        let control = id("places");
        if std::mem::take(&mut self.places.is_moved) {
            let is_picked = |line: &Line| match line {
                Line::Item(item, _) => Some(item) == self.picked.last(),
                Line::Head(..) => false,
            };
            if let Some(index) = lines.iter().position(is_picked) {
                let top = index as f64 * ROW;
                ui.show(control, area, [top, top + ROW]);
            }
        }
        let offset = ui.scroll(control, area, lines.len() as f64 * ROW);
        let mut chosen = None;
        for (index, line) in lines.into_iter().enumerate() {
            let top = area.top + index as f64 * ROW - offset;
            let row = Rect::new(area.left, top, area.width() - 10.0, ROW);
            if row.bottom < area.top || row.top > area.bottom {
                continue;
            }
            match line {
                Line::Head(place, count) => self.place_head(ui, row, place, count, &owner),
                Line::Item(item, index) => {
                    let is_marked = match item.place {
                        Place::Domain => marked.domains.contains(&index),
                        Place::Boundary => marked.boundaries.contains(&(index as u32)),
                    };
                    if self.place_row(ui, row, (&item, index), is_marked) {
                        chosen = Some(item);
                    }
                }
            }
        }
        ui.paint.set_clip(clip);
        ui.keep_choosing(focus);
        if let Some(item) = chosen {
            // Another click takes it back.
            let is_only = self.picked.len() == 1 && self.picked[0] == item;
            let is_known = is_only && ui.wanted_place().is_none() && !is_adding(ui);
            self.pick(ui, (!is_known).then_some(item));
        }
    }

    fn place_filter(&mut self, ui: &mut Ui, mut area: Rect) {
        let control = id("place filter");
        area.right -= 10.0;
        area.bottom -= 6.0;
        let entry = Entry {
            value: &self.places.filter,
            placeholder: "Filter",
            ..Entry::default()
        };
        let was_editing = ui.is_editing(control);
        let new = ui.filter_field(control, area, entry);
        if let Some(text) = new {
            self.places.filter = text;
        }
        // The keys Enter and Escape lead back to the field for which places are chosen.
        if was_editing && ui.memory.focus.is_none() && !ui.input.pressed[0] {
            ui.return_to_choice();
        }
    }

    /// The title of the domains or boundaries.
    fn place_head(
        &mut self,
        ui: &mut Ui,
        mut row: Rect,
        place: Place,
        count: usize,
        owner: &Option<String>,
    ) {
        let theme = ui.theme;
        let title = match (place, owner) {
            (Place::Domain, _) => "Domains".to_owned(),
            (Place::Boundary, None) => "Boundaries".to_owned(),
            (Place::Boundary, Some(name)) if name.is_empty() => "Boundaries: Unnamed".to_owned(),
            (Place::Boundary, Some(name)) => format!("Boundaries: {name}"),
        };
        if place == Place::Boundary && owner.is_some() {
            let button = row.take_right(ROW).inset(3.0);
            let hint = "Show All Boundaries";
            if ui.tool_button(id("all boundaries"), button, Icon::Cross, hint, true) {
                self.places.owner = None;
            }
        }
        let has_hidden = self.can_hide() && !self.display.cutaway.hidden.is_empty();
        if place == Place::Domain && has_hidden {
            let button = row.take_right(ROW).inset(3.0);
            if ui.tool_button(
                id("all domains"),
                button,
                Icon::Eye,
                "Show All Domains",
                true,
            ) {
                self.display.cutaway.hidden.clear();
                self.complaint = None;
            }
        }
        let is_folded = &mut self.places.is_folded[place as usize];
        let response = ui.touch(id(("fold", place as usize)), row);
        if response.is_clicked {
            *is_folded = !*is_folded;
        }
        if response.is_hovered {
            ui.memory.pointer = Pointer::Hand;
        }
        let icon = if *is_folded { Icon::Right } else { Icon::Down };
        let sign = row.take_left(20.0);
        ui.paint.icon(icon, sign.middle(), 15.0, theme.soft);
        // Names of domains need the room.
        if place == Place::Domain || owner.is_none() {
            let number = count.to_string();
            let end = row.take_right(width(&number) + 8.0);
            ui.short_label(&number, end, theme.faint);
        }
        ui.title(&title, row, theme.soft);
    }

    /// The row of a domain or boundary. Returns whether it was clicked.
    fn place_row(
        &mut self,
        ui: &mut Ui,
        mut row: Rect,
        (item, index): (&Picked, usize),
        is_marked: bool,
    ) -> bool {
        let theme = ui.theme;
        let wanted = ui.wanted_place();
        let is_wanted = wanted.is_some_and(|place| place.is_none_or(|place| place == item.place));
        let can_choose = is_wanted && !item.name.is_empty();
        // Domains also lead to their boundaries.
        let is_possible = wanted.is_none() || can_choose || item.place == Place::Domain;
        let is_picked = wanted.is_none() && self.picked.contains(item);
        let ground = Rect {
            top: row.top + 1.0,
            bottom: row.bottom - 1.0,
            ..row
        };
        // The buttons take part of the row, below which its ground is drawn first.
        let mut rest = row;
        if item.place == Place::Domain && wanted.is_none() && ui.is_over(row) {
            rest.take_right(if self.is_open() { 48.0 } else { 24.0 });
        }
        let response = ui.touch(id(("place", item.place as usize, index)), rest);
        if is_picked {
            ui.paint.fill_round(ground, CORNER, theme.selected);
        } else if response.is_hovered || is_marked || self.places.seen.as_ref() == Some(item) {
            ui.paint.fill_round(ground, CORNER, theme.hover);
        }
        if is_marked && !can_choose && !is_picked {
            let bar = Rect {
                right: ground.left + 3.0,
                ..ground
            };
            ui.paint.fill_round(bar, 1.5, MARK);
        }
        if response.is_hovered {
            self.places.pointed = Some(item.clone());
            if is_possible {
                ui.memory.pointer = Pointer::Hand;
            }
        }
        if item.place == Place::Domain && wanted.is_none() {
            self.domain_buttons(ui, &mut row, &item.name);
        }
        row.take_left(8.0);
        if can_choose {
            let sign = row.take_left(22.0);
            ui.check_mark(sign, is_marked);
        }
        let sign = row.take_left(22.0);
        let middle = [sign.left + 7.0, sign.middle()[1]];
        match item.place {
            Place::Domain if self.tab != Tab::Mesh => {
                // Colors stand for values.
                ui.paint.icon(Icon::Cube, middle, 15.0, theme.kinds[0]);
            }
            Place::Domain => {
                let color = weakform_render::part_color(index, &style(theme));
                let [x, y] = middle;
                let patch = Rect::new(x - 7.0, y - 7.0, 14.0, 14.0);
                ui.paint.fill_round(patch, 2.0, color);
            }
            Place::Boundary => ui.paint.icon(Icon::Boundary, middle, 15.0, theme.kinds[0]),
        }
        let name = match item.name.as_str() {
            "" => "Unnamed",
            name => name,
        };
        let is_hidden = item.place == Place::Domain && self.is_hidden(&item.name);
        let color = match is_possible && !item.name.is_empty() && !is_hidden {
            true => theme.ink,
            false => theme.faint,
        };
        ui.short_label(name, row, color);
        if response.is_hovered && width(name) > row.width() {
            ui.memory.hint = Some((ground, name.to_owned()));
        }
        response.is_clicked && is_possible
    }

    /// What stands out: the places in a field that is being edited, or what the selection is
    /// about.
    pub(crate) fn standing_out(&self, ui: &Ui) -> References {
        let chosen = ui.chosen_places();
        let place = ui.wanted_place().flatten();
        let found = self.named(place, &chosen);
        match found.is_empty() {
            true => self.marked(),
            false => found,
        }
    }

    /// Handles a click on a domain or boundary, or on nothing.
    pub(crate) fn pick(&mut self, ui: &mut Ui, found: Option<Picked>) {
        if let Some(wanted) = ui.wanted_place() {
            let Some(Picked { place, name }) = found else {
                return;
            };
            if wanted.is_none_or(|wanted| wanted == place) {
                if !name.is_empty() {
                    ui.choose_place(&name);
                }
            } else if place == Place::Domain {
                self.places.owner = Some(name);
            }
            return;
        }
        // Values are asked for where they are visible.
        if self.tab.is_result() {
            self.show_page(Page::Results);
        } else if !self.page().has_places() {
            self.show_page(Page::Physics);
        }
        self.selected_section = None;
        if is_adding(ui) {
            let Some(item) = found else {
                return;
            };
            self.places.is_moved = true;
            // Domains and boundaries have different conditions.
            self.picked.retain(|other| other.place == item.place);
            match self.picked.iter().position(|other| *other == item) {
                Some(index) => {
                    self.picked.remove(index);
                }
                None => self.picked.push(item),
            }
            return;
        }
        self.places.owner = match &found {
            Some(Picked { place, name }) if *place == Place::Domain => Some(name.clone()),
            Some(Picked { name, .. }) => self.places.owner.take().filter(|owner| {
                let mesh = self.visible_mesh();
                mesh.is_some_and(|mesh| mesh.domains_at(name).contains(owner))
            }),
            None => None,
        };
        if found.is_none() && self.tab.is_result() {
            self.selected_section = self.section_of(self.tab);
        }
        self.places.is_moved = found.is_some();
        self.picked = found.into_iter().collect();
    }
}

/// Whether a click adds to what is picked.
pub(crate) fn is_adding(ui: &Ui) -> bool {
    ui.input.modifiers.control || ui.input.modifiers.shift
}
