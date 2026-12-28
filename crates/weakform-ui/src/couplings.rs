//! What physics exchange with each other, and the choice between meshes.

use weakform_model::Coupling;

use crate::app::{Model, Page, Tab};
use crate::catalog::Place;
use crate::controls::{ROW, Style, Ui, id, width};
use crate::forms::{LINE, MARGIN, inner, plain};
use crate::icons::{Icon, section_icon};
use crate::list::Row;
use crate::paint::Rect;
use crate::popup::Popup;
use crate::references::References;

/// Names that stand for couplings among those of sections, which cannot contain this.
const BETWEEN: &str = "][";

/// The section for the mesh of a gas.
const OWN: &str = "mesh.gas";

pub(crate) fn key(coupling: &Coupling) -> String {
    coupling.sections.join(BETWEEN)
}

impl Model {
    pub(crate) fn couplings(&self) -> &[Coupling] {
        self.mesh.as_ref().map_or(&[], |mesh| &mesh.couplings)
    }

    /// The coupling that a name of a selected section stands for.
    pub(crate) fn coupling(&self, name: &str) -> Option<&Coupling> {
        let is_coupling = name.contains(BETWEEN);
        let mut couplings = self.couplings().iter().filter(|_| is_coupling);
        couplings.find(|coupling| key(coupling) == name)
    }

    fn title_of(&self, section: &str) -> String {
        let path: Vec<String> = section.split('.').map(str::to_owned).collect();
        self.physics_title(&path)
    }

    /// The physics, with arrows that show which of them the other one needs.
    fn coupling_title(&self, coupling: &Coupling) -> String {
        let [mut first, mut second] = coupling.sections.each_ref().map(|s| self.title_of(s));
        let sign = match coupling.given.each_ref().map(Vec::is_empty) {
            [false, false] => "↔",
            [true, _] => {
                std::mem::swap(&mut first, &mut second);
                "→"
            }
            _ => "→",
        };
        format!("{first} {sign} {second}")
    }

    pub(crate) fn places_of_coupling(&self, coupling: &Coupling) -> References {
        let mut found = self.named(Some(Place::Domain), &coupling.domains);
        found.boundaries = self
            .named(Some(Place::Boundary), &coupling.boundaries)
            .boundaries;
        found
    }

    /// Whether what is selected is among the places of a coupling.
    pub(crate) fn is_coupled_at(&self, coupling: &Coupling, chosen: &References) -> bool {
        let own = self.places_of_coupling(coupling);
        let has_domain = own.domains.iter().any(|i| chosen.domains.contains(i));
        has_domain || own.boundaries.iter().any(|i| chosen.boundaries.contains(i))
    }

    /// The rows of the couplings that follow from the physics.
    pub(crate) fn coupling_rows(&mut self, ui: &mut Ui, rows: &mut Rect) {
        for coupling in self.couplings().to_vec() {
            self.coupling_row(ui, rows, &coupling, 18.0);
        }
    }

    pub(crate) fn coupling_row(
        &mut self,
        ui: &mut Ui,
        rows: &mut Rect,
        coupling: &Coupling,
        indent: f64,
    ) {
        let theme = ui.theme;
        let mut row = rows.take_top(ROW);
        let name = key(coupling);
        if ui.is_over(row) {
            self.point_at(ui, self.places_of_coupling(coupling));
        }
        let is_selected = self.selected_section.as_ref() == Some(&name);
        // Among what refers to a place, this is no news.
        let is_referring = indent > 0.0 && self.referring.contains(&name);
        Self::row_ground(ui, row, is_selected, is_referring);
        if ui.touch(id(("coupling", &name)), row).is_clicked {
            self.select(name);
        }
        row.take_left(indent);
        let (icon, kind) = section_icon("coupling");
        let at = [row.left + 10.0, row.middle()[1]];
        ui.paint.icon(icon, at, 17.0, theme.kinds[kind]);
        row.take_left(26.0);
        let title = self.coupling_title(coupling);
        ui.short_label(&title, row, theme.ink);
        if ui.is_over(row) && width(&title) > row.width() {
            ui.memory.hint = Some((row, title.clone()));
        }
        row.take_left(width(&title) + 12.0);
        if row.width() >= 30.0 {
            let places = [&coupling.domains[..], &coupling.boundaries].concat();
            ui.short_label(&places.join(", "), row, theme.faint);
        }
    }

    /// What two physics exchange, and where.
    pub(crate) fn coupling_panel(&mut self, ui: &mut Ui, mut area: Rect, coupling: &Coupling) {
        let theme = ui.theme;
        Self::heading(ui, &mut area, section_icon("coupling"), "Coupling");
        area.left += MARGIN;
        area.right -= MARGIN;
        for (index, section) in coupling.sections.iter().enumerate() {
            let mut row = area.take_top(ROW);
            let ground = Rect {
                left: row.left - 6.0,
                right: row.right + 6.0,
                ..row
            };
            if Self::plain_row(ui, id(("coupled", index)), ground, false) {
                self.select(section.clone());
            }
            let (icon, kind) = section_icon(section.split('.').next().unwrap_or(""));
            let at = [row.left + 8.0, row.middle()[1]];
            ui.paint.icon(icon, at, 17.0, theme.kinds[kind]);
            row.take_left(26.0);
            ui.short_label(&self.title_of(section), row, theme.ink);
        }
        let titles = coupling.sections.each_ref().map(|s| self.title_of(s));
        let mut texts = Vec::new();
        for (index, given) in coupling.given.iter().enumerate() {
            if !given.is_empty() {
                let title = format!("{} → {}", titles[index], titles[1 - index]);
                texts.push((title, given.join(", ")));
            }
        }
        for (title, names) in [
            ("Domains", &coupling.domains),
            ("Boundaries", &coupling.boundaries),
        ] {
            if !names.is_empty() {
                texts.push((title.to_owned(), names.join(", ")));
            }
        }
        for (title, text) in texts {
            area.take_top(8.0);
            ui.title(&title, area.take_top(26.0), theme.ink);
            let used = ui.paragraph(&text, area, theme.soft);
            area.take_top(used);
        }
        let contacts = self.contacts_of_gas();
        let is_contact = coupling
            .boundaries
            .iter()
            .any(|name| contacts.contains(name));
        if is_contact && coupling.sections.iter().any(|section| section == "gas") {
            area.take_top(8.0);
            if let Some(at) = Self::add_button(ui, &mut area, ("coupling", "Contact Type")) {
                self.offer_contacts(at);
            }
        }
    }

    /// The boundaries at which a gas exchanges something with solids or liquids, and where
    /// nothing else has been chosen yet.
    pub(crate) fn contacts_of_gas(&self) -> Vec<String> {
        let parts = self.parts();
        let given: Vec<String> = parts
            .iter()
            .filter(|part| part.path[0] == "coupling")
            .flat_map(|part| self.places_of(part, Place::Boundary))
            .collect();
        let is_gas = |coupling: &&Coupling| {
            let sections = &coupling.sections;
            sections.iter().any(|section| section == "gas")
                && sections.iter().all(|section| section != "porous")
        };
        let mut names: Vec<String> = Vec::new();
        for coupling in self.couplings().iter().filter(is_gas) {
            for name in &coupling.boundaries {
                if !names.contains(name) && !given.contains(name) {
                    names.push(name.clone());
                }
            }
        }
        names
    }

    /// Opens a list of contacts that exchange less than everything.
    pub(crate) fn offer_contacts(&mut self, at: [f64; 2]) {
        let names = self.contacts_of_gas();
        let kinds = [
            ("insulated", "Insulated Contact", "Pressure, friction"),
            ("slip", "Frictionless Contact", "Pressure"),
        ];
        let kinds = kinds.map(|(value, title, remark)| Row {
            icon: Some(section_icon("coupling")),
            ..Row::titled(value, title, remark)
        });
        self.popup = Some(Popup::menu(kinds.to_vec(), at, move |model, kind| {
            let kind = kind.to_owned();
            let mut rows = model.place_rows(Place::Boundary);
            rows.retain(|row| names.contains(&row.value));
            model.popup = Some(Popup::menu(rows, at, move |model, name| {
                let mut draft = model.draft();
                let names = [name.to_owned()];
                let section = model.condition_name(&draft, "coupling", &names);
                draft.add_section(&section);
                model.list_places(&mut draft, &section, Place::Boundary, &names);
                draft.set(&section, "contact", Some(&kind));
                model.accept_draft(draft);
                model.select(section);
            }));
        }));
    }

    /// Shows the mesh to which a section belongs.
    pub(crate) fn show_mesh_of(&mut self, section: &str) {
        let is_shared = match section {
            "gas" => false,
            _ if section.starts_with("mesh.gas") => false,
            "mesh" | "mesh.layers" | "mesh.curves" => true,
            _ => return,
        };
        self.show_shared_mesh(is_shared);
    }

    fn show_shared_mesh(&mut self, is_shared: bool) {
        let meshes = [&mut self.mesh, &mut self.refined];
        for mesh in meshes.into_iter().flatten() {
            mesh.show_shared(is_shared);
        }
    }

    /// Buttons for the two meshes of a model in which a gas has its own.
    pub(crate) fn mesh_choice(&mut self, ui: &mut Ui, area: &mut Rect) {
        let Some(mesh) = self.visible_mesh().filter(|mesh| mesh.has_gas_mesh()) else {
            return;
        };
        let selected = usize::from(!mesh.is_shared);
        let mut row = area.take_top(40.0).inset(6.0);
        let names = [("Shared Mesh", 0), ("Gas Mesh", 0)];
        let place = row.take_left(240.0);
        if let Some(index) = ui.choices(id("shown mesh"), place, &names, selected) {
            self.show_shared_mesh(index == 0);
        }
    }

    /// Whether the model gives the gas a mesh of its own.
    pub(crate) fn has_gas_mesh(&self) -> bool {
        self.parts().iter().any(|part| part.name().starts_with(OWN))
    }

    /// Whether the refinement changes the mesh of the gas, or the one that others share.
    pub(crate) fn is_adaptive(&self, is_of_gas: bool) -> bool {
        let parts = self.parts();
        let Some(part) = parts.iter().find(|part| part.name() == "refinement") else {
            return false;
        };
        if !self.has_gas_mesh() {
            return !is_of_gas;
        }
        let value = |key: &str| {
            let item = part.items.iter().find(|item| item.key == key);
            item.map(|item| item.value.as_str())
        };
        match value("meshes") {
            Some("shared") => !is_of_gas,
            Some("gas") => is_of_gas,
            // A mesh without errors that count stays as it is.
            _ => value("physics").is_none_or(|names| {
                let mut names = names.split(',');
                names.any(|name| (name.trim() == "gas") == is_of_gas)
            }),
        }
    }

    /// The mesh that the gas uses, on its form.
    pub(crate) fn gas_mesh_rows(&mut self, ui: &mut Ui, rows: &mut Rect) {
        let has_own = self.has_gas_mesh();
        let place = rows.take_top(LINE);
        let field = self.labelled(ui, place, "Mesh");
        let text = if has_own { "Separate" } else { "Shared" };
        if let Some(at) = ui.drop_down(id("mesh of gas"), inner(field), plain(text)) {
            let options = vec![Row::new("Shared", "All physics"), Row::new("Separate", "")];
            self.popup = Some(Popup::menu(options, at, move |model, choice| {
                let is_separate = choice == "Separate";
                let mut draft = model.draft();
                match is_separate {
                    true => draft.add_section(OWN),
                    false => {
                        for part in draft.parts().iter().rev() {
                            if part.name().starts_with(OWN) {
                                draft.remove_section(&part.name());
                            }
                        }
                    }
                }
                model.accept_draft(draft);
            }));
        }
        let row = rows.take_top(LINE);
        let mut row = self.labelled(ui, row, "");
        let label = if has_own { "Gas Mesh" } else { "Mesh Settings" };
        let place = inner(row.take_left(width(label) + 44.0));
        if ui.sign_button(id("to mesh"), place, Some(Icon::Mesh), label, Style::Normal) {
            let section = if has_own { OWN } else { "mesh" };
            self.show_page(Page::Mesh);
            self.tab = Tab::Mesh;
            self.select(section.to_owned());
        }
    }
}
