//! Which domains and boundaries sections refer to, for the picture and for the list.

use crate::app::{Model, Page, Tab};
use weakform_render::Scene;

use crate::catalog::{Form, Input, Place, RESULTS, Table};
use crate::change::{replace_word, split_accuracy, split_list};
use crate::controls::Ui;
use crate::couplings::key;
use crate::evaluations::evaluation;
use crate::forms::key_of;
use crate::outline::{Item, Part};
use crate::worker::MeshView;

/// A domain or boundary that was clicked, by its name.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Picked {
    pub place: Place,
    pub name: String,
}

/// What an entry of a list stands for.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Target {
    Place(Place, String),
    Section(String),
    /// A derived value.
    Value(String),
}

/// Domains and boundaries by their numbers in the mesh.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct References {
    pub domains: Vec<usize>,
    pub boundaries: Vec<u32>,
}

/// The default of a list of places that is the one with the name of the section.
pub(crate) const OWN_NAME: &str = "Same as name";

/// Whether a section lists its places.
pub(crate) fn has_places(part: &Part) -> bool {
    let mut keys = part.items.iter().map(|item| item.key.as_str());
    keys.any(|key| matches!(key, "domains" | "boundaries"))
}

impl References {
    fn add(&mut self, mesh: &MeshView, place: Place, is_meant: impl Fn(&str) -> bool) {
        let known = match place {
            Place::Domain => &mesh.domains,
            Place::Boundary => &mesh.boundaries,
        };
        for (index, _) in known.iter().enumerate().filter(|(_, name)| is_meant(name)) {
            match place {
                Place::Domain => self.domains.push(index),
                Place::Boundary => self.boundaries.push(index as u32),
            }
        }
    }

    fn add_name(&mut self, mesh: &MeshView, place: Place, name: &str) {
        self.add(mesh, place, |known| known == name);
    }

    fn sorted(mut self) -> Self {
        self.domains.sort_unstable();
        self.domains.dedup();
        self.boundaries.sort_unstable();
        self.boundaries.dedup();
        self
    }

    pub fn is_empty(&self) -> bool {
        self.domains.is_empty() && self.boundaries.is_empty()
    }

    /// Whether all others are among them.
    pub fn contains(&self, other: &References) -> bool {
        other.domains.iter().all(|i| self.domains.contains(i))
            && other.boundaries.iter().all(|i| self.boundaries.contains(i))
    }

    /// The same with the numbers that places have in a picture, which may be one of another
    /// mesh.
    pub fn within(&self, mesh: &MeshView, scene: &Scene) -> References {
        let find = |known: &[String], name: Option<&String>| {
            known.iter().position(|other| Some(other) == name)
        };
        let domains = self.domains.iter().map(|&i| mesh.domains.get(i));
        let domains = domains.filter_map(|name| find(&scene.part_names, name));
        let boundaries = self.boundaries.iter();
        let boundaries = boundaries.map(|&i| mesh.boundaries.get(i as usize));
        let boundaries = boundaries.filter_map(|name| find(&scene.tag_names, name));
        References {
            domains: domains.collect(),
            boundaries: boundaries.map(|index| index as u32).collect(),
        }
    }

    pub fn meets(&self, other: &References) -> bool {
        if !self.domains.is_empty() && !other.domains.is_empty() {
            // Neighbors only share the boundary between them.
            return self.domains.iter().any(|i| other.domains.contains(i));
        }
        self.boundaries.iter().any(|i| other.boundaries.contains(i))
    }
}

impl Model {
    /// The domains and boundaries that a section is about.
    pub fn references(&self, part: &Part) -> References {
        let mut found = References::default();
        let (Some(mesh), Some(topic)) = (self.visible_mesh(), self.topic_of(part)) else {
            return found;
        };
        if let Some(mut made) = self.made_by(mesh, part) {
            // A domain stands for its faces.
            if !made.domains.is_empty() {
                made.boundaries.clear();
            }
            return made;
        }
        if part.path[0] == "optimization" {
            // Its tables are on the form of the whole.
            return match part.path.len() {
                1 => self.places_of_optimization(),
                _ => found,
            };
        }
        // Rows with the names of domains or boundaries
        if matches!(
            topic.form,
            Form::Table(Table::Blocks | Table::Points | Table::Groups | Table::Sizes)
        ) {
            for item in &part.items {
                if topic.path != ["drawing", "boundaries"] {
                    found.add_name(mesh, Place::Domain, &item.key);
                }
                if topic.path != ["drawing", "domains"] {
                    found.add_name(mesh, Place::Boundary, &item.key);
                }
            }
            return found.sorted();
        }
        if topic.form == Form::Table(Table::Results) {
            return self.places_of_values(&part.items);
        }
        let list = |key: &str| {
            let item = part.items.iter().find(|item| item.key == key);
            item.filter(|item| !item.value.is_empty())
                .map(|item| split_list(&item.value))
        };
        let mut has_all_domains = false;
        let mut has_place = false;
        if let Some(place) = self.place_of(part) {
            has_place = true;
            // Without a list, conditions have the name of their place.
            let own = || part.path.last().cloned().into_iter().collect();
            for name in list(key_of(place)).unwrap_or_else(own) {
                found.add_name(mesh, place, &name);
            }
        }
        let has_list = has_places(part);
        for setting in &topic.settings {
            if setting.input == Input::Goal
                && let Some(item) = part.items.iter().find(|item| item.key == setting.key)
            {
                let mut goal = item.clone();
                goal.value = split_accuracy(&item.value).0.to_owned();
                return self.places_of_values(&[goal]);
            }
            if setting.input == Input::Outcomes {
                return self.places_of_named_values(&list(setting.key).unwrap_or_default());
            }
            let place = match setting.input {
                Input::Domains => Place::Domain,
                // Curves have the names of their layers in the drawing.
                Input::Boundaries | Input::Layers => Place::Boundary,
                _ => continue,
            };
            let Some(names) = list(setting.key) else {
                // An empty list means none.
                let is_absent = part.items.iter().all(|item| item.key != setting.key);
                has_all_domains |= is_absent && place == Place::Domain && setting.default == "all";
                if setting.default == OWN_NAME && !has_list {
                    found.add_name(mesh, place, part.path.last().map_or("", String::as_str));
                }
                continue;
            };
            has_place |= setting.key == key_of(place);
            for name in names {
                found.add_name(mesh, place, &name);
            }
        }
        // A picture of everything is about nothing in particular.
        if has_all_domains && !has_place && topic.group != RESULTS {
            found.add(mesh, Place::Domain, |_| true);
        }
        found.sorted()
    }

    /// All domains and boundaries that a section needs or creates, which may be more than what
    /// stands out for it.
    fn uses(&self, mesh: &MeshView, part: &Part) -> References {
        let made = self.made_by(mesh, part);
        let mut found = made.unwrap_or_else(|| self.references(part));
        let Some(topic) = self.topic_of(part) else {
            return found;
        };
        let mut add = |names: &str| {
            for name in split_list(names) {
                found.add_name(mesh, Place::Domain, &name);
                found.add_name(mesh, Place::Boundary, &name);
            }
        };
        for item in &part.items {
            match topic.form {
                Form::Table(Table::Sketch) => add(&item.key),
                Form::Table(Table::Groups) => {
                    let (boundaries, domains) =
                        item.value.split_once(" of ").unwrap_or((&item.value, ""));
                    add(boundaries);
                    add(domains);
                }
                _ => {
                    let mut settings = topic.settings.iter();
                    let is_kept = |input: &Input| *input == Input::Surfaces;
                    if settings.any(|setting| setting.key == item.key && is_kept(&setting.input)) {
                        add(&item.value);
                    }
                }
            }
        }
        found.sorted()
    }

    /// The domains and boundaries that are written down for some derived values.
    pub(crate) fn places_of_values(&self, items: &[Item]) -> References {
        let mut found = References::default();
        for item in items {
            let (kind, names, formula) = evaluation(&item.value);
            let own = if kind.is_empty() {
                let mut above = self.values();
                let end = above.iter().position(|other| other.line == item.line);
                above.truncate(end.unwrap_or(above.len()));
                above.retain(|other| replace_word(&formula, &other.key, "") != formula);
                self.places_of_values(&above)
            } else {
                let mut own = self.named(None, &names);
                // Next to a boundary, a domain only says from which side it is seen.
                if !own.boundaries.is_empty() {
                    own.domains.clear();
                }
                own
            };
            found.domains.extend(own.domains);
            found.boundaries.extend(own.boundaries);
        }
        found.sorted()
    }

    fn places_of_named_values(&self, names: &[String]) -> References {
        let mut values = self.values();
        values.retain(|item| names.contains(&item.key));
        self.places_of_values(&values)
    }

    /// The places of what an optimization improves and of what it has to meet.
    fn places_of_optimization(&self) -> References {
        let mut used = Vec::new();
        let mut names = Vec::new();
        for part in self.parts() {
            match part.name().as_str() {
                "optimization" => used.extend(part.items),
                "optimization.limits" | "optimization.targets" => {
                    names.extend(part.items.into_iter().map(|item| item.key));
                }
                _ => {}
            }
        }
        used.retain(|item| matches!(item.key.as_str(), "minimize" | "maximize"));
        used.extend(
            self.values()
                .into_iter()
                .filter(|item| names.contains(&item.key)),
        );
        self.places_of_values(&used)
    }

    /// The derived values of the model.
    pub(crate) fn values(&self) -> Vec<Item> {
        let mut parts = self.parts().into_iter();
        let part = parts.find(|part| part.name() == "results");
        part.map(|part| part.items).unwrap_or_default()
    }

    /// What an entry of a list stands for in the picture.
    pub(crate) fn places_of_target(&self, target: Target) -> References {
        match target {
            Target::Place(place, name) => self.named(Some(place), &[name]),
            Target::Value(name) => self.places_of_named_values(&[name]),
            Target::Section(name) => {
                let parts = self.parts();
                let part = parts.iter().find(|part| part.name() == name);
                part.map(|part| self.references(part)).unwrap_or_default()
            }
        }
    }

    /// Lets something stand out as long as the pointer is on what stands for it.
    pub(crate) fn point_at(&mut self, ui: &Ui, places: References) {
        if !ui.input.is_down.contains(&true) && !places.is_empty() {
            self.preview = Some(places);
        }
    }

    /// The domains and boundaries that a section of the geometry creates, or nothing for
    /// other sections.
    fn made_by(&self, mesh: &MeshView, part: &Part) -> Option<References> {
        let mut made = References::default();
        match (part.path[0].as_str(), part.path.get(1)) {
            ("shape", Some(name)) => self.shape_places(mesh, name, &mut made, 0),
            ("layer", Some(name)) => {
                let front = format!("{name}_");
                made.add(mesh, Place::Boundary, |other| other.starts_with(&front));
                let list = |part: &Part, key: &str| {
                    let item = part.items.iter().find(|item| item.key == key);
                    item.map(|item| split_list(&item.value))
                };
                // Without own names, its domains are called as in the sketch.
                if let Some(names) = list(part, "names").or_else(|| list(part, "domains")) {
                    made.add(mesh, Place::Domain, |other| {
                        names.iter().any(|name| name == other)
                    });
                } else {
                    let layers = self.parts().into_iter();
                    let layers = layers.filter(|part| part.path[0] == "layer");
                    let others: Vec<String> = layers
                        .filter_map(|part| list(&part, "names"))
                        .flatten()
                        .collect();
                    made.add(mesh, Place::Domain, |other| {
                        others.iter().all(|name| name != other)
                    });
                }
            }
            _ => return None,
        }
        Some(made.sorted())
    }

    /// The domain of a shape, or the faces that it lends to others.
    fn shape_places(&self, mesh: &MeshView, name: &str, found: &mut References, depth: usize) {
        /// Shapes that contain each other are a mistake.
        const DEEPEST: usize = 20;
        let front = format!("{name}_");
        let parts = self.parts();
        let mut shapes = parts
            .iter()
            .filter(|part| part.path[0] == "shape" && part.path.len() == 2);
        // Other shapes may have a longer name with the same beginning.
        let others: Vec<&String> = shapes
            .clone()
            .map(|part| &part.path[1])
            .filter(|other| other.starts_with(&front))
            .collect();
        let belongs = |name: &str, shape: &str| {
            let rest = name.strip_prefix(shape);
            rest.is_some_and(|rest| rest.is_empty() || rest.starts_with('_'))
        };
        let is_own =
            |known: &str| belongs(known, name) && !others.iter().any(|other| belongs(known, other));
        let mut own = References::default();
        // The solids in a file have the name of the shape in front.
        own.add(mesh, Place::Domain, is_own);
        // Contacts have the names of both sides.
        own.add(mesh, Place::Boundary, |other| other.split('/').any(is_own));
        let is_missing = own.is_empty();
        found.domains.extend(own.domains);
        found.boundaries.extend(own.boundaries);
        if !is_missing || depth == DEEPEST {
            return;
        }
        let Some(part) = shapes.find(|part| part.path[1] == name) else {
            return;
        };
        let combined = ["union", "difference", "intersection"];
        for item in &part.items {
            if combined.contains(&item.key.as_str()) {
                for operand in split_list(&item.value) {
                    self.shape_places(mesh, &operand, found, depth + 1);
                }
            }
        }
    }

    /// What stands out in the picture: what was clicked, or what the selected section is
    /// about.
    pub fn marked(&self) -> References {
        let picked = self.picked();
        if let Some(Picked { place, .. }) = picked.first() {
            let names: Vec<String> = picked.iter().map(|picked| picked.name.clone()).collect();
            return self.named(Some(*place), &names);
        }
        let parts = self.parts();
        let selected = self.selected_section.as_ref();
        if let Some(coupling) = selected.and_then(|name| self.coupling(name)) {
            return self.places_of_coupling(coupling);
        }
        let part = parts.iter().find(|part| Some(&part.name()) == selected);
        // Nothing disturbs the look at a solution before something in it is asked for.
        let is_own = || selected.and_then(|name| self.tab_of(name)) == Some(self.tab);
        if self.tab.is_result() && (self.page() != Page::Results || is_own()) {
            return References::default();
        }
        part.map(|part| self.references(part)).unwrap_or_default()
    }

    /// Domains or boundaries with some names, or both.
    pub fn named(&self, place: Option<Place>, names: &[String]) -> References {
        let mut found = References::default();
        let Some(mesh) = self.visible_mesh() else {
            return found;
        };
        for name in names {
            for kind in [Place::Domain, Place::Boundary] {
                if place.is_none_or(|place| place == kind) {
                    found.add_name(mesh, kind, name);
                }
            }
        }
        found.sorted()
    }

    /// What was clicked, as long as the mesh has something with its name.
    pub fn picked(&self) -> Vec<Picked> {
        let Some(mesh) = self.visible_mesh() else {
            return Vec::new();
        };
        let is_known = |picked: &&Picked| match picked.place {
            Place::Domain => mesh.domains.contains(&picked.name),
            Place::Boundary => mesh.boundaries.contains(&picked.name),
        };
        self.picked.iter().filter(is_known).cloned().collect()
    }

    /// What is selected in the picture, in the sketch or in the geometry.
    fn chosen(&self, mesh: &MeshView, parts: &[Part]) -> References {
        let mut chosen = References::default();
        if let Some(name) = self.sketcher.selected.as_ref()
            && self.tab == Tab::Sketch
        {
            chosen.add_name(mesh, Place::Domain, name);
            chosen.add_name(mesh, Place::Boundary, name);
            return chosen;
        }
        if !self.picked().is_empty() {
            return self.marked();
        }
        let selected = self.selected_section.as_ref();
        let part = parts.iter().find(|part| Some(&part.name()) == selected);
        let is_geometry = |part: &&Part| {
            let topic = self.topic_of(part);
            topic.is_some_and(|topic| topic.group == "geometry")
        };
        let Some(part) = part.filter(is_geometry) else {
            return chosen;
        };
        let made = self.made_by(mesh, part);
        made.unwrap_or_else(|| self.references(part))
    }

    /// The sections and the derived values that refer to what is selected in the picture or in
    /// the geometry.
    pub fn referring(&self, parts: &[Part]) -> (Vec<String>, Vec<String>) {
        let Some(mesh) = self.visible_mesh() else {
            return Default::default();
        };
        let chosen = self.chosen(mesh, parts);
        if chosen.is_empty() {
            return Default::default();
        }
        let refers = |part: &&Part| self.uses(mesh, part).meets(&chosen);
        let selected = self.selected_section.as_ref();
        let others = parts
            .iter()
            .filter(|part| Some(&part.name()) != selected || !self.page().is_setup());
        let mut sections: Vec<String> = others.filter(refers).map(Part::name).collect();
        for coupling in self.couplings() {
            if self.is_coupled_at(coupling, &chosen) {
                sections.push(key(coupling));
            }
        }
        let values = self.values().into_iter().filter(|item| {
            let places = self.places_of_values(std::slice::from_ref(item));
            places.meets(&chosen)
        });
        (sections, values.map(|item| item.key).collect())
    }

    /// The sections of a page that refer to what is selected. Derived values are not among
    /// them, as each one counts.
    pub(crate) fn referring_sections<'a>(&self, parts: &'a [Part], page: Page) -> Vec<&'a Part> {
        let is_there = |part: &&Part| {
            let name = part.name();
            name != "results" && self.referring.contains(&name) && self.page_of(part) == page
        };
        parts.iter().filter(is_there).collect()
    }

    /// How much on a page refers to what is selected.
    pub(crate) fn referring_count(&self, page: Page) -> usize {
        let values = match page {
            Page::Results => self.referring_values.len(),
            Page::Physics => {
                let keys = self.couplings().iter().map(key);
                keys.filter(|key| self.referring.contains(key)).count()
            }
            _ => 0,
        };
        self.referring_sections(&self.parts(), page).len() + values
    }

    /// Picks the places of the selected section, so that they are known on other pages.
    pub(crate) fn pick_chosen(&mut self) {
        let Some(mesh) = self.visible_mesh() else {
            return;
        };
        if !self.picked().is_empty() {
            return;
        }
        let chosen = self.chosen(mesh, &self.parts());
        let domains = chosen
            .domains
            .iter()
            .map(|&i| (Place::Domain, &mesh.domains[i]));
        let boundaries = chosen.boundaries.iter();
        let boundaries = boundaries.map(|&i| (Place::Boundary, &mesh.boundaries[i as usize]));
        // Only places of one kind can be picked together.
        let count = match chosen.domains.len() {
            0 => usize::MAX,
            count => count,
        };
        let picked = domains.chain(boundaries).take(count);
        let picked = picked.map(|(place, name)| Picked {
            place,
            name: name.clone(),
        });
        self.picked = picked.collect();
    }
}
