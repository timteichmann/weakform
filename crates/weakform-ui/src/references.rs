//! Which domains and boundaries sections refer to, for the picture and for the list.

use crate::app::{Model, Page, Tab};
use crate::catalog::{Form, Input, Place, Table};
use crate::change::split_list;
use crate::forms::key_of;
use crate::outline::Part;
use crate::worker::MeshView;

/// A domain or boundary that was clicked, by its name.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Picked {
    pub place: Place,
    pub name: String,
}

/// Domains and boundaries by their numbers in the mesh.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct References {
    pub domains: Vec<usize>,
    pub boundaries: Vec<u32>,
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

    fn meets(&self, other: &References) -> bool {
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
        for setting in &topic.settings {
            let place = match setting.input {
                Input::Domains => Place::Domain,
                Input::Boundaries => Place::Boundary,
                _ => continue,
            };
            let Some(names) = list(setting.key) else {
                // An empty list means none.
                let is_absent = part.items.iter().all(|item| item.key != setting.key);
                has_all_domains |= is_absent && place == Place::Domain && setting.default == "all";
                continue;
            };
            has_place |= setting.key == key_of(place);
            for name in names {
                found.add_name(mesh, place, &name);
            }
        }
        if has_all_domains && !has_place {
            found.add(mesh, Place::Domain, |_| true);
        }
        found.sorted()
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
                let names = part.items.iter().find(|item| item.key == "names");
                for name in names
                    .map(|item| split_list(&item.value))
                    .unwrap_or_default()
                {
                    made.add_name(mesh, Place::Domain, &name);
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
        let part = parts.iter().find(|part| Some(&part.name()) == selected);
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

    /// The sections that refer to what is selected in the picture or in the geometry.
    pub fn referring(&self, parts: &[Part]) -> Vec<String> {
        let Some(mesh) = self.visible_mesh() else {
            return Vec::new();
        };
        let chosen = self.chosen(mesh, parts);
        if chosen.is_empty() {
            return Vec::new();
        }
        let refers = |part: &&Part| {
            let made = self.made_by(mesh, part);
            made.unwrap_or_else(|| self.references(part)).meets(&chosen)
        };
        let selected = self.selected_section.as_ref();
        let others = parts
            .iter()
            .filter(|part| Some(&part.name()) != selected && self.page_of(part) == Page::Model);
        others.filter(refers).map(Part::name).collect()
    }
}
