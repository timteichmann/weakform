//! A mesh of its own for the gas, with cells at the same place as those of other physics.
//!
//! Other physics only know the mean state of the gas in each of their cells. What the gas
//! needs of them it takes from the cells at the same place, so that both sides exchange the
//! same amounts.

use std::path::Path;

use weakform_fem::{Element, Field, Problem, Region};
use weakform_mesh::{BoundaryId, DomainId, Mesh, Meshes};
use weakform_render::Scene;
use weakform_symbolic::{Expr, Slot, Symbol, sum};

use crate::ModelError;
use crate::document::{Document, Section};
use crate::formula::Names;
use crate::gas::GasFlow;
use crate::geometry::build_mesh;
use crate::setup::Setup;

/// What follows the names of domains and boundaries in the mesh of the gas.
const ENDING: &str = " (gas)";

/// Whether a name belongs to the mesh of the gas, and is not known to users.
pub fn is_repeated(name: &str) -> bool {
    name.ends_with(ENDING)
}

/// The names of domains and boundaries without those of the mesh of the gas.
pub fn known_names(names: &[String]) -> Vec<String> {
    let known = names.iter().filter(|name| !is_repeated(name));
    known.cloned().collect()
}

/// Which domains and boundaries of the gas belong to the same place as others.
#[derive(Clone, Default)]
pub(crate) struct GasMesh {
    /// The domains of other physics, each with that of the gas.
    pairs: Vec<[DomainId; 2]>,
    boundaries: Vec<[BoundaryId; 2]>,
}

impl GasMesh {
    pub fn find(mesh: &Mesh) -> Self {
        let pair = |names: &[String], index: usize| {
            let name = names[index].strip_suffix(ENDING)?;
            Some([names.iter().position(|other| other == name)?, index])
        };
        let (domains, boundaries) = (mesh.domain_names(), mesh.boundary_names());
        let pairs = (0..domains.len()).filter_map(|index| pair(domains, index));
        let sides = (0..boundaries.len()).filter_map(|index| pair(boundaries, index));
        GasMesh {
            pairs: pairs.map(|pair| pair.map(DomainId)).collect(),
            boundaries: sides.map(|pair| pair.map(BoundaryId)).collect(),
        }
    }

    pub fn exists(&self) -> bool {
        !self.pairs.is_empty()
    }

    /// Makes formulas for the known domains valid in the cells of the gas.
    pub fn declare(&self, problem: &mut Problem) {
        for &[original, copy] in &self.pairs {
            problem.add_copy(copy, original);
        }
    }

    /// The domain that other physics know at the place of one.
    pub fn original(&self, domain: DomainId) -> DomainId {
        let pair = self.pairs.iter().find(|[_, own]| *own == domain);
        pair.map_or(domain, |[original, _]| *original)
    }

    /// The domain with the cells of the gas at the place of one.
    pub fn copy(&self, domain: DomainId) -> DomainId {
        let pair = self.pairs.iter().find(|[original, _]| *original == domain);
        pair.map_or(domain, |[_, own]| *own)
    }

    pub fn copies(&self, domains: &[DomainId]) -> Vec<DomainId> {
        domains.iter().map(|&domain| self.copy(domain)).collect()
    }

    /// The boundary with the facets of the gas at the place of one.
    pub fn own_boundary(&self, boundary: BoundaryId) -> BoundaryId {
        let mut pairs = self.boundaries.iter();
        let pair = pairs.find(|[original, _]| *original == boundary);
        pair.map_or(boundary, |[_, own]| *own)
    }

    pub fn original_boundary(&self, boundary: BoundaryId) -> BoundaryId {
        let pair = self.boundaries.iter().find(|[_, own]| *own == boundary);
        pair.map_or(boundary, |[original, _]| *original)
    }
}

/// The section with the settings for the mesh of the gas.
const OWN_MESH: [&str; 2] = ["mesh", "gas"];

/// The first section about a mesh of its own for the gas, if there is one.
pub(crate) fn own_mesh(document: &Document) -> Option<&Section> {
    let is_own = |section: &&Section| section.path.starts_with(&OWN_MESH.map(str::to_owned));
    document.sections.iter().find(is_own)
}

/// Makes the mesh, with additional cells for the gas if it needs others.
pub(crate) fn build_meshes(
    document: &Document,
    names: &Names,
    place: (&Path, &Meshes),
    notes: &mut Vec<String>,
) -> Result<Mesh, ModelError> {
    let Some(section) = own_mesh(document) else {
        return build_mesh(document, names, place, notes);
    };
    let error = |message: &str| ModelError::new(section.line, message);
    let Some(gas) = document.section("gas") else {
        return Err(error("[gas] required"));
    };
    let geometry = document.section("geometry");
    let fixed =
        ["msh", "foam", "surfaces"].map(|key| geometry.and_then(|section| section.peek(key)));
    if fixed.iter().any(Option::is_some) {
        return Err(error("Not compatible with a given mesh or \"surfaces\""));
    }
    if document.section("periodic").is_some() || document.subsections("periodic").count() > 0 {
        return Err(error("Not compatible with [periodic]"));
    }
    // Each mesh has its own settings, and only the physics on it matter for its sizes.
    let is_own = |section: &Section| section.path.starts_with(&OWN_MESH.map(str::to_owned));
    let mut others = document.copy();
    others
        .sections
        .retain(|section| !is_own(section) && section.path[0] != "gas");
    let mut own = document.copy();
    own.sections.retain(|section| {
        let name = section.path[0].as_str();
        is_own(section) || !["mesh", "flow", "solid", "sound", "waves"].contains(&name)
    });
    for section in own.sections.iter_mut().filter(|section| is_own(section)) {
        section.path.remove(1);
    }
    let mesh = build_mesh(&others, names, place, notes)?;
    let mut own_notes = Vec::new();
    let fine = build_mesh(&own, names, place, &mut own_notes)?;
    notes.extend(own_notes.iter().map(|note| format!("Gas mesh: {note}")));
    for section in own.sections.iter_mut().filter(|s| s.path[0] == "mesh") {
        section.path.insert(1, "gas".to_owned());
    }
    document.mark_used(&others);
    document.mark_used(&own);
    let selected: Vec<&str> = match gas.peek("domains") {
        Some(entry) => crate::formula::split_list(&entry.value),
        None => fine.domain_names().iter().map(String::as_str).collect(),
    };
    let names = fine.boundary_names();
    let rename = |name: &str| {
        let is_known = selected.contains(&name) || names.iter().any(|other| other == name);
        is_known.then(|| format!("{name}{ENDING}"))
    };
    let mesh = mesh.with_overlay(&fine, &rename);
    if !GasMesh::find(&mesh).exists() {
        let names = mesh.domain_names();
        let missing = selected.first().copied().unwrap_or_default();
        return Err(error(&crate::setup::unknown("domain", missing, names)));
    }
    Ok(mesh)
}

/// A formula in a domain, where the parts for others are zero.
fn seen_from(meshes: &GasMesh, domain: DomainId, value: &Expr) -> Expr {
    let original = meshes.original(domain);
    value.substitute(&|symbol| match symbol {
        Symbol::Domain(index) => {
            let is_here = index == domain.0 || index == original.0;
            Some(f64::from(u8::from(is_here)).into())
        }
        _ => None,
    })
}

/// Whether a formula contains a field for which something is true.
fn contains(value: &Expr, is_wanted: &dyn Fn(Slot) -> bool) -> bool {
    let is_found = std::cell::Cell::new(false);
    value.substitute(&|symbol| {
        if let Symbol::Field(slot) | Symbol::Neighbor(slot) = symbol {
            is_found.set(is_found.get() || is_wanted(slot));
        }
        None
    });
    is_found.get()
}

/// Lets the terms of the gas and of other physics use the fields on both meshes.
///
/// `carried` are the substances in the gas, each with what other physics know of it.
pub(crate) fn connect_meshes(
    setup: &mut Setup<'_>,
    gas: &GasFlow<'_>,
    carried: &[[Field; 2]],
) -> Result<(), ModelError> {
    if !setup.gas_mesh.exists() {
        return Ok(());
    }
    let own = gas.active.field;
    // Global unknowns are the same everywhere.
    let is_other = |setup: &Setup<'_>, slot: Slot| {
        let turbulence = gas.turbulence.iter();
        let mut turbulence = turbulence.flat_map(|t| [t.strength.id(), t.distance.id()]);
        let mut moved = setup.mesh_displacement.iter();
        slot.field != own.id()
            && !moved.any(|field| field.id() == slot.field)
            && !turbulence.any(|field| field == slot.field)
            && !carried.iter().any(|[field, _]| field.id() == slot.field)
            && !setup.problem.is_uniform(slot.field)
    };
    let mut overlaps: Vec<(DomainId, usize)> = Vec::new();
    for [original, copy] in setup.gas_mesh.pairs.clone() {
        let overlap = setup.problem.add_overlap([&[original], &[copy]]);
        overlaps.push((copy, overlap));
        for [field, seen] in [[own, gas.seen]].iter().chain(carried) {
            for i in 0..field.components() {
                let difference = seen.value(i) - field.neighbor(i);
                let region = Region::Overlap(overlap, 0);
                (setup.problem).add_term(region, seen.value_slot(i), difference);
            }
        }
    }
    // The other side of each boundary on which both have something in common.
    let mut seams: Vec<(Region, usize)> = Vec::new();
    let terms: Vec<(Region, Slot, Expr)> = setup.problem.terms().collect();
    for (region, test, value) in &terms {
        let (Region::Side(boundary, domain) | Region::VolumeSides(boundary, domain)) = *region
        else {
            let is_inner = matches!(region, Region::VolumeFaces(_) | Region::InnerFacetsOf(_));
            let is_mixed = |slot| is_other(setup, slot);
            if is_inner && !is_mixed(*test) && contains(value, &is_mixed) {
                let message =
                    "[mesh.gas]: viscosity and conductivity must not depend on other physics";
                return Err(ModelError::new(gas.active.section.line, message));
            }
            continue;
        };
        let original = setup.gas_mesh.original(domain);
        if original == domain || seams.iter().any(|(known, _)| known == region) {
            continue;
        }
        let needs = |slot| is_other(setup, slot);
        if !needs(*test) && !contains(&seen_from(&setup.gas_mesh, domain, value), &needs) {
            continue;
        }
        let boundary = setup.gas_mesh.original_boundary(boundary);
        let mesh = setup.problem.mesh();
        let mut facets = mesh.boundary_facets().iter();
        let facet = facets.find(|facet| facet.boundary == boundary);
        let sides = facet.map(|facet| {
            let cells = mesh.facet_sides(facet).map(|(cell, _)| cell);
            cells.map(|cell| mesh.cell_domain(cell)).collect::<Vec<_>>()
        });
        let sides = sides.unwrap_or_default();
        // The fields on nodes are also known from the other side.
        let beyond = sides.iter().copied().find(|&side| side != original);
        let other = Region::Side(boundary, beyond.unwrap_or(original));
        seams.push((*region, setup.problem.add_seam(*region, other)));
    }
    let known = &*setup;
    let changed = terms.iter().map(|(region, test, value)| {
        let domain = match *region {
            Region::Domain(domain)
            | Region::Volumes(domain)
            | Region::VolumeFaces(domain)
            | Region::InnerFacetsOf(domain)
            | Region::Side(_, domain)
            | Region::VolumeSides(_, domain) => domain,
            _ => return (*region, value.clone()),
        };
        let value = seen_from(&known.gas_mesh, domain, value);
        let needs = |slot| is_other(known, slot);
        let is_received = needs(*test);
        let is_separate = known.gas_mesh.original(domain) == domain;
        if is_separate || !is_received && !contains(&value, &needs) {
            return (*region, value);
        }
        let find = |list: &[(Region, usize)]| list.iter().find(|(r, _)| r == region).map(|l| l.1);
        let mut value = value;
        let region = match find(&seams) {
            Some(seam) => {
                if matches!(region, Region::VolumeSides(..)) {
                    value = known.shapes.smooth_faces(&known.problem, domain, &value);
                }
                Region::Meeting(seam, usize::from(is_received))
            }
            None => {
                let overlap = overlaps.iter().find(|(copy, _)| *copy == domain);
                Region::Overlap(overlap.expect("the domain is a copy").1, 1)
            }
        };
        let value = value.substitute(&|symbol| match symbol {
            Symbol::Field(slot)
                if needs(slot) != is_received && !known.problem.is_uniform(slot.field) =>
            {
                Some(Expr::symbol(Symbol::Neighbor(slot)))
            }
            _ => None,
        });
        (region, value)
    });
    let changed: Vec<(Region, Expr)> = changed.collect();
    let mut changed = changed.into_iter();
    setup
        .problem
        .change_terms(|_, _, _| changed.next().expect("one for each term"));
    Ok(())
}

impl GasMesh {
    /// The domain in which a formula is known best, out of one and that of the gas at its
    /// place.
    pub fn best(&self, problem: &Problem, domain: DomainId, value: &Expr) -> DomainId {
        let copy = self.copy(domain);
        if copy == domain {
            return domain;
        }
        let value = seen_from(self, copy, value);
        let is_here = |slot: Slot| problem.is_active(slot.field, copy);
        let is_of_gas = |slot: Slot| is_here(slot) && !problem.is_active(slot.field, domain);
        match contains(&value, &is_of_gas) && !contains(&value, &|slot| !is_here(slot)) {
            true => copy,
            false => domain,
        }
    }

    /// Where values at points come from, or nothing if there is no choice.
    pub fn places(&self, problem: &Problem, values: &[Expr]) -> Option<Vec<DomainId>> {
        if !self.exists() {
            return None;
        }
        let value = sum(values.iter().cloned());
        let all = (0..problem.mesh().domain_names().len()).map(DomainId);
        let all = all.filter(|&domain| self.original(domain) == domain);
        Some(
            all.map(|domain| self.best(problem, domain, &value))
                .collect(),
        )
    }

    /// All domains, separately for other physics and the gas if some lie at the same place.
    pub fn separated(&self, mesh: &Mesh) -> Option<[Vec<DomainId>; 2]> {
        let all = (0..mesh.domain_names().len()).map(DomainId);
        let parts = all.partition(|&domain| self.original(domain) == domain);
        self.exists().then_some([parts.0, parts.1])
    }

    /// Whether other cells show what is in a domain.
    pub fn is_hidden(&self, domain: DomainId) -> bool {
        self.copy(domain) != domain
    }

    /// Replaces the numbers of domains and boundaries that users do not know.
    pub fn hide_numbers(&self, scene: &mut Scene) {
        if !self.exists() {
            return;
        }
        let boundary = |tag: u32| self.original_boundary(BoundaryId(tag as usize)).0 as u32;
        for triangle in &mut scene.triangles {
            triangle.tag = boundary(triangle.tag);
            triangle.part = self.original(DomainId(triangle.part as usize)).0 as u32;
        }
        for face in &mut scene.inner {
            face.tag = boundary(face.tag);
            face.parts = face
                .parts
                .map(|part| self.original(DomainId(part as usize)).0 as u32);
        }
        for (tag, _) in &mut scene.borders {
            *tag = boundary(*tag);
        }
    }
}

/// Elements of the averages that other physics know.
pub(crate) const AVERAGES: Element = Element::Constant;
