//! Regions whose shape changes because solids at their edge move.

use std::collections::HashSet;

use weakform_fem::{Element, Region};
use weakform_mesh::{BoundaryId, DomainId};
use weakform_physics::MovingMesh;
use weakform_symbolic::Expr;

use crate::ModelError;
use crate::document::Section;
use crate::physics::{Active, boundaries, conditions, create_field, find_contacts, no_condition};
use crate::setup::{Setup, components};

/// A region with a mesh that moves, which may contain a fluid.
pub(crate) struct MovingRegion<'a> {
    pub active: Active<'a>,
    mesh: MovingMesh,
}

impl MovingRegion<'_> {
    /// The section with the conditions and the name of the entry.
    fn conditions(&self) -> (&'static str, &'static str) {
        if self.active.section.name() == "flow" {
            ("flow", "mesh_displacement")
        } else {
            ("moving_mesh", "displacement")
        }
    }
}

/// Creates the movement of the mesh for the section `[moving_mesh]` or for a flow
/// that `deforms`.
pub(crate) fn create_moving_mesh<'a>(
    setup: &mut Setup<'a>,
) -> Result<Option<MovingRegion<'a>>, ModelError> {
    let flow = setup.document.section("flow");
    let entry = flow.and_then(|flow| flow.get("deforms"));
    let section = match (entry, setup.document.section("moving_mesh")) {
        (Some(entry), Some(_)) => {
            return Err(entry.error("cannot be combined with the section [moving_mesh]"));
        }
        (Some(entry), None) => {
            entry.switch()?;
            flow.expect("the entry is part of it")
        }
        (None, Some(section)) => section,
        (None, None) => return Ok(None),
    };
    let dimension = setup.problem.dimension();
    let name = "mesh_displacement";
    let active = create_field(setup, section, name, dimension, Element::Quadratic)?;
    let mesh = MovingMesh::new(&setup.problem, active.field);
    for &domain in &active.domains {
        setup.shapes.add_space(domain, mesh.clone());
    }
    Ok(Some(MovingRegion { active, mesh }))
}

/// Lets the mesh follow the solids at its edge and keeps it in place elsewhere.
pub(crate) fn add_moving_mesh(
    setup: &mut Setup<'_>,
    region: &MovingRegion<'_>,
    solid: Option<&Active<'_>>,
) -> Result<(), ModelError> {
    let active = &region.active;
    for &domain in &active.domains {
        region
            .mesh
            .add_smoothing(&mut setup.problem, Region::Domain(domain));
    }
    let contacts = match solid {
        Some(solid) => find_contacts(setup, active, solid)?,
        None => Vec::new(),
    };
    if let Some(solid) = solid {
        for &(boundary, domain) in &contacts {
            let side = Region::Side(boundary, domain);
            region.mesh.follow(&mut setup.problem, side, solid.field);
        }
    }
    constrain_edges(setup, region, &contacts)
}

/// Fixes the mesh at boundaries that no solid moves.
fn constrain_edges(
    setup: &mut Setup<'_>,
    region: &MovingRegion<'_>,
    contacts: &[(BoundaryId, DomainId)],
) -> Result<(), ModelError> {
    let dimension = setup.problem.dimension();
    let active = &region.active;
    let fixed = vec![Some(Expr::constant(0.0)); dimension];
    let mut outer: Vec<(BoundaryId, Vec<Option<Expr>>)> = Vec::new();
    let geometry = setup.problem.mesh();
    for facet in geometry.boundary_facets() {
        let mut sides = geometry
            .facet_sides(facet)
            .map(|(cell, _)| active.domains.contains(&geometry.cell_domain(cell)));
        let (first, second) = (sides.next(), sides.next());
        let is_edge = first != second && (first == Some(true) || second == Some(true));
        let is_contact = contacts.iter().any(|&(id, _)| id == facet.boundary);
        if is_edge && !is_contact && outer.iter().all(|(id, _)| *id != facet.boundary) {
            outer.push((facet.boundary, fixed.clone()));
        }
    }
    for (id, values) in &mut outer {
        if setup.axis.contains(id) {
            values[1..].fill(None);
        }
    }
    let (section_name, key) = region.conditions();
    for (section, target) in conditions(setup, section_name)? {
        let Some(entry) = section.get(key) else {
            if section_name == "moving_mesh" {
                return Err(no_condition(section, key));
            }
            continue;
        };
        for id in boundaries(entry, &target)? {
            let Some((_, values)) = outer.iter_mut().find(|(other, _)| other == id) else {
                let message = "is only possible at the edge of the region, where no solid moves it";
                return Err(entry.error(message));
            };
            *values = components(entry, &setup.given, dimension)?;
        }
    }
    for (id, values) in outer {
        for (component, value) in values.into_iter().enumerate() {
            if let Some(value) = value {
                setup.problem.constrain(active.field, component, id, value);
            }
        }
    }
    Ok(())
}

/// Rejects physics in the moving region that are not converted to its shape.
pub(crate) fn check_moving_mesh(
    setup: &Setup<'_>,
    region: &MovingRegion<'_>,
) -> Result<(), ModelError> {
    let mut unsuitable = vec!["sound", "waves", "gas", "porous"];
    if setup.problem.dimension() == 3 {
        // Edge elements would need their own conversion.
        unsuitable.push("magnetic");
    }
    for name in unsuitable {
        let Some(section) = setup.document.section(name) else {
            continue;
        };
        let domains = setup.active_domains(section)?;
        reject(setup, region, section, &domains)?;
    }
    if let Some(flow) = setup.document.section("flow")
        && let Some(entry) = flow.get("turbulent")
        && shares(region, &setup.active_domains(flow)?).is_some()
    {
        return Err(entry.error("is not possible in a region that changes its shape so far"));
    }
    Ok(())
}

fn shares(region: &MovingRegion<'_>, domains: &[DomainId]) -> Option<DomainId> {
    let mut own = region.active.domains.iter();
    own.find(|domain| domains.contains(domain)).copied()
}

fn reject(
    setup: &Setup<'_>,
    region: &MovingRegion<'_>,
    section: &Section,
    domains: &[DomainId],
) -> Result<(), ModelError> {
    let Some(domain) = shares(region, domains) else {
        return Ok(());
    };
    let name = &setup.problem.mesh().domain_names()[domain.0];
    let message = format!(
        "[{}] is not possible in \"{name}\" so far, because its shape changes",
        section.name()
    );
    Err(ModelError::new(section.line, message))
}

/// Converts all names and outputs to the current shape, apart from some that already
/// refer to it.
pub(crate) fn convert_names(
    setup: &mut Setup<'_>,
    finished_names: &HashSet<String>,
    finished_outputs: std::ops::Range<usize>,
) {
    if setup.shapes.is_empty() {
        return;
    }
    let mut names = std::mem::take(&mut setup.names);
    for (name, value) in &mut names {
        if !finished_names.contains(name) && !setup.given.contains_key(name) {
            *value = setup.shapes.current_everywhere(&setup.problem, value);
        }
    }
    setup.names = names;
    for (index, output) in setup.outputs.iter_mut().enumerate() {
        if !finished_outputs.contains(&index) {
            for value in &mut output.components {
                *value = setup.shapes.current_everywhere(&setup.problem, value);
            }
        }
    }
}
