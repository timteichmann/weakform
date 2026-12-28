//! Regions whose shape changes because solids at their edge move.

use std::collections::HashSet;

use weakform_fem::{Element, Region};
use weakform_mesh::{BoundaryId, DomainId, Mesh};
use weakform_physics::MovingMesh;
use weakform_symbolic::Expr;

use crate::ModelError;
use crate::physics::{Active, boundaries, conditions, create_field, find_contacts, no_condition};
use crate::setup::{Setup, components};

/// A region with a mesh that moves, which may contain a fluid.
pub(crate) struct MovingRegion<'a> {
    pub active: Active<'a>,
    /// The domains whose cells move, also those of a mesh of its own for a gas.
    cells: Vec<DomainId>,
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
            return Err(entry.error("Not compatible with [moving_mesh]"));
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
    // Both meshes have vertices of their own, so that one field serves for them.
    let mut cells = active.domains.clone();
    if setup.gas_mesh.exists() {
        let copies = setup.gas_mesh.copies(&active.domains).into_iter();
        cells.extend(copies.filter(|copy| !active.domains.contains(copy)));
        setup.problem.restrict(active.field, &cells);
    }
    // Movements far below the size of the cells do not matter. This is also needed to
    // recognize rounding errors where the whole mesh moves in the same way.
    let size = shortest_edge(setup.problem.mesh());
    setup.problem.set_typical_size(active.field, size);
    setup.mesh_displacement = Some(active.field);
    let moved: Vec<Expr> = (0..dimension).map(|i| active.field.value(i)).collect();
    setup.define_vector("mesh_", &moved)?;
    let mesh = MovingMesh::new(&mut setup.problem, active.field);
    setup.mesh_volume = Some((cells.clone(), mesh.deformation.volume.clone()));
    let sponge = match setup.document.section("porous") {
        Some(porous) => setup.active_domains(porous)?,
        None => Vec::new(),
    };
    for &domain in &cells {
        if sponge.contains(&domain) {
            setup.shapes.add_sponge(domain, mesh.clone());
        } else {
            setup.shapes.add_space(domain, mesh.clone());
        }
    }
    Ok(Some(MovingRegion {
        active,
        cells,
        mesh,
    }))
}

/// The distance between the vertices of a cell that are closest to each other.
fn shortest_edge(mesh: &Mesh) -> f64 {
    let cells = 0..mesh.cell_count();
    let edges = cells.flat_map(|cell| {
        let corners = mesh.cell_vertices(cell);
        let pairs = (0..corners.len()).flat_map(move |i| (0..i).map(move |j| [i, j]));
        pairs.map(move |[i, j]| {
            let ends = [i, j].map(|corner| mesh.vertices()[corners[corner]]);
            let square = (0..3).map(|axis| (ends[0][axis] - ends[1][axis]).powi(2));
            square.sum::<f64>().sqrt()
        })
    });
    edges.fold(f64::INFINITY, f64::min)
}

/// Lets the mesh follow the solids at its edge and keeps it in place elsewhere.
pub(crate) fn add_moving_mesh(
    setup: &mut Setup<'_>,
    region: &MovingRegion<'_>,
    solid: Option<&Active<'_>>,
) -> Result<(), ModelError> {
    let active = &region.active;
    for &domain in &region.cells {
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
            let meshes = &setup.gas_mesh;
            let (boundary, copy) = (meshes.own_boundary(boundary), meshes.copy(domain));
            if copy != domain {
                let side = Region::Side(boundary, copy);
                region.mesh.follow(&mut setup.problem, side, solid.field);
            }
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
            .map(|(cell, _)| region.cells.contains(&geometry.cell_domain(cell)));
        let (first, second) = (sides.next(), sides.next());
        let is_edge = first != second && (first == Some(true) || second == Some(true));
        let original = setup.gas_mesh.original_boundary(facet.boundary);
        let is_contact = contacts.iter().any(|&(id, _)| id == original);
        if is_edge && !is_contact && outer.iter().all(|(id, _)| *id != facet.boundary) {
            outer.push((facet.boundary, fixed.clone()));
        }
    }
    for (id, values) in &mut outer {
        if setup.axis.contains(&setup.gas_mesh.original_boundary(*id)) {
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
                let message = "Only available on outer boundaries without moving solid";
                return Err(entry.error(message));
            };
            *values = components(entry, &setup.given, dimension)?;
            let given = values.clone();
            let own = setup.gas_mesh.own_boundary(*id);
            if let Some((_, values)) = outer.iter_mut().find(|(other, _)| *other == own) {
                *values = given;
            }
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
    let mut boundary_names = std::mem::take(&mut setup.boundary_names);
    for (name, value) in names.iter_mut().chain(&mut boundary_names) {
        if !finished_names.contains(name) && !setup.given.contains_key(name) {
            *value = setup.shapes.current_everywhere(&setup.problem, value);
        }
    }
    (setup.names, setup.boundary_names) = (names, boundary_names);
    for (index, output) in setup.outputs.iter_mut().enumerate() {
        if !finished_outputs.contains(&index) {
            for value in &mut output.components {
                *value = setup.shapes.current_everywhere(&setup.problem, value);
            }
        }
    }
}
