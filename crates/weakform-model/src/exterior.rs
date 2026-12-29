//! Conditions such as `exterior` in `[electric.outside]`: empty space around the model that
//! needs no mesh.

use std::collections::HashSet;

use weakform_fem::{BoundaryId, Exterior, Field, Horizon, Mirror, outer_slope};
use weakform_mesh::{Mesh, facet_vertices};
use weakform_physics::{Tensor, VACUUM_PERMEABILITY, VACUUM_PERMITTIVITY, field_stress};
use weakform_symbolic::{Expr, sum};

use crate::ModelError;
use crate::document::{Entry, Section};
use crate::formula::constant;
use crate::physics::{Active, StudyKind, boundaries, touches};
use crate::setup::Setup;

/// What is known about the space around a model.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum Space {
    /// The entry gives the relative permittivity.
    Dielectric,
    /// The entry gives the conductivity.
    Conductor,
    /// The entry gives the conductivity, and the temperature far away.
    Heat,
    /// The entry gives the factor between the gradient and the flux.
    Equation,
    /// The entry is a switch.
    Magnetic,
}

/// The space around the model for the unknown of a physics.
pub(crate) struct Surroundings<'a> {
    entry: &'a Entry,
    space: Space,
    coefficient: f64,
    /// The value far away.
    distant: f64,
    facets: Vec<(usize, usize)>,
    /// The unknown, or its parts if it oscillates, with the fields for the derivatives outside.
    fields: Vec<(Field, Option<Field>)>,
}

/// Reads where the unknown of a physics continues outside of the model. `fields` are its parts
/// if it oscillates.
pub(crate) fn create_exterior<'a>(
    setup: &mut Setup<'a>,
    active: &Active<'a>,
    fields: &[Field],
    space: Space,
    study: StudyKind,
) -> Result<Option<Surroundings<'a>>, ModelError> {
    if space == Space::Heat {
        // Without the other entry, this one has no effect.
        for section in setup.document.sections_below(&active.section.path) {
            if let Some(entry) = section.get(DISTANT)
                && section.get("exterior").is_none()
            {
                return Err(entry.error("\"exterior\" required"));
            }
        }
    }
    let mut found: Option<(&Entry, [f64; 2])> = None;
    let mut ids: Vec<BoundaryId> = Vec::new();
    for section in setup.document.sections_below(&active.section.path) {
        let Some(entry) = section.get("exterior") else {
            continue;
        };
        if setup.problem.dimension() == 1 {
            return Err(entry.error("Not available for 1D models"));
        }
        if setup.problem.dimension() == 3 && space == Space::Magnetic {
            return Err(entry.error("Not available for 3D magnetic fields"));
        }
        let target = setup.target(section)?;
        ids.extend(boundaries(entry, &target)?);
        let values = read(setup, section, entry, space)?;
        if found.is_some_and(|(_, other)| other != values) {
            return Err(entry.error("Exterior: single material required"));
        }
        found = Some((entry, values));
    }
    let Some((entry, [coefficient, distant])) = found else {
        return Ok(None);
    };
    if space == Space::Heat && !matches!(study, StudyKind::Stationary) {
        return Err(entry.error("Exterior: stationary study required"));
    }
    if !setup.shapes.is_empty() {
        return Err(entry.error("Exterior not supported with moving mesh"));
    }
    let facets = facets(setup, active, &ids, entry)?;
    let has_forces = matches!(space, Space::Dielectric | Space::Magnetic) && needs_forces(setup);
    let fields = fields.iter().map(|&field| {
        let slope = has_forces.then(|| {
            let name = format!("{} outside", setup.problem.field_name(field));
            let slope = setup.problem.add_outer_slope(&name, &facets);
            setup.owners.add(slope, &active.section.name());
            let mean = if fields.len() > 1 { 0.5 } else { 1.0 };
            let stress = outer_stress(setup, field, slope, (space, coefficient * mean));
            for &boundary in &ids {
                for &domain in &active.domains {
                    if touches(setup, boundary, domain) {
                        setup
                            .outer_stresses
                            .push((boundary, domain, stress.clone()));
                    }
                }
            }
            slope
        });
        (field, slope)
    });
    Ok(Some(Surroundings {
        entry,
        space,
        coefficient,
        distant,
        fields: fields.collect(),
        facets,
    }))
}

/// Whether anything depends on the forces of fields. In a plane, they cost nothing.
fn needs_forces(setup: &Setup<'_>) -> bool {
    let is_force = |entry: &Entry| {
        entry.key == "field_forces"
            || ["force(", "torque("]
                .iter()
                .any(|kind| entry.value.contains(kind))
    };
    let mut sections = setup.document.sections.iter();
    setup.problem.dimension() == 2 || sections.any(|section| section.entries.iter().any(is_force))
}

/// The stress of a field on the outside of the surface. Along the surface, the derivatives of
/// the potential are the same on both sides.
fn outer_stress(
    setup: &Setup<'_>,
    field: Field,
    slope: Field,
    (space, coefficient): (Space, f64),
) -> Tensor {
    let axes = 0..setup.problem.dimension();
    let inside = sum(axes
        .clone()
        .map(|axis| field.derivative(0, axis) * Expr::normal(axis)));
    let change = outer_slope(slope) - inside;
    let gradient = axes.map(|axis| field.derivative(0, axis) + &change * Expr::normal(axis));
    let gradient: Vec<Expr> = gradient.collect();
    let strength: Vec<Expr> = match (space, gradient.as_slice()) {
        (Space::Magnetic, [first, second]) if setup.is_axisymmetric() => {
            vec![-second, first + field.value(0) / Expr::coordinate(0)]
        }
        (Space::Magnetic, [first, second]) => vec![second.clone(), -first],
        _ => gradient.iter().map(|value| -value).collect(),
    };
    let density: Vec<Expr> = strength.iter().map(|value| coefficient * value).collect();
    // Of both fields, one is the other one times the coefficient.
    field_stress(&strength, &density)
}

/// The entry with the temperature far away from the model.
pub(crate) const DISTANT: &str = "distant_temperature";

impl Surroundings<'_> {
    /// Adds what leaves the model, after all conditions of the unknown and once its nodes are
    /// known.
    pub fn add(self, setup: &mut Setup<'_>, active: &Active<'_>) -> Result<(), ModelError> {
        let entry = self.entry;
        let (mirrors, prescribed) = mirrors(setup, &self.facets, active, entry)?;
        let is_plane = setup.problem.dimension() == 2 && !setup.is_axisymmetric();
        let distant = match prescribed {
            Some(value) if is_plane => value,
            Some(value) if value != self.distant => {
                let message = format!(
                    "Exterior: value {} required in symmetry planes",
                    self.distant
                );
                return Err(entry.error(message));
            }
            _ => self.distant,
        };
        for (field, slope) in self.fields {
            let exterior = Exterior {
                field,
                facets: self.facets.clone(),
                mirrors: mirrors.clone(),
                horizon: match self.space {
                    Space::Magnetic => Horizon::Open,
                    _ => Horizon::Closed,
                },
                coefficient: self.coefficient,
                distant,
                is_vector: self.space == Space::Magnetic,
                slope,
            };
            let added = setup.problem.add_exterior(exterior);
            added.map_err(|message| entry.error(format!("Exterior: {message}")))?;
        }
        Ok(())
    }
}

/// The factor between the gradient and the flux, and the value far away.
fn read(
    setup: &Setup<'_>,
    section: &Section,
    entry: &Entry,
    space: Space,
) -> Result<[f64; 2], ModelError> {
    let is_plane = setup.problem.dimension() == 2 && !setup.is_axisymmetric();
    Ok(match space {
        Space::Magnetic => {
            entry.switch()?;
            [1.0 / VACUUM_PERMEABILITY, 0.0]
        }
        Space::Dielectric => [VACUUM_PERMITTIVITY * entry.positive(&setup.given)?, 0.0],
        Space::Conductor | Space::Equation => [entry.positive(&setup.given)?, 0.0],
        Space::Heat => {
            let conductivity = entry.positive(&setup.given)?;
            let distant = section.get(DISTANT);
            match (is_plane, distant) {
                (true, None) => [conductivity, 0.0],
                // It follows from the balance of heat.
                (true, Some(distant)) => {
                    return Err(distant.error("Not available for planar models"));
                }
                (false, Some(distant)) => [conductivity, distant.number(&setup.given)?],
                (false, None) => return Err(entry.error(format!("\"{DISTANT}\" required"))),
            }
        }
    })
}

/// The facets of boundaries with the field on one side and nothing on the other one.
fn facets(
    setup: &Setup<'_>,
    active: &Active<'_>,
    ids: &[BoundaryId],
    entry: &Entry,
) -> Result<Vec<(usize, usize)>, ModelError> {
    let mesh = setup.problem.mesh();
    let mut facets = Vec::new();
    let mut listed = HashSet::new();
    for facet in mesh.boundary_facets() {
        if !ids.contains(&facet.boundary) || !listed.insert((facet.cell, facet.facet)) {
            continue;
        }
        if mesh.facet_sides(facet).count() != 1 {
            let name = &mesh.boundary_names()[facet.boundary.0];
            return Err(entry.error(format!("Boundary \"{name}\": outer boundary required")));
        }
        if !active.domains.contains(&mesh.cell_domain(facet.cell)) {
            let name = &mesh.boundary_names()[facet.boundary.0];
            let message = format!("[{}] not active at \"{name}\"", active.section.name());
            return Err(entry.error(message));
        }
        facets.push((facet.cell, facet.facet));
    }
    Ok(facets)
}

fn corners(mesh: &Mesh, (cell, facet): (usize, usize)) -> Vec<usize> {
    let vertices = mesh.cell_vertices(cell);
    let locals = facet_vertices(mesh.dimension(), facet).iter();
    locals.map(|&local| vertices[local]).collect()
}

/// Planes in which the exterior ends, where the model goes on with other conditions. These
/// also hold outside, so that the same is behind the plane, or the opposite where the
/// unknown is prescribed. Returns the value there as well.
fn mirrors(
    setup: &Setup<'_>,
    facets: &[(usize, usize)],
    active: &Active<'_>,
    entry: &Entry,
) -> Result<(Vec<Mirror>, Option<f64>), ModelError> {
    /// Compared to the size of the model.
    const TOLERANCE: f64 = 1e-6;
    let mesh = setup.problem.mesh();
    let own: HashSet<(usize, usize)> = facets.iter().copied().collect();
    let used: HashSet<usize> = facets.iter().flat_map(|&f| corners(mesh, f)).collect();
    let tolerance = TOLERANCE * setup.problem.mesh_length();
    let mut mirrors: Vec<Mirror> = Vec::new();
    let mut prescribed: Option<f64> = None;
    for facet in mesh.boundary_facets() {
        let place = (facet.cell, facet.facet);
        let is_outer = mesh.facet_sides(facet).count() == 1;
        if own.contains(&place) || !is_outer || setup.axis.contains(&facet.boundary) {
            continue;
        }
        let corners = corners(mesh, place);
        if !active.domains.contains(&mesh.cell_domain(facet.cell))
            || !corners.iter().any(|corner| used.contains(corner))
        {
            continue;
        }
        let name = &mesh.boundary_names()[facet.boundary.0];
        let points: Vec<_> = corners.iter().map(|&c| mesh.vertices()[c]).collect();
        let is_flat = |axis: &usize| {
            points
                .iter()
                .all(|point| (point[*axis] - points[0][*axis]).abs() < tolerance)
        };
        let Some(axis) = (0..mesh.dimension()).find(is_flat) else {
            let message = format!(
                "Exterior ends at \"{name}\": plane perpendicular to an axis or \"exterior\" required there"
            );
            return Err(entry.error(message));
        };
        let position = points[0][axis];
        let value = setup.problem.prescribed(active.field, facet.boundary);
        let value = match value.map(constant) {
            Some(None) => {
                let message = format!("Exterior ends at \"{name}\": constant value required there");
                return Err(entry.error(message));
            }
            Some(value) => value,
            None => None,
        };
        if let Some(value) = value {
            if prescribed.is_some_and(|other| other != value) {
                return Err(entry.error("Exterior: single value required in symmetry planes"));
            }
            prescribed = Some(value);
        }
        let mirror = Mirror {
            axis,
            position,
            is_opposite: value.is_some(),
        };
        match mirrors.iter().find(|other| other.axis == axis) {
            None => mirrors.push(mirror),
            Some(other) if (other.position - position).abs() > tolerance => {
                let message =
                    format!("Exterior: ends at two parallel planes, the second one at \"{name}\"");
                return Err(entry.error(message));
            }
            Some(other) if other.is_opposite != mirror.is_opposite => {
                let message = format!("Exterior: different conditions in the plane of \"{name}\"");
                return Err(entry.error(message));
            }
            Some(_) => {}
        }
    }
    let is_cut = |mirror: &Mirror| {
        let points = used.iter().map(|&corner| mesh.vertices()[corner]);
        let sides = points.map(|point| point[mirror.axis] - mirror.position);
        let [low, high] = sides.fold([0.0f64; 2], |[low, high], x| [low.min(x), high.max(x)]);
        low < -tolerance && high > tolerance
    };
    if mirrors.iter().any(is_cut) {
        return Err(entry.error("Exterior: model on both sides of a symmetry plane"));
    }
    Ok((mirrors, prescribed))
}
