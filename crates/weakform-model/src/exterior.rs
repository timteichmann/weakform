//! Conditions such as `exterior` in `[electric.outside]`: empty space around the model that
//! needs no mesh.

use std::collections::HashSet;

use weakform_fem::{
    BoundaryId, Exterior, Field, Horizon, Mirror, OuterWaves, Region, imaginary_unit, outer_slope,
    outer_slopes,
};
use weakform_mesh::{Mesh, facet_vertices};
use weakform_physics::{
    Tensor, VACUUM_PERMEABILITY, VACUUM_PERMITTIVITY, field_stress, flux_density,
};
use weakform_symbolic::{Expr, Symbol, sum};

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
    /// The entry is a switch, and the material is that inside.
    Sound,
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
    waves: Option<OuterWaves>,
    /// The direction in which a wave arrives.
    direction: Option<Vec<f64>>,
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
    let dependent = match space {
        Space::Heat => DISTANT,
        Space::Sound => "incoming",
        _ => "",
    };
    // Without the other entry, this one has no effect.
    for section in setup.document.sections_below(&active.section.path) {
        if !dependent.is_empty()
            && let Some(entry) = section.get(dependent)
            && section.get("exterior").is_none()
        {
            return Err(entry.error("\"exterior\" required"));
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
    let (waves, direction) = match (space, study) {
        (Space::Sound, StudyKind::Harmonic(frequency)) => {
            let (waves, direction) = read_waves(setup, active, &ids, (entry, frequency))?;
            (Some(waves), direction)
        }
        (Space::Sound, _) => {
            return Err(entry.error("Exterior: study with \"frequency\" required"));
        }
        _ => (None, None),
    };
    let coefficient = match &waves {
        Some((_, density)) => 1.0 / density,
        None => coefficient,
    };
    let waves = waves.map(|(waves, _)| waves);
    let facets = facets(setup, active, &ids, entry)?;
    let has_forces = matches!(space, Space::Dielectric | Space::Magnetic) && needs_forces(setup);
    let fields = fields.iter().map(|&field| {
        let slope = has_forces.then(|| {
            let name = format!("{} outside", setup.problem.field_name(field));
            let count = field.components();
            let slope = setup.problem.add_outer_slope(&name, &facets, count);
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
        waves,
        direction,
    }))
}

/// Whether anything depends on the forces of fields. In a plane, they cost nothing.
fn needs_forces(setup: &Setup<'_>) -> bool {
    let is_force = |entry: &Entry| {
        ["field_forces", "energy"].contains(&&entry.key[..])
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
    if field.components() == 3 {
        // The flux through the surface is the same on both sides, and that along it is known.
        let flux = flux_density(&setup.problem, field);
        let through = sum(axes.map(|axis| &flux[axis] * Expr::normal(axis)));
        let along = outer_slopes(slope, 3).into_iter().enumerate();
        let flux: Vec<Expr> = along
            .map(|(axis, value)| value + &through * Expr::normal(axis))
            .collect();
        let strength: Vec<Expr> = flux.iter().map(|value| coefficient * value).collect();
        return field_stress(&strength, &flux);
    }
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
        if let Some(direction) = &self.direction {
            let crosses = |mirror: &Mirror| mirror.is_opposite || direction[mirror.axis] != 0.0;
            if mirrors.iter().any(crosses) {
                let message = "Exterior: incoming wave not symmetric to the symmetry planes";
                return Err(entry.error(message));
            }
        }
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
                waves: self.waves.clone(),
            };
            let added = setup.problem.add_exterior(exterior);
            added.map_err(|message| entry.error(format!("Exterior: {message}")))?;
        }
        Ok(())
    }
}

/// The waves outside with the density there, and the direction in which one arrives. What enters
/// with it becomes a term of the problem.
#[allow(clippy::type_complexity)]
fn read_waves(
    setup: &mut Setup<'_>,
    active: &Active<'_>,
    ids: &[BoundaryId],
    (entry, frequency): (&Entry, f64),
) -> Result<((OuterWaves, f64), Option<Vec<f64>>), ModelError> {
    let mut sides = Vec::new();
    let mut found: Option<[f64; 2]> = None;
    for &id in ids {
        for &domain in &active.domains {
            if !touches(setup, id, domain) {
                continue;
            }
            sides.push(Region::Side(id, domain));
            let density = constant(&setup.property(domain, "density")?);
            let speed = constant(&setup.property(domain, "sound_speed")?);
            let (Some(density), Some(speed)) = (density, speed) else {
                return Err(entry.error("Exterior: constant density and sound speed required"));
            };
            if found.is_some_and(|other| other != [density, speed]) {
                return Err(entry.error("Exterior: single material required"));
            }
            found = Some([density, speed]);
        }
    }
    let Some([density, speed]) = found else {
        let message = format!("[{}] not active there", active.section.name());
        return Err(entry.error(message));
    };
    let wavenumber = frequency / speed;
    let mut waves = OuterWaves {
        wavenumber,
        incoming: None,
    };
    let mut incoming: Option<(Expr, Vec<f64>)> = None;
    for section in setup.document.sections_below(&active.section.path) {
        let Some(entry) = section.get("incoming") else {
            if let Some(entry) = section.get("direction") {
                return Err(entry.error("\"incoming\" required"));
            }
            continue;
        };
        if incoming.is_some() {
            return Err(entry.error("Exterior: single incoming wave required"));
        }
        let dimension = setup.problem.dimension();
        let direction = section.require("direction")?;
        let values = direction.numbers(&setup.given, dimension)?;
        let length = values.iter().map(|x| x * x).sum::<f64>().sqrt();
        if length == 0.0 {
            return Err(direction.error("Vector ≠ 0 required"));
        }
        if setup.is_axisymmetric() && values[0] != 0.0 {
            return Err(direction.error("Direction along the axis required"));
        }
        let values: Vec<f64> = values.iter().map(|x| x / length).collect();
        let amplitude = entry.formula(&setup.given)?;
        let parts = amplitude.complex_parts(&|_| None);
        if !parts.is_some_and(|parts| parts.iter().all(|part| constant(part).is_some())) {
            return Err(entry.error("Constant number required"));
        }
        let axes = values.iter().enumerate();
        let way = sum(axes.map(|(axis, x)| *x * Expr::coordinate(axis)));
        let wave = amplitude * (-wavenumber * imaginary_unit() * way).exp();
        incoming = Some((wave, values));
    }
    let Some((wave, direction)) = incoming else {
        return Ok(((waves, density), None));
    };
    let axes = 0..setup.problem.dimension();
    let slope =
        sum(axes.map(|axis| wave.derivative(Symbol::Coordinate(axis)) * Expr::normal(axis)));
    for side in sides {
        let test = active.field.value_slot(0);
        setup.problem.add_term(side, test, -&slope / density);
    }
    waves.incoming = Some(wave);
    Ok(((waves, density), Some(direction)))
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
        Space::Sound => {
            entry.switch()?;
            [1.0, 0.0]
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
        let is_opposite = match active.field.components() {
            // A magnetic field in space passes through the plane, or stays along it.
            3 => !setup
                .problem
                .has_tangential_values(active.field, facet.boundary),
            _ => value.is_some(),
        };
        let mirror = Mirror {
            axis,
            position,
            is_opposite,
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
