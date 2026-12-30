//! Heat radiation in media that absorb, emit and scatter it, such as hot gases, glass or foam.
//!
//! The intensity in each direction `s` follows from
//! `div(s I) = absorption (n² σ T⁴/π - I) + scattering (mean(I) - I)`. What passes the surface of a
//! cell is the same for the radiation and for the heat of a wall, so that no heat is lost, however
//! coarse the mesh is.

use std::f64::consts::PI;

use weakform_fem::{Element, Field, Region, cell_size};
use weakform_mesh::{BoundaryId, DomainId};
use weakform_physics::{STEFAN_BOLTZMANN, add_heat_source, directions_inside, reflectance};
use weakform_symbolic::{Expr, Part};

use crate::ModelError;
use crate::document::{Entry, Section};
use crate::formula::constant;
use crate::inner::{Functions, Inner, Kind};
use crate::inner_equation::{Equation, borders, through};
use crate::physics::{Active, Initial, StudyKind, create_field};
use crate::radiation::{corners, emissivity, perpendicular};
use crate::setup::{InnerUnknown, Setup, Target, is_name};

/// Radiation in some domains, one of the sections `[radiation.NAME]`.
pub(crate) struct Medium<'a> {
    intensity: Active<'a>,
    /// The integral of the intensity over all directions.
    irradiation: Field,
    equation: Equation,
    /// Formulas in each domain.
    absorption: Vec<Expr>,
    scattering: Vec<Expr>,
    /// The refractive index.
    index: f64,
}

/// What radiation meets at a boundary.
#[derive(Clone)]
enum Wall {
    /// An opaque surface with its emissivity.
    Opaque(f64),
    /// The way to black surroundings with a temperature.
    Open(Expr),
    Symmetry,
}

/// Whether a section describes a medium, not the exchange between surfaces.
pub(crate) fn is_medium(setup: &Setup<'_>, section: &Section) -> bool {
    let below = setup.document.sections_below(&section.path);
    let mut all = [section].into_iter().chain(below);
    all.any(|section| {
        let keys = ["absorption", "scattering"];
        keys.iter().any(|key| section.peek(key).is_some())
    })
}

/// Creates the intensities of all media.
pub(crate) fn create_media<'a>(
    setup: &mut Setup<'a>,
    heat: Option<&Active<'_>>,
    study: StudyKind,
) -> Result<Vec<Medium<'a>>, ModelError> {
    let mut media = Vec::new();
    for section in setup.document.subsections("radiation") {
        if !is_medium(setup, section) {
            continue;
        }
        let failed = |message: &str| Err(ModelError::new(section.line, message));
        let name = section.path[1].clone();
        if !is_name(&name) {
            return failed("Invalid name of radiation");
        }
        let Some(heat) = heat else {
            return failed("Radiation requires [heat]");
        };
        if !matches!(study, StudyKind::Stationary | StudyKind::Transient) {
            return failed("Radiation in media requires a stationary or time-dependent study");
        }
        if setup.is_axisymmetric() {
            return failed("Radiation in media not supported with axial symmetry");
        }
        if setup.document.section("moving_mesh").is_some() {
            return failed("Radiation in media not compatible with [moving_mesh]");
        }
        for key in ["boundaries", "mirror_x", "mirror_y", "mirror_z"] {
            if let Some(entry) = section.get(key) {
                return Err(entry.error("Not compatible with \"absorption\" and \"scattering\""));
            }
        }
        let element = match section.get("order") {
            None => Element::DiscontinuousLinear,
            Some(entry) => match entry.value.as_str() {
                "0" => Element::Constant,
                "1" => Element::DiscontinuousLinear,
                _ => return Err(entry.error("Valid values: 0, 1")),
            },
        };
        let index = match section.get("refractive_index") {
            Some(entry) => entry.number(&setup.given)?,
            None => 1.0,
        };
        if !(1.0..=10.0).contains(&index) {
            return failed("Refractive index from 1 to 10 required");
        }
        let count = match section.get("directions") {
            Some(entry) => {
                let count = entry.count(&setup.given)?;
                if count % 4 != 0 || count > 64 {
                    return Err(entry.error("Multiple of 4 up to 64 required"));
                }
                count
            }
            // Each one costs more in space.
            None if setup.problem.dimension() == 3 => 8,
            None => 12,
        };
        let points = directions_inside(setup.problem.dimension(), count, index);
        let points_count = points.len();
        let functions = Functions::Single(points_count);
        let field_name = format!("{name}_intensity");
        let intensity = create_field(setup, section, &field_name, points_count, element)?;
        setup.problem.set_swept(intensity.field);
        // The sum over all directions, which couples them, is an unknown of its own.
        let irradiation = setup.problem.add_field(&name, 1, element);
        setup.owners.add(irradiation, &section.name());
        setup.problem.restrict(irradiation, &intensity.domains);
        setup.problem.keep(irradiation);
        let is_heated = |id: &DomainId| heat.domains.contains(id);
        if let Some(cold) = intensity.domains.iter().find(|id| !is_heated(id)) {
            let cold = &setup.problem.mesh().domain_names()[cold.0];
            return failed(&format!("[heat] not active in \"{cold}\""));
        }
        let inner = Inner::new(format!("{name} directions"), 0, Kind::Directions, points);
        let equation = Equation::new(inner, intensity.field, functions);
        setup.define(&name, irradiation.value(0))?;
        let axes = 0..setup.problem.dimension();
        let flux = axes.map(|axis| {
            equation.total(|direction| {
                equation.inner.points[direction].0[axis] * intensity.field.value(direction)
            })
        });
        let flux: Vec<Expr> = flux.collect();
        setup.define_vector(&format!("{name}_q"), &flux)?;
        setup.output(&format!("{name}_q"), flux);
        setup.inner_unknowns.push(InnerUnknown {
            name,
            field: intensity.field,
            component_count: points_count,
            size: equation.size,
            is_carried: true,
        });
        media.push(Medium {
            intensity,
            irradiation,
            equation,
            absorption: Vec::new(),
            scattering: Vec::new(),
            index,
        });
    }
    Ok(media)
}

/// Adds the equations of all media, and what they supply to the heat.
pub(crate) fn add_media(
    setup: &mut Setup<'_>,
    media: &mut [Medium<'_>],
    heat: Option<&Active<'_>>,
    initial: &mut Vec<Initial>,
) -> Result<(), ModelError> {
    for medium in media {
        let heat = heat.expect("media require heat");
        let walls = medium.read(setup)?;
        medium.add_volume(setup, heat);
        medium.add_walls(setup, heat, &walls)?;
        // Radiation starts in equilibrium.
        if let Some(entry) = heat.section.peek("initial") {
            let start = entry.formula(&setup.given)?;
            let start = medium.black(&start);
            let count = medium.equation.functions.count();
            initial.push((medium.irradiation, 0, 4.0 * PI * &start));
            initial.extend((0..count).map(|i| (medium.intensity.field, i, start.clone())));
        }
    }
    Ok(())
}

impl Medium<'_> {
    /// The intensity in equilibrium with a temperature.
    fn black(&self, temperature: &Expr) -> Expr {
        self.index * self.index * STEFAN_BOLTZMANN / PI * temperature.pow(4.0)
    }

    /// Reads the properties of all domains, and returns what is at each boundary around them.
    fn read(&mut self, setup: &Setup<'_>) -> Result<Vec<(BoundaryId, Wall)>, ModelError> {
        let section = self.intensity.section;
        let mesh = setup.problem.mesh();
        let general = read_wall(setup, section)?;
        let [_, outer] = borders(setup, &self.intensity.domains);
        let mut special: Vec<(BoundaryId, Wall)> = Vec::new();
        let mut inside: Vec<(&Section, Vec<DomainId>)> = Vec::new();
        for part in setup.document.sections_below(&section.path) {
            let failed = |message: String| Err(ModelError::new(part.line, message));
            match setup.target(part)? {
                Target::Domains(domains) => {
                    let mut others = domains.iter();
                    if let Some(id) = others.find(|id| !self.intensity.domains.contains(id)) {
                        let name = &mesh.domain_names()[id.0];
                        return failed(format!("Radiation not active in \"{name}\""));
                    }
                    inside.push((part, domains));
                }
                Target::Boundaries(targets) => {
                    let Some(wall) = read_wall(setup, part)? else {
                        let message =
                            "without effect; available: emissivity, surroundings and symmetry";
                        return failed(format!("[{}] {message}", part.name()));
                    };
                    for id in targets {
                        let name = &mesh.boundary_names()[id.0];
                        if !outer.contains(&id) {
                            return failed(format!("Boundary \"{name}\" not around the medium"));
                        }
                        if special.iter().any(|(other, _)| *other == id) {
                            return failed(format!("Boundary \"{name}\": duplicate condition"));
                        }
                        special.push((id, wall.clone()));
                    }
                }
            }
        }
        for &domain in &self.intensity.domains {
            let own = inside.iter().filter(|(_, ids)| ids.contains(&domain));
            let sections: Vec<&Section> = own.map(|(part, _)| *part).chain([section]).collect();
            let read = |key: &str| -> Result<Expr, ModelError> {
                // That of a domain takes the place of the general one.
                let mut entries = sections.iter().filter_map(|section| section.get(key));
                let Some(entry) = entries.next() else {
                    return Ok(0.0.into());
                };
                // Every entry counts as used.
                entries.for_each(drop);
                let value = entry.formula(&setup.names)?;
                match constant(&value) {
                    Some(value) if value < 0.0 => Err(entry.error("Value ≥ 0 required")),
                    _ => Ok(value),
                }
            };
            self.absorption.push(read("absorption")?);
            self.scattering.push(read("scattering")?);
        }
        let mut walls = Vec::new();
        for id in outer {
            let own = special.iter().find(|(other, _)| *other == id);
            let Some(wall) = own.map(|(_, wall)| wall).or(general.as_ref()) else {
                let name = &mesh.boundary_names()[id.0];
                let message = format!(
                    "Boundary \"{name}\": \"emissivity\", \"surroundings\" or \"symmetry\" required"
                );
                return Err(ModelError::new(section.line, message));
            };
            walls.push((id, wall.clone()));
        }
        Ok(walls)
    }

    fn add_volume(&self, setup: &mut Setup<'_>, heat: &Active<'_>) {
        let dimension = setup.problem.dimension();
        let field = self.intensity.field;
        let emitted = self.black(&heat.field.value(0));
        let irradiation = self.irradiation.value(0);
        let sum = self.equation.total(|direction| field.value(direction));
        let mean = &irradiation / (4.0 * PI);
        let [between, _] = borders(setup, &self.intensity.domains);
        let coefficients = self.absorption.iter().zip(&self.scattering);
        for (&domain, (absorption, scattering)) in self.intensity.domains.iter().zip(coefficients) {
            let region = Region::Domain(domain);
            let test = self.irradiation.value_slot(0);
            setup.problem.add_term(region, test, &irradiation - &sum);
            let gain = |direction: usize| {
                let own = field.value(direction);
                absorption * (&emitted - &own) + scattering * (&mean - &own)
            };
            self.equation
                .add_each(setup, region, Part::Value, |direction| -gain(direction));
            for axis in 0..dimension {
                self.equation
                    .add_each(setup, region, Part::Derivative(axis), |direction| {
                        let along = self.equation.inner.points[direction].0[axis];
                        -along * field.value(direction)
                    });
            }
            let sides = between
                .iter()
                .map(|&boundary| Region::Side(boundary, domain));
            for region in [Region::InnerFacetsOf(domain)].into_iter().chain(sides) {
                self.equation
                    .add_each(setup, region, Part::Value, |direction| {
                        let along = self.along(dimension, direction);
                        along.max(&0.0.into()) * field.value(direction)
                            + along.min(&0.0.into()) * field.neighbor(direction)
                    });
            }
            let heating = absorption * (&irradiation - 4.0 * PI * &emitted);
            add_heat_source(&mut setup.problem, region, heat.field, &heating);
        }
    }

    /// The part of a direction along the normal of a facet.
    fn along(&self, dimension: usize, direction: usize) -> Expr {
        let along = &self.equation.inner.points[direction].0[..dimension];
        let along: Vec<Expr> = along.iter().map(|&part| part.into()).collect();
        through(&along)
    }

    /// Adds what leaves at each boundary, and heats opaque walls with it.
    fn add_walls(
        &self,
        setup: &mut Setup<'_>,
        heat: &Active<'_>,
        walls: &[(BoundaryId, Wall)],
    ) -> Result<(), ModelError> {
        let dimension = setup.problem.dimension();
        let field = self.intensity.field;
        let count = self.equation.functions.count();
        let along: Vec<Expr> = (0..count).map(|i| self.along(dimension, i)).collect();
        let zero = Expr::constant(0.0);
        let out = |i: usize| along[i].max(&zero);
        for (number, (boundary, wall)) in walls.iter().enumerate() {
            let outside: Vec<Expr> = match wall {
                Wall::Opaque(emissivity) => {
                    // Both sums are nearly π, and are the same for a direction and its opposite.
                    // With this one, exactly what a wall does not absorb returns.
                    let share = self.equation.total(out);
                    let arriving = self.equation.total(|i| out(i) * field.value(i));
                    let mut value = *emissivity * self.black(&heat.field.value(0));
                    if *emissivity < 1.0 {
                        let mean = self.add_mean(setup, (number, *boundary), &arriving, &share);
                        value = value + (1.0 - emissivity) * mean;
                    }
                    vec![value; count]
                }
                Wall::Open(temperature) => {
                    let black = self.black(temperature);
                    if self.index == 1.0 {
                        vec![black; count]
                    } else {
                        if dimension > 1 {
                            // Few directions are too inaccurate around that of total reflection.
                            let message =
                                "\"surroundings\" with a refractive index only supported in 1D";
                            let line = self.intensity.section.line;
                            return Err(ModelError::new(line, message));
                        }
                        let value = |i: usize| {
                            let cosine = self.equation.inner.points[i].0[0].abs();
                            let part = reflectance(self.index, cosine);
                            part * field.value(self.mirrored(i, 0)) + (1.0 - part) * &black
                        };
                        (0..count).map(value).collect()
                    }
                }
                Wall::Symmetry => {
                    let axis = self.axis_of(setup, *boundary)?;
                    let value = |i: usize| field.value(self.mirrored(i, axis));
                    (0..count).map(value).collect()
                }
            };
            let passing = |i: usize| out(i) * field.value(i) + along[i].min(&zero) * &outside[i];
            let leaving = self.equation.total(passing);
            for &domain in &self.intensity.domains {
                let region = Region::Side(*boundary, domain);
                self.equation.add_each(setup, region, Part::Value, passing);
                let supply = (field, *boundary, region, -&leaving);
                setup.supplies.push(supply);
                if matches!(wall, Wall::Opaque(_)) {
                    add_heat_source(&mut setup.problem, region, heat.field, &leaving);
                }
            }
        }
        Ok(())
    }

    /// Adds an unknown for the mean intensity that arrives at a boundary.
    ///
    /// Otherwise, each direction would depend on all others there. It does not have to be
    /// exact, because the heat of a wall follows from what really passes.
    fn add_mean(
        &self,
        setup: &mut Setup<'_>,
        (number, boundary): (usize, BoundaryId),
        arriving: &Expr,
        share: &Expr,
    ) -> Expr {
        /// Gives it a value where the boundary is not, and is a rounding error elsewhere.
        const REST: f64 = 1e-12;
        let section = self.intensity.section;
        let element = setup.problem.element(self.intensity.field);
        let name = format!("{}_arriving_{number}", section.path[1]);
        let problem = &mut setup.problem;
        let mean = problem.add_field(&name, 1, element);
        problem.restrict(mean, &self.intensity.domains);
        setup.owners.add(mean, &section.name());
        let slot = mean.value_slot(0);
        for &domain in &self.intensity.domains {
            let rest = REST * mean.value(0) / cell_size();
            problem.add_term(Region::Domain(domain), slot, rest);
            let difference = share * mean.value(0) - arriving;
            problem.add_term(Region::Side(boundary, domain), slot, difference);
        }
        mean.value(0)
    }

    /// The direction after a reflection at a plane perpendicular to an axis.
    fn mirrored(&self, direction: usize, axis: usize) -> usize {
        let points = &self.equation.inner.points;
        let mut target = points[direction].0;
        target[axis] = -target[axis];
        let distance = |i: usize| -> f64 {
            let parts = points[i].0.iter().zip(target);
            parts.map(|(a, b)| (a - b).powi(2)).sum()
        };
        let nearest = (0..points.len()).min_by(|&a, &b| distance(a).total_cmp(&distance(b)));
        nearest.expect("there are directions")
    }

    /// The axis to which a flat boundary is perpendicular.
    fn axis_of(&self, setup: &Setup<'_>, boundary: BoundaryId) -> Result<usize, ModelError> {
        let mesh = setup.problem.mesh();
        let facets = mesh.boundary_facets().iter();
        let mut axes = facets
            .filter(|facet| facet.boundary == boundary)
            .map(|facet| {
                let normal = perpendicular(&corners(setup, (facet.cell, facet.facet)));
                (0..3).find(|&axis| normal[axis].abs() > 1.0 - 1e-9)
            });
        let first = axes.next().flatten();
        match first {
            Some(axis) if axes.all(|other| other == first) => Ok(axis),
            _ => {
                let name = &mesh.boundary_names()[boundary.0];
                let message = format!(
                    "Boundary \"{name}\" must be a plane perpendicular to an axis for \"symmetry\""
                );
                Err(ModelError::new(self.intensity.section.line, message))
            }
        }
    }
}

fn read_wall(setup: &Setup<'_>, section: &Section) -> Result<Option<Wall>, ModelError> {
    let entries = ["emissivity", "surroundings", "symmetry"].map(|key| section.get(key));
    let mut given = entries.iter().flatten();
    if let (Some(_), Some(second)) = (given.next(), given.next()) {
        return Err(second.error("Only one of \"emissivity\", \"surroundings\", \"symmetry\""));
    }
    Ok(match entries {
        [Some(entry), ..] => Some(Wall::Opaque(emissivity(setup, entry)?)),
        [_, Some(entry), _] => Some(Wall::Open(surroundings(setup, entry)?)),
        [.., Some(_)] => Some(Wall::Symmetry),
        _ => None,
    })
}

fn surroundings(setup: &Setup<'_>, entry: &Entry) -> Result<Expr, ModelError> {
    let value = entry.formula(&setup.given)?;
    match constant(&value) {
        Some(value) if value < 0.0 => Err(entry.error("Value ≥ 0 required")),
        _ => Ok(value),
    }
}
