//! Heat radiation in media that absorb, emit and scatter it, such as hot gases, glass or foam.
//!
//! The intensity in each direction `s` follows from
//! `div(s I) = absorption (n² σ T⁴/π - I) + scattering (mean(I) - I)`. What passes the surface of a
//! cell is the same for the radiation and for the heat of a wall, so that no heat is lost, however
//! coarse the mesh is.

use std::f64::consts::PI;

use weakform_fem::{Element, Field, Region, cell_size};
use weakform_mesh::{BoundaryId, DomainId};
use weakform_physics::{
    STEFAN_BOLTZMANN, add_heat_source, black_part, directions_around, directions_inside,
    reflectance,
};
use weakform_symbolic::{Expr, Part, Symbol, sum as sum_of};

use crate::ModelError;
use crate::document::{Entry, Section};
use crate::formula::{Names, constant, split_list};
use crate::inner::{Functions, Inner, Kind};
use crate::inner_equation::{Equation, borders, through};
use crate::physics::{Active, Initial, StudyKind, create_field};
use crate::radiation::{corners, perpendicular};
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
    /// Which part of all wavelengths this is.
    band: usize,
    shares: Shares,
    /// The field to which results assign what boundaries supply to all bands.
    supplied: Field,
    /// What directions lose to others around the axis, see [`weakform_physics::Around`].
    turning: Option<Vec<Vec<(usize, f64)>>>,
}

/// How the radiation of black bodies is divided into parts with different properties.
#[derive(Clone)]
enum Shares {
    All,
    /// The wavelengths between two bands each, ascending.
    Bands(Vec<f64>),
    /// Gray gases whose parts depend on the temperature, given by formulas. These are only known
    /// after [`Medium::read`].
    Weights(usize, Vec<Expr>),
}

impl Shares {
    fn count(&self) -> usize {
        match self {
            Shares::All => 1,
            Shares::Bands(limits) => limits.len() + 1,
            Shares::Weights(count, _) => *count,
        }
    }
}

/// Reads what divides the wavelengths.
fn read_bands(setup: &Setup<'_>, section: &Section) -> Result<Shares, ModelError> {
    /// More than this are hardly affordable.
    const MOST: usize = 12;
    let shares = match [section.get("bands"), section.get("weights")] {
        [None, None] => Shares::All,
        [Some(_), Some(entry)] => return Err(entry.error("Not compatible with \"bands\"")),
        [Some(entry), None] => {
            let limits = entry.numbers(&setup.given, split_list(&entry.value).len())?;
            let ascends = limits.windows(2).all(|pair| pair[0] < pair[1]);
            if !ascends || limits[0] <= 0.0 {
                return Err(entry.error("Ascending wavelengths > 0 required"));
            }
            Shares::Bands(limits)
        }
        [None, Some(entry)] => Shares::Weights(split_list(&entry.value).len(), Vec::new()),
    };
    if shares.count() > MOST {
        return Err(ModelError::new(
            section.line,
            format!("At most {MOST} bands supported"),
        ));
    }
    Ok(shares)
}

/// One of several values, or the only one for all bands.
fn of_band(
    entry: &Entry,
    names: &Names,
    (band, count): (usize, usize),
) -> Result<Expr, ModelError> {
    match split_list(&entry.value).len() {
        1 => entry.formula(names),
        _ => Ok(entry.formulas(names, count)?.swap_remove(band)),
    }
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
        let shares = read_bands(setup, section)?;
        let around = setup.is_axisymmetric().then(|| directions_around(count));
        let points = match &around {
            Some(around) => around.directions.clone(),
            None => directions_inside(setup.problem.dimension(), count, index),
        };
        let points_count = points.len();
        let mut fluxes = vec![Expr::constant(0.0); setup.problem.dimension()];
        let mut total = Expr::constant(0.0);
        let mut supplied = None;
        for band in 0..shares.count() {
            let is_single = shares.count() == 1;
            let label = match is_single {
                true => name.clone(),
                false => format!("{name}_{}", band + 1),
            };
            let functions = Functions::Single(points_count);
            let field_name = format!("{label}_intensity");
            let intensity = create_field(setup, section, &field_name, points_count, element)?;
            let supplied = *supplied.get_or_insert(intensity.field);
            match &around {
                Some(around) => {
                    let groups = around.groups.clone();
                    setup.problem.set_swept_in_groups(intensity.field, groups);
                }
                None => setup.problem.set_swept(intensity.field),
            }
            // The sum over all directions, which couples them, is an unknown of its own.
            let irradiation = setup.problem.add_field(&label, 1, element);
            setup.owners.add(irradiation, &section.name());
            setup.problem.restrict(irradiation, &intensity.domains);
            setup.problem.keep(irradiation);
            let is_heated = |id: &DomainId| heat.domains.contains(id);
            if let Some(cold) = intensity.domains.iter().find(|id| !is_heated(id)) {
                let cold = &setup.problem.mesh().domain_names()[cold.0];
                return failed(&format!("[heat] not active in \"{cold}\""));
            }
            let directions = format!("{name} directions");
            let inner = Inner::new(directions, 0, Kind::Directions, points.clone());
            let equation = Equation::new(inner, intensity.field, functions);
            for (axis, flux) in fluxes.iter_mut().enumerate() {
                *flux = &*flux
                    + equation.total(|direction| {
                        equation.inner.points[direction].0[axis] * intensity.field.value(direction)
                    });
            }
            total = total + irradiation.value(0);
            if !is_single {
                setup.define(&label, irradiation.value(0))?;
            }
            if band == 0 {
                setup.inner_unknowns.push(InnerUnknown {
                    name: name.clone(),
                    field: supplied,
                    component_count: points_count,
                    size: equation.size,
                    is_carried: true,
                });
            }
            media.push(Medium {
                intensity,
                irradiation,
                equation,
                absorption: Vec::new(),
                scattering: Vec::new(),
                index,
                band,
                shares: shares.clone(),
                supplied,
                turning: around.as_ref().map(|around| around.turning.clone()),
            });
        }
        setup.define(&name, total.clone())?;
        if shares.count() > 1 {
            setup.output(&name, vec![total]);
        }
        setup.define_vector(&format!("{name}_q"), &fluxes)?;
        setup.output(&format!("{name}_q"), fluxes);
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
        let walls = medium.read(setup, heat)?;
        medium.add_volume(setup, heat);
        medium.add_walls(setup, heat, &walls)?;
        // Radiation starts in equilibrium.
        if let Some(entry) = heat.section.peek("initial") {
            let start = entry.formula(&setup.given)?;
            let start = medium.black(heat, &start);
            let count = medium.equation.functions.count();
            initial.push((medium.irradiation, 0, 4.0 * PI * &start));
            initial.extend((0..count).map(|i| (medium.intensity.field, i, start.clone())));
        }
    }
    Ok(())
}

impl Medium<'_> {
    /// The intensity in equilibrium with a temperature, in this band.
    fn black(&self, heat: &Active<'_>, temperature: &Expr) -> Expr {
        let all = self.index * self.index * STEFAN_BOLTZMANN / PI * temperature.pow(4.0);
        let share = match &self.shares {
            Shares::All => return all,
            Shares::Bands(limits) => {
                let below = |limit: Option<&f64>, other: f64| match limit {
                    Some(&wavelength) => black_part(wavelength, temperature),
                    None => other.into(),
                };
                let start = self.band.checked_sub(1).map(|band| &limits[band]);
                below(limits.get(self.band), 1.0) - below(start, 0.0)
            }
            Shares::Weights(_, weights) => {
                let own = Symbol::Field(heat.field.value_slot(0));
                weights[self.band]
                    .substitute(&|symbol| (symbol == own).then(|| temperature.clone()))
            }
        };
        all * share
    }

    fn read_weights(&mut self, setup: &Setup<'_>, heat: &Active<'_>) -> Result<(), ModelError> {
        let Shares::Weights(count, weights) = &mut self.shares else {
            return Ok(());
        };
        let entry = self.intensity.section.require("weights")?;
        *weights = entry.formulas(&setup.names, *count)?;
        // At some temperatures, if they depend on nothing else.
        let own = Symbol::Field(heat.field.value_slot(0));
        for temperature in [500.0, 1000.0, 2000.0] {
            let at = |weight: &Expr| {
                let known = |symbol| (symbol == own).then(|| Expr::constant(temperature));
                constant(&weight.substitute(&known))
            };
            let sum: Option<f64> = weights.iter().map(at).sum();
            if let Some(sum) = sum.filter(|sum| (sum - 1.0).abs() > 0.01) {
                let message = format!("Sum of weights at {temperature} K is {sum:.3} instead of 1");
                return Err(entry.error(message));
            }
        }
        Ok(())
    }

    /// Reads the properties of all domains, and returns what is at each boundary around them.
    fn read(
        &mut self,
        setup: &Setup<'_>,
        heat: &Active<'_>,
    ) -> Result<Vec<(BoundaryId, Wall)>, ModelError> {
        self.read_weights(setup, heat)?;
        let section = self.intensity.section;
        let band = (self.band, self.shares.count());
        let mesh = setup.problem.mesh();
        let general = read_wall(setup, section, band)?;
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
                    let Some(wall) = read_wall(setup, part, band)? else {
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
                let value = of_band(entry, &setup.names, band)?;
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
            // Nothing passes the axis, which has no area.
            if setup.is_axisymmetric() && is_on_axis(setup, id) {
                continue;
            }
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
        let emitted = self.black(heat, &heat.field.value(0));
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
            if let Some(turning) = &self.turning {
                let distance = Expr::coordinate(0);
                self.equation
                    .add_each(setup, region, Part::Value, |direction| {
                        let losses = turning[direction].iter();
                        let losses = losses.map(|&(other, factor)| factor * field.value(other));
                        sum_of(losses) / &distance
                    });
            }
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
                    let mut value = *emissivity * self.black(heat, &heat.field.value(0));
                    if *emissivity < 1.0 {
                        let mean = self.add_mean(setup, (number, *boundary), &arriving, &share);
                        value = value + (1.0 - emissivity) * mean;
                    }
                    vec![value; count]
                }
                Wall::Open(temperature) => {
                    let black = self.black(heat, temperature);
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
                let supply = (self.supplied, *boundary, region, -&leaving);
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
        let name = format!("{}_{}_arriving_{number}", section.path[1], self.band + 1);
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
        // Around an axis, only planes across it are flat.
        let is_flat = first != Some(0) || !setup.is_axisymmetric();
        match first {
            Some(axis) if is_flat && axes.all(|other| other == first) => Ok(axis),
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

/// Whether a boundary is a part of the axis of a model with axial symmetry.
fn is_on_axis(setup: &Setup<'_>, boundary: BoundaryId) -> bool {
    let mesh = setup.problem.mesh();
    let facets = mesh.boundary_facets().iter();
    let mut facets = facets.filter(|facet| facet.boundary == boundary);
    let size = mesh.vertices().iter().map(|vertex| vertex[0].abs());
    let size = size.fold(0.0, f64::max);
    facets.all(|facet| {
        let corners = corners(setup, (facet.cell, facet.facet));
        corners.iter().all(|corner| corner[0].abs() <= 1e-9 * size)
    })
}

fn read_wall(
    setup: &Setup<'_>,
    section: &Section,
    band: (usize, usize),
) -> Result<Option<Wall>, ModelError> {
    let entries = ["emissivity", "surroundings", "symmetry"].map(|key| section.get(key));
    let mut given = entries.iter().flatten();
    if let (Some(_), Some(second)) = (given.next(), given.next()) {
        return Err(second.error("Only one of \"emissivity\", \"surroundings\", \"symmetry\""));
    }
    Ok(match entries {
        [Some(entry), ..] => {
            let value = of_band(entry, &setup.given, band)?;
            match constant(&value).filter(|value| (0.0..=1.0).contains(value)) {
                Some(value) => Some(Wall::Opaque(value)),
                None => return Err(entry.error("Valid range: 0 to 1")),
            }
        }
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
