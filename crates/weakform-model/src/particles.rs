//! The sections `[particles.NAME]`: charged particles, drops and dust that fly through fields.
//!
//! A number of points stands for a steady stream of particles. What they carry and lose on
//! their way acts on the fields again, so that both are computed in turn.

use std::sync::{Arc, Mutex, PoisonError};

use weakform_fem::tracks::{End, Event, Motion, Start, Track, own};
use weakform_fem::{Element, Field, Mixing, Problem, Region, State};
use weakform_mesh::{BoundaryId, DomainId, Mesh, Point, facet_vertices};
use weakform_physics::add_source;
use weakform_symbolic::{Expr, Symbol, sum};

use crate::document::{Entry, Section};
use crate::formula::{Names, constant};
use crate::physics::{Active, MovingConductors, no_condition};
use crate::setup::{Setup, Target, is_name, magnitude};
use crate::{ModelError, failed};

/// Constant of Boltzmann in J/K (CODATA).
const BOLTZMANN: f64 = 1.380_649e-23;
const LIGHT_SPEED: f64 = 299_792_458.0;
/// Components of a velocity, which has three even if the model has fewer.
const SPEEDS: usize = 3;

/// Particles of one kind.
pub(crate) struct Particles {
    pub name: String,
    motion: Motion,
    releases: Vec<Release>,
    mass: f64,
    energy: Expr,
    /// Number of particles per volume.
    density: Field,
    /// The force on the fluid per volume.
    drag: Option<Field>,
    /// The energy that arrives per area on some boundaries.
    heating: Option<(Field, Vec<Region>)>,
    /// The solution for a state, which several results need.
    known: Mutex<Option<(State, Arc<Vec<Track>>)>>,
}

/// Particles as they are created, before their laws are known.
pub(crate) struct ActiveParticles<'a> {
    pub section: &'a Section,
    name: String,
    domains: Vec<DomainId>,
    density: Field,
}

/// Where particles begin.
struct Release {
    place: Place,
    count: usize,
    /// Particles per time and area or volume, or all of them per time.
    flux: Expr,
    is_total: bool,
    velocity: Velocity,
    temperature: f64,
    /// Half of the angle of a cone, in radians.
    spread: f64,
}

enum Place {
    /// Facets, given by a cell and the number of the facet there.
    Facets(Vec<(usize, usize)>),
    Cells(Vec<usize>),
    Point(Point),
}

enum Velocity {
    /// Components along the axes of the model.
    Vector(Vec<Expr>),
    /// Away from the boundary.
    Normal(Expr),
}

/// A part of what is released, before the number of particles is known.
struct Candidate {
    cell: usize,
    position: Point,
    normal: Point,
    /// The area or volume that it stands for.
    size: f64,
}

/// Quasi-random numbers between 0 and 1.
fn halton(mut index: usize, base: usize) -> f64 {
    let (mut result, mut part) = (0.0, 1.0);
    while index > 0 {
        part /= base as f64;
        result += part * (index % base) as f64;
        index /= base;
    }
    result
}

fn dot(a: Point, b: Point) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: Point, b: Point) -> Point {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn scaled(a: Point, factor: f64) -> Point {
    a.map(|x| factor * x)
}

fn added(a: Point, b: Point) -> Point {
    std::array::from_fn(|i| a[i] + b[i])
}

/// Two directions at right angles to a unit vector and to each other. In a plane, the first one
/// lies in it.
fn around(normal: Point, dimension: usize) -> [Point; 2] {
    let first = if dimension < 3 {
        cross([0.0, 0.0, 1.0], normal)
    } else {
        let smallest = (0..3).min_by(|&a, &b| normal[a].abs().total_cmp(&normal[b].abs()));
        let mut axis = [0.0; 3];
        axis[smallest.expect("three axes")] = 1.0;
        let first = cross(axis, normal);
        scaled(first, 1.0 / dot(first, first).sqrt())
    };
    [first, cross(normal, first)]
}

/// The kinetic energy of a particle.
fn kinetic_energy(mass: f64, is_relativistic: bool) -> Expr {
    let square = sum((0..SPEEDS).map(|axis| own(axis).pow(2.0)));
    if !is_relativistic {
        return mass / 2.0 * square;
    }
    let root = (1.0 - &square / LIGHT_SPEED.powi(2)).sqrt();
    // Without a difference of nearly equal numbers at low speeds
    mass * square / (&root * (1.0 + &root))
}

/// The names of the velocity of particles, and of what else belongs to one of them.
fn own_names(setup: &Setup<'_>, name: &str, energy: &Expr) -> Vec<(String, Expr)> {
    let mut axes: Vec<&str> = setup.axes().to_vec();
    let all: &[&str] = match setup.is_axisymmetric() {
        true => &["r", "z", "phi"],
        false => &["x", "y", "z"],
    };
    axes.extend(&all[axes.len()..]);
    let speeds: Vec<Expr> = (0..SPEEDS).map(own).collect();
    let mut names: Vec<(String, Expr)> = Vec::new();
    for (axis, value) in axes.iter().zip(&speeds) {
        names.push((format!("{name}_v{axis}"), value.clone()));
    }
    let speed = magnitude(&speeds);
    names.push((format!("{name}_energy"), energy.clone()));
    names.push((format!("{name}_speed"), speed));
    names
}

pub(crate) fn create_particles<'a>(
    setup: &mut Setup<'a>,
) -> Result<Vec<ActiveParticles<'a>>, ModelError> {
    let mut all = Vec::new();
    for section in setup.document.subsections("particles") {
        let name = section.path[1].clone();
        if !is_name(&name) {
            let message = format!("Invalid name of particles: \"{name}\"");
            return Err(ModelError::new(section.line, message));
        }
        if setup.problem.mesh().is_surface() {
            return Err(ModelError::new(section.line, "Particles require a volume"));
        }
        let domains = setup.active_domains(section)?;
        let density = setup
            .problem
            .add_field(&format!("{name}_density"), 1, Element::Linear);
        if !setup.is_everywhere(&domains) {
            setup.problem.restrict(density, &domains);
        }
        setup.define(&name, density.value(0))?;
        setup.output(&name, vec![density.value(0)]);
        setup.own(&section.name());
        all.push(ActiveParticles {
            section,
            name,
            domains,
            density,
        });
    }
    Ok(all)
}

/// The physics that particles feel and act on.
pub(crate) struct Feelings<'a> {
    pub potential: Option<&'a Active<'a>>,
    pub fluids: MovingConductors<'a>,
    pub heat: Option<&'a Active<'a>>,
}

pub(crate) fn add_particles(
    setup: &mut Setup<'_>,
    active: &ActiveParticles<'_>,
    others: &Feelings<'_>,
) -> Result<Particles, ModelError> {
    let section = active.section;
    let number = |key: &str| -> Result<Option<f64>, ModelError> {
        section
            .get(key)
            .map(|entry| entry.number(&setup.given))
            .transpose()
    };
    let positive = |key: &str| -> Result<Option<f64>, ModelError> {
        section
            .get(key)
            .map(|entry| entry.positive(&setup.given))
            .transpose()
    };
    let diameter = positive("diameter")?;
    let own_density = positive("density")?;
    let volume = diameter.map(|d| std::f64::consts::PI / 6.0 * d.powi(3));
    let mass = match (positive("mass")?, own_density.zip(volume)) {
        (Some(mass), _) => mass,
        (None, Some((density, volume))) => density * volume,
        (None, None) => {
            let message = "\"mass\" required, or \"diameter\" and \"density\"";
            return Err(ModelError::new(section.line, message));
        }
    };
    let charge = number("charge")?.unwrap_or(0.0);
    let longest = positive("longest_time")?.unwrap_or(f64::INFINITY);

    // Formulas may contain what belongs to a single particle.
    let relativistic = section.get("relativistic");
    relativistic.map_or(Ok(()), Entry::switch)?;
    let is_relativistic = relativistic.is_some();
    let energy = kinetic_energy(mass, is_relativistic);
    let own_names = own_names(setup, &active.name, &energy);
    let mut names = setup.names.clone();
    names.extend(own_names.iter().cloned());
    let dimension = setup.problem.dimension();
    let speeds: Vec<Expr> = (0..SPEEDS).map(own).collect();
    let mut force: Vec<Expr> = vec![0.0.into(); SPEEDS];
    if let Some(entry) = section.get("force") {
        for (sum, value) in force.iter_mut().zip(entry.formulas(&names, dimension)?) {
            *sum = value;
        }
    }
    let all_axes: [&str; SPEEDS] = match setup.is_axisymmetric() {
        true => ["r", "z", "phi"],
        false => ["x", "y", "z"],
    };
    let of_field = |prefix: &str| -> Vec<Expr> {
        let known = |axis: &&str| setup.names.get(&format!("{prefix}{axis}")).cloned();
        all_axes
            .iter()
            .map(|axis| known(axis).unwrap_or(0.0.into()))
            .collect()
    };
    if charge != 0.0 {
        let electric = of_field("E");
        let magnetic = match section.get("magnetic_field") {
            Some(entry) => entry.formulas(&names, SPEEDS)?,
            None => of_field("B"),
        };
        // The axes r, z and phi are a left-handed system.
        let hand = if setup.is_axisymmetric() {
            -charge
        } else {
            charge
        };
        for i in 0..SPEEDS {
            let (j, k) = ((i + 1) % SPEEDS, (i + 2) % SPEEDS);
            let turning = &speeds[j] * &magnetic[k] - &speeds[k] * &magnetic[j];
            force[i] = &force[i] + charge * &electric[i] + hand * turning;
        }
    } else if let Some(entry) = section.get("magnetic_field") {
        return Err(entry.error("Requires \"charge\""));
    }

    // Friction and the weight of the fluid that a particle displaces
    let mut drag: Vec<(DomainId, Vec<Expr>)> = Vec::new();
    let mut displaced = Vec::new();
    for &domain in &active.domains {
        let Some((velocity, diameter)) = others.fluids.velocity(domain).zip(diameter) else {
            continue;
        };
        let density = match others.fluids.is_gas(domain) {
            true => setup.names["rho"].clone(),
            false => setup.property(domain, "density")?,
        };
        let viscosity = setup.property(domain, "viscosity")?;
        let mut velocity = velocity;
        velocity.resize(SPEEDS, 0.0.into());
        let differences = velocity.iter().zip(&speeds).map(|(fluid, own)| fluid - own);
        let differences: Vec<Expr> = differences.collect();
        let number = &density * diameter * magnitude(&differences) / &viscosity;
        let factor = 3.0 * std::f64::consts::PI * diameter * &viscosity * drag_factor(&number);
        let parts = differences.iter().map(|difference| &factor * difference);
        drag.push((domain, parts.collect()));
        displaced.push((domain, density * volume.unwrap_or(0.0)));
    }
    let friction = setup.piecewise_vector(&drag);
    for (sum, part) in force.iter_mut().zip(&friction) {
        *sum = &*sum + part;
    }
    if let Some(entry) = section.get("gravity") {
        let gravity = entry.formulas(&setup.given, dimension)?;
        let displaced = match displaced.is_empty() {
            true => 0.0.into(),
            false => setup.piecewise(&displaced),
        };
        for (sum, value) in force.iter_mut().zip(gravity) {
            *sum = &*sum + (mass - &displaced) * value;
        }
    }

    let mut rates: Vec<Expr> = match is_relativistic {
        false => force.iter().map(|force| force / mass).collect(),
        true => {
            let power = sum(force.iter().zip(&speeds).map(|(f, v)| f * v));
            let square = sum(speeds.iter().map(|v| v * v)) / LIGHT_SPEED.powi(2);
            let factor = (1.0 - square).sqrt() / mass;
            let along = power / LIGHT_SPEED.powi(2);
            let parts = force.iter().zip(&speeds);
            parts.map(|(f, v)| &factor * (f - &along * v)).collect()
        }
    };
    if setup.is_axisymmetric() {
        let radius = Expr::coordinate(0);
        rates[0] = &rates[0] + speeds[2].pow(2.0) / &radius;
        rates[2] = &rates[2] - &speeds[0] * &speeds[2] / radius;
    }

    let mut motion = Motion {
        domains: active.domains.clone(),
        velocity: speeds[..dimension].to_vec(),
        rates,
        speeds: SPEEDS,
        limits: Vec::new(),
        deposits: vec![1.0.into()],
        events: Vec::new(),
        tolerance: 1e-7,
        longest,
    };
    let mut releases = Vec::new();
    for part in setup.document.sections_below(&section.path) {
        if let Some(release) = read_release(setup, active, part, charge)? {
            releases.push(release);
        }
        read_events(setup, active, part, &names, &mut motion.events)?;
    }
    if releases.is_empty() {
        let message = format!(
            "[{}]: \"rate\", \"flux\" or \"current\" required",
            section.name()
        );
        return Err(ModelError::new(section.line, message));
    }

    // What the particles do to the fields
    if charge != 0.0
        && let Some(electric) = others.potential
    {
        for &domain in active
            .domains
            .iter()
            .filter(|id| electric.domains.contains(id))
        {
            let supply = charge * active.density.value(0);
            add_source(
                &mut setup.problem,
                Region::Domain(domain),
                electric.field,
                &supply,
            );
        }
    }
    let mut drag_field = None;
    if !drag.is_empty() {
        let field =
            setup
                .problem
                .add_field(&format!("{}_drag", active.name), dimension, Element::Linear);
        if !setup.is_everywhere(&active.domains) {
            setup.problem.restrict(field, &active.domains);
        }
        let force: Vec<Expr> = (0..dimension).map(|axis| field.value(axis)).collect();
        for (domain, _) in &drag {
            others.fluids.add_force(setup, *domain, &force);
        }
        let lost = friction.iter().take(dimension).map(|part| -part);
        motion.deposits.extend(lost);
        drag_field = Some(field);
    }
    let heating = match others.heat {
        Some(heat) => add_heating(setup, active, heat),
        None => None,
    };
    setup.own(&section.name());
    setup.particle_names.push((active.name.clone(), own_names));
    Ok(Particles {
        name: active.name.clone(),
        motion,
        releases,
        mass,
        energy,
        density: active.density,
        drag: drag_field,
        heating,
        known: Mutex::default(),
    })
}

/// The friction of a sphere compared to that in a very slow flow, by its Reynolds number, and with
/// the constant coefficient of fast flows.
fn drag_factor(number: &Expr) -> Expr {
    let number = &(number.pow(2.0) + 1e-20).sqrt();
    let slow = 1.0 + 0.15 * number.pow(0.687);
    slow.max(&(0.44 / 24.0 * number))
}

/// Lets arriving particles heat the surfaces of bodies whose temperature is computed.
fn add_heating(
    setup: &mut Setup<'_>,
    active: &ActiveParticles<'_>,
    heat: &Active<'_>,
) -> Option<(Field, Vec<Region>)> {
    let mesh = setup.problem.mesh();
    let mut regions: Vec<Region> = Vec::new();
    for facet in mesh.boundary_facets() {
        let sides: Vec<DomainId> = mesh
            .facet_sides(facet)
            .map(|(cell, _)| mesh.cell_domain(cell))
            .collect();
        let is_reached = sides.iter().any(|side| active.domains.contains(side));
        let warm = sides.iter().find(|side| {
            // The body behind the surface comes first.
            heat.domains.contains(side) && (sides.len() == 1 || !active.domains.contains(side))
        });
        let warm = warm.or(sides.iter().find(|side| heat.domains.contains(side)));
        if let Some(&warm) = warm.filter(|_| is_reached) {
            let region = Region::Side(facet.boundary, warm);
            if !regions.contains(&region) {
                regions.push(region);
            }
        }
    }
    if regions.is_empty() {
        return None;
    }
    let name = format!("{}_heating", active.name);
    let field = setup.problem.add_field(&name, 1, Element::Linear);
    for &region in &regions {
        add_source(&mut setup.problem, region, heat.field, &field.value(0));
    }
    Some((field, regions))
}

fn read_events(
    setup: &Setup<'_>,
    active: &ActiveParticles<'_>,
    section: &Section,
    names: &Names,
    events: &mut Vec<(BoundaryId, Event)>,
) -> Result<(), ModelError> {
    let kinds = ["bounce", "absorbs"].map(|key| section.get(key));
    let event = match kinds {
        [None, None] => {
            let known = ["rate", "flux", "current"];
            if known.iter().all(|key| section.get(key).is_none()) {
                let entries = "rate, flux, current, bounce and absorbs";
                return Err(no_condition(section, entries));
            }
            return Ok(());
        }
        [Some(_), Some(entry)] => return Err(entry.error("Not compatible with \"bounce\"")),
        [None, Some(entry)] => {
            entry.switch()?;
            Event::Ends
        }
        [Some(entry), None] => {
            let share = entry.formula(names)?;
            let dimension = setup.problem.dimension();
            let along = sum((0..dimension).map(|axis| own(axis) * Expr::normal(axis)));
            let after = (0..SPEEDS).map(|axis| match axis < dimension {
                true => own(axis) - (1.0 + &share) * &along * Expr::normal(axis),
                false => own(axis),
            });
            Event::Returns(after.collect())
        }
    };
    let entry = kinds.into_iter().flatten().next().expect("one of them");
    let target = setup.target(section)?;
    for &boundary in crate::physics::boundaries(entry, &target)? {
        setup.sides(section.line, boundary, &active.domains)?;
        events.push((boundary, event.clone()));
    }
    Ok(())
}

fn read_release(
    setup: &Setup<'_>,
    active: &ActiveParticles<'_>,
    section: &Section,
    charge: f64,
) -> Result<Option<Release>, ModelError> {
    let given = &setup.given;
    let kinds = ["rate", "flux", "current"].map(|key| section.get(key));
    let mut found = kinds.iter().flatten();
    let Some(entry) = found.next() else {
        return Ok(None);
    };
    if let Some(other) = found.next() {
        return Err(other.error(format!("Not compatible with \"{}\"", entry.key)));
    }
    let is_total = entry.key != "flux";
    let mut flux = entry.formula(match is_total {
        true => given,
        false => &setup.names,
    })?;
    if entry.key == "current" {
        if charge == 0.0 {
            return Err(entry.error("Requires \"charge\""));
        }
        flux = flux / charge.abs();
    }
    let mesh = setup.problem.mesh();
    let place = match section.get("position") {
        Some(entry) => {
            if !is_total {
                return Err(entry.error("Requires \"rate\" or \"current\""));
            }
            let mut point = [0.0; 3];
            for (x, value) in point.iter_mut().zip(entry.formulas(given, mesh.axes())?) {
                *x = constant(&value).ok_or_else(|| entry.error("Constant values required"))?;
            }
            Place::Point(point)
        }
        None => match setup.target(section)? {
            Target::Boundaries(boundaries) => {
                let facets = mesh.boundary_facets().iter();
                let facets = facets.filter(|facet| boundaries.contains(&facet.boundary));
                let facets = facets.filter_map(|facet| {
                    let mut sides = mesh.facet_sides(facet);
                    sides.find(|(cell, _)| active.domains.contains(&mesh.cell_domain(*cell)))
                });
                Place::Facets(facets.collect())
            }
            Target::Domains(domains) => {
                let is_here = |id: &DomainId| domains.contains(id) && active.domains.contains(id);
                let cells = (0..mesh.cell_count()).filter(|&cell| is_here(&mesh.cell_domain(cell)));
                Place::Cells(cells.collect())
            }
        },
    };
    if matches!(&place, Place::Facets(places) if places.is_empty())
        || matches!(&place, Place::Cells(places) if places.is_empty())
    {
        return Err(ModelError::new(
            section.line,
            "Not adjacent to the domains of the particles",
        ));
    }
    let is_on_facets = matches!(place, Place::Facets(_));
    let velocity = match (section.get("velocity"), section.get("speed")) {
        (Some(_), Some(entry)) => return Err(entry.error("Not compatible with \"velocity\"")),
        (Some(entry), None) => {
            let count = entry.value.split(',').count();
            let count = if count == SPEEDS { SPEEDS } else { mesh.axes() };
            Velocity::Vector(entry.formulas(&setup.names, count)?)
        }
        (None, Some(entry)) if !is_on_facets => {
            return Err(entry.error("Only available on boundaries; \"velocity\" required"));
        }
        (None, Some(entry)) => Velocity::Normal(entry.formula(&setup.names)?),
        (None, None) if is_on_facets => Velocity::Normal(0.0.into()),
        (None, None) => Velocity::Vector(vec![0.0.into(); mesh.axes()]),
    };
    let temperature = match section.get("temperature") {
        Some(entry) => entry.positive(given)?,
        None => 0.0,
    };
    let spread = match section.get("spread") {
        Some(entry) => entry.positive(given)?.to_radians(),
        None => 0.0,
    };
    let count = match section.get("count") {
        Some(entry) => entry.count(given)?,
        None if matches!(place, Place::Point(_)) && temperature + spread == 0.0 => 1,
        None => 200,
    };
    Ok(Some(Release {
        place,
        count,
        flux,
        is_total,
        velocity,
        temperature,
        spread,
    }))
}

/// The size of a simplex without the factor for the way around an axis.
fn size_of(points: &[Point]) -> f64 {
    let from = |i: usize| added(points[i], scaled(points[0], -1.0));
    match points.len() {
        1 => 1.0,
        2 => dot(from(1), from(1)).sqrt(),
        3 => {
            let normal = cross(from(1), from(2));
            dot(normal, normal).sqrt() / 2.0
        }
        _ => dot(from(1), cross(from(2), from(3))).abs() / 6.0,
    }
}

/// Evenly distributed points in a simplex for numbers between 0 and 1.
fn shares(corners: usize, [a, b, c]: [f64; 3]) -> Vec<f64> {
    match corners {
        1 => vec![1.0],
        2 => vec![1.0 - a, a],
        3 => {
            let root = a.sqrt();
            vec![1.0 - root, root * (1.0 - b), root * b]
        }
        _ => {
            let (first, second) = (a.cbrt(), b.sqrt());
            vec![
                1.0 - first,
                first * (1.0 - second),
                first * second * (1.0 - c),
                first * second * c,
            ]
        }
    }
}

impl Release {
    /// Spreads points evenly over the area or volume.
    fn candidates(&self, problem: &Problem) -> Result<Vec<Candidate>, ModelError> {
        let mesh = problem.mesh();
        let is_axisymmetric = problem.coordinates() == weakform_fem::Coordinates::Axisymmetric;
        // Corners by their number within the cell
        let parts: Vec<(usize, Vec<usize>, Point)> = match &self.place {
            Place::Point(point) => {
                let cell = problem.cell_with(*point);
                let cell = cell.ok_or_else(|| {
                    ModelError::general("Position of released particles outside the model")
                })?;
                let candidate = |_| Candidate {
                    cell,
                    position: *point,
                    normal: [1.0, 0.0, 0.0],
                    size: 1.0 / self.count as f64,
                };
                return Ok((0..self.count).map(candidate).collect());
            }
            Place::Facets(facets) => {
                let part = |&(cell, facet): &(usize, usize)| {
                    let corners = facet_vertices(mesh.dimension(), facet).to_vec();
                    (
                        cell,
                        corners,
                        scaled(mesh.facet_normal(cell, facet).0, -1.0),
                    )
                };
                facets.iter().map(part).collect()
            }
            Place::Cells(cells) => {
                let corners: Vec<usize> = (0..=mesh.dimension()).collect();
                let part = |&cell: &usize| (cell, corners.clone(), [1.0, 0.0, 0.0]);
                cells.iter().map(part).collect()
            }
        };
        let mut sums = vec![0.0];
        for (cell, corners, _) in &parts {
            let points = corner_points(mesh, *cell, corners);
            let mut size = size_of(&points);
            if is_axisymmetric {
                let radius = points.iter().map(|p| p[0]).sum::<f64>() / points.len() as f64;
                size *= std::f64::consts::TAU * radius;
            }
            sums.push(sums.last().expect("there is a first one") + size);
        }
        let total = *sums.last().expect("there is a first one");
        let candidate = |index: usize| {
            let place = (index as f64 + 0.5) / self.count as f64 * total;
            let part = sums
                .partition_point(|&sum| sum <= place)
                .clamp(1, parts.len())
                - 1;
            let (cell, corners, normal) = &parts[part];
            let within = (place - sums[part]) / (sums[part + 1] - sums[part]);
            let numbers = match corners.len() {
                2 => [within, 0.0, 0.0],
                _ => [2, 3, 5].map(|base| halton(index + 1, base)),
            };
            let shares = shares(corners.len(), numbers);
            let mut reference = [0.0; 3];
            for (&corner, share) in corners.iter().zip(shares) {
                if corner > 0 {
                    reference[corner - 1] = share;
                }
            }
            Candidate {
                cell: *cell,
                position: mesh.position(*cell, reference),
                normal: *normal,
                size: total / self.count as f64,
            }
        };
        Ok((0..self.count).map(candidate).collect())
    }

    fn starts(
        &self,
        problem: &Problem,
        state: &State,
        mass: f64,
    ) -> Result<Vec<Start>, ModelError> {
        let dimension = problem.dimension();
        let is_plane =
            dimension == 2 && problem.coordinates() != weakform_fem::Coordinates::Axisymmetric;
        let candidates = self.candidates(problem)?;
        let total: f64 = candidates.iter().map(|candidate| candidate.size).sum();
        let mut formulas = vec![self.flux.clone()];
        match &self.velocity {
            Velocity::Vector(parts) => formulas.extend(parts.iter().cloned()),
            Velocity::Normal(speed) => formulas.push(speed.clone()),
        }
        let positions: Vec<Point> = candidates.iter().map(|c| c.position).collect();
        let values = problem
            .evaluate_at(state, &formulas, &positions)
            .map_err(failed)?;
        let mut starts = Vec::new();
        for (index, (candidate, values)) in candidates.into_iter().zip(values).enumerate() {
            let Some(values) = values else {
                continue;
            };
            let weight = candidate.size
                * match self.is_total {
                    true => values[0] / total,
                    false => values[0],
                };
            let mut velocity = match &self.velocity {
                Velocity::Vector(_) => {
                    let part = |i: usize| values.get(i + 1).copied().unwrap_or(0.0);
                    std::array::from_fn(part)
                }
                Velocity::Normal(_) => scaled(candidate.normal, values[1]),
            };
            let numbers = [7, 11, 13, 17, 19, 23].map(|base| halton(index + 1, base));
            if self.spread > 0.0 {
                let speed = dot(velocity, velocity).sqrt();
                if speed > 0.0 {
                    let along = scaled(velocity, 1.0 / speed);
                    let [first, second] = around(along, dimension);
                    let direction = if is_plane {
                        let angle = self.spread * (2.0 * numbers[0] - 1.0);
                        added(scaled(along, angle.cos()), scaled(first, angle.sin()))
                    } else {
                        let cos = 1.0 - numbers[0] * (1.0 - self.spread.cos());
                        let sin = (1.0 - cos * cos).sqrt();
                        let angle = std::f64::consts::TAU * numbers[1];
                        let side = added(
                            scaled(first, sin * angle.cos()),
                            scaled(second, sin * angle.sin()),
                        );
                        added(scaled(along, cos), side)
                    };
                    velocity = scaled(direction, speed);
                }
            }
            if self.temperature > 0.0 {
                // The distribution of Maxwell, or that of what passes a surface
                let size = (BOLTZMANN * self.temperature / mass).sqrt();
                let radius = |number: f64| (-2.0 * (1.0 - number).ln()).sqrt();
                let angle = |number: f64| std::f64::consts::TAU * number;
                let [first, second] = around(candidate.normal, dimension);
                let along = match self.place {
                    Place::Facets(_) => radius(numbers[2]),
                    _ => radius(numbers[2]) * angle(numbers[3]).cos(),
                };
                let sides = [
                    radius(numbers[4]) * angle(numbers[5]).cos(),
                    radius(numbers[4]) * angle(numbers[5]).sin(),
                ];
                let parts = [
                    (candidate.normal, along),
                    (first, sides[0]),
                    (second, sides[1]),
                ];
                for (direction, part) in parts {
                    velocity = added(velocity, scaled(direction, size * part));
                }
            }
            starts.push(Start {
                cell: candidate.cell,
                position: candidate.position,
                unknowns: velocity.to_vec(),
                weight,
            });
        }
        Ok(starts)
    }
}

fn corner_points(mesh: &Mesh, cell: usize, corners: &[usize]) -> Vec<Point> {
    let vertices = mesh.cell_vertices(cell);
    let point = |&corner: &usize| mesh.vertices()[vertices[corner]];
    corners.iter().map(point).collect()
}

impl Particles {
    /// The ways of all particles through the fields of a state.
    pub fn tracks(&self, problem: &Problem, state: &State) -> Result<Arc<Vec<Track>>, ModelError> {
        let lock = || self.known.lock().unwrap_or_else(PoisonError::into_inner);
        if let Some((_, tracks)) = lock().as_ref().filter(|(known, _)| known.is_same(state)) {
            return Ok(Arc::clone(tracks));
        }
        let (tracks, _) = self.follow(problem, state)?;
        let tracks = Arc::new(tracks);
        *lock() = Some((state.clone(), Arc::clone(&tracks)));
        Ok(tracks)
    }

    fn follow(
        &self,
        problem: &Problem,
        state: &State,
    ) -> Result<(Vec<Track>, Vec<Vec<f64>>), ModelError> {
        let mut starts = Vec::new();
        for release in &self.releases {
            starts.extend(release.starts(problem, state, self.mass)?);
        }
        let found = problem
            .follow(state, &self.motion, &starts)
            .map_err(failed)?;
        let lasting = found
            .0
            .iter()
            .filter(|track| track.end == End::Time)
            .count();
        if lasting > 0 && self.motion.longest.is_infinite() {
            return Err(ModelError::general(format!(
                "[particles.{}]: {lasting} of {} do not reach a boundary; \"longest_time\" required",
                self.name,
                starts.len()
            )));
        }
        Ok(found)
    }

    fn fields(&self) -> impl Iterator<Item = Field> {
        let heating = self.heating.as_ref().map(|(field, _)| *field);
        [Some(self.density), self.drag, heating]
            .into_iter()
            .flatten()
    }

    /// Writes what the particles leave behind into the fields that belong to them.
    fn update(&self, problem: &Problem, state: &mut State) -> Result<(), ModelError> {
        let (tracks, deposits) = self.follow(problem, state)?;
        let regions = self
            .motion
            .domains
            .iter()
            .map(|&domain| Region::Domain(domain));
        let regions: Vec<Region> = regions.collect();
        let mut deposits = deposits.into_iter();
        let mut set = |field: (Field, usize), regions: &[Region], amounts: &[f64]| {
            problem
                .set_density(state, field, regions, amounts)
                .map_err(failed)
        };
        let own = deposits.next().expect("the number of particles");
        set((self.density, 0), &regions, &own)?;
        if let Some(drag) = self.drag {
            for (axis, amounts) in deposits.enumerate() {
                set((drag, axis), &regions, &amounts)?;
            }
        }
        if let Some((heating, regions)) = &self.heating {
            let amounts = self.arriving_energy(problem, &tracks);
            set((*heating, 0), regions, &amounts)?;
        }
        Ok(())
    }

    /// The energy that arrives per time around each vertex.
    fn arriving_energy(&self, problem: &Problem, tracks: &[Track]) -> Vec<f64> {
        let mesh = problem.mesh();
        let mut amounts = vec![0.0; mesh.vertices().len()];
        let energy = |unknowns: &[f64]| {
            let value = self.energy.substitute(&|symbol| match symbol {
                Symbol::Own(index) => Some(unknowns[index].into()),
                _ => None,
            });
            constant(&value).expect("the velocity is all it depends on")
        };
        let mut add = |facet: usize, place: Point, amount: f64| {
            let Some(facet) = mesh.boundary_facets().get(facet) else {
                return;
            };
            let corners = facet_vertices(mesh.dimension(), facet.facet);
            let vertices = mesh.cell_vertices(facet.cell);
            let points = corner_points(mesh, facet.cell, corners);
            for (&corner, share) in corners.iter().zip(shares_at(&points, place)) {
                amounts[vertices[corner]] += share * amount;
            }
        };
        for track in tracks {
            let last = track.moments.last().expect("a track has a start");
            if let End::Boundary(_, facet) = track.end {
                let amount = track.weight * energy(&last.unknowns);
                add(facet, last.position, amount);
            }
            for hit in &track.returns {
                let lost = energy(&hit.unknowns[0]) - energy(&hit.unknowns[1]);
                add(hit.facet, hit.position, track.weight * lost);
            }
        }
        amounts
    }

    /// The sum of a formula over all particles that arrive at some boundaries per time.
    pub fn arriving(
        &self,
        problem: &Problem,
        state: &State,
        boundaries: &[BoundaryId],
        formula: &Expr,
    ) -> Result<f64, ModelError> {
        let mut total = 0.0;
        for track in self.tracks(problem, state)?.iter() {
            let End::Boundary(Some(boundary), _) = track.end else {
                continue;
            };
            if !boundaries.contains(&boundary) {
                continue;
            }
            let last = track.moments.last().expect("a track has a start");
            let value = formula.substitute(&|symbol| match symbol {
                Symbol::Own(index) => Some(last.unknowns[index].into()),
                Symbol::Time => Some(last.time.into()),
                Symbol::Coordinate(axis) => Some(last.position[axis].into()),
                _ => None,
            });
            let value = constant(&value).ok_or_else(|| {
                ModelError::general("arriving: only formulas of the particles and the position")
            })?;
            total += track.weight * value;
        }
        Ok(total)
    }
}

/// The shares of the corners of a facet in a point on it.
fn shares_at(corners: &[Point], place: Point) -> Vec<f64> {
    let total = size_of(corners);
    if corners.len() == 1 {
        return vec![1.0];
    }
    let share = |index: usize| {
        let mut points = corners.to_vec();
        points[index] = place;
        size_of(&points) / total
    };
    let parts: Vec<f64> = (0..corners.len()).map(share).collect();
    let sum: f64 = parts.iter().sum();
    parts.into_iter().map(|part| part / sum).collect()
}

/// Repeats the solution for the fields until the particles no longer change what they leave
/// behind.
pub(crate) fn solve_with_particles(
    problem: &Problem,
    all: &[Arc<Particles>],
    state: &mut State,
    mut solve: impl FnMut(&mut State, bool) -> Result<(), ModelError>,
) -> Result<(), ModelError> {
    const MOST_ROUNDS: usize = 100;
    /// Relative change of the densities.
    const ACCURACY: f64 = 1e-6;
    let fields: Vec<Field> = all
        .iter()
        .flat_map(|particles| particles.fields())
        .collect();
    let values = |state: &State| -> Vec<Vec<f64>> {
        fields
            .iter()
            .map(|&field| problem.values_of(state, field))
            .collect()
    };
    let norm = |values: &[f64]| values.iter().map(|x| x * x).sum::<f64>().sqrt();
    let mut mixing = Mixing::default();
    let mut scales: Vec<f64> = Vec::new();
    for round in 0..MOST_ROUNDS {
        solve(state, round == 0)?;
        let before = values(state);
        let mut next = state.clone();
        for particles in all {
            particles.update(problem, &mut next)?;
        }
        let after = values(&next);
        // Densities of electrons and forces on fluids have very different sizes.
        if scales.is_empty() || round == 1 {
            let sizes = after
                .iter()
                .map(|values| norm(values).max(f64::MIN_POSITIVE));
            scales = sizes.collect();
            mixing = Mixing::default();
        }
        let mut step = Vec::new();
        let mut largest: f64 = 0.0;
        for ((before, after), scale) in before.iter().zip(&after).zip(&scales) {
            let own: Vec<f64> = after
                .iter()
                .zip(before)
                .map(|(a, b)| (a - b) / scale)
                .collect();
            let size = norm(after).max(f64::MIN_POSITIVE) / scale;
            largest = largest.max(norm(&own) / size);
            step.extend(own);
        }
        if largest <= ACCURACY {
            return Ok(());
        }
        mixing.improve(&mut step);
        let mut step = step.into_iter();
        for ((&field, before), scale) in fields.iter().zip(&before).zip(&scales) {
            let changed = before
                .iter()
                .map(|value| value + scale * step.next().expect("one for each value"));
            let changed: Vec<f64> = changed.collect();
            problem.set_values_of(state, field, &changed);
        }
    }
    let message = "Particles and fields find no common state; lower the current or refine the mesh";
    Err(ModelError::general(message))
}
