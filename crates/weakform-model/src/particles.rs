//! The sections `[particles.NAME]`: charged particles, drops and dust that fly through fields.
//!
//! A number of points stands for a steady stream of particles. What they carry and lose on
//! their way acts on the fields again, so that both are computed in turn.

use std::sync::Mutex;

use weakform_fem::tracks::{Event, Motion, own};
use weakform_fem::{Element, Field, Region, time};
use weakform_mesh::{BoundaryId, DomainId};
use weakform_physics::add_source;
use weakform_symbolic::{Expr, sum};

use crate::ModelError;
use crate::document::{Entry, Section};
use crate::formula::Names;
use crate::physics::{Active, MovingConductors, no_condition};
use crate::release::{SPEEDS, Supply, read_release};
use crate::setup::{Setup, is_name, magnitude};
use crate::streams::{Density, Stream, add_heating};

pub(crate) const LIGHT_SPEED: f64 = 299_792_458.0;

/// Particles as they are created, before their laws are known.
pub(crate) struct ActiveParticles<'a> {
    pub section: &'a Section,
    name: String,
    domains: Vec<DomainId>,
    density: Field,
    factor: Expr,
}

/// A function of time that multiplies a stream.
pub(crate) fn read_pulse(setup: &Setup<'_>, section: &Section) -> Result<Expr, ModelError> {
    let Some(entry) = section.get("pulse") else {
        return Ok(1.0.into());
    };
    if !setup.is_transient {
        return Err(entry.error("Study with \"end\" required"));
    }
    let mut names = setup.given.clone();
    names.insert("t".to_owned(), time());
    entry.formula(&names)
}

/// The axes of vectors with three components in the order of the model.
pub(crate) fn all_axes(setup: &Setup<'_>) -> [&'static str; SPEEDS] {
    match setup.is_axisymmetric() {
        true => ["r", "z", "phi"],
        false => ["x", "y", "z"],
    }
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
    let axes = all_axes(setup);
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
        let factor = read_pulse(setup, section)?;
        let value = &factor * density.value(0);
        setup.define(&name, value.clone())?;
        setup.output(&name, vec![value]);
        setup.own(&section.name());
        all.push(ActiveParticles {
            section,
            name,
            domains,
            density,
            factor,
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
) -> Result<Stream, ModelError> {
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
    let all_axes = all_axes(setup);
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
    let supply = Supply {
        domains: &active.domains,
        totals: &[("rate", 1.0), ("current", 1.0 / charge.abs())],
        flux: "flux",
        direction: "velocity",
        speed: Some("speed"),
        mass: Some(mass),
    };
    let mut releases = Vec::new();
    for part in setup.document.sections_below(&section.path) {
        if let Some(release) = read_release(setup, &supply, part)? {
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
            let supply = charge * &active.factor * active.density.value(0);
            add_source(
                &mut setup.problem,
                Region::Domain(domain),
                electric.field,
                &supply,
            );
        }
    }
    let mut densities = vec![Density {
        field: active.density,
        component: 0,
        domains: active.domains.clone(),
    }];
    if !drag.is_empty() {
        let field =
            setup
                .problem
                .add_field(&format!("{}_drag", active.name), dimension, Element::Linear);
        let fluids: Vec<DomainId> = drag.iter().map(|(domain, _)| *domain).collect();
        if !setup.is_everywhere(&fluids) {
            setup.problem.restrict(field, &fluids);
        }
        let force: Vec<Expr> = (0..dimension)
            .map(|axis| &active.factor * field.value(axis))
            .collect();
        for (domain, _) in &drag {
            others.fluids.add_force(setup, *domain, &force);
        }
        let lost = friction.iter().take(dimension).map(|part| -part);
        motion.deposits.extend(lost);
        densities.extend((0..dimension).map(|component| Density {
            field,
            component,
            domains: fluids.clone(),
        }));
    }
    let heating = match others.heat {
        Some(heat) => {
            let stream = (active.name.as_str(), &active.domains[..], &active.factor);
            add_heating(setup, stream, heat, |_, _| true)
        }
        None => None,
    };
    setup.own(&section.name());
    setup.particle_names.push((active.name.clone(), own_names));
    Ok(Stream {
        name: active.name.clone(),
        motion,
        releases,
        index: None,
        energy,
        amount: 1.0.into(),
        factor: active.factor.clone(),
        densities,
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

fn read_events(
    setup: &Setup<'_>,
    active: &ActiveParticles<'_>,
    section: &Section,
    names: &Names,
    events: &mut Vec<(BoundaryId, Option<DomainId>, Event)>,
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
        events.push((boundary, None, event.clone()));
    }
    Ok(())
}
