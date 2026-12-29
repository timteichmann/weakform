//! The sections `[rays.NAME]`: light whose waves are much shorter than anything in the model.
//!
//! The unknowns of a ray are the optical direction, whose length is the refractive index, and
//! the part of its power that is left.

use std::sync::Mutex;

use weakform_fem::tracks::{Event, Motion, own};
use weakform_fem::{Element, Field, Region};
use weakform_mesh::{BoundaryId, DomainId};
use weakform_physics::add_heat_source;
use weakform_symbolic::{Expr, Part, Slot, Symbol, sum};

use crate::ModelError;
use crate::document::Section;
use crate::particles::{LIGHT_SPEED, all_axes, read_pulse};
use crate::physics::{Active, boundaries, no_condition};
use crate::release::{SPEEDS, Supply, read_release};
use crate::setup::{Setup, is_name, magnitude};
use crate::streams::{Density, Stream, add_heating};

/// The number of the unknown for the power.
const POWER: usize = SPEEDS;
/// Rays end with this part of their power.
const FAINTEST: f64 = 1e-6;

/// Light as it is created, before its laws are known.
pub(crate) struct ActiveRays<'a> {
    pub section: &'a Section,
    name: String,
    domains: Vec<DomainId>,
    intensity: Field,
    /// The power that is absorbed per volume in each domain that absorbs any.
    absorbed: Vec<(DomainId, Field)>,
    factor: Expr,
}

/// What happens to light at a boundary that is described.
#[derive(Clone)]
enum Kind {
    /// This part is reflected and the rest absorbed.
    Mirror(Expr),
    /// This part is reflected and the rest refracted.
    Coating(Expr),
    Black,
}

pub(crate) fn create_rays<'a>(setup: &mut Setup<'a>) -> Result<Vec<ActiveRays<'a>>, ModelError> {
    let mut all = Vec::new();
    for section in setup.document.subsections("rays") {
        let name = section.path[1].clone();
        if !is_name(&name) {
            let message = format!("Invalid name of rays: \"{name}\"");
            return Err(ModelError::new(section.line, message));
        }
        if setup.problem.mesh().is_surface() || setup.problem.dimension() == 1 {
            let message = "Rays require a model with two or three dimensions";
            return Err(ModelError::new(section.line, message));
        }
        let mut domains = setup.active_domains(section)?;
        if section.get("domains").is_none() {
            let mut transparent = Vec::new();
            for domain in domains {
                if setup.has_property(domain, "refractive_index")? {
                    transparent.push(domain);
                }
            }
            domains = transparent;
        }
        if domains.is_empty() {
            let message = "No material with a \"refractive_index\"";
            return Err(ModelError::new(section.line, message));
        }
        let factor = read_pulse(setup, section)?;
        let intensity = add_field(setup, &name, &domains);
        let mut absorbed = Vec::new();
        for &domain in &domains {
            if setup.has_property(domain, "absorption")? {
                let place = setup.problem.mesh().domain_names()[domain.0].clone();
                let field = add_field(setup, &format!("{name}_{place}"), &[domain]);
                absorbed.push((domain, field));
            }
        }
        let mut outputs = vec![(name.clone(), &factor * intensity.value(0))];
        if !absorbed.is_empty() {
            let parts = absorbed
                .iter()
                .map(|(domain, field)| (*domain, field.value(0)));
            let parts: Vec<(DomainId, Expr)> = parts.collect();
            let value = &factor * setup.piecewise(&parts);
            outputs.push((format!("{name}_absorbed"), value));
        }
        for (name, value) in outputs {
            setup.define(&name, value.clone())?;
            setup.output(&name, vec![value]);
        }
        setup.own(&section.name());
        all.push(ActiveRays {
            section,
            name,
            domains,
            intensity,
            absorbed,
            factor,
        });
    }
    Ok(all)
}

/// A field for something per volume in some domains, which no equation describes.
fn add_field(setup: &mut Setup<'_>, name: &str, domains: &[DomainId]) -> Field {
    let field = setup
        .problem
        .add_field(&format!("{name}_mean"), 1, Element::Linear);
    if !setup.is_everywhere(domains) {
        setup.problem.restrict(field, domains);
    }
    field
}

/// The derivative of a formula of the position and of unknowns along an axis.
fn slope(value: &Expr, axis: usize) -> Option<Expr> {
    let found = std::cell::RefCell::new(Vec::<Slot>::new());
    value.substitute(&|symbol| {
        if let Symbol::Field(slot) = symbol {
            let mut found = found.borrow_mut();
            if !found.contains(&slot) {
                found.push(slot);
            }
        }
        None
    });
    let mut result = value.derivative(Symbol::Coordinate(axis));
    for slot in found.into_inner() {
        if slot.part != Part::Value {
            return None;
        }
        let along = Symbol::Field(Slot {
            part: Part::Derivative(axis),
            ..slot
        });
        result = result + value.derivative(Symbol::Field(slot)) * Expr::symbol(along);
    }
    Some(result)
}

/// A formula of the other side of a boundary.
fn beyond(value: &Expr) -> Expr {
    value.substitute(&|symbol| match symbol {
        Symbol::Field(slot) => Some(Expr::symbol(Symbol::Neighbor(slot))),
        Symbol::Domain(index) => Some(Expr::symbol(Symbol::NeighborDomain(index))),
        _ => None,
    })
}

/// Light at the boundary between two refractive indices: what passes, and what returns.
///
/// Without a `coating`, the part that returns follows from the formulas of Fresnel for light
/// without a polarization.
fn divide(dimension: usize, [first, second]: [&Expr; 2], coating: Option<&Expr>) -> Event {
    let normal = |axis: usize| match axis < dimension {
        true => Expr::normal(axis),
        false => 0.0.into(),
    };
    let along = sum((0..dimension).map(|axis| own(axis) * normal(axis)));
    let squares = [first, second].map(|index| index.pow(2.0));
    // The component along the surface remains.
    let beyond = (&squares[1] - &squares[0] + along.pow(2.0))
        .max(&0.0.into())
        .sqrt();
    let returning = {
        let across = (&along - &beyond) / (&along + &beyond);
        let within = (&squares[1] * &along - &squares[0] * &beyond)
            / (&squares[1] * &along + &squares[0] * &beyond);
        (across.pow(2.0) + within.pow(2.0)) / 2.0
    };
    let returning = match coating {
        // At flat angles, light in a dense medium cannot leave it.
        Some(part) => 1.0 - (1.0 - part) * (1e12 * &beyond).min(&1.0.into()),
        None => returning,
    };
    let mut ahead: Vec<Expr> = (0..SPEEDS)
        .map(|axis| own(axis) + (&beyond - &along) * normal(axis))
        .collect();
    let mut back: Vec<Expr> = (0..SPEEDS)
        .map(|axis| own(axis) - 2.0 * &along * normal(axis))
        .collect();
    ahead.push(own(POWER) * (1.0 - &returning));
    back.push(own(POWER) * &returning);
    Event::Divides {
        ahead,
        back,
        share: POWER,
        smallest: 1e-3,
    }
}

/// Light that returns from a mirror with a part of its power.
fn reflect(dimension: usize, part: &Expr) -> Event {
    let along = sum((0..dimension).map(|axis| own(axis) * Expr::normal(axis)));
    let after = (0..SPEEDS).map(|axis| match axis < dimension {
        true => own(axis) - 2.0 * &along * Expr::normal(axis),
        false => own(axis),
    });
    Event::Returns(after.chain([part * own(POWER)]).collect())
}

pub(crate) fn add_rays(
    setup: &mut Setup<'_>,
    active: &ActiveRays<'_>,
    heat: Option<&Active<'_>>,
) -> Result<Stream, ModelError> {
    let section = active.section;
    let dimension = setup.problem.dimension();
    let domains = &active.domains;
    let mut indices = Vec::new();
    let mut absorptions = Vec::new();
    for &domain in domains {
        indices.push((domain, setup.property(domain, "refractive_index")?));
        if let Some(absorption) = setup.optional_property(domain, "absorption")? {
            absorptions.push((domain, absorption));
        }
    }
    let index = setup.piecewise(&indices);
    let absorption = match absorptions.is_empty() {
        true => 0.0.into(),
        false => setup.piecewise(&absorptions),
    };

    // Along the way, the derivatives by the time of flight
    let speed = LIGHT_SPEED / index.pow(2.0);
    let velocity: Vec<Expr> = (0..dimension).map(|axis| &speed * own(axis)).collect();
    let mut rates = Vec::new();
    for axis in 0..SPEEDS {
        let mut slopes = Vec::new();
        for (domain, index) in indices.iter().filter(|_| axis < dimension) {
            let slope = slope(index, axis).ok_or_else(|| {
                let message = "\"refractive_index\" may not depend on derivatives";
                ModelError::new(section.line, message)
            })?;
            slopes.push((*domain, slope));
        }
        let slope = match slopes.is_empty() {
            true => 0.0.into(),
            false => setup.piecewise(&slopes),
        };
        rates.push(LIGHT_SPEED / &index * slope);
    }
    if setup.is_axisymmetric() {
        let radius = Expr::coordinate(0);
        rates[0] = &rates[0] + &speed * own(2).pow(2.0) / &radius;
        rates[2] = &rates[2] - &speed * own(0) * own(2) / radius;
    }
    let flux = LIGHT_SPEED / &index * own(POWER);
    let loss = &absorption * &flux;
    rates.push(-&loss);

    let supply = Supply {
        domains,
        totals: &[("power", 1.0)],
        flux: "intensity",
        direction: "direction",
        speed: None,
        mass: None,
    };
    let mut releases = Vec::new();
    let mut surfaces: Vec<(BoundaryId, Kind)> = Vec::new();
    for part in setup.document.sections_below(&section.path) {
        let release = read_release(setup, &supply, part)?;
        let kinds = ["mirror", "coating", "absorbs"].map(|key| part.get(key));
        let mut kinds = kinds.into_iter().flatten();
        let Some(entry) = kinds.next() else {
            if release.is_none() {
                let entries = "power, intensity, mirror, coating and absorbs";
                return Err(no_condition(part, entries));
            }
            releases.extend(release);
            continue;
        };
        releases.extend(release);
        if let Some(other) = kinds.next() {
            return Err(other.error(format!("Not compatible with \"{}\"", entry.key)));
        }
        let kind = match entry.key.as_str() {
            "mirror" => Kind::Mirror(entry.formula(&setup.names)?),
            "coating" => Kind::Coating(entry.formula(&setup.names)?),
            _ => {
                entry.switch()?;
                Kind::Black
            }
        };
        let target = setup.target(part)?;
        for &boundary in boundaries(entry, &target)? {
            setup.sides(part.line, boundary, domains)?;
            surfaces.push((boundary, kind.clone()));
        }
    }
    if releases.is_empty() {
        let message = format!("[{}]: \"power\" or \"intensity\" required", section.name());
        return Err(ModelError::new(section.line, message));
    }

    // Every pair of domains that light can pass, and the described boundaries
    let mut events = Vec::new();
    let mesh = setup.problem.mesh();
    for facet in mesh.boundary_facets() {
        let sides = mesh.facet_sides(facet);
        let sides: Vec<DomainId> = sides.map(|(cell, _)| mesh.cell_domain(cell)).collect();
        let is_inside = sides.len() == 2 && sides.iter().all(|side| domains.contains(side));
        for &side in sides.iter().filter(|side| domains.contains(side)) {
            let is_known = |(boundary, domain, _): &(BoundaryId, Option<DomainId>, Event)| {
                *boundary == facet.boundary && *domain == Some(side)
            };
            if events.iter().any(is_known) {
                continue;
            }
            let mut known = surfaces.iter();
            let known = known.find(|(boundary, _)| *boundary == facet.boundary);
            let mut own_index = indices.iter().filter(|(domain, _)| *domain == side);
            let first = &own_index.next().expect("one for each domain").1;
            let event = match known.map(|(_, kind)| kind) {
                Some(Kind::Black) => Event::Ends,
                Some(Kind::Mirror(part)) => reflect(dimension, part),
                Some(Kind::Coating(part)) if is_inside => {
                    divide(dimension, [first, &beyond(&index)], Some(part))
                }
                Some(Kind::Coating(_)) => {
                    let name = &mesh.boundary_names()[facet.boundary.0];
                    let message = format!("\"coating\" requires light on both sides of \"{name}\"");
                    return Err(ModelError::new(section.line, message));
                }
                None if is_inside => divide(dimension, [first, &beyond(&index)], None),
                None => continue,
            };
            events.push((facet.boundary, Some(side), event));
        }
    }

    let of_domain = |domain: &DomainId| Expr::symbol(Symbol::Domain(domain.0));
    let mut deposits = vec![flux];
    let losses = active.absorbed.iter();
    deposits.extend(losses.map(|(domain, _)| of_domain(domain) * &loss));
    let motion = Motion {
        domains: domains.clone(),
        velocity,
        rates,
        speeds: SPEEDS,
        limits: vec![own(POWER) - FAINTEST],
        deposits,
        events,
        tolerance: 1e-7,
        longest: f64::INFINITY,
    };
    let mut heating = None;
    if let Some(heat) = heat {
        let mut absorbed = active.absorbed.iter();
        for (domain, field) in absorbed
            .by_ref()
            .filter(|(id, _)| heat.domains.contains(id))
        {
            let power = &active.factor * field.value(0);
            let region = Region::Domain(*domain);
            add_heat_source(&mut setup.problem, region, heat.field, &power);
        }
        let stream = (active.name.as_str(), &domains[..], &active.factor);
        heating = add_heating(setup, stream, heat, |boundary, has_body| {
            let mut surfaces = surfaces.iter();
            let kind = surfaces.find(|(other, _)| *other == boundary);
            match kind.map(|(_, kind)| kind) {
                Some(Kind::Mirror(_) | Kind::Black) => true,
                Some(Kind::Coating(_)) => false,
                None => has_body,
            }
        });
    }
    setup.own(&section.name());
    let axes = all_axes(setup);
    let own_names = axes.iter().enumerate().map(|(axis, name)| {
        let direction: Vec<Expr> = (0..SPEEDS).map(own).collect();
        let name = format!("{}_k{name}", active.name);
        (name, own(axis) / magnitude(&direction))
    });
    let own_names = own_names.collect();
    setup.particle_names.push((active.name.clone(), own_names));
    let density = |field: Field, domains: Vec<DomainId>| Density {
        field,
        component: 0,
        domains,
    };
    let mut densities = vec![density(active.intensity, domains.clone())];
    let absorbed = active.absorbed.iter();
    densities.extend(absorbed.map(|(domain, field)| density(*field, vec![*domain])));
    Ok(Stream {
        name: active.name.clone(),
        motion,
        releases,
        index: Some(index),
        energy: own(POWER),
        amount: own(POWER),
        factor: active.factor.clone(),
        densities,
        heating,
        known: Mutex::default(),
    })
}
