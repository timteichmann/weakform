//! The section `[semiconductor]`: electrons and holes in diodes, transistors and solar cells.

use std::cell::Cell;

use weakform_fem::{Element, Field, Passage, Region, load_share};
use weakform_mesh::{BoundaryId, DomainId};
use weakform_physics::*;
use weakform_symbolic::{Expr, Symbol, sum};

use crate::ModelError;
use crate::document::{Entry, Section};
use crate::formula::{Names, constant};
use crate::physics::{Active, Initial, boundaries, conditions, create_field, no_condition};
use crate::setup::{Setup, Target, magnitude};

/// Without `[heat]`, in K.
const ROOM_TEMPERATURE: f64 = 300.0;
/// How exactly the electric potential of contacts is kept if it depends on unknowns, as an
/// inverse distance in 1/m over which the field would balance the difference.
const STIFFNESS: f64 = 1e13;

pub(crate) struct ActiveSemiconductor<'a> {
    pub potential: Active<'a>,
    /// Where there are electrons and holes, other than in insulators.
    domains: Vec<DomainId>,
    carriers: [Field; 2],
}

/// Whether a formula contains neither unknowns nor anything else that a place has no value of.
fn is_given(value: &Expr) -> bool {
    let is_given = Cell::new(true);
    value.substitute(&|symbol| {
        let plain = matches!(
            symbol,
            Symbol::Coordinate(_)
                | Symbol::Time
                | Symbol::Disturbance
                | Symbol::ImaginaryUnit
                | Symbol::LoadShare
        );
        is_given.set(is_given.get() && plain);
        None
    });
    is_given.get()
}

pub(crate) fn create_semiconductor<'a>(
    setup: &mut Setup<'a>,
) -> Result<Option<ActiveSemiconductor<'a>>, ModelError> {
    let Some(section) = setup.document.section("semiconductor") else {
        return Ok(None);
    };
    if setup.document.section("electric").is_some() {
        let message = "[semiconductor] contains the electric field; not compatible with [electric]";
        return Err(ModelError::new(section.line, message));
    }
    let potential = create_field(setup, section, "electric_potential", 1, Element::Linear)?;
    let mut domains = Vec::new();
    for &domain in &potential.domains {
        if setup.has_property(domain, "band_gap")? {
            domains.push(domain);
        }
    }
    if domains.is_empty() {
        let message = "[semiconductor]: material with \"band_gap\" required";
        return Err(ModelError::new(section.line, message));
    }
    setup.define_unknown("V", potential.field, 0)?;
    let carriers = [("electron_potential", "phi_n"), ("hole_potential", "phi_p")];
    let mut fields = Vec::new();
    for (name, short) in carriers {
        let field = setup.problem.add_field(name, 1, Element::Linear);
        setup.owners.add(field, &section.name());
        if !setup.is_everywhere(&domains) {
            setup.problem.restrict(field, &domains);
        }
        setup.define_unknown(short, field, 0)?;
        fields.push(field);
    }
    Ok(Some(ActiveSemiconductor {
        potential,
        domains,
        carriers: [fields[0], fields[1]],
    }))
}

/// Sums the values of an entry of the section itself and of those of a domain.
fn total(
    setup: &Setup<'_>,
    section: &Section,
    domain: DomainId,
    key: &str,
    names: &Names,
) -> Result<Expr, ModelError> {
    let mut parts = Vec::new();
    if let Some(entry) = section.get(key) {
        parts.push(entry.formula(names)?);
    }
    for (section, target) in conditions(setup, "semiconductor")? {
        if let Target::Domains(targets) = &target
            && targets.contains(&domain)
            && let Some(entry) = section.get(key)
        {
            parts.push(entry.formula(names)?);
        }
    }
    Ok(sum(parts))
}

/// The properties of the material in a domain.
fn read_properties(
    setup: &Setup<'_>,
    section: &Section,
    domain: DomainId,
    temperature: &Expr,
    doping: Expr,
) -> Result<Semiconductor, ModelError> {
    let is_degenerate = match section.get("statistics") {
        None => false,
        Some(entry) => match entry.value.as_str() {
            "boltzmann" => false,
            "fermi" => true,
            _ => return Err(entry.error("Valid values: \"boltzmann\", \"fermi\"")),
        },
    };
    let property = |name: &str| setup.property(domain, name);
    Ok(Semiconductor {
        temperature: temperature.clone(),
        affinity: property("electron_affinity")?,
        band_gap: property("band_gap")?,
        states: [property("conduction_states")?, property("valence_states")?],
        mobilities: [property("electron_mobility")?, property("hole_mobility")?],
        doping,
        is_degenerate,
    })
}

fn read_recombination(setup: &Setup<'_>, domain: DomainId) -> Result<Recombination, ModelError> {
    let lifetimes = ["electron_lifetime", "hole_lifetime"];
    let has_traps = lifetimes
        .iter()
        .map(|name| setup.has_property(domain, name))
        .collect::<Result<Vec<_>, _>>()?;
    let lifetimes = match has_traps.contains(&true) {
        true => {
            let [electrons, holes] = lifetimes.map(|name| setup.property(domain, name));
            Some([electrons?, holes?])
        }
        false => None,
    };
    let radiative = setup.optional_property(domain, "radiative_recombination")?;
    let auger = match setup.has_property(domain, "auger_recombination")? {
        true => {
            let values = setup.list_property(domain, "auger_recombination", 2)?;
            [values[0].clone(), values[1].clone()]
        }
        false => [0.0.into(), 0.0.into()],
    };
    Ok(Recombination {
        lifetimes,
        radiative: radiative.unwrap_or(0.0.into()),
        auger,
    })
}

/// Replaces a temperature that is an unknown.
fn at_temperature(value: &Expr, heat: Option<&Active<'_>>, temperature: &Expr) -> Expr {
    let Some(heat) = heat else {
        return value.clone();
    };
    let own = Symbol::Field(heat.field.value_slot(0));
    value.substitute(&|symbol| (symbol == own).then(|| temperature.clone()))
}

pub(crate) fn add_semiconductor(
    setup: &mut Setup<'_>,
    active: &ActiveSemiconductor<'_>,
    heat: Option<&Active<'_>>,
    initial: &mut Vec<Initial>,
) -> Result<(), ModelError> {
    let section = active.potential.section;
    let potential = active.potential.field;
    let given = match section.get("temperature") {
        Some(entry) if heat.is_some() => {
            return Err(entry.error("Follows from [heat]"));
        }
        Some(entry) => entry.formula(&setup.given)?,
        None => ROOM_TEMPERATURE.into(),
    };
    // Close to the solution, for initial values.
    let start = match heat.and_then(|heat| heat.section.get("initial")) {
        Some(entry) => entry.formula(&setup.given)?,
        None => given.clone(),
    };
    if let Some(heat) = heat.filter(|heat| heat.section.get("initial").is_none()) {
        let domains = heat.domains.iter();
        let starts = domains.map(|&domain| (heat.field, domain, start.clone()));
        setup.starts.extend(starts);
    }
    // Properties of the material may depend on these.
    if heat.is_none() {
        setup.define("T", given.clone())?;
    }
    let mut dopings = Vec::new();
    let mut impurities = Vec::new();
    for &domain in &active.domains {
        let [donors, acceptors] =
            ["donors", "acceptors"].map(|key| total(setup, section, domain, key, &setup.given));
        let (donors, acceptors) = (donors?, acceptors?);
        dopings.push(&donors - &acceptors);
        impurities.push((domain, donors + acceptors));
    }
    let impurities = setup.piecewise(&impurities);
    setup.define("impurities", impurities)?;
    let mut materials = Vec::new();
    for (&domain, doping) in active.domains.iter().zip(dopings) {
        let temperature = match heat.filter(|heat| heat.domains.contains(&domain)) {
            Some(heat) => heat.field.value(0),
            None => given.clone(),
        };
        materials.push((
            domain,
            read_properties(setup, section, domain, &temperature, doping)?,
        ));
    }
    // The middle of the first band gap is close to the potential zero without doping.
    let first = &materials[0].1;
    let middle = at_temperature(&(&first.affinity + &first.band_gap / 2.0), heat, &start);
    let potentials = Potentials {
        electric: potential,
        carriers: active.carriers,
        reference: -constant(&middle).unwrap_or(0.0),
    };

    let mut densities: [Vec<(DomainId, Expr)>; 2] = [Vec::new(), Vec::new()];
    let mut currents: [Vec<(DomainId, Vec<Expr>)>; 2] = [Vec::new(), Vec::new()];
    for (domain, material) in &materials {
        for carrier in [0, 1] {
            let density = material.density(&potentials, carrier);
            densities[carrier].push((*domain, density));
            let current = material.current(&setup.problem, &potentials, carrier);
            currents[carrier].push((*domain, current));
        }
    }
    for (name, parts) in ["electrons", "holes"].into_iter().zip(&densities) {
        let density = setup.piecewise(parts);
        setup.define(name, density.clone())?;
        setup.output(name, vec![density]);
    }
    let field = electric_field(&setup.problem, potential);
    setup.define_vector("E", &field)?;
    setup.define("E", magnitude(&field))?;
    setup.output("electric_field", field);
    let [electrons, holes] = currents.map(|parts| setup.piecewise_vector(&parts));
    let current: Vec<Expr> = electrons.iter().zip(&holes).map(|(a, b)| a + b).collect();
    setup.define_vector("Jn", &electrons)?;
    setup.define_vector("Jp", &holes)?;
    setup.define_vector("J", &current)?;
    setup.output("current_density", current);

    // Now formulas may contain all of these names.
    let mut recombinations = Vec::new();
    for (domain, material) in &materials {
        let rates = read_recombination(setup, *domain)?;
        let generation = total(setup, section, *domain, "generation", &setup.names)?;
        let permittivity = setup.property(*domain, "relative_permittivity")?;
        material.add(
            &mut setup.problem,
            *domain,
            &potentials,
            &permittivity,
            &rates,
            &(load_share() * generation),
        );
        let lost = material.recombination(&potentials, &rates);
        if let Some(heat) = heat.filter(|heat| heat.domains.contains(domain)) {
            // The current loses energy, and so do pairs that disappear.
            let slot = heat.field.value_slot(0);
            let power = material.heat_between(&potentials);
            setup
                .problem
                .add_term(Region::VolumeFaces(*domain), slot, -power);
            let [electrons, holes] = potentials.carriers.map(|field| field.value(0));
            let released = ELEMENTARY_CHARGE * &lost * (holes - electrons);
            setup
                .problem
                .add_term(Region::Volumes(*domain), slot, -released);
        }
        recombinations.push((*domain, lost));
        let level = material.neutral_potential(&potentials);
        let level = at_temperature(&level, heat, &start);
        setup.starts.push((potential, *domain, level));
    }
    let recombination = setup.piecewise(&recombinations);
    setup.define("recombination", recombination.clone())?;
    setup.output("recombination", vec![recombination]);
    for &domain in &active.potential.domains {
        if !active.domains.contains(&domain) {
            let permittivity = setup.property(domain, "relative_permittivity")?;
            add_dielectric(&mut setup.problem, domain, potential, &permittivity);
        }
    }
    initial.push((potential, 0, 0.0.into()));
    setup.passage = Some(total_current(setup, active, &materials, &potentials)?);
    setup.has_path = true;
    let unit = constant(&thermal_voltage(&start)).unwrap_or(0.0259);
    let [electrons, holes] = active.carriers;
    setup.problem.set_exponent(electrons, potential, unit);
    setup.problem.set_exponent(holes, potential, -unit);
    for field in [potential, electrons, holes] {
        setup.problem.set_typical_size(field, unit);
    }
    add_conditions(setup, active, &materials, &potentials)
}

/// The current of electrons, holes and changing electric fields, which nothing adds to.
fn total_current(
    setup: &Setup<'_>,
    active: &ActiveSemiconductor<'_>,
    materials: &[(DomainId, Semiconductor)],
    potentials: &Potentials,
) -> Result<Passage, ModelError> {
    /// In S/m, much less than what conducts, for places without electrons and holes.
    const LEAST_CONDUCTIVITY: f64 = 1e-12;
    let mut terms = Vec::new();
    let mut conductivities = Vec::new();
    for &domain in &active.potential.domains {
        let mut conductivity = LEAST_CONDUCTIVITY.into();
        if let Some((_, material)) = materials.iter().find(|(own, _)| *own == domain) {
            let current = material.current_between(potentials);
            terms.push((Region::VolumeFaces(domain), None, current));
            conductivity = conductivity + material.conductivity(potentials);
        }
        conductivities.push((Region::Domain(domain), conductivity));
        let permittivity = setup.property(domain, "relative_permittivity")?;
        for axis in 0..setup.problem.dimension() {
            let slope = potentials.electric.derivative(0, axis);
            let change = rate_of(&slope, potentials.electric, setup.problem.dimension());
            let change = VACUUM_PERMITTIVITY * &permittivity * change;
            terms.push((Region::Domain(domain), Some(axis), change));
        }
    }
    Ok(Passage {
        field: potentials.electric,
        terms,
        conductivities,
    })
}

fn add_conditions(
    setup: &mut Setup<'_>,
    active: &ActiveSemiconductor<'_>,
    materials: &[(DomainId, Semiconductor)],
    potentials: &Potentials,
) -> Result<(), ModelError> {
    let mut has_voltage = false;
    for (section, target) in conditions(setup, "semiconductor")? {
        let mut any = false;
        for key in ["donors", "acceptors", "generation"] {
            if let Some(entry) = section.get(key) {
                any = true;
                if matches!(target, Target::Boundaries(_)) {
                    return Err(entry.error("Only available for a domain"));
                }
            }
        }
        let kinds = ["voltage", "gate"].map(|key| section.get(key));
        for entry in kinds.into_iter().flatten() {
            let places = boundaries(entry, &target)?;
            setup.terminals.extend_from_slice(places);
        }
        if let [Some(_), Some(entry)] = kinds {
            return Err(entry.error("Not compatible with \"voltage\""));
        }
        if let Some(entry) = kinds[0] {
            any = true;
            has_voltage = true;
            for &boundary in boundaries(entry, &target)? {
                add_contact(setup, (section, entry), boundary, materials, potentials)?;
            }
        }
        if let Some(entry) = kinds[1] {
            any = true;
            let voltage = load_share() * entry.formula(&setup.given)?;
            let work = section.require("work_function")?.formula(&setup.given)?;
            let value = voltage - work - potentials.reference;
            for &boundary in boundaries(entry, &target)? {
                setup.sides(section.line, boundary, &active.potential.domains)?;
                setup
                    .problem
                    .constrain(potentials.electric, 0, boundary, value.clone());
            }
        }
        if let Some(entry) = section.get("surface_recombination") {
            any = true;
            let values = entry.formulas(&setup.names, 2)?;
            let velocities = [values[0].clone(), values[1].clone()];
            for &boundary in boundaries(entry, &target)? {
                for (region, material) in own_sides(setup, section, boundary, materials)? {
                    let problem = &mut setup.problem;
                    material.add_surface_recombination(problem, region, potentials, &velocities);
                }
            }
        }
        if let Some(entry) = section.get("charge_density") {
            any = true;
            boundaries(entry, &target)?;
            let (regions, names) =
                setup.load_regions(section, &target, &active.potential.domains)?;
            let charge = entry.formula(&names)?;
            for region in regions {
                add_source(&mut setup.problem, region, potentials.electric, &charge);
            }
        }
        if !any {
            return Err(no_condition(
                section,
                "voltage, gate, surface_recombination, charge_density, donors, acceptors and generation",
            ));
        }
    }
    if !has_voltage {
        let message = "[semiconductor]: boundary with \"voltage\" required";
        return Err(ModelError::new(active.potential.section.line, message));
    }
    Ok(())
}

/// The sides of a boundary on which there are electrons and holes.
fn own_sides<'m>(
    setup: &Setup<'_>,
    section: &Section,
    boundary: BoundaryId,
    materials: &'m [(DomainId, Semiconductor)],
) -> Result<Vec<(Region, &'m Semiconductor)>, ModelError> {
    let mut found = Vec::new();
    for (domain, material) in materials {
        if crate::physics::touches(setup, boundary, *domain) {
            found.push((Region::VolumeSides(boundary, *domain), material));
        }
    }
    if found.is_empty() {
        let name = &setup.problem.mesh().boundary_names()[boundary.0];
        let message = format!("Boundary \"{name}\" not adjacent to a semiconductor");
        return Err(ModelError::new(section.line, message));
    }
    Ok(found)
}

/// Adds a contact with a metal.
fn add_contact(
    setup: &mut Setup<'_>,
    (section, entry): (&Section, &Entry),
    boundary: BoundaryId,
    materials: &[(DomainId, Semiconductor)],
    potentials: &Potentials,
) -> Result<(), ModelError> {
    let voltage = load_share() * entry.formula(&setup.given)?;
    let barrier = match section.get("schottky") {
        Some(entry) => Some(entry.formula(&setup.given)?),
        None => None,
    };
    let sides = own_sides(setup, section, boundary, materials)?;
    let is_single = sides.len() == 1;
    for (region, material) in sides {
        let level = match &barrier {
            Some(barrier) => -(&material.affinity + barrier) - potentials.reference,
            None => material.neutral_potential(potentials),
        };
        let level = &voltage + level;
        if is_given(&level) && is_single {
            let problem = &mut setup.problem;
            problem.constrain(potentials.electric, 0, boundary, level);
        } else {
            let field = potentials.electric;
            let force = VACUUM_PERMITTIVITY * STIFFNESS * (field.value(0) - level);
            setup.problem.add_term(region, field.value_slot(0), force);
        }
        if barrier.is_some() {
            material.add_emission(&mut setup.problem, region, potentials, &voltage);
        }
    }
    if barrier.is_none() {
        for field in potentials.carriers {
            setup.problem.constrain(field, 0, boundary, voltage.clone());
        }
    }
    Ok(())
}
