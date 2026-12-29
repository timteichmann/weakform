//! The section `[electrolyte]`: currents of ions, and electrodes at which they react.
//!
//! An electrode is a boundary of the electrolyte or a porous domain that is filled with it.
//! Its reactions pass current between two potentials: that of the electrolyte and that of
//! the metal, which `[electric]` describes, or which is the same everywhere.

use weakform_fem::{Element, Field, Region};
use weakform_mesh::{BoundaryId, DomainId};
use weakform_physics::*;
use weakform_symbolic::{Expr, Symbol, sum};

use crate::ModelError;
use crate::document::Section;
use crate::formula::Names;
use crate::periodic::total_area;
use crate::physics::{
    Active, Fluids, Initial, StudyKind, add_transport, boundaries, conditions, create_field,
    no_condition, prescribe, read_element, touching_domains,
};
use crate::setup::{Check, Setup, Target, is_name};

/// Points along the radius of a particle.
const POINTS: usize = 7;

pub(crate) struct ActiveElectrolyte<'a> {
    potential: Active<'a>,
    concentration: Option<Active<'a>>,
    electrodes: Vec<Electrode<'a>>,
}

struct Electrode<'a> {
    section: &'a Section,
    name: String,
    target: Target,
    metal: Metal,
    particles: Option<Particles>,
}

/// The potential of the metal of an electrode.
enum Metal {
    /// That of `[electric]`.
    Described,
    Given(Expr),
    /// A single unknown that follows from the total current.
    Unknown(Field, Expr),
}

struct Particles {
    /// The amount at the points along the radius, relative to the largest possible one.
    filling: Field,
    radius: Expr,
    largest: Expr,
    start: Expr,
}

/// A part of the electrolyte where a reaction takes place.
struct Site {
    region: Region,
    domain: DomainId,
    /// The potential of the metal there.
    metal: Expr,
    /// The side of the metal, if it is another one.
    opposite: Option<(Region, DomainId)>,
}

/// Values of the filling and the concentration for which roots and logarithms exist.
fn limited(filling: &Expr) -> Expr {
    const SMALL: f64 = 1e-6;
    filling.max(&SMALL.into()).min(&(1.0 - SMALL).into())
}

pub(crate) fn create_electrolyte<'a>(
    setup: &mut Setup<'a>,
    study: StudyKind,
) -> Result<Option<ActiveElectrolyte<'a>>, ModelError> {
    let Some(section) = setup.document.section("electrolyte") else {
        let mut electrodes = setup.document.subsections("electrode");
        return match electrodes.next() {
            Some(electrode) => {
                let message = "[electrode] requires [electrolyte]";
                Err(ModelError::new(electrode.line, message))
            }
            None => Ok(None),
        };
    };
    let is_possible = match study {
        StudyKind::Stationary | StudyKind::Transient => true,
        StudyKind::Harmonic(_) => setup.has_operating_point,
        StudyKind::Modes | StudyKind::Buckling => false,
    };
    if !is_possible {
        let message = "[electrolyte] requires a stationary or time-dependent study, or \"operating_point\" with a frequency";
        return Err(ModelError::new(section.line, message));
    }
    let element = read_element(section, Element::Quadratic)?;
    let potential = create_field(setup, section, "electrolyte_potential", 1, element)?;
    setup.define_unknown("Ve", potential.field, 0)?;
    let concentration = match section.get("initial") {
        Some(_) => {
            let part = create_field(setup, section, "salt_concentration", 1, element)?;
            setup.define_unknown("ce", part.field, 0)?;
            Some(part)
        }
        None => None,
    };
    let mut electrodes: Vec<Electrode<'a>> = Vec::new();
    for section in setup.document.subsections("electrode") {
        let electrode = create_electrode(setup, section, &potential, study)?;
        for other in &electrodes {
            let is_twice = match (&other.target, &electrode.target) {
                (Target::Boundaries(a), Target::Boundaries(b)) => a.iter().any(|id| b.contains(id)),
                (Target::Domains(a), Target::Domains(b)) => a.iter().any(|id| b.contains(id)),
                _ => false,
            };
            if is_twice {
                let message = format!("Overlaps with [{}]", other.section.name());
                return Err(ModelError::new(section.line, message));
            }
        }
        electrodes.push(electrode);
    }
    for reaction in setup.document.subsections("reaction") {
        let failed = |message: String| Err(ModelError::new(reaction.line, message));
        let (entry, name) = (reaction.require("electrode")?, &reaction.path[1]);
        let mut names = electrodes.iter().map(|electrode| &electrode.name);
        if !names.any(|name| *name == entry.value) {
            return Err(entry.error(format!("Unknown electrode \"{}\"", entry.value)));
        }
        if !is_name(name) {
            return failed(format!("Invalid name of reaction: \"{name}\""));
        }
        if electrodes.iter().any(|electrode| electrode.name == *name) {
            return failed(format!("\"{name}\" is already the name of an electrode"));
        }
    }
    Ok(Some(ActiveElectrolyte {
        potential,
        concentration,
        electrodes,
    }))
}

fn create_electrode<'a>(
    setup: &mut Setup<'a>,
    section: &'a Section,
    potential: &Active<'_>,
    study: StudyKind,
) -> Result<Electrode<'a>, ModelError> {
    let name = section.path[1].clone();
    if !is_name(&name) {
        let message = format!("Invalid name of electrode: \"{name}\"");
        return Err(ModelError::new(section.line, message));
    }
    let target = setup.target(section)?;
    if let Target::Domains(ids) = &target
        && let Some(id) = ids.iter().find(|id| !potential.domains.contains(id))
    {
        let domain = &setup.problem.mesh().domain_names()[id.0];
        let message = format!("[electrolyte] not active in \"{domain}\"");
        return Err(ModelError::new(section.line, message));
    }
    let mut names = setup.given.clone();
    names.extend(setup.global_names.clone());
    let metal = match (section.get("potential"), section.get("current")) {
        (Some(_), Some(entry)) => return Err(entry.error("Not compatible with \"potential\"")),
        (Some(entry), None) => Metal::Given(entry.formula(&names)?),
        (None, Some(entry)) => {
            let key = format!("potential_{name}");
            let field = setup.problem.add_field(&key, 1, Element::Uniform);
            setup.define(&key, field.value(0))?;
            setup.global_names.insert(key, field.value(0));
            Metal::Unknown(field, entry.formula(&names)?)
        }
        (None, None) => Metal::Described,
    };
    let particles = match section.get("particle_radius") {
        None => None,
        Some(entry) => {
            let Target::Domains(domains) = &target else {
                return Err(entry.error("Only available for a domain"));
            };
            if !matches!(study, StudyKind::Transient) {
                return Err(entry.error("Time-dependent study required"));
            }
            let radius = entry.formula(&setup.given)?;
            let element = setup.problem.element(potential.field);
            let key = format!("filling_{name}");
            let filling = setup.problem.add_field(&key, POINTS, element);
            if domains.len() < setup.all_domains().len() {
                setup.problem.restrict(filling, domains);
            }
            let everywhere = |value: Expr| -> Vec<(DomainId, Expr)> {
                domains.iter().map(|&id| (id, value.clone())).collect()
            };
            let surface = setup.piecewise(&everywhere(filling.value(POINTS - 1)));
            let mean = setup.piecewise(&everywhere(Spheres::new(POINTS).mean(filling)));
            setup.define(&key, surface)?;
            setup.define(&format!("mean_filling_{name}"), mean)?;
            Some(Particles {
                filling,
                radius,
                largest: section
                    .require("maximum_concentration")?
                    .formula(&setup.given)?,
                start: section.require("initial_filling")?.formula(&setup.given)?,
            })
        }
    };
    Ok(Electrode {
        section,
        name,
        target,
        metal,
        particles,
    })
}

/// What other physics provide.
pub(crate) struct Surroundings<'s, 'a> {
    /// The potential of the metal, if currents flow in it.
    pub electric: Option<&'s Active<'a>>,
    pub heat: Option<&'s Active<'a>>,
    pub fluids: &'s Fluids,
}

impl Surroundings<'_, '_> {
    fn temperature(
        &self,
        setup: &Setup<'_>,
        section: &Section,
        domain: DomainId,
    ) -> Result<Expr, ModelError> {
        /// 25 °C, at which most properties are measured.
        const USUAL: f64 = 298.15;
        if let Some(heat) = self.heat.filter(|heat| heat.domains.contains(&domain)) {
            return Ok(heat.field.value(0));
        }
        match section.get("temperature") {
            Some(entry) => entry.formula(&setup.names),
            None => Ok(USUAL.into()),
        }
    }

    fn has_metal(&self, domain: DomainId) -> bool {
        self.electric
            .is_some_and(|electric| electric.domains.contains(&domain))
    }

    fn add_heat(&self, setup: &mut Setup<'_>, site: (Region, DomainId), power: &Expr) {
        if let Some(heat) = self.heat.filter(|heat| heat.domains.contains(&site.1)) {
            add_heat_source(&mut setup.problem, site.0, heat.field, power);
        }
    }
}

pub(crate) fn add_electrolyte(
    setup: &mut Setup<'_>,
    active: &ActiveElectrolyte<'_>,
    others: &Surroundings<'_, '_>,
    has_rates: bool,
    initial: &mut Vec<Initial>,
) -> Result<(), ModelError> {
    let section = active.potential.section;
    let charge: Expr = match section.get("charge_number") {
        Some(entry) => entry.positive(&setup.given)?.into(),
        None => 1.0.into(),
    };
    let potential = active.potential.field;
    let mut currents = Vec::new();
    for &domain in &active.potential.domains {
        let region = Region::Domain(domain);
        let porosity = setup.optional_property(domain, "porosity")?;
        // The share of a cross-section that carries as well as a free electrolyte. Pores are
        // longer than the straight way.
        let share = match (&porosity, setup.optional_property(domain, "tortuosity")?) {
            (Some(porosity), Some(tortuosity)) => porosity / tortuosity,
            (Some(porosity), None) => porosity.pow(1.5),
            (None, Some(tortuosity)) => 1.0 / tortuosity,
            (None, None) => 1.0.into(),
        };
        let salt = match &active.concentration {
            Some(part) => Some(Salt {
                concentration: part.field,
                diffusivity: &share * setup.property(domain, "diffusivity")?,
                transference: setup.property(domain, "transference_number")?,
                thermodynamic_factor: setup
                    .optional_property(domain, "thermodynamic_factor")?
                    .unwrap_or(1.0.into()),
                charge: charge.clone(),
            }),
            None => None,
        };
        let electrolyte = Electrolyte {
            potential,
            conductivity: &share * setup.property(domain, "ionic_conductivity")?,
            temperature: others.temperature(setup, section, domain)?,
            salt,
        };
        let current = electrolyte.current(&setup.problem);
        let inward: Vec<Expr> = current.iter().map(|j| -j).collect();
        add_flux(&mut setup.problem, region, potential, 0, &inward);
        let field = electric_field(&setup.problem, potential);
        let power = sum(field.iter().zip(&current).map(|(e, j)| e * j));
        others.add_heat(setup, (region, domain), &power);
        if let (Some(salt), Some(part)) = (&electrolyte.salt, &active.concentration) {
            let flux = salt.flux(&current);
            let inward: Vec<Expr> = flux.iter().map(|n| -n).collect();
            add_flux(&mut setup.problem, region, part.field, 0, &inward);
            let stream = others.fluids.stream(domain);
            if has_rates || stream.is_some() {
                let share = porosity.clone().unwrap_or(1.0.into());
                add_storage(&mut setup.problem, region, part.field, &share);
            }
            if let Some(stream) = stream {
                add_transport(setup, part, stream, &1.0.into(), &salt.diffusivity)?;
            }
        }
        currents.push((domain, current));
    }
    let current = setup.piecewise_vector(&currents);
    setup.define_vector("Je", &current)?;
    setup.output("electrolyte_current_density", current);

    for electrode in &active.electrodes {
        add_electrode(setup, active, electrode, others, &charge)?;
    }
    let is_prescribed = add_conditions(setup, active, &charge)?;
    if let Some(part) = &active.concentration {
        let entry = section.require("initial")?;
        let start = entry.formula(&setup.given)?;
        if (!has_rates || setup.has_operating_point) && !is_prescribed {
            keep_amount(setup, part, &start)?;
        }
        initial.push((part.field, 0, start));
    }
    guess_potentials(setup, active, others, initial)
}

/// Without a study in time, only this decides on how much salt there is.
fn keep_amount(setup: &mut Setup<'_>, part: &Active<'_>, start: &Expr) -> Result<(), ModelError> {
    let regions: Vec<Region> = part.domains.iter().map(|&id| Region::Domain(id)).collect();
    let volume = total_area(setup, &regions)?;
    let supply = setup.problem.add_field("salt_supply", 1, Element::Uniform);
    for (&domain, region) in part.domains.iter().zip(regions) {
        let slot = part.field.value_slot(0);
        // Only pores contain salt.
        let share = setup.optional_property(domain, "porosity")?;
        let share = share.unwrap_or(1.0.into());
        setup
            .problem
            .add_term(region, slot, -&share * supply.value(0));
        let excess = share * (start - part.field.value(0)) / volume;
        setup.problem.add_term(region, supply.value_slot(0), excess);
    }
    Ok(())
}

/// The sections such as `[reaction.a]` that belong to an electrode.
fn further_reactions<'a>(
    setup: &Setup<'a>,
    electrode: &str,
) -> Result<Vec<&'a Section>, ModelError> {
    let mut found = Vec::new();
    for section in setup.document.subsections("reaction") {
        if section.require("electrode")?.value == electrode {
            found.push(section);
        }
    }
    Ok(found)
}

/// Where the reactions of an electrode take place.
fn find_sites(
    setup: &Setup<'_>,
    electrolyte: &Active<'_>,
    electrode: &Electrode<'_>,
    others: &Surroundings<'_, '_>,
) -> Result<Vec<Site>, ModelError> {
    let line = electrode.section.line;
    let single = match &electrode.metal {
        Metal::Described => None,
        Metal::Given(value) => Some(value.clone()),
        Metal::Unknown(field, _) => Some(field.value(0)),
    };
    let missing = |place: &str| {
        let message =
            format!("{place}: \"potential\", \"current\" or [electric] with currents required");
        ModelError::new(line, message)
    };
    let mesh = setup.problem.mesh();
    let mut sites = Vec::new();
    match &electrode.target {
        Target::Domains(ids) => {
            for &domain in ids {
                let metal = match (&single, others.electric) {
                    (Some(value), _) => value.clone(),
                    (None, Some(electric)) if electric.domains.contains(&domain) => {
                        electric.field.value(0)
                    }
                    _ => {
                        return Err(missing(&format!(
                            "Domain \"{}\"",
                            mesh.domain_names()[domain.0]
                        )));
                    }
                };
                let region = Region::Domain(domain);
                sites.push(Site {
                    region,
                    domain,
                    opposite: single.is_none().then_some((region, domain)),
                    metal,
                });
            }
        }
        Target::Boundaries(ids) => {
            for &boundary in ids {
                let is_outer = |id: &DomainId| !electrolyte.domains.contains(id);
                let inner = inner_domains(setup, boundary, &electrolyte.domains);
                if inner.is_empty() {
                    let name = &mesh.boundary_names()[boundary.0];
                    let message = format!("Boundary \"{name}\" not adjacent to [electrolyte]");
                    return Err(ModelError::new(line, message));
                }
                if let Some(value) = &single {
                    for domain in inner {
                        sites.push(Site {
                            region: Region::Side(boundary, domain),
                            domain,
                            metal: value.clone(),
                            opposite: None,
                        });
                    }
                    continue;
                }
                let electric = others.electric;
                let metals: Vec<DomainId> = electric
                    .map(|electric| electric.domains.iter().copied().filter(is_outer).collect())
                    .unwrap_or_default();
                let contacts = touching_domains(setup, &electrolyte.domains, &metals);
                let before = sites.len();
                for (_, domain, other) in contacts.into_iter().filter(|c| c.0 == boundary) {
                    let electric = electric.expect("it has domains");
                    sites.push(Site {
                        region: Region::Side(boundary, domain),
                        domain,
                        metal: electric.field.neighbor(0),
                        opposite: Some((Region::Side(boundary, other), domain)),
                    });
                }
                if sites.len() == before {
                    let name = &mesh.boundary_names()[boundary.0];
                    return Err(missing(&format!("Boundary \"{name}\"")));
                }
            }
        }
    }
    Ok(sites)
}

/// The domains of a list on either side of a boundary.
fn inner_domains(setup: &Setup<'_>, boundary: BoundaryId, domains: &[DomainId]) -> Vec<DomainId> {
    let mesh = setup.problem.mesh();
    let mut found = Vec::new();
    let facets = mesh.boundary_facets().iter();
    for facet in facets.filter(|facet| facet.boundary == boundary) {
        for (cell, _) in mesh.facet_sides(facet) {
            let domain = mesh.cell_domain(cell);
            if domains.contains(&domain) && !found.contains(&domain) {
                found.push(domain);
            }
        }
    }
    found
}

fn add_electrode(
    setup: &mut Setup<'_>,
    active: &ActiveElectrolyte<'_>,
    electrode: &Electrode<'_>,
    others: &Surroundings<'_, '_>,
    charge: &Expr,
) -> Result<(), ModelError> {
    let section = electrode.section;
    let potential = active.potential.field;
    let sites = find_sites(setup, &active.potential, electrode, others)?;
    let mut reactions = further_reactions(setup, &electrode.name)?;
    if section.get("exchange_current").is_some() || reactions.is_empty() {
        reactions.insert(0, section);
    }
    let is_boundary = matches!(electrode.target, Target::Boundaries(_));
    let mut names = setup.names.clone();
    if is_boundary {
        setup.define_normal(&mut names);
    }
    if let Some(part) = &active.concentration {
        /// In mol/m³.
        const SMALL: f64 = 1e-6;
        names.insert("ce".to_owned(), part.field.value(0).max(&SMALL.into()));
    }
    if let Some(particles) = &electrode.particles {
        let surface = particles.filling.value(POINTS - 1);
        names.insert("filling".to_owned(), limited(&surface));
    }
    let area: Expr = match (&electrode.particles, section.get("active_fraction")) {
        _ if is_boundary => 1.0.into(),
        (Some(particles), Some(entry)) => 3.0 * entry.formula(&setup.given)? / &particles.radius,
        _ => section.require("area")?.formula(&names)?,
    };
    let mut total = Vec::new();
    let mut shares: Vec<Vec<(DomainId, [Expr; 2])>> = vec![Vec::new(); reactions.len()];
    for site in &sites {
        let temperature = others.temperature(setup, active.potential.section, site.domain)?;
        let mut current = Expr::constant(0.0);
        let mut cations = Expr::constant(0.0);
        let mut heating = Expr::constant(0.0);
        for (index, reaction) in reactions.iter().enumerate() {
            let formula = |key: &str| -> Result<Option<Expr>, ModelError> {
                let entry = reaction.get(key);
                entry.map(|entry| entry.formula(&names)).transpose()
            };
            let required = |key: &str| reaction.require(key)?.formula(&names);
            let equilibrium = required("equilibrium")?;
            let overpotential = &site.metal - potential.value(0) - equilibrium;
            let kinetics = Kinetics {
                exchange_current: required("exchange_current")?,
                transfer: match reaction.get("transfer") {
                    Some(entry) => {
                        let values = entry.formulas(&names, 2)?;
                        [values[0].clone(), values[1].clone()]
                    }
                    None => [0.5.into(), 0.5.into()],
                },
                temperature: temperature.clone(),
                is_linear: match reaction.get("kinetics") {
                    None => false,
                    Some(entry) => match entry.value.as_str() {
                        "butler_volmer" => false,
                        "linear" => true,
                        _ => return Err(entry.error("Valid values: butler_volmer, linear")),
                    },
                },
            };
            let mut part = kinetics.current(&overpotential);
            if let Some(largest) = formula("limiting_current")? {
                // Resistances of the reaction and of the way to it add up.
                part = &part / (1.0 + part.abs() / largest);
            }
            let share = formula("cation_fraction")?.unwrap_or(1.0.into());
            cations = cations + share * &part;
            let reversible = match formula("entropy")? {
                Some(slope) => &temperature * slope,
                None => 0.0.into(),
            };
            heating = heating + &part * (&overpotential + reversible);
            current = current + &part;
            shares[index].push((site.domain, [part, overpotential]));
        }
        let per_volume = &area * &current;
        let problem = &mut setup.problem;
        add_charge(problem, site.region, potential, &per_volume);
        if let Some((region, domain)) = &site.opposite {
            let electric = others.electric.expect("the metal is described");
            let leaving = match region {
                Region::Domain(_) => -&per_volume,
                _ => -other_side(&per_volume, *domain),
            };
            add_charge(problem, *region, electric.field, &leaving);
        }
        if let Some(part) = &active.concentration {
            let supply = &area * cations / (charge * FARADAY);
            add_source(problem, site.region, part.field, &supply);
        }
        others.add_heat(setup, (site.region, site.domain), &(&area * heating));
        total.push((site.region, site.domain, area.clone(), current));
    }
    if let Some(particles) = &electrode.particles {
        for (_, domain, ..) in &total {
            let name = &setup.problem.mesh().domain_names()[domain.0];
            let surface = particles.filling.value(POINTS - 1);
            setup.checks.push(Check {
                message: format!(
                    "Particles in \"{name}\" empty or full; \"stop\" in [study] can end it before"
                ),
                region: Region::Domain(*domain),
                value: (surface - 0.5).abs(),
                limit: 0.5,
                is_for_volumes: false,
            });
        }
        for (region, _, _, current) in &total {
            let entry = section.require("particle_diffusivity")?;
            let diffusivity = |filling: &Expr| {
                let mut names = names.clone();
                names.insert("filling".to_owned(), limited(filling));
                entry.formula(&names)
            };
            diffusivity(&0.5.into())?;
            Spheres::new(POINTS).add(
                &mut setup.problem,
                *region,
                particles.filling,
                &particles.radius,
                &|filling| diffusivity(filling).expect("the formula is valid"),
                &(current / (charge * FARADAY * &particles.largest)),
            );
        }
    }
    if let Metal::Unknown(field, supply) = &electrode.metal {
        let regions: Vec<Region> = total.iter().map(|(region, ..)| *region).collect();
        let size = total_area(setup, &regions)?;
        for (region, _, area, current) in &total {
            let excess = area * current - supply / size;
            setup.problem.add_term(*region, field.value_slot(0), excess);
        }
    }
    // Results, each per area of the electrode.
    let mut results = vec![(
        format!("reaction_{}", electrode.name),
        total
            .into_iter()
            .map(|(_, domain, _, current)| (domain, current))
            .collect::<Vec<_>>(),
    )];
    for (reaction, parts) in reactions.iter().zip(shares) {
        let name = &reaction.path[1];
        if reaction.path[0] == "reaction" {
            let parts = parts.iter().map(|(id, [part, _])| (*id, part.clone()));
            results.push((format!("reaction_{name}"), parts.collect()));
        }
        let parts = parts.into_iter().map(|(id, [_, voltage])| (id, voltage));
        results.push((format!("overpotential_{name}"), parts.collect()));
    }
    for (name, mut parts) in results {
        parts.dedup_by_key(|(domain, _)| *domain);
        if is_boundary {
            let value = match &parts[..] {
                [(_, value)] => value.clone(),
                _ => setup.piecewise(&parts),
            };
            setup.define_on_boundaries(&name, value);
        } else {
            let value = setup.piecewise(&parts);
            setup.define(&name, value)?;
        }
    }
    Ok(())
}

/// Reads sections such as `[electrolyte.left]`, and returns whether one of them prescribes
/// the concentration.
fn add_conditions(
    setup: &mut Setup<'_>,
    active: &ActiveElectrolyte<'_>,
    charge: &Expr,
) -> Result<bool, ModelError> {
    let mut is_prescribed = false;
    for (section, target) in conditions(setup, "electrolyte")? {
        let mut any = false;
        if let Some(entry) = section.get("potential") {
            any = true;
            let value = Some(entry.formula(&setup.given)?);
            let targets = boundaries(entry, &target)?;
            prescribe(setup, &active.potential, section, targets, &[value])?;
        }
        let entries = ["concentration", "inflow"].map(|key| section.get(key));
        if active.concentration.is_none()
            && let Some(entry) = entries.into_iter().flatten().next()
        {
            return Err(entry.error("\"initial\" in [electrolyte] required"));
        }
        if let (Some(entry), Some(part)) = (entries[0], &active.concentration) {
            any = true;
            is_prescribed = true;
            let value = Some(entry.formula(&setup.given)?);
            let targets = boundaries(entry, &target)?;
            prescribe(setup, part, section, targets, &[value])?;
        }
        for key in ["current_density", "inflow"] {
            let Some(entry) = section.get(key) else {
                continue;
            };
            any = true;
            let domains = &active.potential.domains;
            let (regions, names) = setup.load_regions(section, &target, domains)?;
            let supply = entry.formula(&names)?;
            for region in regions {
                let mut amount = supply.clone();
                if key == "current_density" {
                    add_charge(&mut setup.problem, region, active.potential.field, &supply);
                    // Cations carry it.
                    amount = supply.clone() / (charge * FARADAY);
                }
                if let Some(part) = &active.concentration {
                    add_source(&mut setup.problem, region, part.field, &amount);
                }
            }
        }
        if !any {
            let known = "potential, concentration, current_density and inflow";
            return Err(no_condition(section, known));
        }
    }
    Ok(is_prescribed)
}

/// Starts from potentials at which nothing reacts, as far as they are known.
///
/// Reactions depend on them so strongly that a solution is hard to find from elsewhere.
fn guess_potentials(
    setup: &mut Setup<'_>,
    active: &ActiveElectrolyte<'_>,
    others: &Surroundings<'_, '_>,
    initial: &mut Vec<Initial>,
) -> Result<(), ModelError> {
    let mut names: Names = setup.given.clone();
    let section = active.potential.section;
    let temperature = match others.heat.map(|heat| heat.section.get("initial")) {
        Some(Some(entry)) => entry.formula(&setup.given)?,
        _ => 298.15.into(),
    };
    names.insert("T".to_owned(), temperature);
    if let Some(entry) = section.get("initial") {
        names.insert("ce".to_owned(), entry.formula(&setup.given)?);
    }
    // The potential of each electrode relative to the electrolyte, where nothing else is
    // needed for it.
    let mut voltages = Vec::new();
    for electrode in &active.electrodes {
        let mut names = names.clone();
        if let Some(particles) = &electrode.particles {
            names.insert("filling".to_owned(), limited(&particles.start));
            for point in 0..POINTS {
                initial.push((particles.filling, point, particles.start.clone()));
            }
        }
        let entry = electrode.section.get("equilibrium");
        let further = further_reactions(setup, &electrode.name)?;
        let entry = entry.or_else(|| further.first()?.get("equilibrium"));
        if let Some(voltage) = entry.and_then(|entry| entry.formula(&names).ok()) {
            voltages.push((electrode, voltage));
        }
    }
    // Which metal belongs to an electrode.
    let metals = |setup: &Setup<'_>, electrode: &Electrode<'_>| match &electrode.target {
        Target::Domains(ids) => ids.clone(),
        Target::Boundaries(ids) => {
            let mut found = Vec::new();
            for &id in ids {
                let sides = inner_domains(setup, id, &setup.all_domains());
                found.extend(sides.into_iter().filter(|&side| others.has_metal(side)));
            }
            found
        }
    };
    let mut fixed = Vec::new();
    for (section, target) in conditions(setup, "electric")? {
        if let (Some(entry), Target::Boundaries(ids)) = (section.peek("potential"), target)
            && let Ok(value) = entry.formula(&setup.given)
        {
            for id in ids {
                let sides = inner_domains(setup, id, &setup.all_domains());
                fixed.extend(sides.into_iter().map(|side| (side, value.clone())));
            }
        }
    }
    let known = voltages.iter().find_map(|(electrode, voltage)| {
        let metal = match &electrode.metal {
            Metal::Given(value) => value.clone(),
            Metal::Unknown(..) => return None,
            Metal::Described => {
                let own = metals(setup, electrode);
                let mut fixed = fixed.iter();
                fixed.find(|(side, _)| own.contains(side))?.1.clone()
            }
        };
        Some(metal - voltage)
    });
    let level = known.unwrap_or(0.0.into());
    // Unknowns such as those of circuits have no value yet.
    let is_plain = std::cell::Cell::new(true);
    level.substitute(&|symbol| {
        let plain = matches!(symbol, Symbol::Coordinate(_) | Symbol::Time);
        is_plain.set(is_plain.get() && plain);
        None
    });
    if !is_plain.get() {
        return Ok(());
    }
    initial.push((active.potential.field, 0, level.clone()));
    let mut parts = Vec::new();
    for (electrode, voltage) in &voltages {
        match &electrode.metal {
            Metal::Given(_) => {}
            Metal::Unknown(field, _) => initial.push((*field, 0, &level + voltage)),
            Metal::Described => {
                let own = metals(setup, electrode).into_iter();
                parts.extend(own.map(|domain| (domain, &level + voltage)));
            }
        }
    }
    if let Some(electric) = others
        .electric
        .filter(|e| e.section.get("initial").is_none())
    {
        let parts = parts.into_iter();
        let parts = parts.map(|(domain, value)| (electric.field, domain, value));
        setup.starts.extend(parts);
    }
    Ok(())
}
