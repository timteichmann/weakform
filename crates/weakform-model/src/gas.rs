//! The section `[gas]`: compressible flow.

use weakform_fem::{Element, Field, Region, approaching};
use weakform_mesh::{BoundaryId, DomainId};
use weakform_physics::*;
use weakform_symbolic::{Expr, FieldId, Symbol, sum};

use crate::ModelError;
use crate::document::{Entry, Section};
use crate::formula::{Names, constant, split_list};
use crate::gas_mesh::AVERAGES;
use crate::gas_method::choose_element;
use crate::mixture::{amounts_at, entering_shares, initial_shares};
use crate::periodic::total_area;
use crate::physics::{
    Active, INCOMING_TURBULENCE, Initial, TURBULENT_PRANDTL_NUMBER, TurbulenceStart, boundaries,
    conditions, create_field, no_condition,
};
use crate::porous::{is_compressible, skeleton_velocity};
use crate::setup::{Check, Setup, magnitude, share_of};
use crate::species::{Species, create_species};

pub(crate) struct GasFlow<'a> {
    pub active: Active<'a>,
    /// The domains that contain its cells, which have others with the same place for all other
    /// physics if the gas has a mesh of its own.
    pub cells: Vec<DomainId>,
    /// What other physics know of the state.
    pub seen: Field,
    pub gas: Gas,
    /// The substances whose properties count for those of the gas.
    pub species: Option<Species<'a>>,
    pub turbulence: Option<GasTurbulence>,
}

/// Where the gas is and where it flows through boundaries.
pub(crate) struct GasPlace {
    pub regions: GasRegions,
    pub openings: Vec<Opening>,
    /// All other sides of boundaries at the edge of the gas.
    pub walls: Vec<(BoundaryId, DomainId)>,
}

pub(crate) struct Opening {
    pub boundary: BoundaryId,
    pub domain: DomainId,
    /// What leaves per area and time.
    pub mass: Expr,
    /// The density of what enters.
    pub density: Expr,
}

/// Viscosity and conductivity.
type Friction = (Expr, Expr);

/// What lies beyond a boundary of the gas.
#[derive(Clone, Copy, PartialEq)]
enum Beyond {
    Nothing,
    Other(DomainId),
    /// Gas of another domain.
    Gas,
    /// Gas of the same domain.
    Same,
}

/// A boundary with the domain of the gas on one side.
#[derive(Clone, Copy)]
struct Edge {
    boundary: BoundaryId,
    domain: DomainId,
    beyond: Beyond,
}

pub(crate) fn create_gas<'a>(
    setup: &mut Setup<'a>,
    has_heat: bool,
) -> Result<Option<GasFlow<'a>>, ModelError> {
    let Some(section) = setup.document.section("gas") else {
        return Ok(None);
    };
    let count = setup.problem.dimension() + 2;
    let start = section.require("initial")?;
    // Any place in the gas serves to find out what is typical.
    let domains = setup.active_domains(section)?;
    let mesh = setup.problem.mesh();
    let cell = (0..mesh.cell_count()).find(|&cell| domains.contains(&mesh.cell_domain(cell)));
    let corners = mesh.cell_vertices(cell.unwrap_or(0));
    let place: [f64; 3] = std::array::from_fn(|axis| {
        let values = corners.iter().map(|&vertex| mesh.vertices()[vertex][axis]);
        values.sum::<f64>() / corners.len() as f64
    });
    let typical = |value: &Expr| {
        let value = value.substitute(&|symbol| match symbol {
            Symbol::Coordinate(axis) => Some(place[axis].into()),
            Symbol::Time => Some(0.0.into()),
            _ => None,
        });
        constant(&value).filter(|value| value.is_finite() && *value > 0.0)
    };
    let values = start.formulas(&setup.given, count)?;
    let (Some(density), Some(pressure)) = (typical(&values[0]), typical(&values[count - 1])) else {
        return Err(start.error("Positive density and pressure required"));
    };
    let gas_constant = section.require("gas_constant")?.positive(&setup.given)?;
    let temperature = pressure / (density * gas_constant);
    let main = read_pure(setup, section, &[gas_constant], temperature)?;
    let mut gas = Gas {
        typical_density: density,
        typical_speed: (pressure / density).sqrt(),
        main: main.into_iter().next().expect("one was requested"),
        parts: Vec::new(),
    };
    let mixed = setup.document.section("species");
    let mixed = mixed.filter(|species| species.get("gas_constant").is_some());
    let ratio = gas.main.ratio(temperature);
    let element = choose_element(setup, section, &domains, (ratio, mixed.is_some()))?;
    let active = create_field(setup, section, "conserved", count, element)?;
    let field = active.field;
    let species = match mixed {
        Some(section) => {
            let names = section.require("names")?;
            let count = split_list(&names.value).len();
            let constants = section.require("gas_constant")?;
            let values = constants.numbers(&setup.given, count)?;
            if values.iter().any(|value| *value <= 0.0) {
                return Err(constants.error("Positive values required"));
            }
            let pure = read_pure(setup, section, &values, temperature)?;
            let species = create_species(setup, Some(field))?;
            let parts = species.iter().flat_map(|species| &species.parts);
            gas.parts = parts.map(|part| part.field).zip(pure).collect();
            species
        }
        None => None,
    };
    let cells = setup.gas_mesh.copies(&active.domains);
    let seen = match setup.gas_mesh.exists() {
        true => {
            setup.problem.restrict(field, &cells);
            let seen = (setup.problem).add_field("gas_average", count, AVERAGES);
            setup.problem.restrict(seen, &active.domains);
            seen
        }
        false => field,
    };
    let turbulence = match section.get("turbulent") {
        Some(entry) if entry.value != "spalart_allmaras" && entry.switch().is_err() => {
            return Err(entry.error("Valid value: spalart_allmaras"));
        }
        Some(entry) if element != Element::Linear => {
            return Err(entry.error("Requires \"method = volumes\""));
        }
        Some(_) => {
            let turbulence = GasTurbulence::add_fields(&mut setup.problem);
            setup.shapes.add_distance(turbulence.distance);
            for field in [turbulence.strength, turbulence.distance] {
                setup.problem.restrict(field, &cells);
            }
            Some(turbulence)
        }
        None => None,
    };
    // The same with what other physics know of the substances.
    let mut seen_gas = gas.clone();
    let averages = species.iter().flat_map(|species| &species.seen);
    for ((field, _), &average) in seen_gas.parts.iter_mut().zip(averages) {
        *field = average;
    }
    let describe = |gas: &Gas, field: Field, share: &Expr| {
        let (density, velocity, pressure) = gas.primitive(field);
        let temperature = gas.temperature(field);
        let sound = gas.sound(field);
        let speed = magnitude(&velocity);
        let mut values = vec![density, pressure, temperature, sound, speed];
        values.extend(velocity);
        // The fields have no values outside of the gas, by which nothing can be divided.
        let mass = field.value_slot(0);
        for value in values
            .iter_mut()
            .skip(1)
            .filter(|_| !setup.is_everywhere(&active.domains))
        {
            *value = value.substitute(&|symbol| match symbol {
                Symbol::Field(slot) if slot == mass => Some(field.value(0) * share + (1.0 - share)),
                _ => None,
            });
        }
        values
    };
    let own = share_of(&cells);
    let mut values = describe(&gas, field, &own);
    if setup.gas_mesh.exists() {
        // Other cells know the mean of what is there.
        let others = describe(&seen_gas, seen, &(share_of(&active.domains) * (1.0 - &own)));
        let pairs = values.iter().zip(&others);
        values = pairs
            .map(|(own, other)| setup.either(&cells, own, other))
            .collect();
    }
    let velocity = values.split_off(5);
    let [density, pressure, temperature, sound, speed] =
        <[Expr; 5]>::try_from(values).expect("five were given");
    let domains = &active.domains;
    setup.define("rho", density.clone())?;
    for (axis, value) in setup.axes().to_vec().iter().zip(&velocity) {
        setup.define_in(domains, &format!("v{axis}"), value.clone())?;
    }
    setup.define_in(domains, "p", pressure.clone())?;
    // The temperature of solids has the usual name.
    let (name, label) = if has_heat {
        ("T_gas", "gas_temperature")
    } else {
        ("T", "temperature")
    };
    setup.define(name, temperature.clone())?;
    setup.define_in(domains, "speed", speed.clone())?;
    setup.define("mach", &speed / &sound)?;
    setup.output("density", vec![density]);
    setup.output_in(domains, "velocity", velocity);
    setup.output_in(domains, "pressure", vec![pressure]);
    setup.output(label, vec![temperature]);
    setup.output("mach_number", vec![speed / sound]);
    Ok(Some(GasFlow {
        active,
        cells,
        seen,
        gas,
        species,
        turbulence,
    }))
}

/// Reads the heat capacities of gases with given gas constants, one entry for all of them.
fn read_pure(
    setup: &Setup<'_>,
    section: &Section,
    constants: &[f64],
    temperature: f64,
) -> Result<Vec<PureGas>, ModelError> {
    let count = constants.len();
    let Some(entry) = section.get("heat_capacity") else {
        let entry = section.require("heat_capacity_ratio")?;
        let ratios = entry.numbers(&setup.given, count)?;
        if ratios.iter().any(|ratio| *ratio <= 1.0) {
            return Err(entry.error("Value > 1 required"));
        }
        let gases = ratios.into_iter().zip(constants);
        let gases = gases.map(|(ratio, &gas_constant)| PureGas {
            gas_constant,
            heat: StoredHeat::Constant { ratio },
        });
        return Ok(gases.collect());
    };
    if let Some(other) = section.get("heat_capacity_ratio") {
        return Err(other.error("Only one of \"heat_capacity\", \"heat_capacity_ratio\" allowed"));
    }
    // The time stands for the temperature, after it is clear that the formula has none.
    let formulas = |temperature: Expr| {
        let mut names = setup.given.clone();
        names.insert("T".to_owned(), temperature);
        entry.formulas(&names, count)
    };
    if (formulas(temperature.into())?.iter()).any(|value| constant(value).is_none()) {
        return Err(entry.error("Only \"T\" allowed as variable"));
    }
    let unknown = formulas(f64::NAN.into())?;
    let varying = formulas(Expr::symbol(Symbol::Time))?;
    let gases = unknown.iter().zip(&varying).zip(constants);
    let gases = gases.map(|((unknown, varying), &gas_constant)| {
        if let Some(capacity) = constant(unknown) {
            return (capacity > gas_constant).then(|| PureGas {
                gas_constant,
                heat: StoredHeat::Constant {
                    ratio: capacity / (capacity - gas_constant),
                },
            });
        }
        PureGas::with_heat_capacity(gas_constant, temperature, &|temperature| {
            constant(&varying.substitute(&|symbol| match symbol {
                Symbol::Time => Some(temperature.into()),
                _ => None,
            }))
        })
    });
    let gases: Option<Vec<PureGas>> = gases.collect();
    gases.ok_or_else(|| entry.error("Larger value than \"gas_constant\" required"))
}

/// Other physics that the gas may touch.
pub(crate) struct GasNeighbors<'a> {
    pub heat: Option<&'a Active<'a>>,
    pub solid: Option<&'a Active<'a>>,
    /// The velocity and pressure of an incompressible flow.
    pub flow: Option<(&'a Active<'a>, Field)>,
    pub porous: Option<&'a Active<'a>>,
}

pub(crate) fn add_gas(
    setup: &mut Setup<'_>,
    flow: &GasFlow<'_>,
    others: &GasNeighbors<'_>,
    initial: &mut Vec<Initial>,
) -> Result<GasPlace, ModelError> {
    let dimension = setup.problem.dimension();
    let (gas, field) = (&flow.gas, flow.active.field);
    let (section, domains) = (flow.active.section, &flow.cells);
    let mut edges = find_edges(setup, section, &flow.active.domains)?;
    let shell = others.solid.map_or(&[][..], |solid| &solid.boundaries);
    for edge in edges.iter_mut().filter(|e| shell.contains(&e.boundary)) {
        match edge.beyond {
            // A thin wall, which the gas touches from both sides.
            Beyond::Gas => edge.beyond = Beyond::Nothing,
            Beyond::Same => {
                let name = &setup.problem.mesh().boundary_names()[edge.boundary.0];
                let message =
                    format!("[shell] on \"{name}\": separate [gas] domains required on both sides");
                return Err(ModelError::new(section.line, message));
            }
            _ => {}
        }
    }
    let motions = domains
        .iter()
        .map(|&domain| setup.shapes.motion(&setup.problem, domain));
    let motions: Vec<Option<MeshMotion>> = motions.collect();
    let is_moving = motions.iter().any(Option::is_some);
    if is_moving && motions.iter().any(Option::is_none) {
        let message = "[moving_mesh] must contain all or no domains of [gas]";
        return Err(ModelError::new(section.line, message));
    }
    let motion = motions.into_iter().flatten().next();
    let cells = GasRegions {
        motion: motion.clone(),
        stores: domains.iter().map(|&id| Region::Domain(id)).collect(),
        cells: domains.iter().map(|&id| Region::Domain(id)).collect(),
        facets: domains
            .iter()
            .map(|&id| Region::InnerFacetsOf(id))
            .chain(
                edges
                    .iter()
                    .filter(|edge| edge.beyond == Beyond::Gas)
                    .map(|edge| own_side(setup, *edge)),
            )
            .collect(),
    };
    let place = match setup.problem.element(field) {
        Element::Linear => GasRegions::volumes(domains, motion),
        _ => cells,
    };
    add_compressible_flow(&mut setup.problem, &place, field, gas);
    if setup.problem.element(field) == Element::DiscontinuousLinear {
        add_shock_capturing(&mut setup.problem, &place, field, gas);
    }
    add_compressible_storage(&mut setup.problem, &place, field);
    let mut friction = read_friction(setup, domains)?;
    if let Some(turbulence) = &flow.turbulence {
        let Some((viscosity, conductivity)) = &mut friction else {
            let message = "Turbulence requires a material with viscosity and conductivity";
            return Err(ModelError::new(section.line, message));
        };
        turbulence.add(&mut setup.problem, &place, (field, gas), viscosity);
        let eddy = turbulence.eddy_viscosity(viscosity);
        if others.flow.is_none() {
            let mut kinematic = &eddy / gas.value(field, 0);
            if setup.gas_mesh.exists() {
                // Results look for the cells that know it.
                kinematic = setup.either(domains, &kinematic, &0.0.into());
            }
            setup.define("nu_t", kinematic.clone())?;
            setup.output("eddy_viscosity", vec![kinematic]);
        }
        // Turbulence spreads heat almost as fast as momentum.
        let heat_capacity = gas.heat_capacity_at_pressure(field);
        *conductivity = &*conductivity + heat_capacity / TURBULENT_PRANDTL_NUMBER * &eddy;
        *viscosity = &*viscosity + eddy;
    }
    if let Some((viscosity, conductivity)) = &friction {
        if setup.problem.element(field) == Element::Constant {
            let message = "Wall friction requires \"order = 1\" or \"method = volumes\"";
            return Err(ModelError::new(section.line, message));
        }
        let problem = &mut setup.problem;
        add_viscous_flow(problem, &place, field, gas, viscosity, conductivity);
    }
    if let Some(entry) = section.get("gravity") {
        let gravity = entry.formulas(&setup.given, dimension)?;
        for &region in &place.cells {
            add_gas_weight(&mut setup.problem, region, field, gas, &gravity);
        }
    }
    if let Some(entry) = section.get("source") {
        let power = entry.formula(&setup.names)?;
        for &region in &place.cells {
            add_gas_heating(&mut setup.problem, region, field, gas, &power);
        }
    }
    let start = section.require("initial")?;
    let values = start.formulas(&setup.given, dimension + 2)?;
    let shares = initial_shares(setup, flow, &values[0])?;
    let density = values[0].clone();
    let values = gas.stored(field, &read_state(&values, gas, &shares));
    let fields = if flow.seen.id() == field.id() {
        vec![field]
    } else {
        vec![field, flow.seen]
    };
    for field in fields {
        let values = values.iter().cloned().enumerate();
        initial.extend(values.map(|(component, value)| (field, component, value)));
    }

    let motion = place.motion.as_ref();
    let mut open: Vec<Edge> = edges
        .iter()
        .filter(|edge| matches!(edge.beyond, Beyond::Nothing | Beyond::Other(_)))
        .copied()
        .collect();
    let mut openings: Vec<Opening> = Vec::new();
    // How turbulent the gas is that enters, and the walls to which it sticks.
    let mut incoming: Vec<Expr> = Vec::new();
    let mut exchanges: Vec<(Edge, WallExchange)> = Vec::new();
    let mut names = setup.names.clone();
    setup.define_normal(&mut names);
    for (section, target) in conditions(setup, "gas")? {
        let entries =
            ["state", "pressure", "total_pressure", "slip", "wall"].map(|key| section.get(key));
        let mut given = entries.into_iter().flatten();
        let Some(entry) = given.next() else {
            return Err(no_condition(
                section,
                "state, pressure, total_pressure, slip and wall",
            ));
        };
        if let Some(second) = given.next() {
            return Err(second.error("Only one condition allowed"));
        }
        for &boundary in boundaries(entry, &target)? {
            let name = &setup.problem.mesh().boundary_names()[boundary.0];
            let touching = edges.iter().filter(|edge| edge.boundary == boundary);
            if touching.clone().count() == 0 {
                return Err(entry.error(format!("Boundary \"{name}\" not adjacent to gas")));
            }
            if touching
                .clone()
                .any(|e| matches!(e.beyond, Beyond::Gas | Beyond::Same))
            {
                return Err(entry.error(format!("Boundary \"{name}\" inside gas domain")));
            }
            let (selected, rest): (Vec<Edge>, Vec<Edge>) =
                open.iter().partition(|edge| edge.boundary == boundary);
            if selected.is_empty() {
                return Err(entry.error(format!("Boundary \"{name}\": duplicate condition")));
            }
            for &edge in &selected {
                let has_velocity = section.get("velocity").is_some() && motion.is_some();
                let coupled = coupled_with(edge, others, friction.is_some());
                if let Some(physics) = match (entry.key.as_str(), coupled) {
                    // The force on a solid does not depend on the kind of the wall.
                    ("slip" | "wall", Some("solid")) if !has_velocity => None,
                    (_, coupled) => coupled,
                } {
                    let name = &setup.problem.mesh().boundary_names()[boundary.0];
                    let message = format!(
                        "Interface with [{physics}]; no condition required, contact type: [coupling.{name}]"
                    );
                    return Err(entry.error(message));
                }
            }
            open = rest;
            if setup.axis.contains(&boundary) {
                if entry.key != "slip" {
                    return Err(entry.error(format!("Boundary \"{name}\" on axis of symmetry")));
                }
                entry.switch()?;
                continue;
            }
            if matches!(entry.key.as_str(), "state" | "pressure" | "total_pressure") {
                let ratio = match section.get("turbulence") {
                    Some(entry) if flow.turbulence.is_none() => {
                        return Err(entry.error("Requires \"turbulent\" in [gas]"));
                    }
                    Some(entry) => entry.formula(&setup.given)?,
                    None => INCOMING_TURBULENCE.into(),
                };
                incoming.extend(selected.iter().map(|_| ratio.clone()));
            }
            for edge in selected {
                let region = wall(setup, &place, edge);
                let force = match entry.key.as_str() {
                    "state" => {
                        let values = entry.formulas(&names, dimension + 2)?;
                        let shares = entering_shares(setup, flow, edge.boundary, Some(&values[0]))?;
                        let outside = read_state(&values, gas, &shares);
                        let outside_of = Some((outside.as_slice(), shares.as_slice()));
                        let problem = &mut setup.problem;
                        let leaving = add_compressible_boundary(
                            problem, region, field, gas, motion, outside_of,
                        );
                        if values[1..=dimension]
                            .iter()
                            .all(|v| has_field(v, &|id| id == field.id()))
                        {
                            warn_of_return(setup, edge, &leaving[0], &values);
                        }
                        openings.push(Opening {
                            boundary: edge.boundary,
                            domain: edge.domain,
                            mass: leaving[0].clone(),
                            density: outside[0].clone(),
                        });
                        // The gas flows through, so there is nothing to push at.
                        continue;
                    }
                    "pressure" | "total_pressure" => {
                        if entry.key == "pressure" {
                            let is_warm = section.get("total_temperature").is_some();
                            let amounts = amounts_at(setup, edge.boundary)?;
                            if let Some((amounts, _)) = &amounts
                                && !gas.parts.is_empty()
                                && !is_warm
                            {
                                let message =
                                    "\"total_temperature\" required next to \"pressure\" in [gas]";
                                return Err(amounts.error(message));
                            }
                            if !is_warm {
                                warn_of_entering(setup, flow, edge, "total_temperature");
                            } else if !gas.parts.is_empty() && amounts.is_none() {
                                warn_of_entering(setup, flow, edge, "fraction");
                            }
                        }
                        let shares = entering_shares(setup, flow, edge.boundary, None)?;
                        let opening = read_opening((section, entry), &names, dimension, shares)?;
                        let problem = &mut setup.problem;
                        let (leaving, density) =
                            add_gas_opening(problem, region, field, gas, motion, &opening);
                        openings.push(Opening {
                            boundary: edge.boundary,
                            domain: edge.domain,
                            mass: leaving[0].clone(),
                            density,
                        });
                        continue;
                    }
                    "slip" => {
                        entry.switch()?;
                        add_slip_wall(setup, flow, friction.as_ref(), motion, region)
                    }
                    _ => {
                        let Some(friction) = &friction else {
                            let message = "Material with viscosity and conductivity required; frictionless wall: \"slip\"";
                            return Err(entry.error(message));
                        };
                        let temperature = if entry.value == "insulated" {
                            None
                        } else {
                            Some(entry.formula(&names)?)
                        };
                        let velocity = match section.get("velocity") {
                            Some(entry) => entry.formulas(&names, dimension)?,
                            None => wall_velocity(setup, motion, others, edge),
                        };
                        let leaving = add_wall(
                            setup,
                            flow,
                            friction,
                            (edge, region, &mut exchanges),
                            (temperature, velocity),
                        );
                        leaving[..dimension].to_vec()
                    }
                };
                push(setup, others, (edge, motion), &force)?;
            }
        }
    }
    let contacts = read_contacts(setup, &open, others, friction.is_some())?;
    // Nothing passes through the axis of symmetry, which has no area.
    open.retain(|edge| !setup.axis.contains(&edge.boundary));
    // Everything else is a wall along which the gas slides, unless it exchanges heat.
    for edge in open {
        let region = wall(setup, &place, edge);
        let contact = contacts.iter().find(|(id, _)| *id == edge.boundary);
        if let Some((_, contact)) = contact {
            let force = match (contact, &friction) {
                (Contact::Insulated, Some(friction)) => {
                    let velocity = wall_velocity(setup, motion, others, edge);
                    add_wall(
                        setup,
                        flow,
                        friction,
                        (edge, region, &mut exchanges),
                        (None, velocity),
                    )[..dimension]
                        .to_vec()
                }
                _ => add_slip_wall(setup, flow, friction.as_ref(), motion, region),
            };
            push(setup, others, (edge, motion), &force)?;
            continue;
        }
        if let Beyond::Other(material) = edge.beyond
            && let Some(porous) = others.porous.filter(|porous| is_beyond(edge, porous))
        {
            if !gas.parts.is_empty() {
                let message = "[porous] not compatible with \"gas_constant\" in [species]";
                return Err(ModelError::new(porous.section.line, message));
            }
            let region = wall(setup, &place, edge);
            let through = ((edge, region), material, motion);
            let opening = seep(setup, flow, friction.as_ref(), others, through, porous)?;
            openings.push(opening);
            incoming.push(0.0.into());
            continue;
        }
        let warm = others.heat.filter(|heat| is_beyond(edge, heat));
        let fluid = others.flow.filter(|(flow, _)| is_beyond(edge, flow));
        let force = if let (Some(heat), Some(friction)) = (warm, &friction) {
            let temperature = Some(heat.field.value(0));
            let velocity = wall_velocity(setup, motion, others, edge);
            let leaving = add_wall(
                setup,
                flow,
                friction,
                (edge, region, &mut exchanges),
                (temperature, velocity),
            );
            add_heat_source(&mut setup.problem, region, heat.field, &leaving[dimension]);
            leaving[..dimension].to_vec()
        } else if let (Some(_), Some(friction)) = (fluid, &friction) {
            let velocity = wall_velocity(setup, motion, others, edge);
            add_wall(
                setup,
                flow,
                friction,
                (edge, region, &mut exchanges),
                (None, velocity),
            )[..dimension]
                .to_vec()
        } else {
            add_slip_wall(setup, flow, friction.as_ref(), motion, region)
        };
        push(setup, others, (edge, motion), &force)?;
    }
    describe_walls(setup, &exchanges, others.flow.is_some());
    if !setup.is_transient {
        keep_mass(setup, flow, &place, (&edges, &openings), &density)?;
    }
    if let Some(turbulence) = &flow.turbulence {
        /// Height of the cells at walls in units of the viscous layer from which friction is
        /// wrong. The layer ends there.
        const COARSE: f64 = 5.0;
        for (edge, exchange) in &exchanges {
            let name = &setup.problem.mesh().boundary_names()[edge.boundary.0];
            let message = format!(
                "Mesh at \"{name}\" too coarse for turbulent gas, y_plus above {COARSE}; thinner \"first\" in [mesh.layers] required"
            );
            setup.checks.push(Check {
                message,
                region: own_side(setup, *edge),
                value: exchange.distance.clone(),
                limit: COARSE,
                is_for_volumes: false,
            });
        }
        let openings = (&place, &openings[..], &incoming[..]);
        let walls = exchanges.iter().map(|(edge, _)| edge.boundary).collect();
        start_turbulence(setup, flow, turbulence, openings, walls)?;
    }
    setup.can_approach = true;
    let is_open = |edge: &Edge| {
        let mut openings = openings.iter();
        openings.any(|opening| (opening.boundary, opening.domain) == (edge.boundary, edge.domain))
    };
    let walls = edges.iter().filter(|edge| !is_open(edge));
    let walls = walls.filter(|edge| !matches!(edge.beyond, Beyond::Gas | Beyond::Same));
    let walls = walls.map(|edge| (edge.boundary, edge.domain)).collect();
    Ok(GasPlace {
        regions: place,
        openings,
        walls,
    })
}

/// Keeps the mass of gas that is enclosed on all sides, on which nothing else decides
/// without a study in time.
fn keep_mass(
    setup: &mut Setup<'_>,
    flow: &GasFlow<'_>,
    place: &GasRegions,
    (edges, openings): (&[Edge], &[Opening]),
    start: &Expr,
) -> Result<(), ModelError> {
    let is_open = |domain: DomainId| openings.iter().any(|opening| opening.domain == domain);
    let mut rest = flow.active.domains.clone();
    while let Some(first) = rest.pop() {
        // All domains that exchange gas.
        let mut connected = vec![first];
        let mut index = 0;
        while let Some(&domain) = connected.get(index) {
            let own = edges.iter().filter(|edge| edge.domain == domain);
            let shared = own.filter(|edge| edge.beyond == Beyond::Gas);
            let shared: Vec<BoundaryId> = shared.map(|edge| edge.boundary).collect();
            let is_next = |domain: DomainId| {
                let mut sides = edges.iter().filter(|edge| edge.domain == domain);
                sides.any(|edge| edge.beyond == Beyond::Gas && shared.contains(&edge.boundary))
            };
            let (next, others) = rest.into_iter().partition(|&domain| is_next(domain));
            rest = others;
            connected.extend::<Vec<DomainId>>(next);
            index += 1;
        }
        if connected.iter().any(|&domain| is_open(domain)) {
            continue;
        }
        let copies = setup.gas_mesh.copies(&connected);
        let cells: Vec<Region> = copies.iter().map(|&id| Region::Domain(id)).collect();
        let volume = total_area(setup, &cells)?;
        let name = format!("gas_supply_{}", first.0);
        let supply = setup.problem.add_field(&name, 1, Element::Uniform);
        let (field, gas) = (flow.active.field, &flow.gas);
        let unit = gas.typical_density * volume;
        for (region, domain) in cells.into_iter().zip(copies) {
            // The gas may be compressed, but not what it fills initially.
            setup.final_terms.push((region, supply, -start / unit));
            let problem = &mut setup.problem;
            let mass = gas.value(field, 0) / unit;
            problem.add_term(region, supply.value_slot(0), -mass);
            let store = match place.has_volumes() {
                true => Region::Volumes(domain),
                false => region,
            };
            problem.add_term(store, field.value_slot(0), -supply.value(0));
        }
    }
    Ok(())
}

/// Reads an opening of which only the pressure is known, or that of a reservoir.
fn read_opening(
    (section, entry): (&Section, &Entry),
    names: &Names,
    dimension: usize,
    shares: Vec<Expr>,
) -> Result<GasOpening, ModelError> {
    let pressure = entry.formula(names)?;
    if entry.key == "pressure" {
        let temperature = section.get("total_temperature");
        let temperature = temperature.map(|entry| entry.formula(names)).transpose()?;
        return Ok(GasOpening::Pressure {
            pressure,
            surroundings: temperature.map(|temperature| (temperature, shares)),
        });
    }
    let direction = match section.get("direction") {
        Some(entry) => {
            let direction = entry.formulas(names, dimension)?;
            let length = magnitude(&direction);
            Some(direction.iter().map(|value| value / &length).collect())
        }
        None => None,
    };
    Ok(GasOpening::Reservoir {
        pressure,
        temperature: section.require("total_temperature")?.formula(names)?,
        direction,
        shares,
    })
}

/// Defines names for what the gas exchanges with walls to which it sticks.
fn describe_walls(setup: &mut Setup<'_>, exchanges: &[(Edge, WallExchange)], has_liquid: bool) {
    if exchanges.is_empty() {
        return;
    }
    let meshes = &setup.gas_mesh;
    // Only the cells of the gas know its state, whichever mesh a boundary is taken from.
    let on = |boundary: BoundaryId| {
        let own = meshes.own_boundary(boundary);
        let share = Expr::symbol(Symbol::Boundary(boundary.0));
        match own == boundary {
            true => share,
            false => share + Expr::symbol(Symbol::Boundary(own.0)),
        }
    };
    let shares = exchanges.iter().map(|(edge, _)| {
        on(edge.boundary) * Expr::symbol(Symbol::Domain(meshes.copy(edge.domain).0))
    });
    let shares: Vec<Expr> = shares.collect();
    let total = |value: &dyn Fn(&WallExchange) -> Expr| {
        let parts = shares.iter().zip(exchanges);
        sum(parts.map(|(share, (_, exchange))| share * value(exchange)))
    };
    let mut found = vec![(
        "wall_heat".to_owned(),
        total(&|exchange| exchange.heat.clone()),
    )];
    // A liquid has names for its own friction.
    if !has_liquid {
        for (axis, name) in setup.axes().iter().enumerate() {
            let friction = total(&|exchange| exchange.friction[axis].clone());
            found.push((format!("friction_{name}"), friction));
        }
        found.push((
            "y_plus".to_owned(),
            total(&|exchange| exchange.distance.clone()),
        ));
    }
    for (name, value) in found {
        setup.define_on_boundaries(&name, value);
    }
}

/// Lets turbulence enter through openings and vanish at walls, and prepares its start.
fn start_turbulence(
    setup: &mut Setup<'_>,
    flow: &GasFlow<'_>,
    turbulence: &GasTurbulence,
    (place, openings, incoming): (&GasRegions, &[Opening], &[Expr]),
    walls: Vec<BoundaryId>,
) -> Result<(), ModelError> {
    let field = flow.active.field;
    let substance = turbulence.substance(field, &flow.gas);
    let mut viscosities = Vec::new();
    for &domain in &flow.active.domains {
        let copy = setup.gas_mesh.copy(domain);
        let viscosity = setup.property(domain, "viscosity")?;
        viscosities.push((copy, viscosity / flow.gas.value(field, 0)));
    }
    // The flow at the openings tells how fast it is, before anything is known of it.
    let dimension = setup.problem.dimension();
    let start = flow.active.section.require("initial")?;
    let mut states = vec![start];
    let sections = conditions(setup, "gas")?;
    states.extend((sections.iter()).filter_map(|(section, _)| section.get("state")));
    let mut speed: f64 = 0.0;
    for state in states {
        let Ok(values) = state.formulas(&setup.given, dimension + 2) else {
            continue;
        };
        for opening in openings {
            let magnitude = magnitude(&values[1..=dimension]);
            let largest = setup.problem.largest_on(opening.boundary, &magnitude);
            speed = speed.max(largest.unwrap_or(0.0));
        }
    }
    for (opening, ratio) in openings.iter().zip(incoming) {
        let edge = Edge {
            boundary: opening.boundary,
            domain: opening.domain,
            beyond: Beyond::Nothing,
        };
        let region = wall(setup, place, edge);
        let viscosity = setup.property(opening.domain, "viscosity")?;
        let entering = ratio * viscosity / flow.gas.value(field, 0);
        substance.add_opening(&mut setup.problem, region, &opening.mass, Some(&entering));
    }
    let meshes = &setup.gas_mesh;
    let mut walls: Vec<BoundaryId> = walls.iter().map(|&id| meshes.own_boundary(id)).collect();
    walls.sort_unstable_by_key(|boundary| boundary.0);
    walls.dedup();
    for &wall in &walls {
        setup.problem.constrain(turbulence.strength, 0, wall, 0.0);
    }
    let start = TurbulenceStart::of_gas(
        turbulence.start(),
        walls,
        viscosities,
        speed,
        (field, flow.gas.clone()),
    );
    setup.turbulence.push(start);
    Ok(())
}

/// The speed of gas that enters through an outlet, compared to one close to that of sound,
/// that is no error of the mesh.
const RETURNING: f64 = 0.01;

/// Warns of a gas that enters where only the pressure outside is known.
///
/// Its temperature or composition is that inside without the `missing` entry, so nothing
/// determines it if this goes on.
fn warn_of_entering(setup: &mut Setup<'_>, flow: &GasFlow<'_>, edge: Edge, missing: &str) {
    let name = &setup.problem.mesh().boundary_names()[edge.boundary.0];
    let message = format!(
        "Gas enters at \"{name}\" with \"pressure\", solution not unique; \"{missing}\" required"
    );
    let (field, gas) = (flow.active.field, &flow.gas);
    let axes = 0..setup.problem.dimension();
    let leaving = sum(axes.map(|axis| gas.value(field, 1 + axis) * Expr::normal(axis)));
    let (density, _, pressure) = gas.primitive(field);
    setup.checks.push(Check {
        message,
        region: own_side(setup, edge),
        value: -leaving / (density * pressure).sqrt(),
        limit: RETURNING,
        is_for_volumes: false,
    });
}

/// Warns of a gas that comes back through the outlet of a supersonic flow.
///
/// The state outside is the one inside, so nothing tells how much enters.
fn warn_of_return(setup: &mut Setup<'_>, edge: Edge, leaving: &Expr, state: &[Expr]) {
    let name = &setup.problem.mesh().boundary_names()[edge.boundary.0];
    let message = format!(
        "Backflow at outlet \"{name}\", solution not unique; outlet further downstream or \"pressure\" required"
    );
    let (density, pressure) = (&state[0], &state[state.len() - 1]);
    setup.checks.push(Check {
        message,
        region: own_side(setup, edge),
        value: -leaving / (density * pressure).sqrt(),
        limit: RETURNING,
        is_for_volumes: false,
    });
}

/// The side of a boundary with the cells of the gas.
fn own_side(setup: &Setup<'_>, edge: Edge) -> Region {
    let meshes = &setup.gas_mesh;
    Region::Side(meshes.own_boundary(edge.boundary), meshes.copy(edge.domain))
}

/// The same for what passes through it.
fn wall(setup: &Setup<'_>, place: &GasRegions, edge: Edge) -> Region {
    let meshes = &setup.gas_mesh;
    place.side(meshes.own_boundary(edge.boundary), meshes.copy(edge.domain))
}

/// Adds a wall along which the gas slides and returns the force on it per area.
fn add_slip_wall(
    setup: &mut Setup<'_>,
    flow: &GasFlow<'_>,
    friction: Option<&Friction>,
    motion: Option<&MeshMotion>,
    region: Region,
) -> Vec<Expr> {
    let (problem, field, gas) = (&mut setup.problem, flow.active.field, &flow.gas);
    let leaving = add_compressible_boundary(problem, region, field, gas, motion, None);
    let mut force = leaving[1..=problem.dimension()].to_vec();
    if let Some((viscosity, _)) = friction {
        let pushes = add_slip_friction(problem, region, (field, gas), motion, viscosity);
        for (force, push) in force.iter_mut().zip(pushes) {
            *force = &*force + push;
        }
    }
    force
}

/// The velocity of a wall with friction.
///
/// Without a solid there, the mesh may slide along the wall, so only its velocity
/// perpendicular to the wall is known.
fn wall_velocity(
    setup: &Setup<'_>,
    motion: Option<&MeshMotion>,
    others: &GasNeighbors<'_>,
    edge: Edge,
) -> Vec<Expr> {
    let axes = 0..setup.problem.dimension();
    if let Some((flow, _)) = others.flow.filter(|(flow, _)| is_beyond(edge, flow)) {
        return axes.map(|axis| flow.field.value(axis)).collect();
    }
    let Some(motion) = motion else {
        return axes.map(|_| Expr::constant(0.0)).collect();
    };
    if setup.gas_mesh.exists() {
        // The mesh of the gas follows the solid.
        return motion.velocity.clone();
    }
    if let Some(solid) = others.solid.filter(|solid| is_beyond(edge, solid)) {
        // Steps towards a stationary solution do not describe a movement.
        return axes
            .map(|axis| (1.0 - approaching()) * solid.field.rate(axis))
            .collect();
    }
    let velocity = motion.velocity.iter().enumerate();
    let through = sum(velocity.map(|(axis, w)| w * Expr::normal(axis)));
    axes.map(|axis| &through * Expr::normal(axis)).collect()
}

/// Adds a wall with friction and returns what leaves the gas there.
fn add_wall(
    setup: &mut Setup<'_>,
    flow: &GasFlow<'_>,
    (viscosity, conductivity): &Friction,
    (edge, region, exchanges): (Edge, Region, &mut Vec<(Edge, WallExchange)>),
    (temperature, velocity): (Option<Expr>, Vec<Expr>),
) -> Vec<Expr> {
    // Results cannot use fields that only exist beyond the wall. The gas has nearly the same
    // temperature and velocity there.
    let field = flow.active.field;
    let own = |value: &Expr, inside: Expr| match has_field(value, &|id| id != field.id()) {
        true => inside,
        false => value.clone(),
    };
    let seen: Vec<Expr> = (velocity.iter().zip(flow.gas.primitive(field).1))
        .map(|(value, inside)| own(value, inside))
        .collect();
    let warmth = (temperature.as_ref()).map(|value| own(value, flow.gas.temperature(field)));
    let exchange = WallExchange::new(
        &setup.problem,
        (field, &flow.gas),
        (viscosity, conductivity),
        &seen,
        warmth.as_ref(),
    );
    exchanges.push((edge, exchange));
    add_no_slip_wall(
        &mut setup.problem,
        region,
        flow.active.field,
        &flow.gas,
        (viscosity, conductivity),
        &velocity,
        temperature.as_ref(),
    )
}

/// Whether a formula contains any of the fields that are asked for.
fn has_field(value: &Expr, is_meant: &dyn Fn(FieldId) -> bool) -> bool {
    let is_found = std::cell::Cell::new(false);
    value.substitute(&|symbol| {
        if let Symbol::Field(slot) = symbol {
            is_found.set(is_found.get() || is_meant(slot.field));
        }
        None
    });
    is_found.get()
}

fn is_beyond(edge: Edge, other: &Active<'_>) -> bool {
    other.boundaries.contains(&edge.boundary)
        || matches!(edge.beyond, Beyond::Other(domain) if other.domains.contains(&domain))
}

/// What the gas exchanges with other physics beyond a boundary, if not everything.
#[derive(Clone, Copy)]
enum Contact {
    /// Friction and pressure, but no heat.
    Insulated,
    /// Only pressure.
    Slip,
}

/// The name of a physics beyond a boundary with which the gas exchanges something.
fn coupled_with(edge: Edge, others: &GasNeighbors<'_>, has_friction: bool) -> Option<&'static str> {
    let is_there = |other: Option<&Active<'_>>| other.is_some_and(|other| is_beyond(edge, other));
    if is_there(others.porous) {
        Some("porous")
    } else if is_there(others.flow.map(|(flow, _)| flow)) {
        Some("flow")
    } else if has_friction && is_there(others.heat) {
        Some("heat")
    } else {
        is_there(others.solid).then_some("solid")
    }
}

/// Reads the kinds of contact that the model selects for interfaces.
fn read_contacts(
    setup: &Setup<'_>,
    open: &[Edge],
    others: &GasNeighbors<'_>,
    has_friction: bool,
) -> Result<Vec<(BoundaryId, Contact)>, ModelError> {
    let mut contacts: Vec<(BoundaryId, Contact)> = Vec::new();
    for (section, target) in conditions(setup, "coupling")? {
        let Some(entry) = section.get("contact") else {
            return Err(no_condition(section, "contact"));
        };
        let contact = match entry.value.as_str() {
            "insulated" => Contact::Insulated,
            "slip" => Contact::Slip,
            _ => return Err(entry.error("Valid values: \"insulated\", \"slip\"")),
        };
        for &boundary in boundaries(entry, &target)? {
            let name = &setup.problem.mesh().boundary_names()[boundary.0];
            let edge = open.iter().find(|edge| edge.boundary == boundary);
            let physics = edge.and_then(|edge| coupled_with(*edge, others, has_friction));
            match physics {
                None => {
                    let message = format!("Boundary \"{name}\": no interface of [gas]");
                    return Err(entry.error(message));
                }
                Some("porous") => {
                    let message = format!("Boundary \"{name}\": not available for [porous]");
                    return Err(entry.error(message));
                }
                Some(_) => {}
            }
            if matches!(contact, Contact::Insulated) && !has_friction {
                let message = "Material with viscosity and conductivity required";
                return Err(entry.error(message));
            }
            if contacts.iter().any(|(known, _)| *known == boundary) {
                return Err(entry.error(format!("Boundary \"{name}\": duplicate contact")));
            }
            contacts.push((boundary, contact));
        }
    }
    Ok(contacts)
}

/// Lets the gas push at a solid or liquid beyond a boundary.
///
/// The surface of a liquid keeps its place.
fn push(
    setup: &mut Setup<'_>,
    others: &GasNeighbors<'_>,
    (edge, motion): (Edge, Option<&MeshMotion>),
    force: &[Expr],
) -> Result<(), ModelError> {
    let region = own_side(setup, edge);
    if let Some(solid) = others.solid.filter(|solid| is_beyond(edge, solid)) {
        add_force(&mut setup.problem, region, solid.field, force);
    }
    let Beyond::Other(domain) = edge.beyond else {
        return Ok(());
    };
    if let Some((flow, pressure)) = others.flow.filter(|(flow, _)| is_beyond(edge, flow)) {
        if motion.is_some() {
            let message = "Moving interface between [gas] and [flow] not supported";
            return Err(ModelError::new(flow.section.line, message));
        }
        // Whatever keeps the surface in place also carries the force through it.
        let normal: Vec<Expr> = (0..force.len()).map(Expr::normal).collect();
        let through = sum(force.iter().zip(&normal).map(|(f, n)| f * n));
        let along = force.iter().zip(&normal).map(|(f, n)| f - &through * n);
        let along: Vec<Expr> = along.collect();
        add_force(&mut setup.problem, region, flow.field, &along);
        let viscosity = setup.property(domain, "viscosity")?;
        let side = Region::Side(edge.boundary, domain);
        add_flat_surface(&mut setup.problem, side, (flow.field, pressure, &viscosity));
    }
    Ok(())
}

/// Lets the gas flow through the surface of a material with pores beyond a boundary.
fn seep(
    setup: &mut Setup<'_>,
    flow: &GasFlow<'_>,
    friction: Option<&Friction>,
    others: &GasNeighbors<'_>,
    ((edge, region), material, motion): ((Edge, Region), DomainId, Option<&MeshMotion>),
    porous: &Active<'_>,
) -> Result<Opening, ModelError> {
    let pressure = porous.field.value(0);
    let heat = others.heat.filter(|heat| is_beyond(edge, heat));
    let temperature = heat.map(|heat| heat.field.value(0));
    let resistance = match friction {
        Some((viscosity, _)) => viscosity / setup.property(material, "permeability")?.sqrt(),
        None => 0.0.into(),
    };
    // Without a mesh that moves, the gas does not notice slow movements.
    let motion = match motion {
        Some(_) => skeleton_velocity(setup, others.solid, material),
        None => vec![0.0.into(); setup.problem.dimension()],
    };
    let pores = Pores {
        motion: &motion,
        pressure: &pressure,
        temperature: temperature.as_ref(),
        friction: friction.map(|(viscosity, conductivity)| (viscosity, conductivity, &resistance)),
    };
    let problem = &mut setup.problem;
    let seepage = add_gas_seepage(problem, region, (flow.active.field, &flow.gas), &pores);
    let supply = if is_compressible(porous)? {
        &seepage.mass
    } else {
        &seepage.volume
    };
    add_source(problem, region, porous.field, supply);
    if let Some(solid) = others.solid.filter(|solid| is_beyond(edge, solid)) {
        add_force(problem, region, solid.field, &seepage.force);
    }
    if let Some(heat) = heat {
        add_heat_source(problem, region, heat.field, &seepage.heat);
    }
    let temperature = temperature.unwrap_or_else(|| flow.gas.temperature(flow.active.field));
    Ok(Opening {
        boundary: edge.boundary,
        domain: edge.domain,
        mass: seepage.mass,
        density: pressure
            / (flow.gas.gas_constant(&flow.gas.shares(flow.active.field)) * temperature),
    })
}

/// All boundaries of the gas, seen from each of its domains.
fn find_edges(
    setup: &Setup<'_>,
    section: &Section,
    domains: &[DomainId],
) -> Result<Vec<Edge>, ModelError> {
    let mesh = setup.problem.mesh();
    let mut edges: Vec<Edge> = Vec::new();
    for facet in mesh.boundary_facets() {
        let linked = mesh.link(facet.cell, facet.facet).map(|link| link.cell);
        let cells = mesh.facet_sides(facet).map(|(cell, _)| cell);
        let sides = cells.chain(linked).map(|cell| mesh.cell_domain(cell));
        let sides: Vec<DomainId> = sides.collect();
        // The other boundary has a facet of its own.
        let own = if linked.is_some() { 1 } else { sides.len() };
        for (index, &domain) in sides.iter().enumerate().take(own) {
            if !domains.contains(&domain) {
                continue;
            }
            let beyond = match sides.get(1 - index) {
                None => Beyond::Nothing,
                Some(&other) if other == domain => Beyond::Same,
                Some(other) if domains.contains(other) => Beyond::Gas,
                Some(&other) => Beyond::Other(other),
            };
            let boundary = facet.boundary;
            let known = edges
                .iter()
                .find(|edge| edge.boundary == boundary && edge.domain == domain);
            match known {
                None => edges.push(Edge {
                    boundary,
                    domain,
                    beyond,
                }),
                Some(edge) if edge.beyond != beyond => {
                    let name = &mesh.boundary_names()[boundary.0];
                    let message = format!(
                        "Boundary \"{name}\": several adjacent domains, separate names required"
                    );
                    return Err(ModelError::new(section.line, message));
                }
                Some(_) => {}
            }
        }
    }
    Ok(edges)
}

/// The conserved quantities of a gas with some density, velocity and pressure.
fn read_state(values: &[Expr], gas: &Gas, shares: &[Expr]) -> Vec<Expr> {
    let last = values.len() - 1;
    gas.conserved(&values[0], &values[1..last], &values[last], shares)
}

/// Viscosity and conductivity of a gas, if its material has them.
fn read_friction(setup: &Setup<'_>, domains: &[DomainId]) -> Result<Option<Friction>, ModelError> {
    let mut has_friction = false;
    for &domain in domains {
        has_friction |= setup.has_property(domain, "viscosity")?;
    }
    if !has_friction {
        return Ok(None);
    }
    let mut viscosities = Vec::new();
    let mut conductivities = Vec::new();
    for &domain in domains {
        viscosities.push((domain, setup.property(domain, "viscosity")?));
        conductivities.push((domain, setup.property(domain, "conductivity")?));
    }
    Ok(Some((
        setup.piecewise(&viscosities),
        setup.piecewise(&conductivities),
    )))
}
