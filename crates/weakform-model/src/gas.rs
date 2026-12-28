//! The section `[gas]`: compressible flow.

use weakform_fem::{Element, Field, Region, approaching};
use weakform_mesh::{BoundaryId, DomainId};
use weakform_physics::*;
use weakform_symbolic::{Expr, Symbol, sum};

use crate::ModelError;
use crate::document::{Entry, Section};
use crate::formula::{Names, constant};
use crate::physics::{Active, Initial, boundaries, conditions, create_field, no_condition};
use crate::porous::{is_compressible, skeleton_velocity};
use crate::setup::{Setup, magnitude};

pub(crate) struct GasFlow<'a> {
    pub active: Active<'a>,
    pub gas: Gas,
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
    let gas = Gas {
        typical_density: density,
        typical_speed: (pressure / density).sqrt(),
        heat_capacity_ratio: section
            .require("heat_capacity_ratio")?
            .number(&setup.given)?,
        gas_constant: section.require("gas_constant")?.positive(&setup.given)?,
    };
    if gas.heat_capacity_ratio <= 1.0 {
        return Err(section
            .require("heat_capacity_ratio")?
            .error("Value > 1 required"));
    }
    let has_volumes = match section.get("method") {
        None => false,
        Some(entry) => match entry.value.as_str() {
            "elements" => false,
            "volumes" => true,
            _ => return Err(entry.error("Valid values: \"elements\", \"volumes\"")),
        },
    };
    let element = match section.get("order") {
        None if has_volumes => Element::Linear,
        None => Element::Constant,
        Some(entry) => match (entry.value.as_str(), has_volumes) {
            ("1", true) => Element::Linear,
            (_, true) => return Err(entry.error("\"method = volumes\" requires order 1")),
            ("0", _) => Element::Constant,
            ("1", _) => Element::DiscontinuousLinear,
            _ => return Err(entry.error("Valid values: 0, 1")),
        },
    };
    let active = create_field(setup, section, "conserved", count, element)?;
    let field = active.field;
    let domains = &active.domains;
    let (density, velocity, pressure) = gas.primitive(field);
    let temperature = gas.temperature(field);
    let sound = (gas.heat_capacity_ratio * &pressure / &density).sqrt();
    let speed = magnitude(&velocity);
    // The fields have no values outside of the gas, by which nothing can be divided.
    let is_everywhere = domains.len() == setup.all_domains().len();
    let share = sum(domains.iter().map(|id| Expr::symbol(Symbol::Domain(id.0))));
    let defined = |value: Expr| {
        if is_everywhere {
            return value;
        }
        let mass = field.value_slot(0);
        value.substitute(&|symbol| match symbol {
            Symbol::Field(slot) if slot == mass => Some(field.value(0) * &share + (1.0 - &share)),
            _ => None,
        })
    };
    let velocity: Vec<Expr> = velocity.into_iter().map(defined).collect();
    let [pressure, temperature, sound, speed] = [pressure, temperature, sound, speed].map(defined);
    setup.define("rho", density.clone())?;
    for (axis, value) in setup.axes().to_vec().iter().zip(&velocity) {
        setup.define_in(domains, &format!("v{axis}"), value.clone());
    }
    setup.define_in(domains, "p", pressure.clone());
    // The temperature of solids has the usual name.
    let (name, label) = if has_heat {
        ("T_gas", "gas_temperature")
    } else {
        ("T", "temperature")
    };
    setup.define(name, temperature.clone())?;
    setup.define_in(domains, "speed", speed.clone());
    setup.define("mach", &speed / &sound)?;
    setup.output("density", vec![density]);
    setup.output_in(domains, "velocity", velocity);
    setup.output_in(domains, "pressure", vec![pressure]);
    setup.output(label, vec![temperature]);
    setup.output("mach_number", vec![speed / sound]);
    Ok(Some(GasFlow { active, gas }))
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
    let (section, domains) = (flow.active.section, &flow.active.domains);
    let mut edges = find_edges(setup, section, domains)?;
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
                    .map(|edge| Region::Side(edge.boundary, edge.domain)),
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
    let friction = read_friction(setup, domains)?;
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
    let values = read_state(start, &setup.given, gas, dimension)?;
    let values = gas.stored(field, &values).into_iter().enumerate();
    initial.extend(values.map(|(component, value)| (field, component, value)));

    let motion = place.motion.as_ref();
    let mut open: Vec<Edge> = edges
        .iter()
        .filter(|edge| matches!(edge.beyond, Beyond::Nothing | Beyond::Other(_)))
        .copied()
        .collect();
    let mut openings: Vec<Opening> = Vec::new();
    let mut names = setup.names.clone();
    setup.define_normal(&mut names);
    for (section, target) in conditions(setup, "gas")? {
        let entries = ["state", "slip", "wall"].map(|key| section.get(key));
        let mut given = entries.into_iter().flatten();
        let Some(entry) = given.next() else {
            return Err(no_condition(section, "state, slip and wall"));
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
            open = rest;
            for edge in selected {
                let region = place.side(edge.boundary, edge.domain);
                let problem = &mut setup.problem;
                let force = match entry.key.as_str() {
                    "state" => {
                        let outside = read_state(entry, &names, gas, dimension)?;
                        let outside_of = Some(outside.as_slice());
                        let leaving = add_compressible_boundary(
                            problem, region, field, gas, motion, outside_of,
                        );
                        openings.push(Opening {
                            boundary: edge.boundary,
                            domain: edge.domain,
                            mass: leaving[0].clone(),
                            density: outside[0].clone(),
                        });
                        // The gas flows through, so there is nothing to push at.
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
                        let leaving =
                            add_wall(setup, flow, friction, region, (temperature, velocity));
                        leaving[..dimension].to_vec()
                    }
                };
                push(setup, others, (edge, motion), &force)?;
            }
        }
    }
    // Everything else is a wall along which the gas slides, unless it exchanges heat.
    for edge in open {
        let region = place.side(edge.boundary, edge.domain);
        if let Beyond::Other(material) = edge.beyond
            && let Some(porous) = others.porous.filter(|porous| is_beyond(edge, porous))
        {
            let place = (edge, material, motion);
            let opening = seep(setup, flow, friction.as_ref(), others, place, porous)?;
            openings.push(opening);
            continue;
        }
        let warm = others.heat.filter(|heat| is_beyond(edge, heat));
        let fluid = others.flow.filter(|(flow, _)| is_beyond(edge, flow));
        let force = if let (Some(heat), Some(friction)) = (warm, &friction) {
            let temperature = Some(heat.field.value(0));
            let velocity = wall_velocity(setup, motion, others, edge);
            let leaving = add_wall(setup, flow, friction, region, (temperature, velocity));
            add_heat_source(&mut setup.problem, region, heat.field, &leaving[dimension]);
            leaving[..dimension].to_vec()
        } else if let (Some(_), Some(friction)) = (fluid, &friction) {
            let velocity = wall_velocity(setup, motion, others, edge);
            add_wall(setup, flow, friction, region, (None, velocity))[..dimension].to_vec()
        } else {
            add_slip_wall(setup, flow, friction.as_ref(), motion, region)
        };
        push(setup, others, (edge, motion), &force)?;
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
    region: Region,
    (temperature, velocity): (Option<Expr>, Vec<Expr>),
) -> Vec<Expr> {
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

fn is_beyond(edge: Edge, other: &Active<'_>) -> bool {
    other.boundaries.contains(&edge.boundary)
        || matches!(edge.beyond, Beyond::Other(domain) if other.domains.contains(&domain))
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
    let region = Region::Side(edge.boundary, edge.domain);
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
    (edge, material, motion): (Edge, DomainId, Option<&MeshMotion>),
    porous: &Active<'_>,
) -> Result<Opening, ModelError> {
    let region = Region::Side(edge.boundary, edge.domain);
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
        density: pressure / (flow.gas.gas_constant * temperature),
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

/// Reads density, velocity and pressure of a gas as conserved quantities.
fn read_state(
    entry: &Entry,
    names: &Names,
    gas: &Gas,
    dimension: usize,
) -> Result<Vec<Expr>, ModelError> {
    let values = entry.formulas(names, dimension + 2)?;
    let (density, pressure) = (&values[0], &values[dimension + 1]);
    Ok(gas.conserved(density, &values[1..=dimension], pressure))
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
