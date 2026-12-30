//! Numbers that are computed from a solution.

use std::cell::{Cell, RefCell};
use std::collections::HashMap;
use std::f64::consts::TAU;
use std::sync::{Arc, Mutex, PoisonError};

use weakform_fem::{Coordinates, Field, Goal, Oscillation, Passage, Problem, Region, State};
use weakform_kernels::map;
use weakform_mesh::{BoundaryId, DomainId, Point};
use weakform_physics::Tensor;
use weakform_symbolic::{Expr, Symbol, sum};

use crate::document::Entry;
use crate::far_field::{FarField, FarValue};
use crate::formula::{constant, parse, split_list};
use crate::port::{Port, PortValue};
use crate::setup::{Setup, is_name, unknown};
use crate::streams::Stream;
use crate::{ModelError, failed};

/// Polynomials up to this degree are integrated exactly.
const DEGREE: usize = 5;

enum Operation {
    Largest(Vec<(Region, Expr)>),
    Smallest(Vec<(Region, Expr)>),
    Integral(Vec<(Region, Expr)>),
    /// The integrals of a quantity and of one.
    Average(Vec<(Region, Expr)>, Vec<(Region, Expr)>),
    /// The place, what is evaluated, and the domains in which this happens if some lie at
    /// the same place.
    At(Point, Expr, Option<Vec<DomainId>>),
    /// Boundaries, a component of a field, and further supplies per area.
    Reaction(Vec<BoundaryId>, Field, usize, Vec<(Region, Expr)>),
    /// The same for an unknown along an inner coordinate: the factor for the sum of what its
    /// components need.
    InnerReaction(Vec<BoundaryId>, Field, usize, f64, Vec<(Region, Expr)>),
    /// What enters a semiconductor through some contacts, and the other ones.
    Current(Box<Passage>, Vec<BoundaryId>, Vec<BoundaryId>),
    /// The sum of a formula over the particles that arrive at boundaries per time.
    Arriving(Arc<Stream>, Vec<BoundaryId>, Expr),
    /// The wave that leaves through a port, and the power that enters through all of them.
    Port(Box<Port>, PortValue, f64),
    /// The waves far away, in a direction or where they are strongest.
    FarField(Arc<FarField>, Option<Point>, FarValue),
    /// A flux of momentum into domains, and what enters where nothing is around them.
    Around(Vec<DomainId>, Vec<Expr>, Vec<(Region, Expr)>),
}

/// How a result is found.
#[derive(Clone)]
enum Source {
    Solution(Arc<Operation>),
    /// A formula of results that are known before, with a [`part_symbol`] for each of them.
    Formula(Expr, Vec<Quantity>),
    /// The mean of such a formula over the last period of this length.
    Mean(f64, Box<Source>, Values),
}

/// The times at which a quantity was evaluated, in order, with its values.
#[derive(Clone, Default)]
struct Values(Arc<Mutex<Vec<(f64, f64)>>>);

impl Values {
    /// Adds a value and returns the mean over a period that ends with it.
    ///
    /// Before the end of the first period, it is that of the time so far. `has_rates` is
    /// whether the quantity needs time derivatives, which do not exist at the first time.
    fn mean(&self, time: f64, value: f64, period: f64, has_rates: bool) -> f64 {
        let mut values = self.0.lock().unwrap_or_else(PoisonError::into_inner);
        let place = values.partition_point(|&(other, _)| other < time);
        match values.get_mut(place) {
            Some(same) if same.0 == time => same.1 = value,
            _ => values.insert(place, (time, value)),
        }
        let begin = values[0].0;
        let start = (time - period).max(begin);
        let mut integral = 0.0;
        for pair in values[..=place].windows(2).rev() {
            let ((before, mut first), (after, last)) = (pair[0], pair[1]);
            if after <= start {
                break;
            }
            if has_rates && before == begin {
                first = last;
            }
            if before < start {
                first += (last - first) * (start - before) / (after - before);
            }
            integral += 0.5 * (first + last) * (after - before.max(start));
        }
        if time > start {
            integral / (time - start)
        } else {
            value
        }
    }
}

/// Values of operations for a certain state, as several results can refer to the same ones.
#[derive(Default)]
pub(crate) struct Known(HashMap<*const Operation, f64>);

/// A named result.
#[derive(Clone)]
pub(crate) struct Quantity {
    pub name: String,
    source: Source,
}

/// Reads the section `[results]`, with entries like `largest = max: T`.
///
/// Entries without an operation are formulas of those before them.
pub(crate) fn read_results(setup: &Setup<'_>) -> Result<Vec<Quantity>, ModelError> {
    let Some(section) = setup.document.section("results") else {
        return Ok(Vec::new());
    };
    let mut results: Vec<Quantity> = Vec::new();
    for entry in section.all() {
        let mean = entry.value.strip_prefix("mean");
        let mean = mean.filter(|rest| rest.trim_start().starts_with('('));
        let result = if let Some(rest) = mean {
            Quantity {
                name: entry.key.clone(),
                source: read_mean(setup, entry, rest.trim_start(), &results)?,
            }
        } else if entry.value.contains(':') {
            Quantity::read(setup, entry)?
        } else {
            Quantity {
                name: entry.key.clone(),
                source: read_formula(setup, entry, &entry.value, &results)?,
            }
        };
        results.push(result);
    }
    Ok(results)
}

/// Reads the mean over time `(period): formula` of the results that are known already.
fn read_mean(
    setup: &Setup<'_>,
    entry: &Entry,
    text: &str,
    known: &[Quantity],
) -> Result<Source, ModelError> {
    if !setup.is_transient {
        return Err(entry.error("Time-dependent study required"));
    }
    let parts = text.split_once(':');
    let parts = parts.and_then(|(head, formula)| {
        let period = head.trim().strip_prefix('(')?.strip_suffix(')')?;
        Some((period, formula.trim()))
    });
    let (period, formula) =
        parts.ok_or_else(|| entry.error("Period required, e.g. \"mean(0.02): torque\""))?;
    let period = parse(period, &setup.given).map_err(|message| entry.error(message))?;
    let period = constant(&period).filter(|period| *period > 0.0);
    let period = period.ok_or_else(|| entry.error("Period > 0 required"))?;
    let source = read_formula(setup, entry, formula, known)?;
    Ok(Source::Mean(period, Box::new(source), Values::default()))
}

/// Reads a formula such as `2*drag/speed^2` of the results that are known already.
fn read_formula(
    setup: &Setup<'_>,
    entry: &Entry,
    text: &str,
    known: &[Quantity],
) -> Result<Source, ModelError> {
    let usable = known.iter().filter(|result| is_name(&result.name));
    let mut names = setup.given.clone();
    for (index, result) in usable.clone().enumerate() {
        names.insert(result.name.clone(), Expr::symbol(part_symbol(index)));
    }
    let formula = parse(text, &names).map_err(|message| {
        let hint = "; expected operation, e.g. \"max: T\", or formula of derived values above";
        entry.error(format!("{message}{hint}"))
    })?;
    // Only the results that occur are evaluated.
    let (used, has_others) = (RefCell::new(Vec::new()), Cell::new(false));
    let formula = formula.substitute(&|symbol| match symbol {
        Symbol::Domain(index) => {
            let mut used = used.borrow_mut();
            let place = used.iter().position(|&other| other == index);
            let place = place.unwrap_or_else(|| {
                used.push(index);
                used.len() - 1
            });
            Some(Expr::symbol(part_symbol(place)))
        }
        Symbol::Time => None,
        _ => {
            has_others.set(true);
            None
        }
    });
    if has_others.get() {
        let message =
            "Position not available in formula of derived values; value at a point: at(...)";
        return Err(entry.error(message));
    }
    let known: Vec<&Quantity> = usable.collect();
    let parts = used.into_inner().into_iter().map(|i| known[i].clone());
    Ok(Source::Formula(formula, parts.collect()))
}

/// Stands for a result in a formula of several ones, which contains no domains.
fn part_symbol(index: usize) -> Symbol {
    Symbol::Domain(index)
}

fn read_operation(setup: &Setup<'_>, entry: &Entry) -> Result<Operation, ModelError> {
    // Names of faces may contain any character, so the last colon counts.
    let Some((head, formula)) = entry.value.rsplit_once(':') else {
        return Err(entry.error("Operation required, e.g. \"max: T\", \"integral(left): T\""));
    };
    let head = head.trim();
    let (kind, arguments) = match head.split_once('(') {
        None => (head, Vec::new()),
        Some((kind, rest)) => {
            let arguments = rest
                .strip_suffix(')')
                .ok_or_else(|| entry.error("\")\" missing"))?;
            (kind.trim(), split_list(arguments))
        }
    };
    let formula = formula.trim();
    let mesh = setup.problem.mesh();
    if kind == "arriving" {
        let boundaries = arguments.iter().map(|name| {
            let id = mesh.boundary(name);
            id.ok_or_else(|| entry.error(unknown("boundary", name, mesh.boundary_names())))
        });
        let boundaries = boundaries.collect::<Result<Vec<_>, _>>()?;
        return read_arriving(setup, entry, boundaries, formula);
    }
    if kind == "reaction" {
        let boundaries = arguments
            .iter()
            .map(|name| {
                let id = mesh.boundary(name);
                id.ok_or_else(|| entry.error(unknown("boundary", name, mesh.boundary_names())))
            })
            .collect::<Result<Vec<_>, _>>()?;
        if boundaries.is_empty() {
            return Err(entry.error("Boundaries required, e.g. \"reaction(left): T\""));
        }
        if let Some(passage) = &setup.passage
            && formula == "current"
        {
            let known = |id: &BoundaryId| setup.terminals.contains(id);
            if !boundaries.iter().all(known) {
                return Err(entry.error("Boundary with \"voltage\" or \"gate\" required"));
            }
            let others = setup.terminals.iter().copied();
            let others = others.filter(|id| !boundaries.contains(id)).collect();
            let passage = Box::new(passage.clone());
            return Ok(Operation::Current(passage, boundaries, others));
        }
        let supplies = |field: Field| {
            let supplies = setup.supplies.iter();
            let own = supplies
                .filter(|(other, id, ..)| other.id() == field.id() && boundaries.contains(id));
            own.map(|(_, _, region, supply)| (*region, supply.clone()))
                .collect()
        };
        let mut inner = setup.inner_unknowns.iter();
        if let Some(inner) = inner.find(|inner| inner.name == formula) {
            let supplies = supplies(inner.field);
            return Ok(match inner.is_carried {
                true => Operation::Integral(supplies),
                false => Operation::InnerReaction(
                    boundaries,
                    inner.field,
                    inner.component_count,
                    inner.size,
                    supplies,
                ),
            });
        }
        let unknowns = &setup.unknowns;
        let Some((_, field, component)) = unknowns.iter().find(|(name, ..)| name == formula) else {
            let names = unknowns.iter().map(|(name, ..)| name.clone());
            let inner = setup.inner_unknowns.iter().map(|inner| inner.name.clone());
            let names: Vec<String> = names.chain(inner).collect();
            return Err(entry.error(unknown("unknown", formula, &names)));
        };
        let supplies = supplies(*field);
        return Ok(Operation::Reaction(
            boundaries, *field, *component, supplies,
        ));
    }

    if matches!(kind, "force" | "torque") {
        let domains = arguments
            .iter()
            .map(|name| {
                let id = mesh.domain(name);
                id.ok_or_else(|| entry.error(unknown("domain", name, mesh.domain_names())))
            })
            .collect::<Result<Vec<_>, _>>()?;
        if domains.is_empty() {
            return Err(entry.error(format!("Domains required, e.g. \"{kind}(magnet): x\"")));
        }
        let flux = field_force(setup, kind == "torque", formula);
        let (flux, outer) = flux.map_err(|message| entry.error(message))?;
        let outer = outer.into_iter();
        let outer = outer.filter(|(region, _)| match region {
            Region::Side(_, domain) => domains.contains(domain),
            _ => false,
        });
        let outer = outer.collect();
        return Ok(Operation::Around(domains, flux, outer));
    }

    if kind == "port" {
        return read_port(setup, entry, &arguments, formula);
    }
    if kind == "far_field" {
        let (far, direction, value) =
            crate::far_field::read_result(setup, entry, &arguments, formula)?;
        return Ok(Operation::FarField(far, direction, value));
    }

    let mut names = setup.names.clone();
    if kind == "at" {
        let expr = parse(formula, &names).map_err(|message| entry.error(message))?;
        let dimension = setup.problem.dimension();
        let coordinates = arguments
            .iter()
            .map(|text| parse(text, &setup.given).ok().as_ref().and_then(constant))
            .collect::<Option<Vec<f64>>>()
            .filter(|coordinates| coordinates.len() == dimension)
            .ok_or_else(|| entry.error(format!("{dimension} coordinates required")))?;
        let position = std::array::from_fn(|i| coordinates.get(i).copied().unwrap_or(0.0));
        let places = setup
            .gas_mesh
            .places(&setup.problem, std::slice::from_ref(&expr));
        return Ok(Operation::At(position, expr, places));
    }

    // Arguments are boundaries, domains, or boundaries seen from a domain.
    let (mut boundaries, mut domains) = (Vec::new(), Vec::new());
    for name in &arguments {
        if let Some(id) = mesh.boundary(name) {
            boundaries.push(id);
        } else if let Some(id) = mesh.domain(name) {
            domains.push(id);
        } else {
            let known = [mesh.boundary_names(), mesh.domain_names()].concat();
            return Err(entry.error(unknown("boundary or domain", name, &known)));
        }
    }
    if !boundaries.is_empty() {
        setup.define_normal(&mut names);
    }
    let expr = parse(formula, &names).map_err(|message| entry.error(message))?;
    let regions = regions(setup, entry, &expr, &boundaries, &domains)?;
    let values = || {
        let convert = |&region: &Region| {
            let shapes = &setup.shapes;
            (region, shapes.with_normals(&setup.problem, region, &expr))
        };
        regions.iter().map(convert).collect()
    };
    match kind {
        "max" => Ok(Operation::Largest(values())),
        "min" => Ok(Operation::Smallest(values())),
        "integral" | "average" => {
            // Integrals extend over the current shape.
            let integrand = |expr: &Expr| -> Vec<(Region, Expr)> {
                let convert = |&region: &Region| {
                    let shapes = &setup.shapes;
                    (region, shapes.integrand(&setup.problem, region, expr))
                };
                regions.iter().map(convert).collect()
            };
            if kind == "integral" {
                Ok(Operation::Integral(integrand(&expr)))
            } else {
                Ok(Operation::Average(integrand(&expr), integrand(&1.0.into())))
            }
        }
        _ => {
            let known = "max, min, integral, average, at, reaction, force, torque, port, far_field, arriving and mean";
            Err(entry.error(format!("Unknown operation \"{kind}\"; available: {known}")))
        }
    }
}

/// Reads a result such as `arriving(screen): electrons`, where the name of the particles stands
/// for one of them.
fn read_arriving(
    setup: &Setup<'_>,
    entry: &Entry,
    boundaries: Vec<BoundaryId>,
    formula: &str,
) -> Result<Operation, ModelError> {
    for (particles, (name, own)) in setup.streams.iter().zip(&setup.particle_names) {
        let is_part = |c: char| c.is_alphanumeric() || c == '_';
        let mut words = formula.split(|c| !is_part(c));
        if !words.any(|word| word == name || own.iter().any(|(own, _)| own == word)) {
            continue;
        }
        let mut names = setup.given.clone();
        names.insert(name.clone(), 1.0.into());
        names.extend(own.iter().cloned());
        let formula = parse(formula, &names).map_err(|message| entry.error(message))?;
        return Ok(Operation::Arriving(particles.clone(), boundaries, formula));
    }
    Err(entry.error("Name of particles required, e.g. \"arriving(screen): electrons\""))
}

/// Reads a result such as `port(output): decibel`.
fn read_port(
    setup: &Setup<'_>,
    entry: &Entry,
    arguments: &[&str],
    value: &str,
) -> Result<Operation, ModelError> {
    let names: Vec<String> = setup.ports.iter().map(|port| port.name.clone()).collect();
    let [name] = arguments else {
        return Err(entry.error("Name of a port required, e.g. \"port(output): decibel\""));
    };
    let port = setup.ports.iter().find(|port| port.name == *name);
    let port = port.ok_or_else(|| entry.error(unknown("port", name, &names)))?;
    let kind = PortValue::NAMES.iter().find(|(name, _)| *name == value);
    let Some((_, kind)) = kind else {
        return Err(entry.error("Valid values: amplitude, decibel, phase, power"));
    };
    let entering = setup.ports.iter().map(|port| port.power).sum();
    if entering == 0.0 && matches!(kind, PortValue::Amplitude | PortValue::Decibel) {
        return Err(entry.error("\"power\" of a port required"));
    }
    Ok(Operation::Port(Box::new(port.clone()), *kind, entering))
}

/// The stress of electric and magnetic fields along an axis, or its moment around it.
fn field_force(
    setup: &Setup<'_>,
    is_torque: bool,
    axis: &str,
) -> Result<(Vec<Expr>, Vec<(Region, Expr)>), String> {
    if setup.field_stresses.is_empty() {
        return Err("[magnetic] or [electric] with \"kind = static\" required".to_owned());
    }
    let dimension = setup.problem.dimension();
    let is_axisymmetric = setup.problem.coordinates() == Coordinates::Axisymmetric;
    let known: &[&str] = match (is_torque, dimension, is_axisymmetric) {
        (false, _, true) => &["z"],
        (false, ..) => setup.axes(),
        (true, 2, false) => &["z"],
        (true, 3, _) => &["x", "y", "z"],
        (true, ..) => return Err("Planar 2D or 3D model required".to_owned()),
    };
    if !known.contains(&axis) {
        return Err(format!("expected {}", known.join(", ")));
    }
    let index = "xyz".find(axis).expect("checked before");
    let flux_of = |stress: &Tensor| -> Vec<Expr> {
        let row = |i: usize| stress[i][..dimension].to_vec();
        if is_torque {
            let (i, j) = ((index + 1) % 3, (index + 2) % 3);
            let parts = row(j).into_iter().zip(row(i));
            let (x, y) = (Expr::coordinate(i), Expr::coordinate(j));
            parts.map(|(b, a)| &x * b - &y * a).collect()
        } else if is_axisymmetric {
            row(1)
        } else {
            row(index)
        }
    };
    let rows = setup.field_stresses.iter().map(|(domain, stress)| {
        let shapes = &setup.shapes;
        let flux = shapes.initial_flux(&setup.problem, *domain, &flux_of(stress));
        (*domain, flux)
    });
    let rows: Vec<(DomainId, Vec<Expr>)> = rows.collect();
    let outer = setup
        .outer_stresses
        .iter()
        .map(|(boundary, domain, stress)| {
            let flux = flux_of(stress).into_iter().enumerate();
            let flux = sum(flux.map(|(axis, part)| part * Expr::normal(axis)));
            (Region::Side(*boundary, *domain), flux)
        });
    Ok((setup.piecewise_vector(&rows), outer.collect()))
}

/// Where a formula is evaluated if boundaries, domains or nothing was selected.
///
/// Only domains count in which its fields exist. Cells of other domains know
/// fields only at the nodes they share.
pub(crate) fn regions(
    setup: &Setup<'_>,
    entry: &Entry,
    expr: &Expr,
    boundaries: &[BoundaryId],
    domains: &[DomainId],
) -> Result<Vec<Region>, ModelError> {
    let select = |boundary: Option<BoundaryId>| {
        let mut selected = if domains.is_empty() {
            setup.all_domains()
        } else {
            domains.to_vec()
        };
        selected.retain(|&domain| is_defined(setup, expr, domain, boundary));
        if selected.is_empty() {
            return Err(entry.error("Expression not defined in the selection"));
        }
        Ok(selected)
    };
    if boundaries.is_empty() {
        // Quantities may jump between domains, so these are kept apart.
        let selected = select(None)?.into_iter();
        let best = selected.map(|domain| setup.gas_mesh.best(&setup.problem, domain, expr));
        return Ok(best.map(Region::Domain).collect());
    }
    let mut regions = Vec::new();
    for &boundary in boundaries {
        let mut selected = select(Some(boundary))?;
        if domains.is_empty() {
            leave_empty_sides(setup, expr, boundary, &mut selected);
            for region in setup.sides(entry.line, boundary, &selected)? {
                regions.extend(best_sides(setup, expr, boundary, region));
            }
        } else {
            let sides = selected.iter().map(|&id| Region::Side(boundary, id));
            regions.extend(sides.flat_map(|side| best_sides(setup, expr, boundary, side)));
        }
    }
    // Fields of a surface only know one of its sides.
    let is_on_surface = Cell::new(false);
    expr.substitute(&|symbol| {
        if let Symbol::Field(slot) = symbol {
            let is_surface = setup.problem.is_on_boundaries(slot.field);
            is_on_surface.set(is_on_surface.get() || is_surface);
        }
        None
    });
    if is_on_surface.get()
        && regions
            .iter()
            .any(|region| !matches!(region, Region::Boundary(_)))
    {
        let message = "Quantities of [shell] not compatible with a one-sided selection";
        return Err(entry.error(message));
    }
    Ok(regions)
}

/// The same part of a boundary, seen from the cells that know a formula best.
fn best_sides(setup: &Setup<'_>, expr: &Expr, boundary: BoundaryId, region: Region) -> Vec<Region> {
    let (meshes, mesh) = (&setup.gas_mesh, setup.problem.mesh());
    if !meshes.exists() {
        return vec![region];
    }
    // Each facet counts once.
    let mut domains: Vec<DomainId> = Vec::new();
    if let Region::Side(_, domain) = region {
        domains.push(domain);
    } else {
        let facets = mesh.boundary_facets().iter();
        for facet in facets.filter(|facet| facet.boundary == boundary) {
            let sides = mesh.facet_sides(facet).map(|(cell, _)| cell);
            let sides: Vec<DomainId> = sides.map(|cell| mesh.cell_domain(cell)).collect();
            if !sides.iter().any(|side| domains.contains(side)) {
                domains.push(sides[0]);
            }
        }
    }
    let best = |&domain: &DomainId| meshes.best(&setup.problem, domain, expr);
    if domains.iter().all(|domain| best(domain) == *domain) {
        return vec![region];
    }
    // The mesh of the gas has its own facets there.
    let sides = domains.iter().map(|domain| match best(domain) {
        best if best == *domain => Region::Side(boundary, best),
        best => Region::Side(meshes.own_boundary(boundary), best),
    });
    sides.collect()
}

/// Leaves out domains in which nothing contributes to a formula if there are others behind
/// the whole boundary, such as solids for the friction of a flow.
fn leave_empty_sides(
    setup: &Setup<'_>,
    expr: &Expr,
    boundary: BoundaryId,
    selected: &mut Vec<DomainId>,
) {
    let has_value = |domain: DomainId| {
        let (domain, boundary) = best_place(setup, expr, domain, Some(boundary));
        constant(&part_in(expr, domain, boundary)).is_none_or(|value| value != 0.0)
    };
    let (full, empty): (Vec<_>, Vec<_>) = selected.iter().partition(|&&id| has_value(id));
    let mesh = setup.problem.mesh();
    let is_needed = |domain: DomainId| {
        let facets = mesh.boundary_facets().iter();
        let mut facets = facets.filter(|facet| facet.boundary == boundary);
        facets.any(|facet| {
            let sides = mesh.facet_sides(facet);
            let sides: Vec<DomainId> = sides.map(|(cell, _)| mesh.cell_domain(cell)).collect();
            sides.contains(&domain) && !sides.iter().any(|side| full.contains(side))
        })
    };
    selected.retain(|&domain| !empty.contains(&domain) || is_needed(domain));
}

/// The domain in which a formula is known best at the place of one, with its boundary.
fn best_place(
    setup: &Setup<'_>,
    expr: &Expr,
    domain: DomainId,
    boundary: Option<BoundaryId>,
) -> (DomainId, Option<BoundaryId>) {
    let meshes = &setup.gas_mesh;
    match meshes.best(&setup.problem, domain, expr) {
        best if best == domain => (domain, boundary),
        best => (best, boundary.map(|id| meshes.own_boundary(id))),
    }
}

/// A formula with the parts that belong to a domain, and to a boundary if one is given.
fn part_in(expr: &Expr, domain: DomainId, boundary: Option<BoundaryId>) -> Expr {
    let is = |yes: bool| Some(f64::from(u8::from(yes)).into());
    expr.substitute(&|symbol| match symbol {
        Symbol::Domain(index) => is(index == domain.0),
        Symbol::Boundary(index) if boundary.is_some() => is(boundary == Some(BoundaryId(index))),
        _ => None,
    })
}

/// Whether all fields exist that a formula needs in a domain, or on a boundary of it.
fn is_defined(
    setup: &Setup<'_>,
    expr: &Expr,
    domain: DomainId,
    boundary: Option<BoundaryId>,
) -> bool {
    let (domain, boundary) = best_place(setup, expr, domain, boundary);
    let is_defined = Cell::new(true);
    part_in(expr, domain, boundary).substitute(&|symbol| {
        if let Symbol::Field(slot) = symbol {
            let is_on = |id| setup.problem.is_active_on(slot.field, id);
            let exists = setup.problem.is_active(slot.field, domain) || boundary.is_some_and(is_on);
            is_defined.set(is_defined.get() && exists);
        }
        None
    });
    is_defined.get()
}

/// The value of a result that oscillates.
#[derive(Clone, Copy, Debug)]
pub enum OscillatingResult {
    /// The largest or smallest value at any time.
    Extreme(f64),
    /// A formula of the plain values of others.
    Formula(f64),
    /// `mean + amplitude cos(ω t + phase)`. Quantities such as a power, which
    /// oscillate twice as fast, have a mean but no amplitude.
    Wave {
        mean: f64,
        amplitude: f64,
        /// In radians.
        phase: f64,
    },
}

/// Number of phases at which an oscillating result is evaluated.
const MOMENTS: u32 = 8;

impl OscillatingResult {
    /// The mean value or, if that vanishes, the amplitude. Around an operating point, it is
    /// the amplitude unless that vanishes.
    pub fn plain(self, oscillation: &Oscillation) -> f64 {
        match self {
            OscillatingResult::Extreme(value) | OscillatingResult::Formula(value) => value,
            OscillatingResult::Wave {
                mean, amplitude, ..
            } if oscillation.base().is_some() && amplitude > 1e-9 * mean.abs() => amplitude,
            OscillatingResult::Wave {
                mean, amplitude, ..
            } if mean.abs() <= 1e-9 * amplitude => amplitude,
            OscillatingResult::Wave { mean, .. } => mean,
        }
    }
}

impl Quantity {
    /// Reads an operation like those of results, such as `max: T`.
    pub fn read(setup: &Setup<'_>, entry: &Entry) -> Result<Self, ModelError> {
        Ok(Quantity {
            name: entry.key.clone(),
            source: Source::Solution(Arc::new(read_operation(setup, entry)?)),
        })
    }

    pub fn evaluate_oscillation(
        &self,
        problem: &Problem,
        oscillation: &Oscillation,
    ) -> Result<OscillatingResult, ModelError> {
        let operation = match &self.source {
            Source::Solution(operation) => operation,
            Source::Formula(formula, parts) => {
                let values = parts.iter().map(|part| {
                    let value = part.evaluate_oscillation(problem, oscillation)?;
                    Ok(value.plain(oscillation))
                });
                let values: Vec<f64> = values.collect::<Result<_, ModelError>>()?;
                return Ok(OscillatingResult::Formula(combine(formula, &values, 0.0)));
            }
            Source::Mean(..) => return Err(ModelError::general("Time-dependent study required")),
        };
        if let Operation::Port(..) | Operation::FarField(..) = **operation {
            // These are about the amplitudes and not about moments.
            let value = self.evaluate(problem, &oscillation.at_phase(0.0))?;
            return Ok(OscillatingResult::Formula(value));
        }
        let values = |count: u32| -> Result<Vec<(f64, f64)>, ModelError> {
            (0..count)
                .map(|step| {
                    let phase = TAU * f64::from(step) / f64::from(count);
                    let value = self.evaluate(problem, &oscillation.at_phase(phase))?;
                    Ok((phase, value))
                })
                .collect()
        };
        let pick: fn(f64, f64) -> f64 = match **operation {
            Operation::Largest(..) => f64::max,
            Operation::Smallest(..) => f64::min,
            _ => {
                // Enough for polynomials up to degree 6 of oscillating quantities.
                let values = match oscillation.base() {
                    Some(base) => self.values_around(problem, base, oscillation, MOMENTS)?,
                    None => values(MOMENTS)?,
                };
                let average = |weight: &dyn Fn(f64) -> f64| {
                    let products = values.iter().map(|&(phase, value)| weight(phase) * value);
                    products.sum::<f64>() / values.len() as f64
                };
                let (cos, sin) = (2.0 * average(&f64::cos), 2.0 * average(&f64::sin));
                return Ok(OscillatingResult::Wave {
                    mean: average(&|_| 1.0),
                    amplitude: cos.hypot(sin),
                    phase: (-sin).atan2(cos),
                });
            }
        };
        let values = values(36)?;
        let extreme = values.iter().fold(f64::NAN, |best, &(_, v)| pick(best, v));
        let Some(place) = values.iter().position(|&(_, value)| value == extreme) else {
            return Ok(OscillatingResult::Extreme(extreme));
        };
        // Where a parabola through the best phase and its neighbors has its extreme.
        let count = values.len();
        let before = values[(place + count - 1) % count].1 - extreme;
        let after = values[(place + 1) % count].1 - extreme;
        let ahead = 0.5 * (before - after) / (before + after);
        if !ahead.is_finite() {
            return Ok(OscillatingResult::Extreme(extreme));
        }
        let phase = values[place].0 + ahead * TAU / count as f64;
        let value = self.evaluate(problem, &oscillation.at_phase(phase))?;
        Ok(OscillatingResult::Extreme(pick(extreme, value)))
    }

    /// Values at the given even number of phases of small oscillations around an operating
    /// point.
    ///
    /// Amplitudes as they are given may be too large for the equations. Therefore, the part
    /// that is linear in them follows from much smaller ones. The quadratic part would only be
    /// complete with that of the solution, unless the result is a product of what vanishes at
    /// the operating point, such as the intensity of sound.
    fn values_around(
        &self,
        problem: &Problem,
        base: &State,
        oscillation: &Oscillation,
        count: u32,
    ) -> Result<Vec<(f64, f64)>, ModelError> {
        /// Relative size of what counts as zero.
        const NOTHING: f64 = 1e-9;
        let phase = |step: u32| TAU * f64::from(step) / f64::from(count);
        let changes = |factor: f64, steady: f64| -> Result<Vec<f64>, ModelError> {
            let some = oscillation.scaled(factor);
            let changes = (0..count).map(|step| {
                let value = self.evaluate(problem, &some.at_phase(phase(step)))?;
                Ok(value - steady)
            });
            changes.collect()
        };
        let half = count as usize / 2;
        // The part that changes its sign after half an oscillation.
        let odd = |changes: &[f64]| -> Vec<f64> {
            let pairs = (0..changes.len()).map(|i| [changes[i], changes[(i + half) % (2 * half)]]);
            pairs.map(|[now, later]| (now - later) / 2.0).collect()
        };
        let largest = |values: &[f64]| values.iter().fold(0.0_f64, |a, b| a.max(b.abs()));
        let steady = self.evaluate(problem, base)?;
        let whole = changes(1.0, steady)?;
        let size = largest(&whole);
        let is_product = steady.abs().max(largest(&odd(&whole))) <= NOTHING * size;
        let values = if is_product {
            whole
        } else {
            let factor = oscillation.small_factor(problem);
            let linear = odd(&changes(factor, steady)?);
            linear.into_iter().map(|value| value / factor).collect()
        };
        let values = values.into_iter().map(|value| steady + value);
        Ok((0..count).map(phase).zip(values).collect())
    }

    /// What the result depends on in the surroundings of a solution, with factors, if errors
    /// can be weighted for it.
    pub fn goals(
        &self,
        problem: &Problem,
        state: &State,
    ) -> Result<Option<Vec<(f64, Goal)>>, ModelError> {
        let operation = match &self.source {
            Source::Solution(operation) => operation,
            Source::Formula(formula, parts) => {
                let mut known = Known::default();
                let values = parts.iter();
                let values = values.map(|part| part.evaluate_with(problem, state, &mut known));
                let values: Vec<f64> = values.collect::<Result<_, _>>()?;
                let mut goals = Vec::new();
                for (index, part) in parts.iter().enumerate() {
                    let slope = formula.derivative(part_symbol(index));
                    let slope = combine(&slope, &values, state.time);
                    if slope == 0.0 {
                        continue;
                    }
                    let own = part.goals(problem, state)?;
                    let Some(own) = own.filter(|_| slope.is_finite()) else {
                        return Ok(None);
                    };
                    goals.extend(own.into_iter().map(|(factor, goal)| (slope * factor, goal)));
                }
                return Ok(Some(goals));
            }
            Source::Mean(..) => return Ok(None),
        };
        let goal = operation.goal(problem, state).map_err(failed)?;
        Ok(goal.map(|goal| vec![goal]))
    }

    pub fn evaluate(&self, problem: &Problem, state: &State) -> Result<f64, ModelError> {
        self.evaluate_with(problem, state, &mut Known::default())
    }

    /// The same for one of several results, where `known` is only for this state.
    pub fn evaluate_with(
        &self,
        problem: &Problem,
        state: &State,
        known: &mut Known,
    ) -> Result<f64, ModelError> {
        self.source.evaluate(&self.name, (problem, state), known)
    }

    /// Whether the result depends on all times before.
    pub fn has_memory(&self) -> bool {
        self.source.has_memory()
    }

    /// Takes over the values of the same result on another mesh.
    pub fn remember(&mut self, other: &Quantity) {
        self.source.remember(&other.source);
    }

    /// Forgets the values at other times.
    pub fn restart(&self) {
        self.source.restart();
    }
}

impl Source {
    fn has_memory(&self) -> bool {
        match self {
            Source::Solution(_) => false,
            Source::Formula(_, parts) => parts.iter().any(Quantity::has_memory),
            Source::Mean(..) => true,
        }
    }

    /// Whether the time derivative of anything matters.
    fn has_rates(&self) -> bool {
        match self {
            Source::Solution(operation) => operation.has_rates(),
            Source::Formula(_, parts) => parts.iter().any(|part| part.source.has_rates()),
            Source::Mean(_, source, _) => source.has_rates(),
        }
    }

    fn remember(&mut self, other: &Source) {
        match (self, other) {
            (Source::Formula(_, parts), Source::Formula(_, others)) => {
                for (part, other) in parts.iter_mut().zip(others) {
                    part.remember(other);
                }
            }
            (Source::Mean(_, source, values), Source::Mean(_, other, others)) => {
                *values = others.clone();
                source.remember(other);
            }
            _ => {}
        }
    }

    fn restart(&self) {
        match self {
            Source::Solution(_) => {}
            Source::Formula(_, parts) => parts.iter().for_each(Quantity::restart),
            Source::Mean(_, source, values) => {
                let mut values = values.0.lock().unwrap_or_else(PoisonError::into_inner);
                values.clear();
                source.restart();
            }
        }
    }

    fn evaluate(
        &self,
        name: &str,
        (problem, state): (&Problem, &State),
        known: &mut Known,
    ) -> Result<f64, ModelError> {
        let failed = |message: String| ModelError::general(format!("{name}: {message}"));
        match self {
            Source::Mean(period, source, values) => {
                let value = source.evaluate(name, (problem, state), known)?;
                Ok(values.mean(state.time, value, *period, source.has_rates()))
            }
            Source::Solution(operation) => {
                if let Some(value) = known.0.get(&Arc::as_ptr(operation)) {
                    return Ok(*value);
                }
                let value = operation
                    .compute(problem, state)
                    .map_err(|error| failed(error.to_string()))?
                    .ok_or_else(|| failed("Position outside the model".to_owned()))?;
                known.0.insert(Arc::as_ptr(operation), value);
                Ok(value)
            }
            Source::Formula(formula, parts) => {
                let values = parts.iter();
                let values = values.map(|part| part.evaluate_with(problem, state, known));
                let values: Vec<f64> = values.collect::<Result<_, _>>()?;
                Ok(combine(formula, &values, state.time))
            }
        }
    }
}

/// The value of a formula of other results, or not a number if there is none.
fn combine(formula: &Expr, values: &[f64], time: f64) -> f64 {
    let value = formula.substitute(&|symbol| match symbol {
        Symbol::Domain(index) => values.get(index).map(|&value| value.into()),
        Symbol::Time => Some(time.into()),
        _ => None,
    });
    constant(&value).unwrap_or(f64::NAN)
}

/// The sum of integrals over several regions.
fn integrate(
    problem: &Problem,
    state: &State,
    parts: &[(Region, Expr)],
) -> Result<f64, weakform_fem::Error> {
    let integrals = map(parts.len(), |index| {
        let (region, expr) = &parts[index];
        problem.integrate(state, *region, expr, DEGREE)
    });
    integrals.into_iter().sum()
}

impl Operation {
    fn has_rates(&self) -> bool {
        let is_rate = |expr: &Expr| {
            let found = Cell::new(false);
            expr.substitute(&|symbol| {
                if let Symbol::Field(slot) = symbol {
                    found.set(found.get() || slot.part.is_rate());
                }
                None
            });
            found.get()
        };
        match self {
            Operation::At(_, expr, _) => is_rate(expr),
            Operation::Largest(parts)
            | Operation::Smallest(parts)
            | Operation::Integral(parts)
            | Operation::Average(parts, _) => parts.iter().any(|(_, expr)| is_rate(expr)),
            Operation::Around(_, flux, _) => flux.iter().any(is_rate),
            Operation::Current(..) => true,
            Operation::Arriving(..) | Operation::InnerReaction(..) => false,
            Operation::Reaction(..) | Operation::Port(..) | Operation::FarField(..) => false,
        }
    }

    /// What the result depends on, with a factor.
    fn goal(
        &self,
        problem: &Problem,
        state: &State,
    ) -> Result<Option<(f64, Goal)>, weakform_fem::Error> {
        let goal =
            match self {
                Operation::Largest(values) => Some(Goal::Extreme(values.clone(), false)),
                Operation::Smallest(values) => Some(Goal::Extreme(values.clone(), true)),
                Operation::Integral(parts) => Some(Goal::Integrals(parts.clone())),
                Operation::Average(parts, sizes) => {
                    let factor = 1.0 / integrate(problem, state, sizes)?;
                    return Ok(Some((factor, Goal::Integrals(parts.clone()))));
                }
                Operation::At(position, expr, _) => Some(Goal::At(*position, expr.clone())),
                Operation::Reaction(boundaries, field, component, supplies) => Some(
                    Goal::Reaction(boundaries.clone(), *field, *component, supplies.clone()),
                ),
                Operation::Around(..)
                | Operation::Current(..)
                | Operation::Arriving(..)
                | Operation::InnerReaction(..)
                | Operation::Port(..)
                | Operation::FarField(..) => None,
            };
        Ok(goal.map(|goal| (1.0, goal)))
    }

    fn compute(
        &self,
        problem: &Problem,
        state: &State,
    ) -> Result<Option<f64>, weakform_fem::Error> {
        let extreme = |values: &[(Region, Expr)], pick: fn(f64, f64) -> f64| {
            let mut result = f64::NAN;
            for (region, expr) in values {
                // Points outside of the region are NaN, which is never picked.
                let values = problem.nodal_average(state, *region, expr)?;
                result = values.into_iter().fold(result, pick);
            }
            Ok(result)
        };
        let integrate = |parts| integrate(problem, state, parts);
        match self {
            Operation::Largest(values) => extreme(values, f64::max).map(Some),
            Operation::Smallest(values) => extreme(values, f64::min).map(Some),
            Operation::Integral(parts) => integrate(parts).map(Some),
            Operation::Average(parts, sizes) => Ok(Some(integrate(parts)? / integrate(sizes)?)),
            Operation::At(position, expr, places) => {
                let exprs = std::slice::from_ref(expr);
                let values = problem.evaluate_in(places.as_deref(), state, exprs, &[*position])?;
                match (&values[0], places) {
                    (Some(values), _) => Ok(Some(values[0])),
                    (None, Some(_)) => Ok(None),
                    (None, None) => problem.evaluate_outside(state, expr, *position),
                }
            }
            Operation::Around(domains, flux, outer) => {
                let around = problem.integrate_around(state, domains, flux, DEGREE)?;
                Ok(Some(around + integrate(outer)?))
            }
            Operation::Arriving(particles, boundaries, formula) => {
                let sum = particles.arriving(problem, state, boundaries, formula);
                let failed = |error: ModelError| weakform_fem::Error::Exchange(error.to_string());
                sum.map(Some).map_err(failed)
            }
            Operation::Current(passage, inside, others) => {
                passage.evaluate(problem, state, inside, others).map(Some)
            }
            Operation::Port(port, kind, entering) => {
                port.evaluate(problem, state, (*kind, *entering)).map(Some)
            }
            Operation::FarField(far, direction, kind) => {
                far.evaluate(problem, state, *direction, *kind).map(Some)
            }
            Operation::InnerReaction(boundaries, field, count, size, supplies) => {
                let mut prescribed = 0.0;
                for &id in boundaries {
                    for component in 0..*count {
                        prescribed += size * problem.reaction(state, *field, component, id)?;
                    }
                }
                Ok(Some(prescribed + integrate(supplies)?))
            }
            Operation::Reaction(boundaries, field, component, supplies) => {
                let prescribed: f64 = boundaries
                    .iter()
                    .map(|&id| problem.reaction(state, *field, *component, id))
                    .sum::<Result<f64, _>>()?;
                let others = integrate(supplies)?;
                Ok(Some(prescribed + others))
            }
        }
    }
}
