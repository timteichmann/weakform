//! Equations of the user whose unknown also depends on an inner coordinate:
//! `storage * ∂u/∂t + div(flux) + ∂(inner_flux)/∂r = source`.
//!
//! With a range, they hold on average for each function along it. Along directions, they hold
//! for each of them. Where a flux does not contain the slope of the unknown, nothing smooths
//! it, so that it jumps between cells and the side it comes from counts.

use std::sync::Arc;

use weakform_fem::{Element, Field, Region};
use weakform_mesh::{BoundaryId, DomainId};
use weakform_physics::Polynomials;
use weakform_symbolic::{Expr, Part, Slot, Symbol, sum};

use crate::ModelError;
use crate::document::{Entry, Section};
use crate::formula::Names;
use crate::inner::{Functions, Inner, Kind, Place};
use crate::physics::{
    Active, Initial, boundaries, create_field, no_condition, prescribe, read_element,
};
use crate::setup::{InnerUnknown, Setup, Target};

/// Whether a formula contains a name.
fn contains(formula: &str, name: &str) -> bool {
    let mut words = formula.split(|c: char| !c.is_alphanumeric() && c != '_');
    words.any(|word| word == name)
}

/// All entries with a key that belong to an equation.
fn all_entries<'a>(setup: &Setup<'a>, section: &'a Section, key: &str) -> Vec<&'a Entry> {
    let below = setup.document.sections_below(&section.path);
    [section]
        .into_iter()
        .chain(below)
        .filter_map(|section| section.peek(key))
        .collect()
}

/// Creates the unknown of an equation with an entry `inner`.
pub(crate) fn create_inner_equation<'a>(
    setup: &mut Setup<'a>,
    section: &'a Section,
    (name, entry): (&str, &Entry),
) -> Result<Active<'a>, ModelError> {
    let coordinate = entry.value.as_str();
    let Some(inner) = setup.inner(coordinate) else {
        return Err(entry.error(format!("Unknown coordinate; [inner.{coordinate}] required")));
    };
    let is_carried = |entries: &[&Entry], slopes: &[String]| {
        !entries.is_empty()
            && !entries
                .iter()
                .any(|entry| slopes.iter().any(|slope| contains(&entry.value, slope)))
    };
    let along = all_entries(setup, section, "inner_flux");
    let functions = match &inner.kind {
        Kind::Directions => {
            if let Some(entry) = along.first() {
                return Err(entry.error("Only available along a range"));
            }
            Functions::Single(inner.points.len())
        }
        Kind::Range { ends, degree, .. } => {
            let is_continuous = !is_carried(&along, &[format!("{name}_{coordinate}")]);
            let functions = Polynomials::new(ends, *degree, is_continuous);
            Functions::Polynomials(Arc::new(functions))
        }
    };
    let slopes: Vec<String> = setup.axes().iter().map(|x| format!("{name}_{x}")).collect();
    let element = if is_carried(&all_entries(setup, section, "flux"), &slopes) {
        if setup.document.section("moving_mesh").is_some() {
            let message = "Transport not compatible with [moving_mesh]";
            return Err(ModelError::new(section.line, message));
        }
        match section.get("order") {
            None => Element::DiscontinuousLinear,
            Some(entry) => match entry.value.as_str() {
                "0" => Element::Constant,
                "1" => Element::DiscontinuousLinear,
                _ => return Err(entry.error("Valid values for transport: 0, 1")),
            },
        }
    } else {
        read_element(section, Element::Quadratic)?
    };
    let unknown = create_field(setup, section, name, functions.count(), element)?;
    let is_swept = matches!(
        (element, &functions),
        (
            Element::Constant | Element::DiscontinuousLinear,
            Functions::Single(_)
        )
    );
    if is_swept {
        setup.problem.set_swept(unknown.field);
    }
    setup.define_inner_unknown(name, unknown.field, coordinate, functions)?;
    Ok(unknown)
}

/// Everything about an equation that its terms need.
pub(crate) struct Equation {
    pub inner: Inner,
    field: Field,
    pub functions: Functions,
    /// The size of the range, by which equations are divided.
    pub size: f64,
}

impl Equation {
    pub fn new(inner: Inner, field: Field, functions: Functions) -> Self {
        Equation {
            size: inner.size(),
            inner,
            field,
            functions,
        }
    }

    /// The integral of a quantity that is known at each point.
    pub fn total(&self, value: impl Fn(usize) -> Expr) -> Expr {
        let points = self.inner.points.iter().enumerate();
        sum(points.map(|(index, (_, weight))| *weight * value(index)))
    }

    /// Adds a value for each direction times its test function and a part of it in space.
    pub fn add_each(
        &self,
        setup: &mut Setup<'_>,
        region: Region,
        part: Part,
        value: impl Fn(usize) -> Expr,
    ) {
        let points = self.inner.points.iter().enumerate();
        let terms = points.map(|(index, (_, weight))| *weight / self.size * value(index));
        self.add_terms(setup, region, part, terms.collect());
    }

    /// Adds the integral over the inner coordinate of a value times one of the test functions
    /// and a part of it in space.
    fn add(&self, setup: &mut Setup<'_>, region: Region, part: Part, value: &Expr) {
        let count = self.functions.count();
        let mut terms = vec![Expr::constant(0.0); count];
        for (index, (_, weight)) in self.inner.points.iter().enumerate() {
            let place = Place::Point(index);
            let here = self.inner.at(value, place);
            let [row, _] = self.functions.at(&self.inner, place);
            for (term, factor) in terms.iter_mut().zip(row).filter(|(_, f)| *f != 0.0) {
                *term = &*term + factor * weight / self.size * &here;
            }
        }
        self.add_terms(setup, region, part, terms);
    }

    fn add_terms(&self, setup: &mut Setup<'_>, region: Region, part: Part, terms: Vec<Expr>) {
        for (component, term) in terms.into_iter().enumerate() {
            let slot = Slot {
                part,
                ..self.field.value_slot(component)
            };
            setup.problem.add_term(region, slot, term);
        }
    }

    /// A flux between two states of the unknown, seen from the first one: the mean, with a
    /// share of the difference as large as the speed at which the flux carries it. For linear
    /// fluxes, this is the flux from the side it comes from.
    fn between(&self, flux: &Expr, here: &Expr, there: &Expr) -> Expr {
        let value = Symbol::Field(self.inner.value(self.field));
        let with = |expr: &Expr, state: &Expr| {
            expr.substitute(&|symbol| (symbol == value).then(|| state.clone()))
        };
        let slope = flux.derivative(value);
        let speed = with(&slope, here).abs().max(&with(&slope, there).abs());
        0.5 * (with(flux, here) + with(flux, there)) + 0.5 * speed * (here - there)
    }

    /// Transport along the inner coordinate for functions that jump between cells.
    fn add_inner_transport(
        &self,
        setup: &mut Setup<'_>,
        region: Region,
        flux: &Expr,
        ends: &[Option<End>; 2],
    ) {
        let Kind::Range {
            ends: cuts, shape, ..
        } = &self.inner.kind
        else {
            return;
        };
        let unknown = Expr::symbol(Symbol::Field(self.inner.value(self.field)));
        let last = cuts.len() - 1;
        let mut terms = vec![Expr::constant(0.0); self.functions.count()];
        for (index, &position) in cuts.iter().enumerate() {
            let area = shape.area(position) / self.size;
            if area == 0.0 {
                continue;
            }
            // Cells below and above.
            let below = (index > 0).then(|| Place::Within(index - 1, position));
            let above = (index < last).then_some(Place::Within(index, position));
            let value = |place: Place| self.inner.at(&unknown, place);
            let end = ends[usize::from(index == last)].as_ref();
            let any = below.or(above).expect("a range has a cell");
            let passing = match (below, above, end) {
                (Some(below), Some(above), _) => {
                    // All but the unknown is the same on both sides.
                    let marked = self.at_position(flux, position);
                    self.between(&marked, &value(below), &value(above))
                }
                (_, _, Some(End::Inflow(inflow))) => match below {
                    Some(place) => -self.inner.at(inflow, place),
                    None => self.inner.at(inflow, any),
                },
                (_, _, end) => {
                    let outside = match end {
                        Some(End::Value(value)) => self.inner.at(value, any),
                        _ => 0.0.into(),
                    };
                    let marked = self.at_position(flux, position);
                    match below {
                        Some(place) => self.between(&marked, &value(place), &outside),
                        None => self.between(&marked, &outside, &value(any)),
                    }
                }
            };
            for (place, sign) in [(below, 1.0), (above, -1.0)] {
                let Some(place) = place else {
                    continue;
                };
                let [row, _] = self.functions.at(&self.inner, place);
                for (term, factor) in terms.iter_mut().zip(row).filter(|(_, f)| *f != 0.0) {
                    *term = &*term + sign * area * factor * &passing;
                }
            }
        }
        self.add_terms(setup, region, Part::Value, terms);
    }

    /// A formula at a position, in which the unknown is still any.
    fn at_position(&self, value: &Expr, position: f64) -> Expr {
        let own = Symbol::Field(self.inner.value(self.field));
        // The unknown is put aside while everything else gets its value.
        let aside = Symbol::Coordinate(9000);
        let marked = value.substitute(&|s| (s == own).then(|| Expr::symbol(aside)));
        let Kind::Range { ends, .. } = &self.inner.kind else {
            return value.clone();
        };
        let mut cells = 0..ends.len() - 1;
        let cell = cells.find(|&cell| position <= ends[cell + 1]).unwrap_or(0);
        let placed = self.inner.at(&marked, Place::Within(cell, position));
        placed.substitute(&|s| (s == aside).then(|| Expr::symbol(own)))
    }
}

/// What happens at an end of an inner coordinate.
enum End {
    Value(Expr),
    Inflow(Expr),
}

/// Adds an equation whose unknown was created by [`create_inner_equation`].
pub(crate) fn add_inner_equation(
    setup: &mut Setup<'_>,
    unknown: &Active<'_>,
    entry: &Entry,
    has_rates: bool,
    initial: &mut Vec<Initial>,
) -> Result<(), ModelError> {
    let field = unknown.field;
    let inner = setup
        .inner(&entry.value)
        .expect("it was found before")
        .clone();
    let functions = inner.functions(field).clone();
    let equation = Equation::new(inner, field, functions);
    let mut parts: Vec<(&Section, Target)> = Vec::new();
    let mut ends = [None, None];
    for section in setup.document.sections_below(&unknown.section.path) {
        match setup.inner_end(section) {
            Some((inner, is_upper)) if inner.name == entry.value => {
                ends[usize::from(is_upper)] = Some(read_end(setup, section)?);
            }
            _ => parts.push((section, setup.target(section)?)),
        }
    }
    let is_carried = matches!(
        setup.problem.element(field),
        Element::Constant | Element::DiscontinuousLinear
    );
    let mut storage_used = false;
    let mut fluxes = Vec::new();
    for &domain in &unknown.domains {
        let own = parts.iter().filter_map(|(section, target)| match target {
            Target::Domains(ids) if ids.contains(&domain) => Some(*section),
            _ => None,
        });
        let sections: Vec<&Section> = [unknown.section].into_iter().chain(own).collect();
        let entries = |key| sections.iter().filter_map(move |section| section.get(key));
        let region = Region::Domain(domain);
        for entry in entries("flux") {
            let flux = entry.inner_formulas(&setup.names, setup.problem.dimension())?;
            for (axis, flux) in flux.iter().enumerate() {
                equation.add(setup, region, Part::Derivative(axis), &-flux);
            }
            if is_carried {
                fluxes.push((domain, flux));
            }
        }
        for entry in entries("source") {
            let source = entry.inner_formula(&setup.names)?;
            equation.add(setup, region, Part::Value, &-source);
        }
        for entry in entries("storage") {
            let storage = entry.inner_formula(&setup.names)?;
            storage_used = true;
            if has_rates {
                let slot = equation.inner.value(field);
                let rate = Expr::symbol(Symbol::Field(Slot {
                    part: Part::Rate,
                    ..slot
                }));
                equation.add(setup, region, Part::Value, &(storage * rate));
            }
        }
        let along: Vec<&Entry> = entries("inner_flux").collect();
        for entry in &along {
            let flux = entry.inner_formula(&setup.names)?;
            add_inner_flux(setup, &equation, region, &flux);
            if let Functions::Polynomials(functions) = &equation.functions
                && !functions.is_continuous()
            {
                equation.add_inner_transport(setup, region, &flux, &ends);
            }
        }
        add_ends(setup, &equation, region, &ends, along.is_empty());
    }
    if unknown.section.get("initial").is_some() && has_rates && !storage_used {
        let message = "\"initial\" requires \"storage\"";
        return Err(ModelError::new(unknown.section.line, message));
    }
    if let Some(entry) = unknown.section.get("initial") {
        let value = entry.inner_formula(&setup.given)?;
        for (component, value) in at_nodes(&equation, &value).into_iter().enumerate() {
            initial.push((field, component, value));
        }
    }
    let mean = equation
        .inner
        .integral(&Expr::symbol(Symbol::Field(equation.inner.value(field))));
    let name = &unknown.section.path[1];
    let mean = mean / equation.size;
    setup.output(&format!("mean_{name}"), vec![mean]);
    setup.inner_unknowns.push(InnerUnknown {
        name: name.clone(),
        field,
        component_count: equation.functions.count(),
        size: equation.size,
        is_carried,
    });
    if is_carried {
        add_transport_between_cells(setup, &equation, unknown, &fluxes);
    }
    add_conditions(setup, &equation, unknown, &parts, (is_carried, &fluxes))
}

fn read_end(setup: &Setup<'_>, section: &Section) -> Result<End, ModelError> {
    match [section.get("value"), section.get("inflow")] {
        [Some(value), None] => Ok(End::Value(value.inner_formula(&setup.names)?)),
        [None, Some(inflow)] => Ok(End::Inflow(inflow.inner_formula(&setup.names)?)),
        [Some(_), Some(other)] => Err(other.error("Not compatible with \"value\"")),
        [None, None] => Err(no_condition(section, "value and inflow")),
    }
}

/// The values of a formula where each function is one.
fn at_nodes(equation: &Equation, value: &Expr) -> Vec<Expr> {
    match &equation.functions {
        Functions::Single(count) => {
            let places = (0..*count).map(Place::Point);
            places
                .map(|place| equation.inner.at(value, place))
                .collect()
        }
        Functions::Polynomials(functions) => {
            let nodes = functions.nodes().into_iter();
            // Only the position matters, not the cell.
            nodes
                .map(|node| equation.inner.at(value, Place::Within(0, node)))
                .collect()
        }
    }
}

fn add_inner_flux(setup: &mut Setup<'_>, equation: &Equation, region: Region, flux: &Expr) {
    let mut terms = vec![Expr::constant(0.0); equation.functions.count()];
    for (index, (_, weight)) in equation.inner.points.iter().enumerate() {
        let place = Place::Point(index);
        let here = equation.inner.at(flux, place);
        let [_, slopes] = equation.functions.at(&equation.inner, place);
        for (term, slope) in terms.iter_mut().zip(slopes).filter(|(_, f)| *f != 0.0) {
            *term = &*term - slope * weight / equation.size * &here;
        }
    }
    equation.add_terms(setup, region, Part::Value, terms);
}

/// Adds conditions at the ends of a range where functions are continuous.
fn add_ends(
    setup: &mut Setup<'_>,
    equation: &Equation,
    region: Region,
    ends: &[Option<End>; 2],
    has_no_flux: bool,
) {
    let (
        Functions::Polynomials(functions),
        Kind::Range {
            ends: cuts, shape, ..
        },
    ) = (&equation.functions, &equation.inner.kind)
    else {
        return;
    };
    if !functions.is_continuous() && !has_no_flux {
        return;
    }
    let last = cuts.len() - 1;
    let places = [
        (Place::Within(0, cuts[0]), cuts[0], 0),
        (
            Place::Within(last - 1, cuts[last]),
            cuts[last],
            functions.count() - 1,
        ),
    ];
    for (end, (place, position, component)) in ends.iter().zip(places) {
        let slot = equation.field.value_slot(component);
        match end {
            Some(End::Inflow(inflow)) => {
                let inflow = equation.inner.at(inflow, place);
                let term = -shape.area(position) / equation.size * inflow;
                setup.problem.add_term(region, slot, term);
            }
            Some(End::Value(value)) => {
                // It takes the place of the equation for this function.
                let value = equation.inner.at(value, place);
                setup.problem.change_terms(|other, test, term| {
                    let is_same = other == region
                        && Slot {
                            part: Part::Value,
                            ..test
                        } == slot;
                    (other, if is_same { 0.0.into() } else { term.clone() })
                });
                let difference = equation.field.value(component) - value;
                setup.problem.add_term(region, slot, difference);
            }
            None => {}
        }
    }
}

/// The part of a flux along the normal.
pub(crate) fn through(flux: &[Expr]) -> Expr {
    let parts = flux.iter().enumerate();
    sum(parts.map(|(axis, value)| value * Expr::normal(axis)))
}

/// Boundaries between two domains of an equation, and those with only one on one side.
pub(crate) fn borders(setup: &Setup<'_>, domains: &[DomainId]) -> [Vec<BoundaryId>; 2] {
    let mesh = setup.problem.mesh();
    let mut result = [Vec::new(), Vec::new()];
    for facet in mesh.boundary_facets() {
        let sides = mesh
            .facet_sides(facet)
            .map(|(cell, _)| mesh.cell_domain(cell));
        let count = sides.filter(|side| domains.contains(side)).count();
        let kind = match count {
            0 => continue,
            1 => 1,
            _ => 0,
        };
        if !result[kind].contains(&facet.boundary) {
            result[kind].push(facet.boundary);
        }
    }
    result
}

fn add_transport_between_cells(
    setup: &mut Setup<'_>,
    equation: &Equation,
    unknown: &Active<'_>,
    fluxes: &[(DomainId, Vec<Expr>)],
) {
    let own = equation.inner.value(equation.field);
    let here = Expr::symbol(Symbol::Field(own));
    let there = Expr::symbol(Symbol::Neighbor(own));
    let [between, _] = borders(setup, &unknown.domains);
    for (domain, flux) in fluxes {
        let passing = equation.between(&through(flux), &here, &there);
        let sides = between
            .iter()
            .map(|&boundary| Region::Side(boundary, *domain));
        let inside = [Region::InnerFacetsOf(*domain)];
        for region in inside.into_iter().chain(sides) {
            equation.add(setup, region, Part::Value, &passing);
        }
    }
}

fn add_conditions(
    setup: &mut Setup<'_>,
    equation: &Equation,
    unknown: &Active<'_>,
    parts: &[(&Section, Target)],
    (is_carried, fluxes): (bool, &[(DomainId, Vec<Expr>)]),
) -> Result<(), ModelError> {
    let mut closed: Vec<BoundaryId> = Vec::new();
    for (section, target) in parts {
        let mut any = false;
        if let Target::Domains(targets) = target {
            if let Some(other) = targets.iter().find(|id| !unknown.domains.contains(id)) {
                let name = &setup.problem.mesh().domain_names()[other.0];
                let message = format!("Equation not active in \"{name}\"");
                return Err(ModelError::new(section.line, message));
            }
            any = ["flux", "source", "storage", "inner_flux"]
                .iter()
                .any(|key| section.get(key).is_some());
        }
        if let Some(entry) = section.get("value") {
            any = true;
            let targets = boundaries(entry, target)?;
            if is_carried {
                let mut names = setup.names.clone();
                setup.define_normal(&mut names);
                let value = entry.inner_formula(&names)?;
                for &boundary in targets {
                    setup.sides(section.line, boundary, &unknown.domains)?;
                    closed.push(boundary);
                    add_entering(setup, equation, (boundary, fluxes), &value);
                }
            } else {
                let value = entry.inner_formula(&setup.given)?;
                let values = at_nodes(equation, &value);
                let values: Vec<Option<Expr>> = values.into_iter().map(Some).collect();
                prescribe(setup, unknown, section, targets, &values)?;
            }
        }
        if let Some(entry) = section.get("inflow") {
            any = true;
            let targets = boundaries(entry, target)?;
            let (regions, names) = setup.load_regions(section, target, &unknown.domains)?;
            let inflow = entry.inner_formula(&names)?;
            closed.extend(targets);
            for region in regions {
                equation.add(setup, region, Part::Value, &-&inflow);
                if is_carried {
                    let supply = equation.inner.integral(&inflow);
                    setup.supplies.extend(
                        targets
                            .iter()
                            .map(|id| (equation.field, *id, region, supply.clone())),
                    );
                }
            }
        }
        if !any {
            let known = match target {
                Target::Boundaries(_) => "value and inflow",
                Target::Domains(_) => "flux, inner_flux, source and storage",
            };
            return Err(no_condition(section, known));
        }
    }
    if is_carried {
        // Everything can leave, but nothing enters.
        let [_, outer] = borders(setup, &unknown.domains);
        for boundary in outer.into_iter().filter(|id| !closed.contains(id)) {
            add_entering(setup, equation, (boundary, fluxes), &0.0.into());
        }
    }
    Ok(())
}

/// Lets the unknown leave through a boundary, and what comes from outside enter.
fn add_entering(
    setup: &mut Setup<'_>,
    equation: &Equation,
    (boundary, fluxes): (BoundaryId, &[(DomainId, Vec<Expr>)]),
    outside: &Expr,
) {
    let here = Expr::symbol(Symbol::Field(equation.inner.value(equation.field)));
    for (domain, flux) in fluxes {
        let passing = equation.between(&through(flux), &here, outside);
        let region = Region::Side(boundary, *domain);
        equation.add(setup, region, Part::Value, &passing);
        let supply = -equation.inner.integral(&passing);
        setup
            .supplies
            .push((equation.field, boundary, region, supply));
    }
}

impl Entry {
    /// A formula that may depend on an inner coordinate.
    fn inner_formula(&self, names: &Names) -> Result<Expr, ModelError> {
        Ok(self.inner_formulas(names, 1)?.swap_remove(0))
    }
}
