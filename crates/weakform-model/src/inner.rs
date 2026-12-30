//! Sections such as `[inner.r]`: coordinates besides those in space, along which an unknown
//! can also vary.
//!
//! In formulas, such a coordinate, and an unknown that depends on it, are symbols that stand
//! for any place along it. Before a formula becomes part of an equation, each integral over the
//! coordinate is replaced by a sum over its points, and all other places by a single one.

use std::sync::Arc;

use weakform_fem::Field;
use weakform_physics::{Polynomials, Shape, Weighted, directions, range_points, symbols};
use weakform_symbolic::{Expr, FieldId, Slot, Symbol, sum};

use crate::ModelError;
use crate::document::Section;
use crate::formula::{Names, constant};
use crate::setup::{Setup, is_name};

/// Symbols of inner coordinates. There are no more than three coordinates in space, so these
/// are never used otherwise.
const FIRST_COORDINATE: usize = 4000;
/// Stands for a component of a field that depends on inner coordinates, which has far less.
const FIRST_COMPONENT: usize = 1 << 20;

/// A coordinate besides those in space.
#[derive(Clone, Debug)]
pub(crate) struct Inner {
    pub name: String,
    index: usize,
    pub kind: Kind,
    /// Points for integrals.
    pub points: Weighted<[f64; 3]>,
    /// Unknowns that depend on it.
    fields: Vec<(FieldId, Functions)>,
}

#[derive(Clone, Debug)]
pub(crate) enum Kind {
    Range {
        /// The ends of all cells.
        ends: Vec<f64>,
        shape: Shape,
        degree: usize,
    },
    Directions,
}

/// The functions whose factors are the components of a field.
#[derive(Clone, Debug)]
pub(crate) enum Functions {
    Polynomials(Arc<Polynomials>),
    /// One for each direction.
    Single(usize),
}

/// A place along an inner coordinate.
#[derive(Clone, Copy, Debug)]
pub(crate) enum Place {
    /// One of the points for integrals.
    Point(usize),
    /// A position in a range, as seen from one of its cells.
    Within(usize, f64),
}

/// All inner coordinates of a model.
#[derive(Clone, Debug, Default)]
pub(crate) struct Inners(Arc<Vec<Inner>>);

impl Functions {
    pub fn count(&self) -> usize {
        match self {
            Functions::Polynomials(functions) => functions.count(),
            Functions::Single(count) => *count,
        }
    }

    /// Values and slopes of all functions at a place.
    pub fn at(&self, inner: &Inner, place: Place) -> [Vec<f64>; 2] {
        match (self, place) {
            (Functions::Single(count), Place::Point(index)) => {
                let mut values = vec![0.0; *count];
                values[index] = 1.0;
                [values, vec![0.0; *count]]
            }
            (Functions::Polynomials(functions), Place::Point(index)) => {
                functions.at(inner.points[index].0[0])
            }
            (Functions::Polynomials(functions), Place::Within(cell, position)) => {
                functions.at_in(cell, position)
            }
            (Functions::Single(_), Place::Within(..)) => {
                unreachable!("directions have no positions")
            }
        }
    }
}

impl Inner {
    pub fn new(name: String, index: usize, kind: Kind, points: Weighted<[f64; 3]>) -> Self {
        Inner {
            name,
            index,
            kind,
            points,
            fields: Vec::new(),
        }
    }

    fn coordinate(&self, axis: usize) -> Expr {
        Expr::symbol(Symbol::Coordinate(FIRST_COORDINATE + 4 * self.index + axis))
    }

    /// The symbol for a value of a field at any place, or its slope along the coordinate.
    fn slot(&self, field: Field, is_slope: bool) -> Slot {
        let component = FIRST_COMPONENT + 2 * self.index + usize::from(is_slope);
        Slot {
            component,
            ..field.value_slot(0)
        }
    }

    /// The symbol for the value of a field.
    pub fn value(&self, field: Field) -> Slot {
        self.slot(field, false)
    }

    fn contains(&self, symbol: Symbol) -> bool {
        match symbol {
            Symbol::Coordinate(index) => index
                .checked_sub(FIRST_COORDINATE + 4 * self.index)
                .is_some_and(|axis| axis < 4),
            Symbol::Field(slot) | Symbol::Neighbor(slot) => {
                let first = FIRST_COMPONENT + 2 * self.index;
                (first..first + 2).contains(&slot.component)
            }
            _ => false,
        }
    }

    pub fn functions(&self, field: Field) -> &Functions {
        let mut fields = self.fields.iter();
        let found = fields.find(|(id, _)| *id == field.id());
        &found.expect("the field depends on the coordinate").1
    }

    /// The formula at one place.
    pub fn at(&self, value: &Expr, place: Place) -> Expr {
        let coordinates = match place {
            Place::Point(index) => self.points[index].0,
            Place::Within(_, position) => [position, 0.0, 0.0],
        };
        let known: Vec<(FieldId, [Vec<f64>; 2])> = self
            .fields
            .iter()
            .map(|(field, functions)| (*field, functions.at(self, place)))
            .collect();
        value.substitute(&|symbol| {
            if !self.contains(symbol) {
                return None;
            }
            let combine = |slot: Slot, make: fn(Slot) -> Symbol| {
                let (_, rows) = known.iter().find(|(field, _)| *field == slot.field)?;
                let row = &rows[slot.component - FIRST_COMPONENT - 2 * self.index];
                let parts = row.iter().enumerate().filter(|(_, factor)| **factor != 0.0);
                Some(sum(parts.map(|(component, factor)| {
                    *factor * Expr::symbol(make(Slot { component, ..slot }))
                })))
            };
            match symbol {
                Symbol::Coordinate(index) => {
                    let axis = index - FIRST_COORDINATE - 4 * self.index;
                    Some(coordinates[axis].into())
                }
                Symbol::Field(slot) => combine(slot, Symbol::Field),
                Symbol::Neighbor(slot) => combine(slot, Symbol::Neighbor),
                _ => None,
            }
        })
    }

    /// The integral over all points.
    pub fn integral(&self, value: &Expr) -> Expr {
        let points = self.points.iter().enumerate();
        sum(points.map(|(index, (_, weight))| *weight * self.at(value, Place::Point(index))))
    }

    /// The size of the whole range or sphere.
    pub fn size(&self) -> f64 {
        self.points.iter().map(|(_, weight)| weight).sum()
    }
}

impl Inners {
    fn find(&self, name: &str) -> Option<&Inner> {
        self.0.iter().find(|inner| inner.name == name)
    }

    /// The inner coordinate on which an expression still depends.
    pub fn left_in(&self, value: &Expr) -> Option<&Inner> {
        if self.0.is_empty() {
            return None;
        }
        let symbols = symbols(value);
        let mut all = self.0.iter();
        all.find(|inner| symbols.iter().any(|symbol| inner.contains(*symbol)))
    }

    /// The value of a function such as `integral_r(...)`, or nothing if there is none with
    /// this name.
    pub fn call(&self, function: &str, arguments: &[Expr]) -> Option<Result<Expr, String>> {
        let (kind, name) = function.split_once('_')?;
        let inner = self.find(name)?;
        let result = match (kind, arguments) {
            ("integral", [value]) => Ok(inner.integral(value)),
            ("mean", [value]) => Ok(inner.integral(value) / inner.size()),
            ("at", [value, position]) => {
                let Kind::Range { ends, .. } = &inner.kind else {
                    return Some(Err(format!("{function}: only for a range")));
                };
                let range = ends[0]..=ends[ends.len() - 1];
                match constant(position).filter(|position| range.contains(position)) {
                    Some(position) => {
                        let mut cells = 0..ends.len() - 2;
                        let cell = cells.find(|&cell| position <= ends[cell + 1]);
                        let cell = cell.unwrap_or(ends.len() - 2);
                        Ok(inner.at(value, Place::Within(cell, position)))
                    }
                    None => Err(format!(
                        "{function}: constant position inside the range required"
                    )),
                }
            }
            ("integral" | "mean" | "at", _) => {
                Err(format!("{function}: wrong number of arguments"))
            }
            _ => return None,
        };
        Some(result)
    }
}

impl Setup<'_> {
    pub fn inner(&self, name: &str) -> Option<&Inner> {
        self.names.inner.find(name)
    }

    /// Whether a section below an equation belongs to the end of an inner coordinate, such as
    /// `[equation.c.r_max]`: that coordinate and whether it is the upper end.
    pub fn inner_end(&self, section: &Section) -> Option<(&Inner, bool)> {
        let name = section.path.last()?;
        let (name, is_upper) = match name.strip_suffix("_min") {
            Some(name) => (name, false),
            None => (name.strip_suffix("_max")?, true),
        };
        Some((self.inner(name)?, is_upper))
    }

    /// Lets formulas use a field that depends on an inner coordinate.
    pub fn define_inner_unknown(
        &mut self,
        name: &str,
        field: Field,
        coordinate: &str,
        functions: Functions,
    ) -> Result<(), ModelError> {
        let inner = self.inner(coordinate).expect("the coordinate exists");
        let (index, value) = (inner.index, inner.slot(field, false));
        let slope = inner.slot(field, true);
        let is_range = matches!(inner.kind, Kind::Range { .. });
        for names in [&mut self.names, &mut self.given] {
            let all = Arc::make_mut(&mut names.inner.0);
            all[index].fields.push((field.id(), functions.clone()));
        }
        self.define(name, Expr::symbol(Symbol::Field(value)))?;
        let inner = self.inner(coordinate).expect("the coordinate exists");
        let mean = inner.integral(&Expr::symbol(Symbol::Field(value))) / inner.size();
        self.define(&format!("mean_{name}"), mean)?;
        for (axis, label) in self.axes().iter().enumerate() {
            let part = weakform_symbolic::Part::Derivative(axis);
            let slot = Slot { part, ..value };
            self.define(
                &format!("{name}_{label}"),
                Expr::symbol(Symbol::Field(slot)),
            )?;
        }
        if is_range {
            let slope = Expr::symbol(Symbol::Field(slope));
            self.define(&format!("{name}_{coordinate}"), slope)?;
        }
        Ok(())
    }
}

/// Reads all inner coordinates and defines them in formulas.
pub(crate) fn create_inners(setup: &mut Setup<'_>) -> Result<(), ModelError> {
    let mut inners = Vec::new();
    for section in setup.document.subsections("inner") {
        let name = section.path[1].clone();
        if !is_name(&name) {
            let message = format!("Invalid name of coordinate: \"{name}\"");
            return Err(ModelError::new(section.line, message));
        }
        let index = inners.len();
        let (kind, points) = match (section.get("range"), section.get("directions")) {
            (Some(entry), None) => {
                let range = entry.numbers(&setup.given, 2)?;
                if range[0] >= range[1] {
                    return Err(entry.error("Ascending limits required"));
                }
                let shape = match section.get("shape") {
                    None => Shape::Line,
                    Some(entry) => match entry.value.as_str() {
                        "line" => Shape::Line,
                        "cylinder" => Shape::Cylinder,
                        "sphere" => Shape::Sphere,
                        _ => {
                            let message = "Valid values: line, cylinder, sphere";
                            return Err(entry.error(message));
                        }
                    },
                };
                if shape != Shape::Line && range[0] < 0.0 {
                    return Err(entry.error("Radius ≥ 0 required"));
                }
                let count = |key: &str, default: usize| match section.get(key) {
                    Some(entry) => entry.count(&setup.given),
                    None => Ok(default),
                };
                let cells = count("divisions", 8)?;
                let degree = count("order", 2)?;
                if degree > 12 || cells * degree > 1000 {
                    let message = "\"order\" ≤ 12 and at most 1000 values required";
                    return Err(ModelError::new(section.line, message));
                }
                let size = (range[1] - range[0]) / cells as f64;
                let mut ends: Vec<f64> = (0..cells).map(|i| range[0] + size * i as f64).collect();
                ends.push(range[1]);
                let points = range_points(&ends, shape, degree);
                let points = points
                    .into_iter()
                    .map(|(x, weight)| ([x, 0.0, 0.0], weight));
                let points = points.collect();
                let kind = Kind::Range {
                    ends,
                    shape,
                    degree,
                };
                (kind, points)
            }
            (None, Some(entry)) => {
                let count = entry.count(&setup.given)?;
                if count % 4 != 0 || count > 64 {
                    return Err(entry.error("Multiple of 4 up to 64 required"));
                }
                if setup.is_axisymmetric() {
                    let message = "Directions not supported with axial symmetry";
                    return Err(entry.error(message));
                }
                let dimension = setup.problem.dimension();
                (Kind::Directions, directions(dimension, count))
            }
            _ => {
                let message = "Either \"range\" or \"directions\" required";
                return Err(ModelError::new(section.line, message));
            }
        };
        inners.push(Inner::new(name, index, kind, points));
    }
    let all = Inners(Arc::new(inners));
    setup.names.inner = all.clone();
    setup.given.inner = all.clone();
    for inner in all.0.iter() {
        let labels: &[&str] = match inner.kind {
            Kind::Range { .. } => &[""],
            Kind::Directions => &["x", "y", "z"],
        };
        for (axis, label) in labels.iter().enumerate() {
            let name = format!("{}{label}", inner.name);
            let value = inner.coordinate(axis);
            if setup.names.contains_key(&name) || setup.given.contains_key(&name) {
                let sections = setup.document.subsections("inner");
                let line = sections.into_iter().nth(inner.index).map_or(0, |s| s.line);
                return Err(ModelError::new(
                    line,
                    format!("Name \"{name}\" already in use"),
                ));
            }
            setup.define(&name, value.clone())?;
            setup.given.insert(name, value);
        }
    }
    Ok(())
}

impl Names {
    /// Complains if a formula depends on an inner coordinate where there is none.
    pub fn check_places(&self, value: &Expr) -> Result<(), String> {
        match self.inner.left_in(value) {
            Some(Inner { name, .. }) => Err(format!(
                "Depends on \"{name}\"; use integral_{name}(...) or mean_{name}(...)"
            )),
            None => Ok(()),
        }
    }
}
