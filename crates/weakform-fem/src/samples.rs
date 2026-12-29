//! Values that exist only at some points inside of each cell, see [`Element::Samples`].
//!
//! Terms that contain them are integrated at these points, as usual for plasticity.

use std::sync::OnceLock;

use weakform_mesh::Point;
use weakform_symbolic::{Expr, Graph, Part, Program, Symbol};

use crate::assembly::{Layout, Piece, Rules, Side};
use crate::basis::{Element, MAX_NODES, Tables};
use crate::problem::Term;
use crate::{Problem, Region, State, quadrature};

/// The points in a cell.
pub(crate) struct Samples {
    /// The degree of polynomials that they integrate exactly.
    degree: usize,
    points: Vec<Point>,
    /// The one closest to each corner.
    pub nearest: Vec<usize>,
    /// For each corner the factors of the values at the points, which give the linear function
    /// with the least error at the points.
    linear: Vec<Vec<f64>>,
}

pub(crate) fn sample_count(dimension: usize) -> usize {
    Samples::of(Element::Samples, dimension).points.len()
}

/// Barycentric coordinates.
pub(crate) fn shares(dimension: usize, point: Point) -> [f64; 4] {
    let mut result = [0.0; 4];
    result[1..=dimension].copy_from_slice(&point[..dimension]);
    result[0] = 1.0 - result[1..].iter().sum::<f64>();
    result
}

impl Samples {
    pub fn of(element: Element, dimension: usize) -> &'static Self {
        type All = [OnceLock<Samples>; 4];
        static CORNERS: All = [const { OnceLock::new() }; 4];
        static MANY: All = [const { OnceLock::new() }; 4];
        match element {
            // One near each corner. This is enough for a flux that is linear in a cell and the
            // gradient of a test function.
            Element::CornerSamples => &CORNERS[dimension],
            // Those of all other terms with quadratic elements, as laws may change suddenly
            // within a cell.
            _ => &MANY[dimension],
        }
        .get_or_init(|| match element {
            Element::CornerSamples => Samples::new(dimension, 2),
            _ => Samples::new(dimension, 5),
        })
    }

    fn new(dimension: usize, degree: usize) -> Self {
        let mut rule = quadrature::simplex(dimension, degree);
        let corners = dimension + 1;
        let share = |point: Point, corner: usize| shares(dimension, point)[corner];
        if rule.len() == corners {
            let nearest = |point: Point| {
                let all = 0..corners;
                all.max_by(|&a, &b| share(point, a).total_cmp(&share(point, b)))
            };
            rule.sort_by_key(|(point, _)| nearest(*point));
        }
        let nearest = (0..corners).map(|corner| {
            let all = 0..rule.len();
            let best =
                all.max_by(|&a, &b| share(rule[a].0, corner).total_cmp(&share(rule[b].0, corner)));
            best.expect("there are points")
        });
        let nearest = nearest.collect();
        // The inverse of the products of the linear functions is known.
        let volume: f64 = rule.iter().map(|(_, weight)| weight).sum();
        let count = corners as f64;
        let linear = (0..corners).map(|corner| {
            let factors = rule.iter().map(|(point, weight)| {
                let own = share(*point, corner) - 1.0 / (count + 1.0);
                weight / volume * count * (count + 1.0) * own
            });
            factors.collect()
        });
        Samples {
            degree,
            linear: linear.collect(),
            nearest,
            points: rule.into_iter().map(|(point, _)| point).collect(),
        }
    }

    pub fn points(&self) -> &[Point] {
        &self.points
    }

    /// The values at the corners of the linear function that is closest to some values.
    pub fn corners(&self, values: &[f64]) -> [f64; 4] {
        let mut result = [0.0; 4];
        for (result, factors) in result.iter_mut().zip(&self.linear) {
            *result = factors.iter().zip(values).map(|(a, b)| a * b).sum();
        }
        result
    }

    /// The value at a place of the linear function that is closest to some values, within
    /// their range. At the points, it is the value there.
    pub fn at(&self, dimension: usize, place: Point, values: &[f64]) -> f64 {
        const SAME: f64 = 1e-9;
        let is_here = |point: &Point| (0..dimension).all(|i| (point[i] - place[i]).abs() < SAME);
        if let Some(sample) = self.points.iter().position(is_here) {
            return values[sample];
        }
        let shares = shares(dimension, place);
        let corners = self.corners(values);
        let value = shares.iter().zip(corners).map(|(a, b)| a * b).sum();
        limited(value, values)
    }
}

/// The closest value in the range of others.
pub(crate) fn limited(value: f64, others: &[f64]) -> f64 {
    let low = others.iter().copied().fold(f64::INFINITY, f64::min);
    let high = others.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    value.max(low).min(high)
}

impl Problem {
    /// Gives all values that materials remember to all points of integration. Laws that change
    /// suddenly within a cell need this. It must be called before fields are added.
    pub fn use_all_points(&mut self) {
        assert!(self.fields.is_empty());
        self.samples = Element::Samples;
    }

    /// The element for what materials remember at points where a gradient is linear.
    pub fn sample_element(&self) -> Element {
        self.samples
    }

    fn has_samples(&self, symbol: &Symbol) -> bool {
        let (Symbol::Field(slot) | Symbol::Neighbor(slot)) = symbol else {
            return false;
        };
        let field = self.fields.get(slot.field.0);
        field.is_some_and(|field| field.element.is_sampled())
    }

    pub(crate) fn uses_samples(&self, program: &Program) -> bool {
        let mut symbols = program.symbols().iter();
        symbols.any(|symbol| self.has_samples(symbol))
    }

    /// Whether a term is integrated at the points. Products of two values, such as those of
    /// inertia, need more than one near each corner.
    pub(crate) fn is_sampled(&self, term: &Term) -> bool {
        if !term.region.is_cells() {
            return false;
        }
        let is_own = self.has_samples(&Symbol::Field(term.test));
        let is_enough = term.test.part != Part::Value || self.samples == Element::Samples;
        is_own || is_enough && self.contains_samples(&term.coefficient)
    }

    fn contains_samples(&self, expr: &Expr) -> bool {
        if !self.fields.iter().any(|f| f.element.is_sampled()) {
            return false;
        }
        let mut graph = Graph::default();
        let root = graph.insert(expr);
        self.uses_samples(&graph.compile(&[root]))
    }

    /// The quadrature points of cells to which the values belong.
    pub(crate) fn sampled_rules(&self, region: Region) -> Rules {
        let dimension = self.mesh.dimension();
        let samples = Samples::of(self.samples, dimension);
        let mut rules = self.rules(region, samples.degree, samples.degree);
        for point in rules.straight.iter_mut().chain(&mut rules.curved).flatten() {
            let mut places = samples.points.iter();
            point.tables.sample = places.position(|place| *place == point.position);
        }
        rules
    }

    /// Like [`Problem::integrals`] over facets for results with such values.
    pub(crate) fn sampled_integrals(
        &self,
        state: &State,
        region: Region,
        program: &Program,
        rules: &Rules,
    ) -> Vec<(usize, f64)> {
        let spread = Spread::new(self, program).expect("the program contains such values");
        let layout = self.layout();
        let pieces = self.pieces(region, false, None);
        let integrals = pieces.iter().map(|piece| {
            let mut sum = 0.0;
            let mut side = self.side(piece.cell);
            self.visit_points(
                piece,
                true,
                rules,
                &mut side,
                &mut None,
                |weight, location, side, _| {
                    let normal = Some(location.normal);
                    let samples = spread.samples((program, &layout), state, side, piece, normal);
                    let mut value = [0.0];
                    spread.at(side.tables.linear[0], &samples, &mut value);
                    sum += weight * value[0];
                },
            );
            (piece.cell, sum)
        });
        integrals.collect()
    }
}

/// Continues results from the points to other places of a cell.
///
/// A stress is the small difference between a strain and a plastic one. Both have to be known
/// at the same point.
pub(crate) struct Spread<'a> {
    problem: &'a Problem,
    samples: &'static Samples,
    points: Vec<(Point, Tables)>,
    /// Whether the result depends on nothing but values of the material, whose range it does not
    /// leave then.
    is_limited: bool,
}

impl<'a> Spread<'a> {
    /// `None` if the program contains no values at such points.
    pub fn new(problem: &'a Problem, program: &Program) -> Option<Self> {
        if !problem.uses_samples(program) {
            return None;
        }
        let dimension = problem.mesh.dimension();
        let is_other = |symbol: &Symbol| {
            matches!(symbol, Symbol::Field(_) | Symbol::Neighbor(_)) && !problem.has_samples(symbol)
        };
        let samples = Samples::of(problem.samples, dimension);
        let points = samples.points.iter().enumerate().map(|(sample, &point)| {
            let mut tables = Tables::reference(dimension, point);
            tables.sample = Some(sample);
            (point, tables)
        });
        Some(Spread {
            problem,
            samples,
            points: points.collect(),
            is_limited: !program.symbols().iter().any(is_other),
        })
    }

    /// The outputs of a program at each point, one after the other. The normal is that of the
    /// facet for which they are needed, if any.
    pub fn samples(
        &self,
        (program, layout): (&Program, &Layout),
        state: &State,
        side: &Side,
        piece: &Piece,
        normal: Option<Point>,
    ) -> Vec<f64> {
        let count = program.output_count();
        let mut results = vec![0.0; self.points.len() * count];
        let (mut inputs, mut registers) = (Vec::new(), Vec::new());
        let mut side = side.clone();
        for ((point, tables), values) in self.points.iter().zip(results.chunks_exact_mut(count)) {
            let (position, geometry) = side.shape.at(*point, tables);
            let normal = normal.unwrap_or_else(|| side.shape.normal(&geometry));
            let place = (piece.cell, piece.facet);
            let location = self
                .problem
                .location(&side.shape, place, position, normal, &geometry);
            side.tables = geometry.physical_tables(tables);
            side.tables.facet = piece.facet;
            let sides = (&side, None);
            self.problem
                .gather_inputs(program, layout, &location, sides, state, &mut inputs);
            program.evaluate(&inputs, &mut registers, values);
        }
        results
    }

    /// Combines them for a place with these barycentric coordinates.
    pub fn at(&self, place: [f64; MAX_NODES], samples: &[f64], results: &mut [f64]) {
        let count = results.len();
        for (index, result) in results.iter_mut().enumerate() {
            let values: Vec<f64> = samples.iter().skip(index).step_by(count).copied().collect();
            let corners = self.samples.corners(&values);
            *result = place.iter().zip(corners).map(|(a, b)| a * b).sum();
            if self.is_limited {
                *result = limited(*result, &values);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn points_give_linear_functions() {
        for dimension in 1..=3 {
            for element in [Element::Samples, Element::CornerSamples] {
                let samples = Samples::of(element, dimension);
                let function = |[x, y, z]: Point| 1.0 + 2.0 * x - y + 3.0 * z;
                let points = samples.points().iter();
                let values: Vec<f64> = points.map(|&point| function(point)).collect();
                let corners = samples.corners(&values);
                let nodes = crate::basis::reference_nodes(dimension);
                for (corner, value) in nodes.iter().zip(&corners[..=dimension]) {
                    assert!((function(*corner) - value).abs() < 1e-12);
                    // Outside of the points, values stay in their range.
                    let limited = samples.at(dimension, *corner, &values);
                    let found = values.iter().any(|value| *value == limited);
                    assert!(found || (limited - value).abs() < 1e-12);
                }
                // A place among them, and one of them with another function.
                let center = nodes[dimension].map(|x| x / (dimension + 1) as f64);
                let value = samples.at(dimension, center, &values);
                assert!((value - function(center)).abs() < 1e-12);
                let mut jump = vec![0.0; values.len()];
                jump[1] = 1.0;
                assert_eq!(samples.at(dimension, samples.points()[1], &jump), 1.0);
            }
        }
    }
}
