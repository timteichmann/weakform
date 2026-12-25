use std::f64::consts::PI;

use weakform_fem::{Coordinates, Element, Field, Problem, Region};
use weakform_symbolic::{Expr, sum};

/// Permeability of vacuum in H/m, by its definition until 2019. The measured value differs by
/// less than 1e-9 of it (CODATA).
pub const VACUUM_PERMEABILITY: f64 = 4e-7 * PI;

/// The magnetic flux density, the curl of a vector potential.
///
/// In three dimensions the potential is a vector field on edge elements. In planar and axisymmetric
/// problems it is a single component perpendicular to the plane, and the result has two components
/// in the plane. In one dimension, both the potential and the flux density are perpendicular to the
/// axis and to each other.
pub fn flux_density(problem: &Problem, potential: Field) -> Vec<Expr> {
    let a = potential;
    if a.components() == 3 {
        return curl(a);
    }
    assert!(
        problem.dimension() < 3,
        "the potential needs three components"
    );
    if problem.dimension() == 1 {
        return vec![-a.derivative(0, 0)];
    }
    match problem.coordinates() {
        Coordinates::Cartesian => vec![a.derivative(0, 1), -a.derivative(0, 0)],
        Coordinates::Axisymmetric => vec![
            -a.derivative(0, 1),
            a.derivative(0, 0) + a.value(0) / Expr::coordinate(0),
        ],
    }
}

/// The curl of a field with three components in Cartesian coordinates.
pub fn curl(field: Field) -> Vec<Expr> {
    [(1, 2), (2, 0), (0, 1)]
        .map(|(i, j)| field.derivative(j, i) - field.derivative(i, j))
        .to_vec()
}

/// Adds the relation between the magnetic field and the currents that cause it.
///
/// `magnetic_field` is the field strength `H`, usually the [`flux_density`] of
/// the potential divided by the permeability, which may depend on it.
pub fn add_magnetic_field(
    problem: &mut Problem,
    region: Region,
    potential: Field,
    magnetic_field: &[Expr],
) {
    let h = magnetic_field;
    if potential.components() == 3 {
        // The curl of the test function times H.
        for (k, (i, j)) in [(1, 2), (2, 0), (0, 1)].into_iter().enumerate() {
            problem.add_term(region, potential.derivative_slot(j, i), h[k].clone());
            problem.add_term(region, potential.derivative_slot(i, j), -&h[k]);
        }
        return;
    }
    if problem.dimension() == 1 {
        problem.add_term(region, potential.derivative_slot(0, 0), -&h[0]);
        return;
    }
    let (first, second) = (
        potential.derivative_slot(0, 0),
        potential.derivative_slot(0, 1),
    );
    match problem.coordinates() {
        Coordinates::Cartesian => {
            problem.add_term(region, second, h[0].clone());
            problem.add_term(region, first, -&h[1]);
        }
        Coordinates::Axisymmetric => {
            problem.add_term(region, second, -&h[0]);
            problem.add_term(region, first, h[1].clone());
            let hoop = &h[1] / Expr::coordinate(0);
            problem.add_term(region, potential.value_slot(0), hoop);
        }
    }
}

/// Adds a current density, with as many components as the potential.
pub fn add_current(problem: &mut Problem, region: Region, potential: Field, density: &[Expr]) {
    assert_eq!(density.len(), potential.components());
    for (i, component) in density.iter().enumerate() {
        problem.add_term(region, potential.value_slot(i), -component);
    }
}

/// Adds the currents that a changing magnetic field induces in a conductor.
pub fn add_eddy_currents(
    problem: &mut Problem,
    region: Region,
    potential: Field,
    conductivity: &Expr,
) {
    for i in 0..potential.components() {
        let current = conductivity * potential.rate(i);
        problem.add_term(region, potential.value_slot(i), current);
    }
}

/// Adds a condition that makes a potential on edge elements unique.
///
/// The curl does not change when a gradient is added to the potential. The condition makes
/// the potential free of sources, with a new scalar field `gauge` on an element according to
/// [`gauge_element`]. It must be constrained to zero wherever the tangential part of the
/// potential is prescribed. Currents must be free of sources as well; the new field takes up
/// any that are not. `permeability` is a typical one.
pub fn add_gauge(
    problem: &mut Problem,
    region: Region,
    potential: Field,
    (gauge, permeability): (Field, f64),
) {
    // Around holes and in models that repeat themselves, there are potentials without a
    // flux density that nothing else determines. This is too weak to change any others, by
    // an own value.
    const HOLD: f64 = 1e-8;
    let hold = HOLD / (permeability * problem.mesh_length().powi(2));
    for axis in 0..problem.dimension() {
        let value = potential.value(axis);
        let sum = hold * &value + gauge.derivative(0, axis);
        problem.add_term(region, potential.value_slot(axis), sum);
        problem.add_term(region, gauge.derivative_slot(0, axis), value);
    }
}

/// The element of a scalar field whose gradients a field on edges can represent.
pub fn gauge_element(potential: Element) -> Element {
    match potential {
        Element::QuadraticEdge => Element::Quadratic,
        _ => Element::Linear,
    }
}

/// The real and imaginary part of a potential that oscillates in time.
///
/// The potential is the real part of `(real + i imaginary) exp(i ω t)`.
#[derive(Clone, Copy, Debug)]
pub struct Harmonic {
    pub real: Field,
    pub imaginary: Field,
}

impl Harmonic {
    /// The square of the amplitude, summed over all components.
    pub fn squared_amplitude(&self) -> Expr {
        sum([self.real, self.imaginary]
            .into_iter()
            .flat_map(|field| (0..field.components()).map(move |i| field.value(i).pow(2.0))))
    }

    /// Adds the currents that the oscillation induces in a conductor.
    pub fn add_eddy_currents(
        &self,
        problem: &mut Problem,
        region: Region,
        angular_frequency: f64,
        conductivity: &Expr,
    ) {
        let factor = angular_frequency * conductivity;
        for i in 0..self.real.components() {
            let (a, b) = (self.real.value(i), self.imaginary.value(i));
            problem.add_term(region, self.real.value_slot(i), -&factor * b);
            problem.add_term(region, self.imaginary.value_slot(i), &factor * a);
        }
    }
}
