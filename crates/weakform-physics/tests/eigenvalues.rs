//! Eigenvalues with known values.

use std::f64::consts::PI;

use weakform_fem::{EigenOptions, Element, Problem, Region};
use weakform_mesh::{box_mesh, interval_mesh, rectangle_mesh};
use weakform_physics::*;
use weakform_symbolic::Expr;

fn eigenvalues(problem: &Problem, options: &EigenOptions) -> Vec<f64> {
    let modes = problem.solve_eigen(&problem.zero_state(), options).unwrap();
    modes.iter().map(|mode| mode.eigenvalue).collect()
}

fn constrain_all(problem: &mut Problem, field: weakform_fem::Field, names: &[&str]) {
    for name in names {
        let boundary = problem.mesh().boundary(name).unwrap();
        for component in 0..field.components() {
            problem.constrain(field, component, boundary, 0.0);
        }
    }
}

#[test]
fn decay_of_temperature_in_a_square() {
    let mut problem = Problem::new(rectangle_mesh([0.0; 2], [1.0; 2], [12, 12]));
    let t = problem.add_field("temperature", 1, Element::Quadratic);
    add_heat_conduction(&mut problem, Region::Volume, t, &2.0.into());
    add_heat_storage(&mut problem, Region::Volume, t, &4.0.into());
    constrain_all(&mut problem, t, &["x_min", "x_max", "y_min", "y_max"]);
    let values = eigenvalues(&problem, &EigenOptions::smallest(8));
    // m² + n² for the sine functions, with several pairs of equal values.
    let expected = [2.0, 5.0, 5.0, 8.0, 10.0, 10.0, 13.0, 13.0];
    assert_eq!(values.len(), expected.len());
    for (value, expected) in values.iter().zip(expected) {
        let expected = 0.5 * PI * PI * expected;
        assert!((value / expected - 1.0).abs() < 2e-3, "{values:?}");
    }
}

#[test]
fn eigenvalues_of_many_equal_bars_are_all_found() {
    const BARS: usize = 9;
    let mut problem = Problem::new(interval_mesh(0.0, 1.0, 10));
    let t = problem.add_field("temperature", BARS, Element::Quadratic);
    for bar in 0..BARS {
        problem.add_term(
            Region::Volume,
            t.derivative_slot(bar, 0),
            t.derivative(bar, 0),
        );
        problem.add_term(Region::Volume, t.value_slot(bar), t.rate(bar));
    }
    constrain_all(&mut problem, t, &["x_min", "x_max"]);
    let values = eigenvalues(&problem, &EigenOptions::smallest(BARS + 2));
    assert_eq!(values.len(), BARS + 2);
    for (index, value) in values.iter().enumerate() {
        let expected = if index < BARS { 1.0 } else { 4.0 };
        assert!(
            (value / (PI * PI * expected) - 1.0).abs() < 1e-3,
            "{values:?}"
        );
    }
}

#[test]
fn vibrations_of_a_free_bar() {
    let (length, modulus, density) = (2.0, 9.0, 4.0);
    let mut problem = Problem::new(interval_mesh(0.0, length, 40));
    let u = problem.add_field("displacement", 1, Element::Quadratic);
    let stress = Elasticity::new(modulus, 0.0).stress(&problem, u);
    add_elasticity(&mut problem, Region::Volume, u, &stress);
    add_mass(&mut problem, Region::Volume, u, &density.into());
    let values = eigenvalues(&problem, &EigenOptions::smallest(5));
    let speed = (modulus / density).sqrt();
    // The first mode is a movement of the whole bar.
    assert!(values[0].abs() < 1e-6 * values[1], "{values:?}");
    for (n, value) in values.iter().enumerate().skip(1) {
        let expected = n as f64 * PI * speed / length;
        assert!((value.sqrt() / expected - 1.0).abs() < 1e-5, "{values:?}");
    }
    // Those around a given value, not only the smallest.
    let middle = EigenOptions {
        near: (10.2 * PI * speed / length).powi(2),
        ..EigenOptions::smallest(3)
    };
    for (n, value) in [9.0, 10.0, 11.0].iter().zip(eigenvalues(&problem, &middle)) {
        assert!((value.sqrt() / (n * PI * speed / length) - 1.0).abs() < 1e-3);
    }
}

#[test]
fn bending_of_a_slender_beam() {
    // A square cross-section bends equally in both directions.
    let (length, height) = (1.0, 0.05);
    let mut problem = Problem::new(box_mesh([length, height, height], [12, 1, 1]));
    let u = problem.add_field("displacement", 3, Element::Quadratic);
    let stress = Elasticity::new(2e11, 0.0).stress(&problem, u);
    add_elasticity(&mut problem, Region::Volume, u, &stress);
    add_mass(&mut problem, Region::Volume, u, &7800.0.into());
    constrain_all(&mut problem, u, &["x_min"]);
    let values = eigenvalues(&problem, &EigenOptions::smallest(4));
    let base = (2e11 * height.powi(2) / 12.0 / 7800.0_f64).sqrt() / (length * length);
    // Roots of cos(x) cosh(x) = -1 for slender beams. Shear lowers the values
    // of a real one slightly, more so for the second pair.
    for (value, (root, tolerance)) in values.iter().zip([
        (1.875_104, 0.01),
        (1.875_104, 0.01),
        (4.694_091, 0.03),
        (4.694_091, 0.03),
    ]) {
        let ratio = value.sqrt() / (root * root * base);
        assert!((ratio - 1.0).abs() < tolerance, "{ratio}");
    }
}

#[test]
fn resonances_of_a_cavity() {
    // Fields without curl have the eigenvalue zero and must not appear among
    // those close to a positive value.
    let mut problem = Problem::new(box_mesh([1.0, 0.8, 0.5], [8, 7, 4]));
    let e = problem.add_field("electric_field", 3, Element::Edge);
    add_magnetic_field(&mut problem, Region::Volume, e, &curl(e));
    add_mass(&mut problem, Region::Volume, e, &1.0.into());
    for name in problem.mesh().boundary_names().to_vec() {
        let side = problem.mesh().boundary(&name).unwrap();
        problem.constrain_tangential(e, side, &[0.0, 0.0, 0.0].map(Expr::constant));
    }
    let square = |m: f64, n: f64, p: f64| PI * PI * (m * m + n * n / 0.64 + p * p / 0.25);
    let check = |near: f64, expected: &[f64]| {
        let options = EigenOptions {
            near,
            ..EigenOptions::smallest(expected.len())
        };
        let values = eigenvalues(&problem, &options);
        assert_eq!(values.len(), expected.len());
        for (value, expected) in values.iter().zip(expected) {
            assert!(
                (value / expected - 1.0).abs() < 0.02,
                "{values:?} {expected}"
            );
        }
    };
    let lowest = square(1.0, 1.0, 0.0);
    check(lowest, &[lowest]);
    // Two different modes have the same value in this cavity.
    let pair = square(0.0, 1.0, 1.0);
    assert!((square(2.0, 1.0, 0.0) - pair).abs() < 1e-12);
    check(52.0, &[square(1.0, 0.0, 1.0), pair, pair]);
}

#[test]
fn unsuitable_equations_are_errors() {
    let mut problem = Problem::new(interval_mesh(0.0, 1.0, 8));
    let t = problem.add_field("temperature", 1, Element::Linear);
    add_heat_conduction(&mut problem, Region::Volume, t, &1.0.into());
    let state = problem.zero_state();
    let options = EigenOptions::smallest(2);
    assert!(problem.solve_eigen(&state, &options).is_err());
    add_heat_storage(&mut problem, Region::Volume, t, &1.0.into());
    assert!(problem.solve_eigen(&state, &options).is_ok());
    let wind = 5.0 * t.derivative(0, 0);
    problem.add_term(Region::Volume, t.value_slot(0), wind);
    assert!(problem.solve_eigen(&state, &options).is_err());
}
