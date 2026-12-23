//! Verification against closed-form and manufactured solutions.

use weakform_fem::{Element, Field, Problem, Region, SolveOptions, State};
use weakform_mesh::box_mesh;
use weakform_physics::*;
use weakform_symbolic::{Expr, sum};

fn c(value: f64) -> Expr {
    Expr::constant(value)
}

fn boundary(problem: &Problem, name: &str) -> weakform_mesh::BoundaryId {
    problem.mesh().boundary(name).unwrap()
}

fn solve(problem: &Problem) -> State {
    let mut state = problem.zero_state();
    problem.solve(&mut state, &SolveOptions::default()).unwrap();
    state
}

/// Root of the integrated squared differences between pairs of expressions.
fn difference(problem: &Problem, state: &State, pairs: &[(Expr, Expr)]) -> f64 {
    let squared = sum(pairs.iter().map(|(a, b)| (a - b).pow(2.0)));
    problem
        .integrate(state, Region::Volume, &squared, 8)
        .unwrap()
        .sqrt()
}

fn assert_small(value: f64, scale: f64) {
    assert!(
        value < 1e-7 * scale,
        "{value:e} is not small against {scale:e}"
    );
}

const E: f64 = 2.0e11;
const NU: f64 = 0.3;
const ALPHA: f64 = 1.2e-5;

fn steel(free_strain: Expr) -> Elasticity {
    Elasticity::new(E, NU).with_free_strain(free_strain)
}

/// Blocks the motion of three faces along their normals: no rigid motion, no stress.
fn symmetry_supports(problem: &mut Problem, u: Field) {
    for (axis, name) in ["x_min", "y_min", "z_min"].into_iter().enumerate() {
        let side = boundary(problem, name);
        problem.constrain(u, axis, side, 0.0);
    }
}

#[test]
fn heat_flux_and_convection_match_analytic_profile() {
    // Heat enters at x = L and leaves by convection at x = 0.
    let (k, h, q, ambient, length) = (15.0, 40.0, 1000.0, 293.0, 0.5);
    let mut problem = Problem::new(box_mesh([length, 0.2, 0.2], [4, 2, 2]));
    let t = problem.add_field("temperature", 1, Element::Linear);
    add_heat_conduction(&mut problem, Region::Volume, t, &c(k));
    let (left, right) = (boundary(&problem, "x_min"), boundary(&problem, "x_max"));
    add_heat_source(&mut problem, Region::Boundary(right), t, &c(q));
    add_convection(&mut problem, Region::Boundary(left), t, &c(h), &c(ambient));
    let state = solve(&problem);
    let exact = ambient + q / h + q / k * Expr::coordinate(0);
    assert_small(
        difference(&problem, &state, &[(t.value(0), exact)]),
        ambient,
    );
    // The heat leaving through the convective side equals the heat supplied.
    let outflow = k * sum((0..3).map(|i| -t.derivative(0, i) * Expr::normal(i)));
    let total = problem
        .integrate(&state, Region::Boundary(left), &outflow, 2)
        .unwrap();
    assert_small((total - q * 0.04).abs(), q * 0.04);
}

#[test]
fn uniaxial_tension_matches_hookes_law() {
    let traction = 1.0e8;
    let mut problem = Problem::new(box_mesh([2.0, 0.5, 0.5], [4, 2, 2]));
    let u = problem.add_field("displacement", 3, Element::Quadratic);
    let stress = steel(c(0.0)).stress(&problem, u);
    add_elasticity(&mut problem, Region::Volume, u, &stress);
    symmetry_supports(&mut problem, u);
    let right = boundary(&problem, "x_max");
    add_force(
        &mut problem,
        Region::Boundary(right),
        u,
        &[c(traction), c(0.0), c(0.0)],
    );
    let state = solve(&problem);
    let strain = traction / E;
    let pairs = [
        (u.value(0), strain * Expr::coordinate(0)),
        (u.value(1), -NU * strain * Expr::coordinate(1)),
        (u.value(2), -NU * strain * Expr::coordinate(2)),
    ];
    assert_small(difference(&problem, &state, &pairs), strain);
    let equivalent = [(von_mises(&stress), c(traction))];
    assert_small(difference(&problem, &state, &equivalent), traction);
}

/// A uniformly heated block, optionally held between rigid walls along x.
fn heated_block(held: bool) -> (Problem, Field, Tensor, State) {
    let mut problem = Problem::new(box_mesh([1.0, 0.5, 0.5], [3, 2, 2]));
    let t = problem.add_field("temperature", 1, Element::Linear);
    let u = problem.add_field("displacement", 3, Element::Quadratic);
    add_heat_conduction(&mut problem, Region::Volume, t, &c(50.0));
    for name in ["x_min", "x_max"] {
        let side = boundary(&problem, name);
        problem.constrain(t, 0, side, 393.0);
    }
    let stress = steel(thermal_strain(&c(ALPHA), &t.value(0), &c(293.0))).stress(&problem, u);
    add_elasticity(&mut problem, Region::Volume, u, &stress);
    symmetry_supports(&mut problem, u);
    if held {
        let side = boundary(&problem, "x_max");
        problem.constrain(u, 0, side, 0.0);
    }
    let state = solve(&problem);
    (problem, u, stress, state)
}

#[test]
fn free_thermal_expansion_is_stress_free() {
    let (problem, u, stress, state) = heated_block(false);
    let strain = ALPHA * 100.0;
    let pairs = [0, 1, 2].map(|i| (u.value(i), strain * Expr::coordinate(i)));
    assert_small(difference(&problem, &state, &pairs), strain);
    let stresses: Vec<_> = stress
        .iter()
        .flatten()
        .map(|s| (s.clone(), c(0.0)))
        .collect();
    assert_small(difference(&problem, &state, &stresses), E * strain);
}

#[test]
fn constrained_thermal_expansion_causes_expected_stress() {
    let (problem, _, stress, state) = heated_block(true);
    let expected = E * ALPHA * 100.0;
    let pairs: Vec<_> = (0..3)
        .flat_map(|i| (0..3).map(move |j| (i, j)))
        .map(|(i, j)| {
            let exact = if (i, j) == (0, 0) { -expected } else { 0.0 };
            (stress[i][j].clone(), c(exact))
        })
        .collect();
    assert_small(difference(&problem, &state, &pairs), expected);
}

#[test]
fn missing_constraints_are_reported() {
    let mut problem = Problem::new(box_mesh([1.0; 3], [2; 3]));
    let t = problem.add_field("temperature", 1, Element::Linear);
    add_heat_conduction(&mut problem, Region::Volume, t, &c(1.0));
    // Heat is generated but cannot leave, so there is no stationary solution.
    add_heat_source(&mut problem, Region::Volume, t, &c(1.0));
    let mut state = problem.zero_state();
    assert!(problem.solve(&mut state, &SolveOptions::default()).is_err());
}
