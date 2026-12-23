//! Deformations that are not small.

use std::f64::consts::PI;

use weakform_fem::{EigenOptions, Element, Field, Problem, Region, SolveOptions, State};
use weakform_mesh::{BoundaryId, box_mesh, rectangle_mesh};
use weakform_physics::*;
use weakform_symbolic::Expr;

fn boundary(problem: &Problem, name: &str) -> BoundaryId {
    problem.mesh().boundary(name).unwrap()
}

fn add_rubber(problem: &mut Problem, u: Field, modulus: f64, poisson: f64) -> Deformation {
    let deformation = Deformation::new(problem, u);
    let stress = deformation.neo_hookean_stress(&modulus.into(), &poisson.into(), &1.0.into());
    add_elasticity(problem, Region::Volume, u, &stress);
    deformation
}

fn solve(problem: &Problem, state: &mut State) {
    problem.solve(state, &SolveOptions::default()).unwrap();
}

#[test]
fn stretched_rubber() {
    // A cube is pulled to twice its length while its sides are free.
    let (modulus, poisson, stretch) = (3.0, 0.4, 2.0_f64);
    let mut problem = Problem::new(box_mesh([1.0; 3], [2; 3]));
    let u = problem.add_field("displacement", 3, Element::Quadratic);
    add_rubber(&mut problem, u, modulus, poisson);
    for (axis, name) in ["x_min", "y_min", "z_min"].into_iter().enumerate() {
        let side = boundary(&problem, name);
        problem.constrain(u, axis, side, 0.0);
    }
    let end = boundary(&problem, "x_max");
    problem.constrain(u, 0, end, stretch - 1.0);
    let mut state = problem.zero_state();
    solve(&problem, &mut state);

    // The sides contract by the factor b for which their stress vanishes:
    // μ (b² - 1) + λ ln(a b²) = 0.
    let shear = modulus / (2.0 * (1.0 + poisson));
    let lame = modulus * poisson / ((1.0 + poisson) * (1.0 - 2.0 * poisson));
    let stress = |b: f64| shear * (b * b - 1.0) + lame * (stretch * b * b).ln();
    let (mut low, mut high) = (0.1, 1.0);
    for _ in 0..100 {
        let middle = (low + high) / 2.0;
        if stress(middle) > 0.0 {
            high = middle
        } else {
            low = middle
        }
    }
    let force = shear * (stretch - 1.0 / stretch) + lame * (stretch * low * low).ln() / stretch;
    let side = problem
        .evaluate(&state, &u.value(1), [0.5, 1.0, 0.5])
        .unwrap();
    assert!((side.unwrap() - (low - 1.0)).abs() < 1e-9);
    let reaction = problem.reaction(&state, u, 0, end).unwrap();
    assert!((reaction / force - 1.0).abs() < 1e-8, "{reaction} {force}");
}

#[test]
fn rotation_causes_no_stress() {
    // All of the boundary is turned by 60 degrees.
    let mut problem = Problem::new(rectangle_mesh([0.0; 2], [1.0; 2], [4, 4]));
    let u = problem.add_field("displacement", 2, Element::Quadratic);
    let deformation = Deformation::new(&mut problem, u);
    let stress = deformation.neo_hookean_stress(&2.0.into(), &0.3.into(), &1.0.into());
    add_elasticity(&mut problem, Region::Volume, u, &stress);
    let mut state = problem.zero_state();
    // In steps, because a single one would turn the elements inside out.
    let (x, y) = (Expr::coordinate(0), Expr::coordinate(1));
    for name in ["x_min", "x_max", "y_min", "y_max"] {
        let side = boundary(&problem, name);
        let (sin, cos) = (weakform_fem::time().sin(), weakform_fem::time().cos());
        problem.constrain(u, 0, side, &cos * &x - &sin * &y - &x);
        problem.constrain(u, 1, side, &sin * &x + &cos * &y - &y);
    }
    for step in 1..=6 {
        state.time = f64::from(step) * PI / 18.0;
        solve(&problem, &mut state);
    }
    let size = von_mises(&deformation.true_stress(&stress)).pow(2.0);
    let energy = problem.integrate(&state, Region::Volume, &size, 4).unwrap();
    assert!(energy < 1e-18, "{energy}");
}

#[test]
fn warm_body_expands_without_stress() {
    let mut problem = Problem::new(rectangle_mesh([1.0, 0.0], [2.0, 1.0], [3, 3]));
    let u = problem.add_field("displacement", 2, Element::Quadratic);
    let deformation = Deformation::new(&mut problem, u);
    let stress = deformation.neo_hookean_stress(&2.0.into(), &0.3.into(), &1.2.into());
    // The third direction is kept from expanding, so pressure builds up there only.
    add_elasticity(&mut problem, Region::Volume, u, &stress);
    for (axis, name) in ["x_min", "y_min"].into_iter().enumerate() {
        let side = boundary(&problem, name);
        problem.constrain(u, axis, side, 0.0);
    }
    let mut state = problem.zero_state();
    solve(&problem, &mut state);
    let actual = deformation.true_stress(&stress);
    let at = |expr: &Expr| {
        problem
            .evaluate(&state, expr, [1.5, 0.5, 0.0])
            .unwrap()
            .unwrap()
    };
    assert!(at(&actual[0][0]).abs() < 1e-9 && at(&actual[1][1]).abs() < 1e-9);
    assert!(at(&actual[2][2]) < -0.1);
}

#[test]
fn pressure_follows_the_surface() {
    // A pressure all around a body only changes its volume, however large it is.
    let (modulus, poisson, pressure) = (2.0, 0.3, 1.5);
    let mut problem = Problem::new(box_mesh([1.0; 3], [2; 3]));
    let u = problem.add_field("displacement", 3, Element::Quadratic);
    let deformation = add_rubber(&mut problem, u, modulus, poisson);
    for (axis, name) in ["x_min", "y_min", "z_min"].into_iter().enumerate() {
        let side = boundary(&problem, name);
        problem.constrain(u, axis, side, 0.0);
    }
    for name in ["x_max", "y_max", "z_max"] {
        let side = Region::Boundary(boundary(&problem, name));
        deformation.add_pressure(&mut problem, side, u, &pressure.into());
    }
    let mut state = problem.zero_state();
    solve(&problem, &mut state);
    let stretch = 1.0
        + problem
            .evaluate(&state, &u.value(0), [1.0, 0.5, 0.5])
            .unwrap()
            .unwrap();
    let shear = modulus / (2.0 * (1.0 + poisson));
    let lame = modulus * poisson / ((1.0 + poisson) * (1.0 - 2.0 * poisson));
    let volume = stretch.powi(3);
    let expected = (shear * (stretch * stretch - 1.0) + lame * volume.ln()) / volume;
    assert!((expected + pressure).abs() < 1e-9, "{expected}");
}

#[test]
fn compressed_column_buckles() {
    // The lowest natural frequency of a column falls with its load and vanishes
    // at the load at which it buckles, π² E I / (4 L²) if one end is free.
    let (length, height, modulus) = (1.0, 0.04, 1e6);
    let mut problem = Problem::new(rectangle_mesh([0.0; 2], [length, height], [30, 2]));
    let u = problem.add_field("displacement", 2, Element::Quadratic);
    add_rubber(&mut problem, u, modulus, 0.0);
    add_mass(&mut problem, Region::Volume, u, &1.0.into());
    let clamped = boundary(&problem, "x_min");
    for axis in 0..2 {
        problem.constrain(u, axis, clamped, 0.0);
    }
    let critical = PI * PI * modulus * height.powi(3) / 12.0 / (4.0 * length * length);
    let end = Region::Boundary(boundary(&problem, "x_max"));
    // The load per area is the time times the critical one.
    let load = -critical / height * weakform_fem::time();
    add_force(&mut problem, end, u, &[load, 0.0.into()]);
    let mut lowest = Vec::new();
    for load in [0.0, 0.5, 0.95] {
        let mut state = problem.zero_state();
        state.time = load;
        solve(&problem, &mut state);
        let modes = problem
            .solve_eigen(&state, &EigenOptions::smallest(1))
            .unwrap();
        lowest.push(modes[0].eigenvalue);
    }
    // The square of the frequency depends almost linearly on the load.
    let slope = (lowest[2] - lowest[1]) / 0.45;
    let zero = 0.95 - lowest[2] / slope;
    assert!((zero - 1.0).abs() < 0.01, "{zero} {lowest:?}");
}
