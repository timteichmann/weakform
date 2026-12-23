//! Verification against closed-form and manufactured solutions.

use weakform_fem::{Field, Order, Problem, Region, SolveOptions, State};
use weakform_mesh::{Mesh, box_mesh};
use weakform_physics::*;
use weakform_symbolic::{Expr, Part, Symbol, sum};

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
    Elasticity {
        youngs_modulus: c(E),
        poisson_ratio: c(NU),
        free_strain,
    }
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
    let t = problem.add_field("temperature", 1, Order::Linear);
    add_heat_conduction(&mut problem, t, &c(k));
    let (left, right) = (boundary(&problem, "x_min"), boundary(&problem, "x_max"));
    add_heat_flux(&mut problem, t, Region::Boundary(right), &c(q));
    add_convection(&mut problem, t, Region::Boundary(left), &c(h), &c(ambient));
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
    let u = problem.add_field("displacement", 3, Order::Quadratic);
    let stress = steel(c(0.0)).stress(u);
    add_elasticity(&mut problem, u, &stress);
    symmetry_supports(&mut problem, u);
    let right = boundary(&problem, "x_max");
    add_traction(
        &mut problem,
        u,
        Region::Boundary(right),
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
fn heated_block(held: bool) -> (Problem, Field, Stress, State) {
    let mut problem = Problem::new(box_mesh([1.0, 0.5, 0.5], [3, 2, 2]));
    let t = problem.add_field("temperature", 1, Order::Linear);
    let u = problem.add_field("displacement", 3, Order::Quadratic);
    add_heat_conduction(&mut problem, t, &c(50.0));
    for name in ["x_min", "x_max"] {
        let side = boundary(&problem, name);
        problem.constrain(t, 0, side, 393.0);
    }
    let stress = steel(thermal_strain(&c(ALPHA), &t.value(0), &c(293.0))).stress(u);
    add_elasticity(&mut problem, u, &stress);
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
    let t = problem.add_field("temperature", 1, Order::Linear);
    add_heat_conduction(&mut problem, t, &c(1.0));
    // Heat is generated but cannot leave, so there is no stationary solution.
    add_heat_source(&mut problem, t, &c(1.0));
    let mut state = problem.zero_state();
    assert!(problem.solve(&mut state, &SolveOptions::default()).is_err());
}

/// A cube mesh without the symmetry that could hide errors.
fn distorted_cube(n: usize) -> Mesh {
    let mut mesh = box_mesh([1.0; 3], [n; 3]);
    mesh.move_interior_vertices(|index, point| {
        std::array::from_fn(|axis| {
            let noise = ((index * 3 + axis) as f64 * 12.9898).sin();
            point[axis] + 0.12 / n as f64 * noise
        })
    });
    mesh
}

/// Errors of the manufactured thermal stress problem: value and gradient of each field.
fn manufactured_errors(n: usize, t_order: Order, u_order: Order) -> [f64; 4] {
    let mut problem = Problem::new(distorted_cube(n));
    let t = problem.add_field("temperature", 1, t_order);
    let u = problem.add_field("displacement", 3, u_order);
    let [x, y, z] = [0, 1, 2].map(Expr::coordinate);
    let exact_t = 1.0 + (1.3 * &x).sin() * (&y + 0.5 * &z).cos();
    let exact_u = [
        (&x + &y).sin() * &z,
        &x * (1.5 * &y).cos() + &z * &z,
        (0.7 * &x - &z).sin() * (1.0 + &y),
    ];

    // Everything is coupled: the conductivity depends on the temperature, the
    // stiffness and the thermal strain do, and deformation generates heat.
    let conductivity = 1.0 + 0.4 * t.value(0).pow(2.0);
    let material = Elasticity {
        youngs_modulus: 2.0 - 0.3 * t.value(0),
        poisson_ratio: c(0.3),
        free_strain: thermal_strain(&c(0.5), &t.value(0), &c(1.0)),
    };
    let stress = material.stress(u);
    let coupling = 0.3 * u.derivative(0, 0) * t.value(0);
    add_heat_conduction(&mut problem, t, &conductivity);
    add_heat_source(&mut problem, t, &coupling);
    add_elasticity(&mut problem, u, &stress);

    // Sources that make the chosen functions the solution.
    let exact = |field: usize, component: usize| match field {
        0 => &exact_t,
        _ => &exact_u[component],
    };
    let insert_exact = |expr: &Expr| {
        expr.substitute(&|symbol| {
            let Symbol::Field(slot) = symbol else {
                return None;
            };
            let function = exact(slot.field.0, slot.component);
            Some(match slot.part {
                Part::Value => function.clone(),
                Part::Derivative(axis) => function.derivative(Symbol::Coordinate(axis)),
            })
        })
    };
    let divergence = |flux: [Expr; 3]| {
        sum((0..3).map(|i| insert_exact(&flux[i]).derivative(Symbol::Coordinate(i))))
    };
    let heat_flux = [0, 1, 2].map(|i| &conductivity * t.derivative(0, i));
    let source = -divergence(heat_flux.clone()) - insert_exact(&coupling);
    add_heat_source(&mut problem, t, &source);
    let force = stress.clone().map(|row| -divergence(row));
    add_body_force(&mut problem, u, &force);

    // Prescribed fluxes on one side, prescribed values on the others.
    for name in ["x_min", "y_min", "y_max", "z_min", "z_max"] {
        let side = boundary(&problem, name);
        problem.constrain(t, 0, side, exact_t.clone());
        for (i, value) in exact_u.iter().enumerate() {
            problem.constrain(u, i, side, value.clone());
        }
    }
    let side = Region::Boundary(boundary(&problem, "x_max"));
    let through = |flux: &[Expr; 3]| sum((0..3).map(|i| insert_exact(&flux[i]) * Expr::normal(i)));
    add_heat_flux(&mut problem, t, side, &through(&heat_flux));
    add_traction(
        &mut problem,
        u,
        side,
        &[0, 1, 2].map(|i| through(&stress[i])),
    );

    let mut state = problem.zero_state();
    let report = problem.solve(&mut state, &SolveOptions::default()).unwrap();
    assert!(
        report.newton_iterations <= 7,
        "an exact Jacobian should converge quickly: {report:?}"
    );
    let value_error = |field: Field| {
        let pairs: Vec<_> = (0..field.components())
            .map(|i| (field.value(i), insert_exact(&field.value(i))))
            .collect();
        difference(&problem, &state, &pairs)
    };
    let gradient_error = |field: Field| {
        let pairs: Vec<_> = (0..field.components())
            .flat_map(|i| (0..3).map(move |j| field.derivative(i, j)))
            .map(|d| (d.clone(), insert_exact(&d)))
            .collect();
        difference(&problem, &state, &pairs)
    };
    [
        value_error(t),
        gradient_error(t),
        value_error(u),
        gradient_error(u),
    ]
}

fn assert_rates(t_order: Order, u_order: Order, divisions: [usize; 2], expected: [f64; 4]) {
    let [coarse, fine] = divisions.map(|n| manufactured_errors(n, t_order, u_order));
    let refinement = divisions[1] as f64 / divisions[0] as f64;
    let rates: [f64; 4] = std::array::from_fn(|i| (coarse[i] / fine[i]).ln() / refinement.ln());
    println!("errors {coarse:.6?} -> {fine:.6?}, rates {rates:.2?}");
    for (rate, expected) in rates.iter().zip(expected) {
        assert!(
            (rate - expected).abs() < 0.35,
            "rates {rates:.2?} instead of {expected}"
        );
    }
}

#[test]
fn linear_elements_converge_at_optimal_rate() {
    assert_rates(Order::Linear, Order::Linear, [5, 10], [2.0, 1.0, 2.0, 1.0]);
}

#[test]
fn quadratic_elements_converge_at_optimal_rate() {
    assert_rates(
        Order::Quadratic,
        Order::Quadratic,
        [3, 6],
        [3.0, 2.0, 3.0, 2.0],
    );
}
