//! Verification on meshes of imported parts.

use weakform_fem::{Order, Problem, Region, SolveOptions};
use weakform_mesh::{Mesh, MeshOptions, mesh_solid};
use weakform_physics::*;
use weakform_step::read_step;
use weakform_symbolic::{Expr, sum};

const PIPE: &str = include_str!("../../weakform-step/tests/data/pipe.step");
const BRACKET: &str = include_str!("../../weakform-step/tests/data/bracket.step");

fn mesh(text: &str, size: f64) -> Mesh {
    let solid = read_step(text.as_bytes()).unwrap();
    mesh_solid(&solid, &MeshOptions::with_size(size)).unwrap()
}

/// Relative errors of temperature and heat flow through a pipe wall.
fn pipe_errors(size: f64) -> [f64; 2] {
    let (k, inner, outer) = (15.0, 400.0, 300.0);
    let mut problem = Problem::new(mesh(PIPE, size));
    let t = problem.add_field("temperature", 1, Order::Quadratic);
    add_heat_conduction(&mut problem, t, &k.into());
    let outside = problem.mesh().boundary("face_1").unwrap();
    let inside = problem.mesh().boundary("face_2").unwrap();
    problem.constrain(t, 0, outside, outer);
    problem.constrain(t, 0, inside, inner);
    let mut state = problem.zero_state();
    problem.solve(&mut state, &SolveOptions::default()).unwrap();

    let [x, y] = [0, 1].map(Expr::coordinate);
    let radius = (x.pow(2.0) + y.pow(2.0)).sqrt();
    let ratio = 2.0_f64.ln();
    let exact = outer + (inner - outer) / ratio * (0.02 / radius).ln();
    let integrate =
        |region, integrand: &Expr| problem.integrate(&state, region, integrand, 6).unwrap();
    let error = integrate(Region::Volume, &(t.value(0) - exact).pow(2.0));
    let volume = integrate(Region::Volume, &1.0.into());
    // The dissipation is a more accurate measure of the flow than boundary fluxes.
    let gradient = sum((0..3).map(|i| t.derivative(0, i).pow(2.0)));
    let flow = integrate(Region::Volume, &(k * gradient)) / (inner - outer);
    let exact_flow = std::f64::consts::TAU * k * 0.015 * (inner - outer) / ratio;
    [
        (error / volume).sqrt() / (inner - outer),
        (flow / exact_flow - 1.0).abs(),
    ]
}

#[test]
fn heat_flow_through_pipe_converges() {
    let [coarse, fine] = [0.004, 0.002].map(pipe_errors);
    println!("{coarse:?} {fine:?}");
    for i in 0..2 {
        // Curved faces are approximated by flat ones, so the order is two.
        assert!(
            fine[i] < coarse[i] / 2.5 && fine[i] < 0.01,
            "{coarse:?} {fine:?}"
        );
    }
}

/// A displacement with constant strain must be reproduced exactly on any mesh.
#[test]
fn bracket_passes_patch_test() {
    let mut problem = Problem::new(mesh(BRACKET, 0.015));
    let u = problem.add_field("displacement", 3, Order::Quadratic);
    let stress = Elasticity {
        youngs_modulus: 2e11.into(),
        poisson_ratio: 0.3.into(),
        free_strain: 0.0.into(),
    }
    .stress(u);
    add_elasticity(&mut problem, u, &stress);
    let [x, y, z] = [0, 1, 2].map(Expr::coordinate);
    let exact = [
        1e-3 * &x + 2e-4 * &y,
        -3e-4 * &y + 5e-4 * &z,
        4e-4 * &x + 7e-4 * &z,
    ];
    for name in problem.mesh().boundary_names().to_vec() {
        let side = problem.mesh().boundary(&name).unwrap();
        for (i, value) in exact.iter().enumerate() {
            problem.constrain(u, i, side, value.clone());
        }
    }
    let mut state = problem.zero_state();
    problem.solve(&mut state, &SolveOptions::default()).unwrap();
    let squared = sum((0..3).map(|i| (u.value(i) - &exact[i]).pow(2.0)));
    let error = problem
        .integrate(&state, Region::Volume, &squared, 4)
        .unwrap();
    let volume = problem
        .integrate(&state, Region::Volume, &1.0.into(), 1)
        .unwrap();
    // Displacements are about 1e-3 times the position of roughly one meter.
    assert!((error / volume).sqrt() < 1e-11, "{error:e}");
}
