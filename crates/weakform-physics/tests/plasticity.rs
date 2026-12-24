//! Plastic deformation compared with exact solutions.

use weakform_fem::{Element, Field, Problem, Region, State, TransientOptions, time};
use weakform_mesh::{Mesh, box_mesh, interval_mesh, rectangle_mesh};
use weakform_physics::*;
use weakform_symbolic::Expr;

struct Body {
    problem: Problem,
    displacement: Field,
    plasticity: Plasticity,
    stress: Tensor,
}

fn body(mut problem: Problem, material: Elasticity, limit: impl Fn(Expr) -> Expr) -> Body {
    let count = problem.dimension();
    let displacement = problem.add_field("displacement", count, Element::Quadratic);
    let plasticity = Plasticity::add_fields(&mut problem, displacement, true);
    let plastic = plasticity.strain_tensor(&problem);
    let stress = stress_without(
        &problem,
        &material,
        &small_strain(&problem, displacement),
        &[plastic],
    );
    add_elasticity(&mut problem, Region::Volume, displacement, &stress);
    let limit = limit(plasticity.accumulated.value(0));
    plasticity.add_flow_rule(
        &mut problem,
        Region::Volume,
        &material.shear_modulus(),
        &stress,
        Some(&limit),
        None,
    );
    Body {
        problem,
        displacement,
        plasticity,
        stress,
    }
}

fn evaluate(body: &Body, state: &State, expression: &Expr, position: [f64; 3]) -> f64 {
    let value = body.problem.evaluate(state, expression, position);
    value.unwrap().unwrap()
}

/// Stretches a bar, unloads it and stretches it the other way.
fn load_cycle(mesh: Mesh, out_of_plane: OutOfPlane) {
    let (modulus, limit, hardening) = (1000.0, 2.0, 100.0);
    let dimension = mesh.dimension();
    let material = Elasticity::new(modulus, 0.3).with_out_of_plane(out_of_plane);
    let mut body = body(Problem::new(mesh), material, |strain| {
        limit + hardening * strain
    });
    let id = |name: &str| body.problem.mesh().boundary(name).unwrap();
    let ends = ["x_min", "x_max", "y_min", "z_min"].map(|name| {
        let exists = body.problem.mesh().boundary(name).is_some();
        exists.then(|| id(name))
    });
    // The strain rises to 1 %, falls to -1 % and returns to zero.
    let t = time();
    let peak = 0.01;
    let strain = peak * t.min(&(2.0 - &t)).max(&(&t - 4.0));
    let u = body.displacement;
    body.problem.constrain(u, 0, ends[0].unwrap(), 0.0);
    body.problem.constrain(u, 0, ends[1].unwrap(), strain);
    for axis in 1..dimension {
        body.problem
            .constrain(u, axis, ends[axis + 1].unwrap(), 0.0);
    }
    let mut state = body.problem.zero_state();
    let position = [0.4, 0.3, 0.2];
    let position = std::array::from_fn(|i| if i < dimension { position[i] } else { 0.0 });

    // The same in one dimension with small steps.
    let (mut plastic, mut accumulated) = (0.0_f64, 0.0_f64);
    let mut exact = |from: f64, to: f64| {
        let mut stress = 0.0;
        for step in 0..=20_000 {
            let strain = from + (to - from) * f64::from(step) / 20_000.0;
            let trial = modulus * (strain - plastic);
            let excess = trial.abs() - limit - hardening * accumulated;
            if excess > 0.0 {
                let flow = excess / (modulus + hardening);
                plastic += flow * trial.signum();
                accumulated += flow;
            }
            stress = modulus * (strain - plastic);
        }
        (stress, accumulated)
    };
    for (end, from, to) in [(1.0, 0.0, peak), (3.0, peak, -peak), (4.0, -peak, 0.0)] {
        // The rate changes suddenly at the end of each part.
        let options = TransientOptions::fixed(end, 0.1);
        let report = body.problem.solve_transient(&mut state, &options, |_| ());
        let report = report.unwrap();
        let (stress, accumulated) = exact(from, to);
        let found = evaluate(&body, &state, &body.stress[0][0], position);
        let sum = evaluate(
            &body,
            &state,
            &body.plasticity.accumulated.value(0),
            position,
        );
        println!("{end}: {found} {stress}, {sum} {accumulated}, {report:?}");
        assert!((found - stress).abs() < 2e-2 * limit, "{found} {stress}");
        assert!((sum - accumulated).abs() < 1e-2 * accumulated);
    }
}

#[test]
fn bar_hardens_in_a_load_cycle() {
    load_cycle(interval_mesh(0.0, 1.0, 2), OutOfPlane::Stress);
    load_cycle(
        rectangle_mesh([0.0; 2], [1.0; 2], [2, 2]),
        OutOfPlane::Stress,
    );
    load_cycle(box_mesh([1.0; 3], [1, 1, 1]), OutOfPlane::Strain);
}

/// A thick tube under internal pressure yields from the inside (Hill).
#[test]
fn tube_yields_from_the_inside() {
    let (inner, outer, limit) = (1.0, 2.0, 1.0);
    let mesh = rectangle_mesh([inner, 0.0], [outer, 0.1], [20, 2]);
    let material = Elasticity::new(1000.0, 0.3);
    let mut body = body(Problem::axisymmetric(mesh), material, |_| limit.into());
    let id = |problem: &Problem, name: &str| problem.mesh().boundary(name).unwrap();
    for name in ["y_min", "y_max"] {
        let side = id(&body.problem, name);
        body.problem.constrain(body.displacement, 1, side, 0.0);
    }
    // The pressure for which the plastic zone reaches this radius.
    let front: f64 = 1.5;
    let shear = limit / 3.0_f64.sqrt();
    let pressure = shear * (2.0 * (front / inner).ln() + 1.0 - (front / outer).powi(2));
    let wall = Region::Boundary(id(&body.problem, "x_min"));
    let force = [pressure * time(), 0.0.into()];
    add_force(&mut body.problem, wall, body.displacement, &force);
    let mut state = body.problem.zero_state();
    let options = TransientOptions::fixed(1.0, 0.05);
    let report = body.problem.solve_transient(&mut state, &options, |_| ());
    println!("{:?}", report.unwrap());
    for radius in [1.03, 1.2, 1.4, 1.6, 1.8] {
        // Radial stress inside and outside of the plastic zone.
        let exact = if radius < front {
            -pressure + 2.0 * shear * f64::ln(radius / inner)
        } else {
            shear * (front / outer).powi(2) * (1.0 - (outer / radius).powi(2))
        };
        let found = evaluate(&body, &state, &body.stress[0][0], [radius, 0.03, 0.0]);
        let strain = body.plasticity.accumulated.value(0);
        let strain = evaluate(&body, &state, &strain, [radius, 0.03, 0.0]);
        println!("{radius}: {found:.4} {exact:.4}, plastic strain {strain:.2e}");
        assert!((found - exact).abs() < 2e-3, "{radius}: {found} {exact}");
        assert_eq!(strain > 1e-7, radius < front);
    }
}
