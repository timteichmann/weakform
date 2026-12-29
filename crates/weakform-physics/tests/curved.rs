//! Accuracy of solutions on round parts, whose cells have curved sides.

use std::f64::consts::PI;

use weakform_fem::{EigenOptions, Element, Field, Problem, Region, SolveOptions, State};
use weakform_geometry::Sketch;
use weakform_mesh::{Mesh, MeshOptions, mesh_sketch, mesh_solid};
use weakform_physics::*;
use weakform_step::read_step;
use weakform_symbolic::{Expr, sum};

/// A disc of radius 1 with an off-center disc of another domain inside.
fn disc(size: f64, curved: bool) -> Mesh {
    let mut sketch = Sketch::default();
    let rim = sketch.circle("rim", [0.0; 2], 1.0);
    let interface = sketch.circle("interface", [0.2, 0.1], 0.5);
    sketch.domain("outside", &[&[rim], &[interface]]);
    sketch.domain("inside", &[&[interface]]);
    let options = MeshOptions {
        max_angle: 2.0 * size,
        curved,
        ..MeshOptions::with_size(size)
    };
    mesh_sketch(&sketch, &options).unwrap()
}

/// A ball of radius 0.01.
fn ball(max_angle: f64, curved: bool) -> Mesh {
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../weakform-step/tests/data/ball.step"
    );
    let solid = read_step(&std::fs::read(path).unwrap()).unwrap();
    let options = MeshOptions {
        max_angle,
        curved,
        ..MeshOptions::with_size(0.01 * max_angle)
    };
    mesh_solid(&solid, &options).unwrap()
}

/// Errors of temperature and flux in a heated round body with a cold surface.
///
/// The temperature `1 - r^4` vanishes only at the exact surface.
fn heated_body(mesh: Mesh, center: [f64; 3], radius: f64) -> [f64; 2] {
    let dimension = mesh.dimension();
    let boundaries: Vec<String> = mesh.boundary_names().to_vec();
    let mut problem = Problem::new(mesh);
    let t = problem.add_field("temperature", 1, Element::Quadratic);
    let square = sum((0..dimension).map(|i| {
        let distance: Expr = (Expr::coordinate(i) - center[i]) / radius;
        distance.pow(2.0)
    }));
    let exact = 1.0 - square.pow(2.0);
    add_heat_conduction(&mut problem, Region::Volume, t, &(radius * radius).into());
    let source = 4.0 * (dimension as f64 + 2.0) * &square;
    add_heat_source(&mut problem, Region::Volume, t, &source);
    for name in boundaries.iter().filter(|name| *name != "interface") {
        let boundary = problem.mesh().boundary(name).unwrap();
        problem.constrain(t, 0, boundary, 0.0);
    }
    let mut state = problem.zero_state();
    problem.solve(&mut state, &SolveOptions::default()).unwrap();
    let slopes = sum((0..dimension).map(|i| {
        let slope = exact.derivative(weakform_symbolic::Symbol::Coordinate(i));
        (radius * (t.derivative(0, i) - slope)).pow(2.0)
    }));
    let volume = problem
        .integrate(&state, Region::Volume, &1.0.into(), 0)
        .unwrap();
    [(t.value(0) - &exact).pow(2.0), slopes].map(|square| {
        let integral = problem.integrate(&state, Region::Volume, &square, 6);
        (integral.unwrap() / volume).sqrt()
    })
}

fn order(coarse: f64, fine: f64) -> f64 {
    (coarse / fine).log2()
}

#[test]
fn round_bodies_reach_the_full_order() {
    let disc = |size, curved| heated_body(disc(size, curved), [0.0; 3], 1.0);
    let [coarse, fine] = [0.1, 0.05].map(|size| disc(size, true));
    let flat = [0.1, 0.05].map(|size| disc(size, false));
    println!("disc: curved {coarse:?} {fine:?}, flat {flat:?}");
    assert!(order(coarse[0], fine[0]) > 2.8 && order(coarse[1], fine[1]) > 1.85);
    // Straight sides limit the order to 2 and 1.5.
    assert!(order(flat[0][0], flat[1][0]) < 2.2);
    assert!(fine[0] < flat[1][0] / 20.0 && fine[1] < flat[1][1] / 5.0);

    let results = [(0.5, true), (0.25, true), (0.25, false)]
        .map(|(angle, curved)| heated_body(ball(angle, curved), [0.0; 3], 0.01));
    println!("ball: {results:?}");
    assert!(order(results[0][0], results[1][0]) > 2.6);
    assert!(order(results[0][1], results[1][1]) > 1.7);
    assert!(results[1][0] < results[2][0] / 10.0);
}

/// Sets a field to linear functions of the position.
fn linear_state(problem: &Problem, field: Field, slopes: &[[f64; 3]]) -> State {
    let mut state = problem.zero_state();
    for (component, slope) in slopes.iter().enumerate() {
        problem.set_values(&mut state, field, component, |_, position| {
            (0..3).map(|i| slope[i] * position[i]).sum::<f64>()
        });
    }
    state
}

#[test]
fn identities_hold_on_curved_cells() {
    for mesh in [disc(0.3, true), ball(0.5, true)] {
        assert!(mesh.is_curved());
        let dimension = mesh.dimension();
        let boundaries: Vec<_> = (0..mesh.boundary_names().len())
            .map(weakform_mesh::BoundaryId)
            .filter(|b| mesh.boundary_names()[b.0] != "interface")
            .collect();
        let extent = mesh
            .vertices()
            .iter()
            .flatten()
            .fold(0.0, |a: f64, &b| a.max(b));
        let mut problem = Problem::new(mesh);
        let u = problem.add_field("displacement", dimension, Element::Quadratic);
        // Turning a body does not stretch it.
        let turn = [[0.0, -0.3, 0.2], [0.3, 0.0, 0.1], [-0.2, -0.1, 0.0]];
        let state = linear_state(&problem, u, &turn[..dimension]);
        let integrate =
            |region, expr: &Expr, degree| problem.integrate(&state, region, expr, degree).unwrap();
        let mut stretch = Vec::new();
        for i in 0..dimension {
            for j in 0..dimension {
                stretch.push((u.derivative(i, j) + u.derivative(j, i)).pow(2.0));
            }
        }
        let volume = integrate(Region::Volume, &1.0.into(), 0);
        assert!(integrate(Region::Volume, &sum(stretch), 2) < 1e-24 * volume);
        // Neighbors see the same position and the same values.
        let jump = sum((0..dimension).map(|i| (u.value(i) - u.neighbor(i)).pow(2.0)));
        assert!(integrate(Region::InnerFacets, &jump, 4) < 1e-24 * volume);
        // The surface encloses the volume.
        let position = |i: usize| Expr::coordinate(i) / dimension as f64;
        let through = sum((0..dimension).map(|i| position(i) * Expr::normal(i)));
        let enclosed: f64 = boundaries
            .iter()
            .map(|&b| integrate(Region::Boundary(b), &through, 2))
            .sum();
        assert!(
            (enclosed / volume - 1.0).abs() < 1e-12,
            "{enclosed} {volume}"
        );
        // Results can be read inside, and on the exact surface but not beyond.
        let x = [0.31, -0.42, 0.0].map(|x| x * extent);
        let read = |x| problem.evaluate(&state, &u.value(1), x).unwrap();
        assert!((read(x).unwrap() - 0.3 * x[0]).abs() < 1e-14);
        let rim = [0.6 * extent, 0.8 * extent, 0.0];
        assert!((read(rim).unwrap() / (0.3 * rim[0]) - 1.0).abs() < 1e-3);
        assert!(read(rim.map(|x| 1.05 * x)).is_none());
        let exact = if dimension == 2 {
            PI
        } else {
            4.0 / 3.0 * PI * 1e-6
        };
        assert!((volume / exact - 1.0).abs() < 2e-3);
    }
}

#[test]
fn resonance_of_a_round_cavity() {
    // The lowest three modes have the same frequency, with k r = 2.743707.
    let radius = 0.01;
    let cases = [
        (Element::QuadraticEdge, 0.6, true),
        (Element::QuadraticEdge, 0.6, false),
        // Its error is that of the shape of the cells.
        (Element::CubicEdge, 0.45, true),
    ];
    let errors = cases.map(|(element, size, curved)| {
        let mut problem = Problem::new(ball(size, curved));
        let e = problem.add_field("electric_field", 3, element);
        add_magnetic_field(&mut problem, Region::Volume, e, &curl(e));
        add_mass(&mut problem, Region::Volume, e, &1.0.into());
        for name in problem.mesh().boundary_names().to_vec() {
            let side = problem.mesh().boundary(&name).unwrap();
            problem.constrain_tangential(e, side, &[0.0, 0.0, 0.0].map(Expr::constant));
        }
        let expected = (2.743_707_f64 / radius).powi(2);
        let options = EigenOptions {
            near: 0.9 * expected,
            ..EigenOptions::smallest(3)
        };
        let modes = problem
            .solve_eigen(&problem.zero_state(), &options)
            .unwrap();
        let errors = modes.iter().map(|mode| mode.eigenvalue / expected - 1.0);
        println!(
            "{} unknowns: {:?}",
            problem.dof_count(),
            errors.clone().collect::<Vec<_>>()
        );
        assert_eq!(modes.len(), 3);
        errors.map(f64::abs).fold(0.0, f64::max)
    });
    assert!(
        errors[0] < 4e-3 && errors[1] > 5.0 * errors[0] && errors[2] < 1e-3,
        "{errors:?}"
    );
}
