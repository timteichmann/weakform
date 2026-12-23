//! Mean turbulent flow compared with the universal profile next to walls.

use weakform_fem::{Element, Problem, Region, SolveOptions};
use weakform_mesh::{Mesh, rectangle_mesh};
use weakform_physics::*;
use weakform_symbolic::Expr;

/// Any length is possible, since the flow repeats itself.
const LENGTH: f64 = 0.001;

/// Half of a channel with heights of the cells that grow by a factor.
fn channel(count: usize, first: f64) -> Mesh {
    // The growth for which the cells fill the height.
    let total = |growth: f64| -> f64 { (0..count).map(|i| first * growth.powi(i as i32)).sum() };
    let (mut low, mut high) = (1.0, 10.0);
    for _ in 0..60 {
        let middle = (low + high) / 2.0;
        if total(middle) < 1.0 {
            low = middle;
        } else {
            high = middle;
        }
    }
    let mut heights = vec![0.0];
    for i in 0..count {
        heights.push(heights[i] + first * low.powi(i as i32));
    }
    let mesh = rectangle_mesh([0.0; 2], [LENGTH, count as f64], [1, count]);
    let move_up = |[x, y, z]: [f64; 3]| [x, heights[y.round() as usize], z];
    let vertices: Vec<_> = mesh.vertices().iter().copied().map(move_up).collect();
    let cells = (0..mesh.cell_count()).map(|cell| {
        let vertices = mesh.cell_vertices(cell);
        [vertices[0], vertices[1], vertices[2]]
    });
    let names = ["wall", "middle", "start", "end"]
        .map(str::to_owned)
        .to_vec();
    let points = vertices.clone();
    Mesh::new(vertices, cells.collect(), names, move |facet| {
        let height = |i: usize| points[facet[i]][1];
        let side = |i: usize| points[facet[i]][0];
        if height(0) == 0.0 && height(1) == 0.0 {
            Some(0)
        } else if height(0) == height(1) && height(0) > 0.999_999 {
            Some(1)
        } else if side(0) == side(1) {
            Some(if side(0) == 0.0 { 2 } else { 3 })
        } else {
            None
        }
    })
}

/// Velocities at some distances from the wall, all in units of the viscous layer.
fn profile(model: TurbulenceModel, reynolds: f64, mesh: Mesh, distances: &[f64]) -> Vec<f64> {
    let mut problem = Problem::new(mesh);
    let velocity = problem.add_field("velocity", 2, Element::Quadratic);
    let pressure = problem.add_field("pressure", 1, Element::Linear);
    let turbulence = Turbulence::add_fields(&mut problem, model);
    let density = Expr::constant(1.0);
    let nu = Expr::constant(1.0 / reynolds);
    let eddy = turbulence.eddy_viscosity(&problem, velocity, &nu);
    let region = Region::Volume;
    // The flow is the same along the channel, so that it transports no momentum.
    let transport = Expr::constant(0.0);
    add_incompressible_flow(
        &mut problem,
        region,
        velocity,
        pressure,
        &transport,
        &(&nu + eddy),
    );
    add_momentum_storage(&mut problem, region, velocity, &density);
    turbulence.add_transport(&mut problem, region, velocity, &density, &nu);
    turbulence.add_storage(&mut problem, region, &density);
    // With this force, the friction velocity is one.
    add_force(&mut problem, region, velocity, &[1.0.into(), 0.0.into()]);
    let id = |problem: &Problem, name: &str| problem.mesh().boundary(name).unwrap();
    let wall = id(&problem, "wall");
    let middle = id(&problem, "middle");
    problem.constrain(velocity, 1, middle, 0.0);
    let ends = ["start", "end"].map(|name| id(&problem, name));
    for field in [velocity, pressure]
        .into_iter()
        .chain(turbulence.unknowns())
    {
        assert!(problem.repeat(field, ends[0], ends[1]));
    }
    problem.constrain_point(pressure, 0, [0.0, 1.0, 0.0], 0.0);
    let side = Region::Boundary(wall);
    turbulence.add_wall(&mut problem, side, (velocity, pressure), &density, &nu);
    let mut state = problem.zero_state();
    turbulence.set_distances(&problem, &mut state, &[wall]);
    problem
        .interpolate(&mut state, velocity, 0, &15.0.into())
        .unwrap();
    let known = state.clone();
    for (field, value) in turbulence.initial_values(&nu, 0.05 * reynolds, 15.0) {
        let values = problem.nodal_average(&known, region, &value).unwrap();
        problem.set_values(&mut state, field, 0, |vertex, _| values[vertex]);
    }
    let report = problem.solve_gradually(&mut state, &SolveOptions::default());
    println!("{:?}", report.unwrap());
    let offset = turbulence.distance.value(0);
    let offset = problem
        .evaluate(&state, &offset, [LENGTH / 2.0, 0.0, 0.0])
        .unwrap()
        .unwrap();
    let at = |distance: &f64| {
        let position = [LENGTH / 2.0, distance / reynolds - offset, 0.0];
        problem
            .evaluate(&state, &velocity.value(0), position)
            .unwrap()
            .unwrap_or(f64::NAN)
    };
    distances.iter().map(at).collect()
}

#[test]
fn velocity_follows_the_law_of_the_wall() {
    let reynolds = 5000.0;
    let distances = [100.0, 300.0, 1000.0, 4900.0];
    std::thread::scope(|scope| {
        for (model, constant, tolerance) in [
            (TurbulenceModel::Viscosity, 5.033, 0.02),
            (TurbulenceModel::Dissipation, 5.0, 0.03),
            (TurbulenceModel::ShearStress, 5.0, 0.03),
        ] {
            scope.spawn(move || {
                let fine = profile(model, reynolds, channel(60, 0.5 / reynolds), &distances);
                println!("{model:?}: {fine:.3?}");
                // This follows from the equations of the model far from the viscous layer.
                let expected = f64::ln(100.0) / 0.41 + constant;
                assert!((fine[0] / expected - 1.0).abs() < 0.02);
                // Meshes that do not resolve the viscous layer rely on the known profile.
                let meshes = [(40, 3.0), (24, 20.0), (20, 60.0), (16, 200.0), (10, 499.0)];
                for (count, first) in meshes {
                    let mesh = channel(count, first / reynolds);
                    let coarse = profile(model, reynolds, mesh, &distances);
                    println!("{model:?}, first cell {first}: {coarse:.3?}");
                    for (i, (fine, coarse)) in fine.iter().zip(&coarse).enumerate() {
                        // The closest points can be outside of the coarsest meshes.
                        let is_outside = i <= 1 && coarse.is_nan();
                        assert!(is_outside || (coarse / fine - 1.0).abs() < tolerance);
                    }
                }
            });
        }
    });
}
