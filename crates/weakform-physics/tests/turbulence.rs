//! Mean turbulent flow compared with the universal profile next to walls.

use weakform_fem::{DomainId, Element, Problem, Region, SolveOptions};
use weakform_mesh::{Mesh, rectangle_mesh};
use weakform_physics::*;
use weakform_symbolic::Expr;

/// Any length is possible, since the flow repeats itself.
const LENGTH: f64 = 0.001;

/// Heights of the edges of `count` cells from 0 to 1 that grow by a factor.
fn graded(count: usize, first: f64) -> Vec<f64> {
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
    heights
}

/// Half of a channel with cells that grow from the wall to the middle.
fn channel(count: usize, first: f64) -> Mesh {
    let heights = graded(count, first);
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
    turbulence.add_transport(&mut problem, region, (velocity, None), &density, &nu);
    turbulence.add_storage(&mut problem, (region, region), &density, false);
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
    turbulence.add_wall(
        &mut problem,
        &TurbulentWall::at_rest(side),
        (velocity, pressure),
        &density,
        &nu,
    );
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

/// Coefficients of friction at some positions along a plate in a flow of the speed 1, and
/// the drag of the plate. It begins at 0 and ends at 1.
fn plate(
    has_volumes: bool,
    counts: [usize; 3],
    first: f64,
    viscosity: f64,
    positions: &[f64],
) -> (Vec<f64>, f64) {
    let [before, along, across] = counts;
    let heights = graded(across, first);
    let lengths = graded(along, 0.2 / along as f64);
    let mesh = rectangle_mesh([0.0; 2], [1.0; 2], [before + along, across]);
    let index = |x: f64, count: usize| (x * count as f64).round() as usize;
    let place = |[x, y, z]: [f64; 3]| {
        let i = index(x, before + along);
        let x = if i < before {
            -0.3 * (1.0 - i as f64 / before as f64).powf(1.5)
        } else {
            lengths[i - before]
        };
        [x, 0.5 * heights[index(y, across)], z]
    };
    let vertices: Vec<_> = mesh.vertices().iter().copied().map(place).collect();
    let cells = (0..mesh.cell_count()).map(|cell| {
        let vertices = mesh.cell_vertices(cell);
        [vertices[0], vertices[1], vertices[2]]
    });
    let names = ["wall", "ahead", "inlet", "outlet", "top"];
    let points = vertices.clone();
    let mesh = Mesh::new(
        vertices,
        cells.collect(),
        names.map(str::to_owned).to_vec(),
        move |facet| {
            let all = |test: &dyn Fn([f64; 3]) -> bool| facet.iter().all(|&v| test(points[v]));
            [
                all(&|p| p[1] == 0.0 && p[0] >= 0.0),
                all(&|p| p[1] == 0.0 && p[0] <= 0.0),
                all(&|p| p[0] == -0.3),
                all(&|p| p[0] > 0.999_999),
                all(&|p| p[1] > 0.499_999),
            ]
            .iter()
            .position(|&is_on| is_on)
        },
    );
    let mut problem = Problem::new(mesh);
    let velocity = problem.add_field("velocity", 2, Element::Linear);
    let pressure = problem.add_field("pressure", 1, Element::Linear);
    let turbulence = Turbulence::add_fields(&mut problem, TurbulenceModel::Viscosity);
    let (density, nu) = (Expr::constant(1.0), Expr::constant(viscosity));
    let region = Region::Volume;
    let total = &nu + turbulence.eddy_viscosity(&problem, velocity, &nu);
    let time = false;
    let stores = if has_volumes {
        let domain = DomainId(0);
        let flow = VolumeFlow::add(
            &mut problem,
            (domain, &[]),
            velocity,
            pressure,
            &density,
            &total,
            time,
        );
        let carried = (velocity, Some(&flow));
        turbulence.add_transport(&mut problem, region, carried, &density, &nu);
        flow.stores()
    } else {
        LinearFlow::add(
            &mut problem,
            (region, &[]),
            velocity,
            pressure,
            &density,
            &total,
            time,
        );
        let along = [velocity.value(0), velocity.value(1)];
        let flow = (velocity, None);
        for part in turbulence.add_transport(&mut problem, region, flow, &density, &nu) {
            let factors = (&density, &part.diffusivity);
            let (field, excess) = (part.field, &part.excess);
            add_streamline_stabilization(
                &mut problem,
                region,
                (&along, &[]),
                field,
                factors,
                excess,
                time,
            );
        }
        region
    };
    add_momentum_storage(&mut problem, stores, velocity, &density);
    turbulence.add_storage(&mut problem, (region, stores), &density, false);
    let [wall, ahead, inlet, _, top] = names.map(|name| problem.mesh().boundary(name).unwrap());
    let fields = (velocity, pressure);
    turbulence.add_wall(
        &mut problem,
        &TurbulentWall::at_rest(Region::Boundary(wall)),
        fields,
        &density,
        &nu,
    );
    problem.constrain(velocity, 1, ahead, 0.0);
    problem.constrain(velocity, 0, inlet, 1.0);
    problem.constrain(velocity, 1, inlet, 0.0);
    problem.constrain(velocity, 0, top, 1.0);
    let (ratio, fluctuation) = (Expr::constant(3.0), Expr::constant(0.01));
    let side = Region::Boundary(inlet);
    turbulence.add_inlet(
        &mut problem,
        side,
        &[1.0.into(), 0.0.into()],
        (&density, &nu),
        &ratio,
        &fluctuation,
    );
    let mut state = problem.zero_state();
    turbulence.set_distances(&problem, &mut state, &[wall]);
    let layer = turbulence.starting_layer(&problem, &[wall], &nu, 1.0);
    let layer = layer.unwrap();
    let values = [layer.slowdown, 3.0 * &nu + layer.strength.unwrap()];
    let values = problem.nodal_averages(&state, region, &values).unwrap();
    problem.set_values(&mut state, velocity, 0, |vertex, _| values[0][vertex]);
    let strength = turbulence.strength;
    problem.set_values(&mut state, strength, 0, |vertex, _| values[1][vertex]);
    let report = problem.solve_gradually(&mut state, &SolveOptions::default());
    println!("{} unknowns: {:?}", problem.dof_count(), report.unwrap());
    let (friction, _) = turbulence.wall_friction(&problem, (velocity, &[]), &density, &nu);
    // The mean over a short part of the plate.
    let mean = |place: f64, width: f64| {
        let window = (0.5 - (Expr::coordinate(0) - place).abs() / width).max(&0.0.into());
        let value = |expr: &Expr| {
            let side = Region::Boundary(wall);
            problem.integrate(&state, side, expr, 6).unwrap()
        };
        2.0 * value(&(&friction[0] * &window)) / value(&window)
    };
    let drag = problem.integrate(&state, Region::Boundary(wall), &friction[0], 4);
    let local = positions.iter().map(|&x| mean(x, 0.06).abs()).collect();
    (local, 2.0 * drag.unwrap().abs())
}

#[test]
fn friction_of_a_plate_matches_reference() {
    // Computed by others with the same model on fine meshes, at a Reynolds number of
    // 4.85 million for the position.
    let (position, expected) = (0.97, 0.002_71);
    for (has_volumes, first) in [
        (false, 1e-5),
        (false, 1e-4),
        (false, 1e-3),
        (true, 1e-5),
        (true, 1e-4),
        (true, 1e-3),
    ] {
        let positions = [0.5, position];
        let (friction, drag) = plate(has_volumes, [12, 40, 40], first, 2e-7, &positions);
        println!(
            "volumes {has_volumes}, first cell {first}: friction {friction:.5?}, drag {drag:.5}"
        );
        assert!((friction[1] / expected - 1.0).abs() < 0.05);
    }
}
