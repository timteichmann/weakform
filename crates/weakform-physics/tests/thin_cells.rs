//! Fast flow that starts suddenly around bodies with layers of very flat cells, and heat in foils.

use weakform_fem::{
    DomainId, Element, Field, LinearSolver, Problem, Region, SolveOptions, SolveReport,
};
use weakform_geometry::Solid;
use weakform_mesh::{BoundaryId, BoundaryLayers, MeshOptions, mesh_solid};
use weakform_physics::{
    LinearFlow, Turbulence, TurbulenceModel, TurbulentWall, VolumeFlow, add_heat_conduction,
    add_momentum_storage, add_streamline_stabilization,
};
use weakform_solids::{block, difference, sphere, together};
use weakform_symbolic::Expr;

const WIND: [f64; 3] = [0.95, 0.2, 0.24];

/// Finds the turbulent flow around a body of size 1 in a large box. The first layer has
/// a height of 0.0001. Returns the force on the body as well.
fn solve(body: &Solid, size: f64, viscosity: f64, has_volumes: bool) -> (SolveReport, [f64; 3]) {
    let air = block("air", [-3.0; 3], [5.0, 3.0, 3.0]).unwrap();
    let air = difference("air", &[&air, body]).unwrap();
    let mesh = mesh_solid(&air, &MeshOptions::with_size(size)).unwrap();
    let is_wall = |name: &&String| !name.starts_with("air");
    let names = mesh.boundary_names().iter().filter(is_wall);
    let walls: Vec<BoundaryId> = names.map(|name| mesh.boundary(name).unwrap()).collect();
    let layers = BoundaryLayers {
        boundaries: walls.clone(),
        domains: Vec::new(),
        heights: (0..4).map(|i| 1e-4 * 1.5_f64.powi(i)).collect(),
    };
    let mut problem = Problem::new(mesh.with_layers(&layers).unwrap());
    let velocity = problem.add_field("velocity", 3, Element::Linear);
    let pressure = problem.add_field("pressure", 1, Element::Linear);
    let turbulence = Turbulence::add_fields(&mut problem, TurbulenceModel::Viscosity);
    let (density, viscosity) = (Expr::constant(1.0), Expr::constant(viscosity));
    let total = &viscosity + turbulence.eddy_viscosity(&problem, velocity, &viscosity);
    let region = Region::Volume;
    let stores = if has_volumes {
        let domain = DomainId(0);
        let flow = VolumeFlow::add(
            &mut problem,
            (domain, &[]),
            velocity,
            pressure,
            &density,
            &total,
            false,
        );
        let carried = (velocity, Some(&flow));
        turbulence.add_transport(&mut problem, region, carried, &density, &viscosity);
        flow.stores()
    } else {
        LinearFlow::add(
            &mut problem,
            (region, &[]),
            velocity,
            pressure,
            &density,
            &total,
            false,
        );
        let carried = (velocity, None);
        let along: Vec<Expr> = (0..3).map(|i| velocity.value(i)).collect();
        for part in turbulence.add_transport(&mut problem, region, carried, &density, &viscosity) {
            let factors = (&density, &part.diffusivity);
            let (field, excess) = (part.field, &part.excess);
            add_streamline_stabilization(
                &mut problem,
                region,
                (&along, &[]),
                field,
                factors,
                excess,
                false,
            );
        }
        region
    };
    add_momentum_storage(&mut problem, stores, velocity, &density);
    turbulence.add_storage(&mut problem, (region, stores), &density, false);
    for &wall in &walls {
        let wall = TurbulentWall::at_rest(Region::Boundary(wall));
        let fields = (velocity, pressure);
        turbulence.add_wall(&mut problem, &wall, fields, &density, &viscosity);
    }
    for name in [
        "air_x_min",
        "air_y_min",
        "air_y_max",
        "air_z_min",
        "air_z_max",
    ] {
        let side = problem.mesh().boundary(name).unwrap();
        for (i, speed) in WIND.into_iter().enumerate() {
            problem.constrain(velocity, i, side, speed);
        }
        let fluid = (&density, &viscosity);
        let side = Region::Boundary(side);
        turbulence.add_inlet(
            &mut problem,
            side,
            &WIND.map(Expr::constant),
            fluid,
            &3.0.into(),
            &0.01.into(),
        );
    }

    let mut state = problem.zero_state();
    turbulence.set_distances(&problem, &mut state, &walls);
    let layer = turbulence
        .starting_layer(&problem, &walls, &viscosity, 1.0)
        .unwrap();
    let strength = layer.strength.unwrap() + 3.0 * &viscosity;
    let start = [layer.slowdown, strength];
    let start = problem.nodal_averages(&state, region, &start).unwrap();
    for (i, speed) in WIND.into_iter().enumerate() {
        problem.set_values(&mut state, velocity, i, |node, _| speed * start[0][node]);
    }
    problem.set_values(&mut state, turbulence.strength, 0, |node, _| start[1][node]);
    let options = SolveOptions {
        linear_solver: LinearSolver::Iterative,
        tolerance: 1e-6,
        ..SolveOptions::default()
    };
    let report = problem.solve_gradually(&mut state, &options).unwrap();
    let (friction, _) = turbulence.wall_friction(&problem, (velocity, &[]), &density, &viscosity);
    let force = |i: usize, pressure: Field| {
        let load = &friction[i] + pressure.value(0) * Expr::normal(i);
        let parts = walls.iter().map(|&wall| {
            let wall = Region::Boundary(wall);
            problem.integrate(&state, wall, &load, 2).unwrap()
        });
        parts.sum()
    };
    (report, std::array::from_fn(|i| force(i, pressure)))
}

fn check(name: &str, (report, force): (SolveReport, [f64; 3])) {
    println!("{name}: {report:?}, force {force:.3?}");
    // The difficulty of the linear systems does not depend on the flatness of the cells.
    let iterations = report.linear_iterations as f64 / report.newton_iterations as f64;
    assert!(iterations < 25.0, "{name}: {iterations} iterations");
    // The force has the direction of the wind.
    let along: f64 = force
        .iter()
        .zip(WIND)
        .map(|(force, wind)| force * wind)
        .sum();
    let size = force.iter().map(|force| force * force).sum::<f64>().sqrt();
    assert!(along > 0.9 * size, "{name}: {force:?}");
}

#[test]
fn elements_describe_fast_flow_around_a_ball() {
    let ball = sphere("ball", [0.0; 3], 0.5).unwrap();
    check("ball", solve(&ball, 0.8, 1e-5, false));
}

#[test]
fn elements_describe_fast_flow_around_a_block() {
    let cube = block("cube", [-0.5; 3], [0.5; 3]).unwrap();
    check("cube", solve(&cube, 1.5, 1e-6, false));
}

#[test]
fn volumes_describe_fast_flow_around_a_block() {
    let cube = block("cube", [-0.5; 3], [0.5; 3]).unwrap();
    check("cube", solve(&cube, 1.5, 1e-6, true));
}

#[test]
fn heat_spreads_in_a_foil_between_insulators() {
    let parts = [
        ("board", -0.2, 0.0),
        ("foil", 0.0, 0.01),
        ("cover", 0.01, 0.3),
    ];
    let parts =
        parts.map(|(name, low, high)| block(name, [0.0, 0.0, low], [1.0, 1.0, high]).unwrap());
    let stack = together(&parts.each_ref()).unwrap();
    let mesh = mesh_solid(&stack, &MeshOptions::with_size(0.15)).unwrap();
    let mut problem = Problem::new(mesh);
    let temperature = problem.add_field("temperature", 1, Element::Quadratic);
    for (name, conductivity) in [("board", 0.4), ("foil", 400.0), ("cover", 0.4)] {
        let region = Region::Domain(problem.mesh().domain(name).unwrap());
        add_heat_conduction(&mut problem, region, temperature, &conductivity.into());
    }
    let sides = ["board_z_min", "cover_x_max"].map(|name| problem.mesh().boundary(name).unwrap());
    for (side, value) in sides.into_iter().zip([1.0, 0.0]) {
        problem.constrain(temperature, 0, side, value);
    }
    let mut state = problem.zero_state();
    let options = SolveOptions {
        linear_solver: LinearSolver::Iterative,
        ..SolveOptions::default()
    };
    let report = problem.solve(&mut state, &options).unwrap();
    println!("{} unknowns, {report:?}", problem.dof_count());
    let iterations = report.linear_iterations as f64 / report.newton_iterations as f64;
    assert!(iterations < 50.0, "{iterations} iterations");
    let [first, second] = sides.map(|side| problem.reaction(&state, temperature, 0, side).unwrap());
    assert!(
        (first + second).abs() < 1e-6 * first.abs(),
        "{first} and {second}"
    );
}
