//! Incompressible flow compared with exact solutions and published benchmarks.

use std::f64::consts::PI;

use weakform_fem::{
    Element, Field, LinearSolver, Problem, Region, SolveOptions, State, TransientOptions, time,
};
use weakform_geometry::Sketch;
use weakform_mesh::{BoundaryId, Mesh, MeshOptions, box_mesh, mesh_sketch, rectangle_mesh};
use weakform_physics::*;
use weakform_symbolic::{Expr, Symbol, sum};

fn boundary(problem: &Problem, name: &str) -> BoundaryId {
    problem.mesh().boundary(name).unwrap()
}

fn add_fields(problem: &mut Problem) -> (Field, Field) {
    let dimension = problem.dimension();
    (
        problem.add_field("velocity", dimension, Element::Quadratic),
        problem.add_field("pressure", 1, Element::Linear),
    )
}

fn prescribe(problem: &mut Problem, field: Field, name: &str, values: &[Expr]) {
    let side = boundary(problem, name);
    for (i, value) in values.iter().enumerate() {
        problem.constrain(field, i, side, value.clone());
    }
}

fn difference(problem: &Problem, state: &State, field: Field, exact: &[Expr]) -> f64 {
    let squares = sum((0..field.components()).map(|i| (field.value(i) - &exact[i]).pow(2.0)));
    problem
        .integrate(state, Region::Volume, &squares, 8)
        .unwrap()
        .sqrt()
}

/// Errors of velocity and pressure behind a grid, and the number of steps to the solution.
fn kovasznay_flow(reynolds: f64, n: usize, options: &SolveOptions) -> ([f64; 2], usize) {
    let decay = reynolds / 2.0 - f64::sqrt(reynolds * reynolds / 4.0 + 4.0 * PI * PI);
    let mesh = rectangle_mesh([-0.5, 0.0], [0.5, 1.0], [n, n]);
    let mut problem = Problem::new(mesh);
    let (u, p) = add_fields(&mut problem);
    let viscosity = Expr::constant(1.0 / reynolds);
    add_incompressible_flow(&mut problem, Region::Volume, u, p, &1.0.into(), &viscosity);
    let [x, y] = [0, 1].map(Expr::coordinate);
    let growth = (decay * &x).exp();
    let exact = [
        1.0 - &growth * (2.0 * PI * &y).cos(),
        decay / (2.0 * PI) * &growth * (2.0 * PI * &y).sin(),
    ];
    let pressure = -0.5 * (2.0 * decay * &x).exp();
    for name in ["x_min", "x_max", "y_min", "y_max"] {
        prescribe(&mut problem, u, name, &exact);
    }
    let corner = [-0.5, 0.0, 0.0];
    problem.constrain_point(p, 0, corner, pressure.clone());
    let mut state = problem.zero_state();
    let report = problem.solve(&mut state, options).unwrap();
    let errors = [
        difference(&problem, &state, u, &exact),
        difference(&problem, &state, p, &[pressure]),
    ];
    (errors, report.newton_iterations)
}

/// The exact solution of Kovasznay.
#[test]
fn flow_behind_grid_converges() {
    let [coarse, fine] = [10, 20].map(|n| kovasznay_flow(40.0, n, &SolveOptions::default()).0);
    let rates = [0, 1].map(|i| (coarse[i] / fine[i]).log2());
    println!("rates {rates:?}, errors {fine:?}");
    assert!(rates[0] > 2.7 && rates[1] > 1.8, "{rates:?}");
}

/// Newton's method doubles the number of correct digits with each step, as long as nothing is
/// missing in the Jacobian and nothing else changes its steps.
#[test]
fn steps_double_the_correct_digits() {
    let options = SolveOptions {
        reuse: false,
        tolerance: 1e-11,
        ..SolveOptions::default()
    };
    let (_, steps) = kovasznay_flow(400.0, 10, &options);
    println!("{steps} steps");
    assert!(steps <= 7, "{steps}");
}

/// Error of the velocity in a flow without vortices through a cube, and the number of
/// iterations for each linear system.
fn saddle_flow(n: usize) -> (f64, f64) {
    let mut problem = Problem::new(box_mesh([1.0; 3], [n; 3]));
    let (u, p) = add_fields(&mut problem);
    add_incompressible_flow(
        &mut problem,
        Region::Volume,
        u,
        p,
        &1.0.into(),
        &0.05.into(),
    );
    let [x, y, z] = [0, 1, 2].map(Expr::coordinate);
    let exact = [&y * &z, &x * &z, &x * &y];
    for name in ["x_min", "x_max", "y_min", "y_max", "z_min", "z_max"] {
        prescribe(&mut problem, u, name, &exact);
    }
    problem.constrain_point(p, 0, [0.0; 3], Expr::constant(0.0));
    let mut state = problem.zero_state();
    let options = SolveOptions {
        linear_solver: LinearSolver::Iterative,
        ..SolveOptions::default()
    };
    let report = problem.solve(&mut state, &options).unwrap();
    let iterations = report.linear_iterations as f64 / report.newton_iterations as f64;
    (difference(&problem, &state, u, &exact), iterations)
}

#[test]
fn iterations_for_a_pressure_do_not_grow() {
    let results = [4, 8].map(saddle_flow);
    println!("errors and iterations {results:?}");
    let [(coarse, _), (fine, _)] = results;
    assert!((coarse / fine).log2() > 2.7, "{results:?}");
    assert!(results.iter().all(|result| result.1 < 25.0), "{results:?}");
}

#[test]
fn pipe_flow_has_exact_flow_rate() {
    let (radius, length, viscosity, drop) = (0.5, 2.0, 0.1, 3.0);
    let mesh = rectangle_mesh([0.0; 2], [radius, length], [4, 8]);
    let mut problem = Problem::axisymmetric(mesh);
    let (u, p) = add_fields(&mut problem);
    add_incompressible_flow(
        &mut problem,
        Region::Volume,
        u,
        p,
        &1.0.into(),
        &viscosity.into(),
    );
    // The mesh plane is (r, z): x_max is the wall and y_min the inlet.
    prescribe(&mut problem, u, "x_max", &[0.0.into(), 0.0.into()]);
    for name in ["x_min", "y_min", "y_max"] {
        prescribe(&mut problem, u, name, &[0.0.into()]);
    }
    let inlet = Region::Boundary(boundary(&problem, "y_min"));
    add_force(&mut problem, inlet, u, &[0.0.into(), drop.into()]);
    let mut state = problem.zero_state();
    problem.solve(&mut state, &SolveOptions::default()).unwrap();
    let outlet = Region::Boundary(boundary(&problem, "y_max"));
    let rate = problem.integrate(&state, outlet, &u.value(1), 4).unwrap();
    // Hagen-Poiseuille law.
    let exact = PI * radius.powi(4) * drop / (8.0 * viscosity * length);
    assert!((rate / exact - 1.0).abs() < 1e-8, "{rate} {exact}");
}

/// Laminar flow around a cylinder in a channel, a benchmark by Schäfer and Turek, with the precise
/// values in ref. Cach2025.
#[test]
fn drag_and_lift_of_cylinder_match_benchmark() {
    let (length, height, radius) = (2.2, 0.41, 0.05);
    let mut sketch = Sketch::default();
    let channel = sketch.polygon(
        &[[0.0, 0.0], [length, 0.0], [length, height], [0.0, height]],
        &["wall", "outlet", "wall", "inlet"],
    );
    let cylinder = sketch.circle("cylinder", [0.2, 0.2], radius);
    sketch.refine(cylinder, 0.003);
    sketch.domain("fluid", &[&channel, &[cylinder]]);
    let options = MeshOptions {
        growth: 0.15,
        ..MeshOptions::with_size(0.04)
    };
    let mut problem = Problem::new(mesh_sketch(&sketch, &options).unwrap());
    let (u, p) = add_fields(&mut problem);
    let viscosity = 1e-3;
    add_incompressible_flow(
        &mut problem,
        Region::Volume,
        u,
        p,
        &1.0.into(),
        &viscosity.into(),
    );
    let y = Expr::coordinate(1);
    let profile = 4.0 * 0.3 * &y * (height - &y) / (height * height);
    let zero = Expr::constant(0.0);
    prescribe(&mut problem, u, "inlet", &[profile, zero.clone()]);
    prescribe(&mut problem, u, "wall", &[zero.clone(), zero.clone()]);
    prescribe(&mut problem, u, "cylinder", &[zero.clone(), zero]);
    let mut state = problem.zero_state();
    let start = std::time::Instant::now();
    let report = problem.solve(&mut state, &SolveOptions::default()).unwrap();
    // The mean velocity is 0.2. The cylinder acts on the fluid with the opposite force.
    let scale = 2.0 / (0.2_f64.powi(2) * 2.0 * radius);
    let side = boundary(&problem, "cylinder");
    let [drag, lift] = [0, 1].map(|i| -scale * problem.reaction(&state, u, i, side).unwrap());
    println!(
        "drag {drag:.4} lift {lift:.5}, {} unknowns, {} iterations, {:.2?}",
        problem.dof_count(),
        report.newton_iterations,
        start.elapsed()
    );
    assert!((drag / 5.57953523384 - 1.0).abs() < 2e-3, "{drag}");
    assert!((lift / 0.010618948146 - 1.0).abs() < 2e-2, "{lift}");
}

/// Natural convection in a cavity heated from the side, values of ref. Gjesdal2003.
#[test]
fn natural_convection_matches_benchmark() {
    let prandtl = 0.71;
    for (rayleigh, nusselt) in [(1e4, 2.245), (1e5, 4.522), (1e6, 8.825)] {
        let mut problem = Problem::new(rectangle_mesh([0.0; 2], [1.0; 2], [24, 24]));
        let (u, p) = add_fields(&mut problem);
        let t = problem.add_field("temperature", 1, Element::Quadratic);
        let volume = Region::Volume;
        add_incompressible_flow(&mut problem, volume, u, p, &1.0.into(), &prandtl.into());
        add_heat_conduction(&mut problem, volume, t, &1.0.into());
        add_advection(
            &mut problem,
            volume,
            &[u.value(0), u.value(1)],
            t,
            &1.0.into(),
        );
        let buoyancy = rayleigh * prandtl * t.value(0);
        add_force(&mut problem, volume, u, &[0.0.into(), buoyancy]);
        for name in ["x_min", "x_max", "y_min", "y_max"] {
            prescribe(&mut problem, u, name, &[0.0.into(), 0.0.into()]);
        }
        prescribe(&mut problem, t, "x_min", &[1.0.into()]);
        prescribe(&mut problem, t, "x_max", &[0.0.into()]);
        problem.constrain_point(p, 0, [0.0; 3], 0.0);
        let mut state = problem.zero_state();
        let report = problem.solve(&mut state, &SolveOptions::default()).unwrap();
        let hot = boundary(&problem, "x_min");
        let flow = problem.reaction(&state, t, 0, hot).unwrap();
        println!(
            "Ra {rayleigh:e}: Nu {flow:.4}, {} iterations",
            report.newton_iterations
        );
        assert!((flow / nusselt - 1.0).abs() < 3e-3, "{flow} {nusselt}");
    }
}

/// Vortices that decay in time without changing their shape (Taylor and Green).
#[test]
fn decaying_vortices_match_exact_solution() {
    let viscosity = 0.05;
    let mut problem = Problem::new(rectangle_mesh([0.0; 2], [1.0; 2], [16, 16]));
    let (u, p) = add_fields(&mut problem);
    add_incompressible_flow(
        &mut problem,
        Region::Volume,
        u,
        p,
        &1.0.into(),
        &viscosity.into(),
    );
    add_momentum_storage(&mut problem, Region::Volume, u, &1.0.into());
    let [x, y] = [0, 1].map(|i| PI * Expr::coordinate(i));
    let decay = (-2.0 * PI * PI * viscosity * time()).exp();
    let exact = [-x.cos() * y.sin() * &decay, x.sin() * y.cos() * &decay];
    for name in ["x_min", "x_max", "y_min", "y_max"] {
        prescribe(&mut problem, u, name, &exact);
    }
    problem.constrain_point(p, 0, [0.0; 3], 0.0);
    let mut state = problem.zero_state();
    for (i, exact) in exact.iter().enumerate() {
        let initial = exact.substitute(&|s| (s == Symbol::Time).then(|| 0.0.into()));
        problem.interpolate(&mut state, u, i, &initial).unwrap();
    }
    let options = TransientOptions::fixed(0.5, 0.0125);
    problem
        .solve_transient(&mut state, &options, |_| {})
        .unwrap();
    let error = difference(&problem, &state, u, &exact);
    println!("vortex error {error:e}");
    assert!(error < 2e-4, "{error}");
}

/// Largest error of a temperature in front of a thin layer at the outlet.
fn error_before_layer(n: usize, is_stabilized: bool) -> f64 {
    let mut problem = Problem::new(rectangle_mesh([0.0; 2], [1.0, 1.0], [n, n]));
    let u = problem.add_field("velocity", 2, Element::Quadratic);
    let t = problem.add_field("temperature", 1, Element::Quadratic);
    let volume = Region::Volume;
    let direction = [1.0, 0.5];
    for (i, value) in direction.into_iter().enumerate() {
        problem.add_term(volume, u.value_slot(i), u.value(i) - value);
    }
    let [x, y] = [0, 1].map(Expr::coordinate);
    let exact = (3.0 * &x).sin() * (2.0 * &y).cos();
    let slope = |axis| exact.derivative(Symbol::Coordinate(axis));
    let source = direction[0] * slope(0) + direction[1] * slope(1);
    add_heat_conduction(&mut problem, volume, t, &1e-6.into());
    add_advection(
        &mut problem,
        volume,
        &[u.value(0), u.value(1)],
        t,
        &1.0.into(),
    );
    add_heat_source(&mut problem, volume, t, &source);
    if is_stabilized {
        let domain = problem.mesh().cell_domain(0);
        add_transport_stabilization(
            &mut problem,
            domain,
            &[u.value(0), u.value(1)],
            t,
            &1.0.into(),
        );
    }
    for name in ["x_min", "y_min"] {
        prescribe(&mut problem, t, name, std::slice::from_ref(&exact));
    }
    prescribe(&mut problem, t, "x_max", &[0.0.into()]);
    let mut state = problem.zero_state();
    for (i, value) in direction.into_iter().enumerate() {
        problem
            .interpolate(&mut state, u, i, &value.into())
            .unwrap();
    }
    problem.solve(&mut state, &SolveOptions::default()).unwrap();
    let positions =
        (0..7).flat_map(|i| (0..9).map(move |j| (0.1 * f64::from(i), 0.11 * f64::from(j))));
    positions
        .map(|(a, b)| {
            let position = [a + 0.013, b + 0.017, 0.0];
            let found = problem.evaluate(&state, &(t.value(0) - &exact), position);
            found.unwrap().unwrap().abs()
        })
        .fold(0.0, f64::max)
}

#[test]
fn stabilization_confines_thin_layers() {
    let without = error_before_layer(16, false);
    let [coarse, fine] = [16, 32].map(|n| error_before_layer(n, true));
    println!("{without:e} without, {coarse:e} and {fine:e} with");
    assert!(without > 0.1);
    assert!(coarse < 2e-3 && fine < coarse / 6.0);
}

/// Flow in a cavity with a moving lid at a Reynolds number of 5000 (ref. Erturk2005),
/// on a mesh that is too coarse without stabilization.
#[test]
fn fast_flow_in_cavity_matches_benchmark() {
    // Finer towards the walls.
    let n = 32;
    let square = rectangle_mesh([0.0; 2], [1.0; 2], [n, n]);
    let closer = |x: f64| 0.5 - 0.5 * (PI * x).cos();
    let vertices = square.vertices().iter();
    let points = vertices.map(|p| [closer(p[0]), closer(p[1]), 0.0]);
    let cells: Vec<[usize; 3]> = (0..square.cell_count())
        .map(|cell| square.cell_vertices(cell).try_into().unwrap())
        .collect();
    let names = square.boundary_names().to_vec();
    let mesh = Mesh::new(points.collect(), cells, names, |facet| {
        let is_at = |axis: usize, value: f64| {
            let mut ends = facet.iter().map(|&v| square.vertices()[v][axis]);
            ends.all(|x| x == value)
        };
        [(0, 0.0), (0, 1.0), (1, 0.0), (1, 1.0)]
            .iter()
            .position(|&(axis, value)| is_at(axis, value))
    });
    let mut problem = Problem::new(mesh);
    let (u, p) = add_fields(&mut problem);
    let speed = Expr::symbol(Symbol::Time);
    let volume = Region::Volume;
    let density = Expr::constant(1.0);
    // The Reynolds number grows with the time, which only serves as a parameter.
    add_incompressible_flow(&mut problem, volume, u, p, &density, &(1.0 / speed));
    let domain = problem.mesh().cell_domain(0);
    add_transport_stabilization(&mut problem, domain, &[u.value(0), u.value(1)], u, &density);
    for name in ["x_min", "x_max", "y_min", "y_max"] {
        let lid = if name == "y_max" { 1.0 } else { 0.0 };
        prescribe(&mut problem, u, name, &[lid.into(), 0.0.into()]);
    }
    problem.constrain_point(p, 0, [0.0; 3], 0.0);
    let mut state = problem.zero_state();
    for reynolds in [100.0, 400.0, 1000.0, 2000.0, 3500.0, 5000.0] {
        state.time = reynolds;
        problem.solve(&mut state, &SolveOptions::default()).unwrap();
    }
    for (y, expected) in [
        (0.06, -0.4272),
        (0.1, -0.4168),
        (0.2, -0.3100),
        (0.5, -0.0319),
        (0.9, 0.4155),
        (0.95, 0.4738),
        (0.98, 0.5159),
    ] {
        let found = problem.evaluate(&state, &u.value(0), [0.5, y, 0.0]);
        let found = found.unwrap().unwrap();
        println!("y {y}: {found:.5} {expected}");
        assert!((found - expected).abs() < 0.01);
    }
}
