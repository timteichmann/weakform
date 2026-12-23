//! Incompressible flow compared with exact solutions and published benchmarks.

use std::f64::consts::PI;

use weakform_fem::{Element, Field, Problem, Region, SolveOptions, State, TransientOptions, time};
use weakform_geometry::Sketch;
use weakform_mesh::{BoundaryId, MeshOptions, mesh_sketch, rectangle_mesh};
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

/// Errors of velocity and pressure behind a grid at a Reynolds number of 40.
fn kovasznay_errors(n: usize) -> [f64; 2] {
    let reynolds = 40.0;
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
    problem.solve(&mut state, &SolveOptions::default()).unwrap();
    [
        difference(&problem, &state, u, &exact),
        difference(&problem, &state, p, &[pressure]),
    ]
}

#[test]
fn flow_behind_grid_converges() {
    let [coarse, fine] = [10, 20].map(kovasznay_errors);
    let rates = [0, 1].map(|i| (coarse[i] / fine[i]).log2());
    println!("rates {rates:?}, errors {fine:?}");
    assert!(rates[0] > 2.7 && rates[1] > 1.8, "{rates:?}");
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

/// Laminar flow around a cylinder in a channel, a benchmark by Schäfer and Turek.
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

/// Natural convection in a cavity heated from the side (de Vahl Davis).
#[test]
fn natural_convection_matches_benchmark() {
    let prandtl = 0.71;
    for (rayleigh, nusselt) in [(1e3, 1.118), (1e4, 2.245), (1e5, 4.522)] {
        let mut problem = Problem::new(rectangle_mesh([0.0; 2], [1.0; 2], [24, 24]));
        let (u, p) = add_fields(&mut problem);
        let t = problem.add_field("temperature", 1, Element::Quadratic);
        let volume = Region::Volume;
        add_incompressible_flow(&mut problem, volume, u, p, &1.0.into(), &prandtl.into());
        add_heat_conduction(&mut problem, volume, t, &1.0.into());
        add_advection(&mut problem, volume, u, t, &1.0.into());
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
