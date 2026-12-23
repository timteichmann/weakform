//! Flow with linear elements compared with exact solutions and published benchmarks.

use std::f64::consts::PI;

use weakform_fem::{Element, Field, Problem, Region, SolveOptions, State};
use weakform_geometry::Sketch;
use weakform_mesh::{MeshOptions, mesh_sketch, rectangle_mesh};
use weakform_physics::*;
use weakform_symbolic::{Expr, sum};

fn add_fields(problem: &mut Problem) -> (Field, Field) {
    let dimension = problem.dimension();
    (
        problem.add_field("velocity", dimension, Element::Linear),
        problem.add_field("pressure", 1, Element::Linear),
    )
}

fn prescribe(problem: &mut Problem, field: Field, name: &str, values: &[Expr]) {
    let side = problem.mesh().boundary(name).unwrap();
    for (i, value) in values.iter().enumerate() {
        problem.constrain(field, i, side, value.clone());
    }
}

fn difference(problem: &Problem, state: &State, field: Field, exact: &[Expr]) -> f64 {
    let squares = sum((0..field.components()).map(|i| (field.value(i) - &exact[i]).pow(2.0)));
    problem
        .integrate(state, Region::Volume, &squares, 6)
        .unwrap()
        .sqrt()
}

const SIDES: [&str; 4] = ["x_min", "x_max", "y_min", "y_max"];

/// Errors of velocity and pressure behind a grid at a Reynolds number of 40.
///
/// The cells are `aspect` times longer than high.
fn kovasznay_errors(n: usize, aspect: usize) -> [f64; 2] {
    let reynolds = 40.0;
    let decay = reynolds / 2.0 - f64::sqrt(reynolds * reynolds / 4.0 + 4.0 * PI * PI);
    let mesh = rectangle_mesh([-0.5, 0.0], [0.5, 1.0], [n, n * aspect]);
    let mut problem = Problem::new(mesh);
    let (u, p) = add_fields(&mut problem);
    let viscosity = Expr::constant(1.0 / reynolds);
    LinearFlow::add(
        &mut problem,
        Region::Volume,
        u,
        p,
        &1.0.into(),
        &viscosity,
        false,
    );
    let [x, y] = [0, 1].map(Expr::coordinate);
    let growth = (decay * &x).exp();
    let exact = [
        1.0 - &growth * (2.0 * PI * &y).cos(),
        decay / (2.0 * PI) * &growth * (2.0 * PI * &y).sin(),
    ];
    let pressure = -0.5 * (2.0 * decay * &x).exp();
    for name in SIDES {
        prescribe(&mut problem, u, name, &exact);
    }
    problem.constrain_point(p, 0, [-0.5, 0.0, 0.0], pressure.clone());
    let mut state = problem.zero_state();
    problem.solve(&mut state, &SolveOptions::default()).unwrap();
    // The pressure at a single point is less accurate than elsewhere.
    let offset = problem.integrate(&state, Region::Volume, &(p.value(0) - &pressure), 6);
    [
        difference(&problem, &state, u, &exact),
        difference(&problem, &state, p, &[pressure + offset.unwrap()]),
    ]
}

#[test]
fn flow_behind_grid_converges() {
    for aspect in [1, 8] {
        let [coarse, fine] = [20, 40].map(|n| kovasznay_errors(n, aspect));
        let rates = [0, 1].map(|i| (coarse[i] / fine[i]).log2());
        println!("rates {rates:?}, errors {fine:?}");
        assert!(rates[0] > 1.8 && rates[1] > 1.3, "{rates:?}");
    }
}

#[test]
fn fluid_at_rest_stays_at_rest() {
    let mut problem = Problem::new(rectangle_mesh([0.0; 2], [1.0; 2], [5, 5]));
    let (u, p) = add_fields(&mut problem);
    let flow = LinearFlow::add(
        &mut problem,
        Region::Volume,
        u,
        p,
        &2.0.into(),
        &0.1.into(),
        false,
    );
    flow.add_force(&mut problem, Region::Volume, &[0.0.into(), (-20.0).into()]);
    for name in SIDES {
        prescribe(&mut problem, u, name, &[0.0.into(), 0.0.into()]);
    }
    problem.constrain_point(p, 0, [0.0, 1.0, 0.0], 0.0);
    let mut state = problem.zero_state();
    problem.solve(&mut state, &SolveOptions::default()).unwrap();
    let weight = 20.0 * (1.0 - Expr::coordinate(1));
    let errors = [
        difference(&problem, &state, u, &[0.0.into(), 0.0.into()]),
        difference(&problem, &state, p, &[weight]),
    ];
    assert!(errors.iter().all(|&error| error < 1e-9), "{errors:?}");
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
    sketch.refine(cylinder, 0.0015);
    sketch.domain("fluid", &[&channel, &[cylinder]]);
    let options = MeshOptions {
        growth: 0.08,
        ..MeshOptions::with_size(0.02)
    };
    let mut problem = Problem::new(mesh_sketch(&sketch, &options).unwrap());
    let (u, p) = add_fields(&mut problem);
    LinearFlow::add(
        &mut problem,
        Region::Volume,
        u,
        p,
        &1.0.into(),
        &1e-3.into(),
        false,
    );
    let y = Expr::coordinate(1);
    let profile = 4.0 * 0.3 * &y * (height - &y) / (height * height);
    let zero = Expr::constant(0.0);
    prescribe(&mut problem, u, "inlet", &[profile, zero.clone()]);
    prescribe(&mut problem, u, "wall", &[zero.clone(), zero.clone()]);
    prescribe(&mut problem, u, "cylinder", &[zero.clone(), zero]);
    let mut state = problem.zero_state();
    let report = problem.solve(&mut state, &SolveOptions::default()).unwrap();
    // The mean velocity is 0.2. The cylinder acts on the fluid with the opposite force.
    let scale = 2.0 / (0.2_f64.powi(2) * 2.0 * radius);
    let side = problem.mesh().boundary("cylinder").unwrap();
    let [drag, lift] = [0, 1].map(|i| -scale * problem.reaction(&state, u, i, side).unwrap());
    println!(
        "drag {drag:.4} lift {lift:.5}, {} unknowns, {} iterations",
        problem.dof_count(),
        report.newton_iterations,
    );
    assert!((drag / 5.57953523384 - 1.0).abs() < 1e-2, "{drag}");
    assert!((lift / 0.010618948146 - 1.0).abs() < 0.1, "{lift}");
}

/// Natural convection in a cavity heated from the side (de Vahl Davis).
#[test]
fn natural_convection_matches_benchmark() {
    let prandtl = 0.71;
    for (rayleigh, nusselt) in [(1e3, 1.118), (1e5, 4.522)] {
        let mut problem = Problem::new(rectangle_mesh([0.0; 2], [1.0; 2], [48, 48]));
        let (u, p) = add_fields(&mut problem);
        let t = problem.add_field("temperature", 1, Element::Linear);
        let volume = Region::Volume;
        let one = Expr::constant(1.0);
        let flow = LinearFlow::add(&mut problem, volume, u, p, &one, &prandtl.into(), false);
        add_heat_conduction(&mut problem, volume, t, &one);
        let along = [u.value(0), u.value(1)];
        add_advection(&mut problem, volume, &along, t, &one);
        let excess = material_rate(&problem, u, t, 0);
        add_streamline_stabilization(
            &mut problem,
            volume,
            &along,
            t,
            (&one, &one),
            &excess,
            false,
        );
        let buoyancy = rayleigh * prandtl * t.value(0);
        flow.add_force(&mut problem, volume, &[0.0.into(), buoyancy]);
        for name in SIDES {
            prescribe(&mut problem, u, name, &[0.0.into(), 0.0.into()]);
        }
        prescribe(&mut problem, t, "x_min", &[1.0.into()]);
        prescribe(&mut problem, t, "x_max", &[0.0.into()]);
        problem.constrain_point(p, 0, [0.0; 3], 0.0);
        let mut state = problem.zero_state();
        let report = problem.solve(&mut state, &SolveOptions::default()).unwrap();
        let hot = problem.mesh().boundary("x_min").unwrap();
        let heat = problem.reaction(&state, t, 0, hot).unwrap();
        println!(
            "Ra {rayleigh:e}: Nu {heat:.4}, {} iterations",
            report.newton_iterations
        );
        assert!((heat / nusselt - 1.0).abs() < 1e-2, "{heat} {nusselt}");
    }
}
