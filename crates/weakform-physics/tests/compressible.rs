//! Compressible flow compared with exact solutions.

use std::f64::consts::PI;

use weakform_fem::{Element, Field, Problem, Region, SolveOptions, State, TransientOptions, time};
use weakform_mesh::{DomainId, Mesh, interval_mesh, rectangle_mesh};
use weakform_physics::*;
use weakform_symbolic::{Expr, Symbol, sum};

const AIR: Gas = Gas {
    main: PureGas {
        gas_constant: 1.0,
        heat: StoredHeat::Constant { ratio: 1.4 },
    },
    parts: Vec::new(),
    typical_density: 1.0,
    typical_speed: 1.0,
};

/// Where the gas is, with balances of control volumes for linear elements.
fn place(element: Element) -> GasRegions {
    match element {
        Element::Linear => GasRegions::volumes(&[DomainId(0)], None),
        _ => GasRegions::everywhere(),
    }
}

fn side(problem: &Problem, flow: Field, name: &str) -> Region {
    let boundary = problem.mesh().boundary(name).unwrap();
    place(problem.element(flow)).side(boundary, DomainId(0))
}

fn create(mesh: Mesh, element: Element) -> (Problem, Field) {
    let mut problem = Problem::new(mesh);
    let components = problem.dimension() + 2;
    let flow = problem.add_field("flow", components, element);
    add_compressible_flow(&mut problem, &place(element), flow, &AIR);
    (problem, flow)
}

fn initialize(problem: &Problem, flow: Field, values: &[Expr]) -> State {
    let mut state = problem.zero_state();
    for (i, value) in values.iter().enumerate() {
        problem.interpolate(&mut state, flow, i, value).unwrap();
    }
    state
}

/// Error of the density after a vortex has moved with the flow.
fn vortex_error(element: Element, n: usize) -> f64 {
    // An irregular mesh, so that errors of opposite cells do not cancel.
    let wave = |a: f64, b: f64| 0.4 * (PI * a / 5.0).sin() * (PI * b / 5.0).sin();
    let mesh = rectangle_mesh([0.0; 2], [10.0; 2], [n, n])
        .with_positions(|[x, y, _]| [x + wave(x, y), y - wave(x, y), 0.0]);
    let (mut problem, flow) = create(mesh, element);
    add_compressible_storage(&mut problem, &place(element), flow);
    let (strength, gamma) = (3.0, AIR.main.ratio(1.0));
    let x = Expr::coordinate(0) - 4.0 - time();
    let y = Expr::coordinate(1) - 5.0;
    let bell = (0.5 * (1.0 - x.pow(2.0) - y.pow(2.0))).exp();
    let swirl = strength / (2.0 * PI) * &bell;
    let velocity = [1.0 - &swirl * &y, &swirl * &x];
    let temperature = 1.0 - (gamma - 1.0) / (2.0 * gamma) * swirl.pow(2.0);
    let density = temperature.pow(1.0 / (gamma - 1.0));
    let exact = AIR.conserved(&density, &velocity, &(&density * &temperature), &[]);
    for name in ["x_min", "x_max", "y_min", "y_max"] {
        let side = side(&problem, flow, name);
        add_compressible_boundary(&mut problem, side, flow, &AIR, None, Some((&exact, &[])));
    }
    let initial: Vec<Expr> = exact
        .iter()
        .map(|e| e.substitute(&|s| (s == Symbol::Time).then(|| 0.0.into())))
        .collect();
    let mut state = initialize(&problem, flow, &initial);
    let options = TransientOptions::fixed(1.0, 0.8 / n as f64);
    problem
        .solve_transient(&mut state, &options, |_| {})
        .unwrap();
    let difference = (flow.value(0) - &exact[0]).pow(2.0);
    problem
        .integrate(&state, Region::Volume, &difference, 6)
        .unwrap()
        .sqrt()
}

#[test]
fn moving_vortex_converges_with_second_order() {
    for (element, n) in [(Element::DiscontinuousLinear, 16), (Element::Linear, 32)] {
        let [coarse, fine] = [n, 2 * n].map(|n| vortex_error(element, n));
        let rate = (coarse / fine).log2();
        println!("vortex {element:?} {coarse:e} {fine:e} rate {rate}");
        assert!(rate > 1.7, "{rate}");
    }
}

/// Mean error of the density in a shock tube with a known solution.
fn shock_tube_error(element: Element, n: usize) -> f64 {
    let (mut problem, flow) = create(interval_mesh(0.0, 1.0, n), element);
    add_compressible_storage(&mut problem, &place(element), flow);
    let step = |left: f64, right: f64| {
        // The sign function makes a jump at the middle, just after the vertex there.
        let x = Expr::coordinate(0) - 0.5 - 1e-9;
        0.5 * (left + right) + 0.5 * (right - left) * (&x / x.abs())
    };
    let initial = AIR.conserved(&step(1.0, 0.125), &[0.0.into()], &step(1.0, 0.1), &[]);
    for name in ["x_min", "x_max"] {
        let side = side(&problem, flow, name);
        add_compressible_boundary(&mut problem, side, flow, &AIR, None, None);
    }
    let mut state = initialize(&problem, flow, &initial);
    let options = TransientOptions::fixed(0.2, 0.2 / n as f64);
    problem
        .solve_transient(&mut state, &options, |_| {})
        .unwrap();
    // Regions from left to right: undisturbed, fan, contact, shock, undisturbed.
    let exact = |x: f64| {
        let s = (x - 0.5) / 0.2;
        let sound = 1.4_f64.sqrt();
        match s {
            _ if s < -sound => 1.0,
            _ if s < -0.070_27 => {
                let c = (2.0 / 2.4) * sound - 0.4 / 2.4 * s;
                (c / sound).powf(5.0)
            }
            _ if s < 0.927_45 => 0.426_32,
            _ if s < 1.752_16 => 0.265_57,
            _ => 0.125,
        }
    };
    let values = problem
        .nodal_average(&state, Region::Volume, &flow.value(0))
        .unwrap();
    let middle = |i: usize| match element {
        Element::Linear => (values[i] + values[i + 1]) / 2.0,
        _ => values[n + 1 + i],
    };
    let total: f64 = (0..n)
        .map(|i| (middle(i) - exact((i as f64 + 0.5) / n as f64)).abs())
        .sum();
    total / n as f64
}

#[test]
fn shock_tube_approaches_exact_solution() {
    let [coarse, fine] = [150, 600].map(|n| shock_tube_error(Element::Constant, n));
    println!("shock tube {coarse:e} {fine:e}");
    // First-order methods converge with about the square root at contacts.
    assert!(fine < 0.01 && fine < coarse / 2.0);
    let volumes = shock_tube_error(Element::Linear, 150);
    println!("shock tube with volumes {volumes:e}");
    assert!(volumes < 0.01);
}

/// Strong shocks that stand still collapse if a method is unstable.
#[test]
fn standing_shocks_stay_straight() {
    let mesh = rectangle_mesh([0.0; 2], [24.0, 16.0], [24, 16]);
    let (mut problem, flow) = create(mesh, Element::Linear);
    let everywhere = place(Element::Linear);
    add_compressible_storage(&mut problem, &everywhere, flow);
    // A shock at Mach 10.
    let state = |density: f64, speed: f64, pressure: f64| {
        AIR.conserved(
            &density.into(),
            &[speed.into(), 0.0.into()],
            &pressure.into(),
            &[],
        )
    };
    let (ahead, behind) = (state(1.4, 10.0, 1.0), state(8.0, 1.75, 116.5));
    let x = Expr::coordinate(0) - 8.5;
    let share = 0.5 + 0.5 * (&x / x.abs());
    let initial: Vec<Expr> = ahead
        .iter()
        .zip(&behind)
        .map(|(a, b)| a + (b - a) * &share)
        .collect();
    for name in ["y_min", "y_max"] {
        let side = side(&problem, flow, name);
        add_compressible_boundary(&mut problem, side, flow, &AIR, None, None);
    }
    for (name, state) in [("x_min", &ahead), ("x_max", &behind)] {
        let side = side(&problem, flow, name);
        add_compressible_boundary(&mut problem, side, flow, &AIR, None, Some((state, &[])));
    }
    let mut state = initialize(&problem, flow, &initial);
    let options = TransientOptions::fixed(30.0, 0.1);
    problem
        .solve_transient(&mut state, &options, |_| {})
        .unwrap();
    // The mass in each row of cells tells where the shock is.
    let y = Expr::coordinate(1);
    let positions: Vec<f64> = (0..16)
        .map(|row| {
            let distance = 0.5 - (&y - (row as f64 + 0.5)).abs();
            let is_in_row = 0.5 + 0.5 * (&distance / distance.abs());
            let mass = problem
                .integrate(&state, Region::Volume, &(is_in_row * flow.value(0)), 4)
                .unwrap();
            (8.0 * 24.0 - mass) / (8.0 - 1.4)
        })
        .collect();
    let first = positions.iter().copied().fold(f64::INFINITY, f64::min);
    let last = positions.iter().copied().fold(0.0, f64::max);
    println!("shock between {first} and {last}");
    assert!(last - first < 0.5, "half a cell");
    // Nothing runs ahead of it.
    let (_, _, pressure) = AIR.primitive(flow);
    let pressures = problem
        .nodal_average(&state, Region::Volume, &pressure)
        .unwrap();
    let lowest = pressures.into_iter().fold(f64::INFINITY, f64::min);
    println!("lowest pressure {lowest}");
    assert!((lowest - 1.0).abs() < 0.01);
}

/// Supersonic flow against a wedge, which causes an oblique shock.
#[test]
fn oblique_shock_has_exact_strength() {
    for element in [Element::Constant, Element::Linear] {
        check_oblique_shock(element);
    }
}

fn check_oblique_shock(element: Element) {
    let (mach, angle): (f64, f64) = (2.5, 15.0_f64.to_radians());
    // Rotating the flow instead of the wall keeps the domain rectangular.
    let (mut problem, flow) = create(rectangle_mesh([0.0; 2], [1.0, 0.8], [60, 48]), element);
    let speed = mach * AIR.main.ratio(1.0).sqrt();
    let velocity = [speed * angle.cos(), -speed * angle.sin()].map(Expr::constant);
    let stream = AIR.conserved(&1.0.into(), &velocity, &1.0.into(), &[]);
    for name in ["x_min", "y_max"] {
        let side = side(&problem, flow, name);
        add_compressible_boundary(&mut problem, side, flow, &AIR, None, Some((&stream, &[])));
    }
    let wall = side(&problem, flow, "y_min");
    add_compressible_boundary(&mut problem, wall, flow, &AIR, None, None);
    let outlet = side(&problem, flow, "x_max");
    let inner: Vec<Expr> = (0..4).map(|i| flow.value(i)).collect();
    add_compressible_boundary(&mut problem, outlet, flow, &AIR, None, Some((&inner, &[])));
    let mut state = initialize(&problem, flow, &stream);
    let options = SolveOptions::default();
    let report = match element {
        Element::Linear => {
            add_compressible_storage(&mut problem, &place(element), flow);
            problem
                .solve_gradually(&mut state, &options, &mut |_, _| {})
                .unwrap()
        }
        _ => problem.solve(&mut state, &options).unwrap(),
    };
    // Pressure on the wall away from the tip, where the shock has formed.
    let (_, _, pressure) = AIR.primitive(flow);
    let average = problem
        .integrate(&state, wall, &(pressure * Expr::coordinate(0)), 2)
        .unwrap()
        * 2.0;
    // Pressure ratio from the relation of shock angle, Mach number and deflection.
    let beta = {
        let (mut low, mut high) = ((1.0 / mach).asin(), 1.1);
        for _ in 0..60 {
            let b: f64 = 0.5 * (low + high);
            let m2 = (mach * b.sin()).powi(2);
            let deflection =
                2.0 / b.tan() * (m2 - 1.0) / (mach * mach * (1.4 + (2.0 * b).cos()) + 2.0);
            if deflection < angle.tan() {
                low = b;
            } else {
                high = b;
            }
        }
        low
    };
    let exact = 1.0 + 2.8 / 2.4 * ((mach * beta.sin()).powi(2) - 1.0);
    println!(
        "shock {average} {exact}, {} iterations",
        report.newton_iterations
    );
    assert!((average / exact - 1.0).abs() < 0.01);
}

/// Gas between a resting and a fast moving plate heats up by friction.
#[test]
fn friction_heats_gas_between_plates() {
    for element in [Element::DiscontinuousLinear, Element::Linear] {
        check_friction(element);
    }
}

fn check_friction(element: Element) {
    let (speed, viscosity, conductivity) = (0.8, 0.1, 0.5);
    let (mut problem, flow) = create(rectangle_mesh([0.0; 2], [0.5, 1.0], [4, 8]), element);
    let material = (&viscosity.into(), &conductivity.into());
    add_viscous_flow(
        &mut problem,
        &place(element),
        flow,
        &AIR,
        material.0,
        material.1,
    );
    let y = Expr::coordinate(1);
    let temperature = 1.0 + viscosity * speed * speed / (2.0 * conductivity) * &y * (1.0 - &y);
    let velocity = [speed * &y, 0.0.into()];
    let exact = AIR.conserved(&(1.0 / &temperature), &velocity, &1.0.into(), &[]);
    for (name, u) in [("y_min", 0.0), ("y_max", speed)] {
        let side = side(&problem, flow, name);
        let velocity = [u.into(), 0.0.into()];
        add_no_slip_wall(
            &mut problem,
            side,
            flow,
            &AIR,
            material,
            &velocity,
            Some(&1.0.into()),
        );
    }
    // The state is uniform along the plates; stress and heat work at the ends.
    for name in ["x_min", "x_max"] {
        let side = side(&problem, flow, name);
        add_compressible_boundary(&mut problem, side, flow, &AIR, None, Some((&exact, &[])));
        let shear = viscosity * speed * Expr::normal(0);
        problem.add_term(side, flow.value_slot(2), -&shear);
    }
    let start = AIR.conserved(&1.0.into(), &velocity, &1.0.into(), &[]);
    let mut state = initialize(&problem, flow, &start);
    let report = problem.solve(&mut state, &SolveOptions::default()).unwrap();
    let error = (AIR.temperature(flow) - &temperature).pow(2.0);
    let error = problem
        .integrate(&state, Region::Volume, &error, 6)
        .unwrap();
    let rise = (&temperature - 1.0).pow(2.0);
    let rise = problem.integrate(&state, Region::Volume, &rise, 6).unwrap();
    let relative = (error / rise).sqrt();
    println!(
        "friction {element:?} {relative}, {} iterations",
        report.newton_iterations
    );
    assert!(relative < 0.05, "{relative}");
}

#[test]
fn resting_gas_stays_at_rest() {
    let mesh = rectangle_mesh([0.0; 2], [1.0; 2], [4, 4]);
    for element in [
        Element::Constant,
        Element::DiscontinuousLinear,
        Element::Linear,
    ] {
        let mut problem = Problem::axisymmetric(mesh.clone());
        let flow = problem.add_field("flow", 4, element);
        add_compressible_flow(&mut problem, &place(element), flow, &AIR);
        add_compressible_storage(&mut problem, &place(element), flow);
        for name in ["x_min", "x_max", "y_min", "y_max"] {
            let side = side(&problem, flow, name);
            add_compressible_boundary(&mut problem, side, flow, &AIR, None, None);
        }
        let rest = AIR.conserved(&1.0.into(), &[0.0.into(), 0.0.into()], &1.0.into(), &[]);
        let mut state = initialize(&problem, flow, &rest);
        let options = TransientOptions::fixed(1.0, 0.1);
        problem
            .solve_transient(&mut state, &options, |_| {})
            .unwrap();
        let motion = sum([1, 2].map(|i| flow.value(i).pow(2.0)));
        let motion = problem
            .integrate(&state, Region::Volume, &motion, 4)
            .unwrap();
        assert!(motion.sqrt() < 1e-7, "{motion:e}");
    }
}

/// The largest error of the momentum and energy for a radial flow with friction
/// that is kept up by sources.
fn radial_flow_error(element: Element, n: usize) -> f64 {
    let viscosity = 0.5;
    let mesh = rectangle_mesh([0.0; 2], [1.0, 0.5], [n, n / 2]);
    let mut problem = Problem::axisymmetric(mesh);
    let flow = problem.add_field("flow", 4, element);
    let everywhere = place(element);
    add_compressible_flow(&mut problem, &everywhere, flow, &AIR);
    let material = (&viscosity.into(), &0.3.into());
    add_viscous_flow(
        &mut problem,
        &everywhere,
        flow,
        &AIR,
        material.0,
        material.1,
    );
    // The velocity r² with a uniform density and pressure.
    let r = Expr::coordinate(0);
    let exact = AIR.conserved(&1.0.into(), &[r.pow(2.0), 0.0.into()], &1.0.into(), &[]);
    let sources = [
        3.0 * &r,
        5.0 * r.pow(3.0) - 4.0 * viscosity,
        0.0.into(),
        3.5 * 3.0 * &r + 3.5 * r.pow(5.0) - 8.0 * viscosity * r.pow(2.0),
    ];
    for (i, source) in sources.iter().enumerate() {
        problem.add_term(Region::Volume, flow.value_slot(i), -source);
    }
    for name in ["x_min", "x_max", "y_min", "y_max"] {
        let side = side(&problem, flow, name);
        add_compressible_boundary(&mut problem, side, flow, &AIR, None, Some((&exact, &[])));
        // The stress is 2 μ r along the radius and the opposite along the axis.
        let stress = 2.0 * viscosity * &r;
        let radial = &stress * Expr::normal(0);
        problem.add_term(side, flow.value_slot(1), -&radial);
        problem.add_term(side, flow.value_slot(2), stress * Expr::normal(1));
        problem.add_term(side, flow.value_slot(3), -(radial * r.pow(2.0)));
    }
    let mut state = initialize(&problem, flow, &exact);
    problem.solve(&mut state, &SolveOptions::default()).unwrap();
    let error = sum((0..4).map(|i| (flow.value(i) - &exact[i]).pow(2.0)));
    let error = problem
        .integrate(&state, Region::Volume, &error, 6)
        .unwrap();
    error.sqrt()
}

#[test]
fn axisymmetric_friction_converges_with_second_order() {
    for element in [Element::DiscontinuousLinear, Element::Linear] {
        let [coarse, fine] = [6, 12].map(|n| radial_flow_error(element, n));
        let rate = (coarse / fine).log2();
        println!("radial {element:?} {coarse:e} {fine:e} rate {rate}");
        assert!(rate > 1.6 && fine < 0.02, "{rate}");
    }
}
