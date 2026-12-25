//! Models of turbulence compared with solutions that were chosen beforehand.
//!
//! The sources that these need follow from the equations, which are written here once more: Spalart
//! and Allmaras with the correction for small vorticity, and Menter's model for the energy and the
//! frequency.

use weakform_fem::{DomainId, Element, Field, Problem, Region, SolveOptions, State};
use weakform_mesh::rectangle_mesh;
use weakform_physics::*;
use weakform_symbolic::{Expr, Symbol, sum};

const DOMAIN: DomainId = DomainId(0);
const REGION: Region = Region::Domain(DOMAIN);
const VISCOSITY: f64 = 0.002;
const DENSITY: f64 = 1.5;

#[derive(Clone, Copy, Debug)]
enum Method {
    Quadratic,
    Linear,
    Volumes,
}

fn slope(value: &Expr, axis: usize) -> Expr {
    value.derivative(Symbol::Coordinate(axis))
}

fn product(a: &Expr, b: &Expr) -> Expr {
    sum((0..2).map(|axis| slope(a, axis) * slope(b, axis)))
}

/// The divergence of a gradient times a diffusivity.
fn spreading(diffusivity: &Expr, value: &Expr) -> Expr {
    sum((0..2).map(|axis| slope(&(diffusivity * slope(value, axis)), axis)))
}

fn carried(velocity: &[Expr; 2], value: &Expr) -> Expr {
    sum((0..2).map(|axis| &velocity[axis] * slope(value, axis)))
}

fn tanh(value: &Expr) -> Expr {
    let square = (-2.0 * value).exp();
    (1.0 - &square) / (1.0 + square)
}

/// A solution: velocity, unknowns of the turbulence, and the sources for them.
struct Exact {
    velocity: [Expr; 2],
    pressure: Expr,
    distance: Expr,
    unknowns: Vec<Expr>,
    sources: Vec<Expr>,
    eddy: Expr,
}

fn exact(model: TurbulenceModel, strength: f64) -> Exact {
    let [x, y] = [0, 1].map(Expr::coordinate);
    let stream = strength * (0.5 * y.pow(2.0) + 0.05 * (2.0 * &x + 0.3).sin() * (1.5 * &y).cos());
    let velocity = [slope(&stream, 1), -slope(&stream, 0)];
    let nu = Expr::constant(VISCOSITY);
    if model == TurbulenceModel::Viscosity {
        // Stronger compared to the viscosity, and close to the wall.
        let distance = 0.4 + 0.4 * &y;
        let hat = 0.01 * (1.0 + 0.3 * (2.0 * &x + &y).sin());
        let ratio = &hat / &nu;
        let fv1 = ratio.pow(3.0) / (ratio.pow(3.0) + 7.1_f64.powi(3));
        let fv2 = 1.0 - &ratio / (1.0 + &ratio * &fv1);
        let vorticity = (slope(&velocity[1], 0) - slope(&velocity[0], 1)).abs();
        let layer = (0.41 * &distance).pow(2.0);
        let change = &hat / &layer * fv2;
        // Which of both applies is the same everywhere for the strengths used here.
        let at = |expr: &Expr, point: [f64; 2]| value_at(expr, point);
        let is_reduced = |point| at(&change, point) < -0.7 * at(&vorticity, point);
        let corners = [[0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [1.0, 1.0], [0.5, 0.5]];
        let strain = if is_reduced(corners[0]) {
            assert!(corners.into_iter().all(is_reduced));
            &vorticity
                + &vorticity * (0.49 * &vorticity + 0.9 * &change)
                    / ((0.9 - 1.4) * &vorticity - &change)
        } else {
            assert!(!corners.into_iter().any(is_reduced));
            &vorticity + &change
        };
        let r = (&hat / (&strain * &layer)).min(&10.0.into());
        let g = &r + 0.3 * (r.pow(6.0) - &r);
        let fw = &g * (65.0 / (g.pow(6.0) + 64.0)).pow(1.0 / 6.0);
        let decay = 0.1355 / 0.41_f64.powi(2) + 1.622 / (2.0 / 3.0);
        let source = carried(&velocity, &hat) - 0.1355 * strain * &hat
            + decay * fw * (&hat / &distance).pow(2.0)
            - 1.5 * (spreading(&(&nu + &hat), &hat) + 0.622 * product(&hat, &hat));
        return Exact {
            velocity,
            pressure: x.sin() * &y,
            distance,
            eddy: &hat * fv1,
            unknowns: vec![hat],
            sources: vec![source],
        };
    }
    let distance = 0.5 + &y;
    let k = 0.1 * (1.0 + 0.3 * (2.0 * &x + &y).sin());
    let omega = 5.0 * (1.0 + 0.2 * (&x - 2.0 * &y).cos());
    let pairs = (0..2).flat_map(|i| (0..2).map(move |j| (i, j)));
    let shear =
        pairs.map(|(i, j)| 0.5 * (slope(&velocity[i], j) + slope(&velocity[j], i)).pow(2.0));
    let shear = sum(shear).sqrt();
    let turbulent = k.sqrt() / (0.09 * &omega * &distance);
    let viscous = 500.0 * &nu / (distance.pow(2.0) * &omega);
    let cross = 2.0 * 0.856 / &omega * product(&k, &omega);
    let outer = 4.0 * 0.856 * &k / (cross.max(&1e-10.into()) * distance.pow(2.0));
    let f1 = tanh(&turbulent.max(&viscous).min(&outer).pow(4.0));
    let f2 = tanh(&(2.0 * &turbulent).max(&viscous).pow(2.0));
    let eddy = match model {
        TurbulenceModel::ShearStress => 0.31 * &k / (0.31 * &omega).max(&(&shear * f2)),
        _ => &k / &omega,
    };
    let mixed = |inner: f64, outer: f64| &f1 * inner + (1.0 - &f1) * outer;
    let production = (&eddy * shear.pow(2.0)).min(&(10.0 * 0.09 * &k * &omega));
    // The baseline model and the one with a limit for the stress differ in this constant.
    let spread = match model {
        TurbulenceModel::ShearStress => 0.85,
        _ => 0.5,
    };
    let energy = carried(&velocity, &k) - &production + 0.09 * &k * &omega
        - spreading(&(&nu + mixed(spread, 1.0) * &eddy), &k);
    // The growth next to walls follows from the other constants there.
    let inner = 0.075 / 0.09 - 0.5 * 0.41_f64.powi(2) / 0.3;
    let frequency = carried(&velocity, &omega) - mixed(inner, 0.44) * &production / &eddy
        + mixed(0.075, 0.0828) * omega.pow(2.0)
        - spreading(&(&nu + mixed(0.5, 0.856) * &eddy), &omega)
        - (1.0 - &f1) * 2.0 * 0.856 / &omega * product(&k, &omega);
    Exact {
        velocity,
        pressure: x.sin() * &y,
        eddy,
        unknowns: vec![k, (&omega * &distance).ln()],
        // The model divides the second equation by the frequency.
        sources: vec![energy, frequency / omega],
        distance,
    }
}

fn value_at(expr: &Expr, point: [f64; 2]) -> f64 {
    let problem = Problem::new(rectangle_mesh([0.0; 2], [1.0; 2], [1, 1]));
    let state = problem.zero_state();
    let value = problem.evaluate(&state, expr, [point[0], point[1], 0.0]);
    value.unwrap().unwrap()
}

fn error(problem: &Problem, state: &State, field: Field, exact: &[Expr]) -> f64 {
    let squares = sum((0..field.components()).map(|i| (field.value(i) - &exact[i]).pow(2.0)));
    let square = problem.integrate(state, Region::Volume, &squares, 6);
    square.unwrap().sqrt()
}

/// Errors of the velocity and of the unknowns of the turbulence.
fn errors(method: Method, model: TurbulenceModel, strength: f64, n: usize) -> Vec<f64> {
    let exact = exact(model, strength);
    let mut problem = Problem::new(rectangle_mesh([0.0; 2], [1.0; 2], [n, n]));
    let element = match method {
        Method::Quadratic => Element::Quadratic,
        _ => Element::Linear,
    };
    let u = problem.add_field("velocity", 2, element);
    let p = problem.add_field("pressure", 1, Element::Linear);
    let turbulence = Turbulence::add_fields(&mut problem, model);
    let (density, nu) = (Expr::constant(DENSITY), Expr::constant(VISCOSITY));
    let eddy = turbulence.eddy_viscosity(&problem, u, &nu);
    let total = &density * (&nu + eddy);
    let stress = |i: usize, j: usize| {
        let gradient = slope(&exact.velocity[i], j) + slope(&exact.velocity[j], i);
        DENSITY * (VISCOSITY + &exact.eddy) * gradient
    };
    let force = [0, 1].map(|i| {
        DENSITY * carried(&exact.velocity, &exact.velocity[i]) + slope(&exact.pressure, i)
            - sum((0..2).map(|j| slope(&stress(i, j), j)))
    });
    let mut volumes = None;
    let mut linear = None;
    match method {
        Method::Quadratic => {
            add_incompressible_flow(&mut problem, REGION, u, p, &density, &total);
            add_force(&mut problem, REGION, u, &force);
        }
        Method::Linear => {
            let place = (REGION, &[][..]);
            let flow = LinearFlow::add(&mut problem, place, u, p, &density, &total, false);
            flow.add_force(&mut problem, REGION, &force);
            linear = Some(flow);
        }
        Method::Volumes => {
            let place = (DOMAIN, &[][..]);
            let flow = VolumeFlow::add(&mut problem, place, u, p, &density, &total, false);

            flow.add_force(&mut problem, REGION, &force);
            volumes = Some(flow);
        }
    }
    let flow = (u, volumes.as_ref());
    let parts = turbulence.add_transport(&mut problem, REGION, flow, &density, &nu);
    for (field, source) in turbulence.unknowns().zip(&exact.sources) {
        let source = &density * source;
        add_source(&mut problem, REGION, field, &source);
        if linear.is_some() {
            let part = parts.iter().find(|part| part.field == field).unwrap();
            add_streamline_stabilization(
                &mut problem,
                REGION,
                (&[u.value(0), u.value(1)], &[]),
                field,
                (&density, &part.diffusivity),
                &(&part.excess - source),
                false,
            );
        }
    }
    for name in ["x_min", "x_max", "y_min", "y_max"] {
        let side = problem.mesh().boundary(name).unwrap();
        for (i, value) in exact.velocity.iter().enumerate() {
            problem.constrain(u, i, side, value.clone());
        }
        for (field, value) in turbulence.unknowns().zip(&exact.unknowns) {
            problem.constrain(field, 0, side, value.clone());
        }
    }
    problem.constrain_point(p, 0, [0.0; 3], 0.0);
    let mut state = problem.zero_state();
    let mut start = |field: Field, i: usize, value: &Expr| {
        problem.interpolate(&mut state, field, i, value).unwrap();
    };
    start(turbulence.distance, 0, &exact.distance);
    start(p, 0, &exact.pressure);
    for (i, value) in exact.velocity.iter().enumerate() {
        start(u, i, value);
    }
    for (field, value) in turbulence.unknowns().zip(&exact.unknowns) {
        start(field, 0, value);
    }
    problem.solve(&mut state, &SolveOptions::default()).unwrap();
    let mut errors = vec![error(&problem, &state, u, &exact.velocity) / strength];
    for (field, value) in turbulence.unknowns().zip(&exact.unknowns) {
        errors.push(error(&problem, &state, field, std::slice::from_ref(value)));
    }
    errors
}

fn check(model: TurbulenceModel, strengths: &[f64], coarse: [usize; 3]) {
    for &strength in strengths {
        let methods = [Method::Quadratic, Method::Linear, Method::Volumes];
        for (method, coarse) in methods.into_iter().zip(coarse) {
            let [before, after] = [coarse, 2 * coarse].map(|n| errors(method, model, strength, n));
            let orders: Vec<f64> = before
                .iter()
                .zip(&after)
                .map(|(a, b)| (a / b).log2())
                .collect();
            println!("{model:?} {strength} {method:?}: orders {orders:.2?}, errors {after:.7?}");
            assert!(orders.iter().all(|&order| order > 1.8), "{orders:?}");
        }
    }
}

#[test]
fn one_equation_converges() {
    check(TurbulenceModel::Viscosity, &[0.1, 3.0], [12, 24, 24]);
}

#[test]
fn energy_and_dissipation_converge() {
    check(TurbulenceModel::Dissipation, &[1.0, 10.0], [12, 24, 24]);
}

#[test]
fn limited_shear_stress_converges() {
    // The limits do not apply, or that of the stress does.
    check(TurbulenceModel::ShearStress, &[1.0, 4.0], [12, 24, 24]);
}

#[test]
fn limited_production_converges() {
    // Where both limits apply, the frequency varies faster and needs a finer mesh.
    check(TurbulenceModel::ShearStress, &[25.0], [24, 24, 48]);
}
