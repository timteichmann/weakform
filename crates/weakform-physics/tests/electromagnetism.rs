//! Electric and magnetic problems with known solutions.

use std::f64::consts::PI;

use weakform_fem::{
    Amplitude, Element, Field, LinearSolver, Problem, Region, SolveOptions, State,
    TransientOptions, time,
};
use weakform_geometry::Sketch;
use weakform_mesh::{Mesh, MeshOptions, box_mesh, interval_mesh, mesh_sketch, rectangle_mesh};
use weakform_physics::*;
use weakform_symbolic::{Expr, Symbol, sum};

fn boundary(problem: &Problem, name: &str) -> weakform_mesh::BoundaryId {
    problem.mesh().boundary(name).unwrap()
}

fn domain(problem: &Problem, name: &str) -> Region {
    Region::Domain(problem.mesh().domain(name).unwrap())
}

fn solve(problem: &Problem) -> State {
    let mut state = problem.zero_state();
    problem.solve(&mut state, &SolveOptions::default()).unwrap();
    state
}

fn norm(problem: &Problem, state: &State, components: &[Expr]) -> f64 {
    let squares = sum(components.iter().map(|c| c.pow(2.0)));
    problem
        .integrate(state, Region::Volume, &squares, 6)
        .unwrap()
        .sqrt()
}

/// A coaxial cable with two layers of insulation, as a planar cross section.
#[test]
fn capacitance_of_coaxial_cable() {
    let (a, b, c) = (1e-3_f64, 2e-3_f64, 4e-3_f64);
    let (inner, outer) = (4.0 * VACUUM_PERMITTIVITY, 2.0 * VACUUM_PERMITTIVITY);
    let mut sketch = Sketch::default();
    let [wire, middle, shield] =
        [("wire", a), ("middle", b), ("shield", c)].map(|(n, r)| sketch.circle(n, [0.0; 2], r));
    sketch.domain("inner", &[&[middle], &[wire]]);
    sketch.domain("outer", &[&[shield], &[middle]]);
    let options = MeshOptions {
        max_angle: 0.06,
        ..MeshOptions::with_size(3e-4)
    };
    let mut problem = Problem::new(mesh_sketch(&sketch, &options).unwrap());
    let v = problem.add_field("potential", 1, Element::Quadratic);
    for (name, permittivity) in [("inner", inner), ("outer", outer)] {
        let region = domain(&problem, name);
        add_electrostatics(&mut problem, region, v, &permittivity.into());
    }
    let (wire, shield) = (boundary(&problem, "wire"), boundary(&problem, "shield"));
    problem.constrain(v, 0, wire, 1.0);
    problem.constrain(v, 0, shield, 0.0);
    let state = solve(&problem);
    // Twice the energy at a voltage of one volt is the capacitance.
    let field = sum(electric_field(&problem, v).iter().map(|e| e.pow(2.0)));
    let capacitance: f64 = [("inner", inner), ("outer", outer)]
        .iter()
        .map(|(name, permittivity)| {
            let region = domain(&problem, name);
            permittivity * problem.integrate(&state, region, &field, 4).unwrap()
        })
        .sum();
    let exact = 2.0 * PI / ((b / a).ln() / inner + (c / b).ln() / outer);
    assert!(
        (capacitance / exact - 1.0).abs() < 1e-3,
        "{capacitance:e} {exact:e}"
    );
}

/// A bar heated by a current that depends on its own temperature.
#[test]
fn joule_heating_is_coupled_both_ways() {
    let (length, voltage, ambient) = (0.1, 0.2, 300.0);
    // Wiedemann-Franz law: k = L σ T.
    let lorenz = 2.44e-8;
    let conductivity = |t: &Expr| 5.8e7 * 300.0 / t;
    for mesh in [
        interval_mesh(0.0, length, 40),
        rectangle_mesh([0.0; 2], [length, 0.01], [40, 3]),
    ] {
        let mut problem = Problem::new(mesh);
        problem.set_coefficient_degree(3);
        let v = problem.add_field("potential", 1, Element::Quadratic);
        let t = problem.add_field("temperature", 1, Element::Quadratic);
        let sigma = conductivity(&t.value(0));
        add_electric_currents(&mut problem, Region::Volume, v, &sigma);
        let heat = joule_heating(&problem, v, &sigma);
        let k = lorenz * &sigma * t.value(0);
        add_heat_conduction(&mut problem, Region::Volume, t, &k);
        add_heat_source(&mut problem, Region::Volume, t, &heat);
        for (name, value) in [("x_min", 0.0), ("x_max", voltage)] {
            let side = boundary(&problem, name);
            problem.constrain(v, 0, side, value);
            problem.constrain(t, 0, side, ambient);
        }
        let mut state = problem.zero_state();
        problem
            .interpolate(&mut state, t, 0, &ambient.into())
            .unwrap();
        problem.solve(&mut state, &SolveOptions::default()).unwrap();
        let hottest = problem
            .nodal_average(&state, Region::Volume, &t.value(0))
            .unwrap()
            .into_iter()
            .fold(0.0, f64::max);
        // Kohlrausch: the maximum depends on the voltage alone, not on the shape.
        let exact = (ambient * ambient + voltage * voltage / (4.0 * lorenz)).sqrt();
        assert!((hottest / exact - 1.0).abs() < 1e-5, "{hottest} {exact}");
    }
}

/// The field inside and outside of a long straight wire.
#[test]
fn magnetic_field_of_wire() {
    let (radius, outer, current) = (1.0, 4.0, 1.0e6);
    let mut sketch = Sketch::default();
    let wire = sketch.circle("surface", [0.0; 2], radius);
    let far = sketch.circle("far", [0.0; 2], outer);
    sketch.domain("wire", &[&[wire]]);
    sketch.domain("air", &[&[far], &[wire]]);
    let options = MeshOptions {
        max_angle: 0.06,
        ..MeshOptions::with_size(0.3)
    };
    let mut problem = Problem::new(mesh_sketch(&sketch, &options).unwrap());
    let a = problem.add_field("potential", 1, Element::Quadratic);
    let mu = Expr::constant(VACUUM_PERMEABILITY);
    let b = flux_density(&problem, a);
    let h: Vec<Expr> = b.iter().map(|b| b / &mu).collect();
    add_magnetic_field(&mut problem, Region::Volume, a, &h);
    let density = current / (PI * radius * radius);
    let wire = domain(&problem, "wire");
    add_current(&mut problem, wire, a, &[density.into()]);
    let far = boundary(&problem, "far");
    problem.constrain(a, 0, far, 0.0);
    let state = solve(&problem);
    let [x, y] = [0, 1].map(Expr::coordinate);
    let r2 = x.pow(2.0) + y.pow(2.0);
    let scale = VACUUM_PERMEABILITY * current / (2.0 * PI);
    for (name, factor) in [("wire", Expr::constant(1.0)), ("air", 1.0 / r2)] {
        let exact = [-scale * &factor * &y, scale * &factor * &x];
        let region = domain(&problem, name);
        let square = |v: &[Expr]| sum(v.iter().map(|c| c.pow(2.0)));
        let difference = [&b[0] - &exact[0], &b[1] - &exact[1]];
        let integrate = |e: &Expr| problem.integrate(&state, region, e, 6).unwrap();
        let error = (integrate(&square(&difference)) / integrate(&square(&exact))).sqrt();
        assert!(error < 5e-3, "{name}: {error}");
    }
}

/// The field of a current loop on its axis, with axial symmetry.
#[test]
fn magnetic_field_of_solenoid() {
    // A solenoid that extends over the full length is infinitely long.
    let (inner, outer, height, density) = (1.0, 1.2, 0.5, 1.0e6);
    let mut sketch = Sketch::default();
    let mut points = Vec::new();
    for z in [0.0, height] {
        for r in [0.0, inner, outer, 3.0] {
            points.push(sketch.point(r, z));
        }
    }
    let vertical: Vec<usize> = (0..4)
        .map(|i| sketch.line(["axis", "a", "b", "far"][i], points[i], points[i + 4]))
        .collect();
    let mut domains = Vec::new();
    for i in 0..3 {
        let bottom = sketch.line("ends", points[i], points[i + 1]);
        let top = sketch.line("ends", points[i + 4], points[i + 5]);
        domains.push([bottom, vertical[i + 1], top, vertical[i]]);
    }
    for (name, edges) in ["core", "coil", "air"].iter().zip(&domains) {
        sketch.domain(name, &[edges]);
    }
    let mesh = mesh_sketch(&sketch, &MeshOptions::with_size(0.1)).unwrap();
    let mut problem = Problem::axisymmetric(mesh);
    let a = problem.add_field("potential", 1, Element::Quadratic);
    let b = flux_density(&problem, a);
    let h: Vec<Expr> = b.iter().map(|b| b / VACUUM_PERMEABILITY).collect();
    add_magnetic_field(&mut problem, Region::Volume, a, &h);
    let coil = domain(&problem, "coil");
    add_current(&mut problem, coil, a, &[density.into()]);
    let axis = boundary(&problem, "axis");
    problem.constrain(a, 0, axis, 0.0);
    // Without a constraint outside, H vanishes at the outer boundary.
    let state = solve(&problem);
    let exact = VACUUM_PERMEABILITY * density * (outer - inner);
    let core = domain(&problem, "core");
    let error = (&b[1] - exact).pow(2.0) + b[0].pow(2.0);
    let error = problem.integrate(&state, core, &error, 6).unwrap();
    assert!((error / (PI * height)).sqrt() < 1e-4 * exact);
}

/// Errors of the potential and its curl for a manufactured field in a cube. Few iterations
/// suffice whatever the size of the elements.
fn edge_element_errors(element: Element, n: usize) -> [f64; 2] {
    let mut mesh: Mesh = box_mesh([1.0; 3], [n; 3]);
    mesh.move_interior_vertices(|index, point| {
        std::array::from_fn(|axis| {
            point[axis] + 0.12 / n as f64 * ((index * 3 + axis) as f64 * 12.9898).sin()
        })
    });
    let mut problem = Problem::new(mesh);
    problem.set_coefficient_degree(3);
    let a = problem.add_field("potential", 3, element);
    let gauge = problem.add_field("gauge", 1, gauge_element(element));
    add_gauge(&mut problem, Region::Volume, a, (gauge, 1.0));
    let b = curl(a);
    let permeability = 1.0 + 0.5 * Expr::coordinate(0);
    let h: Vec<Expr> = b.iter().map(|b| b / &permeability).collect();
    add_magnetic_field(&mut problem, Region::Volume, a, &h);
    let [x, y, z] = [0, 1, 2].map(Expr::coordinate);
    // Free of sources, as the gauge demands.
    let exact = [
        (2.0 * &y).sin() + &z,
        (1.5 * &z).cos() * &x.pow(0.0),
        (&x + &y).sin(),
    ];
    let derivative = |f: &Expr, axis: usize| f.derivative(Symbol::Coordinate(axis));
    let curl_of = |f: &[Expr]| -> Vec<Expr> {
        [(1, 2), (2, 0), (0, 1)]
            .map(|(i, j)| derivative(&f[j], i) - derivative(&f[i], j))
            .to_vec()
    };
    let exact_b = curl_of(&exact);
    let exact_h: Vec<Expr> = exact_b.iter().map(|b| b / &permeability).collect();
    add_current(&mut problem, Region::Volume, a, &curl_of(&exact_h));
    for name in problem.mesh().boundary_names().to_vec() {
        let side = boundary(&problem, &name);
        problem.constrain_tangential(a, side, &exact);
        problem.constrain(gauge, 0, side, 0.0);
    }
    let mut state = problem.zero_state();
    let options = SolveOptions {
        linear_solver: LinearSolver::Iterative,
        ..SolveOptions::default()
    };
    let report = problem.solve(&mut state, &options).unwrap();
    println!("{} iterations", report.linear_iterations);
    assert!((1..=30).contains(&report.linear_iterations));
    let difference = |field: &[Expr], exact: &[Expr]| {
        let parts: Vec<Expr> = field.iter().zip(exact).map(|(a, b)| a - b).collect();
        norm(&problem, &state, &parts)
    };
    let values: Vec<Expr> = (0..3).map(|i| a.value(i)).collect();
    [difference(&values, &exact), difference(&b, &exact_b)]
}

#[test]
fn edge_elements_converge() {
    // Both the field and its curl are of this order.
    for (element, order) in [(Element::Edge, 1.0), (Element::QuadraticEdge, 2.0)] {
        let [coarse, fine] = [3, 6].map(|n| edge_element_errors(element, n));
        let rates = [0, 1].map(|i| (coarse[i] / fine[i]).log2());
        println!("{coarse:?} -> {fine:?}, rates {rates:?}");
        assert!(rates.iter().all(|&rate| rate > order - 0.2), "{rates:?}");
    }
}

#[test]
fn oscillating_field_decays_with_skin_depth() {
    let (frequency, conductivity) = (50.0, 5.8e7);
    let omega = 2.0 * PI * frequency;
    let depth = (2.0 / (omega * VACUUM_PERMEABILITY * conductivity)).sqrt();
    let mesh = rectangle_mesh([0.0; 2], [12.0 * depth, depth], [60, 5]);
    let mut problem = Problem::new(mesh);
    let a = problem.add_field("potential", 1, Element::Quadratic);
    let h: Vec<Expr> = flux_density(&problem, a)
        .iter()
        .map(|b| b / VACUUM_PERMEABILITY)
        .collect();
    add_magnetic_field(&mut problem, Region::Volume, a, &h);
    add_eddy_currents(&mut problem, Region::Volume, a, &conductivity.into());
    let (near, far) = (boundary(&problem, "x_min"), boundary(&problem, "x_max"));
    problem.constrain(a, 0, near, 1.0);
    problem.constrain(a, 0, far, 0.0);
    let solution = problem.solve_harmonic(omega).unwrap();
    for angle in [0.0, PI / 2.0] {
        let state = solution.at_phase(angle);
        let phase = Expr::coordinate(0) / depth;
        let exact = (-&phase).exp() * (angle - &phase).cos();
        let size = norm(&problem, &state, std::slice::from_ref(&exact));
        let error = norm(&problem, &state, &[a.value(0) - exact]) / size;
        assert!(error < 1e-3, "{error}");
    }
}

/// The same field, integrated in time until the oscillation is periodic.
#[test]
fn transient_eddy_currents_agree_with_skin_depth() {
    let (omega, conductivity, permeability) = (2.0, 1.0, 1.0);
    let depth = (2.0_f64 / (omega * permeability * conductivity)).sqrt();
    let mesh = rectangle_mesh([0.0; 2], [10.0 * depth, depth], [40, 4]);
    let mut problem = Problem::new(mesh);
    let a = problem.add_field("potential", 1, Element::Quadratic);
    let h = flux_density(&problem, a);
    add_magnetic_field(&mut problem, Region::Volume, a, &h);
    add_eddy_currents(&mut problem, Region::Volume, a, &conductivity.into());
    let (near, far) = (boundary(&problem, "x_min"), boundary(&problem, "x_max"));
    problem.constrain(a, 0, near, (omega * time()).cos());
    problem.constrain(a, 0, far, 0.0);
    let phase = Expr::coordinate(0) / depth;
    let exact = (-&phase).exp() * (omega * time() - &phase).cos();
    let mut state = problem.zero_state();
    let initial = exact.substitute(&|s| (s == Symbol::Time).then(|| 0.0.into()));
    problem.interpolate(&mut state, a, 0, &initial).unwrap();
    let period = 2.0 * PI / omega;
    let options = TransientOptions::fixed(period, period / 100.0);
    problem
        .solve_transient(&mut state, &options, |_| {})
        .unwrap();
    let size = norm(&problem, &state, std::slice::from_ref(&exact));
    let error = norm(&problem, &state, &[a.value(0) - exact]) / size;
    assert!(error < 3e-3, "{error}");
}

/// Error of a plane wave that enters a waveguide and leaves it without reflection.
fn wave_error(element: Element, n: usize) -> f64 {
    // Units in which the speed of light is one.
    let (omega, length) = (2.0 * PI, 1.5);
    let mesh = box_mesh([length, 0.25, 0.25], [6 * n, n, n]);
    let mut problem = Problem::new(mesh);
    let [real, imaginary] = ["real", "imaginary"].map(|name| problem.add_field(name, 3, element));
    let wave = Wave {
        amplitude: Amplitude {
            field: real,
            imaginary: Some(imaginary),
            angular_frequency: omega,
        },
    };
    let (one, zero): (Expr, Expr) = (1.0.into(), 0.0.into());
    let vacuum = [1.0; 3].map(Expr::constant);
    wave.add_propagation(&mut problem, Region::Volume, &vacuum, &vacuum)
        .unwrap();
    // The field points along y and travels along x. Perfect conductors at y
    // and natural conditions at z do not disturb it.
    let ends = ["x_min", "x_max"].map(|name| boundary(&problem, name));
    let entering = [zero.clone(), one.clone(), zero.clone()];
    let nothing = [zero.clone(), zero.clone(), zero];
    problem.constrain_tangential(real, ends[0], &entering);
    problem.constrain_tangential(imaginary, ends[0], &nothing);
    for name in ["y_min", "y_max"] {
        let side = boundary(&problem, name);
        problem.constrain_tangential(real, side, &nothing);
        problem.constrain_tangential(imaginary, side, &nothing);
    }
    wave.add_admittance(&mut problem, Region::Boundary(ends[1]), &one)
        .unwrap();
    let state = solve(&problem);
    let phase = omega * Expr::coordinate(0);
    let parts =
        |field: Field, exact: Expr| vec![field.value(0), field.value(1) - exact, field.value(2)];
    let mut difference = parts(real, phase.cos());
    difference.extend(parts(imaginary, -phase.sin()));
    norm(&problem, &state, &difference) / (length * 0.0625).sqrt()
}

#[test]
fn electromagnetic_wave_propagates() {
    let [coarse, fine] = [2, 4].map(|n| wave_error(Element::Edge, n));
    println!("wave errors {coarse} {fine}");
    assert!(fine < 0.15 && fine < coarse / 1.8);
    let [coarse, fine] = [2, 4].map(|n| wave_error(Element::QuadraticEdge, n));
    println!("second order: {coarse} {fine}");
    assert!(fine < 0.01 && fine < coarse / 3.4);
    let [coarse, fine] = [2, 4].map(|n| wave_error(Element::CubicEdge, n));
    println!("third order: {coarse} {fine}");
    assert!(fine < 0.001 && fine < coarse / 6.8);
}
