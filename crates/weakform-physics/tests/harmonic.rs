//! Oscillating solutions compared with exact ones.

use weakform_fem::{Element, Error, Problem, Region, TransientOptions, imaginary_unit};
use weakform_mesh::{box_mesh, interval_mesh};
use weakform_physics::*;
use weakform_symbolic::{Expr, Symbol};

/// Real and imaginary part of the product of two complex numbers.
fn multiply([a, b]: [f64; 2], [c, d]: [f64; 2]) -> [f64; 2] {
    [a * c - b * d, a * d + b * c]
}

#[test]
fn temperature_waves_decay_with_depth() {
    let (conductivity, capacity, omega) = (2.0, 3.0, 40.0_f64);
    let mut problem = Problem::new(interval_mesh(0.0, 2.0, 60));
    let t = problem.add_field("temperature", 1, Element::Quadratic);
    add_heat_conduction(&mut problem, Region::Volume, t, &conductivity.into());
    add_heat_storage(&mut problem, Region::Volume, t, &capacity.into());
    let [start, end] = ["x_min", "x_max"].map(|name| problem.mesh().boundary(name).unwrap());
    // The amplitude is 3 + 4i.
    problem.constrain(t, 0, start, 3.0 + 4.0 * imaginary_unit());
    problem.constrain(t, 0, end, 0.0);
    let solution = problem.solve_harmonic(omega).unwrap();
    let depth = f64::sqrt(2.0 * conductivity / (capacity * omega));
    for x in [0.0, 0.1, 0.3, 0.5] {
        let decay = (-x / depth).exp();
        let exact = multiply(
            [3.0, 4.0],
            [decay * (x / depth).cos(), -decay * (x / depth).sin()],
        );
        for (phase, exact) in [(0.0, exact[0]), (-std::f64::consts::FRAC_PI_2, exact[1])] {
            let state = solution.at_phase(phase);
            let found = problem.evaluate(&state, &t.value(0), [x, 0.0, 0.0]);
            let found = found.unwrap().unwrap();
            assert!((found - exact).abs() < 1e-4, "{x}: {found} {exact}");
        }
    }
}

#[test]
fn damped_bar_follows_its_resonance() {
    let (length, modulus, density, loss) = (1.0, 4.0, 1.0, 0.05);
    // Below, at and above the first resonance.
    for ratio in [0.3, 1.0, 1.7] {
        let omega = ratio * std::f64::consts::FRAC_PI_2 * 2.0 / length;
        let mut problem = Problem::new(interval_mesh(0.0, length, 20));
        let u = problem.add_field("displacement", 1, Element::Quadratic);
        let stiffness = modulus * (1.0 + loss * imaginary_unit());
        let stress = Elasticity::new(stiffness, 0.0).stress(&problem, u);
        add_elasticity(&mut problem, Region::Volume, u, &stress);
        let [start, end] = ["x_min", "x_max"].map(|name| problem.mesh().boundary(name).unwrap());
        problem.constrain(u, 0, start, 0.0);
        add_force(&mut problem, Region::Boundary(end), u, &[1.0.into()]);
        Motion::Harmonic(omega).add_inertia(&mut problem, Region::Volume, u, &density.into());
        let solution = problem.solve_harmonic(omega).unwrap();
        // u = tan(k L) / (E k) with a complex modulus E and wave number k.
        let e = [modulus, modulus * loss];
        let angle = -0.5 * f64::atan(loss);
        let size = omega * f64::sqrt(density / e[0].hypot(e[1]));
        let k = [size * angle.cos(), size * angle.sin()];
        let sine = [k[0].sin() * k[1].cosh(), k[0].cos() * k[1].sinh()];
        let cosine = [k[0].cos() * k[1].cosh(), -k[0].sin() * k[1].sinh()];
        let below = multiply(multiply(e, k), cosine);
        let square = below[0].powi(2) + below[1].powi(2);
        let exact = multiply(sine, [below[0] / square, -below[1] / square]);
        for (phase, exact) in [(0.0, exact[0]), (-std::f64::consts::FRAC_PI_2, exact[1])] {
            let state = solution.at_phase(phase);
            let found = problem.evaluate(&state, &u.value(0), [length, 0.0, 0.0]);
            let found = found.unwrap().unwrap();
            assert!(
                (found / exact - 1.0).abs() < 1e-4,
                "{ratio}: {found} {exact}"
            );
        }
    }
}

#[test]
fn nonlinear_equations_are_rejected() {
    let mut problem = Problem::new(interval_mesh(0.0, 1.0, 4));
    let t = problem.add_field("temperature", 1, Element::Quadratic);
    let conductivity: Expr = 1.0 + t.value(0);
    add_heat_conduction(&mut problem, Region::Volume, t, &conductivity);
    let start = problem.mesh().boundary("x_min").unwrap();
    problem.constrain(t, 0, start, 1.0);
    let result = problem.solve_harmonic(1.0);
    assert!(matches!(result, Err(Error::NotLinear)));
}

/// The unit of another field must not hide what is not linear.
#[test]
fn nonlinear_equations_beside_stiff_ones_are_rejected() {
    let mut problem = Problem::new(interval_mesh(0.0, 1.0, 4));
    let start = problem.mesh().boundary("x_min").unwrap();
    for (name, conductivity, cube) in [("stiff", 1e12, 0.0), ("soft", 1.0, 10.0)] {
        let u = problem.add_field(name, 1, Element::Linear);
        add_heat_conduction(&mut problem, Region::Volume, u, &conductivity.into());
        let source = 100.0 - cube * u.value(0).pow(3.0);
        add_source(&mut problem, Region::Volume, u, &source);
        problem.constrain(u, 0, start, 0.0);
    }
    let result = problem.solve_harmonic(1.0);
    assert!(matches!(result, Err(Error::NotLinear)));
}

#[test]
fn undefined_equations_are_rejected() {
    let mut problem = Problem::new(interval_mesh(0.0, 1.0, 4));
    let u = problem.add_field("u", 1, Element::Linear);
    add_heat_conduction(&mut problem, Region::Volume, u, &1.0.into());
    add_source(&mut problem, Region::Volume, u, &(1.0 / u.value(0)));
    let start = problem.mesh().boundary("x_min").unwrap();
    problem.constrain(u, 0, start, 0.0);
    let result = problem.solve_harmonic(1.0);
    assert!(matches!(result, Err(Error::NotConverged { residual, .. }) if residual.is_nan()));
}

/// Sound from a vibrating wall meets an elastic bar that is fixed at its end.
#[test]
fn sound_shakes_a_bar() {
    let (length, density, speed) = (1.0, 1.2, 340.0);
    let (bar_length, bar_density, modulus) = (0.5, 50.0, 2e6);
    let omega = 2000.0_f64;
    let mesh = interval_mesh(0.0, length + bar_length, 60);
    let is_bar = |cell: usize| mesh.cell_points(cell)[1][0] > length + 1e-9;
    let domains: Vec<usize> = (0..60).map(|cell| usize::from(is_bar(cell))).collect();
    let names = ["air", "bar"].map(String::from).to_vec();
    let mut problem = Problem::new(mesh.with_domains(names, &domains).with_interfaces());
    let [air, bar] = ["air", "bar"].map(|name| problem.mesh().domain(name).unwrap());
    let id = |problem: &Problem, name: &str| problem.mesh().boundary(name).unwrap();
    let p = problem.add_field("pressure", 1, Element::Quadratic);
    let u = problem.add_field("displacement", 1, Element::Quadratic);
    problem.restrict(p, &[air]);
    problem.restrict(u, &[bar]);
    let motion = Motion::Harmonic(omega);
    let (air_density, air_speed) = (Expr::constant(density), Expr::constant(speed));
    add_sound(
        &mut problem,
        Region::Domain(air),
        p,
        motion,
        &air_density,
        &air_speed,
    );
    let stress = Elasticity::new(modulus, 0.0).stress(&problem, u);
    add_elasticity(&mut problem, Region::Domain(bar), u, &stress);
    motion.add_inertia(&mut problem, Region::Domain(bar), u, &bar_density.into());
    let contact = Region::Side(id(&problem, "air/bar"), air);
    add_sound_contact(&mut problem, contact, p, u, motion);
    // The wall moves with a velocity of 1.
    let wall = Region::Boundary(id(&problem, "x_min"));
    let acceleration = omega * imaginary_unit();
    add_sound_source(&mut problem, wall, p, &acceleration);
    let end = id(&problem, "x_max");
    problem.constrain(u, 0, end, 0.0);
    let solution = problem.solve_harmonic(omega).unwrap();

    // The bar has an imaginary impedance. All pressures are imaginary as well.
    let bar_speed = f64::sqrt(modulus / bar_density);
    let impedance = -bar_density * bar_speed / (omega * bar_length / bar_speed).tan();
    let (k, z) = (omega / speed, density * speed);
    let (sin, cos) = (k * length).sin_cos();
    // With p(0) = i a and v(0) = 1: p = i (a cos - z sin), v = cos + a/z sin.
    let a = (impedance * cos + z * sin) / (cos - impedance / z * sin);
    let state = solution.at_phase(-std::f64::consts::FRAC_PI_2);
    for x in [0.0, 0.4, 0.99] {
        let exact = a * (k * x).cos() - z * (k * x).sin();
        let found = problem.evaluate(&state, &p.value(0), [x, 0.0, 0.0]);
        let found = found.unwrap().unwrap();
        assert!(
            (found - exact).abs() < 1e-4 * a.abs().max(z),
            "{found} {exact}"
        );
    }
}

/// A pulse runs through a tube and leaves it without an echo.
#[test]
fn sound_leaves_through_an_open_end() {
    let speed = 2.0;
    let mut problem = Problem::new(interval_mesh(0.0, 1.0, 50));
    let p = problem.add_field("pressure", 1, Element::Quadratic);
    let rate = problem.add_field("pressure_rate", 1, Element::Quadratic);
    let one = Expr::constant(1.0);
    let motion = Motion::Transient(rate);
    add_sound(&mut problem, Region::Volume, p, motion, &one, &speed.into());
    for name in ["x_min", "x_max"] {
        let end = Region::Boundary(problem.mesh().boundary(name).unwrap());
        add_sound_absorption(&mut problem, end, p, &speed.into());
    }
    let mut state = problem.zero_state();
    let pulse = |x: &Expr| (-(20.0 * (x - 0.3)).pow(2.0)).exp();
    let start = pulse(&Expr::coordinate(0));
    // It moves to the right.
    let change = -speed * start.derivative(Symbol::Coordinate(0));
    problem.interpolate(&mut state, p, 0, &start).unwrap();
    problem.interpolate(&mut state, rate, 0, &change).unwrap();
    let options = TransientOptions {
        tolerance: Some(1e-5),
        ..TransientOptions::until(0.15)
    };
    problem
        .solve_transient(&mut state, &options, |_| ())
        .unwrap();
    let error = (p.value(0) - pulse(&(Expr::coordinate(0) - 0.3))).pow(2.0);
    let error = problem
        .integrate(&state, Region::Volume, &error, 6)
        .unwrap();
    assert!(error.sqrt() < 2e-3, "{}", error.sqrt());
    let options = TransientOptions::until(1.0);
    problem
        .solve_transient(&mut state, &options, |_| ())
        .unwrap();
    let rest = problem.integrate(&state, Region::Volume, &p.value(0).pow(2.0), 6);
    assert!(rest.unwrap().sqrt() < 2e-3);
}

/// A plane wave runs through a duct that is wide enough for iterations.
#[test]
fn sound_travels_through_a_long_duct() {
    let (speed, omega) = (2.0, 12.0);
    let mut problem = Problem::new(box_mesh([2.0, 0.6, 0.6], [30, 9, 9]));
    let p = problem.add_field("pressure", 1, Element::Quadratic);
    let one = Expr::constant(1.0);
    let motion = Motion::Harmonic(omega);
    add_sound(&mut problem, Region::Volume, p, motion, &one, &speed.into());
    let [start, end] = ["x_min", "x_max"].map(|name| problem.mesh().boundary(name).unwrap());
    problem.constrain(p, 0, start, 1.0);
    add_sound_absorption(&mut problem, Region::Boundary(end), p, &speed.into());
    let solution = problem.solve_harmonic(omega).unwrap();
    for x in [0.4, 1.1, 2.0] {
        for phase in [0.0, 1.0] {
            let state = solution.at_phase(phase);
            let found = problem.evaluate(&state, &p.value(0), [x, 0.2, 0.3]);
            let found = found.unwrap().unwrap();
            let exact = f64::cos(phase - omega / speed * x);
            assert!((found - exact).abs() < 1e-3, "{x}: {found} {exact}");
        }
    }
}
