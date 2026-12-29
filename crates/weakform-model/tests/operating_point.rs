//! Small oscillations around stationary solutions.

use std::f64::consts::{PI, TAU};
use std::path::Path;

use weakform_model::{OscillatingResult, Simulation};

/// Mean value, amplitude and phase of each result.
fn oscillate(text: &str) -> Vec<[f64; 3]> {
    let mut simulation = Simulation::new(text, Path::new(""), &[]).unwrap();
    let (solutions, _) = simulation.run(None, |_| ()).unwrap();
    let oscillation = solutions[0].oscillation.as_ref().unwrap();
    let results = simulation.oscillating_results(oscillation).unwrap();
    let values = results.into_iter().map(|(_, result)| match result {
        OscillatingResult::Wave {
            mean,
            amplitude,
            phase,
        } => [mean, amplitude, phase],
        OscillatingResult::Extreme(value) | OscillatingResult::Formula(value) => [value, 0.0, 0.0],
    });
    values.collect()
}

fn stationary(text: &str) -> Vec<f64> {
    let mut simulation = Simulation::new(text, Path::new(""), &[]).unwrap();
    let (solutions, _) = simulation.run(None, |_| ()).unwrap();
    let results = simulation.results(&solutions[0].state).unwrap();
    results.into_iter().map(|(_, value)| value).collect()
}

fn difference(a: f64, b: f64) -> f64 {
    (a - b + PI).rem_euclid(TAU) - PI
}

/// With `k = exp(T)` and a heat capacity in proportion to it, `u = exp(T)` follows the linear
/// equation `du/dt = D u''`. The amplitude is not small, which must not matter.
#[test]
fn heat_in_a_nonlinear_rod() {
    let results = oscillate(
        "
        [geometry]
        interval = 0, 1
        [mesh]
        divisions = 40
        [material.rod]
        conductivity = exp(T)
        density = 0.5
        heat_capacity = exp(T)
        [heat]
        [heat.x_min]
        temperature = 1 + oscillating(3*i)
        [heat.x_max]
        temperature = 0
        [results]
        middle = at(0.5): T
        flux = at(0.5): qx
        square = at(0.5): T^2
        [study]
        frequency = 2
        operating_point
        ",
    );
    // u = e + (1 - e) x, and the changes of u are e times those of T at the left end.
    let e = 1f64.exp();
    let steady = (1.0 + e) / 2.0;
    // The root of i ω/D is (1 + i) s.
    let s = (TAU * 2.0 * 0.5 / 2.0).sqrt();
    // sinh(z/2) / sinh(z) = 1 / (2 cosh(z/2))
    let cosh = |x: f64| [x.cosh() * x.cos(), x.sinh() * x.sin()];
    let [real, imaginary] = cosh(s / 2.0);
    let share = 0.5 / real.hypot(imaginary);
    let lag = -imaginary.atan2(real);
    let [mean, amplitude, phase] = results[0];
    let expected = 3.0 * e * share / steady;
    assert!((mean / steady.ln() - 1.0).abs() < 1e-5, "{mean}");
    assert!(
        (amplitude / expected - 1.0).abs() < 1e-4,
        "{amplitude} {expected}"
    );
    assert!(
        difference(phase, lag + PI / 2.0).abs() < 1e-4,
        "{phase} {lag}"
    );
    let [mean, amplitude, _] = results[2];
    let square = steady.ln().powi(2);
    assert!((mean / square - 1.0).abs() < 1e-4, "{mean} {square}");
    let slope = 2.0 * steady.ln() * expected;
    assert!(
        (amplitude / slope - 1.0).abs() < 1e-4,
        "{amplitude} {slope}"
    );
    assert!((results[1][0] / (e - 1.0) - 1.0).abs() < 1e-4);
}

/// Sound travels with the flow, so that its phase tells the sum of both speeds.
#[test]
fn sound_in_a_gas_that_moves() {
    let results = oscillate(
        "
        [geometry]
        interval = 0, 1
        [mesh]
        divisions = 100
        [gas]
        heat_capacity_ratio = 1.4
        gas_constant = 287
        initial = 1.2, 102, 1e5
        [gas.x_min]
        state = 1.2*(1 + oscillating(1e-3)/1.4), 102 + oscillating(1e-3*1e5/(1.2*341.565)), 1e5*(1 + oscillating(1e-3))
        [gas.x_max]
        state = 1.2, 102, 1e5
        [results]
        first = at(0.2): p
        second = at(0.7): p
        [study]
        frequency = 1000
        operating_point
        ",
    );
    let speed = (1.4_f64 * 1e5 / 1.2).sqrt() + 102.0;
    let lag = TAU * 1000.0 * 0.5 / speed;
    let [first, second] = [results[0], results[1]];
    for [mean, amplitude, _] in [first, second] {
        assert!((mean / 1e5 - 1.0).abs() < 1e-6, "{mean}");
        assert!((amplitude / 100.0 - 1.0).abs() < 0.01, "{amplitude}");
    }
    let error = difference(first[2] - second[2], lag);
    assert!(error.abs() < 0.01 * lag, "{error} {lag}");
}

/// Changes that are slow enough follow the stationary solutions.
fn compare_slow_changes(name: &str, text: &str, step: f64) {
    let study = "[study]\nfrequency = 1e-9\noperating_point\n";
    let oscillating = oscillate(&(text.replace("CHANGE", "oscillating(1)") + study));
    let moved = |change: f64| stationary(&text.replace("CHANGE", &format!("({change:e})")));
    let [below, above] = [-step, step].map(moved);
    for (index, [mean, amplitude, phase]) in oscillating.into_iter().enumerate() {
        let slope = (above[index] - below[index]) / (2.0 * step);
        let middle = (above[index] + below[index]) / 2.0;
        assert!(
            (mean / middle - 1.0).abs() < 1e-3,
            "{name}: {mean} {middle}"
        );
        let found = amplitude * phase.cos();
        assert!(
            (found / slope - 1.0).abs() < 1e-3,
            "{name}: {found} {slope}"
        );
    }
}

#[test]
fn slow_changes_of_radiation_between_surfaces() {
    let text = "
        [geometry]
        rectangle = 0, 0, 3, 1
        [domains]
        left = 0, 0, 1, 1
        gap = 1, 0, 2, 1
        right = 2, 0, 3, 1
        [mesh]
        divisions = 9, 4
        [material.block]
        domains = left, right
        conductivity = 20 + 0.01*T
        density = 1
        heat_capacity = 1
        [heat]
        domains = left, right
        initial = 500
        [heat.x_min]
        temperature = 1000 + CHANGE
        [heat.x_max]
        temperature = 300
        [radiation.gap]
        boundaries = left/gap, gap/right
        emissivity = 0.8
        surroundings = 300
        [results]
        hot = average(left/gap): T
        cold = average(gap/right): T
        ";
    compare_slow_changes("radiation", text, 1.0);
}

#[test]
fn slow_changes_of_a_flow_that_detaches() {
    let text = "
        [geometry]
        rectangle = 0, 0, 4, 1
        [mesh]
        divisions = 20, 10
        [material.fluid]
        density = 1
        viscosity = 0.02
        [flow]
        METHOD
        [flow.walls]
        boundaries = y_min, y_max
        wall
        [flow.x_min]
        velocity = 24*max(0, y - 0.5)*(1 - y)*(1 + 0.1*CHANGE), 0
        [flow.x_max]
        pressure = 0
        [results]
        speed = at(1.1, 0.3): vx
        drop = average(x_min): p
        ";
    for method in ["order = 2", "order = 1"] {
        compare_slow_changes(method, &text.replace("METHOD", method), 0.05);
    }
}

/// Tension raises the natural frequency of a strip. The solid moves with the force below it and
/// against it above.
#[test]
fn a_stretched_strip_resonates_at_its_natural_frequency() {
    let text = "
        [geometry]
        rectangle = 0, 0, 1, 0.02
        [mesh]
        divisions = 20, 1
        [material.strip]
        youngs_modulus = 1e9
        poisson_ratio = 0.3
        density = 1000
        [solid]
        large_deformation
        inertia
        force = 0, oscillating(1)
        [solid.x_min]
        fixed
        [solid.x_max]
        displacement = STRETCH, 0
        [results]
        middle = at(0.5, 0.01): uy
        ";
    let first = |stretch: &str| {
        let text = text.replace("STRETCH", stretch) + "[study]\nmodes = 1\n";
        let mut simulation = Simulation::new(&text, Path::new(""), &[]).unwrap();
        let (solutions, _) = simulation.run(None, |_| ()).unwrap();
        solutions[0].frequency.unwrap()
    };
    let natural = first("0.02");
    assert!(natural > 1.5 * first("0"), "{natural}");
    for (factor, expected) in [(0.999, 0.0), (1.001, PI)] {
        let study = format!(
            "[study]\nfrequency = {}\noperating_point\n",
            factor * natural
        );
        let [_, amplitude, phase] = oscillate(&(text.replace("STRETCH", "0.02") + &study))[0];
        assert!(
            amplitude > 0.0 && difference(phase, expected).abs() < 1e-6,
            "{phase}"
        );
    }
}

/// Impedance of a cell with two equal electrodes: resistances of the electrolyte and of the
/// reactions, and salt that spreads by diffusion.
#[test]
fn impedance_of_a_cell() {
    let results = oscillate(
        "
        [geometry]
        interval = 0, 1e-4
        [mesh]
        divisions = 60
        [material.salt]
        ionic_conductivity = 1
        diffusivity = 3e-10
        transference_number = 0.4
        [electrolyte]
        initial = 1000
        [electrode.x_min]
        exchange_current = 100
        equilibrium = 0
        potential = oscillating(1)
        [electrode.x_max]
        exchange_current = 100
        equilibrium = 0
        potential = 0
        [results]
        current = average(x_min): Jex
        [study]
        frequency = 0.05
        operating_point
        ",
    );
    let (length, diffusivity, cations) = (1e-4, 3e-10, 0.4);
    let thermal = 8.314_462_618 * 298.15 / 96_485.332_12;
    // q L/2 = (1 + i) s with q² = i ω/D
    let s = (TAU * 0.05 / (2.0 * diffusivity)).sqrt() * length / 2.0;
    // tanh((1 + i) s) = (sinh 2s + i sin 2s) / (cosh 2s + cos 2s)
    let below = (2.0 * s).cosh() + (2.0 * s).cos();
    let [a, b] = [(2.0 * s).sinh() / below, (2.0 * s).sin() / below];
    // Divided by (1 + i) s
    let ratio = [(a + b) / (2.0 * s), (b - a) / (2.0 * s)];
    let slow = 2.0 * thermal * (1.0 - cations) / 1000.0 * (1.0 - cations) / 96_485.332_12 * length
        / diffusivity;
    let real = length / 1.0 + 2.0 * thermal / 100.0 + slow * ratio[0];
    let imaginary = slow * ratio[1];
    let [mean, amplitude, phase] = results[0];
    assert!(mean.abs() < 1e-9 * amplitude, "{mean} {amplitude}");
    let expected = 1.0 / real.hypot(imaginary);
    assert!(
        (amplitude / expected - 1.0).abs() < 1e-3,
        "{amplitude} {expected}"
    );
    let lag = -imaginary.atan2(real);
    assert!(
        lag.abs() > 0.01 && difference(phase, lag).abs() < 1e-3,
        "{phase} {lag}"
    );
}
