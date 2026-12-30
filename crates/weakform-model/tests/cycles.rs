//! Studies of loads that repeat, of which most cycles are skipped.

use std::path::Path;

use weakform_model::{Report, Simulation};

fn solve(text: &str) -> (Vec<f64>, Report) {
    let simulation = Simulation::new(text, Path::new(""), &[]);
    let mut simulation = simulation.unwrap_or_else(|e| panic!("{e}"));
    let solution = simulation.run(None, |_| ());
    let (solutions, report) = solution.unwrap_or_else(|e| panic!("{e}"));
    let results = simulation.results(&solutions[0].state).unwrap();
    (
        results.into_iter().map(|(_, value)| value).collect(),
        report,
    )
}

fn check(value: f64, expected: f64, tolerance: f64) {
    println!("{value} instead of {expected}, limit {tolerance}");
    assert!((value / expected - 1.0).abs() < tolerance);
}

/// A plate that is heated by pulses with a mean of 4e5 W/m² on one side.
fn plate(other_side: &str, study: &str) -> String {
    format!(
        "[geometry]
        interval = 0, 0.01
        [mesh]
        divisions = 10
        [material.m]
        conductivity = 100/(1 + 0.004*(T - 300))
        density = 8000
        heat_capacity = 400
        [heat]
        initial = 300
        [heat.x_min]
        flux = 4e5*(1 + sin(20*pi*t))^2/1.5
        [heat.x_max]
        {other_side}
        [study]
        period = 0.1
        {study}
        [results]
        cold = at(0.01): T
        mean = mean(0.1): cold
        average = average: T"
    )
}

#[test]
fn pulses_heat_a_plate() {
    // On average, all heat leaves in a cycle that repeats itself.
    let (results, report) = solve(&plate("convection = 2000, 300", ""));
    check(results[1] - 300.0, 4e5 / 2000.0, 1e-4);
    assert!(report.cycles.unwrap()[0] < 15);
    // Without cooling, all of it stays.
    let (results, report) = solve(&plate("flux = 0", "end = 100"));
    check(
        results[2] - 300.0,
        4e5 * 100.0 / (8000.0 * 400.0 * 0.01),
        1e-4,
    );
    let [computed, all] = report.cycles.unwrap();
    assert!(all == 1000 && computed < 200);
}

/// A bar that a force shakes, with weak damping, against the same in all steps from the start.
#[test]
fn vibrations_settle() {
    let bar = |study: &str| {
        solve(&format!(
            "[geometry]
            rectangle = 0, 0, 0.2, 0.02
            [mesh]
            divisions = 6, 1
            [material.m]
            youngs_modulus = 3e9
            poisson_ratio = 0.3
            density = 1200
            stiffness_damping = 2e-6
            [solid]
            inertia
            [solid.x_min]
            displacement = 0, 0
            [solid.x_max]
            force = 1e4 + 1e5*sin(2000*pi*t), 0
            [study]
            {study}
            [results]
            u = at(0.2, 0.01): ux"
        ))
    };
    let (results, report) = bar("period = 1e-3");
    let (expected, _) = bar("step = 2.5e-5\nend = 0.1");
    check(results[0], expected[0], 1e-4);
    assert!(report.steps < 1000);
}

/// A layer that wears faster the hotter it is, and remembers its highest temperature.
#[test]
fn materials_wear_in_cycles() {
    let worn = |study: &str| {
        let text = plate("convection = 2000, 300", "end = 30");
        let text = text
            .replace("period = 0.1", study)
            .replace("heat_capacity = 400", "heat_capacity = 100")
            .replace("(T - 300))", "(T - 300))*(1 - 0.5*wear)")
            .replace("divisions = 10", "divisions = 4");
        let states = "[state.peak]
            value = max(peak_old, T)
            initial = 300
            [state.wear]
            rate = 5e-3*exp((T - 500)/50)*(1 - wear)
            [results]
            peak = at(0): peak
            wear = at(0): wear";
        solve(&text.replace("[results]", states))
    };
    let (results, report) = worn("period = 0.1");
    let (expected, _) = worn("step = 0.0025");
    check(results[0] - 300.0, expected[0] - 300.0, 1e-2);
    check(results[1], expected[1], 1e-2);
    let [computed, all] = report.cycles.unwrap();
    assert!(all == 300 && computed < 200);
}

#[test]
fn cycles_without_a_solution_are_refused() {
    let mut endless = Simulation::new(&plate("flux = 0", ""), Path::new(""), &[]).unwrap();
    let error = endless.run(None, |_| ()).err().unwrap().to_string();
    assert!(error.contains("No cycle found"), "{error}");
    let message = |study: &str| {
        let elastic =
            "density = 8000\nyoungs_modulus = 2e11\npoisson_ratio = 0.3\nyield_stress = 1e8";
        let text = plate("flux = 0", study).replace("density = 8000", elastic);
        let simulation = Simulation::new(&text, Path::new(""), &[]);
        simulation.err().unwrap().to_string()
    };
    assert!(message("end = 1\nstep = 0.1").contains("Not compatible"));
    assert!(message("steps_per_period = 2").contains("≥ 4"));
    assert!(message("[solid]\nplasticity").contains("Plasticity not compatible"));
    assert!(message("[refinement]").contains("not compatible with \"period\""));
}
