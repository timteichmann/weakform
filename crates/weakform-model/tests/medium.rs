//! Heat radiation in media that absorb and scatter it.

use std::path::Path;

use weakform_model::Simulation;

const SIGMA: f64 = 5.670_374_419e-8;

fn solve(text: &str) -> Vec<f64> {
    let simulation = Simulation::new(text, Path::new(""), &[]);
    let mut simulation = simulation.unwrap_or_else(|e| panic!("{e}"));
    let solution = simulation.run(None, |_| ());
    let (solutions, _) = solution.unwrap_or_else(|e| panic!("{e}"));
    let results = simulation.results(&solutions.last().unwrap().state);
    let results = results.unwrap().into_iter();
    results.map(|(_, value)| value).collect()
}

fn check(value: f64, expected: f64, tolerance: f64) {
    println!("{value} instead of {expected}, limit {tolerance}");
    assert!((value / expected - 1.0).abs() < tolerance);
}

/// The integral of a function from 0 to 1.
fn integral(f: impl Fn(f64) -> f64) -> f64 {
    let count = 20_000;
    let places = (0..count).map(|i| (f64::from(i) + 0.5) / f64::from(count));
    places.map(f).sum::<f64>() / f64::from(count)
}

/// All heat that a source supplies leaves, although mesh and directions are coarse, and through
/// surfaces of all kinds. The iterative solver is used in one of the cases.
#[test]
fn media_lose_no_heat() {
    for (directions, divisions) in [(4, 4), (8, 6)] {
        let results = solve(&format!(
            "[geometry]
            rectangle = 0, 0, 1, 1
            [domains]
            wall = 0, 0.5, 1, 1
            [mesh]
            divisions = {divisions}, {divisions}
            [material.m]
            conductivity = 1
            [heat]
            initial = 700
            source = 1000
            [heat.x_min]
            temperature = 500
            [radiation.gas]
            domains = rest
            absorption = 1.5
            scattering = 1 + T/1000
            directions = {directions}
            emissivity = 0.7
            [radiation.gas.x_max]
            surroundings = 300
            [radiation.gas.y_min]
            symmetry
            [results]
            wall = reaction(x_min): T
            window = reaction(x_max): gas
            symmetry = reaction(y_min): gas"
        ));
        assert!(results[1] < -100.0);
        assert!((results[0] + results[1] + 1000.0).abs() < 1e-3);
        assert!(results[2].abs() < 1e-6);
    }
}

/// A slab with the same temperature everywhere.
#[test]
fn a_hot_slab_glows() {
    let results = solve(
        "[geometry]
        interval = 0, 0.5
        [mesh]
        divisions = 60
        [material.m]
        conductivity = 1e9
        [heat]
        [heat.x_min]
        temperature = 1000
        [radiation.gas]
        absorption = 2
        surroundings = 0
        [results]
        left = reaction(x_min): gas
        right = reaction(x_max): gas",
    );
    let passing = integral(|cosine| 2.0 * cosine * (-1.0 / cosine).exp());
    let expected = -SIGMA * 1e12 * (1.0 - passing);
    check(results[0], expected, 1e-3);
    check(results[1], expected, 1e-3);
}

/// The surfaces of a glass plate keep light inside that meets them at a small angle. The rest is
/// reflected several times.
#[test]
fn glass_reflects_its_own_light() {
    let results = solve(
        "[geometry]
        interval = 0, 0.01
        [mesh]
        divisions = 40
        [material.glass]
        conductivity = 1e6
        [heat]
        [heat.x_min]
        temperature = 1000
        [radiation.glass]
        absorption = 50
        refractive_index = 1.5
        surroundings = 0
        directions = 32
        [results]
        q = reaction(x_max): glass",
    );
    let emitted = integral(|inside| {
        let sine = 1.5 * (1.0 - inside * inside).sqrt();
        if sine >= 1.0 {
            return 0.0;
        }
        let outside = (1.0 - sine * sine).sqrt();
        let across = (1.5 * inside - outside) / (1.5 * inside + outside);
        let along = (inside - 1.5 * outside) / (inside + 1.5 * outside);
        let back = (across * across + along * along) / 2.0;
        let passing = (-0.5 / inside).exp();
        2.0 * inside * 1.5 * 1.5 * (1.0 - back) * (1.0 - passing) / (1.0 - back * passing)
    });
    check(results[0], -SIGMA * 1e12 * emitted, 1e-2);
}

/// Without conduction, a gas between gray plates lets `q/(1 + q*(2/e - 2))` pass if it is `q`
/// between black ones. The temperature nearly jumps at the plates, which needs many cells.
#[test]
fn gray_walls_exchange_heat_through_a_gas() {
    let passing = |emissivity: f64| {
        let results = solve(&format!(
            "[geometry]
            interval = 0, 1
            [mesh]
            divisions = 1600
            [material.m]
            conductivity = 1e-6
            [heat]
            initial = 700
            [heat.x_min]
            temperature = 1000
            [heat.x_max]
            temperature = 1
            [radiation.gas]
            absorption = 1
            emissivity = {emissivity}
            [results]
            q = at(0.5): gas_qx"
        ));
        results[0] / (SIGMA * 1e12)
    };
    let [black, gray] = [passing(1.0), passing(0.5)];
    check(gray, black / (1.0 + 2.0 * black), 1e-3);
}

/// Everything has the same temperature, also at oblique walls and in three dimensions.
#[test]
fn nothing_flows_in_equilibrium() {
    let shapes = [
        (
            "[geometry]
            [sketch]
            a = point 0, 0
            b = point 1, 0.3
            c = point 0.4, 1
            low = line a, b
            rest = line b, c, a
            body = domain low, rest
            [mesh]
            size = 0.4",
            "low",
        ),
        (
            "[geometry]\nbox = 0, 0, 0, 1, 1, 1\n[mesh]\ndivisions = 2, 2, 2",
            "x_min",
        ),
    ];
    for (shape, wall) in shapes {
        let results = solve(&format!(
            "{shape}
            [material.m]
            conductivity = 1
            [heat]
            initial = 900
            [heat.{wall}]
            temperature = 800
            [radiation.gas]
            absorption = 3
            scattering = 2
            emissivity = 0.4
            [results]
            low = min: T
            high = max: T
            G = average: gas"
        ));
        check(results[0], 800.0, 1e-6);
        check(results[1], 800.0, 1e-6);
        check(results[2], 4.0 * SIGMA * 800_f64.powi(4), 1e-6);
    }
}

#[test]
fn incomplete_media_are_refused() {
    let message = |rest: &str| {
        let text = format!(
            "[geometry]\nrectangle = 0, 0, 1, 1\n[mesh]\ndivisions = 2, 2\n[material.m]\nconductivity = 1\n[heat]\n[heat.x_min]\ntemperature = 300\n[radiation.g]\nabsorption = 1\n{rest}"
        );
        let error = Simulation::new(&text, Path::new(""), &[]).err();
        error.unwrap().to_string()
    };
    assert!(message("").contains("\"y_min\": \"emissivity\""));
    assert!(message("emissivity = 1\nsurroundings = 300").contains("Only one of"));
    assert!(message("surroundings = 300\nrefractive_index = 1.5").contains("only supported in 1D"));
    assert!(message("emissivity = 1\nmirror_x = 0").contains("Not compatible"));
    assert!(message("emissivity = 1\n[radiation.g.x_max]").contains("without effect"));
}
