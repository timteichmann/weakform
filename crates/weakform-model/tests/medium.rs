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

/// The same around an axis, where directions turn into each other.
#[test]
fn round_media_lose_no_heat() {
    let results = solve(
        "[geometry]
        rectangle = 0, 0, 1, 1
        axisymmetric
        [domains]
        wall = 0.6, 0, 1, 1
        [mesh]
        divisions = 5, 5
        [material.m]
        conductivity = 1
        [heat]
        initial = 700
        source = 1000
        [heat.x_max]
        temperature = 500
        [radiation.gas]
        domains = rest
        absorption = 1.5
        scattering = 1 + T/1000
        directions = 8
        emissivity = 0.7
        [radiation.gas.y_max]
        surroundings = 300
        [radiation.gas.y_min]
        symmetry
        [results]
        wall = reaction(x_max): T
        window = reaction(y_max): gas
        symmetry = reaction(y_min): gas",
    );
    assert!(results[1] < -100.0);
    let supplied = 1000.0 * std::f64::consts::PI;
    assert!((results[0] + results[1] + supplied).abs() < 1e-3);
    assert!(results[2].abs() < 1e-6);
}

/// A ball with the same temperature everywhere, whose surface is oblique to the axis.
#[test]
fn a_hot_ball_glows() {
    let results = solve(
        "[geometry]
        axisymmetric
        [sketch]
        c = point 0, 0
        a = point 0, -0.5
        b = point 0, 0.5
        round = arc c, a, b
        axis = line b, a
        ball = domain round, axis
        [mesh]
        size = 0.06
        [material.m]
        conductivity = 1e9
        [heat]
        [heat.round]
        temperature = 1000
        [radiation.gas]
        absorption = 2
        surroundings = 0
        [results]
        q = reaction(round): gas",
    );
    let depth: f64 = 2.0;
    let part = 1.0 - 2.0 / depth.powi(2) * (1.0 - (1.0 + depth) * (-depth).exp());
    check(
        results[0],
        -SIGMA * 1e12 * std::f64::consts::PI * part,
        1e-3,
    );
}

/// Long gray cylinders inside of each other with nearly nothing between them. The inner one
/// hides a part of the outer one from itself.
#[test]
fn round_walls_exchange_heat() {
    let results = solve(
        "[geometry]
        rectangle = 0.2, 0, 0.5, 0.1
        axisymmetric
        [mesh]
        divisions = 20, 2
        [material.m]
        conductivity = 1e-9
        [heat]
        initial = 800
        [heat.x_min]
        temperature = 1000
        [heat.x_max]
        temperature = 500
        [radiation.gas]
        absorption = 1e-6
        directions = 8
        [radiation.gas.x_min]
        emissivity = 0.4
        [radiation.gas.x_max]
        emissivity = 0.7
        [radiation.gas.y_min]
        symmetry
        [radiation.gas.y_max]
        symmetry
        [results]
        q = reaction(x_min): gas",
    );
    let resistance = 1.0 / 0.4 + 0.2 / 0.5 * (1.0 / 0.7 - 1.0);
    let area = 2.0 * std::f64::consts::PI * 0.2 * 0.1;
    check(
        results[0],
        SIGMA * (1e12 - 500_f64.powi(4)) * area / resistance,
        1e-3,
    );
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
        (
            "[geometry]\nrectangle = 0, 0, 1, 1\naxisymmetric\n[mesh]\ndivisions = 3, 3",
            "x_max",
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

/// The part of black radiation at a temperature below a wavelength, from Planck's law.
fn part_below(wavelength: f64, temperature: f64) -> f64 {
    let start = 1.438_776_877e-2 / (wavelength * temperature);
    // The variable is the inverse of the one in Planck's law.
    let law = |y: f64| match y > 1e-3 {
        true => (start / y).powi(3) / (start / y).exp_m1() * start / (y * y),
        false => 0.0,
    };
    15.0 / std::f64::consts::PI.powi(4) * integral(law)
}

fn hot_slab(properties: &str) -> Vec<f64> {
    solve(&format!(
        "[geometry]
        interval = 0, 0.5
        [mesh]
        divisions = 60
        [material.m]
        conductivity = 1e9
        [heat]
        [heat.x_min]
        temperature = 1200
        [radiation.gas]
        {properties}
        directions = 16
        [results]
        q = reaction(x_max): gas"
    ))
}

/// Each band and each gray gas glows on its own, and surroundings send their own share of each.
#[test]
fn bands_of_a_slab_glow() {
    let emitted = |absorption: f64| {
        1.0 - integral(|cosine| 2.0 * cosine * (-0.5 * absorption / cosine).exp())
    };
    let black = |temperature: f64| SIGMA * f64::powi(temperature, 4);
    // Three bands in front of surroundings that are nearly as hot.
    let results = hot_slab("bands = 2e-6, 4e-6\nabsorption = 0.2, 1, 5\nsurroundings = 900");
    let shares = |temperature: f64| {
        let [a, b] = [2e-6, 4e-6].map(|limit| part_below(limit, temperature));
        [a, b - a, 1.0 - b]
    };
    let parts = shares(1200.0).into_iter().zip(shares(900.0));
    let parts = parts
        .zip([0.2, 1.0, 5.0])
        .map(|((own, other), absorption)| {
            (own * black(1200.0) - other * black(900.0)) * emitted(absorption)
        });
    check(results[0], -parts.sum::<f64>(), 1e-3);
    // Two gases and a clear part.
    let results =
        hot_slab("weights = 0.3, T/4000, 0.7 - T/4000\nabsorption = 0, 0.5, 4\nsurroundings = 0");
    let expected = black(1200.0) * (0.3 * emitted(0.5) + 0.4 * emitted(4.0));
    check(results[0], -expected, 1e-3);
    // The limits do not matter if all bands have the same properties.
    let gray = hot_slab("absorption = 2\nscattering = 1\nemissivity = 0.6");
    let bands = hot_slab("bands = 3e-6\nabsorption = 2\nscattering = 1, 1\nemissivity = 0.6, 0.6");
    assert!((gray[0] - bands[0]).abs() < 1e-6 * black(1200.0));
}

/// Bands exchange heat only through the temperature, and all of it arrives somewhere.
#[test]
fn bands_lose_no_heat() {
    let results = solve(
        "[geometry]
        rectangle = 0, 0, 1, 1
        [mesh]
        divisions = 5, 5
        [material.m]
        conductivity = 1
        [heat]
        initial = 900
        source = 20000
        [heat.x_min]
        temperature = 500
        [radiation.gas]
        bands = 3e-6, 6e-6
        absorption = 0.1, 1 + T/1000, 20
        scattering = 0.5
        directions = 8
        emissivity = 0.7, 0.8, 0.9
        [radiation.gas.x_max]
        surroundings = 300
        [results]
        wall = reaction(x_min): T
        window = reaction(x_max): gas
        sum = integral(domain_1): gas - gas_1 - gas_2 - gas_3",
    );
    assert!((results[0] + results[1] + 20_000.0).abs() < 1e-2);
    assert!(results[2].abs() < 1e-3);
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
    assert!(message("emissivity = 1\nbands = 3e-6, 2e-6").contains("Ascending"));
    assert!(message("emissivity = 1, 0.5, 1\nbands = 3e-6").contains("2 comma-separated"));
    assert!(message("emissivity = 1\nweights = 0.3, 0.3").contains("0.600 instead of 1"));
    let text = "[geometry]\nrectangle = 0, 0, 1, 1\naxisymmetric\n[mesh]\ndivisions = 2, 2\n[material.m]\nconductivity = 1\n[heat]\n[radiation.g]\nabsorption = 1\nemissivity = 1\n[radiation.g.x_max]\nsymmetry";
    let error = Simulation::new(text, Path::new(""), &[]).err();
    assert!(error.unwrap().to_string().contains("perpendicular"));
    assert!(message("emissivity = 1\nmirror_x = 0").contains("Not compatible"));
    assert!(message("emissivity = 1\n[radiation.g.x_max]").contains("without effect"));
}
