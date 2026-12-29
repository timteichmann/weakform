//! Liquids that evaporate and vapor that condenses, compared with sharp interfaces.

use std::path::Path;

use weakform_model::Simulation;

fn solve(text: &str) -> Vec<f64> {
    let mut simulation = Simulation::new(text, Path::new(""), &[]).unwrap();
    let (solutions, _) = simulation.run(None, |_| ()).unwrap();
    let results = simulation.results(&solutions[0].state).unwrap();
    results.into_iter().map(|(_, value)| value).collect()
}

fn assert_close(value: f64, exact: f64, tolerance: f64) {
    let error = (value / exact - 1.0).abs();
    assert!(
        error < tolerance,
        "{value:e} instead of {exact:e}: {error:.1e}"
    );
}

/// A channel with a liquid of density 10 and a vapor of density 1.
const CHANNEL: &str = "
    [geometry]
    rectangle = 0, 0, 1, 0.04
    [mesh]
    divisions = 50, 2
    [flow.x_min]
    velocity = 0, 0
    [flow.sides]
    boundaries = y_min, y_max
    velocity = free, 0
    [flow.x_max]
    pressure = 0
    ";

/// A film of vapor grows at a hot wall and pushes the liquid away.
#[test]
fn a_film_of_vapor_grows() {
    for method in ["", "order = 1", "method = volumes"] {
        let results = solve(&format!(
            "{CHANNEL}
            [material.water]
            density = 1 + 9*phase
            viscosity = 0.1
            conductivity = 1
            heat_capacity = 1
            [phases]
            surface_tension = 0.1
            thickness = 0.04
            speed = 0.5
            distance = x - 0.3
            boiling_temperature = 1
            evaporation_heat = 10
            [flow]
            {method}
            [heat]
            initial = 1 + max(0, 1 - x/0.3)
            [heat.x_min]
            temperature = 2
            [study]
            end = 1.5
            tolerance = 2e-3
            [results]
            film = integral: (1 - phase)/0.04
            speed = average(x_max): vx
            "
        ));
        // By finite differences on a mesh that follows a sharp interface
        assert_close(results[0], 0.6168, 0.01);
        assert_close(results[1], 0.9 * 0.15696, 0.02);
    }
}

/// The masses are balanced in both directions.
#[test]
fn evaporation_and_condensation_conserve_the_mass() {
    // Either phase can be the vapor.
    for (rate, density, distance, method) in [
        (0.5, "1 + 9*phase", "0.3 - x", ""),
        (0.5, "10 - 9*phase", "x - 0.3", "order = 1"),
        (-0.5, "1 + 9*phase", "0.3 - x", "method = volumes"),
    ] {
        let results = solve(&format!(
            "{CHANNEL}
                [material.water]
                density = {density}
                viscosity = 0.1
                [phases]
                surface_tension = 0.1
                thickness = 0.04
                speed = 0.2
                distance = {distance}
                evaporation = {rate}
                [flow]
                {method}
                [study]
                end = 1
                tolerance = 2e-3
                [results]
                mass = integral: ({density})/0.04
                speed = average(x_max): vx
                evaporated = integral: evaporation/0.04
                "
        ));
        let change = -rate * (1.0 - 0.1);
        // The liquid loses what the vapor carries out, at rest at the wall
        let start = 10.0 * 0.3 + 0.7;
        assert_close(results[0] - start, change, 0.005);
        assert_close(results[1], rate * (1.0 - 0.1), 0.005);
        assert_close(results[2], rate, 0.005);
    }
}

/// Vapor a thousand times lighter than its liquid blows away none of it.
#[test]
fn light_vapor_leaves_the_liquid_behind() {
    for method in ["", "order = 1", "method = volumes"] {
        let channel = CHANNEL.replace("50, 2", "100, 2");
        let results = solve(&format!(
            "{channel}
            [material.water]
            density = 1 + 999*phase
            viscosity = 0.1
            [phases]
            surface_tension = 0.1
            thickness = 0.04
            speed = 0.2
            distance = 0.3 - x
            evaporation = 0.5
            [flow]
            {method}
            [study]
            end = 1
            tolerance = 2e-3
            [results]
            liquid = integral: phase/0.04
            speed = average(x_max): vx
            "
        ));
        assert_close(results[0], 0.2995, 0.002);
        assert_close(results[1], 0.5 * (1.0 - 1e-3), 0.005);
    }
}

/// Vapor diffuses from a liquid through a gas and carries itself along.
#[test]
fn a_liquid_dries() {
    let results = solve(&format!(
        "{CHANNEL}
        [material.water]
        density = 1 + 999*phase
        viscosity = 1
        diffusivity = 1 - 0.9999*phase
        [phases]
        surface_tension = 1
        thickness = 0.04
        speed = 1
        distance = 0.5 - x
        saturation = 1
        vapor = steam
        molar_mass = 0.1
        [species]
        names = steam
        [species.x_max]
        concentration = 0
        [flow]
        [study]
        end = 2
        tolerance = 2e-3
        [results]
        rate = integral: evaporation/0.04
        "
    ));
    // The molar flux of the steam in the flow that it makes itself, over a distance of 0.5
    assert_close(results[0], -2.0 * f64::ln(1.0 - 0.1), 0.01);
}

/// A bubble in a liquid that is too hot grows with the root of the time.
#[test]
fn a_bubble_grows() {
    const GROWTH: f64 = 0.6;
    /// The part of the excess of the temperature that is missing outside of the bubble.
    fn missing(place: f64) -> f64 {
        let slope = |x: f64| {
            let growth = 2.0 * 0.9 * GROWTH.powi(3);
            (-x * x - growth / x).exp() / (x * x)
        };
        let step = (8.0 - place) / 2000.0;
        let values = (0..2000).map(|i| slope(place + (f64::from(i) + 0.5) * step) * step);
        values.sum::<f64>()
    }
    let all = missing(GROWTH);
    // The radius is 2 growth sqrt(diffusivity time).
    let time = |radius: f64| (radius / (2.0 * GROWTH)).powi(2) / 0.1;
    let slope = (-GROWTH * GROWTH - 1.8 * GROWTH * GROWTH).exp() / (GROWTH * GROWTH);
    let heat = slope / (2.0 * GROWTH * 0.1 * all);
    let radii = (0..=40).map(|i| 0.3 + 1.5 * f64::from(i) / 40.0);
    let points = radii.map(|radius| {
        let value = 1.0 - missing(GROWTH * radius / 0.3) / all;
        (radius, value)
    });
    let (radii, values): (Vec<_>, Vec<_>) = points
        .map(|(radius, value)| (radius.to_string(), value.to_string()))
        .unzip();
    let results = solve(&format!(
        "
        [geometry]
        axisymmetric
        rectangle = 0, 0, 1.2, 1.2
        [mesh]
        divisions = 24, 24
        [table.start]
        x = {}
        y = {}
        [material.water]
        density = 10 - 9*phase
        viscosity = 0.1
        conductivity = 1
        heat_capacity = 1
        [phases]
        surface_tension = 0.1
        thickness = 0.08
        speed = 0.2
        distance = 0.3 - sqrt(r^2 + z^2)
        boiling_temperature = 0
        evaporation_heat = {heat}
        [flow]
        [flow.axis]
        boundaries = x_min
        velocity = 0, free
        [flow.bottom]
        boundaries = y_min
        velocity = free, 0
        [flow.out]
        boundaries = x_max, y_max
        pressure = 0
        [heat]
        initial = start(sqrt(r^2 + z^2))
        [study]
        end = {}
        tolerance = 5e-3
        [results]
        volume = integral: phase
        ",
        radii.join(", "),
        values.join(", "),
        time(0.5) - time(0.3),
    ));
    let radius = (results[0] * 1.5 / std::f64::consts::PI).cbrt();
    assert_close(radius, 0.5, 0.02);
}

/// What is missing for a law of evaporation is named.
#[test]
fn incomplete_evaporation_is_explained() {
    for (entries, message) in [
        ("boiling_temperature = 1", "[heat] required"),
        ("evaporation_heat = 1", "\"evaporation\""),
        ("saturation = 1", "\"vapor\""),
        ("saturation = 1\nvapor = steam", "[species] required"),
        ("saturation = 1\nevaporation = 1", "Not compatible"),
        ("evaporation = 1", "\"density\" must differ"),
    ] {
        let text = format!(
            "{CHANNEL}
            [material.water]
            density = 1
            viscosity = 1
            [phases]
            surface_tension = 1
            thickness = 0.04
            speed = 1
            distance = 0.5 - x
            {entries}
            [flow]
            [study]
            end = 1
            "
        );
        let error = Simulation::new(&text, Path::new(""), &[]).err().unwrap();
        assert!(error.to_string().contains(message), "{entries}: {error}");
    }
}
