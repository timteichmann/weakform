//! Light that is refracted, reflected and absorbed, compared with exact solutions.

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

/// A plate of glass moves a beam to the side, and both of its surfaces reflect.
#[test]
fn light_passes_a_plate() {
    let results = solve(
        "
        [geometry]
        rectangle = 0, 0, 3, 2
        [domains]
        before = 0, 0, 1, 2
        glass = 1, 0, 2, 2
        after = 2, 0, 3, 2
        [mesh]
        divisions = 12, 8
        [material.air]
        domains = before, after
        refractive_index = 1
        [material.glass]
        domains = glass
        refractive_index = 1.5
        [rays.straight]
        [rays.straight.lamp]
        position = 0, 1
        direction = 1, 0
        power = 2
        [rays.inclined]
        [rays.inclined.lamp]
        position = 0, 0.1
        direction = 1, 0.5
        power = 1
        [results]
        passed = arriving(x_max): straight
        returned = arriving(x_min): straight
        power = arriving(x_max): inclined
        height = arriving(x_max): inclined*y
        slope = arriving(x_max): inclined_ky
        ",
    );
    // All reflections inside of the plate together
    let part = f64::powi(0.5 / 2.5, 2);
    assert_close(results[0], 2.0 * (1.0 - part) / (1.0 + part), 1e-4);
    assert_close(results[1], 2.0 * 2.0 * part / (1.0 + part), 2e-3);
    let sin = 0.5 / 1.25_f64.sqrt();
    assert_close(results[4] / results[2], sin, 1e-9);
    // The first beam has almost all of the power
    let within = sin / 1.5;
    let height = 0.1 + 2.0 * 0.5 + within / (1.0 - within * within).sqrt();
    assert_close(results[3] / results[2], height, 1e-2);
}

/// A graded index bends light to a cosine.
#[test]
fn light_oscillates_in_a_fiber() {
    let results = solve(
        "
        [geometry]
        rectangle = -0.5, 0, 0.5, 4
        [mesh]
        size = 0.12
        [material.glass]
        refractive_index = 1.6*sqrt(1 - x^2)
        [rays.light]
        [rays.light.lamp]
        position = 0.3, 0
        direction = 0, 1
        power = 1
        [results]
        place = arriving(y_max): light*x
        time = arriving(y_max): light*t
        ",
    );
    let along = 1.6 * (1.0 - 0.09_f64).sqrt();
    let phase = 1.6 * 4.0 / along;
    assert_close(results[0], 0.3 * phase.cos(), 1e-4);
    // The mean of the squared index on the way divided by its constant component
    let mean = 0.09 * (0.5 + (2.0 * phase).sin() / (4.0 * phase));
    let time = 1.6 * 1.6 * (1.0 - mean) * 4.0 / along / 299_792_458.0;
    assert_close(results[1], time, 1e-5);
}

/// The normals of curved surfaces are those of circles, not of the sides of triangles.
#[test]
fn a_rod_of_glass_is_a_lens() {
    let results = solve(
        "
        [geometry]
        [sketch]
        a = point -2, -1.5
        b = point 2, -1.5
        c = point 2, 1.5
        d = point -2, 1.5
        bottom = line a, b
        right = line b, c
        top = line c, d
        left = line d, a
        rim = circle 0, 0, 1
        air = domain bottom, right, top, left; rim
        glass = domain rim
        [mesh]
        size = 0.2
        [material.air]
        domains = air
        refractive_index = 1
        [material.glass]
        domains = glass
        refractive_index = 1.5
        [rays.light]
        [rays.light.lamp]
        position = -2, 0.5
        direction = 1, 0
        power = 1
        [rays.light.rim]
        coating = 0
        [results]
        power = arriving(right): light
        slope = arriving(right): light_ky
        height = arriving(right): light*y
        ",
    );
    assert_close(results[0], 1.0, 1e-9);
    let (outside, inside) = (0.5_f64.asin(), (0.5_f64 / 1.5).asin());
    let turned = 2.0 * (outside - inside);
    assert_close(results[1], -turned.sin(), 1e-3);
    // It leaves the circle where it has turned around the center by both angles
    let angle: f64 = std::f64::consts::PI - outside - (std::f64::consts::PI - 2.0 * inside);
    let height = angle.sin() - (2.0 - angle.cos()) * turned.tan();
    assert_close(results[2], height, 2e-3);
}

/// Light that cannot leave a dense medium.
#[test]
fn light_is_reflected_completely() {
    let results = solve(
        "
        [geometry]
        rectangle = 0, 0, 4, 3
        [domains]
        below = 0, 0, 4, 1
        core = 0, 1, 4, 2
        above = 0, 2, 4, 3
        [mesh]
        divisions = 8, 6
        [material.air]
        domains = below, above
        refractive_index = 1
        [material.glass]
        domains = core
        refractive_index = 1.5
        [rays.light]
        [rays.light.lamp]
        position = 0, 1.5
        direction = 1, 1
        power = 1
        [results]
        core = arriving(x_max): light
        ",
    );
    assert_close(results[0], 1.0, 1e-12);
}

/// The power of a beam becomes heat in a grey body, at a mirror and in what is behind.
#[test]
fn light_heats() {
    let results = solve(
        "
        [geometry]
        rectangle = 0, 0, 3, 1
        [domains]
        filter = 0, 0, 1, 1
        gap = 1, 0, 2, 1
        wall = 2, 0, 3, 1
        [mesh]
        divisions = 30, 4
        [material.filter]
        domains = filter
        refractive_index = 1
        absorption = 2
        conductivity = 1
        [material.air]
        domains = gap
        refractive_index = 1
        [material.wall]
        domains = wall
        conductivity = 1
        [heat]
        domains = filter, wall
        [heat.x_min]
        temperature = 0
        [heat.x_max]
        temperature = 0
        [rays.sun]
        [rays.sun.x_min]
        intensity = 3
        [results]
        filter = reaction(x_min): T
        wall = reaction(x_max): T
        absorbed = integral(filter): sun_absorbed
        mean = average(gap): sun
        ",
    );
    let left = 3.0 * f64::exp(-2.0);
    assert_close(results[0], -(3.0 - left), 1e-6);
    assert_close(results[1], -left, 1e-6);
    assert_close(results[2], 3.0 - left, 1e-6);
    // The intensity is a mean around each vertex, also next to the filter.
    assert_close(results[3], left, 1e-2);
}

/// Absorption and refraction that depend on the temperature that light itself causes.
#[test]
fn warm_glass_absorbs_more() {
    let results = solve(
        "
        [geometry]
        rectangle = 0, 0, 1, 0.2
        [mesh]
        divisions = 40, 2
        [material.glass]
        refractive_index = 1.5 + 0.1*T
        absorption = 0.5*(1 + T)
        conductivity = 1
        [heat]
        [heat.x_min]
        temperature = 0
        [heat.x_max]
        temperature = 0
        [rays.laser]
        [rays.laser.x_min]
        intensity = 2
        [rays.laser.y_min]
        mirror = 1
        [rays.laser.y_max]
        mirror = 1
        [results]
        heat = reaction(x_min, x_max): T
        passed = arriving(x_max): laser
        middle = at(0.5, 0.1): T
        ",
    );
    // Without a dependence on y, by finite differences
    let count = 2000_usize;
    let step = 1.0 / count as f64;
    let mut temperature = vec![0.0_f64; count + 1];
    let mut left = 0.0;
    for _ in 0..60 {
        let mut power = vec![2.0];
        for pair in temperature.windows(2) {
            let absorption = 0.5 * (1.0 + (pair[0] + pair[1]) / 2.0);
            power.push(power[power.len() - 1] * f64::exp(-absorption * step));
        }
        left = power[count];
        // The flux of heat is what light has lost, apart from a constant
        let mut sums = vec![0.0];
        for pair in power.windows(2) {
            sums.push(sums[sums.len() - 1] + (pair[0] + pair[1]) / 2.0 * step);
        }
        for (i, value) in temperature.iter_mut().enumerate() {
            *value = sums[i] - sums[count] * i as f64 * step;
        }
    }
    assert_close(results[1], 0.2 * left, 1e-4);
    assert_close(-results[0], 0.2 * (2.0 - left), 1e-4);
    assert_close(results[2], temperature[count / 2], 1e-3);
}

/// A pulse heats a body without losses.
#[test]
fn a_pulse_heats_in_time() {
    let results = solve(
        "
        [geometry]
        rectangle = 0, 0, 1, 1
        [mesh]
        divisions = 10, 10
        [material.body]
        refractive_index = 1
        absorption = 1 + 0.2*T
        conductivity = 1
        density = 1
        heat_capacity = 1
        [heat]
        [rays.laser]
        pulse = sin(pi*t)^2
        [rays.laser.x_min]
        intensity = 1
        [rays.laser.x_max]
        absorbs
        [study]
        end = 1
        tolerance = 1e-4
        [results]
        heat = integral: T
        after = arriving(x_max): laser
        ",
    );
    // All of the light becomes heat, some of it at the end of its way.
    assert_close(results[0], 0.5, 1e-3);
    assert!(results[1].abs() < 1e-9);
}

#[test]
fn mistakes_are_explained() {
    let message = |old: &str, new: &str| {
        let text = "
        [geometry]
        rectangle = 0, 0, 1, 1
        [mesh]
        divisions = 2, 2
        [material.glass]
        refractive_index = 1.5
        [rays.light]
        [rays.light.lamp]
        position = 0, 0.5
        direction = 1, 0
        power = 1
        ";
        let text = text.replace(old, new);
        let result = Simulation::new(&text, Path::new(""), &[]).and_then(|mut simulation| {
            simulation.run(None, |_| ())?;
            Ok(())
        });
        result.map_or_else(|error| error.message, |()| String::new())
    };
    assert_eq!(message("", ""), "");
    let text = message("direction = 1, 0", "");
    assert!(text.contains("\"direction\" required"), "{text}");
    let text = message("refractive_index = 1.5", "conductivity = 1");
    assert!(text.contains("\"refractive_index\""), "{text}");
    let text = message("power = 1", "");
    assert!(text.contains("power, intensity"), "{text}");
}
