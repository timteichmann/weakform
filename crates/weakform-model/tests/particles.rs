//! Particles that fly through fields and change them, compared with exact solutions.

use std::f64::consts::PI;
use std::path::Path;

use weakform_model::Simulation;

const CHARGE: f64 = 1.602_176_634e-19;
const MASS: f64 = 9.109_383_713_9e-31;
const VACUUM: f64 = 8.854_187_818_8e-12;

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

/// An irregular mesh of triangles, which a parabola passes without any error.
#[test]
fn an_electron_between_plates() {
    let results = solve(&format!(
        "
        [geometry]
        [sketch]
        a = point 0, 0
        b = point 0.1, 0
        c = point 0.1, 0.02
        d = point 0, 0.02
        bottom = line a, b
        right = line b, c
        top = line c, d
        left = line d, a
        gap = domain bottom, right, top, left
        [mesh]
        size = 0.004
        [electric]
        kind = static
        [electric.bottom]
        potential = 0
        [electric.top]
        potential = 20
        [particles.electrons]
        mass = {MASS}
        charge = {}
        [particles.electrons.gun]
        position = 0, 0.005
        rate = 1
        velocity = 1e7, 0
        [results]
        height = arriving(right): electrons*y
        time = arriving(right): electrons*t
        speed = arriving(right): electrons_vy
        lost = arriving(top, bottom, left): electrons
        ",
        -CHARGE
    ));
    let acceleration = CHARGE / MASS * 20.0 / 0.02;
    assert_close(results[0], 0.005 + acceleration / 2.0 * 1e-16, 1e-6);
    assert_close(results[1], 1e-8, 1e-6);
    assert_close(results[2], acceleration * 1e-8, 1e-6);
    assert_eq!(results[3], 0.0);
}

/// Half a circle in a plane, and part of one around an axis that it does not surround.
#[test]
fn circles_in_a_magnetic_field() {
    let results = solve(
        "
        [geometry]
        rectangle = 0, 0, 2, 0.6
        [mesh]
        divisions = 20, 6
        [particles.ions]
        mass = 2
        charge = 1
        magnetic_field = 0, 0, 4
        [particles.ions.source]
        position = 0.9, 0
        rate = 3
        velocity = 0, 1
        [results]
        place = arriving(y_min): ions*x
        time = arriving(y_min): ions*t
        ",
    );
    assert_close(results[0], 3.0 * 1.9, 1e-6);
    assert_close(results[1], 3.0 * PI / 2.0, 1e-6);

    let results = solve(
        "
        [geometry]
        rectangle = 0, 0, 2, 3
        axisymmetric
        [mesh]
        divisions = 8, 12
        [particles.ions]
        mass = 2
        charge = 1
        magnetic_field = 0, 4, 0
        [particles.ions.source]
        position = 1, 0
        rate = 1
        velocity = 0.3, 1.5, 0.8
        [results]
        radius = arriving(y_max): ions*r
        turning = arriving(y_max): ions_vphi
        ",
    );
    // The same in a plane at right angles to the axis: x = r and y along phi at the start
    let (mut velocity, rate) = ([0.3, 0.8], 2.0);
    let angle: f64 = -rate * 3.0 / 1.5;
    let center = [1.0 + velocity[1] / rate, -velocity[0] / rate];
    let (sin, cos) = angle.sin_cos();
    let start = [1.0 - center[0], -center[1]];
    let place = [
        center[0] + cos * start[0] - sin * start[1],
        center[1] + sin * start[0] + cos * start[1],
    ];
    velocity = [
        cos * velocity[0] - sin * velocity[1],
        sin * velocity[0] + cos * velocity[1],
    ];
    let radius = f64::hypot(place[0], place[1]);
    assert_close(results[0], radius, 1e-5);
    let turning = (place[0] * velocity[1] - place[1] * velocity[0]) / radius;
    assert_close(results[1], turning, 1e-5);
}

/// Electrons that start at rest repel those behind them, with half of the largest current.
#[test]
fn a_current_through_vacuum() {
    let (gap, voltage) = (0.01, 100.0);
    let largest =
        4.0 / 9.0 * VACUUM * (2.0 * CHARGE / MASS).sqrt() * f64::powf(voltage, 1.5) / gap / gap;
    let current = largest / 2.0;
    let results = solve(&format!(
        "
        [geometry]
        interval = 0, {gap}
        [mesh]
        divisions = 200
        [electric]
        kind = static
        [electric.x_min]
        potential = 0
        [electric.x_max]
        potential = {voltage}
        [particles.electrons]
        mass = {MASS}
        charge = {}
        [particles.electrons.x_min]
        current = {current}
        speed = 1
        count = 1
        [results]
        middle = at({}): V
        current = arriving(x_max): electrons
        energy = arriving(x_max): electrons_energy
        ",
        -CHARGE,
        gap / 2.0
    ));
    // The square of the field grows with the root of the potential.
    let factor = 4.0 * current / VACUUM * (MASS / (2.0 * CHARGE)).sqrt();
    let way = |start: f64, end: f64| {
        // With the fourth root of the potential, nothing is singular.
        let count = 2000;
        let end = end.powf(0.25);
        let step = end / f64::from(count);
        let parts = (0..count).map(|i| {
            let root = (f64::from(i) + 0.5) * step;
            4.0 * root.powi(3) / (start * start + factor * root * root).sqrt() * step
        });
        parts.sum::<f64>()
    };
    let bisect = |mut range: [f64; 2], is_high: &dyn Fn(f64) -> bool| {
        for _ in 0..60 {
            let middle = (range[0] + range[1]) / 2.0;
            range[usize::from(is_high(middle))] = middle;
        }
        range[0]
    };
    let start = bisect([0.0, voltage / gap], &|field| way(field, voltage) < gap);
    let middle = bisect([0.0, voltage], &|potential| {
        way(start, potential) > gap / 2.0
    });
    assert_close(results[0], middle, 1e-3);
    assert_close(results[1], current / CHARGE, 1e-9);
    assert_close(results[2], current / CHARGE * CHARGE * voltage, 1e-5);
}

/// In time, the stream belongs to the fields of each moment, also close to the largest current.
#[test]
fn a_current_follows_the_voltage() {
    let model = |study: &str, voltage: &str| {
        let largest = 4.0 / 9.0 * VACUUM * (2.0 * CHARGE / MASS).sqrt() * 1e3 / 1e-4;
        solve(&format!(
            "
            [geometry]
            interval = 0, 0.01
            [mesh]
            divisions = 100
            [electric]
            kind = static
            [electric.x_min]
            potential = 0
            [electric.x_max]
            potential = {voltage}
            [particles.electrons]
            mass = {MASS}
            charge = {}
            [particles.electrons.x_min]
            current = {}
            speed = 1
            count = 1
            {study}
            [results]
            middle = at(0.005): V
            ",
            -CHARGE,
            0.9 * largest
        ))[0]
    };
    let rest = model("", "100");
    let study = "[study]\nend = 1\nstep = 0.2";
    assert_close(model(study, "300 - 200*t"), rest, 1e-4);
}

/// The kinetic energy of fast electrons, and the heat where they arrive.
#[test]
fn a_beam_heats_its_target() {
    let results = solve(&format!(
        "
        [geometry]
        rectangle = 0, 0, 0.02, 0.01
        [domains]
        vacuum = 0, 0, 0.01, 0.01
        target = 0.01, 0, 0.02, 0.01
        [mesh]
        divisions = 20, 10
        [material.target]
        conductivity = 100
        [electric]
        kind = static
        domains = vacuum
        [electric.x_min]
        potential = 0
        [electric.vacuum/target]
        potential = 1e5
        [heat]
        domains = target
        [heat.x_max]
        temperature = 300
        [particles.electrons]
        domains = vacuum
        mass = {MASS}
        charge = {}
        relativistic
        [particles.electrons.x_min]
        current = 1e-9
        [results]
        heat = reaction(x_max): T
        speed = arriving(vacuum/target): electrons_speed
        number = arriving(vacuum/target): electrons
        heating = arriving(vacuum/target): electrons_energy
        ",
        -CHARGE
    ));
    let light: f64 = 299_792_458.0;
    let growth = 1.0 + CHARGE * 1e5 / (MASS * light * light);
    let speed = light * (1.0 - 1.0 / (growth * growth)).sqrt();
    assert_close(results[1] / results[2], speed, 1e-5);
    assert_close(results[3], 1e-9 * 1e5, 1e-5);
    assert_close(results[0], -1e-9 * 1e5, 1e-5);
}

/// Drops of water fall through air as fast as the friction allows, and the air has to carry
/// their weight.
#[test]
fn drops_fall_through_air() {
    let results = solve(
        "
        [geometry]
        rectangle = 0, 0, 0.1, 0.4
        [mesh]
        divisions = 4, 16
        [material.air]
        density = 1.2
        viscosity = 1.8e-5
        [flow]
        [flow.x_min]
        velocity = 0, free
        [flow.x_max]
        velocity = 0, free
        [flow.y_min]
        velocity = 0, 0
        [flow.y_max]
        pressure = 0
        [particles.drops]
        diameter = 2e-4
        density = 1000
        gravity = 0, -9.81
        [particles.drops.y_max]
        rate = 1e4
        speed = 0.7
        [particles.drops.x_min]
        bounce = 1
        [results]
        speed = arriving(y_min): drops_vy
        number = arriving(y_min): drops
        pressure = average(y_min): p
        time = arriving(y_min): drops*t
        ",
    );
    let (diameter, density, viscosity) = (2e-4, 1.2, 1.8e-5);
    let weight = PI / 6.0 * f64::powi(diameter, 3) * (1000.0 - density) * 9.81;
    let mut speed: f64 = 0.5;
    for _ in 0..200 {
        let number: f64 = density * speed * diameter / viscosity;
        let factor = 1.0 + 0.15 * number.powf(0.687);
        speed = 0.5 * (speed + weight / (3.0 * PI * viscosity * diameter * factor));
    }
    assert_close(results[1], 1e4, 1e-9);
    assert_close(results[0] / results[1], -speed, 2e-3);
    // What the drops have not gained as momentum presses on the ground.
    let mass = PI / 6.0 * f64::powi(diameter, 3) * 1000.0;
    let gained = mass * (speed - 0.7) * 1e4;
    let force = weight * results[3] - gained;
    assert_close(results[2] * 0.1, force, 1e-3);
}

/// With the reflection of a part of the speed, a ball comes to rest at a known height.
#[test]
fn a_ball_bounces() {
    let results = solve(
        "
        [geometry]
        shapes = room
        [shape.room]
        box = 0, 0, 0, 1, 1, 1
        [mesh]
        size = 0.3
        [heat]
        [heat.room_z_min]
        temperature = 0
        [material.air]
        conductivity = 1
        [particles.balls]
        mass = 1
        gravity = 0, 0, -10
        [particles.balls.throw]
        position = 0, 0.4, 0.8
        velocity = 1.6, 0, 0
        rate = 1
        [particles.balls.room_z_min]
        bounce = 0.5
        [results]
        height = arriving(room_x_max): balls*z
        side = arriving(room_x_max): y*balls
        time = arriving(room_x_max): balls*t
        heat = reaction(room_z_min): T
        ",
    );
    let fall = f64::sqrt(2.0 * 0.8 / 10.0);
    let rest = 1.0 / 1.6 - fall;
    let height = 2.0 * rest - 5.0 * rest * rest;
    assert_close(results[0], height, 1e-6);
    assert_close(results[1], 0.4, 1e-6);
    assert_close(results[2], 1.0 / 1.6, 1e-6);
    // The energy that the ball loses on the floor, and what it has left at the other wall
    let left = (1.6 * 1.6 + f64::powi(2.0 - 10.0 * rest, 2)) / 2.0;
    assert_close(results[3], -6.0 - left, 1e-6);
}

/// What leaves a hot surface has a mean energy of 2 kT, and the energy at each angle within a
/// cone is the same.
#[test]
fn directions_and_speeds_at_the_source() {
    let results = solve(
        "
        [geometry]
        box = 0, 0, 0, 1, 1, 1
        [mesh]
        divisions = 2, 2, 2
        [particles.atoms]
        mass = 1e-26
        [particles.atoms.x_min]
        flux = 6*x + 6*y
        temperature = 1000
        count = 4000
        [particles.beam]
        mass = 1
        [particles.beam.tip]
        position = 0, 0.5, 0.5
        velocity = 1, 0, 0
        spread = 20
        count = 1000
        rate = 1
        [results]
        released = arriving(x_max, y_min, y_max, z_min, z_max): atoms
        energy = arriving(x_max, y_min, y_max, z_min, z_max): atoms_energy
        along = arriving(x_max): beam_vx
        across = arriving(x_max): beam_vy^2 + beam_vz^2
        up = arriving(x_max): beam_vy
        ",
    );
    assert_close(results[0], 3.0, 1e-2);
    assert_close(results[1] / results[0], 2.0 * 1.380_649e-23 * 1000.0, 2e-2);
    let cos = 20_f64.to_radians().cos();
    assert_close(results[2], (1.0 + cos) / 2.0, 1e-3);
    let square = (1.0 + cos + cos * cos) / 3.0;
    assert_close(results[3], 1.0 - square, 1e-2);
    assert!(results[4].abs() < 1e-2);
}

#[test]
fn plots_show_the_ways() {
    let text = "
        [geometry]
        rectangle = 0, 0, 1, 1
        [mesh]
        size = 0.2
        [heat]
        initial = 1
        [material.air]
        conductivity = 1
        [heat.x_min]
        temperature = 0
        [heat.x_max]
        temperature = 1
        [particles.dust]
        # Too light to heat the wall
        mass = 1e-12
        gravity = 0, -2
        [particles.dust.start]
        position = 0, 1
        velocity = 1, 0
        rate = 1
        [plot.ways]
        color = T
        tracks = dust
        ";
    let mut simulation = Simulation::new(text, Path::new(""), &[]).unwrap();
    simulation.write_no_files();
    let (solutions, _) = simulation.run(None, |_| ()).unwrap();
    let pictures = simulation.pictures(&solutions[0].state).unwrap();
    let weakform_render::Picture::Scene(scene) = &pictures[0] else {
        panic!("no scene");
    };
    assert_eq!(scene.streamlines.len(), 1);
    for ([x, y, _], value) in &scene.streamlines[0] {
        let errors = [y - (1.0 - x * x), value - x];
        assert!(
            errors.iter().all(|error| error.abs() < 1e-6),
            "{x} {errors:?}"
        );
    }
}

#[test]
fn mistakes_are_explained() {
    let message = |changes: &[(&str, &str)]| {
        let mut text = "
        [geometry]
        rectangle = 0, 0, 1, 1
        [mesh]
        divisions = 2, 2
        [particles.dust]
        mass = 1
        [particles.dust.x_min]
        rate = 1
        speed = 1
        [particles.dust.y_min]
        bounce = 1
        "
        .to_owned();
        for (old, new) in changes {
            text = text.replace(old, new);
        }
        let result = Simulation::new(&text, Path::new(""), &[]).and_then(|mut simulation| {
            simulation.run(None, |_| ())?;
            Ok(())
        });
        result.map_or_else(|error| error.message, |()| String::new())
    };
    assert_eq!(message(&[]), "");
    let text = message(&[("mass = 1", "")]);
    assert!(text.contains("\"mass\" required"), "{text}");
    let text = message(&[("rate = 1", "current = 1")]);
    assert_eq!(text, "current: Requires \"charge\"");
    let text = message(&[("speed = 1", "")]);
    assert!(text.contains("\"longest_time\" required"), "{text}");
    let text = message(&[("bounce = 1", "")]);
    assert!(text.contains("bounce and absorbs"), "{text}");
}
