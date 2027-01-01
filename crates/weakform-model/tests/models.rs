//! Models whose results are known in closed form.

use std::f64::consts::{PI, TAU};
use std::path::Path;

use weakform_model::{Cut, Cutaway, Display, OscillatingResult, Progress, Simulation};
use weakform_render::{Map, Picture, Scene};

fn solve(text: &str) -> Vec<(String, f64)> {
    let mut simulation =
        Simulation::new(text, Path::new(""), &[]).unwrap_or_else(|e| panic!("{e}"));
    let (solutions, _) = simulation
        .run(None, |_| ())
        .unwrap_or_else(|e| panic!("{e}"));
    simulation.results(&solutions[0].state).unwrap()
}

fn find(results: &[(String, f64)], name: &str) -> f64 {
    results.iter().find(|(n, _)| n == name).unwrap().1
}

fn check(results: &[(String, f64)], name: &str, expected: f64, tolerance: f64) {
    let value = find(results, name);
    println!("{name}: {value} instead of {expected}, limit {tolerance}");
    assert!(
        (value - expected).abs() <= tolerance * expected.abs(),
        "{name}: {value} instead of {expected}"
    );
}

fn check_close(value: f64, expected: f64, tolerance: f64) {
    check(&[(String::new(), value)], "", expected, tolerance);
}

#[test]
fn heat_through_two_layers() {
    let results = solve(
        "
        [geometry]
        interval = 0, 3
        [domains]
        left_layer = 0, 1
        right_layer = 1, 3
        [mesh]
        divisions = 6
        [material.a]
        domains = left_layer
        conductivity = 2
        [material.b]
        domains = right_layer
        conductivity = 1
        [heat]
        [heat.x_min]
        temperature = 100
        [heat.x_max]
        temperature = 0
        [results]
        interface = at(1): T
        inflow = reaction(x_min): T
        flux = integral(left_layer/right_layer): qx*nx
        ",
    );
    // Thermal resistances of 0.5 and 2.
    check(&results, "interface", 80.0, 1e-9);
    check(&results, "inflow", 40.0, 1e-9);
    check(&results, "flux", 40.0, 1e-9);
}

#[test]
fn materials_can_wait_for_their_use() {
    let results = solve(
        "[geometry]
        interval = 0, 1
        [material.used]
        conductivity = 2
        [material.spare]
        domains =
        conductivity = 5
        [heat]
        [heat.x_min]
        temperature = 10
        [heat.x_max]
        temperature = 0
        [results]
        flow = integral(x_min): qx",
    );
    check(&results, "flow", 20.0, 1e-9);
}

#[test]
fn current_heats_a_plate_that_is_clamped() {
    let results = solve(
        "
        [parameters]
        voltage = 0.2
        [geometry]
        rectangle = 0, 0, 1, 0.1
        [mesh]
        divisions = 20, 2
        [material.metal]
        electrical_conductivity = 1e4
        conductivity = 10
        youngs_modulus = 1e9
        poisson_ratio = 0.3
        expansion = 1e-5
        [electric]
        kind = currents
        [electric.x_min]
        potential = voltage
        [electric.x_max]
        potential = 0
        [heat]
        [heat.ends]
        boundaries = x_min, x_max
        temperature = 300
        [solid]
        out_of_plane = stress
        reference_temperature = 300
        [solid.ends]
        boundaries = x_min, x_max
        displacement = 0, free
        [solid.y_min]
        displacement = free, 0
        [results]
        hottest = max: T
        current = reaction(x_min): V
        force = reaction(x_max): ux
        ",
    );
    check(&results, "hottest", 300.0 + 1e4 * 0.04 / (8.0 * 10.0), 1e-9);
    check(&results, "current", 1e4 * 0.2 * 0.1, 1e-9);
    // The mean temperature rise is two thirds of the largest.
    check(
        &results,
        "force",
        -1e9 * 1e-5 * (2.0 / 3.0 * 5.0) * 0.1,
        0.01,
    );
}

#[test]
fn magnetic_field_of_a_wire() {
    let results = solve(
        "
        [parameters]
        radius = 0.01
        [geometry]
        [sketch]
        surface = circle 0, 0, radius
        outside = circle 0, 0, 10*radius
        wire = domain surface
        air = domain outside; surface
        [mesh]
        size = 0.005
        max_angle = 0.15
        [magnetic]
        [magnetic.outside]
        insulated
        [magnetic.wire]
        current_density = 1e6
        [results]
        near = average(surface): B
        far = at(0.05, 0): By
        ",
    );
    let current = 1e6 * PI * 1e-4;
    check(
        &results,
        "near",
        4e-7 * PI * current / (2.0 * PI * 0.01),
        0.02,
    );
    check(
        &results,
        "far",
        4e-7 * PI * current / (2.0 * PI * 0.05),
        0.02,
    );
}

#[test]
fn flow_through_a_pipe_cools_its_wall() {
    // The wall is heated from outside, and the flow carries all heat away.
    let model = "
        [geometry]
        rectangle = 0, 0, 0.015, 0.1
        axisymmetric
        [domains]
        water = 0, 0, 0.01, 0.1
        wall = 0.01, 0, 0.015, 0.1
        [mesh]
        divisions = 12, 20
        [material.water]
        domains = water
        density = 1000
        viscosity = 0.1
        conductivity = 10
        heat_capacity = 100
        [material.steel]
        domains = wall
        conductivity = 20
        [flow]
        domains = water
        [flow.water/wall]
        wall
        [flow.inlet]
        boundaries = y_min
        pressure = 8
        [flow.outlet]
        boundaries = y_max
        velocity = 0, free
        [flow.inlet_direction]
        boundaries = y_min
        velocity = 0, free
        [heat]
        [heat.y_min]
        temperature = 300
        [heat.x_max]
        flux = 1000
        [results]
        flow_rate = integral(y_max, water): vz
        fastest = max: vz
        carried = integral(y_max, water): 1000*100*vz*(T - 300)
        conducted = reaction(y_min): T
        ";
    let results = solve(model);
    let radius: f64 = 0.01;
    let rate = PI * radius.powi(4) * 8.0 / (8.0 * 0.1 * 0.1);
    check(&results, "flow_rate", rate, 1e-6);
    check(
        &results,
        "fastest",
        8.0 * radius.powi(2) / (4.0 * 0.1 * 0.1),
        1e-6,
    );
    let heating = 1000.0 * 2.0 * PI * 0.015 * 0.1;
    let conducted = results.iter().find(|(n, _)| n == "conducted").unwrap().1;
    check(&results, "carried", heating + conducted, 1e-3);
    assert!(conducted < 0.0);
    // There is no flow in the wall.
    let model = format!("{model}wall_speed = max(wall): speed");
    let simulation = Simulation::new(&model, Path::new(""), &[]);
    let error = simulation.err().unwrap().to_string();
    assert!(error.contains("not defined in the selection"), "{error}");
}

#[test]
fn a_body_cools_down() {
    let directory = std::env::temp_dir().join(format!("weakform-model-{}", std::process::id()));
    std::fs::create_dir(&directory).unwrap();
    let file = |name: &str| directory.join(name).display().to_string();
    let text = format!(
        "
        [geometry]
        interval = 0, 0.001
        [mesh]
        divisions = 2
        [material.all]
        conductivity = 1000
        density = 1000
        heat_capacity = 1
        [heat]
        initial = 400
        [heat.x_max]
        convection = 1, 300
        [study]
        end = 1
        tolerance = 1e-7
        [output]
        file = {}
        interval = 0.25
        table = {}
        [results]
        final = average: T
        ",
        file("cooling.vtu"),
        file("cooling.csv")
    );
    let results = solve(&text);
    check(&results, "final", 300.0 + 100.0 * (-1.0f64).exp(), 1e-5);
    let table = std::fs::read_to_string(file("cooling.csv")).unwrap();
    let first = table.lines().nth(1).unwrap().split(',');
    let first: Vec<f64> = first.map(|value| value.parse().unwrap()).collect();
    assert!(table.starts_with("time,final\n"), "{table}");
    assert!(first[0] == 0.0 && (first[1] - 400.0).abs() < 1e-9);
    let collection = std::fs::read_to_string(file("cooling.pvd")).unwrap();
    assert_eq!(collection.matches("DataSet").count(), 5, "{collection}");
    assert!(directory.join("cooling_0004.vtu").exists());
    std::fs::remove_dir_all(&directory).unwrap();
}

#[test]
fn gas_reaches_the_state_behind_a_shock() {
    // Gas that hits a wall is compressed by a shock running back.
    let results = solve(
        "
        [geometry]
        interval = 0, 1
        [mesh]
        divisions = 200
        [gas]
        heat_capacity_ratio = 1.4
        gas_constant = 287
        initial = 1, 1, 1
        [gas.x_min]
        state = 1, 1, 1
        [study]
        end = 0.4
        step = 0.002
        [results]
        pressure = at(0.95): p
        mass = integral: rho
        ",
    );
    // The shock speed s in the laboratory follows from mass and momentum
    // balance, ρ₂ = ρ₁ (u + s) / s and p₂ = p₁ + ρ₁ u (u + s).
    let g: f64 = 1.4;
    let a = (g + 1.0) / 4.0;
    let relative = a + (a * a + g).sqrt();
    check(&results, "pressure", 1.0 + relative, 0.01);
    check(&results, "mass", 1.4, 1e-6);
}

#[test]
fn gas_has_no_values_elsewhere() {
    // The formula for the density is negative in the solid, which comes first.
    let results = solve(
        "
        [geometry]
        interval = 0, 2
        [mesh]
        divisions = 20
        [domains]
        solid = 0, 1
        room = 1, 2
        [gas]
        domains = room
        order = 1
        heat_capacity_ratio = 1.4
        gas_constant = 1
        initial = x - 0.5, 0, 1
        [study]
        end = 0.1
        [results]
        mass = integral: rho
        density = at(1.75): rho
        ",
    );
    check(&results, "mass", 1.0, 1e-9);
    check(&results, "density", 1.25, 1e-6);
}

#[test]
fn pressure_acts_on_the_side_with_the_physics() {
    // The normal of the interface points out of the first domain, which is not
    // the solid one here.
    let results = solve(
        "
        [geometry]
        interval = 0, 2
        [domains]
        fluid = 0, 1
        body = 1, 2
        [mesh]
        divisions = 4
        [material.body]
        domains = body
        youngs_modulus = 100
        poisson_ratio = 0
        [solid]
        domains = body
        [solid.fluid/body]
        pressure = 5
        [solid.x_max]
        fixed
        [results]
        shift = at(1): ux
        ",
    );
    check(&results, "shift", 0.05, 1e-9);
}

#[test]
fn three_dimensional_field_of_a_current() {
    // Current along x between insulated walls at y = 0 and 1.
    let results = solve(
        "
        [geometry]
        box = 0, 0, 0, 1, 1, 1
        [mesh]
        divisions = 2, 8, 2
        [magnetic]
        [magnetic.conductors]
        boundaries = x_min, x_max, y_min, y_max
        insulated
        [magnetic.domain_1]
        current_density = 1, 0, 0
        [results]
        energy = integral: B^2
        ",
    );
    // The flux density is μ₀ (1/2 - y). The error falls with the square of the
    // mesh size: 4 % for 4 divisions, 1 % for 8 and 0.25 % for 16.
    check(&results, "energy", (4e-7 * PI).powi(2) / 12.0, 0.011);
}

#[test]
fn parameters_can_be_changed() {
    let text = "
        [parameters]
        k = 1
        [geometry]
        interval = 0, 1
        [mesh]
        divisions = 1
        [material.a]
        conductivity = k
        [heat]
        [heat.x_min]
        temperature = 0
        [heat.x_max]
        flux = 6
        [results]
        end = at(1): T
        ";
    let overrides = [("k".to_owned(), 3.0)];
    let mut simulation = Simulation::new(text, Path::new(""), &overrides).unwrap();
    let (solutions, _) = simulation.run(None, |_| ()).unwrap();
    let results = simulation.results(&solutions[0].state).unwrap();
    check(&results, "end", 2.0, 1e-9);
    let unknown = [("q".to_owned(), 3.0)];
    assert!(Simulation::new(text, Path::new(""), &unknown).is_err());
}

#[test]
fn natural_frequencies_and_sweeps() {
    let text = "
        [parameters]
        load = 13/2
        [geometry]
        rectangle = 0, 0, 1, 0.04
        [mesh]
        divisions = 30, 2
        [material.a]
        youngs_modulus = 1e6
        poisson_ratio = 0
        density = 1000
        [solid]
        large_deformation
        [solid.x_min]
        fixed
        [solid.x_max]
        force = -load/0.04, 0
        [study]
        modes = 2
        [sweep]
        load = 0, load, 20
        ";
    let (name, values) = weakform_model::read_sweep(text, &[]).unwrap().unwrap();
    assert_eq!((name.as_str(), values.len()), ("load", 3));
    let frequencies = values.iter().map(|&load| {
        let overrides = [(name.clone(), load)];
        let mut simulation = Simulation::new(text, Path::new(""), &overrides).unwrap();
        let (solutions, _) = simulation.run(None, |_| ()).unwrap();
        solutions[0].frequency.unwrap()
    });
    let frequencies: Vec<f64> = frequencies.collect();
    // First bending mode of a beam, and buckling at a load of 13.2.
    let expected = 1.875_104_f64.powi(2) / (2.0 * PI) * (1e3 * 0.0016_f64 / 12.0).sqrt();
    assert!(
        (frequencies[0] / expected - 1.0).abs() < 0.01,
        "{frequencies:?}"
    );
    let ratio = frequencies[1] / frequencies[0];
    assert!((ratio - 0.5_f64.sqrt()).abs() < 0.02, "{frequencies:?}");
    assert!(frequencies[2] < 0.0, "{frequencies:?}");
}

#[test]
fn fluid_compresses_a_spring() {
    // The pressure at the inlet acts on a block through the fluid, which follows.
    let results = solve(
        "
        [geometry]
        rectangle = 0, 0, 2, 0.5
        [mesh]
        divisions = 16, 4
        [domains]
        water = 0, 0, 1, 0.5
        spring = 1, 0, 2, 0.5
        [material.water]
        domains = water
        density = 1000
        viscosity = 0.1
        [material.spring]
        domains = spring
        youngs_modulus = 1e4
        poisson_ratio = 0
        [flow]
        domains = water
        deforms
        [flow.x_min]
        pressure = 1000
        [flow.sides]
        boundaries = y_min, y_max
        velocity = free, 0
        mesh_displacement = free, 0
        [solid]
        domains = spring
        [solid.x_max]
        fixed
        [results]
        contact = at(1.0001, 0.2): ux
        pressure = average(water): p
        ",
    );
    check(&results, "contact", 0.1, 1e-3);
    check(&results, "pressure", 1000.0, 1e-6);
}

#[test]
fn fast_transport_is_stabilized_or_warned_of() {
    let text = "
        [geometry]
        rectangle = 0, 0, 1, 0.2
        [mesh]
        divisions = 15, 3
        [material.water]
        density = 1000
        viscosity = 1
        heat_capacity = 4000
        conductivity = 0.6
        [flow]
        initial = 0.1, 0
        [flow.sides]
        boundaries = y_min, y_max
        velocity = 0.1, 0
        [flow.x_min]
        velocity = 0.1, 0
        [heat]
        stabilized
        [heat.x_min]
        temperature = 300
        [heat.x_max]
        temperature = 400
        [results]
        middle = at(0.5, 0.1): T
        ";
    for is_stabilized in [true, false] {
        let text = if is_stabilized {
            text.to_owned()
        } else {
            text.replace("stabilized", "")
        };
        let mut simulation = Simulation::new(&text, Path::new(""), &[]).unwrap();
        let (solutions, _) = simulation.run(None, |_| ()).unwrap();
        let results = simulation.results(&solutions[0].state).unwrap();
        let largest = results.iter().map(|(_, value)| (value - 300.0).abs());
        let largest = largest.fold(0.0, f64::max);
        let warnings = simulation.warnings(&solutions[0].state).unwrap();
        // The flow itself has a small ratio of inertia to friction.
        assert_eq!(warnings.len(), usize::from(!is_stabilized));
        let suggestions = simulation.suggestions(Some(&solutions[0].state));
        let methods: Vec<_> = suggestions.unwrap().iter().map(|s| s.value).collect();
        assert_eq!(methods == ["volumes"], !is_stabilized, "{methods:?}");
        assert_eq!(largest < 0.05, is_stabilized, "{largest}");
    }
}

/// Solves a model with a frequency and returns mean, amplitude and phase of each result.
fn oscillate(text: &str) -> Vec<(String, [f64; 3])> {
    let mut simulation =
        Simulation::new(text, Path::new(""), &[]).unwrap_or_else(|e| panic!("{e}"));
    let (solutions, _) = simulation
        .run(None, |_| ())
        .unwrap_or_else(|e| panic!("{e}"));
    let oscillation = solutions[0].oscillation.as_ref().unwrap();
    let results = simulation.oscillating_results(oscillation).unwrap();
    let values = results.into_iter().map(|(name, result)| match result {
        OscillatingResult::Extreme(value) | OscillatingResult::Formula(value) => {
            (name, [value, 0.0, 0.0])
        }
        OscillatingResult::Wave {
            mean,
            amplitude,
            phase,
        } => (name, [mean, amplitude, phase]),
    });
    values.collect()
}

#[test]
fn induced_currents_in_a_solid_block() {
    // A current sheet at x = 0 next to air, and metal behind it.
    let text = "
        [geometry]
        box = 0, 0, 0, 1, 0.2, 0.2
        [domains]
        air = 0, 0, 0, 0.5, 0.2, 0.2
        metal = 0.5, 0, 0, 1, 0.2, 0.2
        [mesh]
        divisions = 40, 1, 1
        [material.air]
        domains = air
        [material.metal]
        domains = metal
        electrical_conductivity = 1e6
        [magnetic]
        [magnetic.walls]
        boundaries = x_max, y_min, y_max
        insulated
        [magnetic.x_min]
        current_density = 0, 1000, 0
        [results]
        in_air = at(0.26, 0.1, 0.1): Ay
        in_metal = at(0.61, 0.1, 0.1): Ay
        [study]
        ";
    let permeability = 4e-7 * PI;
    let frequency = 2.0 / (permeability * 1e6 * 0.04) / (2.0 * PI);
    let results = oscillate(&format!("{text}frequency = {frequency}"));
    // A = K sinh(g (1 - x)) / (g cosh(g / 2)) in the metal, with g = (1 + i) / depth.
    let g = 1.0 / 0.2;
    let hyperbolic = |x: f64| {
        let (sin, cos) = (g * x).sin_cos();
        let sine = [(g * x).sinh() * cos, (g * x).cosh() * sin];
        let cosine = [(g * x).cosh() * cos, (g * x).sinh() * sin];
        [sine, cosine]
    };
    let divide = |[a, b]: [f64; 2], [c, d]: [f64; 2]| {
        let square = c * c + d * d;
        [(a * c + b * d) / square, (b * c - a * d) / square]
    };
    let metal = |x: f64| {
        let ratio = divide(hyperbolic(1.0 - x)[0], hyperbolic(0.5)[1]);
        divide(ratio, [g, g]).map(|value| 1000.0 * permeability * value)
    };
    let mut air = metal(0.5);
    air[0] += 1000.0 * permeability * (0.5 - 0.26);
    for ((name, [mean, amplitude, phase]), exact) in results.iter().zip([air, metal(0.61)]) {
        let found = [amplitude * phase.cos(), amplitude * phase.sin()];
        let error = (found[0] - exact[0]).hypot(found[1] - exact[1]);
        let size = exact[0].hypot(exact[1]);
        // Edge elements of lowest order are not very accurate at single points.
        assert!(error < 0.04 * size, "{name}: {found:?} {exact:?}");
        assert!(mean.abs() < 1e-9 * size);
    }
    // After a long time the currents in the metal have decayed.
    let results = solve(&format!("{text}end = 20"));
    let expected = 1000.0 * permeability * (1.0 - 0.61);
    check(&results, "in_metal", expected, 0.02);
}

#[test]
fn sound_in_a_box_and_in_a_tube() {
    let text = "
        [geometry]
        rectangle = 0, 0, 2, 1.5
        [mesh]
        divisions = 12, 9
        [material.air]
        density = 1.2
        sound_speed = 340
        [sound]
        [study]
        modes = 4
        ";
    let mut simulation = Simulation::new(text, Path::new(""), &[]).unwrap();
    let (solutions, _) = simulation.run(None, |_| ()).unwrap();
    let found: Vec<f64> = solutions.iter().filter_map(|s| s.frequency).collect();
    let mode = |m: f64, n: f64| 170.0 * (m / 2.0).hypot(n / 1.5);
    let expected = [0.0, mode(1.0, 0.0), mode(0.0, 1.0), mode(1.0, 1.0)];
    for (found, expected) in found.iter().zip(expected) {
        assert!((found - expected).abs() < 0.05, "{found} {expected}");
    }

    let results = oscillate(
        "
        [geometry]
        rectangle = 0, 0, 2, 0.2
        [mesh]
        divisions = 40, 4
        [material.air]
        density = 1.2
        sound_speed = 340
        [sound]
        [sound.x_min]
        velocity = 0.01*i
        [sound.x_max]
        open
        [study]
        frequency = 500
        [results]
        start = at(0, 0.1): p
        middle = at(1, 0.1): p
        intensity = average: p^2
        largest = max: p
        ",
    );
    let pressure = 1.2 * 340.0 * 0.01;
    let delay = 2.0 * PI * 500.0 / 340.0;
    for (index, phase) in [0.5 * PI, 0.5 * PI - delay].into_iter().enumerate() {
        let (name, [_, amplitude, found]) = &results[index];
        assert!((amplitude / pressure - 1.0).abs() < 1e-3, "{name}");
        assert!(
            (found - phase).sin().abs() < 1e-2,
            "{name}: {found} {phase}"
        );
        assert!((found - phase).cos() > 0.0);
    }
    assert!((results[2].1[0] / (0.5 * pressure * pressure) - 1.0).abs() < 1e-3);
    assert!((results[3].1[0] / pressure - 1.0).abs() < 5e-3);
}

#[test]
fn sound_in_a_region_that_changes() {
    // A box that is stretched and compressed before it sounds.
    let text = "
        [geometry]
        rectangle = 0, 0, 1, 0.5
        [mesh]
        divisions = 8, 4
        [material.air]
        density = 1.2
        sound_speed = 340
        [moving_mesh]
        [moving_mesh.x_max]
        displacement = 0.25, 0.2*y
        [moving_mesh.y_min]
        displacement = 0.25*x, 0
        [moving_mesh.y_max]
        displacement = 0.25*x, 0.1
        [moving_mesh.x_min]
        displacement = 0, 0.2*y
        [sound]
        [study]
        modes = 4
        ";
    let mut simulation = Simulation::new(text, Path::new(""), &[]).unwrap();
    let (solutions, _) = simulation.run(None, |_| ()).unwrap();
    let found: Vec<f64> = solutions.iter().filter_map(|s| s.frequency).collect();
    let expected = [0.0, 170.0 / 1.25, 340.0 / 1.25, 170.0 / 0.6];
    for (found, expected) in found.iter().zip(expected) {
        assert!((found - expected).abs() < 0.1, "{found} {expected}");
    }

    // A piston at x(t) moves far, but slowly compared to the sound it emits.
    let results = solve(
        "
        [geometry]
        interval = 0, 1
        [domains]
        piston = 0, 0.2
        air = 0.2, 1
        [mesh]
        divisions = 40
        [material.steel]
        domains = piston
        youngs_modulus = 1e9
        poisson_ratio = 0.3
        density = 1
        [material.air]
        domains = air
        density = 1.2
        sound_speed = 200
        [solid]
        domains = piston
        large_deformation
        inertia
        [solid.x_min]
        displacement = 0.2*(1-cos(t))
        [moving_mesh]
        domains = air
        [sound]
        domains = air
        [sound.x_max]
        open
        [study]
        end = 2
        step = 0.01
        [results]
        p = at(1): p
        q = at(0.2001): p
        ",
    );
    let place = |t: f64| 0.2 * (1.0 - t.cos());
    let start = bisect([1.9, 2.0], |t| t + (0.8 - place(t)) / 200.0 - 2.0);
    check(&results, "p", 1.2 * 200.0 * 0.2 * start.sin(), 2e-3);
    check(&results, "q", 1.2 * 200.0 * 0.2 * 2_f64.sin(), 2e-3);
}

#[test]
fn a_solid_starts_from_rest_with_small_errors() {
    // At first it moves by less than rounding errors of its length.
    let results = solve(
        "
        [geometry]
        interval = 0, 1
        [domains]
        piston = 0, 0.2
        air = 0.2, 1
        [mesh]
        divisions = 40
        [material.steel]
        domains = piston
        youngs_modulus = 1e5
        poisson_ratio = 0.3
        density = 1
        [solid]
        domains = piston
        large_deformation
        inertia
        [solid.x_min]
        displacement = 0.2*(1-cos(t))
        [study]
        end = 2
        tolerance = 1e-4
        [results]
        u=at(0.2): ux
        ",
    );
    check(&results, "u", 0.2 * (1.0 - 2_f64.cos()), 1e-3);
}

#[test]
fn magnetic_fields_ignore_what_solids_do_inside() {
    // Forces deform the inside of a box, while its surface and the currents keep their place.
    let results = solve(
        "
        [parameters]
        f = 1e9
        [geometry]
        box = 0, 0, 0, 1, 1, 1
        [mesh]
        divisions = 4, 3, 3
        [material.m]
        youngs_modulus = 1e9
        poisson_ratio = 0
        [solid]
        large_deformation
        [solid.domain_1]
        force = f, 0.5*f, f*sin(pi*z)
        [solid.faces]
        boundaries = x_min, x_max, y_min, y_max, z_min, z_max
        fixed
        [magnetic]
        [magnetic.domain_1]
        current_density = 0, 0, 1e6*sin(pi*x)
        [magnetic.sides]
        boundaries = x_min, x_max, z_min, z_max
        insulated
        [results]
        energy = integral: (Bx^2+By^2+Bz^2)
        ",
    );
    check(&results, "energy", 0.4_f64.powi(2) / 2.0, 2e-3);

    // A conductor at rest, in which the mesh moves as the field grows.
    let results = solve(
        "
        [parameters]
        s = 0.1
        [geometry]
        box = 0, 0, 0, 1, 1, 1
        [mesh]
        divisions = 4, 3, 2
        [material.m]
        electrical_conductivity = 1e6
        [moving_mesh]
        [moving_mesh.ends]
        boundaries = z_min, z_max
        displacement = s*sin(pi*x)*sin(pi*y)*sin(3*t), s*sin(pi*x)*sin(pi*y)*t, 0
        [magnetic]
        [magnetic.domain_1]
        current_density = 0, 0, 1e6*sin(pi*x)
        [magnetic.sides]
        boundaries = x_min, x_max, z_min, z_max
        insulated
        [study]
        end = 0.2
        step = 0.02
        [results]
        energy = integral: (Bx^2+By^2+Bz^2)
        heat = integral: induction_heating
        ",
    );
    let growth = 1.0 - (-0.2 * PI.powi(2) / (4e-7 * PI * 1e6)).exp();
    check(&results, "energy", 0.08 * growth.powi(2), 0.01);
}

#[test]
fn waves_resonate_in_deformed_cavities() {
    let run = |text: &str| {
        let mut simulation = Simulation::new(text, Path::new(""), &[]).unwrap();
        let (solutions, _) = simulation.run(None, |_| ()).unwrap();
        let found = solutions.iter().filter_map(|s| s.frequency);
        found.collect::<Vec<f64>>()
    };
    let mode = |m: f64, n: f64| 0.5 * 299_792_458.0 * (m / 1.25).hypot(n / 1.1);
    let flat = run("
        [geometry]
        rectangle = 0, 0, 1, 1
        [mesh]
        divisions = 5, 5
        [moving_mesh]
        [moving_mesh.all]
        boundaries = x_min, x_max, y_min, y_max
        displacement = 0.25*x, 0.1*y
        [waves]
        polarization = in_plane
        [waves.walls]
        boundaries = x_min, x_max, y_min, y_max
        conductor
        [study]
        modes = 3
        near_frequency = 1.5e8
        ");
    for (found, expected) in flat
        .iter()
        .zip([mode(1.0, 0.0), mode(0.0, 1.0), mode(1.0, 1.0)])
    {
        assert!((found / expected - 1.0).abs() < 1e-3, "{found} {expected}");
    }
    let solid = run("
        [geometry]
        box = 0, 0, 0, 1, 1, 1
        [mesh]
        divisions = 3, 3, 3
        [moving_mesh]
        [moving_mesh.all]
        boundaries = x_min, x_max, y_min, y_max, z_min, z_max
        displacement = 0.25*x, 0.1*y, -0.2*z
        [waves]
        [waves.walls]
        boundaries = x_min, x_max, y_min, y_max, z_min, z_max
        conductor
        [study]
        modes = 3
        near_frequency = 1.5e8
        ");
    // Fields without a curl do not oscillate and are just as close.
    let found = solid.iter().copied().fold(0.0, f64::max);
    assert!((found / mode(1.0, 1.0) - 1.0).abs() < 5e-3, "{found}");
}

/// Checks that a mistake is reported in the right line.
#[test]
fn mistakes_are_located() {
    let valid = "[geometry]
rectangle = 0, 0, 1, 1
[mesh]
divisions = 2, 2
[material.a]
conductivity = 1
[heat]
source = 1
[heat.x_min]
temperature = 0
[results]
top = max: T";
    assert!(Simulation::new(valid, Path::new(""), &[]).is_ok());
    for (old, new, line, message) in [
        ("[geometry]", "geometry", 1, "Section header"),
        (
            "[geometry]",
            "[parameters]\nwidth = sqrt(1 - 2)\n[geometry]",
            2,
            "No finite value",
        ),
        ("0, 0, 1, 1", "0, 0, 0, 1", 2, "Minimum corner"),
        ("0, 0, 1, 1", "0, 0, x, 1", 2, "Constant numbers"),
        ("2, 2", "2, 1.5", 4, "integers"),
        ("divisions", "division", 4, "Unknown or unused entry"),
        ("conductivity", "conductvity", 6, "Unknown property"),
        ("conductivity = 1", "conductivity = -1", 6, "≥ 0"),
        ("divisions = 2, 2", "size = 1e-9", 4, "too large"),
        (
            "source = 1",
            "source = 1\n[study]\nend = 1\nstep = 1e-15",
            11,
            "too small",
        ),
        ("source = 1", "source = 1 +", 8, "Incomplete"),
        ("source = 1", "source = U", 8, "variable \"U\""),
        ("source = 1", "sauce = 1", 8, "sauce"),
        (
            "[heat.x_min]",
            "[heat.left]",
            9,
            "x_min, x_max, y_min, y_max",
        ),
        ("[heat.x_min]", "[heat.domain_1]", 10, "on boundaries"),
        ("temperature = 0", "temperature = T", 10, "variable \"T\""),
        ("temperature = 0", "temperature = z", 10, "variable \"z\""),
        ("temperature = 0", "", 9, "without effect"),
        (
            "temperature = 0",
            "convection = 1",
            10,
            "2 comma-separated values",
        ),
        ("max: T", "maximum: T", 12, "Unknown operation"),
        ("max: T", "at(1): T", 12, "2 coordinates"),
        ("max: T", "2*T", 12, "formula of derived values"),
        ("top = max: T", "a = max: T\nb = a*x", 13, "at(...)"),
        ("top = max: T", "a = 2*b\nb = max: T", 12, "\"b\""),
        ("max: T", "reaction(x_min): q", 12, "available: T"),
        ("[results]", "[result]", 11, "Unknown or unused section"),
        (
            "[material.a]",
            "[mesh.layers]\nboundaries = x_mx\nfirst = 1\n[material.a]",
            6,
            "x_mx",
        ),
        (
            "[material.a]",
            "[mesh.layers]\nboundaries = x_min\n[material.a]",
            5,
            "thickness",
        ),
    ] {
        assert!(valid.contains(old), "{old}");
        let text = valid.replacen(old, new, 1);
        let error = match Simulation::new(&text, Path::new(""), &[]) {
            Ok(_) => panic!("{new} is accepted"),
            Err(error) => error,
        };
        assert_eq!(error.line, Some(line), "{new}: {error}");
        assert!(error.message.contains(message), "{new}: {error}");
    }
}

#[test]
fn curves_of_the_library_follow_the_temperature() {
    let results = solve(
        "
        [geometry]
        interval = 0, 0.01
        [mesh]
        divisions = 20
        [material.wafer]
        like = silicon
        temperature_dependent
        [heat]
        [heat.x_min]
        temperature = 600
        [heat.x_max]
        temperature = 300
        [results]
        inflow = reaction(x_min): T
        ",
    );
    // The flux follows from the integral of the conductivity over the temperature, here with
    // straight lines between the values at 300, 350, 400, 500 and 600 K.
    let integral =
        50.0 * (148.0 / 2.0 + 119.0 + 98.9 / 2.0) + 100.0 * (98.9 / 2.0 + 76.2 + 61.9 / 2.0);
    check(&results, "inflow", integral / 0.01, 0.01);
}

#[test]
fn plastic_work_heats_a_bar() {
    let text = "
        [geometry]
        rectangle = 0, 0, 1, 0.2
        [mesh]
        divisions = 4, 1
        [material.metal]
        youngs_modulus = 1000
        poisson_ratio = 0.3
        yield_stress = 2 + 100*ep
        density = 2
        heat_capacity = 5
        conductivity = 1
        [heat]
        [solid]
        out_of_plane = stress
        plasticity
        plastic_heating = 0.9
        [solid.x_min]
        displacement = 0, free
        [solid.y_min]
        displacement = free, 0
        [solid.x_max]
        displacement = 0.01*t, free
        [study]
        end = 1
        step = 0.01
        [results]
        strain = at(0.5, 0.1): ep
        stress = at(0.5, 0.1): sxx
        temperature = at(0.5, 0.1): T";
    let results = solve(text);
    let strain = (10.0 - 2.0) / 1100.0;
    check(&results, "strain", strain, 1e-6);
    check(&results, "stress", 2.0 + 100.0 * strain, 1e-6);
    let work = 2.0 * strain + 50.0 * strain * strain;
    check(&results, "temperature", 0.9 * work / 10.0, 6e-3);
}

/// A long solenoid between symmetry planes has a uniform field inside, which falls
/// linearly in its winding.
fn solenoid(sections: &str) -> String {
    format!(
        "
        [parameters]
        a = 0.02
        w = 0.01
        h = 0.05
        n = 100
        sigma = 5e7
        R = n^2*2*pi*(a+w/2)/(w*h*sigma*0.5)
        L = 4e-7*pi*n^2/h*(pi*a^2+2*pi*w*(a/3+w/12))
        [geometry]
        axisymmetric
        rectangle = 0, 0, 0.04, h
        [domains]
        core = 0, 0, 0.01, h
        inner = 0.01, 0, a, h
        coil = a, 0, a+w, h
        [mesh]
        divisions = 16, 1
        [material.copper]
        domains = coil
        electrical_conductivity = sigma
        {sections}"
    )
}

#[test]
fn coils_follow_their_circuits() {
    let coil = "
        [coil.a]
        domains = coil
        turns = n
        fill = 0.5
        voltage = 2
        ";
    let results = "
        [results]
        current = average: current_a*R/2
        inductance = average: flux_a/current_a/L
        heat = integral: coil_heating*R/4";
    // Switched on, the current approaches that of the resistance.
    let time = "[study]\nend = L/R\nstep = L/R/100";
    let results_in_time = solve(&solenoid(&format!("[magnetic]\n{coil}{time}{results}")));
    let current = 1.0 - (-1.0_f64).exp();
    check(&results_in_time, "current", current, 1e-4);
    check(&results_in_time, "inductance", 1.0, 1e-5);
    check(&results_in_time, "heat", current.powi(2), 1e-4);
    // Here, the resistance is as large as the reactance.
    let magnetic = "[magnetic]\nfrequency = R/L/(2*pi)";
    let imaginary = "\nimaginary = average: current_a_im*R/2";
    let text = format!("{magnetic}{coil}phase = 45{results}{imaginary}");
    let oscillating = solve(&solenoid(&text));
    check(&oscillating, "current", 0.5_f64.sqrt(), 1e-5);
    assert!(find(&oscillating, "imaginary").abs() < 1e-5);
    check(&oscillating, "heat", 0.25, 1e-5);
}

/// The mean loss over time is that of the formulas for oscillations.
#[test]
fn cores_lose_energy() {
    let model = |sections: &str| {
        solve(&solenoid(&format!(
            "
            [material.sheets]
            domains = core
            relative_permeability = 10
            electrical_conductivity = 2e6
            hysteresis_loss = 150, 1.8
            lamination_thickness = 5e-4
            excess_loss = 1.5
            [coil.a]
            domains = coil
            turns = n
            {sections}"
        )))
    };
    let results = "[results]\nloss = average(core): core_loss";
    let oscillating = model(&format!(
        "current = 200\n[magnetic]\nfrequency = 60\n{results}\nstrength = average(core): Bz"
    ));
    let strength = 4e-7 * PI * 10.0 * 100.0 * 200.0 / 0.05;
    check(&oscillating, "strength", strength, 1e-3);
    let hysteresis = 150.0 * 60.0 * strength.powf(1.8);
    let sheets = PI.powi(2) / 6.0 * 2e6 * (5e-4 * 60.0 * strength).powi(2);
    let excess = 1.5 * (60.0 * strength).powf(1.5);
    let loss = hysteresis + sheets + excess;
    check(&oscillating, "loss", loss, 1e-3);
    let in_time = model(&format!(
        "current = 200*cos(120*pi*t)
        [magnetic]
        [study]
        end = 1/30
        step = 1/60/200
        {results}
        mean_loss = mean(1/60): loss"
    ));
    check(&in_time, "mean_loss", loss, 1e-3);
}

/// In a field that only turns, the loss is the same at all times, also at the beginning.
#[test]
fn turning_fields_heat_cores() {
    let results = solve(
        "
        [geometry]
        [sketch]
        rim = circle 0, 0, 0.02
        outside = circle 0, 0, 0.04
        core = domain rim
        air = domain outside; rim
        [mesh]
        size = 0.005
        [material.sheets]
        domains = core
        electrical_conductivity = 2e6
        hysteresis_loss = 150
        lamination_thickness = 5e-4
        excess_loss = 1.5
        [magnetic]
        [magnetic.outside]
        insulated
        [magnetic.rim]
        current_density = 1e6/0.02*(x*cos(100*pi*t) + y*sin(100*pi*t))
        [study]
        end = 0.01
        step = 1e-4
        start = stationary
        [results]
        strength = average(core): B
        rate = average(core): core_loss
        loss = mean(0.01): rate",
    );
    let strength = find(&results, "strength");
    let hysteresis = 2.0 * 150.0 * 50.0 * strength.powi(2);
    let change = 100.0 * PI * strength;
    let sheets = 2e6 * 5e-4_f64.powi(2) / 12.0 * change.powi(2);
    let excess = 1.5 * change.powf(1.5) / 8.763365;
    check(&results, "loss", hysteresis + sheets + excess, 1e-3);
}

/// Means over time, also before the end of the first period.
#[test]
fn results_have_means_over_time() {
    let results = solve(
        "
        [geometry]
        interval = 0, 1
        [mesh]
        divisions = 1
        [equation.u]
        storage = 1
        source = 2*t
        [study]
        end = 3
        step = 0.025
        [results]
        u = average: u
        recent = mean(1): 2*u
        all = mean(10): u",
    );
    // The time squared, for which the steps are exact after the first ones.
    check(&results, "recent", 2.0 * 19.0 / 3.0, 5e-3);
    check(&results, "all", 3.0, 5e-3);
}

/// The factors for the loads at which a structure buckles.
fn load_factors(text: &str) -> Vec<f64> {
    let mut simulation =
        Simulation::new(text, Path::new(""), &[]).unwrap_or_else(|e| panic!("{e}"));
    let (solutions, _) = simulation
        .run(None, |_| ())
        .unwrap_or_else(|e| panic!("{e}"));
    let factors = solutions.iter().map(|solution| solution.load_factor);
    let factors: Vec<f64> = factors.map(Option::unwrap).collect();
    println!("{factors:?}");
    factors
}

const STEEL: &str = "[material.m]\nyoungs_modulus = 2.1e11\npoisson_ratio = 0.3\n";

/// Euler's formula for a column that is held at one end.
#[test]
fn columns_buckle() {
    let solid = load_factors(&format!(
        "[geometry]
        rectangle = 0, 0, 0.05, 2
        [mesh]
        divisions = 2, 40
        {STEEL}
        [solid]
        out_of_plane = stress
        [solid.y_min]
        fixed
        [solid.y_max]
        pressure = 1/0.05
        [study]
        buckling = 2"
    ));
    let beam = |tension: f64| {
        format!(
            "[geometry]
            interval = 0, 2
            [mesh]
            divisions = 20
            {STEEL}
            [beam]
            width = 1
            height = 0.05
            tension = {tension}
            [beam.x_min]
            clamped
            [study]
            buckling = 2"
        )
    };
    let force = PI.powi(2) * 2.1e11 * 0.05_f64.powi(3) / 12.0 / 16.0;
    for factors in [solid, load_factors(&beam(-1.0))] {
        assert!((factors[0] / force - 1.0).abs() < 2e-3);
        // Shear makes shorter waves a little softer.
        assert!((factors[1] / (9.0 * force) - 1.0).abs() < 5e-3);
    }
    // Nothing buckles if it is pulled.
    let mut simulation = Simulation::new(&beam(1.0), Path::new(""), &[]).unwrap();
    let error = simulation.run(None, |_| ()).err().unwrap().to_string();
    assert!(error.contains("no compression"), "{error}");
}

/// Supported plates under compression and under shear.
#[test]
fn plates_buckle() {
    let plate = |loads: &str| {
        load_factors(&format!(
            "[geometry]
            rectangle = 0, 0, 1, 1
            [mesh]
            divisions = 12, 12
            {STEEL}
            [plate]
            thickness = 0.01
            [plate.edges]
            boundaries = x_min, x_max, y_min, y_max
            supported
            [solid]
            out_of_plane = stress
            {loads}
            [study]
            buckling = 1"
        ))[0]
    };
    let unit = PI.powi(2) * 2.1e11 * 1e-6 / 12.0 / 0.91;
    let compressed = plate(
        "[solid.x_min]
        displacement = 0, free
        [solid.y_min]
        displacement = free, 0
        [solid.x_max]
        force = -100, 0",
    );
    assert!((compressed / unit / 4.0 - 1.0).abs() < 5e-3);
    let sheared = plate(
        "[solid.x_max]
        force = 0, 100
        [solid.x_min]
        force = 0, -100
        [solid.y_max]
        force = 100, 0
        [solid.y_min]
        force = -100, 0
        spring = 1",
    );
    assert!((sheared / unit / 9.34 - 1.0).abs() < 1e-2);
}

/// A flat shell, and a cylinder with many factors that hardly differ.
#[test]
fn shells_buckle() {
    let flat = load_factors(&format!(
        "[geometry]
        box = 0, 0, 0, 1, 1, 0.5
        surfaces = z_min
        [mesh]
        size = 0.1
        {STEEL}
        [shell]
        thickness = 0.01
        [shell.start]
        boundaries = z_min/x_min
        displacement = 0, free, 0
        rotation = 0, free, free
        [shell.end]
        boundaries = z_min/x_max
        displacement = free, free, 0
        rotation = 0, free, free
        force = -1, 0, 0
        [shell.side]
        boundaries = z_min/y_min
        displacement = free, 0, 0
        rotation = free, 0, free
        [shell.other]
        boundaries = z_min/y_max
        displacement = free, free, 0
        rotation = free, 0, free
        [study]
        buckling = 1"
    ));
    let expected = 4.0 * PI.powi(2) * 2.1e11 * 1e-6 / 12.0 / 0.91;
    assert!((flat[0] / expected - 1.0).abs() < 1e-2);
    let cylinder = load_factors(&format!(
        "[geometry]
        shapes = c
        surfaces = c_side
        [shape.c]
        cylinder = 0, 0, 0, 0, 0, 1, 1
        [mesh]
        size = 0.12
        {STEEL}
        [shell]
        thickness = 0.02
        [shell.lower]
        boundaries = c_side/c_bottom
        displacement = 0, 0, free
        force = 0, 0, 1
        [shell.upper]
        boundaries = c_side/c_top
        displacement = 0, 0, 0
        [study]
        buckling = 2"
    ));
    // The held ends disturb the compression a little.
    let expected = 2.1e11 * 0.02_f64.powi(2) / (3.0_f64 * 0.91).sqrt();
    assert!((0.9..1.0).contains(&(cylinder[0] / expected)));
    assert!(cylinder[1] < 1.01 * cylinder[0]);
}

/// A bolt in the middle of a bar that is held at both ends stretches all of it.
#[test]
fn bolts_pull_with_their_preload() {
    let bar = |entries: &str, study: &str| {
        solve(&format!(
            "[parameters]
            stiffness = 2e11*0.1
            [geometry]
            rectangle = 0, 0, 2, 0.1
            [domains]
            shank = 0.5, 0, 1, 0.1
            [mesh]
            divisions = 8, 1
            [material.m]
            youngs_modulus = 2e11
            poisson_ratio = 0
            [solid]
            [solid.x_min]
            fixed
            [bolt.shank]
            axis = 1, 0
            {entries}
            {study}
            [results]
            force = average(shank): bolt_force_shank/1e6
            stretch = average: tightening_shank*stiffness/2/1e6
            outside = at(1.7, 0.05): sxx*0.1/1e6"
        ))
    };
    let results = bar("preload = 1e6", "[solid.x_max]\nfixed");
    for name in ["force", "stretch", "outside"] {
        check(&results, name, 1.0, 1e-9);
    }
    let results = bar("tightening = 2e6/stiffness", "[solid.x_max]\nfixed");
    check(&results, "force", 1.0, 1e-9);
    // Later, the end moves, and the bolt keeps its length.
    let results = bar(
        "preload = 1e6
        until = 1",
        "[solid.x_max]
        displacement = max(0, t - 1)*2e6/stiffness, 0
        [study]
        end = 1.5
        step = 0.25",
    );
    check(&results, "stretch", 1.0, 1e-9);
    check(&results, "force", 1.5, 1e-9);
}

/// A beam that is bent by a moment, or by a force beside its end.
#[test]
fn loads_act_at_a_distance() {
    let beam = |remote: &str, results: &str| {
        solve(&format!(
            "[parameters]
            bending = 2e11*0.1^3/12
            [geometry]
            rectangle = 0, 0, 1, 0.1
            [mesh]
            divisions = 10, 2
            [material.m]
            youngs_modulus = 2e11
            poisson_ratio = 0
            [solid]
            [solid.x_min]
            fixed
            [remote.end]
            boundaries = x_max
            {remote}
            [results]
            {results}"
        ))
    };
    let tip = "tip = at(1, 0.05): uy*2*bending/1e4";
    for load in ["moment = 1e4", "point = 1, 0.35\nforce = -1e4/0.3, 0"] {
        // The force also compresses the beam.
        check(&beam(load, tip), "tip", 1.0, 1e-6);
        let results = beam(
            &format!("{load}\nrigid"),
            &format!("{tip}\ntilt = average: tilt_z_end*bending/1e4"),
        );
        check(&results, "tip", 1.0, 1e-6);
        check(&results, "tilt", 1.0, 1e-6);
    }
    let results = beam(
        "rigid\nrotation = 1e-3",
        "moment = average: moment_z_end/bending/1e-3",
    );
    check(&results, "moment", 1.0, 1e-6);
}

/// A round bar that is twisted, in space.
#[test]
fn moments_twist_a_bar() {
    let bar = |remote: &str, results: &str| {
        solve(&format!(
            "[parameters]
            stiffness = 1e11*pi/2*0.1^4/0.5
            [geometry]
            shapes = bar
            [shape.bar]
            cylinder = 0, 0, 0, 0, 0, 0.5, 0.1
            [mesh]
            size = 0.04
            [material.m]
            youngs_modulus = 2e11
            poisson_ratio = 0
            [solid]
            [solid.bar_bottom]
            fixed
            [remote.end]
            boundaries = bar_top
            point = 0, 0, 0.5
            moment = 0, 0, 1e3
            {remote}
            [results]
            {results}"
        ))
    };
    let side = "side = at(0.08, 0, 0.5): uy/0.08*stiffness/1e3";
    check(&bar("", side), "side", 1.0, 1e-3);
    let results = bar(
        "rigid",
        &format!("{side}\ntilt = average: tilt_z_end*stiffness/1e3"),
    );
    check(&results, "side", 1.0, 1e-3);
    check(&results, "tilt", 1.0, 1e-3);
}

/// The life of a bar that is pulled, and the factor for the load that it endures.
#[test]
fn stresses_shorten_the_life() {
    let bar = |fatigue: &str| {
        solve(&format!(
            "[geometry]
            rectangle = 0, 0, 1, 1
            [mesh]
            divisions = 1, 1
            [material.m]
            youngs_modulus = 2e11
            poisson_ratio = 0.3
            fatigue_strength = 1e9, -0.1
            ultimate_strength = 6e8
            [solid]
            out_of_plane = stress
            [solid.x_min]
            displacement = 0, free
            [solid.y_min]
            displacement = free, 0
            [solid.x_max]
            pressure = -3e8
            [fatigue]
            cycles = 1e5
            {fatigue}
            [results]
            life = min: fatigue_life
            safety = min: fatigue_safety"
        ))
    };
    let life = |amplitude: f64| 0.5 * (amplitude / 1e9).powf(-10.0);
    let allowed = 1e9 * 2e5_f64.powf(-0.1);
    let results = bar("");
    check(&results, "life", life(3e8), 1e-9);
    check(&results, "safety", allowed / 3e8, 1e-9);
    // Between nothing and the full load, half of it is the mean value.
    let results = bar("stress_ratio = 0");
    check(&results, "life", life(1.5e8 / 0.75), 1e-9);
    check(&results, "safety", 1.0 / (1.5e8 / allowed + 0.25), 1e-9);
    let equal = 3e8 * 0.5_f64.sqrt();
    let results = bar("stress_ratio = 0\nmean_stress = smith_watson_topper");
    check(&results, "life", life(equal), 1e-9);
    check(&results, "safety", allowed / equal, 1e-9);
}

/// Magnets can be described in two ways.
#[test]
fn magnets_have_a_remanence() {
    let model = |magnet: &str| {
        solve(&format!(
            "
            [geometry]
            rectangle = 0, 0, 0.1, 0.1
            [domains]
            magnet = 0.04, 0.03, 0.06, 0.07
            [mesh]
            divisions = 20, 20
            [material.magnet]
            domains = magnet
            relative_permeability = 1.05
            {magnet}
            [magnetic]
            [magnetic.outside]
            boundaries = x_min, x_max, y_min, y_max
            insulated
            [results]
            strength = at(0.05, 0.05): By"
        ))
    };
    let expected = model("magnetization = 0.6/(4e-7*pi), 0.8/(4e-7*pi)");
    let results = model("remanence = 1\nremanence_direction = 3, 4");
    assert!(find(&expected, "strength") > 0.1);
    check(&results, "strength", find(&expected, "strength"), 1e-12);
}

/// Only bodies have a mesh, the space around them continues without end.
#[test]
fn magnets_attract_each_other_in_empty_space() {
    let results = solve(
        "
        [parameters]
        gap = 0.5
        [geometry]
        axisymmetric
        [sketch]
        a = point 0, 0
        b = point 1, 0
        c = point 1, 0.5
        d = point 0, 0.5
        e = point 0, 0.5 + gap
        f = point 1, 0.5 + gap
        g = point 1, 1 + gap
        h = point 0, 1 + gap
        surface = line a, b, c, d
        axis = line d, a
        other_surface = line e, f, g, h
        other_axis = line h, e
        lower = domain surface, axis
        upper = domain other_surface, other_axis
        [mesh]
        size = 0.1
        [material.magnet]
        remanence = 1
        remanence_direction = 0, 1
        [magnetic]
        [magnetic.surfaces]
        boundaries = surface, other_surface
        exterior
        [results]
        up = force(lower): z
        down = force(upper): z
        middle = at(0.001, 0.75): Bz
        beside = at(2, 0.25): Bz",
    );
    // Rigid magnets are sheets of current. This is the integral of the force between two
    // loops over both of them.
    let force = 1.243_499e5;
    check(&results, "up", force, 0.01);
    check(&results, "down", -force, 0.01);
    // On the axis, the ends of both magnets count by the angle at which they are seen.
    let middle = 0.75 / 1.25 - 0.25 / 1.0625_f64.sqrt();
    check(&results, "middle", middle, 1e-3);
    let beside = find(&results, "beside");
    // The same in space, as a quarter
    let results = solve(
        "
        [geometry]
        revolve = 90
        [sketch]
        a = point 0, 0
        b = point 1, 0
        c = point 1, 0.5
        d = point 0, 0.5
        e = point 0, 1
        f = point 1, 1
        g = point 1, 1.5
        h = point 0, 1.5
        surface = line a, b, c, d
        axis = line d, a
        other_surface = line e, f, g, h
        other_axis = line h, e
        lower = domain surface, axis
        upper = domain other_surface, other_axis
        [mesh]
        size = 0.3
        [material.magnet]
        remanence = 1
        remanence_direction = 0, 0, 1
        [magnetic]
        [magnetic.surfaces]
        boundaries = surface, other_surface
        exterior
        [magnetic.planes]
        boundaries = start, end
        insulated
        [results]
        up = force(lower): z
        middle = at(0, 0, 0.75): Bz
        beside = at(1.2, 1.6, 0.25): Bz",
    );
    check(&results, "up", force / 4.0, 0.01);
    check(&results, "middle", middle, 1e-3);
    check(&results, "beside", beside, 0.01);
}

#[test]
fn fields_continue_outside() {
    // The field in a ball with a remanence is two thirds of it.
    let ball = |material: &str, physics: &str, results: &str| {
        solve(&format!(
            "
            [geometry]
            axisymmetric
            [sketch]
            o = point 0, 0
            e = point 1, 0
            n = point 0, 1
            axis = line n, o
            middle = line o, e
            rim = arc o, e, n
            ball = domain axis, middle, rim
            [mesh]
            size = 0.2
            [material.ball]
            {material}
            {physics}
            [results]
            {results}"
        ))
    };
    let results = ball(
        "remanence = 1\nremanence_direction = 0, 1",
        "[magnetic]\n[magnetic.rim]\nexterior",
        "inside = at(0.3, 0.2): Bz",
    );
    check(&results, "inside", 2.0 / 3.0, 1e-3);
    // Heat Q leaves with the temperature Q/(4 pi k r).
    let results = ball(
        "conductivity = 2",
        "[heat]\nsource = 3\n[heat.rim]\nexterior = 0.5\ndistant_temperature = 300",
        "surface = average(rim): T\ncenter = at(0, 0): T",
    );
    check(&results, "surface", 302.0, 1e-4);
    check(&results, "center", 302.25, 1e-4);
    // Two wires in a plane with the distance 4 and the radius 1.
    let results = solve(
        "
        [geometry]
        [sketch]
        left = circle -2, 0, 1
        right = circle 2, 0, 1
        first = domain left
        second = domain right
        [mesh]
        size = 0.4
        [material.air]
        relative_permittivity = 1
        [electric]
        kind = static
        [electric.left]
        potential = 0.5
        exterior = 1
        [electric.right]
        potential = -0.5
        exterior = 1
        [results]
        capacitance = reaction(left): V",
    );
    let exact = PI * 8.854_187_8e-12 / 2.0_f64.acosh();
    check(&results, "capacitance", exact, 1e-3);
}

/// Compares with complex amplitudes, relative to their size.
fn check_waves(results: &[(String, [f64; 3])], exact: &[[f64; 2]], tolerance: f64) {
    assert_eq!(results.len(), exact.len());
    for ((name, [_, amplitude, phase]), exact) in results.iter().zip(exact) {
        let found = [amplitude * phase.cos(), amplitude * phase.sin()];
        println!("{name}: {found:?} instead of {exact:?}");
        let error = (found[0] - exact[0]).hypot(found[1] - exact[1]);
        assert!(error < tolerance * exact[0].hypot(exact[1]), "{name}");
    }
}

/// A ball that breathes. A closed ball of air with the size of the outer surface would resonate
/// at this frequency.
#[test]
fn sound_leaves_a_breathing_ball() {
    let results = oscillate(
        "
        [parameters]
        rho = 1.2
        c = 340
        [geometry]
        axisymmetric
        [sketch]
        o = point 0, 0
        a = point 0, -1
        b = point 0, -0.5
        d = point 0, 0.5
        e = point 0, 1
        inner = arc o, b, d
        outer = arc o, a, e
        lower = line a, b
        upper = line d, e
        air = domain lower, inner, upper, outer
        [mesh]
        size = 0.08
        [material.air]
        density = rho
        sound_speed = c
        [sound]
        [sound.inner]
        velocity = 1/(rho*c)
        [sound.outer]
        exterior
        [study]
        frequency = c/2
        [results]
        surface = average(inner): p
        near = at(1.2, 1.6): p
        far = at(0, -20): p
        power = integral(outer): Ir*nr + Iz*nz",
    );
    // The pressure falls as `exp(-ikr)/r`, and its slope at the ball gives the velocity.
    let (k, a) = (PI, 0.5);
    let size = 1.0 + (k * a) * (k * a);
    let exact = |r: f64| {
        let [re, im] = [k * a * k * a / size * a / r, k * a / size * a / r];
        let (sin, cos) = (-k * (r - a)).sin_cos();
        [re * cos - im * sin, re * sin + im * cos]
    };
    check_waves(&results[..3], &[exact(a), exact(2.0), exact(20.0)], 1e-3);
    let power = 0.5 * (k * a * k * a / size) / (1.2 * 340.0) * 4.0 * PI * a * a;
    check_close(results[3].1[0], power, 2e-3);
}

/// A hard cylinder in a plane wave. The values are the series of
/// `i^-n (J(kr) - J'(ka)/H'(ka) H(kr)) cos(n phi)`.
#[test]
fn sound_is_scattered_by_a_cylinder() {
    let results = oscillate(
        "
        [geometry]
        [sketch]
        o = point 0, 0
        a = point 1, 0
        b = point 0.5, 0
        d = point -0.5, 0
        e = point -1, 0
        inner = arc o, b, d
        outer = arc o, a, e
        right = line b, a
        left = line e, d
        air = domain right, outer, left, inner
        [mesh]
        size = 0.08
        [material.air]
        density = 1.2
        sound_speed = 340
        [sound]
        [sound.outer]
        exterior
        incoming = 2*i
        direction = 3, 0
        [study]
        frequency = 340/pi
        [results]
        front = at(-0.5, 0): p/2
        back = at(0.5, 0): p/2
        before = at(-2, 0.5): p/2
        behind = at(1.5, -1): p/2
        power = integral(outer): Ix*nx + Iy*ny",
    );
    let exact = [
        [0.606_960_7, 1.595_529_0],
        [-0.353_337_1, -0.814_885_1],
        [-0.711_822_2, -1.108_817_8],
        [-0.792_164_1, -0.000_517_7],
    ];
    let exact = exact.map(|[re, im]| [-im, re]);
    check_waves(&results[..4], &exact, 1e-3);
    // As much leaves as arrives, compared with the power that meets the cylinder.
    let power = 0.5 * 2.0 * 2.0 / (1.2 * 340.0);
    println!("{} of {power}", results[4].1[0]);
    assert!(results[4].1[0].abs() < 1e-3 * power);
}

/// A closed ring with a current around an iron core, in space and with axial symmetry. Neither
/// the flux through the hole nor the current around the ring can be missed.
#[test]
fn a_ring_surrounds_a_core_in_empty_space() {
    let model = |geometry: &str, size: f64, current: &str, results: &str| {
        solve(&format!(
            "
            [geometry]
            {geometry}
            [sketch]
            a = point 1, -0.3
            b = point 1.5, -0.3
            c = point 1.5, 0.3
            d = point 1, 0.3
            e = point 0, -0.2
            f = point 0.6, -0.2
            g = point 0.6, 0.2
            h = point 0, 0.2
            rim = line a, b, c, d, a
            side = line e, f, g, h
            axis = line h, e
            winding = domain rim
            core = domain side, axis
            [mesh]
            size = {size}
            [material.copper]
            domains = winding
            [material.iron]
            domains = core
            relative_permeability = 50
            [magnetic]
            [magnetic.around]
            boundaries = rim, side
            exterior
            [magnetic.winding]
            current_density = {current}
            [results]
            {results}"
        ))
    };
    let flat = model(
        "axisymmetric",
        0.06,
        "1e6",
        "linkage = integral(winding): A
        core = integral(core): Bz
        beside = at(2, 0.1): Bz",
    );
    let solid = model(
        "revolve = 360",
        0.4,
        "-1e6*y/sqrt(x^2+y^2), 1e6*x/sqrt(x^2+y^2), 0",
        "linkage = integral(winding): (Ay*x - Ax*y)/sqrt(x^2 + y^2)
        core = integral(core): Bz
        beside = at(0, 2, 0.1): Bz",
    );
    for name in ["linkage", "core", "beside"] {
        check(&solid, name, find(&flat, name), 0.02);
    }
}

/// Conditions that the space around a model cannot have.
#[test]
fn wrong_exteriors_are_refused() {
    let model = |geometry: &str, physics: &str| {
        format!(
            "
            [geometry]
            {geometry}
            [mesh]
            size = 0.5
            [material.m]
            conductivity = 1
            {physics}"
        )
    };
    let plane = "rectangle = 0, 0, 1, 1";
    let all = "boundaries = x_min, x_max, y_min, y_max";
    let sound = |boundaries: &str, entries: &str, study: &str| {
        let physics = format!(
            "density = 1\nsound_speed = 1\n[sound]\n[sound.a]\nboundaries = {boundaries}
            {entries}\n[study]\n{study}"
        );
        model(plane, &physics)
    };
    for (text, expected) in [
        (
            model("interval = 0, 1", "[heat]\n[heat.x_max]\nexterior = 1"),
            "1D",
        ),
        (
            model(
                plane,
                &format!("[heat]\n[heat.a]\n{all}\nexterior = 1\ndistant_temperature = 3"),
            ),
            "planar",
        ),
        (
            model(plane, "[heat]\n[heat.x_max]\ndistant_temperature = 3"),
            "\"exterior\" required",
        ),
        (
            sound("x_min, x_max, y_min, y_max", "exterior", "end = 1"),
            "\"frequency\" required",
        ),
        (
            sound("x_max", "exterior\nopen", "frequency = 1"),
            "Not compatible with \"open\"",
        ),
        (
            sound("x_max", "incoming = 1\ndirection = 1, 0", "frequency = 1"),
            "\"exterior\" required",
        ),
        (
            sound(
                "x_min, x_max, y_max",
                "exterior\nincoming = 1\ndirection = 0, 1",
                "frequency = 1",
            ),
            "not symmetric",
        ),
    ] {
        let error = Simulation::new(&text, Path::new(""), &[]).err().unwrap();
        assert!(error.to_string().contains(expected), "{error}");
    }
}

/// The voltages of coils around the same flux are as their numbers of turns.
#[test]
fn coils_are_connected() {
    let iron = "
        [material.iron]
        domains = core
        relative_permeability = 1e6
        [coil.a]
        domains = coil
        turns = n
        ";
    let transformer = solve(&solenoid(&format!(
        "{iron}
        resistance = 0
        voltage = 2
        phase = 30
        [coil.b]
        domains = inner
        turns = 20
        resistance = 0
        voltage = -0.01*current_b
        [magnetic]
        frequency = 1000
        [results]
        real = average: voltage_b
        imaginary = average: voltage_b_im
        current = average: current_b_im"
    )));
    // What does not pass through both coils costs a little of the voltage.
    let voltage = f64::hypot(find(&transformer, "real"), find(&transformer, "imaginary"));
    let current = find(&transformer, "current");
    check(&transformer, "imaginary", -0.01 * current, 1e-9);
    let leakage = 4e-7 * PI * 400.0 / 0.05 * PI * (0.03_f64.powi(2) - 0.01_f64.powi(2));
    let ratio = 0.01 / f64::hypot(0.01, TAU * 1000.0 * leakage);
    assert!(voltage < 2.0 / 5.0 && voltage > 2.0 / 5.0 * ratio);

    // Two sources and two resistors around a loop.
    let star = solve(&solenoid(&format!(
        "{iron}
        resistance = 1
        voltage = 10 - star
        [coil.b]
        domains = inner
        resistance = 3
        voltage = 4 - star
        [global.star]
        storage = 0
        source = current_a + current_b
        [magnetic]
        [results]
        a = average: current_a
        b = average: current_b"
    )));
    check(&star, "a", 1.5, 1e-9);
    check(&star, "b", -1.5, 1e-9);
}

/// A bar in a slot of iron, open at the top, has a known resistance and reactance.
#[test]
fn currents_crowd_in_solid_conductors() {
    let model = |supply: &str| {
        solve(&format!(
            "
            [geometry]
            rectangle = 0, 0, 0.01, 0.03
            [domains]
            bar = 0, 0, 0.01, 0.03
            [mesh]
            divisions = 1, 20
            [material.copper]
            electrical_conductivity = 5e7
            [magnetic]
            frequency = 100
            [magnetic.y_max]
            insulated
            [coil.bar]
            solid
            length = 0.5
            {supply}
            [results]
            voltage = average: voltage_bar
            voltage_im = average: voltage_bar_im
            current = average: current_bar
            current_im = average: current_bar_im
            heat = integral: 0.5*coil_heating"
        ))
    };
    let x = 0.03 * (PI * 100.0 * 4e-7 * PI * 5e7_f64).sqrt();
    let across = (2.0 * x).cosh() - (2.0 * x).cos();
    let resistance = 0.5 / (0.01 * 0.03 * 5e7);
    let resistance = resistance * x * ((2.0 * x).sinh() + (2.0 * x).sin()) / across;
    let inductance = 4e-7 * PI * 0.5 * 0.03 / 0.01;
    let inductance = inductance * ((2.0 * x).sinh() - (2.0 * x).sin()) / (2.0 * x * across);
    let reactance = TAU * 100.0 * inductance;
    let results = model("current = 100");
    check(&results, "voltage", 100.0 * resistance, 1e-4);
    check(&results, "voltage_im", 100.0 * reactance, 1e-4);
    check(&results, "heat", 5000.0 * resistance, 1e-4);
    let results = model("voltage = 1");
    let square = resistance.powi(2) + reactance.powi(2);
    check(&results, "current", resistance / square, 1e-4);
    check(&results, "current_im", -reactance / square, 1e-4);
}

/// A quarter of a solenoid with the same circuit as in two dimensions.
#[test]
fn coils_in_three_dimensions() {
    let results = solve(
        "
        [parameters]
        a = 0.02
        w = 0.01
        h = 0.01
        n = 100
        R = n^2*2*pi*(a+w/2)/(w*h*5e7*0.5)
        L = 4e-7*pi*n^2/h*(pi*a^2+2*pi*w*(a/3+w/12))
        [geometry]
        revolve = 90
        [sketch]
        p1 = point 0, 0
        p2 = point a, 0
        p3 = point a+w, 0
        p4 = point 0.04, 0
        q1 = point 0, h
        q2 = point a, h
        q3 = point a+w, h
        q4 = point 0.04, h
        b1 = line p1, p2
        b2 = line p2, p3
        b3 = line p3, p4
        t1 = line q1, q2
        t2 = line q2, q3
        t3 = line q3, q4
        v1 = line p1, q1
        v2 = line p2, q2
        v3 = line p3, q3
        v4 = line p4, q4
        inside = domain b1, v2, t1, v1
        coil = domain b2, v3, t2, v2
        air = domain b3, v4, t3, v3
        [mesh]
        size = 0.01
        [material.copper]
        domains = coil
        electrical_conductivity = 5e7
        [magnetic]
        frequency = R/L/(2*pi)
        [magnetic.cut]
        boundaries = start, end
        insulated
        [coil.a]
        domains = coil
        turns = n
        fill = 0.5
        direction = -y, x, 0
        area = w*h
        copies = 4
        voltage = 2
        [results]
        current = average: current_a*R
        current_im = average: current_a_im*R
        inductance = average: flux_a/current_a/L
        heat = integral: 4*coil_heating*R",
    );
    check(&results, "current", 1.0, 1e-3);
    check(&results, "current_im", -1.0, 1e-3);
    check(&results, "inductance", 1.0, 1e-3);
    check(&results, "heat", 1.0, 1e-3);
}

#[test]
fn coils_need_a_supply() {
    let message = |sections: &str| {
        let text = solenoid(&format!("[magnetic]\n[coil.a]\n{sections}"));
        let error = Simulation::new(&text, Path::new(""), &[]).err();
        error.expect("it is wrong").to_string()
    };
    let error = message("domains = coil");
    assert!(
        error.contains("\"current\" or \"voltage\" required"),
        "{error}"
    );
    let error = message("domains = inner\nvoltage = 1");
    assert!(error.contains("\"resistance\""), "{error}");
    let error = message("domains = coil\ncurrent = 1\nsolid\nturns = 3");
    assert!(error.contains("Not compatible with \"solid\""), "{error}");
    let error = message("domains = coil\ncurrent = 1\n[coil.b]\ndomains = coil\ncurrent = 1");
    assert!(error.contains("duplicate coil"), "{error}");
}

/// A magnet in a uniform field turns towards it.
#[test]
fn a_turning_magnet_feels_the_field() {
    let model = |rotation: &str| {
        solve(&format!(
            "
            [parameters]
            sheet = 1e5
            [geometry]
            [sketch]
            c1 = circle 0, 0, 0.02
            c2 = circle 0, 0, 0.025
            c3 = circle 0, 0, 0.05
            magnet = domain c1
            inner = domain c2; c1
            outer = domain c3; c2
            [mesh]
            size = 0.004
            [material.magnet]
            domains = magnet
            magnetization = 8e5, 0
            [magnetic]
            [magnetic.c3]
            current_density = sheet*x/0.05
            [rotation]
            boundaries = c2
            {rotation}
            [results]
            torque = torque(magnet): z"
        ))
    };
    let largest = -4e-7 * PI * 1e5 * 8e5 * PI * 0.02_f64.powi(2);
    let expected = |angle: f64| largest * angle.to_radians().cos();
    check(&model("angle = 37.3"), "torque", expected(37.3), 1e-4);
    check(&model("angle = -200"), "torque", expected(200.0), 1e-4);
    let results = model("angle = 360*t\n[study]\nend = 0.1\nstep = 0.02\nstart = stationary");
    check(&results, "torque", expected(36.0), 1e-4);
}

/// The torque of a machine with four poles, or of the sector of one pole.
fn four_poles(is_whole: bool, angle: f64) -> Vec<(String, f64)> {
    let radii = [0.03, 0.032, 0.034, 0.05];
    let names = ["core", "inner", "outer", "yoke"];
    let mut sketch = "o = point 0, 0\n".to_owned();
    let mut sectors = String::new();
    for (i, (radius, name)) in radii.iter().zip(names).enumerate() {
        if is_whole {
            let hole = if i > 0 {
                format!("; c{}", i - 1)
            } else {
                String::new()
            };
            sketch += &format!("c{i} = circle 0, 0, {radius}\n{name} = domain c{i}{hole}\n");
            continue;
        }
        let (below, hole) = match i.checked_sub(1) {
            None => (["o".to_owned(), "o".to_owned()], String::new()),
            Some(i) => ([format!("a{i}"), format!("b{i}")], format!(", c{i}")),
        };
        let [first, second] = below;
        sketch += &format!(
            "a{i} = point {radius}*cos(0.3), {radius}*sin(0.3)
            b{i} = point -{radius}*sin(0.3), {radius}*cos(0.3)
            c{i} = arc o, a{i}, b{i}
            d{i} = line {first}, a{i}
            e{i} = line b{i}, {second}
            {name} = domain d{i}, c{i}, e{i}{hole}\n"
        );
        sectors += &format!("[sector.s{i}]\nboundaries = d{i}, e{i}\nantiperiodic\n");
    }
    solve(&format!(
        "
        [geometry]
        [sketch]
        {sketch}
        [mesh]
        size = 0.0025
        [mesh.curves]
        c1 = 0.001
        [material.core]
        domains = core
        relative_permeability = 1.05
        magnetization = 3e7*x, -3e7*y
        [material.yoke]
        domains = yoke
        relative_permeability = 1 + 2000/(1 + (B/1.2)^4)
        [magnetic]
        [magnetic.c3]
        insulated
        [magnetic.c2]
        current_density = 6e4*x*y/(x^2 + y^2)
        {sectors}
        [rotation]
        boundaries = c1
        angle = {angle}
        [results]
        torque = torque(core): z"
    ))
}

#[test]
fn one_pole_stands_for_the_machine() {
    for angle in [25.0, 130.0] {
        let whole = find(&four_poles(true, angle), "torque");
        assert!(whole.abs() > 50.0);
        check(&four_poles(false, angle), "torque", whole / 4.0, 1e-3);
    }
}

/// The flux through a coil follows the cosine of the angle of a round magnet.
#[test]
fn turning_magnets_induce_a_voltage() {
    let model = |study: &str| {
        solve(&format!(
            "
            [geometry]
            [sketch]
            c1 = circle 0, 0, 0.02
            c2 = circle 0, 0, 0.022
            c3 = circle 0, 0, 0.05
            left = circle -0.03, 0, 0.003
            right = circle 0.03, 0, 0.003
            magnet = domain c1
            inner = domain c2; c1
            go = domain right
            back = domain left
            outer = domain c3; c2; left; right
            [mesh]
            size = 0.004
            [material.magnet]
            domains = magnet
            magnetization = 0, 8e5
            [magnetic]
            [magnetic.c3]
            insulated
            [coil.a]
            domains = go
            return = back
            turns = 10
            length = 0.1
            current = 0
            [rotation]
            boundaries = c2
            angle = 360*t
            {study}
            [results]
            flux = average: flux_a
            voltage = average: voltage_a"
        ))
    };
    let flux = find(&model(""), "flux");
    let results = model("[study]\nend = 0.25\nstep = 0.0025\nstart = stationary");
    assert!(flux.abs() > 1e-3);
    assert!(find(&results, "flux").abs() < 1e-4 * flux.abs());
    check(&results, "voltage", -TAU * flux, 1e-2);
}

/// The currents in a slowly turning conductor resist its movement.
#[test]
fn a_field_brakes_a_turning_conductor() {
    let results = solve(
        "
        [parameters]
        sheet = 1e5
        sigma = 1e6
        speed = 5
        [geometry]
        [sketch]
        c1 = circle 0, 0, 0.02
        c2 = circle 0, 0, 0.025
        c3 = circle 0, 0, 0.05
        rotor = domain c1
        inner = domain c2; c1
        outer = domain c3; c2
        [mesh]
        size = 0.004
        [material.metal]
        domains = rotor
        electrical_conductivity = sigma
        [magnetic]
        [magnetic.c3]
        current_density = sheet*x/0.05
        [rotation]
        boundaries = c2
        angle = 360*speed*t
        [study]
        end = 0.02
        step = 0.0005
        start = stationary
        [results]
        torque = torque(rotor): z
        heat = integral: induction_heating",
    );
    let (speed, field) = (TAU * 5.0, 4e-7 * PI * 1e5);
    let torque = 1e6 * speed * field.powi(2) * PI * 0.02_f64.powi(4) / 4.0;
    check(&results, "torque", -torque, 1e-3);
    check(&results, "heat", torque * speed, 1e-3);
}

#[test]
fn turning_parts_need_a_circle() {
    let message = |boundary: &str, sector: &str| {
        let text = format!(
            "
            [geometry]
            rectangle = 0, 0, 2, 1
            [domains]
            left = 0, 0, 1, 1
            right = 1, 0, 2, 1
            [magnetic]
            {sector}
            [rotation]
            boundaries = {boundary}
            angle = 10"
        );
        let error = Simulation::new(&text, Path::new(""), &[]).err();
        error.expect("it is wrong").to_string()
    };
    let error = message("left/right", "");
    assert!(
        error.contains("circle around the center required"),
        "{error}"
    );
    let error = message("left/right", "[sector.a]\nboundaries = x_min, x_max");
    assert!(error.contains("Not a sector"), "{error}");
}

/// A current in the surface of a thick conductor penetrates to a depth `d`.
#[test]
fn oscillating_field_heats_a_conductor() {
    let model = |geometry: &str, current: &str, magnetic: &str| {
        format!(
            "
            [parameters]
            f = 1000
            sigma = 1e6
            d = 1/sqrt(pi*f*4e-7*pi*sigma)
            current = 1e4
            [geometry]
            {geometry}
            [material.metal]
            electrical_conductivity = sigma
            conductivity = 20
            [magnetic]
            frequency = f
            [magnetic.x_min]
            current_density = {current}
            phase = 30
            {magnetic}
            [heat]
            [heat.x_max]
            temperature = 0
            [results]
            power = reaction(x_max): T
            surface = at(0, 0.0001{}): Hz_im
            field = average(x_min): B",
            if geometry.contains("box") {
                ", 0.0001"
            } else {
                ""
            },
        )
    };
    let flat = model(
        "rectangle = 0, 0, 10*d, 0.001\n[mesh]\ndivisions = 40, 1",
        "current",
        "[magnetic.x_max]\ninsulated",
    );
    let solid = model(
        "box = 0, 0, 0, 8*d, 0.001, 0.001\n[mesh]\ndivisions = 40, 1, 1",
        "0, current, 0",
        "[magnetic.ends]\nboundaries = x_max, y_min, y_max\ninsulated",
    );
    let depth = 1.0 / (PI * 1000.0 * 4e-7 * PI * 1e6_f64).sqrt();
    let power = 1e8 / (2.0 * 1e6 * depth);
    let results = solve(&flat.replace("Hz_im", "A_im"));
    check(&results, "power", -power * 0.001, 1e-3);
    // The field is 45 degrees ahead of the electric field, which is 90 degrees
    // behind the potential.
    let potential = 4e-7 * PI * 1e4 * depth / 2.0_f64.sqrt();
    let phase = f64::to_radians(30.0 - 45.0);
    check(&results, "surface", potential * phase.sin(), 1e-3);
    check(&results, "field", 4e-7 * PI * 1e4, 1e-3);
    let results = solve(&solid.replace("Hz_im", "Ay_im"));
    check(&results, "power", -power * 1e-6, 1e-2);
    check(&results, "surface", potential * phase.sin(), 5e-2);
}

/// A steadily rising current induces an electric field that no longer changes.
#[test]
fn changing_field_heats_a_conductor() {
    let results = solve(
        "
        [geometry]
        rectangle = 0, 0, 0.1, 0.02
        [mesh]
        divisions = 10, 1
        [material.metal]
        electrical_conductivity = 1e6
        conductivity = 20
        density = 1
        heat_capacity = 1
        [magnetic]
        [magnetic.x_min]
        current_density = 1e6*t
        [magnetic.x_max]
        insulated
        [heat]
        [heat.x_max]
        temperature = 0
        [study]
        end = 1
        [results]
        power = integral: induction_heating
        flow = reaction(x_max): T
        ratio = -flow/power",
    );
    check(&results, "ratio", 1.0, 1e-2);
    let power = 1e6 * (4e-7 * PI * 1e6_f64).powi(2) * 0.1_f64.powi(3) / 3.0 * 0.02;
    check(&results, "power", power, 1e-3);
    check(&results, "flow", -power, 1e-2);
}

/// Unknowns outside of the domains of a physics must keep their initial value
/// exactly, or the solver never accepts a solution.
#[test]
fn a_field_heats_only_the_domain_with_heat() {
    let results = solve(
        "
        [geometry]
        axisymmetric
        rectangle = 0, 0, 0.1, 0.1
        [domains]
        rod = 0, 0, 0.02, 0.06
        coil = 0.026, 0, 0.032, 0.05
        [mesh]
        divisions = 50, 10
        [material.steel]
        domains = rod
        electrical_conductivity = 5e6
        conductivity = 40
        density = 7800
        heat_capacity = 600
        [magnetic]
        frequency = 500
        [magnetic.outside]
        boundaries = x_max, y_max
        insulated
        [magnetic.coil]
        current_density = 25e6
        [heat]
        domains = rod
        initial = 293
        [study]
        end = 10
        step = 1
        [results]
        power = integral(rod): induction_heating
        heat = integral(rod): 7800*600*(T - 293)",
    );
    // The power is constant, and nothing cools the rod.
    let power = results[0].1;
    assert!(power > 100.0);
    check(&results, "heat", 10.0 * power, 1e-6);
}

/// Compares the pressure loss with the friction law of Prandtl.
#[test]
fn turbulent_flow_through_a_pipe() {
    // With cells that leave out the viscous layer, and with thin ones that resolve it.
    let layers = "[mesh.layers]\nboundaries = x_max\nfirst = 0.0004\ncount = 11\ngrowth = 1.45";
    std::thread::scope(|scope| {
        for (model, layers, tolerance) in [
            ("", "", 0.08),
            ("\norder = 1", "", 0.08),
            ("\nmethod = volumes", "", 0.08),
            ("= spalart_allmaras", layers, 0.08),
            ("= k_epsilon", "", 0.15),
        ] {
            scope.spawn(move || {
                let results = solve(&format!(
                    "
                    [geometry]
                    axisymmetric
                    rectangle = 0, 0, 0.5, 100
                    [mesh]
                    divisions = 6, 50
                    {layers}
                    [material.fluid]
                    density = 1
                    viscosity = 1e-5
                    [flow]
                    turbulent {model}
                    stabilized
                    [flow.y_min]
                    velocity = 0, 1
                    turbulence = 100
                    [flow.y_max]
                    pressure = 0
                    [flow.x_max]
                    wall
                    [results]
                    first = at(0.1, 70): p
                    second = at(0.1, 90): p
                    friction = integral(x_max): friction_z"
                ));
                let friction = (results[0].1 - results[1].1) / 20.0 * 2.0;
                println!("{model} {layers:.5} {friction}");
                // The solution of 1/sqrt(f) = 2 log10(Re sqrt(f)) - 0.8 for Re = 1e5.
                let friction = [("friction".to_owned(), friction)];
                check(&friction, "friction", 0.017993, tolerance);
                // The mean friction is a little higher because of the entrance.
                let area = std::f64::consts::PI * 100.0;
                let mean = [("mean".to_owned(), 8.0 * results[2].1 / area)];
                check(&mean, "mean", 0.0185, 0.15);
            });
        }
    });
}

/// Water in a square duct, whose flow rate is known.
#[test]
fn linear_flow_in_a_volume() {
    for method in ["order = 1", "method = volumes"] {
        let results = solve(&format!(
            "
            [geometry]
            box = 0, 0, 0, 2, 1, 1
            [mesh]
            divisions = 4, 20, 20
            [material.water]
            density = 1
            viscosity = 0.02
            conductivity = 0.01
            heat_capacity = 1
            [flow]
            {method}
            [flow.walls]
            boundaries = y_min, y_max, z_min, z_max
            wall
            [flow.x_min]
            velocity = free, 0, 0
            pressure = 2
            [flow.x_max]
            velocity = free, 0, 0
            pressure = 0
            [heat]
            [heat.x_min]
            temperature = 300
            [heat.walls]
            boundaries = y_min, y_max, z_min, z_max
            flux = 1
            [results]
            rate = integral(x_max): vx
            heat = integral(x_max): vx*(T - 300) + qx
            inflow = integral(x_min): qx
            "
        ));
        check(&results, "rate", 0.0351443 / 0.02, 0.02);
        // All heat from the walls leaves, except for what spreads against the flow.
        let get = |name: &str| results.iter().find(|(other, _)| other == name).unwrap().1;
        let balance = [("heat".to_owned(), get("heat") - get("inflow"))];
        check(&balance, "heat", 8.0, 0.05);
    }
}

/// Oil in a gap that is a hundred times wider than high. Linear velocities would be zero
/// everywhere if all vertices were on walls.
#[test]
fn linear_flow_in_a_narrow_gap() {
    let start = |method: &str, mesh: &str| {
        let text = format!(
            "
            [geometry]
            shapes = gap
            [shape.gap]
            box = 0, 0, 0, 0.01, 0.01, 0.0001
            [mesh]
            {mesh}
            [material.oil]
            density = 1000
            viscosity = 0.001
            [flow]
            {method}
            [flow.walls]
            boundaries = gap_z_min, gap_z_max
            wall
            [flow.sides]
            boundaries = gap_y_min, gap_y_max
            velocity = free, 0, free
            [flow.gap_x_min]
            pressure = 10
            [flow.gap_x_max]
            pressure = 0
            [results]
            rate = integral(gap_x_max): vx
            "
        );
        let mut simulation = Simulation::new(&text, Path::new("."), &[]).unwrap();
        let (solutions, _) = simulation.run(None, |_| ()).unwrap();
        let state = &solutions[0].state;
        let warnings = simulation.warnings(state).unwrap();
        (simulation.results(state).unwrap(), warnings)
    };
    for method in ["order = 1", "method = volumes"] {
        let (results, warnings) = start(method, "accuracy = coarse");
        // Five cells across the gap lose 1/25 of it.
        check(
            &results,
            "rate",
            0.01 * 1e-12 / (12.0 * 0.001) * 1000.0,
            0.05,
        );
        assert!(warnings.is_empty(), "{warnings:?}");
    }
    let (_, warnings) = start("order = 1", "size = 0.001");
    assert!(warnings[0].starts_with("Flow blocked"), "{warnings:?}");
}

/// Vortices between walls without friction, which slow down at a known rate.
#[test]
fn linear_flow_in_time() {
    for method in ["order = 1", "method = volumes"] {
        let results = solve(&format!(
            "
            [parameters]
            k = 3.141592653589793
            [geometry]
            rectangle = 0, 0, 1, 1
            [mesh]
            divisions = 40, 40
            [material.fluid]
            density = 2
            viscosity = 0.02
            [flow]
            {method}
            initial = sin(k*x)*cos(k*y), -cos(k*x)*sin(k*y)
            zero_pressure_at = 0, 0
            [flow.sides]
            boundaries = x_min, x_max
            velocity = 0, free
            [flow.ends]
            boundaries = y_min, y_max
            velocity = free, 0
            [study]
            end = 1
            [results]
            energy = integral: vx^2 + vy^2
            "
        ));
        let decay = 4.0 * 0.01 * std::f64::consts::PI.powi(2);
        check(&results, "energy", 0.5 * (-decay).exp(), 0.01);
    }
}

#[test]
fn mistakes_in_sketches_are_errors() {
    let model = |sketch: &str| {
        let text =
            format!("[geometry]\n[sketch]\n{sketch}\n[heat]\n[material.a]\nconductivity = 1");
        Simulation::new(&text, Path::new(""), &[]).map(|_| ())
    };
    let points = "a = point 0, 0\nb = point 1, 0\nc = point 1, 1\n";
    model(&format!("{points}l = line a, b, c, a\nd = domain l")).unwrap();
    for rest in [
        "",
        "l = line a, b, c\nd = domain l",
        "l = line a, a\nd = domain l",
        "l = line a, e\nd = domain l",
        "l = arc b, a, a\nd = domain l",
        "l = arc a, b, c\nd = domain l",
        "l = circle 0, 0, -1\nd = domain l",
        "l = line a, b, c, a\nd = domain m",
        "l = spline a, b",
        "l = line a, b, c, a\nd = domain l; l",
        "l = circle 0, 0, 1e-200\nd = domain l",
        "l = circle 1, 0, 1e-12\nd = domain l",
        "e = point 0, 1e-300\nl = line a, b, c, e, a\nd = domain l",
        "l = line a, b, c, a\nd = domain l\n[mesh]\nsize = 1e-7",
        "l = line a, b, c, a\nd = domain l\n[mesh]\nsize = 1\n[mesh.layers]\n\
         boundaries = l\nfirst = 1e-200\ncount = 2",
        "l = line a, b, c, a\nd = domain l\n[mesh]\nsize = 1\n[mesh.layers]\n\
         boundaries = l\nfirst = 1e-9\ngrowth = 1\ncount = 100000000",
    ] {
        assert!(model(&format!("{points}{rest}")).is_err(), "{rest}");
    }
}

#[test]
fn a_solid_is_solved_iteratively_next_to_a_magnetic_field() {
    let run = |solver: &str| {
        solve(&format!(
            "
            [geometry]
            box = 0, 0, 0, 1, 1, 1
            [mesh]
            divisions = 4, 4, 4
            [material.m]
            youngs_modulus = 1e9
            poisson_ratio = 0.3
            [solid]
            [solid.domain_1]
            force = 1e6, 0, 0
            [solid.z_min]
            fixed
            [magnetic]
            [magnetic.domain_1]
            current_density = 0, 0, 1e6*sin(pi*x)
            [magnetic.sides]
            boundaries = x_min, x_max, z_min, z_max
            insulated
            [study]
            linear_solver = {solver}
            [results]
            shift = max: ux
            field = max: By"
        ))
    };
    let direct = run("direct");
    for (name, value) in run("iterative") {
        check(&direct, &name, value, 1e-5);
    }
}

#[test]
fn a_conductor_that_floats_in_air_needs_one_jacobian() {
    let mut results = Vec::new();
    for solver in ["iterative", "direct"] {
        let text = format!(
            "
            [geometry]
            box = -1, -1, -1, 1, 1, 1
            [domains]
            block = -0.25, -0.25, -0.25, 0.25, 0.25, 0.25
            [mesh]
            divisions = 8, 8, 8
            [material.metal]
            domains = block
            electrical_conductivity = 3.5e7
            [material.air]
            domains = rest
            [magnetic]
            frequency = 50
            [magnetic.outside]
            boundaries = x_min, x_max, y_min, y_max, z_min, z_max
            insulated
            [magnetic.rest]
            # Has sources, which the gauge takes up.
            current_density = 1e4*x, 0, 0
            [study]
            linear_solver = {solver}
            [results]
            heat = integral(block): induction_heating"
        );
        let mut simulation = Simulation::new(&text, Path::new(""), &[]).unwrap();
        let (solutions, report) = simulation.run(None, |_| ()).unwrap();
        assert_eq!(report.newton_iterations, 1, "{solver}");
        results.push(simulation.results(&solutions[0].state).unwrap());
    }
    check(&results[0], "heat", find(&results[1], "heat"), 1e-5);
}

#[test]
fn a_goal_of_zero_ends_the_refinement() {
    let results = solve(
        "
        [geometry]
        [sketch]
        rim = circle 0, 0, 1
        disc = domain rim
        [mesh]
        size = 0.5
        [material.metal]
        conductivity = 1
        [heat]
        [heat.rim]
        temperature = 0
        [refinement]
        goal = most, 1 %
        [results]
        most = max: T",
    );
    assert_eq!(find(&results, "most"), 0.0);
}

#[test]
fn an_axis_may_have_rounding_errors() {
    let results = solve(
        "
        [geometry]
        axisymmetric
        [sketch]
        a = point 0.3 - 0.1 - 0.2, 0
        b = point 1, 0
        c = point 1, 0.2
        d = point 0.1 + 0.2 - 0.3, 0.2
        rim = line b, c
        rest = line c, d, a, b
        disc = domain rim, rest
        [mesh]
        size = 0.1
        [material.metal]
        conductivity = 2
        [heat]
        source = 8
        [heat.rim]
        temperature = 0
        [results]
        middle = at(0, 0.1): T",
    );
    // The source times the square of the radius over four times the conductivity.
    check(&results, "middle", 1.0, 0.01);
}

#[test]
fn examples_are_valid() {
    let directory = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples");
    let mut count = 0;
    for entry in std::fs::read_dir(&directory).unwrap() {
        let path = entry.unwrap().path();
        if path
            .extension()
            .is_none_or(|extension| extension != "model")
        {
            continue;
        }
        let text = std::fs::read_to_string(&path).unwrap();
        if let Err(error) = Simulation::new(&text, &directory, &[]) {
            panic!("{}: {error}", path.display());
        }
        count += 1;
    }
    assert!(count >= 5);
}

#[test]
fn loaded_soil_settles_while_water_leaves() {
    let results = solve(
        "
        [parameters]
        load = 1e4
        [geometry]
        interval = 0, 1
        [mesh]
        divisions = 40
        [material.clay]
        youngs_modulus = 1e7
        poisson_ratio = 0.25
        permeability = 1e-13
        viscosity = 1e-3
        [solid]
        [solid.x_min]
        fixed
        [solid.x_max]
        force = -load
        [porous]
        [porous.x_max]
        pressure = 0
        [study]
        end = 200
        tolerance = 1e-4
        first_step = 1e-3
        [results]
        bottom = at(0): pp
        middle = at(0.5): pp
        settlement = at(1): ux
        outflow = integral(x_max): wx*nx
        ",
    );
    // The series of Terzaghi for a layer that is drained on one side.
    let stiffness = 1e7 * 0.75 / (1.25 * 0.5);
    let time = 200.0 * 1e-13 / 1e-3 * stiffness;
    let series = |term: &dyn Fn(f64) -> f64| -> f64 {
        let odd = (0..50).map(|n| (f64::from(n) + 0.5) * PI);
        odd.map(|m| 2.0 / m * (-m * m * time).exp() * term(m)).sum()
    };
    assert!((0.1..0.5).contains(&time));
    let pressure = |x: f64| 1e4 * series(&|m| (m * (1.0 - x)).sin());
    check(&results, "bottom", pressure(0.0), 1e-3);
    check(&results, "middle", pressure(0.5), 1e-3);
    let remaining = series(&|m| 1.0 / m);
    let settlement = -1e4 / stiffness * (1.0 - remaining);
    check(&results, "settlement", settlement, 1e-3);
    let outflow = 1e-10 * 1e4 * series(&|m| m);
    check(&results, "outflow", outflow, 5e-3);
}

#[test]
fn a_squeezed_slab_gains_pressure_while_its_sides_drain() {
    // A slab between two smooth rigid plates, one quarter of it. As the sides drain and become
    // softer, the middle carries more of the load, and its pressure rises above that at the start.
    let (load, shear, poisson, modulus) = (2e6, 48e6, 0.25, 1200e6);
    let bulk = 80e6;
    let skempton = modulus / (bulk + modulus);
    let part = skempton * (1.0 - 2.0 * poisson);
    let undrained = (3.0 * poisson + part) / (3.0 - part);
    // Ref. Haghighat2021 prints `bulk` instead of the stiffness without strain to the side.
    let diffusivity = 1e-12 / 0.6e-3 / (1.0 / modulus + 1.0 / (bulk + 4.0 / 3.0 * shear));
    let roots: Vec<f64> = (0..60)
        .map(|n| {
            // tan(a) = a (1 - poisson)/(undrained - poisson)
            let excess = |a: f64| a.sin() * (undrained - poisson) - a * a.cos() * (1.0 - poisson);
            let (mut low, mut high) = (f64::from(n) * PI + 1e-3, (f64::from(n) + 0.5) * PI);
            let sign = excess(high).signum();
            for _ in 0..60 {
                let middle = 0.5 * (low + high);
                if excess(middle).signum() == sign {
                    high = middle;
                } else {
                    low = middle;
                }
            }
            0.5 * (low + high)
        })
        .collect();
    let mut pressures = Vec::new();
    for time in [0.2, 2.0] {
        let results = solve(&format!(
            "
            [geometry]
            rectangle = 0, 0, 1, 1
            [mesh]
            divisions = 24, 24
            [material.soil]
            youngs_modulus = 120e6
            poisson_ratio = 0.25
            permeability = 1e-12
            viscosity = 0.6e-3
            storage = 1/1200e6
            [solid]
            [solid.x_min]
            displacement = 0, free
            [solid.y_min]
            displacement = free, 0
            [solid.y_max]
            force = 0, 1e13*(plate - uy)
            [global.plate]
            storage = 0
            source = -2e6
            [global.plate.y_max]
            average = -1e13*(plate - uy)
            [porous]
            [porous.x_max]
            pressure = 0
            [study]
            end = {time}
            tolerance = 1e-4
            first_step = 1e-4
            [results]
            middle = at(0, 0): pp
            half = at(0.5, 0.5): pp
            settlement = average(y_max): uy
            side = average(x_max): ux
            "
        ));
        let series = |term: &dyn Fn(f64, f64, f64) -> f64| -> f64 {
            let terms = roots.iter().map(|&a| {
                let (sin, cos) = a.sin_cos();
                term(a, sin, cos) / (a - sin * cos) * (-a * a * diffusivity * time).exp()
            });
            terms.sum()
        };
        let pressure = |x: f64| {
            let sum = series(&|a, sin, cos| sin * ((a * x).cos() - cos));
            2.0 * load * skempton * (1.0 + undrained) / 3.0 * sum
        };
        let sum = series(&|_, sin, cos| sin * cos);
        let settlement = load / shear * ((1.0 - undrained) * sum - 0.5 * (1.0 - poisson));
        let side = load / shear * (0.5 * poisson + (1.0 - undrained) * sum);
        check(&results, "middle", pressure(0.0), 2e-3);
        check(&results, "half", pressure(0.5), 2e-3);
        check(&results, "settlement", settlement, 1e-3);
        check(&results, "side", side, 1e-3);
        pressures.push(find(&results, "middle"));
    }
    let start = load * skempton * (1.0 + undrained) / 3.0;
    assert!(pressures[0] > 1.05 * start && pressures[1] < start);
}

#[test]
fn wet_ground_settles_far() {
    // The surface sinks by a good part of the height, and all water that was there leaves.
    let results = solve(
        "
        [geometry]
        interval = 0, 1
        [mesh]
        divisions = 160
        [material.clay]
        youngs_modulus = 1e7
        poisson_ratio = 0.25
        permeability = 1e-12
        viscosity = 1e-3
        [solid]
        large_deformation
        [solid.x_min]
        fixed
        [solid.x_max]
        force = -4e6
        [porous]
        [porous.x_max]
        pressure = 0
        [global.lost]
        [global.lost.surface]
        boundaries = x_max
        integral = wx*nx
        [study]
        end = 1000
        tolerance = 1e-4
        first_step = 1e-3
        [results]
        settlement = at(1): ux
        lost = average: lost
        pressure = max: pp
        ",
    );
    let settlement = -find(&results, "settlement");
    assert!(settlement > 0.2 && find(&results, "pressure") < 1.0);
    check(&results, "lost", settlement, 1e-3);
    // Without water, the solid carries the load alone.
    let (shear, lame) = (1e7 / 2.5, 1e7 * 0.25 / (1.25 * 0.5));
    let stretch = 1.0 - settlement;
    let force = shear * (stretch - 1.0 / stretch) + lame * stretch.ln() / stretch;
    assert!((force / -4e6 - 1.0).abs() < 1e-4, "{force}");
}

#[test]
fn water_presses_layered_ground_apart() {
    // The strain of each axis follows from the pressure alone.
    for (switch, tolerance) in [("", 1e-9), ("large_deformation", 1e-3)] {
        let results = solve(&format!(
            "
            [geometry]
            box = 0, 0, 0, 1, 1, 1
            [mesh]
            divisions = 2, 2, 2
            [material.shale]
            youngs_modulus = 2e10, 1e10, 5e9
            poisson_ratio = 0.2, 0.1, 0.3
            shear_modulus = 4e9, 3e9, 2e9
            permeability = 1e-15
            viscosity = 1e-3
            [solid]
            {switch}
            [solid.x_min]
            displacement = 0, free, free
            [solid.y_min]
            displacement = free, 0, free
            [solid.z_min]
            displacement = free, free, 0
            [porous]
            [porous.all]
            boundaries = x_min, x_max, y_min, y_max, z_min, z_max
            pressure = 1e6
            [results]
            x = average(x_max): ux
            y = average(y_max): uy
            z = average(z_max): uz
            "
        ));
        let (x, y, z) = (2e10, 1e10, 5e9);
        check(&results, "x", 1e6 * (1.0 - 0.2 - 0.1) / x, tolerance);
        check(
            &results,
            "y",
            1e6 * (1.0 / y - 0.2 / x - 0.3 / y),
            tolerance,
        );
        check(
            &results,
            "z",
            1e6 * (1.0 / z - 0.1 / x - 0.3 / y),
            tolerance,
        );
    }
}

#[test]
fn wet_ground_freezes() {
    // Heat first warms the ground and then melts the ice in its pores.
    let results = solve(
        "
        [geometry]
        interval = 0, 0.1
        [mesh]
        divisions = 10
        [material.ground]
        conductivity = 2
        density = 2000
        heat_capacity = 1000
        latent_heat = 5e4
        melting_range = 272, 273
        permeability = 1e-12
        viscosity = 1e-3
        fluid_density = 1000
        fluid_heat_capacity = 4200
        [porous]
        [porous.ends]
        boundaries = x_min, x_max
        pressure = 0
        [heat]
        initial = 270
        source = 1e6
        [study]
        end = 60
        tolerance = 1e-4
        [results]
        melted = average: melted
        temperature = average: T
        ",
    );
    // 60 MJ/m^3, of which warming to the middle of the range takes 5 MJ/m^3.
    let melted = (60.0 - 2.0 * (find(&results, "temperature") - 270.0)) / 100.0;
    check(&results, "melted", melted, 1e-3);
    assert!((0.5..0.6).contains(&melted));
}

#[test]
fn directional_solids_turn_and_stretch() {
    // Fibers along a strip that is pulled to 1.3 times its length.
    let results = solve(
        "
        [geometry]
        box = 0, 0, 0, 1, 0.1, 0.1
        [mesh]
        divisions = 2, 1, 1
        [material.fibers]
        youngs_modulus = 1e9, 1e7, 1e7
        poisson_ratio = 0, 0, 0
        shear_modulus = 5e6, 5e6, 5e6
        [solid]
        large_deformation
        [solid.x_min]
        displacement = 0, 0, 0
        [solid.x_max]
        displacement = 0.3, free, free
        [results]
        force = reaction(x_max): ux
        ",
    );
    let stretch = 1.3_f64;
    let force = 1e9 * (stretch.powi(2) - 1.0) / 2.0 * stretch * 0.01;
    check(&results, "force", force, 1e-6);

    // A block turns by 60 degrees around its edge without any stress.
    let results = solve(
        "
        [parameters]
        a = pi/3
        [geometry]
        rectangle = 0, 0, 1, 1
        [mesh]
        divisions = 2, 2
        [material.wood]
        youngs_modulus = 1e10, 5e8, 1e9
        poisson_ratio = 0.3, 0.4, 0.3
        shear_modulus = 7e8, 7e8, 1e8
        [solid]
        large_deformation
        initial = x*(cos(a) - 1) - y*sin(a), x*sin(a) + y*(cos(a) - 1)
        [solid.x_min]
        displacement = -y*sin(a), y*(cos(a) - 1)
        [results]
        stress = max: von_mises
        corner = at(1, 0): uy
        ",
    );
    assert!(find(&results, "stress") < 1.0);
    check(&results, "corner", (PI / 3.0).sin(), 1e-9);
}

#[test]
fn damping_is_possible_for_large_deformations() {
    // For small movements, both kinds of deformation lose the same energy.
    let results = |switch: &str| {
        solve(&format!(
            "
            [geometry]
            interval = 0, 1
            [mesh]
            divisions = 10
            [material.a]
            youngs_modulus = 1e6
            poisson_ratio = 0.3
            density = 1000
            stiffness_damping = 2e-3
            [solid]
            {switch}
            inertia
            initial = 1e-4*x
            [solid.x_min]
            fixed
            [study]
            end = 0.1
            tolerance = 1e-5
            [results]
            end = at(1): ux
            "
        ))
    };
    let expected = results("");
    let large = results("large_deformation");
    check(&large, "end", find(&expected, "end"), 1e-2);
    assert!(find(&expected, "end").abs() < 0.9e-4);
}

#[test]
fn water_carries_heat_and_salt_through_sand() {
    let results = solve(
        "
        [parameters]
        w = 1e-5
        [geometry]
        interval = 0, 0.2
        [mesh]
        divisions = 60
        [material.sand]
        permeability = 1e-11
        viscosity = 1e-3
        porosity = 0.4
        diffusivity = 2e-6, 5e-7
        conductivity = 2
        fluid_density = 1000
        fluid_heat_capacity = 4200
        [porous]
        [porous.x_min]
        inflow = w
        [porous.x_max]
        pressure = 2e3
        [heat]
        [heat.x_min]
        temperature = 300
        [heat.x_max]
        temperature = 310
        [species]
        names = salt, sugar
        [species.x_min]
        concentration = 0, 3
        [species.x_max]
        concentration = 1, 0
        [results]
        pressure = at(0): pp
        salt = at(0.15): salt
        sugar = at(0.18): sugar
        flux = at(0.1): wx*sugar + j_sugar_x
        temperature = at(0.1): T
        ",
    );
    check(&results, "pressure", 2e3 + 1e-5 * 0.2 / 1e-8, 1e-9);
    // Between two prescribed values, transport bends the profile exponentially.
    let profile = |x: f64, ratio: f64| ((ratio * x).exp_m1()) / ((ratio * 0.2).exp_m1());
    let salt = profile(0.15, 1e-5 / (0.4 * 2e-6));
    check(&results, "salt", salt, 1e-6);
    let ratio = 1e-5 / (0.4 * 5e-7);
    check(&results, "sugar", 3.0 * (1.0 - profile(0.18, ratio)), 1e-5);
    let flux = 3e-5 * (1.0 + 1.0 / (ratio * 0.2).exp_m1());
    check(&results, "flux", flux, 1e-4);
    let temperature = 300.0 + 10.0 * profile(0.1, 1e-5 * 4.2e6 / 2.0);
    check(&results, "temperature", temperature, 1e-7);
}

#[test]
fn substances_react_while_they_diffuse() {
    let results = solve(
        "
        [parameters]
        k = 3e-4
        [geometry]
        interval = 0, 1e-2
        [mesh]
        divisions = 20
        [material.water]
        diffusivity = 1e-9
        [species]
        names = a, b
        source = -k*a, k*a - 2*k*b
        [species.x_max]
        concentration = 5, 0
        [results]
        a = at(9e-3): a
        b = at(9e-3): b
        supply = reaction(x_max): a
        ",
    );
    let decay = |rate: f64, x: f64| {
        let m = (rate / 1e-9_f64).sqrt();
        (m * x).cosh() / (m * 1e-2).cosh()
    };
    let (slow, fast) = (decay(3e-4, 9e-3), decay(6e-4, 9e-3));
    check(&results, "a", 5.0 * slow, 2e-3);
    check(&results, "b", 5.0 * (slow - fast), 2e-3);
    let supply = 5.0 * (3e-4_f64 * 1e-9).sqrt();
    check(&results, "supply", supply, 2e-3);
}

#[test]
fn ions_gather_where_their_energy_is_low() {
    let results = solve(
        "
        [geometry]
        interval = 0, 1e-6
        [mesh]
        divisions = 20
        [material.water]
        diffusivity = 1e-9, 2e-9
        relative_permittivity = 80
        [electric]
        kind = static
        [electric.x_min]
        potential = 0
        [electric.x_max]
        potential = 0.05
        [species]
        names = cation, anion
        charges = 1, -2
        temperature = 300
        [species.x_min]
        concentration = 10, 5
        [results]
        cation = at(1e-6): cation
        anion = at(0.5e-6): anion
        ",
    );
    // The distribution of Boltzmann.
    let thermal = 8.314462618 * 300.0 / 96485.33212;
    check(&results, "cation", 10.0 * (-0.05_f64 / thermal).exp(), 1e-6);
    check(&results, "anion", 5.0 * (2.0 * 0.025 / thermal).exp(), 1e-5);
}

#[test]
fn a_filter_resists_the_flow_in_a_duct() {
    let results = solve(
        "
        [geometry]
        rectangle = 0, 0, 3, 1
        [domains]
        filter = 1, 0, 2, 1
        [mesh]
        divisions = 12, 4
        [material.air]
        domains = rest
        density = 1.2
        viscosity = 2e-5
        diffusivity = 0.01
        [material.fleece]
        domains = filter
        permeability = 1e-9
        viscosity = 2e-5
        porosity = 0.9
        diffusivity = 0.02
        [flow]
        domains = rest
        [flow.x_min]
        velocity = 0.01, 0
        [flow.sides]
        boundaries = y_min, y_max
        velocity = free, 0
        [porous]
        domains = filter
        [species]
        names = smoke
        [species.x_min]
        concentration = 1
        [species.x_max]
        concentration = 0
        [results]
        before = at(0.5, 0.5): p
        behind = at(2.5, 0.5): p
        inside = at(1.5, 0.3): pp
        speed = at(1.5, 0.3): wx
        outflow = integral(x_max): vx
        smoke_1 = at(1, 0.5): smoke
        smoke_2 = at(2, 0.5): smoke
        ",
    );
    let drop = 0.01 * 2e-5 / 1e-9;
    check(&results, "before", drop, 1e-6);
    check(&results, "inside", drop / 2.0, 1e-6);
    check(&results, "speed", 0.01, 1e-6);
    check(&results, "outflow", 0.01, 1e-6);
    let behind = results.iter().find(|(name, _)| name == "behind").unwrap();
    assert!(behind.1.abs() < 1e-6 * drop);
    // In each layer, the flux `v c - D dc/dx` is the same.
    let factors = [0.01 / 0.01, 0.01 / 0.018, 0.01 / 0.01].map(f64::exp);
    let flux = 1.0 / (1.0 - 1.0 / (factors[0] * factors[1] * factors[2]));
    let first = flux + (1.0 - flux) * factors[0];
    let second = flux + (first - flux) * factors[1];
    check(&results, "smoke_1", first, 1e-4);
    check(&results, "smoke_2", second, 1e-4);
}

#[test]
fn equations_of_the_user() {
    // The equation of Burgers has a front that travels with constant shape.
    let results = solve(
        "
        [parameters]
        nu = 0.02
        [geometry]
        interval = 0, 2
        [mesh]
        divisions = 100
        [equation.u]
        storage = 1
        flux = u^2/2 - nu*u_x
        initial = 0.5 - 0.5*tanh((x - 0.5)/(4*nu))
        [equation.u.x_min]
        value = 1
        [study]
        end = 1.5
        tolerance = 1e-5
        [results]
        front = at(1.25): u
        behind = at(1.2): u
        ",
    );
    check(&results, "front", 0.5, 2e-3);
    let behind = 0.5 + 0.5 * (0.05 / (4.0 * 0.02_f64)).tanh();
    check(&results, "behind", behind, 2e-3);

    // Sources add up, and the flux is given for each domain.
    let results = solve(
        "
        [geometry]
        interval = 0, 2
        [domains]
        left = 0, 1
        right = 1, 2
        [mesh]
        divisions = 4
        [equation.u]
        source = 2
        [equation.u.left]
        flux = -u_x
        source = 4
        [equation.u.right]
        flux = -3*u_x
        source = -2
        [equation.u.x_min]
        inflow = 2 - u
        [equation.u.x_max]
        value = 0
        [results]
        start = at(0): u
        contact = at(1): u
        ",
    );
    // With `u = s` at the start, `8 - s` flows through the right part, and
    // `u = 2 s - 5` at the contact.
    check(&results, "start", 23.0 / 7.0, 1e-9);
    check(&results, "contact", 11.0 / 7.0, 1e-9);
}

#[test]
fn a_gap_closes_before_two_bars_push_each_other() {
    let model = |push: f64| {
        format!(
            "
            [geometry]
            interval = 0, 2
            [domains]
            a = 0, 1
            b = 1, 2
            [mesh]
            divisions = 10
            [material.soft]
            domains = a
            youngs_modulus = 1e9
            poisson_ratio = 0
            conductivity = 2
            [material.hard]
            domains = b
            youngs_modulus = 3e9
            poisson_ratio = 0
            conductivity = 1
            [solid]
            [solid.x_min]
            displacement = {push}
            [solid.x_max]
            fixed
            [solid.a/b]
            contact
            gap = 1e-3
            [heat]
            [heat.x_min]
            temperature = 100
            [heat.x_max]
            temperature = 0
            [heat.a/b]
            contact_conductance = 1 + 2e-6*contact_pressure
            [results]
            force = reaction(x_min): ux
            pressure = integral(a/b): contact_pressure
            contact = at(0.999999999): ux
            other = at(1.000000001): ux
            heat = reaction(x_min): T
            "
        )
    };
    let results = solve(&model(0.5e-3));
    assert!(results[0].1.abs() < 1e-3 && results[1].1.abs() < 1e-3);
    check(&results, "contact", 0.5e-3, 1e-9);
    check(&results, "heat", 100.0 / 2.5, 1e-9);
    let results = solve(&model(3e-3));
    // What is left of the push after closing the gap shortens both bars.
    let force = 2e-3 / (1e-9 + 1.0 / 3e9);
    check(&results, "force", force, 1e-9);
    check(&results, "pressure", force, 1e-9);
    check(&results, "contact", 3e-3 - force / 1e9, 1e-7);
    check(&results, "other", force / 3e9, 1e-7);
    let resistance = 0.5 + 1.0 + 1.0 / (1.0 + 2e-6 * force);
    check(&results, "heat", 100.0 / resistance, 1e-9);
}

#[test]
fn a_ring_is_shrunk_onto_a_shaft() {
    let results = solve(
        "
        [parameters]
        interference = 2e-5
        [geometry]
        [sketch]
        o = point 0, 0
        a = point 0.02, 0
        b = point 0.04, 0
        c = point 0, 0.04
        d = point 0, 0.02
        shaft_bottom = line o, a
        ring_bottom = line a, b
        outside = arc o, b, c
        ring_left = line c, d
        shaft_left = line d, o
        fit = arc o, a, d
        shaft = domain shaft_bottom, fit, shaft_left
        ring = domain ring_bottom, outside, ring_left, fit
        [mesh]
        size = 0.003
        [material.steel]
        domains = shaft
        youngs_modulus = 210e9
        poisson_ratio = 0.3
        [material.aluminium]
        domains = ring
        youngs_modulus = 70e9
        poisson_ratio = 0.33
        [solid]
        out_of_plane = stress
        [solid.bottom]
        boundaries = shaft_bottom, ring_bottom
        displacement = free, 0
        [solid.left]
        boundaries = shaft_left, ring_left
        displacement = 0, free
        [solid.fit]
        contact
        gap = -interference
        [results]
        pressure = average(fit): contact_pressure
        shaft_stress = at(0.005, 0.005): sxx
        hoop = at(0.03, 0): syy
        ",
    );
    // The solution of Lamé.
    let (a, b): (f64, f64) = (0.02, 0.04);
    let ratio = (b * b + a * a) / (b * b - a * a);
    let pressure = 2e-5 / (a * ((ratio + 0.33) / 70e9 + 0.7 / 210e9));
    check(&results, "pressure", pressure, 1e-3);
    check(&results, "shaft_stress", -pressure, 1e-3);
    let r: f64 = 0.03;
    let hoop = pressure * a * a / (b * b - a * a) * (1.0 + b * b / (r * r));
    check(&results, "hoop", hoop, 1e-2);
}

#[test]
fn friction_holds_a_block_until_the_pull_is_too_strong() {
    let solve_block = |pull: &str, contact: &str, study: &str| {
        let results = solve(&format!(
            "
            [geometry]
            rectangle = 0, 0, 1, 1
            [domains]
            base = 0, 0, 1, 0.5
            block = 0, 0.5, 1, 1
            [mesh]
            divisions = 4, 4
            [material.any]
            youngs_modulus = 1e9
            poisson_ratio = 0
            [solid]
            [solid.y_min]
            fixed
            {contact}
            [solid.y_max]
            displacement = {pull}, -1e-3
            {study}
            [results]
            shear = reaction(y_max): ux
            normal = reaction(y_max): uy
            "
        ));
        [results[0].1, results[1].1]
    };
    let contact = "[solid.base/block]\ncontact\nfriction = 0.3";
    // A weak pull changes nothing compared to a single piece.
    let [glued, _] = solve_block("2e-5", "", "");
    let [held, _] = solve_block("2e-5", contact, "");
    assert!((held / glued - 1.0).abs() < 1e-3, "{held} {glued}");
    let [shear, normal] = solve_block("5e-3", contact, "");
    assert!((shear / normal + 0.3).abs() < 1e-6, "{shear} {normal}");
    // Without friction, the block moves freely.
    let [shear, _] = solve_block("5e-3", "[solid.base/block]\ncontact", "");
    assert!(shear.abs() < 1e-3);
    // On the way back, friction acts in the other direction.
    let pull = "5e-3*min(t, 2 - t)";
    let forth = solve_block(pull, contact, "[study]\nend = 1\nstep = 0.1");
    let back = solve_block(pull, contact, "[study]\nend = 2\nstep = 0.1");
    assert!((forth[0] / forth[1] + 0.3).abs() < 1e-6, "{forth:?}");
    assert!((back[0] / back[1] - 0.3).abs() < 1e-6, "{back:?}");
}

#[test]
fn faces_of_a_crack_slide_with_friction() {
    // A sloping crack of length 2 in a large plate that is compressed from the sides. Exact
    // solution in ref. Frigo2025.
    let (slope, stiffness, ratio) = (20_f64.to_radians(), 1e5, 0.4_f64);
    let slip = |friction: f64, along: f64| {
        let place = |side: f64| {
            let (x, y) = (along * slope.cos(), along * slope.sin());
            let away = 1e-6 * side;
            format!("at({}, {})", x - away * slope.sin(), y + away * slope.cos())
        };
        let (above, below) = (place(1.0), place(-1.0));
        let results = solve(&format!(
            "
            [parameters]
            slope = {slope}
            box = 20
            [geometry]
            [sketch]
            a = point -box, -box
            b = point box, -box
            c = point box, box*tan(slope)
            d = point box, box
            e = point -box, box
            f = point -box, -box*tan(slope)
            p = point -cos(slope), -sin(slope)
            q = point cos(slope), sin(slope)
            bottom = line a, b
            lower_right = line b, c
            upper_right = line c, d
            top = line d, e
            upper_left = line e, f
            lower_left = line f, a
            before = line f, p
            crack = line p, q
            behind = line q, c
            lower = domain bottom, lower_right, behind, crack, before, lower_left
            upper = domain top, upper_left, before, crack, behind, upper_right
            [mesh]
            size = 4
            growth = 0.2
            [mesh.curves]
            crack = 0.02
            [material.rock]
            youngs_modulus = {stiffness}
            poisson_ratio = {ratio}
            [solid]
            [solid.crack]
            contact
            friction = {friction}
            [solid.left]
            boundaries = upper_left, lower_left
            displacement = 0, free
            [solid.right]
            boundaries = upper_right, lower_right
            force = -1, 0
            [solid.bottom]
            displacement = free, 0
            [results]
            x1 = {above}: ux
            y1 = {above}: uy
            x2 = {below}: ux
            y2 = {below}: uy
            "
        ));
        let [x1, y1, x2, y2] = [0, 1, 2, 3].map(|i| results[i].1);
        ((x1 - x2) * slope.cos() + (y1 - y2) * slope.sin()).abs()
    };
    let friction = 30_f64.to_radians().tan();
    let load = slope.sin() * (slope.cos() - slope.sin() * friction);
    for along in [0.0, 0.5_f64] {
        let exact = 4.0 * (1.0 - ratio * ratio) / stiffness * load * (1.0 - along * along).sqrt();
        let found = slip(friction, along);
        assert!((found / exact - 1.0).abs() < 1e-2, "{found} {exact}");
    }
    // It does not slide if friction exceeds the tangent of the angle between load and normal.
    assert!(slip(3.0, 0.0) < 1e-3 * load / stiffness);
}

#[test]
fn pressed_cylinders_stick_in_the_middle_and_slip_outside() {
    // Two equal cylinders are pressed together and then pushed sideways. Solution of Cattaneo
    // and Mindlin for the shear stress as given in ref. Akula2019.
    let (friction, radius, stiffness, ratio) = (0.2, 0.1, 210e9, 0.3);
    let places = [0.0, 1.5e-4, 3.6e-4];
    let stresses: String = places
        .iter()
        .enumerate()
        .map(|(i, x)| format!("shear_{i} = at({x}, -1e-8): sxy\n"))
        .collect();
    let results = solve(&format!(
        "
        [parameters]
        size = 0.02
        [geometry]
        [sketch]
        a = point -size, -size
        b = point size, -size
        c = point size, 0
        d = point 0.5e-3, 0
        e = point -0.5e-3, 0
        f = point -size, 0
        g = point size, size
        h = point -size, size
        bottom = line a, b
        lower_right = line b, c
        far_right = line c, d
        fit = line d, e
        far_left = line e, f
        lower_left = line f, a
        upper_right = line c, g
        top = line g, h
        upper_left = line h, f
        lower = domain bottom, lower_right, far_right, fit, far_left, lower_left
        upper = domain far_left, fit, far_right, upper_right, top, upper_left
        [mesh]
        size = 0.002
        growth = 0.2
        [mesh.curves]
        fit = 1e-5
        [material.steel]
        youngs_modulus = {stiffness}
        poisson_ratio = {ratio}
        [solid]
        [solid.bottom]
        fixed
        [solid.top]
        displacement = 0.5e-6*max(t - 1, 0), -4e-6*min(t, 1)
        [solid.joint]
        boundaries = fit, far_left, far_right
        contact
        friction = {friction}
        gap = x^2/(2*{radius})
        [study]
        end = 2
        step = 0.5
        [results]
        press = reaction(bottom): uy
        push = reaction(bottom): ux
        normal = at(0, -1e-8): syy
        {stresses}
        "
    ));
    let [press, push] = ["press", "push"].map(|name| find(&results, name).abs());
    let width = (8.0 * press * radius * (1.0 - ratio * ratio) / (PI * stiffness)).sqrt();
    let largest = 2.0 * press / (PI * width);
    let normal = -find(&results, "normal");
    assert!((normal / largest - 1.0).abs() < 1e-2, "{normal} {largest}");
    let stick = width * (1.0 - push / (friction * press)).sqrt();
    // The last place slips, the others stick.
    assert!(places[1] < stick && stick < places[2] && places[2] < width);
    for (i, x) in places.iter().enumerate() {
        let part = |half: f64| (half * half - x * x).max(0.0).sqrt() / width;
        let exact = friction * largest * (part(width) - part(stick));
        let found = find(&results, &format!("shear_{i}")).abs();
        assert!((found / exact - 1.0).abs() < 1e-2, "{x}: {found} {exact}");
    }
}

/// Two rings, of which the inner one is widened by a tenth and turned at its hole.
fn rings(rest: &str) -> String {
    format!(
        "
        [geometry]
        [sketch]
        hole = circle 0, 0, 1
        middle = circle 0, 0, 2
        edge = circle 0, 0, 3
        inner = domain middle; hole
        outer = domain edge; middle
        [solid.hole]
        displacement = grown*(x*cos(angle) - y*sin(angle)) - x, grown*(x*sin(angle) + y*cos(angle)) - y
        {rest}
        "
    )
}

#[test]
fn a_rubber_ring_turns_in_another_one_as_if_it_rested() {
    let results = solve(&rings(
        "
        [parameters]
        grown = 1 + 0.1*min(1, 5*t)
        angle = t
        [mesh]
        size = 0.4
        [material.soft]
        domains = inner
        mooney_rivlin = 0.5e6, 0
        conductivity = 1
        density = 1
        heat_capacity = 1e-6
        [material.hard]
        domains = outer
        mooney_rivlin = 1e6, 0
        conductivity = 2
        density = 1
        heat_capacity = 1e-6
        [solid]
        large_deformation
        [solid.edge]
        spring = 1e5
        [solid.middle]
        contact
        [heat]
        [heat.hole]
        temperature = 100
        [heat.edge]
        temperature = 0
        [heat.middle]
        contact_conductance = 4
        [study]
        end = 1
        step = 0.2
        [results]
        force = integral(middle): contact_pressure
        heat = reaction(hole): T
        ",
    ));
    // The rubber keeps its volume, so that all radii are known.
    let change = 1.1_f64.powi(2) - 1.0;
    let [middle, edge] = [2.0_f64, 3.0].map(|r| (r * r + change).sqrt());
    // Balance along the radius with the stresses for a stretch of `r/R`.
    let slope = |r: f64| {
        let initial = r * r - change;
        2e6 * (r * r / initial - initial / (r * r)) / r
    };
    let count = 1000;
    let step = (edge - middle) / f64::from(count);
    let points = (0..count).map(|i| middle + (f64::from(i) + 0.5) * step);
    let support = 1e5 * (edge - 3.0) * 3.0 / edge;
    let pressure = support + points.map(slope).sum::<f64>() * step;
    check(&results, "force", 2.0 * PI * middle * pressure, 0.01);
    let resistance = (middle / 1.1).ln() + 1.0 / (4.0 * middle) + (edge / middle).ln() / 2.0;
    check(&results, "heat", 2.0 * PI * 100.0 / resistance, 1e-3);
}

#[test]
fn friction_resists_a_turning_ring() {
    let results = |angle: &str, solid: &str, study: &str| {
        let results = solve(&rings(&format!(
            "
            [parameters]
            grown = 1 + 0.1*min(1, 4*t)
            angle = {angle}
            [mesh]
            size = 0.3
            [material.soft]
            domains = inner
            youngs_modulus = 1e6
            poisson_ratio = 0.3
            [material.hard]
            domains = outer
            youngs_modulus = 2e6
            poisson_ratio = 0.3
            [solid]
            {solid}
            [solid.edge]
            fixed
            [solid.middle]
            contact
            friction = 0.3
            [study]
            {study}
            [results]
            force = integral(middle): contact_pressure
            torque = integral(edge): y*(sxx*nx + sxy*ny) - x*(sxy*nx + syy*ny)
            radius = average(middle): sqrt((x + ux)^2 + (y + uy)^2)
            "
        )));
        let [force, torque, radius] = [0, 1, 2].map(|i| results[i].1);
        [force, torque / force, radius]
    };
    // Every point slides along the other ring.
    let [_, ratio, radius] = results("0.5*t", "large_deformation", "end = 1\nstep = 0.25");
    assert!(
        (ratio / (0.3 * radius) - 1.0).abs() < 5e-3,
        "{ratio} {radius}"
    );
    // All points stick or slide at once here, which is hard to find.
    let [_, ratio, _] = results("0.5*t", "", "end = 0.25\nstep = 0.25");
    assert!(ratio > 0.0 && ratio < 0.3 * 2.0 * 1.005, "{ratio}");
}

#[test]
fn separate_blocks_are_pressed_together() {
    let model = |solid: &str, push: f64| {
        solve(&format!(
            "
            [shape.low]
            box = 0, 0, 0, 1, 1, 0.5
            [shape.high]
            box = 0, 0, 0.55, 1, 1, 1.05
            [geometry]
            shapes = low, high
            [mesh]
            size = 0.5
            [material.soft]
            domains = low
            youngs_modulus = 1e6
            poisson_ratio = 0.3
            conductivity = 1
            [material.hard]
            domains = high
            youngs_modulus = 2e6
            poisson_ratio = 0.3
            conductivity = 2
            [solid]
            {solid}
            [solid.low_z_min]
            fixed
            [solid.high_z_max]
            displacement = 0, 0, {push}
            [solid.sides_x]
            boundaries = low_x_min, low_x_max, high_x_min, high_x_max
            displacement = 0, free, free
            [solid.sides_y]
            boundaries = low_y_min, low_y_max, high_y_min, high_y_max
            displacement = free, 0, free
            [solid.low_z_max]
            contact_with = high_z_min
            [heat]
            [heat.low_z_min]
            temperature = 100
            [heat.high_z_max]
            temperature = 0
            [heat.low_z_max]
            contact_conductance = 4
            [results]
            force = reaction(low_z_min): uz
            heat = reaction(low_z_min): T
            "
        ))
    };
    // Both are kept from getting wider.
    let shear = 1e6 / 2.6;
    let lame = 1e6 * 0.3 / (1.3 * 0.4);
    let results = model("", -0.06);
    check(&results, "force", (2.0 * shear + lame) * 0.01 / 0.75, 1e-3);
    check(&results, "heat", 100.0 / (0.5 + 0.25 + 0.25), 1e-3);
    let results = model("large_deformation", -0.3);
    let pressure = |stretch: f64| shear * (1.0 / stretch - stretch) - lame * stretch.ln() / stretch;
    // The heights of both add up to what is left.
    let (mut low, mut high) = (0.5, 1.0);
    for _ in 0..60 {
        let middle: f64 = (low + high) / 2.0;
        if pressure(middle) > 2.0 * pressure(1.5 - middle) {
            low = middle;
        } else {
            high = middle;
        }
    }
    check(&results, "force", pressure(low), 1e-3);
    let resistance = 0.5 * low + 0.25 + 0.25 * (1.5 - low);
    check(&results, "heat", 100.0 / resistance, 1e-3);
}

#[test]
fn a_squeezed_ring_rolls_half_as_far_as_the_lid() {
    let results = solve(
        "
        [parameters]
        squeeze = 0.8e-3
        [geometry]
        [sketch]
        a = point -5e-3, -1.5e-3
        b = point 5e-3, -1.5e-3
        c = point 5e-3, 0
        d = point -5e-3, 0
        e = point -7e-3, 4.01e-3
        f = point 5e-3, 4.01e-3
        g = point 5e-3, 5.5e-3
        h = point -7e-3, 5.5e-3
        ground = line a, b
        wall_right = line b, c
        groove = line c, d
        wall_left = line d, a
        face = line e, f
        lid_right = line f, g
        handle = line g, h
        lid_left = line h, e
        surface = circle 0, 2.005e-3, 2e-3
        base = domain ground, wall_right, groove, wall_left
        lid = domain face, lid_right, handle, lid_left
        ring = domain surface
        [mesh]
        size = 1e-3
        [mesh.curves]
        surface = 0.5e-3
        [material.rubber]
        domains = ring
        youngs_modulus = 4e6
        poisson_ratio = 0.4
        [material.metal]
        domains = base, lid
        youngs_modulus = 7e10
        poisson_ratio = 0.33
        [solid]
        large_deformation
        [solid.ground]
        fixed
        [solid.handle]
        displacement = 3e-3*max(0, t - 0.4)/0.6, -squeeze*min(1, t/0.4)
        [solid.surface]
        contact_with = groove, face
        friction = 0.4
        [study]
        end = 1
        step = 0.2
        [results]
        movement = average(ring): ux
        ",
    );
    check(&results, "movement", 1.5e-3, 0.01);
}

/// The entries of `[gas]` for elements and for control volumes, both with slopes.
const GAS_METHODS: [&str; 2] = ["order = 1", "method = volumes"];

#[test]
fn a_gas_seeps_through_a_hot_plug() {
    for method in GAS_METHODS {
        check_a_gas_seeps_through_a_hot_plug(method);
    }
}

fn check_a_gas_seeps_through_a_hot_plug(method: &str) {
    // The pressure is 1 in front of the plug with this permeability. The temperature of
    // the gas rises by the energy of its movement as it slows down.
    let start = 1.0 + 0.5 * 0.1_f64.powi(2) / 3.5;
    let mean = start + (2.0 - start) * (1.0 - (-1.0_f64).exp());
    let permeability = 2.0 * 0.1 * mean / (1.0 - 0.5_f64.powi(2));
    let results = solve(&format!(
        "
        [geometry]
        interval = 0, 2
        [domains]
        duct = 0, 1
        plug = 1, 2
        [mesh]
        divisions = 20
        [material.plug]
        domains = plug
        permeability = {permeability}
        viscosity = 1
        fluid_density = pp/T
        fluid_heat_capacity = 3.5
        conductivity = 0.35
        [gas]
        domains = duct
        {method}
        heat_capacity_ratio = 1.4
        gas_constant = 1
        initial = 1, 0.1, 1
        [gas.x_min]
        state = 1, 0.1, 1
        [porous]
        domains = plug
        compressible
        initial = 1
        [porous.x_max]
        pressure = 0.5
        [heat]
        domains = plug
        initial = 1
        [heat.x_max]
        temperature = 2
        [results]
        speed = at(0.9): vx
        mass = reaction(x_max): pp
        temperature = at(1.5): T
        pressure = at(1.5): pp
        "
    ));
    check(&results, "speed", 0.1, 1e-4);
    check(&results, "mass", -0.1, 1e-4);
    let half = (-0.5_f64).exp();
    let temperature = start + (2.0 - start) * half;
    check(&results, "temperature", temperature, 1e-4);
    // The square of the pressure falls with the temperature up to there.
    let behind = 0.5 * start + (2.0 - start) * (1.0 - half);
    let pressure = (0.25 + 0.2 * behind / permeability).sqrt();
    check(&results, "pressure", pressure, 1e-4);
}

#[test]
fn a_soft_filter_moves_through_a_fluid() {
    // It pushes at a chamber that is closed, so all of the fluid there has to pass it.
    let results = solve(
        "
        [geometry]
        rectangle = 0, 0, 2, 0.25
        [domains]
        filter = 1, 0, 2, 0.25
        [mesh]
        divisions = 16, 2
        [material.oil]
        domains = rest
        density = 1
        viscosity = 1e-3
        [material.fleece]
        domains = filter
        permeability = 1e-6
        viscosity = 1e-3
        youngs_modulus = 1e5
        poisson_ratio = 0.25
        density = 1
        [flow]
        domains = rest
        deforms
        [flow.x_min]
        velocity = 0, 0
        [flow.sides]
        boundaries = y_min, y_max
        velocity = free, 0
        mesh_displacement = free, 0
        [porous]
        domains = filter
        [porous.x_max]
        pressure = 0
        [solid]
        domains = filter
        large_deformation
        [solid.x_max]
        displacement = -0.2*t, 0
        [solid.sides]
        boundaries = y_min, y_max
        displacement = free, 0
        [study]
        end = 1
        [results]
        before = at(0.5, 0.1): p
        speed = at(2, 0.1): wx
        moved = at(1, 0.1): ux
        ",
    );
    // The filter is shorter by less than a thousandth. The drop of the pressure carries it.
    check(&results, "before", 0.2 * 1e3, 5e-3);
    check(&results, "speed", 0.2, 5e-3);
    check(&results, "moved", -0.2 + 200.0 / (2.0 * 1.2e5), 1e-4);
}

#[test]
fn a_sponge_is_squeezed() {
    // A round plate pushes the liquid out of a sponge that does not resist.
    let results = solve(
        "
        [geometry]
        rectangle = 0, 0, 1, 0.2
        axisymmetric
        [mesh]
        divisions = 20, 4
        [material.sponge]
        permeability = 1e-9
        viscosity = 1e-3
        [porous]
        [porous.x_max]
        pressure = 0
        [moving_mesh]
        [moving_mesh.y_max]
        displacement = 0, -0.05*t
        [moving_mesh.x_max]
        displacement = 0, free
        [study]
        end = 1
        tolerance = 1e-4
        [results]
        pressure = at(0, 0.1): pp
        ",
    );
    let pressure = 0.05 / (4.0 * 0.15 * 1e-6);
    check(&results, "pressure", pressure, 1e-6);
}

#[test]
fn a_gas_pushes_at_a_soft_filter() {
    for method in GAS_METHODS {
        check_a_gas_pushes_at_a_soft_filter(method);
    }
}

fn check_a_gas_pushes_at_a_soft_filter(method: &str) {
    let permeability = 2.0 * 0.1 / (1.0 - 0.5_f64.powi(2));
    let results = solve(&format!(
        "
        [geometry]
        interval = 0, 2
        [domains]
        duct = 0, 1
        plug = 1, 2
        [mesh]
        divisions = 20
        [material.plug]
        domains = plug
        permeability = {permeability}
        viscosity = 1
        fluid_density = pp
        porosity = 0.5
        density = 1
        youngs_modulus = 100
        poisson_ratio = 0
        [gas]
        domains = duct
        {method}
        heat_capacity_ratio = 1.4
        gas_constant = 1
        initial = 1, 0.1, 1
        [gas.x_min]
        state = 1, 0.1, 1
        [porous]
        domains = plug
        compressible
        initial = 1
        [porous.x_max]
        pressure = 0.5
        [solid]
        domains = plug
        [solid.x_max]
        fixed
        [results]
        speed = at(0.9): vx
        moved = at(1): ux
        pressure = at(1.5): pp
        "
    ));
    check(&results, "speed", 0.1, 1e-4);
    check(&results, "pressure", 0.625_f64.sqrt(), 1e-4);
    // The gas gives its pressure and momentum to the filter, whose pores carry a part.
    let mean = 2.0 / 3.0 * (1.0 - 0.5_f64.powi(3)) / (1.0 - 0.5_f64.powi(2));
    check(&results, "moved", (1.01 - mean) / 100.0, 5e-3);
}

#[test]
fn a_porous_piston_compresses_a_gas() {
    for method in GAS_METHODS {
        check_a_porous_piston_compresses_a_gas(method);
    }
}

fn check_a_porous_piston_compresses_a_gas(method: &str) {
    let results = solve(&format!(
        "
        [geometry]
        interval = 0, 2
        [domains]
        duct = 0, 1
        plug = 1, 2
        [mesh]
        divisions = 40
        [material.plug]
        domains = plug
        permeability = 0.05
        viscosity = 1
        fluid_density = pp
        porosity = 0.5
        density = 1
        youngs_modulus = 1000
        poisson_ratio = 0
        [gas]
        domains = duct
        {method}
        heat_capacity_ratio = 1.4
        gas_constant = 1
        initial = 1, 0, 1
        [gas.x_min]
        slip
        [porous]
        domains = plug
        compressible
        initial = 1
        [porous.x_max]
        inflow = 0
        [solid]
        domains = plug
        large_deformation
        [solid.x_max]
        displacement = -0.3*t^2
        [moving_mesh]
        domains = duct
        [study]
        end = 1
        tolerance = 1e-4
        [results]
        in_pores = integral(plug): 0.5*pp
        air = integral(duct): rho
        moved = at(1): ux
        "
    ));
    // Whatever leaves the chamber is in the pores.
    let [air, pores] = ["air", "in_pores"].map(|name| find(&results, name));
    assert!(air < 0.95, "{air}");
    assert!((air + pores - 1.5).abs() < 2e-3, "{air} {pores}");
}

#[test]
fn gas_that_enters_at_a_pressure_has_the_given_temperature_and_composition() {
    let flow = |method: &str, others: &str, results: &str| {
        solve(&format!(
            "
            [geometry]
            interval = 0, 1
            [mesh]
            divisions = 20
            [gas]
            {method}
            heat_capacity_ratio = 1.4
            gas_constant = 1
            initial = 1, -0.4, 1
            [gas.x_min]
            # The gas leaves here and does not notice the temperature outside.
            pressure = 1
            total_temperature = 5
            [gas.x_max]
            pressure = 1.2
            total_temperature = 1.4
            {others}
            [study]
            end = 10
            step = 0.05
            [results]
            {results}
            "
        ))
    };
    // The entropy of the gas outside remains.
    let expected = 1.2 / (1.2_f64 / 1.4).powf(1.4);
    for method in GAS_METHODS {
        let results = flow(method, "", "low = min: p/rho^1.4\nhigh = max: p/rho^1.4");
        check(&results, "low", expected, 1e-4);
        check(&results, "high", expected, 1e-4);
    }
    let species = "
            [species]
            names = helium
            gas_constant = 7
            heat_capacity_ratio = 1.667
            initial = 0
            [species.x_max]
            fraction = 0.25";
    let sums =
        "share = at(0.5): helium/rho\ntotal = at(0.5): T + vx^2/2/(0.75*3.5 + 0.25*7*1.667/0.667)";
    let results = flow("method = volumes", species, sums);
    check(&results, "share", 0.25, 1e-6);
    check(&results, "total", 1.4, 1e-4);
}

#[test]
fn a_gas_and_a_sponge_may_slide_together() {
    // A hot gas enters a sponge, and both move along the surface between them.
    let solve_at = |method: &str, speed: f64| {
        solve(&format!(
            "
            [geometry]
            [sketch]
            a = point 0, 0
            b = point 1, 0
            c = point 2, 0
            d = point 2, 0.5
            e = point 1, 0.5
            f = point 0, 0.5
            low = line a, b
            low2 = line b, c
            far = line c, d
            high2 = line d, e
            high = line e, f
            near = line f, a
            face = line b, e
            duct = domain low, face, high, near
            plug = domain low2, far, high2, face
            [mesh]
            size = 0.125
            [material.plug]
            domains = plug
            permeability = 0.05
            viscosity = 1
            fluid_density = pp
            porosity = 0.5
            density = 1
            youngs_modulus = 1e6
            poisson_ratio = 0
            conductivity = 1
            heat_capacity = 1
            fluid_heat_capacity = 3.5
            [material.air]
            domains = duct
            viscosity = 0.05
            conductivity = 0.05
            [gas]
            domains = duct
            {method}
            heat_capacity_ratio = 1.4
            gas_constant = 1
            initial = 1, 0, {speed}, 1.5
            [gas.near]
            wall = 1.5
            velocity = 0, {speed}
            [gas.ends]
            boundaries = low, high
            slip
            [porous]
            domains = plug
            compressible
            initial = 1
            [porous.far]
            pressure = 1
            [heat]
            domains = plug
            initial = 1
            [solid]
            domains = plug
            large_deformation
            [solid.all]
            boundaries = low2, far, high2
            displacement = 0, {speed}*t
            [moving_mesh]
            domains = duct
            [moving_mesh.edge]
            boundaries = near, low, high
            displacement = 0, {speed}*t
            [study]
            end = 0.2
            step = 0.01
            [results]
            air = integral(duct): rho
            temperature = average(plug): T
            gas_temperature = average(duct): p/rho
            "
        ))
    };
    for method in GAS_METHODS {
        let [resting, moving] = [0.0, 1.0].map(|speed| solve_at(method, speed));
        for name in ["air", "temperature", "gas_temperature"] {
            let expected = find(&resting, name);
            check(&moving, name, expected, 1e-6 * expected);
        }
    }
}

#[test]
fn a_turning_gas_drags_a_liquid_along() {
    for mesh in ["", "[mesh.gas]\nsize = 0.2"] {
        check_a_turning_gas_drags_a_liquid_along(mesh);
    }
}

fn check_a_turning_gas_drags_a_liquid_along(mesh: &str) {
    let results = solve(&format!(
        "
        [geometry]
        [sketch]
        shaft = circle 0, 0, 1
        middle = circle 0, 0, 2
        shell = circle 0, 0, 3
        air = domain middle; shaft
        water = domain shell; middle
        [mesh]
        size = 0.3
        {mesh}
        [material.air]
        domains = air
        viscosity = 0.1
        conductivity = 0.1
        [material.water]
        domains = water
        density = 1
        viscosity = 1
        conductivity = 1
        heat_capacity = 1
        diffusivity = 1
        [gas]
        domains = air
        order = 1
        heat_capacity_ratio = 1.4
        gas_constant = 1
        initial = 1, 0, 0, 1
        [gas.shaft]
        wall = 1
        velocity = -0.01*y, 0.01*x
        [flow]
        domains = water
        zero_pressure_at = 3, 0
        [flow.shell]
        wall
        [heat]
        domains = water
        initial = 1
        [heat.shell]
        temperature = 1.1
        [species]
        domains = water
        names = salt
        [species.shell]
        concentration = 1
        [species.middle]
        concentration = 0
        [study]
        end = 1000
        step = 100
        [results]
        turning = average(middle): (x*vy - y*vx)/4
        heat = reaction(shell): T
        salt = reaction(shell): salt
        "
    ));
    // The torque is the same at each radius, and so is the flow of heat.
    let (gas, liquid) = ((1.0 - 1.0 / 4.0) / 0.1, 1.0 / 4.0 - 1.0 / 9.0);
    check(&results, "turning", 0.01 * liquid / (gas + liquid), 0.01);
    let resistance = 2.0_f64.ln() / 0.1 + 1.5_f64.ln();
    check(&results, "heat", 2.0 * PI * 0.1 / resistance, 0.01);
    check(&results, "salt", 2.0 * PI / 1.5_f64.ln(), 1e-3);
}

#[test]
fn a_current_heats_a_poor_contact() {
    let results = solve(
        "
        [geometry]
        interval = 0, 2
        [domains]
        a = 0, 1
        b = 1, 2
        [mesh]
        divisions = 4
        [material.metal]
        electrical_conductivity = 100
        conductivity = 10
        diffusivity = 2
        [electric]
        kind = currents
        [electric.x_min]
        potential = 1
        [electric.x_max]
        potential = 0
        [electric.a/b]
        contact_conductance = 50
        [heat]
        [heat.x_min]
        temperature = 0
        [heat.x_max]
        temperature = 0
        [species]
        names = c
        [species.x_min]
        concentration = 3
        [species.x_max]
        concentration = 0
        [species.a/b]
        membrane = 0.5
        [results]
        current = reaction(x_min): V
        heat_1 = reaction(x_min): T
        heat_2 = reaction(x_max): T
        amount = reaction(x_min): c
        ",
    );
    // Three resistances in series: 1/100, 1/50 and 1/100.
    check(&results, "current", 25.0, 1e-9);
    check(&results, "heat_1", -12.5, 1e-9);
    check(&results, "heat_2", -12.5, 1e-9);
    check(&results, "amount", 3.0 / 3.0, 1e-9);
}

/// Impedance of vacuum.
const VACUUM_IMPEDANCE: f64 = 376.730_313;
const SPEED_OF_LIGHT: f64 = 299_792_458.0;

#[test]
fn light_passes_a_pane() {
    let results = oscillate(
        "
        [geometry]
        interval = 0, 2
        [domains]
        glass = 0.8, 1.1
        [mesh]
        divisions = 400
        [material.glass]
        domains = glass
        relative_permittivity = 4
        [material.air]
        domains = rest
        [waves]
        [waves.x_min]
        open
        incoming = 1
        [waves.x_max]
        open
        [study]
        frequency = 3e8
        [results]
        entering = integral(x_min): -Sx*nx
        leaving = integral(x_max): Sx*nx
        field = at(2): Ey
        ",
    );
    // Many reflections between both surfaces of the glass.
    let reflection = (1.0_f64 / 3.0).powi(2);
    let phase = 2.0 * PI * 3e8 / SPEED_OF_LIGHT * 2.0 * 0.3;
    let transmission =
        1.0 / (1.0 + 4.0 * reflection / (1.0 - reflection).powi(2) * phase.sin().powi(2));
    let value = |name: &str| results.iter().find(|(n, _)| n == name).unwrap().1;
    let power = transmission / (2.0 * VACUUM_IMPEDANCE);
    assert!((value("field")[1] / transmission.sqrt() - 1.0).abs() < 1e-5);
    assert!((value("entering")[0] / power - 1.0).abs() < 2e-4);
    assert!((value("leaving")[0] / power - 1.0).abs() < 2e-4);
}

/// Checks a plane wave that crosses a square or cube at an angle.
fn check_oblique_wave(geometry: &str, polarization: &str, values: [&str; 3], result: (&str, f64)) {
    let [direction, incoming, path] = values;
    let (name, size) = result;
    let results = oscillate(&format!(
        "
        [geometry]
        {geometry}
        [material.air]
        [waves]
        {polarization}
        [waves.all]
        open
        incoming = {incoming}
        direction = {direction}
        phase = -360*({path})
        [study]
        frequency = {SPEED_OF_LIGHT}
        [results]
        average = average: {name}
        square = average: {name}^2
        "
    ));
    // The mean square over space and time, which no reflection may change.
    let mean = results[1].1[0];
    assert!(
        (mean / (size * size / 2.0) - 1.0).abs() < 0.02,
        "{name}: {mean}"
    );
}

#[test]
fn oblique_waves_are_not_reflected() {
    let square = "rectangle = 0, 0, 1, 1
        [mesh]
        divisions = 12, 12";
    let sides = "boundaries = x_min, x_max, y_min, y_max";
    let path = "0.6*x + 0.8*y";
    let (first, second) = ("polarization = out_of_plane", "polarization = in_plane");
    let direction = format!("0.6, 0.8\n{sides}");
    check_oblique_wave(square, first, [&direction, "1", path], ("Ez", 1.0));
    check_oblique_wave(square, second, [&direction, "0.8, -0.6", path], ("Ex", 0.8));
    check_oblique_wave(square, second, [&direction, "0.8, -0.6", path], ("Ey", 0.6));
    let cube = "box = 0, 0, 0, 0.5, 0.5, 0.5
        [mesh]
        divisions = 5, 5, 5";
    let direction = format!("0.6, 0, 0.8\n{sides}, z_min, z_max");
    let values = [&direction[..], "0.8, 0, -0.6", "0.6*x + 0.8*z"];
    check_oblique_wave(cube, "", values, ("Ex", 0.8));
}

/// A wire in the middle of a square, surrounded by an absorbing layer.
const WIRE: &str = "
    [geometry]
    [sketch]
    o0 = point -1.5, -1.5
    o1 = point 1.5, -1.5
    o2 = point 1.5, 1.5
    o3 = point -1.5, 1.5
    i0 = point -1, -1
    i1 = point 1, -1
    i2 = point 1, 1
    i3 = point -1, 1
    outside = line o0, o1, o2, o3, o0
    inside = line i0, i1, i2, i3, i0
    surface = circle 0, 0, 0.05
    layer = domain outside; inside
    air = domain inside; surface
    wire = domain surface
    [mesh]
    size = 0.1
    [waves]
    [waves.layer]
    absorbing
    [waves.wire]
    current_density = 1000
    ";

#[test]
fn a_wire_radiates_waves() {
    let results = oscillate(&format!(
        "{WIRE}
        [material.air]
        [study]
        frequency = {SPEED_OF_LIGHT}
        [results]
        near = at(0.5, 0): Ez
        far = at(0.6, 0.6): Ez
        "
    ));
    // The Hankel function H0 of 2 pi r, and the mean of J0 over the wire.
    let current = 1000.0 * PI * 0.05_f64.powi(2) * 0.987_71;
    let factor = 2.0 * PI * VACUUM_IMPEDANCE / 4.0 * current;
    for ((_, [_, amplitude, _]), hankel) in results.iter().zip([0.447_65, 0.344_83]) {
        assert!(
            (amplitude / (factor * hankel) - 1.0).abs() < 2e-3,
            "{amplitude}"
        );
    }
}

#[test]
fn waves_heat_a_lossy_material() {
    // Both ways to describe the oscillation must agree, and heat is conserved.
    let materials = "
        [material.air]
        domains = layer, wire
        [material.water]
        domains = air
        relative_permittivity = 2
        loss_tangent = 0.1
        electrical_conductivity = 1e-3
        conductivity = 1
        ";
    let fields = "
        field = at(0.5, 0): E
        heat = integral(air): wave_heating
        out = integral(inside, air): Sx*nx + Sy*ny
        in = integral(surface, air): -(Sx*nx + Sy*ny)
        ";
    let frequency = format!("frequency = {SPEED_OF_LIGHT}");
    let first = oscillate(&format!(
        "{WIRE} {materials}
        [study]
        {frequency}
        [results] {fields}"
    ));
    let model = WIRE.replace("[waves]\n", &format!("[waves]\n{frequency}\n"));
    let second = solve(&format!(
        "{model} {materials}
        [heat]
        domains = air
        [heat.inside]
        temperature = 300
        [results] {fields}
        lost = reaction(inside): T
        coldest = min: T
        "
    ));
    for (name, [mean, ..]) in &first {
        check(&second, name, *mean, 1e-8);
    }
    let heat = first[1].1[0];
    check(&second, "lost", -heat, 1e-6);
    check(&second, "heat", first[3].1[0] - first[2].1[0], 0.05);
    check(&second, "coldest", 300.0, 1e-6);
}

#[test]
fn waves_in_a_coaxial_cable() {
    let results = oscillate(&format!(
        "
        [geometry]
        axisymmetric
        rectangle = 0.1, 0, 0.3, 1.5
        [domains]
        layer = 0.1, 1, 0.3, 1.5
        [mesh]
        divisions = 10, 45
        [material.air]
        [waves]
        polarization = in_plane
        [waves.layer]
        absorbing
        [waves.walls]
        boundaries = x_min, x_max
        conductor
        [waves.y_min]
        open
        incoming = 0.1/r, 0
        [study]
        frequency = {SPEED_OF_LIGHT}
        [results]
        field = at(0.2, 0.75): Er
        power = integral(rest/layer, rest): Sz
        "
    ));
    let [_, amplitude, phase] = results[0].1;
    assert!((amplitude - 0.5).abs() < 2e-3, "{amplitude}");
    // Three quarters of a wavelength from the start.
    assert!((phase - PI / 2.0).abs() < 5e-3, "{phase}");
    let power = 2.0 * PI * 0.01 * 3.0_f64.ln() / (2.0 * VACUUM_IMPEDANCE);
    let [mean, ..] = results[1].1;
    assert!((mean / power - 1.0).abs() < 5e-3, "{mean}");
}

#[test]
fn resonances_of_a_closed_box() {
    // The third order needs far fewer cells.
    for (order, divisions, tolerance) in [(2, "6, 4, 5", 1e-3), (3, "3, 2, 3", 1e-3)] {
        let text = format!(
            "
        [geometry]
        box = 0, 0, 0, 0.3, 0.2, 0.25
        [mesh]
        divisions = {divisions}
        [material.air]
        [waves]
        order = {order}
        [waves.walls]
        boundaries = x_min, x_max, y_min, y_max, z_min, z_max
        conductor
        [study]
        modes = 3
        near_frequency = 8e8
        "
        );
        let mut simulation =
            Simulation::new(&text, Path::new(""), &[]).unwrap_or_else(|e| panic!("{e}"));
        let (solutions, _) = simulation.run(None, |_| ()).unwrap();
        let expected = [(0.3, 0.25), (0.3, 0.2), (0.2, 0.25)]
            .map(|(a, b): (f64, f64)| SPEED_OF_LIGHT / 2.0 * a.recip().hypot(b.recip()));
        assert_eq!(solutions.len(), 3);
        for (solution, expected) in solutions.iter().zip(expected) {
            let frequency = solution.frequency.unwrap();
            assert!(
                (frequency / expected - 1.0).abs() < tolerance,
                "{frequency}"
            );
        }
    }
}

#[test]
fn turned_solids_agree_with_axial_symmetry() {
    let model = |kind: &str, first: &str, bottom: &str| {
        solve(&format!(
            "
            [geometry]
            {kind}
            [sketch]
            a = point 0.02, 0
            b = point 0.05, 0
            c = point 0.05, 0.03
            d = point 0.02, 0.03
            bottom = line a, b
            outside = line b, c
            top = line c, d
            hole = line d, a
            ring = domain bottom, outside, top, hole
            [mesh]
            size = 0.01
            [material.steel]
            like = steel
            [solid]
            reference_temperature = 300
            [solid.bottom]
            {bottom}
            [solid.hole]
            pressure = 1e6
            [heat]
            [heat.hole]
            temperature = 400
            [heat.outside]
            temperature = 300
            [results]
            heat = reaction(hole): T
            movement = {first}
            volume = integral: 1
            "
        ))
    };
    let flat = model(
        "axisymmetric",
        "average(outside): ur",
        "displacement = free, 0",
    );
    let solid = model(
        // A quarter with planes of symmetry.
        "revolve = 90",
        "average(outside): (ux*x + uy*y)/sqrt(x^2 + y^2)",
        "displacement = free, free, 0
            [solid.start]
            displacement = free, 0, free
            [solid.end]
            displacement = 0, free, free",
    );
    check(&solid, "movement", flat[1].1, 2e-3);
    check(&solid, "heat", flat[0].1 / 4.0, 2e-3);
    check(&solid, "volume", flat[2].1 / 4.0, 1e-3);
}

#[test]
fn heat_passes_through_layers() {
    let results = solve(
        "
        [geometry]
        [sketch]
        a = point 0, 0
        b = point 1, 0
        c = point 1, 1
        d = point 0, 1
        rim = line a, b, c, d, a
        hole = circle 0.5, 0.5, 0.2
        plate = domain rim; hole
        pin = domain hole
        [layer.lower]
        thickness = 0.5
        names = steel
        [layer.upper]
        thickness = 0.25
        domains = plate
        names = wood
        [mesh]
        size = 0.25
        [material.steel]
        domains = steel
        conductivity = 50
        [material.wood]
        domains = wood
        conductivity = 0.2
        [heat]
        [heat.lower_bottom]
        temperature = 300
        [heat.upper_top]
        temperature = 400
        [heat.lower_top]
        convection = 10, 300
        [results]
        size = integral(steel/wood): 1
        hole = integral(upper_hole): 1
        heat = reaction(upper_top): T
        volume = integral(wood): 1
        ",
    );
    let area = 1.0 - PI * 0.04;
    check(&results, "size", area, 1e-3);
    check(&results, "volume", area / 4.0, 1e-3);
    check(&results, "hole", 0.1 * PI, 1e-3);
    // Steel hardly resists compared to the wood.
    check(&results, "heat", 100.0 * area * 0.2 / 0.25, 0.02);
}

#[test]
fn materials_depend_on_the_direction() {
    // Uniform gradients in a material whose axes are turned by 30 degrees.
    let results = solve(
        "
        [geometry]
        rectangle = 0, 0, 1, 1
        [mesh]
        divisions = 2, 2
        [material.wood]
        conductivity = 5, 2
        youngs_modulus = 12e9, 1e9, 0.5e9
        poisson_ratio = 0.4, 0.3, 0.35
        shear_modulus = 0.8e9
        angle = 30
        [heat]
        [heat.edge]
        boundaries = x_min, x_max, y_min, y_max
        temperature = x
        [solid]
        out_of_plane = stress
        [solid.edge]
        boundaries = x_min, x_max, y_min, y_max
        displacement = 1e-3*x, 0
        [results]
        qx = at(0.4, 0.3): qx
        qy = at(0.4, 0.3): qy
        sxx = at(0.4, 0.3): sxx
        sxy = at(0.4, 0.3): sxy
        ",
    );
    let (c, s) = (0.75_f64.sqrt(), 0.5_f64);
    check(&results, "qx", -(5.0 * c * c + 2.0 * s * s), 1e-9);
    check(&results, "qy", -3.0 * c * s, 1e-9);
    let scale = 1.0 - 0.4 * 0.4 / 12.0;
    let (q11, q22, q12, q66) = (12e9 / scale, 1e9 / scale, 0.4e9 / scale, 0.8e9);
    let mixed = q12 + 2.0 * q66;
    let direct = q11 * c.powi(4) + 2.0 * mixed * (c * s).powi(2) + q22 * s.powi(4);
    let shear = (q11 - mixed) * c.powi(3) * s - (q22 - mixed) * c * s.powi(3);
    check(&results, "sxx", 1e-3 * direct, 1e-9);
    check(&results, "sxy", 1e-3 * shear, 1e-9);

    // Tension along the third axis, and expansion.
    let results = solve(
        "
        [geometry]
        box = 0, 0, 0, 1, 1, 1
        [mesh]
        divisions = 1, 1, 1
        [material.composite]
        conductivity = 1
        youngs_modulus = 100e9, 10e9, 5e9
        poisson_ratio = 0.3, 0.2, 0.4
        shear_modulus = 5e9, 4e9, 3e9
        expansion = 1e-6, 2e-5, 3e-5
        [heat]
        [heat.x_min]
        temperature = 310
        [solid]
        reference_temperature = 300
        [solid.x_min]
        displacement = 0, free, free
        [solid.y_min]
        displacement = free, 0, free
        [solid.z_min]
        displacement = free, free, 0
        [solid.z_max]
        force = 0, 0, 1e7
        [results]
        x = at(1, 1, 1): ux
        y = at(1, 1, 1): uy
        z = at(1, 1, 1): uz
        ",
    );
    check(&results, "x", 1e-5 - 0.2 / 100e9 * 1e7, 1e-9);
    check(&results, "y", 2e-4 - 0.4 / 10e9 * 1e7, 1e-9);
    check(&results, "z", 3e-4 + 1e7 / 5e9, 1e-9);
}

#[test]
fn single_values_are_the_same_in_all_directions() {
    let model = |extra: &str, geometry: &str, name: &str| {
        let text = format!(
            "
            [geometry]
            {geometry}
            [mesh]
            divisions = 4, 2
            [material.a]
            youngs_modulus = 1e9
            poisson_ratio = 0.3
            {extra}
            [solid]
            [solid.y_min]
            fixed
            [solid.x_max]
            force = 1e5, 2e5
            [results]
            top = max: {name}
            stress = max: von_mises
            "
        );
        solve(&text)
    };
    for (geometry, name) in [
        ("rectangle = 0, 0, 2, 1", "ux"),
        ("rectangle = 1, 0, 2, 1\naxisymmetric", "ur"),
    ] {
        let plain = model("", geometry, name);
        let turned = model("shear_modulus = 1e9/2.6\nangle = 20", geometry, name);
        for (name, value) in &plain {
            check(&turned, name, *value, 1e-9);
        }
    }
}

const CERAMIC: &str = "
    youngs_modulus = 60e9, 60e9, 50e9
    poisson_ratio = 0.3, 0.4, 0.4
    shear_modulus = 23e9
    piezoelectric = -1.7e-10, 4e-10, 6e-10
    relative_permittivity = 1700
    density = 7500
    ";

#[test]
fn electric_fields_deform_ceramics() {
    let results = solve(&format!(
        "
        [geometry]
        box = 0, 0, 0, 0.02, 0.01, 0.001
        [mesh]
        divisions = 2, 2, 1
        [material.ceramic]
        {CERAMIC}
        polarization = 0, 0, 1
        [electric]
        kind = static
        [electric.z_min]
        potential = 100
        [electric.z_max]
        potential = 0
        [solid]
        [solid.x_min]
        displacement = 0, free, free
        [solid.y_min]
        displacement = free, 0, free
        [solid.z_min]
        displacement = free, free, 0
        [solid.z_max]
        force = 0, 0, 1e6
        [results]
        x = at(0.02, 0.01, 0.001): ux
        z = at(0.02, 0.01, 0.001): uz
        charge = reaction(z_min): V
        "
    ));
    let (field, stress) = (1e5, 1e6);
    let strain = -1.7e-10 * field - 0.4 / 60e9 * stress;
    check(&results, "x", 0.02 * strain, 1e-6);
    check(&results, "z", 0.001 * (4e-10 * field + stress / 50e9), 1e-6);
    let displacement = 4e-10 * stress + 1700.0 * 8.854_187_8e-12 * field;
    check(&results, "charge", 2e-4 * displacement, 1e-6);

    // A field across the polarization shears the material.
    let results = solve(&format!(
        "
        [geometry]
        rectangle = 0, 0, 0.01, 0.001
        [mesh]
        divisions = 4, 1
        [material.ceramic]
        {CERAMIC}
        polarization = 1, 0
        [electric]
        kind = static
        [electric.y_min]
        potential = 100
        [electric.y_max]
        potential = 0
        [solid]
        out_of_plane = stress
        [solid.y_min]
        fixed
        [results]
        x = at(0.005, 0.001): ux
        "
    ));
    check(&results, "x", 100.0 * 6e-10, 1e-6);
}

#[test]
fn charges_stiffen_vibrating_ceramics() {
    // A bar that vibrates along its polarization, with and without a wire that
    // connects its ends.
    let frequency = |potential: &str| {
        let text = format!(
            "
            [geometry]
            interval = 0, 0.02
            [mesh]
            divisions = 20
            [material.ceramic]
            youngs_modulus = 50e9
            poisson_ratio = 0.3
            piezoelectric = -1.7e-10, 4e-10, 6e-10
            polarization = 1, 0, 0
            relative_permittivity = 1700
            density = 7500
            [electric]
            kind = static
            [electric.x_min]
            potential = 0
            {potential}
            [solid]
            out_of_plane = stress
            [solid.x_min]
            fixed
            [study]
            modes = 1
            "
        );
        let mut simulation = Simulation::new(&text, Path::new(""), &[]).unwrap();
        let (solutions, _) = simulation.run(None, |_| ()).unwrap();
        solutions[0].frequency.unwrap()
    };
    let coupling = 4e-10_f64.powi(2) * 50e9 / (1700.0 * 8.854_187_8e-12);
    let stiffness = 50e9 / (1.0 - coupling);
    let open = (stiffness / 7500.0_f64).sqrt() / 0.08;
    assert!((frequency("") / open - 1.0).abs() < 1e-5);
    // With the wire: tan(x)/x = 1/coupling for x = wave number times length.
    let shorted = frequency("[electric.x_max]\npotential = 0");
    let x = 2.0 * PI * shorted * 0.02 / (stiffness / 7500.0_f64).sqrt();
    assert!((x.tan() / x * coupling - 1.0).abs() < 1e-3, "{shorted}");
    assert!(shorted < open);
}

#[test]
fn surface_tension_compresses_drops() {
    // A quarter of a sphere at rest in another fluid.
    for (method, divisions) in [
        ("", "12, 12"),
        ("order = 1", "24, 24"),
        ("method = volumes", "24, 24"),
    ] {
        let results = solve(&format!(
            "
            [geometry]
            rectangle = 0, 0, 0.5, 0.5
            axisymmetric
            [mesh]
            divisions = {divisions}
            [material.fluids]
            density = 1 + 9*phase
            viscosity = 1 + 9*phase
            [phases]
            surface_tension = 2
            thickness = 0.08
            speed = 1
            distance = 0.3 - sqrt(r^2 + z^2)
            [flow]
            {method}
            zero_pressure_at = 0.5, 0.5
            [flow.y_min]
            velocity = free, 0
            [flow.walls]
            boundaries = x_max, y_max
            wall
            [study]
            end = 1
            tolerance = 5e-3
            [results]
            volume = integral: phase
            area = integral(y_min): phase
            pressure = at(0, 0): p
                "
        ));
        let radius = (results[1].1 / PI).sqrt();
        check(&results, "volume", 2.0 / 3.0 * PI * 0.027, 0.05);
        check(&results, "pressure", 4.0 / radius, 0.05);
    }
}

#[test]
fn drops_meet_walls_at_an_angle() {
    // Half a drop flattens until it meets the wall at 60 degrees.
    for (method, divisions) in [
        ("", "16, 10"),
        ("order = 1", "32, 20"),
        ("method = volumes", "32, 20"),
    ] {
        let results = solve(&format!(
            "
            [geometry]
            rectangle = 0, 0, 0.8, 0.5
            [mesh]
            divisions = {divisions}
            [material.fluids]
            density = 1
            viscosity = 1
            [phases]
            surface_tension = 1
            thickness = 0.08
            speed = 3
            distance = 0.3 - sqrt(x^2 + y^2)
            [phases.y_min]
            contact_angle = 60
            [flow]
            {method}
            zero_pressure_at = 0.8, 0.5
            [flow.x_min]
            velocity = 0, free
            [flow.walls]
            boundaries = x_max, y_max, y_min
            wall
            [study]
            end = 5
            tolerance = 5e-3
            [results]
            height = integral(x_min): phase
            width = integral(y_min): phase
                "
        ));
        let angle = PI / 3.0;
        let radius = 0.3 * (PI / 2.0 / (angle - angle.sin() * angle.cos())).sqrt();
        check(&results, "height", radius * (1.0 - angle.cos()), 0.07);
        check(&results, "width", radius * angle.sin(), 0.04);
    }
}

#[test]
fn varying_tension_drags_fluids() {
    // Two layers between plates, the lower one twice as viscous.
    for (method, divisions) in [
        ("", "4, 30"),
        ("order = 1", "8, 60"),
        ("method = volumes", "8, 60"),
    ] {
        let results = solve(&format!(
            "
            [geometry]
            rectangle = 0, 0, 1, 1
            [mesh]
            divisions = {divisions}
            [material.fluids]
            density = 1
            viscosity = 1 + phase
            [phases]
            surface_tension = 1 + 0.1*x
            thickness = 0.1
            speed = 1
            distance = 0.5 - y
            [flow]
            {method}
            [flow.plates]
            boundaries = y_min, y_max
            wall
            [flow.sides]
            boundaries = x_min, x_max
            velocity = free, 0
            [study]
            end = 5
            tolerance = 5e-3
            [results]
            middle = at(0.5, 0.5): vx
            lower = at(0.5, 0.25): vx
                "
        ));
        check(&results, "middle", 0.1 / 6.0, 0.05);
        check(&results, "lower", 0.1 / 12.0, 0.03);
    }
}

#[test]
fn gravity_acts_on_the_density() {
    let results = solve(
        "
        [geometry]
        rectangle = 0, 0, 1, 2
        [mesh]
        divisions = 2, 4
        [material.water]
        density = 1000
        viscosity = 1
        [flow]
        gravity = 0, -9.81
        zero_pressure_at = 0, 2
        [flow.walls]
        boundaries = x_min, x_max, y_min, y_max
        wall
        [results]
        pressure = at(1, 0.5): p
        ",
    );
    check(&results, "pressure", 1.5 * 9810.0, 1e-9);
}

#[test]
fn magnetic_fields_pull_at_wires() {
    // Without iron, the forces are those on the currents.
    let results = solve(
        "
        [geometry]
        [sketch]
        outer = circle 0, 0, 1
        one = circle -0.1, 0.03, 0.03
        two = circle 0.1, 0, 0.05
        air = domain outer; one; two
        wire = domain one
        iron = domain two
        [mesh]
        size = 0.1
        [mesh.curves]
        one = S
        two = S
        [parameters]
        S = 0.01
        mu = 1
        [material.a]
        domains = air, wire
        relative_permeability = 1
        [material.i]
        domains = iron
        relative_permeability = mu
        [magnetic]
        [magnetic.outer]
        insulated
        [magnetic.wire]
        current_density = 1e6
        [magnetic.iron]
        current_density = 2e6*(1+20*y)
        [results]
        fx = force(wire): x
        lx = integral(wire): -1e6*By
        gx = force(iron): x
        kx = integral(iron): -2e6*(1+20*y)*By
        t = torque(iron): z
        s = integral(iron): 2e6*(1+20*y)*(x*Bx+y*By)
        ",
    );
    let value = |name: &str| results.iter().find(|(n, _)| n == name).unwrap().1;
    for (force, expected) in [("fx", "lx"), ("gx", "kx"), ("t", "s")] {
        check(&results, force, value(expected), 0.01);
    }
}

#[test]
fn electric_fields_pull_at_electrodes() {
    // An elastic block above a grounded plate.
    let results = solve(
        "
        [geometry]
        rectangle = 0, 0, 1e-3, 3e-3
        [mesh]
        divisions = 4, 12
        [domains]
        gap = 0, 0, 1e-3, 1e-3
        block = 0, 1e-3, 1e-3, 3e-3
        [material.m]
        youngs_modulus = 1e6
        poisson_ratio = 0
        [electric]
        kind = static
        domains = gap
        [electric.y_min]
        potential = 0
        [electric.gap/block]
        potential = 3000
        [solid]
        domains = block
        field_forces
        [solid.y_max]
        fixed
        [results]
        f = force(block): y
        r = reaction(y_max): uy
        u = at(0.5e-3, 1e-3): uy
        ",
    );
    let pressure = 0.5 * 8.854_187_8e-12 * 3e6_f64.powi(2);
    check(&results, "f", -pressure * 1e-3, 1e-6);
    check(&results, "r", pressure * 1e-3, 1e-6);
    check(&results, "u", -pressure * 2e-3 / 1e6, 1e-6);
}

#[test]
fn gases_carry_substances() {
    // Where the two gases of a shock tube meet, the substances move with them.
    // Errors in time let volumes with slopes exceed the range a little.
    for (method, limit) in [("order = 0", 1e-9), ("method = volumes", 1e-5)] {
        let results = solve(&format!(
            "
        [geometry]
        interval = 0, 1
        [mesh]
        divisions = 200
        [gas]
        {method}
        heat_capacity_ratio = 1.4
        gas_constant = 1
        initial = 0.125 + 0.875*step(0.5 - x, 1e-9), 0, 0.1 + 0.9*step(0.5 - x, 1e-9)
        [species]
        names = a, b
        initial = step(0.5 - x, 1e-9), 0.125*step(x - 0.5, 1e-9)
        [study]
        end = 0.2
        [results]
        total = integral: a
        before = at(0.6): a/rho
        after = at(0.77): a/rho
        largest = max: a/rho
        sum = max: abs((a + b)/rho - 1)
        "
        ));
        check(&results, "total", 0.5, 1e-9);
        check(&results, "before", 1.0, 1e-3);
        assert!(results[2].1 < 0.02, "{}", results[2].1);
        assert!(results[3].1 < 1.0 + limit, "{}", results[3].1);
        assert!(results[4].1 < limit, "{}", results[4].1);
    }

    // One substance turns into another one on the way through a tube.
    let reactor = |divisions: usize, source: &str| {
        solve(&format!(
            "
            [geometry]
            interval = 0, 1
            [mesh]
            divisions = {divisions}
            [gas]
            order = 1
            heat_capacity_ratio = 1.4
            gas_constant = 1
            initial = 1, 0.2, 1
            {source}
            [gas.x_min]
            state = 1, 0.2, 1
            [gas.x_max]
            state = rho, vx, 1
            [species]
            names = a, b
            source = -a, a
            [species.x_min]
            concentration = 1, 0
            [results]
            left = average(x_max): a
            first = at(0.21): rho*vx*(3.5*T + 0.5*vx^2) - 2*b*vx
            second = at(0.81): rho*vx*(3.5*T + 0.5*vx^2) - 2*b*vx
            "
        ))
    };
    check(&reactor(20, ""), "left", (-5.0_f64).exp(), 2e-3);
    // The heat of the reaction stays in the gas. Some of these meshes used to fail.
    for divisions in [20, 60, 80] {
        let results = reactor(divisions, "source = 2*a");
        check(&results, "first", results[2].1, 2e-3);
    }

    // Diffusion through a resting gas between walls of 1 K and 2 K.
    let results = solve(
        "
        [geometry]
        interval = 0, 1
        [mesh]
        divisions = 20
        [material.air]
        diffusivity = 0.1
        viscosity = 0.01
        conductivity = 0.1
        [gas]
        order = 1
        heat_capacity_ratio = 1.4
        gas_constant = 1
        initial = 1, 0, 1
        [gas.x_min]
        wall = 1
        [gas.x_max]
        wall = 2
        [species]
        names = a
        [species.x_min]
        concentration = 1
        [species.x_max]
        concentration = 0
        [study]
        end = 200
        [results]
        flux = integral: j_a_x
        ",
    );
    // The density falls with 1/(1 + x).
    check(&results, "flux", 0.1 / 1.5, 5e-3);
}

#[test]
fn linear_elements_capture_strong_shocks() {
    // A pressure ratio of 100. The exact solution follows from the equations of Riemann.
    let results = solve(
        "
        [geometry]
        interval = 0, 1
        [mesh]
        divisions = 200
        [gas]
        order = 1
        heat_capacity_ratio = 1.4
        gas_constant = 1
        initial = 1, 0, 1 + 99*step(0.5 - x, 1e-9)
        [study]
        end = 0.03
        [results]
        mass = integral: rho
        pressure = at(0.55): p
        speed = at(0.55): vx
        behind = at(0.71): rho
        ahead = at(0.78): rho
        densest = max: rho
        ",
    );
    check(&results, "mass", 1.0, 1e-9);
    check(&results, "pressure", 46.716, 0.01);
    check(&results, "speed", 6.09497, 0.01);
    check(&results, "behind", 5.33607, 0.05);
    check(&results, "ahead", 1.0, 0.01);
    assert!(results[5].1 < 5.33607 * 1.02, "{}", results[5].1);
}

#[test]
fn a_magnetic_field_slows_down_a_liquid_metal() {
    let results = solve(
        "
        [geometry]
        rectangle = 0, -1, 6, 1
        [mesh]
        divisions = 12, 24
        [material.metal]
        density = 1
        viscosity = 1
        electrical_conductivity = 4
        [flow]
        order = 2
        [flow.walls]
        boundaries = y_min, y_max
        wall
        [flow.x_min]
        pressure = 6
        [flow.x_max]
        pressure = 0
        [electric]
        kind = currents
        magnetic_field = 0, 2.5, 0
        [electric.y_min]
        potential = 0
        [results]
        middle = at(3, 0): vx
        side = at(3, 0.8): vx
        ",
    );
    // The profile of Hartmann for a number of 5, with walls that conduct perfectly.
    let speed = |y: f64| (1.0 - (5.0 * y).cosh() / 5.0_f64.cosh()) / 25.0;
    check(&results, "middle", speed(0.0), 0.01);
    check(&results, "side", speed(0.8), 0.01);
}

#[test]
fn walls_decide_how_a_magnetic_field_slows_liquid_metal_in_a_duct() {
    // A square duct with half a width of 1, one quarter of it. The field points along y. Series of
    // cosines along z for the speed and the field of the currents, whose sum and difference
    // are exponential functions of y.
    let exact =
        |hartmann: f64, conducts: bool, along: &dyn Fn(f64) -> f64, across: &dyn Fn(f64) -> f64| {
            let terms = (0..400).map(|n| {
                let wave = (f64::from(n) + 0.5) * PI;
                let root = (0.25 * hartmann * hartmann + wave * wave).sqrt();
                let rates = [root + 0.5 * hartmann, root - 0.5 * hartmann];
                // No current along insulating walls y = 1, or none across conducting ones.
                let weights = rates.map(|rate| if conducts { rate } else { rate.tanh() });
                let total = weights[0] + weights[1];
                let layers =
                    weights[1] / total * across(rates[0]) + weights[0] / total * across(rates[1]);
                let sign = if n % 2 == 0 { 2.0 } else { -2.0 };
                sign / wave.powi(3) * along(wave) * (1.0 - layers)
            });
            terms.sum::<f64>()
        };
    let mean = |hartmann: f64, conducts: bool| {
        exact(hartmann, conducts, &|wave| wave.sin() / wave, &|rate| {
            rate.tanh() / rate
        })
    };
    // Flow rates of ref. Wynne2024 with insulating walls, without a field and with a strong one.
    check_close(4.0 * mean(1e-6, false), 0.5623, 1e-3);
    check_close(4.0 * mean(100.0, false), 0.03621, 1e-3);
    for (conducts, wall) in [(false, ""), (true, "[electric.y_max]\npotential = 0")] {
        let results = solve(&format!(
            "
            [geometry]
            box = 0, 0, 0, 0.1, 1, 1
            [mesh]
            divisions = 1, 20, 20
            [material.metal]
            density = 1
            viscosity = 1
            electrical_conductivity = 1
            [flow]
            force = 1, 0, 0
            zero_pressure_at = 0, 0, 0
            [flow.walls]
            boundaries = y_max, z_max
            wall
            [flow.y_min]
            velocity = free, 0, free
            [flow.z_min]
            velocity = free, free, 0
            [periodic.x]
            boundaries = x_min, x_max
            [electric]
            kind = currents
            magnetic_field = 0, 20, 0
            [electric.z_min]
            potential = 0
            {wall}
            [results]
            mean = average(x_max): vx
            middle = at(0.05, 0, 0): vx
            side = at(0.05, 0, 0.9): vx
            "
        ));
        let speed = |z: f64| {
            exact(20.0, conducts, &|wave| (wave * z).cos(), &|rate| {
                1.0 / rate.cosh()
            })
        };
        check(&results, "mean", mean(20.0, conducts), 2e-3);
        check(&results, "middle", speed(0.0), 2e-3);
        check(&results, "side", speed(0.9), 2e-3);
    }
}

#[test]
fn a_current_pinches_what_it_flows_through() {
    let results = solve(
        "
        [geometry]
        axisymmetric
        rectangle = 0, 0, 0.5, 1
        [mesh]
        divisions = 24, 4
        [material.metal]
        density = 1
        viscosity = 1
        electrical_conductivity = 2
        [flow]
        zero_pressure_at = 0.5, 0
        [flow.walls]
        boundaries = x_max, y_min, y_max
        wall
        [electric]
        kind = currents
        magnetic_field = 0, 3*r, 0
        [electric.y_min]
        potential = 2
        [electric.y_max]
        potential = 0
        [results]
        pressure = at(0, 0.5): p
        ",
    );
    // The current of 4 upwards pulls everything towards the axis.
    check(
        &results,
        "pressure",
        4.0 * 3.0 * 0.5 * 0.5_f64.powi(2),
        1e-3,
    );
}

#[test]
fn a_magnetic_field_brakes_a_supersonic_gas() {
    // The gas generates a part of the current, all of whose power stays in it.
    let (conductivity, flux_density, field, mass) = (0.8, 0.8, -0.5, 4.2);
    let state = |momentum: f64, enthalpy: f64| {
        let square = momentum.powi(2) - 4.0 * (mass - mass / 7.0) * mass * enthalpy / 3.5;
        let speed = (momentum + square.sqrt()) / (2.0 * (mass - mass / 7.0));
        (speed, (enthalpy - 0.5 * speed.powi(2)) / 3.5)
    };
    let slopes = |[momentum, enthalpy]: [f64; 2]| {
        let (speed, _) = state(momentum, enthalpy);
        let current = conductivity * (field - speed * flux_density);
        [current * flux_density, current * field / mass]
    };
    let (mut values, step) = ([mass * 3.0 + 1.0, 3.5 / 1.4 + 4.5], 0.001);
    for _ in 0..900 {
        let first = slopes(values);
        let middle = slopes([0, 1].map(|i| values[i] + 0.5 * step * first[i]));
        values = [0, 1].map(|i| values[i] + step * middle[i]);
    }
    let (speed, temperature) = state(values[0], values[1]);
    let own_mesh = "[mesh.gas]\nsize = 0.025";
    let [elements, volumes] = GAS_METHODS;
    for (divisions, method, mesh) in [
        ("40, 4", elements, ""),
        ("40, 4", volumes, ""),
        ("20, 2", volumes, own_mesh),
    ] {
        let results = solve(&format!(
            "
            [geometry]
            rectangle = 0, 0, 1, 0.1
            [mesh]
            divisions = {divisions}
            {mesh}
            [material.air]
            electrical_conductivity = 0.8
            [gas]
            {method}
            heat_capacity_ratio = 1.4
            gas_constant = 1
            initial = 1.4, 3, 0, 1
            source = joule_heating
            [gas.x_min]
            state = 1.4, 3, 0, 1
            [gas.x_max]
            state = rho, vx, vy, p
            [electric]
            kind = currents
            magnetic_field = 0, 0, 0.8
            [electric.y_min]
            potential = 0
            [electric.y_max]
            potential = 0.05
            [results]
            pressure = at(0.9,0.05): p
            speed = at(0.9,0.05): vx
            density = at(0.9,0.05): rho
            "
        ));
        check(&results, "speed", speed, 1e-3);
        check(&results, "density", mass / speed, 1e-3);
        check(&results, "pressure", mass / speed * temperature, 1e-3);
    }
}

#[test]
fn cells_become_small_where_shocks_matter() {
    // A wedge of 10 degrees at Mach 3 compresses the gas by an oblique shock, whose angle
    // follows from the jump conditions.
    let turn = 10.0_f64.to_radians();
    let normal = |angle: f64| (3.0 * angle.sin()).powi(2);
    let turned = |angle: f64| {
        let divisor = 9.0 * (1.4 + (2.0 * angle).cos()) + 2.0;
        (2.0 / angle.tan() * (normal(angle) - 1.0) / divisor).atan()
    };
    let (mut low, mut high) = (0.35, 0.8);
    for _ in 0..50 {
        let middle = 0.5 * (low + high);
        match turned(middle) < turn {
            true => low = middle,
            false => high = middle,
        }
    }
    let pressure = 1.0 + 2.8 / 2.4 * (normal(low) - 1.0);
    let end = turn.tan();
    let model = |mesh: &str| {
        format!(
            "
            [geometry]
            [sketch]
            a = point 0, 0
            b = point 0.3, 0
            c = point 1.3, {end}
            d = point 1.3, 1
            e = point 0, 1
            floor = line a, b
            wedge = line b, c
            outlet = line c, d
            far = line d, e, a
            air = domain floor, wedge, outlet, far
            [mesh]
            size = 0.1
            {mesh}
            [material.air]
            electrical_conductivity = 1
            [gas]
            method = volumes
            heat_capacity_ratio = 1.4
            gas_constant = 1
            initial = 1.4, 3, 0, 1
            [gas.far]
            state = 1.4, 3, 0, 1
            [gas.outlet]
            state = rho, vx, vy, p
            [electric]
            kind = currents
            [electric.floor]
            potential = 0
            [electric.far]
            potential = 1
            [refinement]
            goal = force, 1 %
            cells = 2000
            [results]
            force = integral(wedge): p
            "
        )
    };
    let force = pressure * end.hypot(1.0);
    for mesh in ["", "[mesh.gas]\nsize = 0.1"] {
        let results = solve(&model(mesh));
        check(&results, "force", force, 5e-3);
    }
}

#[test]
fn a_plate_at_rest_warms_a_fast_gas() {
    // With a Prandtl number of one and a viscosity proportional to the temperature, the friction
    // is that of Blasius, an insulated wall reaches the stagnation temperature, and heat passes
    // a colder one in proportion to the friction. The displaced flow raises the
    // pressure and the friction slightly.
    let plate = |method: &str, wall: &str, size: f64, first: f64, growth: f64| {
        solve(&format!(
            "
            [geometry]
            [sketch]
            a = point -0.1, 0
            b = point 0, 0
            m = point 0.4, 0
            c = point 0.8, 0
            d = point 0.8, 0.25
            e = point -0.1, 0.25
            front = line a, b
            first = line b, m
            second = line m, c
            outlet = line c, d
            far = line d, e, a
            air = domain front, first, second, outlet, far
            [mesh]
            size = {size}
            [mesh.layers]
            boundaries = front, first, second
            first = {first}
            count = 12
            growth = {growth}
            [material.air]
            viscosity = 2.8e-5*T*1.4
            conductivity = 9.8e-5*T*1.4
            [gas]
            method = {method}
            heat_capacity_ratio = 1.4
            gas_constant = 1
            initial = 1.4, 2, 0, 1
            [gas.far]
            state = 1.4, 2, 0, 1
            [gas.outlet]
            state = rho, vx, vy, p
            [gas.first]
            wall = {wall}
            [gas.second]
            wall = {wall}
            [results]
            friction = average(second): friction_x/2.8*sqrt(x*1e5)
            temperature = at(0.5, 0): 1.4*T
            force = integral(second): friction_x
            heat = integral(second): wall_heat
            analogy = heat/(force*3.5*(1.8 - 1.4)/1.4/2)
            "
        ))
    };
    let warm = plate("volumes", "insulated", 0.04, 1e-3, 1.3);
    check(&warm, "temperature", 1.8, 0.02);
    for method in ["elements", "volumes"] {
        let cold = plate(method, "1", 0.02, 5e-4, 1.12);
        check(&cold, "friction", 0.664, 0.05);
        check(&cold, "analogy", 1.0, 0.05);
    }
}

#[test]
fn friction_acts_on_a_gas_around_the_axis_of_a_pipe() {
    // Slow flow has a parabolic profile (law of Hagen and Poiseuille).
    for method in ["elements", "volumes"] {
        let results = solve(&format!(
            "
            [geometry]
            axisymmetric
            rectangle = 0, 0, 1, 3
            [mesh]
            divisions = 16, 20
            [material.gas]
            viscosity = 0.02
            conductivity = 0.1
            [gas]
            method = {method}
            heat_capacity_ratio = 1.4
            gas_constant = 1
            initial = 1, 0, 0.2*(1 - r^2), 1
            [gas.y_min]
            state = 1, 0, 0.2*(1 - r^2), p
            [gas.y_max]
            pressure = 1
            [gas.x_max]
            wall = insulated
            [results]
            friction = average(x_max): friction_z
            flow = integral(y_max): rho*vz
            "
        ));
        check(&results, "friction", 4.0 * 0.02 * 0.1, 0.05);
        check(&results, "flow", 0.1 * PI, 0.05);
    }
}

#[test]
fn different_gases_mix_and_push_each_other() {
    // Helium next to air with the same pressure and temperature: nothing but the composition
    // changes while both move along, and also when they mix.
    let tube = |start: &str, more: &str| {
        solve(&format!(
            "
            [geometry]
            interval = 0, 1
            [mesh]
            divisions = 100
            [parameters]
            share = {start}
            [gas]
            heat_capacity = 3.5
            gas_constant = 1
            initial = 1 - (1 - 1/7.24)*share, 0.5, 1
            [gas.x_min]
            state = 1/7.24, 0.5, 1
            [gas.x_max]
            pressure = 1
            [species]
            names = helium
            gas_constant = 7.24
            heat_capacity = 18.1
            initial = share/7.24
            [species.x_min]
            fraction = 1
            [study]
            end = 0.4
            tolerance = 1e-5
            {more}
            [results]
            pressure = max: abs(p - 1)
            temperature = max: abs(T - 1)
            speed = max: abs(vx - 0.5)
            helium = integral: helium
            "
        ))
    };
    let start = "step(0.5 - x, 0.02)";
    let results = tube(start, "");
    for (name, value) in &results[..3] {
        assert!(*value < 1e-9, "{name}: {value}");
    }
    check(&results, "helium", 0.7 / 7.24, 1e-3);
    let mixing = "[material.gas]\nviscosity = 1e-3\nconductivity = 1e-2\ndiffusivity = 5e-4";
    // The gas makes room for the other one, which causes weak sound.
    let results = tube(start, mixing);
    assert!(results[1].1 < 2e-3, "{}", results[1].1);

    // Helium with ten times the pressure drives a shock into air. The solution for two gases
    // with constant heat capacities is exact.
    let results = solve(
        "
        [geometry]
        interval = 0, 1
        [mesh]
        divisions = 200
        [gas]
        heat_capacity_ratio = 1.4
        gas_constant = 1
        initial = 1 + (10/7.24 - 1)*step(0.4 - x, 1e-9), 0, 1 + 9*step(0.4 - x, 1e-9)
        [species]
        names = helium
        gas_constant = 7.24
        heat_capacity_ratio = 5/3
        initial = 10/7.24*step(0.4 - x, 1e-9)
        [study]
        end = 0.12
        [results]
        pressure = at(0.63): p
        speed = at(0.53): vx
        air = at(0.63): rho
        helium = at(0.53): rho
        ",
    );
    check(&results, "pressure", 4.590456, 0.01);
    check(&results, "speed", 1.502750, 0.01);
    check(&results, "air", 2.695138, 0.01);
    check(&results, "helium", 0.865715, 0.01);
}

#[test]
fn heat_capacities_of_gases_vary() {
    // The solutions follow from the balances of mass, momentum and energy, and for the duct
    // from an expansion without losses, with this heat capacity.
    let capacity = "3.3 + 0.4*T - 0.02*T^2";
    // A gas hits a wall. A substance with the same properties changes nothing.
    let same = format!(
        "[species]\nnames = a\ngas_constant = 1\nheat_capacity = {capacity}\ninitial = 0.3\n[species.x_min]\nfraction = 0.3"
    );
    for species in ["", &same] {
        let results = solve(&format!(
            "
            [geometry]
            interval = 0, 1
            [mesh]
            divisions = 60
            [gas]
            method = volumes
            heat_capacity = {capacity}
            gas_constant = 1
            initial = 1, 4, 1
            [gas.x_min]
            state = 1, 4, 1
            {species}
            [study]
            end = 0.6
            [results]
            pressure = average(x_max): p
            density = at(0.75): rho
            temperature = at(0.75): T
            "
        ));
        check(&results, "pressure", 20.628256, 0.01);
        check(&results, "density", 5.409832, 0.01);
        check(&results, "temperature", 3.813105, 0.01);
    }
    for method in ["elements", "volumes"] {
        let results = solve(&format!(
            "
            [geometry]
            interval = 0, 1
            [mesh]
            divisions = 10
            [gas]
            method = {method}
            heat_capacity = {capacity}
            gas_constant = 1
            initial = 0.3, 0.3, 1.5
            [gas.x_min]
            total_pressure = 2
            total_temperature = 5
            [gas.x_max]
            pressure = 1.4
            [results]
            temperature = average: T
            speed = average: vx
            "
        ));
        check(&results, "temperature", 4.639223, 1e-3);
        check(&results, "speed", 1.853861, 1e-3);
    }
}

#[test]
fn a_piston_compresses_a_gas_in_a_cylinder() {
    // Slow compression keeps the entropy. The gas reaches the axis, where nothing passes.
    // Its mesh may be another one than that of the piston.
    let own = "[mesh.gas]\nsize = 0.2";
    for (method, mesh) in [("elements", ""), ("volumes", ""), ("volumes", own)] {
        let results = solve(&format!(
            "
            [geometry]
            axisymmetric
            rectangle = 0, 0, 0.5, 1
            [mesh]
            size = 0.25
            {mesh}
            [material.gas]
            viscosity = 1e-3
            conductivity = 1e-3
            [gas]
            method = {method}
            heat_capacity_ratio = 1.4
            gas_constant = 1
            initial = 1, 0, 0, 1
            [moving_mesh]
            [moving_mesh.y_max]
            displacement = 0, -0.2*(t/20)^2*(3 - 2*t/20)
            [moving_mesh.x_max]
            displacement = 0, free
            [study]
            end = 20
            [results]
            pressure = average: p
            volume = integral: 1
            mass = integral: rho
            "
        ));
        check(&results, "pressure", 0.8_f64.powf(-1.4), 2e-3);
        check(&results, "volume", 0.8 * PI / 4.0, 1e-6);
        check(&results, "mass", PI / 4.0, 1e-3);
    }
}

#[test]
fn turbulence_slows_a_supersonic_gas_at_a_cold_plate() {
    // Published friction for this model at a Reynolds number of the lost momentum of 5700
    // (ref. NasaTurbulence2026, see validation/supersonic_plate.csv). Turbulence also has to begin
    // where the gas fills several domains.
    let viscosity = "7/15e6*(1.4*T)^1.5*1.3676/(1.4*T + 0.3676)";
    let results = solve(&format!(
        "
        [geometry]
        [sketch]
        a = point 0, 0
        b = point 0.3, 0
        c = point 0.5, 0
        d = point 0.5, 0.12
        e = point 0, 0.12
        front = line a, b
        rear = line b, c
        outlet = line c, d
        f = point 0.3, 0.12
        far = line f, e, a
        above = line d, f
        middle = line b, f
        air = domain front, middle, far
        wake = domain rear, outlet, above, middle
        [mesh]
        size = 0.1
        [mesh.curves]
        front = 0.05
        rear = 0.05
        [mesh.layers]
        boundaries = front, rear
        first = 3e-6
        count = 22
        growth = 1.4
        [material.air]
        domains = air, wake
        viscosity = {viscosity}
        conductivity = 3.5/0.72*{viscosity}
        [gas]
        turbulent
        heat_capacity_ratio = 1.4
        gas_constant = 1
        initial = 1.4, 5, 0, 1
        [gas.far]
        boundaries = far, above
        state = 1.4, 5, 0, 1
        [gas.outlet]
        state = rho, vx, vy, p
        [gas.plate]
        boundaries = front, rear
        wall = 1.09/1.4
        [results]
        friction = average(rear): friction_x/17.5
        before = average(front): friction_x/17.5
        momentum = 15e6*(before*0.3 + friction*0.1)/2
        "
    ));
    check(&results, "momentum", 5700.0, 0.1);
    check(&results, "friction", 0.001553, 0.1);
}

#[test]
fn slow_gas_follows_a_bent_wall() {
    // The cells at the wall are up to four thousand times longer than high. The slightest
    // change along them must not count as one across, nor pass for a shock.
    let model = "
        [parameters]
        bend = BEND
        [geometry]
        [sketch]
        a = point 0, 0
        b = point 0.5, 0
        c = point 1, bend
        d = point 1, 0.5
        e = point 0, 0.5
        front = line a, b
        back = line b, c
        outlet = line c, d
        far = line d, e, a
        air = domain front, back, outlet, far
        [mesh]
        size = 0.1
        [mesh.curves]
        front = 0.04
        back = 0.04
        [mesh.layers]
        boundaries = front, back
        first = 1e-5
        count = 25
        growth = 1.4
        [material.air]
        viscosity = 2e-7
        conductivity = 9.7e-7
        [gas]
        turbulent
        heat_capacity_ratio = 1.4
        gas_constant = 1
        initial = 1.4, 0.2, 0, 1
        [gas.far]
        state = 1.4, 0.2, 0, 1
        [gas.outlet]
        state = 1.4, 0.2, 0, 1
        [gas.wall]
        boundaries = front, back
        wall = insulated
        [results]
        front = average(front): friction_x/(0.7*0.2^2)
        back = average(back): friction_x/(0.7*0.2^2)
        hottest = max: 1.4*T
        ";
    let [flat, bent] = ["0", "0.02"].map(|bend| solve(&model.replace("BEND", bend)));
    check(&bent, "back", find(&flat, "back"), 0.05);
    // Friction heats an insulated wall by at most 0.8 %.
    assert!(find(&bent, "hottest") < 1.02);
}

#[test]
fn slow_gas_flows_around_a_cylinder_without_loss() {
    // Potential flow, where the pressure depends on 1 - 4 sin² of the angle. Sound must not take
    // energy from a gas that is twenty times slower, also where facets of the wall meet.
    let results = solve(
        "
        [geometry]
        [sketch]
        o = point 0, 0
        a = point -20, 0
        b = point -1, 0
        c = point 0, 1
        d = point 1, 0
        e = point 20, 0
        f = point 0, 20
        front = line a, b
        nose = arc o, c, b
        tail = arc o, d, c
        rear = line d, e
        far_rear = arc o, e, f
        far_front = arc o, f, a
        air = domain front, nose, tail, rear, far_rear, far_front
        [mesh]
        size = 3
        growth = 0.2
        [mesh.curves]
        nose = 0.1
        tail = 0.1
        [gas]
        method = volumes
        heat_capacity_ratio = 1.4
        gas_constant = 1
        initial = 1.4, 0.05, 0, 1
        [gas.far]
        boundaries = far_rear, far_front
        state = 1.4, 0.05, 0, 1
        [results]
        pressure = average(nose, tail): (p - 1)/(0.7*0.05^2)
        drag = integral(nose, tail): (p - 1)*nx/(0.7*0.05^2)
        ",
    );
    check(&results, "pressure", -1.0, 0.02);
    assert!(find(&results, "drag").abs() < 0.05);
}

#[test]
fn linear_elements_lose_little_energy_around_a_bend() {
    // The front of a cylinder up to 60°, outside of a thin layer at the wall. Quadratic elements
    // give a drag of 0.0040 on fine meshes, and no energy is lost beyond the layer. The flat
    // cells at the wall must not leak.
    let results = solve(
        "
        [geometry]
        [sketch]
        o = point 0, 0
        a = point -20, 0
        b = point -1, 0
        c = point -0.5, 0.86602540378443865
        f = point -10, 17.320508075688773
        front = line a, b
        nose = arc o, c, b
        exit = line c, f
        far = arc o, f, a
        air = domain front, nose, exit, far
        [mesh]
        size = 3
        growth = 0.2
        [mesh.curves]
        nose = 0.1
        [mesh.layers]
        boundaries = nose
        first = 1e-4
        growth = 1.35
        count = 24
        [material.air]
        density = 1
        viscosity = 1e-5
        [flow]
        order = 1
        [flow.far]
        boundaries = far
        velocity = 1 - (x^2 - y^2)/(x^2 + y^2)^2, -2*x*y/(x^2 + y^2)^2
        [flow.out]
        boundaries = exit
        pressure = (1 - (1 - (x^2 - y^2)/(x^2 + y^2)^2)^2 - (2*x*y/(x^2 + y^2)^2)^2)/2
        [flow.wall]
        boundaries = nose
        wall
        [flow.symmetry]
        boundaries = front
        velocity = free, 0
        [results]
        drag = integral(nose): 2*p*nx
        loss = integral: abs(2*p + vx^2 + vy^2 - 1)*step(2 - sqrt(x^2 + y^2), 1e-6)*step(sqrt(x^2 + y^2) - 1.03, 1e-6)
        ",
    );
    let drag = find(&results, "drag");
    assert!((drag - 0.004).abs() < 0.002, "{drag}");
    let loss = find(&results, "loss");
    assert!(loss < 0.002, "{loss}");
}

#[test]
fn volumes_capture_shocks_in_front_of_blunt_bodies() {
    // The pressure at the nose is the highest one, for which the formula of Rayleigh is exact.
    let results = solve(
        "
        [geometry]
        [sketch]
        o = point 0, 0
        nose = point -1, 0
        top = point 0, 1
        front = point -1.6, 0
        corner = point -1.6, 1.4
        rear = point 0, 3
        body = arc o, top, nose
        symmetry = line nose, front
        inlet = line front, corner, rear
        outlet = line rear, top
        gas = domain body, symmetry, inlet, outlet
        [mesh]
        size = 0.1
        [gas]
        method = volumes
        heat_capacity_ratio = 1.4
        gas_constant = 1
        initial = 1.4, 10, 0, 1
        [gas.inlet]
        state = 1.4, 10, 0, 1
        [gas.outlet]
        state = rho, vx, vy, p
        [results]
        highest = max: p
        lowest = min: p
        ",
    );
    check(&results, "highest", 129.217, 0.02);
    assert!(results[1].1 > 0.0, "{}", results[1].1);
}

#[test]
fn walls_keep_volumes_of_gas_apart() {
    // Each gas keeps its mass and pressure, although vertices are at the same places.
    let results = solve(
        "
        [geometry]
        shapes = below, above
        [shape.below]
        box = 0, 0, 0, 1, 0.5, 0.5
        [shape.above]
        box = 0, 0, 0.5, 1, 0.5, 1
        [mesh]
        size = 0.3
        [material.gas]
        [gas]
        method = volumes
        initial = 1, 0, 0, 0, 1
        heat_capacity_ratio = 1.4
        gas_constant = 1
        [gas.below_z_min]
        state = 2, 0, 0, 0, 2
        [shell]
        boundaries = below/above
        thickness = 0.1
        youngs_modulus = 1e9
        poisson_ratio = 0
        [shell.ends]
        boundaries = below_x_min, below_x_max
        clamped
        [study]
        end = 2
        [results]
        below = integral(below): rho
        above = integral(above): rho
        ",
    );
    check(&results, "above", 0.25, 1e-6);
    assert!(results[0].1 > 0.35, "{}", results[0].1);
}

#[test]
fn a_gas_around_a_ball_stays_at_rest() {
    // The cells are curved and the volumes are not.
    let results = solve(
        "
        [geometry]
        axisymmetric
        [sketch]
        o = point 0, 0
        a = point 0, -1
        b = point 0, 1
        c = point 0, 3
        d = point 0, -3
        body = arc o, a, b
        out = arc o, d, c
        top = line b, c
        bottom = line d, a
        gas = domain body, top, out, bottom
        [mesh]
        size = 0.5
        [gas]
        method = volumes
        heat_capacity_ratio = 1.4
        gas_constant = 1
        initial = 1, 0, 0, 1
        [study]
        end = 5
        [results]
        fastest = max: speed
        ",
    );
    assert!(results[0].1 < 1e-9, "{}", results[0].1);
}

#[test]
fn the_method_for_a_gas_follows_from_its_state() {
    let note = |initial: &str, outlet: &str, entry: &str| {
        let text = format!(
            "
            [geometry]
            rectangle = 0, 0, 1, 1
            [mesh]
            divisions = 4, 4
            [gas]
            {entry}
            heat_capacity_ratio = 1.4
            gas_constant = 1
            initial = {initial}
            [gas.x_max]
            state = rho, vx, vy, {outlet}
            "
        );
        let simulation = Simulation::new(&text, Path::new(""), &[]).unwrap();
        simulation.method_notes().join(", ")
    };
    // The speed of sound is 1.
    assert!(note("1.4, 0.3, 0, 1", "1", "").contains("linear elements"));
    assert!(note("1.4, 1.2*x, 0, 1", "1", "").contains("control volumes"));
    // The critical ratio is 1.893.
    assert!(note("1.4, 0, 0, 1", "0.55", "").contains("linear elements"));
    assert!(note("1.4, 0, 0, 1", "0.5", "").contains("control volumes"));
    // Whatever the model asks for is not changed.
    assert_eq!(note("1.4, 3, 0, 1", "p", "order = 1"), "");
    assert_eq!(note("1.4, 3, 0, 1", "p", "method = elements"), "");
}

#[test]
fn openings_of_a_gas_follow_its_waves() {
    let tube = |initial: &str, conditions: &str, end: &str, result: &str| {
        let results = solve(&format!(
            "
            [geometry]
            interval = 0, 1
            [mesh]
            divisions = 200
            [gas]
            heat_capacity_ratio = 1.4
            gas_constant = 1
            initial = {initial}
            {conditions}
            {end}
            [results]
            result = {result}
            "
        ));
        results[0].1
    };
    // Gas from a vessel with a pressure and a temperature of 1 expands to Mach 0.5.
    let (pressure, temperature) = (1.05_f64.powf(-3.5), 1.0 / 1.05);
    let mass_flow = pressure / temperature * 0.5 * (1.4_f64 * temperature).sqrt();
    let vessel = format!(
        "[gas.x_min]
            total_pressure = 1
            total_temperature = 1
            [gas.x_max]
            pressure = {pressure}"
    );
    for method in ["", "method = volumes\n"] {
        let conditions = format!("{method}{vessel}");
        let found = tube("1, 0, 1", &conditions, "", "average: rho*vx");
        assert!(
            (found / mass_flow - 1.0).abs() < 0.001,
            "{found} {mass_flow}"
        );
    }
    // A shock that stands still at Mach 2 raises the pressure by a factor of 4.5. A weaker one
    // cannot enter, a stronger one does so with its own speed.
    let outlet = |pressure: f64| {
        let conditions = format!(
            "[gas.x_min]
            state = 1.4, 2, 1
            [gas.x_max]
            pressure = {pressure}"
        );
        let end = "[study]\nend = 0.5";
        tube("1.4, 2, 1", &conditions, end, "average: p")
    };
    let unchanged = outlet(4.4);
    assert!((unchanged - 1.0).abs() < 1e-6, "{unchanged}");
    let speed = ((2.4 * 8.0 + 0.4) / 2.8_f64).sqrt() - 2.0;
    let (found, expected) = (outlet(8.0), 1.0 + 7.0 * speed * 0.5);
    assert!((found / expected - 1.0).abs() < 0.01, "{found} {expected}");
}

#[test]
fn gas_that_returns_through_an_open_outlet_is_warned_of() {
    for (speed, count) in [(2.0, 0), (-2.0, 1)] {
        let text = format!(
            "
            [geometry]
            interval = 0, 1
            [mesh]
            divisions = 10
            [gas]
            heat_capacity_ratio = 1.4
            gas_constant = 1
            initial = 1.4, {speed}, 1
            [gas.x_min]
            state = 1.4, {speed}, 1
            [gas.x_max]
            state = rho, vx, p
            [study]
            end = 0.1
            "
        );
        let mut simulation = Simulation::new(&text, Path::new(""), &[]).unwrap();
        let (solutions, _) = simulation.run(None, |_| ()).unwrap();
        let warnings = simulation.warnings(&solutions[0].state).unwrap();
        assert_eq!(warnings.len(), count, "{warnings:?}");
        assert!(warnings.iter().all(|w| w.contains("x_max")), "{warnings:?}");
    }
}

#[test]
fn a_ramp_turns_supersonic_flow_by_a_shock() {
    let results = solve(
        "
        [geometry]
        [sketch]
        a = point 0, 0
        b = point 0.2, 0
        c = point 1.2, tan(10*pi/180)
        d = point 1.2, 1
        e = point 0, 1
        floor = line a, b
        ramp = line b, c
        outlet = line c, d
        top = line d, e
        inlet = line e, a
        gas = domain floor, ramp, outlet, top, inlet
        [mesh]
        size = 0.1
        [gas]
        order = 1
        heat_capacity_ratio = 1.4
        gas_constant = 1
        initial = 1.4, 2, 0, 1
        [gas.inlet]
        state = 1.4, 2, 0, 1
        [gas.top]
        state = 1.4, 2, 0, 1
        [gas.outlet]
        state = rho, vx, vy, p
        [refinement]
        steps = 2
        [results]
        pressure = at(1, 0.3): p
        density = at(1, 0.3): rho
        mach = at(1, 0.3): mach
        ",
    );
    // For a shock at 39.31 degrees, which turns a flow at Mach 2 by 10 degrees.
    check(&results, "pressure", 1.70658, 0.01);
    check(&results, "density", 2.04180, 0.01);
    check(&results, "mach", 1.64052, 0.01);
}

#[test]
fn detonations_have_the_speed_of_chapman_and_jouguet() {
    let unburnt = |end: f64| {
        let results = solve(&format!(
            "
            [functions]
            burning(a, T) = 20*a*step(T - 2, 0.2)
            [geometry]
            interval = 0, 6
            [mesh]
            divisions = 300
            [gas]
            order = 0
            heat_capacity_ratio = 1.4
            gas_constant = 1
            initial = 1, 0, 1 + 20*step(0.6 - x, 0.05)
            source = 10*burning(a, T)
            [species]
            names = a
            initial = 1
            source = -burning(a, T)
            [study]
            end = {end}
            [results]
            unburnt = integral: a
            "
        ));
        results[0].1
    };
    let speed = (unburnt(0.7) - unburnt(1.0)) / 0.3;
    let heat = (1.4_f64.powi(2) - 1.0) * 10.0 / (2.0 * 1.4);
    let expected = ((heat + 1.0).sqrt() + heat.sqrt()) * 1.4_f64.sqrt();
    assert!((speed / expected - 1.0).abs() < 0.02, "{speed} {expected}");
}

#[test]
fn gas_exchanges_heat_and_forces_with_walls() {
    for method in GAS_METHODS {
        check_gas_exchanges_heat_and_forces_with_walls(method);
    }
    check_gas_exchanges_heat_and_forces_with_walls("method = volumes\n[mesh.gas]\nsize = 0.05");
}

#[test]
fn gas_has_a_mesh_of_its_own_along_a_curved_wall() {
    // Heat flows from a ring in the gas to one around it, whose cells are much larger.
    let model = |size: f64, more: &str| {
        format!(
            "
            [geometry]
            [sketch]
            m = point 0, 0
            a = point 0.5, 0
            b = point 1, 0
            c = point 1.5, 0
            d = point 0, 1.5
            e = point 0, 1
            f = point 0, 0.5
            bottom = line a, b
            foot = line b, c
            outside = arc m, c, d
            top = line d, e
            left = line e, f
            hot = arc m, a, f
            middle = arc m, b, e
            air = domain bottom, middle, left, hot
            shell = domain foot, outside, top, middle
            [mesh]
            size = 0.15
            [mesh.gas]
            size = {size}
            [material.air]
            domains = air
            viscosity = 0.01
            conductivity = 0.02
            [material.shell]
            domains = shell
            conductivity = 0.03
            density = 1
            heat_capacity = 0.1
            [gas]
            domains = air
            method = volumes
            heat_capacity_ratio = 1.4
            gas_constant = 1
            initial = 1, 0, 0, 1
            [gas.hot]
            wall = 2
            [heat]
            domains = shell
            initial = 1
            [heat.outside]
            temperature = 1
            [study]
            end = 300
            [results]
            heat = reaction(outside): T
            surface = average(middle): T
            gas = average(middle): T_gas
            length = integral(middle): T_gas/T_gas
            passing = integral(middle): wall_heat
            {more}
            "
        )
    };
    let results = solve(&model(0.08, ""));
    let heat = 1.0 / (2.0_f64.ln() / 0.02 + 1.5_f64.ln() / 0.03);
    let surface = 1.0 + heat * 1.5_f64.ln() / 0.03;
    check(&results, "heat", -heat * PI / 2.0, 5e-3);
    check(&results, "surface", surface, 5e-3);
    check(&results, "gas", surface, 5e-3);
    check(&results, "length", PI / 2.0, 1e-4);
    check(&results, "passing", heat * PI / 2.0, 0.05);

    let error = Simulation::new(&model(0.08, "[periodic]\nx = 1"), Path::new(""), &[]);
    let error = error.err().expect("not possible").to_string();
    assert!(error.contains("Not compatible with [periodic]"), "{error}");
}

#[test]
fn substances_use_the_mesh_of_the_gas() {
    // What enters, spreads, reacts and depends on other physics is the same as with one mesh.
    let model = |mesh: &str| {
        solve(&format!(
            "
            [geometry]
            rectangle = 0, 0, 2, 1
            [mesh]
            {mesh}
            [material.air]
            viscosity = 0.01
            conductivity = 0.05
            diffusivity = 0.02
            electrical_conductivity = 1 + a
            [gas]
            method = volumes
            heat_capacity_ratio = 1.4
            gas_constant = 1
            initial = 1, 0.2, 0, 1
            [gas.x_min]
            state = 1, 0.2, 0, 1
            [gas.x_max]
            pressure = 1
            [species]
            names = a, b
            source = -0.5*a*(1 + V), 0.5*a*(1 + V)
            initial = 1, 0
            [species.x_min]
            concentration = 1, 0
            [species.y_min]
            concentration = 0.5, free
            [species.y_max]
            inflow = 0, 0.05
            [electric]
            kind = currents
            [electric.x_min]
            potential = 0
            [electric.x_max]
            potential = 1
            [results]
            mean = average: a
            near = average(y_max): b
            leaves = integral(x_max): b*vx
            current = reaction(x_max): V
            "
        ))
    };
    let one = model("size = 0.1");
    let two = model("size = 0.2\n[mesh.gas]\nsize = 0.1");
    for (name, value) in &one {
        check(&two, name, *value, 1e-3);
    }
}

/// Resting gas between a hot wall and a solid.
fn gas_next_to_a_solid(method: &str, more: &str) -> String {
    format!(
        "
        [geometry]
        interval = 0, 2
        [domains]
        air = 0, 1
        wall = 1, 2
        [mesh]
        divisions = 20
        [material.air]
        domains = air
        viscosity = 0.01
        conductivity = 0.02
        [material.wall]
        domains = wall
        conductivity = 0.03
        youngs_modulus = 1e3
        poisson_ratio = 0
        density = 1
        heat_capacity = 0.1
        [gas]
        domains = air
        heat_capacity_ratio = 1.4
        gas_constant = 1
        initial = 1, 0, 1
        {method}
        [gas.x_min]
        wall = 2
        [heat]
        domains = wall
        initial = 1
        [heat.x_max]
        temperature = 1
        [solid]
        domains = wall
        [solid.x_max]
        fixed
        [study]
        end = 300
        [results]
        heat = reaction(x_max): T
        surface = at(1.0001): T
        gas = at(0.9999): T_gas
        force = reaction(x_max): ux
        movement = at(1.0001): ux
        {more}
        "
    )
}

fn check_gas_exchanges_heat_and_forces_with_walls(method: &str) {
    let results = solve(&gas_next_to_a_solid(method, ""));
    let heat: f64 = 1.0 / (1.0 / 0.02 + 1.0 / 0.03);
    let surface = 1.0 + heat / 0.03;
    check(&results, "heat", -heat, 1e-3);
    check(&results, "surface", surface, 1e-3);
    check(&results, "gas", surface, 1e-3);
    // The mass of the gas stays the same while it becomes warmer.
    let pressure = (2.0 - surface) / (2.0 / surface).ln();
    check(&results, "force", -pressure, 1e-3);
    check(&results, "movement", pressure / 1e3, 1e-3);
}

#[test]
fn couplings_follow_from_the_equations() {
    let couplings = |more: &str| {
        let text = gas_next_to_a_solid("method = volumes", more);
        let simulation = Simulation::new(&text, Path::new(""), &[]);
        let simulation = simulation.unwrap_or_else(|error| panic!("{more}: {error}"));
        let couplings = simulation.couplings().iter();
        let texts = couplings.map(|coupling| {
            let [first, second] = &coupling.sections;
            let [given, taken] = coupling.given.each_ref().map(|names| names.join(" and "));
            let places = [&coupling.domains[..], &coupling.boundaries].concat();
            format!(
                "{first} ({given}), {second} ({taken}): {}",
                places.join(", ")
            )
        });
        let mut texts: Vec<String> = texts.collect();
        texts.sort();
        texts
    };
    let force = "gas (Density, velocity, pressure), solid (): air/wall";
    let heat = "heat (Temperature), gas (Density, velocity, pressure): air/wall";
    for mesh in ["", "[mesh.gas]\nsize = 0.05"] {
        assert_eq!(couplings(mesh), [force, heat]);
    }
    let contact = "[coupling.air/wall]\ncontact = insulated";
    assert_eq!(couplings(contact), [force]);
}

#[test]
fn only_selected_meshes_are_refined() {
    let solve = |refinement: &str| {
        let text = format!(
            "
            [geometry]
            rectangle = 0, 0, 1, 1
            [mesh]
            size = 0.5
            [mesh.gas]
            size = 0.4
            [material.air]
            electrical_conductivity = 1 + 50*exp(-100*((x - 0.5)^2 + (y - 0.5)^2))
            [gas]
            method = volumes
            heat_capacity_ratio = 1.4
            gas_constant = 1
            initial = 1.4, 3, 0, 1 + 0.2*y
            [gas.x_min]
            state = 1.4, 3, 0, 1 + 0.2*y
            [gas.x_max]
            state = rho, vx, vy, p
            [electric]
            kind = currents
            [electric.x_min]
            potential = 0
            [electric.x_max]
            potential = 1
            [refinement]
            steps = 1
            {refinement}
            "
        );
        let mut simulation = Simulation::new(&text, Path::new(""), &[])
            .unwrap_or_else(|error| panic!("{refinement}: {error}"));
        let volumes = |simulation: &Simulation, name: &str| {
            let mesh = simulation.problem().mesh();
            let domain = mesh.domain(name).unwrap();
            let cells = (0..mesh.cell_count()).filter(|&c| mesh.cell_domain(c) == domain);
            cells.map(|c| mesh.cell_measure(c)).collect::<Vec<f64>>()
        };
        let names = ["domain_1", "domain_1 (gas)"];
        let before = names.map(|name| volumes(&simulation, name));
        simulation.run(None, |_| {}).unwrap();
        let after = names.map(|name| volumes(&simulation, name));
        for volumes in &after {
            assert!((volumes.iter().sum::<f64>() - 1.0).abs() < 1e-9);
        }
        [0, 1].map(|i| before[i] != after[i])
    };
    assert_eq!(solve(""), [true, true]);
    assert_eq!(solve("meshes = gas"), [false, true]);
    assert_eq!(solve("meshes = shared"), [true, false]);
    // Dividing cells follows the same choice.
    assert_eq!(solve("meshes = gas\nfraction = 0.5"), [false, true]);
    // Without known errors, there is no reason to change a mesh.
    assert_eq!(solve("physics = electric"), [true, false]);
    assert_eq!(solve("physics = gas"), [false, true]);
}

#[test]
fn both_meshes_have_their_own_settings() {
    let model = |mesh: &str| {
        let text = format!(
            "
            [geometry]
            rectangle = 0, 0, 1, 1
            [mesh]
            {mesh}
            [material.air]
            electrical_conductivity = 1
            [gas]
            method = volumes
            heat_capacity_ratio = 1.4
            gas_constant = 1
            initial = 1, 0, 0, 1
            [electric]
            kind = currents
            [electric.x_min]
            potential = 0
            "
        );
        let simulation = Simulation::new(&text, Path::new(""), &[]);
        let simulation = simulation.unwrap_or_else(|error| panic!("{mesh}: {error}"));
        let mesh = simulation.problem().mesh();
        let count = |name: &str| {
            let domain = mesh.domain(name).unwrap();
            let cells = 0..mesh.cell_count();
            cells.filter(|&c| mesh.cell_domain(c) == domain).count()
        };
        [count("domain_1"), count("domain_1 (gas)")]
    };
    let layers = "layers]\nboundaries = y_min\nfirst = 0.001";
    let coarse = "divisions = 4, 4\n[mesh.gas]\ndivisions = 8, 8";
    assert_eq!(model(coarse), [32, 128]);
    let [others, gas] = model(&format!("{coarse}\n[mesh.gas.{layers}"));
    assert!(others == 32 && gas > 128, "{others} {gas}");
    let [others, gas] = model(&format!("{coarse}\n[mesh.{layers}"));
    assert!(others > 32 && gas == 128, "{others} {gas}");
    // Without a size, the gas gets one that suits a flow.
    let [others, gas] = model("size = 0.5\n[mesh.gas]");
    assert!(gas > 20 * others, "{others} {gas}");
}

#[test]
fn contacts_decide_what_a_gas_exchanges() {
    // The gas takes on the temperature of the hot wall, and all of the solid stays cold.
    let contact = "[coupling.air/wall]\ncontact = insulated";
    // One side alone takes longer to warm the gas.
    let text = gas_next_to_a_solid("order = 1", contact).replace("end = 300", "end = 1000");
    let results = solve(&text);
    check(&results, "gas", 2.0, 1e-3);
    check(&results, "surface", 1.0, 1e-3);
    check(&results, "force", -2.0, 1e-3);

    // Nothing silently replaces what the gas exchanges.
    let message = "Interface with [heat]; no condition required";
    for (more, message) in [
        ("[gas.air/wall]\nwall = 2", message),
        ("[gas.air/wall]\nslip", message),
        ("[gas.air/wall]\nstate = rho, vx, p", message),
        ("[coupling.x_min]\ncontact = slip", "no interface of [gas]"),
        ("[coupling.air/wall]", "available: contact"),
        ("[coupling.air/wall]\ncontact = glued", "Valid values"),
        ("[parameters]\nspeed = 2", "Ambiguous name \"speed\""),
    ] {
        let text = gas_next_to_a_solid("order = 1", more);
        let error = Simulation::new(&text, Path::new("."), &[]).err();
        let error = error.map(|error| error.message).unwrap_or_default();
        assert!(error.contains(message), "{more}: {error}");
    }
}

#[test]
fn nozzles_limit_the_mass_flow() {
    // In units in which density, momentum and energy have very different sizes.
    let results = solve(
        "
        [geometry]
        axisymmetric
        [sketch]
        a = point 0, 0
        b = point 0.03, 0
        c = point 0.03, 0.02
        d = point 0.02, 0.05
        e = point 0.03, 0.12
        f = point 0, 0.12
        inlet = line a, b
        wall = line b, c, d, e
        outlet = line e, f
        axis = line f, a
        air = domain inlet, wall, outlet, axis
        [mesh]
        size = 3e-3
        [gas]
        heat_capacity_ratio = 1.4
        gas_constant = 287
        initial = 10*(1 - 0.8*z/0.12), 0, 600*z/0.12, 10e5*(1 - 0.9*z/0.12)
        [gas.inlet]
        # Mach 0.267, which belongs to this contraction, from gas at rest with 10e5.
        state = 9.652, 0, 99.2, 9.516e5
        [gas.outlet]
        state = rho, vr, vz, p
        [results]
        flow = integral(outlet): rho*vz
        mach = average(outlet): mach
        ",
    );
    let flow = 0.6847 * (10e5_f64 * 10.0).sqrt() * PI * 4e-4;
    check(&results, "flow", flow, 0.08);
    // An area ratio of 2.25 belongs to Mach 2.33.
    check(&results, "mach", 2.33, 0.12);
}

#[test]
fn volumes_describe_flow_that_bends_a_flap() {
    // The flow follows from balances of volumes and the flap from elements. They are
    // solved together, on a mesh that moves with the flap.
    let results = solve(
        "
        [parameters]
        mean_velocity = 0.2
        height = 0.41
        [geometry]
        [sketch]
        a = point 0, 0
        b = point 2.5, 0
        c = point 2.5, height
        d = point 0, height
        wall = line a, b
        outlet = line b, c
        top = line c, d
        inlet = line d, a
        center = point 0.2, 0.2
        p = point 0.2489897949, 0.19
        q = point 0.6, 0.19
        r = point 0.6, 0.21
        s = point 0.2489897949, 0.21
        surface = line p, q, r, s
        root = arc center, p, s
        cylinder = arc center, s, p
        liquid = domain wall, outlet, top, inlet; cylinder, surface
        flap = domain surface, root
        [mesh]
        size = 0.04
        growth = 0.15
        [mesh.curves]
        surface = 0.006
        cylinder = 0.006
        [material.water]
        domains = liquid
        density = 1000
        viscosity = 1
        [material.rubber]
        domains = flap
        youngs_modulus = 1.4e6
        poisson_ratio = 0.4
        [flow]
        method = volumes
        domains = liquid
        deforms
        [flow.walls]
        boundaries = wall, top, cylinder
        wall
        [flow.inlet]
        velocity = 6*mean_velocity*y*(height - y)/height^2, 0
        [solid]
        domains = flap
        large_deformation
        [solid.root]
        fixed
        [results]
        tip_x = at(0.599999, 0.2): ux
        tip_y = at(0.599999, 0.2): uy
        on_flap = reaction(root): ux
        on_cylinder = reaction(cylinder): vx
        ",
    );
    // From the case FSI1 of ref. Turek2006.
    check(&results, "tip_x", 2.27e-5, 0.03);
    check(&results, "tip_y", 8.21e-4, 0.1);
    let force = -find(&results, "on_flap") - find(&results, "on_cylinder");
    assert!((force / 14.295 - 1.0).abs() < 0.03);
}

/// The flap of the case before, without the liquid and bent far by its weight.
#[test]
fn a_flap_bends_under_its_weight() {
    let results = solve(
        "
        [geometry]
        [sketch]
        center = point 0.2, 0.2
        p = point 0.2489897949, 0.19
        q = point 0.6, 0.19
        r = point 0.6, 0.21
        s = point 0.2489897949, 0.21
        surface = line p, q, r, s
        root = arc center, p, s
        flap = domain surface, root
        [mesh]
        size = 0.004
        [material.rubber]
        youngs_modulus = 1.4e6
        poisson_ratio = 0.4
        [solid]
        large_deformation
        force = 0, -2000
        [solid.root]
        fixed
        [results]
        tip_x = at(0.599999, 0.2): ux
        tip_y = at(0.599999, 0.2): uy
        ",
    );
    // From the case CSM1 of ref. Turek2006. Its material law differs at large strains.
    check(&results, "tip_x", -7.187e-3, 0.01);
    check(&results, "tip_y", -66.10e-3, 0.01);
}

/// The flap bends by a fifth of the height of a channel. Large cells at the wall must not take
/// all of the movement.
#[test]
fn a_mesh_makes_way_for_a_flap() {
    let results = solve(
        "
        [geometry]
        [sketch]
        a = point 0, 0
        b = point 2.5, 0
        c = point 2.5, 0.41
        d = point 0, 0.41
        edge = line a, b, c, d, a
        center = point 0.2, 0.2
        p = point 0.2489897949, 0.19
        q = point 0.6, 0.19
        r = point 0.6, 0.21
        s = point 0.2489897949, 0.21
        surface = line p, q, r, s
        root = arc center, p, s
        cylinder = arc center, s, p
        liquid = domain edge; cylinder, surface
        flap = domain surface, root
        [mesh]
        size = 0.05
        growth = 0.15
        [mesh.curves]
        surface = 0.006
        cylinder = 0.006
        [material.any]
        youngs_modulus = 1.4e6
        poisson_ratio = 0.4
        conductivity = 1
        [heat]
        domains = liquid
        [heat.edge]
        temperature = 0
        [moving_mesh]
        domains = liquid
        [solid]
        domains = flap
        large_deformation
        force = 0, -2600
        [solid.root]
        fixed
        [results]
        tip = at(0.599999, 0.2): uy
        area = integral(liquid): 1
        flap_area = integral(flap): 1
        ",
    );
    assert!(find(&results, "tip") < -0.08);
    // What the flap leaves free, although the mesh has moved.
    let whole = 2.5 * 0.41 - PI * 0.05 * 0.05;
    let area = find(&results, "area") + find(&results, "flap_area");
    assert!((area / whole - 1.0).abs() < 1e-3);
}

#[test]
fn liquid_turns_with_the_outer_of_two_cylinders() {
    // The cells along the curved walls are much flatter than the walls bulge between
    // their vertices.
    for method in ["order = 1", "method = volumes"] {
        let results = solve(&format!(
            "
            [geometry]
            [sketch]
            inner = circle 0, 0, 1
            outer = circle 0, 0, 2
            liquid = domain outer; inner
            [mesh]
            size = 0.05
            [mesh.layers]
            boundaries = inner, outer
            first = 0.0005
            growth = 1.4
            count = 8
            [material.liquid]
            density = 1
            viscosity = 0.001
            [flow]
            {method}
            zero_pressure_at = 1, 0
            [flow.inner]
            boundaries = inner
            wall
            [flow.outer]
            boundaries = outer
            velocity = -y/2, x/2
            [results]
            torque = integral(inner): x*friction_y - y*friction_x
            speed = at(0, 1.5): speed
            "
        ));
        // The velocity is 2/3*(r - 1/r).
        check(&results, "torque", 8.0 / 3.0 * PI * 0.001, 0.01);
        check(&results, "speed", 2.0 / 3.0 * (1.5 - 1.0 / 1.5), 0.005);
    }
}

/// Sharp changes of a concentration in flows that are not parallel to the cells.
#[test]
fn volumes_carry_no_more_than_there_is() {
    let transport = |velocity: &str, initial: &str, inlet: &str, study: &str| {
        solve(&format!(
            "
            [geometry]
            rectangle = 0, 0, 1, 1
            [mesh]
            divisions = 24, 24
            [material.water]
            density = 1
            viscosity = 0.01
            diffusivity = 1e-6
            [flow]
            method = volumes
            initial = {velocity}
            [flow.sides]
            boundaries = x_min, y_min, y_max
            velocity = {velocity}
            [flow.x_max]
            pressure = 0
            [species]
            names = c
            initial = {initial}
            [species.sides]
            boundaries = x_min, y_min
            concentration = {inlet}
            {study}
            [results]
            highest = max: c
            lowest = min: c
            amount = integral: c
            passing = integral(x_max): c*vx"
        ))
    };
    let check_limits = |results: &[(String, f64)]| {
        assert!(results[0].1 < 1.02, "{results:?}");
        assert!(results[1].1 > -0.02, "{results:?}");
    };
    // Halfway between two vertices
    let front = "step(y - 0.1875, 0.001)";
    check_limits(&transport("0.8, 0.6", "0", front, ""));
    // The change reaches the outlet at this height.
    let results = transport("0.96, 0.28", "0", front, "");
    check_limits(&results);
    let height = 0.1875 + 0.28 / 0.96;
    check(&results, "passing", 0.96 * (1.0 - height), 0.02);
    let block =
        "(step(x - 0.1, 0.01) - step(x - 0.4, 0.01))*(step(y - 0.1, 0.01) - step(y - 0.4, 0.01))";
    let results = transport("0.8, 0.6", block, "0", "[study]\nend = 0.4");
    check_limits(&results);
    check(&results, "amount", (7.0_f64 / 24.0).powi(2), 0.01);
}

#[test]
fn resting_fluid_at_walls_carries_no_more_than_there_is() {
    // The front hits a post, where the flow divides.
    let results = solve(
        "
        [geometry]
        [sketch]
        a = point 0, 0
        b = point 3, 0
        c = point 3, 1
        d = point 0, 1
        bottom = line a, b
        outlet = line b, c
        top = line c, d
        inlet = line d, a
        post = circle 1, 0.45, 0.2
        fluid = domain bottom, outlet, top, inlet; post
        [mesh]
        size = 0.05
        [material.water]
        density = 1
        viscosity = 1
        diffusivity = 1e-7
        [flow]
        method = volumes
        [flow.inlet]
        velocity = 6*y*(1 - y), 0
        [flow.walls]
        boundaries = bottom, top, post
        wall
        [flow.outlet]
        pressure = 0
        [species]
        names = c
        [species.inlet]
        concentration = step(y - 0.5, 0.001)
        [results]
        highest = max: c
        lowest = min: c",
    );
    assert!(results[0].1 < 1.02, "{results:?}");
    assert!(results[1].1 > -0.02, "{results:?}");
}

#[test]
fn volumes_and_elements_agree_about_a_wing() {
    let forces = |method: &str| {
        solve(&format!(
            "
            [parameters]
            reynolds = 1000
            angle = 3*pi/180
            [geometry]
            [sketch]
            nose = point 0, 0
            tail = point 1, 0
            above = point 0.5, 2.5
            below = point 0.5, -1.5
            a = point -4, -4
            b = point 7, -4
            c = point 7, 4
            d = point -4, 4
            top = arc below, tail, nose
            bottom = arc above, nose, tail
            floor = line a, b
            outlet = line b, c
            roof = line c, d
            inlet = line d, a
            air = domain floor, outlet, roof, inlet; top, bottom
            [mesh]
            size = 0.3
            growth = 0.18
            [mesh.curves]
            top = 0.01
            bottom = 0.01
            [mesh.layers]
            boundaries = top, bottom
            first = 0.007
            growth = 1.4
            count = 6
            [material.air]
            density = 1
            viscosity = 1/reynolds
            [flow]
            {method}
            stabilized
            [flow.wing]
            boundaries = top, bottom
            wall
            [flow.wind]
            boundaries = inlet, floor, roof
            velocity = cos(angle), sin(angle)
            [flow.outlet]
            pressure = 0
            [results]
            drag = integral(top, bottom): 2*((friction_x + p*nx)*cos(angle) + (friction_y + p*ny)*sin(angle))
            lift = integral(top, bottom): 2*((friction_y + p*ny)*cos(angle) - (friction_x + p*nx)*sin(angle))
            "
        ))
    };
    let exact = forces("order = 2");
    let results = forces("method = volumes");
    check(&results, "drag", find(&exact, "drag"), 0.03);
    check(&results, "lift", find(&exact, "lift"), 0.05);
}

#[test]
fn turbulent_flow_in_a_box_chooses_its_method() {
    let results = |method: &str| {
        solve(&format!(
            "
            [geometry]
            box = 0, 0, 0, 4, 1, 1
            [mesh]
            divisions = 3, 2, 2
            [material.air]
            density = 1
            viscosity = 1e-4
            [flow]
            turbulent
            {method}
            [flow.inlet]
            boundaries = x_min
            velocity = 1, 0, 0
            [flow.walls]
            boundaries = y_min, y_max, z_min, z_max
            wall
            [flow.outlet]
            boundaries = x_max
            pressure = 0
            [results]
            loss = average(x_min): p
            "
        ))
    };
    assert_eq!(results(""), results("order = 1"));
    assert_eq!(results("deforms"), results("deforms\norder = 1"));
}

#[test]
fn turbulent_flow_in_a_channel_that_was_widened() {
    // The distance from the walls grows along with the mesh.
    let loss = |height: f64, model: &str, method: &str, movement: &str| {
        let results = solve(&format!(
            "
            [geometry]
            rectangle = 0, 0, 5, {height}
            [mesh]
            divisions = 15, 20
            [material.air]
            density = 1
            viscosity = 1e-4
            [flow]
            turbulent = {model}
            {method}
            [flow.inlet]
            boundaries = x_min
            velocity = 1, 0
            [flow.walls]
            boundaries = y_min, y_max
            wall
            [flow.outlet]
            boundaries = x_max
            pressure = 0
            {movement}
            [results]
            loss = average(x_min): p
            "
        ));
        find(&results, "loss")
    };
    let movement = "
            [moving_mesh]
            [moving_mesh.edge]
            boundaries = x_min, x_max, y_min, y_max
            displacement = 0, 0.5*y
        ";
    for (model, method) in [
        ("spalart_allmaras", "stabilized"),
        ("k_epsilon", "order = 1"),
        ("sst", "method = volumes"),
    ] {
        let expected = loss(1.5, model, method, "");
        let result = loss(1.0, model, method, movement);
        println!("{model} {method}: {result} instead of {expected}");
        assert!((result / expected - 1.0).abs() < 0.01);
    }
}

#[test]
fn turbulent_flow_does_not_depend_on_a_common_motion() {
    // A channel moves sideways together with all that is in it.
    let results = |model: &str, method: &str, is_moving: bool| {
        let (speed, movement) = if is_moving {
            let movement = "
                [moving_mesh]
                [moving_mesh.edge]
                boundaries = x_min, x_max, y_min, y_max
                displacement = 0, 0.3*t
            ";
            (0.3, movement)
        } else {
            (0.0, "")
        };
        // The energy of the turbulence that enters is compared to the whole velocity.
        let intensity = match model {
            "sst" => format!("intensity = {}", 0.03 / f64::hypot(1.0, speed)),
            _ => String::new(),
        };
        solve(&format!(
            "
            [geometry]
            rectangle = 0, 0, 5, 1
            [mesh]
            divisions = 5, 20
            [material.air]
            density = 1
            viscosity = 1e-3
            [flow]
            turbulent = {model}
            {method}
            initial = 1, {speed}
            [flow.inlet]
            boundaries = x_min
            velocity = 1, {speed}
            {intensity}
            [flow.walls]
            boundaries = y_min, y_max
            wall
            velocity = 0, {speed}
            [flow.outlet]
            boundaries = x_max
            pressure = 0
            {movement}
            [study]
            end = 1
            step = 0.05
            [results]
            loss = average(x_min): p
            speed = at(4, 0.5): vx
            "
        ))
    };
    for (model, method) in [
        ("sst", "stabilized"),
        ("spalart_allmaras", "order = 1"),
        ("sst", "method = volumes"),
    ] {
        let resting = results(model, method, false);
        let moving = results(model, method, true);
        for name in ["loss", "speed"] {
            check(&moving, name, find(&resting, name), 0.002);
        }
    }
}

#[test]
fn a_sliding_wall_drags_turbulent_fluid_along() {
    let frictions = ["stabilized", "order = 1", "method = volumes"].map(|method| {
        let results = solve(&format!(
            "
            [geometry]
            rectangle = 0, 0, 0.4, 1
            [mesh]
            divisions = 2, 100
            [material.air]
            density = 1
            viscosity = 1e-4
            [flow]
            turbulent
            {method}
            initial = y, 0
            zero_pressure_at = 0, 0
            [flow.floor]
            boundaries = y_min
            wall
            [flow.belt]
            boundaries = y_max
            wall
            velocity = 1, 0
            [periodic.x]
            boundaries = x_min, x_max
            [results]
            floor = average(y_min): friction_x
            belt = average(y_max): friction_x
            middle = at(0.2, 0.5): vx
            "
        ));
        check(&results, "middle", 0.5, 0.01);
        check(&results, "belt", -find(&results, "floor"), 0.001);
        find(&results, "floor")
    });
    // Measurements of Robertson, with half the speed and height
    let expected = (0.19 * 0.5 / 2500f64.log10()).powi(2);
    for friction in frictions {
        assert!(
            (friction / expected - 1.0).abs() < 0.1,
            "{friction}, {expected}"
        );
    }
}

#[test]
fn turbulent_flow_pushes_a_solid() {
    for (method, shape, size) in [
        ("stabilized", "", 0.015),
        ("method = volumes", "deforms", 0.01),
    ] {
        let results = solve(&format!(
            "
                [geometry]
                [sketch]
                a = point 0, 0
                b = point 1, 0
                c = point 1.2, 0
                d = point 4, 0
                e = point 4, 1
                f = point 0, 1
                g = point 1, 0.3
                h = point 1.2, 0.3
                floor = line a, b
                root = line b, c
                rest = line c, d
                outlet = line d, e
                top = line e, f
                inlet = line f, a
                surface = line b, g, h, c
                air = domain floor, surface, rest, outlet, top, inlet
                post = domain root, surface
                [mesh]
                size = 0.15
                [mesh.curves]
                surface = {size}
                [material.air]
                domains = air
                density = 1
                viscosity = 1e-4
                [material.rubber]
                domains = post
                youngs_modulus = 100
                poisson_ratio = 0.3
                [flow]
                domains = air
                turbulent
                {method}
                {shape}
                [flow.inlet]
                velocity = 1, 0
                [flow.walls]
                boundaries = floor, rest, top
                wall
                [flow.outlet]
                pressure = 0
                [solid]
                domains = post
                [solid.root]
                fixed
                [results]
                reaction = reaction(root): ux
                force = integral(surface, air): friction_x + p*nx
                shift = at(1.1, 0.3): ux
                "
        ));
        check(&results, "reaction", -find(&results, "force"), 0.01);
        assert!(find(&results, "shift") > 1e-4);
    }
}

#[test]
fn turbulent_flow_takes_heat_from_walls() {
    // Water-like fluid in a pipe, with a warm wall and with a warm tube around it.
    let model = |method: &str, radius: f64, fluid: &str, wall: &str, others: &str| {
        let results = solve(&format!(
            "
            [geometry]
            axisymmetric
            rectangle = 0, 0, {radius}, 100
            [mesh]
            divisions = {}, 80
            {others}
            [material.fluid]
            domains = {fluid}
            density = 1
            viscosity = 1e-5
            heat_capacity = 1
            conductivity = 1e-5/0.7
            [flow]
            domains = {fluid}
            turbulent
            stabilized
            {method}
            [flow.y_min]
            velocity = 0, 1
            turbulence = 100
            [flow.y_max]
            pressure = 0
            [flow.wall]
            boundaries = {wall}
            wall
            [heat]
            stabilized
            [heat.y_min]
            temperature = 0
            [heat.x_max]
            temperature = 1
            [results]
            heat = reaction(x_max): T
            inflow = integral(y_min): vz
            speed = average(y_min): vz
            outflow = integral(y_max): vz",
            (radius * 10.0).round()
        ));
        // The tube does not take part in the integrals of the velocity.
        assert!((results[1].1 / (PI / 4.0) - 1.0).abs() < 1e-9);
        assert!((results[2].1 - 1.0).abs() < 1e-9);
        assert!((results[3].1 / results[1].1 - 1.0).abs() < 1e-4);
        // The temperature in the pipe approaches that outside exponentially. The
        // result is the heat transfer per area of the pipe.
        -(1.0 - results[0].1 / (PI / 4.0)).ln() / 400.0
    };
    let tube = "
            [domains]
            fluid = 0, 0, 0.5, 100
            tube = 0.5, 0, 0.6, 100
            [material.tube]
            domains = tube
            conductivity = 2e-4";
    // The correlation of Gnielinski.
    let expected = 178.7 * 1e-5 / 0.7;
    let compare = |method: &str| {
        let direct = model(method, 0.5, "domain_1", "x_max", "");
        assert!(
            (direct / expected - 1.0).abs() < 0.08,
            "{method} {direct} {expected}"
        );
        let total = model(method, 0.6, "fluid", "fluid/tube", tube);
        let resistance = 1.0 / direct + 0.5 * 1.2_f64.ln() / 2e-4;
        assert!(
            (total * resistance - 1.0).abs() < 0.03,
            "{method} {total} {resistance}"
        );
    };
    std::thread::scope(|scope| {
        for method in ["", "order = 1", "method = volumes"] {
            scope.spawn(move || compare(method));
        }
    });
}

#[test]
fn walls_next_to_turbulent_flow_radiate_at_their_own_temperature() {
    // A thin plate behind the wall hardly resists, but has a temperature of its own.
    let cooling = |width: f64, wall: &str, plate: &str| {
        let results = solve(&format!(
            "
            [geometry]
            rectangle = 0, 0, {width}, 10
            [mesh]
            divisions = {}, 20
            {plate}
            [material.fluid]
            domains = 1
            density = 1
            viscosity = 1e-5
            heat_capacity = 1000
            conductivity = 0.014
            [flow]
            domains = 1
            turbulent
            stabilized
            [flow.y_min]
            velocity = 0, 1
            [flow.y_max]
            pressure = 0
            [flow.wall]
            boundaries = {wall}
            wall
            [heat]
            stabilized
            [heat.y_min]
            temperature = 900
            [heat.x_max]
            flux = 200
            convection = 5, 300
            radiation = 0.8, 400
            [results]
            mean = average(y_max, 1): T
            ",
            (width * 10.0).round()
        ));
        900.0 - find(&results, "mean")
    };
    let plate = "
            [domains]
            1 = 0, 0, 0.5, 10
            plate = 0.5, 0, 0.6, 10
            [material.plate]
            domains = plate
            conductivity = 1000, 0.001";
    let expected = cooling(0.6, "1/plate", plate);
    let single = "
            [domains]
            1 = 0, 0, 0.5, 10";
    let direct = cooling(0.5, "x_max", single);
    assert!(
        (direct / expected - 1.0).abs() < 0.01,
        "{direct} {expected}"
    );
}

#[test]
fn a_channel_that_was_stretched_heats_turbulent_flow_like_a_long_one() {
    let heat = |length: f64, others: &str| {
        let results = solve(&format!(
            "
            [geometry]
            rectangle = 0, 0, {length}, 1
            [mesh]
            divisions = 16, 12
            [material.fluid]
            density = 1
            viscosity = 1e-4
            heat_capacity = 1
            conductivity = 1e-4
            [flow]
            turbulent
            stabilized
            initial = 1, 0
            [flow.x_min]
            velocity = 1, 0
            [flow.walls]
            boundaries = y_min, y_max
            wall
            [flow.x_max]
            pressure = 0
            [heat]
            stabilized
            [heat.x_min]
            temperature = 0
            [heat.walls]
            boundaries = y_min, y_max
            temperature = 1
            {others}
            [results]
            heat = reaction(y_min, y_max): T
            "
        ));
        find(&results, "heat")
    };
    let expected = heat(10.0, "");
    let stretched = heat(
        5.0,
        "
            [moving_mesh]
            [moving_mesh.x_max]
            displacement = min(t, 5), 0
            [moving_mesh.walls]
            boundaries = y_min, y_max
            displacement = free, 0
            [study]
            end = 40
            step = 1",
    );
    assert!(
        (stretched / expected - 1.0).abs() < 0.01,
        "{stretched} {expected}"
    );
}

fn first_frequency(text: &str) -> f64 {
    let mut simulation = Simulation::new(text, Path::new(""), &[]).unwrap();
    let (solutions, _) = simulation.run(None, |_| ()).unwrap();
    solutions[0].frequency.unwrap()
}

#[test]
fn blocks_that_are_pressed_together_vibrate_like_one() {
    let material = "
            [material.m]
            youngs_modulus = 100
            poisson_ratio = 0.3
            density = 1";
    // Along the column only, between two walls. The wave takes this time to come back.
    let expected = (100.0_f64 * 0.7 / (1.3 * 0.4)).sqrt() / 2.0;
    let result = first_frequency(&format!(
        "
            [geometry]
            rectangle = 0, 0, 0.2, 1
            [mesh]
            divisions = 2, 10
            [domains]
            a = 0, 0, 0.2, 0.5
            b = 0, 0.5, 0.2, 1
            {material}
            [solid]
            [solid.y_min]
            fixed
            [solid.y_max]
            displacement = 0, -0.01
            [solid.sides]
            boundaries = x_min, x_max
            displacement = 0, free
            [solid.between]
            boundaries = a/b
            contact
            [study]
            modes = 1"
    ));
    assert!(
        (result / expected - 1.0).abs() < 0.01,
        "{result} {expected}"
    );
    for solid in ["", "large_deformation"] {
        let result = first_frequency(&format!(
            "
            [shape.low]
            box = 0, 0, 0, 0.3, 0.3, 0.5
            [shape.high]
            box = 0, 0, 0.55, 0.3, 0.3, 1.05
            [geometry]
            shapes = low, high
            [mesh]
            size = 0.2
            {material}
            [solid]
            {solid}
            [solid.low_z_min]
            fixed
            [solid.high_z_max]
            displacement = 0, 0, -0.0501
            [solid.sides_x]
            boundaries = low_x_min, low_x_max, high_x_min, high_x_max
            displacement = 0, free, free
            [solid.sides_y]
            boundaries = low_y_min, low_y_max, high_y_min, high_y_max
            displacement = free, 0, free
            [solid.low_z_max]
            contact_with = high_z_min
            [study]
            modes = 1"
        ));
        assert!(
            (result / expected - 1.0).abs() < 0.01,
            "{result} {expected}"
        );
    }
}

#[test]
fn refinement_resolves_a_sharp_corner() {
    let text = std::fs::read_to_string("../../examples/bend.model").unwrap();
    let text = text.split("[plot.bend]").next().unwrap();
    let mut simulation = Simulation::new(text, Path::new(""), &[]).unwrap();
    let mut sizes = Vec::new();
    let (solutions, _) = simulation
        .run(None, |progress| {
            if let Progress::Refinement { cells, error, .. } = progress {
                sizes.push((cells, error.unwrap()));
            }
        })
        .unwrap();
    // The tolerance ends the refinement.
    let (cells, error) = *sizes.last().unwrap();
    assert!(error <= 3e-4 && sizes[sizes.len() - 2].1 > 3e-4);
    assert!(sizes.len() < 21 && cells < 5000, "{cells}");
    assert_eq!(cells, simulation.problem().mesh().cell_count());
    let results = simulation.results(&solutions[0].state).unwrap();
    check(&results, "current", 1.0 / 6.5587, 1e-5);
}

#[test]
fn fluid_turns_between_cylinders_and_above_a_disc() {
    let couette = |method: &str, divisions: &str| {
        solve(&format!(
            "
            [geometry]
            axisymmetric
            rectangle = 1, 0, 2, 0.1
            [mesh]
            divisions = {divisions}
            [material.oil]
            density = 10
            viscosity = 2
            [flow]
            swirl
            {method}
            zero_pressure_at = 1, 0
            [flow.inner]
            boundaries = x_min
            wall
            rotation = 3
            [flow.outer]
            boundaries = x_max
            wall
            [flow.ends]
            boundaries = y_min, y_max
            velocity = free, 0
            [results]
            speed = at(1.5, 0.05): vt
            pressure = at(2, 0.05): p
            torque = integral(x_min): r*swirl_stress
            heat = integral: 2*shear_rate^2
            "
        ))
    };
    // The velocity is 4/r - r.
    let pressure = 10.0 * (7.5 - 8.0 * 2f64.ln());
    let torque = 4.0 * PI * 2.0 * 3.0 * (4.0 / 3.0) * 0.1;
    let results = couette("", "40, 2");
    check(&results, "speed", 7.0 / 6.0, 1e-5);
    check(&results, "pressure", pressure, 3e-3);
    check(&results, "torque", torque, 1e-3);
    check(&results, "heat", 3.0 * torque, 1e-3);
    for method in ["order = 1", "method = volumes"] {
        let results = couette(method, "80, 4");
        check(&results, "speed", 7.0 / 6.0, 1e-3);
        check(&results, "pressure", pressure, 3e-3);
        check(&results, "torque", torque, 0.01);
    }

    // A disc in still air throws it outwards and sucks it in from above, as von Karman
    // has calculated.
    for (method, divisions) in [
        ("", "16, 32"),
        ("order = 1", "32, 64"),
        ("method = volumes", "32, 64"),
    ] {
        let results = solve(&format!(
            "
            [geometry]
            axisymmetric
            rectangle = 0, 0, 1, 0.4
            [mesh]
            divisions = {divisions}
            [material.air]
            density = 1
            viscosity = 1e-3
            [flow]
            swirl
            {method}
            [flow.disc]
            boundaries = y_min
            wall
            rotation = 1
            [results]
            turn = at(0.4, 0.0316228): vt/0.4
            outwards = at(0.4, 0.0316228): vr/0.4
            "
        ));
        check(&results, "turn", 0.4766, 0.02);
        check(&results, "outwards", 0.1802, 0.02);
    }
}

#[test]
fn a_disc_turns_in_turbulent_air() {
    let results = solve(
        "
            [geometry]
            axisymmetric
            [sketch]
            a = point 0, 0
            b = point 1, 0
            c = point 2, 0
            d = point 2, 1
            e = point 0, 1
            disc = line a, b
            middle = line b, c
            side = line c, d
            top = line d, e
            centre = line e, a
            air = domain disc, middle, side, top, centre
            [mesh]
            size = 0.05
            [mesh.layers]
            boundaries = disc, middle
            first = 0.0005
            growth = 1.25
            count = 16
            [material.air]
            density = 1
            viscosity = 1e-6
            [flow]
            swirl
            turbulent = sst
            method = volumes
            [flow.disc]
            wall
            rotation = 1
            [flow.middle]
            velocity = free, 0
            [results]
            torque = integral(disc): r*swirl_stress
            ",
    );
    // Von Karman's estimate for one side, which agrees with measurements.
    check(&results, "torque", 0.073 * 1e6_f64.powf(-0.2) / 2.0, 0.03);
}

#[test]
fn still_fluid_speeds_up_on_its_way_into_an_opening() {
    for method in ["", "order = 1", "method = volumes"] {
        let pressure = |inlet: &str| {
            let results = solve(&format!(
                "
                [geometry]
                rectangle = 0, 0, 2, 1
                [mesh]
                divisions = 8, 4
                [material.water]
                density = 3
                viscosity = 0.01
                [flow]
                {method}
                [flow.sides]
                boundaries = y_min, y_max
                velocity = free, 0
                [flow.pump]
                boundaries = x_max
                velocity = 2, free
                {inlet}
                [results]
                pressure = average(x_min): p
                "
            ));
            find(&results, "pressure")
        };
        // Bernoulli's law.
        assert!((pressure("") + 6.0).abs() < 1e-6);
        let inlet = "
                [flow.inlet]
                boundaries = x_min
                pressure = 0
        ";
        assert!(pressure(inlet).abs() < 1e-6);
    }
}

#[test]
fn rubber_stretches_without_a_change_of_volume() {
    let bar = |law: &str| {
        solve(&format!(
            "
            [geometry]
            box = 0, 0, 0, 1, 1, 1
            [mesh]
            divisions = 1, 1, 1
            [material.rubber]
            {law}
            [solid]
            large_deformation
            [solid.x_min]
            displacement = 0, free, free
            [solid.y_min]
            displacement = free, 0, free
            [solid.z_min]
            displacement = free, free, 0
            [solid.x_max]
            displacement = 1.5, free, free
            [results]
            force = reaction(x_max): ux
            width = average(y_max): uy
            "
        ))
    };
    let stretch = 2.5_f64;
    let factor = 2.0 * (stretch - stretch.powi(-2));
    let results = bar("mooney_rivlin = 0.3, 0.1");
    check(&results, "force", factor * (0.3 + 0.1 / stretch), 1e-8);
    check(&results, "width", stretch.powf(-0.5) - 1.0, 1e-8);
    let excess = stretch.powi(2) + 2.0 / stretch - 3.0;
    let results = bar("yeoh = 0.3, -0.01, 0.002");
    let slope = 0.3 - 0.02 * excess + 0.006 * excess.powi(2);
    check(&results, "force", factor * slope, 1e-8);

    // A thick tube under pressure, compared with an integral over its wall.
    let results = solve(
        "
        [geometry]
        axisymmetric
        rectangle = 1, 0, 2, 0.25
        [mesh]
        divisions = 8, 1
        [material.rubber]
        mooney_rivlin = 0.3, 0.1
        [solid]
        large_deformation
        [solid.ends]
        boundaries = y_min, y_max
        displacement = free, 0
        [solid.x_min]
        pressure = 0.45
        [results]
        inner = at(1, 0.1): ur
        ",
    );
    let inner = 1.0 + results[0].1;
    let gain = inner * inner - 1.0;
    let outer = (4.0 + gain).sqrt();
    let count = 1000;
    let step = (outer - inner) / f64::from(count);
    let pressure: f64 = (0..count)
        .map(|i| {
            let radius = inner + (f64::from(i) + 0.5) * step;
            let ratio = radius * radius / (radius * radius - gain);
            2.0 * 0.4 * (ratio - 1.0 / ratio) / radius * step
        })
        .sum();
    assert!((pressure / 0.45 - 1.0).abs() < 2e-3, "{pressure}");
}

#[test]
fn a_ball_is_flattened_on_a_plate() {
    // The ball touches the plate where its round shape takes it.
    let results = solve(
        "
        [geometry]
        axisymmetric
        [sketch]
        a = point 0, -1
        b = point 1, -1
        c = point 1, 0
        d = point 0.1, 0
        o = point 0, 0
        low = point 0, 1e-6
        side = point 1, 1.000001
        top = point 0, 1.000001
        near = point 0.1, 0.005013562893380
        below = line a, b
        right = line b, c
        far = line c, d
        face = line d, o
        axis = line o, a
        tip = arc top, low, near
        round = arc top, near, side
        lid = line side, top
        middle = line top, low
        plate = domain below, right, far, face, axis
        ball = domain tip, round, lid, middle
        [mesh]
        size = 0.1
        [mesh.curves]
        face = 0.004
        tip = 0.004
        [material.steel]
        youngs_modulus = 2e11
        poisson_ratio = 0.3
        [solid]
        [solid.below]
        fixed
        [solid.lid]
        displacement = 0, -0.004
        [solid.tip]
        contact_with = face
        [results]
        force = integral(tip): contact_pressure
        moment = integral(tip): contact_pressure*r^2
        pressure = max(tip): contact_pressure
        stress = at(0, 0): -szz
        ",
    );
    // Contact of two elastic bodies, a ball with a radius of 1 m and a plane.
    let (force, moment) = (results[0].1, results[1].1);
    let compliance = 2.0 * (1.0 - 0.3 * 0.3) / 2e11;
    let radius = (0.75 * force * compliance).cbrt();
    let pressure = 1.5 * force / (PI * radius * radius);
    assert!(((2.5 * moment / force).sqrt() / radius - 1.0).abs() < 0.02);
    check(&results, "pressure", pressure, 0.02);
    check(&results, "stress", pressure, 0.02);
}

#[test]
fn a_ball_scatters_waves() {
    let results = oscillate(
        "
        [parameters]
        k = 1.5                # radians per radius of the ball
        permittivity = 4
        light = 299792458
        near = 1.5
        far = 3.3
        [geometry]
        shapes = ball, inside, outside
        [shape.whole]
        sphere = 0, 0, 0, 1
        [shape.quarter]
        box = 0, 0, -2, 2, 2, 2
        [shape.ball]
        intersection = whole, quarter
        size = 0.16
        [shape.inside]
        box = 0, 0, -near, near, near, near
        size = 0.6
        [shape.outside]
        box = 0, 0, -far, far, far, far
        [mesh]
        size = 0.7
        [material.glass]
        domains = ball
        relative_permittivity = permittivity
        [material.air]
        domains = inside, outside
        [waves]
        [waves.outside]
        absorbing
        [waves.symmetry]
        boundaries = quarter_x_min, inside_x_min, outside_x_min
        conductor
        # The unknown is the scattered wave. A plane wave of 1 V/m along z causes it.
        [waves.ball]
        current_density = k*light*8.8541878128e-12*(permittivity - 1), 0, 0
        phase = 90 - k*z*180/pi
        [study]
        frequency = k*light/(2*pi)
        [results]
        power = integral(ball/inside): Sx*x + Sy*y + Sz*z
        ",
    );
    // Power scattered by the whole ball compared to what meets its cross section.
    let incoming = PI / (2.0 * 376.730_313);
    let exact = 4.231_488 * incoming / 4.0;
    let [mean, ..] = results[0].1;
    println!("{mean} instead of {exact}");
    assert!((mean / exact - 1.0).abs() < 0.01);
}

#[test]
fn ice_melts_from_a_warm_wall() {
    let model = |study: &str| {
        format!(
            "
            [geometry]
            interval = 0, 0.02
            [mesh]
            divisions = 50
            [material.ice]
            conductivity = 0.6
            density = 1000
            heat_capacity = 4200
            latent_heat = 334e3
            melting_range = 0, 0.4
            [heat]
            initial = 0
            [heat.x_min]
            temperature = 20
            [study]
            end = 600
            {study}
            [results]
            front = integral: melted
            taken = integral: 1000*(4200*T + 334e3*melted)
            "
        )
    };
    // Neumann's solution for a sharp melting point.
    let results = solve(&model("tolerance = 3e-3"));
    check(&results, "front", 6.31455e-3, 5e-3);
    check(&results, "taken", 2.36917e6, 5e-3);
    // Steps that skip the range of temperatures miss no heat.
    let results = solve(&model("step = 60"));
    check(&results, "taken", 2.36917e6, 0.05);
    // Far below the melting point, nothing but rounding errors melts.
    let cold = "
        [geometry]
        rectangle = 0, 0, 0.04, 0.03
        [mesh]
        divisions = 40, 30
        [material.wax]
        conductivity = 0.2
        density = 800
        heat_capacity = 2200
        latent_heat = 200e3
        melting_range = 42, 46
        [heat]
        initial = 25
        [heat.y_min]
        flux = 1e3
        [study]
        end = 1
        [results]
        mean = average: T
        melted = max: melted
        ";
    let results = solve(cold);
    let rise = 1e3 / (0.03 * 800.0 * 2200.0);
    check(&results, "mean", 25.0 + rise, 1e-6);
    assert!(results[1].1.abs() < 1e-9);
}

#[test]
fn damped_oscillators_follow_the_theory() {
    let model = |material: &str, conditions: &str, study: &str| {
        format!(
            "
            [geometry]
            interval = 0, 1
            [mesh]
            divisions = 12
            [material.steel]
            youngs_modulus = 2e11
            poisson_ratio = 0
            density = 8000
            {material}
            [solid]
            inertia
            {conditions}
            [study]
            {study}
            [results]
            u = at(1): ux
            "
        )
    };
    let amplitude = |text: &str| {
        let mut simulation = Simulation::new(text, Path::new(""), &[]).unwrap();
        let (solutions, _) = simulation.run(None, |_| ()).unwrap();
        let oscillation = solutions[0].oscillation.as_ref().unwrap();
        match simulation.oscillating_results(oscillation).unwrap()[0].1 {
            OscillatingResult::Wave { amplitude, .. } => amplitude,
            _ => panic!("not a wave"),
        }
    };
    // A bar at its resonance, where only the losses limit the amplitude.
    let force = "[solid.x_min]\nfixed\n[solid.x_max]\nforce = 1e5";
    let value = amplitude(&model("loss_factor = 0.02", force, "frequency = 1250"));
    assert!((value / 2.02667e-5 - 1.0).abs() < 1e-4, "{value}");
    let time = 0.02 / (2.0 * PI * 1250.0);
    let material = format!("stiffness_damping = {time}");
    let same = amplitude(&model(&material, force, "frequency = 1250"));
    assert!((same / value - 1.0).abs() < 1e-9);

    // A rigid body on a spring and a damper.
    let mount = "[solid.x_min]\nspring = 1e7\ndamper = 2e4\n[solid.x_max]\nforce = 100";
    let value = amplitude(&model("", mount, "frequency = 5"));
    let omega = 2.0 * PI * 5.0;
    let expected = 100.0 / (1e7 - 8000.0 * omega * omega).hypot(2e4 * omega);
    assert!((value / expected - 1.0).abs() < 1e-3, "{value} {expected}");

    // It swings and comes to rest.
    let start = "initial = 1e-3\n[solid.x_min]\nspring = 1e7";
    let study = "end = 0.5\ntolerance = 1e-5";
    let results = solve(&model("mass_damping = 4", start, study));
    let omega = (1e7_f64 / 8000.0 - 4.0).sqrt();
    let phase = 0.5 * omega;
    let expected = 1e-3 * (-1.0_f64).exp() * (phase.cos() + 2.0 / omega * phase.sin());
    assert!(
        (results[0].1 - expected).abs() < 5e-6,
        "{results:?} {expected}"
    );
}

#[test]
fn glass_reflects_a_part_of_a_pulse() {
    // The pulse passes 1 m of air and 1 m of glass at half the speed.
    let model = |end: f64| {
        format!(
            "
            [geometry]
            interval = 0, 2
            [domains]
            air = 0, 1
            glass = 1, 2
            [mesh]
            divisions = 60
            [material.air]
            domains = air
            [material.glass]
            domains = glass
            relative_permittivity = 4
            [waves]
            [waves.x_min]
            open
            incoming = exp(-((t - 1.5e-9)/0.5e-9)^2)
            [waves.x_max]
            open
            [study]
            end = {end}
            tolerance = 1e-4
            [results]
            front = at(0.5): Ey
            back = at(1.5): Ey
            flux = at(0.5): Sx
            energy = integral: wave_energy
            "
        )
    };
    let light = 299_792_458.0;
    let impedance = 376.730_313;
    let results = solve(&model(1.5e-9 + 0.5 / light));
    check(&results, "front", 1.0, 5e-3);
    check(&results, "flux", 1.0 / impedance, 0.01);
    let results = solve(&model(1.5e-9 + 1.5 / light));
    check(&results, "front", -1.0 / 3.0, 0.01);
    check(&results, "flux", -1.0 / 9.0 / impedance, 0.02);
    let results = solve(&model(1.5e-9 + 2.0 / light));
    check(&results, "back", 2.0 / 3.0, 0.01);
    // Everything leaves.
    let results = solve(&model(1.5e-8));
    assert!(results[3].1 < 1e-18, "{}", results[3].1);
}

#[test]
fn layers_absorb_pulses_of_all_directions() {
    // A short current near one corner, with planes of symmetry on two sides and layers on
    // the others. Its mean is zero, so it leaves no charges behind.
    let energy = |geometry: &str, waves: &str, end: f64| {
        let results = solve(&format!(
            "
            [geometry]
            {geometry}
            [material.air]
            [functions]
            pulse(x, y, t) = exp(-(x^2 + y^2)/0.15^2 - ((t - 2.5e-9)/1.2e-9)^2)*sin(2e9*(t - 2.5e-9))
            [waves]
            typical_size = 1
            {waves}
            [waves.rest]
            absorbing
            [study]
            end = {end}
            tolerance = 2e-3
            [results]
            energy = integral(air): wave_energy
            "
        ));
        results[0].1
    };
    let line = "interval = 0, 0.9\n[domains]\nair = 0, 0.6\n[mesh]\n\
                divisions = 12";
    let square = "rectangle = 0, 0, 0.9, 0.9\n[domains]\nair = 0, 0, 0.6, 0.6\n\
                  [mesh]\ndivisions = 9, 9";
    let turned = square.replace("[domains]", "axisymmetric\n[domains]");
    let across = "[waves.air]\ncurrent_density = pulse(x, y, t)";
    let along = "polarization = in_plane\n[waves.air]\ncurrent_density = 0, pulse(x, y, t)";
    let on_a_line = "[waves.air]\ncurrent_density = pulse(x, 0, t)";
    for (geometry, waves, limit) in [
        (line, on_a_line, 1e-6),
        (square, across, 1e-3),
        (square, along, 1e-3),
        (&turned, &across.replace("(x, y", "(r - 0.3, z"), 1e-3),
        (&turned, &along.replace("(x, y", "(r, z"), 1e-3),
    ] {
        let left = energy(geometry, waves, 1.6e-8) / energy(geometry, waves, 3.5e-9);
        println!("{left} below {limit}");
        assert!(left < limit, "{geometry}: {left}");
    }
}

#[test]
fn pulses_cross_a_plane_at_an_angle() {
    let wave = "g(t - (0.8*x + 0.6*y)/299792458)";
    let results = solve(&format!(
        "
        [geometry]
        rectangle = 0, 0, 1, 1
        [mesh]
        divisions = 8, 8
        [functions]
        g(t) = exp(-((t - 3e-9)/1e-9)^2)
        [waves]
        polarization = in_plane
        [waves.all]
        boundaries = x_min, x_max, y_min, y_max
        open
        direction = 0.8, 0.6
        incoming = -0.6*{wave}, 0.8*{wave}
        [study]
        end = 4e-9
        tolerance = 1e-3
        [results]
        error = integral: (Ex + 0.6*{wave})^2 + (Ey - 0.8*{wave})^2
        magnetic_error = integral: (376.730313*Hz - {wave})^2
        size = integral: {wave}^2
        "
    ));
    for error in [results[0].1, results[1].1] {
        assert!((error / results[2].1).sqrt() < 0.03, "{results:?}");
    }
}

#[test]
fn pulses_heat_a_cavity() {
    // After the source, the field energy that is lost becomes heat.
    let results = solve(
        "
        [geometry]
        box = 0, 0, 0, 1, 0.8, 0.5
        [mesh]
        divisions = 2, 2, 1
        [material.air]
        electrical_conductivity = 5e-4
        density = 1
        heat_capacity = 1
        conductivity = 1
        [waves]
        [waves.walls]
        boundaries = x_min, x_max, y_min, y_max, z_min, z_max
        conductor
        [waves.source]
        domains = domain_1
        current_density = 0, 0, exp(-((t - 2e-9)/0.6e-9)^2)*sin(pi*x)*sin(pi*y/0.8)
        [heat]
        [global.work]
        [global.work.source]
        domains = domain_1
        integral = -Ez*exp(-((t - 2e-9)/0.6e-9)^2)*sin(pi*x)*sin(pi*y/0.8)
        [study]
        end = 6e-9
        tolerance = 5e-4
        [results]
        balance = integral: wave_energy + T
        work = average: work
        ",
    );
    check(&results, "balance", results[1].1, 0.02);
}

#[test]
fn the_mesh_follows_a_pulse() {
    // The source belongs to a pulse of 1 K with a width of 0.05 that moves along x.
    let model = |refinement: &str| {
        format!(
            "
            [geometry]
            rectangle = 0, 0, 2, 0.5
            [mesh]
            divisions = 8, 2
            [material.a]
            conductivity = 0.01
            density = 1
            heat_capacity = 1
            [functions]
            d(x, t) = x - 0.4 - t
            pulse(x, y, t) = exp(-(d(x, t)^2 + (y - 0.25)^2)/0.0025)
            [heat]
            initial = pulse(x, y, 0)
            source = pulse(x, y, t)*(800*d(x, t) + 16 - 6400*(d(x, t)^2 + (y - 0.25)^2))
            [study]
            end = 1.2
            step = 0.005
            {refinement}
            [results]
            peak = max: T
            behind = at(0.4, 0.25): T
            error = integral: (T - pulse(x, y, t))^2
            size = integral: pulse(x, y, t)^2
            "
        )
    };
    let text = model("[refinement]\nsteps = 6\ntolerance = 0.1");
    let mut simulation = Simulation::new(&text, Path::new(""), &[]).unwrap();
    let (solutions, report) = simulation.run(None, |_| ()).unwrap();
    let cells = simulation.problem().mesh().cell_count();
    // The same accuracy would take 8192 cells of equal size.
    assert!(cells < 1500, "{cells}");
    assert!((4..40).contains(&report.meshes), "{}", report.meshes);
    assert_eq!(report.steps, 240);
    let results = simulation.results(&solutions[0].state).unwrap();
    check(&results, "peak", 1.0, 0.01);
    let value = |name: &str| results.iter().find(|(n, _)| n == name).unwrap().1;
    assert!(value("behind").abs() < 1e-3);
    let error = (value("error") / value("size")).sqrt();
    assert!(error < 0.01, "{error}");

    // A field that is still tiny needs no fine mesh if its typical size is known.
    let start = |typical: &str| {
        let text = "
            [geometry]
            interval = 0, 1
            [mesh]
            divisions = 10
            [heat]
            source = 1e-6*exp(-((x - 0.5)/0.01)^2)
            [material.a]
            conductivity = 1
            density = 1
            heat_capacity = 1
            [study]
            end = 0.01
            [refinement]
            steps = 8
            tolerance = 0.02";
        let text = text.replace("[heat]", &format!("[heat]\n{typical}"));
        let mut simulation = Simulation::new(&text, Path::new(""), &[]).unwrap();
        simulation.run(None, |_| ()).unwrap();
        simulation.problem().mesh().cell_count()
    };
    assert_eq!(start("typical_size = 1"), 10);
    assert!(start("") > 20);

    let missing = model("[refinement]\nsteps = 6");
    let error = Simulation::new(&missing, Path::new(""), &[]).err().unwrap();
    assert!(error.to_string().contains("tolerance"), "{error}");
}

#[test]
fn the_mesh_follows_shocks() {
    let text = "
        [geometry]
        interval = 0, 1
        [mesh]
        divisions = 50
        [functions]
        left(x) = (1 - tanh((x - 0.5)/1e-6))/2
        [gas]
        order = 0
        heat_capacity_ratio = 1.4
        gas_constant = 1
        initial = 0.125 + 0.875*left(x), 0, 0.1 + 0.9*left(x)
        [study]
        end = 0.2
        [refinement]
        steps = 6
        tolerance = 2e-3
        [results]
        mass = integral: rho
        pressure = at(0.75): p
        speed = at(0.75): vx
        before_contact = at(0.6): rho
        behind_shock = at(0.8): rho
        ahead = at(0.87): rho
        ";
    let mut simulation = Simulation::new(text, Path::new(""), &[]).unwrap();
    let (solutions, _) = simulation.run(None, |_| ()).unwrap();
    let cells = simulation.problem().mesh().cell_count();
    assert!((60..1500).contains(&cells), "{cells}");
    let results = simulation.results(&solutions[0].state).unwrap();
    // Exact values of this common test.
    check(&results, "mass", 0.5625, 1e-4);
    check(&results, "pressure", 0.30313, 0.01);
    check(&results, "speed", 0.92745, 0.01);
    check(&results, "before_contact", 0.42632, 0.01);
    check(&results, "behind_shock", 0.26557, 0.01);
    check(&results, "ahead", 0.125, 0.01);
}

#[test]
fn finer_meshes_come_only_where_they_help() {
    // A wave enters through cells that are too large for it. Its errors remain in the
    // solution and must not cause finer and finer meshes.
    let text = "
        [geometry]
        rectangle = 0, 0, 2, 0.2
        [mesh]
        divisions = 16, 2
        [functions]
        pulse(t) = exp(-((t - 1.2e-9)/0.3e-9)^2)
        [material.air]
        [waves]
        typical_size = 1
        [waves.x_min]
        open
        incoming = pulse(t)
        [waves.x_max]
        open
        [study]
        end = 5e-9
        tolerance = 3e-3
        [refinement]
        steps = 7
        tolerance = 0.1
        [results]
        square = integral: Ez^2
        ";
    let mut simulation = Simulation::new(text, Path::new(""), &[]).unwrap();
    let (solutions, report) = simulation.run(None, |_| ()).unwrap();
    // The mesh follows the wave with 9 meshes. It takes 14 if useless ones are not avoided.
    assert!(report.meshes < 12, "{}", report.meshes);
    let results = simulation.results(&solutions[0].state).unwrap();
    let length = 299_792_458.0 * 0.3e-9 * (PI / 2.0).sqrt();
    check(&results, "square", 0.2 * length, 0.06);
}

#[test]
fn refinement_works_for_oscillations_and_modes() {
    let model = |study: &str, results: &str| {
        format!(
            "
            [geometry]
            rectangle = 0, 0, 1, 0.5
            [mesh]
            divisions = 4, 2
            [material.air]
            density = 1.2
            sound_speed = 340
            [sound]
            {study}
            [refinement]
            steps = 4
            {results}"
        )
    };
    let text = model(
        "[sound.x_min]
        pressure = 1
        [study]
        frequency = 100",
        "[results]
        end = at(1, 0.2): p",
    );
    let mut simulation = Simulation::new(&text, Path::new(""), &[]).unwrap();
    let before = simulation.problem().dof_count();
    let (solutions, _) = simulation.run(None, |_| ()).unwrap();
    assert!(simulation.problem().dof_count() > 2 * before);
    let oscillation = solutions[0].oscillation.as_ref().unwrap();
    let results = simulation.oscillating_results(oscillation).unwrap();
    let OscillatingResult::Wave { amplitude, .. } = results[0].1 else {
        panic!("not a wave");
    };
    let expected = 1.0 / (2.0 * PI * 100.0 / 340.0).cos().abs();
    assert!((amplitude / expected - 1.0).abs() < 1e-3, "{amplitude}");

    let text = model("[study]\nmodes = 3\nnear_frequency = 100", "");
    let mut simulation = Simulation::new(&text, Path::new(""), &[]).unwrap();
    let (solutions, _) = simulation.run(None, |_| ()).unwrap();
    let frequencies: Vec<f64> = solutions.iter().filter_map(|s| s.frequency).collect();
    assert!(
        frequencies.iter().any(|f| (f / 170.0 - 1.0).abs() < 1e-5),
        "{frequencies:?}"
    );
}

#[test]
fn electrodes_attract_until_they_snap() {
    // A block on a soft foundation above an electrode, just below the voltage at which
    // no equilibrium exists any more.
    let permittivity = 8.854_187_812_8e-12;
    let (gap, stiffness): (f64, f64) = (2e-6, 1e6 / 2e-4);
    let limit = (8.0 * stiffness * gap.powi(3) / (27.0 * permittivity)).sqrt();
    let model = |voltage: f64| {
        format!(
            "
            [geometry]
            rectangle = 0, 0, 2e-5, 2.02e-4
            [domains]
            air = 0, 0, 2e-5, 2e-6
            block = 0, 2e-6, 2e-5, 2.02e-4
            [mesh]
            divisions = 2, 101
            [material.air]
            domains = air
            relative_permittivity = 1
            [material.block]
            domains = block
            youngs_modulus = 1e6
            poisson_ratio = 0
            [electric]
            kind = static
            domains = air
            [electric.y_min]
            potential = {voltage}
            [electric.air/block]
            potential = 0
            [solid]
            domains = block
            field_forces
            [solid.y_max]
            fixed
            [solid.sides]
            boundaries = x_min, x_max
            displacement = 0, free
            [moving_mesh]
            domains = air
            [moving_mesh.sides]
            boundaries = x_min, x_max
            displacement = 0, free
            [results]
            movement = average(air/block): -uy
            charge = reaction(y_min): V
            field = max(air): E
            area = integral(air): 1"
        )
    };
    let voltage = 0.95 * limit;
    let results = solve(&model(voltage));
    let mut movement: f64 = 0.0;
    for _ in 0..2000 {
        let field = voltage / (gap - movement);
        movement = 0.5 * permittivity * field.powi(2) / stiffness;
    }
    let left = gap - movement;
    check(&results, "movement", movement, 1e-4);
    check(&results, "field", voltage / left, 1e-4);
    check(
        &results,
        "charge",
        permittivity * voltage / left * 2e-5,
        1e-4,
    );
    check(&results, "area", left * 2e-5, 1e-4);
    let mut simulation = Simulation::new(&model(1.02 * limit), Path::new(""), &[]).unwrap();
    assert!(simulation.run(None, |_| ()).is_err());
}

#[test]
fn electric_fields_squeeze_soft_films() {
    let results = solve(
        "
        [geometry]
        rectangle = 0, 0, 1e-3, 1e-4
        [mesh]
        divisions = 5, 2
        [material.film]
        youngs_modulus = 1e6
        poisson_ratio = 0.4
        relative_permittivity = 3
        [electric]
        kind = static
        [electric.y_min]
        potential = 0
        [electric.y_max]
        potential = 4000
        [solid]
        large_deformation
        field_forces
        [solid.x_min]
        displacement = 0, free
        [solid.y_min]
        displacement = free, 0
        [results]
        wider = max: ux/1e-3
        thinner = min: uy/1e-4
        field = average: E
        charge = reaction(y_max): V
        height = integral(x_max): 1",
    );
    let value = |name: &str| results.iter().find(|(n, _)| n == name).unwrap().1;
    let (wide, thin) = (1.0 + value("wider"), 1.0 + value("thinner"));
    // The stress of the material balances that of the field in both directions.
    let field = 4000.0 / (thin * 1e-4);
    let permittivity = 3.0 * 8.854_187_812_8e-12;
    let squeeze = 0.5 * permittivity * field * field;
    let (shear, lame) = (1e6 / 2.8, 0.4e6 / (1.4 * 0.2));
    let volume = wide * thin;
    let stress = |stretch: f64| (shear * stretch * stretch + lame * volume.ln() - shear) / volume;
    assert!((stress(wide) / squeeze - 1.0).abs() < 1e-4);
    assert!((stress(thin) / squeeze + 1.0).abs() < 1e-4);
    check(&results, "field", field, 1e-6);
    check(&results, "charge", permittivity * field * wide * 1e-3, 1e-6);
    check(&results, "height", thin * 1e-4, 1e-6);
}

#[test]
fn heat_and_substances_in_a_growing_region() {
    // The exact solution does not care about the moving mesh.
    let results = solve(
        "
        [geometry]
        rectangle = 0, 0, 1, 0.2
        [mesh]
        divisions = 5, 1
        [material.a]
        conductivity = 0.1
        density = 1
        heat_capacity = 1
        diffusivity = 0.1
        [heat]
        initial = x^2
        [heat.x_min]
        temperature = 0.2*t
        [heat.x_max]
        flux = 0.2*x
        [species]
        names = c
        initial = 1
        [species.x_max]
        inflow = 0.1
        [moving_mesh]
        [moving_mesh.x_max]
        displacement = 0.5*t, 0
        [moving_mesh.sides]
        boundaries = y_min, y_max
        displacement = free, 0
        [study]
        end = 1
        [results]
        right = at(1, 0.1): T
        middle = at(0.6, 0.1): T
        flux = at(0.6, 0.1): qx",
    );
    check(&results, "right", 1.5_f64.powi(2) + 0.2, 1e-6);
    check(&results, "middle", 0.9_f64.powi(2) + 0.2, 1e-6);
    check(&results, "flux", -0.2 * 0.9, 1e-6);

    // A channel that opens draws in fluid, which brings its heat along.
    let results = solve(
        "
        [geometry]
        rectangle = 0, 0, 1, 0.2
        [mesh]
        divisions = 10, 3
        [material.a]
        conductivity = 0.001
        density = 1
        viscosity = 0.1
        heat_capacity = 1
        [flow]
        [flow.x_min]
        velocity = 0, free
        [flow.y_min]
        velocity = free, 0
        [flow.y_max]
        velocity = free, 0.1
        [heat]
        initial = 1
        [moving_mesh]
        [moving_mesh.y_max]
        displacement = 0, 0.1*t
        [moving_mesh.sides]
        boundaries = x_min, x_max
        displacement = 0, free
        [study]
        end = 1
        [results]
        heat = integral: T
        hottest = max: T
        coldest = min: T
        inflow = integral(x_max): -vx",
    );
    check(&results, "heat", 0.3, 1e-6);
    check(&results, "hottest", 1.0, 1e-6);
    check(&results, "coldest", 1.0, 1e-6);
    check(&results, "inflow", 0.1, 1e-4);
}

#[test]
fn electrodes_belong_to_circuits() {
    // A conductor of 0.2 ohms with a source, and a pickup on its side.
    let results = solve(
        "
        [geometry]
        rectangle = 0, 0, 2, 1
        [mesh]
        divisions = 8, 4
        [material.a]
        electrical_conductivity = 10
        [electric]
        kind = currents
        [electric.x_min]
        circuit = 12, 0.3
        [electric.x_max]
        potential = 0
        [results]
        v = average(x_min): V
        i = reaction(x_min): V
        ",
    );
    check(&results, "i", 24.0, 1e-9);
    check(&results, "v", 4.8, 1e-9);

    // A metal disc in the middle that is not connected.
    let results = solve(
        "
        [geometry]
        [sketch]
        a = point 0, 0
        b = point 2, 0
        c = point 2, 1
        d = point 0, 1
        bottom = line a, b
        right = line b, c
        top = line c, d
        left = line d, a
        disc = circle 1, 0.5, 0.3
        plate = domain bottom, right, top, left; disc
        [mesh]
        size = 0.1
        [material.a]
        electrical_conductivity = 10
        [electric]
        kind = currents
        [electric.left]
        current = 15
        [electric.right]
        potential = 1
        [electric.disc]
        floating
        [results]
        v = average(left): V
        i = reaction(right): V
        low = at(0.7, 0.5): V
        high = at(1.3, 0.5): V
        ",
    );
    check(&results, "i", -15.0, 1e-9);
    let [voltage, low, high] =
        ["v", "low", "high"].map(|name| results.iter().find(|(n, _)| n == name).unwrap().1);
    // The curved cells follow the disc closely, but not exactly.
    assert!((high - low).abs() < 1e-5, "{low} {high}");
    assert!(
        (low - (voltage + 1.0) / 2.0).abs() < 1e-3,
        "{low} {voltage}"
    );
    // Metal conducts better than the plate, whose resistance would be 0.2.
    assert!(voltage > 2.0 && voltage < 4.0, "{voltage}");
}

#[test]
fn charged_cylinders_have_a_potential() {
    let results = solve(
        "
        [geometry]
        [sketch]
        outer = circle 0, 0, 0.03
        inner = circle 0, 0, 0.01
        gap = domain outer; inner
        [mesh]
        size = 0.003
        [material.a]
        relative_permittivity = 2
        [electric]
        kind = static
        [electric.inner]
        charge = 1e-9
        [electric.outer]
        potential = 0
        [results]
        v = average(inner): V
        q = reaction(outer): V
        ",
    );
    let permittivity = 2.0 * 8.854_187_8e-12;
    let expected = 1e-9 * 3f64.ln() / (2.0 * std::f64::consts::PI * permittivity);
    check(&results, "v", expected, 1e-4);
    check(&results, "q", -1e-9, 1e-6);
}

#[test]
fn slow_flow_through_an_array_of_cylinders() {
    // By Sangani and Acrivos, the drag is 51.53 times viscosity and mean velocity if the cylinders
    // fill 20 % of the space.
    let model = |geometry: &str, force: &str, size: f64, more: &str| {
        format!(
            "
            [geometry]
            {geometry}
            [sketch]
            a = point -0.5, -0.5
            b = point 0.5, -0.5
            c = point 0.5, 0.5
            d = point -0.5, 0.5
            south = line a, b
            east = line b, c
            north = line c, d
            west = line d, a
            cylinder = circle 0, 0, sqrt(0.2/pi)
            fluid = domain south, east, north, west; cylinder
            [mesh]
            size = {size}
            [material.f]
            density = 1e-3
            viscosity = 1
            [flow]
            force = {force}
            zero_pressure_at = {more}
            [flow.cylinder]
            wall
            [periodic.x]
            boundaries = west, east
            [periodic.y]
            boundaries = south, north
            "
        )
    };
    let results = solve(&format!(
        "{}
        [results]
        flux = integral: vx
        ",
        model("", "1, 0", 0.05, "0.5, 0.5")
    ));
    check(&results, "flux", 1.0 / 51.53, 1e-3);

    // The same in three dimensions, repeated in all of them.
    let results = solve(&format!(
        "{}
        [periodic.z]
        boundaries = bottom, top
        [results]
        flux = integral: vx/0.2
        ",
        model("extrude = 0.2", "1, 0, 0", 0.1, "0.5, 0.5, 0")
    ));
    check(&results, "flux", 1.0 / 51.53, 1e-2);
}

/// A square with a circle in it, whose sides are periodic.
const PERIODIC_SQUARE: &str = "
    [sketch]
    a = point 0, 0
    b = point side, 0
    c = point side, side
    d = point 0, side
    south = line a, b
    east = line b, c
    north = line c, d
    west = line d, a
    hole = circle side/2, side/2, 0.3*side
    outer = domain south, east, north, west; hole
    inner = domain hole
    [periodic.x]
    boundaries = west, east
    [periodic.y]
    boundaries = south, north
    ";

#[test]
fn currents_repeat_in_all_directions() {
    // The field of a current in the shape of an oblique wave: B^2 = 1/(3k^2) on average.
    let results = solve(&format!(
        "
        [parameters]
        side = 1
        wave = sin(2*pi*(x + y + z))/(4e-7*pi)
        [geometry]
        extrude = side
        {PERIODIC_SQUARE}
        [periodic.z]
        boundaries = bottom, top
        [mesh]
        size = 0.35
        [refinement]
        steps = 1
        [magnetic]
        [magnetic.all]
        domains = outer, inner
        current_density = wave, -wave, 0
        [study]
        linear_solver = iterative
        [results]
        square = integral: B^2
        "
    ));
    check(&results, "square", 1.0 / (12.0 * PI * PI), 0.02);
}

#[test]
fn currents_in_a_core_shield_its_inside() {
    // A long coil around a conductor, with air between them.
    let solve = |frequency: f64| {
        solve(&format!(
            "
        [geometry]
        extrude = 0.15
        [sketch]
        a = point -1, -1
        b = point 1, -1
        c = point 1, 1
        d = point -1, 1
        side = line a, b, c, d, a
        outside = circle 0, 0, 0.6
        inside = circle 0, 0, 0.4
        surface = circle 0, 0, 0.25
        air = domain side; outside
        coil = domain outside; inside
        gap = domain inside; surface
        core = domain surface
        [mesh]
        size = 0.3
        [material.air]
        domains = air, coil, gap
        [material.metal]
        domains = core
        electrical_conductivity = 1e6
        [magnetic]
        frequency = {frequency}
        [magnetic.coil]
        current_density = -1e6*y/sqrt(x^2 + y^2), 1e6*x/sqrt(x^2 + y^2), 0
        [results]
        heat = integral: induction_heating
        field = average(gap): B
        "
        ))
    };
    // The field in the core is H I0(k r)/I0(k R) with k^2 = i w. In powers of w R^2/4, with
    // the terms of I0 and those of its derivative by k r:
    let (radius, field): (f64, f64) = (0.25, 2e5);
    let rate = 2.0 * PI * 20.0 * 4e-7 * PI * 1e6;
    let ratio = rate * radius * radius / 4.0;
    let (mut center, mut slope) = ([0.0; 2], [0.0; 2]);
    let mut term = 1.0;
    for n in 0..20 {
        // Powers of i.
        let sign = if n % 4 < 2 { 1.0 } else { -1.0 };
        center[n % 2] += sign * term;
        slope[n % 2] += sign * term / (n + 1) as f64;
        term *= ratio / ((n + 1) * (n + 1)) as f64;
    }
    // Real part of i * slope / center.
    let share = (slope[0] * center[1] - slope[1] * center[0])
        / (center[0] * center[0] + center[1] * center[1]);
    let heat = PI * radius * field * field / 1e6 * rate * radius / 2.0 * share * 0.15;
    let results = solve(20.0);
    check(&results, "heat", heat, 0.01);
    // The field around the core does not depend on it, also if hardly any enters.
    check(&results, "field", 4e-7 * PI * field, 0.01);
    check(&solve(1e5), "field", 4e-7 * PI * field, 0.01);
}

#[test]
fn spheres_in_a_cubic_array_resist_a_flow() {
    // The spheres cross all sides of the cell, and the flow is oblique. They fill 1/8 of it.
    let radius = (3.0 / 32.0 / PI).cbrt();
    let (mut shapes, mut names) = (String::new(), Vec::new());
    for index in 0..27 {
        let steps = [index % 3, index / 3 % 3, index / 9].map(|i| f64::from(i) - 1.0);
        let center = [0, 1, 2].map(|i| [0.12, 0.9, 0.2][i] + steps[i]);
        let outside = center.map(|x| (-x).max(x - 1.0).max(0.0).powi(2));
        if outside.iter().sum::<f64>() < radius * radius {
            let [x, y, z] = center;
            let name = format!("ball_{index}");
            shapes += &format!("[shape.{name}]\nsphere = {x}, {y}, {z}, {radius}\n");
            names.push(name);
        }
    }
    let walls: Vec<String> = names.iter().map(|name| format!("{name}_surface")).collect();
    let results = solve(&format!(
        "
        [geometry]
        shapes = pores
        [shape.cell]
        box = 0, 0, 0, 1, 1, 1
        {shapes}
        [shape.pores]
        difference = cell, {}
        [mesh]
        size = 0.3
        [material.fluid]
        density = 0
        viscosity = 1
        [flow]
        zero_pressure_at = 0.5, 0.5, 0.5
        [flow.pores]
        force = 0.6, 0, 0.8
        [flow.walls]
        boundaries = {}
        wall
        [periodic.x]
        boundaries = cell_x_min, cell_x_max
        [periodic.y]
        boundaries = cell_y_min, cell_y_max
        [periodic.z]
        boundaries = cell_z_min, cell_z_max
        [results]
        speed = integral: 0.6*vx + 0.8*vz
        ",
        names.join(", "),
        walls.join(", "),
    ));
    // The drag compared to that of a single sphere (Zick and Homsy).
    let speed = 1.0 / (6.0 * PI * radius * 4.292);
    check(&results, "speed", speed, 0.01);
}

#[test]
fn a_gas_repeats_itself() {
    // Denser gas moves around once.
    let results = solve(
        "
        [geometry]
        interval = 0, 1
        [mesh]
        divisions = 40
        [gas]
        order = 1
        heat_capacity_ratio = 1.4
        gas_constant = 1
        initial = 1 + 0.2*sin(2*pi*x), 1, 1
        [periodic.x]
        boundaries = x_min, x_max
        [study]
        end = 1
        tolerance = 1e-5
        [results]
        mass = integral: rho
        wave = integral: (rho - 1)*sin(2*pi*x)
        ",
    );
    check(&results, "mass", 1.0, 1e-9);
    check(&results, "wave", 0.1, 0.01);

    // Friction dampens a shear flow, which is carried along.
    let results = solve(&format!(
        "
        [parameters]
        side = 1
        [geometry]
        {PERIODIC_SQUARE}
        [mesh]
        size = 0.06
        [material.gas]
        domains = outer, inner
        viscosity = 0.02
        conductivity = 0.1
        [gas]
        order = 1
        heat_capacity_ratio = 1.4
        gas_constant = 1
        initial = 1, 0.05*sin(2*pi*y), 0.3, 1
        [study]
        end = 1
        tolerance = 1e-5
        [results]
        wave = integral: rho*vx*sin(2*pi*(y - 0.3))
        "
    ));
    check(&results, "wave", 0.025 * (-0.08 * PI * PI).exp(), 0.01);
}

#[test]
fn a_wave_of_any_polarization_passes_a_periodic_pane() {
    for (order, size) in [(2, 0.1), (3, 0.15)] {
        let results = oscillate(&format!(
            "
        [parameters]
        side = 0.3
        [geometry]
        {PERIODIC_SQUARE}
        [layer.below]
        thickness = 0.2
        names = air_below
        [layer.pane]
        thickness = 0.15
        names = glass
        [layer.above]
        thickness = 0.2
        names = air_above
        [mesh]
        size = {size}
        [material.air]
        domains = air_below, air_above
        [material.glass]
        domains = glass
        relative_permittivity = 4
        [waves]
        order = {order}
        [waves.below_bottom]
        open
        incoming = 0.6, 0.8, 0
        [waves.above_top]
        open
        [study]
        frequency = {SPEED_OF_LIGHT}
        [results]
        x = average(above_top): Ex
        y = average(above_top): Ey
        "
        ));
        let transmission = 1.0 / (1.0 + 9.0 / 16.0 * (0.6 * PI).sin().powi(2));
        for (result, part) in results.iter().zip([0.6, 0.8]) {
            let ratio = result.1[1] / (part * transmission.sqrt());
            assert!((ratio - 1.0).abs() < 1e-3, "{result:?}");
        }
    }
}

#[test]
fn currents_carry_heat_in_thermoelectric_materials() {
    let model = |coefficient: &str, end: &str| {
        format!(
            "
            [geometry]
            interval = 0, 0.01
            [mesh]
            divisions = 20
            [material.telluride]
            conductivity = 1.5
            electrical_conductivity = 1e5
            seebeck_coefficient = {coefficient}
            [heat]
            initial = 300
            [heat.x_min]
            temperature = 280
            [heat.x_max]
            temperature = 320
            [electric]
            kind = currents
            [electric.x_min]
            {end}
            [electric.x_max]
            potential = 0
            [results]
            cold = reaction(x_min): T
            hot = reaction(x_max): T
            voltage = average(x_min): V
            "
        )
    };
    // A thermocouple.
    let results = solve(&model("2e-4", "floating"));
    check(&results, "voltage", 2e-4 * 40.0, 1e-9);
    // A cooler. The heat of the resistance leaves through both ends in equal parts.
    let current = 1e5;
    let results = solve(&model("2e-4", "current = 1e5"));
    let resistance = 0.01 / 1e5;
    let leak = 1.5 * 40.0 / 0.01;
    let loss = resistance * current * current;
    let carried = |temperature: f64| 2e-4 * temperature * current;
    check(&results, "cold", carried(280.0) - loss / 2.0 - leak, 1e-9);
    check(&results, "hot", -carried(320.0) - loss / 2.0 + leak, 1e-9);
    check(
        &results,
        "voltage",
        2e-4 * 40.0 + resistance * current,
        1e-9,
    );

    // If the coefficient changes with temperature, the energy is still complete.
    let results = solve(&model("1e-6*T - 1e-4", "current = 1e5"));
    let find = |name: &str| results.iter().find(|(n, _)| n == name).unwrap().1;
    let balance = find("cold") + find("hot") + find("voltage") * current;
    assert!(balance.abs() < 1e-6 * find("cold").abs(), "{balance}");
    // The integral of the coefficient over temperature adds to the resistance.
    let expected = 1e-6 * (320.0f64.powi(2) - 280.0f64.powi(2)) / 2.0 - 1e-4 * 40.0;
    check(&results, "voltage", expected + resistance * current, 1e-7);
}

fn find_best(text: &str) -> weakform_model::BestParameters {
    let optimization = weakform_model::read_optimization(text, &[]).unwrap();
    let best = optimization.unwrap().run(|parameters| {
        let mut simulation = Simulation::new(text, Path::new(""), parameters)?;
        let (solutions, _) = simulation.run(None, |_| ())?;
        weakform_model::plain_results(&simulation, &solutions)
    });
    best.unwrap_or_else(|e: weakform_model::ModelError| panic!("{e}"))
}

#[test]
fn optimization_finds_the_lightest_beam() {
    let best = find_best(
        "
        [parameters]
        width = 0.02
        height = 0.05
        [geometry]
        rectangle = 0, 0, 1, height
        [mesh]
        divisions = 20, 4
        [material.steel]
        youngs_modulus = 2e11
        poisson_ratio = 0
        [solid]
        out_of_plane = stress
        [solid.x_min]
        fixed
        [solid.x_max]
        force = 0, -2000/(width*height)
        [results]
        sag = average(x_max): -uy
        volume = integral: width
        [optimization]
        minimize = 7850*volume
        tolerance = 1e-4
        [optimization.variables]
        width = 0.01, 0.1
        height = 0.02, 0.4
        [optimization.limits]
        sag = 1e-3
        ",
    );
    assert!(best.has_converged && best.meets_limits);
    // High beams are the best, so the width is the smallest possible one. The shear
    // adds 0.6 (height/length)^2 to the sag.
    let expected = {
        let mut height: f64 = 0.15;
        for _ in 0..20 {
            let shear = 1.0 + 0.6 * height * height;
            height = (4.0 * 2000.0 / (2e11 * 0.01 * 1e-3) * shear).cbrt();
        }
        height
    };
    check(&best.parameters, "width", 0.01, 1e-3);
    check(&best.parameters, "height", expected, 2e-3);
}

#[test]
fn optimization_fits_measured_temperatures() {
    // The heat flows through a wall and into air.
    let text = "
        [parameters]
        k = 5
        h = 20
        [geometry]
        interval = 0, 0.1
        [mesh]
        divisions = 5
        [material.m]
        conductivity = k
        [heat]
        [heat.x_min]
        flux = 1000
        [heat.x_max]
        convection = h, 300
        [results]
        inside = at(0): T
        outside = at(0.1): T
        [optimization]
        tolerance = 1e-4
        [optimization.variables]
        k = 1, 50
        h = 5, 100
        [optimization.targets]
        inside = 330, 0.1
        outside = 320, 0.1
        ";
    let best = find_best(text);
    check(&best.parameters, "k", 10.0, 1e-3);
    check(&best.parameters, "h", 50.0, 1e-3);
    // From the derivatives of k = 100/(inside - outside) and h = 1000/(outside - 300).
    let deviations = best.deviations.unwrap();
    assert!(
        (deviations[0] - 0.1 * 2f64.sqrt()).abs() < 3e-3,
        "{deviations:?}"
    );
    assert!((deviations[1] - 0.25).abs() < 5e-3, "{deviations:?}");
}

/// The heat between black or gray surfaces at 1000 K and 300 K.
fn black_exchange() -> f64 {
    5.670_374_419e-8 * (1000f64.powi(4) - 300f64.powi(4))
}

const GRAY_GAP: &str = "
    [material.m]
    conductivity = 1e6
    [heat]
    initial = 500
    [heat.hot]
    temperature = 1000
    [heat.cold]
    temperature = 300
    [radiation.gap]
    boundaries = inside, outside
    [radiation.gap.inside]
    emissivity = 0.8
    [radiation.gap.outside]
    emissivity = 0.5
    [results]
    hot = reaction(hot): T
    cold = reaction(cold): T
    ";

#[test]
fn heat_radiates_between_cylinders_and_spheres() {
    let cylinders = "
        [geometry]
        [sketch]
        cold = circle 0, 0, 0.12
        outside = circle 0, 0, 0.1
        inside = circle 0, 0, 0.05
        hot = circle 0, 0, 0.03
        outer = domain cold; outside
        inner = domain inside; hot
        [mesh]
        size = 0.01
        ";
    let results = solve(&format!("{cylinders}{GRAY_GAP}"));
    let resistance = |ratio: f64| 1.0 / 0.8 + ratio * (1.0 / 0.5 - 1.0);
    let expected = std::f64::consts::TAU * 0.05 * black_exchange() / resistance(0.5);
    check(&results, "hot", expected, 1e-3);
    check(&results, "cold", -expected, 1e-3);

    let spheres = "
        [geometry]
        axisymmetric
        [sketch]
        m = point 0, 0
        a1 = point 0, -0.12
        a2 = point 0, -0.1
        a3 = point 0, -0.05
        a4 = point 0, -0.03
        b1 = point 0, 0.12
        b2 = point 0, 0.1
        b3 = point 0, 0.05
        b4 = point 0, 0.03
        cold = arc m, a1, b1
        outside = arc m, a2, b2
        inside = arc m, a3, b3
        hot = arc m, a4, b4
        x1 = line a1, a2
        x2 = line b1, b2
        x3 = line a3, a4
        x4 = line b3, b4
        outer = domain cold, x2, outside, x1
        inner = domain inside, x4, hot, x3
        [mesh]
        size = 0.012
        ";
    let results = solve(&format!("{spheres}{GRAY_GAP}"));
    let area = 4.0 * std::f64::consts::PI * 0.05 * 0.05;
    let expected = area * black_exchange() / resistance(0.25);
    check(&results, "hot", expected, 2e-3);
    check(&results, "cold", -expected, 2e-3);
}

#[test]
fn heat_radiates_across_a_cube() {
    // The other sides are insulated. As they emit all that they receive in random
    // directions, a random walk of 2 million rays tells that 0.53657 of them arrive.
    let results = solve(
        "
        [geometry]
        box = 0, 0, 0, 1, 1, 1
        [mesh]
        divisions = 6, 6, 6
        [material.m]
        conductivity = 1e-6
        [heat]
        initial = 500
        [heat.z_max]
        temperature = 1000
        [heat.z_min]
        temperature = 300
        [radiation.inside]
        domains = domain_1
        boundaries = x_min, x_max, y_min, y_max, z_min, z_max
        emissivity = 1
        [results]
        hot = reaction(z_max): T
        cold = reaction(z_min): T
        ",
    );
    // The error halves with the size of the mesh, due to the jump at the edges.
    check(&results, "hot", 0.53657 * black_exchange(), 4e-2);
    let hot = results.iter().find(|(name, _)| name == "hot").unwrap().1;
    check(&results, "cold", -hot, 1e-6);
}

#[test]
fn heat_radiates_into_the_surroundings() {
    // Two endless strips of width 1 at a distance of 1, of which one is a mirror image.
    // They see 0.414 of each other. The edges of the strip only see the surroundings.
    let results = solve(
        "
        [geometry]
        rectangle = 0, 0, 1, 0.05
        [mesh]
        divisions = 20, 1
        [material.m]
        conductivity = 1e6
        [heat]
        initial = 500
        [heat.y_min]
        temperature = 1000
        [radiation.outside]
        boundaries = y_max, x_min, x_max
        emissivity = 0.7
        surroundings = 300
        mirror_y = 0.55
        [results]
        q = reaction(y_min): T
        ",
    );
    let view = 2f64.sqrt() - 1.0;
    let leaving = 0.7 / (1.0 - 0.3 * view);
    let expected = (0.7 / 0.3 * (1.0 - leaving) + 0.1 * 0.7) * black_exchange();
    check(&results, "q", expected, 1e-3);

    // Without surroundings, the space must be closed.
    let text = "
        [geometry]
        rectangle = 0, 0, 1, 1
        [mesh]
        divisions = 4, 4
        [material.m]
        conductivity = 1
        [heat]
        [radiation.inside]
        domains = domain_1
        boundaries = x_min, x_max
        emissivity = 1
        ";
    let error = Simulation::new(text, Path::new(""), &[]).err().unwrap();
    assert!(error.to_string().contains("surroundings"), "{error}");
}

#[test]
fn plates_radiate_less_as_they_move_apart() {
    let results = solve(
        "
        [geometry]
        [sketch]
        a = point 0, 0
        b = point 1, 0
        c = point 1, 0.1
        d = point 0, 0.1
        e = point 0, 0.6
        f = point 1, 0.6
        g = point 1, 0.7
        h = point 0, 0.7
        l1 = line a, b
        l2 = line b, c
        low = line c, d
        l4 = line d, a
        up = line e, f
        u2 = line f, g
        top = line g, h
        u4 = line h, e
        lower = domain l1, l2, low, l4
        upper = domain up, u2, top, u4
        [mesh]
        size = 0.1
        [material.steel]
        youngs_modulus = 1e9
        poisson_ratio = 0.3
        conductivity = 1e6
        density = 1
        heat_capacity = 1
        [solid]
        large_deformation
        [solid.l1]
        fixed
        [solid.top]
        displacement = 0, t
        [heat]
        initial = 300
        [heat.l1]
        temperature = 1000
        [heat.top]
        temperature = 10
        [radiation.gap]
        boundaries = low, up
        emissivity = 1
        surroundings = 1
        [study]
        end = 1
        step = 0.25
        [results]
        q = reaction(top): T
        ",
    );
    // Their distance grows from 0.5 to 1.5.
    let view = f64::hypot(1.0, 1.5) - 1.5;
    let expected = -view * 5.670_374_419e-8 * (1e12 - 1e4);
    check(&results, "q", expected, 1e-4);
}

#[test]
fn a_rod_grows_until_it_radiates_all_heat() {
    // A long rod in a cold shell expands with its temperature, which depends on its surface.
    let results = solve(
        "
        [geometry]
        [sketch]
        core = circle 0, 0, 1
        inside = circle 0, 0, 2
        outside = circle 0, 0, 2.2
        rod = domain core
        shell = domain outside; inside
        [mesh]
        size = 0.3
        [material.steel]
        domains = shell
        youngs_modulus = 1e9
        poisson_ratio = 0.3
        conductivity = 1e5
        [material.rod]
        domains = rod
        youngs_modulus = 1e9
        poisson_ratio = 0.3
        conductivity = 1e5
        expansion = 2e-4
        [solid]
        large_deformation
        reference_temperature = 300
        [solid.outside]
        fixed
        [solid.inside]
        fixed
        [solid.core]
        spring = 1
        [heat]
        initial = 300
        [heat.rod]
        source = 1e4
        [heat.outside]
        temperature = 300
        [radiation.gap]
        boundaries = core, inside
        [radiation.gap.core]
        emissivity = 0.8
        [radiation.gap.inside]
        emissivity = 0.5
        [results]
        T = average(core): T
        grown = average(core): sqrt((x+ux)^2+(y+uy)^2)
        ",
    );
    // Without stress at the surface, but held along the axis.
    let radius = |t: f64| {
        let free = 1.0 + 2e-4 * (t - 300.0);
        let [shear, lame] = [1.0 / 2.6, 0.3 / (1.3 * 0.4)];
        bisect([1.0, 2.0], |r| {
            shear * ((r / free).powi(2) - 1.0) + lame * (r * r / free.powi(3)).ln()
        })
    };
    let temperature = bisect([300.0, 1000.0], |t| {
        let r = radius(t);
        let resistance = 1.0 / 0.8 + r / 2.0 * (1.0 / 0.5 - 1.0);
        let radiated = 5.670_374_419e-8 * (t.powi(4) - 300_f64.powi(4)) * 2.0 * PI * r / resistance;
        radiated - 1e4 * PI * r * r
    });
    check(&results, "T", temperature, 1e-3);
    check(&results, "grown", radius(temperature), 1e-4);
}

/// Where a function that rises becomes zero.
fn bisect([mut low, mut high]: [f64; 2], function: impl Fn(f64) -> f64) -> f64 {
    for _ in 0..60 {
        let middle = 0.5 * (low + high);
        if function(middle) < 0.0 {
            low = middle;
        } else {
            high = middle;
        }
    }
    low
}

#[test]
fn magnetic_fields_enter_plates_in_one_dimension() {
    // Half of a plate between currents on its surfaces that oscillate.
    let (conductivity, frequency) = (5e7, 50.0);
    let results = solve(&format!(
        "
        [geometry]
        interval = 0, 0.02
        [mesh]
        divisions = 40
        [material.copper]
        electrical_conductivity = {conductivity}
        [magnetic]
        frequency = {frequency}
        [magnetic.x_min]
        insulated
        [magnetic.x_max]
        current_density = 1000
        [results]
        surface = at(0.02): sqrt(Hy^2 + Hy_im^2)
        middle = at(0): sqrt(Hy^2 + Hy_im^2)
        heat = integral: induction_heating
        "
    ));
    // The potential vanishes in the middle, so the field is H = 1000 cosh(kx)/cosh(kL)
    // with k = (1 + i)/depth, and |cosh((1 + i)s)|^2 = cosh(s)^2 - sin(s)^2.
    let permeability = 4e-7 * std::f64::consts::PI;
    let depth = 1.0 / (std::f64::consts::PI * frequency * conductivity * permeability).sqrt();
    let s = 0.02 / depth;
    let size = (s.cosh().powi(2) - s.sin().powi(2)).sqrt();
    check(&results, "surface", 1000.0, 1e-4);
    check(&results, "middle", 1000.0 / size, 1e-4);
    let losses = 1000f64.powi(2) / (2.0 * conductivity * depth)
        * ((2.0 * s).sinh() - (2.0 * s).sin())
        / ((2.0 * s).cosh() + (2.0 * s).cos());
    check(&results, "heat", losses, 1e-4);
}

/// A bar with a resistance of 0.2 in series with a coil and a capacitor.
fn resonant_circuit(study: &str) -> String {
    format!(
        "
        [geometry]
        rectangle = 0, 0, 2, 1
        [mesh]
        divisions = 4, 2
        [material.a]
        electrical_conductivity = 10
        [electric]
        kind = currents
        [electric.x_min]
        current = current
        [electric.x_max]
        potential = 0
        [global.current]
        storage = 1e-3
        source = 10 - capacitor
        [global.current.x_min]
        average = -V
        [global.capacitor]
        storage = 1e-3
        source = current
        [study]
        {study}
        [results]
        current = average: current
        capacitor = average: capacitor
        reactance = capacitor/current
        "
    )
}

#[test]
fn circuits_oscillate() {
    let results = solve(&resonant_circuit("end = 5e-3\ntolerance = 1e-5"));
    let (damping, time) = (0.2 / 2e-3, 5e-3);
    let frequency = (1e6f64 - damping * damping).sqrt();
    let decay = (-damping * time).exp();
    let (sin, cos) = (frequency * time).sin_cos();
    check(&results, "current", 1e4 / frequency * decay * sin, 3e-3);
    let voltage = 10.0 * (1.0 - decay * (cos + damping / frequency * sin));
    check(&results, "capacitor", voltage, 3e-3);

    let results = oscillate(&resonant_circuit("frequency = 200"));
    let frequency = std::f64::consts::TAU * 200.0;
    let reactance = frequency * 1e-3 - 1.0 / (frequency * 1e-3);
    let expected = 10.0 / 0.2f64.hypot(reactance);
    let amplitude = results[0].1[1];
    assert!((amplitude / expected - 1.0).abs() < 1e-9, "{amplitude}");
    let ratio = results[2].1[0];
    assert!((ratio * frequency * 1e-3 - 1.0).abs() < 1e-9, "{ratio}");
}

/// The solid comes first, but only the fluid knows the friction.
#[test]
fn friction_is_known_from_both_sides_of_a_wall() {
    let results = solve(
        "
        [geometry]
        rectangle = 0, -0.5, 2, 1
        [domains]
        body = 0, -0.5, 2, 0
        fluid = 0, 0, 2, 1
        [mesh]
        divisions = 4, 6
        [material.water]
        domains = fluid
        density = 1
        viscosity = 3
        [flow]
        domains = fluid
        [flow.body/fluid]
        wall
        [flow.y_max]
        velocity = 1, 0
        [flow.ends]
        boundaries = x_min, x_max
        velocity = y, 0
        [results]
        drag = integral(body/fluid): friction_x
        ",
    );
    check(&results, "drag", 6.0, 1e-9);
}

#[test]
fn controllers_reach_their_target() {
    let results = solve(
        "
        [geometry]
        box = 0, 0, 0, 1, 1, 1
        [mesh]
        divisions = 2, 2, 2
        [material.a]
        conductivity = 1
        [heat]
        [heat.x_min]
        flux = power
        [heat.x_max]
        convection = 5, 300
        [global.power]
        [global.power.x_min]
        average = 350 - T
        [results]
        power = average: power
        reached = average(x_min): T
        ",
    );
    check(&results, "power", 50.0 / 1.2, 1e-9);
    check(&results, "reached", 350.0, 1e-9);
}

#[test]
fn drawings_become_planar_and_solid_parts() {
    let text = std::fs::read_to_string("../../examples/link.model").unwrap();
    let directory = Path::new("../../examples");
    let run = |text: &str| {
        let mut simulation = Simulation::new(text, directory, &[]).unwrap();
        let (solutions, _) = simulation.run(None, |_| {}).unwrap();
        simulation.results(&solutions[0].state).unwrap()
    };
    let text = text.split("[plot.link_stress]").next().unwrap();
    check(&run(text), "support", -2e6, 1e-4);
    // The same part as a solid takes the whole force.
    let solid = text
        .replace("dxf = link.dxf", "dxf = link.dxf\nextrude = thickness")
        .replace("size = 0.003", "size = 0.006")
        .replace("_hole = 0.001", "_hole = 0.004")
        .replace("out_of_plane = stress", "");
    check(&run(&solid), "support", -10e3, 1e-3);
}

#[test]
fn thin_films_conduct_heat_and_currents() {
    let results = solve(
        "[geometry]
         box = 0, 0, 0, 0.1, 0.02, 0.002
         [mesh]
         divisions = 10, 4, 2
         [material.board]
         conductivity = 0.3
         electrical_conductivity = 1e-3
         [film.trace]
         boundaries = z_max
         thickness = 35e-6
         conductivity = 400
         electrical_conductivity = 5.8e7
         [electric]
         kind = currents
         [electric.x_min]
         potential = 0.01
         [electric.x_max]
         potential = 0
         [heat]
         [heat.x_min]
         temperature = 0
         [heat.x_max]
         temperature = 0
         [results]
         i = reaction(x_min): V
         p = reaction(x_min): T
         tmax = max: T",
    );
    let sheet = 5.8e7 * 35e-6;
    let current = (sheet * 0.02 + 1e-3 * 0.02 * 0.002) * 0.01 / 0.1;
    check(&results, "i", current, 1e-6);
    // Half of the power leaves at each end.
    check(&results, "p", -current * 0.01 / 2.0, 1e-6);
    let along = 400.0 * 35e-6 * 0.02 + 0.3 * 0.02 * 0.002;
    check(&results, "tmax", current * 0.01 * 0.1 / 8.0 / along, 1e-3);

    let results = solve(
        "[geometry]
         box = 0, 0, 0, 0.01, 0.01, 0.001
         [mesh]
         divisions = 2, 2, 2
         [material.a]
         conductivity = 100
         density = 1000
         heat_capacity = 1000
         [film.f]
         boundaries = z_max
         thickness = 1e-4
         conductivity = 100
         density = 8000
         heat_capacity = 500
         source = 1e9
         [heat]
         [study]
         end = 1
         [results]
         t = average: T",
    );
    check(&results, "t", 1e5 / (1e3 + 4e2), 2e-3);
}

#[test]
fn thin_films_stretch_far() {
    // A balloon on a very soft lining grows by a fifth.
    let stretch = 1.2_f64;
    let pressure = 2.0 * 1e-3 * 1e6 / 0.7 * (stretch.powi(2) - 1.0) / 2.0 / (stretch * 0.1);
    let results = solve(&format!(
        "[geometry]
         axisymmetric
         [sketch]
         o = point 0, 0
         a = point 0.09, 0
         b = point 0.1, 0
         c = point 0, 0.1
         d = point 0, 0.09
         lower = line a, b
         outer = arc o, b, c
         left = line c, d
         inner = arc o, a, d
         ring = domain lower, outer, left, inner
         [mesh]
         size = 0.005
         [material.a]
         youngs_modulus = 1
         poisson_ratio = 0
         [film.f]
         boundaries = outer
         thickness = 1e-3
         youngs_modulus = 1e6
         poisson_ratio = 0.3
         [solid]
         large_deformation
         [solid.lower]
         displacement = free, 0
         [solid.outer]
         pressure = {}
         [results]
         u = average(outer): ur*nr + uz*nz
         s = average(outer): f_von_mises",
        -pressure
    ));
    check(&results, "u", 0.02, 1e-3);
    // The film is thinner now.
    let stress = pressure * stretch * 0.1 / 2.0 / (1e-3 / stretch.powi(2));
    check(&results, "s", stress, 1e-3);

    // A trace on a strip that is pulled becomes longer and thinner.
    for (switch, movement) in [
        (
            "large_deformation",
            "[solid]
             large_deformation
             [solid.x_min]
             displacement = 0, 0
             [solid.x_max]
             displacement = 0.05, 0
             [solid.sides]
             boundaries = y_min, y_max
             displacement = free, 0",
        ),
        (
            "moving_mesh",
            "[moving_mesh]
             [moving_mesh.edge]
             boundaries = x_min, x_max, y_min, y_max
             displacement = x/2, 0",
        ),
    ] {
        let results = solve(&format!(
            "[geometry]
             rectangle = 0, 0, 0.1, 0.002
             [mesh]
             divisions = 10, 2
             [material.strip]
             youngs_modulus = 1e6
             poisson_ratio = 0
             conductivity = 0.3
             electrical_conductivity = 1e-3
             [film.trace]
             boundaries = y_max
             thickness = 35e-6
             conductivity = 400
             electrical_conductivity = 5.8e7
             {movement}
             [electric]
             kind = currents
             [electric.x_min]
             potential = 0.01
             [electric.x_max]
             potential = 0
             [heat]
             [heat.ends]
             boundaries = x_min, x_max
             temperature = 0
             [results]
             i = reaction(x_min): V
             p = reaction(x_min): T"
        ));
        println!("{switch}");
        let film = 5.8e7 * 35e-6 / 1.5_f64.powi(2);
        let current = (film + 1e-3 * 0.002 / 1.5) * 0.01 / 0.1;
        check(&results, "i", current, 1e-6);
        check(&results, "p", -current * 0.01 / 2.0, 1e-6);
    }
}

#[test]
fn thin_films_carry_loads() {
    // A balloon with a soft lining.
    let results = solve(
        "[geometry]
         revolve = 90
         [sketch]
         o = point 0, 0
         a = point 0.09, 0
         b = point 0.1, 0
         c = point 0, 0.1
         d = point 0, 0.09
         lower = line a, b
         outer = arc o, b, c
         left = line c, d
         inner = arc o, a, d
         ring = domain lower, outer, left, inner
         [mesh]
         size = 0.02
         [material.a]
         youngs_modulus = 1e3
         poisson_ratio = 0
         [film.f]
         boundaries = outer
         thickness = 1e-3
         youngs_modulus = 2e11
         poisson_ratio = 0.3
         [solid]
         [solid.lower]
         displacement = free, free, 0
         [solid.start]
         displacement = free, 0, free
         [solid.end]
         displacement = 0, free, free
         [solid.outer]
         pressure = -1e5
         [results]
         u = average(outer): ux*nx + uy*ny + uz*nz
         s = average(outer): f_von_mises",
    );
    let stress = 1e5 * 0.1 / 2e-3;
    check(&results, "s", stress, 1e-3);
    check(&results, "u", stress * 0.7 / 2e11 * 0.1, 1e-3);

    // A coating under tension bends a wafer according to Stoney.
    let results = solve(
        "[geometry]
         rectangle = 0, 0, 0.02, 0.0005
         axisymmetric
         [mesh]
         divisions = 80, 4
         [material.wafer]
         youngs_modulus = 170e9
         poisson_ratio = 0.28
         [film.metal]
         boundaries = y_max
         thickness = 1e-7
         youngs_modulus = 70e9
         poisson_ratio = 0.3
         prestress = 200e6
         [solid]
         [solid.x_max]
         displacement = free, 0
         [results]
         w = max: abs(uz)
         s = average(y_max): metal_von_mises",
    );
    let curvature = 6.0 * 200e6 * 1e-7 * (1.0 - 0.28) / (170e9 * 0.0005f64.powi(2));
    check(&results, "w", curvature * 0.02f64.powi(2) / 2.0, 2e-3);
}

#[test]
fn parts_of_boundaries_have_names() {
    let text = |parts: &str| {
        format!(
            "[geometry]\nrectangle = 0, 0, 1, 1\n[mesh]\ndivisions = 4, 2\n[domains]\n\
             left = 0, 0, 0.25, 1\n[boundaries]\n{parts}\n[material.all]\nconductivity = 1\n\
             [heat]\n[heat.hot]\nflux = 1\n[heat.y_max]\ntemperature = 0\n\
             [results]\nq = reaction(y_max): T"
        )
    };
    check(&solve(&text("hot = y_min of left")), "q", -0.25, 1e-9);
    check(
        &solve(&text("hot = y_min, x_min of left")),
        "q",
        -1.25,
        1e-9,
    );
    // The new name replaces that of the whole boundary.
    check(&solve(&text("hot = x_min of left")), "q", -1.0, 1e-9);
    // The sides and the top, as the bottom has a name already.
    let outer = "bottom = y_min of left\nhot = all of left";
    check(&solve(&text(outer)), "q", -1.25, 1e-9);
    for wrong in [
        "hot = y_min",
        "hot = x_max of left",
        "hot = x_min of left\nmore = x_min of left",
        "left = y_min of left",
    ] {
        assert!(
            Simulation::new(&text(wrong), Path::new(""), &[]).is_err(),
            "{wrong}"
        );
    }
}

#[test]
fn thin_plates_bend_without_locking() {
    let (e, nu) = (2e11, 0.3);
    for (thickness, load) in [(1e-3, 1.0), (0.2, 1e7)] {
        let results = solve(&format!(
            "[geometry]\n[sketch]\nrim = circle 0, 0, 1\nd = domain rim\n[mesh]\nsize = 0.2\n\
             [material.steel]\nyoungs_modulus = {e}\npoisson_ratio = {nu}\n\
             [plate]\nthickness = {thickness}\nload = {load}\n[plate.rim]\nclamped\n\
             [results]\nw = max: w\nr = reaction(rim): w"
        ));
        let stiffness = e * f64::powi(thickness, 3) / 12.0 / (1.0 - nu * nu);
        let shear = e / 2.0 / (1.0 + nu) * 5.0 / 6.0 * thickness;
        let exact = load / 64.0 / stiffness + load / 4.0 / shear;
        check(&results, "w", exact, 3e-3);
        check(&results, "r", -load * std::f64::consts::PI, 1e-3);
    }
    let square = |rest: &str| {
        format!(
            "[geometry]\nrectangle = 0, 0, 1, 1\n[mesh]\ndivisions = 16, 16\n\
             [material.steel]\nyoungs_modulus = {e}\npoisson_ratio = {nu}\ndensity = 7800\n\
             [plate]\nthickness = 0.005\n{rest}\n[plate.rim]\n\
             boundaries = x_min, x_max, y_min, y_max\nsupported\n"
        )
    };
    let stiffness = e * 0.005f64.powi(3) / 12.0 / (1.0 - nu * nu);
    let results = solve(&format!("{}[results]\nw = max: w", square("load = 100")));
    check(&results, "w", 0.00406235 * 100.0 / stiffness, 1e-3);

    let mut simulation = Simulation::new(
        &format!("{}[study]\nmodes = 3", square("")),
        Path::new(""),
        &[],
    )
    .unwrap();
    let (modes, _) = simulation.run(None, |_| ()).unwrap();
    for (mode, waves) in modes.iter().zip([2.0, 5.0, 5.0]) {
        let pi = std::f64::consts::PI;
        let expected = waves * pi / 2.0 * (stiffness / (7800.0 * 0.005)).sqrt();
        assert!((mode.frequency.unwrap() / expected - 1.0).abs() < 2e-3);
    }
}

#[test]
fn beams_bend_and_buckle() {
    let beam = |rest: &str| {
        solve(&format!(
            "[geometry]\ninterval = 0, 2\n[mesh]\ndivisions = 20\n\
             [material.steel]\nyoungs_modulus = 2e11\npoisson_ratio = 0.3\n\
             expansion = 1e-5\n[beam]\nwidth = 0.02\nheight = 0.05\n{rest}\n\
             [results]\ntop = max: w\nlow = min: w\nend = average(x_min): M"
        ))
    };
    let bending = 2e11 * 0.02 * 0.05f64.powi(3) / 12.0;
    let shear = 5.0 / 6.0 * 2e11 / 2.6 * 0.02 * 0.05;
    let results = beam("[beam.x_min]\nclamped\n[beam.x_max]\nforce = 100");
    check(&results, "top", 800.0 / 3.0 / bending + 200.0 / shear, 1e-4);
    check(&results, "end", 200.0, 1e-3);
    let results = beam("[beam.x_min]\nclamped\n[beam.x_max]\nmoment = -100");
    check(&results, "low", -200.0 / bending, 1e-6);
    let results = beam("temperature_difference = 30\n[beam.x_min]\nclamped");
    check(&results, "low", -1e-5 * 30.0 / 0.05 * 2.0, 1e-6);
    // Half of the critical force doubles the deflection.
    let critical = std::f64::consts::PI.powi(2) * bending / 4.0;
    let ends = "[beam.x_min]\nsupported\n[beam.x_max]\nsupported";
    let results = beam(&format!("load = 50\ntension = {}\n{ends}", -critical / 2.0));
    let without = 5.0 * 50.0 * 16.0 / 384.0 / bending;
    check(&results, "top", 2.0 * without, 1e-2);
}

#[test]
fn large_deflections_stretch_plates_and_beams() {
    let plate = |load: f64, extra: &str| {
        format!(
            "[geometry]\n[sketch]\nrim = circle 0, 0, 1\nd = domain rim\n[mesh]\nsize = 0.12\n\
             [material.steel]\nyoungs_modulus = 2e11\npoisson_ratio = 0.3\n{extra}\n\
             [plate]\nthickness = 0.01\nload = {load}\nlarge_deflection\n[plate.rim]\nclamped\n\
             [results]\nw = max: w"
        )
    };
    let solid = "[solid]\nout_of_plane = stress\n[solid.rim]\ndisplacement = 0, 0";
    // From the ordinary differential equations of round plates, solved separately. Without
    // stretching, the deflection would be 0.001706 and 0.01706.
    check(&solve(&plate(2e3, solid)), "w", 1.680_34e-3, 2e-3);
    check(&solve(&plate(2e4, solid)), "w", 1.051_96e-2, 2e-3);
    assert!(Simulation::new(&plate(2e3, ""), Path::new(""), &[]).is_err());

    // A slender beam is pushed together until it buckles. Its length then hardly changes.
    let text = "[geometry]\ninterval = 0, 2\n[mesh]\ndivisions = 40\n[parameters]\nd = 0\n\
        [material.steel]\nyoungs_modulus = 2e11\npoisson_ratio = 0.3\n\
        [solid]\nout_of_plane = stress\n[solid.x_min]\ndisplacement = 0\n\
        [solid.x_max]\ndisplacement = -d\n\
        [beam]\nwidth = 0.02\nheight = 0.02\nlarge_deflection\nload = 2\n\
        [beam.x_min]\nsupported\n[beam.x_max]\nsupported\n\
        [sweep]\nd = 0, 0.0001, 0.00015, 0.0002, 0.0003, 0.0005, 0.001, 0.003\n\
        [results]\nw = max: w\ns = average: sxx";
    let mut state = None;
    let mut results = Vec::new();
    for d in [0.0, 1e-4, 1.5e-4, 2e-4, 3e-4, 5e-4, 1e-3, 3e-3] {
        let mut simulation = Simulation::new(text, Path::new(""), &[("d".to_string(), d)]).unwrap();
        let (solutions, _) = simulation.run(state.as_ref(), |_| ()).unwrap();
        let last = &solutions.last().unwrap().state;
        results = simulation.results(last).unwrap();
        state = Some(last.clone());
    }
    let pi = std::f64::consts::PI;
    let critical = 2e11 * (pi * 0.02 / 2.0).powi(2) / 12.0;
    let bent = 3e-3 - critical / 2e11 * 2.0;
    check(&results, "w", (bent * 8.0).sqrt() / pi, 1e-3);
    check(&results, "s", -critical, 5e-3);
}

#[test]
fn tables_and_functions_describe_materials() {
    let text = |table: &str, functions: &str| {
        format!(
            "[geometry]\ninterval = 0, 1\n[mesh]\ndivisions = 40\n[parameters]\nk0 = 5\n\
             [table.k]\n{table}\n[functions]\n{functions}\n[material.m]\n\
             conductivity = flow(T, 0.5)\n[heat]\n[heat.x_min]\ntemperature = 0\n\
             [heat.x_max]\ntemperature = 200\n[results]\nq = reaction(x_max): T"
        )
    };
    let points = "x = 0, 100, 200\ny = 2*k0, 20, 40\ninterpolation = linear";
    let functions = "twice(a) = 2*a\nflow(T, s) = twice(k(T))*s";
    check(&solve(&text(points, functions)), "q", 4500.0, 1e-4);
    for (table, functions) in [
        ("x = 0, 100\ny = 1", functions),
        ("x = 100, 0\ny = 1, 2", functions),
        ("file = missing.csv", functions),
        (points, "flow(T, s) = k(T, s)"),
        (points, "flow(T) = k(T)"),
        (points, "flow = k(T)"),
        (points, "flow(a, s) = T"),
    ] {
        let model = Simulation::new(&text(table, functions), Path::new(""), &[]);
        assert!(model.is_err(), "{table} {functions}");
    }

    let directory = std::env::temp_dir().join(format!("weakform-table-{}", std::process::id()));
    std::fs::create_dir_all(&directory).unwrap();
    let content = "T;unused;k\n0;1;10\n100;1;20\n\n200;1;40\n";
    std::fs::write(directory.join("k.csv"), content).unwrap();
    let file = "file = k.csv\ncolumns = 1, 3\ninterpolation = linear";
    let mut simulation = Simulation::new(&text(file, functions), &directory, &[]).unwrap();
    std::fs::remove_dir_all(&directory).unwrap();
    let (solutions, _) = simulation.run(None, |_| ()).unwrap();
    let results = simulation.results(&solutions[0].state).unwrap();
    check(&results, "q", 4500.0, 1e-4);
}

#[test]
fn solids_creep_under_lasting_loads() {
    let bar = |dimension: usize, condition: &str| {
        let (shape, divisions, sides, free) = match dimension {
            1 => ("interval = 0, 1", "2", "", ""),
            2 => (
                "rectangle = 0, 0, 1, 0.2",
                "2, 1",
                "[solid.y_min]\ndisplacement = free, 0\n",
                ", free",
            ),
            _ => (
                "box = 0, 0, 0, 1, 0.2, 0.2",
                "2, 1, 1",
                "[solid.y_min]\ndisplacement = free, 0, free\n\
                 [solid.z_min]\ndisplacement = free, free, 0\n",
                ", free, free",
            ),
        };
        let stress = if dimension < 3 {
            "out_of_plane = stress"
        } else {
            ""
        };
        solve(&format!(
            "[geometry]\n{shape}\n[mesh]\ndivisions = {divisions}\n[material.m]\n\
             youngs_modulus = 1e11\npoisson_ratio = 0.3\ncreep_rate = 1e-28*von_mises^3\n\
             [solid]\ncreep\n{stress}\n[solid.x_min]\ndisplacement = 0{free}\n{sides}\
             [solid.x_max]\n{condition}\n[study]\nend = 100\ntolerance = 1e-4\n\
             [results]\nu = average(x_max): ux\ns = average(x_max): sxx"
        ))
    };
    for (dimension, zeros) in [(1, ""), (2, ", 0"), (3, ", 0, 0")] {
        let results = bar(dimension, &format!("force = 1e8{zeros}"));
        check(&results, "u", 1e8 / 1e11 + 1e-28 * 1e24 * 100.0, 1e-6);
    }
    // A stretched bar loses its stress.
    let expected = (1e8f64.powi(-2) + 2.0 * 1e11 * 1e-28 * 100.0).powf(-0.5);
    check(&bar(1, "displacement = 1e-3"), "s", expected, 3e-3);
    check(&bar(2, "displacement = 1e-3, free"), "s", expected, 3e-3);
}

#[test]
fn plastics_relax() {
    let shear = |study: &str| {
        format!(
            "[geometry]\nrectangle = 0, 0, 1, 1\n[mesh]\ndivisions = 2, 2\n[material.m]\n\
             youngs_modulus = 1e9\npoisson_ratio = 0.4\nrelaxation_fractions = 0.3, 0.5\n\
             relaxation_times = 1, 20\n[solid]\nrelaxation\n[solid.all]\n\
             boundaries = x_min, x_max, y_min, y_max\ndisplacement = 0.01*y, 0\n\
             [study]\n{study}\n[results]\ns = average: sxy"
        )
    };
    let initial = 0.01 * 1e9 / 2.8;
    let faded = 0.3 * (1.0 - f64::exp(-5.0)) + 0.5 * (1.0 - f64::exp(-0.25));
    let results = solve(&shear("end = 5\ntolerance = 1e-4"));
    check(&results, "s", initial * (1.0 - faded), 1e-3);

    // Losses in oscillations.
    let results = oscillate(&shear("frequency = 0.05"));
    let [_, amplitude, _] = results[0].1;
    let w = 0.1 * std::f64::consts::PI;
    let part = |g: f64, t: f64| {
        (
            g * (w * t).powi(2) / (1.0 + (w * t).powi(2)),
            g * w * t / (1.0 + (w * t).powi(2)),
        )
    };
    let (a, b) = (part(0.3, 1.0), part(0.5, 20.0));
    let expected = initial * (0.2 + a.0 + b.0).hypot(a.1 + b.1);
    assert!((amplitude / expected - 1.0).abs() < 1e-6);
}

#[test]
fn meshes_from_files_are_used() {
    // A square of 10 mm from two triangles.
    let content = "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$PhysicalNames\n3\n1 1 \"hot side\"\n\
                   1 2 \"cold\"\n2 3 \"plate\"\n$EndPhysicalNames\n$Nodes\n4\n1 0 0 0\n\
                   2 10 0 0\n3 10 10 0\n4 0 10 0\n$EndNodes\n$Elements\n4\n1 1 2 1 1 1 2\n\
                   2 1 2 2 3 3 4\n3 2 2 3 1 1 2 3\n4 2 2 3 1 1 3 4\n$EndElements\n";
    let directory = std::env::temp_dir().join(format!("weakform-msh-{}", std::process::id()));
    std::fs::create_dir_all(&directory).unwrap();
    std::fs::write(directory.join("square.msh"), content).unwrap();
    let run = |geometry: &str| {
        let text = format!(
            "[geometry]\nmsh = square.msh\nunit = 0.001\n{geometry}\n[material.plate]\n\
             conductivity = 2\n[heat]\n[heat.hot_side]\ntemperature = 10\n[heat.cold]\n\
             temperature = 0\n[results]\nq = reaction(hot_side): T"
        );
        let mut simulation = Simulation::new(&text, &directory, &[]).unwrap();
        let (solutions, _) = simulation.run(None, |_| ()).unwrap();
        simulation.results(&solutions[0].state).unwrap()
    };
    let planar = run("");
    let solid = run("extrude = 0.02");
    std::fs::remove_dir_all(&directory).unwrap();
    check(&planar, "q", 20.0, 1e-9);
    check(&solid, "q", 0.4, 1e-9);
}

#[test]
fn what_has_melted_flows_freely() {
    // Liquid next to a front that runs through the cells in the middle. The solid does not move,
    // and the liquid flows between it and the wall as between two plates.
    let results = solve(
        "
        [geometry]
        rectangle = 0, 0, 1, 1
        [mesh]
        divisions = 27, 2
        [material.wax]
        density = 1
        viscosity = 1 + 1e6*(1 - melted)
        conductivity = 1
        heat_capacity = 1
        latent_heat = 1
        melting_range = -0.001, 0.001
        [heat]
        [heat.x_min]
        temperature = 1
        [heat.x_max]
        temperature = -1
        [flow]
        force = 0, 1
        zero_pressure_at = 0, 0
        [flow.walls]
        boundaries = x_min, x_max
        wall
        [periodic.y]
        boundaries = y_min, y_max
        [results]
        fastest = at(0.25, 0.5): vy
        flux = integral: vy
        ",
    );
    check(&results, "fastest", 0.25 * 0.25 / 2.0, 0.1);
    check(&results, "flux", 0.5f64.powi(3) / 12.0, 0.15);
}

#[test]
fn melts_become_thinner_in_fast_flow() {
    // The last one creeps, with shear rates of about 1e-11 1/s.
    for (power, consistency) in [(1.0, 5.0), (0.4, 5.0), (1.5, 5.0), (0.4, 1e6)] {
        let viscosity = format!("{consistency}*max(shear_rate, 1e-15)^({power} - 1)");
        let results = solve(&format!(
            "[geometry]\nrectangle = 0, 0, 0.01, 0.02\naxisymmetric\n[mesh]\n\
             divisions = 24, 2\n[material.melt]\ndensity = 1000\n\
             viscosity = {viscosity}\n[flow]\n[flow.x_max]\nwall\n\
             [flow.y_min]\npressure = 200\nvelocity = 0, free\n[flow.y_max]\n\
             pressure = 0\nvelocity = 0, free\n[results]\nq = integral(y_max): vz\n\
             heat = integral: {viscosity}*shear_rate^2"
        ));
        let stress = 1e4 * 0.01 / 2.0 / consistency;
        let volume = std::f64::consts::PI * 0.01f64.powi(3) * power / (3.0 * power + 1.0);
        let flow = volume * f64::powf(stress, 1.0 / power);
        check(&results, "q", flow, 1e-4);
        check(&results, "heat", 200.0 * flow, 1e-4);
    }
}

#[test]
fn graphs_and_tables_show_a_sweep() {
    let directory = std::env::temp_dir().join(format!("weakform-graphs-{}", std::process::id()));
    std::fs::create_dir_all(&directory).unwrap();
    let model = |graph: &str| {
        let path = directory.display();
        format!(
            "
            [parameters]
            left = 1
            [geometry]
            interval = 0, 2
            [mesh]
            divisions = 4
            [material.a]
            conductivity = 1
            [heat]
            [heat.x_min]
            temperature = left
            [heat.x_max]
            temperature = 0
            [sweep]
            left = 1, 2, 3
            [results]
            middle = at(1): T
            [output]
            table = {path}/sweep.csv
            [graph.sweep]
            file = {path}/sweep.png
            {graph}
            [graph.line]
            file = {path}/line.png
            line = 0, 2
            values = T, x
            "
        )
    };
    let text = model("results = middle");
    let mut history = weakform_model::History::default();
    let mut last = None;
    for left in [1.0, 2.0, 3.0] {
        let overrides = [("left".to_owned(), left)];
        let mut simulation = Simulation::new(&text, Path::new(""), &overrides).unwrap();
        simulation.add_to_file_names(&format!("_{left}"));
        let (solutions, _) = simulation.run(None, |_| ()).unwrap();
        history.add(left, &simulation.results(&solutions[0].state).unwrap());
        last = Some(simulation);
    }
    last.unwrap().write_sweep("left", &history).unwrap();
    let table = std::fs::read_to_string(directory.join("sweep.csv")).unwrap();
    let rows: Vec<Vec<f64>> = table
        .lines()
        .skip(1)
        .map(|line| line.split(',').map(|x| x.parse().unwrap()).collect())
        .collect();
    assert_eq!(table.lines().next(), Some("left,middle"));
    assert_eq!(rows.len(), 3);
    for row in rows {
        assert!((row[1] - row[0] / 2.0).abs() < 1e-9);
    }
    for name in ["sweep.png", "line_1.png", "line_3.png"] {
        assert!(directory.join(name).exists(), "{name}");
    }
    std::fs::remove_dir_all(&directory).unwrap();

    for (graph, message) in [
        ("results = midle", "middle"),
        ("values = T", "line"),
        ("results = middle\nlogarithmic\nrange = 0, 1", "positive"),
    ] {
        let result = Simulation::new(&model(graph), Path::new(""), &[]);
        let error = result.err().unwrap().to_string();
        assert!(error.contains(message), "{error}");
    }
}

/// Heat flows from a ball to the outside through a shell around it.
#[test]
fn shapes_are_combined() {
    let results = solve(
        "
        [geometry]
        shapes = ball, shell
        [shape.core]
        sphere = 0, 0, 0, 0.5
        [shape.half_space]
        box = 0, -2, -2, 2, 2, 2
        [shape.ball]
        intersection = core, half_space
        [shape.shell]
        intersection = surroundings, half_space
        [shape.surroundings]
        sphere = 0, 0, 0, 1
        [mesh]
        size = 0.2
        [material.inside]
        domains = ball
        conductivity = 1
        [material.outside]
        domains = shell
        conductivity = 2
        [heat]
        [heat.ball]
        source = 3
        [heat.surroundings_surface]
        temperature = 0
        [results]
        volume = integral(ball): 1
        shell = integral(shell): 1
        contact = integral(ball/shell): 1
        center = at(0.001, 0, 0): T
        ",
    );
    let half_ball = |radius: f64| 2.0 * PI / 3.0 * radius.powi(3);
    check(&results, "volume", half_ball(0.5), 1e-3);
    check(&results, "shell", half_ball(1.0) - half_ball(0.5), 1e-3);
    check(&results, "contact", 0.5 * PI, 1e-3);
    // The flux is the radius within the ball, and falls with its square outside.
    let shell = 0.125 / 2.0 * (1.0 / 0.5 - 1.0);
    check(&results, "center", shell + 0.125, 2e-3);
}

#[test]
fn imported_shapes_are_placed() {
    let text = "
        [geometry]
        shapes = pegs, second, air
        [shape.pegs]
        step = ../weakform-step/tests/data/pegs.step
        size = 0.02
        [shape.second]
        copy = pegs
        turn = 0, 0, 1, 90
        move = 0.2, 0.1, 0.05
        [shape.air]
        box = -0.2, -0.2, -0.2, 0.4, 0.4, 0.3
        [material.any]
        conductivity = 1
        [heat]
        [heat.air_x_min]
        temperature = 0
        [results]
        first = integral(pegs_base_plate, pegs_peg_1): 1
        second = integral(second_base_plate, second_peg_1): 1
        x = integral(pegs_base_plate): x
        y = integral(pegs_base_plate): y
        turned = integral(second_base_plate): x
        plate = integral(second_base_plate): 1
        everything = integral: 1
        ";
    let results = solve(text);
    let get = |name: &str| results.iter().find(|(n, _)| n == name).unwrap().1;
    check(&results, "second", get("first"), 1e-5);
    check(&results, "turned", 0.2 * get("plate") - get("y"), 1e-5);
    check(&results, "everything", 0.6 * 0.6 * 0.5, 1e-9);

    for (old, new, line, message) in [
        ("pegs, second, air", "pegs, first", 3, "pegs, second, air"),
        ("pegs, second, air", "pegs, pegs", 3, "Duplicate body name"),
        ("copy = pegs", "copy = second", 8, "contains itself"),
        ("copy = pegs", "union = pegs", 8, "At least two"),
        ("copy = pegs", "", 7, "one of box"),
        ("0, 0, 1, 90", "0, 0, 0, 90", 9, "direction"),
        ("0.4, 0.4, 0.3", "-0.4, 0.4, 0.3", 12, "zero volume"),
        ("pegs, second, air", "pegs, air", 20, "second_base_plate"),
    ] {
        let text = text.replacen(old, new, 1);
        let Err(error) = Simulation::new(&text, Path::new(""), &[]) else {
            panic!("{new} is accepted");
        };
        assert_eq!(error.line, Some(line), "{new}: {error}");
        assert!(error.message.contains(message), "{new}: {error}");
    }
}

#[test]
fn a_rubber_ring_rolls_between_plates() {
    // The ring is loose at first, and its facets are much smaller than those of the plates.
    let results = solve(
        "
        [geometry]
        [sketch]
        a = point -2, -0.5
        b = point 2, -0.5
        c = point 2, 0
        d = point -2, 0
        e = point -3, 2.01
        f = point 1.5, 2.01
        g = point 1.5, 2.5
        h = point -3, 2.5
        ground = line a, b
        s1 = line b, c
        floor = line c, d
        s2 = line d, a
        face = line e, f
        s3 = line f, g
        handle = line g, h
        s4 = line h, e
        surface = circle 0, 1.005, 1
        base = domain ground, s1, floor, s2
        lid = domain face, s3, handle, s4
        ring = domain surface
        [mesh]
        size = 0.5
        [mesh.curves]
        surface = 0.09
        [material.rubber]
        domains = ring
        mooney_rivlin = 0.6e6, 0.1e6
        [material.metal]
        domains = base, lid
        youngs_modulus = 7e10
        poisson_ratio = 0.33
        [solid]
        large_deformation
        [solid.ground]
        fixed
        [solid.handle]
        displacement = max(0, t - 0.4)/0.6, -0.3*min(1, t/0.4)
        [solid.surface]
        contact_with = floor, face
        friction = 0.4
        [study]
        end = 1
        step = 0.1
        [results]
        load = reaction(handle): uy
        drag = reaction(handle): ux
        movement = average(ring): ux
        ",
    );
    let load = find(&results, "load");
    check(&results, "load", -7.64e5, 3e-3);
    assert!(find(&results, "drag").abs() < 1e-3 * load.abs());
    // A ring that rolls without sliding moves half as far as the plate.
    check(&results, "movement", 0.5, 1e-3);
}

#[test]
fn coarse_contact_zones_are_reported() {
    let warnings = |size: f64| {
        let text = format!(
            "[geometry]\nrectangle = 0, -1, 1, 1\n[domains]\nlower = 0, -1, 1, 0\nupper = 0, 0, 1, 1\n\
             [mesh]\ndivisions = {}, 8\n[material.any]\nyoungs_modulus = 1e9\n\
             poisson_ratio = 0.3\n[solid]\n[solid.y_min]\nfixed\n[solid.y_max]\n\
             displacement = 0, -0.004\n[solid.lower/upper]\ncontact\ngap = x^2/10\n",
            (1.0 / size).round()
        );
        let mut simulation = Simulation::new(&text, Path::new(""), &[]).unwrap();
        let (solutions, _) = simulation.run(None, |_| ()).unwrap();
        simulation.warnings(&solutions[0].state).unwrap()
    };
    let coarse = warnings(0.125);
    assert!(
        coarse.len() == 1 && coarse[0].contains("Contact zone"),
        "{coarse:?}"
    );
    assert!(warnings(0.02).is_empty());
}

#[test]
fn surfaces_with_defects_are_wrapped() {
    // A bar of 40 mm by 10 mm by 10 mm in which one of twelve triangles is missing.
    let corner = |i: usize| [40 * (i & 1), 10 * (i >> 1 & 1), 10 * (i >> 2)];
    let sides = [
        [0, 2, 3, 1],
        [4, 5, 7, 6],
        [0, 1, 5, 4],
        [2, 6, 7, 3],
        [0, 4, 6, 2],
        [1, 3, 7, 5],
    ];
    let halves = sides
        .iter()
        .flat_map(|&[a, b, c, d]| [[a, b, c], [a, c, d]]);
    // The missing one is half of an end.
    let halves = halves.enumerate().filter(|(index, _)| *index != 8);
    let mut content = "solid bar\n".to_owned();
    for (_, triangle) in halves {
        content += "facet normal 0 0 0\nouter loop\n";
        for [x, y, z] in triangle.map(corner) {
            content += &format!("vertex {x} {y} {z}\n");
        }
        content += "endloop\nendfacet\n";
    }
    content += "endsolid bar\n";
    let directory = std::env::temp_dir().join(format!("weakform-wrap-{}", std::process::id()));
    std::fs::create_dir_all(&directory).unwrap();
    std::fs::write(directory.join("bar.stl"), content).unwrap();
    let start = |wrap: &str| {
        let text = format!(
            "[geometry]\nstl = bar.stl\nunit = 0.001\n{wrap}\n[material.any]\n\
             conductivity = 1\n[heat]\nsource = 1\n[heat.face_1]\ntemperature = 0\n[results]\n\
             volume = integral: 1"
        );
        Simulation::new(&text, &directory, &[])
    };
    let error = |wrap: &str| start(wrap).err().unwrap();
    let (plain, narrow) = (error(""), error("wrap = 0.001"));
    let mut wrapped = start("wrap = 0.0031").unwrap();
    std::fs::remove_dir_all(&directory).unwrap();
    assert!(plain.message.contains("\"wrap\""), "{plain}");
    assert_eq!(narrow.line, Some(4));
    assert!(narrow.message.contains("openings"), "{narrow}");
    assert!(wrapped.mesh_notes()[0].starts_with("Wrap"));
    let (solutions, _) = wrapped.run(None, |_| ()).unwrap();
    let results = wrapped.results(&solutions[0].state).unwrap();
    check(&results, "volume", 4e-6, 0.05);
}

/// A bar along `x` with a law for its material, which is pulled at one end.
fn pulled_bar(geometry: &str, switches: &str, material: &str, pull: &str) -> String {
    let dimension = geometry.split(',').count() / 2;
    let hold = |axis: usize| {
        let values = (0..dimension).map(|i| if i == axis { "0" } else { "free" });
        values.collect::<Vec<_>>().join(", ")
    };
    let mut text = format!(
        "
        [geometry]
        {geometry}
        [mesh]
        divisions = {}
        [material.bar]
        {material}
        [solid]
        {switches}
        [solid.x_max]
        {pull}
        ",
        ["2", "2, 1", "2, 1, 1"][dimension - 1],
    );
    for (axis, name) in ["x", "y", "z"].iter().enumerate().take(dimension) {
        text += &format!("[solid.{name}_min]\ndisplacement = {}\n", hold(axis));
    }
    text
}

const BARS: [(&str, &str, &str); 3] = [
    ("interval = 0, 1", "out_of_plane = stress", ""),
    ("rectangle = 0, 0, 1, 1", "out_of_plane = stress", ", free"),
    ("box = 0, 0, 0, 1, 1, 1", "", ", free, free"),
];

#[test]
fn metal_yields_far() {
    // Twice as long: the true stress is what the material can bear, and the plastic part of
    // the stretch keeps the volume.
    let (mut stress, mut plastic) = (0.0, 0.0);
    for _ in 0..100 {
        // The elastic change of volume also depends on the stress.
        let mut nominal = stress;
        for _ in 0..100 {
            nominal = stress * f64::exp(0.4 * nominal / 1000.0);
        }
        plastic = f64::ln(2.0) - nominal / 1000.0;
        stress = 50.0 + 100.0 * plastic;
    }
    for (geometry, switch, free) in BARS {
        let text = pulled_bar(
            geometry,
            &format!("{switch}\nlarge_deformation\nplasticity"),
            "youngs_modulus = 1000\npoisson_ratio = 0.3\nyield_stress = 50 + 100*ep",
            &format!("displacement = t{free}"),
        );
        let results = solve(&format!(
            "{text}
            [study]
            end = 1
            [results]
            strain = average: ep
            stress = average: sxx
            "
        ));
        check(&results, "strain", plastic, 1e-4);
        check(&results, "stress", stress, 1e-4);
    }
}

/// Metal of ref. Abbas2019. Its yield stress counts per initial volume there, which makes a
/// difference of about 0.2 %.
const SOFT_METAL: &str = "
    [material.metal]
    youngs_modulus = 206.9e9
    poisson_ratio = 0.29
    yield_stress = 450e6 + 129.2e6*ep + 265e6*(1 - exp(-16.93*ep))
    [solid]
    large_deformation
    plasticity
";

#[test]
fn a_pulled_bar_forms_a_neck() {
    // A quarter of a bar that is slightly narrower in the middle. Pulled by 3 mm at each end, it
    // bears the most. The published reactions, in kN/mm, are the true stress at the end times
    // the initial width: they exceed the force that the narrow part can bear at all.
    for (pull, published) in [
        (1, 4.2654),
        (2, 4.7843),
        (3, 4.9896),
        (4, 4.7496),
        (5, 4.1741),
    ] {
        let results = solve(&format!(
            "
            [geometry]
            [sketch]
            o = point 0, 0
            a = point 6.2975e-3, 0
            b = point 6.413e-3, 26.667e-3
            c = point 0, 26.667e-3
            neck = line o, a
            side = line a, b
            end = line b, c
            middle = line c, o
            bar = domain neck, side, end, middle
            [mesh]
            size = 1.6e-3
            [mesh.curves]
            neck = 0.8e-3
            end = 0.4e-3
            {SOFT_METAL}
            [solid.neck]
            displacement = free, 0
            [solid.middle]
            displacement = 0, free
            [solid.end]
            displacement = free, 1e-3*t
            [study]
            end = {pull}
            step = 0.2
            [results]
            force = reaction(end): uy
            stress = average(end): syy
            narrower = at(6.413e-3, 26.667e-3): ux
            "
        ));
        let (force, stress) = (find(&results, "force"), find(&results, "stress"));
        let found = stress * 6.413e-3 / 1e6;
        assert!(
            (found / published - 1.0).abs() < 1e-2,
            "{found} {published}"
        );
        let bearing = stress * (6.413e-3 + find(&results, "narrower"));
        assert!((force / bearing - 1.0).abs() < 2e-3, "{force} {bearing}");
    }
}

#[test]
fn a_tapered_panel_bends_and_yields() {
    // Cook's membrane. Several methods of ref. Abbas2019 converge to a deflection of 7.00 mm.
    let results = solve(&format!(
        "
        [geometry]
        [sketch]
        a = point 0, 0
        b = point 48e-3, 44e-3
        c = point 48e-3, 60e-3
        d = point 0, 44e-3
        bottom = line a, b
        end = line b, c
        top = line c, d
        wall = line d, a
        panel = domain bottom, end, top, wall
        [mesh]
        size = 1e-3
        [mesh.curves]
        wall = 0.5e-3
        {SOFT_METAL}
        [solid.wall]
        displacement = 0, 0
        [solid.end]
        force = 0, 5e6/16e-3*t
        [study]
        end = 1
        step = 1/15
        [results]
        deflection = at(48e-3, 60e-3): uy
        "
    ));
    let deflection = find(&results, "deflection");
    assert!((deflection / 7.00e-3 - 1.0).abs() < 1e-2, "{deflection}");
}

#[test]
fn yielding_does_not_depend_on_turning() {
    // The same stretch with and without a turn by more than a right angle.
    let run = |angle: &str| {
        solve(&format!(
            "
            [parameters]
            a = 1 + 0.5*t
            b = 1 - 0.3*t
            turn = {angle}
            [geometry]
            rectangle = 0, 0, 1, 1
            [mesh]
            divisions = 2, 2
            [material.metal]
            youngs_modulus = 1000
            poisson_ratio = 0.3
            yield_stress = 50 + 100*ep
            [solid]
            out_of_plane = stress
            large_deformation
            plasticity
            [solid.all]
            boundaries = x_min, x_max, y_min, y_max
            displacement = cos(turn)*a*x - sin(turn)*b*y - x, sin(turn)*a*x + cos(turn)*b*y - y
            [study]
            end = 1
            step = 0.05
            [results]
            strain = average: ep
            stress = average: von_mises
            "
        ))
    };
    let (straight, turned) = (run("0"), run("2*t"));
    assert!(find(&straight, "strain") > 0.3);
    for name in ["strain", "stress"] {
        check(&turned, name, find(&straight, name), 1e-6);
    }
}

#[test]
fn rubber_sheets_become_thinner() {
    let text = pulled_bar(
        BARS[1].0,
        "out_of_plane = stress\nlarge_deformation",
        "mooney_rivlin = 1, 0.5",
        "displacement = 1, free",
    );
    let results = solve(&format!(
        "{text}
        [global.volume]
        source = -volume
        [global.volume.domain_1]
        integral = 1
        [results]
        stress = average: sxx
        width = at(1, 1): uy
        volume = average: volume
        "
    ));
    check(
        &results,
        "stress",
        2.0 * (4.0 - 0.5) * (1.0 + 0.5 / 2.0),
        1e-6,
    );
    check(&results, "width", 0.5_f64.sqrt() - 1.0, 1e-6);
    check(&results, "volume", 1.0, 1e-6);
}

#[test]
fn stretched_plastic_relaxes() {
    // After a long time only a part of the shear modulus remains.
    let (e, nu, remaining) = (1000.0, 0.3, 0.4);
    let bulk = e / (3.0 * (1.0 - 2.0 * nu));
    let shear = remaining * e / (2.0 * (1.0 + nu));
    let modulus = 9.0 * bulk * shear / (3.0 * bulk + shear);
    let nominal = modulus * 1.5_f64.ln();
    let stress = nominal / f64::exp(nominal / (3.0 * bulk));
    for (geometry, switch, free) in BARS {
        let text = pulled_bar(
            geometry,
            &format!("{switch}\nlarge_deformation\nrelaxation"),
            "youngs_modulus = 1000\npoisson_ratio = 0.3
             relaxation_fractions = 0.4, 0.2\nrelaxation_times = 0.1, 1",
            &format!("displacement = 0.5*min(t, 1){free}"),
        );
        let results = solve(&format!(
            "{text}
            [study]
            end = 40
            tolerance = 1e-5
            [results]
            stress = average: sxx
            "
        ));
        check(&results, "stress", stress, 1e-3);
    }
}

#[test]
fn stretched_rubber_yields_and_relaxes() {
    // The stress of rubber for a logarithmic strain that is elastic.
    let elastic = |e: f64| {
        let stretch = e.exp();
        2.0 * (0.3 + 0.1 / stretch) * (stretch.powi(2) - 1.0 / stretch)
    };
    let run = |bar: usize, material: &str, law: &str| {
        let (geometry, switch, free) = BARS[bar];
        let text = pulled_bar(
            geometry,
            &format!("{switch}\nlarge_deformation\n{law}"),
            &format!("mooney_rivlin = 0.3, 0.1\n{material}"),
            &format!("displacement = 3^t - 1{free}"),
        );
        solve(&format!(
            "{text}
            [study]
            end = 1
            tolerance = 1e-4
            [results]
            stress = average: sxx
            "
        ))
    };
    let strain = 3.0_f64.ln();
    // The strain grows evenly, and what each part has not adapted to yet follows.
    let part = |time: f64| elastic(strain * time * (1.0 - (-1.0 / time).exp()));
    let expected = 0.4 * elastic(strain) + 0.4 * part(0.5) + 0.2 * part(2.0);
    let law = "relaxation_fractions = 0.4, 0.2\nrelaxation_times = 0.5, 2";
    check(&run(2, law, "relaxation"), "stress", expected, 1e-3);

    let plastic = bisect([0.0, strain], |plastic| {
        1.0 + 0.5 * plastic - elastic(strain - plastic)
    });
    let results = run(1, "yield_stress = 1 + 0.5*ep", "plasticity");
    check(&results, "stress", 1.0 + 0.5 * plastic, 1e-3);
}

#[test]
fn creeping_rubber_keeps_its_volume() {
    // No stiffness lasts that would keep the cells at the corners from collapsing.
    let results = solve(
        "
        [geometry]
        rectangle = 0, 0, 4, 1
        [mesh]
        divisions = 10, 3
        [material.rubber]
        mooney_rivlin = 0.3, 0.1
        creep_rate = 0.1*von_mises
        [solid]
        large_deformation
        creep
        [solid.y_min]
        fixed
        [solid.y_max]
        displacement = 0.5*min(t, 1), -0.2*min(t, 1)
        [study]
        end = 4
        [results]
        volume = integral: 1
        ",
    );
    check(&results, "volume", 4.0, 1e-6);
}

#[test]
fn plastic_strain_remains_as_the_rest_relaxes() {
    // Pulled until the material yields, released, and left alone for a long time.
    let results = solve(&format!(
        "{}
        [study]
        end = 60
        step = 0.5
        [results]
        length = average(x_max): ux
        ",
        pulled_bar(
            BARS[0].0,
            "out_of_plane = stress\nplasticity\nrelaxation",
            "youngs_modulus = 100\npoisson_ratio = 0.3\nyield_stress = 1 + 100*ep
             relaxation_fractions = 0.5\nrelaxation_times = 5",
            "force = 3*max(1 - abs(t - 1), 0)",
        )
    ));
    check(&results, "length", 0.02, 1e-3);
}

#[test]
fn directional_solids_yield_and_relax() {
    let elastic = "youngs_modulus = 1000, 500, 250\npoisson_ratio = 0.3, 0.2, 0.1
                   shear_modulus = 300, 300, 300";
    for (geometry, switch, free) in BARS {
        for large in ["", "large_deformation"] {
            let strain = if large.is_empty() { 0.1 } else { 1.1_f64.ln() };
            let run = |material: &str, law: &str, end: f64| {
                let text = pulled_bar(
                    geometry,
                    &format!("{switch}\n{large}\n{law}"),
                    &format!("{elastic}\n{material}"),
                    &format!("displacement = 0.1*min(t, 1){free}"),
                );
                solve(&format!(
                    "{text}
                    [study]
                    end = {end}
                    tolerance = 1e-5
                    [results]
                    stress = average: sxx
                    "
                ))
            };
            // The change of volume between the stresses for initial and current areas.
            let growth = |stress: f64| {
                if large.is_empty() {
                    1.0
                } else {
                    f64::exp(stress * (1.0 - 0.3 - 0.2) / 1000.0)
                }
            };
            let results = run("yield_stress = 20 + 100*ep", "plasticity", 1.0);
            let mut stress = 0.0;
            for _ in 0..200 {
                let nominal = stress * growth(stress);
                stress = 20.0 + 100.0 * (strain - nominal / 1000.0);
            }
            check(&results, "stress", stress, 1e-3);

            // What relaxes is the part of the strain that keeps the volume.
            let fraction = 0.6;
            let law = "relaxation_fractions = 0.6\nrelaxation_times = 0.5";
            let results = run(law, "relaxation", 20.0);
            let mean = (1.0 - 0.3 - 0.2) / 1000.0 / 3.0;
            let nominal = strain * (1.0 - fraction) / (1.0 / 1000.0 - fraction * mean);
            check(&results, "stress", nominal / growth(nominal), 1e-3);
        }
    }
}

#[test]
fn damping_slows_creep() {
    // A spring with a damper and creep: the damper resists the whole strain.
    let results = solve(
        "
        [geometry]
        interval = 0, 1
        [mesh]
        divisions = 4
        [material.metal]
        youngs_modulus = 1000
        poisson_ratio = 0.3
        creep_rate = 0.0005*von_mises
        stiffness_damping = 1
        [solid]
        out_of_plane = stress
        creep
        [solid.x_min]
        fixed
        [solid.x_max]
        force = 10
        [study]
        end = 2
        tolerance = 1e-6
        [results]
        stress = average: sxx
        creep = average: ep
        ",
    );
    // The stress of the spring approaches a limit with this rate.
    let rate = 0.0005 * 1000.0 + 1.0;
    let fading = f64::exp(-rate * 2.0);
    check(&results, "stress", 10.0 / rate * (1.0 - fading), 1e-3);
    let creep = 0.0005 * 10.0 / rate * (2.0 - (1.0 - fading) / rate);
    check(&results, "creep", creep, 1e-3);
}

#[test]
fn turned_ceramics_separate_the_same_charges() {
    // The voltage due to a stretch and the stress due to a voltage do not change if the
    // ceramic turns, by more than a right angle here.
    let run = |switch: &str, angle: &str, potential: &str| {
        solve(&format!(
            "
            [parameters]
            turn = {angle}
            stretch = 1.0001
            [geometry]
            rectangle = 0, 0, 0.02, 0.01
            [mesh]
            divisions = 4, 2
            [material.ceramic]
            {CERAMIC}
            polarization = 0, 1, 0
            [electric]
            kind = static
            [electric.y_min]
            potential = 0
            [electric.y_max]
            {potential}
            [solid]
            {switch}
            [solid.all]
            boundaries = x_min, x_max, y_min, y_max
            displacement = cos(turn)*x - sin(turn)*stretch*y - x, sin(turn)*x + cos(turn)*stretch*y - y
            [results]
            voltage = average(y_max): V
            stress = average: von_mises
            "
        ))
    };
    let open = "floating";
    for potential in [open, "potential = 1000"] {
        let small = run("", "0", potential);
        let straight = run("large_deformation", "0", potential);
        let turned = run("large_deformation", "2", potential);
        for name in ["voltage", "stress"] {
            check(&straight, name, find(&small, name), 1e-3);
            check(&turned, name, find(&straight, name), 1e-6);
        }
    }
}

#[test]
fn a_piston_drives_a_shock() {
    // The gas behind the shock moves with the piston.
    let (gamma, speed) = (1.4_f64, 1.0_f64);
    let sound = gamma.sqrt();
    let half = (gamma + 1.0) / 4.0 * speed;
    let shock = half + (half * half + sound * sound).sqrt();
    let pressure = 1.0 + shock * speed;
    let density = shock / (shock - speed);
    for order in [0, 1] {
        let results = solve(&format!(
            "
            [geometry]
            interval = 0, 1
            [mesh]
            divisions = 200
            [moving_mesh]
            [moving_mesh.x_min]
            displacement = t
            [gas]
            order = {order}
            heat_capacity_ratio = 1.4
            gas_constant = 1
            initial = 1, 0, 1
            [study]
            end = 0.35
            step = 0.001
            [results]
            pressure = average(x_min): p
            density = at(0.2): rho
            speed = at(0.2): vx
            mass = integral: rho
            ahead = at(0.95): p
            "
        ));
        check(&results, "pressure", pressure, 1e-3);
        check(&results, "density", density, 1e-2);
        check(&results, "speed", speed, 1e-2);
        check(&results, "ahead", 1.0, 1e-3);
        check(&results, "mass", 1.0, 1e-3);
    }
}

#[test]
fn a_heavy_block_bounces_on_a_gas() {
    for method in GAS_METHODS {
        check_a_heavy_block_bounces_on_a_gas(method);
    }
    // The mesh of the gas follows the block with other cells.
    let own = "method = volumes\n[mesh.gas]\ndivisions = 22";
    check_a_heavy_block_bounces_on_a_gas(own);
}

fn check_a_heavy_block_bounces_on_a_gas(method: &str) {
    // The block is far heavier than the gas and moves slowly, so that the pressure is the
    // same everywhere. For small movements it is a spring with the stiffness gamma*p/length.
    let results = solve(&format!(
        "
        [geometry]
        interval = 0, 1.1
        [domains]
        air = 0, 1
        block = 1, 1.1
        [mesh]
        divisions = 11
        [material.iron]
        domains = block
        youngs_modulus = 1e7
        poisson_ratio = 0
        density = 10000
        [moving_mesh]
        domains = air
        [gas]
        domains = air
        heat_capacity_ratio = 1.4
        gas_constant = 1
        initial = 1, 0, 1
        {method}
        [solid]
        domains = block
        inertia
        [solid.x_max]
        force = -1.01
        [study]
        end = 2*pi*sqrt(1000/1.4)/2
        tolerance = 1e-4
        [results]
        lowest = at(1.05): ux
        pressure = at(0.5): p
        "
    ));
    // After half of a period, the block is as far beyond the balance as it was before it.
    // The energy of the gas gives the lowest point exactly: work of the load = compression.
    let excess = |depth: f64| ((1.0 - depth).powf(-0.4) - 1.0) / 0.4 - 1.01 * depth;
    let (mut above, mut below) = (0.005, 0.05);
    for _ in 0..60 {
        let middle = 0.5 * (above + below);
        if excess(middle) < 0.0 {
            above = middle;
        } else {
            below = middle;
        }
    }
    let depth = above;
    check(&results, "lowest", -depth, 1e-2);
    check(&results, "pressure", (1.0 - depth).powf(-1.4), 1e-3);
}

#[test]
fn equations_without_a_value_are_named() {
    // The slope of the root is infinite at the initial temperature.
    for (shape, divisions) in [
        ("rectangle = 0, 0, 1, 1", "divisions = 8, 8"),
        ("box = 0, 0, 0, 1, 1, 1", "divisions = 24, 24, 24"),
    ] {
        let text = format!(
            "
            [geometry]
            {shape}
            [mesh]
            {divisions}
            [material.metal]
            conductivity = 1 + sqrt(T - 300)
            [heat]
            order = 1
            initial = 300
            [heat.x_min]
            temperature = 400
            "
        );
        let mut simulation = Simulation::new(&text, Path::new(""), &[]).unwrap();
        let error = simulation.run(None, |_| ()).err().unwrap().to_string();
        assert!(error.contains("\"temperature\" not finite"), "{error}");
    }
}

#[test]
fn a_hot_sphere_of_sheet_grows_under_pressure() {
    // A temperature that changes linearly along an axis and through the sheet makes it grow
    // without any stress, and a pressure inside adds the same one everywhere.
    let results = solve(
        "
        [parameters]
        R = 2
        d = 0.02
        a = 1e-5
        p = 1e6
        [geometry]
        shapes = part
        surfaces = ball_surface
        [shape.ball]
        sphere = 0, 0, 0, R
        [shape.corner]
        box = 0, 0, 0, 3, 3, 3
        [shape.part]
        intersection = ball, corner
        [mesh]
        size = 0.4
        [material.steel]
        youngs_modulus = 200e9
        poisson_ratio = 0.3
        expansion = a
        conductivity = 50
        [heat]
        source = 2*50*10*z/R^2
        [heat.ball_surface/corner_z_min]
        temperature = 300
        [shell]
        thickness = d
        reference_temperature = 300
        temperature_difference = d*10*z/R
        pressure = -p
        [shell.x]
        boundaries = ball_surface/corner_x_min
        symmetry = x
        [shell.y]
        boundaries = ball_surface/corner_y_min
        symmetry = y
        [shell.ball_surface/corner_z_min]
        displacement = free, free, -5*a*R^2
        [functions]
        grown(s) = p*R*(1 - 0.3)/(2*200e9*d)*s
        [results]
        x = at(R/3, 2*R/3, 2*R/3): ux/(10*a*x*z + grown(x))
        z = at(R/3, 2*R/3, 2*R/3): uz/(5*a*(z^2 - x^2 - y^2) + grown(z))
        stress = average: von_mises/(p*R/(2*d))
        ",
    );
    for name in ["x", "z", "stress"] {
        check(&results, name, 1.0, 0.01);
    }
}

#[test]
fn three_sheets_make_a_beam() {
    let (length, width, sheet) = (2.0, 0.1, 0.005);
    let text = format!(
        "
        [geometry]
        box = 0, 0, 0, {length}, {width}, {width}
        surfaces = z_min, z_max, left/right
        [domains]
        left = 0, 0, 0, {length}, {width}/2, {width}
        right = 0, {width}/2, 0, {length}, {width}, {width}
        [mesh]
        divisions = 16, 2, 2
        [shell]
        thickness = {sheet}
        youngs_modulus = 200e9
        poisson_ratio = 0
        density = 7800
        [shell.end]
        boundaries = z_min/x_min, z_max/x_min, left/right/x_min
        clamped
        [study]
        modes = 1
        "
    );
    // It bends towards its weaker side.
    let second_moment =
        2.0 * sheet * f64::powi(width, 3) / 12.0 + width * f64::powi(sheet, 3) / 12.0;
    let stiffness = 200e9 * second_moment / (7800.0 * 3.0 * width * sheet);
    let expected = 1.8751_f64.powi(2) / (2.0 * PI * length * length) * stiffness.sqrt();
    let mut simulation = Simulation::new(&text, Path::new(""), &[]).unwrap();
    let (solutions, _) = simulation.run(None, |_| ()).unwrap();
    let found = solutions[0].frequency.unwrap();
    assert!(
        (found / expected - 1.0).abs() < 0.01,
        "{found} instead of {expected}"
    );
}

#[test]
fn currents_heat_a_pipe_of_foil() {
    let results = solve(
        "
        [geometry]
        shapes = pipe
        surfaces = pipe_side
        [shape.pipe]
        cylinder = 0, 0, 0, 0, 0, 1, 0.5
        [mesh]
        size = 0.3
        [material.foil]
        electrical_conductivity = 1e6
        conductivity = 50
        [electric]
        kind = currents
        [electric.pipe_side/pipe_top]
        potential = 1
        [electric.pipe_side/pipe_bottom]
        potential = 0
        [heat]
        [heat.ends]
        boundaries = pipe_side/pipe_top, pipe_side/pipe_bottom
        temperature = 300
        [results]
        warming = at(0.5, 0, 0.5): T - 300
        ",
    );
    check(&results, "warming", 1e6 / (8.0 * 50.0), 0.01);
}

#[test]
fn sound_on_both_sides_moves_a_thin_sphere() {
    // Standing waves inside of the sphere and between it and a surface without pressure.
    let text = "
        [parameters]
        f = 150
        w = 2*pi*f
        k = w/1500
        [geometry]
        shapes = inside, outside
        [shape.ball]
        sphere = 0, 0, 0, 1
        [shape.large]
        sphere = 0, 0, 0, 1.6
        [shape.corner]
        box = 0, 0, 0, 3, 3, 3
        [shape.inside]
        intersection = ball, corner
        [shape.around]
        difference = large, ball
        [shape.outside]
        intersection = around, corner
        [mesh]
        size = 0.35
        [material.water]
        density = 1000
        sound_speed = 1500
        [sound]
        [sound.large_surface]
        pressure = 0
        [shell]
        boundaries = inside/outside
        thickness = 0.01
        youngs_modulus = 70e9
        poisson_ratio = 0.3
        density = 2700
        inertia
        pressure = 1000
        [shell.x]
        boundaries = corner_x_min
        symmetry = x
        [shell.y]
        boundaries = corner_y_min
        symmetry = y
        [shell.z]
        boundaries = corner_z_min
        symmetry = z
        [study]
        frequency = f
        [results]
        inward = average(inside/outside): -(ux*nx + uy*ny + uz*nz)
        tension = average(inside/outside): -(shell_Nxx + shell_Nyy + shell_Nzz)/2
        ";
    let omega = 2.0 * PI * 150.0;
    let wave = omega / 1500.0;
    // The pressure on the shell for a unit of its displacement.
    let inner = wave.sin() / (wave * wave.cos() - wave.sin());
    let gap = 0.6 * wave;
    let outer = gap.sin() / (wave * gap.cos() + gap.sin());
    let resisting = 2.0 * 70e9 * 0.01 / (1.0 - 0.3) - 2700.0 * 0.01 * omega * omega;
    let expected = 1000.0 / (resisting - 1000.0 * omega * omega * (inner + outer));
    let mut simulation = Simulation::new(text, Path::new(""), &[]).unwrap();
    let (solutions, _) = simulation.run(None, |_| ()).unwrap();
    let results = simulation.oscillating_results(solutions[0].oscillation.as_ref().unwrap());
    let amplitudes = results.unwrap().into_iter().map(|(name, result)| {
        let OscillatingResult::Wave { amplitude, .. } = result else {
            panic!("{name} does not oscillate");
        };
        (name, amplitude)
    });
    let amplitudes: Vec<(String, f64)> = amplitudes.collect();
    check(&amplitudes, "inward", expected, 0.01);
    check(
        &amplitudes,
        "tension",
        70e9 * 0.01 / (1.0 - 0.3) * expected,
        0.01,
    );
}

#[test]
fn a_wall_between_two_fluids_bends() {
    // It carries the difference of the pressures as a beam with fixed ends.
    let results = solve(
        "
        [geometry]
        shapes = below, above
        [shape.below]
        box = 0, 0, 0, 1, 0.25, 0.5
        [shape.above]
        box = 0, 0, 0.5, 1, 0.25, 1
        [mesh]
        size = 0.15
        [material.water]
        density = 1000
        viscosity = 1
        [flow]
        [flow.below_z_min]
        pressure = 3
        [flow.above_z_max]
        pressure = 1
        [flow.sides]
        boundaries = below_x_min, below_x_max, above_x_min, above_x_max
        wall
        [flow.symmetry]
        boundaries = below_y_min, below_y_max, above_y_min, above_y_max
        velocity = free, 0, free
        [shell]
        boundaries = below/above
        thickness = 0.02
        youngs_modulus = 1e7
        poisson_ratio = 0
        [shell.ends]
        boundaries = below_x_min, below_x_max
        clamped
        [shell.sides]
        boundaries = below_y_min, below_y_max
        symmetry = y
        [results]
        rise = max(below/above): uz
        ",
    );
    let bending = 2.0 / (384.0 * 1e7 * f64::powi(0.02, 3) / 12.0);
    let shear = 2.0 / (8.0 * 1e7 * 0.02 / 2.0 * 5.0 / 6.0);
    check(&results, "rise", bending + shear, 0.01);
}

#[test]
fn a_wall_between_two_gases_compresses_one() {
    // The gases resist like springs, as their mass and entropy remain.
    // Half of the wall is modeled.
    let results = solve(
        "
        [geometry]
        shapes = below, above
        [shape.below]
        box = 0, 0, 0, 0.5, 0.2, 0.2
        [shape.above]
        box = 0, 0, 0.2, 0.5, 0.2, 0.3
        [mesh]
        size = 0.1
        [material.gas]
        [gas]
        initial = 1.2, 0, 0, 0, 1e5 + 100*step(0.2 - z, 1e-3)
        heat_capacity_ratio = 1.4
        gas_constant = 287
        [moving_mesh]
        [moving_mesh.ends]
        boundaries = below_x_min, below_x_max, above_x_min, above_x_max
        displacement = 0, free, free
        [moving_mesh.sides]
        boundaries = below_y_min, below_y_max, above_y_min, above_y_max
        displacement = free, 0, free
        [shell]
        boundaries = below/above
        thickness = 0.02
        youngs_modulus = 1e8
        poisson_ratio = 0
        [shell.ends]
        boundaries = below_x_min
        clamped
        [shell.middle]
        boundaries = below_x_max
        symmetry = x
        [shell.sides]
        boundaries = below_y_min, below_y_max
        symmetry = y
        [study]
        end = 1
        [results]
        below = average(below): p - 1e5
        above = average(above): p - 1e5
        ",
    );
    // The volume below the bent wall for a unit of the pressure.
    let bending = 1.0 / (720.0 * 1e8 * f64::powi(0.02, 3) / 12.0);
    let shear = 1.0 / (12.0 * 1e8 * 0.02 / 2.0 * 5.0 / 6.0);
    let compliance = bending + shear;
    let [below, above] = [1.4 * 1.001e5 / 0.2, 1.4 * 1e5 / 0.1];
    let volume = compliance * 100.0 / (1.0 + compliance * (below + above));
    check(&results, "below", 100.0 - below * volume, 0.01);
    check(&results, "above", above * volume, 0.01);
}

#[test]
fn stiff_skins_carry_the_bending_of_a_soft_core() {
    let results = solve(
        "
        [geometry]
        shapes = core
        [shape.core]
        box = 0, 0, 0, 1, 0.1, 0.1
        [mesh]
        size = 0.1
        [material.foam]
        youngs_modulus = 100e6
        poisson_ratio = 0
        [solid]
        [solid.core_x_min]
        displacement = 0, free, free
        [solid.core_y_min]
        displacement = free, 0, free
        [solid.core_x_max]
        force = 0, 0, 1e4
        [shell]
        boundaries = core_z_min, core_z_max
        thickness = 0.002
        youngs_modulus = 70e9
        poisson_ratio = 0
        [shell.core_x_min]
        clamped
        [results]
        rise = average(core_x_max): uz
        pull = average(core_z_max): -shell_Nxx
        ",
    );
    let (skin, foam) = (70e9 * 0.002 * 0.1, 100e6);
    let bending =
        skin * 0.1 * 0.1 / 2.0 + skin * 0.002 * 0.002 / 6.0 + foam * f64::powi(0.1, 4) / 12.0;
    let expected = 100.0 / (3.0 * bending) + 100.0 / (foam / 2.0 * 0.01);
    check(&results, "rise", expected, 0.01);
    // Half of the moment at the fixed end.
    let force = 70e9 * 0.002 * 0.05 * 50.0 / bending;
    check(&results, "pull", force, 0.01);
}

#[test]
fn water_at_rest_carries_its_weight() {
    // Bent cells must not disturb the balance, as there is hardly any friction.
    for method in ["elements", "volumes"] {
        let results = solve(&format!(
            "
            [geometry]
            shapes = tank
            [shape.tank]
            cylinder = 0, 0, 0, 0, 0, 2, 1
            [mesh]
            size = 0.5
            [material.water]
            density = 1000
            viscosity = 1e-3
            [flow]
            order = 1
            method = {method}
            gravity = 0, 0, -9.81
            [flow.walls]
            boundaries = tank_side, tank_bottom
            wall
            [flow.tank_top]
            pressure = 0
            [results]
            pressure = max(tank_bottom): p
            "
        ));
        check(&results, "pressure", 1000.0 * 9.81 * 2.0, 1e-6);
    }
}

#[test]
fn thin_skins_of_conductors_are_resolved_automatically() {
    // A sheet of current heats a thick plate. The currents in the plate only flow at its
    // surface, in a layer that is 200 times thinner than the plate.
    let results = solve(
        "
        [geometry]
        rectangle = 0, 0, 0.1, 0.02
        [domains]
        plate = 0.05, 0, 0.1, 0.02
        [material.copper]
        domains = plate
        electrical_conductivity = 5.8e7
        [magnetic]
        frequency = 1e5
        [magnetic.x_min]
        current_density = 1000
        [magnetic.x_max]
        insulated
        [results]
        heat = integral(plate): induction_heating/0.02
        ",
    );
    let depth = (std::f64::consts::PI * 1e5 * 4e-7 * std::f64::consts::PI * 5.8e7f64)
        .sqrt()
        .recip();
    check(
        &results,
        "heat",
        1000.0f64.powi(2) / (2.0 * 5.8e7 * depth),
        0.01,
    );
}

/// Heat between a small hole and the surrounding circle, which are at 1 and 0 K.
const HOT_HOLE: &str = "
    [geometry]
    [sketch]
    inner = circle 0, 0, 0.02
    outer = circle 0, 0, 1
    ring = domain outer; inner
    [mesh]
    accuracy = coarse
    [material.solid]
    conductivity = 1
    [heat]
    [heat.inner]
    temperature = 1
    [heat.outer]
    temperature = 0
    ";

#[test]
fn a_mesh_is_refined_for_any_quantity() {
    let run = |refinement: &str| {
        let text = format!(
            "{HOT_HOLE}
            [functions]
            exact(x, y) = -log(sqrt(x^2 + y^2))/log(50)
            [results]
            error = integral: (T - exact(x, y))^2
            mean = average: T
            square = average: T^2
            volume = integral: 1
            point = at(0.1, 0): T
            {refinement}"
        );
        let mut simulation = Simulation::new(&text, Path::new(""), &[]).unwrap();
        let mut meshes = 0;
        let count = |progress: Progress| {
            meshes += usize::from(matches!(progress, Progress::Refinement { .. }));
        };
        let (solutions, report) = simulation.run(None, count).unwrap();
        let results = simulation.results(&solutions[0].state).unwrap();
        let values: Vec<f64> = results.iter().map(|(_, value)| *value).collect();
        (values, report.goal, meshes)
    };
    let reached = Some(weakform_model::GoalStatus::Reached);
    // The whole field, relative to how much it varies
    let (values, goal, _) = run("[refinement]\ngoal = T\naccuracy = 0.2 %");
    let [error, mean, square, volume, _] = values[..] else {
        panic!("{values:?}")
    };
    assert_eq!(goal.map(|goal| goal.status), reached);
    let error = (error / volume / (square - mean * mean)).sqrt();
    assert!(error < 2e-3, "{error}");
    // A value at a point that is no result
    let (values, goal, _) = run("[refinement]\ngoal = at(0.1, 0): T\naccuracy = 0.001");
    let exact = 10.0f64.ln() / 50.0f64.ln();
    assert_eq!(goal.map(|goal| goal.status), reached);
    assert!((values[4] / exact - 1.0).abs() < 1e-3, "{}", values[4]);
    // Nothing has to be given at all.
    let (_, goal, meshes) = run("[refinement]");
    assert!(goal.is_none());
    assert_eq!(meshes, 4);

    let error_of = |refinement: &str| {
        let text = format!("{HOT_HOLE}\n[refinement]\n{refinement}");
        let error = Simulation::new(&text, Path::new(""), &[]).err();
        error.map(|error| error.message).unwrap_or_default()
    };
    assert!(error_of("goal = Q").contains("Unknown variable \"Q\""));
    assert!(error_of("accuracy = 1 %").contains("\"goal\" required"));
    assert!(error_of("goal = T\naccuracy = small").contains("Relative error required"));
}

#[test]
fn a_goal_is_reached_or_found_to_be_singular() {
    let run = |text: &str| {
        let mut simulation = Simulation::new(text, Path::new(""), &[]).unwrap();
        let (solutions, report) = simulation.run(None, |_| {}).unwrap();
        let results = simulation.results(&solutions[0].state).unwrap();
        let has_warning = !simulation.warnings(&solutions[0].state).unwrap().is_empty();
        (results[0].1, report.goal.unwrap(), has_warning)
    };
    let (heat, goal, _) = run(&format!(
        "{HOT_HOLE}
        [results]
        heat = reaction(inner): T
        resistance = 1/heat
        [refinement]
        goal = resistance, 0.1 %
        "
    ));
    let exact = 2.0 * std::f64::consts::PI / 50.0f64.ln();
    assert_eq!(goal.status, weakform_model::GoalStatus::Reached);
    assert!((heat / exact - 1.0).abs() < 1e-3, "{heat} {exact}");
    // The stress at the inner corner of an angle has no limit.
    let (_, goal, has_warning) = run("
        [geometry]
        [sketch]
        a = point 0, 0
        b = point 2, 0
        c = point 2, 1
        d = point 1, 1
        e = point 1, 2
        f = point 0, 2
        foot = line a, b
        side = line b, c, d, e
        top = line e, f
        back = line f, a
        angle = domain foot, side, top, back
        [mesh]
        accuracy = coarse
        [material.steel]
        like = steel
        [solid]
        [solid.foot]
        fixed
        [solid.top]
        force = 1e6, 0
        [results]
        stress = max: von_mises
        [refinement]
        goal = stress, 0.5 %
        ");
    assert_eq!(goal.status, weakform_model::GoalStatus::Singular);
    assert!(has_warning);
}

#[test]
fn forces_balance_in_a_partly_open_press_fit() {
    let force = 1e8;
    let results = solve(&format!(
        "[geometry]
         shapes = shaft, block
         [shape.shaft]
         cylinder = 0, 0, 0, 0, 0, 1, 0.3
         [shape.block]
         box = -1, -1, 0, 1, 1, 1
         [mesh]
         size = 0.5
         [material.steel]
         like = steel
         [solid]
         order = 1
         [solid.hold]
         boundaries = block_x_min
         fixed
         [solid.seat]
         boundaries = shaft/block
         contact
         friction = 0.2
         gap = -1e-5
         [solid.load]
         domains = shaft
         force = 0, {force}, 0
         [results]
         load = integral(shaft): {force}
         hold = reaction(block_x_min): uy"
    ));
    let load = find(&results, "load");
    check(&results, "hold", -load, 1e-6);
}

#[test]
fn parameters_of_axisymmetric_models_use_the_radius() {
    let head = "
        [parameters]
        flow = 2
        profile = flow*(1 - r^2)
        [geometry]
        rectangle = 0, 0, 1, 1
        axisymmetric
        ";
    let sweep = format!("{head}[sweep]\nflow = flow, 2*flow");
    let (_, values) = weakform_model::read_sweep(&sweep, &[]).unwrap().unwrap();
    assert_eq!(values, [2.0, 4.0]);
    let given = [("flow".to_owned(), 3.0)];
    let (_, values) = weakform_model::read_sweep(&sweep, &given).unwrap().unwrap();
    assert_eq!(values, [3.0, 6.0]);
    let text = format!(
        "{head}[optimization]\nminimize = loss\n[optimization.variables]\nflow = 1, 2*flow"
    );
    assert!(
        weakform_model::read_optimization(&text, &[])
            .unwrap()
            .is_some()
    );
}

/// The message for a plate with some conditions of a physics.
fn refusal(conditions: &str) -> Option<String> {
    let text = format!(
        "
        [geometry]
        rectangle = 0, 0, 1, 1
        [mesh]
        divisions = 2, 2
        [material.solid]
        conductivity = 1
        youngs_modulus = 1
        poisson_ratio = 0.3
        {conditions}
        "
    );
    let result = Simulation::new(&text, Path::new(""), &[]);
    result.err().map(|error| error.to_string())
}

#[test]
fn contradicting_conditions_are_refused() {
    let refused = [
        // The same value twice, also if boundaries only overlap
        (
            "[heat]\n[heat.x_min]\ntemperature = 1\n[heat.b]\nboundaries = y_min, x_min\ntemperature = 2",
            "Boundary \"x_min\": already defined in [heat.x_min]",
        ),
        (
            "[solid]\n[solid.x_min]\nfixed\n[solid.b]\nboundaries = x_min\ndisplacement = free, 0",
            "Boundary \"x_min\": already defined in [solid.x_min]",
        ),
        // A property for all domains and for one of them, even with the same value
        (
            "[plate]\nthickness = 1\n[plate.domain_1]\nthickness = 1",
            "already defined in [plate]",
        ),
        (
            "[state.a]\nvalue = 1\n[state.a.domain_1]\nvalue = 2",
            "already defined in [state.a]",
        ),
        // Loads that change nothing
        (
            "[heat]\n[heat.x_min]\ntemperature = 1\n[heat.b]\nboundaries = x_min\nflux = 2",
            "no effect next to \"temperature\" in [heat.x_min]",
        ),
        (
            "[solid]\n[solid.x_min]\nfixed\npressure = 2",
            "no effect next to \"fixed\" in [solid.x_min]",
        ),
    ];
    for (conditions, expected) in refused {
        let message = refusal(conditions).expect(conditions);
        assert!(message.contains(expected), "{message}");
    }
    let allowed = [
        "[heat]\n[heat.x_max]\ntemperature = 1\n[heat.x_min]\nflux = 2\n[heat.b]\nboundaries = x_min\nconvection = 1, 2",
        // Different components
        "[solid]\n[solid.x_min]\ndisplacement = 0, free\n[solid.b]\nboundaries = x_min\ndisplacement = free, 0",
        "[solid]\n[solid.x_min]\ndisplacement = 0, free\nforce = 0, 1\n[solid.y_min]\nfixed",
    ];
    for conditions in allowed {
        assert_eq!(refusal(conditions), None, "{conditions}");
    }
}

/// A block grows into a gap whose other side stays where it is, so that both keep their area.
#[test]
fn plots_move_gaps_along_with_solids() {
    let text = "
        [geometry]
        [sketch]
        a = point 0, 0
        b = point 1, 0
        c = point 1, 1
        d = point 0, 1
        e = point 1, 2
        f = point 0, 2
        bottom = line a, b
        side = line b, c
        shared = line c, d
        back = line d, a
        right = line c, e
        top = line e, f
        left = line f, d
        block = domain bottom, side, shared, back
        gap = domain shared, right, top, left
        [mesh]
        size = 0.25
        [material.any]
        youngs_modulus = 1e6
        poisson_ratio = 0
        conductivity = 1
        [heat]
        domains = gap
        [heat.top]
        temperature = 1
        [moving_mesh]
        domains = gap
        [moving_mesh.sides]
        boundaries = left, right
        displacement = 0, free
        [solid]
        domains = block
        large_deformation
        [solid.bottom]
        fixed
        [solid.shared]
        displacement = 0, 0.2
        [plot.shape]
        color = uy
        domains = block
        deformation = 1
        [plot.gap]
        color = T
        domains = gap
        deformation = 1
        ";
    let mut simulation = Simulation::new(text, Path::new(""), &[]).unwrap();
    simulation.write_no_files();
    let (solutions, _) = simulation.run(None, |_| {}).unwrap();
    let pictures = simulation.pictures(&solutions[0].state).unwrap();
    let areas: Vec<f64> = pictures
        .iter()
        .map(|picture| {
            let Picture::Scene(scene) = picture else {
                panic!("no scene");
            };
            let area = |[a, b, c]: [[f64; 3]; 3]| {
                0.5 * ((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])).abs()
            };
            scene.triangles.iter().map(|t| area(t.corners)).sum()
        })
        .collect();
    assert!((areas[0] - 1.2).abs() < 1e-6, "{areas:?}");
    assert!((areas[1] - 0.8).abs() < 1e-6, "{areas:?}");
}

/// A piston closes a tube, which leaves no place for the mesh.
#[test]
fn a_mesh_that_is_squeezed_too_far_is_named() {
    let model = |movement: &str, study: &str| {
        let text = format!(
            "[geometry]
             rectangle = 0, 0, 1, 1
             [mesh]
             divisions = 4, 4
             [material.any]
             conductivity = 1
             density = 1
             heat_capacity = 1
             [heat]
             [heat.x_min]
             temperature = 1
             [moving_mesh]
             [moving_mesh.x_max]
             displacement = {movement}, 0
             [moving_mesh.sides]
             boundaries = y_min, y_max
             displacement = free, 0
             {study}"
        );
        let mut simulation = Simulation::new(&text, Path::new(""), &[]).unwrap();
        simulation.write_no_files();
        simulation
            .run(None, |_| {})
            .err()
            .map(|error| error.message)
    };
    let in_time = "[study]\nend = 1.5\nstep = 0.05";
    assert_eq!(model("-0.6*t", in_time), None);
    let message = model("-t", in_time).unwrap();
    assert!(message.contains("squeezed to"), "{message}");
    assert_eq!(model("-0.5", ""), None);
}

#[test]
fn plots_show_values_as_they_are_asked_to() {
    let model = |plot: &str| {
        format!(
            "[geometry]
             box = 0, 0, 0, 2, 1, 1
             [mesh]
             divisions = 4, 2, 2
             [material.any]
             conductivity = 1
             [heat]
             [heat.x_min]
             temperature = 0
             [heat.x_max]
             temperature = 2
             [plot.T]
             color = T
             {plot}"
        )
    };
    let complaint = |plot: &str| {
        let result = Simulation::new(&model(plot), Path::new(""), &[]);
        result.err().map(|error| error.message).unwrap_or_default()
    };
    for (plot, expected) in [
        ("bands = 1", "Integer from 2 to 100"),
        ("bands = 3.5", "Integer from 2 to 100"),
        ("colors = pink", "Valid: automatic, blue"),
        ("range = 3", "2 values"),
        ("range = 2, 1", "Minimum must be less"),
        ("range = low, 1", "low"),
        ("logarithmic\nrange = 0, 1", "positive"),
        ("cut = q, 1", "Axis and position"),
        ("cut = x, 1, turned", "flipped"),
    ] {
        let message = complaint(plot);
        assert!(message.contains(expected), "{plot}: {message}");
    }
    let all = "colors = viridis\nbands = 7\nreversed\nlogarithmic\ncontours\ngrid\nextremes\nmesh\n\
               range = auto, 1.5\ncut = x, 0.5, flipped";
    let mut simulation = Simulation::new(&model(all), Path::new(""), &[]).unwrap();
    simulation.write_no_files();
    let (solutions, _) = simulation.run(None, |_| {}).unwrap();
    let state = &solutions[0].state;
    let scene = |picture: Picture| match picture {
        Picture::Scene(scene) => scene,
        Picture::Curves(_) => panic!("no scene"),
    };
    let plot = scene(simulation.pictures(state).unwrap().remove(0));
    let look = plot.look;
    assert_eq!(look.range, [None, Some(1.5)]);
    assert_eq!(
        (look.coloring.map, look.coloring.bands),
        (Map::Viridis, Some(7))
    );
    assert!(look.coloring.is_reversed && look.coloring.is_logarithmic);
    assert!(look.has_lines && look.has_grid && look.has_extremes && look.has_mesh);
    // The values are the positions, and the viewer is on the side of the smaller ones.
    let largest = |scene: &Scene| {
        let values = scene.triangles.iter().flat_map(|t| t.values);
        values.fold([f64::INFINITY, 0.0], |[low, high], value| {
            [low.min(value), high.max(value)]
        })
    };
    let near = |found: [f64; 2], expected: [f64; 2]| {
        let differences = found.iter().zip(expected).map(|(a, b)| (a - b).abs());
        assert!(differences.fold(0.0, f64::max) < 1e-9, "{found:?}");
    };
    near(largest(&plot), [0.0, 0.5]);
    for (is_flipped, limits) in [(false, [0.5, 2.0]), (true, [0.0, 0.5])] {
        let cut = Some(Cut {
            axis: 0,
            position: 0.5,
            is_flipped,
        });
        let display = Display {
            name: "T",
            cutaway: Cutaway {
                cut,
                ..Cutaway::default()
            },
            ..Display::default()
        };
        near(
            largest(&scene(simulation.picture_of(display, state).unwrap())),
            limits,
        );
    }
}

#[test]
fn plane_models_with_an_axis_are_shown_as_bodies() {
    let model = |axis: &str, plot: &str| {
        format!(
            "[geometry]
             {axis}
             rectangle = 1, 0, 2, 1
             [mesh]
             divisions = 3, 3
             [material.any]
             conductivity = 1
             [heat]
             source = 0
             [heat.x_min]
             temperature = 0
             [heat.x_max]
             temperature = 1
             [plot.T]
             color = T
             arrows = qr, qz
             streamlines = qr, qz
             {plot}"
        )
    };
    let read = |text: &str| Simulation::new(text, Path::new(""), &[]);
    for (axis, plot, expected) in [
        ("", "revolve = 90", "Axisymmetric 2D model required"),
        ("axisymmetric", "revolve = 0", "1 to 360"),
        ("axisymmetric", "cut = x, 0", "\"revolve\" required"),
        (
            "axisymmetric",
            "revolve = 90\ncut = r, 0",
            "Axis and position",
        ),
        (
            "axisymmetric",
            "whole = all",
            "\"cut\" or \"revolve\" required",
        ),
    ] {
        let mut text = model(axis, plot);
        if axis.is_empty() {
            text = text.replace("qr, qz", "qx, qy");
        }
        let message = read(&text).err().expect(plot).message;
        assert!(message.contains(expected), "{plot}: {message}");
    }
    let mut simulation = read(&model("axisymmetric", "revolve = 270\ncut = z, 0.4")).unwrap();
    simulation.write_no_files();
    let (solutions, _) = simulation.run(None, |_| {}).unwrap();
    let Picture::Scene(scene) = simulation.pictures(&solutions[0].state).unwrap().remove(0) else {
        panic!("no scene");
    };
    assert_eq!(scene.axes, ["x", "y", "z"]);
    let corners = scene.triangles.iter();
    for (corner, value) in corners.flat_map(|t| t.corners.into_iter().zip(t.values)) {
        let [x, y, z] = corner;
        assert!(z < 0.4 + 1e-12 && !(x < -1e-9 && y < -1e-9), "{corner:?}");
        // The solution between two cylinders, which a coarse mesh nearly has
        assert!(
            (value - x.hypot(y).log2()).abs() < 2e-3,
            "{corner:?} {value}"
        );
    }
    // Heat flows towards the axis.
    assert!(scene.arrows.len() > 50 && !scene.streamlines.is_empty());
    for arrow in &scene.arrows {
        let ([x, y, _], [u, v, w]) = (arrow.position, arrow.vector);
        let (inwards, around) = (x * u + y * v, x * v - y * u);
        assert!(inwards < 0.0, "{arrow:?}");
        // Between two positions around the axis, a side of the body is flat.
        assert!(
            around.abs() < 0.05 * inwards.abs() && w.abs() < 0.01 * inwards.abs(),
            "{arrow:?}"
        );
    }
    for (point, _) in scene.streamlines.iter().flatten() {
        assert!(point[2] <= 0.4 && point[0].abs().min(point[1].abs()) < 1e-9);
    }
}

#[test]
fn arrows_and_lines_follow_vectors() {
    // Heat flows along the first axis, faster where the second part conducts less.
    let model = |shape: &str, components: &str, plot: &str| {
        format!(
            "[geometry]
             {shape}
             [mesh]
             divisions = 4, 3, 3
             [material.any]
             conductivity = 1
             [heat]
             [heat.x_min]
             temperature = 2
             [heat.x_max]
             temperature = 0
             [plot.T]
             color = T
             arrows = {components}
             streamlines = {components}
             {plot}"
        )
    };
    let run = |text: String| {
        let mut simulation = Simulation::new(&text, Path::new(""), &[]).unwrap();
        simulation.write_no_files();
        let (solutions, _) = simulation.run(None, |_| {}).unwrap();
        match simulation.pictures(&solutions[0].state).unwrap().remove(0) {
            Picture::Scene(scene) => scene,
            Picture::Curves(_) => panic!("no scene"),
        }
    };
    let plane = model("rectangle = 0, 0, 2, 1", "qx, qy", "").replace("4, 3, 3", "4, 3");
    let body = model("box = 0, 0, 0, 2, 1, 1", "qx, qy, qz", "wireframe");
    let dense = body.replace("wireframe", "density = 1.5");
    let mut counts = Vec::new();
    for text in [plane, body, dense] {
        let scene = run(text);
        assert!(scene.arrows.len() > 50);
        for arrow in &scene.arrows {
            assert!((arrow.vector[0] - 1.0).abs() < 1e-6);
            assert!(arrow.vector[1].abs() + arrow.vector[2].abs() < 1e-6);
        }
        for line in &scene.streamlines {
            // From one end to the other, at the temperature that is there.
            let (first, last) = (line[0], line[line.len() - 1]);
            assert!(first.0[0] < 0.05 && last.0[0] > 1.95, "{first:?} {last:?}");
            assert!((first.0[1] - last.0[1]).abs() < 1e-6);
            for (position, value) in line {
                assert!((position[0] + value - 2.0).abs() < 1e-6);
            }
        }
        counts.push(scene.streamlines.len());
    }
    // Next to each other in the plane, and on a grid in the body
    assert!((12..=24).contains(&counts[0]), "{counts:?}");
    assert!((25..=80).contains(&counts[1]), "{counts:?}");
    assert!(counts[2] > 3 * counts[1] / 2, "{counts:?}");
}

#[test]
fn what_is_next_to_a_solid_follows_it_in_pictures() {
    // The solid moves by 1e-4 to the left and is as stiff as wanted.
    let text = "[geometry]
        rectangle = 0, 0, 2, 1
        [domains]
        left = 0, 0, 1, 1
        right = 1, 0, 2, 1
        [mesh]
        divisions = 20, 4
        [material.any]
        conductivity = 1
        youngs_modulus = 1
        poisson_ratio = 0
        [heat]
        domains = left
        [heat.x_min]
        temperature = 1
        [solid]
        domains = right
        [solid.x_max]
        displacement = -1e-4, 0";
    let mut simulation = Simulation::new(text, Path::new(""), &[]).unwrap();
    let (solutions, _) = simulation.run(None, |_| {}).unwrap();
    assert!(simulation.can_deform() && !simulation.moves_everywhere());
    let places = |name: &str| {
        let display = Display {
            name,
            is_deformed: true,
            ..Display::default()
        };
        match simulation.picture_of(display, &solutions[0].state).unwrap() {
            Picture::Scene(scene) => {
                // 5 % of the length are wanted, so 1000 is the exact limit.
                let factor = scene.exaggeration.unwrap();
                assert!((500.0..=1000.0).contains(&factor), "{factor}");
                let corners = scene.triangles.iter().flat_map(|t| t.corners);
                let limits = corners.fold([f64::INFINITY, 0.0], |[low, high], corner| {
                    [low.min(corner[0]), high.max(corner[0])]
                });
                (factor * 1e-4, limits)
            }
            Picture::Curves(_) => panic!("no scene"),
        }
    };
    // The temperature is only shown where it exists, up to the solid that has moved.
    let (shift, [low, high]) = places("T");
    assert!((high - (1.0 - shift)).abs() < 1e-6, "{high}");
    assert!(low.abs() < 0.1 * shift, "{low}");
    let (shift, [low, high]) = places("ux");
    assert!((low - (1.0 - shift)).abs() < 1e-6, "{low}");
    assert!((high - (2.0 - shift)).abs() < 1e-6, "{high}");
}

#[test]
fn a_mode_moves_in_both_directions() {
    let text = "[geometry]
        rectangle = 0, 0, 1, 0.1
        [mesh]
        divisions = 10, 1
        [material.any]
        density = 1
        youngs_modulus = 1
        poisson_ratio = 0.3
        [solid]
        [solid.x_min]
        fixed
        [study]
        modes = 1";
    let mut simulation = Simulation::new(text, Path::new(""), &[]).unwrap();
    let (solutions, _) = simulation.run(None, |_| {}).unwrap();
    let mode = &solutions[0];
    assert!(mode.is_oscillating());
    let display = Display {
        name: "uy",
        is_deformed: true,
        ..Display::default()
    };
    let height = |phase: f64| {
        let state = mode.at_phase(phase);
        match simulation
            .picture_at(display.clone(), &mode.state, &state)
            .unwrap()
        {
            Picture::Scene(scene) => {
                let corners = scene.triangles.iter().flat_map(|t| t.corners);
                corners.map(|corner| corner[1]).sum::<f64>() / scene.triangles.len() as f64
            }
            Picture::Curves(_) => panic!("no scene"),
        }
    };
    let rest = height(PI / 2.0);
    let [there, back] = [0.0, PI].map(|phase| height(phase) - rest);
    assert!(there.abs() > 0.02 && (there + back).abs() < 1e-9 * there.abs());
}

#[test]
fn a_body_that_nothing_holds_is_an_error() {
    let run = |side: &str, more: &str| {
        let text = "
        [geometry]
        [sketch]
        a = point -2, -0.5
        b = point 2, -0.5
        c = point 2, 0
        d = point -2, 0
        e = point -0.5, 0.01
        f = point 0.5, 0.01
        g = point 0.5, 1
        h = point -0.5, 1
        ground = line a, b
        s1 = line b, c
        floor = line c, d
        s2 = line d, a
        face = line e, f
        s3 = line f, g
        top = line g, h
        s4 = line h, e
        base = domain ground, s1, floor, s2
        body = domain face, s3, top, s4
        [mesh]
        size = 0.5
        [material.rubber]
        youngs_modulus = 1e6
        poisson_ratio = 0.3
        [solid]
        [solid.ground]
        fixed
        [solid.top]
        force = SIDE, -1000
        [solid.face]
        contact_with = floor
        [results]
        movement = average(body): ux
        "
        .replace("SIDE", side)
        .replace(
            "contact_with = floor",
            &format!("contact_with = floor{more}"),
        );
        let mut simulation = Simulation::new(&text, Path::new(""), &[]).unwrap();
        simulation.run(None, |_| ()).map(|_| ())
    };
    let message = run("100", "").unwrap_err().to_string();
    assert!(message.contains("without support"), "{message}");
    // Friction holds it, and nothing has to if no force acts in this direction.
    run("100", "\n        friction = 0.5").unwrap();
    run("0", "").unwrap();
}

#[test]
fn loads_of_plates_and_beams_add_up() {
    // 100 everywhere, 1000 on the right half and 10 there once more
    let results = solve(
        "
        [geometry]
        interval = 0, 2
        [domains]
        left = 0, 1
        right = 1, 2
        [mesh]
        divisions = 4
        [material.any]
        youngs_modulus = 1e9
        poisson_ratio = 0.3
        [beam]
        width = 0.1
        height = 0.1
        load = 100
        [beam.right]
        load = 1000
        [beam.again]
        domains = right
        load = 10
        [beam.x_min]
        clamped
        [results]
        held = reaction(x_min): w
        ",
    );
    check(&results, "held", -1210.0, 1e-9);
}

#[test]
fn corners_do_not_depend_on_the_order() {
    let corner = |first: &str, second: &str| {
        let text = format!(
            "
            [geometry]
            rectangle = 0, 0, 1, 1
            [mesh]
            divisions = 2, 2
            [material.any]
            conductivity = 1
            [heat]
            {first}
            {second}
            [results]
            corner = at(0, 0): T
            "
        );
        solve(&text)
    };
    let [left, below] = [
        "[heat.x_min]\ntemperature = 100",
        "[heat.y_min]\ntemperature = 20",
    ];
    check(&corner(left, below), "corner", 60.0, 1e-12);
    check(&corner(below, left), "corner", 60.0, 1e-12);
}

/// Constants of nature as in the program.
const FARADAY: f64 = 96_485.332_12;
const THERMAL_VOLTAGE: f64 = 8.314_462_618 * 298.15 / FARADAY;

/// The distribution of a reaction by Newman and Tobias.
#[test]
fn porous_electrodes_share_a_reaction() {
    let results = solve(
        "
        [geometry]
        interval = 0, 1e-4
        [mesh]
        divisions = 20
        [domains]
        porous = 0, 1e-4
        [material.a]
        electrical_conductivity = 0.5
        ionic_conductivity = 0.2
        [electric]
        kind = currents
        [electric.x_max]
        potential = 0
        [electrolyte]
        [electrolyte.x_min]
        current_density = -30
        [electrode.porous]
        area = 1e6
        exchange_current = 2
        equilibrium = 0.1
        kinetics = linear
        [results]
        front = average(x_min): reaction_porous
        back = average(x_max): reaction_porous
        total = integral: 1e6*reaction_porous
        ",
    );
    let (metal, liquid) = (0.5, 0.2);
    let resistance: f64 = 1.0 / metal + 1.0 / liquid;
    let ratio = (1e6 * 2.0 / THERMAL_VOLTAGE * resistance).sqrt() * 1e-4;
    let share = liquid / (metal + liquid);
    let slope = |y: f64| {
        let first = (1.0 - share) * (ratio * y).sinh();
        let second = (share + (1.0 - share) * ratio.cosh()) / ratio.sinh();
        30.0 / 1e6 * ratio / 1e-4 * (second * (ratio * y).cosh() - first)
    };
    check(&results, "front", slope(0.0), 1e-4);
    check(&results, "back", slope(1.0), 1e-4);
    check(&results, "total", 30.0, 1e-9);
}

/// Metal dissolves on one side and is deposited on the other one. The concentration falls
/// in between, and its difference is a voltage of its own.
#[test]
fn currents_need_a_difference_in_concentration() {
    let results = solve(
        "
        [geometry]
        interval = 0, 1e-2
        [mesh]
        divisions = 10
        [material.a]
        ionic_conductivity = 5
        diffusivity = 1e-9
        transference_number = 0.4
        thermodynamic_factor = 1.5
        [electrolyte]
        initial = 1000
        [electrode.anode]
        boundaries = x_min
        current = 8
        exchange_current = 3
        equilibrium = 0.2
        [electrode.cathode]
        boundaries = x_max
        potential = 0
        exchange_current = sqrt(ce/1000)
        equilibrium = 0.2
        transfer = 0.3, 0.7
        [results]
        high = average(x_min): ce
        low = average(x_max): ce
        potential = average: potential_anode
        out = average(x_max): reaction_cathode
        ",
    );
    let half = 8.0 * 0.6 / (FARADAY * 1e-9) * 0.5e-2;
    let (high, low) = (1000.0 + half, 1000.0 - half);
    let overpotential = |exchange: f64, current: f64, [a, c]: [f64; 2]| {
        let (mut below, mut above) = (-1.0, 1.0);
        for _ in 0..100 {
            let x = 0.5 * (below + above);
            let forward = (a * x / THERMAL_VOLTAGE).exp();
            if exchange * (forward - (-c * x / THERMAL_VOLTAGE).exp()) < current {
                below = x;
            } else {
                above = x;
            }
        }
        below
    };
    let anode = overpotential(3.0, 8.0, [0.5, 0.5]);
    let cathode = overpotential((low / 1000.0).sqrt(), -8.0, [0.3, 0.7]);
    let resistance = 8.0 * 1e-2 / 5.0;
    let cell = 2.0 * THERMAL_VOLTAGE * 0.6 * 1.5 * (high / low).ln();
    check(&results, "high", high, 1e-6);
    check(&results, "low", low, 1e-6);
    check(&results, "out", -8.0, 1e-6);
    let expected = anode - cathode + resistance + cell;
    check(&results, "potential", expected, 1e-4);
}

/// A constant flux leaves spheres.
#[test]
fn particles_run_empty() {
    let model = |end: f64| {
        solve(&format!(
            "
            [geometry]
            interval = 0, 1e-4
            [mesh]
            divisions = 2
            [domains]
            porous = 0, 1e-4
            [material.a]
            ionic_conductivity = 1e6
            [electrolyte]
            [electrolyte.x_min]
            potential = 0
            [electrode.porous]
            active_fraction = 0.5
            current = 60
            exchange_current = 1
            equilibrium = 1 - 0.5*filling
            particle_radius = 5e-6
            particle_diffusivity = 2e-14
            maximum_concentration = 3e4
            initial_filling = 0.8
            [study]
            end = {end}
            tolerance = 1e-5
            [results]
            surface = average: filling_porous
            mean = average: mean_filling_porous"
        ))
    };
    let (radius, diffusivity) = (5e-6, 2e-14);
    // The area of the spheres is 30 times that of the electrode.
    let flux = 60.0 / 30.0 / (FARADAY * 3e4);
    for end in [10.0, 600.0] {
        let time = diffusivity * end / (radius * radius);
        // Solutions of `tan(x) = x`.
        let series = (1..200).map(|n| {
            let (mut low, mut high) = (f64::from(n) * PI, (f64::from(n) + 0.5) * PI - 1e-12);
            for _ in 0..60 {
                let x = 0.5 * (low + high);
                if x.tan() < x { low = x } else { high = x }
            }
            (-low * low * time).exp() / (low * low)
        });
        let depth = 3.0 * time + 0.2 - 2.0 * series.sum::<f64>();
        let results = model(end);
        let surface = 0.8 - flux * radius / diffusivity * depth;
        check(&results, "surface", surface, 1e-4);
        check(&results, "mean", 0.8 - 3.0 * flux * end / radius, 1e-6);
    }
}

/// Iron dissolves as fast as oxygen arrives.
#[test]
fn oxygen_limits_corrosion() {
    let results = solve(
        "
        [geometry]
        interval = 0, 2e-2
        [domains]
        steel = 0, 1e-2
        water = 1e-2, 2e-2
        [mesh]
        divisions = 4
        [material.steel]
        domains = steel
        electrical_conductivity = 1e3
        [material.water]
        domains = water
        ionic_conductivity = 5
        [electric]
        kind = currents
        domains = steel
        [electrolyte]
        domains = water
        [electrolyte.x_max]
        potential = 0
        [electrode.wall]
        boundaries = steel/water
        [reaction.iron]
        electrode = wall
        exchange_current = 1e-2
        equilibrium = -0.6
        transfer = 1, 1
        [reaction.oxygen]
        electrode = wall
        exchange_current = 1e-4
        equilibrium = 0.6
        limiting_current = 0.5
        [results]
        potential = average(x_min): V
        iron = average(steel/water): reaction_iron
        oxygen = average(steel/water): reaction_oxygen
        ",
    );
    check(&results, "iron", 0.5, 1e-4);
    check(&results, "oxygen", -0.5, 1e-4);
    let potential = -0.6 + THERMAL_VOLTAGE * 25_f64.asinh();
    check(&results, "potential", potential, 1e-4);
}

/// The lithium-ion cell of the examples, compared with an independent solution by finite
/// volumes along the cell and along the radius of the particles.
#[test]
fn lithium_moves_through_a_cell() {
    let text = include_str!("../../../examples/battery.model");
    let text = text.split("[output]").next().unwrap();
    assert!(text.contains("end = 1.3*hour/rate"));
    let most = text.replace("end = 1.3*hour/rate", "end = 0.75*hour");
    let text = &most;
    // All that the voltage loses becomes heat.
    let text = format!(
        "{text}
        [heat]
        initial = 298.15
        [global.heat]
        [global.heat.x_max]
        integral = -current*V
        [global.heat.negative]
        integral = -1.8e5*reaction_negative*graphite(filling_negative)
        [global.heat.positive]
        integral = -1.5e5*reaction_positive*oxide(stretch*filling_positive)"
    );
    let text = text
        .replace(
            "[results]",
            "[results]\nheat = average: heat\nstored = integral: 2e6*(T - 298.15)",
        )
        .replace("temperature = 298.15", "")
        .replace(
            "porosity",
            "conductivity = 1\ndensity = 2000\nheat_capacity = 1000\nporosity",
        );
    let results = solve(&text);
    let heat = find(&results, "heat");
    assert!(heat > 1e3);
    check(&results, "stored", heat, 1e-4);

    let results = solve(&most);
    check(&results, "voltage", 3.58106, 1e-3);
    check(&results, "negative_filling", 0.351959, 1e-4);
    check(&results, "positive_filling", 0.862253, 1e-4);
    check(&results, "most_salt", 1165.12, 1e-3);
    check(&results, "least_salt", 840.55, 1e-3);
}

/// A wall with a thin resistance cools down like a single number.
#[test]
fn studies_end_at_a_limit() {
    let model = |study: &str| {
        solve(&format!(
            "
            [geometry]
            interval = 0, 1
            [mesh]
            divisions = 1
            [material.a]
            conductivity = 1e6
            density = 1
            heat_capacity = 100
            [heat]
            initial = 100
            [heat.x_max]
            convection = 10, 0
            [study]
            end = 100
            {study}
            [results]
            mean = average: T
            time = average: t
            left = mean/100"
        ))
    };
    let time = 10.0 * 4_f64.ln();
    for limit in ["stop = mean < 25", "stop = left < 1/4"] {
        let results = model(&format!("{limit}\ntolerance = 1e-6"));
        check(&results, "mean", 25.0, 2e-4);
        check(&results, "time", time, 1e-3);
    }
    // Steps of constant length end behind the limit, and others are never reached.
    let results = model("step = 0.1\nstop = mean < 25");
    let end = find(&results, "time");
    assert!(end > time && end < time + 0.2, "{end}");
    let results = model("stop = mean > 200");
    check(&results, "time", 100.0, 1e-9);
}

/// The wave that leaves through a port relative to the one that enters, for a layer with a
/// permittivity of 3 in a waveguide: the exact amplitude and phase of both ends.
fn layer_in_waveguide(cutoff: f64, frequency: f64) -> [[f64; 2]; 2] {
    // Lengths before, in and behind the layer.
    let [before, inside, behind] = [0.01, 0.008, 0.012];
    let k = TAU * frequency / SPEED_OF_LIGHT;
    let outer = (k * k - cutoff * cutoff).sqrt();
    let inner = (3.0 * k * k - cutoff * cutoff).sqrt();
    // The denominator of both amplitudes, without the phase of the waves outside.
    let (sin, cos) = (inner * inside).sin_cos();
    let real = 2.0 * cos;
    let imaginary = (outer / inner + inner / outer) * sin;
    let size = real.hypot(imaginary);
    let phase = imaginary.atan2(real).to_degrees();
    let reflected = (outer / inner - inner / outer) * sin;
    let turn = |length: f64| (outer * length).to_degrees();
    [
        [
            reflected.abs() / size,
            90.0 * reflected.signum() - phase - turn(2.0 * before),
        ],
        [2.0 / size, -phase - turn(before + behind)],
    ]
}

/// Compares the ports of a waveguide with a layer to the exact values.
fn check_ports(sections: &str, cutoff: f64, frequency: f64) {
    let results = oscillate(&format!(
        "
        {sections}
        [material.air]
        domains = rest
        [material.layer]
        domains = layer
        relative_permittivity = 3
        [study]
        frequency = {frequency}
        [results]
        reflected = port(first): amplitude
        first_phase = port(first): phase
        transmitted = port(second): amplitude
        second_phase = port(second): phase
        first_power = port(first): power
        second_power = port(second): power
        total = first_power + second_power"
    ));
    let value = |index: usize| results[index].1[0];
    let exact = layer_in_waveguide(cutoff, frequency);
    for (index, [amplitude, phase]) in exact.into_iter().enumerate() {
        let [found, angle] = [value(2 * index), value(2 * index + 1)];
        println!("{found} at {angle} instead of {amplitude} at {phase}");
        assert!((found - amplitude).abs() < 2e-3);
        let difference = (angle - phase + 180.0).rem_euclid(360.0) - 180.0;
        assert!(difference.abs() < 0.3);
    }
    // All that enters leaves.
    let total = value(6);
    assert!((total - 2.0).abs() < 2e-3, "{total}");
}

#[test]
fn ports_give_the_exact_transmission() {
    let width = 0.02286;
    check_ports(
        &format!(
            "
            [geometry]
            box = 0, 0, 0, 0.03, {width}, 0.01016
            [domains]
            layer = 0.01, 0, 0, 0.018, {width}, 0.01016
            [mesh]
            divisions = 15, 8, 3
            [waves]
            [waves.walls]
            boundaries = y_min, y_max, z_min, z_max
            conductor
            [waves.first]
            boundaries = x_min
            port = TE10
            power = 2
            [waves.second]
            boundaries = x_max
            port = TE10"
        ),
        PI / width,
        1e10,
    );
    // A coaxial cable
    check_ports(
        "
        [geometry]
        axisymmetric
        rectangle = 0.001, 0, 0.0035, 0.03
        [domains]
        layer = 0.001, 0.01, 0.0035, 0.018
        [mesh]
        divisions = 6, 30
        [waves]
        polarization = in_plane
        [waves.walls]
        boundaries = x_min, x_max
        conductor
        [waves.first]
        boundaries = y_min
        port = TEM
        power = 2
        [waves.second]
        boundaries = y_max
        port = TEM",
        0.0,
        5e9,
    );
    // Between two plates, with a field along the waveguide
    check_ports(
        "
        [geometry]
        rectangle = 0, 0, 0.03, 0.01
        [domains]
        layer = 0.01, 0, 0.018, 0.01
        [mesh]
        divisions = 60, 16
        [waves]
        [waves.walls]
        boundaries = y_min, y_max
        conductor
        [waves.first]
        boundaries = x_min
        port = TE1
        power = 2
        [waves.second]
        boundaries = x_max
        port = TE1",
        PI / 0.01,
        2e10,
    );
}

/// Waves pass an empty waveguide only if the pattern of the ports is right.
#[test]
fn ports_fit_round_waveguides() {
    let check = |geometry: &str, ports: [&str; 3], cutoff: f64, frequency: f64| {
        let [first, second, mode] = ports;
        let results = oscillate(&format!(
            "
            {geometry}
            conductor
            [material.air]
            [waves.first]
            boundaries = {first}
            port = {mode}
            power = 1
            phase = 40
            [waves.second]
            boundaries = {second}
            port = {mode}
            [study]
            frequency = {frequency}
            [results]
            reflected = port(first): decibel
            transmitted = port(second): amplitude
            phase = port(second): phase"
        ));
        let value = |index: usize| results[index].1[0];
        println!("{mode}: {} {} {}", value(0), value(1), value(2));
        assert!(value(0) < -50.0);
        assert!((value(1) - 1.0).abs() < 1e-3);
        let k = TAU * frequency / SPEED_OF_LIGHT;
        let phase = 40.0 - (0.03 * (k * k - cutoff * cutoff).sqrt()).to_degrees();
        let difference = (value(2) - phase + 180.0).rem_euclid(360.0) - 180.0;
        assert!(difference.abs() < 0.3, "{difference}");
    };
    let tube = "
        [geometry]
        shapes = guide
        [shape.guide]
        cylinder = 0, 0, 0, 0, 0, 0.03, 0.012
        [mesh]
        size = 0.004
        [waves]
        [waves.walls]
        boundaries = guide_side";
    let ends = |mode| ["guide_bottom", "guide_top", mode];
    check(tube, ends("TE11"), 1.841_183_781 / 0.012, 1.2e10);
    check(tube, ends("TM01"), 2.404_825_558 / 0.012, 1.2e10);
    let cable = "
        [geometry]
        shapes = guide
        [shape.outer]
        cylinder = 0, 0, 0, 0, 0, 0.03, 0.007
        [shape.inner]
        cylinder = 0, 0, 0, 0, 0, 0.03, 0.003
        [shape.guide]
        difference = outer, inner
        [mesh]
        size = 0.003
        [waves]
        [waves.walls]
        boundaries = outer_side, inner_side";
    check(cable, ["outer_bottom", "outer_top", "TEM"], 0.0, 5e9);
    let half = |polarization: &str| {
        format!(
            "
            [geometry]
            axisymmetric
            rectangle = 0, 0, 0.012, 0.03
            [mesh]
            divisions = 8, 20
            [waves]
            polarization = {polarization}
            [waves.walls]
            boundaries = x_max"
        )
    };
    let ends = |mode| ["y_min", "y_max", mode];
    check(
        &half("in_plane"),
        ends("TM01"),
        2.404_825_558 / 0.012,
        1.2e10,
    );
    check(
        &half("out_of_plane"),
        ends("TE01"),
        3.831_705_970 / 0.012,
        2e10,
    );
}

/// The result does not depend on whether the imaginary part has a field of its own.
#[test]
fn ports_work_next_to_steady_physics() {
    let results = solve(
        "
        [geometry]
        rectangle = 0, 0, 0.03, 0.02286
        [mesh]
        divisions = 30, 16
        [material.lossy]
        relative_permittivity = 1
        electrical_conductivity = 0
        [waves]
        frequency = 1e10
        [waves.walls]
        boundaries = y_min, y_max
        conductor
        [waves.x_min]
        port = TE1
        power = 3
        [waves.x_max]
        port = TE1
        [results]
        power = port(x_max): power
        phase = port(x_max): phase
        reflected = port(x_min): amplitude",
    );
    check(&results, "power", 3.0, 1e-3);
    let k = TAU * 1e10 / SPEED_OF_LIGHT;
    let along = (k * k - (PI / 0.02286_f64).powi(2)).sqrt();
    let turns = (-0.03 * along).to_degrees() + 360.0;
    check(&results, "phase", turns, 1e-3);
    assert!(find(&results, "reflected") < 2e-3);
}

#[test]
fn ports_refuse_other_modes() {
    let message = |port: &str, frequency: &str| {
        let conditions = format!(
            "[waves]\nfrequency = {frequency}\n[waves.walls]\nboundaries = y_min, y_max\n\
             conductor\n[waves.x_min]\n{port}\n[waves.x_max]\nopen"
        );
        refusal(&conditions).unwrap_or_default()
    };
    assert!(message("port = TE10", "2e8").contains("TE1, TE2"));
    // Half a wave across is 1.5e8 Hz.
    assert!(message("port = TE1", "1e8").contains("only above 1.498962e8 Hz"));
    assert_eq!(message("port = TE1", "2e8"), "");
    assert!(message("port = TE1\npower = -1", "2e8").contains("≥ 0"));
}

/// The intensity in each direction of a small cloud of currents, which is that of a dipole.
#[test]
fn dipoles_radiate_into_the_distance() {
    let k = TAU * 1e9 / SPEED_OF_LIGHT;
    let vacuum = 376.730_313;
    // The cloud extends over a part of the wavelength.
    let spread = |size: f64| (-(k * size).powi(2) / 4.0).exp();
    let results = oscillate(
        "
        [geometry]
        box = 0, 0, 0, 0.25, 0.25, 0.25
        [domains]
        near = 0, 0, 0, 0.15, 0.15, 0.15
        [mesh]
        divisions = 10, 10, 10
        [material.air]
        [waves]
        [waves.layer]
        domains = rest
        absorbing
        [waves.near]
        current_density = 0, 0, exp(-(x^2 + y^2 + z^2)/0.03^2)
        [waves.z_min]
        conductor
        [far_field]
        boundaries = rest/near
        electric_symmetry = z
        magnetic_symmetry = x, y
        [study]
        frequency = 1e9
        [results]
        largest = far_field(max): directivity
        decibel = far_field(max): decibel
        inclined = far_field(1, 0, 1): directivity
        side = far_field(0, 2, 0): intensity",
    );
    let results: Vec<_> = results.into_iter().map(|(n, v)| (n, v[0])).collect();
    let moment = PI.powf(1.5) * 0.03_f64.powi(3) * spread(0.03);
    let intensity = vacuum * (k * moment).powi(2) / (32.0 * PI * PI);
    check(&results, "largest", 1.5, 2e-3);
    check(&results, "decibel", 10.0 * 1.5_f64.log10(), 5e-3);
    check(&results, "inclined", 0.75, 2e-3);
    check(&results, "side", intensity, 2e-3);

    // A wire that is not in the middle
    let results = oscillate(
        "
        [geometry]
        rectangle = -0.3, -0.3, 0.3, 0.3
        [domains]
        near = -0.2, -0.2, 0.2, 0.2
        [mesh]
        divisions = 60, 60
        [material.air]
        [waves]
        [waves.layer]
        domains = rest
        absorbing
        [waves.near]
        current_density = exp(-((x - 0.05)^2 + (y + 0.03)^2)/0.02^2)
        [far_field]
        boundaries = rest/near
        [study]
        frequency = 1e9
        [results]
        largest = far_field(max): directivity
        inclined = far_field(1, 1): directivity
        side = far_field(1, 0): intensity",
    );
    let results: Vec<_> = results.into_iter().map(|(n, v)| (n, v[0])).collect();
    let current = PI * 0.02 * 0.02 * spread(0.02);
    check(&results, "largest", 1.0, 1e-3);
    check(&results, "inclined", 1.0, 1e-3);
    let intensity = vacuum * k / (16.0 * PI) * current * current;
    check(&results, "side", intensity, 2e-3);
}

/// A rod of a quarter of a wavelength has the field of a thin half-wave dipole: a directivity
/// of 1.6409, and twice this above a plate.
#[test]
fn antennas_have_their_directivity() {
    let model = |plane: &str| {
        oscillate(&format!(
            "
            [geometry]
            axisymmetric
            rectangle = 0, 0, 0.42, 0.42
            [domains]
            near = 0, 0, 0.3, 0.3
            [mesh]
            divisions = 42, 42
            [material.air]
            [waves]
            polarization = in_plane
            [waves.layer]
            domains = rest
            absorbing
            [waves.near]
            # A current along the axis as in a thin rod
            current_density = 0, exp(-(r/0.015)^2)*cos(min(z*{k}, pi/2))
            [waves.y_min]
            conductor
            [far_field]
            boundaries = rest/near
            {plane} = z
            [study]
            frequency = 1e9
            [results]
            largest = far_field(max): directivity
            side = far_field(1, 0): directivity
            below = far_field(1, -1): directivity",
            k = TAU * 1e9 / SPEED_OF_LIGHT,
        ))
    };
    let results = model("electric_symmetry");
    let value = |results: &[(String, [f64; 3])], index: usize| results[index].1[0];
    println!("{results:?}");
    assert!((value(&results, 0) / 1.6409 - 1.0).abs() < 1e-2);
    assert!((value(&results, 1) / 1.6409 - 1.0).abs() < 1e-2);
    let above = model("ground");
    let ratio = value(&above, 0) / value(&results, 0);
    assert!((ratio - 2.0).abs() < 1e-9);
    assert_eq!(value(&above, 2), 0.0);

    let message = refusal(
        "[waves]\nfrequency = 1e9\n[waves.x_min]\nopen\n[far_field]\nboundaries = x_min, y_min",
    );
    assert!(message.unwrap().contains("closed surface"));
}

#[test]
fn polyhedral_meshes_carry_all_physics() {
    // A single cube in the format of OpenFOAM, whose lengths are in meters.
    let case = std::env::temp_dir().join(format!("weakform_foam_{}", std::process::id()));
    let mesh = case.join("constant/polyMesh");
    std::fs::create_dir_all(&mesh).unwrap();
    let corners = "(0 0 0) (1 0 0) (0 1 0) (1 1 0) (0 0 1) (1 0 1) (0 1 1) (1 1 1)";
    let faces = "4(0 4 6 2) 4(1 3 7 5) 4(0 1 5 4) 4(2 6 7 3) 4(0 2 3 1) 4(4 5 7 6)";
    let patch = |name: &str, count: usize, start: usize| {
        format!("{name} {{ type patch; nFaces {count}; startFace {start}; }}\n")
    };
    let patches = [("left", 1, 0), ("right", 1, 1), ("sides", 4, 2)];
    let patches: String = patches
        .map(|(name, n, start)| patch(name, n, start))
        .concat();
    for (name, text) in [
        ("points", format!("8({corners})")),
        ("faces", format!("6({faces})")),
        ("owner", "6{0}".to_owned()),
        ("neighbour", "0()".to_owned()),
        ("boundary", format!("3({patches})")),
    ] {
        std::fs::write(mesh.join(name), text).unwrap();
    }
    let text = "
        [geometry]
        foam = constant/polyMesh/points
        [material.cube]
        conductivity = 2
        [heat]
        [heat.left]
        temperature = 1
        [heat.right]
        temperature = 4
        [results]
        heat = reaction(right): T
        middle = at(0.5, 0.4, 0.3): T
        ";
    let mut simulation = Simulation::new(text, &case, &[]).unwrap();
    std::fs::remove_dir_all(&case).unwrap();
    let (solutions, _) = simulation.run(None, |_| ()).unwrap();
    let results = simulation.results(&solutions[0].state).unwrap();
    check(&results, "heat", 6.0, 1e-9);
    check(&results, "middle", 2.5, 1e-9);
}

#[test]
fn a_moving_liquid_is_heated_by_the_currents_it_feels() {
    // A liquid moves with a speed of 1 through a field of 1 and between electrodes, half of
    // whose voltage drives the current of 1.5.
    let results = solve(
        "
        [geometry]
        rectangle = 0, 0, 1, 1
        [mesh]
        divisions = 4, 4
        [material.f]
        density = 1
        viscosity = 1e-3
        conductivity = 1
        heat_capacity = 1
        electrical_conductivity = 1
        [flow]
        order = 2
        [flow.all]
        boundaries = x_min, y_min, y_max
        velocity = 1, 0
        [electric]
        kind = currents
        magnetic_field = 0, 0, 1
        [electric.y_min]
        potential = 0
        [electric.y_max]
        potential = 0.5
        [heat]
        order = 2
        [heat.x_min]
        temperature = 0
        [results]
        power = integral: joule_heating
        carried = integral(x_max): T*vx
        back = reaction(x_min): T
        ",
    );
    check(&results, "power", 2.25, 1e-9);
    let balance = find(&results, "carried") - find(&results, "back");
    assert!((balance - 2.25).abs() < 1e-3, "{balance}");
}

#[test]
fn sources_do_not_disturb_what_a_flow_carries() {
    for method in ["order = 1", "method = volumes"] {
        let results = solve(&format!(
            "
            [geometry]
            rectangle = 0, 0, 1, 0.25
            [mesh]
            divisions = 16, 2
            [material.f]
            density = 1
            viscosity = 1
            conductivity = 1e-3
            heat_capacity = 1
            [flow]
            {method}
            [flow.sides]
            boundaries = x_min, y_min, y_max
            velocity = 1, 0
            [heat]
            order = 1
            source = 2*x
            [heat.x_min]
            temperature = 0
            [results]
            middle = at(0.5, 0.125): T
            "
        ));
        // Far from the outlet, conduction adds 2e-3*x to x^2.
        check(&results, "middle", 0.251, 5e-3);
    }
}

#[test]
fn changing_voltages_displace_charges() {
    let results = solve(
        "
        [geometry]
        interval = 0, 1
        [mesh]
        divisions = 2
        [material.m]
        electrical_conductivity = 1e-9
        relative_permittivity = 100
        [electric]
        kind = currents
        displacement_current
        [electric.x_min]
        potential = t
        [electric.x_max]
        potential = 0
        [study]
        end = 1
        step = 0.25
        [results]
        current = reaction(x_min): V
        ",
    );
    check(&results, "current", 1e-9 + 100.0 * 8.854_187_8e-12, 1e-6);
}

#[test]
fn a_stationary_state_keeps_the_salt_in_the_pores() {
    let results = solve(
        "
        [geometry]
        interval = 0, 2e-4
        [domains]
        a = 0, 1e-4
        b = 1e-4, 2e-4
        [mesh]
        divisions = 8
        [material.a]
        domains = a
        porosity = 0.2
        ionic_conductivity = 1
        diffusivity = 1e-9
        transference_number = 0.4
        [material.b]
        domains = b
        ionic_conductivity = 1
        diffusivity = 1e-9
        transference_number = 0.4
        [electrolyte]
        initial = 1000
        [electrode.l]
        boundaries = x_min
        current = 100
        exchange_current = 10
        equilibrium = 0
        [electrode.r]
        boundaries = x_max
        potential = 0
        exchange_current = 10
        equilibrium = 0
        [results]
        in_pores = integral(a): 0.2*ce
        free = integral(b): ce
        amount = in_pores + free
        ",
    );
    check(&results, "amount", 0.12, 1e-6);
}

#[test]
fn waves_leave_lossy_materials_without_reflection() {
    // The loss tangent is 1.
    let results = oscillate(
        "
        [geometry]
        rectangle = 0, 0, 0.3, 0.05
        [mesh]
        divisions = 60, 1
        [material.m]
        loss_tangent = 0.4
        electrical_conductivity = 0.6*2*pi*1e9*8.8541878e-12
        [waves]
        polarization = out_of_plane
        [waves.x_min]
        open
        incoming = 1
        [waves.x_max]
        open
        [study]
        frequency = 1e9
        [results]
        start = at(0, 0.02): Ez
        end = at(0.3, 0.02): Ez
        largest = max(x_max): Ez
        ",
    );
    let decay = (0.5 * (2.0_f64.sqrt() - 1.0)).sqrt() * TAU * 1e9 / SPEED_OF_LIGHT;
    let end = (-0.3 * decay).exp();
    let amplitudes = [results[0].1[1], results[1].1[1], results[2].1[0]];
    for (amplitude, expected) in amplitudes.into_iter().zip([1.0, end, end]) {
        assert!((amplitude / expected - 1.0).abs() < 1e-4, "{amplitude}");
    }
}

#[test]
fn materials_of_waves_are_complex() {
    // Losses of both fields, also magnetic ones, with an exact wavenumber.
    let results = oscillate(
        "
        [geometry]
        rectangle = 0, 0, 0.3, 0.05
        [mesh]
        divisions = 80, 1
        [material.m]
        relative_permittivity = 2 - 0.1*i
        relative_permeability = 1.5 - 0.3*i
        [waves]
        [waves.x_min]
        open
        incoming = 1
        [waves.x_max]
        open
        [study]
        frequency = 1e9
        [results]
        start = at(0, 0.02): Ez
        end = at(0.3, 0.02): Ez
        in = integral(x_min): Sx
        out = integral(x_max): Sx
        heat = integral: wave_heating
        ",
    );
    // (2 - 0.1 i) (1.5 - 0.3 i) = 2.97 - 0.75 i
    let size = 2.97_f64.hypot(0.75);
    let decay = (0.5 * (size - 2.97)).sqrt() * TAU * 1e9 / SPEED_OF_LIGHT;
    check_close(results[0].1[1], 1.0, 1e-4);
    check_close(results[1].1[1], (-0.3 * decay).exp(), 1e-3);
    let [entering, leaving, heat] = [2, 3, 4].map(|i| results[i].1[0]);
    check_close(heat, entering - leaving, 1e-3);
}

#[test]
fn stresses_contain_the_losses_of_a_material() {
    // Without inertia the stress is that of the load, whatever the modulus.
    let results = oscillate(
        "
        [geometry]
        rectangle = 0, 0, 1, 0.1
        [mesh]
        divisions = 4, 1
        [material.m]
        youngs_modulus = 1e6*(1 + 0.5*(2*i)^0.3)
        poisson_ratio = 0
        density = 1e-9
        [solid]
        [solid.x_min]
        fixed
        [solid.x_max]
        force = 3 + 4*i, 0
        [study]
        frequency = 1
        [results]
        stress = at(0.5, 0.05): sxx
        end = at(1, 0.05): ux
        support = reaction(x_min): ux
        ",
    );
    check_close(results[2].1[1], 0.5, 1e-6);
    check_close(results[2].1[2], (-4.0_f64).atan2(-3.0), 1e-6);
    let [stress, end] = [0, 1].map(|index| results[index].1);
    check_close(stress[1], 5.0, 1e-9);
    check_close(stress[2], 4.0_f64.atan2(3.0), 1e-9);
    let (size, angle) = (0.5 * 2.0_f64.powf(0.3), 0.15 * PI);
    let modulus = [1.0 + size * angle.cos(), size * angle.sin()];
    check_close(end[1], 5e-6 / modulus[0].hypot(modulus[1]), 1e-9);
    check_close(end[2], stress[2] - modulus[1].atan2(modulus[0]), 1e-9);
}

#[test]
fn reactions_contain_inertia() {
    // A bar that is far from resonance moves as a whole with its support.
    let results = oscillate(
        "
        [geometry]
        rectangle = 0, 0, 1, 0.1
        [mesh]
        divisions = 4, 1
        [material.m]
        youngs_modulus = 1e11
        poisson_ratio = 0
        density = 1000
        [solid]
        inertia
        [solid.x_min]
        displacement = 1e-3, 0
        [study]
        frequency = 2
        [results]
        support = reaction(x_min): ux
        ",
    );
    // The mass times the acceleration
    check_close(results[0].1[1], 100.0 * (2.0 * TAU).powi(2) * 1e-3, 1e-6);
    check_close(results[0].1[2].abs(), PI, 1e-6);
}

#[test]
fn walls_that_move_feel_the_current_friction() {
    // The gap between both plates becomes twice as wide.
    let results = solve(
        "
        [geometry]
        rectangle = 0, 0, 1, 1
        [mesh]
        divisions = 2, 2
        [material.f]
        density = 1e-9
        viscosity = 1
        [flow]
        deforms
        [flow.y_min]
        wall
        mesh_displacement = 0, 0
        [flow.y_max]
        velocity = 1, 0
        mesh_displacement = 0, 1
        [flow.sides]
        boundaries = x_min, x_max
        velocity = free, 0
        mesh_displacement = 0, free
        [results]
        mean = average(y_min): friction_x
        largest = max(y_min): friction_x
        ",
    );
    check(&results, "mean", 0.5, 1e-6);
    check(&results, "largest", 0.5, 1e-6);
}

#[test]
fn the_pressure_on_a_solid_turns_with_it() {
    // A quarter turn and a compression by 5 %.
    let results = solve(
        "
        [geometry]
        rectangle = 0, 0, 1, 1
        [mesh]
        divisions = 2, 2
        [material.s]
        youngs_modulus = 1e9
        poisson_ratio = 0
        [solid]
        large_deformation
        out_of_plane = stress
        [solid.i]
        boundaries = x_min, x_max, y_min, y_max
        displacement = -0.95*y - x, x - y
        [results]
        mean = average(y_min): contact_pressure
        largest = max(y_min): contact_pressure
        ",
    );
    let pressure = 0.5e9 * (1.0 / 0.95 - 0.95);
    check(&results, "mean", pressure, 1e-6);
    check(&results, "largest", pressure, 1e-6);
}

#[test]
fn a_moving_mesh_around_an_axis_does_not_disturb_wind() {
    let results = solve(
        "
        [geometry]
        axisymmetric
        rectangle = 0, 0, 1, 0.5
        [mesh]
        size = 0.2
        [moving_mesh]
        [moving_mesh.x_max]
        displacement = 0.3*sin(5*t), 0
        [moving_mesh.ends]
        boundaries = y_min, y_max
        displacement = free, 0
        [gas]
        method = volumes
        heat_capacity_ratio = 1.4
        gas_constant = 1
        initial = 1, 0, 1, 1
        [gas.open]
        boundaries = x_max, y_min, y_max
        state = 1, 0, 1, 1
        [study]
        end = 0.2
        step = 0.02
        [results]
        thinnest = min: rho
        densest = max: rho
        sideways = max: abs(vr)
        ",
    );
    check(&results, "thinnest", 1.0, 1e-7);
    check(&results, "densest", 1.0, 1e-7);
    assert!(find(&results, "sideways") < 1e-7);
}

#[test]
fn a_gas_in_a_porous_ring_stays_at_rest() {
    let results = solve(
        "
        [geometry]
        axisymmetric
        rectangle = 0, 0, 0.7, 0.3
        [domains]
        gas = 0, 0, 0.5, 0.3
        wall = 0.5, 0, 0.7, 0.3
        [mesh]
        size = 0.1
        [material.sponge]
        domains = wall
        permeability = 1e-10
        viscosity = 1e-5
        porosity = 0.3
        [gas]
        domains = gas
        method = volumes
        heat_capacity_ratio = 1.4
        gas_constant = 1
        initial = 1, 0, 0, 1
        [porous]
        domains = wall
        initial = 1
        [porous.x_max]
        pressure = 1
        [study]
        end = 0.1
        step = 0.01
        [results]
        thinnest = min(gas): rho
        fastest = max(gas): speed
        ",
    );
    check(&results, "thinnest", 1.0, 1e-9);
    assert!(find(&results, "fastest") < 1e-9);
}

#[test]
fn heat_and_substances_pass_from_one_gas_domain_to_another() {
    let results = solve(
        "
        [geometry]
        rectangle = 0, 0, 1, 0.2
        [domains]
        one = 0, 0, 0.5, 0.2
        two = 0.5, 0, 1, 0.2
        [mesh]
        divisions = 8, 2
        [material.a]
        domains = one
        viscosity = 0.1
        conductivity = 1
        diffusivity = 1
        [material.b]
        domains = two
        viscosity = 0.1
        conductivity = 4
        diffusivity = 4
        [gas]
        method = elements
        order = 1
        heat_capacity_ratio = 1.4
        gas_constant = 1
        initial = 1, 0, 0, 1
        [gas.x_min]
        wall = 1
        [gas.x_max]
        wall = 1.5
        [species]
        names = a
        initial = 0
        [species.x_min]
        concentration = 1
        [species.x_max]
        concentration = 0
        [results]
        left = average(x_min): wall_heat
        right = average(x_max): -wall_heat
        spread = average(two): j_a_x
        mass = integral: rho
        ",
    );
    // The gas is as heavy as at the start.
    check(&results, "mass", 0.2, 1e-9);
    check(&results, "left", 0.8, 1e-3);
    check(&results, "right", 0.8, 1e-3);
    // The density, which also matters here, changes by a third.
    let spread = find(&results, "spread");
    assert!((1.2..2.0).contains(&spread), "{spread}");
}

#[test]
fn an_enclosed_gas_keeps_its_mass() {
    for method in ["volumes", "elements"] {
        let results = solve(&format!(
            "
            [geometry]
            rectangle = 0, 0, 0.1, 0.05
            [mesh]
            divisions = 10, 5
            [material.air]
            viscosity = 1.8e-5
            conductivity = 0.026
            [gas]
            method = {method}
            heat_capacity_ratio = 1.4
            gas_constant = 287
            initial = 1.2, 0, 0, 1.2*287*300
            [gas.x_min]
            wall = 300
            [gas.x_max]
            wall = 600
            [results]
            mass = integral: rho
            pressure = average: p
            "
        ));
        check(&results, "mass", 1.2 * 0.1 * 0.05, 1e-9);
        // The mean of 1/T for a uniform slope is ln(2)/300.
        let pressure = 1.2 * 287.0 * 300.0 / 2.0_f64.ln();
        check(&results, "pressure", pressure, 5e-3);
    }
}

#[test]
fn a_sector_repeats_in_studies_with_a_frequency() {
    // Without conductivity, the field oscillates as the one at rest.
    let model = |study: &str| {
        format!(
            "
            [geometry]
            [sketch]
            o = point 0, 0
            a = point 0.05, 0
            b = point 0, 0.05
            c = arc o, a, b
            d = line o, a
            e = line b, o
            core = domain d, c, e
            [mesh]
            size = 0.015
            [material.core]
            [magnetic]
            [magnetic.core]
            current_density = 1e6*x*y/0.05^2
            [magnetic.c]
            insulated
            [sector.s]
            boundaries = d, e
            antiperiodic
            {study}
            [results]
            energy = integral(core): B^2
            "
        )
    };
    let steady = find(&solve(&model("")), "energy");
    let [mean, ..] = oscillate(&model("[study]\nfrequency = 50"))[0].1;
    assert!((2.0 * mean / steady - 1.0).abs() < 1e-9, "{mean} {steady}");
}

#[test]
fn values_at_points_in_thin_layers_are_exact() {
    let results = solve(
        "
        [geometry]
        [sketch]
        outer = circle 0, 0, 2
        inner = circle 0, 0, 1
        ring = domain outer; inner
        [mesh]
        size = 0.3
        [mesh.layers]
        boundaries = inner
        first = 1e-4
        [material.m]
        conductivity = 1
        [heat]
        order = 2
        [heat.both]
        boundaries = inner, outer
        temperature = x
        [results]
        near = at(0.7075, 0.7075): T
        ",
    );
    check(&results, "near", 0.7075, 1e-5);
}

#[test]
fn materials_remember() {
    let results = solve(
        "
        [geometry]
        rectangle = 0, 0, 2, 1
        [mesh]
        divisions = 2, 1
        [material.m]
        youngs_modulus = 100*(1 - damage)
        poisson_ratio = 0
        [solid]
        out_of_plane = stress
        [solid.x_min]
        displacement = 0, free
        [solid.x_max]
        displacement = 2*(0.02*t - 0.03*max(t - 1, 0)), free
        [solid.y_min]
        displacement = free, 0
        [state.damage]
        value = max(damage_old, 0.5*(1 - exp(-exx/0.01)))
        [state.decay]
        rate = -decay/2
        initial = 1
        [state.play]
        value = max(min(play_old, 3*sin(2*pi*t) + 1), 3*sin(2*pi*t) - 1)
        [study]
        end = 1.5
        step = 0.025
        [results]
        force = reaction(x_max): ux
        damage = max: damage
        decay = average: decay
        play = average: play
        ",
    );
    // The largest strain was 0.02, and that at the end is 0.015.
    let damage = 0.5 * (1.0 - f64::exp(-2.0));
    check(&results, "damage", damage, 1e-6);
    check(&results, "force", 1.5 * (1.0 - damage), 1e-6);
    check(&results, "decay", f64::exp(-0.75), 1e-3);
    // A backlash of one on each side of a value that returns from 3 to 0.
    check(&results, "play", 1.0, 1e-6);
}

/// A law between 0 and 1 gives no other values, whatever happens within a cell, also after
/// a change of the mesh.
#[test]
fn materials_stay_in_the_range_of_their_law() {
    for (geometry, mesh, place, refinement, values) in [
        ("interval = 0, 1", "divisions = 10", "", "", "points"),
        ("interval = 0, 1", "divisions = 20", "", "", "cell"),
        (
            "rectangle = 0, 0, 1, 0.2",
            "divisions = 10, 2",
            ", 0.1",
            "[refinement]\nsteps = 2\ntolerance = 0.2",
            "points",
        ),
        (
            "box = 0, 0, 0, 1, 0.2, 0.2",
            "divisions = 10, 2, 2",
            ", 0.1, 0.1",
            "",
            "points",
        ),
    ] {
        let results = solve(&format!(
            "
            [geometry]
            {geometry}
            [mesh]
            {mesh}
            [material.solid]
            conductivity = 1e-3*(1 + burnt)
            density = 1
            heat_capacity = 1
            [heat]
            source = 10*exp(-((x - 0.3 - 0.4*t)/0.05)^2)
            [state.burnt]
            value = max(burnt_old, step(T - 0.4, 0.02))
            values = {values}
            [study]
            end = 1
            {refinement}
            [results]
            low = min: burnt
            high = max: burnt
            before = at(0.05{place}): burnt
            behind = at(0.5{place}): burnt"
        ));
        assert!(find(&results, "low") > -1e-9, "{results:?}");
        assert!(find(&results, "high") < 1.0 + 1e-9, "{results:?}");
        assert!(find(&results, "before") < 0.01 && find(&results, "behind") > 0.99);
    }
}

#[test]
fn cracks_do_not_depend_on_the_mesh() {
    let text = include_str!("../../../examples/crack.model");
    let text = &text[..text.find("[graph.crack]").unwrap()];
    let results = [160, 320].map(|count| {
        let divisions = format!("divisions = {count}, 1");
        solve(&text.replace("divisions = 80, 2", &divisions))
    });
    for name in ["force", "current"] {
        let [coarse, fine] = [0, 1].map(|i| find(&results[i], name));
        assert!(
            (coarse / fine - 1.0).abs() < 0.01,
            "{name}: {coarse} {fine}"
        );
    }
    // The bar would carry 2 MPa everywhere without its weak spot, and tears before the end.
    assert!(find(&results[0], "force") < 0.5 * 0.9 * 2e4);
}

#[test]
fn a_bar_breaks_within_a_step() {
    // No equilibrium is near once the damage runs away in the weak middle. The broken bar is
    // found nevertheless, far from the state before.
    let results = solve(
        "
        [parameters]
        length = 0.005
        [geometry]
        interval = 0, 1
        [mesh]
        divisions = 200
        [functions]
        weak(x) = 1 - 0.1*exp(-((x - 0.5)/0.02)^2)
        [material.brittle]
        energy = ((1 - damage)^2 + 1e-6)*exx^2/2
        [solid]
        out_of_plane = stress
        [solid.x_min]
        displacement = 0
        [solid.x_max]
        displacement = t
        [equation.phi]
        flux = -length*weak(x)*phi_x
        source = (1 - phi)*exx^2 - weak(x)*phi/length
        [state.damage]
        value = phi
        [study]
        end = 12
        step = 3
        [results]
        force = reaction(x_max): ux
        broken = max: phi
        ",
    );
    assert!(find(&results, "broken") > 0.99, "{results:?}");
    // It bears more than 4 before.
    assert!(find(&results, "force") < 0.01, "{results:?}");
}

#[test]
fn a_slower_flow_equals_a_lighter_solid() {
    // Both change the ratio of the times in the same way.
    let gas = |scale: f64, capacity: f64, end: f64| {
        format!(
            "
            [geometry]
            rectangle = 0, 0, 1, 0.5
            [domains]
            wall = 0, 0, 1, 0.1
            channel = 0, 0.1, 1, 0.5
            [boundaries]
            inlet = x_min of channel
            outlet = x_max of channel
            [mesh]
            divisions = 8, 10
            [material.gas]
            domains = channel
            viscosity = 0.01
            conductivity = 20
            [material.metal]
            domains = wall
            conductivity = 50
            density = 100
            heat_capacity = {capacity}
            [gas]
            domains = channel
            heat_capacity_ratio = 1.4
            gas_constant = 287
            initial = 1, 100, 0, 1e5
            method = volumes
            time_scale = {scale}
            [gas.inlet]
            state = 1, 100, 0, 1e5
            [gas.outlet]
            pressure = 1e5
            [heat]
            domains = wall
            initial = 300
            [study]
            end = {end}
            step = {end}/12
            [results]
            wall = average(wall): T
            outlet = average(channel): T_gas
            pressure = at(0.5, 0.3): p
            "
        )
    };
    // A liquid, with one temperature for both and stabilized linear elements.
    let liquid = |scale: f64, capacity: f64, end: f64| {
        format!(
            "
            [geometry]
            rectangle = 0, 0, 1, 0.5
            [domains]
            wall = 0, 0, 1, 0.1
            channel = 0, 0.1, 1, 0.5
            [boundaries]
            inlet = x_min of channel
            outlet = x_max of channel
            [mesh]
            divisions = 8, 10
            [material.liquid]
            domains = channel
            density = 2
            viscosity = 0.01
            conductivity = 0.1
            heat_capacity = 3
            [material.metal]
            domains = wall
            conductivity = 5
            density = 10
            heat_capacity = {capacity}
            [flow]
            domains = channel
            order = 1
            time_scale = {scale}
            [flow.inlet]
            velocity = 1, 0
            [flow.outlet]
            pressure = 0
            [flow.y_max]
            wall
            [flow.wall/channel]
            wall
            [heat]
            stabilized
            [heat.inlet]
            temperature = 100
            [study]
            end = {end}
            step = {end}/12
            [results]
            wall = average(wall): T
            outlet = average(channel): T
            pressure = at(0.5, 0.3): p
            "
        )
    };
    let compare = |model: &dyn Fn(f64, f64, f64) -> String, capacity: f64, end: f64| {
        let slower = solve(&model(8.0, capacity, end));
        let lighter = solve(&model(1.0, capacity / 8.0, end / 8.0));
        let same = solve(&model(1.0, capacity, end));
        for name in ["wall", "outlet", "pressure"] {
            check(&slower, name, find(&lighter, name), 1e-6);
        }
        // The comparison would mean nothing if the factor did not matter.
        let change = find(&same, "outlet") / find(&slower, "outlet") - 1.0;
        assert!(change.abs() > 1e-3, "{change}");
    };
    compare(&gas, 40.0, 0.02);
    compare(&liquid, 40.0, 4.0);
}

#[test]
fn the_time_of_a_flow_follows_its_scale() {
    // A fluid between plates starts to flow. With a factor of 1 + t, its own time is the
    // logarithm of that.
    let model = |scale: &str, end: f64| {
        format!(
            "
            [geometry]
            rectangle = 0, 0, 0.1, 1
            [mesh]
            divisions = 1, 8
            [material.fluid]
            density = 1
            viscosity = 0.3
            [flow]
            force = 1, 0
            zero_pressure_at = 0, 0
            time_scale = {scale}
            [flow.walls]
            boundaries = y_min, y_max
            wall
            [periodic.x]
            boundaries = x_min, x_max
            [study]
            end = {end}
            tolerance = 1e-4
            [results]
            middle = at(0.05, 0.5): vx
            "
        )
    };
    // The exact profile at the time 0.3 in the middle.
    let sum: f64 = (0..20)
        .map(|k| {
            let n = f64::from(2 * k + 1) * PI;
            let sign = if k % 2 == 0 { 1.0 } else { -1.0 };
            sign * 4.0 / (n.powi(3) * 0.3) * (1.0 - (-0.3 * n.powi(2) * 0.3_f64).exp())
        })
        .sum();
    check(&solve(&model("1", 0.3)), "middle", sum, 2e-3);
    let end = 0.3_f64.exp() - 1.0;
    check(&solve(&model("1 + t", end)), "middle", sum, 2e-3);

    let error = |scale: &str| {
        let found = Simulation::new(&model(scale, 1.0), Path::new(""), &[]);
        found.err().expect("the factor is not possible").to_string()
    };
    assert!(error("1 - 2*t").contains("Value > 0 required"));
    assert!(error("1 + x").contains("Function of t only"));
}

#[test]
fn waves_of_third_order_keep_their_phase() {
    // A waveguide with a length of seven waves. The third order has half of the unknowns.
    let model = |order: usize, divisions: &str| {
        let results = oscillate(&format!(
            "
            [geometry]
            box = 0, 0, 0, 1.2, 0.0864, 0.0432
            [mesh]
            divisions = {divisions}
            [material.air]
            [waves]
            order = {order}
            [waves.walls]
            boundaries = y_min, y_max, z_min, z_max
            conductor
            [waves.x_min]
            port = TE10
            power = 1
            [waves.x_max]
            port = TE10
            [study]
            frequency = 2.45e9
            [results]
            field = average(x_max): Ez
            "
        ));
        let [_, _, phase] = results[0].1;
        let number = TAU * 2.45e9 / SPEED_OF_LIGHT;
        let number = (number.powi(2) - (PI / 0.0864).powi(2)).sqrt();
        let error = (phase + number * 1.2).rem_euclid(PI);
        error.min(PI - error)
    };
    let [second, third] = [model(2, "60, 4, 2"), model(3, "36, 2, 1")];
    println!("{second} {third}");
    assert!(third < 0.02 && third < second);
}

#[test]
fn physics_tell_which_properties_they_need() {
    let model = |properties: &str, more: &str| {
        let text = format!(
            "[geometry]\nrectangle = 0, 0, 2, 1\n[mesh]\ndivisions = 2, 1\n[material.a]\n{properties}\n[heat]\n[heat.x_min]\ntemperature = 300\n[solid]\n[solid.x_min]\nfixed\n{more}"
        );
        Simulation::new(&text, Path::new(""), &[])
    };
    let message = |properties, more| model(properties, more).err().unwrap().message;
    let all = message("density = 1", "[study]\nend = 1");
    assert_eq!(
        all,
        "Domain \"domain_1\": material properties \"youngs_modulus\", \"poisson_ratio\", \"conductivity\", \"heat_capacity\" missing"
    );
    let elastic = "youngs_modulus = 1e9\npoisson_ratio = 0.3";
    assert_eq!(
        message(elastic, ""),
        "Domain \"domain_1\": material property \"conductivity\" missing"
    );

    let complete = format!("{elastic}\nconductivity = 1\ndensity = 1");
    let simulation = model(&complete, "").unwrap();
    // Nothing is stored in a stationary state.
    assert!(simulation.needs().iter().all(|n| n.property != "density"));
    let inactive = simulation.inactive_couplings();
    assert_eq!(inactive.len(), 1);
    assert_eq!(inactive[0].sections, ["heat", "solid"]);
    assert_eq!(inactive[0].property, "expansion");
    assert_eq!(inactive[0].materials, ["material.a"]);
    let coupled = model(&format!("{complete}\nexpansion = 1e-5"), "").unwrap();
    assert!(coupled.inactive_couplings().is_empty());
    assert_eq!(coupled.couplings().len(), 1);

    // A shell may have properties of its own.
    let shell = |expansion: &str| {
        let text = format!(
            "[geometry]\nbox = 0, 0, 0, 1, 1, 1\nsurfaces = all\n[mesh]\nsize = 1\n[material.a]\nconductivity = 1\n[heat]\n[shell]\nthickness = 0.1\n{elastic}\n{expansion}"
        );
        let simulation = Simulation::new(&text, Path::new(""), &[]);
        simulation.unwrap().inactive_couplings().len()
    };
    assert_eq!([shell(""), shell("expansion = 1e-5")], [1, 0]);
}
