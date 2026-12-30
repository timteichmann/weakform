//! Materials whose equations follow from an energy.

use std::path::Path;

use weakform_model::Simulation;

fn solve(text: &str) -> Vec<(String, f64)> {
    let simulation = Simulation::new(text, Path::new(""), &[]);
    let mut simulation = simulation.unwrap_or_else(|e| panic!("{e}"));
    let solution = simulation.run(None, |_| ());
    let (solutions, _) = solution.unwrap_or_else(|e| panic!("{e}"));
    simulation.results(&solutions[0].state).unwrap()
}

fn check(results: &[(String, f64)], name: &str, expected: f64, tolerance: f64) {
    let (_, value) = results.iter().find(|(n, _)| n == name).unwrap();
    println!("{name}: {value} instead of {expected}, limit {tolerance}");
    assert!((value - expected).abs() <= tolerance * expected.abs());
}

#[test]
fn energies_contain_the_usual_laws() {
    let heated = |shape: &str, solid: &str, energy: &str| {
        let along = if shape.starts_with("axi") { "uz" } else { "uy" };
        format!(
            "[geometry]
            {shape}
            [mesh]
            size = 0.02
            [material.a]
            like = steel
            {energy}
            [heat]
            [heat.y_min]
            temperature = 300
            [heat.y_max]
            temperature = 400
            [solid]
            {solid}
            [solid.y_min]
            fixed
            [results]
            u = average: {along}
            s = average: von_mises"
        )
    };
    let magnet = |energy: &str| {
        format!(
            "[geometry]
            box = 0, 0, 0, 0.1, 0.1, 0.1
            [domains]
            magnet = 0.04, 0.04, 0.02, 0.06, 0.06, 0.04
            iron = 0.04, 0.04, 0.06, 0.06, 0.06, 0.08
            [mesh]
            divisions = 5, 5, 5
            [material.m]
            domains = magnet
            remanence = 1.2
            remanence_direction = 0, 0, 1
            {energy}
            [material.i]
            domains = iron
            relative_permeability = 1000
            youngs_modulus = 200e9
            poisson_ratio = 0.3
            {energy}
            [magnetic]
            order = 1
            [magnetic.outside]
            boundaries = x_min, x_max, y_min, y_max, z_min, z_max
            insulated
            [solid]
            domains = iron
            field_forces
            [solid.surface]
            boundaries = rest/iron
            spring = 1e12, 1e12, 1e12
            [results]
            u = average(iron): uz
            s = average(iron): von_mises"
        )
    };
    let flat = "rectangle = 0, 0, 0.1, 0.05";
    let round = "axisymmetric\nrectangle = 0.02, 0, 0.1, 0.05";
    let sheet = "out_of_plane = stress";
    let thermal = [(flat, ""), (flat, sheet), (round, "")];
    let mut pairs: Vec<[String; 2]> = Vec::new();
    for (shape, solid) in thermal {
        pairs.push(["", "energy = 0"].map(|energy| heated(shape, solid, energy)));
    }
    pairs.push(["", "energy = 0"].map(magnet));
    for [usual, energy] in pairs {
        let results = solve(&energy);
        for (name, value) in solve(&usual) {
            check(&results, &name, value, 1e-6);
        }
    }
}

#[test]
fn stretched_bodies_cool() {
    // Without heat from outside, the entropy stays the same.
    let results = solve(
        "
        [geometry]
        box = 0, 0, 0, 1, 1, 1
        [mesh]
        divisions = 1, 1, 1
        [material.a]
        youngs_modulus = 200e9
        poisson_ratio = 0.3
        expansion = 12e-6
        density = 7800
        heat_capacity = 460
        conductivity = 50
        energy = 0
        [heat]
        initial = 300
        [solid]
        reference_temperature = 300
        [solid.x_min]
        displacement = 0, free, free
        [solid.y_min]
        displacement = free, 0, free
        [solid.z_min]
        displacement = free, free, 0
        [solid.x_max]
        force = 200e6*t, 0, 0
        [study]
        end = 1
        [results]
        change = average: T - 300",
    );
    let entropy: f64 = 12e-6 * 200e6 / (7800.0 * 460.0);
    check(&results, "change", 300.0 * ((-entropy).exp() - 1.0), 1e-4);
}

#[test]
fn magnetic_fields_stretch_and_heat_materials() {
    // A free sheet with a uniform field along y. The pull of the field on itself counts as
    // well, and the strain changes the field.
    let results = solve(
        "
        [geometry]
        rectangle = 0, 0, 1, 1
        [mesh]
        divisions = 2, 2
        [functions]
        mean(a, b, c) = (a + b + c)/3
        [material.a]
        youngs_modulus = 200e9
        poisson_ratio = 0.3
        relative_permeability = 100
        energy = -1e7*((exx - mean(exx, eyy, ezz))*Bx^2 + (eyy - mean(exx, eyy, ezz))*By^2 + 2*exy*Bx*By)
        [solid]
        out_of_plane = stress
        [solid.x_min]
        displacement = 0, free
        [solid.y_min]
        displacement = free, 0
        [magnetic]
        [magnetic.x_min]
        insulated
        [magnetic.x_max]
        current_density = -5000
        [results]
        flux = average: By
        exx = average: exx
        eyy = average: eyy",
    );
    let coupling = 1e7;
    let permeability = 100.0 * 4e-7 * std::f64::consts::PI;
    let shear = 200e9 / 2.6;
    let lame = 200e9 * 0.3 / (1.3 * 0.4);
    let (mut flux, mut strain) = (0.0_f64, [0.0; 3]);
    for _ in 0..100 {
        let deviation = strain[1] - (strain[0] + strain[1] + strain[2]) / 3.0;
        flux = 5000.0 / (1.0 / permeability - 2.0 * coupling * deviation);
        let energy = 0.5 * 5000.0 * flux;
        let part = coupling * flux * flux / 3.0;
        // Stresses that the elastic one balances.
        let load = [energy - part, 2.0 * part - energy, -part];
        let trace = (load[0] + load[1] + load[2]) / (3.0 * lame + 2.0 * shear);
        strain = load.map(|load| (load - lame * trace) / (2.0 * shear));
    }
    check(&results, "flux", flux, 1e-6);
    check(&results, "exx", strain[0], 1e-6);
    check(&results, "eyy", strain[1], 1e-6);

    // Matter whose magnetization falls with the temperature warms up in a field, also if the
    // field begins at once.
    let results = solve(
        "
        [geometry]
        interval = 0, 1
        [mesh]
        divisions = 2
        [material.a]
        density = 1000
        heat_capacity = 1000
        conductivity = 1
        energy = -100*(400 - T)*B^2/2
        [heat]
        initial = 300
        [magnetic]
        [magnetic.x_min]
        insulated
        [magnetic.x_max]
        current_density = 1e6
        [study]
        end = 1
        [results]
        entropy = average: log(T/300)*1e6 - 100*B^2/2 + 1
        field = average: B",
    );
    check(&results, "entropy", 1.0, 1e-2);
    check(&results, "field", 1.27, 1e-2);
}

#[test]
fn materials_that_forget_become_warm() {
    let results = solve(
        "
        [geometry]
        interval = 0, 1
        [mesh]
        divisions = 1
        [material.a]
        youngs_modulus = 1e9
        poisson_ratio = 0.3
        density = 1000
        heat_capacity = 1000
        conductivity = 1
        energy = 1e6*q^2
        [heat]
        initial = 300
        [solid]
        [solid.x_min]
        fixed
        [state.q]
        rate = -q
        initial = 1
        [study]
        end = 20
        tolerance = 1e-4
        [results]
        change = average: T - 300",
    );
    check(&results, "change", 1.0, 1e-2);
}

#[test]
fn dissipation_contains_the_usual_laws() {
    // Seebeck and Peltier effects, with a coefficient that depends on the temperature.
    let thermoelectric = |material: &str| {
        format!(
            "[geometry]
            rectangle = 0, 0, 0.01, 0.01
            [mesh]
            divisions = 6, 6
            [functions]
            s(T) = 1e-6*T - 1e-4
            [material.a]
            {material}
            [heat]
            initial = 300
            [heat.x_min]
            temperature = 280
            [heat.y_max]
            temperature = 320
            [electric]
            kind = currents
            [electric.x_min]
            current = 1e3
            [electric.x_max]
            potential = 0
            [results]
            heat = reaction(x_min): T
            voltage = average(x_min): V
            power = average: joule_heating"
        )
    };
    let usual = "conductivity = 1.5\nelectrical_conductivity = 1e5\nseebeck_coefficient = s(T)";
    let formula = "dissipation = 0.5*1e5*((V_x + s(T)*T_x)^2 + (V_y + s(T)*T_y)^2) + 0.5*1.5*(T_x^2 + T_y^2)/T";
    // Damping of a ring that is pulled.
    let damped = |material: &str| {
        format!(
            "[geometry]
            axisymmetric
            rectangle = 1, 0, 2, 1
            [mesh]
            divisions = 3, 3
            [material.a]
            youngs_modulus = 1e6
            poisson_ratio = 0.25
            {material}
            [solid]
            [solid.y_min]
            displacement = free, 0
            [solid.x_max]
            force = 1e3, 0
            [study]
            end = 1
            [results]
            wider = average(x_max): ur
            stress = average: stt"
        )
    };
    // The same law with both constants of Lame being 4e5.
    let rates = "dissipation = 0.5*4e5*(err_t + ezz_t + ett_t)^2 + 4e5*(err_t^2 + ezz_t^2 + ett_t^2 + 2*erz_t^2)";
    let pairs = [
        [thermoelectric(usual), thermoelectric(formula)],
        [damped("stiffness_damping = 1"), damped(rates)],
    ];
    for [usual, formula] in pairs {
        let results = solve(&formula);
        for (name, value) in solve(&usual) {
            check(&results, &name, value, 1e-6);
        }
    }
}

#[test]
fn piezoelectric_materials_have_an_energy() {
    let model = |energy: &str| {
        format!(
            "[geometry]
            rectangle = 0, 0, 0.01, 0.001
            [mesh]
            divisions = 10, 2
            [material.ceramic]
            youngs_modulus = 61e9, 48e9, 61e9
            poisson_ratio = 0.38, 0.29, 0.3
            shear_modulus = 21e9
            piezoelectric = -171e-12, 374e-12, 584e-12
            polarization = 1, 2
            relative_permittivity = 1730
            {energy}
            [electric]
            kind = static
            [electric.y_min]
            potential = 0
            [electric.y_max]
            potential = 100
            [solid]
            out_of_plane = stress
            field_forces
            [solid.x_min]
            fixed
            [results]
            along = average(x_max): ux
            across = average(x_max): uy
            charge = reaction(y_max): V"
        )
    };
    let results = solve(&model("energy = 0"));
    for (name, value) in solve(&model("")) {
        // The usual force of the field on itself leaves out what the strain adds to the
        // energy, which matters little here.
        check(&results, &name, value, 1e-4);
    }
}

#[test]
fn fields_and_rates_heat_materials() {
    // Without heat from outside, the entropy stays the same while the field rises.
    let results = solve(
        "
        [geometry]
        interval = 0, 1
        [mesh]
        divisions = 2
        [material.a]
        density = 1000
        heat_capacity = 1000
        conductivity = 1
        relative_permittivity = 100
        energy = 1e-3*(T - 300)*Ex
        [heat]
        initial = 300
        [electric]
        kind = static
        [electric.x_min]
        potential = 0
        [electric.x_max]
        potential = -1e6*t
        [study]
        end = 1
        [results]
        change = average: T - 300
        charge = average: Dx",
    );
    let change = 300.0 * (1e-3_f64.exp() - 1.0);
    check(&results, "change", change, 1e-3);
    let charge = 100.0 * 8.854_187_8e-12 * 1e6 - 1e-3 * change;
    check(&results, "charge", charge, 1e-3);

    // A load that acts at once does twice the work that a spring with a damper stores.
    let results = solve(
        "
        [geometry]
        interval = 0, 1
        [mesh]
        divisions = 2
        [material.a]
        youngs_modulus = 1e6
        poisson_ratio = 0
        density = 1000
        heat_capacity = 1000
        conductivity = 1
        dissipation = 0.5*1e6*exx_t^2
        [heat]
        [solid]
        [solid.x_min]
        fixed
        [solid.x_max]
        force = 1e4
        [study]
        end = 20
        tolerance = 1e-5
        [results]
        change = average: T",
    );
    check(&results, "change", 0.5 * 1e4 * 1e-2 / 1e6, 1e-2);

    // A material whose resistance falls with the field.
    let results = solve(
        "
        [geometry]
        interval = 0, 1
        [mesh]
        divisions = 2
        [material.a]
        dissipation = 0.5*10*E^2 + 0.25*0.1*E^4
        [electric]
        kind = currents
        [electric.x_min]
        potential = 10
        [electric.x_max]
        potential = 0
        [results]
        current = average: Jx
        power = average: dissipated_power",
    );
    check(&results, "current", 200.0, 1e-9);
    check(&results, "power", 2000.0, 1e-9);
}

#[test]
fn incomplete_energies_are_rejected() {
    let message = |energy: &str, solid: &str, others: &str| {
        let text = format!(
            "[geometry]\nrectangle = 0, 0, 1, 1\n[mesh]\ndivisions = 1, 1\n[material.a]\n{energy}\n[solid]\n{solid}\n[solid.x_min]\nfixed\n{others}"
        );
        let result = Simulation::new(&text, Path::new(""), &[]);
        result.err().map(|error| error.message)
    };
    let elastic = "youngs_modulus = 1e9\npoisson_ratio = 0.3";
    let contains = |message: Option<String>, part: &str| {
        let message = message.expect("an error");
        assert!(message.contains(part), "{message}");
    };
    // A force or a charge would belong to these.
    contains(
        message(&format!("{elastic}\nenergy = ux"), "", ""),
        "Only strains",
    );
    let electric = "[electric]\nkind = static";
    contains(
        message(&format!("{elastic}\nenergy = V"), "", electric),
        "Only strains",
    );
    let plain = format!("{elastic}\nenergy = 0");
    contains(message(&plain, "large_deformation", ""), "Not compatible");
    let rates = format!("{elastic}\ndissipation = exx_t^2");
    contains(message(&rates, "large_deformation", ""), "Not compatible");
    // A flux without a cause.
    let conducting = "[electric]\nkind = currents";
    let linear = format!("{elastic}\nelectrical_conductivity = 1\ndissipation = Ex");
    contains(message(&linear, "", conducting), "Only squares");
    let saturating = format!("{plain}\nrelative_permeability = 1/(1 + B)");
    contains(message(&saturating, "", "[magnetic]"), "Nonlinear law");
    // Without squares of the strain, something has to resist.
    contains(message("energy = exx", "", ""), "youngs_modulus");
    let whole = "energy = 1e9*(exx^2 + eyy^2 + ezz^2 + 2*exy^2)";
    assert_eq!(message(whole, "", ""), None);
}
